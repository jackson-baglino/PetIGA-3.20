#!/usr/bin/env python3
"""Calibration of preflight.py: planted flaws must fail the rule meant to catch them; clean starts must pass.

    venv_workflows/bin/python studies/run3_tests/calibrate_preflight.py --project CHECKOUT [--out preflight_calibration.json]

Each planted start reproduces a flaw that reached a real test before the preflight existed (2026-11-29 to
2026-12-05). Most are written by the real setup scripts with the old options, into
<checkout>/studies/full_run/data/PF_<name>/ (data files only; nothing is run). Two are made by editing a clean
start's arrays, because the old code that wrote them is gone. Real locked starts that break a rule are listed as
found cases. The test entry of each planted start is the clean 90 degree cap test (RP_CA_90) with its data paths,
declaration or conditions changed.

Prints one line per case (expected rule, verdicts of every rule) and a JSON summary; exits 1 if a planted flaw
passes its rule or a clean start fails any rule.
"""
import argparse
import copy
import json
import subprocess
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
from common3 import C  # noqa: E402
from preflight import find_opts, preflight  # noqa: E402

VENV_LUNAR = ROOT / "venv_lunar" / "bin" / "python"


def write_vec(path, arr):
    """Inverse of common.read_nodes: (*shape, dof) array -> PETSc binary vector."""
    data = np.moveaxis(arr, -1, 0).reshape(-1, order="F")
    with open(path, "wb") as f:
        np.array([1211214, data.size], dtype=">i4").tofile(f)
        data.astype(">f8").tofile(f)


def setup(project, script, args):
    subprocess.run([str(VENV_LUNAR), str(HERE / script), "--project", str(project), *args], check=True,
                   capture_output=True, text=True)


def entry(base, pid, **changes):
    t = copy.deepcopy(base)
    t["id"] = pid
    f = t["flags"]
    f[f.index("-psi_file") + 1] = f"studies/full_run/data/{pid}/pore_mask.dat"
    f[f.index("-initial_cond") + 1] = f"studies/full_run/data/{pid}/state.dat"
    for k, v in changes.items():
        t[k] = v
    return t


def main(argv=None):
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    ap.add_argument("--project", required=True)
    ap.add_argument("--out", default=None)
    a = ap.parse_args(argv)
    project = Path(a.project).resolve()
    locked = {t["id"]: t for t in json.load(open(HERE / "tests_repair.json"))["tests"]}
    base = locked["RP_CA_90"]
    cap = ["--geometry", "r3_CA_box24x14um_N240x140", "--shape", "cap", "--theta-deg", "90.0", "--model",
           "candidate", "--alpha-c", "1e-3"]
    cases = []      # (name, expected failing rule or None for a clean start, test entry, how it was made)

    # 1. phi = 0 inside the grain (RP_FILM_90 before 2026-12-01: gas bubbles grew at the wall)
    setup(project, "setup_CA.py", ["--id", "PF_phi0_grain", *cap])
    # It is caught by the algebraic rule: at the solver's Gauss points next to the wall, phi interpolates between
    # the grain's 0 and the ice's 1 while q_c follows the mask, so q_c = S_g phi fails there by about 0.1.
    cases.append(("phi0_in_grain", "algebraic", entry(base, "PF_phi0_grain"),
                  "setup_CA.py cap without --extend-phi"))
    # 1b. a gas film seeded on the wall under ice (the seeded-film tests, which must declare it as an exemption)
    setup(project, "setup_CA.py", ["--id", "PF_gas_on_wall", "--geometry", "r3_CA_box24x14um_N240x140", "--shape",
                                   "layer", "--theta-deg", "90.0", "--model", "candidate", "--alpha-c", "1e-3",
                                   "--extend-phi", "--seed-patch", "6", "18", "0.5"])
    cases.append(("gas_on_wall", "no_gas_at_contact",
                  entry(base, "PF_gas_on_wall", preflight={"drive": "flat"}),
                  "setup_CA.py layer --seed-patch 6 18 0.5 (gas share 0.5 on the wall under the layer)"))
    # 2. a 0.3 um gas gap under the cap: 2 W (the undercut of 2026-12-05, smooth profile)
    setup(project, "setup_CA.py", ["--id", "PF_thin_gap", *cap, "--extend-phi", "--undercut", "2.5",
                                   "--undercut-thick", "0.3"])
    cases.append(("thin_gap", "separation",
                  entry(base, "PF_thin_gap", preflight={"drive": "cap", "theta_deg": 90.0}),
                  "setup_CA.py --undercut 2.5 --undercut-thick 0.3"))
    # 3. a vapor level that is not the declared drive (the first water test started off its declared state)
    setup(project, "setup_CA.py", ["--id", "PF_wrong_drive", *cap, "--extend-phi", "--rho-v-frac", "1.01"])
    cases.append(("wrong_drive", "start_drive",
                  entry(base, "PF_wrong_drive", preflight={"drive": "cap", "theta_deg": 90.0}),
                  "setup_CA.py --rho-v-frac 1.01, declared at the cap's equilibrium"))
    # 4. an ice body smaller than R_min (the shrinking cap went below 2.5 um, 2026-12-03)
    gt = locked["RP_GT_R5"]
    setup(project, "setup_GT.py", ["--id", "PF_small_disk", "--geometry", gt["geometry"], "--radius", "2e-6",
                                   "--model", "candidate"])
    cases.append(("small_body", "min_radius", entry(gt, "PF_small_disk", preflight={"drive": 0.0}),
                  "setup_GT.py --radius 2e-6"))
    # 4b. a profile drawn narrower than the declared W (W = h = 0.1 um drawn, 0.15 um declared to the solver)
    drafts = {t["id"]: t for t in json.load(open(HERE / "tests.json"))["tests"]}
    gt_fine = drafts["R3_GT_R5_pf"]
    setup(project, "setup_GT.py", ["--id", "PF_narrow", "--geometry", gt_fine["geometry"], "--radius", "5e-6",
                                   "--model", "candidate"])
    cases.append(("narrow_profile", "smoothness", entry(gt_fine, "PF_narrow"),
                  "setup_GT.py on h = 0.1 um without --W (draws W = h), solver told W = 0.15 um"))
    # 5 and 6. edits of the clean 90 degree cap start
    setup(project, "setup_CA.py", ["--id", "PF_clean_cap", *cap, "--extend-phi"])
    st_dir = project / "studies" / "full_run" / "data"
    mesh = C.Mesh(C.read_opts_files([project / "inputs" / "solver.opts",
                                     find_opts(project, "geometry", base["geometry"])]))
    u = C.read_nodes(st_dir / "PF_clean_cap" / "state.dat", mesh.shape, 4)
    X, Y = mesh.X, mesh.Y
    for name, rule, how in (("abrupt_cut", "smoothness", "a gas pocket cut with no profile, 2 um long and 1.5 um "
                             "thick under the cap's left edge (the first undercut start)"),
                            ("inconsistent_qc", "algebraic", "q_c raised by 0.05 in the ice band, breaking "
                             "q_c = S_g phi (the S249 diagnosis)")):
        v = u.copy()
        if name == "abrupt_cut":
            cut = (X > 7.0e-6) & (X < 9.0e-6) & (Y > 4.0e-6) & (Y < 5.5e-6)
            v[cut, 0] = 0.0
            v[cut, 1] = 0.0
        else:
            band = (v[..., 0] > 0.05) & (v[..., 0] < 0.95) & (Y > 4.5e-6)
            v[band, 1] = np.minimum(v[band, 1] + 0.05, 1.0)
        d = st_dir / f"PF_{name}"
        d.mkdir(exist_ok=True)
        write_vec(d / "state.dat", v)
        (d / "pore_mask.dat").write_bytes((st_dir / "PF_clean_cap" / "pore_mask.dat").read_bytes())
        cases.append((name, rule, entry(base, f"PF_{name}", preflight={"drive": "cap", "theta_deg": 90.0}), how))
    # clean starts, written fresh by the locked setups' own options
    cases.append(("clean_cap", None, entry(base, "PF_clean_cap", preflight={"drive": "cap", "theta_deg": 90.0}),
                  "setup_CA.py cap with --extend-phi (RP_CA_90's options)"))
    for tid in ("RP_FILM_90", "RP_CORE_90"):
        cases.append((tid, None, locked[tid], "the locked start as last written by its setup"))
    # real locked starts that break a rule (found, not planted)
    for tid, rule in (("RP_GT_R5", "band_elements"), ("RP_CA_60", "kinetic_share")):
        cases.append((tid, rule, locked[tid], "the locked start as last written by its setup"))

    rows, ok = [], True
    for name, rule, test, how in cases:
        r = preflight(test, str(project))
        v = {c["rule"]: c["verdict"] for c in r["checks"]}
        failed = sorted(k for k, x in v.items() if x == "FAIL")
        good = (not failed) if rule is None else (v.get(rule) == "FAIL")
        ok = ok and good
        rows.append({"case": name, "made_by": how, "expected": rule or "all pass", "failed_rules": failed,
                     "caught": good, "details": {c["rule"]: {k: x for k, x in c.items() if k not in ("rule",)}
                                                 for c in r["checks"] if c["verdict"] == "FAIL"}})
        print(f"{name:18s} expected {rule or 'all pass':18s} failed {failed}  {'OK' if good else 'MISSED'}")
    out = {"pass": ok, "cases": rows}
    if a.out:
        Path(a.out).write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({"pass": ok, "n": len(rows)}))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
