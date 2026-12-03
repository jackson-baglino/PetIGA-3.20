#!/usr/bin/env python3
"""(Re)generate the "runs" and "run_sets" of figure_registry.json from the
campaign folder. "figures", "inputs" and "data_roots" are kept as they are
(they are edited by hand); a run that a figure names but this scan no longer
finds is an error.

    venv_enceladus/bin/python studies/keff_sintering/figures/make_registry.py [--check]

The HPC directory of each run is read from the run's own outp.txt (the
"output : <dir>/k_eff.csv" line the solver prints), never guessed; a run
without that line is listed with "hpc": null and reported. --check rewrites
nothing and exits 1 if the registry would change.

Run sets:
  keff_campaign   the 125 production runs: phi 0.275-0.475 x T -5..-40 C x
                  seeds 16x1-20x5, L/R 40, L 2 mm, eps 1 um, periodic.
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

FIG_DIR = Path(__file__).resolve().parent
REG = FIG_DIR / "figure_registry.json"
CAMPAIGN = Path("/Volumes/Seagate/enceladus_DSM/keff_sintering_campaign")
PAT = re.compile(r"^packing_2D_phi([\d.]+)_Rave50um_LR40_seed(\d+)_L2mm_eps1000nm_perxy_T(-?\d+)__")
HPC_LINE = re.compile(r"^\s*output\s*:\s*(\S+)/k_eff[^/\s]*\.csv\s*$")


def hpc_dir(run: Path):
    for name in ["outp.txt"] + sorted(p.name for p in run.glob("outp_job*.txt")):
        f = run / name
        if not f.is_file():
            continue
        with open(f, errors="replace") as fh:
            for line in fh:
                m = HPC_LINE.match(line)
                if m:
                    return m.group(1)
    return None


def run_id(phi, T, seed):
    return f"keff_phi{phi}_T{T}_s{seed}"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()
    old = json.loads(REG.read_text()) if REG.is_file() else {}
    runs, campaign, missing_hpc = {}, [], []
    for d in sorted(CAMPAIGN.iterdir()):
        m = PAT.match(d.name)
        if not (d.is_dir() and m and 1601 <= int(m.group(2)) <= 2005):
            continue
        phi, seed, T = m.group(1), int(m.group(2)), int(m.group(3))
        rid = run_id(phi, T, seed)
        h = hpc_dir(d)
        if h is None:
            missing_hpc.append(rid)
        elif Path(h).name != d.name:
            raise SystemExit(f"{rid}: outp.txt names HPC folder {Path(h).name}, local is {d.name}")
        runs[rid] = {"local": str(d), "hpc": h, "hpc_source": "outp.txt output line" if h else None,
                     "phi": float(phi), "T": T, "seed": seed, "eps_nm": 1000, "L_over_R": 40,
                     "campaign": "keff_sintering"}
        campaign.append(rid)
    if len(campaign) != 125:
        raise SystemExit(f"expected 125 production runs, found {len(campaign)}")
    # sort the set phi, T descending (warm first is not wanted): phi, then T ascending, then seed
    campaign.sort(key=lambda i: (runs[i]["phi"], runs[i]["T"], runs[i]["seed"]))
    new = {
        "schema": 1,
        "about": "Which simulations feed which manuscript figure. runs: local + HPC directory of "
                 "each run (HPC read from the run's outp.txt). figures: one entry per figure, "
                 "each variant naming its module:function, arguments, caption template and runs. "
                 "Regenerate runs/run_sets with make_registry.py; edit figures/inputs by hand.",
        "data_roots": old.get("data_roots", {"keff_campaign": str(CAMPAIGN)}),
        "runs": dict(sorted(runs.items())),
        "run_sets": {"keff_campaign": campaign},
        "inputs": old.get("inputs", {}),
        "figures": old.get("figures", {}),
    }
    for fig, fe in new["figures"].items():
        for var, ve in fe["variants"].items():
            for item in ve.get("runs", []):
                if item not in new["runs"] and item not in new["run_sets"]:
                    raise SystemExit(f"{fig}:{var} names run '{item}', which the scan did not find")
    text = json.dumps(new, indent=1) + "\n"
    if missing_hpc:
        print(f"{len(missing_hpc)} run(s) without an HPC directory in outp.txt:\n  " + "\n  ".join(missing_hpc))
    if a.check:
        same = REG.is_file() and REG.read_text() == text
        print("registry up to date" if same else "registry would change")
        sys.exit(0 if same else 1)
    REG.write_text(text)
    print(f"wrote {REG}: {len(runs)} runs")


if __name__ == "__main__":
    main()
