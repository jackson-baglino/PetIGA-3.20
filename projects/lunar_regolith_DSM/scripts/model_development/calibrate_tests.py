#!/usr/bin/env python3
"""Calibrate the full run's acceptance tests: each must pass on a correct model and fail on a broken one.

    venv_workflows/bin/python scripts/model_development/calibrate_tests.py [--only W1,GT1] [--plan <plan.json>]

For each entry of the plan, the script compiles a reference model, or a copy of it with one planted change, as
the model `candidate` in the build checkout (codegen with strict units, then make), and runs the named tests
through run_test.py in draft mode (the list is not locked yet), one at a time under the usual caps. It records
whether each outcome matched the expectation, and writes calibration.json with every number the checks printed.

The planted changes are edits of the model's own text (a sign flipped, a term doubled or halved, a weighting
removed), so the compiled code carries the bug exactly as a wrong derivation would.

The default plan:
- the current model (A1) passes W1, GT1, F1 and the demonstration; broken copies fail them:
  - the vapor-ice exchange with its sign flipped, or doubled, fails W1 (water);
  - the coupling between vapor and the front halved (the equilibrium supersaturation doubles) fails GT1;
  - the vapor diffusivity halved fails F1 (front speed);
- calib_heat_psi passes K1; without the grain weighting it fails;
- calib_vapor_psi passes D1; without the grain weighting it fails.
"""
import argparse
import json
import os
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from code_step import DEFAULT_CHECKOUT, DEFAULT_TESTS, ROOT  # noqa: E402

PLAN = [
    {"label": "A1", "model": "A1.json", "edit": None,
     "tests": ["JAC", "W1", "E1", "GT1_R5", "GT1_R10", "F1", "DEMO_bridge"], "expect": "pass"},
    {"label": "A1_exchange_sign", "model": "A1.json",
     "edit": ["equations.rho_v.F0", "(xi_v*rho_ice - rho_v)*phi_t", "-(xi_v*rho_ice - rho_v)*phi_t"],
     "tests": ["W1", "E1"], "expect": "fail"},
    {"label": "A1_exchange_double", "model": "A1.json",
     "edit": ["equations.rho_v.F0", "(xi_v*rho_ice - rho_v)*phi_t", "2*(xi_v*rho_ice - rho_v)*phi_t"],
     "tests": ["W1"], "expect": "fail"},
    {"label": "A1_latent_double", "model": "A1.json",
     "edit": ["equations.T.F0", "xi_T*rho_ice*lat_sub*phi_t", "2*xi_T*rho_ice*lat_sub*phi_t"],
     "tests": ["E1"], "expect": "fail"},
    {"label": "A1_coupling_half", "model": "A1.json",
     "edit": ["equations.phi.F0", "(alph_sub/rho_ice)", "(alph_sub/(2*rho_ice))"],
     "tests": ["GT1_R5", "GT1_R10"], "expect": "fail"},
    {"label": "A1_diffusivity_half", "model": "A1.json",
     "edit": ["equations.rho_v.F1", "xi_v*D_v*phi_aef", "xi_v*(D_v/2)*phi_aef"], "tests": ["F1"], "expect": "fail"},
    {"label": "A1_relaxation_double", "model": "A1.json",
     "edit": ["equations.phi.F0", "phi_t + ", "2*phi_t + "], "tests": ["F1"], "expect": "fail"},
    {"label": "heat_psi", "model": "calibration/calib_heat_psi.json", "edit": None,
     "tests": ["K1_series", "K1_par_w05", "K1_par_w025"], "expect": "pass"},
    {"label": "heat_no_psi", "model": "calibration/calib_heat_psi.json",
     "edit": ["functions.k", "psi*k_pore + (1 - psi)*k_grain", "k_pore"],
     "tests": ["K1_series", "K1_par_w05"], "expect": "fail"},
    {"label": "vapor_psi", "model": "calibration/calib_vapor_psi.json", "edit": None,
     "tests": ["D1_series", "D1_par_w05", "D1_par_w025"], "expect": "pass"},
    {"label": "vapor_no_psi", "model": "calibration/calib_vapor_psi.json",
     "edit": ["equations.rho_v.F1", "D_free*w*grad_rho_v_i", "D_free*grad_rho_v_i"],
     "tests": ["D1_series", "D1_par_w05"], "expect": "fail"},
]


def apply_edit(model, edit):
    """Replace exactly one occurrence of a text in the named place: equations.<field>.<F0|F1> or functions.<name>;
    or replace (or add) a whole parameter: ["params.<name>", null, {new parameter}]. A list of edits applies each
    in turn."""
    if edit and isinstance(edit[0], list):
        for e in edit:
            model = apply_edit(model, e)
        return model
    where, old, new = edit
    if where.startswith("params."):
        name = where.split(".", 1)[1]
        idx = [i for i, q in enumerate(model["params"]) if q["name"] == name]
        if len(idx) > 1:
            raise SystemExit(f"edit {where}: parameter {name!r} found {len(idx)} times")
        if idx:
            model["params"][idx[0]] = new
        else:
            model["params"].append(new)                 # a planted copy may add a parameter
        return model
    kind, key, *rest = where.split(".")
    if kind == "equations":
        eq = model["equations"][key]
        part = rest[0]
        text = eq[part] if isinstance(eq[part], str) else json.dumps(eq[part])
        if text.count(old) != 1:
            raise SystemExit(f"edit {where}: {old!r} occurs {text.count(old)} times")
        eq[part] = text.replace(old, new) if isinstance(eq[part], str) else json.loads(text.replace(old, new))
    elif kind == "functions":
        fn = next(f for f in model["functions"] if f["name"] == key)
        if fn["expr"].count(old) != 1:
            raise SystemExit(f"edit {where}: {old!r} occurs {fn['expr'].count(old)} times")
        fn["expr"] = fn["expr"].replace(old, new)
    else:
        raise SystemExit(f"unknown edit place {where}")
    return model


def compile_candidate(co, model, log):
    dst = co / "scripts" / "model_development" / "codegen" / "models" / "candidate.json"
    model = dict(model, name="candidate")
    dst.write_text(json.dumps(model, indent=1) + "\n")
    with open(log, "w") as f:
        p = subprocess.run([str(co / "venv_workflows" / "bin" / "python"), "scripts/model_development/codegen/codegen.py",
                            str(dst), "--out", "src/generated/", "--strict-units"], cwd=co, stdout=f,
                           stderr=subprocess.STDOUT)
        if p.returncode:
            return False
        p = subprocess.run(["make"], cwd=co, stdout=f, stderr=subprocess.STDOUT, env=dict(os.environ))
    return p.returncode == 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    ap.add_argument("--only", help="comma-separated test ids to calibrate")
    ap.add_argument("--plan", help="JSON file with a plan in the same form as PLAN")
    ap.add_argument("--tests", default=str(DEFAULT_TESTS))
    ap.add_argument("--checkout", default=str(DEFAULT_CHECKOUT))
    a = ap.parse_args(argv)
    plan = json.loads(Path(a.plan).read_text()) if a.plan else PLAN
    only = set(a.only.split(",")) if a.only else None
    co = Path(a.checkout).resolve()
    out = ROOT / "runs" / "model-development" / "calibration" / time.strftime("%Y%m%d-%H%M%S")
    out.mkdir(parents=True)
    rows = []
    for entry in plan:
        tests = [t for t in entry["tests"] if not only or t in only]
        if not tests:
            continue
        model = json.loads((co / "scripts" / "model_development" / "codegen" / "models" / entry["model"]).read_text())
        if entry["edit"]:
            model = apply_edit(model, entry["edit"])
        edir = out / entry["label"]
        edir.mkdir()
        if not compile_candidate(co, model, edir / "build.log"):
            rows.append({"label": entry["label"], "test": None, "expect": entry["expect"], "outcome": "build failed",
                         "matched": False})
            print(f"{entry['label']}: build failed (see {edir / 'build.log'})")
            continue
        for t in tests:
            p = subprocess.run([str(ROOT / "venv_workflows" / "bin" / "python"), str(HERE / "run_test.py"), "--tests",
                                a.tests, "--id", t, "--project", str(co), "--out", str(edir), "--draft"],
                               cwd=ROOT, capture_output=True, text=True)
            try:
                res = json.loads(Path(json.loads(p.stdout.strip().splitlines()[-1])["result"]).read_text())
            except (ValueError, IndexError, KeyError, OSError) as e:
                res = {"pass": False, "error": f"no result: {e}: {p.stderr.strip()[-300:]}"}
            chk = res.get("check") or {}
            # A setup crash, a run that never produced a check, or a check that crashed is an error, never a catch
            # (blind review, 2026-11-23: the first pass counted setup crashes as caught planted errors).
            if res.get("pass"):
                outcome = "pass"
            elif res.get("error") or not chk or chk.get("error") or res.get("timed_out"):
                outcome = "error"
            else:
                outcome = "fail"
            matched = outcome == entry["expect"]
            rows.append({"label": entry["label"], "edit": entry["edit"], "test": t, "expect": entry["expect"],
                         "outcome": outcome, "matched": matched, "check": res.get("check"),
                         "run_folder": res.get("run_folder"), "error": res.get("error"),
                         "wall_seconds": res.get("wall_seconds")})
            print(f"{entry['label']:<22} {t:<12} expect {entry['expect']:<4} got {outcome:<4} "
                  f"{'OK' if matched else 'MISMATCH'}")
            (out / "calibration.json").write_text(json.dumps(rows, indent=1, default=str) + "\n")
    bad = [r for r in rows if not r["matched"]]
    print(f"{len(rows) - len(bad)} of {len(rows)} outcomes as expected; results in {out}")
    return 0 if not bad else 1


if __name__ == "__main__":
    sys.exit(main())
