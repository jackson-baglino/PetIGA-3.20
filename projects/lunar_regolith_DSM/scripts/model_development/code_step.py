#!/usr/bin/env python3
"""The full run's code step: model.json -> generated C -> build -> Jacobian self-test (plan of 2026-11-23).

    venv_workflows/bin/python scripts/model_development/code_step.py --model <model.json> --out <step folder>
        [--checkout <build checkout>] [--tests <locked tests.json>] [--jac-id JAC]

No agent writes C. The model file is copied into the build checkout (a worktree of feat/codegen, default
.claude/worktrees/fullrun-code) under the fixed name `candidate`, so every locked test refers to the same model
name whatever model the run chose. Then:
 1. codegen.py --strict-units writes src/generated/gen_candidate.c and its contract module;
 2. make builds the solver in the checkout;
 3. the locked Jacobian test (default id JAC) runs through run_test.sh: the generated Jacobian against central
    finite differences in U, U_t and both. A model's run conditions and resolution lengths (no value in the file)
    are set for it through PETSC_OPTIONS (-gen_<name>), recorded in code.json.
Writes <out>/code.json with "pass", the step results and the hashes; prints counts only.
"""
import argparse
import hashlib
import json
import os
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GITROOT = ROOT.parents[1]
DEFAULT_CHECKOUT = GITROOT / ".claude" / "worktrees" / "fullrun-code" / "projects" / "lunar_regolith_DSM"
DEFAULT_TESTS = ROOT / "studies" / "full_run" / "tests" / "tests.json"
NAME = "candidate"
# Values for the run conditions and resolution lengths (2026-11-25: they have no value in the model file) in the
# Jacobian self-test, which needs a state, not physics: an off-axis contact angle so cos(theta) terms do not vanish.
JAC_CONDITIONS = {"alpha_c": 1e-2, "theta": 1.2}
JAC_TEMP0 = -20.0


def run_time_options(model):
    """'-gen_<name> <value>' for every condition and resolution length of the model (empty for older models)."""
    import sympy as sp
    par = {p["name"]: float(p["value"]) for p in model.get("params", []) if "value" in p}
    par.update({p["name"]: JAC_TEMP0 for p in model.get("params", []) if p.get("from") == "temp0"})
    opts = {}
    for p in model.get("params", []):
        if "condition" in p:
            opts[p["name"]] = par[p["name"]] = JAC_CONDITIONS[p["condition"]]
    for p in model.get("params", []):
        if "resolution" in p:
            e = sp.sympify(str(p["resolution"]["choice"]), locals={k: sp.Symbol(k) for k in par})
            opts[p["name"]] = float(e.subs({sp.Symbol(k): v for k, v in par.items()}))
    return " ".join(f"-gen_{k} {v!r}" for k, v in opts.items())


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def run(cmd, cwd, log, timeout, env=None):
    t0 = time.time()
    try:
        p = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, timeout=timeout, env=env)
        code, text = p.returncode, p.stdout + "\n--- stderr\n" + p.stderr
    except subprocess.TimeoutExpired:
        code, text = None, f"timeout after {timeout} s"
    Path(log).write_text(f"$ {' '.join(map(str, cmd))}\n{text}\n")
    return code, text, round(time.time() - t0, 1)


def main(argv=None):
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    ap.add_argument("--model", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--checkout", default=str(DEFAULT_CHECKOUT))
    ap.add_argument("--tests", default=str(DEFAULT_TESTS))
    ap.add_argument("--jac-id", default="JAC")
    a = ap.parse_args(argv)
    out = Path(a.out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    co = Path(a.checkout).resolve()
    rec = {"model": str(a.model), "model_sha256": sha(a.model), "checkout": str(co), "steps": {}, "pass": False}

    def finish(details):
        rec["details"] = details
        (out / "code.json").write_text(json.dumps(rec, indent=1) + "\n")
        print(json.dumps({"pass": rec["pass"], "details": details}))
        return 0 if rec["pass"] else 1

    model = json.loads(Path(a.model).read_text())
    model["name"] = NAME
    dst = co / "scripts" / "model_development" / "codegen" / "models" / f"{NAME}.json"
    dst.write_text(json.dumps(model, indent=1) + "\n")
    py_wf = co / "venv_workflows" / "bin" / "python"
    code, text, secs = run([str(py_wf), "scripts/model_development/codegen/codegen.py", str(dst), "--out",
                            "src/generated/", "--strict-units"], co, out / "codegen.log", 600)
    rec["steps"]["codegen"] = {"exit": code, "seconds": secs}
    if code != 0:
        return finish("codegen refused the model: " + " ".join(text.strip().splitlines()[-4:])[:600])
    rec["generated_sha256"] = sha(co / "src" / "generated" / f"gen_{NAME}.c")
    code, text, secs = run(["make"], co, out / "make.log", 1800, env=dict(os.environ))
    rec["steps"]["build"] = {"exit": code, "seconds": secs}
    if code != 0:
        errs = [ln for ln in text.splitlines() if "error" in ln.lower()][:6]
        return finish("the build failed: " + " | ".join(errs)[:800])
    try:
        petsc_options = run_time_options(model)
    except (KeyError, ValueError, TypeError) as e:
        return finish(f"cannot set the model's run conditions and resolution lengths for the Jacobian test: {e}")
    rec["petsc_options"] = petsc_options
    env = dict(os.environ)
    if petsc_options:
        env["PETSC_OPTIONS"] = (env.get("PETSC_OPTIONS", "") + " " + petsc_options).strip()
    code, text, secs = run([str(ROOT / "venv_workflows" / "bin" / "python"), str(ROOT / "scripts" /
                            "model_development" / "run_test.py"), "--tests", a.tests, "--id", a.jac_id,
                            "--project", str(co), "--out", str(out / "tests")], ROOT, out / "jacobian.log", 2400,
                           env=env)
    rec["steps"]["jacobian"] = {"exit": code, "seconds": secs}
    try:
        summary = json.loads(text.split("--- stderr")[0].strip().splitlines()[-1])
        result = json.loads(Path(summary["result"]).read_text())
    except (ValueError, IndexError, KeyError, OSError) as e:
        return finish(f"the Jacobian test gave no result: {e}; see jacobian.log")
    rec["jacobian"] = result.get("check")
    rec["pass"] = bool(result.get("pass"))
    worst = max(((result.get("check") or {}).get("jacobian") or {"none": None}).items(),
                key=lambda kv: kv[1] or 0)
    return finish(f"Jacobian test {'passed' if rec['pass'] else 'FAILED'}; worst {worst[0]} = {worst[1]}")


if __name__ == "__main__":
    sys.exit(main())
