#!/usr/bin/env python3
"""Grader for a run-time `model` step: model.json. Never shown to the agent. Needs no answer key.

Checks:
- the real code generator (the run's build checkout) accepts the file with --strict-units: schema, the
  whitelisted parser, every name declared, units of every term in every equation, the F0 - div(F1) form;
- the generated contract module round-trips: field values -> contract -> field values returns the same values at
  random states drawn from each field's test_range;
- volume fractions are consistent: ice_fraction + gas_fraction = psi (grain fraction 1 - psi), each in [0, 1];
- the agent's check functions rerun without error (sandboxed, offline).
The generator runs in a macOS sandbox with no network that may write only to a temporary folder, because the
file was written by an agent that read untrusted paper text.
Not checked here (listed in the run report): that the equations are physically right; the acceptance tests and
the user's sign-off decide that.
"""
import importlib.util
import re
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import common  # noqa: E402

PROJECT = HERE.parents[6]
CHECKOUT = PROJECT.parents[1] / ".claude" / "worktrees" / "fullrun-code" / "projects" / "lunar_regolith_DSM"


def sandboxed(cmd, cwd, writable):
    prof = ("(version 1)(allow default)(deny network*)(deny file-write*)"
            f'(allow file-write* (subpath "{Path(writable).resolve()}") (subpath "/private/tmp")'
            ' (subpath "/private/var/folders") (literal "/dev/null"))')
    return subprocess.run(["sandbox-exec", "-p", prof, *cmd], cwd=cwd, capture_output=True, text=True, timeout=600)


def main(argv):
    answer, _task, _run_dir, ws = common.load(argv)
    checks = []
    mfile = ws / "model.json"
    try:
        model = json.loads(mfile.read_text())
    except (OSError, ValueError) as e:
        return common.emit("model", False, f"model.json unreadable: {e}")
    names = [f.get("name") for f in model.get("fields", [])]
    checks.append({"check": "fields include T and rho_v (the tests fix them by name)",
                   "pass": "T" in names and "rho_v" in names, "details": names})
    bad = unsourced_numbers(model, ws / "inputs" / "parameters.json")
    checks.append({"check": "every physical number is a value from parameters.json", "pass": not bad,
                   "details": bad[:12] or "ok"})
    bad = underived_width_quantities(model, ws / "inputs")
    checks.append({"check": "every quantity that depends on eps is named in a derivation step given as input",
                   "pass": not bad, "details": bad[:8] or "ok"})
    bad = solver_reads(model, ws / "inputs" / "parameters.json")
    checks.append({"check": "the interface width eps is read from the solver; 'from' names only " +
                   ", ".join(FROM_ALLOWED), "pass": not bad, "details": bad[:8] or "ok"})
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        m = dict(model, name="graded")
        (tmp / "graded.json").write_text(json.dumps(m))
        gen = tmp / "generated"
        gen.mkdir()
        p = sandboxed([str(PROJECT / "venv_workflows" / "bin" / "python"), "-I",
                       str(CHECKOUT / "scripts" / "model_development" / "codegen" / "codegen.py"),
                       str(tmp / "graded.json"), "--out", str(gen), "--strict-units"], CHECKOUT, tmp)
        ok = p.returncode == 0
        checks.append({"check": "code generator accepts it (schema, names, units, form)", "pass": ok,
                       "details": "ok" if ok else (p.stdout + p.stderr).strip()[-900:]})
        contract_py = gen / "gen_graded_contract.py"
        if ok and contract_py.exists():
            shutil.copyfile(contract_py, tmp / "contract_mod.py")
            spec = importlib.util.spec_from_file_location("contract_mod", tmp / "contract_mod.py")
            mod = importlib.util.module_from_spec(spec)
            try:
                spec.loader.exec_module(mod)
                rng = np.random.default_rng(7)
                # solver-side params get placeholders (temp0 = -20 C); the model's own params keep their values, so
                # a test_range such as 9/10*rho_vs can be evaluated (found in the first full run, step S019)
                par = {k: (v if v is not None else (-20.0 if k == "temp0" else 1.0))
                       for k, v in mod.PARAM_DEFAULT.items()}
                worst_rt, worst_vol, bad_range = 0.0, 0.0, []
                for f in model["fields"]:
                    if not f.get("test_range"):
                        bad_range.append(f["name"])
                for _ in range(20):
                    u = {}
                    for f in model["fields"]:
                        lo, hi = f.get("test_range") or [0.1, 0.9]
                        lo = eval_num(lo, par)
                        hi = eval_num(hi, par)
                        u[f["name"]] = rng.uniform(lo, hi)
                    psi = rng.uniform(0.0, 1.0) if rng.random() < 0.5 else 1.0
                    c = mod.to_contract(u, {"psi": psi}, par)
                    back = mod.from_contract(c, {"psi": psi}, par)
                    for k in u:
                        worst_rt = max(worst_rt, abs(float(back[k]) - u[k]) / max(abs(u[k]), 1e-30))
                    worst_vol = max(worst_vol, abs(float(c["ice_fraction"]) + float(c["gas_fraction"]) - psi))
                    for k in ("ice_fraction", "gas_fraction"):
                        if not -1e-12 <= float(c[k]) <= 1 + 1e-12:
                            bad_range.append(f"{k}={float(c[k]):.3g}")
                checks.append({"check": "contract round trip", "pass": worst_rt < 1e-9,
                               "details": f"worst relative error {worst_rt:.2e} over 20 random states"})
                checks.append({"check": "ice + gas = psi", "pass": worst_vol < 1e-9,
                               "details": f"worst |ice + gas - psi| = {worst_vol:.2e}"})
                checks.append({"check": "fractions in [0, 1]; every field has a test_range", "pass": not bad_range,
                               "details": sorted(set(bad_range))[:8] or "ok"})
                # Inside a grain (psi = 0) and at its edge the maps must stay finite: the tests write initial states
                # there. The first full run's map phi = ice_fraction/psi gave NaN at psi = 0 and crashed five
                # layered tests in setup, which this grader (psi drawn from (0, 1]) had never tried.
                nonfinite = []
                with np.errstate(all="ignore"):
                    for psi in (0.0, 1e-12, 1e-6, 1e-3):
                        for ice_share in (0.0, 0.5, 1.0):
                            c = {"ice_fraction": psi * ice_share, "gas_fraction": psi * (1 - ice_share)}
                            for f in model["fields"]:
                                if f["name"] in ("T", "rho_v"):
                                    lo, hi = f.get("test_range") or [0.1, 0.9]
                                    c[f["name"]] = 0.5 * (eval_num(lo, par) + eval_num(hi, par))
                            try:
                                back = mod.from_contract(c, {"psi": psi}, par)
                                ok = all(np.isfinite(float(v)) for v in back.values())
                            except Exception as e:  # noqa: BLE001
                                ok, back = False, {"error": f"{type(e).__name__}: {e}"}
                            if not ok:
                                nonfinite.append(f"psi={psi:g}, ice share {ice_share:g}: {back}")
                checks.append({"check": "contract maps finite inside and at the edge of a grain (psi = 0, 1e-12, "
                               "1e-6, 1e-3)", "pass": not nonfinite,
                               "details": ("; ".join(nonfinite)[:500] + " -- a field with no meaning inside a grain "
                                           "may state its value there with 'grain_value' (model_format.schema.json)")
                               if nonfinite else "ok"})
            except Exception as e:  # noqa: BLE001 - any failure of the agent's maps is a failed check
                checks.append({"check": "contract round trip", "pass": False, "details": f"{type(e).__name__}: {e}"})
    n_ok, n, rows = common.step_checks(answer, ws)
    checks.append({"check": "check functions rerun", "pass": n_ok >= 1 and all(r.get("rerun_ok", True) for r in rows),
                   "details": f"{n_ok} of {n} steps; {rows}"[:1200]})
    return common.emit("model", all(c["pass"] for c in checks), {"fields": [f.get("name") for f in model.get(
        "fields", [])]}, checks)


NUM = __import__("re").compile(r"(?<![A-Za-z_0-9.])(\d+\.?\d*(?:[eE][-+]?\d+)?|\.\d+(?:[eE][-+]?\d+)?)")


def simple(v):
    """An integer or a simple fraction up to 12 in size (1/2, 1/3, 3/4, 5/6, ...): structure, not physics."""
    return abs(v) <= 12 and abs(v * 12 - round(v * 12)) < 1e-9


FROM_ALLOWED = ("eps", "temp0", "phase_lo", "phase_hi")
NAME = re.compile(r"[A-Za-z][A-Za-z0-9_]*")


def underived_width_quantities(model, inputs):
    """Model functions whose value depends on eps (directly or through other functions) and whose name appears in
    no derivation answer given as input (added 2026-11-24). The phase-field parameters (relaxation time, coupling,
    mobility) are no longer in parameters.json: each must come from a graded derivation step, under the same
    name, so that the user can trace it."""
    derived = set()
    for f in sorted(Path(inputs).glob("*answer.json")):
        try:
            a = json.loads(f.read_text())
        except (OSError, ValueError):
            continue
        derived |= {str(s.get("name", "")).split("(")[0].strip() for s in a.get("symbols") or []}
        derived |= set(NAME.findall(str(a.get("result_expr", ""))))
    funcs = {f.get("name"): str(f.get("expr", "")) for f in model.get("functions", [])}
    eps_names = {p["name"] for p in model.get("params", []) if p.get("from") == "eps"}
    depends = set(eps_names)
    changed = True
    while changed:
        changed = False
        for name, expr in funcs.items():
            if name not in depends and set(NAME.findall(expr)) & depends:
                depends.add(name)
                changed = True
    return [f"functions.{n}: depends on eps but is not named in any input derivation"
            for n in sorted(depends - eps_names) if n in funcs and n not in derived]


def solver_reads(model, params_file):
    """Problems with the model's solver-read parameters (added 2026-11-24).
    - eps must be read from the solver ("from": "eps"), never typed as a value: the tests change eps (F1, F1_half),
      and a model whose eps is fixed would simply run at the old width.
    - 'from' may name only eps, the run temperature and the phase-field bounds: reading the current code's own
      parameters (mob_sub, alph_sub, ...), which the C code recomputes from eps, would pass any eps test without
      deriving anything (blind review, 2026-11-24)."""
    bad = [f"params.{p.get('name')}: from {p['from']!r} is not allowed" for p in model.get("params", [])
           if "from" in p and p["from"] not in FROM_ALLOWED]
    try:
        eps = float(json.loads(Path(params_file).read_text())["parameters"]["eps"]["value"])
    except (OSError, ValueError, KeyError):
        eps = None
    if eps:
        for p in model.get("params", []):
            if isinstance(p.get("value"), (int, float)) and abs(float(p["value"]) - eps) <= 1e-6 * eps:
                bad.append(f"params.{p.get('name')}: the value of eps is typed; read it with \"from\": \"eps\"")
    return bad


def unsourced_numbers(model, params_file):
    """Numbers in equations, functions and params that are neither simple nor a value of parameters.json (within
    1e-6). Every physical number must come from the parameter file, so that no agent can tune a constant to pass
    a test (blind review, 2026-11-23)."""
    try:
        known = [float(p["value"]) for p in json.loads(Path(params_file).read_text())["parameters"].values()
                 if isinstance(p.get("value"), (int, float))]
    except (OSError, ValueError, KeyError):
        known = []

    def ok(v):
        return simple(v) or any(abs(v - k) <= 1e-6 * max(abs(k), 1e-300) for k in known)
    bad = []
    texts = [("functions." + f.get("name", "?"), f.get("expr", "")) for f in model.get("functions", [])]
    for fld, eq in (model.get("equations") or {}).items():
        for part, val in (eq or {}).items():
            texts.append((f"equations.{fld}.{part}", json.dumps(val) if not isinstance(val, str) else val))
    for where, text in texts:
        for tok in NUM.findall(str(text)):
            if not ok(float(tok)):
                bad.append(f"{where}: {tok}")
    for p in model.get("params", []):
        if "value" in p and isinstance(p["value"], (int, float)) and not ok(float(p["value"])):
            bad.append(f"params.{p.get('name')}: {p['value']}")
    return bad


def eval_num(v, par):
    """A test_range end: a number, or a simple expression in the params (e.g. 'temp0 - 1'), evaluated safely."""
    if isinstance(v, (int, float)):
        return float(v)
    import re

    import sympy as sp
    text = str(v)
    names = set(re.findall(r"[A-Za-z_][A-Za-z_0-9]*", text)) - {"e"}
    if not re.fullmatch(r"[A-Za-z0-9_ +\-*/.()]*", text) or "__" in text or names - set(par):
        raise ValueError(f"test_range entry {v!r} is not a number or a simple expression in the solver params")
    e = sp.sympify(text, locals={k: sp.Symbol(k) for k in par})
    return float(e.subs({sp.Symbol(k): val for k, val in par.items()}))


if __name__ == "__main__":
    sys.exit(main(sys.argv))
