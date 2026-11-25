#!/usr/bin/env python3
"""Grader for a run-time `derive` step. Never shown to the agent. Needs no answer key.

Checks:
- the result parses with the shared whitelisted parser (only declared names, numbers and arithmetic);
- units: every term of each equation has the same units (pint), so no sum mixes units;
- the result is not trivially zero;
- the agent's check functions rerun without error, sandboxed and offline (a step counts as checked only then).
What it cannot check: whether the physics is right. The acceptance tests and the user's sign-off do that.
"""
import re
import sys
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parents[1] / "_shared"))
import blind  # noqa: E402
import common  # noqa: E402


def fixed(task):
    out, units = {}, {}
    for s in task["symbols"]:
        name = s["name"].split("(")[0].strip()
        out[name] = blind.KNOWN.get(name) or (sp.Function(name) if "(" in s["name"] else sp.Symbol(name, real=True))
        units[name] = blind.quantity(s["units"])
    return out, units


def as_functions(symbols, text):
    """Declared names used with arguments in the result (T(x, y, z, t)) but declared bare (T) are fields:
    declare them as functions, and say so (a format slip, found in the smoke test of 2026-11-23)."""
    out, fixed_names = [], []
    for s in symbols or []:
        name = str(s.get("name", ""))
        if "(" not in name and re.search(rf"(?<![A-Za-z0-9_]){re.escape(name)}\s*\(", text or ""):
            s = dict(s, name=f"{name}(x, y, z, t)")
            fixed_names.append(name)
        out.append(s)
    return out, fixed_names


def main(argv):
    answer, task, _run_dir, ws = common.load(argv)
    checks = []
    try:
        fx, units = fixed(task)
        symbols, as_fn = as_functions(answer.get("symbols"), answer.get("result_expr"))
        if as_fn:
            checks.append({"check": "names declared bare but used as fields", "pass": True,
                           "details": f"read as functions of (x, y, z, t): {as_fn}"})
        decl = blind.declared(symbols, fx)
        units.update({n: d[1] for n, d in decl.items()})
        expr = blind.parse(answer.get("result_expr"), decl, fx)
        parts = list(expr) if isinstance(expr, (sp.Tuple, tuple)) else [expr]
        checks.append({"check": "parses", "pass": True, "details": f"{len(parts)} equation(s)"})
        for i, e in enumerate(parts, 1):
            try:
                q = blind.dims(sp.expand(e), units)
                checks.append({"check": f"units of equation {i}", "pass": True, "details": f"{q.units:~}"})
            except blind.Reject as r:
                checks.append({"check": f"units of equation {i}", "pass": False, "details": str(r)})
            checks.append({"check": f"equation {i} not zero", "pass": sp.simplify(e) != 0, "details": ""})
    except blind.Reject as r:
        checks.append({"check": "parses", "pass": False, "details": str(r)})
    except KeyError as k:
        checks.append({"check": "parses", "pass": False, "details": f"units missing for {k}"})
    except Exception as e:                          # noqa: BLE001 - any grader-side error is a failed, named check
        checks.append({"check": "units", "pass": False, "details": f"{type(e).__name__}: {str(e)[:300]}"})
    n_ok, n, rows = common.step_checks(answer, ws)
    checks.append({"check": "steps checked by rerun", "pass": n >= 1 and n_ok >= 1 and
                   all(r.get("rerun_ok", True) for r in rows), "details": f"{n_ok} of {n} steps; {rows}"[:1500]})
    ok = all(c["pass"] for c in checks)
    return common.emit("derive", ok, {"equations": len([c for c in checks if c['check'].startswith('units')])},
                       checks)


if __name__ == "__main__":
    sys.exit(main(sys.argv))
