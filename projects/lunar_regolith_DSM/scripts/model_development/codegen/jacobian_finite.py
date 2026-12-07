#!/usr/bin/env python3
"""Check that a model's generated Jacobian is finite at the states a run contains, not only at the random interior
states of the solver's self-test (2026-11-29: run 3's model passed the self-test yet gave NaN in every grain).

    venv_workflows/bin/python scripts/model_development/codegen/jacobian_finite.py MODEL.json \\
        [--set name=value ...]

Evaluates every function, chain-rule derivative and Jacobian entry (jacobian_chain_terms, the expressions the C
code computes) at each combination of: every field at the ends of its bounds (or of its test range when it has
none) and at their midpoint; every gradient zero or of size (field range)/h; the geometry field 0, 1/2 and 1.
Params without a value (run conditions, resolution lengths) come from --set. Prints the states with a non-finite
entry and the first definition that fails; exit 1 if any.
"""
import argparse
import itertools
import json
import sys
from pathlib import Path

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import codegen as C  # noqa: E402


def evaluate(defs, s):
    """Values of the definitions in order; (values, None) or (None, name of the first non-finite one)."""
    out = dict(s)
    for sym, e in defs:
        x = sp.sympify(e).xreplace(out)
        x = x.replace(lambda y: isinstance(y, sp.Heaviside), lambda y: sp.Rational(1, 2) if y.args[0] == 0 else y)
        x = x.evalf()
        if not x.is_finite:
            return None, sym
        out[sym] = x
    return out, None


def main(argv=None):
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    ap.add_argument("model")
    ap.add_argument("--set", action="append", default=[], metavar="NAME=VALUE")
    a = ap.parse_args(argv)
    M = C.Model(json.loads(Path(a.model).read_text()))
    given = {k: float(v) for k, v in (x.split("=", 1) for x in a.set)}
    s = {}
    for k, p in enumerate(M.data["params"]):
        v = given.get(p["name"], p.get("value"))
        if v is None:
            raise SystemExit(f"param {p['name']} has no value: give it with --set {p['name']}=...")
        s[M.p[k]] = sp.Float(v)
    h = given.get("h_m", 1e-6)
    fdefs, ddefs, terms = C.jacobian_chain_terms(M)
    names = {f: fd["name"] for (f, _), fd in zip(M.fsym, M.data.get("functions", []))}
    levels = []
    for i in range(len(M.fields)):
        lo, hi = M.lo[i], M.hi[i]
        if not (lo.is_finite and hi.is_finite):
            lo, hi = M.test_lo[i], M.test_hi[i]
        lo, hi = float(sp.sympify(lo).xreplace(s)), float(sp.sympify(hi).xreplace(s))
        levels.append(((lo, (lo + hi) / 2, hi), (hi - lo) / h))
    failures, n = [], 0
    for vals in itertools.product(*[lv[0] for lv in levels]):
        for grad_on in itertools.product((0, 1), repeat=len(M.fields)):
            for g in (0.0, 0.5, 1.0):
                n += 1
                st = dict(s)
                for i, v in enumerate(vals):
                    st[M.u[i]] = sp.Float(v)
                    st[M.ut[i]] = sp.Float(0)
                    for m in range(3):
                        st[M.g[i][m]] = sp.Float(levels[i][1] if (grad_on[i] and m == 0) else 0.0)
                for k in range(len(M.aux)):
                    st[M.a[k]] = sp.Float(g)
                    for m in range(3):
                        st[M.ga[k][m]] = sp.Float(0)
                for m in range(3):
                    st[M.X[m]] = sp.Float(0)
                st[M.t] = sp.Float(0)
                _, bad = evaluate(fdefs + ddefs + [(sp.Symbol(o), e) for o, e in terms], st)
                if bad is not None:
                    failures.append((vals, grad_on, g, names.get(bad, str(bad))))
    for vals, grad_on, g, bad in failures[:12]:
        print(f"non-finite: fields {dict(zip(M.fields, vals))} gradients on {grad_on} geometry {g}: first at {bad}")
    print(json.dumps({"model": M.name, "states": n, "non_finite": len(failures)}))
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
