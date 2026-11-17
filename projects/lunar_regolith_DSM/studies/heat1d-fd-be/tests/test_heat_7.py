#!/usr/bin/env python3
"""heat-7: non-unit parameters reproduce S44 with the direct steady solve; _scales returns the right scales.

Case: P = {L: 2, k: 3, rho: 5, cp: 7, q: 11, T0: 13}, so kappa = 3/35, Q = 44/39, t_c = 140/3, kT0/L^2 = 39/4.
solve_steady(n, P) for n = 64 and 9.
Expected: x_j = L j/n; T_j = T0 + q x_j (L - x_j)/(2k) (S44) to roundoff; _scales(P) = (kappa, Q, t_c, kT0/L^2)
(spec.md, Auxiliary functions, in that order). In C1 every factor is 1, so only this test sees a scaling error.
Run: <python> test_heat_7.py [--project <checkout>]
"""
import argparse
import importlib
import json
import os
import sys
import traceback
from pathlib import Path

import numpy as np

TEST_ID = "heat-7"
CLAIM = "P parameters: solve_steady gives T = T0 + q x(L - x)/(2k) at the nodes; _scales(P) = (3/35, 44/39, 140/3, 39/4)"
P = {"L": 2.0, "k": 3.0, "rho": 5.0, "cp": 7.0, "q": 11.0, "T0": 13.0}
TOL = 1e-11  # relative to T0


def body(mod, claim):
    L, k, q, T0 = P["L"], P["k"], P["q"], P["T0"]
    for n in (64, 9):
        x, T = (np.asarray(a, float) for a in mod.solve_steady(n, P))
        xe = L * np.arange(n + 1) / n
        claim(f"n={n}: x_j = L j/n", x.shape == (n + 1,) and float(np.max(np.abs(x - xe))) <= 1e-14 * L)
        Te = T0 + q * xe * (L - xe) / (2 * k)
        e = float(np.max(np.abs(T - Te)) / T0)
        claim(f"n={n}: T = S44 at every node", e <= TOL, max_rel_err=e, T_mid=float(T[n // 2]), Te_mid=float(Te[n // 2]))
    s = [float(v) for v in tuple(mod._scales(P))[:4]]
    exp = [3 / 35, 44 / 39, 140 / 3, 39 / 4]
    e = max(abs(a / b - 1) for a, b in zip(s, exp))
    claim("_scales(P) = (kappa, Q, t_c, k T0/L^2)", e <= 1e-14, got=s, expected=exp)


def _js(o):
    return o.tolist() if hasattr(o, "tolist") else str(o)


def load(project):
    sys.path.insert(0, str(Path(project).resolve()))
    for k in [k for k in sys.modules if k == "toy" or k.startswith("toy.")]:
        del sys.modules[k]
    return importlib.import_module("toy.heat1d")


def main():
    ap = argparse.ArgumentParser(description=CLAIM)
    ap.add_argument("--project", default=os.getcwd())
    a = ap.parse_args()
    out = []

    def claim(name, ok, **details):
        rec = {"check": TEST_ID, "claim": name, "pass": bool(ok), "details": details}
        out.append(rec)
        print(json.dumps(rec, default=_js), flush=True)

    print(json.dumps({"check": TEST_ID, "used": {"project": str(Path(a.project).resolve()),
                                                 "numpy": np.__version__}}))
    try:
        mod = load(a.project)
        print(json.dumps({"check": TEST_ID, "used": {"module_file": getattr(mod, "__file__", None)}}))
        body(mod, claim)
    except Exception as e:  # a missing module or function is a failure, not a crash
        claim("test ran without an exception", False, error=repr(e), tb=traceback.format_exc()[-1500:])
    ok = bool(out) and all(r["pass"] for r in out)
    print(json.dumps({"check": TEST_ID, "claim": CLAIM, "pass": ok,
                      "details": {"n_claims": len(out), "failed": [r["claim"] for r in out if not r["pass"]]}}))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
