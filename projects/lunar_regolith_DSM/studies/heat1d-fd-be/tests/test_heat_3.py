#!/usr/bin/env python3
"""heat-3: the direct steady solve equals the parabola S44 at the nodes, to roundoff (M4-5, D1, D2).

Case: C1 parameters, solve_steady(n, params) for n = 8, 63, 64; also with params['mms'] on (M4-5 sets f = 0).
Measured: max_j |T_j/T0 - (1 + Q xi_j (1 - xi_j)/2)|; x_j - L j/n; end values.
Run: <python> test_heat_3.py [--project <checkout>]
"""
import argparse
import importlib
import json
import os
import sys
import traceback
from pathlib import Path

import numpy as np

TEST_ID = "heat-3"
CLAIM = "solve_steady reproduces theta'_s = 1 + Q xi(1 - xi)/2 at every node to roundoff (C1)"
C1 = {"L": 1.0, "k": 1.0, "rho": 1.0, "cp": 1.0, "q": 1.0, "T0": 1.0}
TOL = 1e-11


def body(mod, claim):
    Q = 1.0
    for n in (8, 63, 64):
        x, T = (np.asarray(a, float) for a in mod.solve_steady(n, C1))
        xi = np.arange(n + 1) / n
        claim(f"n={n}: x_j = L j/n at n+1 nodes", x.shape == (n + 1,) and float(np.max(np.abs(x - xi))) <= 1e-15)
        err = float(np.max(np.abs(T / C1["T0"] - (1 + Q * xi * (1 - xi) / 2))))
        claim(f"n={n}: max |theta' - theta'_s| <= {TOL:g}", err <= TOL, max_abs_err=err)
        claim(f"n={n}: end values are exactly T0", T[0] == C1["T0"] and T[-1] == C1["T0"], ends=[T[0], T[-1]])
    n = 64
    _, T0 = mod.solve_steady(n, C1)
    _, T1 = mod.solve_steady(n, dict(C1, mms={"A": 0.5, "B": 0.25}))
    d = float(np.max(np.abs(np.asarray(T0, float) - np.asarray(T1, float))))
    claim("the MMS option does not change the steady solve (f = 0 in M4-5)", d <= 1e-14, max_abs_diff=d)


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
