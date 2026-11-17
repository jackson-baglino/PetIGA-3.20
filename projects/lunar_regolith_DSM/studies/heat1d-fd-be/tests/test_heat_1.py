#!/usr/bin/env python3
"""heat-1: MMS spatial order 2 (spec.md Layer 1, heat-1; M4-3 consistency O(h^2); M4-9).

Case: C1 parameters, params['mms'] = {A: 0.5, B: 0.25}, dt = 1e-5 (dtau = 1e-5), t_end = 0.5, N = 16 and 32.
Measured: e_N = max over all N+1 nodes of |T/T0 - theta'_m(x/L, tau_end)|; order p = log2(e_16/e_32).
Expected: p = 2 (O(h^2) truncation, smooth compatible MMS); e_16, e_32 equal the spec's scratch values
5.2340e-4 and 1.3016e-4 (spec.md table "Expected orders").
Run: <python> test_heat_1.py [--project <checkout>]
"""
import argparse
import importlib
import json
import math
import os
import sys
import traceback
from pathlib import Path

import numpy as np

TEST_ID = "heat-1"
CLAIM = "MMS: spatial order 2 at fixed small dtau (N = 16 -> 32, dtau = 1e-5, tau_end = 0.5)"
C1 = {"L": 1.0, "k": 1.0, "rho": 1.0, "cp": 1.0, "q": 1.0, "T0": 1.0}
A, B = 0.5, 0.25
DT, T_END = 1e-5, 0.5
NS = (16, 32)
SPEC_ERR = {16: 5.2340e-4, 32: 1.3016e-4}
TOL_ORDER = 0.1
TOL_MAG = 0.02  # relative


def theta_m(xi, tau):
    return 1 + A * np.sin(np.pi * xi) * (1 - np.exp(-tau)) + B * xi * (1 - xi) * np.sin(2 * np.pi * tau)


def body(mod, claim):
    params = dict(C1, mms={"A": A, "B": B})
    errs = {}
    for n in NS:
        x, T = (np.asarray(a, float) for a in mod.solve(n, DT, T_END, params))
        claim(f"N={n}: x_j = L j/N at N+1 nodes", x.shape == (n + 1,) and np.allclose(x, np.arange(n + 1) / n, rtol=0, atol=1e-15))
        errs[n] = float(np.max(np.abs(T / C1["T0"] - theta_m(x / C1["L"], T_END))))
        claim(f"N={n}: error within {TOL_MAG:.0%} of the spec value {SPEC_ERR[n]:.4e}",
              abs(errs[n] / SPEC_ERR[n] - 1) <= TOL_MAG, error=errs[n])
    p = math.log2(errs[NS[0]] / errs[NS[1]])
    claim("observed spatial order |p - 2| <= 0.1", abs(p - 2) <= TOL_ORDER, p=p, errors=errs)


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
