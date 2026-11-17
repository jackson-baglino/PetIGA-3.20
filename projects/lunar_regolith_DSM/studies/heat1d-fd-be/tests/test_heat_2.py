#!/usr/bin/env python3
"""heat-2: MMS temporal order 1 (spec.md Layer 1, heat-2; M4-4 local error O(dtau); M4-9).

Case: C1 parameters, params['mms'] = {A: 0.5, B: 0.25}, N = 256, dt = 1e-2, 5e-3, 2.5e-3, t_end = 0.5.
Measured: e = max over nodes of |T/T0 - theta'_m(x/L, tau_end)|; orders p = log2(e(dt)/e(dt/2)).
Expected: p = 1 (backward Euler); e(1e-2) and e(5e-3) equal the spec's scratch values 7.5869e-4 and
3.7746e-4. The magnitude claim is what catches a forcing evaluated at tau^n instead of tau^{n+1}: that
scheme is also first order, so the order alone cannot see it.
Run: <python> test_heat_2.py [--project <checkout>]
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

TEST_ID = "heat-2"
CLAIM = "MMS: temporal order 1 at fixed fine N (N = 256, dtau = 1e-2 -> 5e-3 -> 2.5e-3, tau_end = 0.5)"
C1 = {"L": 1.0, "k": 1.0, "rho": 1.0, "cp": 1.0, "q": 1.0, "T0": 1.0}
A, B = 0.5, 0.25
N, T_END = 256, 0.5
DTS = (1e-2, 5e-3, 2.5e-3)
SPEC_ERR = {1e-2: 7.5869e-4, 5e-3: 3.7746e-4}
TOL_ORDER = 0.1
TOL_MAG = 0.02


def theta_m(xi, tau):
    return 1 + A * np.sin(np.pi * xi) * (1 - np.exp(-tau)) + B * xi * (1 - xi) * np.sin(2 * np.pi * tau)


def body(mod, claim):
    params = dict(C1, mms={"A": A, "B": B})
    errs = {}
    for dt in DTS:
        x, T = (np.asarray(a, float) for a in mod.solve(N, dt, T_END, params))
        errs[dt] = float(np.max(np.abs(T / C1["T0"] - theta_m(x / C1["L"], T_END))))
        if dt in SPEC_ERR:
            claim(f"dt={dt:g}: error within {TOL_MAG:.0%} of the spec value {SPEC_ERR[dt]:.4e}",
                  abs(errs[dt] / SPEC_ERR[dt] - 1) <= TOL_MAG, error=errs[dt])
    for d1, d2 in zip(DTS[:-1], DTS[1:]):
        p = math.log2(errs[d1] / errs[d2])
        claim(f"order dt={d1:g} -> {d2:g}: |p - 1| <= 0.1", abs(p - 1) <= TOL_ORDER, p=p)
    claim("errors recorded", True, errors={str(k): v for k, v in errs.items()})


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
