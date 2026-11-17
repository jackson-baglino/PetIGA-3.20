#!/usr/bin/env python3
"""heat-4: at tau_end = 1 with the reference discretization, T is close to S44 (decision D-d).

Case: C1, N = 64, dt = 1e-3, t_end = 1 (reference discretization, G:Selection).
Measured: d = max_j |theta_j - theta_s(xi_j)|, theta = (T/T0 - 1)/Q, theta_s = xi(1 - xi)/2 (S43/S44).
Expected:
  - d <= 2e-5 (D-d: the tolerance must be looser than 1e-5 in theta);
  - d equals the fully discrete floor 7.0172e-6 (spec.md, "For the M5 tests") within 1 %: the remaining
    mode-1 amplitude b_1 (1 + lambda_1 dtau)^(-1000); this pins the decay rate, not only "close enough";
  - theta <= theta_s at every node (approach from below, D4).
Run: <python> test_heat_4.py [--project <checkout>]
"""
import argparse
import importlib
import json
import os
import sys
import traceback
from pathlib import Path

import numpy as np

TEST_ID = "heat-4"
CLAIM = "tau_end = 1, N = 64, dtau = 1e-3: max|theta - theta_s| <= 2e-5 and equals the discrete floor 7.0172e-6 within 1 %"
C1 = {"L": 1.0, "k": 1.0, "rho": 1.0, "cp": 1.0, "q": 1.0, "T0": 1.0}
TOL_ABS = 2e-5
FLOOR = 7.0172e-6
TOL_FLOOR = 0.01


def body(mod, claim):
    Q = 1.0
    x, T = (np.asarray(a, float) for a in mod.solve(64, 1e-3, 1.0, C1))
    xi = x / C1["L"]
    theta = (T / C1["T0"] - 1) / Q
    ths = xi * (1 - xi) / 2
    d = float(np.max(np.abs(theta - ths)))
    claim("max|theta - theta_s| <= 2e-5 (D-d)", d <= TOL_ABS, d=d)
    claim("max|theta - theta_s| equals the discrete floor 7.0172e-6 within 1 %", abs(d / FLOOR - 1) <= TOL_FLOOR, d=d,
          ratio=d / FLOOR)
    claim("theta <= theta_s at every node", bool(np.all(theta <= ths + 1e-14)), max_excess=float(np.max(theta - ths)))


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
