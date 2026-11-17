#!/usr/bin/env python3
"""heat-5: discrete maximum principle for q > 0: 1 <= theta' <= 1 + Q/8 at every node and step (D4).

solve() returns only the final state, so "every step" is sampled: the test calls solve() with
t_end = K dt for K in a list of step counts. Cases:
  - C1, N = 64, dtau = 1e-3, K in {1, 2, 3, 4, 5, 10, 20, 50, 100, 200, 500, 1000, 2000};
  - C1, N = 64, dtau = 0.5 (D4 holds for every dtau), K = 1..10;
  - P (Q = 44/39), N = 64, dtau = 1e-3, K in {1, 3, 10, 100, 1000}.
Also (verifier's addition): theta' is nondecreasing in time at every node. Reason: V^n = U^n - U^{n-1}
solves (I - dtau D_h) V^{n+1} = V^n with V^1 = dtau (I - dtau D_h)^-1 (Q 1) >= 0, and (I - dtau D_h)^-1 >= 0 (D4).
Run: <python> test_heat_5.py [--project <checkout>]
"""
import argparse
import importlib
import json
import os
import sys
import traceback
from pathlib import Path

import numpy as np

TEST_ID = "heat-5"
CLAIM = "q > 0: 1 <= theta' <= 1 + Q/8 at every node and sampled step, and theta' nondecreasing in time"
C1 = {"L": 1.0, "k": 1.0, "rho": 1.0, "cp": 1.0, "q": 1.0, "T0": 1.0}
P = {"L": 2.0, "k": 3.0, "rho": 5.0, "cp": 7.0, "q": 11.0, "T0": 13.0}
SLACK = 1e-13  # roundoff allowance in theta'


def scales(p):
    kappa = p["k"] / (p["rho"] * p["cp"])
    return kappa, p["q"] * p["L"] ** 2 / (p["k"] * p["T0"])


def body(mod, claim):
    cases = (("C1 dtau=1e-3", C1, 1e-3, (1, 2, 3, 4, 5, 10, 20, 50, 100, 200, 500, 1000, 2000)),
             ("C1 dtau=0.5", C1, 0.5, tuple(range(1, 11))),
             ("P dtau=1e-3", P, 1e-3, (1, 3, 10, 100, 1000)))
    n = 64
    for name, p, dtau, Ks in cases:
        kappa, Q = scales(p)
        dt = dtau * p["L"] ** 2 / kappa
        lo_viol, hi_viol, mono_viol = 0.0, 0.0, 0.0
        prev = np.ones(n + 1)
        for K in Ks:
            _, T = mod.solve(n, dt, K * dt, p)
            U = np.asarray(T, float) / p["T0"]
            lo_viol = max(lo_viol, float(np.max(1 - SLACK - U)))
            hi_viol = max(hi_viol, float(np.max(U - (1 + Q / 8) - SLACK)))
            mono_viol = max(mono_viol, float(np.max(prev - U - SLACK)))
            prev = U
        claim(f"{name}: theta' >= 1 at every node and sampled step", lo_viol <= 0, worst_violation=lo_viol)
        claim(f"{name}: theta' <= 1 + Q/8 at every node and sampled step", hi_viol <= 0, worst_violation=hi_viol, Q=Q)
        claim(f"{name}: theta' nondecreasing in time at every node", mono_viol <= 0, worst_violation=mono_viol)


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
