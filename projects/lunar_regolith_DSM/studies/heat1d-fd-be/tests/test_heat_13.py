#!/usr/bin/env python3
"""heat-13 (energy decay, the toy's form of the role's energy test): the discrete distance to the steady
state, E_K = ||U^K - U_s||_2, does not increase and decays at least as fast as mode 1 (D3).

e^K = (I - dtau D_h)^-K e^0 and the symmetric matrix -D_h has smallest eigenvalue lambda_1 = 4N^2 sin^2(pi/(2N)),
so E_K <= (1 + dtau lambda_1)^-K E_0. e^0 = 1 - U_s, U_s = 1 + Q xi(1 - xi)/2 at the nodes (D2), is 99.9 %
mode 1 in norm, so at K = 1000 the ratio E_K / bound is near 1 (>= 0.99): this pins the decay rate.
Cases: C1 and P, N = 64, dtau = 1e-3, K in {1, 2, 5, 10, 20, 50, 100, 200, 500, 1000}.
Run: <python> test_heat_13.py [--project <checkout>]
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

TEST_ID = "heat-13"
CLAIM = "||U^K - U_s|| is nonincreasing, <= (1 + dtau lambda_1)^-K ||U^0 - U_s||, and >= 0.99 of that bound at K = 1000"
C1 = {"L": 1.0, "k": 1.0, "rho": 1.0, "cp": 1.0, "q": 1.0, "T0": 1.0}
P = {"L": 2.0, "k": 3.0, "rho": 5.0, "cp": 7.0, "q": 11.0, "T0": 13.0}
KS = (1, 2, 5, 10, 20, 50, 100, 200, 500, 1000)
REL_SLACK = 1e-9
RATIO_MIN = 0.99


def body(mod, claim):
    n, dtau = 64, 1e-3
    lam1 = 4 * n * n * math.sin(math.pi / (2 * n)) ** 2
    xi = np.arange(1, n) / n
    for name, p in (("C1", C1), ("P", P)):
        kappa = p["k"] / (p["rho"] * p["cp"])
        Q = p["q"] * p["L"] ** 2 / (p["k"] * p["T0"])
        dt = dtau * p["L"] ** 2 / kappa
        Us = 1 + Q * xi * (1 - xi) / 2
        E0 = float(np.linalg.norm(1 - Us))
        prev = E0
        worst_bound, worst_mono, ratios = 0.0, 0.0, {}
        for K in KS:
            _, T = mod.solve(n, dt, K * dt, p)
            E = float(np.linalg.norm(np.asarray(T, float)[1:-1] / p["T0"] - Us))
            bound = (1 + dtau * lam1) ** (-K) * E0
            ratios[K] = E / bound
            worst_bound = max(worst_bound, ratios[K] - 1)
            worst_mono = max(worst_mono, E - prev)
            prev = E
        claim(f"{name}: E_K nonincreasing", worst_mono <= REL_SLACK * E0, worst_increase=worst_mono)
        claim(f"{name}: E_K <= (1 + dtau lambda_1)^-K E_0", worst_bound <= REL_SLACK, worst_excess=worst_bound,
              ratios=ratios)
        claim(f"{name}: E_1000 >= 0.99 of the mode-1 bound (decay rate is lambda_1)", ratios[1000] >= RATIO_MIN,
              ratio=ratios[1000])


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
