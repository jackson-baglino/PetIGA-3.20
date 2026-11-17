#!/usr/bin/env python3
"""heat-12 (verifier's addition): solve() equals the M4-4 recurrence, solved here with a dense solver.

Oracle: (I/dtau - D_h) U^{n+1} = U^n/dtau + Q + f(xi_j, tau^{n+1}) + b, b = (1/h^2)(g_L e_1 + g_R e_{N-1}),
g = 1, U^0 = 1, tau^{n+1} = (n+1) dtau, with numpy.linalg.solve (spec.md M4-4, M4-9, grid table).
Cases with few, large steps so every term matters: C1 N = 8 dtau = 0.05 K = 4 (mms off and on, A = 0.5,
B = 0.25); P N = 8 dtau = 0.05 K = 3 mms on A = 1.3 B = -0.7; P N = 7 dtau = 0.2 K = 2 mms off.
Run: <python> test_heat_12.py [--project <checkout>]
"""
import argparse
import importlib
import json
import os
import sys
import traceback
from pathlib import Path

import numpy as np

TEST_ID = "heat-12"
CLAIM = "solve(n, dt, t_end, params) equals K backward-Euler steps of M4-4 computed with a dense solver"
C1 = {"L": 1.0, "k": 1.0, "rho": 1.0, "cp": 1.0, "q": 1.0, "T0": 1.0}
P = {"L": 2.0, "k": 3.0, "rho": 5.0, "cp": 7.0, "q": 11.0, "T0": 13.0}
TOL = 1e-12  # in theta'


def f_m(xi, tau, A, B, Q):
    e = np.exp(-tau)
    return (A * np.sin(np.pi * xi) * (e + np.pi ** 2 * (1 - e)) + 2 * np.pi * B * xi * (1 - xi) * np.cos(2 * np.pi * tau)
            + 2 * B * np.sin(2 * np.pi * tau) - Q)


def oracle(n, dtau, K, Q, mms):
    h = 1.0 / n
    m = n - 1
    xi = np.arange(1, n) * h
    M = np.eye(m) / dtau + (2 * np.eye(m) - np.eye(m, k=1) - np.eye(m, k=-1)) / h ** 2
    b = np.zeros(m)
    b[0] += 1 / h ** 2
    b[-1] += 1 / h ** 2
    U = np.ones(m)
    for s in range(K):
        tau = (s + 1) * dtau
        rhs = U / dtau + Q + b
        if mms is not None:
            rhs = rhs + f_m(xi, tau, mms["A"], mms["B"], Q)
        U = np.linalg.solve(M, rhs)
    return np.concatenate(([1.0], U, [1.0]))


def body(mod, claim):
    cases = (("C1 N=8 dtau=0.05 K=4 mms off", C1, 8, 0.05, 4, None),
             ("C1 N=8 dtau=0.05 K=4 mms on", C1, 8, 0.05, 4, {"A": 0.5, "B": 0.25}),
             ("P N=8 dtau=0.05 K=3 mms on", P, 8, 0.05, 3, {"A": 1.3, "B": -0.7}),
             ("P N=7 dtau=0.2 K=2 mms off", P, 7, 0.2, 2, None))
    for name, p, n, dtau, K, mms in cases:
        kappa = p["k"] / (p["rho"] * p["cp"])
        Q = p["q"] * p["L"] ** 2 / (p["k"] * p["T0"])
        dt = dtau * p["L"] ** 2 / kappa
        _, T = mod.solve(n, dt, K * dt, dict(p, mms=mms))
        U = np.asarray(T, float) / p["T0"]
        Uo = oracle(n, dtau, K, Q, mms)
        e = float(np.max(np.abs(U - Uo)))
        claim(f"{name}: solve = M4-4 oracle", e <= TOL, max_abs_diff=e, U_mid=float(U[n // 2]), oracle_mid=float(Uo[n // 2]))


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
