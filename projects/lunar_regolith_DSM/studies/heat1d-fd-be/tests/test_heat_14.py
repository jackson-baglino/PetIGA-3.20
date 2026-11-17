#!/usr/bin/env python3
"""heat-14 (conservation, the toy's form of the role's closed-box test): the discrete global heat balance
holds exactly with the half-cell end fluxes, at every step, including the transient.

Summing h x (row j of M4-4) over j = 1..N-1 and substituting the half-cell fluxes of spec.md (end_fluxes)
gives, with f evaluated at tau^{K+1}:
  sum_{j=1}^{N-1} h (U_j^{K+1} - U_j^K)/dtau = Q + [h sum_{j=1}^{N-1} f_j + (h/2)(f_0 + f_N)] - F'_0 - F'_1.
(Derivation: sum_j (U_{j-1} - 2U_j + U_{j+1})/h = ((U_0 - U_1) + (U_N - U_{N-1}))/h, and
(U_0 - U_1)/h = -F'_0 + (h/2)(Q + f_0) because U_0 is fixed.)
Cases: C1 and P (mms off), and C1 with mms on (A = 0.5, B = 0.25); N = 64, dtau = 1e-3; K in {0, 1, 10, 100}.
Run: <python> test_heat_14.py [--project <checkout>]
"""
import argparse
import importlib
import json
import os
import sys
import traceback
from pathlib import Path

import numpy as np

TEST_ID = "heat-14"
CLAIM = "discrete global heat balance: sum h dU/dtau = Q + trapezoid(f) - F'_0 - F'_1 at every sampled step"
C1 = {"L": 1.0, "k": 1.0, "rho": 1.0, "cp": 1.0, "q": 1.0, "T0": 1.0}
P = {"L": 2.0, "k": 3.0, "rho": 5.0, "cp": 7.0, "q": 11.0, "T0": 13.0}
TOL = 1e-9  # absolute, times max(1, |Q|)


def f_m(xi, tau, A, B, Q):
    e = np.exp(-tau)
    return (A * np.sin(np.pi * xi) * (e + np.pi ** 2 * (1 - e)) + 2 * np.pi * B * xi * (1 - xi) * np.cos(2 * np.pi * tau)
            + 2 * B * np.sin(2 * np.pi * tau) - Q)


def body(mod, claim):
    n, dtau = 64, 1e-3
    h = 1.0 / n
    xi = np.arange(n + 1) * h
    for name, p, mms in (("C1", C1, None), ("P", P, None), ("C1+mms", C1, {"A": 0.5, "B": 0.25})):
        kappa = p["k"] / (p["rho"] * p["cp"])
        Q = p["q"] * p["L"] ** 2 / (p["k"] * p["T0"])
        dt = dtau * p["L"] ** 2 / kappa
        pp = dict(p, mms=mms)

        def U_at(K):
            if K == 0:
                return np.ones(n + 1)
            return np.asarray(mod.solve(n, dt, K * dt, pp)[1], float) / p["T0"]

        for K in (0, 1, 10, 100):
            Ua, Ub = U_at(K), U_at(K + 1)
            tau = (K + 1) * dtau
            f = f_m(xi, tau, mms["A"], mms["B"], Q) if mms else np.zeros(n + 1)
            F0, F1 = (float(v) for v in mod.end_fluxes(Ub, Ua, dtau, h, Q, (float(f[0]), float(f[-1]))))
            lhs = float(np.sum(h * (Ub[1:-1] - Ua[1:-1]) / dtau))
            rhs = Q + float(h * np.sum(f[1:-1]) + h / 2 * (f[0] + f[-1])) - F0 - F1
            claim(f"{name} K={K}->{K + 1}: balance", abs(lhs - rhs) <= TOL * max(1.0, abs(Q)), lhs=lhs, rhs=rhs,
                  F0=F0, F1=F1)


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
