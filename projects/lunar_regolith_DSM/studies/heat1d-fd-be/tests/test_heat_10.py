#!/usr/bin/env python3
"""heat-10 (verifier's addition): dt_for_tolerance implements the dt rule M4-8.

The expected dt is computed here from M4-8:
  lambda_1 = 4N^2 sin^2(pi/(2N)), b_1 = 4/pi^3, dtau_max = 2e eps/(|Q| b_1 lambda_1) (dtau_max = tau_end if Q = 0),
  n_steps = ceil(tau_end/dtau_max), dt = (tau_end/n_steps) L^2/kappa, tau_end = kappa t_end/L^2.
Cases: C1 eps = 1e-4 N = 64 t_end = 1; C1 eps = 5e-5 N = 32 t_end = 0.5; P eps = 1e-4 N = 64 t_end = 1;
P with q = -11 (uses |Q|); P with q = 0 (dt = t_end). Spec reference: eps = 1e-4, C1 -> dtau_max = 4.27e-4.
Also: the returned dt divides t_end into an integer number of steps that solve() accepts.
Cases whose tau_end/dtau_max is within 1e-6 of an integer are refused (the ceiling would be ambiguous).
Run: <python> test_heat_10.py [--project <checkout>]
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

TEST_ID = "heat-10"
CLAIM = "dt_for_tolerance(eps, n, t_end, params) returns the dt of rule M4-8"
C1 = {"L": 1.0, "k": 1.0, "rho": 1.0, "cp": 1.0, "q": 1.0, "T0": 1.0}
P = {"L": 2.0, "k": 3.0, "rho": 5.0, "cp": 7.0, "q": 11.0, "T0": 13.0}
TOL = 1e-12


def expected_dt(eps, n, t_end, p):
    kappa = p["k"] / (p["rho"] * p["cp"])
    Q = p["q"] * p["L"] ** 2 / (p["k"] * p["T0"])
    tau_end = kappa * t_end / p["L"] ** 2
    lam1 = 4 * n * n * math.sin(math.pi / (2 * n)) ** 2
    dmax = tau_end if Q == 0 else 2 * math.e * eps / (abs(Q) * (4 / math.pi ** 3) * lam1)
    r = tau_end / dmax
    if Q != 0 and abs(r - round(r)) < 1e-6:
        raise ValueError("ambiguous case: tau_end/dtau_max = %r" % r)
    ns = math.ceil(r)
    return tau_end / ns * p["L"] ** 2 / kappa, ns, dmax


def body(mod, claim):
    d, _, dmax = expected_dt(1e-4, 64, 1.0, C1)
    claim("oracle: C1 eps = 1e-4 gives dtau_max = 4.27e-4 (spec)", abs(dmax - 4.27e-4) <= 0.005e-4, dtau_max=dmax)
    cases = (("C1 eps=1e-4 N=64 t_end=1", 1e-4, 64, 1.0, C1, True),
             ("C1 eps=5e-5 N=32 t_end=0.5", 5e-5, 32, 0.5, C1, False),
             ("P eps=1e-4 N=64 t_end=1", 1e-4, 64, 1.0, P, True),
             ("P q=-11", 1e-4, 64, 1.0, dict(P, q=-11.0), False),
             ("P q=0", 1e-4, 64, 1.0, dict(P, q=0.0), False))
    for name, eps, n, t_end, p, run in cases:
        exp, ns, _ = expected_dt(eps, n, t_end, p)
        got = float(mod.dt_for_tolerance(eps, n, t_end, p))
        claim(f"{name}: dt = M4-8", abs(got / exp - 1) <= TOL, got=got, expected=exp, n_steps=ns)
        r = t_end / got
        claim(f"{name}: t_end/dt is an integer", abs(r - round(r)) <= 1e-10 * max(1.0, r), ratio=r)
        if run:
            x, T = mod.solve(n, got, t_end, p)
            claim(f"{name}: solve() accepts the returned dt", len(x) == n + 1)
    g0 = float(mod.dt_for_tolerance(1e-4, 64, 1.0, dict(P, q=0.0)))
    claim("q = 0 gives dt = t_end (one step)", abs(g0 - 1.0) <= TOL, got=g0)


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
