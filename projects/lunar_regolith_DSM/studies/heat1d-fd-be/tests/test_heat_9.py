#!/usr/bin/env python3
"""heat-9 (verifier's addition): the transient is the same in dimensionless variables for any parameters.

S29 has one group Q, so theta'(xi, tau) depends on parameters only through Q. Case: P (Q = 44/39) with
dt = 1e-3 L^2/kappa and t_end = 0.1 L^2/kappa, against C1 with q = 44/39 (so Q is the same) with dt = 1e-3,
t_end = 0.1; N = 64; with the MMS option off and on (A = 0.5, B = 0.25).
Expected: T_P/T0_P = T_C at every node, and x_P = L x_C. heat-7 checks only the steady solve, so this is the
test that sees a wrong kappa or dtau = kappa dt/L^2, or an MMS forcing evaluated at dimensional time.
Run: <python> test_heat_9.py [--project <checkout>]
"""
import argparse
import importlib
import json
import os
import sys
import traceback
from pathlib import Path

import numpy as np

TEST_ID = "heat-9"
CLAIM = "transient theta'(xi, tau) from P parameters equals the C1 run with the same Q (mms off and on)"
C1 = {"L": 1.0, "k": 1.0, "rho": 1.0, "cp": 1.0, "q": 1.0, "T0": 1.0}
P = {"L": 2.0, "k": 3.0, "rho": 5.0, "cp": 7.0, "q": 11.0, "T0": 13.0}
TOL = 1e-10


def body(mod, claim):
    kappa = P["k"] / (P["rho"] * P["cp"])
    Q = P["q"] * P["L"] ** 2 / (P["k"] * P["T0"])
    tc = P["L"] ** 2 / kappa
    n = 64
    for tag, mms in (("mms off", None), ("mms on", {"A": 0.5, "B": 0.25})):
        xP, TP = (np.asarray(a, float) for a in mod.solve(n, 1e-3 * tc, 0.1 * tc, dict(P, mms=mms)))
        xC, TC = (np.asarray(a, float) for a in mod.solve(n, 1e-3, 0.1, dict(C1, q=Q, mms=mms)))
        e = float(np.max(np.abs(TP / P["T0"] - TC / C1["T0"])))
        claim(f"{tag}: theta'_P = theta'_C at every node", e <= TOL, max_abs_diff=e,
              theta_mid=[float(TP[n // 2] / P["T0"]), float(TC[n // 2])])
        claim(f"{tag}: x_P = L x_C", float(np.max(np.abs(xP - P["L"] * xC))) <= 1e-14 * P["L"])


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
