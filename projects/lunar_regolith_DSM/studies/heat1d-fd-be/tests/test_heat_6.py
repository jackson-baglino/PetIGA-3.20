#!/usr/bin/env python3
"""heat-6: at the steady state, the half-cell end fluxes equal Q/2, i.e. qL/2 in W m^-2 (S45, V4).

Case: U = T/T0 from solve_steady(n, params), C1 (n = 64) and P (n = 64 and n = 7);
end_fluxes(U, U, dtau = 1.0, h = 1/n, Q, f_end = (0.0, 0.0)) -> (F'_0, F'_1), positive outward.
Expected: F'_0 = F'_1 = Q/2; (k T0/L) F' = qL/2. A one-sided flux without the half-cell source term would be
off by hQ/2 (selection.md item 2), which is 0.8 % at n = 64 and 7 % at n = 7.
Run: <python> test_heat_6.py [--project <checkout>]
"""
import argparse
import importlib
import json
import os
import sys
import traceback
from pathlib import Path

import numpy as np

TEST_ID = "heat-6"
CLAIM = "steady half-cell end fluxes F'_0 = F'_1 = Q/2, dimensional (k T0/L) F' = qL/2"
C1 = {"L": 1.0, "k": 1.0, "rho": 1.0, "cp": 1.0, "q": 1.0, "T0": 1.0}
P = {"L": 2.0, "k": 3.0, "rho": 5.0, "cp": 7.0, "q": 11.0, "T0": 13.0}
TOL = 1e-10  # relative


def body(mod, claim):
    for name, p, n in (("C1", C1, 64), ("P", P, 64), ("P", P, 7)):
        Q = p["q"] * p["L"] ** 2 / (p["k"] * p["T0"])
        _, T = mod.solve_steady(n, p)
        U = np.asarray(T, float) / p["T0"]
        F0, F1 = (float(v) for v in mod.end_fluxes(U, U.copy(), 1.0, 1.0 / n, Q, (0.0, 0.0)))
        e = max(abs(F0 - Q / 2), abs(F1 - Q / 2)) / abs(Q / 2)
        claim(f"{name} n={n}: F'_0 = F'_1 = Q/2", e <= TOL, F0=F0, F1=F1, Q_half=Q / 2, rel_err=e)
        fac = p["k"] * p["T0"] / p["L"]
        ed = max(abs(fac * F0 - p["q"] * p["L"] / 2), abs(fac * F1 - p["q"] * p["L"] / 2)) / (p["q"] * p["L"] / 2)
        claim(f"{name} n={n}: (k T0/L) F' = qL/2", ed <= TOL, flux_W_m2=[fac * F0, fac * F1], qL_half=p["q"] * p["L"] / 2)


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
