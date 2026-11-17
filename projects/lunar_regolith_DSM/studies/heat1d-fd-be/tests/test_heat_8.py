#!/usr/bin/env python3
"""heat-8: q = 0 gives T == T0 exactly (S37); q < 0 gives T <= T0, the mirror image of q > 0 (C2, S38).

Cases: P parameters with q = 0, -11 and +11; N = 64; dtau = 1e-3 (dt = dtau L^2/kappa); K = 100 steps;
and solve_steady(64, .) for the same q.
Expected:
  - q = 0: every T_j equals T0 exactly (the residual of U = 1 is exactly 0, so one Newton step changes nothing);
  - q = -11: T_j <= T0 at every node, T_j < T0 at every interior node, ends equal T0;
  - (T(-q) - T0) = -(T(+q) - T0): theta' - 1 is linear in Q (S38: theta is the same function for every q).
Run: <python> test_heat_8.py [--project <checkout>]
"""
import argparse
import importlib
import json
import os
import sys
import traceback
from pathlib import Path

import numpy as np

TEST_ID = "heat-8"
CLAIM = "q = 0: T == T0 exactly; q < 0: T <= T0 (strictly inside) and T(-q) - T0 = -(T(q) - T0)"
P = {"L": 2.0, "k": 3.0, "rho": 5.0, "cp": 7.0, "q": 11.0, "T0": 13.0}
TOL_ANTI = 1e-10  # relative to max|T(+q) - T0|


def body(mod, claim):
    kappa = P["k"] / (P["rho"] * P["cp"])
    dt = 1e-3 * P["L"] ** 2 / kappa
    n = 64
    res = {}
    for q in (0.0, -11.0, 11.0):
        p = dict(P, q=q)
        res[q] = (np.asarray(mod.solve(n, dt, 100 * dt, p)[1], float), np.asarray(mod.solve_steady(n, p)[1], float))
    T0 = P["T0"]
    for i, kind in enumerate(("transient K=100", "steady")):
        Tz, Tm, Tp = res[0.0][i], res[-11.0][i], res[11.0][i]
        claim(f"{kind}: q = 0 gives T == T0 exactly", bool(np.all(Tz == T0)), max_dev=float(np.max(np.abs(Tz - T0))))
        claim(f"{kind}: q < 0 gives T <= T0 everywhere, < T0 inside, ends = T0",
              bool(np.all(Tm <= T0) and np.all(Tm[1:-1] < T0) and Tm[0] == T0 and Tm[-1] == T0),
              max_T_minus_T0=float(np.max(Tm - T0)), interior_max=float(np.max(Tm[1:-1] - T0)))
        e = float(np.max(np.abs((Tm - T0) + (Tp - T0))) / np.max(np.abs(Tp - T0)))
        claim(f"{kind}: T(-q) - T0 = -(T(+q) - T0)", e <= TOL_ANTI, rel_err=e)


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
