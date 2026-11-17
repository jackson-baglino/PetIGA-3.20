#!/usr/bin/env python3
"""heat-11 (verifier's addition): solve() raises ValueError when t_end/dt is not an integer to 1e-10 relative.

Source: spec.md grid table ("number of steps ... must be an integer to within 1e-10 relative, else
ValueError"); decision G:Discretization 2 (a). Cases (N = 8):
  raise:    C1 dt = 0.3 t_end = 1; C1 dt = 0.4 t_end = 1; C1 dt = 0.1 t_end = 1 + 1e-7 (ratio off by 1e-7 relative);
            P dt = 1e-3 L^2/kappa, t_end = 2.5 dt;
  no raise: C1 dt = 0.25 t_end = 1; C1 dt = 0.1 t_end = 1 + 1e-13 (off by 1e-13 relative, inside the 1e-10 band);
            P dt = 1e-3 L^2/kappa, t_end = 3 dt. Each returns N + 1 nodes.
Run: <python> test_heat_11.py [--project <checkout>]
"""
import argparse
import importlib
import json
import os
import sys
import traceback
from pathlib import Path

import numpy as np

TEST_ID = "heat-11"
CLAIM = "solve raises ValueError iff t_end/dt is not an integer within 1e-10 relative"
C1 = {"L": 1.0, "k": 1.0, "rho": 1.0, "cp": 1.0, "q": 1.0, "T0": 1.0}
P = {"L": 2.0, "k": 3.0, "rho": 5.0, "cp": 7.0, "q": 11.0, "T0": 13.0}


def body(mod, claim):
    n = 8
    dtP = 1e-3 * P["L"] ** 2 / (P["k"] / (P["rho"] * P["cp"]))
    bad = (("C1 dt=0.3 t_end=1", 0.3, 1.0, C1), ("C1 dt=0.4 t_end=1", 0.4, 1.0, C1),
           ("C1 dt=0.1 t_end=1+1e-7", 0.1, 1.0 + 1e-7, C1), ("P t_end=2.5 dt", dtP, 2.5 * dtP, P))
    good = (("C1 dt=0.25 t_end=1", 0.25, 1.0, C1), ("C1 dt=0.1 t_end=1+1e-13", 0.1, 1.0 + 1e-13, C1),
            ("P t_end=3 dt", dtP, 3 * dtP, P))
    for name, dt, te, p in bad:
        try:
            mod.solve(n, dt, te, p)
            claim(f"{name}: raises ValueError", False, note="no exception")
        except ValueError as e:
            claim(f"{name}: raises ValueError", True, message=str(e))
        except Exception as e:
            claim(f"{name}: raises ValueError", False, other=repr(e))
    for name, dt, te, p in good:
        try:
            x, T = mod.solve(n, dt, te, p)
            claim(f"{name}: runs and returns N+1 nodes", len(x) == n + 1 and len(T) == n + 1)
        except Exception as e:
            claim(f"{name}: runs and returns N+1 nodes", False, error=repr(e))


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
