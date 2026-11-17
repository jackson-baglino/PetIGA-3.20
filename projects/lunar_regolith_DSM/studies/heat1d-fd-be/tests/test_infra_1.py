#!/usr/bin/env python3
"""infra-1: with the MMS option off, residual() equals T1 + T2 + T3 + T4 of spec M4-6, computed here.

Source: spec.md M4-6 (term table T1..T4), Layer 0 test infra-1; code_map.json rows T1..T5.
Run: <python> test_infra_1.py [--project <checkout>]   (default project: the current folder)
Prints one JSON line per claim, then a summary line; exits 0 only if every claim passes.
"""
import argparse
import importlib
import json
import os
import sys
import traceback
from pathlib import Path

import numpy as np

TEST_ID = "infra-1"
CLAIM = "MMS option off: residual = T1 + T2 + T3 + T4 (M4-6); mms=None is bitwise the same as no 'mms' key"
C1 = {"L": 1.0, "k": 1.0, "rho": 1.0, "cp": 1.0, "q": 1.0, "T0": 1.0}
P = {"L": 2.0, "k": 3.0, "rho": 5.0, "cp": 7.0, "q": 11.0, "T0": 13.0}
EPS = np.finfo(float).eps


def body(mod, claim):
    rng = np.random.default_rng(1)
    n = 16
    h = 1.0 / n
    for name, params in (("C1", C1), ("P", P)):
        Q = params["q"] * params["L"] ** 2 / (params["k"] * params["T0"])
        U = 1 + 0.3 * rng.standard_normal(n - 1)
        Ud = rng.standard_normal(n - 1)
        U0, Ud0 = U.copy(), Ud.copy()
        Ue = np.concatenate(([1.0], U, [1.0]))
        expected = Ud - (Ue[:-2] - 2 * Ue[1:-1] + Ue[2:]) / h ** 2 - Q
        r_none = np.asarray(mod.residual(0.3, U, Ud, n, dict(params, mms=None)), float)
        r_abs = np.asarray(mod.residual(0.3, U, Ud, n, dict(params)), float)
        r_late = np.asarray(mod.residual(7.0, U, Ud, n, dict(params)), float)
        claim(f"{name}: residual has n-1 = {n - 1} rows", r_none.shape == (n - 1,), shape=r_none.shape)
        scale = 2 / h ** 2 * max(1.0, np.max(np.abs(U))) + np.max(np.abs(Ud)) + abs(Q)
        tol = 64 * EPS * scale
        err = float(np.max(np.abs(r_none - expected)))
        claim(f"{name}: option off equals T1+T2+T3+T4", err <= tol, max_abs_err=err, tol=tol, Q=Q)
        claim(f"{name}: mms=None is bitwise equal to the key absent", np.array_equal(r_none, r_abs))
        claim(f"{name}: option off does not depend on tau", np.array_equal(r_abs, r_late))
        claim(f"{name}: residual does not modify its inputs", np.array_equal(U, U0) and np.array_equal(Ud, Ud0))
    # T3 alone: U = 0, Udot = 0, q = 0: only the Dirichlet data g_L = g_R = 1 remain, -1/h^2 in rows 1 and N-1
    p0 = dict(C1, q=0.0)
    r = np.asarray(mod.residual(0.0, np.zeros(n - 1), np.zeros(n - 1), n, p0), float)
    exp = np.zeros(n - 1)
    exp[0] = exp[-1] = -1 / h ** 2
    err = float(np.max(np.abs(r - exp)))
    claim("T3: rows 1 and N-1 carry -g/h^2 with g = 1, other rows 0", err <= 8 * EPS / h ** 2,
          row1=float(r[0]), rowN1=float(r[-1]), expected=-1 / h ** 2, max_abs_err=err)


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
