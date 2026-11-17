#!/usr/bin/env python3
"""infra-2: with the MMS option on, residual(on) - residual(off) = -f(xi_j, tau) of M4-9 at every row.

Source: spec.md M4-9 (closed form of f) and its printed samples f(0.5, 0.1) = 0.5336200848195806,
f(0.25, 0.5) = 0.2929012062596490 (A = 0.5, B = 0.25, Q = 1); Layer 0 test infra-2.
Run: <python> test_infra_2.py [--project <checkout>]
"""
import argparse
import importlib
import json
import os
import sys
import traceback
from pathlib import Path

import numpy as np

TEST_ID = "infra-2"
CLAIM = "MMS option on adds exactly -f(xi_j, tau) of M4-9 to every row, with A, B from params['mms'] and Q from params"
C1 = {"L": 1.0, "k": 1.0, "rho": 1.0, "cp": 1.0, "q": 1.0, "T0": 1.0}
P = {"L": 2.0, "k": 3.0, "rho": 5.0, "cp": 7.0, "q": 11.0, "T0": 13.0}
SAMPLES = [(0.5, 0.1, 0.5336200848195806), (0.25, 0.5, 0.2929012062596490)]  # spec.md, MMS sample table
TOL = 1e-12


def f_m(xi, tau, A, B, Q):
    """M4-9, typed from spec.md."""
    e = np.exp(-tau)
    return (A * np.sin(np.pi * xi) * (e + np.pi ** 2 * (1 - e)) + 2 * np.pi * B * xi * (1 - xi) * np.cos(2 * np.pi * tau)
            + 2 * B * np.sin(2 * np.pi * tau) - Q)


def body(mod, claim):
    rng = np.random.default_rng(2)
    # the oracle reproduces the spec's printed samples (guards against a typo in f_m above)
    for xv, tv, fv in SAMPLES:
        claim(f"oracle f_m({xv},{tv}) equals the spec sample", abs(f_m(xv, tv, 0.5, 0.25, 1.0) - fv) <= 1e-14,
              oracle=float(f_m(xv, tv, 0.5, 0.25, 1.0)), sample=fv)
    n = 4
    xi = np.arange(1, n) / n
    for tau in (0.1, 0.5):
        U = 1 + 0.2 * rng.standard_normal(n - 1)
        Ud = rng.standard_normal(n - 1)
        on = np.asarray(mod.residual(tau, U, Ud, n, dict(C1, mms={"A": 0.5, "B": 0.25})), float)
        off = np.asarray(mod.residual(tau, U, Ud, n, dict(C1, mms=None)), float)
        d = on - off
        err = float(np.max(np.abs(d + f_m(xi, tau, 0.5, 0.25, 1.0))))
        claim(f"C1 n=4 tau={tau}: on - off = -f at all rows", err <= TOL, max_abs_err=err, diff=d)
        for xv, tv, fv in SAMPLES:
            if tv == tau:
                j = int(round(xv * n)) - 1
                claim(f"C1: row at xi={xv}, tau={tv} matches the spec sample", abs(-d[j] - fv) <= TOL,
                      got=float(-d[j]), sample=fv)
    # other amplitudes and a non-unit Q: A, B must be read from params['mms'], Q from the parameters
    n = 8
    xi = np.arange(1, n) / n
    Q = P["q"] * P["L"] ** 2 / (P["k"] * P["T0"])
    tau = 0.37
    U = 1 + 0.2 * rng.standard_normal(n - 1)
    Ud = rng.standard_normal(n - 1)
    on = np.asarray(mod.residual(tau, U, Ud, n, dict(P, mms={"A": 1.3, "B": -0.7})), float)
    off = np.asarray(mod.residual(tau, U, Ud, n, dict(P, mms=None)), float)
    err = float(np.max(np.abs(on - off + f_m(xi, tau, 1.3, -0.7, Q))))
    claim("P n=8 tau=0.37 A=1.3 B=-0.7: on - off = -f with Q = 44/39", err <= TOL, max_abs_err=err, Q=Q)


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
