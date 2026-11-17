#!/usr/bin/env python3
"""infra-3: the Jacobian J = shift*dF/dUdot + dF/dU (M4-7) matches the residual, at shifts 0, 10, 1e3, 1e5.

Three independent checks:
  (a) entries: diagonal = shift + 2/h^2, off-diagonals = -1/h^2 (M4-7 table);
  (b) the verifier's own central difference of residual() along (v, shift*v), split into the full J,
      dF/dU (Udot fixed) and dF/dUdot (U fixed, must be I), and into boundary rows {1, N-1} vs interior rows;
  (c) the module's own check_jacobian(...) reports pass at the default shifts (Layer 0 test infra-3).
Source: spec.md M4-6, M4-7, Layer 0 (check_jacobian signature).
Run: <python> test_infra_3.py [--project <checkout>]
"""
import argparse
import importlib
import json
import os
import sys
import traceback
from pathlib import Path

import numpy as np

TEST_ID = "infra-3"
CLAIM = "jacobian_tridiag = shift*dF/dUdot + dF/dU of residual() at shifts 0, 10, 1e3, 1e5; check_jacobian passes"
C1 = {"L": 1.0, "k": 1.0, "rho": 1.0, "cp": 1.0, "q": 1.0, "T0": 1.0}
P = {"L": 2.0, "k": 3.0, "rho": 5.0, "cp": 7.0, "q": 11.0, "T0": 13.0}
SHIFTS = (0.0, 1e1, 1e3, 1e5)
FD_EPS = 1e-3     # F is affine in (U, Udot), so a large step has no truncation error and less roundoff
TOL_FD = 1e-8     # relative, per group
TOL_ENTRY = 1e-14  # relative


def _pass(r):
    return bool(r["pass"]) if isinstance(r, dict) else bool(r)


def rel(a, b):
    nb = np.linalg.norm(b)
    return float(np.linalg.norm(a - b) / nb) if nb > 0 else float(np.linalg.norm(a - b))


def body(mod, claim):
    rng = np.random.default_rng(3)
    cases = (("C1", C1), ("P", P), ("C1+mms", dict(C1, mms={"A": 0.5, "B": 0.25})))
    for name, params in cases:
        for n in (5, 16):
            m = n - 1
            h = 1.0 / n
            U = 1 + 0.3 * rng.standard_normal(m)
            Ud = rng.standard_normal(m)
            tau = 0.3

            def F(u, ud):
                return np.asarray(mod.residual(tau, u, ud, n, params), float)

            for shift in SHIFTS:
                tag = f"{name} n={n} shift={shift:g}"
                sub, diag, sup = (np.asarray(x, float) for x in mod.jacobian_tridiag(shift, n, params))
                if not (sub.shape == diag.shape == sup.shape == (m,)):
                    claim(f"{tag}: three diagonals of length n-1", False, shapes=[sub.shape, diag.shape, sup.shape])
                    continue
                e_d = float(np.max(np.abs(diag - (shift + 2 / h ** 2))) / (shift + 2 / h ** 2))
                e_o = float(max(np.max(np.abs(sub[1:] + 1 / h ** 2)), np.max(np.abs(sup[:-1] + 1 / h ** 2))) * h ** 2)
                claim(f"{tag}: entries diag = shift + 2/h^2, off = -1/h^2", max(e_d, e_o) <= TOL_ENTRY,
                      rel_err_diag=e_d, rel_err_off=e_o)
                J = np.diag(diag) + np.diag(sub[1:], -1) + np.diag(sup[:-1], 1)
                worst = {"full": 0.0, "full_boundary_rows": 0.0, "full_interior_rows": 0.0, "dF/dU": 0.0,
                         "dF/dUdot": 0.0}
                bnd = np.array([0, m - 1])
                inn = np.arange(1, m - 1)
                for _ in range(5):
                    v = rng.standard_normal(m)
                    fd = (F(U + FD_EPS * v, Ud + shift * FD_EPS * v) - F(U - FD_EPS * v, Ud - shift * FD_EPS * v)) / (2 * FD_EPS)
                    Jv = J @ v
                    worst["full"] = max(worst["full"], rel(Jv, fd))
                    worst["full_boundary_rows"] = max(worst["full_boundary_rows"], rel(Jv[bnd], fd[bnd]))
                    if inn.size:
                        worst["full_interior_rows"] = max(worst["full_interior_rows"], rel(Jv[inn], fd[inn]))
                    fdU = (F(U + FD_EPS * v, Ud) - F(U - FD_EPS * v, Ud)) / (2 * FD_EPS)
                    worst["dF/dU"] = max(worst["dF/dU"], rel((J - shift * np.eye(m)) @ v, fdU))
                    fdV = (F(U, Ud + FD_EPS * v) - F(U, Ud - FD_EPS * v)) / (2 * FD_EPS)
                    worst["dF/dUdot"] = max(worst["dF/dUdot"], rel(v, fdV))
                for g, e in worst.items():
                    claim(f"{tag}: central difference, group {g}", e <= TOL_FD, rel_err=e, tol=TOL_FD)
    for name, params in cases:
        r = mod.check_jacobian(16, params)
        claim(f"{name}: module check_jacobian(16, params) reports pass", _pass(r), report=r)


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
