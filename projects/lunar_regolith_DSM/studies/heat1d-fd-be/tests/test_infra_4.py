#!/usr/bin/env python3
"""infra-4: check_jacobian is sensitive: it reports failure on a Jacobian with a planted error.

The test replaces the module-level jacobian_tridiag with a wrapper that plants one error, calls
check_jacobian(16, params), and requires a failure verdict. The unmodified Jacobian must pass first, so the
test cannot pass by a check_jacobian that always fails. Planted errors: shift term removed (spec), sign of
the super-diagonal flipped (spec), and sub-diagonal halved (verifier's addition).
Source: spec.md Layer 0 test infra-4; M4-7.
Run: <python> test_infra_4.py [--project <checkout>]
"""
import argparse
import importlib
import json
import os
import sys
import traceback
from pathlib import Path

import numpy as np

TEST_ID = "infra-4"
CLAIM = "check_jacobian reports failure when the shift term is dropped, an off-diagonal sign is flipped, or an off-diagonal is halved"
C1 = {"L": 1.0, "k": 1.0, "rho": 1.0, "cp": 1.0, "q": 1.0, "T0": 1.0}
P = {"L": 2.0, "k": 3.0, "rho": 5.0, "cp": 7.0, "q": 11.0, "T0": 13.0}


def _pass(r):
    return bool(r["pass"]) if isinstance(r, dict) else bool(r)


def body(mod, claim):
    orig = mod.jacobian_tridiag

    def drop_shift(shift, n, params):
        s, d, u = (np.array(x, float) for x in orig(shift, n, params))
        return s, d - shift, u

    def flip_sup(shift, n, params):
        s, d, u = (np.array(x, float) for x in orig(shift, n, params))
        return s, d, -u

    def half_sub(shift, n, params):
        s, d, u = (np.array(x, float) for x in orig(shift, n, params))
        return 0.5 * s, d, u

    for name, params in (("C1", C1), ("P", P)):
        base = mod.check_jacobian(16, params)
        claim(f"{name}: unmodified Jacobian passes (control)", _pass(base), report=base)
        for mname, mut in (("shift term removed", drop_shift), ("super-diagonal sign flipped", flip_sup),
                           ("sub-diagonal halved", half_sub)):
            mod.jacobian_tridiag = mut
            try:
                r = mod.check_jacobian(16, params)
            finally:
                mod.jacobian_tridiag = orig
            claim(f"{name}: {mname} -> check_jacobian reports failure", not _pass(r), report=r)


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
