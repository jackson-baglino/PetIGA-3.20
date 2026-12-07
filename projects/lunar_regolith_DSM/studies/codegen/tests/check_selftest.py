#!/usr/bin/env python3
"""Grade a -test_generated (or -test_derived) run from the TEST_* lines of its outp.txt.

    check_selftest.py --run-folder <run> [--residual-tol 1e-12] [--jacobian-tol 1e-7] [--derived]

Prints one JSON object with "pass" and every number it read; exits 0 on pass.
"""
import argparse
import json
import re
import sys
from pathlib import Path


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-folder", required=True)
    ap.add_argument("--residual-tol", type=float, default=1e-12)
    ap.add_argument("--jacobian-tol", type=float, default=1e-7)
    ap.add_argument("--derived", action="store_true", help="grade -test_derived lines instead")
    a = ap.parse_args(argv)
    text = (Path(a.run_folder) / "outp.txt").read_text(errors="replace")
    out = {"run_folder": a.run_folder, "residual": {}, "jacobian": {}}
    if a.derived:
        for f, rel in re.findall(r"TEST_DERIVED residual (\S+) .* rel = (\S+)", text):
            out["residual"][f] = float(rel)
        for model, f, w in re.findall(r"TEST_DERIVED jacobian (\S+)\s+(\S+)\s+worst \S+ = (\S+)", text):
            out["jacobian"][f"{model}/{f}"] = float(w)
        res_ok = bool(out["residual"]) and all(v <= a.residual_tol for v in out["residual"].values())
    else:
        for f, rel in re.findall(r"TEST_GENERATED residual_vs_A1 (\S+)\s.* rel = (\S+)", text):
            out["residual"][f] = float(rel)
        for mode, f, w in re.findall(r"TEST_GENERATED jacobian (\S+)\s+(\S+)\s+worst \S+ = (\S+)", text):
            out["jacobian"][f"{mode}/{f}"] = float(w)
        res_ok = all(v <= a.residual_tol for v in out["residual"].values())
    jac_ok = bool(out["jacobian"]) and all(v <= a.jacobian_tol for v in out["jacobian"].values())
    out.update(residual_tol=a.residual_tol, jacobian_tol=a.jacobian_tol, residual_pass=res_ok, jacobian_pass=jac_ok)
    out["pass"] = bool(res_ok and jac_ok)
    print(json.dumps(out))
    return 0 if out["pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
