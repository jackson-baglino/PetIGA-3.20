#!/usr/bin/env python3
"""Run 2's Jacobian self-test check (studies/full_run/tests/check_selftest.py), for run-3 test entries."""
import os
import runpy
import sys

if __name__ == "__main__":
    target = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "full_run", "tests", "check_selftest.py")
    sys.argv[0] = os.path.abspath(target)
    runpy.run_path(sys.argv[0], run_name="__main__")
