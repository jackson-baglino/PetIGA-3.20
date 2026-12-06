#!/usr/bin/env python3
"""Grader for a run-time `derive` step of the clean-slate run (goal brief v3): the same checks as ../derive/grade.py,
which this file runs unchanged. Kept as its own template so that the run-2 templates stay as they ran."""
import runpy
import sys
from pathlib import Path

if __name__ == "__main__":
    sys.argv[0] = str(Path(__file__).resolve().parent.parent / "derive" / "grade.py")
    runpy.run_path(sys.argv[0], run_name="__main__")
