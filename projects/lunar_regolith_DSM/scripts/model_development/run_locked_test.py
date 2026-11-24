#!/usr/bin/env python3
"""Run one locked acceptance test (or the demonstration) on the full run's latest generated code.

    venv_workflows/bin/python scripts/model_development/run_locked_test.py --id <test id> --out <step folder>
        [--checkout <build checkout>] [--tests <locked tests.json>]

A thin wrapper around run_test.py, which enforces the lock (the hash of the test list and of every setup and
check script), the run caps and one run at a time. Writes <out>/result.json with "pass" and the check's
numbers, so the line runner can grade the step; prints one JSON line.
"""
import argparse
import json
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from code_step import DEFAULT_CHECKOUT, DEFAULT_TESTS, ROOT  # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    ap.add_argument("--id", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--checkout", default=str(DEFAULT_CHECKOUT))
    ap.add_argument("--tests", default=str(DEFAULT_TESTS))
    a = ap.parse_args(argv)
    out = Path(a.out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    p = subprocess.run([str(ROOT / "venv_workflows" / "bin" / "python"), str(HERE / "run_test.py"), "--tests",
                        a.tests, "--id", a.id, "--project", str(Path(a.checkout).resolve()), "--out", str(out)],
                       cwd=ROOT, capture_output=True, text=True, timeout=2700)
    (out / "run_test.log").write_text(p.stdout + "\n--- stderr\n" + p.stderr)
    rec = {"id": a.id, "pass": False}
    try:
        summary = json.loads(p.stdout.strip().splitlines()[-1])
        result = json.loads(Path(summary["result"]).read_text())
        rec.update(passed_run_test=result.get("pass"), check=result.get("check"), run_folder=result.get("run_folder"),
                   wall_seconds=result.get("wall_seconds"), error=result.get("error"))
        rec["pass"] = bool(result.get("pass"))
        chk = result.get("check") or {}
        rec["details"] = {k: v for k, v in chk.items() if k not in ("stderr",)} if chk else result.get("error")
    except (ValueError, IndexError, KeyError, OSError) as e:
        rec["details"] = f"run_test gave no result ({e}): {(p.stderr or p.stdout).strip()[-400:]}"
    (out / "result.json").write_text(json.dumps(rec, indent=1, default=str) + "\n")
    print(json.dumps({"id": a.id, "pass": rec["pass"]}))
    return 0 if rec["pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
