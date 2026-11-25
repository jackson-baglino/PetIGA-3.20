#!/usr/bin/env python3
"""Grader for the tester's acceptance-test work order: the structure of what it wrote. Never shown to it.

Calibration (pass on the current model where a test applies, fail on planted bugs) is done afterward by the
main session with real runs; this grader only checks that the files are complete and runnable:
- tests/tests.json parses and holds every wanted id, each entry well formed for run_test.py
  (runner solver, geometry, experiment, flags naming -generated_model candidate, check, setup when used);
- every setup and check script exists and compiles; every geometry and experiment file named exists in
  tests/opts/;
- the answer lists every wanted test with a source, what it catches and a tolerance reason.
"""
import json
import py_compile
import sys
from pathlib import Path


def emit(ok, details, checks):
    print(json.dumps({"check": "acceptance", "pass": bool(ok), "details": details, "checks": checks}, default=str))
    return 0 if ok else 1


def main(argv):
    ans_path = Path(argv[1]).resolve()
    answer = json.loads(ans_path.read_text())
    run_dir = ans_path.parent
    task = json.loads((run_dir / "task.json").read_text())
    ws = run_dir / "workspace"
    tdir = ws / "tests"
    wanted = [t["id"] for t in task["tests_wanted"]]
    checks = []
    try:
        tests = json.loads((tdir / "tests.json").read_text())["tests"]
    except (OSError, ValueError, KeyError) as e:
        return emit(False, f"tests/tests.json unreadable: {e}", [])
    ids = [t.get("id") for t in tests]
    checks.append({"check": "every wanted test present", "pass": set(wanted) <= set(ids),
                   "details": sorted(set(wanted) - set(ids)) or "ok"})
    bad = []
    for t in tests:
        tid = t.get("id")
        if t.get("runner") != "solver":
            bad.append(f"{tid}: runner must be solver")
        flags = t.get("flags") or []
        if "-generated_model" not in flags or flags[flags.index("-generated_model") + 1:][:1] != ["candidate"]:
            bad.append(f"{tid}: flags must name -generated_model candidate")
        for key in ("setup", "check"):
            if key == "check" or t.get(key):
                f = tdir / str(t.get(key, ""))
                if not f.is_file():
                    bad.append(f"{tid}: {key} file {t.get(key)!r} missing")
                    continue
                try:
                    py_compile.compile(str(f), doraise=True, cfile=str(ws / ".tmp" / (f.name + "c")))
                except py_compile.PyCompileError as e:
                    bad.append(f"{tid}: {key} does not compile: {str(e)[:200]}")
        for kind in ("geometry", "experiment"):
            name = t.get(kind)
            if not name or not (tdir / "opts" / kind / f"{name}.opts").is_file():
                bad.append(f"{tid}: {kind} {name!r} not in tests/opts/{kind}/")
        if not t.get("check_args"):
            bad.append(f"{tid}: no check_args (tolerances go there)")
    checks.append({"check": "entries well formed and runnable", "pass": not bad, "details": bad[:20] or "ok"})
    got = {t["id"]: t for t in answer.get("tests", [])}
    thin = [i for i in wanted if not all(str(got.get(i, {}).get(k, "")).strip()
                                         for k in ("source", "catches", "tolerance_why"))]
    checks.append({"check": "every test has a source, what it catches and a tolerance reason", "pass": not thin,
                   "details": thin or "ok"})
    return emit(all(c["pass"] for c in checks), {"tests": ids}, checks)


if __name__ == "__main__":
    sys.exit(main(sys.argv))
