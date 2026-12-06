#!/usr/bin/env python3
"""Start shaggy-tester on the full run's acceptance-test work order, and install its tests after a PASS.

    venv_workflows/bin/python scripts/model_development/run_tester.py run [--feedback <file>]
    venv_workflows/bin/python scripts/model_development/run_tester.py install --from <tester run folder>

run: the work order is tasks/_templates/acceptance/task.json; the tester's inputs are the goal brief, the
parameters, the harness guide and the example files in that template's inputs/ folder, nothing else (never the
derivation, a model file or generated code). --feedback adds calibration failures (one per line) to the order.
install: copies the tester's tests/ into studies/full_run/tests/ (main checkout) and its option files into the
build checkout's inputs/geometry/full_run/ and inputs/experiment/full_run/. The user locks the list afterward.
"""
import argparse
import json
import shutil
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts" / "agentkit"))
sys.path.insert(0, str(ROOT / "scripts" / "model_development"))
import launch  # noqa: E402
from code_step import DEFAULT_CHECKOUT  # noqa: E402

TPL = ROOT / "workflows" / "model-development" / "agents" / "shaggy-tester" / "tasks" / "_templates" / "acceptance"
GOAL = ROOT / "workflows" / "model-development" / "goal"
DEST = ROOT / "studies" / "full_run" / "tests"


def run(feedback=None):
    task = json.loads((TPL / "task.json").read_text())
    task["task_id"] = f"acceptance_{time.strftime('%Y%m%d-%H%M%S')}"
    if feedback:
        task["goal"] = "revise_tests"
        task["feedback"] = [ln.strip() for ln in Path(feedback).read_text().splitlines() if ln.strip()]
    inputs = {"goal.md": GOAL / "goal_v1.md", "parameters.json": GOAL / "parameters.json",
              "harness.md": TPL / "harness.md"}
    inputs.update({p.name: p for p in sorted((TPL / "inputs").iterdir()) if p.is_file()})
    step = {"template": "acceptance", "task": task, "inputs": {k: str(v) for k, v in inputs.items()},
            "required": ["tests/tests.json"], "grader_args": []}
    verdict, run_dir = launch.run_agent("shaggy-tester", task["task_id"], step=step, timeout=3600)
    print(f"{verdict}: shaggy-tester; run folder {run_dir}")
    return 0 if verdict == "PASS" else 1


def install(src):
    tests = Path(src) / "workspace" / "tests"
    if not (tests / "tests.json").is_file():
        sys.exit(f"{tests}/tests.json not found")
    if DEST.exists():
        shutil.rmtree(DEST)
    shutil.copytree(tests, DEST, ignore=shutil.ignore_patterns("__pycache__", "opts"))
    co = Path(DEFAULT_CHECKOUT)
    for kind in ("geometry", "experiment"):
        d = co / "inputs" / kind / "full_run"
        d.mkdir(parents=True, exist_ok=True)
        for f in sorted((tests / "opts" / kind).glob("*.opts")):
            shutil.copyfile(f, d / f.name)
            print(f"installed {kind} {f.name}")
    print(f"installed tests into {DEST.relative_to(ROOT)}")
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--feedback")
    i = sub.add_parser("install")
    i.add_argument("--from", dest="src", required=True)
    a = ap.parse_args(argv)
    return run(a.feedback) if a.cmd == "run" else install(a.src)


if __name__ == "__main__":
    sys.exit(main())
