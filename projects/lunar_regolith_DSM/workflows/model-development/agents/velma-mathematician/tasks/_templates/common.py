"""Shared helpers for the graders of run-time steps (choose, derive, model). Never shown to the agent.

A grader is called by the launcher as `grade.py <answer.json> <line run folder>`; the agent's working folder is
the `workspace/` next to answer.json, and the filled work order is `task.json` next to answer.json.

The check rerun (plan of 2026-11-23, step 7): each step of an answer names a function in scratch/check.py and says
what it printed. That text is the agent's own. Here the grader runs every named function again, offline, in a
macOS sandbox that may write only inside the working folder and temp, and records what really happened. A step
counts as checked only when its function ran without an exception in this rerun.
"""
import json
import subprocess
import sys
from pathlib import Path

PY = Path(__file__).resolve().parents[6] / "venv_workflows" / "bin" / "python"
RERUN_TIMEOUT_S = 240

RUNNER = r'''
import importlib.util, io, json, sys, traceback, contextlib
spec = importlib.util.spec_from_file_location("check", "scratch/check.py")
out = {}
try:
    with contextlib.redirect_stdout(io.StringIO()):
        m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
except Exception as e:
    print(json.dumps({"__import__": {"ok": False, "error": f"{type(e).__name__}: {e}"[:400]}})); sys.exit(0)
for name in json.loads(sys.argv[1]):
    buf = io.StringIO()
    try:
        with contextlib.redirect_stdout(buf):
            r = getattr(m, name)()
        ok = r is not False
        out[name] = {"ok": ok, "printed": buf.getvalue()[-400:], "returned": repr(r)[:100]}
    except Exception as e:
        out[name] = {"ok": False, "printed": buf.getvalue()[-300:], "error": f"{type(e).__name__}: {e}"[:400]}
print(json.dumps(out))
'''


def profile(workspace):
    ws = str(Path(workspace).resolve())
    return ("(version 1)(allow default)(deny network*)(deny file-write*)"
            f'(allow file-write* (subpath "{ws}") (subpath "/private/tmp") (subpath "/private/var/folders")'
            ' (literal "/dev/null"))')


def rerun_checks(workspace, names):
    """{function: {ok, printed, error}} from running each named check function again, sandboxed and offline."""
    workspace = Path(workspace)
    if not names:
        return {}
    if not (workspace / "scratch" / "check.py").is_file():
        return {n: {"ok": False, "error": "no scratch/check.py"} for n in names}
    cmd = ["sandbox-exec", "-p", profile(workspace), str(PY), "-I", "-c", RUNNER, json.dumps(sorted(set(names)))]
    try:
        p = subprocess.run(cmd, cwd=workspace, capture_output=True, text=True, timeout=RERUN_TIMEOUT_S)
        res = json.loads(p.stdout.strip().splitlines()[-1]) if p.stdout.strip() else {}
    except subprocess.TimeoutExpired:
        return {n: {"ok": False, "error": f"rerun timed out after {RERUN_TIMEOUT_S} s"} for n in names}
    except (ValueError, IndexError):
        return {n: {"ok": False, "error": f"rerun gave no result: {p.stderr.strip()[-300:]}"} for n in names}
    if "__import__" in res:
        return {n: {"ok": False, "error": "check.py does not import: " + res["__import__"]["error"]} for n in names}
    return res


def step_checks(answer, workspace):
    """(checked steps, total steps, details) for the answer's steps, from the rerun, not from the agent's text."""
    steps = answer.get("steps") or []
    names = [(s.get("check") or {}).get("function") for s in steps]
    res = rerun_checks(workspace, [n for n in names if n])
    rows, checked = [], 0
    for s, n in zip(steps, names):
        if not n:
            rows.append({"step": s.get("id"), "function": None, "rerun": "no check named"})
            continue
        r = res.get(n, {"ok": False, "error": "function not found"})
        checked += bool(r.get("ok"))
        rows.append({"step": s.get("id"), "function": n, "rerun_ok": bool(r.get("ok")),
                     "rerun_printed": r.get("printed", ""), "rerun_error": r.get("error")})
    return checked, len(steps), rows


def emit(check, ok, details, checks=None):
    print(json.dumps({"check": check, "pass": bool(ok), "details": details, "checks": checks or []}, default=str))
    return 0 if ok else 1


def load(argv):
    if len(argv) < 2:
        print("usage: grade.py <answer.json> [line run folder]", file=sys.stderr)
        sys.exit(2)
    answer_path = Path(argv[1]).resolve()
    answer = json.loads(answer_path.read_text())
    run_dir = answer_path.parent
    task = json.loads((run_dir / "task.json").read_text())
    return answer, task, run_dir, run_dir / "workspace"


def input_claims(workspace):
    """{claim id: claim} for every claim in the claims files the step was given (inputs/*claims.json)."""
    out = {}
    for f in sorted((Path(workspace) / "inputs").glob("*claims.json")):
        try:
            for c in json.loads(f.read_text()).get("claims", []):
                out[c["id"]] = c
        except (OSError, ValueError, KeyError):
            continue
    return out
