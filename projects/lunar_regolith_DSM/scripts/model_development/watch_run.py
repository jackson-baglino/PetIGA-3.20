#!/usr/bin/env python3
"""Follow a full run live: the runner's ledger events and the current agent's tool calls, as they happen.

    venv_workflows/bin/python scripts/model_development/watch_run.py [--run <run folder>] [--every 3]

Run it in a second terminal; stop it with Ctrl-C (it also ends when the run stops). Read-only: it never writes to
the run. What it can show:
- every ledger event: foreman decisions and their reasons, step starts and grades, questions and how they were
  closed, waits and stops;
- every tool call of the agent working right now (from the step's guard.jsonl, which the guard hook writes as
  each call happens): files read, scripts run, files written, and whether the guard allowed it.
What it cannot show: an agent's own text and reasoning, which reach the run folder only when its step ends
(transcript.jsonl), and the paper text the reader sees (untrusted, never printed).
"""
import argparse
import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RUNS = ROOT / "runs" / "model-development" / "full-run"


def short(text, n=150):
    text = " ".join(str(text).split())
    return text if len(text) <= n else text[:n - 1] + "…"


def ledger_line(e):
    k = e["event"]
    t = e.get("time", "")[11:19]
    if k == "foreman":
        d = e.get("decision") or {}
        step = d.get("step") or {}
        what = f"{d.get('action')} {step.get('kind', '')}".strip()
        return f"{t} FOREMAN   {what}: {short(d.get('reason', ''), 220)}"
    if k == "step_start":
        s = e.get("step") or {}
        return f"{t} START     {e['step_id']} {s.get('kind')}: {short(s.get('objective', ''), 200)}"
    if k == "step_end":
        q = len(e.get("questions") or [])
        return (f"{t} {e['verdict']:<9} {e['step_id']} {e['kind']}"
                f"{' (' + str(q) + ' questions)' if q else ''}: {short(e.get('message', ''), 200)}")
    if k == "question_closed":
        return f"{t} QUESTION  {e['qid']} closed ({e.get('how')}, brief {e.get('brief_section')}): " \
               f"{short(e.get('answer', ''), 160)}"
    if k == "question_raised":
        return f"{t} QUESTION  {e['qid']} raised by {e.get('by')}: {short(e.get('text', ''), 160)}"
    if k == "rejected":
        return f"{t} REJECTED  {short(e.get('reasons'), 200)}"
    if k in ("advance", "stop", "wait", "resume", "tests_reset", "retry"):
        rest = {x: e[x] for x in e if x in ("to", "by", "kind", "why", "reason", "wait_s", "note")}
        return f"{t} {k.upper():<9} {short(json.dumps(rest), 220)}"
    return None


def guard_line(g, workspace):
    inp = g.get("input") or {}
    what = inp.get("command") or inp.get("file_path") or inp.get("pattern") or ""
    what = str(what).replace(str(workspace) + "/", "")
    ok = "" if g.get("allowed", True) else f"  DENIED: {g.get('reason')}"
    return f"{g.get('time', '')[11:19]}   agent {g.get('tool'):<6} {short(what, 160)}{ok}"


def main(argv=None):
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    ap.add_argument("--run", help="run folder (default: the newest full run)")
    ap.add_argument("--every", type=float, default=3.0)
    a = ap.parse_args(argv)
    rdir = Path(a.run) if a.run else sorted(p for p in RUNS.iterdir() if p.is_dir() and p.name[:2] == "20")[-1]
    print(f"watching {rdir.name} (Ctrl-C to stop)", flush=True)
    seen_ledger, seen_guard = 0, {}
    while True:
        lines = (rdir / "ledger.jsonl").read_text().splitlines() if (rdir / "ledger.jsonl").exists() else []
        stop = False
        for raw in lines[seen_ledger:]:
            e = json.loads(raw)
            out = ledger_line(e)
            if out:
                print(out, flush=True)
            stop = stop or e["event"] == "stop"
        seen_ledger = len(lines)
        for g in sorted((rdir / "steps").glob("*/*/guard.jsonl")):
            glines = g.read_text().splitlines()
            for raw in glines[seen_guard.get(g, 0):]:
                try:
                    print(guard_line(json.loads(raw), g.parent / "workspace"), flush=True)
                except ValueError:
                    continue
            seen_guard[g] = len(glines)
        if stop:
            print("the run stopped; see REPORT.md in the run folder", flush=True)
            return 0
        time.sleep(a.every)


if __name__ == "__main__":
    try:
        sys.exit(main())
    except KeyboardInterrupt:
        sys.exit(0)
