#!/usr/bin/env python3
"""A compact, script-made digest of a model-line run, for auditing how much outside help the run needed.

    python3 scripts/agentkit/run_digest.py --run runs/model-development/full-run/<id> [--out DIGEST.md]

From the run's ledger.jsonl (hash-chained events written by run_line.py) and from git, it lists:
- the milestones: steps tried, passed and failed;
- every stop of the runner and why;
- every input from outside the agents: user decisions (including those the main session made under a standing
  instruction from the user), budget and call extensions, goal changes, questions sent to the user and how they were
  closed;
- waits on the account's usage limit;
- every failed step, one line each, with the checks that failed;
- the commits made to the workflow, the runner, the agents and the tests while the run was open (changes made from
  outside the run).
Every number is counted here from those files; nothing is copied from model output. Written 2026-12-06 for the audit
of run 20261125-201254.
"""
import argparse
import collections
import datetime as dt
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
WATCHED = ["workflows/model-development", "scripts/agentkit", "scripts/model_development", "studies/run3_tests",
           "studies/full_run", "inputs"]


def short(s, n):
    s = " ".join(str(s).split())
    return s if len(s) <= n else s[: n - 1] + "…"


def main(argv=None):
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    ap.add_argument("--run", required=True)
    ap.add_argument("--out")
    a = ap.parse_args(argv)
    rdir = Path(a.run)
    ev = [json.loads(line) for line in open(rdir / "ledger.jsonl")]
    t0, t1 = ev[0]["time"], ev[-1]["time"]
    L = [f"# Digest of run {rdir.name}", "",
         f"Ledger: {len(ev)} events from {t0} to {t1}. Made by scripts/agentkit/run_digest.py.", ""]

    # milestones
    tried, passed = collections.Counter(), collections.Counter()
    kinds = collections.Counter()
    calls = 0
    for e in ev:
        if e["event"] == "step_end":
            tried[e["milestone_id"]] += 1
            kinds[(e["milestone_id"], e["kind"], e["verdict"])] += 1
            passed[e["milestone_id"]] += e["verdict"] == "PASS"
            calls += e.get("agent_calls", 0)
        elif e["event"] == "foreman":
            calls += 1
    L += ["## Milestones (steps tried / passed / failed)", ""]
    for m in tried:
        by_kind = ", ".join(f"{k} {kinds[(m, k, 'PASS')]}/{kinds[(m, k, 'PASS')] + sum(v for (mm, kk, vv), v in kinds.items() if mm == m and kk == k and vv != 'PASS')}"
                            for k in sorted({kk for (mm, kk, _) in kinds if mm == m}))
        L.append(f"- {m}: {tried[m]} / {passed[m]} / {tried[m] - passed[m]}  (by kind, passed/tried: {by_kind})")
    L += [f"- agent calls counted from the ledger: {calls}", ""]

    # stops
    stops = [e for e in ev if e["event"] == "stop"]
    L += [f"## Stops of the runner ({len(stops)})", ""]
    sk = collections.Counter(e.get("kind") for e in stops)
    L.append("By kind: " + ", ".join(f"{k} {v}" for k, v in sk.most_common()))
    L += [f"- {e['time'][:16]} [{e.get('kind')}] {short(e.get('why', ''), 300)}" for e in stops] + [""]

    # outside inputs
    L += ["## Inputs from outside the agents", ""]
    dec = [e for e in ev if e["event"] == "user_decision"]
    L += [f"### Recorded user decisions ({len(dec)})", ""]
    L += [f"- {e['time'][:16]} {short(e.get('text', ''), 900)}" for e in dec] + [""]
    ext = [e for e in ev if e["event"] in ("budget_extended", "calls_extended")]
    L += [f"### Budget and call extensions ({len(ext)})", ""]
    L += [f"- {e['time'][:16]} {e['event']} {e.get('milestone', '')} +{e.get('extra')}: {short(e.get('reason', ''), 400)}"
          for e in ext] + [""]
    gc = [e for e in ev if e["event"] == "goal_changed"]
    L += [f"### Goal changes ({len(gc)})", ""]
    L += [f"- {e['time'][:16]} to {Path(e.get('new_goal', '')).name}: {short(e.get('reason', ''), 600)}" for e in gc] + [""]
    qr = [e for e in ev if e["event"] == "question_raised"]
    qc = [e for e in ev if e["event"] == "question_closed"]
    by = collections.Counter(e.get("by") for e in qc)
    L += [f"### Questions: {len(qc)} closed (by {dict(by)}); {len(qr)} raised to the user", ""]
    for e in qr:
        L.append(f"- {e['time'][:16]} {short(e.get('text', ''), 500)}")
    for e in qc:
        if e.get("by") == "user":
            L.append(f"- answered by the user {e['time'][:16]}: {short(e.get('answer', ''), 400)}")
    L.append("")

    # waits and retries
    waits = [e for e in ev if e["event"] == "wait"]
    L += [f"## Waits on the usage limit: {len(waits)}, {sum(e.get('wait_s', 0) for e in waits) / 3600:.1f} h in all; "
          f"retries: {sum(e['event'] == 'retry' for e in ev)}; resumes: {sum(e['event'] == 'resume' for e in ev)}; "
          f"test results reset by a new model: {sum(e['event'] == 'tests_reset' for e in ev)}", ""]

    # failed steps
    fails = [e for e in ev if e["event"] == "step_end" and e["verdict"] != "PASS"]
    L += [f"## Failed steps ({len(fails)})", ""]
    for e in fails:
        bad = [c.get("check") for c in e.get("checks", []) if not c.get("pass")]
        L.append(f"- {e['step_id']} {e['milestone_id']}/{e['kind']} {e.get('test_id') or ''} failed {bad}: "
                 f"{short(e.get('message', ''), 260)}")
    L.append("")

    # outside commits
    since = dt.datetime.fromisoformat(t0).isoformat()
    log = subprocess.run(["git", "log", f"--since={since}", "--format=%ad %h %s", "--date=format:%Y-%m-%d %H:%M",
                          "--", *WATCHED], cwd=ROOT, capture_output=True, text=True).stdout.strip().splitlines()
    L += [f"## Commits to the workflow, runner, agents, tests and inputs while the run was open ({len(log)})", ""]
    L += [f"- {line}" for line in log] + [""]
    text = "\n".join(L) + "\n"
    if a.out:
        Path(a.out).write_text(text)
        print(f"wrote {a.out}: {len(text)} characters")
    else:
        sys.stdout.write(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
