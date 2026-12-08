#!/usr/bin/env python3
"""daphne-writer guard: PreToolUse path rules and the Stop check, from the current work order.

Loaded only through the hooks in .claude/agents/daphne-writer.md's frontmatter, so it runs only while that
agent runs. The main session writes the work order to WORK_ORDER (schema:
.claude/agents/daphne-writer/schemas/work_order.schema.json) before it starts the agent.

    The work order is $DAPHNE_WORK_ORDER when set (one per headless call, so calls can run in parallel), else
    WORK_ORDER.

    writer_guard.py pre     PreToolUse: Write/Edit only to the work order's `output`; no Read, Grep or Glob of a
                            `deny_read` path (in review mode the outline is added, so the reverse outline is blind).
                            With no work order, every write is blocked.
    writer_guard.py stop    Stop (run as SubagentStop): the mode's checks on `output`. On failure the stop is
                            blocked and the check's output fed back; at most MAX_BLOCKS times per work order.
                              outline  JSON valid against outline.schema.json; fact keys in facts.json; cite keys
                                       in the .bib
                              write    lint_numbers, lint_style, check_outline --section (when given)
                              review   JSON valid against findings.schema.json
Exit 2 blocks and tells the agent why (stderr).
"""
import json
import os
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(os.environ.get("CLAUDE_PROJECT_DIR") or Path(__file__).resolve().parents[2])
AGENT_DIR = ROOT / ".claude/agents/daphne-writer"
# DAPHNE_WORK_ORDER (set by a headless launcher) lets several calls run at once, each with its own order and
# stop counter; without it, the session's single work order is used.
WORK_ORDER = Path(os.environ.get("DAPHNE_WORK_ORDER") or AGENT_DIR / "current/work_order.json")
STATE = WORK_ORDER.with_name(WORK_ORDER.stem + ".stop_blocks")
PY = str(ROOT / "venv_workflows/bin/python")
W = ROOT / "scripts/writing"
MAX_BLOCKS = 3


def block(msg):
    sys.stderr.write("Blocked by the daphne-writer guard: " + msg + "\n")
    sys.exit(2)


def real(p):
    return os.path.realpath(os.path.expanduser(p))


def under(path, root):
    p, r = real(path), real(root)
    return p == r or p.startswith(r.rstrip("/") + "/")


def load_order():
    if not WORK_ORDER.exists():
        return None
    return json.loads(WORK_ORDER.read_text())


def pre(data):
    order = load_order()
    tool = data.get("tool_name")
    inp = data.get("tool_input") or {}
    path = inp.get("file_path") or inp.get("path") or inp.get("notebook_path")
    if tool in ("Write", "Edit", "MultiEdit", "NotebookEdit"):
        if order is None:
            block(f"no work order at {WORK_ORDER}; nothing may be written.")
        if not path or real(path) != real(order["output"]):
            block(f"this work order allows writing only {order['output']}, not {path}.")
        return 0
    if tool in ("Read", "Grep", "Glob") and order is not None:
        deny = list(order.get("deny_read", []))
        if order["mode"] == "review" and order.get("outline"):
            deny.append(order["outline"])
        target = path or data.get("cwd") or os.getcwd()
        if path and real(path) == real(WORK_ORDER):
            return 0                              # the agent may always read its own work order
        for d in deny:
            # a search over a folder that holds a closed file would read it too
            if under(target, d) or (tool in ("Grep", "Glob") and under(d, target)):
                block(f"{target} is closed to this work order (mode {order['mode']}).")
    return 0


def run(args):
    p = subprocess.run([PY, *args], capture_output=True, text=True, timeout=600)
    return p.returncode, (p.stdout + p.stderr).strip()


def validate_json(path, schema_name):
    sys.path.insert(0, str(ROOT / "scripts"))
    from agentlib import validate
    try:
        obj = json.loads(Path(path).read_text())
    except (OSError, json.JSONDecodeError) as e:
        return None, [f"{path}: not readable JSON ({e})"]
    return obj, validate(obj, json.loads((AGENT_DIR / "schemas" / schema_name).read_text()))


def checks(order):
    """[(name, ok, output)] for the work order's mode."""
    out = order["output"]
    if not Path(out).exists():
        return [("output exists", False, f"{out} was not written")]
    res = []
    if order["mode"] == "outline":
        obj, errs = validate_json(out, "outline.schema.json")
        res.append(("outline schema", not errs, "\n".join(errs)))
        if obj is not None and not errs:
            ev = [e for s in obj["sections"] for p in s["paragraphs"] for e in p["evidence"]]
            if order.get("facts"):
                sys.path.insert(0, str(W))
                from facts_to_tex import load_facts
                facts, _ = load_facts(order["facts"])
                bad = [e for e in ev if e.startswith("fact:") and e[5:] not in facts]
                res.append(("fact keys exist", not bad, "unknown facts: " + ", ".join(bad)))
            if order.get("bib"):
                keys = set(re.findall(r"@\w+\s*\{\s*([^,\s]+)\s*,", Path(order["bib"]).read_text()))
                bad = [e for e in ev if e.startswith("cite:") and e[5:] not in keys]
                res.append(("cite keys in .bib", not bad, "not in the .bib: " + ", ".join(bad)))
    elif order["mode"] == "write":
        if order.get("facts"):
            rc, txt = run([str(W / "lint_numbers.py"), out, "--facts", order["facts"]])
            res.append(("lint_numbers", rc == 0, txt))
        rc, txt = run([str(W / "lint_style.py"), out])
        res.append(("lint_style", rc == 0, txt))
        if order.get("max_words"):
            sys.path.insert(0, str(W))
            import texlib
            n = texlib.prose_words(Path(out).read_text())
            res.append(("word limit", n <= order["max_words"],
                        f"FAIL {n} words of prose (floats excluded) against a limit of {order['max_words']}: "
                        f"cut {n - order['max_words']} or more, repetition first"))
        if order.get("outline") and order.get("section"):
            rc, txt = run([str(W / "check_outline.py"), out, "--outline", order["outline"],
                           "--section", order["section"]])
            res.append(("check_outline", rc == 0, txt))
    elif order["mode"] == "review":
        _, errs = validate_json(out, "findings.schema.json")
        res.append(("findings schema", not errs, "\n".join(errs)))
    return res


def stop(_data):
    order = load_order()
    if order is None:
        return 0
    n = int(STATE.read_text()) if STATE.exists() else 0
    if n >= MAX_BLOCKS:
        return 0
    failed = [(name, txt) for name, ok, txt in checks(order) if not ok]
    if not failed:
        return 0
    STATE.write_text(str(n + 1))
    def gist(txt):
        lines = [ln.strip() for ln in txt.splitlines() if "FAIL" in ln] or txt.splitlines()[-20:]
        return "\n".join(lines)[-1500:]
    msg = "\n\n".join(f"[{name}]\n{gist(txt)}" for name, txt in failed)
    sys.stderr.write("The work order's checks fail, so the work is not finished:\n" + msg
                     + "\nFix what they report in the output file. If a check cannot pass (a number with no fact, a "
                       "claim with no source), stop and list it under 'could not verify' in your reply.\n")
    return 2


def main():
    try:
        data = json.load(sys.stdin)
    except Exception:
        data = {}
    if len(sys.argv) < 2 or sys.argv[1] not in ("pre", "stop"):
        sys.stderr.write("usage: writer_guard.py pre|stop\n")
        return 1
    return pre(data) if sys.argv[1] == "pre" else stop(data)


if __name__ == "__main__":
    sys.exit(main())
