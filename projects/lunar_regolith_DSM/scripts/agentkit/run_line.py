#!/usr/bin/env python3
"""The line runner: one unattended full run of the model line (plan of 2026-11-23).

The runner owns the loop. On each pass it
 1. summarizes its ledger into the run's state;
 2. asks the foreman agent (no tools) for the next step;
 3. checks that decision against fixed rules (allowed kind for the milestone, inputs exist, budgets);
 4. runs the step: a script (search, fetch, read, codegen, test) or the mathematician through the launcher;
 5. grades the step with scripts and appends everything to the ledger;
 6. applies the stop rules, and loops.

    venv_workflows/bin/python scripts/agentkit/run_line.py start  --goal <goal.json> [--dev] [--fake <scenario.json>]
    venv_workflows/bin/python scripts/agentkit/run_line.py resume --run <run folder>
    venv_workflows/bin/python scripts/agentkit/run_line.py status --run <run folder>
    venv_workflows/bin/python scripts/agentkit/run_line.py report --run <run folder>

The ledger (ledger.jsonl) is the record: one JSON line per event, each with the hash of the line before it, so an
edit shows. The runner is its only writer; agents work in their own folders and cannot reach it. Everything else
(status, REPORT.md, the resume point) is computed from it.

Stops (each writes REPORT.md and exits; nothing waits for a person mid-run):
  success      every locked acceptance test passed and the demonstration ran;
  repeat       the same check failed twice in a row on the same objective;
  attempts     three attempts at one objective failed;
  milestone    a milestone used up its step budget;
  budget       the total working time (wall time minus stops and usage waits) or agent-call budget is spent;
  stuck        the foreman said it is stuck;
  usage_limit  the account's usage limit was reached (resume later: `run_line.py resume --run <folder>`);
  version      the Claude Code version changed during the run.
Retries: an overloaded API or a network error is retried after 60 s and again after 300 s; an answer that is not
valid against its schema is retried once; nothing that a grader or test failed is ever resent unchanged.
"""
import argparse
import datetime
import hashlib
import json
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

KIT = Path(__file__).resolve().parent
ROOT = KIT.parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(KIT))
import agentlib  # noqa: E402

PY = ROOT / "venv_workflows" / "bin" / "python"
CLAUDE_BIN = shutil.which("claude") or "claude"
LIMIT_RE = re.compile(r"(usage limit|hit your .*limit|5-hour limit|weekly limit|limit reached|resets? at)", re.I)
TRANSIENT_RE = re.compile(r"(overloaded|API Error: 5\d\d|\b529\b|ECONNRESET|ETIMEDOUT|ENOTFOUND|socket hang up|"
                          r"fetch failed|network error|Connection error)", re.I)
SCHEMA_RE = re.compile(r"(fails? (its )?schema|no structured answer|not valid against)", re.I)
RETRY_WAITS = (60, 300)
FOREMAN_TIMEOUT_S = 600


class Stop(Exception):
    def __init__(self, kind, why):
        super().__init__(f"{kind}: {why}")
        self.kind, self.why = kind, why


# ----------------------------------------------------------------------------------------------- the ledger
class Ledger:
    """Append-only, hash-chained JSON lines. Only the runner writes it."""

    def __init__(self, path):
        self.path = Path(path)
        self.events = []
        if self.path.exists():
            for line in self.path.read_text().splitlines():
                if line.strip():
                    self.events.append(json.loads(line))

    @staticmethod
    def digest(event):
        body = {k: v for k, v in event.items() if k != "hash"}
        return hashlib.sha256(json.dumps(body, sort_keys=True).encode()).hexdigest()

    def add(self, event_name, **fields):
        prev = self.events[-1]["hash"] if self.events else "0" * 64
        e = {"seq": len(self.events) + 1, "time": time.strftime("%Y-%m-%dT%H:%M:%S%z"), "event": event_name,
             **fields, "prev": prev}
        e["hash"] = self.digest(e)
        with self.path.open("a") as f:
            f.write(json.dumps(e) + "\n")
        self.events.append(e)
        return e

    def verify(self):
        """[] when the chain holds; else where it breaks."""
        prev, bad = "0" * 64, []
        for e in self.events:
            if e.get("prev") != prev or self.digest(e) != e.get("hash"):
                bad.append(f"event {e.get('seq')}: chain broken")
            prev = e.get("hash")
        return bad

    def of(self, kind):
        return [e for e in self.events if e["event"] == kind]


# ------------------------------------------------------------------------------------------------ the state
def state_of(ledger, goal):
    """Everything the loop and the foreman need, computed from the ledger alone (so resume needs nothing else)."""
    ms = goal["milestones"]
    st = {"milestone": 0, "steps_in_milestone": {m["id"]: 0 for m in ms}, "agent_calls": 0, "steps": [],
          "attempts": {}, "last_fail": {}, "outputs": {}, "tests": {}, "started": None, "seconds": 0.0,
          "questions": {}, "extra_budget": {}, "extra_calls": 0, "step_inputs": {}}
    for e in ledger.events:
        if e["event"] == "step_start":
            st["step_inputs"][e["step_id"]] = list((e.get("step") or {}).get("inputs") or [])
        if e["event"] == "run_start":
            st["started"] = e.get("epoch")
        elif e["event"] == "advance":
            st["milestone"] = e["to"]
        elif e["event"] == "step_end":
            st["steps"].append(e)
            st["steps_in_milestone"][e["milestone_id"]] = st["steps_in_milestone"].get(e["milestone_id"], 0) + 1
            st["agent_calls"] += e.get("agent_calls", 0)
            obj = e.get("objective_key")
            if e["verdict"] == "PASS":
                st["outputs"][e["step_id"]] = e.get("outputs", {})
                st["attempts"].pop(obj, None)
                st["last_fail"].pop(obj, None)
                if e["kind"] == "test":
                    st["tests"][e["test_id"]] = "PASS"
            else:
                st["attempts"][obj] = st["attempts"].get(obj, 0) + 1
                if e["kind"] == "test":
                    st["tests"][e["test_id"]] = "FAIL"
        elif e["event"] == "foreman":
            st["agent_calls"] += 1
        elif e["event"] == "tests_reset":
            st["tests"] = {}
        elif e["event"] == "tests_retest":
            # The user reruns named tests after changing them (2026-12-06): their results are cleared and the run
            # returns to the tests milestone, where the runner reruns every test without a result.
            for t in e["tests"]:
                st["tests"].pop(t, None)
            st["milestone"] = e["milestone_to"]
        elif e["event"] == "budget_extended" and e.get("milestone"):
            st["extra_budget"][e["milestone"]] = st["extra_budget"].get(e["milestone"], 0) + int(e["extra"])
        elif e["event"] == "calls_extended":
            st["extra_calls"] += int(e["extra"])
        elif e["event"] == "question_raised":
            st["questions"][e["qid"]] = {"id": e["qid"], "from_step": e.get("by", "foreman"), "to": e.get("to", "user"),
                                         "text": e["text"], "status": "open", "options": e.get("options") or []}
        elif e["event"] == "question_closed":
            q = st["questions"].get(e["qid"])
            if q:
                q.update(status=e["how"], closed_by=e.get("by"), answer=e.get("answer"))
        if e["event"] == "step_end":
            for i, q in enumerate(e.get("questions") or []):
                qid = f"{e['step_id']}.Q{i + 1}"
                st["questions"][qid] = {"id": qid, "from_step": e["step_id"], "to": q.get("to", "foreman"),
                                        "text": q["text"], "status": "open", "options": q.get("options") or []}
            if e["verdict"] == "PASS":
                for qid in e.get("closes") or []:
                    if st["questions"].get(qid, {}).get("status") == "open":
                        st["questions"][qid].update(status="step", closed_by=e["step_id"])
    if st["started"]:
        st["idle_seconds"] = idle_seconds(ledger.events)
        st["seconds"] = time.time() - st["started"] - st["idle_seconds"]
    return st


def event_epoch(e):
    return datetime.datetime.strptime(e["time"], "%Y-%m-%dT%H:%M:%S%z").timestamp()


def idle_seconds(events):
    """Time the run was not working (2026-11-26): from the last event before each resume to that resume (the run
    was stopped for the user, or had crashed), and the waits for a usage-limit reset. The time budget counts the
    rest. (Run 20261125-201254 stopped on 'wall time 19.1 h of 18 h', of which several hours were stops waiting
    for the user's answers and a crash.)"""
    user_written = ("user_decision", "budget_extended", "calls_extended", "goal_changed", "question_closed")  # at resume
    idle, last_work = 0.0, None
    for e in events:
        if e["event"] == "wait":
            idle += float(e.get("wait_s") or 0.0)
            last_work = None                    # the auto-resume after a wait is not counted a second time
        elif e["event"] == "resume":
            if last_work is not None:
                try:
                    idle += max(0.0, event_epoch(e) - event_epoch(last_work))
                except (KeyError, ValueError):
                    pass
            last_work = None
        elif not (e["event"] in user_written and e.get("by") == "user") and e["event"] not in user_written[:4]:
            last_work = e
    return idle


FETCHED_OK = ("added", "already_in_library")


def fetched_papers(state):
    """{paper_id: title} for the papers that passing fetch steps of THIS run brought into the library. Only these
    may be read: every paper, including any the user held back, has to be found by searching in the run."""
    out = {}
    for e in state["steps"]:
        if e["kind"] == "fetch" and e["verdict"] == "PASS" and "fetch.json" in (e.get("outputs") or {}):
            try:
                for p in json.loads(Path(e["outputs"]["fetch.json"]).read_text()).get("papers", []):
                    if p.get("status") in FETCHED_OK and p.get("paper_id"):
                        out[p["paper_id"]] = (p.get("title") or "")[:160]
            except (OSError, ValueError):
                continue
    return out


def search_candidates(state, n_steps=3, per_step=25):
    """Metadata of the candidates of the latest passing search steps (no abstracts): what the foreman picks from.
    Added after the first full run: the foreman could not choose papers it could not see."""
    out = []
    searches = [e for e in state["steps"] if e["kind"] == "search" and e["verdict"] == "PASS"][-n_steps:]
    for e in searches:
        try:
            c = json.loads(Path(e["outputs"]["candidates.json"]).read_text())
        except (OSError, ValueError, KeyError):
            continue
        for x in (c.get("candidates") or [])[:per_step]:
            out.append({"search_step": e["step_id"], "id": x.get("id"), "title": str(x.get("title", ""))[:140],
                        "year": x.get("year"), "sources": x.get("sources"), "in_zotero": x.get("in_zotero"),
                        "has_pdf": x.get("has_pdf") or x.get("arxiv_pdf"), "doi": x.get("doi"),
                        "arxiv_id": x.get("arxiv_id")})
    return out


MAX_QUESTIONS_PER_STEP = 5      # more are cut, with a note, so that one answer cannot flood the foreman
MAX_STEPS_PER_QUESTION = 2      # derive steps the foreman may spend on one question before it must answer or ask
QUESTION_GATED_MILESTONES = ("choice", "derivation", "model")


def open_questions(state):
    """Questions from agent answers that nobody has closed yet. Added after the first full run, whose
    mathematician asked exactly the question that would have found its factor-of-2 error, and nobody read it."""
    return [q for q in (state.get("questions") or {}).values() if q["status"] == "open"]


def answered_questions(state, n_other=8):
    """Closed questions with their answers, for the foreman: every answer by the user, and the latest n_other
    answered by the foreman or settled by a step."""
    closed = [q for q in (state.get("questions") or {}).values() if q["status"] != "open"]
    user = [q for q in closed if q["status"] == "user"]
    other = [q for q in closed if q["status"] != "user"][-n_other:]
    return [{"id": q["id"], "question": q["text"][:600], "closed_by": q["status"],
             "answer": (q.get("answer") or (f"settled by step {q.get('closed_by')}" if q["status"] == "step" else ""))[:800]}
            for q in user + other]


def normalize_questions(raw):
    """[{text, to}] from an answer's `questions` (strings count as questions for the foreman)."""
    out = []
    for q in raw or []:
        if isinstance(q, str):
            q = {"text": q, "to": "foreman"}
        if isinstance(q, dict) and str(q.get("text", "")).strip():
            item = {"text": str(q["text"])[:1500], "to": q.get("to") if q.get("to") in ("foreman", "user")
                    else "foreman"}
            opts = [str(o)[:200] for o in (q.get("options") or []) if str(o).strip()][:4]
            if len(opts) >= 2:          # answer options the user can pick from on a phone (user, 2026-11-25)
                item["options"] = opts
            out.append(item)
    if len(out) > MAX_QUESTIONS_PER_STEP:
        cut = len(out) - MAX_QUESTIONS_PER_STEP
        out = out[:MAX_QUESTIONS_PER_STEP]
        out[-1]["text"] += f" [the runner cut {cut} further question(s) from this answer]"
    return out


def write_needs_user(rdir, state, ids, reason):
    """<run>/needs_user.json: the questions that stopped the run, with their answer options, for the session that
    watches the run to put on the user's phone (user, 2026-11-25). Deleted by resume."""
    qs = state.get("questions") or {}
    rows = [{"id": q, "text": (qs.get(q) or {}).get("text", ""), "options": (qs.get(q) or {}).get("options") or [],
             "from": (qs.get(q) or {}).get("from_step", "")} for q in ids]
    (Path(rdir) / "needs_user.json").write_text(json.dumps({"reason": reason, "questions": rows}, indent=1) + "\n")


def signature(step_end):
    """What 'the same failure' means: the same grader or test and the same failed check names, numbers ignored."""
    checks = sorted(c.get("check", "?") for c in step_end.get("checks", []) if not c.get("pass"))
    return f"{step_end['kind']}:{step_end.get('test_id', '')}:{','.join(checks) or step_end.get('error', '')[:60]}"


def foreman_message(e):
    """A step's grade as the foreman sees it. For a failed step, the FAILED checks come first and in full, then
    the names of the checks that passed. (Run 2, steps S017-S018: the grade listed the passing checks first and was
    cut at 600 characters, so the foreman never saw the failing one and repaired the wrong thing.) Locked tests
    keep their own message, which states only the claim and the failure kind, never a number."""
    failed = [c for c in e.get("checks") or [] if not c.get("pass")]
    if str(e.get("message", "")).startswith("the mathematician returned blocked"):
        return e["message"][:1800]          # its questions are the message (run 2, S026/S027 showed 'grade: ')
    if e["verdict"] == "PASS" or not failed or e["kind"] in ("test", "demo"):
        return e.get("message", "")[:900]
    text = "FAILED: " + "; ".join(f"{c.get('check')}: {str(c.get('details', ''))[:500]}" for c in failed)
    passed = [str(c.get("check")) for c in e.get("checks") or [] if c.get("pass")]
    return (text + (" | passed: " + ", ".join(passed) if passed else ""))[:1800]


def summary_for_foreman(state, goal, ledger):
    """The state the foreman sees: milestone, done conditions, the last five steps with their grader messages,
    budgets left and the allowed step kinds. Paper text never appears here, only counts and ids."""
    ms = goal["milestones"][state["milestone"]]
    last = []
    for e in state["steps"][-5:]:
        last.append({"step_id": e["step_id"], "kind": e["kind"], "objective": e.get("objective"),
                     "verdict": e["verdict"], "message": foreman_message(e),
                     "outputs": sorted((e.get("outputs") or {}).keys())})
    passed = [{"step_id": e["step_id"], "kind": e["kind"], "objective": e.get("objective", "")[:160],
               "outputs": sorted((e.get("outputs") or {}).keys())} for e in state["steps"] if e["verdict"] == "PASS"]
    left = {"hours": round(goal["budget"]["hours"] - state["seconds"] / 3600, 2),
            "agent_calls": goal["budget"]["agent_calls"] + state.get("extra_calls", 0) - state["agent_calls"],
            "steps_in_this_milestone": milestone_budget(state, ms) - state["steps_in_milestone"][ms["id"]]}
    return {"milestone": {"index": state["milestone"] + 1, "id": ms["id"], "name": ms["name"],
                          "done_when": ms["done_when"], "allowed_kinds": ms["kinds"],
                          "done_now": milestone_done(state, goal, state["milestone"])},
            "milestones": [f"{i + 1}. {m['name']}" for i, m in enumerate(goal["milestones"])],
            "acceptance_tests": {t: state["tests"].get(t, "not run") for t in goal["tests"]["ids"]},
            "budget_left": left, "last_steps": last, "passed_steps": passed[-40:],
            "your_rejected_decisions": [{"decision": r.get("decision"), "why_rejected": r.get("reasons")}
                                        for r in ledger.events[-12:] if r.get("event") == "rejected"][-3:],
            "search_candidates": search_candidates(state),
            "papers_fetched_in_this_run": fetched_papers(state),
            "papers_read": sorted({e.get("paper_id_read") for e in state["steps"]
                                   if e["kind"] == "read" and e["verdict"] == "PASS"} - {None}),
            "open_questions": [{k: q[k] for k in ("id", "from_step", "to", "text")} for q in open_questions(state)],
            # Answers reach the foreman (run 2: the user's answer to S026.Q1 was in the ledger but never shown, and
            # the foreman asked the same question again). The user's answers always; the last 8 others.
            "answered_questions": answered_questions(state),
            # the user's decisions and budget grants recorded at a resume (2026-11-27: the foreman never saw them,
            # and twice repeated a route the user had just ruled out)
            "user_decisions": [{"time": e["time"], "decision": str(e.get("text") or e.get("reason") or "")[:1500]}
                               for e in ledger.events if e.get("event") in ("user_decision", "budget_extended",
                                                                             "calls_extended")][-5:],
            "how_to_close_questions": (
                "Every open question must be closed before a model step or advancing past the choice, derivation "
                "or model milestone. Close questions with action 'answer' (each answer cites the brief section it "
                "rests on, or defers a question to the user's after-run list), with a derive step whose `closes` "
                f"names them (at most {MAX_STEPS_PER_QUESTION} per question; they close when it passes), or with "
                "action 'ask_user', which stops the run until the user answers."),
            "step_kinds": goal["step_kinds"]}


def last_pass_seq(state, kind):
    seqs = [e["seq"] for e in state["steps"] if e["kind"] == kind and e["verdict"] == "PASS"]
    return max(seqs) if seqs else 0


def code_stale(state):
    """True when the latest passing model is newer than the latest passing code generation."""
    return last_pass_seq(state, "model") > last_pass_seq(state, "codegen")


def milestone_done(state, goal, idx):
    """The runner's own test of a milestone's done condition (the foreman's 'advance' is checked against it)."""
    m = goal["milestones"][idx]
    rule = m["done_rule"]
    passed = [e for e in state["steps"] if e["verdict"] == "PASS"]
    if rule["type"] == "count":
        n = sum(1 for e in passed if e["kind"] == rule["kind"] and e.get("counts", {}).get(rule.get("field", "ok"), 1)
                >= rule.get("min_each", 1))
        return n >= rule["min"]
    if rule["type"] == "pass_kind":
        done = any(e["kind"] == rule["kind"] for e in passed)
        return done and not (rule["kind"] == "codegen" and code_stale(state))
    if rule["type"] == "tests":
        return all(state["tests"].get(t) == "PASS" for t in goal["tests"]["ids"])
    if rule["type"] == "foreman":                       # e.g. derivation: the foreman judges completeness,
        return any(e["kind"] == rule["kind"] for e in passed)    # given at least one passing step of the kind
    raise ValueError(f"unknown done rule {rule}")


# ------------------------------------------------------------------------------------------------ the foreman
def foreman_schema(goal):
    kinds = sorted({k for m in goal["milestones"] for k in m["kinds"]})
    return {"type": "object", "additionalProperties": False, "required": ["action", "reason"],
            "properties": {
                "action": {"enum": ["dispatch", "advance", "stuck", "answer", "ask_user"]},
                "reason": {"type": "string", "maxLength": 900},
                "question": {"type": "string"},
                "options": {"type": "array", "items": {"type": "string", "maxLength": 200}, "maxItems": 4,
                            "description": "for ask_user with your own question: two to four answers the user can "
                                           "pick from (the user may also write another)"},
                "question_ids": {"type": "array", "items": {"type": "string"},
                                 "description": "for ask_user: the open question ids the user must answer"},
                "answers": {"type": "array", "items": {
                    "type": "object", "additionalProperties": False, "required": ["id"],
                    "properties": {"id": {"type": "string"},
                                   "answer": {"type": "string", "maxLength": 1200},
                                   "brief_section": {"type": "string",
                                                     "description": "the section of the goal brief the answer "
                                                                    "rests on, e.g. '4' or '6'"},
                                   "defer_to_user": {"type": "boolean",
                                                     "description": "true: not needed for this run; listed for "
                                                                    "the user after it"}}}},
                "step": {"type": "object", "additionalProperties": False, "required": ["kind", "objective"],
                         "properties": {
                             "kind": {"enum": kinds},
                             "objective": {"type": "string", "maxLength": 1500},
                             "inputs": {"type": "array", "items": {"type": "string"},
                                        "description": "step ids of passing steps, e.g. [\"S001\"]; all their "
                                                       "outputs are passed"},
                             "queries": {"type": "array", "items": {"type": "string"}},
                             "picks": {"type": "array", "items": {"type": "string"}},
                             "paper_id": {"type": "string"},
                             "questions": {"type": "array", "items": {"type": "string"}},
                             "closes": {"type": "array", "items": {"type": "string"},
                                        "description": "open question ids this step settles (closed when it "
                                                       "passes)"},
                             "test_id": {"type": "string"}}}}}


def call_foreman(rdir, goal, state, ledger, fake=None, summary=None):
    """One decision, from a tool-less headless session in an empty folder. Returns (decision, info).
    `summary` replaces the state computed from the ledger (used by the foreman's frozen-state check)."""
    n = len(ledger.of("foreman")) + 1
    summ = summary if summary is not None else summary_for_foreman(state, goal, ledger)
    prompt = ("# The goal brief\n\n" + (ROOT / goal["brief"]).read_text() + "\n\n# The run's state (JSON, written by "
              "the runner from its ledger)\n\n```json\n" + json.dumps(summ, indent=1)
              + "\n```\n\nReturn your one decision in the required JSON form.")
    (rdir / "foreman").mkdir(exist_ok=True)
    (rdir / "foreman" / f"{n:03d}_prompt.md").write_text(prompt)
    if fake is not None:
        d = fake["foreman"][min(n - 1, len(fake["foreman"]) - 1)]
        return d, {"seconds": 0.0, "fake": True, "models": ["fake"], "usage": {}}
    agent = agentlib.load_agent(ROOT / goal["foreman"])
    if agent["tools"]:
        raise Stop("config", f"the foreman must have no tools, has {agent['tools']}")
    schema = foreman_schema(goal)
    cmd = agentlib.command(agent, prompt, schema)
    cmd[0] = CLAUDE_BIN
    env = dict(agentlib.worker_env(), DISABLE_AUTOUPDATER="1")
    for k in [k for k in env if k.startswith("ANTHROPIC_API")]:
        env.pop(k)
    with tempfile.TemporaryDirectory(prefix="foreman_") as cwd:
        t0 = time.time()
        try:
            p = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, timeout=FOREMAN_TIMEOUT_S, env=env,
                               stdin=subprocess.DEVNULL)
            out, err = p.stdout, p.stderr
        except subprocess.TimeoutExpired as e:
            out, err = (e.stdout.decode() if isinstance(e.stdout, bytes) else e.stdout or ""), "timeout"
    (rdir / "foreman" / f"{n:03d}_transcript.jsonl").write_text(out)
    events = [json.loads(s) for s in out.splitlines() if s.strip().startswith("{")]
    result = next((e for e in reversed(events) if e.get("type") == "result"), {})
    uses = [c for e in events if e.get("type") == "assistant"
            for c in ((e.get("message") or {}).get("content") or []) if isinstance(c, dict)
            and c.get("type") == "tool_use" and c.get("name") != "StructuredOutput"]
    models = sorted((result.get("modelUsage") or {}).keys())
    info = {"seconds": round(time.time() - t0, 1), "models": models, "usage": result.get("usage"),
            "transcript": agentlib.rel(rdir / "foreman" / f"{n:03d}_transcript.jsonl")}
    text = f"{result.get('result', '')} {err}"
    if result.get("is_error") or not result:
        raise_for(text, "foreman call failed")
    if uses:
        raise Stop("barrier", f"the foreman used tools it does not have: {[u.get('name') for u in uses]}")
    if any(m != agent["model"] for m in models):
        raise Stop("model", f"foreman answered by {models}, pinned {agent['model']}")
    d = result.get("structured_output")
    if not isinstance(d, dict):
        raise Retryable("schema", "the foreman gave no structured decision")
    return d, info


class Retryable(Exception):
    def __init__(self, kind, why):
        super().__init__(f"{kind}: {why}")
        self.kind, self.why = kind, why


def raise_for(text, what):
    """Turn a failed call's text into the right exception: usage limit (stop), transient (retry), else retry once."""
    if LIMIT_RE.search(text or ""):
        raise Stop("usage_limit", f"{what}: {text.strip()[:300]}")
    if TRANSIENT_RE.search(text or ""):
        raise Retryable("transient", f"{what}: {text.strip()[:300]}")
    raise Retryable("schema", f"{what}: {text.strip()[:300]}")


def with_retries(fn, ledger, label):
    """Run fn(); transient errors wait 60 s then 300 s; a schema error is retried once; a usage limit stops."""
    schema_tries, transient = 0, 0
    while True:
        try:
            return fn()
        except Retryable as e:  # noqa: B904 - the Stop below replaces it on purpose
            if e.kind == "transient" and transient < len(RETRY_WAITS):
                ledger.add("retry", what=label, reason=e.why, wait_s=RETRY_WAITS[transient])
                time.sleep(RETRY_WAITS[transient])
                transient += 1
                continue
            if e.kind == "schema" and schema_tries < 1:
                ledger.add("retry", what=label, reason=e.why, wait_s=0)
                schema_tries += 1
                continue
            raise Stop("error", f"{label}: {e.why} (retries used)") from None


# ------------------------------------------------------------------------------------------------ validation
def normalize_inputs(d):
    """Accept 'S001/candidates.json' or 'S001 candidates.json' for the step id 'S001' (found in the first full run)."""
    step = d.get("step") if isinstance(d, dict) else None
    if isinstance(step, dict) and isinstance(step.get("inputs"), list):
        step["inputs"] = [re.split(r"[/\\ :]", str(i).strip())[0] for i in step["inputs"]]
    return d


def validate_decision(d, goal, state):
    """[] when the runner accepts the foreman's decision; else the reasons (the foreman sees them next call)."""
    normalize_inputs(d)
    errs = agentlib.validate(d, foreman_schema(goal))
    if errs:
        return errs
    m = goal["milestones"][state["milestone"]]
    opened = {q["id"] for q in open_questions(state)}
    if d["action"] == "advance":
        if opened and m["id"] in QUESTION_GATED_MILESTONES:
            return [f"advance refused: open questions {sorted(opened)} must be closed first"]
        return [] if milestone_done(state, goal, state["milestone"]) else \
            [f"advance refused: the done condition of milestone {m['id']} is not met ({m['done_when']})"]
    if d["action"] == "stuck":
        return [] if d.get("question") else ["stuck needs a question"]
    if d["action"] == "answer":
        errs = []
        for a in d.get("answers") or []:
            if a["id"] not in opened:
                errs.append(f"question {a['id']!r} is not open (open: {sorted(opened)})")
            elif not a.get("defer_to_user") and not (a.get("answer") and a.get("brief_section")):
                errs.append(f"answer to {a['id']} needs both `answer` and the `brief_section` it rests on, or "
                            "defer_to_user")
        return errs or ([] if d.get("answers") else ["answer needs `answers`"])
    if d["action"] == "ask_user":
        bad = [q for q in d.get("question_ids") or [] if q not in opened]
        if bad or not (d.get("question_ids") or d.get("question")):
            return [f"ask_user needs open question ids, or a question (open: {sorted(opened)}; not open: {bad})"]
        return []
    s = d.get("step") or {}
    if s.get("kind") not in m["kinds"]:
        return [f"kind {s.get('kind')!r} is not allowed in milestone {m['id']} (allowed: {m['kinds']})"]
    if s["kind"] == "model" and opened:
        return [f"a model step needs every question closed first; open: {sorted(opened)}"]
    for qid in s.get("closes") or []:
        if qid not in opened:
            return [f"closes: question {qid!r} is not open"]
        tried = sum(1 for e in state["steps"] if qid in (e.get("closes") or []))
        if tried >= MAX_STEPS_PER_QUESTION:
            return [f"question {qid} already had {tried} steps; answer it from the brief or ask the user"]
    missing = [i for i in s.get("inputs", []) if i not in state["outputs"]]
    if missing:
        return [f"inputs {missing} are not passing steps"]
    spec = goal["step_kinds"][s["kind"]]
    need = [f for f in spec.get("needs", []) if not s.get(f)]
    if need:
        return [f"kind {s['kind']} needs {need}"]
    if s["kind"] == "read" and s.get("paper_id") not in fetched_papers(state):
        return [f"paper {s.get('paper_id')!r} was not fetched in this run; fetch it first (papers fetched: "
                f"{sorted(fetched_papers(state))})"]
    if s.get("test_id") and s["test_id"] not in goal["tests"]["ids"] + [goal["tests"].get("demo")]:
        return [f"test {s['test_id']!r} is not in the locked list"]
    return []


# ------------------------------------------------------------------------------------------------- executors
def fill_argv(argv, mapping):
    out = []
    for a in argv:
        if a == "{queries}":
            for q in mapping["queries"]:
                out += ["--query", q]
            continue
        for k, v in mapping.items():
            if isinstance(v, str):
                a = a.replace("{" + k + "}", v)
        out.append(a)
    return out


def run_script(argv, cwd, log, timeout):
    t0 = time.time()
    try:
        p = subprocess.run(argv, cwd=cwd, capture_output=True, text=True, timeout=timeout, stdin=subprocess.DEVNULL)
        code, out, err = p.returncode, p.stdout, p.stderr
    except subprocess.TimeoutExpired:
        code, out, err = None, "", f"timeout after {timeout} s"
    Path(log).write_text(f"$ {' '.join(argv)}\n--- stdout\n{out}\n--- stderr\n{err}\n")
    return code, out, err, round(time.time() - t0, 1)


def execute(step, sid, sdir, goal, state, rdir, fake=None):
    """Run one step. Returns a dict: verdict, message, outputs {name: path}, checks, counts, agent_calls."""
    kind = step["kind"]
    spec = goal["step_kinds"][kind]
    sdir.mkdir(parents=True, exist_ok=True)
    if fake is not None:
        r = dict(fake["steps"].get(sid) or fake["steps"].get(kind) or {"verdict": "PASS"})
        if r.get("raise") == "usage_limit" and not (sdir / ".fake_limit_raised").exists():
            (sdir / ".fake_limit_raised").write_text("")      # a fake limit lifts after one wait, as a real one does
            raise Stop("usage_limit", "fake usage limit")
        out = sdir / f"{kind}.json"
        body = {"fake": True}
        if kind == "fetch":
            body["papers"] = [{"pick": pid, "status": "added", "paper_id": pid, "title": f"fake {pid}"}
                              for pid in fake.get("fetch_papers", [f"p{i}" for i in range(10)])]
        out.write_text(json.dumps(body) + "\n")
        return {"verdict": r.get("verdict", "PASS"), "message": r.get("message", ""), "checks": r.get("checks", []),
                "outputs": {next(iter(spec.get("outputs") or {kind: 0})): str(out)}, "counts": r.get("counts", {}),
                "agent_calls": 1 if spec["by"] == "agent" else 0,
                "questions": normalize_questions(r.get("questions"))}
    inputs = {}
    wanted = list(step.get("inputs", []))
    if kind == "model":
        # A model step inherits what the last passing model step rested on (its inputs and that step itself), so a
        # rebuild never loses the derivations its parameters and functions cite (2026-11-30: run 3's repair lost a
        # step to this four times: S121, S136, S140, S153).
        last = next((e["step_id"] for e in reversed(state["steps"]) if e["kind"] == "model" and e["verdict"] == "PASS"),
                    None)
        if last:
            for i in state.get("step_inputs", {}).get(last, []) + [last]:
                if i not in wanted and i in state["outputs"]:
                    wanted.append(i)
    for i in wanted:
        for path in state["outputs"][i].values():
            inputs[f"{i}_{Path(path).name}"] = path
    if spec["by"] == "script":
        mapping = {"sdir": str(sdir), "rdir": str(rdir), "root": str(ROOT), "py": str(PY),
                   "queries": step.get("queries", []), "picks": ",".join(step.get("picks", [])),
                   "paper_id": step.get("paper_id", ""), "test_id": step.get("test_id", ""),
                   "inputs": json.dumps(inputs), "objective": step["objective"]}
        if kind == "read":
            (sdir / "questions.json").write_text(json.dumps({"questions": step.get("questions", [])}) + "\n")
        for k, v in list(inputs.items()):
            if k.endswith(spec.get("input_file", "\0")):
                mapping["input_file"] = v
        argv = fill_argv(spec["argv"], mapping)
        code, out, err, secs = run_script(argv, ROOT, sdir / "script.log", spec.get("timeout_s", 3600))
        text = f"{out}\n{err}"
        if code is None:
            return {"verdict": "FAIL", "message": err, "checks": [{"check": "timeout", "pass": False}],
                    "outputs": {}, "counts": {}, "agent_calls": 0}
        outputs = {n: str(sdir / f) for n, f in spec.get("outputs", {}).items() if (sdir / f).exists()}
        grade = grade_script_step(kind, spec, code, text, outputs, sdir)
        if kind in ("test", "demo") and grade["verdict"] != "PASS":
            # The agents never see a test's measured or expected numbers (they would be an answer key to tune
            # constants against; blind review 2026-11-23): only which test failed and what it claims.
            grade["message"] = (f"locked test {step.get('test_id')} FAILED ({failure_kind(sdir)}). It checks: "
                                f"{test_claim(goal, step.get('test_id'))} The measured and expected numbers are in the "
                                "run record and are not shown to agents.")
        return {**grade, "outputs": outputs if grade["verdict"] == "PASS" else outputs, "agent_calls":
                spec.get("agent_calls_per_step", 0), "seconds": secs}
    # an agent step: the mathematician through the launcher, with a work order filled from the template
    import launch
    tpl = json.loads((ROOT / spec["template_task"]).read_text())
    task = {**tpl, "task_id": f"{rdir.name}_{sid}_{kind}",
            "statement": tpl["statement"].replace("{objective}", step["objective"])}
    files = {"goal.md": str(ROOT / goal["brief"])}
    if goal.get("parameters"):
        files["parameters.json"] = str(ROOT / goal["parameters"])
    for name, rel in (spec.get("extra_inputs") or {}).items():
        files[name] = str(Path(rel) if Path(rel).is_absolute() else (ROOT / rel).resolve())
    files.update(inputs)
    st = {"template": spec["template"], "task": task, "inputs": files, "required": spec.get("required", []),
          "grader_args": [str(rdir)]}

    def call():
        verdict, run_dir = launch.run_agent(goal["mathematician"], task["task_id"], runs_root=sdir, step=st,
                                            dev=goal.get("_dev", False))
        man = json.loads((run_dir / "manifest.json").read_text())
        if verdict == "ERROR":
            raise_for(" ".join(man.get("problems", [])) + " " +
                      ((run_dir / "stderr.txt").read_text() if (run_dir / "stderr.txt").exists() else ""),
                      f"mathematician step {sid}")
        return verdict, run_dir, man
    try:
        verdict, run_dir, man = call()
    except launch.LaunchError as e:
        raise Stop("config", f"launcher refused step {sid}: {e}") from None
    grade = json.loads((run_dir / "grade.json").read_text()) if (run_dir / "grade.json").exists() else {}
    outputs = {}
    if verdict == "PASS":
        outputs["answer.json"] = str(run_dir / "answer.json")
        for f in spec.get("required", []):
            if (run_dir / "workspace" / f).exists():
                outputs[Path(f).name] = str(run_dir / "workspace" / f)
    checks = grade.get("checks") or [{"check": "grade", "pass": bool(grade.get("pass")),
                                      "details": str(grade.get("details", ""))[:400]}]
    msg = "; ".join(f"{c.get('check')}: {'pass' if c.get('pass') else 'FAIL'} {str(c.get('details', ''))[:200]}"
                    for c in checks)
    try:
        questions = normalize_questions(json.loads((run_dir / "answer.json").read_text()).get("questions"))
    except (OSError, ValueError):
        questions = []
    return {"verdict": "PASS" if verdict == "PASS" else "FAIL", "message": msg if verdict != "ABSTAIN" else
            "the mathematician returned blocked: " + "; ".join(q["text"] for q in questions),
            "checks": checks, "outputs": outputs, "counts": {}, "agent_calls": 1,
            "run": agentlib.rel(run_dir), "questions": questions}


NUMBER_RE = re.compile(r"[-+]?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?")


def failure_kind(sdir):
    """What kind of failure a locked test had, in words, with no measured or expected number (added after the
    first full run, whose foreman read five setup crashes as a physics failure):
    - 'setup crashed: <the setup's last message>' (the test never reached a simulation);
    - 'the simulation did not finish' (a timeout, or a solver exit without a check);
    - 'the physics check failed' (the run finished and the check judged it)."""
    try:
        r = json.loads((sdir / "result.json").read_text())
    except (OSError, ValueError):
        return "no result was written"
    err = str(r.get("error") or "")
    if err.startswith("setup failed"):
        why = ""
        m = re.search(r"see (\S+_setup\.log)", err)
        if m and Path(m.group(1)).exists():
            lines = [x.strip() for x in Path(m.group(1)).read_text().splitlines() if x.strip()]
            why = NUMBER_RE.sub("#", lines[-1])[:200] if lines else ""
        return f"setup crashed before any simulation: {why or 'no message'}"
    chk = r.get("check")
    if not chk or (isinstance(chk, dict) and chk.get("error")):
        # Say why, without a physics number (run 2: the foreman read a solver divergence as a kinetics error):
        # how far the simulation got, and the nonlinear solver's own reason from the run log.
        m = re.search(r"stopped at t = ([0-9.eE+-]+) s before t_final = ([0-9.eE+-]+) s", str((chk or {}).get("error")))
        reasons = []
        for log in sorted(Path(sdir).glob("*/*.log")):
            if not log.name.endswith("_setup.log"):
                reasons += re.findall(r"DIVERGED_[A-Z_]+", log.read_text(errors="replace"))
        if m:
            pct = 100 * float(m.group(1)) / float(m.group(2))
            why = (f"the nonlinear solver did not converge ({reasons[-1]}, {len(reasons)} failed solves)"
                   if reasons else "no solver message")
            return f"the simulation stopped at {pct:.0f} % of its simulated time: {why}"
        return "the simulation did not finish, or its check could not read it"
    return "the physics check failed"


def test_claim(goal, test_id):
    try:
        tests = json.loads((ROOT / goal["tests"]["tests_json"]).read_text())["tests"]
        return next(t.get("claim", "") for t in tests if t["id"] == test_id)
    except (OSError, ValueError, StopIteration, KeyError):
        return "(claim not found)"


def grade_script_step(kind, spec, code, text, outputs, sdir):
    """A script step passes when the script exits 0, writes its outputs, and its own JSON summary says so."""
    checks = [{"check": "exit", "pass": code == 0, "details": f"exit {code}"}]
    missing = [n for n in spec.get("outputs", {}) if n not in outputs]
    checks.append({"check": "outputs", "pass": not missing, "details": f"missing {missing}" if missing else "ok"})
    counts = {}
    sumf = spec.get("summary")
    if sumf and (sdir / sumf).exists():
        try:
            summ = json.loads((sdir / sumf).read_text())
            for name, (field, minimum) in spec.get("min_counts", {}).items():
                v = summ.get(field, 0)
                counts[name] = v
                checks.append({"check": name, "pass": v >= minimum, "details": f"{field} = {v}, need >= {minimum}"})
            if "pass_field" in spec:
                ok = bool(summ.get(spec["pass_field"]))
                checks.append({"check": "verdict", "pass": ok, "details": str(summ.get("details", ""))[:400]})
        except (OSError, ValueError) as e:
            checks.append({"check": "summary", "pass": False, "details": f"unreadable: {e}"})
    if kind == "fetch" and "fetch.json" in outputs:
        try:
            papers = json.loads(Path(outputs["fetch.json"]).read_text()).get("papers", [])
            usable = [p for p in papers if p.get("status") in FETCHED_OK and p.get("paper_id")]
            counts["papers"] = len(usable)
            checks.append({"check": "papers fetched", "pass": bool(usable),
                           "details": ", ".join(f"{p.get('pick')}: {p.get('status')}" for p in papers)[:400]})
        except (OSError, ValueError) as e:
            checks.append({"check": "fetch.json", "pass": False, "details": str(e)})
    ok = all(c["pass"] for c in checks)
    tail = " ".join(text.strip().splitlines()[-3:])[:400]
    msg = "; ".join(f"{c['check']}: {'pass' if c['pass'] else 'FAIL'} ({c['details']})" for c in checks)
    return {"verdict": "PASS" if ok else "FAIL", "message": msg + ("" if ok else f"; last output: {tail}"),
            "checks": checks, "counts": counts}


# ---------------------------------------------------------------------------------------------- the loop
def objective_key(step):
    return f"{step['kind']}:{step.get('test_id') or step.get('paper_id') or step['objective'][:80]}"


def milestone_budget(state, m):
    """A milestone's step budget: the goal's, plus any extension the user granted on resume (in the ledger)."""
    return m["budget"] + (state.get("extra_budget") or {}).get(m["id"], 0)


def check_stops(state, goal, ledger, version, fake):
    if state["seconds"] > goal["budget"]["hours"] * 3600:
        raise Stop("budget", f"working time {state['seconds'] / 3600:.1f} h of {goal['budget']['hours']} h "
                             f"(stopped and waiting time not counted: {state.get('idle_seconds', 0) / 3600:.1f} h)")
    if state["agent_calls"] >= goal["budget"]["agent_calls"] + state.get("extra_calls", 0):
        raise Stop("budget", f"{state['agent_calls']} agent calls of {goal['budget']['agent_calls']}")
    m = goal["milestones"][state["milestone"]]
    # A milestone whose done condition is met is never stopped for its budget: the foreman still has to advance
    # (run 2, S028 passed the model file on the last step and the run stopped anyway).
    if state["steps_in_milestone"][m["id"]] >= milestone_budget(state, m) and \
            not milestone_done(state, goal, state["milestone"]):
        raise Stop("milestone", f"milestone {m['id']} used its {milestone_budget(state, m)} steps")
    if not fake:
        now = claude_version()
        if now != version:
            raise Stop("version", f"Claude Code changed from {version} to {now} during the run")


def claude_version():
    return subprocess.run([CLAUDE_BIN, "--version"], capture_output=True, text=True,
                          stdin=subprocess.DEVNULL).stdout.strip()


def after_step(state, goal, end):
    """Stop rules that look at the step just finished."""
    if end["verdict"] == "PASS":
        return
    key = end["objective_key"]
    same = [e for e in state["steps"] if e.get("objective_key") == key][-2:]
    # A locked test runs once per model, so two failures in a row are two models failing it: the repair loop at
    # work, not a stuck step (2026-11-30, overnight repair run). The attempts limit below still applies.
    if end.get("kind") == "test":
        same = []
    if len(same) == 2 and all(e["verdict"] != "PASS" for e in same) and signature(same[0]) == signature(same[1]):
        raise Stop("repeat", f"the same check failed twice in a row on {key}: {signature(same[1])}")
    if end.get("kind") != "test" and state["attempts"].get(key, 0) >= goal["max_attempts"]:
        raise Stop("attempts", f"{goal['max_attempts']} attempts at {key} failed")      # tests: the step budget


def latest_pass(state, kind):
    ids = [e["step_id"] for e in state["steps"] if e["kind"] == kind and e["verdict"] == "PASS"]
    return ids[-1] if ids else None


def auto_steps(state, goal):
    """Steps the runner takes without asking: after a passing model, regenerate the code; after passing code,
    run every locked test not yet passed, then the demonstration."""
    m = goal["milestones"][state["milestone"]]
    if m.get("auto") in ("code", "tests", "demo") and code_stale(state):
        return {"kind": "codegen", "objective": "regenerate and build the code from the latest model",
                "inputs": [latest_pass(state, "model")]}
    if m.get("auto") == "tests":
        for t in goal["tests"]["ids"]:
            if state["tests"].get(t) is None:
                return {"kind": "test", "objective": f"run locked acceptance test {t}", "test_id": t, "inputs": []}
    if m.get("auto") == "demo" and not any(e["kind"] == "demo" and e["verdict"] == "PASS" for e in state["steps"]):
        return {"kind": "demo", "objective": "run the demonstration case", "test_id": goal["tests"]["demo"],
                "inputs": []}
    return None


def loop(rdir, goal, ledger, fake=None):
    version = None if fake else claude_version()
    if not ledger.of("run_start"):
        ledger.add("run_start", epoch=time.time(), goal=goal["_goal_file"], goal_sha256=goal["_goal_sha"],
                   brief_sha256=agentlib.sha256(ROOT / goal["brief"]), git_commit=git_head(),
                   claude_code=version, fake=bool(fake), dev=goal.get("_dev", False))
    else:
        ledger.add("resume", claude_code=version, git_commit=git_head())
    rejections = 0
    while True:
        state = state_of(ledger, goal)
        if state["milestone"] >= len(goal["milestones"]):
            raise Stop("success", "every milestone is done")
        m = goal["milestones"][state["milestone"]]
        if m.get("auto") and milestone_done(state, goal, state["milestone"]):
            ledger.add("advance", to=state["milestone"] + 1, by="runner", note=f"{m['id']} done")
            continue
        check_stops(state, goal, ledger, version, fake)
        step = auto_steps(state, goal)
        if step is None:
            d, info = with_retries(lambda st=state: call_foreman(rdir, goal, st, ledger, fake), ledger, "foreman")
            ledger.add("foreman", decision=d, **info)
            errs = validate_decision(d, goal, state)
            if errs:
                rejections += 1
                ledger.add("rejected", decision=d, reasons=errs)
                if rejections >= goal.get("max_rejections", 4):
                    raise Stop("stuck", f"{rejections} foreman decisions in a row were rejected: {errs}")
                continue
            rejections = 0
            if d["action"] == "stuck":
                raise Stop("stuck", d["question"])
            if d["action"] == "advance":
                ledger.add("advance", to=state["milestone"] + 1, by="foreman", reason=d["reason"])
                continue
            if d["action"] == "answer":
                for a in d["answers"]:
                    ledger.add("question_closed", qid=a["id"], how="deferred" if a.get("defer_to_user") else "answer",
                               by="foreman", answer=a.get("answer"), brief_section=a.get("brief_section"))
                continue
            if d["action"] == "ask_user":
                ids = d.get("question_ids") or []
                if not ids:                 # the foreman's own question: recorded, so --answer can close it
                    qid = f"F{len(ledger.of('foreman')):03d}.Q1"
                    opts = [str(o)[:200] for o in (d.get("options") or []) if str(o).strip()][:4]
                    ledger.add("question_raised", qid=qid, text=d["question"][:1500], to="user", by="foreman",
                               options=opts if len(opts) >= 2 else [])
                    ids = [qid]
                write_needs_user(rdir, state_of(ledger, goal), ids, d["reason"])
                raise Stop("needs_user", f"questions {ids} need the user ({d['reason'][:300]}); answer with: "
                           f"run_line.py resume --run {rdir} " + " ".join(f'--answer "{q}=..."' for q in ids))
            step = d["step"]
            step.setdefault("inputs", [])
        sid = f"S{len(ledger.of('step_end')) + 1:03d}"
        sdir = rdir / "steps" / f"{sid}_{step['kind']}"
        ledger.add("step_start", step_id=sid, milestone_id=m["id"], step=step)
        try:
            r = execute(step, sid, sdir, goal, state, rdir, fake)
        except Retryable as e:
            r = {"verdict": "FAIL", "message": e.why, "checks": [{"check": e.kind, "pass": False}], "outputs": {},
                 "counts": {}, "agent_calls": 1, "error": e.why}
        end = ledger.add("step_end", step_id=sid, milestone_id=m["id"], kind=step["kind"],
                         objective=step["objective"], objective_key=objective_key(step),
                         test_id=step.get("test_id", ""), paper_id_read=step.get("paper_id"),
                         closes=step.get("closes") or [], **r)
        state = state_of(ledger, goal)
        after_step(state, goal, end)
        if step["kind"] in ("model",) and r["verdict"] == "PASS":
            # a new model makes every earlier test result stale
            ledger.add("tests_reset", reason=f"new model from {sid}")


def git_head():
    return subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True, text=True).stdout.strip()


# ----------------------------------------------------------------------------------------- report, status
def report(rdir, goal, ledger, stop=None):
    st = state_of(ledger, goal)
    lines = [f"# Run report: {rdir.name}", "",
             "Generated by `scripts/agentkit/run_line.py` from `ledger.jsonl`; edits here are not records.", ""]
    stops = ledger.of("stop")
    s = stop or (stops[-1] if stops else None)
    if s:
        lines += [f"**Stopped: {s['kind']}.** {s['why']}", ""]
    chain = ledger.verify()
    lines += [f"Ledger: {len(ledger.events)} events; hash chain {'verifies' if not chain else 'BROKEN: ' + str(chain)}",
              f"Wall time {st['seconds'] / 3600:.2f} h; agent calls {st['agent_calls']}", "",
              "## Milestones", ""]
    for i, m in enumerate(goal["milestones"]):
        mark = "done" if i < st["milestone"] else "current" if i == st["milestone"] else "not reached"
        lines.append(f"{i + 1}. {m['name']}: {mark}; steps used {st['steps_in_milestone'][m['id']]} of {milestone_budget(st, m)}")
    lines += ["", "## Acceptance tests", ""]
    lines += [f"- {t}: {st['tests'].get(t, 'not run')}" for t in goal["tests"]["ids"]]
    lines += ["", "## Steps", "", "| Step | Kind | Objective | Verdict | Message |", "|---|---|---|---|---|"]
    for e in st["steps"]:
        msg = (e.get("message") or "").replace("|", "/").replace("\n", " ")[:220]
        obj = (e.get("objective") or "").replace("|", "/").replace("\n", " ")[:120]
        lines.append(f"| {e['step_id']} | {e['kind']} | {obj} | {e['verdict']} | {msg} |")
    lines += ["", "## Foreman decisions", ""]
    for e in ledger.of("foreman"):
        d = e["decision"]
        lines.append(f"- {d.get('action')} {(d.get('step') or {}).get('kind', '')}: {d.get('reason', '')[:300]}")
    rej = ledger.of("rejected")
    if rej:
        lines += ["", "## Decisions the runner rejected", ""] + [f"- {r['reasons']}" for r in rej]
    qs = list(state_of(ledger, goal)["questions"].values())
    if qs:
        lines += ["", "## Questions the agents asked, and how each was closed", ""]
        for q in qs:
            how = {"open": "OPEN", "answer": "answered by the foreman", "deferred": "deferred to the user",
                   "step": f"settled by step {q.get('closed_by')}", "user": "answered by the user"}[q["status"]]
            ans = f" Answer: {q['answer']}" if q.get("answer") else ""
            lines.append(f"- {q['id']} (to {q['to']}; {how}): {q['text'][:600]}{ans[:600]}")
        later = [q for q in qs if q["status"] in ("open", "deferred") or q["to"] == "user"]
        if later:
            lines += ["", "### Scooby-Doo, where are you? (questions for the user)", ""] + \
                     [f"- {q['id']}: {q['text'][:600]}" for q in later]
    held = goal.get("held_back") or []
    if held:
        fetched = fetched_papers(st)
        lines += ["", "## Papers held back from the starting library (the run had to find them)", ""]
        for h in held:
            hit = sorted(pid for pid in fetched if held_back_match(pid, h["paper_id_prefix"]))
            lines.append(f"- {h['label']}: {'found and fetched as ' + ', '.join(hit) if hit else 'not fetched'}"
                         " (matched by first author and year)")
    lines += ["", "## Not checked by any script", "",
              "- Whether the chosen model type is the best one (the scores are the mathematician's judgment).",
              "- Whether a quoted claim supports the use made of it (the quote is checked, the paraphrase is not).",
              "- Terms of model.json that no acceptance test is sensitive to: every term is 'consistent, not "
              "validated' until removing it makes a locked test fail.",
              "- The ice-grain contact angle, the absence of a gas film between ice and grain, and ice staying out "
              "of grains: NOT VALIDATED by any locked test; the demonstration's check reports them (film_gas_over_psi, "
              "ice_inside_grain) for the user to read.",
              "- Transport in a temperature gradient, the ice conductivity, and front kinetics above supersaturation "
              "1e-3: not tested.", ""]
    (rdir / "REPORT.md").write_text("\n".join(lines) + "\n")


def held_back_match(pid, prefix):
    """A fetched paper id matches a held-back paper's "author_year" prefix when it starts with the prefix, or starts
    with the first author and carries the year (2026-11-29: run 3 fetched Yu, Chen & Thornton 2012 as
    yu_chen_thornton_2012 and the report said "not fetched")."""
    if pid.startswith(prefix):
        return True
    author, _, year = prefix.partition("_")
    return bool(year) and pid.startswith(author + "_") and f"_{year}" in pid


def status(rdir, goal, ledger):
    st = state_of(ledger, goal)
    m = goal["milestones"][min(st["milestone"], len(goal["milestones"]) - 1)]
    print(f"run {rdir.name}   {st['seconds'] / 3600:.2f} h of {goal['budget']['hours']} h   "
          f"agent calls {st['agent_calls']} of {goal['budget']['agent_calls']}")
    print(f"milestone {st['milestone'] + 1}/{len(goal['milestones'])}: {m['name']}  "
          f"(steps {st['steps_in_milestone'][m['id']]} of {milestone_budget(st, m)})")
    starts, ends = ledger.of("step_start"), ledger.of("step_end")
    if len(starts) > len(ends):
        s = starts[-1]
        print(f"now: {s['step_id']} {s['step']['kind']}: {s['step']['objective'][:100]}")
    print("last steps:")
    for e in st["steps"][-5:]:
        print(f"  {e['step_id']} {e['kind']:<8} {e['verdict']:<5} {(e.get('message') or '')[:90]}")
    print("per milestone (tried / passed / failed):")
    for mm in goal["milestones"]:
        es = [e for e in st["steps"] if e["milestone_id"] == mm["id"]]
        print(f"  {mm['name']:<28} {len(es):>3} / {sum(e['verdict'] == 'PASS' for e in es):>3} / "
              f"{sum(e['verdict'] != 'PASS' for e in es):>3}")
    stops = ledger.of("stop")
    if stops:
        print(f"STOPPED: {stops[-1]['kind']}: {stops[-1]['why']}")
    print("tests: " + ", ".join(f"{t} {st['tests'].get(t, '-')}" for t in goal["tests"]["ids"]))


def load_goal(path, dev=False):
    g = json.loads(Path(path).read_text())
    g["_goal_file"] = agentlib.rel(Path(path).resolve())
    g["_goal_sha"] = agentlib.sha256(path)
    g["_dev"] = dev
    return g


def notify(text):
    try:
        subprocess.run(["osascript", "-e", f'display notification "{text[:180]}" with title "Model line run"'],
                       capture_output=True, timeout=10)
    except Exception:  # noqa: BLE001 - a missing notifier never stops the run
        pass


MAX_WAITS = 12
WAIT_DEFAULT_S = 1800


def usage_wait_seconds(text):
    """Seconds to wait after a usage-limit stop: until the reset time when the message gives one as a Unix time
    (the 'limit reached|<epoch>' form), plus two minutes; otherwise 30 minutes. Never less than 5 minutes."""
    m = re.search(r"\|(\d{10})\b", text or "")
    if m:
        return max(300, min(6 * 3600, int(m.group(1)) - time.time() + 120))
    # 'resets 2:30am' (local clock time; the form the first full run met, 2026-11-24)
    m = re.search(r"resets?\s+(?:at\s+)?(\d{1,2})(?::(\d{2}))?\s*([ap]m)\b", text or "", re.I)
    if m:
        hour = int(m.group(1)) % 12 + (12 if m.group(3).lower() == "pm" else 0)
        now = time.localtime()
        target = time.mktime((now.tm_year, now.tm_mon, now.tm_mday, hour, int(m.group(2) or 0), 0, 0, 0, -1))
        if target <= time.time():
            target += 24 * 3600
        return max(300, min(6 * 3600, target - time.time() + 120))
    return WAIT_DEFAULT_S


def main(argv=None):
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("start")
    s.add_argument("--goal", required=True)
    s.add_argument("--runs-root", default=str(ROOT / "runs" / "model-development" / "full-run"))
    s.add_argument("--dev", action="store_true", help="allow uncommitted files; the run is marked dev")
    s.add_argument("--fake", help="scenario JSON for tests: scripted foreman decisions and step results")
    s.add_argument("--auto-resume", action="store_true", help="after a usage-limit stop, wait for the reset "
                   "(or 30 min) and resume, at most 12 times; every wait is in the ledger")
    for name in ("resume", "status", "report"):
        p = sub.add_parser(name)
        p.add_argument("--run", required=True)
        if name == "resume":
            p.add_argument("--fake")
            p.add_argument("--auto-resume", action="store_true")
            p.add_argument("--answer", action="append", default=[], metavar="QID=TEXT",
                           help="the user's answer to an open question (after a needs_user stop); repeatable")
            p.add_argument("--extend", action="append", default=[], metavar="MILESTONE=STEPS",
                           help="the user grants a milestone more steps (after a milestone stop); recorded in the "
                                "ledger with --reason")
            p.add_argument("--extend-calls", type=int, metavar="N",
                           help="the user grants N more agent calls for the whole run (after a budget stop; "
                                "2026-11-27); recorded in the ledger with --reason")
            p.add_argument("--reason", help="why the user granted the extension (required with --extend)")
            p.add_argument("--new-goal", metavar="GOAL.json",
                           help="continue the run under a new goal file (the user's decision, with --reason); the "
                                "old goal is kept in the run folder and the change is a ledger event")
            p.add_argument("--decision", help="a user decision to record before resuming (e.g. overriding a "
                                              "repeat stop); written to the ledger as by the user")
            p.add_argument("--retest", help="comma-separated locked test ids to rerun (the user changed them); "
                                            "clears their results and returns to the tests milestone; with --reason")
    a = ap.parse_args(argv)
    if a.cmd == "start":
        goal = load_goal(a.goal, a.dev)
        rdir = Path(a.runs_root) / time.strftime("%Y%m%d-%H%M%S")
        rdir.mkdir(parents=True)
        shutil.copyfile(a.goal, rdir / "goal.json")
        (rdir / "goal_path.txt").write_text(str(Path(a.goal).resolve()) + "\n")
    else:
        rdir = Path(a.run).resolve()
        new_goal = getattr(a, "new_goal", None)
        if new_goal:
            # The user continues a run under a new goal (2026-11-29: run 3 gets an acceptance-test milestone).
            # The old goal is kept next to the ledger and the change is a ledger event, so the record stays whole.
            if not a.reason:
                sys.exit("--new-goal needs --reason (it is recorded in the ledger as the user's decision)")
            load_goal(new_goal)
            old_sha = agentlib.sha256(rdir / "goal.json")
            shutil.copyfile(rdir / "goal.json", rdir / f"goal_{old_sha[:12]}.json")
            shutil.copyfile(new_goal, rdir / "goal.json")
            (rdir / "goal_path.txt").write_text(str(Path(new_goal).resolve()) + "\n")
        goal = load_goal((rdir / "goal_path.txt").read_text().strip())
        if agentlib.sha256(rdir / "goal.json") != goal["_goal_sha"]:
            sys.exit("the goal file changed since the run started; refusing")
    ledger = Ledger(rdir / "ledger.jsonl")
    if getattr(a, "new_goal", None):
        ledger.add("goal_changed", by="user", reason=a.reason, old_goal=f"goal_{old_sha[:12]}.json",
                   new_goal=str(Path(a.new_goal).resolve()), new_sha=goal["_goal_sha"])
    if getattr(a, "extend", None):
        if not a.reason:
            sys.exit("--extend needs --reason (it is recorded in the ledger as the user's decision)")
        ids = {m["id"] for m in goal["milestones"]}
        for item in a.extend:
            mid, _, n = item.partition("=")
            if mid not in ids or not n.isdigit() or not 0 < int(n) <= 20:
                sys.exit(f"--extend {item!r}: need MILESTONE=STEPS with a milestone id {sorted(ids)} and 1-20 steps")
            ledger.add("budget_extended", milestone=mid, extra=int(n), by="user", reason=a.reason)
    if getattr(a, "extend_calls", None):
        if not a.reason:
            sys.exit("--extend-calls needs --reason (it is recorded in the ledger as the user's decision)")
        if not 0 < a.extend_calls <= 200:
            sys.exit("--extend-calls: 1-200 agent calls")
        ledger.add("calls_extended", extra=int(a.extend_calls), by="user", reason=a.reason)
    if getattr(a, "decision", None):
        ledger.add("user_decision", text=a.decision, by="user")
    if getattr(a, "retest", None):
        if not a.reason:
            sys.exit("--retest needs --reason (it is recorded in the ledger as the user's decision)")
        ids = [t.strip() for t in a.retest.split(",") if t.strip()]
        bad = [t for t in ids if t not in goal["tests"]["ids"]]
        idx = [i for i, m in enumerate(goal["milestones"]) if m.get("auto") == "tests"]
        if bad or not ids or not idx:
            sys.exit(f"--retest: unknown test ids {bad}, none given, or the goal has no tests milestone")
        lock = ROOT / Path(goal["tests"]["tests_json"]).with_suffix(".json.lock")
        ledger.add("tests_retest", tests=ids, milestone_to=idx[0], by="user", reason=a.reason,
                   tests_lock_sha256=agentlib.sha256(lock) if lock.is_file() else None)
    if getattr(a, "answer", None):
        st = state_of(ledger, goal)
        for item in a.answer:
            qid, _, text = item.partition("=")
            if st["questions"].get(qid.strip(), {}).get("status") != "open" or not text.strip():
                sys.exit(f"--answer {item!r}: {qid!r} is not an open question, or the answer is empty")
            ledger.add("question_closed", qid=qid.strip(), how="user", by="user", answer=text.strip())
        if not any(q["status"] == "open" and q["to"] == "user" for q in state_of(ledger, goal)["questions"].values()):
            (rdir / "needs_user.json").unlink(missing_ok=True)
    if a.cmd == "status":
        status(rdir, goal, ledger)
        return 0
    if a.cmd == "report":
        report(rdir, goal, ledger)
        print(f"wrote {rdir / 'REPORT.md'}")
        return 0
    fake = json.loads(Path(a.fake).read_text()) if getattr(a, "fake", None) else None
    if fake:
        global RETRY_WAITS
        RETRY_WAITS = (0, 0)
    print(f"run folder: {rdir}")
    waits = 0
    while True:
        try:
            loop(rdir, goal, ledger, fake)
            return 0                                # not reached: the loop ends only by a Stop
        except Stop as e:
            if e.kind == "usage_limit" and getattr(a, "auto_resume", False) and waits < MAX_WAITS:
                waits += 1
                wait_s = usage_wait_seconds(e.why)
                ledger.add("wait", reason=e.why, wait_s=wait_s, wait_number=waits, max_waits=MAX_WAITS)
                print(f"Ruh-roh: usage limit; waiting {wait_s / 60:.0f} min, then resuming ({waits} of {MAX_WAITS})")
                time.sleep(0 if fake else wait_s)
                continue
            return finish(rdir, goal, ledger, e, fake)


def finish(rdir, goal, ledger, e, fake):
    ledger.add("stop", kind=e.kind, why=e.why)
    report(rdir, goal, ledger)
    msg = ("Scooby-Doo, where are you? " if e.kind in ("stuck", "repeat", "attempts", "milestone", "needs_user") else
           "Ruh-roh: " if e.kind != "success" else "Scooby-Dooby-Doo! ") + f"{e.kind}: {e.why}"
    print(msg)
    if e.kind == "usage_limit":
        print(f"resume later with: venv_workflows/bin/python scripts/agentkit/run_line.py resume --run {rdir}")
    if not fake:
        notify(msg)
    return 0 if e.kind == "success" else 2

if __name__ == "__main__":
    sys.exit(main())
