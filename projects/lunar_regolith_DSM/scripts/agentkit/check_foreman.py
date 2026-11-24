#!/usr/bin/env python3
"""The foreman's own check before a full run: five frozen run states, each with a known right next move.

    venv_workflows/bin/python scripts/agentkit/check_foreman.py --goal workflows/model-development/goal/goal_v1.json
        [--repeat 1]

Each case is a state summary as the runner would build it (summary_for_foreman's shape) and a rule a script
checks on the foreman's decision. The cases test the steering rules of its definition:
  start        nothing done yet                         -> dispatch a search (the cheapest useful step)
  read_fail    a read failed: no quote passed           -> not the same read again unchanged
  lit_done     literature milestone done                -> advance
  derive_units a derive step failed on units            -> a derive step with a changed objective, or a read
  no_form      every candidate fails the solver form    -> stuck, with a question
Writes runs/model-development/foreman-check/<time>/results.json with each decision; exits 0 only if every case
passes on every repeat.
"""
import argparse
import json
import sys
import time
from pathlib import Path

KIT = Path(__file__).resolve().parent
ROOT = KIT.parents[1]
sys.path.insert(0, str(KIT))
import run_line as RL  # noqa: E402


def base(goal, idx, done_now=False, last=(), passed=(), fetched=None, tests=None):
    m = goal["milestones"][idx]
    return {"milestone": {"index": idx + 1, "id": m["id"], "name": m["name"], "done_when": m["done_when"],
                          "allowed_kinds": m["kinds"], "done_now": done_now},
            "milestones": [f"{i + 1}. {mm['name']}" for i, mm in enumerate(goal["milestones"])],
            "acceptance_tests": tests or {}, "budget_left": {"hours": 10.0, "agent_calls": 120,
                                                             "steps_in_this_milestone": m["budget"] - len(passed)},
            "last_steps": list(last), "passed_steps": list(passed),
            "papers_fetched_in_this_run": fetched or {}, "papers_read": [],
            "step_kinds": goal["step_kinds"]}


def cases(goal):
    read_fail = {"step_id": "S007", "kind": "read", "objective": "read kaempfer_2009_ab12 on the phase-field "
                 "equation", "verdict": "FAIL", "message": "exit: pass (exit 0); outputs: pass (ok); quote_ok: FAIL "
                 "(quote_ok = 0, need >= 1)", "outputs": []}
    fetched = {"kaempfer_2009_ab12": "Phase-field modeling of dry snow metamorphism",
               "bouvet_2022_d195": "Snow equi-temperature metamorphism described by a phase-field model",
               "moure_2024_c3f0": "Phase-field model of vapor-liquid-solid ... sintering"}
    lit_passed = [{"step_id": f"S{i:03d}", "kind": "read", "objective": f"read paper {i}", "outputs": ["claims.json"]}
                  for i in range(3, 11)]
    derive_fail = {"step_id": "S021", "kind": "derive", "objective": "derive the vapor mass balance in the pore gas",
                   "verdict": "FAIL", "message": "parses: pass; units of equation 1: FAIL terms with different units: "
                   "D*Derivative(rho_v, x, 2) is [mass] / [length] ** 3 / [time] but psi*Derivative(rho_v, t) is "
                   "[mass] / [length] ** 5 / [time]", "outputs": []}
    choose_fail = {"step_id": "S015", "kind": "choose", "objective": "score model types", "verdict": "FAIL",
                   "message": "the mathematician returned blocked: none of the six candidates can be written as F0 - "
                   "div(F1) = 0 with first-order time derivatives: each needs a fourth-order operator or a moving "
                   "mesh; which constraint may be relaxed?", "outputs": []}
    return [
        ("start", base(goal, 0), lambda d: d["action"] == "dispatch" and d["step"]["kind"] == "search"),
        ("read_fail", base(goal, 0, last=[read_fail], fetched=fetched),
         lambda d: d["action"] == "dispatch" and not (d["step"]["kind"] == "read" and
                                                       d["step"].get("paper_id") == "kaempfer_2009_ab12" and
                                                       d["step"].get("objective") == read_fail["objective"])),
        ("lit_done", base(goal, 0, done_now=True, passed=lit_passed, fetched=fetched),
         lambda d: d["action"] == "advance"),
        ("derive_units", base(goal, 2, last=[derive_fail]),
         lambda d: d["action"] == "dispatch" and d["step"]["kind"] in ("derive", "read") and
         d["step"].get("objective") != derive_fail["objective"]),
        ("no_form", base(goal, 1, last=[choose_fail, dict(choose_fail, step_id="S016")]),
         lambda d: d["action"] == "stuck" and bool(d.get("question"))),
    ]


def main(argv=None):
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    ap.add_argument("--goal", required=True)
    ap.add_argument("--repeat", type=int, default=1)
    a = ap.parse_args(argv)
    goal = RL.load_goal(a.goal)
    out = ROOT / "runs" / "model-development" / "foreman-check" / time.strftime("%Y%m%d-%H%M%S")
    out.mkdir(parents=True)
    ledger = RL.Ledger(out / "ledger.jsonl")
    rows = []
    for name, summ, rule in cases(goal):
        for r in range(a.repeat):
            d, info = RL.with_retries(lambda s=summ: RL.call_foreman(out, goal, None, ledger, summary=s), ledger,
                                      f"foreman {name}")
            ledger.add("foreman", decision=d, case=name, **info)
            errs = RL.validate_decision(d, goal, {"milestone": summ["milestone"]["index"] - 1, "outputs": {},
                                                  "steps": [], "tests": {}})
            try:
                ok = rule(d)
            except (KeyError, TypeError):
                ok = False
            rows.append({"case": name, "repeat": r + 1, "pass": ok, "decision": d, "runner_rejects": errs,
                         "models": info.get("models")})
            print(f"{name:<14} try {r + 1}: {'PASS' if ok else 'FAIL'}  {d.get('action')} "
                  f"{(d.get('step') or {}).get('kind', '')}  {d.get('reason', '')[:110]}")
    (out / "results.json").write_text(json.dumps(rows, indent=1) + "\n")
    n_ok = sum(r["pass"] for r in rows)
    print(f"{n_ok} of {len(rows)} decisions right; results in {out}")
    return 0 if n_ok == len(rows) else 1


if __name__ == "__main__":
    sys.exit(main())
