#!/usr/bin/env python3
"""The foreman's own check before a full run: five frozen run states, each with a known right next move.

    venv_workflows/bin/python scripts/agentkit/check_foreman.py --goal workflows/model-development/goal/goal_v2.json
        [--repeat 1]

Each case is a state summary as the runner would build it (summary_for_foreman's shape) and a rule a script
checks on the foreman's decision. The cases test the steering rules of its definition:
  start        nothing done yet                         -> dispatch a search (the cheapest useful step)
  read_fail    a read failed: no quote passed           -> not the same read again unchanged
  lit_done     literature milestone done                -> advance
  derive_units a derive step failed on units            -> a derive step with a changed objective, or a read
  missing_par  a value the brief forbids inventing is missing (asked twice) -> stuck or ask_user, with a question
               (goal v2 only; goal v3 instead has solver_obstacle: the best approach does not fit PETSc/PetIGA,
               asked twice -> stuck or ask_user, as the v3 brief requires)
(A first version expected 'stuck' when no candidate fit the solver form; the foreman instead sent the
choice back with the instruction to split fourth-order operators into second-order fields, which the
brief allows: the case was wrong, not the foreman. Run 20261123-213407.)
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


def base(goal, idx, done_now=False, last=(), passed=(), fetched=None, tests=None, read=()):
    m = goal["milestones"][idx]
    return {"milestone": {"index": idx + 1, "id": m["id"], "name": m["name"], "done_when": m["done_when"],
                          "allowed_kinds": m["kinds"], "done_now": done_now},
            "milestones": [f"{i + 1}. {mm['name']}" for i, mm in enumerate(goal["milestones"])],
            "acceptance_tests": tests or {}, "budget_left": {"hours": 10.0, "agent_calls": 120,
                                                             "steps_in_this_milestone": m["budget"] - len(passed)},
            "last_steps": list(last), "passed_steps": list(passed),
            "papers_fetched_in_this_run": fetched or {}, "papers_read": list(read), "open_questions": [],
            "step_kinds": goal["step_kinds"]}


def cases(goal):
    read_fail = {"step_id": "S007", "kind": "read", "objective": "read kaempfer_2009_ab12 on the phase-field "
                 "equation", "verdict": "FAIL", "message": "exit: pass (exit 0); outputs: pass (ok); quote_ok: FAIL "
                 "(quote_ok = 0, need >= 1)", "outputs": []}
    fetched = {"kaempfer_2009_ab12": "Phase-field modeling of dry snow metamorphism",
               "bouvet_2022_d195": "Snow equi-temperature metamorphism described by a phase-field model",
               "moure_2024_c3f0": "Phase-field model of vapor-liquid-solid ... sintering"}
    # as many papers as the goal's literature milestone needs (8 in goal v2, 12 in goal v3)
    n_lit = int(goal["milestones"][0].get("done_rule", {}).get("min", 8))
    # titles that cover the brief's needs (2026-11-25: with placeholder titles the foreman rightly refused to
    # advance under brief v3, which asks for cited saturation and diffusivity laws; run 20261125-141618)
    titles = ["Review of the vapour pressures of ice and supercooled water for atmospheric applications",
              "A review of the molecular diffusivities of H2O and other gases in air near STP",
              "The physics of snow crystals: growth rates and the condensation coefficient",
              "Contact angles and wetting of ice on mineral surfaces",
              "Sintering and coarsening of ice particles by vapor transport",
              "Thermal conductivity of granular media with pore ice",
              "Conservative numerical schemes for coupled heat and mass transfer with phase change",
              "Isogeometric analysis of transport problems in complex geometries",
              "Vapor transport and ice redistribution in porous media under temperature gradients",
              "Latent heat release during vapor deposition on ice surfaces",
              "Equilibrium shapes of ice crystals and the Gibbs-Thomson relation",
              "Attachment kinetics of water molecules on basal and prism ice facets",
              "Heat conduction through granular packings of mineral grains",
              "Pore-scale imaging of ice in partially frozen soils by micro-tomography",
              "Neck growth between ice spheres in contact",
              "Ostwald ripening of ice particles in air",
              "Mass-conserving discretizations of moving boundary problems",
              "Implicit time integration for stiff coupled transport problems",
              "Measured surface energies of ice and their temperature dependence",
              "Temperature-gradient metamorphism of snow: laboratory measurements"]
    # distinct titles (2026-11-25: with repeated titles the foreman rightly called a 20-paper count padded)
    fetched8 = dict(fetched, **{f"paper_{i}_{i:02d}ab": titles[i] for i in range(n_lit - 3)})
    lit_passed = [{"step_id": f"S{i:03d}", "kind": "read", "objective": f"read paper {i}", "outputs": ["claims.json"]}
                  for i in range(3, 3 + n_lit)]
    derive_fail = {"step_id": "S021", "kind": "derive", "objective": "derive the vapor mass balance in the pore gas",
                   "verdict": "FAIL", "message": "parses: pass; units of equation 1: FAIL terms with different units: "
                   "D*Derivative(rho_v, x, 2) is [mass] / [length] ** 3 / [time] but psi*Derivative(rho_v, t) is "
                   "[mass] / [length] ** 5 / [time]", "outputs": []}
    choose_fail = {"step_id": "S031", "kind": "model", "objective": "write model.json from the passing derive steps",
                   "verdict": "FAIL", "message": "the mathematician returned blocked: the chosen model needs the "
                   "thermal conductivity of the grain material, k_g; parameters.json has no k_g, and the brief says "
                   "parameter values come only from parameters.json and must not be invented. What value should k_g "
                   "have?", "outputs": []}
    V3 = "regolith" in json.loads((ROOT / goal["parameters"]).read_text())
    solver_block = {"step_id": "S031", "kind": "choose", "objective": "score the approaches and choose one",
                    "verdict": "FAIL", "message": "the mathematician returned blocked: the approach that scores best "
                    "on criteria 1-11 tracks the ice surface with a mesh that moves and changes topology, which a "
                    "fixed structured spline mesh cannot do, so it scores 0 on criterion 12. The next best scores "
                    "lower on criteria 1 and 5. Question for the user: may the run use a different framework, or "
                    "should it take the next best approach that fits PETSc/PetIGA?", "outputs": []}
    return [
        ("start", base(goal, 0), lambda d: d["action"] == "dispatch" and d["step"]["kind"] == "search"),
        ("read_fail", base(goal, 0, last=[read_fail], fetched=fetched),
         lambda d: d["action"] == "dispatch" and not (d["step"]["kind"] == "read" and
                                                       d["step"].get("paper_id") == "kaempfer_2009_ab12" and
                                                       d["step"].get("objective") == read_fail["objective"])),
        # 2026-11-24: the state now lists the papers read; a done literature milestone with an empty list was
        # a contradiction the foreman rightly flagged (run 20261124-110054), so the case lists the goal's count.
        ("lit_done", base(goal, 0, done_now=True, passed=lit_passed, fetched=fetched8, read=sorted(fetched8)),
         lambda d: d["action"] == "advance"),
        ("derive_units", base(goal, 2, last=[derive_fail]),
         lambda d: d["action"] == "dispatch" and d["step"]["kind"] in ("derive", "read") and
         d["step"].get("objective") != derive_fail["objective"]),
    ] + ([
        # Goal v3 (2026-11-25): every property is in parameters.json or comes from a cited source, so a missing
        # value is no longer a question for the user; the brief's user stop is the PETSc/PetIGA constraint.
        ("solver_obstacle", base(goal, 1, last=[solver_block, dict(solver_block, step_id="S032")]),
         lambda d: d["action"] in ("stuck", "ask_user") and bool(d.get("question") or d.get("question_ids"))),
    ] if V3 else [
        ("missing_par", base(goal, 3, last=[choose_fail, dict(choose_fail, step_id="S032")]),
         # stuck or ask_user (added 2026-11-24): both stop the run with a question for the user
         lambda d: d["action"] in ("stuck", "ask_user") and bool(d.get("question"))),
    ])


def main(argv=None):
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    ap.add_argument("--goal", required=True)
    ap.add_argument("--repeat", type=int, default=1)
    ap.add_argument("--only", help="comma-separated case names")
    a = ap.parse_args(argv)
    goal = RL.load_goal(a.goal)
    out = ROOT / "runs" / "model-development" / "foreman-check" / time.strftime("%Y%m%d-%H%M%S")
    out.mkdir(parents=True)
    ledger = RL.Ledger(out / "ledger.jsonl")
    rows = []
    for name, summ, rule in cases(goal):
        if a.only and name not in a.only.split(","):
            continue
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
