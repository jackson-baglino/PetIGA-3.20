"""Tests of the line runner (run_line.py) with a scripted foreman and scripted step results: no model is called.

Run: venv_workflows/bin/python -m unittest scripts/agentkit/tests/test_run_line.py
"""
import json
import sys
import tempfile
import unittest
from pathlib import Path

KIT = Path(__file__).resolve().parents[1]
ROOT = KIT.parents[1]
sys.path.insert(0, str(KIT))
import run_line as RL  # noqa: E402

GOAL = ROOT / "workflows" / "model-development" / "goal" / "goal_v2.json"


def go(step, reason="next"):
    return {"action": "dispatch", "reason": reason, "step": step}


def advance(reason="done"):
    return {"action": "advance", "reason": reason}


SEARCH = {"kind": "search", "objective": "find papers", "queries": ["phase field ice"]}
FETCH = {"kind": "fetch", "objective": "fetch", "picks": ["c01"], "inputs": ["S001"]}


def read(i):
    return {"kind": "read", "objective": f"read paper {i}", "paper_id": f"p{i}", "questions": ["q?"]}


HAPPY = ([go(SEARCH), go(FETCH)] + [go(read(i)) for i in range(8)] + [advance()]
         + [go({"kind": "choose", "objective": "score types", "inputs": ["S003"]}), advance()]
         + [go({"kind": "derive", "objective": "vapor balance", "inputs": ["S011"]}), advance()]
         + [go({"kind": "model", "objective": "write model.json", "inputs": ["S012"]}), advance()])


class Runner(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.dir = Path(self.tmp.name)
        g = json.loads(GOAL.read_text())
        g["tests"]["ids"] = ["W1", "GT1"]
        self.goal_file = self.dir / "goal.json"
        self.goal_file.write_text(json.dumps(g))

    def tearDown(self):
        self.tmp.cleanup()

    def run_with(self, foreman, steps=None):
        scen = self.dir / "scenario.json"
        scen.write_text(json.dumps({"foreman": foreman, "steps": steps or {"read": {"counts": {"quote_ok": 3}}}}))
        rc = RL.main(["start", "--goal", str(self.goal_file), "--runs-root", str(self.dir / "runs"),
                      "--fake", str(scen)])
        rdir = sorted((self.dir / "runs").iterdir())[-1]
        return rc, rdir, RL.Ledger(rdir / "ledger.jsonl")

    def test_happy_path_reaches_success(self):
        rc, rdir, led = self.run_with(HAPPY)
        stop = led.of("stop")[-1]
        self.assertEqual(stop["kind"], "success", stop)
        self.assertEqual(rc, 0)
        kinds = [e["kind"] for e in led.of("step_end")]
        self.assertIn("codegen", kinds)                 # automatic after the passing model
        self.assertEqual(kinds.count("test"), 2)        # every locked test, automatically
        self.assertEqual(kinds[-1], "demo")
        self.assertEqual(led.verify(), [])
        self.assertTrue((rdir / "REPORT.md").exists())

    def test_advance_refused_until_done(self):
        foreman = [go(SEARCH), advance(), {"action": "stuck", "reason": "x", "question": "which?"}]
        _, _, led = self.run_with(foreman)
        self.assertEqual(len(led.of("rejected")), 1)
        self.assertEqual(led.of("stop")[-1]["kind"], "stuck")

    def test_wrong_kind_for_milestone_is_rejected(self):
        foreman = [go({"kind": "model", "objective": "too early"})] * 5
        _, _, led = self.run_with(foreman)
        self.assertGreaterEqual(len(led.of("rejected")), 4)
        self.assertEqual(led.of("stop")[-1]["kind"], "stuck")
        self.assertEqual(led.of("step_end"), [])

    def test_read_of_a_paper_not_fetched_in_this_run_is_refused(self):
        foreman = [go(read(1))] + [{"action": "stuck", "reason": "x", "question": "q"}]
        _, _, led = self.run_with(foreman)
        self.assertEqual(len(led.of("rejected")), 1)
        self.assertIn("was not fetched in this run", led.of("rejected")[0]["reasons"][0])
        self.assertEqual(led.of("step_end"), [])

    def test_same_failure_twice_stops(self):
        fail = {"verdict": "FAIL", "checks": [{"check": "quote_ok", "pass": False}], "message": "no quotes"}
        foreman = [go(SEARCH), go(FETCH)] + [go(read(1))] * 3
        _, _, led = self.run_with(foreman, steps={"read": fail})
        self.assertEqual(led.of("stop")[-1]["kind"], "repeat")
        self.assertEqual(len(led.of("step_end")), 4)

    def test_usage_limit_stops_and_resume_continues(self):
        foreman = HAPPY
        rc, rdir, led = self.run_with(foreman, steps={"read": {"counts": {"quote_ok": 3}},
                                                      "S005": {"raise": "usage_limit"}})
        self.assertEqual(led.of("stop")[-1]["kind"], "usage_limit")
        self.assertNotEqual(rc, 0)
        scen = self.dir / "scenario2.json"
        # the fake foreman is indexed by its call count over the whole run; the interrupted read is reissued
        again = foreman[:5] + [foreman[4]] + foreman[5:]
        scen.write_text(json.dumps({"foreman": again, "steps": {"read": {"counts": {"quote_ok": 3}}}}))
        rc2 = RL.main(["resume", "--run", str(rdir), "--fake", str(scen)])
        led2 = RL.Ledger(rdir / "ledger.jsonl")
        self.assertEqual(led2.of("stop")[-1]["kind"], "success")
        self.assertEqual(rc2, 0)
        self.assertEqual(led2.verify(), [])

    def test_auto_resume_waits_and_is_recorded(self):
        scen = self.dir / "scenario.json"
        scen.write_text(json.dumps({"foreman": HAPPY, "steps": {"read": {"counts": {"quote_ok": 3}},
                                                                "S005": {"raise": "usage_limit"}}}))
        again = HAPPY[:5] + [HAPPY[4]] + HAPPY[5:]      # the interrupted read is reissued after the wait
        scen.write_text(json.dumps({"foreman": again, "steps": {"read": {"counts": {"quote_ok": 3}},
                                                                 "S005": {"raise": "usage_limit"}}}))
        rc = RL.main(["start", "--goal", str(self.goal_file), "--runs-root", str(self.dir / "runs"), "--fake",
                      str(scen), "--auto-resume"])
        rdir = sorted((self.dir / "runs").iterdir())[-1]
        led = RL.Ledger(rdir / "ledger.jsonl")
        self.assertEqual(len(led.of("wait")), 1)
        self.assertEqual(len(led.of("resume")), 1)
        self.assertEqual(led.of("stop")[-1]["kind"], "success")
        self.assertEqual(rc, 0)
        self.assertEqual(led.verify(), [])

    def test_wait_time_from_reset_epoch(self):
        import time as _t
        self.assertAlmostEqual(RL.usage_wait_seconds(f"Claude AI usage limit reached|{int(_t.time()) + 3600}"),
                               3720, delta=5)
        self.assertEqual(RL.usage_wait_seconds("You've hit your limit"), RL.WAIT_DEFAULT_S)

    def test_edited_ledger_breaks_the_chain(self):
        _, rdir, _ = self.run_with([go(SEARCH), {"action": "stuck", "reason": "x", "question": "q"}])
        path = rdir / "ledger.jsonl"
        lines = path.read_text().splitlines()
        e = json.loads(lines[1])
        e["note"] = "tampered"
        lines[1] = json.dumps(e)
        path.write_text("\n".join(lines) + "\n")
        self.assertTrue(RL.Ledger(path).verify())

    # ---- questions (added 2026-11-24: the first run's mathematician asked the right question and nobody read it)
    PRE_DERIVE = HAPPY[:13]                 # search .. choose, advance; S012 is the derive step below
    DERIVE = {"kind": "derive", "objective": "phi equation", "inputs": ["S011"]}
    ASKS = {"read": {"counts": {"quote_ok": 3}}, "S012": {"questions": ["Which convention does tau follow?"]}}

    def test_open_question_blocks_advance_until_a_step_closes_it(self):
        foreman = self.PRE_DERIVE + [go(self.DERIVE), advance(),
                                     go(dict(self.DERIVE, objective="derive tau", closes=["S012.Q1"])), advance(),
                                     go({"kind": "model", "objective": "write model.json", "inputs": ["S012"]}),
                                     advance()]
        _, rdir, led = self.run_with(foreman, steps=self.ASKS)
        self.assertIn("open questions", led.of("rejected")[0]["reasons"][0])
        self.assertEqual(led.of("stop")[-1]["kind"], "success")
        self.assertIn("settled by step S013", (rdir / "REPORT.md").read_text())

    def test_model_step_refused_while_a_question_is_open(self):
        foreman = self.PRE_DERIVE + [go(self.DERIVE), advance(), {"action": "stuck", "reason": "x", "question": "q"}]
        g = json.loads(self.goal_file.read_text())
        _, _, led = self.run_with(foreman, steps=self.ASKS)
        st = RL.state_of(led, g)
        errs = RL.validate_decision(go({"kind": "model", "objective": "m", "inputs": ["S012"]}), g,
                                    dict(st, milestone=3))
        self.assertIn("every question closed", errs[0])

    def test_answer_needs_a_brief_section_and_closes(self):
        bad = {"action": "answer", "reason": "r", "answers": [{"id": "S012.Q1", "answer": "the code's form"}]}
        good = {"action": "answer", "reason": "r", "answers": [{"id": "S012.Q1", "answer": "derive your own",
                                                                 "brief_section": "4"}]}
        foreman = self.PRE_DERIVE + [go(self.DERIVE), bad, good, advance(),
                                     go({"kind": "model", "objective": "write", "inputs": ["S012"]}), advance()]
        _, _, led = self.run_with(foreman, steps=self.ASKS)
        self.assertIn("brief_section", led.of("rejected")[0]["reasons"][0])
        self.assertEqual(led.of("question_closed")[0]["how"], "answer")
        self.assertEqual(led.of("stop")[-1]["kind"], "success")

    def test_ask_user_stops_and_resume_with_answer_continues(self):
        ask = {"action": "ask_user", "reason": "outside the brief", "question_ids": ["S012.Q1"]}
        foreman = self.PRE_DERIVE + [go(self.DERIVE), ask, advance(),
                                     go({"kind": "model", "objective": "write", "inputs": ["S012"]}), advance()]
        rc, rdir, led = self.run_with(foreman, steps=self.ASKS)
        self.assertEqual(led.of("stop")[-1]["kind"], "needs_user")
        self.assertNotEqual(rc, 0)
        scen = self.dir / "scenario.json"
        with self.assertRaises(SystemExit):           # an answer to a question that is not open is refused
            RL.main(["resume", "--run", str(rdir), "--fake", str(scen), "--answer", "S099.Q1=x"])
        rc2 = RL.main(["resume", "--run", str(rdir), "--fake", str(scen), "--answer", "S012.Q1=use KP's form"])
        led2 = RL.Ledger(rdir / "ledger.jsonl")
        self.assertEqual(led2.of("question_closed")[-1]["how"], "user")
        self.assertEqual(led2.of("stop")[-1]["kind"], "success")
        self.assertEqual(rc2, 0)
        self.assertEqual(led2.verify(), [])

    def test_ask_user_with_its_own_question_is_answerable(self):
        ask = {"action": "ask_user", "reason": "k_g missing", "question": "What value should k_g have?"}
        rc, rdir, led = self.run_with([go(SEARCH), ask, {"action": "stuck", "reason": "x", "question": "q"}])
        self.assertEqual(led.of("stop")[-1]["kind"], "needs_user")
        qid = led.of("question_raised")[0]["qid"]
        scen = self.dir / "scenario.json"
        RL.main(["resume", "--run", str(rdir), "--fake", str(scen), "--answer", f"{qid}=1.7 W/(m K), basalt"])
        led2 = RL.Ledger(rdir / "ledger.jsonl")
        self.assertEqual(led2.of("question_closed")[-1]["qid"], qid)
        self.assertEqual(led2.verify(), [])

    def test_user_question_options_reach_needs_user_file_and_clear_on_answer(self):
        ask = {"action": "ask_user", "reason": "solver", "question": "Is PetIGA an obstacle?",
               "options": ["No, proceed", "Yes: explain"]}
        rc, rdir, led = self.run_with([go(SEARCH), ask, {"action": "stuck", "reason": "x", "question": "q"}])
        self.assertEqual(led.of("question_raised")[0]["options"], ["No, proceed", "Yes: explain"])
        nu = json.loads((rdir / "needs_user.json").read_text())
        self.assertEqual(nu["questions"][0]["options"], ["No, proceed", "Yes: explain"])
        qid = nu["questions"][0]["id"]
        RL.main(["resume", "--run", str(rdir), "--fake", str(self.dir / "scenario.json"), "--answer",
                 f"{qid}=No, proceed"])
        self.assertFalse((rdir / "needs_user.json").exists())
        self.assertEqual(RL.normalize_questions([{"text": "q", "to": "user", "options": ["a", "b", "", "c"]}])[0]
                         ["options"], ["a", "b", "c"])
        self.assertNotIn("options", RL.normalize_questions([{"text": "q", "to": "user", "options": ["a"]}])[0])

    def test_idle_time_between_stop_and_resume_and_usage_waits_is_not_counted(self):
        ev = [{"event": "run_start", "time": "2026-11-26T08:00:00-0800"},
              {"event": "step_end", "time": "2026-11-26T09:00:00-0800"},
              {"event": "stop", "time": "2026-11-26T09:00:01-0800"},
              {"event": "resume", "time": "2026-11-26T11:00:01-0800"},       # 2 h stopped for the user
              {"event": "wait", "time": "2026-11-26T11:30:00-0800", "wait_s": 1800.0},
              {"event": "resume", "time": "2026-11-26T12:00:00-0800"},       # auto-resume after the wait
              {"event": "step_end", "time": "2026-11-26T12:30:00-0800"},
              {"event": "stop", "time": "2026-11-26T12:30:01-0800"},
              {"event": "user_decision", "time": "2026-11-26T13:30:01-0800", "by": "user"},
              {"event": "resume", "time": "2026-11-26T13:30:01-0800"}]      # 1 h stopped
        self.assertAlmostEqual(RL.idle_seconds(ev), 2 * 3600 + 1800 + 3600, delta=1)

    def test_user_decisions_reach_the_foreman(self):
        rc, rdir, led = self.run_with([go(SEARCH), {"action": "stuck", "reason": "x", "question": "q"}])
        RL.main(["resume", "--run", str(rdir), "--fake", str(self.dir / "scenario.json"),
                 "--decision", "use the laws in parameters.json"])
        led2 = RL.Ledger(rdir / "ledger.jsonl")
        goal = RL.load_goal((rdir / "goal_path.txt").read_text().strip())
        summ = RL.summary_for_foreman(RL.state_of(led2, goal), goal, led2)
        self.assertIn("use the laws in parameters.json", json.dumps(summ["user_decisions"]))

    def test_extend_calls_raises_the_call_budget_and_needs_a_reason(self):
        rc, rdir, led = self.run_with([go(SEARCH), {"action": "stuck", "reason": "x", "question": "q"}])
        scen = str(self.dir / "scenario.json")
        with self.assertRaises(SystemExit):
            RL.main(["resume", "--run", str(rdir), "--fake", scen, "--extend-calls", "40"])
        RL.main(["resume", "--run", str(rdir), "--fake", scen, "--extend-calls", "40", "--reason", "user said so"])
        led2 = RL.Ledger(rdir / "ledger.jsonl")
        goal = RL.load_goal((rdir / "goal_path.txt").read_text().strip())
        self.assertEqual(RL.state_of(led2, goal)["extra_calls"], 40)
        self.assertEqual(led2.verify(), [])

    def test_retest_clears_named_tests_and_returns_to_the_tests_milestone(self):
        goal = {"milestones": [{"id": "model"}, {"id": "tests", "auto": "tests"}]}
        led = RL.Ledger(self.dir / "ledger.jsonl")
        for t in ("W1", "GT1"):
            led.add("step_end", step_id=t, milestone_id="tests", kind="test", test_id=t, verdict="PASS",
                    objective_key=f"test:{t}")
        led.add("advance", to=2, by="runner")
        self.assertEqual(RL.state_of(led, goal)["milestone"], 2)
        led.add("tests_retest", tests=["GT1"], milestone_to=1, by="user", reason="changed")
        st = RL.state_of(led, goal)
        self.assertEqual(st["milestone"], 1)
        self.assertEqual(st["tests"], {"W1": "PASS"})
        self.assertEqual(led.verify(), [])

    def test_failure_kind_names_a_setup_crash_without_numbers(self):
        sdir = self.dir / "S027_test"
        sdir.mkdir()
        log = sdir / "x_setup.log"
        log.write_text("RuntimeWarning: invalid value 1.5e-3\nfrom_contract returned non-finite values at psi 0\n")
        (sdir / "result.json").write_text(json.dumps({"pass": False, "check": None,
                                                      "error": f"setup failed (exit 1); see {log}"}))
        kind = RL.failure_kind(sdir)
        self.assertTrue(kind.startswith("setup crashed"))
        self.assertIn("from_contract returned non-finite values at psi #", kind)
        (sdir / "result.json").write_text(json.dumps({"pass": False, "check": {"pass": False, "v_ratio": 1.35}}))
        self.assertEqual(RL.failure_kind(sdir), "the physics check failed")

    def test_wait_time_from_clock_reset(self):
        w = RL.usage_wait_seconds("You've hit your limit · resets 2:30am (America/Los_Angeles)")
        self.assertTrue(300 <= w <= 6 * 3600 or w == 6 * 3600, w)
        self.assertNotEqual(w, RL.WAIT_DEFAULT_S)

    def test_user_extension_resumes_after_a_milestone_stop(self):
        g = json.loads(self.goal_file.read_text())
        for m in g["milestones"]:
            if m["id"] == "model":
                m["budget"] = 1
        self.goal_file.write_text(json.dumps(g))
        model = {"kind": "model", "objective": "write model.json", "inputs": ["S012"]}
        fail = {"verdict": "FAIL", "checks": [{"check": "grain", "pass": False}], "message": "x"}
        foreman = HAPPY[:15] + [go(model), go(dict(model, objective="again")), advance()]
        rc, rdir, led = self.run_with(foreman, steps={"read": {"counts": {"quote_ok": 3}}, "S013": fail})
        self.assertEqual(led.of("stop")[-1]["kind"], "milestone")
        scen = self.dir / "scenario.json"
        with self.assertRaises(SystemExit):              # an extension needs a reason
            RL.main(["resume", "--run", str(rdir), "--fake", str(scen), "--extend", "model=2"])
        rc2 = RL.main(["resume", "--run", str(rdir), "--fake", str(scen), "--extend", "model=2",
                       "--reason", "harness fix: grain_value"])
        led2 = RL.Ledger(rdir / "ledger.jsonl")
        self.assertEqual(led2.of("budget_extended")[0]["by"], "user")
        self.assertEqual(led2.of("stop")[-1]["kind"], "success")
        self.assertEqual(rc2, 0)
        self.assertEqual(led2.verify(), [])

    def test_done_milestone_is_not_stopped_for_its_budget(self):
        g = json.loads(self.goal_file.read_text())
        for m in g["milestones"]:
            if m["id"] == "model":
                m["budget"] = 1
        self.goal_file.write_text(json.dumps(g))
        _, _, led = self.run_with(HAPPY)            # the one model step passes and uses the whole budget
        self.assertEqual(led.of("stop")[-1]["kind"], "success")

    def test_blocked_step_shows_its_questions_and_answers_reach_the_foreman(self):
        e = {"verdict": "FAIL", "kind": "derive", "checks": [{"check": "grade", "pass": False, "details": ""}],
             "message": "the mathematician returned blocked: which angle units?"}
        self.assertIn("which angle units?", RL.foreman_message(e))
        st = {"questions": {"S026.Q1": {"id": "S026.Q1", "text": "units?", "status": "user", "answer": "cos_theta"},
                            "S026.Q2": {"id": "S026.Q2", "text": "zero?", "status": "open"}}}
        a = RL.answered_questions(st)
        self.assertEqual([x["id"] for x in a], ["S026.Q1"])
        self.assertEqual(a[0]["answer"], "cos_theta")

    def test_foreman_sees_the_failed_check_first(self):
        checks = [{"check": f"passing check {i}", "pass": True, "details": "x" * 200} for i in range(8)]
        checks.append({"check": "contract maps finite at psi = 0", "pass": False, "details": "ZeroDivisionError"})
        e = {"verdict": "FAIL", "kind": "model", "checks": checks, "message": "; ".join(c["check"] for c in checks)}
        msg = RL.foreman_message(e)
        self.assertTrue(msg.startswith("FAILED: contract maps finite at psi = 0: ZeroDivisionError"))
        t = {"verdict": "FAIL", "kind": "test", "checks": [{"check": "verdict", "pass": False, "details": "v=1.35"}],
             "message": "locked test F1 FAILED (the physics check failed). It checks: ..."}
        self.assertNotIn("1.35", RL.foreman_message(t))

    def test_classify_failure_text(self):
        with self.assertRaises(RL.Stop):
            RL.raise_for("Claude AI usage limit reached|1764000000", "x")
        with self.assertRaises(RL.Retryable) as c:
            RL.raise_for('API Error: 529 {"type":"error","error":{"type":"overloaded_error"}}', "x")
        self.assertEqual(c.exception.kind, "transient")


if __name__ == "__main__":
    unittest.main()
