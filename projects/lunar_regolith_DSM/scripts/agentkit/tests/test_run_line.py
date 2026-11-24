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

GOAL = ROOT / "workflows" / "model-development" / "goal" / "goal_v1.json"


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

    def test_classify_failure_text(self):
        with self.assertRaises(RL.Stop):
            RL.raise_for("Claude AI usage limit reached|1764000000", "x")
        with self.assertRaises(RL.Retryable) as c:
            RL.raise_for('API Error: 529 {"type":"error","error":{"type":"overloaded_error"}}', "x")
        self.assertEqual(c.exception.kind, "transient")


if __name__ == "__main__":
    unittest.main()
