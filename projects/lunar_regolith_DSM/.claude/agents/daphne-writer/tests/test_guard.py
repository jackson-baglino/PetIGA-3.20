"""writer_guard.py: each enforcer blocks its probe. The guard is run as the harness runs it (a subprocess reading
hook JSON on stdin), with the work order and state pointed at a temporary folder through the module's paths.

Run: venv_workflows/bin/python -m unittest discover -s .claude/agents/daphne-writer/tests -t .claude/agents/daphne-writer/tests
"""
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
GUARD = ROOT / ".claude/hooks/writer_guard.py"

# Run the guard with WORK_ORDER and STATE redirected into a temporary folder.
RUNNER = """
import runpy, sys, pathlib
g = runpy.run_path({guard!r}, run_name="writer_guard")
d = pathlib.Path({tmp!r})
g["WORK_ORDER"] = d / "work_order.json"
g["STATE"] = d / "stop_blocks"
for name in ("load_order", "stop", "pre"):
    g[name].__globals__["WORK_ORDER"] = d / "work_order.json"
    g[name].__globals__["STATE"] = d / "stop_blocks"
sys.argv = ["writer_guard.py", {mode!r}]
sys.exit(g["main"]())
"""

FACTS = {"facts": {"run_calls": {"value": "400", "source": "REPORT.md"}}}


class Guard(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.d = Path(self.tmp.name)
        (self.d / "facts.json").write_text(json.dumps(FACTS))
        self.out = self.d / "sec.tex"

    def tearDown(self):
        self.tmp.cleanup()

    def order(self, **kw):
        o = {"mode": "write", "output": str(self.out), "document": str(self.d / "main.tex"), "audience": "t",
             "sources": [], "facts": str(self.d / "facts.json")}
        o.update(kw)
        (self.d / "work_order.json").write_text(json.dumps(o))

    def guard(self, mode, payload):
        code = RUNNER.format(guard=str(GUARD), tmp=str(self.d), mode=mode)
        p = subprocess.run([sys.executable, "-c", code], input=json.dumps(payload), capture_output=True, text=True)
        return p.returncode, p.stderr

    def test_no_work_order_blocks_writes(self):
        rc, err = self.guard("pre", {"tool_name": "Write", "tool_input": {"file_path": str(self.out)}})
        self.assertEqual(rc, 2, err)

    def test_write_only_to_output(self):
        self.order()
        self.assertEqual(self.guard("pre", {"tool_name": "Write", "tool_input": {"file_path": str(self.out)}})[0], 0)
        rc, err = self.guard("pre", {"tool_name": "Write", "tool_input": {"file_path": str(self.d / "other.tex")}})
        self.assertEqual(rc, 2)
        self.assertIn("only", err)

    def test_review_cannot_read_outline(self):
        outline = self.d / "outline.json"
        self.order(mode="review", output=str(self.d / "findings.json"), outline=str(outline))
        self.assertEqual(self.guard("pre", {"tool_name": "Read", "tool_input": {"file_path": str(outline)}})[0], 2)
        self.assertEqual(self.guard("pre", {"tool_name": "Grep", "tool_input": {"path": str(self.d)}})[0], 2)
        self.assertEqual(self.guard("pre", {"tool_name": "Read",
                                            "tool_input": {"file_path": str(self.d / "facts.json")}})[0], 0)
        self.order(mode="write", outline=str(outline))
        self.assertEqual(self.guard("pre", {"tool_name": "Read", "tool_input": {"file_path": str(outline)}})[0], 0)

    def test_own_work_order_always_readable(self):
        self.order(deny_read=[str(self.d)])
        wo = str(self.d / "work_order.json")
        self.assertEqual(self.guard("pre", {"tool_name": "Read", "tool_input": {"file_path": wo}})[0], 0)
        self.assertEqual(self.guard("pre", {"tool_name": "Read",
                                            "tool_input": {"file_path": str(self.d / "facts.json")}})[0], 2)

    def test_stop_blocks_bare_number_then_gives_up(self):
        self.order()
        self.out.write_text("\\begin{document}\nWe made 400 calls.\n\\end{document}\n")
        rc, err = self.guard("stop", {})
        self.assertEqual(rc, 2)
        self.assertIn("bare number", err)
        self.assertEqual(self.guard("stop", {})[0], 2)
        self.assertEqual(self.guard("stop", {})[0], 2)
        self.assertEqual(self.guard("stop", {})[0], 0)      # after three blocks the stop is allowed

    def test_stop_passes_clean_section(self):
        self.order()
        self.out.write_text("\\begin{document}\nWe made \\Fact{run_calls} calls.\n\\end{document}\n")
        rc, err = self.guard("stop", {})
        self.assertEqual(rc, 0, err)

    def test_stop_word_limit(self):
        self.order(max_words=5)
        self.out.write_text("We made \\Fact{run_calls} calls in one long run of the line.\n")
        rc, err = self.guard("stop", {})
        self.assertEqual(rc, 2)
        self.assertIn("words of prose", err)
        self.order(max_words=50)
        (self.d / "work_order.stop_blocks").unlink(missing_ok=True)
        self.assertEqual(self.guard("stop", {})[0], 0)

    def test_stop_review_schema(self):
        self.order(mode="review", output=str(self.d / "findings.json"))
        (self.d / "findings.json").write_text(json.dumps({"verdict": "ok"}))
        self.assertEqual(self.guard("stop", {})[0], 2)


if __name__ == "__main__":
    unittest.main()
