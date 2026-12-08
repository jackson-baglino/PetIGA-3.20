"""daphne-writer's definition: loads with the shared loader, grants exactly its tools, wires the guard hooks,
and every "Never" has an enforcer entry (CLAUDE.md, "Where agents live").

Run: venv_workflows/bin/python -m unittest discover -s .claude/agents/daphne-writer/tests -t .claude/agents/daphne-writer/tests
"""
import json
import re
import sys
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
AGENT_DIR = HERE.parent
DEFINITION = AGENT_DIR.parent / "daphne-writer.md"
ROOT = AGENT_DIR.parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
import agentlib  # noqa: E402


def never_bullets(body):
    m = re.search(r"^- \*\*Never:\*\*\n((?:  - .*\n(?:    .*\n)*)+)", body, re.M)
    if not m:
        return []
    items = re.split(r"^  - ", m.group(1), flags=re.M)
    return [" ".join(i.split()) for i in items if i.strip()]


class Definition(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.agent = agentlib.load_agent(DEFINITION)
        cls.meta, cls.body = agentlib._frontmatter(DEFINITION.read_text(), DEFINITION)

    def test_tools(self):
        self.assertEqual(self.agent["tools"], ["Read", "Grep", "Glob", "Write"])
        self.assertTrue({"Bash", "Edit", "WebFetch", "WebSearch", "Agent", "Skill"} <= set(self.agent["disallowed"]))
        self.assertEqual(self.agent["model"], "claude-opus-5-5")

    def test_hooks_wired(self):
        hooks = self.meta["hooks"]
        pre = hooks["PreToolUse"][0]
        for tool in ("Write", "Edit", "Read", "Grep", "Glob"):
            self.assertIn(tool, pre["matcher"].split("|"))
        self.assertIn("writer_guard.py pre", pre["hooks"][0]["command"])
        self.assertIn("writer_guard.py stop", hooks["Stop"][0]["hooks"][0]["command"])

    def test_every_never_has_an_enforcer(self):
        nevers = never_bullets(self.body)
        self.assertGreaterEqual(len(nevers), 5)
        rules = [e["rule"] for e in json.loads((HERE / "enforcers.json").read_text())["enforcers"]]
        for n in nevers:
            self.assertTrue(any(n.lower().startswith(r.lower()) for r in rules), f"no enforcer for: {n[:80]}")
        for r in rules:
            self.assertTrue(any(n.lower().startswith(r.lower()) for n in nevers), f"enforcer matches no Never: {r}")

    def test_schemas_and_style_present(self):
        for f in ("schemas/outline.schema.json", "schemas/findings.schema.json", "schemas/work_order.schema.json",
                  "schemas/reverse_outline.schema.json", "style/profile.yaml", "style/exemplars.md"):
            self.assertTrue((AGENT_DIR / f).exists(), f)
            if f.endswith(".json"):
                json.loads((AGENT_DIR / f).read_text())


if __name__ == "__main__":
    unittest.main()
