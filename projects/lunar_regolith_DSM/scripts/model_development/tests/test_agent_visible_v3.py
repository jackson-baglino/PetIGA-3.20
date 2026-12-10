"""Every file the clean-slate run's agents receive (goal brief v3) is free of the previous model's method, names and
papers (user, 2026-11-25: describe the physics, never the modeling; never mention psi).

The files are those goal_v3.json hands to the agents: the brief, the property file, the step templates, the extra
inputs of the model step (the agents' schema and the format example), and the definitions of the agents the run
calls. The literature itself is not scanned: papers are what the agents read on purpose.

Run: venv_workflows/bin/python -m unittest scripts.model_development.tests.test_agent_visible_v3
"""
import json
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
GOAL = ROOT / "workflows" / "model-development" / "goal" / "goal_v3.json"
# Whole words or phrases, case-insensitive: the previous model's fields and parameters, its method, its papers.
BANNED = [r"\bpsi\b", r"\bphi\b", r"\beps\b", r"\bepsilon\b", r"phase[- ]field", r"diffuse", r"interface width",
          r"smoothed boundary", r"\bKaempfer\b", r"\bPlapp\b", r"\bMoure\b", r"\bA1\b", r"mob_sub", r"alph_sub",
          r"current model", r"existing model", r"thin[- ]interface", r"\btanh\b", r"double[- ]well",
          r"rho_v_eq", r"v,eq"]
# Allowed exceptions, each with its reason: the expression language lists tanh among its functions (a math
# function, not a method), in the brief and the agents' schema; the mathematician labels its assumptions A1, A2, ...
ALLOWED = {r"\btanh\b": ("goal_v3.md", "model.schema.agents.json"), r"\bA1\b": ("velma-mathematician.md",)}


# goal_v3.json (a run record; not edited) points the model step's inputs into the fullrun-code worktree, which was
# merged into main and removed on 2026-12-07. Read those files from this checkout instead.
WORKTREE = "/.claude/worktrees/fullrun-code/projects/lunar_regolith_DSM/"


def _here(path):
    s = str(path)
    return ROOT / s.split(WORKTREE, 1)[1] if WORKTREE in s else path


def visible_files():
    g = json.loads(GOAL.read_text())
    files = [ROOT / g["brief"], ROOT / g["parameters"], ROOT / g["foreman"],
             ROOT / "workflows" / "model-development" / "agents" / f"{g['mathematician']}.md"]
    for spec in g["step_kinds"].values():
        if spec.get("template_task"):
            files.append(ROOT / spec["template_task"])
        for rel in (spec.get("extra_inputs") or {}).values():
            files.append(_here((ROOT / rel).resolve()))
    return files


class TestAgentVisibleFiles(unittest.TestCase):
    def test_files_exist(self):
        for f in visible_files():
            self.assertTrue(f.is_file(), f)

    def test_no_word_of_the_previous_model(self):
        for f in visible_files():
            text = f.read_text()
            for pat in BANNED:
                if f.name in ALLOWED.get(pat, ()):
                    continue
                m = re.search(pat, text, re.I)
                with self.subTest(file=f.name, word=pat):
                    self.assertIsNone(m, f"{f.name}: {text[max(0, m.start() - 60):m.end() + 60]!r}" if m else "")

    def test_search_and_fetch_reach_only_zotero(self):
        g = json.loads(GOAL.read_text())
        for kind in ("search", "fetch"):
            self.assertIn("--zotero-only", g["step_kinds"][kind]["argv"])

    def test_literature_needs_twenty_papers(self):
        g = json.loads(GOAL.read_text())
        self.assertEqual(g["milestones"][0]["done_rule"]["min"], 20)


if __name__ == "__main__":
    unittest.main()
