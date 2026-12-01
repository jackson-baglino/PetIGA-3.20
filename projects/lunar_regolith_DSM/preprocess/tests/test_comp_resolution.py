"""comp_resolution.py on run 3's model (S107): the numbers it gave when written (2026-12-01), and its rules.
Needs SymPy: venv_workflows/bin/python -m unittest preprocess.tests.test_comp_resolution"""
import json
import math
import subprocess
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TOOL = ROOT / "preprocess" / "comp_resolution.py"
MODEL = Path("/Users/jacksonbaglino/PetIGA-3.20/.claude/worktrees/fullrun-code/projects/lunar_regolith_DSM/"
             "scripts/model_development/codegen/models/run3/run3_S107.json")
try:
    import sympy  # noqa: F401
    HAVE_SYMPY = True
except ImportError:
    HAVE_SYMPY = False


def run(*args):
    p = subprocess.run([sys.executable, str(TOOL), "--json", *args], capture_output=True, text=True, check=True)
    return json.loads(p.stdout)


@unittest.skipUnless(MODEL.exists() and HAVE_SYMPY, "needs run 3's model file and SymPy (venv_workflows)")
class TestCompResolution(unittest.TestCase):
    def test_s107_box(self):
        r = run("--Lx", "2e-5", "--Ly", "2e-5", "--model", str(MODEL))
        self.assertAlmostEqual(r["W"]["upper_bound"], 1.8595e-07, delta=1e-10)
        self.assertAlmostEqual(r["W"]["value"], 0.9 * r["W"]["upper_bound"], delta=1e-15)
        band = 2 * math.log(19) / math.sqrt(2) * r["W"]["value"]
        self.assertAlmostEqual(band / r["h"], 6.0, places=9)
        self.assertAlmostEqual(r["xi_g"]["wall_band_elements"], 6.0, places=6)
        self.assertTrue(r["xi_g"]["ok"] and r["ell_s"]["ok"])
        self.assertEqual(r["counts"], {"Nx": 173, "Ny": 173})

    def test_element_rule_is_enforced(self):
        p = subprocess.run([sys.executable, str(TOOL), "--Lx", "2e-5", "--elements", "4", "--model", str(MODEL)],
                           capture_output=True, text=True)
        self.assertNotEqual(p.returncode, 0)


if __name__ == "__main__":
    unittest.main()
