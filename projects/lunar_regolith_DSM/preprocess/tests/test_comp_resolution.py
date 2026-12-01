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

    def test_kinetic_share_bound(self):
        """Step 6 against a hand calculation: beta = sqrt(2 pi m_w/(k_B T))/alpha_c, D_v = D_wa0 (T/T_wa0)^n_wa,
        W <= share/(1 - share) rho_i beta D_v / (a_e (rho_i - rho_vs)); rho_vs/rho_i ~ 1e-6 is dropped here."""
        m = json.loads(MODEL.read_text())
        P = {p["name"]: p.get("value") for p in m["params"]}
        T = 253.15
        beta = math.sqrt(2 * math.pi * P["m_w"] / (P["k_B"] * T))
        dv = P["D_wa0"] * (T / P["T_wa0"]) ** P["n_wa"]
        a_e = P["a_k"] - math.pi * P["delta_a"] / 4
        hand = 0.1 / 0.9 * beta * dv / a_e
        r1 = run("--Lx", "2e-5", "--model", str(MODEL), "--alpha-c", "1", "--temp", "-20")
        self.assertAlmostEqual(r1["kinetics"]["bound"] / hand, 1.0, delta=1e-5)
        self.assertTrue(r1["W"]["binding"].startswith("kinetic share"))
        self.assertAlmostEqual(r1["kinetics"]["correction_share"], 0.1 * 0.9 / (1 - 0.1 + 0.1 * 0.9), delta=1e-6)
        r3 = run("--Lx", "2e-5", "--model", str(MODEL), "--alpha-c", "1e-3", "--temp", "-20")
        self.assertAlmostEqual(r3["kinetics"]["bound"] / (1000 * hand), 1.0, delta=1e-5)
        self.assertAlmostEqual(r3["W"]["upper_bound"], 1.8595e-07, delta=1e-10)   # alpha_c = 1e-3: not binding
        self.assertAlmostEqual(r3["kinetics"]["dtmax"], 2 * r3["kinetics"]["tau_phi_flat"], delta=1e-12)

    def test_element_rule_is_enforced(self):
        p = subprocess.run([sys.executable, str(TOOL), "--Lx", "2e-5", "--elements", "4", "--model", str(MODEL)],
                           capture_output=True, text=True)
        self.assertNotEqual(p.returncode, 0)


if __name__ == "__main__":
    unittest.main()
