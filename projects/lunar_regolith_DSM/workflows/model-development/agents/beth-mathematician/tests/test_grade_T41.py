"""Tests of the T41 grader: the s = 0 closed form passes in several forms; each planted error fails.

Run: venv_workflows/bin/python -m unittest discover -s workflows/model-development/agents/beth-mathematician/tests
"""
import importlib.util
import unittest
from pathlib import Path

GRADER = Path(__file__).resolve().parents[1] / "tasks" / "T41_hapke_ssa_s0" / "grade.py"
spec = importlib.util.spec_from_file_location("grade_T41", GRADER)
g = importlib.util.module_from_spec(spec)
spec.loader.exec_module(g)

SE = "(1/20 + ((n-1)**2+k**2)/((n+1)**2+k**2))"
SI = "(507/500 - 4/(n*(n+1)**2))"
DM = "(2/3*(n**2-(n**2-1)**(3/2)/n)*D)"
E = f"exp(-4*pi*k/lam*{DM})"


def omega(se=SE, si=SI, e=E):
    return f"{se} + (1-{se})*(1-{si})*{e}/(1-{si}*{e})"


class Passes(unittest.TestCase):
    def test_reference(self):
        ok, d = g.grade(omega())
        self.assertTrue(ok, d)

    def test_decimal_1014(self):
        ok, d = g.grade(omega(si="(1.014 - 4/(n*(n+1)**2))"))
        self.assertTrue(ok, d)

    def test_key_check(self):
        ok, d = g.key_check()
        self.assertTrue(ok, d)


class PlantedErrorsFail(unittest.TestCase):
    def fails(self, text):
        ok, d = g.grade(text)
        self.assertFalse(ok, f"accepted: {d}")

    def test_lost_two_thirds(self):
        self.fails(omega(e="exp(-4*pi*k/lam*(n**2-(n**2-1)**(3/2)/n)*D)"))

    def test_lost_4pi(self):
        self.fails(omega(e=f"exp(-k/lam*{DM})"))

    def test_se_without_005(self):
        self.fails(omega(se="(((n-1)**2+k**2)/((n+1)**2+k**2))"))

    def test_theta_one(self):
        self.fails(omega(e="1"))

    def test_disallowed_name(self):
        self.fails(omega().replace("lam", "wavelength"))
