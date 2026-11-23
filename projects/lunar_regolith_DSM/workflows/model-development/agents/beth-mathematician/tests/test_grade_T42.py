"""Tests of the T42 grader: the inverse a(m) passes in several forms; each planted error fails.

Run: venv_workflows/bin/python -m unittest discover -s workflows/model-development/agents/beth-mathematician/tests
"""
import importlib.util
import unittest
from pathlib import Path

GRADER = Path(__file__).resolve().parents[1] / "tasks" / "T42_abundance_inverse" / "grade.py"
spec = importlib.util.spec_from_file_location("grade_T42", GRADER)
g = importlib.util.module_from_spec(spec)
spec.loader.exec_module(g)


class Passes(unittest.TestCase):
    def test_reference(self):
        ok, d = g.grade("m*rho_reg*D_reg/(m*rho_reg*D_reg + (1-m)*rho_ice*D_ice)")
        self.assertTrue(ok, d)

    def test_divided_form(self):
        ok, d = g.grade("1/(1 + (1-m)*rho_ice*D_ice/(m*rho_reg*D_reg))")
        self.assertTrue(ok, d)

    def test_key_check(self):
        ok, d = g.key_check()
        self.assertTrue(ok, d)


class PlantedErrorsFail(unittest.TestCase):
    def fails(self, text):
        ok, d = g.grade(text)
        self.assertFalse(ok, f"accepted: {d}")

    def test_densities_swapped(self):
        self.fails("m*rho_ice*D_reg/(m*rho_ice*D_reg + (1-m)*rho_reg*D_ice)")

    def test_diameters_swapped(self):
        self.fails("m*rho_reg*D_ice/(m*rho_reg*D_ice + (1-m)*rho_ice*D_reg)")

    def test_volume_only(self):
        self.fails("m*rho_reg/(m*rho_reg + (1-m)*rho_ice)")
