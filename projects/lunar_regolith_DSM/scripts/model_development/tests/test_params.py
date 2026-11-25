"""The model-development agents' physical-property file (layout of 2026-11-25, clean-slate run).

Every entry has a meaning, units that parse, a value (a number or a [low, high] range) and a source; and the file
holds no model or numerical parameter and no empirical law, so that it does not steer the agents toward a model.

Run: venv_workflows/bin/python -m unittest scripts.model_development.tests.test_params
"""
import json
import unittest
from pathlib import Path

import pint

ROOT = Path(__file__).resolve().parents[3]
PARAMS = ROOT / "workflows" / "model-development" / "goal" / "parameters.json"
GROUPS = ("conditions", "ice", "pore_gas_air", "regolith", "water_vapor_and_phase_change", "constants")
# Model or numerical parameters, reference values and empirical laws the agents must choose themselves
# (user, 2026-11-25).
FORBIDDEN = ("eps", "tau_sub", "M_sub", "alpha_src", "lambda", "a1", "a2", "T0", "rho_vs", "D_v", "D_v0", "D_exp",
             "d0", "beta_sigma", "theta_rad", "cos_theta", "b_vs", "ashrae_K0", "ashrae_K1", "ashrae_K2",
             "ashrae_K3", "ashrae_K4", "ashrae_K5", "R_v")


class TestPhysicalPropertyFile(unittest.TestCase):
    def setUp(self):
        self.doc = json.loads(PARAMS.read_text())
        self.entries = {k: e for g in GROUPS for k, e in self.doc[g].items()}
        self.ureg = pint.UnitRegistry()

    def test_groups_and_complete_entries(self):
        for g in GROUPS:
            self.assertIn(g, self.doc)
        for key, e in self.entries.items():
            with self.subTest(key=key):
                self.assertTrue(e.get("meaning"))
                self.assertTrue(e.get("source"))
                v = e.get("value")
                self.assertTrue(isinstance(v, (int, float)) or (isinstance(v, list) and len(v) == 2)
                                or isinstance(v, dict), v)

    def test_units_parse(self):
        for key, e in self.entries.items():
            with self.subTest(key=key, units=e["units"]):
                self.ureg.parse_units(e["units"].replace("^", "**").replace(" ", "*"))

    def test_no_model_parameters_or_empirical_laws(self):
        for key in FORBIDDEN:
            self.assertNotIn(key, self.entries)

    def test_beta_given_as_relation_and_range(self):
        b = self.entries["beta"]
        self.assertIn("alpha_c", b["defined_by"])
        lo, hi = b["value"]["range_over_T_and_alpha_c"]
        self.assertLess(lo, hi)

    def test_ranges(self):
        c = self.doc["conditions"]
        self.assertEqual(c["temperature"]["value"], [-80.0, 0.0])
        self.assertEqual(c["condensation_coefficient"]["value"], [1e-4, 1.0])


if __name__ == "__main__":
    unittest.main()
