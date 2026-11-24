"""The full run's parameter file: every entry has a value, units that parse, a source and a defining equation.

The defining equation became required on 2026-11-24, after the first full run combined two parameters written in
different forms (d0 in supersaturation form, beta in density form), and took the current code's relaxation time
for Kaempfer & Plapp's.
"""
import json
import unittest
from pathlib import Path

import pint

ROOT = Path(__file__).resolve().parents[3]
PARAMS = ROOT / "workflows" / "model-development" / "goal" / "parameters.json"


class TestParameterFile(unittest.TestCase):
    def setUp(self):
        self.P = json.loads(PARAMS.read_text())["parameters"]
        self.ureg = pint.UnitRegistry()

    def test_every_entry_complete(self):
        for key, e in self.P.items():
            with self.subTest(key=key):
                self.assertIsInstance(e.get("value"), (int, float))
                self.assertTrue(e.get("source"))
                self.assertGreater(len(e.get("defined_by") or ""), 10)

    def test_units_parse(self):
        for key, e in self.P.items():
            with self.subTest(key=key, units=e["units"]):
                self.ureg.parse_units(e["units"].replace("^", "**").replace(" ", "*"))

    def test_code_numerical_parameters_absent(self):
        # A model derives its own phase-field relaxation time, mobility and coupling (2026-11-24).
        for key in ("tau_sub", "M_sub", "alpha_src", "lambda"):
            self.assertNotIn(key, self.P)

    def test_beta_forms_consistent(self):
        P = self.P
        self.assertAlmostEqual(P["beta_sigma"]["value"] * P["rho_vs"]["value"] / P["rho_i"]["value"] / P["beta"]["value"],
                               1.0, places=12)


if __name__ == "__main__":
    unittest.main()
