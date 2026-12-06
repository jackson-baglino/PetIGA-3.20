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
GROUPS = ("conditions", "ice", "pore_gas_air", "regolith", "water_vapor_and_phase_change", "interface_relations",
          "user_selected_laws", "constants")
# Quantities given by their defining relation only, never a value (user, 2026-11-25).
RELATIONS = ("v_n", "chi", "a", "d_0", "beta_sub", "hertz_knudsen", "interface_condition", "vapor_pressure_ice",
             "vapor_diffusivity")
# Model or numerical parameters, reference values and empirical laws the agents must choose themselves
# (user, 2026-11-25).
FORBIDDEN = ("eps", "tau_sub", "M_sub", "alpha_src", "lambda", "a1", "a2", "T0", "rho_vs", "D_v", "D_v0", "D_exp",
             "d0", "beta", "beta_sigma", "theta_rad", "cos_theta", "b_vs", "ashrae_K0", "ashrae_K1", "ashrae_K2",
             "ashrae_K3", "ashrae_K4", "ashrae_K5", "R_v",
             # a fixed air density (user, 2026-11-25: give the molar mass; the modeler computes the density) and
             # the name 'equilibrium' for the actual interface vapor density
             "rho_a", "rho_v_eq", "psi")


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
                if key in RELATIONS:
                    continue
                v = e.get("value")
                self.assertTrue(isinstance(v, (int, float)) or (isinstance(v, list) and len(v) == 2), v)

    def test_units_parse(self):
        for key, e in self.entries.items():
            with self.subTest(key=key, units=e["units"]):
                self.ureg.parse_units(e["units"].replace("^", "**").replace(" ", "*"))

    def test_no_model_parameters_or_empirical_laws(self):
        for key in FORBIDDEN:
            self.assertNotIn(key, self.entries)

    def test_interface_quantities_are_relations_without_values(self):
        rel = self.doc["interface_relations"]
        self.assertEqual(set(rel) | {"vapor_pressure_ice", "vapor_diffusivity"}, set(RELATIONS))
        for key in RELATIONS:
            with self.subTest(key=key):
                self.assertNotIn("value", self.entries[key])
                self.assertTrue(self.entries[key]["defined_by"])
        self.assertIn("alpha_c", rel["beta_sub"]["defined_by"])
        for name in ("gamma_iv", "a^3", "k_B", "T"):
            self.assertIn(name, rel["d_0"]["defined_by"])
        cond = rel["interface_condition"]["defined_by"]
        for name in ("rho_vs(T)", "d_0 chi", "beta_sub v_n"):
            self.assertIn(name, cond)
        self.assertIn("M_a", self.doc["pore_gas_air"])

    def test_user_selected_laws_match_the_solver_fit(self):
        """The vapor-pressure coefficients equal the solver's (src/material_properties.c), which are Moure & Fu
        2024's Table S2; the user chose them on 2026-11-27."""
        import re as _re
        src = (ROOT / "src" / "material_properties.c").read_text()
        vals = dict(_re.findall(r"(K[0-5]) = ([-0-9.e+]+)", src))
        g = self.doc["user_selected_laws"]
        for i in range(6):
            self.assertEqual(g[f"k_p{i}"]["value"], float(vals[f"K{i}"]))
        self.assertEqual((g["D_wa0"]["value"], g["n_wa"]["value"], g["T_wa0"]["value"]), (2.178e-5, 1.81, 273.15))

    def test_ranges(self):
        c = self.doc["conditions"]
        self.assertEqual(c["temperature"]["value"], [-80.0, 0.0])
        self.assertEqual(c["condensation_coefficient"]["value"], [1e-4, 1.0])


if __name__ == "__main__":
    unittest.main()
