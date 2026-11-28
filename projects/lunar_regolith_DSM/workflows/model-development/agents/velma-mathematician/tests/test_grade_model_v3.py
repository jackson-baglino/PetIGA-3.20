"""The clean-slate run's model grader (tasks/_templates/model_v3/grade.py, 2026-11-25): literature numbers must cite a
quote-checked claim containing them, 'from' reads only the run temperature, and declared resolution lengths must
have valid bounds, a choice inside them and an affordable mesh over the condition ranges.

Run: venv_workflows/bin/python -m unittest discover -s workflows/model-development/agents/velma-mathematician/tests \
         -p 'test_grade_model_v3.py'
"""
import importlib.util
import json
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
GRADE = HERE.parent / "tasks" / "_templates" / "model_v3" / "grade.py"
ROOT = HERE.parents[4]
spec = importlib.util.spec_from_file_location("grade_model_v3", GRADE)
G = importlib.util.module_from_spec(spec)
spec.loader.exec_module(G)


def base_model():
    return {
        "name": "m", "fields": [{"name": "T", "units": "K", "test_range": ["temp0 - 1", "temp0 + 1"]}],
        "aux": [{"name": "pore_mask", "units": "1", "default": 1}],
        "params": [{"name": "temp0", "units": "K", "from": "temp0"},
                   {"name": "k_i", "units": "W/(m*K)", "value": 2.29},
                   {"name": "alpha_c", "units": "1", "condition": "alpha_c"}],
        "functions": [], "equations": {"T": {"F0": "T_t", "F1": "k_i*grad_T_i"}},
        "to_contract": {"ice_fraction": "0", "gas_fraction": "pore_mask", "T": "T", "rho_v": "0"},
        "from_contract": {"T": "T"}}


class TestNumbers(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.line = Path(self.tmp.name)
        d = self.line / "steps" / "S005_read" / "untrusted"
        d.mkdir(parents=True)
        (d / "claims.json").write_text(json.dumps({"claims": [
            {"id": "c1", "quote": "D0 = 2.178 × 10⁻⁵ m² s⁻¹ and the exponent is 1.81", "quote_check": {"ok": True}},
            {"id": "c2", "quote": "a value of 9.99", "quote_check": {"ok": False}}]}))
        self.params = ROOT / "workflows" / "model-development" / "goal" / "parameters.json"

    def tearDown(self):
        self.tmp.cleanup()

    def bad(self, m):
        return G.unsourced_numbers(m, self.params, self.line)

    def test_values_of_the_property_file_pass(self):
        self.assertEqual(self.bad(base_model()), [])

    def test_a_cited_quoted_number_passes_with_unit_prefix(self):
        m = base_model()
        m["params"] += [{"name": "D0", "units": "m^2/s", "value": 2.178e-5, "source": "S005:c1"},
                        {"name": "nD", "units": "1", "value": 1.81, "source": "S005:c1"},
                        {"name": "D0cm", "units": "cm^2/s", "value": 0.2178, "source": "S005:c1"}]
        self.assertEqual(self.bad(m), [])

    def test_uncited_wrong_or_unchecked_numbers_fail(self):
        for p, why in (({"name": "x", "units": "1", "value": 3.7}, "cites no source"),
                       ({"name": "x", "units": "1", "value": 3.7, "source": "S005:c1"}, "does not appear"),
                       ({"name": "x", "units": "1", "value": 9.99, "source": "S005:c2"}, "was not found"),
                       ({"name": "x", "units": "1", "value": 3.7, "source": "S009:c1"}, "names no claim")):
            m = base_model()
            m["params"].append(p)
            with self.subTest(why=why):
                self.assertIn(why, " ".join(self.bad(m)))

    def test_ends_of_a_condition_range_pass(self):
        m = base_model()
        m["params"].append({"name": "T_lo", "units": "K", "value": -80.0})
        self.assertEqual(self.bad(m), [])

    def test_celsius_offset_passes(self):
        m = base_model()
        m["params"].append({"name": "T_K0", "units": "K", "value": 273.15})
        self.assertEqual(self.bad(m), [])

    def test_a_number_fixed_by_an_input_derivation_passes(self):
        inputs = self.line / "inputs"
        inputs.mkdir()
        (inputs / "S087_answer.json").write_text(json.dumps({"result_expr": "a_k - 0.5539003", "steps": []}))
        m = base_model()
        m["params"].append({"name": "a_k", "units": "1", "value": 0.5539003, "source": "S087"})
        self.assertEqual(G.unsourced_numbers(m, self.params, self.line, inputs), [])
        m["params"][-1].update(value=0.6, source="S087")
        self.assertIn("does not appear", " ".join(G.unsourced_numbers(m, self.params, self.line, inputs)))
        m["params"][-1].update(source="S099")
        self.assertIn("not a derivation step", " ".join(G.unsourced_numbers(m, self.params, self.line, inputs)))

    def test_bare_number_in_an_equation_fails(self):
        m = base_model()
        m["equations"]["T"]["F1"] = "3.7e-5*grad_T_i"
        self.assertTrue(self.bad(m))


class TestEvolvingFields(unittest.TestCase):
    def test_time_derivative_through_functions_counts(self):
        m = base_model()
        m["fields"] += [{"name": "rho_v", "units": "kg/m^3", "test_range": [0, 1]},
                        {"name": "s", "units": "1", "test_range": [0, 1]}]
        m["functions"] = [{"name": "store", "expr": "rho_v_t + s_t*rho_v"}]     # s_t appears, but not in s's own equation
        m["equations"]["rho_v"] = {"F0": "store", "F1": "0"}
        m["equations"]["s"] = {"F0": "s - pore_mask", "F1": "0"}
        self.assertEqual(G.evolving_fields(m), ["T", "rho_v"])


class TestResolution(unittest.TestCase):
    def model(self, bounds=("1e-9", "1e-5"), choice="1e-6", n=4):
        m = base_model()
        m["params"].append({"name": "ell", "units": "m", "resolution": {
            "bounds": list(bounds), "choice": choice, "elements_per_length": n, "derived_in": ["S010"]}})
        return m

    def test_valid_length_passes(self):
        bad, info = G.resolution_problems(self.model(), {"ell"})
        self.assertEqual(bad, [])
        self.assertIn("DOFs", info)

    def test_underived_length_fails(self):
        bad, _ = G.resolution_problems(self.model(), set())
        self.assertIn("not named in any input derivation", " ".join(bad))

    def test_choice_outside_bounds_or_empty_range_fails(self):
        bad, _ = G.resolution_problems(self.model(choice="1e-4"), {"ell"})
        self.assertIn("outside its bounds", " ".join(bad))
        # a bound that depends on alpha_c and empties the range at small alpha_c
        bad, _ = G.resolution_problems(self.model(bounds=("1e-8", "1e-4*alpha_c"), choice="2e-8"), {"ell"})
        self.assertIn("empty range", " ".join(bad))

    def test_bounds_may_use_min_and_max(self):
        """2026-11-26: run 3's bounds were Min(...) of several limits; the evaluator refused the comma."""
        bad, _ = G.resolution_problems(self.model(bounds=("Max(1e-9, 1e-10)", "Min(1e-5, 2e-5)")), {"ell"})
        self.assertEqual(bad, [])
        bad, _ = G.resolution_problems(self.model(bounds=("0", "1e-5")), {"ell"})    # no lower limit
        self.assertEqual(bad, [])

    def test_unaffordable_mesh_fails(self):
        bad, _ = G.resolution_problems(self.model(bounds=("1e-12", "1e-5"), choice="1e-9"), {"ell"})
        self.assertIn("above the test cap", " ".join(bad))

    def test_only_temp0_may_be_read_from_the_solver(self):
        self.assertEqual(G.FROM_ALLOWED, ("temp0",))


if __name__ == "__main__":
    unittest.main()


class TestDerivationKinks(unittest.TestCase):
    """Max, Min and Abs in a derivation (2026-11-26, run 3b's S063-S064): parsed, and Max(0, rho_v) has rho_v's
    units; Max of two different units is refused."""

    def test_max_with_zero_keeps_units(self):
        import sympy as sp
        sys.path.insert(0, str(HERE.parent / "tasks" / "_shared"))
        import blind as B
        decl = {n: (sp.Function(n), B.quantity("kg/m^3"), 1e-3) for n in ("rho_v", "rho_out")}
        decl["T"] = (sp.Function("T"), B.quantity("K"), 253.0)
        fixed = {c: sp.Symbol(c) for c in "xyzt"}
        units = {n: d[1] for n, d in decl.items()}
        e = B.parse("rho_out(x, y, z, t) - Max(0, rho_v(x, y, z, t))", decl, fixed)
        self.assertEqual(str(B.dims(e, units).dimensionality), "[mass] / [length] ** 3")
        e2 = B.parse("rho_out(x, y, z, t)*exp(-pi*0) - rho_v(x, y, z, t)*log(2)/log(2)", decl, fixed)
        self.assertEqual(str(B.dims(e2, units).dimensionality), "[mass] / [length] ** 3")
        bad = B.parse("Max(T(x, y, z, t), rho_v(x, y, z, t))", decl, fixed)
        with self.assertRaises(B.Reject):
            B.dims(bad, units)
