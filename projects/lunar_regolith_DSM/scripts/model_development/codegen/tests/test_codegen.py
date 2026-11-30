"""Tests of the model.json pipeline (run in venv_workflows: sympy, numpy).

    venv_workflows/bin/python -m unittest discover -s scripts/model_development/codegen/tests -p 'test_codegen.py'
"""
import copy
import re
import importlib.util
import json
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
CG = HERE.parent
ROOT = CG.parents[2]
sys.path.insert(0, str(CG))
import codegen  # noqa: E402
from exprparse import Reject, parse  # noqa: E402
from schema_check import validate  # noqa: E402

MODELS = CG / "models"
SCHEMA = json.loads((CG / "model.schema.json").read_text())


def load(name):
    return json.loads((MODELS / f"{name}.json").read_text())


class TestParser(unittest.TestCase):
    def setUp(self):
        self.s = {"phi": sp.Symbol("phi"), "k": sp.Symbol("k")}

    def test_accepts_arithmetic_functions_and_exponents(self):
        e = parse("Max(phi, 1e-6)*exp(-k*2.5e-3) + phi**2/3", self.s)
        self.assertIn(sp.Symbol("phi"), e.free_symbols)

    def test_rejects(self):
        bad = {
            "undeclared": "phi + q",
            "underscore": "_phi + 1",
            "dunder": "__import__",
            "attribute": "phi.real",
            "string or brackets": "phi[0]",
            "quote": "'phi'",
            "semicolon": "phi; k",
            "equals": "phi = 1",
            "lambda": "lambda",
            "non-whitelisted function": "Integral(phi, k)",
            "empty": "  ",
            "too long": "phi+" * 2000 + "phi",
        }
        for why, text in bad.items():
            with self.subTest(why), self.assertRaises(Reject):
                parse(text, self.s)

    def test_number_exponent_is_not_a_name(self):
        parse("2.0e4*phi", self.s)          # 'e4' must not be read as an undeclared name


class TestSchema(unittest.TestCase):
    def test_models_validate(self):
        for name in ("A1", "heat_psi"):
            validate(load(name), SCHEMA)

    def test_violations(self):
        m = load("heat_psi")
        cases = []
        x = copy.deepcopy(m); del x["fields"]; cases.append(("missing fields", x))
        x = copy.deepcopy(m); x["extra"] = 1; cases.append(("extra key", x))
        x = copy.deepcopy(m); x["fields"][0]["name"] = "_T"; cases.append(("name pattern", x))
        x = copy.deepcopy(m); x["params"][1] = {"name": "k_pore", "units": "W", "value": 1, "from": "eps"}
        cases.append(("value and from", x))
        x = copy.deepcopy(m); x["params"][0]["from"] = "not_a_member"; cases.append(("unknown AppCtx name", x))
        x = copy.deepcopy(m); x["fields"][0]["test_range"] = [1]; cases.append(("short range", x))
        x = copy.deepcopy(m); del x["to_contract"]["rho_v"]; cases.append(("contract incomplete", x))
        for why, bad in cases:
            with self.subTest(why), self.assertRaises(Reject):
                validate(bad, SCHEMA)

    def test_semantic_rejections(self):
        m = load("heat_psi")
        cases = []
        x = copy.deepcopy(m); x["params"].append({"name": "T_t", "units": "K", "value": 1}); cases.append(x)
        x = copy.deepcopy(m); x["aux"][0]["name"] = "chi"; cases.append(x)                  # no psi
        x = copy.deepcopy(m); x["equations"]["T"]["F1"] = "k*T"; cases.append(x)           # vector F1 without _i
        x = copy.deepcopy(m); x["from_contract"] = {}; cases.append(x)
        x = copy.deepcopy(m); x["to_contract"]["T"] = "grad_T_x"; cases.append(x)          # no derivatives
        x = copy.deepcopy(m); x["compare_with"] = "A1"; cases.append(x)                    # wrong fields
        for bad in cases:
            with self.assertRaises(Reject):
                codegen.Model(bad)


class TestGeneration(unittest.TestCase):
    def test_deterministic_and_check_mode(self):
        with tempfile.TemporaryDirectory() as tmp:
            for name in ("A1", "heat_psi"):
                codegen.main([str(MODELS / f"{name}.json"), "--out", tmp])
            first = {p.name: p.read_text() for p in Path(tmp).iterdir()}
            for name in ("heat_psi", "A1"):
                codegen.main([str(MODELS / f"{name}.json"), "--out", tmp])
            second = {p.name: p.read_text() for p in Path(tmp).iterdir()}
            self.assertEqual(first, second)
            self.assertEqual(codegen.main([str(MODELS / "A1.json"), "--out", tmp, "--check"]), 0)
            (Path(tmp) / "gen_A1.c").write_text(first["gen_A1.c"] + "\n")
            self.assertEqual(codegen.main([str(MODELS / "A1.json"), "--out", tmp, "--check"]), 1)

    def test_committed_files_are_current(self):
        for path in sorted(MODELS.glob("*.json")):
            if path.stem == "candidate" or path.name.endswith(".solver.json"):   # working copy; solver settings
                continue
            self.assertEqual(codegen.main([str(path), "--out", str(ROOT / "src" / "generated"), "--check"]), 0)

    def test_header_holds_sha_and_model(self):
        files, _ = codegen.build(MODELS / "heat_psi.json", "/nonexistent")
        c = next(t for p, t in files.items() if p.name == "gen_heat_psi.c")
        import hashlib
        self.assertIn(hashlib.sha256((MODELS / "heat_psi.json").read_bytes()).hexdigest(), c)
        self.assertIn('"k*grad_T_i"', c)

    def test_jacobian_is_the_derivative(self):
        M = codegen.Model(load("A1"))
        terms = dict(codegen.jacobian_terms(M))
        # dF0_phi/drho_v = alph_sub/rho_ice phi_c^2 phi_ac^2 * (-1)
        self.assertEqual(sp.simplify(terms["J0u[2]"] - sp.diff(M.F0[0], M.u[2])), 0)
        # dF1_T,x / d(grad T)_x = xi_T k(phi)
        k = (1 * 3 + 0) * 3 + 1
        self.assertEqual(sp.simplify(terms[f"J1g[{k * 3 + 0}]"] - sp.diff(M.F1[1][0], M.g[1][0])), 0)

    def test_chain_rule_jacobian_equals_the_inlined_derivative(self):
        """The generated Jacobian (chain rule over named functions, 2026-11-26) equals the derivative of the
        inlined equations, numerically at random points inside each field's test range, for every committed
        model and run 2's final model; and no entry the inlined form has is missing."""
        import random
        paths = [MODELS / f"{n}.json" for n in ("A1", "heat_psi", "check_two_field")] + \
            [MODELS / "calibration" / "fullrun2_S060_clamped.json"]
        for path in paths:
            with self.subTest(model=path.name):
                M = codegen.Model(json.loads(path.read_text()))
                inline = dict(codegen.jacobian_terms(M))
                fdefs, ddefs, terms = codegen.jacobian_chain_terms(M)
                rnd = random.Random(1)
                for _ in range(2):
                    base = {s: sp.Float(rnd.uniform(0.2, 0.8)) for s in
                            M.u + M.ut + sum(M.g, []) + M.a + sum(M.ga, []) + M.X + [M.t]}
                    for k, p in enumerate(M.data["params"]):
                        base[M.p[k]] = sp.Float(float(p["value"]) if "value" in p else
                                                (-20.0 if p.get("from") == "temp0" else rnd.uniform(0.2, 0.8)))
                    for i in range(len(M.fields)):
                        lo, hi = float(M.test_lo[i].xreplace(base)), float(M.test_hi[i].xreplace(base))
                        base[M.u[i]] = sp.Float(rnd.uniform(lo, hi))
                    vals = dict(base)
                    for sym, e in fdefs + ddefs:
                        vals[sym] = sp.Float(float(sp.sympify(e).xreplace(vals).evalf()))
                    got = {o: float(sp.sympify(e).xreplace(vals).evalf()) for o, e in terms}
                    for o, e in inline.items():
                        want = float(e.xreplace(base).evalf())
                        self.assertAlmostEqual(got.get(o, 0.0), want, delta=1e-12 * max(1.0, abs(want)), msg=o)

    def test_power_with_parameter_exponent_has_a_finite_derivative_at_zero(self):
        """(2 Min(Max(psi, 0), 1/2))**m with m a parameter (or a function of parameters only): the generated
        derivative is m (2x)**(m - 1) 2 x', finite at psi = 0, not SymPy's 0/0 form (2026-11-29, run 3)."""
        m = json.loads((MODELS / "examples" / "example_uniform_heat.json").read_text())
        m["name"] = "sharpen"
        m["params"].append({"name": "m_e", "units": "1", "value": 4.5})
        m["functions"] = [{"name": "m_s", "expr": "m_e*1"},
                          {"name": "S_p", "expr": "(2*Min(Max(T - temp0, 0), 1/2))**m_s"}]
        m["equations"]["T"]["F0"] = "C_m*T_t + S_p"
        M = codegen.Model(m)
        fdefs, ddefs, terms = codegen.jacobian_chain_terms(M)
        for sym, e in ddefs + terms:
            self.assertFalse(isinstance(e, sp.Basic) and any(
                a.is_Pow and a.exp.is_negative for a in sp.preorder_traversal(e)
                if isinstance(a, sp.Pow) and a.base.has(sp.Min)), (sym, e))

    def test_large_model_generates_quickly(self):
        """A chain of 40 nested functions in 5 fields generates in seconds (the inlined form did not finish in
        10 minutes on run 3's 48-function model)."""
        import time
        m = json.loads((MODELS / "examples" / "example_uniform_heat.json").read_text())
        m["name"] = "nested"
        m["fields"] = [dict(m["fields"][0], name=n) for n in ("T", "a", "b", "c", "d")]
        fns = [{"name": "f0", "expr": "T*a + b"}]
        for k in range(1, 40):
            fns.append({"name": f"f{k}", "expr": f"f{k - 1}*(1 + c*d) + tanh(f{k - 1})*grad_T_x"})
        m["functions"] = fns
        m["equations"] = {n: {"F0": f"C_m*{n}_t + 0*f39", "F1": f"k_m*grad_{n}_i"} for n in ("T", "a", "b", "c", "d")}
        m["equations"]["T"]["F0"] = "C_m*T_t + f39*1e-30"
        m["from_contract"] = {n: ("T" if n == "T" else "0") for n in ("T", "a", "b", "c", "d")}
        with tempfile.TemporaryDirectory() as tmp:
            (Path(tmp) / "m.json").write_text(json.dumps(m))
            t0 = time.time()
            self.assertEqual(codegen.main([str(Path(tmp) / "m.json"), "--out", tmp]), 0)
            self.assertLess(time.time() - t0, 60)

    def test_new_model_type(self):
        """A two-field model unlike either committed one: psi gradient, coordinates, Min/Abs, list F1."""
        m = {
            "name": "toy2", "fields": [
                {"name": "c", "units": "1", "test_range": [0.1, 0.9]},
                {"name": "w", "units": "J/m^3", "test_range": [-1, 1]}],
            "aux": [{"name": "psi", "units": "1", "default": 1}],
            "params": [{"name": "D", "units": "m^2/s", "value": 1e-9}, {"name": "eps", "units": "m", "from": "eps"}],
            "functions": [{"name": "mob", "expr": "D*Min(Abs(c), 1)*psi"}],
            "equations": {
                "c": {"F0": "psi*c_t", "F1": ["mob*grad_w_x + c*grad_psi_x", "mob*grad_w_y", "0"]},
                "w": {"F0": "w - c**3 + c + x*0", "F1x": "-eps**2*grad_c_x", "F1y": "-eps**2*grad_c_y"}},
            "to_contract": {"ice_fraction": "psi*c", "gas_fraction": "psi*(1 - c)", "T": "0", "rho_v": "0"},
            "from_contract": {"c": "ice_fraction/psi", "w": "0"}}
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "toy2.json"
            p.write_text(json.dumps(m))
            self.assertEqual(codegen.main([str(p), "--out", tmp]), 0)
            c = (Path(tmp) / "gen_toy2.c").read_text()
            self.assertIn("const GenModel gen_model_toy2", c)
            self.assertIn("gaux[0]", c)                          # grad psi reached the kernel
            mod = _load_py(Path(tmp) / "gen_toy2_contract.py")
            psi = np.array([0.5, 1.0])
            u = mod.from_contract({"ice_fraction": np.array([0.2, 0.3]), "gas_fraction": 0, "T": 0, "rho_v": 0},
                                  {"psi": psi}, {"eps": 1e-6})
            np.testing.assert_allclose(u["c"], [0.4, 0.3])


def _load_py(path):
    spec = importlib.util.spec_from_file_location(path.stem, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


class TestSolverSidecar(unittest.TestCase):
    """<model>.solver.json: per-field Newton tolerances go into the descriptor; the model's hash is unchanged."""

    def test_newton_atol_emitted_in_field_order(self):
        with tempfile.TemporaryDirectory() as d:
            m = Path(d) / "heat_psi.json"
            m.write_bytes((MODELS / "heat_psi.json").read_bytes())
            (Path(d) / "heat_psi.solver.json").write_text(json.dumps({"newton_atol": {"T": 1e-11}}))
            files, _ = codegen.build(m, d)
            c = next(txt for p, txt in files.items() if p.name == "gen_heat_psi.c")
            self.assertIn("static const PetscReal newton_atol[1] = {1e-11};", c)
            self.assertIn("Ranges,\n    newton_atol", c)
            plain, _ = codegen.build(MODELS / "heat_psi.json", d)
            p = next(txt for q, txt in plain.items() if q.name == "gen_heat_psi.c")
            sha = re.search(r"[0-9a-f]{64}", p).group(0)
            self.assertIn(sha, c)

    def test_newton_atol_for_a_missing_field_falls_back(self):
        with tempfile.TemporaryDirectory() as d:
            m = Path(d) / "heat_psi.json"
            m.write_bytes((MODELS / "heat_psi.json").read_bytes())
            (Path(d) / "heat_psi.solver.json").write_text(json.dumps({"newton_atol": {"phi": 1e-11}}))
            files, _ = codegen.build(m, d)
            c = next(txt for p, txt in files.items() if p.name == "gen_heat_psi.c")
            self.assertIn("static const PetscReal newton_atol[1] = {-1.0};", c)


class TestContractRoundTrip(unittest.TestCase):
    def test_A1(self):
        mod = _load_py(ROOT / "src" / "generated" / "gen_A1_contract.py")
        rng = np.random.default_rng(1)
        u = {"phi": rng.uniform(0, 1, 50), "T": rng.uniform(-30, -10, 50), "rho_v": rng.uniform(1e-4, 1e-3, 50)}
        par = {k: 1.0 for k, v in mod.PARAM_DEFAULT.items() if v is None}
        c = mod.to_contract(u, None, par)
        np.testing.assert_allclose(c["ice_fraction"] + c["gas_fraction"], 1.0)
        back = mod.from_contract(c, None, par)
        for f in mod.FIELDS:
            np.testing.assert_allclose(back[f], u[f], rtol=1e-15)

    def test_heat_psi(self):
        mod = _load_py(ROOT / "src" / "generated" / "gen_heat_psi_contract.py")
        psi = np.linspace(0, 1, 11)
        c = {"ice_fraction": 0.0, "gas_fraction": psi, "T": np.linspace(-21, -19, 11), "rho_v": 0.0}
        u = mod.from_contract(c, {"psi": psi}, {"temp0": -20})
        c2 = mod.to_contract(u, {"psi": psi}, {"temp0": -20})
        for q in ("gas_fraction", "T"):
            np.testing.assert_allclose(c2[q], c[q])
        # heat_psi's maps use no solver-side param, so none is required (only the params the maps use are)
        self.assertEqual(mod.PARAM_NEEDED, ())
        np.testing.assert_allclose(mod.to_contract(u, {"psi": psi}, {})["T"], c["T"])

    def test_a_used_solver_param_is_required(self):
        """A contract map that uses a solver-side param needs it in par; one that does not, does not."""
        import json
        import tempfile
        m = json.loads((MODELS / "heat_psi.json").read_text())
        m["name"] = "needs_temp0"
        m["to_contract"]["rho_v"] = "1e-12*(temp0 + 273.15)"
        with tempfile.TemporaryDirectory() as tmp:
            (Path(tmp) / "m.json").write_text(json.dumps(m))
            self.assertEqual(codegen.main([str(Path(tmp) / "m.json"), "--out", tmp]), 0)
            mod = _load_py(Path(tmp) / "gen_needs_temp0_contract.py")
            self.assertEqual(mod.PARAM_NEEDED, ("temp0",))
            with self.assertRaises(ValueError):
                mod.to_contract({"T": -20.0}, {"psi": 1.0}, {})


    def test_condition_and_resolution_params_have_no_value(self):
        """Run conditions and resolution lengths (2026-11-25) compile to NaN, so the driver stops unless the run
        sets them with -gen_<name>; a param with both a value and a condition is refused by the schema."""
        m = json.loads((MODELS / "examples" / "example_uniform_heat.json").read_text())
        m["name"] = "with_conditions"
        m["params"] += [{"name": "alpha_c", "units": "1", "condition": "alpha_c"},
                        {"name": "ell", "units": "m", "resolution": {
                            "bounds": ["1e-9", "1e-5"], "choice": "1e-6", "elements_per_length": 4,
                            "derived_in": ["S010"]}}]
        m["equations"]["T"]["F0"] = "C_m*T_t*(1 + alpha_c*ell*sqrt(2*pi)/ell)"
        self.assertFalse(validate(m, SCHEMA))
        with tempfile.TemporaryDirectory() as tmp:
            (Path(tmp) / "m.json").write_text(json.dumps(m))
            self.assertEqual(codegen.main([str(Path(tmp) / "m.json"), "--out", tmp]), 0)
            c = (Path(tmp) / "gen_with_conditions.c").read_text()
            self.assertEqual(c.count("(PetscReal)NAN"), 2)
            self.assertIn("M_PI", c)                    # pi is a named constant (2026-11-25)
        bad = copy.deepcopy(m)
        bad["params"][-2]["value"] = 0.1
        with self.assertRaises(Reject):
            validate(bad, SCHEMA)

    def test_example_for_agents_is_neutral(self):
        """The format example the agents see uses no grain blend and no ice or vapor physics."""
        m = json.loads((MODELS / "examples" / "example_uniform_heat.json").read_text())
        self.assertFalse(validate(m, SCHEMA))
        text = json.dumps(m["equations"]) + json.dumps(m["functions"])
        self.assertNotIn("pore_mask", text)
        self.assertIsNone(re.search(r"\bpsi\b|\bphi\b|phase", json.dumps(m)))

    def test_agent_schema_is_current_neutral_and_a_restriction(self):
        """The agents' schema (2026-11-25) is generated from the full one, names nothing of the previous model,
        and every file valid against it is valid against the full schema (here: the example)."""
        import agent_schema
        self.assertEqual(agent_schema.main(["--check"]), 0)
        text = (CG / "model.schema.agents.json").read_text()
        for word in (r"\bpsi\b", r"\bphi\b", r"\beps\b", r"phase", r"diffuse", r"\bA1\b", "mob_sub", "Kaempfer"):
            self.assertIsNone(re.search(word, text, re.I), word)
        ag = json.loads(text)
        ex = json.loads((MODELS / "examples" / "example_uniform_heat.json").read_text())
        self.assertFalse(validate(ex, ag))
        self.assertFalse(validate(ex, SCHEMA))
        bad = dict(ex, params=ex["params"] + [{"name": "w", "units": "m", "from": "eps"}])
        with self.assertRaises(Reject):
            validate(bad, ag)


if __name__ == "__main__":
    unittest.main()
