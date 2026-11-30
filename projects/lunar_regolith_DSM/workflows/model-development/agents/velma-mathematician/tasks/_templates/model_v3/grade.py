#!/usr/bin/env python3
"""Grader for a run-time `model` step of the clean-slate run (goal brief v3, 2026-11-25): model.json. Never shown to
the agent. Needs no answer key.

Checks:
- the real code generator (the run's build checkout) accepts the file with --strict-units: schema, the
  whitelisted parser, every name declared, units of every term in every equation, the F0 - div(F1) form;
- every number is simple (an integer or a small fraction), a value of parameters.json, or a param that cites a
  literature claim whose quote a script found on its page and which contains that number;
- 'from' names only the run temperature (temp0): the model reads nothing else from the existing solver;
- every resolution length is derived (its name appears in an input derivation), its bounds and its choice are
  finite and positive with lo < hi and lo <= choice <= hi over the ranges of temperature, alpha_c and theta, and
  its mesh rule gives a demonstration-sized domain within the test caps at the expected conditions;
- every function that depends on a resolution length is named in an input derivation;
- the generated contract module round-trips (field values -> contract -> field values) at random states, the
  volume fractions are physical (each in [0, 1], ice + gas <= 1), and the maps stay finite inside a grain;
- the grain geometry is the aux field pore_mask (the gridded data), the name the agents' schema gives;
- the agent's check functions rerun without error (sandboxed, offline).
Unlike the run-2 grader (../model/grade.py), no field name is required: the agent chooses its own unknowns.
The generator runs in a macOS sandbox with no network that may write only to a temporary folder, because the
file was written by an agent that read untrusted paper text.
Not checked here (listed in the run report): that the equations are physically right, and that a cited claim
supports the use made of it; the acceptance tests, the claim-use review and the user decide those.
"""
import importlib.util
import itertools
import json
import math
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import common  # noqa: E402

PROJECT = HERE.parents[6]
CHECKOUT = PROJECT.parents[1] / ".claude" / "worktrees" / "fullrun-code" / "projects" / "lunar_regolith_DSM"

FROM_ALLOWED = ("temp0",)
GEOM = "pore_mask"           # the grain geometry's name in the agents' schema (never psi; user, 2026-11-25)
# The condition grid every resolution length is checked over (parameters.json "conditions"; user, 2026-11-25).
T_GRID_C = (-80.0, -60.0, -40.0, -20.0, -10.0, 0.0)
ALPHA_GRID = (1e-4, 1e-3, 1e-2, 1e-1, 1.0)
ALPHA_EXPECTED_MIN = 1e-3
THETA_GRID = tuple(math.radians(d) for d in (20.0, 90.0, 160.0))
# Affordability: a demonstration-sized 2D domain (the run-2 demonstration was 90 um x 48 um) must fit the test
# caps of run_test.sh (8 ranks, at most 100k DOFs per rank) at the expected conditions.
DEMO_AREA_M2 = 90e-6 * 48e-6
DOF_CAP = 8 * 100_000
NAME = re.compile(r"[A-Za-z][A-Za-z0-9_]*")
NUM = re.compile(r"(?<![A-Za-z_0-9.])(\d+\.?\d*(?:[eE][-+]?\d+)?|\.\d+(?:[eE][-+]?\d+)?)")


def sandboxed(cmd, cwd, writable):
    prof = ("(version 1)(allow default)(deny network*)(deny file-write*)"
            f'(allow file-write* (subpath "{Path(writable).resolve()}") (subpath "/private/tmp")'
            ' (subpath "/private/var/folders") (literal "/dev/null"))')
    return subprocess.run(["sandbox-exec", "-p", prof, *cmd], cwd=cwd, capture_output=True, text=True, timeout=600)


def main(argv):
    answer, _task, _run_dir, ws = common.load(argv)
    line_run = Path(argv[2]).resolve() if len(argv) > 2 else None
    checks = []
    try:
        model = json.loads((ws / "model.json").read_text())
    except (OSError, ValueError) as e:
        return common.emit("model", False, f"model.json unreadable: {e}")
    params_file = ws / "inputs" / "parameters.json"
    aux = [a.get("name") for a in model.get("aux", [])]
    checks.append({"check": "the grain geometry is the aux field pore_mask", "pass": GEOM in aux and "psi" not in aux,
                   "details": aux})
    bad = unsourced_numbers(model, params_file, line_run, ws / "inputs")
    checks.append({"check": "every number is simple, a value of parameters.json, or a param citing a checked "
                   "literature claim that contains it", "pass": not bad, "details": bad[:12] or "ok"})
    derived = derived_names(ws / "inputs")
    bad = [f"params.{p.get('name')}: from {p['from']!r} is not allowed" for p in model.get("params", [])
           if "from" in p and p["from"] not in FROM_ALLOWED]
    checks.append({"check": "'from' names only " + ", ".join(FROM_ALLOWED), "pass": not bad,
                   "details": bad[:8] or "ok"})
    bad, info = resolution_problems(model, derived)
    checks.append({"check": "resolution lengths: derived, bounds and choice valid over the condition ranges, "
                   "affordable mesh", "pass": not bad, "details": (bad[:8] + ([info] if info else [])) or "ok"})
    bad = underived_resolution_quantities(model, derived)
    checks.append({"check": "every function that depends on a resolution length is named in an input derivation",
                   "pass": not bad, "details": bad[:8] or "ok"})
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        (tmp / "graded.json").write_text(json.dumps(dict(model, name="graded")))
        gen = tmp / "generated"
        gen.mkdir()
        p = sandboxed([str(PROJECT / "venv_workflows" / "bin" / "python"), "-I",
                       str(CHECKOUT / "scripts" / "model_development" / "codegen" / "codegen.py"),
                       str(tmp / "graded.json"), "--out", str(gen), "--strict-units"], CHECKOUT, tmp)
        ok = p.returncode == 0
        checks.append({"check": "code generator accepts it (schema, names, units, form)", "pass": ok,
                       "details": "ok" if ok else (p.stdout + p.stderr).strip()[-900:]})
        contract_py = gen / "gen_graded_contract.py"
        if ok and contract_py.exists():
            checks += contract_checks(model, contract_py, tmp)
    n_ok, n, rows = common.step_checks(answer, ws)
    checks.append({"check": "check functions rerun", "pass": n_ok >= 1 and all(r.get("rerun_ok", True) for r in rows),
                   "details": f"{n_ok} of {n} steps; {rows}"[:1200]})
    return common.emit("model", all(c["pass"] for c in checks), {"fields": [f.get("name") for f in model.get(
        "fields", [])]}, checks)


# ------------------------------------------------------------------------------------------------ parameters
def placeholder_params(model):
    """Values for every param at the central conditions (-20 C, alpha_c 1e-2, theta 90 degrees), resolution
    lengths at their choice, for evaluating test ranges and contract maps."""
    par = {}
    for p in model.get("params", []):
        if "value" in p:
            par[p["name"]] = float(p["value"])
        elif p.get("from") == "temp0":
            par[p["name"]] = -20.0
        elif p.get("condition") == "alpha_c":
            par[p["name"]] = 1e-2
        elif p.get("condition") == "theta":
            par[p["name"]] = math.pi / 2
        else:
            par[p["name"]] = 1.0
    for p in model.get("params", []):
        if "resolution" in p:
            try:
                par[p["name"]] = eval_num(p["resolution"]["choice"], par)
            except (ValueError, TypeError, ZeroDivisionError):
                pass
    return par


def condition_grid(model):
    """Param dicts over the full condition ranges, each with the expected flag (alpha_c >= 1e-3)."""
    base = placeholder_params(model)
    t_names = [p["name"] for p in model.get("params", []) if p.get("from") == "temp0"]
    a_names = [p["name"] for p in model.get("params", []) if p.get("condition") == "alpha_c"]
    th_names = [p["name"] for p in model.get("params", []) if p.get("condition") == "theta"]
    for T, a, th in itertools.product(T_GRID_C, ALPHA_GRID, THETA_GRID):
        par = dict(base)
        par.update({n: T for n in t_names})
        par.update({n: a for n in a_names})
        par.update({n: th for n in th_names})
        yield par, a >= ALPHA_EXPECTED_MIN, (T, a, round(math.degrees(th)))


def resolution_problems(model, derived):
    """([problem], info) for the resolution lengths (added 2026-11-25; replaces the run-2 rule that eps is read
    from the solver). The tests set each length to its choice and size the mesh with its rule, so a rule that
    fails here would fail every test."""
    res = [p for p in model.get("params", []) if "resolution" in p]
    bad, worst_dofs = [], 0.0
    nf = len(model.get("fields", []))
    for p in res:
        r, name = p["resolution"], p["name"]
        if name not in derived:
            bad.append(f"{name}: not named in any input derivation (its bounds and mesh rule must be derived)")
        if not float(r.get("elements_per_length", 0)) >= 1:
            bad.append(f"{name}: elements_per_length must be at least 1")
            continue
        seen = set()
        for par, expected, where in condition_grid(model):
            try:
                lo, hi = (eval_num(v, par) for v in r["bounds"])
                ch = eval_num(r["choice"], par)
            except (ValueError, TypeError, ZeroDivisionError) as e:
                bad.append(f"{name}: cannot evaluate at T={where[0]} C, alpha_c={where[1]:g}: {e}")
                break
            msg = None
            # a lower bound of 0 means no lower limit (2026-11-26, run 3's W); the upper bound and the choice
            # must be positive
            if not (all(math.isfinite(v) for v in (lo, hi, ch)) and lo >= 0 and hi > 0 and ch > 0):
                msg = f"non-finite or negative bounds, or non-positive choice ({lo:.3g}, {hi:.3g}, {ch:.3g})"
            elif not lo < hi:
                msg = f"empty range: lower bound {lo:.3g} m >= upper bound {hi:.3g} m"
            elif not lo <= ch <= hi:
                msg = f"choice {ch:.3g} m outside its bounds [{lo:.3g}, {hi:.3g}] m"
            if msg and msg.split(":")[0] not in seen:
                seen.add(msg.split(":")[0])
                bad.append(f"{name} at T={where[0]} C, alpha_c={where[1]:g}, theta={where[2]} deg: {msg}")
            if not msg and expected:
                h = ch / float(r["elements_per_length"])
                worst_dofs = max(worst_dofs, DEMO_AREA_M2 / h ** 2 * max(nf, 1))
    if res and worst_dofs > DOF_CAP:
        bad.append(f"mesh rule: a 90 um x 48 um 2D domain needs {worst_dofs:.3g} DOFs at the expected conditions "
                   f"(alpha_c >= 1e-3), above the test cap of {DOF_CAP:.0f} (8 ranks x 100k)")
    info = f"largest demonstration mesh at the expected conditions: {worst_dofs:.3g} DOFs" if res else ""
    return bad, info


def derived_names(inputs):
    """Names declared or used in the derivation answers given as inputs."""
    derived = set()
    for f in sorted(Path(inputs).glob("*answer.json")):
        try:
            a = json.loads(f.read_text())
        except (OSError, ValueError):
            continue
        derived |= {str(s.get("name", "")).split("(")[0].strip() for s in a.get("symbols") or []}
        derived |= set(NAME.findall(str(a.get("result_expr", ""))))
    return derived


def underived_resolution_quantities(model, derived):
    """Model functions whose value depends on a resolution length (directly or through other functions) and whose
    name appears in no input derivation: each must come from a graded derivation step under the same name."""
    funcs = {f.get("name"): str(f.get("expr", "")) for f in model.get("functions", [])}
    res = {p["name"] for p in model.get("params", []) if "resolution" in p}
    depends = set(res)
    changed = True
    while changed:
        changed = False
        for name, expr in funcs.items():
            if name not in depends and set(NAME.findall(expr)) & depends:
                depends.add(name)
                changed = True
    return [f"functions.{n}: depends on a resolution length but is not named in any input derivation"
            for n in sorted(depends - res) if n in funcs and n not in derived]


# --------------------------------------------------------------------------------------------------- numbers
def simple(v):
    """An integer or a simple fraction up to 12 in size (1/2, 1/3, 3/4, 5/6, ...): structure, not physics."""
    return abs(v) <= 12 and abs(v * 12 - round(v * 12)) < 1e-9


def parameter_values(params_file):
    """Every scalar value of parameters.json (the grouped layout of 2026-11-25), and the ends of its ranges."""
    try:
        doc = json.loads(Path(params_file).read_text())
    except (OSError, ValueError):
        return []
    out = []
    for group in doc.values():
        if isinstance(group, dict):
            for e in group.values():
                if isinstance(e, dict) and isinstance(e.get("value"), (int, float)):
                    out.append(float(e["value"]))
                elif isinstance(e, dict) and isinstance(e.get("value"), list):
                    # the ends of a condition range (2026-11-26: run 3b's model named T_lo = -80, the lower end
                    # of the temperature range in parameters.json, and the grader refused it)
                    out += [float(v) for v in e["value"] if isinstance(v, (int, float))]
    return out


SUPERSCRIPT = str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹⁻⁺", "0123456789-+")
QUOTE_NUM = re.compile(r"(\d+(?:\.\d+)?)(?:\s*[×x\*]\s*10\s*\^?\s*\{?\s*([-+]?\d+)\}?|\s*[eE]\s*([-+]?\d+))?")


def quoted_numbers(text):
    """The numbers written in a quote: plain decimals, 1.2e-3, 1.2 x 10^-3, 1.2 × 10⁻³ (unicode minus too)."""
    t = str(text).translate(SUPERSCRIPT).replace("−", "-").replace("–", "-")
    out = []
    for m in QUOTE_NUM.finditer(t):
        mant = float(m.group(1))
        exp = m.group(2) or m.group(3)
        out.append(mant * 10 ** int(exp) if exp else mant)
    # a minus sign written before the number
    return out + [-v for v in out]


def literature_claim(line_run, source):
    """The claim that '<read step id>:<claim id>' names, from the line run's read steps; None if absent."""
    if not line_run or ":" not in str(source):
        return None
    sid, _, cid = str(source).partition(":")
    for f in sorted((line_run / "steps").glob(f"{sid}_*/untrusted/claims.json")):
        try:
            for c in json.loads(f.read_text()).get("claims", []):
                if str(c.get("id")) == cid:
                    return c
        except (OSError, ValueError):
            continue
    return None


def matches_quote(v, claim):
    """v equals a number of the quote, allowing a unit-prefix power of ten (hPa -> Pa, cm^2 -> m^2)."""
    for q in quoted_numbers(claim.get("quote", "")):
        if q == 0:
            continue
        r = v / q
        if r > 0 and abs(math.log10(r) - round(math.log10(r))) < 1e-6 and abs(round(math.log10(r))) <= 9:
            return True
    return False


DERIVED_NUM = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][-+]?\d+)?")


def derived_number(inputs_dir, step_id, v):
    """'' when the derivation step step_id was given as input and its answer contains the number v (to 1e-6,
    relative); else the reason. The brief allows numbers that come from a derivation step (section 6.1); added
    2026-11-27, when run 3b's model file could not use the constants its own graded derivations had fixed."""
    f = Path(inputs_dir) / f"{step_id}_answer.json"
    if not f.is_file():
        return f"source {step_id!r} is not a derivation step given as input to this model step"
    text = f.read_text()
    for tok in DERIVED_NUM.findall(text):
        try:
            x = float(tok)
        except ValueError:
            continue
        if x == v or abs(x - v) <= 1e-6 * max(abs(v), 1e-300):
            return ""
    return f"{v:g} does not appear in derivation {step_id}'s answer"


def unsourced_numbers(model, params_file, line_run, inputs_dir=None):
    """Numbers in equations, functions and params that are neither simple, nor a value of parameters.json, nor a
    param whose 'source' names a quote-checked literature claim containing the number. Numbers from the
    literature must therefore be named params, so that each one traces to a page."""
    # 273.15, the offset of the Celsius scale, is a definition, not a measured value (2026-11-26: run 3b's S073
    # named T_K0 = 273.15 to convert the solver's degrees C, and the grader refused it)
    known = parameter_values(params_file) + [273.15]

    def ok(v):
        return simple(v) or any(abs(v - k) <= 1e-6 * max(abs(k), 1e-300) for k in known)
    bad = []
    texts = [("functions." + f.get("name", "?"), f.get("expr", "")) for f in model.get("functions", [])]
    for fld, eq in (model.get("equations") or {}).items():
        for part, val in (eq or {}).items():
            texts.append((f"equations.{fld}.{part}", json.dumps(val) if not isinstance(val, str) else val))
    for where, text in texts:
        for tok in NUM.findall(str(text)):
            if not ok(float(tok)):
                bad.append(f"{where}: {tok} (give it a named param whose 'source' is the derivation step that "
                           f"fixes it, e.g. \"S087\", or a checked claim)")
    for p in model.get("params", []):
        if not isinstance(p.get("value"), (int, float)) or ok(float(p["value"])):
            continue
        v = float(p["value"])
        if "source" not in p:
            bad.append(f"params.{p.get('name')}: {v:g} is not in parameters.json and cites no source (give "
                       "'source': the id of the derivation step that fixes it, e.g. \"S087\", or '<read step>:<claim>')")
            continue
        if re.fullmatch(r"S\d{3}", str(p["source"])):
            why = derived_number(inputs_dir, p["source"], v)
            if why:
                bad.append(f"params.{p.get('name')}: {why}")
            continue
        claim = literature_claim(line_run, p["source"])
        if claim is None:
            bad.append(f"params.{p.get('name')}: source {p['source']!r} names no claim of a read step")
        elif not (claim.get("quote_check") or {}).get("ok"):
            bad.append(f"params.{p.get('name')}: the quote of claim {p['source']} was not found on its page")
        elif not matches_quote(v, claim):
            bad.append(f"params.{p.get('name')}: {v:g} does not appear in the quote of claim {p['source']}")
    return bad


# -------------------------------------------------------------------------------------------------- contract
def evolving_fields(model):
    """Fields whose own equation holds their time derivative, directly or through functions. Only these carry
    state from step to step, so only their values must survive the output contract round trip (2026-11-28: run
    3b's psi_s, a smoothed geometry solved from pore_mask at every step with no time derivative, cannot be
    recovered pointwise from the outputs, and S099-S106 failed the round trip on it)."""
    funcs = {f.get("name"): set(NAME.findall(str(f.get("expr", "")))) for f in model.get("functions", [])}

    def expand(names, seen=None):
        seen = set() if seen is None else seen
        for n in names:
            if n in seen:
                continue
            seen.add(n)
            if n in funcs:
                expand(funcs[n], seen)
        return seen
    eqs = model.get("equations") or {}
    # a field evolves when its own equation holds its own time derivative (directly or through functions); a field
    # whose equation has none (an elliptic or algebraic constraint, such as a smoothed geometry) is fixed by the
    # other fields and the geometry at every step, whatever value it starts from
    return [f["name"] for f in model.get("fields", [])
            if f"{f['name']}_t" in expand(set(NAME.findall(json.dumps(eqs.get(f["name"], {})))))]


def contract_checks(model, contract_py, tmp):
    checks = []
    shutil.copyfile(contract_py, tmp / "contract_mod.py")
    spec = importlib.util.spec_from_file_location("contract_mod", tmp / "contract_mod.py")
    mod = importlib.util.module_from_spec(spec)
    try:
        spec.loader.exec_module(mod)
        rng = np.random.default_rng(7)
        par = placeholder_params(model)
        worst_rt, worst_vol, bad_range = 0.0, 0.0, []
        evolving = set(evolving_fields(model))
        for f in model["fields"]:
            if not f.get("test_range"):
                bad_range.append(f["name"])
        for _ in range(20):
            u = {}
            for f in model["fields"]:
                lo, hi = f.get("test_range") or [0.1, 0.9]
                u[f["name"]] = rng.uniform(eval_num(lo, par), eval_num(hi, par))
            # pore points: the mask in (0, 1) at quadrature points next to a grain surface, or 1. Never exactly 0,
            # where from_contract gives each field its stated grain value by design (as in run 2's grader); the
            # grain itself is checked below for finite maps (2026-11-28: sampling 0 failed run 3b's S106 for that)
            g = rng.uniform(0.0, 1.0) if rng.random() < 0.5 else 1.0
            c = mod.to_contract(u, {GEOM: g}, par)
            back = mod.from_contract(c, {GEOM: g}, par)
            if g == 1.0:
                # no grain: every evolving field must come back exactly
                for k in u:
                    if k in evolving:
                        worst_rt = max(worst_rt, abs(float(back[k]) - u[k]) / max(abs(u[k]), 1e-30))
            else:
                # in the diffuse grain surface a field may have no effect on the outputs there (2026-11-30, run 3's
                # repair: the ice field inside the grain), so it need not come back; the outputs must: converting
                # the recovered fields forward again gives the same output quantities
                c2 = mod.to_contract({**u, **{k: back[k] for k in back}}, {GEOM: g}, par)
                for k in c:
                    worst_rt = max(worst_rt, abs(float(c2[k]) - float(c[k])) / max(abs(float(c[k])), 1e-30))
            worst_vol = max(worst_vol, float(c["ice_fraction"]) + float(c["gas_fraction"]) - 1.0)
            for k in ("ice_fraction", "gas_fraction"):
                if not -1e-12 <= float(c[k]) <= 1 + 1e-12:
                    bad_range.append(f"{k}={float(c[k]):.3g}")
        checks.append({"check": "contract round trip of the fields with a time derivative", "pass": worst_rt < 1e-9,
                       "details": f"worst relative error {worst_rt:.2e} over 20 random states: fields "
                                  f"{sorted(evolving)} where pore_mask = 1; the output quantities after a second "
                                  "forward conversion where 0 < pore_mask < 1 (fields without a time derivative "
                                  "are solved each step and need only a finite starting value)"})
        checks.append({"check": "ice + gas <= 1", "pass": worst_vol < 1e-9,
                       "details": f"largest ice + gas - 1 = {worst_vol:.2e}"})
        checks.append({"check": "fractions in [0, 1]; every field has a test_range", "pass": not bad_range,
                       "details": sorted(set(bad_range))[:8] or "ok"})
        # Inside a grain (mask = 0) and at its edge the maps must stay finite: the tests write initial states there.
        nonfinite = []
        T0 = next((par[p["name"]] for p in model.get("params", []) if p.get("from") == "temp0"), -20.0)
        with np.errstate(all="ignore"):
            for g in (0.0, 1e-12, 1e-6, 1e-3):
                for ice_share in (0.0, 0.5, 1.0):
                    c = {"ice_fraction": g * ice_share, "gas_fraction": g * (1 - ice_share), "T": T0,
                         "rho_v": 1e-3}
                    try:
                        back = mod.from_contract(c, {GEOM: g}, par)
                        ok = all(np.isfinite(float(v)) for v in back.values())
                    except Exception as e:  # noqa: BLE001
                        ok, back = False, {"error": f"{type(e).__name__}: {e}"}
                    if not ok:
                        nonfinite.append(f"pore_mask={g:g}, ice share {ice_share:g}: {back}")
        checks.append({"check": "contract maps finite inside and at the edge of a grain (pore_mask = 0, 1e-12, "
                       "1e-6, 1e-3)", "pass": not nonfinite,
                       "details": ("; ".join(nonfinite)[:500] + " -- a field with no meaning inside a grain may "
                                   "state its value there with 'grain_value' (model_format.schema.json)")
                       if nonfinite else "ok"})
    except Exception as e:  # noqa: BLE001 - any failure of the agent's maps is a failed check
        checks.append({"check": "contract round trip", "pass": False, "details": f"{type(e).__name__}: {e}"})
    return checks


def eval_num(v, par):
    """A number, or a simple expression in the params (e.g. 'temp0 - 1', 'sqrt(D*beta)'), evaluated safely."""
    if isinstance(v, (int, float)):
        return float(v)
    import sympy as sp
    text = str(v)
    funcs = {"sqrt": sp.sqrt, "exp": sp.exp, "log": sp.log, "Min": sp.Min, "Max": sp.Max, "cos": sp.cos,
             "sin": sp.sin, "Abs": sp.Abs, "pi": sp.pi}
    names = set(re.findall(r"[A-Za-z_][A-Za-z_0-9]*", text)) - {"e"} - set(funcs)
    if not re.fullmatch(r"[A-Za-z0-9_ +\-*/.(),]*", text) or "__" in text or names - set(par):
        raise ValueError(f"{v!r} is not a number or an expression in the params")
    e = sp.sympify(text, locals={**{k: sp.Symbol(k) for k in par}, **funcs})
    return float(e.subs({sp.Symbol(k): val for k, val in par.items()}))


if __name__ == "__main__":
    sys.exit(main(sys.argv))
