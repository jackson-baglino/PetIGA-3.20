"""Checks of model.json (S058). Run: python scratch/check.py"""
import json
import math
import re
import random

import numpy as np
import pint
import sympy as sp
from scipy.integrate import quad

M = json.load(open("model.json"))
ureg = pint.UnitRegistry()
X, Y, Z, TT = sp.symbols("x y z t")
FIELDS = [f["name"] for f in M["fields"]]
AUX = [a["name"] for a in M["aux"]]
PARAMS = {p["name"]: p for p in M["params"]}
FUNCS = M["functions"]
ALLOWED_FUNCS = {"exp", "log", "sqrt", "tanh", "sinh", "cosh", "sin", "cos", "Abs", "Max", "Min"}


def all_names():
    names = set(PARAMS) | set(AUX) | {f["name"] for f in FUNCS} | {"x", "y", "z", "t"}
    for f in FIELDS:
        names |= {f, f + "_t"} | {f"grad_{f}_{c}" for c in "xyz"}
    for a in AUX:
        names |= {f"grad_{a}_{c}" for c in "xyz"}
    names |= {"ice_fraction", "gas_fraction"}  # contract quantities (from_contract, grain_value only)
    return names


NAMES = all_names()
LOC = {n: sp.Symbol(n) for n in NAMES}
LOC.update({"Min": sp.Min, "Max": sp.Max, "Abs": sp.Abs, "pi": sp.pi})


def P(e):
    return sp.sympify(e, locals=LOC) if isinstance(e, str) else sp.Float(e)


def every_expr():
    out = []
    for f in M["fields"]:
        for k in ("test_range", "bounds"):
            for e in f.get(k, []):
                out.append((f"{f['name']}.{k}", e))
        if "grain_value" in f:
            out.append((f"{f['name']}.grain_value", f["grain_value"]))
    for p in M["params"]:
        r = p.get("resolution")
        if r:
            for e in r["bounds"]:
                out.append((p["name"] + ".bounds", e))
            out.append((p["name"] + ".choice", r["choice"]))
    for f in FUNCS:
        out.append(("fn " + f["name"], f["expr"]))
    for k, eq in M["equations"].items():
        out.append((k + ".F0", eq["F0"]))
        for i, e in enumerate(eq.get("F1", [])):
            out.append((f"{k}.F1[{i}]", e))
    for k, e in M["to_contract"].items():
        out.append(("to." + k, e))
    for k, e in M["from_contract"].items():
        out.append(("from." + k, e))
    return out


# ------------------------------------------------------------------ schema / names
def check_schema():
    errs = []
    for k in ["name", "fields", "aux", "params", "equations", "to_contract", "from_contract"]:
        if k not in M:
            errs.append("missing " + k)
    pat = re.compile(r"^[A-Za-z][A-Za-z0-9_]{0,47}$")
    declared = FIELDS + AUX + list(PARAMS) + [f["name"] for f in FUNCS]
    if len(declared) != len(set(declared)):
        errs.append("duplicate names")
    for n in declared:
        if not pat.match(n):
            errs.append("bad name " + n)
    derived = {f + "_t" for f in FIELDS} | {f"grad_{f}_{c}" for f in FIELDS + AUX for c in "xyz"}
    clash = [n for n in declared if n in derived]
    if clash:
        errs.append(f"clash with derived names {clash}")
    import sympy as _s
    reserved = [n for n in declared if n in dir(_s)]
    for p in M["params"]:
        kinds = [k for k in ("value", "from", "condition", "resolution") if k in p]
        if len(kinds) != 1:
            errs.append(f"param {p['name']} kinds {kinds}")
    if set(M["equations"]) != set(FIELDS):
        errs.append("equations keys != fields")
    if set(M["from_contract"]) != set(FIELDS):
        errs.append("from_contract keys != fields")
    if "pore_mask" not in AUX:
        errs.append("no pore_mask")
    # expression grammar: names declared, functions allowed, bare numbers integers or simple fractions
    bad_num = []
    for where, e in every_expr():
        if not isinstance(e, str):
            continue
        if len(e) > 6000:
            errs.append(f"{where} too long")
        for tok in re.findall(r"[A-Za-z_][A-Za-z0-9_]*", e):
            if tok in ALLOWED_FUNCS or tok == "pi":
                continue
            if tok not in NAMES:
                errs.append(f"{where}: undeclared {tok}")
        stripped = re.sub(r"[A-Za-z_][A-Za-z0-9_]*", "", e)
        for num in re.findall(r"\d+\.\d*(?:[eE][-+]?\d+)?|\d+[eE][-+]?\d+", stripped):
            bad_num.append((where, num))
    # function order: each uses only earlier functions
    seen = set()
    fnames = {f["name"] for f in FUNCS}
    for f in FUNCS:
        used = set(re.findall(r"[A-Za-z_][A-Za-z0-9_]*", f["expr"])) & fnames
        if not used <= seen:
            errs.append(f"function {f['name']} uses later {used - seen}")
        if re.search(r"(_t\b|grad_)", f["expr"]):
            errs.append(f"function {f['name']} uses a derivative")
        seen.add(f["name"])
    print("check_schema: errors", errs, "; non-integer bare numbers", bad_num, "; reserved SymPy names", reserved,
          "; fields", FIELDS, "; params", len(PARAMS), "; functions", len(FUNCS))


# ------------------------------------------------------------------ units
def udim(u):
    return ureg(u).dimensionality if u != "1" else ureg("dimensionless").dimensionality


DL = udim("1")
DIM = {}
for f in M["fields"]:
    d = udim(f["units"])
    DIM[f["name"]] = d
    DIM[f["name"] + "_t"] = d / ureg("s").dimensionality
    for c in "xyz":
        DIM[f"grad_{f['name']}_{c}"] = d / ureg("m").dimensionality
for a in M["aux"]:
    DIM[a["name"]] = udim(a["units"])
    for c in "xyz":
        DIM[f"grad_{a['name']}_{c}"] = udim(a["units"]) / ureg("m").dimensionality
for p in M["params"]:
    DIM[p["name"]] = udim(p["units"])
for c in "xyz":
    DIM[c] = ureg("m").dimensionality
DIM["t"] = ureg("s").dimensionality

ZERO = "zero"


def dims(e, where):
    if e.is_Number or e is sp.pi:
        return ZERO if e == 0 else DL
    if e.is_Symbol:
        return DIM[str(e)]
    if e.is_Add:
        ds = [dims(a, where) for a in e.args]
        ds = [d for d in ds if d is not ZERO]
        nonnum = [d for a, d in zip([a for a in e.args if not (a.is_Number and a == 0)], ds)]
        if any(d != ds[0] for d in ds):
            raise ValueError(f"{where}: Add terms differ {set(map(str, ds))} in {e}")
        return ds[0]
    if e.is_Mul:
        out = DL
        for a in e.args:
            d = dims(a, where)
            if d is ZERO:
                return ZERO
            out = out * d
        return out
    if e.is_Pow:
        b, x = e.args
        db, dx = dims(b, where), dims(x, where)
        if dx not in (DL, ZERO):
            raise ValueError(f"{where}: dimensional exponent in {e}")
        if db in (DL, ZERO):
            return db
        if not x.is_Number:
            raise ValueError(f"{where}: dimensional base with symbolic exponent {e}")
        return db ** float(x)
    if isinstance(e, (sp.Max, sp.Min)):
        ds = [d for d in (dims(a, where) for a in e.args) if d is not ZERO]
        if any(d != ds[0] for d in ds):
            raise ValueError(f"{where}: Max/Min args differ in {e}")
        return ds[0] if ds else ZERO
    if isinstance(e, sp.Abs):
        return dims(e.args[0], where)
    if isinstance(e, (sp.exp, sp.log, sp.sin, sp.cos, sp.tanh, sp.sinh, sp.cosh)):
        d = dims(e.args[0], where)
        if d not in (DL, ZERO):
            raise ValueError(f"{where}: dimensional argument of {e.func} in {e}")
        return DL
    raise ValueError(f"{where}: unhandled {type(e)}")


def check_units():
    rep = []
    for f in FUNCS:
        d = dims(P(f["expr"]), "fn " + f["name"])
        want = udim(f["units"])
        if d is not ZERO and d != want:
            raise ValueError(f"function {f['name']}: {d} != {want}")
        DIM[f["name"]] = want
    for name, eq in M["equations"].items():
        d0 = dims(P(eq["F0"]), name + ".F0")
        line = f"{name}: F0 [{ureg.Quantity(1, ureg.Unit('dimensionless')).units if d0 == DL else d0}]"
        for i, e in enumerate(eq.get("F1", [])):
            d1 = dims(P(e), f"{name}.F1[{i}]")
            div = d1 / ureg("m").dimensionality
            if div != d0:
                raise ValueError(f"{name}: div F1 {div} != F0 {d0}")
        rep.append(line + (" = [div F1]" if eq.get("F1") else ""))
    for p in M["params"]:
        r = p.get("resolution")
        if r:
            for e in r["bounds"] + [r["choice"]]:
                if dims(P(e), p["name"]) != ureg("m").dimensionality:
                    raise ValueError(p["name"] + " bound not a length")
    for f in M["fields"]:
        for e in f["test_range"] + f.get("bounds", []):
            if not isinstance(e, str):
                continue  # a bare number is in the field's units
            d = dims(P(e), f["name"] + " range")
            if d is not ZERO and d != DIM[f["name"]]:
                raise ValueError(f["name"] + " range units")
    # contract maps
    for k, e in M["to_contract"].items():
        dims(P(e), "to." + k)
    CDIM = {"ice_fraction": DL, "gas_fraction": DL, "T": udim("K"), "rho_v": udim("kg/m^3")}
    saved = {k: DIM.get(k) for k in CDIM}
    DIM.update(CDIM)
    for k, e in M["from_contract"].items():
        d = dims(P(e), "from." + k)
        if d is not ZERO and d != DIM[k]:
            raise ValueError("from_contract units " + k)
    DIM.update({k: v for k, v in saved.items() if v is not None})
    # named suspects of S057
    s1 = dims(P("rho_i*beta_sub"), "s") == dims(P("a_k*(rho_i - rho_vs)*W/D_v"), "s")
    s2 = dims(P("Max(r_phi, 0)"), "s")
    s3 = dims(P("eps_grad"), "s")
    s4 = dims(P("sqrt(W/(c_W*kappa_gmax))"), "s")
    print("check_units: every term consistent ;", " ; ".join(rep),
          f"; suspects: rho_i*beta_sub vs a_k(rho_i-rho_vs)W/D_v same units {s1}; Max(r_phi,0) -> {s2}; eps_grad -> {s3}; ell_s bound -> {s4}")


# ------------------------------------------------------------------ numbers
def val(name):
    return PARAMS[name]["value"]


def fit_coeffs():
    Tn = [val(f"T_c{j}") for j in range(1, 5)]
    pn = [val(f"p_c{j}") for j in range(1, 5)]
    A = np.array([[1, 1 / T, math.log(T), T] for T in Tn])
    return np.linalg.solve(A, np.log(pn)), Tn, pn


def eval_function_chain(env):
    out = dict(env)
    for f in FUNCS:
        e = P(f["expr"]).subs({sp.Symbol(k): v for k, v in out.items()})
        try:
            out[f["name"]] = float(e)
        except TypeError:
            pass
    return out


def base_env(temp0=-80.0, alpha=1e-3, theta=math.radians(20)):
    env = {n: p["value"] for n, p in PARAMS.items() if "value" in p}
    env.update(temp0=temp0, alpha_c=alpha, theta=theta)
    Lx, Ly, Nu, Nf = env["L_x"], env["L_y"], env["N_u"], env["N_f"]
    a = Nu / Nf
    h = ((Lx + Ly) + math.sqrt((Lx + Ly) ** 2 + (a - 4) * Lx * Ly)) / (a - 4)
    env["W"] = env["c_W"] * h
    env["xi_g"] = env["c_xi"] * env["W"] / env["c_W"]
    env["ell_s"] = math.sqrt(env["W"] / (env["c_W"] * env["kappa_gmax"]))
    return env


def rho_vs_model(TK, env=None):
    b, _, _ = fit_coeffs()
    return val("m_w") * math.exp(b[0] + b[1] / TK + b[2] * math.log(TK) + b[3] * TK) / (val("k_B") * TK)


def check_murphy_fit():
    b, Tn, pn = fit_coeffs()
    # the model's symbolic chain gives the same b
    env = eval_function_chain({n: p["value"] for n, p in PARAMS.items() if "value" in p})
    chain = [env["b0_fit"], env["b1_fit"], env["b2_fit"], env["b3_fit"]]
    rel_chain = max(abs(c - d) / abs(d) for c, d in zip(chain, b))
    eq7 = [9.550426, -5723.265, 3.53068, -0.00728332]
    pe7 = lambda T: math.exp(eq7[0] + eq7[1] / T + eq7[2] * math.log(T) + eq7[3] * T)
    pf = lambda T: math.exp(b[0] + b[1] / T + b[2] * math.log(T) + b[3] * T)
    dev = max(abs(pf(T) / pe7(T) - 1) for T in np.linspace(193.15, 273.15, 801))
    p150 = pf(150.0) / 6.106e-6 - 1
    # test-range interpolation vs fit
    lin = []
    for T in np.linspace(193.15, 273.15, 401):
        u = 1 / T
        s = math.log(pn[0])
        for a, c in ((0, 1), (1, 2), (2, 3)):
            s += math.log(pn[c] / pn[a]) / (1 / Tn[c] - 1 / Tn[a]) * (min(max(u, 1 / Tn[c]), 1 / Tn[a]) - 1 / Tn[a])
        lin.append(abs(math.exp(s) / pf(T) - 1))
    print(f"check_murphy_fit: b = {b[0]:.6f}, {b[1]:.3f} K, {b[2]:.5f}, {b[3]:.8f} 1/K (Eq.7: 9.550426, -5723.265, 3.53068, -0.00728332); "
          f"function chain vs linear solve rel diff {rel_chain:.1e}; max |p_fit/p_Eq7 - 1| on 193-273 K = {dev:.1e}; "
          f"node residuals {[f'{pf(T)/p-1:.1e}' for T, p in zip(Tn, pn)]}; 150 K (not a node) {p150:.1e}; "
          f"rho_vs(193.15) = {rho_vs_model(193.15):.4e}, rho_vs(273.15) = {rho_vs_model(273.15):.4e} kg/m3; "
          f"test-range interpolation max error {max(lin):.1e}")


def check_dv():
    DF, TF, a = val("D_F"), val("T_F"), val("alpha_D")
    Dm = lambda T: 2.178e-5 * (T / 273.15) ** 1.81
    Dv = lambda T: DF * (T / TF) ** a
    print(f"check_dv: D_v(193.15) = {Dv(193.15):.4e}, D_v(273.15) = {Dv(273.15):.4e} m2/s ; "
          f"D_v/D_Massman - 1 = {Dv(258)/Dm(258)-1:.4f} (constant in T: {Dv(193.15)/Dm(193.15)-1:.4f}, {Dv(273.15)/Dm(273.15)-1:.4f})")


# ------------------------------------------------------------------ equality with S050
def to_functions(expr, fmap):
    sub = {}
    for f, F in fmap.items():
        sub[sp.Symbol(f)] = F
        sub[sp.Symbol(f + "_t")] = sp.Derivative(F, TT)
        for c, v in zip("xyz", (X, Y, Z)):
            sub[sp.Symbol(f"grad_{f}_{c}")] = sp.Derivative(F, v)
    return expr.xreplace(sub)


def expand_functions(e, stop=(), fast=False):
    fs = {f["name"]: P(f["expr"]) for f in FUNCS}
    if fast:  # the saturation law with its fitted coefficients as numbers (checked in check_murphy_fit)
        b, _, _ = fit_coeffs()
        TKs = sp.Symbol("TK")
        fs["p_ice"] = sp.Symbol("p_unit") * sp.exp(float(b[0]) + float(b[1]) / TKs + float(b[2]) * sp.log(TKs) + float(b[3]) * TKs)
    for _ in range(80):
        s = {sp.Symbol(n): fs[n] for n in fs if n not in stop and sp.Symbol(n) in e.free_symbols}
        if not s:
            break
        e = e.xreplace(s)
    return e


def check_s050_equal():
    Ffun = {f: sp.Function(f)(X, Y, Z, TT) for f in FIELDS}
    Ffun["pore_mask"] = sp.Function("pore_mask")(X, Y, Z)
    model_R = {}
    for name in FIELDS:
        eq = M["equations"][name]
        model_R[name] = (to_functions(expand_functions(P(eq["F0"]), fast=True), Ffun)
                         - sum(sp.diff(to_functions(expand_functions(P(e), fast=True), Ffun), v)
                               for e, v in zip(eq.get("F1", []), (X, Y, Z))))
    # S050 result with its functions defined as in S050 (T in kelvin)
    s50 = json.load(open("inputs/S050_answer.json"))["result_expr"]
    psi_s, phi, phi_t, rho_v, T = [sp.Function(n) for n in ("psi_s", "phi", "phi_t", "rho_v", "T")]
    TKf = lambda: Ffun["T"] + sp.Symbol("T_K0")
    sym = {n: sp.Symbol(n) for n in NAMES}
    s_ = sym
    rvs = sp.Lambda(sp.Symbol("u"), expand_functions(P("rho_vs"), (), fast=True).xreplace({s_["T"]: sp.Symbol("u") - s_["T_K0"]}))
    dv = sp.Lambda(sp.Symbol("u"), s_["D_F"] * (sp.Symbol("u") / s_["T_F"]) ** s_["alpha_D"])
    q = sp.Symbol("q")
    m = s_["ell_s"] / s_["xi_g"]
    S_sh = sp.Lambda(q, sp.Rational(1, 2) * (2 * sp.Min(sp.Max(q, 0), sp.Rational(1, 2))) ** m
                     - sp.Rational(1, 2) * (2 - 2 * sp.Max(sp.Min(q, 1), sp.Rational(1, 2))) ** m + sp.Rational(1, 2))
    u, r_, pt = sp.symbols("u r_ pt")
    lam = sp.Lambda(u, sp.sqrt(2) * s_["W"] * s_["k_B"] * s_["rho_i"] * u / (6 * s_["gamma_iv"] * s_["m_w"]))
    tau41 = sp.Lambda(u, s_["W"] ** 2 * s_["k_B"] * s_["rho_i"] * u / (s_["gamma_iv"] * s_["m_w"] * rvs(u))
                      * (s_["W"] * s_["a_k"] * (s_["rho_i"] - rvs(u)) / dv(u)
                         + sp.sqrt(2 * sp.pi) * sp.sqrt(s_["m_w"]) * s_["rho_i"] * sp.sqrt(1 / u) / (s_["alpha_c"] * sp.sqrt(s_["k_B"]))))
    sbar = sp.Lambda((u, r_), sp.Min(sp.Max(lam(u) * (r_ / rvs(u) - 1), -s_["s_cap"]), s_["s_cap"]))
    Qp = lambda s: 1 + 1.9582 * s ** 2 - 7.5986 * s ** 4 + 24.7965 * s ** 6 - 34.8477 * s ** 8
    taup = sp.Lambda((u, r_), tau41(u) / Qp(sbar(u, r_)))
    sig = sp.Lambda((r_, u), sp.Min(1, r_ / (s_["eps_v"] * rvs(u))))
    glim = sp.Lambda((pt, r_, u), sp.Max(0, s_["eps_v"] * rvs(u) / r_ - 1) * sp.Max(pt, 0))
    loc = dict(sym)
    loc.update({"psi_s": psi_s, "phi": phi, "phi_t": phi_t, "rho_v": rho_v, "T": T,
                "pore_mask": sp.Function("pore_mask"), "S_sh": S_sh, "rho_vs": rvs, "D_v": dv, "lam_c": lam,
                "tau_phi": taup, "tau_S041": tau41, "G_lim": glim, "s_bar": sbar,
                "C_g": s_["p_gas"] * s_["M_a"] * s_["c_a"] / (s_["N_A"] * s_["k_B"] * (s_["temp0"] + s_["T_K0"])), "sigma_v": sig, "a_at": sp.sqrt(2) / 2,
                "a_k": s_["a_k"], "cos_theta": sp.cos(s_["theta"]), "T_0": s_["temp0"] + s_["T_K0"],
                "Min": sp.Min, "Max": sp.Max, "Derivative": sp.Derivative, "x": X, "y": Y, "z": Z, "t": TT})
    tup = sp.sympify(s50, locals=loc)
    rep = {T(X, Y, Z, TT): Ffun["T"] + s_["T_K0"], phi_t(X, Y, Z, TT): Ffun["r_phi"]}
    s50R = [e.subs(rep).doit() for e in tup[:5]]
    order = ["psi_s", "r_phi", "phi", "rho_v", "T"]
    rng = random.Random(3)
    env = base_env(temp0=-40.0, alpha=1e-2, theta=math.radians(50))
    env["c_grad"] = 0.0
    env["delta_rho"] = 1e-30
    num = {sp.Symbol(k): sp.Float(v) for k, v in env.items()}
    # placeholders for every derivative and field value, then lambdify
    compiled = []
    for name, s in zip(order, s50R):
        a = model_R[name].xreplace(num)
        s = s.xreplace(num)
        derivs = sorted((a.atoms(sp.Derivative) | s.atoms(sp.Derivative)), key=str)
        dsym = {d: sp.Symbol(f"d{i}") for i, d in enumerate(derivs)}
        fsym = {F: sp.Symbol("v_" + k) for k, F in Ffun.items()}
        a2 = a.xreplace(dsym).xreplace(fsym)
        s2 = s.xreplace(dsym).xreplace(fsym)
        args = list(dsym.values()) + list(fsym.values())
        left = (a2.free_symbols | s2.free_symbols) - set(args)
        odd = {type(q).__name__ for q in (a2.atoms(sp.Function) | s2.atoms(sp.Function) | s2.atoms(sp.Subs))
               if not isinstance(q, (sp.Min, sp.Max, sp.exp, sp.log, sp.cos, sp.Abs, sp.Heaviside))}
        if left or odd:
            print("  s050 debug", name, "left symbols", left, "odd atoms", odd,
                  [str(q)[:120] for q in s2.atoms(sp.Function) if type(q).__name__ in odd][:3])
        compiled.append((derivs, list(Ffun),sp.lambdify(args, a2, "mpmath"), sp.lambdify(args, s2, "mpmath")))
    results = []
    for trial in range(4):
        TC = -40.0 + rng.uniform(-0.3, 0.3)
        rvsv = rho_vs_model(TC + 273.15)
        vals = {"psi_s": rng.choice([rng.uniform(0.05, 0.45), rng.uniform(0.55, 0.95)]),
                "phi": rng.uniform(0.1, 0.9), "r_phi": rng.uniform(-1e-3, 1e-3),
                "rho_v": rvsv * rng.choice([rng.uniform(0.98, 1.02), rng.uniform(1e-5, 9e-4)]),
                "T": TC, "pore_mask": rng.uniform(0, 1)}
        diffs = []
        for derivs, fkeys, fa_, fs_ in compiled:
            dv_ = []
            for d in derivs:
                base = str(d.expr.func)
                nsp = sum(c for v, c in d.variable_count if v != TT)
                tder = any(v == TT for v, _ in d.variable_count)
                scale = {"rho_v": rvsv, "r_phi": 1e-3}.get(base, 1.0)
                dv_.append(rng.uniform(-1, 1) * scale * (1e-3 if tder else (1e5 ** nsp)))
            args = dv_ + [vals[k] for k in fkeys]
            fa, fs = complex(fa_(*args)), complex(fs_(*args))
            diffs.append(abs(fa - fs) / max(abs(fa), abs(fs), 1e-300))
        results.append(diffs)
    worst = [max(r[i] for r in results) for i in range(5)]
    print("check_s050_equal: model F0 - div F1 vs S050 residuals (c_grad = 0, delta_rho -> 0, T_S050 = T + T_K0), "
          "max relative difference over 4 random states:", ", ".join(f"{n} {w:.1e}" for n, w in zip(order, worst)))


# ------------------------------------------------------------------ storage identities
def check_storage():
    ps, ph, rv, T = [sp.Function(n)(TT) for n in ("psi_s", "phi", "rho_v", "T")]
    sub = {sp.Symbol("psi_s"): ps, sp.Symbol("phi"): ph, sp.Symbol("rho_v"): rv, sp.Symbol("T"): T,
           sp.Symbol("psi_s_t"): ps.diff(TT), sp.Symbol("phi_t"): ph.diff(TT), sp.Symbol("rho_v_t"): rv.diff(TT),
           sp.Symbol("T_t"): T.diff(TT)}
    stop = ("C_g",)
    w = expand_functions(P("w")).xreplace(sub)
    psi = expand_functions(P("psi")).xreplace(sub)
    F0m = expand_functions(P(M["equations"]["rho_v"]["F0"]), stop).xreplace(sub)
    F0e = expand_functions(P(M["equations"]["T"]["F0"]), stop).xreplace(sub)
    s = sp.Symbol
    m_store = w * (s("rho_i") * ph + (1 - ph) * rv)
    C = w * ph * s("rho_i") * s("c_i") + w * (1 - ph) * s("C_g") + (1 - w) * s("rho_r") * s("c_r")
    e_store = C * (T - s("temp0")) + s("L_sub") * w * (1 - ph) * rv
    rng = random.Random(5)
    worst_m = worst_e = 0
    for _ in range(5):
        pv = rng.choice([rng.uniform(0.05, 0.45), rng.uniform(0.55, 0.95)])
        num = {ps: pv, ph: rng.uniform(0.1, 0.9), rv: rng.uniform(1e-7, 1e-3), T: -30 + rng.uniform(-1, 1)}
        dnum = {ps.diff(TT): rng.uniform(-1, 1), ph.diff(TT): rng.uniform(-1, 1), rv.diff(TT): rng.uniform(-1e-3, 1e-3),
                T.diff(TT): rng.uniform(-1, 1)}
        env = {s(k): v for k, v in base_env().items()}
        env[s("C_g")] = 1800.0
        a = (F0m + sp.diff(m_store, TT)).doit()
        b = (F0e + sp.diff(e_store, TT)).doit()
        for expr, scale_expr, tag in ((a, sp.diff(m_store, TT), "m"), (b, sp.diff(e_store, TT), "e")):
            v = expr.xreplace(dnum).xreplace(num).xreplace(env)
            sc = scale_expr.doit().xreplace(dnum).xreplace(num).xreplace(env)
            r = abs(complex(sp.N(v))) / max(abs(complex(sp.N(sc))), 1e-300)
            if tag == "m":
                worst_m = max(worst_m, r)
            else:
                worst_e = max(worst_e, r)
    # energy minus L_sub x water: F1 difference is pure conduction
    F1d = [sp.simplify(P(eT) - s("L_sub") * P(eM) + s("k_v") * s(f"grad_T_{c}"))
           for eT, eM, c in zip(M["equations"]["T"]["F1"], M["equations"]["rho_v"]["F1"], "xyz")]
    print(f"check_storage: F0_rho_v + d_t[w(rho_i phi + (1-phi) rho_v)] rel {worst_m:.1e} ; "
          f"F0_T + d_t[C (T - temp0) + L_sub w (1-phi) rho_v] rel {worst_e:.1e} ; F1_T - L_sub F1_rho_v + k grad T = {F1d}")


# ------------------------------------------------------------------ resolution lengths
def check_resolution():
    fails = []
    lines = []
    for TC in (-80.0, -40.0, 0.0):
        for alpha in (1e-4, 1e-3, 1.0):
            for thd in np.linspace(20, 160, 29):
                env = base_env(TC, alpha, math.radians(thd))
                num = {sp.Symbol(k): v for k, v in env.items()}
                for pname in ("W", "xi_g", "ell_s"):
                    r = PARAMS[pname]["resolution"]
                    lo, hi = (float(P(e).xreplace(num)) for e in r["bounds"])
                    ch = float(P(r["choice"]).xreplace(num))
                    if not (lo * (1 - 1e-12) <= ch <= hi * (1 + 1e-12)):
                        fails.append((pname, TC, alpha, thd, lo, ch, hi))
    env = base_env(-80.0, 1e-3, math.radians(20))
    num = {sp.Symbol(k): v for k, v in env.items()}
    for pname in ("W", "xi_g", "ell_s"):
        r = PARAMS[pname]["resolution"]
        lo, hi = (float(P(e).xreplace(num)) for e in r["bounds"])
        ch = float(P(r["choice"]).xreplace(num))
        lines.append(f"{pname}: [{lo:.4e}, {hi:.4e}] choice {ch:.4e} m, h = choice/epl = {ch / r['elements_per_length']:.5e}")
    print("check_resolution: (20 deg, -80 C) " + " ; ".join(lines) + f" ; choice outside bounds over T x alpha_c x theta grid (243 points): {len(fails)} {fails[:3]}")


# ------------------------------------------------------------------ floors
def check_floors():
    cg = val("c_grad")
    cxi = val("c_xi")
    e = cg / math.sqrt(2)
    fL = lambda p: 1 - (p * (1 - p)) / math.sqrt((p * (1 - p)) ** 2 + e ** 2)
    edges = [0.0] + [e * 10 ** k for k in range(0, 12) if e * 10 ** k < 0.5] + [0.5]
    L = 2 * sum(quad(fL, a, b, limit=200, epsabs=1e-16)[0] for a, b in zip(edges[:-1], edges[1:]))
    bound = 2 * math.pi * e
    ep = 2 * cxi * cg
    La = quad(lambda q: 1 + (ep - math.sqrt(q * q + ep * ep)) / q, 0, 1, points=[ep, 10 * ep], limit=400)[0]
    La_est = ep * (math.log(1 / ep) + 1)
    # directly on the profile psi(d) = S_m(psi_s(d)) of width xi_g: integral of (|psi'| - A)/integral |psi'|
    xi = 1.0
    eg = cg / (1.0 / cxi)  # eps_grad = c_grad/W with W = xi/c_xi
    g = lambda d: math.exp(-abs(d) / xi) / (2 * xi)
    Ad = lambda d: math.sqrt(g(d) ** 2 + eg ** 2) - eg
    La2 = quad(lambda d: g(d) - Ad(d), -60, 60, points=[0], limit=400)[0]
    # G_lim finite at rho_v = 0 with the floor
    env = base_env(-80.0, 1e-3, math.radians(20))
    rvs = rho_vs_model(193.15)
    Gl = max(0, env["eps_v"] * rvs / max(0.0, env["delta_rho"] * env["eps_v"] * rvs) - 1) * max(1e-3, 0)
    print(f"check_floors: anti-trapping loss L = {L:.3e} <= 2 pi e = sqrt(2) pi c_grad = {bound:.3e} (asymptote 2e = {2*e:.3e}) ; "
          f"wetting |grad psi| loss: substitution form {La:.3e}, on the profile {La2:.3e}, estimate eps'(ln(1/eps')+1) = {La_est:.3e} ; "
          f"angle error <= loss |cot 20 deg| = {La*1/math.tan(math.radians(20)):.2e} rad ; conditioning max|grad phi|/eps_grad = 1/(2 sqrt2 c_grad) = {1/(2*math.sqrt(2)*cg):.3e} ; "
          f"G_lim at rho_v = 0, r_phi = 1e-3: {Gl:.3e} 1/s (finite)")


# ------------------------------------------------------------------ contract maps
def check_contract():
    env = base_env(-30.0, 1e-2, math.radians(70))
    num = {sp.Symbol(k): v for k, v in env.items()}
    to = {k: P(e) for k, e in M["to_contract"].items()}
    fr = {k: P(e) for k, e in M["from_contract"].items()}
    rng = random.Random(7)
    worst = {k: 0.0 for k in ("psi_s", "phi")}
    for _ in range(200):
        st = {"psi_s": rng.uniform(0, 1), "phi": rng.uniform(0, 1), "rho_v": 1e-4, "T": -30.0, "r_phi": 0.0}
        sym = {sp.Symbol(k): sp.Float(v) for k, v in st.items()}
        c = {k: float(e.xreplace(sym).xreplace(num)) for k, e in to.items()}
        csym = {sp.Symbol(k): sp.Float(v) for k, v in c.items()}
        back = {k: float(e.xreplace(csym).xreplace(num)) for k, e in fr.items()}
        for k in worst:
            worst[k] = max(worst[k], abs(back[k] - st[k]))
        assert 0 <= c["ice_fraction"] <= 1 and 0 <= c["gas_fraction"] <= 1 and c["ice_fraction"] + c["gas_fraction"] <= 1 + 1e-15
    # grain node: pore_mask = 0, ice = gas = 0
    cs = {sp.Symbol("ice_fraction"): sp.Float(0), sp.Symbol("gas_fraction"): sp.Float(0), sp.Symbol("T"): sp.Float(-30), sp.Symbol("rho_v"): sp.Float(0)}
    g = {k: float(e.xreplace(cs).xreplace(num)) for k, e in fr.items()}
    finite = all(math.isfinite(v) for v in g.values())
    # 0/1 tomography node in the pore with ice
    cs2 = {sp.Symbol("ice_fraction"): sp.Float(1), sp.Symbol("gas_fraction"): sp.Float(0), sp.Symbol("T"): sp.Float(-30), sp.Symbol("rho_v"): sp.Float(1e-4)}
    g2 = {k: float(e.xreplace(cs2).xreplace(num)) for k, e in fr.items()}
    print(f"check_contract: round trip fields -> contract -> fields max error psi_s {worst['psi_s']:.1e}, phi {worst['phi']:.1e} ; "
          f"fractions in [0,1] with sum <= 1: True ; grain node (0,0) maps to {g} finite {finite} ; ice node (1,0) -> {g2}")


def check_flat_wall_mass():
    # int (S_m(psi_s(d)) - H(d)) dd on a flat wall: S_m(psi_s) = xi_g profile
    xi = 1.0
    f = lambda d: (0.5 * math.exp(d / xi) if d < 0 else 1 - 0.5 * math.exp(-d / xi))
    I = quad(lambda d: f(d) - (1.0 if d > 0 else 0.0), -50, 50, points=[0])[0]
    env = base_env()
    shift = env["ell_s"] ** 2 * env["kappa_gmax"] / 2
    print(f"check_flat_wall_mass: int (psi - H) dd / xi_g = {I:.1e} ; curved-wall bound ell_s^2 kappa_gmax/2 = {shift:.3e} m "
          f"(= {shift/env['ell_s']:.3f} ell_s; relative to a 5 um ice body: {shift/5e-6:.3f})")


if __name__ == "__main__":
    check_schema()
    check_units()
    check_murphy_fit()
    check_dv()
    check_storage()
    check_resolution()
    check_floors()
    check_contract()
    check_flat_wall_mass()
    check_s050_equal()
