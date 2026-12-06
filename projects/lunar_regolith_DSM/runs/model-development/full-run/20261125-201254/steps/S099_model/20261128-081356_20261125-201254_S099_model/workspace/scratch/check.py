"""Checks of model.json (S099). Run: python scratch/check.py"""
import json, re, math
import numpy as np
import sympy as sp
import pint

M = json.load(open("model.json"))
ureg = pint.UnitRegistry()
FIELDS = [f["name"] for f in M["fields"]]
FU = {f["name"]: f["units"] for f in M["fields"]}
PARAMS = {p["name"]: p for p in M["params"]}
FUNCS = M["functions"]
FUNC_NAMES = [f["name"] for f in FUNCS]
CONTRACT = ["ice_fraction", "gas_fraction", "T", "rho_v"]
FN = {"exp": sp.exp, "log": sp.log, "sqrt": sp.sqrt, "tanh": sp.tanh, "sinh": sp.sinh, "cosh": sp.cosh,
      "sin": sp.sin, "cos": sp.cos, "Abs": sp.Abs, "Max": sp.Max, "Min": sp.Min, "pi": sp.pi}
RESERVED = {"e", "E", "I", "N", "S", "O", "Q", "beta", "gamma", "zeta", "lambda", "pi", "t", "x", "y", "z",
            "y0", "y1", "j0", "j1", "jn", "yn", "exp", "log", "time", "round", "erf"}


def field_names():
    d = {}
    for f in FIELDS:
        d[f] = FU[f]
        d[f + "_t"] = "(%s)/s" % FU[f]
        for c in "xyz":
            d["grad_%s_%s" % (f, c)] = "(%s)/m" % FU[f]
    for a in M["aux"]:
        d[a["name"]] = a["units"]
        for c in "xyz":
            d["grad_%s_%s" % (a["name"], c)] = "(%s)/m" % a["units"]
    return d


def parse(s, names):
    loc = dict(FN)
    for n in names:
        loc[n] = sp.Symbol(n)
    return sp.sympify(s, locals=loc)


ALLN = list(field_names()) + list(PARAMS) + FUNC_NAMES + ["x", "y", "z", "t"]


# ------------------------------------------------------------- units walker
class UErr(Exception):
    pass


def uof(e, U):
    """units (pint Unit quantity of magnitude 1) of sympy expression e; U: name -> pint quantity"""
    if e.is_Number or e in (sp.pi,):
        return ureg.Quantity(1, "")
    if e.is_Symbol:
        return U[str(e)]
    if isinstance(e, sp.Add):
        us = [uof(a, U) for a in e.args]
        for u in us[1:]:
            if u.dimensionality != us[0].dimensionality:
                raise UErr("Add mismatch %s vs %s in %s" % (us[0].units, u.units, e))
        return us[0]
    if isinstance(e, sp.Mul):
        r = ureg.Quantity(1, "")
        for a in e.args:
            r = r * uof(a, U)
        return r
    if isinstance(e, sp.Pow):
        b = uof(e.base, U)
        if e.exp.is_Number:
            return b ** float(e.exp)
        ex = uof(e.exp, U)
        if not (b.dimensionless and ex.dimensionless):
            raise UErr("symbolic power of dimensional base %s" % e)
        return ureg.Quantity(1, "")
    if isinstance(e, (sp.Max, sp.Min)):
        us = [(a, uof(a, U)) for a in e.args]
        nz = [u for a, u in us if not (a.is_Number and a == 0)]
        for u in nz[1:]:
            if u.dimensionality != nz[0].dimensionality:
                raise UErr("Max/Min mismatch in %s" % e)
        return nz[0] if nz else ureg.Quantity(1, "")
    if isinstance(e, sp.Abs):
        return uof(e.args[0], U)
    if isinstance(e, (sp.exp, sp.log, sp.sin, sp.cos, sp.tanh, sp.sinh, sp.cosh)):
        a = uof(e.args[0], U)
        if not a.dimensionless:
            raise UErr("non-dimensionless argument in %s" % e)
        return ureg.Quantity(1, "")
    raise UErr("unknown node %s" % type(e))


def unit_table():
    U = {}
    for n, u in field_names().items():
        U[n] = ureg.Quantity(1, u)
    for n, p in PARAMS.items():
        U[n] = ureg.Quantity(1, p["units"])
    U["x"] = U["y"] = U["z"] = ureg.Quantity(1, "m")
    U["t"] = ureg.Quantity(1, "s")
    return U


def check_units():
    U = unit_table()
    bad = []
    for f in FUNCS:
        e = parse(f["expr"], ALLN)
        u = uof(e, U)
        decl = ureg.Quantity(1, f["units"])
        if u.dimensionality != decl.dimensionality:
            bad.append((f["name"], str(u.units), f["units"]))
        U[f["name"]] = decl
    eq_units = {}
    for fname, eq in M["equations"].items():
        u0 = uof(parse(eq["F0"], ALLN), U)
        terms0 = sp.Add.make_args(sp.expand(parse(eq["F0"], ALLN)))
        u1s = [uof(parse(c, ALLN), U) for c in eq["F1"]]
        ok = all((u1 / ureg.Quantity(1, "m")).dimensionality == u0.dimensionality for u1 in u1s)
        eq_units[fname] = (str(u0.to_base_units().units), ok)
        if not ok:
            bad.append(("eq " + fname, str(u0.units), [str(u.units) for u in u1s]))
    # contract
    for k, s in M["to_contract"].items():
        u = uof(parse(s, ALLN), U)
        want = {"ice_fraction": "", "gas_fraction": "", "T": "K", "rho_v": "kg/m^3"}[k]
        if u.dimensionality != ureg.Quantity(1, want).dimensionality:
            bad.append(("to " + k, str(u.units)))
    Uc = dict(U)
    Uc.update({"ice_fraction": ureg.Quantity(1, ""), "gas_fraction": ureg.Quantity(1, ""),
               "T": ureg.Quantity(1, "K"), "rho_v": ureg.Quantity(1, "kg/m^3")})
    for k, s in M["from_contract"].items():
        u = uof(parse(s, ALLN + CONTRACT), Uc)
        if u.dimensionality != ureg.Quantity(1, FU[k]).dimensionality:
            bad.append(("from " + k, str(u.units)))
    for p in M["params"]:
        if "resolution" in p:
            r = p["resolution"]
            for s in r["bounds"] + [r["choice"]]:
                u = uof(parse(s, ALLN), U)
                if u.dimensionality != ureg.Quantity(1, "m").dimensionality:
                    bad.append(("res " + p["name"], s, str(u.units)))
    for f in M["fields"]:
        for s in f["test_range"] + f.get("bounds", []):
            if isinstance(s, str):
                u = uof(parse(s, ALLN), U)
                if u.dimensionality != ureg.Quantity(1, f["units"]).dimensionality:
                    bad.append(("range " + f["name"], s, str(u.units)))
    print("UNITS: functions", len(FUNCS), "; equations F0 units, F1/m == F0:", eq_units, "; mismatches:", bad)


# ------------------------------------------------------------- names / format
def check_names():
    try:
        import jsonschema
        jsonschema.validate(M, json.load(open("inputs/model_format.schema.json")))
        sch = "schema valid"
    except ImportError:
        S = json.load(open("inputs/model_format.schema.json"))
        errs = []
        top = S["properties"]
        errs += [k for k in M if k not in top] + [k for k in S["required"] if k not in M]
        fprops = top["fields"]["items"]["properties"]
        for f in M["fields"]:
            errs += [(f["name"], k) for k in f if k not in fprops]
            errs += [(f["name"], k) for k in ("name", "units", "test_range") if k not in f]
        pprops = top["params"]["items"]["properties"]
        for p in M["params"]:
            errs += [(p["name"], k) for k in p if k not in pprops]
            if sum(k in p for k in ("value", "from", "condition", "resolution")) != 1:
                errs.append((p["name"], "oneOf"))
            if "resolution" in p:
                r = p["resolution"]
                errs += [(p["name"], k) for k in ("bounds", "choice", "elements_per_length", "derived_in") if k not in r]
                errs += [(p["name"], k) for k in r if k not in ("bounds", "choice", "elements_per_length", "derived_in")]
        for f in M["functions"]:
            errs += [(f["name"], k) for k in f if k not in ("name", "units", "description", "expr")]
        for k, eq in M["equations"].items():
            errs += [(k, kk) for kk in eq if kk not in ("F0", "F1", "F1x", "F1y", "F1z", "description")]
        errs += [k for k in M["equations"] if k not in FIELDS] + [k for k in FIELDS if k not in M["equations"]]
        errs += [k for k in FIELDS if k not in M["from_contract"]]
        errs += [k for k in ("ice_fraction", "gas_fraction", "T", "rho_v") if k not in M["to_contract"]]
        pat = re.compile(r"^[A-Za-z][A-Za-z0-9_]{0,47}$")
        errs += [n for n in list(PARAMS) + FUNC_NAMES + FIELDS if not pat.match(n)]
        errs += [] if re.match(r"^[A-Za-z][A-Za-z0-9_]{0,31}$", M["name"]) else ["model name"]
        errs += [s for s in [f["expr"] for f in FUNCS] if len(s) > 6000]
        sch = "jsonschema not installed; manual structural check errors: %s" % errs
    exprs = []
    for f in FUNCS:
        exprs.append(("fn " + f["name"], f["expr"], ALLN))
    for k, eq in M["equations"].items():
        exprs.append(("F0 " + k, eq["F0"], ALLN))
        for c in eq["F1"]:
            exprs.append(("F1 " + k, c, ALLN))
    for k, s in M["to_contract"].items():
        exprs.append(("to " + k, s, ALLN))
    for k, s in M["from_contract"].items():
        exprs.append(("from " + k, s, ALLN + CONTRACT))
    for p in M["params"]:
        if "resolution" in p:
            for s in p["resolution"]["bounds"] + [p["resolution"]["choice"]]:
                exprs.append(("res " + p["name"], s, ALLN))
    for f in M["fields"]:
        for s in f["test_range"] + f.get("bounds", []) + [f.get("grain_value", 0)]:
            if isinstance(s, str):
                exprs.append(("range " + f["name"], s, ALLN))
    undeclared, badnum, order = set(), [], []
    seen = set(field_names()) | set(PARAMS) | {"x", "y", "z", "t"}
    fnset = set(FN)
    for f in FUNCS:  # order: each function uses only earlier ones
        toks = set(re.findall(r"[A-Za-z][A-Za-z0-9_]*", f["expr"])) - fnset
        miss = toks - seen
        if miss:
            order.append((f["name"], miss))
        seen.add(f["name"])
    for lab, s, names in exprs:
        toks = set(re.findall(r"(?<![0-9.])[A-Za-z][A-Za-z0-9_]*", s)) - fnset
        und = toks - set(names)
        if und:
            undeclared |= {(lab, u) for u in und}
        for num in re.findall(r"(?<![A-Za-z_0-9])[0-9]*\.?[0-9]+(?:[eE][-+]?[0-9]+)?", s):
            if not re.fullmatch(r"[0-9]+", num):
                badnum.append((lab, num))
    allnames = list(PARAMS) + FUNC_NAMES + FIELDS
    reserved = [n for n in allnames if n in RESERVED or n.startswith("_")]
    dup = [n for n in set(allnames) if allnames.count(n) > 1]
    bare_e = [lab for lab, s, _ in exprs if re.search(r"(?<![A-Za-z0-9_])e(?![A-Za-z0-9_])", s)]
    print("NAMES:", sch, "; expressions", len(exprs), "; undeclared", sorted(undeclared), "; function order violations", order,
          "; non-integer bare numbers", badnum, "; reserved", reserved, "; duplicates", dup, "; bare e", bare_e)


# ------------------------------------------------------------- numeric evaluation
def pvals(over=None):
    v = {}
    for n, p in PARAMS.items():
        if "value" in p:
            v[n] = p["value"]
    v.update({"temp0": -40.0, "alpha_c": 1e-3, "theta": math.pi / 2})
    v.update({"W": 1.5e-7, "xi_g": 1.5e-7})
    v["ell_s"] = math.sqrt(1.5e-7 * 2.5e-6)
    if over:
        v.update(over)
    return v


NPF = {"Max": lambda *a: np.maximum.reduce(np.broadcast_arrays(*a)), "Min": lambda *a: np.minimum.reduce(np.broadcast_arrays(*a)),
       "Abs": np.abs, "exp": np.exp, "log": np.log, "sqrt": np.sqrt, "cos": np.cos, "sin": np.sin, "tanh": np.tanh,
       "sinh": np.sinh, "cosh": np.cosh, "pi": np.pi}


def ev(s, vals, extra_names=()):
    e = parse(s, ALLN + list(extra_names))
    syms = sorted(e.free_symbols, key=str)
    f = sp.lambdify(syms, e, modules=[{"Max": NPF["Max"], "Min": NPF["Min"], "Abs": np.abs}, "numpy"])
    with np.errstate(all="ignore"):
        return f(*[vals[str(s_)] for s_ in syms])


def with_funcs(vals):
    v = dict(vals)
    for f in FUNCS:
        e = parse(f["expr"], ALLN)
        if all(str(s) in v for s in e.free_symbols):
            v[f["name"]] = ev(f["expr"], v)
    return v


def check_contract():
    v = with_funcs(pvals())
    # finiteness of the back maps at small pore fractions
    rows, nonfinite = [], []
    for pm in [0.0, 1e-12, 1e-6, 1e-3]:
        for sh in [0.0, 0.5, 1.0]:
            for kind in ["pm", "w"]:
                tot = pm if kind == "pm" else v["delta_w"] + (1 - v["delta_w"]) * pm
                c = dict(v)
                c.update({"ice_fraction": sh * tot, "gas_fraction": (1 - sh) * tot, "T": -40.0, "rho_v": 1e-5, "pore_mask": pm})
                out = {k: float(ev(s, c, CONTRACT)) for k, s in M["from_contract"].items()}
                if not all(np.isfinite(list(out.values()))):
                    nonfinite.append((pm, sh, kind, out))
                if kind == "pm":
                    rows.append("pm=%g sh=%g: psi_s=%.3g phi=%.3g" % (pm, sh, out["psi_s"], out["phi"]))
    print("CONTRACT finiteness:", "; ".join(rows), "; non-finite:", nonfinite)
    # 20-state round trip from the test ranges
    rng = np.random.default_rng(99)
    vv = dict(v)
    lo_hi = {}
    for f in M["fields"]:
        lo_hi[f["name"]] = [float(ev(s, vv)) if isinstance(s, str) else float(s) for s in f["test_range"]]
    errs = {k: 0.0 for k in FIELDS}
    guards = []
    for i in range(20):
        st = {k: rng.uniform(*lo_hi[k]) for k in FIELDS}
        st["pore_mask"] = rng.uniform(0, 1)
        c = dict(v)
        c.update(st)
        con = {k: float(ev(s, c)) for k, s in M["to_contract"].items()}
        c2 = dict(v)
        c2.update(con)
        c2["pore_mask"] = st["pore_mask"]
        back = {k: float(ev(s, c2, CONTRACT)) for k, s in M["from_contract"].items()}
        for k in FIELDS:
            errs[k] = max(errs[k], abs(back[k] - st[k]) / max(abs(st[k]), 1e-30))
        p_raw = (con["ice_fraction"] + con["gas_fraction"] - v["delta_w"]) / (1 - v["delta_w"])
        guards.append((p_raw > 0 and p_raw < 1, con["ice_fraction"] + con["gas_fraction"] > v["delta_w"]))
    print("CONTRACT round trip (20 states, relative max error):", {k: "%.1e" % e for k, e in errs.items()},
          "; guards inactive in all states:", all(a and b for a, b in guards), "; test ranges:",
          {k: ["%.6g" % x for x in r] for k, r in lo_hi.items()})
    # grain values equal the back map at ice = gas = 0
    c = dict(v)
    c.update({"ice_fraction": 0.0, "gas_fraction": 0.0, "T": -40.0, "rho_v": 1e-5})
    gv = {f["name"]: (f.get("grain_value"), float(ev(M["from_contract"][f["name"]], c, CONTRACT))) for f in M["fields"] if "grain_value" in f}
    print("CONTRACT grain_value vs map at ice=gas=0:", gv)
    # admissible states: psi_s, phi on the whole [0,1] -> to_contract -> clamps inactive
    worst = 0
    for ps in np.linspace(0, 1, 201):
        c = dict(v); c.update({"psi_s": ps, "phi": 0.3, "T": 233.15, "rho_v": 1e-5})
        tot = float(ev(M["to_contract"]["ice_fraction"], c)) + float(ev(M["to_contract"]["gas_fraction"], c))
        p_raw = (tot - v["delta_w"]) / (1 - v["delta_w"])
        worst = min(worst, p_raw, 1 - p_raw, tot - v["delta_w"])
    print("CONTRACT on psi_s in [0,1]: min of (p_w, 1 - p_w, w - delta_w) =", "%.2e" % worst, "(>= 0 means the clamps never cut)")


# ------------------------------------------------------------- storage identities (S091)
def check_storage():
    t = sp.Symbol("t")
    ps, ph, rv, T = [sp.Function(n)(t) for n in ("psi_s", "phi", "rho_v", "T")]
    sym = {n: sp.Symbol(n) for n in ALLN}
    m = sp.Symbol("m_sh", positive=True)
    dw, da = sp.Symbol("delta_w"), sp.Symbol("delta_a")
    # lower branch of S_sh (psi_s < 1/2) and interior a_g (0 < phi < 1): the admissible smooth branches
    for branch, S in [("psi<1/2", (2 * ps) ** m / 2), ("psi>1/2", 1 - (2 - 2 * ps) ** m / 2)]:
        dS = sp.diff(S, t) / sp.diff(ps, t)
        w = dw + (1 - dw) * S
        ag = da + (1 - da) * (1 - ph)
        ri, ci, Cg, cr, rr, L, T0 = [sp.Symbol(n) for n in ("rho_i", "c_i", "C_g", "c_r", "rho_r", "L_sub", "T_0")]
        C = ci * ri * w * ph + Cg * w * (1 - ph) + cr * rr * (1 - w)
        m_t = w * (ri * ph + ag * rv)
        e_t = C * (T - T0) + L * w * ag * rv
        sub = {"w_dt": (1 - dw) * dS * sp.diff(ps, t), "w_wt": w, "a_g": ag, "H_g": 1, "C_v": C,
               "phi": ph, "rho_v": rv, "T": T, "phi_t": sp.diff(ph, t), "rho_v_t": sp.diff(rv, t), "T_t": sp.diff(T, t)}
        fx = {f["name"]: f["expr"] for f in FUNCS}

        def P(s):
            e = parse(s, ALLN)
            return e.subs({sym[k]: v for k, v in sub.items() if k in sym}).subs({sym["dC_dt"]: dC}) if False else e.subs({sym[k]: v for k, v in sub.items() if k in sym})
        dm = P(fx["dm_dt"])
        dC = P(fx["dC_dt"])
        de = parse(fx["de_dt"], ALLN).subs(sym["dC_dt"], dC).subs({sym[k]: v for k, v in sub.items() if k in sym})
        r1 = sp.simplify(dm - sp.diff(m_t, t))
        r2 = sp.simplify(dC - sp.diff(C * (T - T0), t))
        r3 = sp.simplify(de - sp.diff(e_t, t))
        r4 = sp.simplify((de - L * dm) - (dC - L * ri * sp.diff(w * ph, t)))
        print("STORAGE %s: dm_dt - d_t m_t = %s ; dC_dt - d_t C_t = %s ; de_dt - d_t e_t = %s ; (de - L dm) - (dC - L rho_i d_t(w phi)) = %s"
              % (branch, r1, r2, r3, r4))
    # dS_sh is the derivative of S_sh (numerical, both branches)
    v = pvals()
    v = with_funcs(v)
    fx = {f["name"]: f["expr"] for f in FUNCS}
    err = 0
    for p_ in np.linspace(0.02, 0.98, 49):
        h = 1e-6
        c = dict(v)
        def S(q):
            c["psi_s"] = q
            return float(ev(fx["S_sh"], c))
        fd = (S(p_ + h) - S(p_ - h)) / (2 * h)
        c["psi_s"] = p_
        err = max(err, abs(fd - float(ev(fx["dS_sh"], c))))
    print("STORAGE dS_sh vs FD of S_sh: max error %.1e (m_sh = %.4f)" % (err, v["m_sh"]))


# ------------------------------------------------------------- equations vs derivation (S078/S087)
def check_equations():
    """Strong form F0 - div F1 in 1D against S078/S087 R_phi, R_m, R_e, R_psi_s transcribed independently."""
    x, t = sp.symbols("x t")
    fs = {n: sp.Function(n)(x, t) for n in FIELDS}
    pm = sp.Function("pore_mask")(x)
    # generic smooth stand-ins for the functions that are not re-derived here
    G = {n: sp.Function(n)(x, t) for n in ["w_wt", "tau_phi", "G_lim", "S_sh", "lam_c", "U_s", "F_wet", "dm_dt", "de_dt", "D_v", "a_g", "k_v"]}
    loc = {}
    for f in FIELDS:
        loc[f] = fs[f]
        loc[f + "_t"] = sp.diff(fs[f], t)
        loc["grad_%s_x" % f] = sp.diff(fs[f], x)
        loc["grad_%s_y" % f] = 0
        loc["grad_%s_z" % f] = 0
    loc["pore_mask"] = pm
    loc.update(G)
    fx = {f["name"]: f["expr"] for f in FUNCS}
    # expand the flux chain gq -> N_pr -> G_n -> J -> qm with real definitions
    def P(s):
        return parse(s, ALLN).subs({sp.Symbol(k): v for k, v in loc.items()}, simultaneous=True)
    for n in ["gq_x", "N_pr", "G_n", "J_x", "qm_x", "f_dw", "g_tl"]:
        loc[n] = P(fx[n]).subs({sp.Symbol(k): v for k, v in loc.items()})
    loc["gq_y"] = loc["gq_z"] = 0
    W, ell, da, L, ri, cg = [sp.Symbol(n) for n in ("W", "ell_s", "delta_a", "L_sub", "rho_i", "c_g")]
    for k in list(loc):
        pass
    res = {}
    for fname, eq in M["equations"].items():
        R = P(eq["F0"]) - sp.diff(P(eq["F1"][0]), x)
        res[fname] = R
    ph, rv, T, ps = fs["phi"], fs["rho_v"], fs["T"], fs["psi_s"]
    S, w = G["S_sh"], G["w_wt"]
    N = sp.diff(ph, x) ** 2 + da ** 2 / W ** 2
    Gn = sp.diff(ph, x) * sp.diff(rv * T, x) / N
    J = -G["D_v"] / T * (G["a_g"] * sp.diff(rv * T, x) + (1 - G["a_g"]) * sp.diff(ph, x) * Gn)
    ref = {
        "psi_s": ps - pm - sp.diff(ell ** 2 * sp.diff(ps, x), x),
        "phi": w * G["tau_phi"] * (sp.diff(ph, t) + G["G_lim"]) - sp.diff(W ** 2 * S * sp.diff(ph, x), x)
               + 2 * S * ph * (1 - ph) * (1 - 2 * ph) - 30 * S * G["lam_c"] * ph ** 2 * (1 - ph) ** 2 * G["U_s"] - G["F_wet"],
        "rho_v": -G["dm_dt"] - sp.diff(S * J, x),
        "T": -G["de_dt"] - sp.diff(-G["k_v"] * sp.diff(T, x) + L * S * J, x),
    }
    out = {k: sp.simplify((res[k] - ref[k]).subs(cg, 30)) for k in ref}
    print("EQUATIONS: (F0 - d_x F1) - S078 residual, 1D:", out)


# ------------------------------------------------------------- resolution lengths
def check_resolution():
    fx = {f["name"]: f["expr"] for f in FUNCS}
    rows = []
    worst = {}
    for T in [-80.0, -40.0, 0.0]:
        for th in [20, 90, 160]:
            for al in [1e-4, 1e-3, 1.0]:
                v = pvals({"temp0": T, "theta": th * math.pi / 180, "alpha_c": al})
                # choices first (W, xi_g need h_m; ell_s needs delta_g, kappa_gmax)
                v = with_funcs(v)
                for p in M["params"]:
                    if "resolution" in p:
                        v[p["name"]] = float(ev(p["resolution"]["choice"], v))
                v = with_funcs(v)
                for p in M["params"]:
                    if "resolution" in p:
                        lo, hi = [float(ev(s, v)) for s in p["resolution"]["bounds"]]
                        c = v[p["name"]]
                        ok = lo * (1 - 1e-12) <= c <= hi * (1 + 1e-12)
                        k = p["name"]
                        worst.setdefault(k, (lo, c, hi, ok))
                        if not ok:
                            rows.append((k, T, th, al, lo, c, hi))
    print("RESOLUTION: [lo, choice, hi] in um:", {k: ["%.4f" % (x * 1e6) for x in w[:3]] for k, w in worst.items()},
          "; m_sh = %.4f" % (worst["ell_s"][1] / worst["xi_g"][1]), "; violations over T, theta, alpha_c:", rows)
    v = with_funcs(pvals())
    print("RESOLUTION derived: G_g = %.6f, m_ra = %.6f, C_g(-40 C) = %.1f, eps_rho(-40 C) = %.3e, kappa_gmax = %.3e, a_e = %.7f, ell_st = %.4e, ell_sl = %.4e"
          % (v["G_g"], v["m_ra"], v["C_g"], v["eps_rho"], v["kappa_gmax"], v["a_e"], v["ell_st"], v["ell_sl"]))


def check_values():
    """typical values of the laws at -80, -40, 0 C, and the s_bar clip inactive in the test ranges"""
    for T0 in [-80.0, -40.0, 0.0]:
        v = pvals({"temp0": T0})
        v = with_funcs(v)
        lo_hi = {}
        for f in M["fields"]:
            lo_hi[f["name"]] = [float(ev(s, v)) if isinstance(s, str) else float(s) for s in f["test_range"]]
        smax = 0
        for Tk in lo_hi["T"]:
            for rv in lo_hi["rho_v"]:
                c = dict(v); c.update({"T": Tk, "rho_v": rv, "phi": 0.5, "psi_s": 0.9})
                c = with_funcs(c)
                smax = max(smax, abs(c["lam_c"] * c["U_s"]))
                lim = float(c["eps_v"] * c["rho_vs"] / max(rv, c["rho_fl"]) - 1)
        c = dict(v); c.update({"T": T0 + 273.15, "rho_v": 1.0, "phi": 0.5, "psi_s": 0.9}); c = with_funcs(c)
        print("VALUES T0=%g C: P_vs=%.4e Pa rho_vs=%.4e D_v=%.4e d_0=%.4e beta_sub(a=1e-3)=%.3f lam_c=%.2f tau_S041=%.3e ; max |lam_c U| in test ranges = %.3f (< s_cap 0.5) ; limiter arg at test lo = %.3f (< 0: inactive)"
              % (T0, c["P_vs"], c["rho_vs"], c["D_v"], c["d_0"], c["beta_sub"], c["lam_c"], c["tau_S041"], smax, lim))


if __name__ == "__main__":
    check_names()
    check_units()
    check_storage()
    check_equations()
    check_contract()
    check_resolution()
    check_values()
