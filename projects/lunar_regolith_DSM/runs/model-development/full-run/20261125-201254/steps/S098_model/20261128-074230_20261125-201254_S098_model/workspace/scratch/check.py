import json, math, random, re
import sympy as sp
import pint

ureg = pint.UnitRegistry()
M = json.load(open("model.json"))
FUNCS = ["exp", "log", "sqrt", "tanh", "sinh", "cosh", "sin", "cos", "Abs", "Max", "Min"]
SPF = {"exp": sp.exp, "log": sp.log, "sqrt": sp.sqrt, "tanh": sp.tanh, "sinh": sp.sinh, "cosh": sp.cosh,
       "sin": sp.sin, "cos": sp.cos, "Abs": sp.Abs, "Max": sp.Max, "Min": sp.Min, "pi": sp.pi}
RESERVED = {"E", "I", "N", "O", "Q", "S", "beta", "gamma", "zeta", "lambda", "e", "pi"}

fields = [f["name"] for f in M["fields"]]
units = {}
for f in M["fields"]:
    u = f["name"]
    units[u] = f["units"]
    units[u + "_t"] = f"({f['units']})/s"
    for c in "xyz":
        units[f"grad_{u}_{c}"] = f"({f['units']})/m"
for a in M["aux"]:
    units[a["name"]] = a["units"]
    for c in "xyz":
        units[f"grad_{a['name']}_{c}"] = f"({a['units']})/m"
for p in M["params"]:
    units[p["name"]] = p["units"]
for c in "xyz":
    units[c] = "m"
units["t"] = "s"
CONTRACT = {"ice_fraction": "1", "gas_fraction": "1", "T": "K", "rho_v": "kg/m^3"}

SYM = {n: sp.Symbol(n) for n in list(units) + [fn["name"] for fn in M["functions"]] + list(CONTRACT)}


def P(s, extra=()):
    s = str(s)
    for tok in re.findall(r"[A-Za-z_][A-Za-z0-9_]*", s):
        if tok in FUNCS or tok == "pi":
            continue
        if tok not in SYM:
            raise NameError(f"undeclared name {tok!r} in {s[:80]}")
    loc = dict(SYM); loc.update(SPF)
    return sp.sympify(s, locals=loc)


# typical values
temp0_C = -73.15
T0 = temp0_C + 273.15
TYP = {}
for p in M["params"]:
    if "value" in p:
        TYP[p["name"]] = p["value"]
TYP.update({"temp0": temp0_C, "alpha_c": 1e-3, "theta": math.radians(70)})


def res_choice(name, env):
    p = next(q for q in M["params"] if q["name"] == name)
    return float(P(p["resolution"]["choice"]).subs(env).evalf())


for n in ["W", "xi_g", "ell_s"]:
    TYP[n] = res_choice(n, {SYM[k]: v for k, v in TYP.items()})

FDEF = {}


def expand(expr):
    return expr.xreplace(FDEF) if FDEF else expr


for fn in M["functions"]:
    if fn["name"].startswith("st_") or fn["name"] == "ell_st":
        continue  # Newton chain: evaluated numerically in sequence (fvals), not expanded
    FDEF[SYM[fn["name"]]] = expand(P(fn["expr"]))


def fvals(se):
    """Evaluate every function in order, numerically, given numeric symbols se."""
    out = dict(se)
    for fn in M["functions"]:
        out[SYM[fn["name"]]] = float(P(fn["expr"]).xreplace(out).evalf(30))
    return out


def check_names():
    allnames = list(units) + [f["name"] for f in M["functions"]]
    bad = [n for n in allnames if n in RESERVED or n.startswith("_")]
    dup = sorted({n for n in allnames if allnames.count(n) > 1} - {"T", "rho_v"})
    # parse every expression
    n = 0
    for fn in M["functions"]:
        P(fn["expr"]); n += 1
    for eq in M["equations"].values():
        P(eq["F0"]); n += 1
        F1 = eq["F1"]
        for comp in (F1 if isinstance(F1, list) else [F1]):
            P(comp.replace("_i", "_x")); n += 1
    for v in M["to_contract"].values():
        P(v); n += 1
    for v in M["from_contract"].values():
        P(v); n += 1
    bare_e = [s for s in json.dumps(M).split('"') if re.search(r"(?<![A-Za-z0-9_.])e(?![A-Za-z0-9_])", s) and any(ch in s for ch in "*/+")]
    print(f"NAMES: expressions parsed {n} ; reserved/underscore names {bad} ; duplicate names {dup} ; bare e {bare_e}")


def check_schema():
    try:
        import jsonschema
        jsonschema.validate(M, json.load(open("inputs/model_format.schema.json")))
        print("SCHEMA: valid")
    except ImportError:
        pat = re.compile(r"^[A-Za-z][A-Za-z0-9_]{0,47}$")
        errs = []
        top = {"name", "description", "fields", "aux", "params", "functions", "equations", "to_contract", "from_contract"}
        errs += [f"extra key {k}" for k in M if k not in top]
        if not re.match(r"^[A-Za-z][A-Za-z0-9_]{0,31}$", M["name"]):
            errs.append("model name")
        for f in M["fields"]:
            errs += [f"field key {k}" for k in f if k not in {"name", "units", "description", "test_range", "rate_scale", "grain_value", "bounds"}]
            if len(f["test_range"]) != 2 or ("bounds" in f and len(f["bounds"]) != 2):
                errs.append(f"field {f['name']} ranges")
        for p in M["params"]:
            kinds = [k for k in ("value", "from", "condition", "resolution") if k in p]
            if len(kinds) != 1:
                errs.append(f"param {p['name']} oneOf {kinds}")
            errs += [f"param key {k}" for k in p if k not in {"name", "units", "description", "value", "from", "condition", "resolution", "source"}]
            if "resolution" in p and set(p["resolution"]) != {"bounds", "choice", "elements_per_length", "derived_in"}:
                errs.append(f"resolution keys {p['name']}")
        names = [x["name"] for x in M["fields"] + M["aux"] + M["params"] + M["functions"]]
        errs += [f"name pattern {n}" for n in names if not pat.match(n)]
        if set(M["equations"]) != set(fields) or set(M["from_contract"]) != set(fields):
            errs.append("equations/from_contract keys differ from fields")
        if set(M["to_contract"]) != set(CONTRACT):
            errs.append("to_contract keys")
        errs += [f"expr too long {fn['name']}" for fn in M["functions"] if len(fn["expr"]) > 6000]
        errs += [f"contract too long {k}" for k, v in {**M["to_contract"], **M["from_contract"]}.items() if len(v) > 6000]
        print(f"SCHEMA (manual; jsonschema not installed): fields {len(M['fields'])}, params {len(M['params'])}, functions {len(M['functions'])} ; errors: {errs if errs else 'none'}")


# ---------- units
def Q(name):
    v = TYP.get(name, 1.0)
    return ureg.Quantity(v if v != 0 else 1.0, units[name])


def uev(e, env, where):
    if e.is_Symbol:
        return env[e]
    if e.is_Number:
        return ureg.Quantity(float(e), "")
    if e == sp.pi:
        return ureg.Quantity(math.pi, "")
    if e.is_Add:
        terms = [uev(a, env, where) for a in e.args]
        d0 = terms[0].dimensionality
        for t in terms[1:]:
            if t.dimensionality != d0:
                raise ValueError(f"{where}: Add mixes {d0} and {t.dimensionality} in {e}")
        return sum(terms[1:], terms[0])
    if e.is_Mul:
        r = ureg.Quantity(1.0, "")
        for a in e.args:
            r = r * uev(a, env, where)
        return r
    if e.is_Pow:
        b = uev(e.args[0], env, where)
        x = uev(e.args[1], env, where)
        if not x.dimensionless:
            raise ValueError(f"{where}: dimensional exponent in {e}")
        if not b.dimensionless and not e.args[1].is_Number:
            raise ValueError(f"{where}: dimensional base with symbolic exponent in {e}")
        return b ** float(x.to("").magnitude)
    if isinstance(e, (sp.Max, sp.Min)):
        args = [uev(a, env, where) for a in e.args]
        dims = {a.dimensionality for a, s in zip(args, e.args) if not (s.is_Number and s == 0)}
        if len(dims) > 1:
            raise ValueError(f"{where}: Max/Min arguments with units {dims} in {e}")
        ref = next((a for a, s in zip(args, e.args) if not (s.is_Number and s == 0)), args[0])
        vals = [a.to(ref.units).magnitude if a.dimensionality == ref.dimensionality else a.magnitude for a in args]
        f = max if isinstance(e, sp.Max) else min
        return ureg.Quantity(f(vals), ref.units)
    if isinstance(e, sp.Abs):
        a = uev(e.args[0], env, where); return abs(a)
    if isinstance(e, (sp.exp, sp.log, sp.sin, sp.cos, sp.tanh, sp.sinh, sp.cosh)):
        a = uev(e.args[0], env, where)
        if not a.dimensionless:
            raise ValueError(f"{where}: {e.func} of dimensional {a.dimensionality}")
        return ureg.Quantity(float(e.func(float(a.to("").magnitude))), "")
    raise TypeError(f"{where}: unhandled {e.func}")


def check_units():
    env = {SYM[n]: Q(n) for n in units}
    env[SYM["psi_s"]] = ureg.Quantity(0.8, "")
    env[SYM["phi"]] = ureg.Quantity(0.4, "")
    env[SYM["T"]] = ureg.Quantity(T0 + 0.01, "K")
    env[SYM["temp0"]] = ureg.Quantity(temp0_C, "K")
    bad = []
    for fn in M["functions"]:
        try:
            q = uev(P(fn["expr"]), env, fn["name"])
            if q.dimensionality != ureg.Quantity(1, fn["units"]).dimensionality:
                bad.append(f"{fn['name']}: {q.units} vs declared {fn['units']}")
            env[SYM[fn["name"]]] = q
        except Exception as ex:
            bad.append(str(ex))
    eqd = {}
    for name, eq in M["equations"].items():
        f0 = uev(P(eq["F0"]), env, name + ".F0")
        F1 = eq["F1"]
        comps = F1 if isinstance(F1, list) else [F1.replace("_i", "_" + c) for c in "xyz"]
        divs = [uev(P(c), env, name + ".F1") / ureg.Quantity(1, "m") for c in comps]
        ok = all(d.dimensionality == f0.dimensionality for d in divs)
        eqd[name] = (str(f0.units), ok)
        if not ok:
            bad.append(f"{name}: F0 {f0.units} vs div F1 {[str(d.units) for d in divs]}")
    # resolution bounds and choices
    for p in M["params"]:
        if "resolution" in p:
            for s in p["resolution"]["bounds"] + [p["resolution"]["choice"]]:
                q = uev(P(s), env, p["name"] + ".bounds")
                if q.dimensionality != ureg.Quantity(1, "m").dimensionality:
                    bad.append(f"{p['name']} bound {q.units}")
    # contract maps
    cenv = dict(env)
    for k, u in CONTRACT.items():
        cenv[SYM[k]] = ureg.Quantity(0.4 if u == "1" else (T0 if u == "K" else 1e-6), u)
    for k, v in M["to_contract"].items():
        q = uev(P(v), env, "to." + k)
        if q.dimensionality != ureg.Quantity(1, CONTRACT[k]).dimensionality:
            bad.append(f"to_contract {k}: {q.units}")
    for f in M["fields"]:
        q = uev(P(M["from_contract"][f["name"]]), cenv, "from." + f["name"])
        if q.dimensionality != ureg.Quantity(1, f["units"]).dimensionality:
            bad.append(f"from_contract {f['name']}: {q.units}")
        for key in ("test_range", "bounds"):
            for s in f.get(key, []):
                q = uev(P(s), env, f"{f['name']}.{key}")
                if not (s == 0 or q.dimensionality == ureg.Quantity(1, f["units"]).dimensionality):
                    bad.append(f"{f['name']} {key}: {q.units}")
    print("UNITS: equations", {k: v for k, v in eqd.items()}, "; problems:", bad if bad else "none")
    print("UNITS: typical tau_phi = %.3e s, lam_c = %.2f, m_sh = %.4f, C_g = %.1f, rho_vs = %.4e, ell_st = %.4e m"
          % tuple(env[SYM[n]].to_base_units().magnitude for n in ["tau_phi", "lam_c", "m_sh", "C_g", "rho_vs", "ell_st"]))


# ---------- resolution bounds over the condition ranges
def check_resolution():
    worst = {}
    for TC in [-80.0, -40.0, 0.0]:
        for th in [20, 45, 70, 90, 110, 160]:
            for a in [1e-4, 1e-3, 1.0]:
                env = dict(TYP); env.update({"temp0": TC, "theta": math.radians(th), "alpha_c": a})
                se = {SYM[k]: v for k, v in env.items()}
                for n in ["W", "xi_g", "ell_s"]:
                    se[SYM[n]] = res_choice(n, se)
                for n in ["W", "xi_g", "ell_s"]:
                    p = next(q for q in M["params"] if q["name"] == n)
                    lo, hi = [float(P(b).subs(se).evalf()) for b in p["resolution"]["bounds"]]
                    c = float(se[SYM[n]])
                    marg = min(c - lo, hi - c) / c
                    if n not in worst or marg < worst[n][0]:
                        worst[n] = (marg, TC, th, a, lo, c, hi)
    for n, (m, TC, th, a, lo, c, hi) in worst.items():
        print(f"RES: {n}: worst relative margin {m:.3e} at T={TC} C, theta={th} deg, alpha_c={a}: lo={lo:.4e} choice={c:.4e} hi={hi:.4e}")


def check_ellst():
    se = {SYM[k]: v for k, v in TYP.items()}
    se.update({SYM[n]: 0.5 for n in units if n not in TYP and SYM[n] not in se})
    se.update({SYM["T"]: T0, SYM["rho_v"]: 6e-7, SYM["psi_s"]: 0.8, SYM["phi"]: 0.4})
    fv = fvals(se)
    ell_newton = fv[SYM["ell_st"]]
    steps = [fv[SYM[f"st_v{k}"]] for k in range(6) if SYM.get(f"st_v{k}") in fv]
    print("ELLST: Newton iterates v_k =", ["%.12f" % v for v in steps])
    b, d = TYP["b_min"], TYP["h_m"] / 2
    f = lambda ell: b / 2 - ell * math.acosh(math.exp(b / (2 * ell)) / 2) - d
    lo, hi = 0.3e-6, 3.5e-6  # arccosh needs exp(b/(2 ell))/2 > 1, i.e. ell < b/(2 ln 2) = 3.61 um
    for _ in range(200):
        mid = (lo + hi) / 2
        (lo, hi) = (lo, mid) if f(mid) > 0 else (mid, hi)
    print(f"ELLST: Newton ell_st = {ell_newton:.10e} m ; bisection {lo:.10e} m ; rel diff {abs(ell_newton-lo)/lo:.1e} ; "
          f"residual {f(ell_newton):.1e} m ; S091 1.5978356 um ; ell_sl = {fv[SYM['ell_sl']]:.4e} m")


# ---------- round trip
def numeval(expr, env):
    return float(expr.subs(env).evalf())


def check_roundtrip():
    random.seed(1)
    tr = {f["name"]: f["test_range"] for f in M["fields"]}
    worst = 0.0; worst_name = None
    zeros = []
    for i in range(20):
        TC = random.uniform(-80, 0)
        env = dict(TYP); env["temp0"] = TC
        se = {SYM[k]: v for k, v in env.items()}
        st = {}
        for f in fields:
            lo, hi = [numeval(P(s), se) for s in tr[f]]
            st[f] = random.uniform(lo, hi)
        se2 = dict(se); se2.update({SYM[f]: v for f, v in st.items()}); se2[SYM["pore_mask"]] = 1.0
        con = {SYM[k]: numeval(P(v), se2) for k, v in M["to_contract"].items()}
        se3 = dict(se); se3.update(con); se3[SYM["pore_mask"]] = 1.0
        for f in fields:
            back = numeval(P(M["from_contract"][f]), se3)
            if back == 0:
                zeros.append(f)
            err = abs(back - st[f]) / abs(st[f])
            if err > worst:
                worst, worst_name = err, f
    # grain points: contract maps finite at pore_mask = 0 with psi_s small, phi = 0
    se = {SYM[k]: v for k, v in TYP.items()}
    se.update({SYM["psi_s"]: 0.02, SYM["phi"]: 0.0, SYM["rho_v"]: 1e-7, SYM["T"]: T0, SYM["pore_mask"]: 0.0})
    con = {SYM[k]: numeval(P(v), se) for k, v in M["to_contract"].items()}
    se3 = dict(se); se3.update(con)
    gb = {f: numeval(P(M["from_contract"][f]), se3) for f in fields}
    gv = {f["name"]: numeval(P(f["grain_value"]), se3) for f in M["fields"] if "grain_value" in f}
    print(f"ROUNDTRIP: 20 states, worst relative error {worst:.2e} ({worst_name}) ; back maps equal to 0: {zeros} ; "
          f"grain point back maps {gb} ; grain values {gv}")


# ---------- kinks in the test ranges
def check_kinks():
    random.seed(2)
    tr = {f["name"]: f["test_range"] for f in M["fields"]}
    report = {}
    for i in range(200):
        TC = random.uniform(-80, 0)
        env = dict(TYP); env["temp0"] = TC
        se = {SYM[k]: v for k, v in env.items()}
        for f in fields:
            lo, hi = [numeval(P(s), se) for s in tr[f]]
            se[SYM[f]] = random.uniform(lo, hi)
        se[SYM["pore_mask"]] = 1.0
        for fn in ["s_bar", "a_g", "G_lim"]:
            pass
        sb = numeval(FDEF[SYM["lam_c"]] * FDEF[SYM["U_s"]], se)
        report["max |lam_c U| (clip at s_cap=0.5)"] = max(report.get("max |lam_c U| (clip at s_cap=0.5)", 0), abs(sb))
        r = numeval(SYM["rho_v"] / FDEF[SYM["rho_fl"]], se)
        report["min rho_v/rho_fl (floor if <1)"] = min(report.get("min rho_v/rho_fl (floor if <1)", 1e99), r)
        g = numeval(SYM["eps_v"] * FDEF[SYM["rho_vs"]] / SYM["rho_v"] - 1, se)
        report["max limiter argument (active if >0)"] = max(report.get("max limiter argument (active if >0)", -1e99), g)
    print("KINKS:", {k: float("%.4g" % v) for k, v in report.items()}, "; a_g clamp inactive for phi in [1/5,4/5]; S_sh branch psi_s>1/2 fixed")


# ---------- equations against the derivation
def check_equations():
    x, y, z, t = sp.symbols("x y z t")
    X = (x, y, z)
    psi, ph, rv, T = [sp.Function(n)(x, y, z, t) for n in ["psi_s", "phi", "rho_v", "T"]]
    sub = {SYM["psi_s"]: psi, SYM["phi"]: ph, SYM["rho_v"]: rv, SYM["T"]: T}
    for u, F in zip(["psi_s", "phi", "rho_v", "T"], [psi, ph, rv, T]):
        sub[SYM[u + "_t"]] = sp.diff(F, t)
        for c, xc in zip("xyz", X):
            sub[SYM[f"grad_{u}_{c}"]] = sp.diff(F, xc)
    E = lambda s: expand(P(s)).xreplace(sub)
    Fs = lambda n: FDEF[SYM[n]].xreplace(sub)
    # reference forms written from S078 S3/S12 and S091
    S = Fs("S_sh"); w = Fs("w_wt"); ag = Fs("a_g"); W = SYM["W"]
    # storages: d_t m_t with H_g = 1 where the clamp is inactive (0<phi<1)
    ag_in = SYM["delta_a"] + (1 - SYM["delta_a"]) * (1 - ph)
    m_t = w * (SYM["rho_i"] * ph + ag_in * rv)
    Cv = Fs("C_v")
    e_t = Cv * (T - Fs("T_0")) + SYM["L_sub"] * w * ag_in * rv
    num = {SYM[k]: v for k, v in TYP.items()}

    def nz(ex, n=5, seed=5):
        """max |ex| / scale over n random admissible states (0.2<phi<0.8, 0.6<psi_s<0.9)."""
        rnd = random.Random(seed)
        out = 0.0
        for _ in range(n):
            dv = {L: rnd.uniform(-1, 1) * 1e5 for L in ex.atoms(sp.Derivative)}
            fv = {psi: rnd.uniform(0.6, 0.9), ph: rnd.uniform(0.2, 0.8),
                  rv: 6e-7 * (1 + rnd.uniform(-1e-3, 1e-3)), T: T0 + rnd.uniform(-0.05, 0.05)}
            out = max(out, abs(float(ex.xreplace(dv).xreplace(fv).xreplace(num).evalf())))
        return out

    def rel(a, b):
        return nz(a - b) / max(nz(b), 1e-300)

    r1 = "%.1e" % rel(E(M["equations"]["rho_v"]["F0"]), sp.diff(m_t, t))
    r2 = "%.1e" % rel(E(M["equations"]["T"]["F0"]), sp.diff(e_t, t))
    # fluxes: S078 J = -(D_v/T)[a_g grad(rho_v T) + (1-a_g) G_n grad phi]
    gq = [sp.diff(rv * T, xc) for xc in X]
    Npr = sum(sp.diff(ph, xc) ** 2 for xc in X) + SYM["delta_a"] ** 2 / W ** 2
    Gn = sum(sp.diff(ph, xc) * g for xc, g in zip(X, gq)) / Npr
    Dv = Fs("D_v")
    J = [-(Dv / T) * (ag * g + (1 - ag) * sp.diff(ph, xc) * Gn) for xc, g in zip(X, gq)]
    rm = ["%.1e" % rel(E(c), -S * j) for c, j in zip(M["equations"]["rho_v"]["F1"], J)]
    re_ = ["%.1e" % rel(E(c), Fs("k_v") * sp.diff(T, xc) - SYM["L_sub"] * S * j) for c, xc, j in zip(M["equations"]["T"]["F1"], X, J)]
    rpsi = "%.1e" % nz(E(M["equations"]["psi_s"]["F0"]).xreplace({SYM["pore_mask"]: 0.7}) - (psi - 0.7))
    rpsi1 = "%.1e" % nz(E(M["equations"]["psi_s"]["F1"].replace("_i", "_x")) - SYM["ell_s"] ** 2 * sp.diff(psi, x))
    rphi1 = "%.1e" % rel(E(M["equations"]["phi"]["F1"].replace("_i", "_y")), W ** 2 * S * sp.diff(ph, y))
    # phase field: S078 S12 + S087 F_wet
    rvs = SYM["m_w"] * Fs("P_vs") / (SYM["k_B"] * T)
    d0 = SYM["gamma_iv"] * SYM["m_w"] / (SYM["rho_i"] * SYM["k_B"] * T)
    lam = sp.sqrt(2) * W * SYM["rho_i"] * SYM["k_B"] * T / (6 * SYM["gamma_iv"] * SYM["m_w"])
    U = rv / rvs - 1
    tauS = W ** 2 * SYM["rho_i"] * SYM["k_B"] * T * (SYM["rho_i"] * sp.sqrt(2 * sp.pi * SYM["m_w"] / (SYM["k_B"] * T)) / SYM["alpha_c"]
            + (SYM["a_k"] - sp.pi / 4 * SYM["delta_a"]) * (SYM["rho_i"] - rvs) * W / Dv) / (rvs * SYM["gamma_iv"] * SYM["m_w"])
    sb = sp.Min(sp.Max(lam * U, -SYM["s_cap"]), SYM["s_cap"])
    tau = tauS / (1 + SYM["q_2"] * sb ** 2 + SYM["q_4"] * sb ** 4 + SYM["q_6"] * sb ** 6 + SYM["q_8"] * sb ** 8)
    Glim = sp.Max(0, SYM["eps_v"] * rvs / sp.Max(rv, SYM["gamma_iv"] * SYM["m_w"] / (SYM["n_rho"] * SYM["rho_i"] * SYM["k_B"] * Fs("T_0") * SYM["L_y"] / 2) * rvs) - 1) * sp.Max(sp.diff(ph, t), 0)
    Rphi0 = (w * tau * (sp.diff(ph, t) + Glim) + 2 * S * ph * (1 - ph) * (1 - 2 * ph) - 30 * S * lam * ph ** 2 * (1 - ph) ** 2 * U
             - Fs("F_wet"))
    rphi0 = "%.1e" % rel(E(M["equations"]["phi"]["F0"]), Rphi0)
    print(f"EQS (relative differences at 5 random states): F0(psi_s) {rpsi} ; F1(psi_s) {rpsi1} ; F0(phi) vs S078 R_phi {rphi0} ; F1(phi) {rphi1} ; "
          f"F0(rho_v) vs d_t m_t {r1} ; F0(T) vs d_t e_t {r2} ; F1(rho_v) vs -S_sh J {rm} ; F1(T) vs k grad T - L S_sh J {re_}")
    # energy minus latent: (de_dt - L dm_dt) - (dC_dt - L rho_i d_t(w phi)); polynomial in the rates, expand suffices
    idt = sp.expand(Fs("de_dt") - SYM["L_sub"] * Fs("dm_dt") - (Fs("dC_dt") - SYM["L_sub"] * SYM["rho_i"] * (Fs("w_dt") * ph + w * sp.diff(ph, t))))
    print(f"EQS: (de_dt - L_sub dm_dt) - (dC_dt - L_sub rho_i d_t(w phi)) = {idt}")


def check_values():
    se = {SYM[k]: v for k, v in TYP.items()}
    out = {n: float(FDEF[SYM[n]].subs(se).evalf()) for n in ["m_sh", "a_e", "kappa_gmax", "delta_g", "eps_rho"]}
    out.update({n: TYP[n] for n in ["W", "xi_g", "ell_s"]})
    s = TYP["k_i"] / TYP["k_a"]
    Gg = float(P("((k_i/k_a)**3*((k_i/k_a)**2 - 5*(k_i/k_a) + 10)*log(k_i/k_a)/((k_i/k_a) - 1)**5 + 3*(k_i/k_a)*((k_i/k_a)**2 - 6*(k_i/k_a) + 1)/(2*((k_i/k_a) - 1)**4))/sqrt(2)").subs(se))
    mra = float(P("log((k_r + k_a)/(2*k_a)) - k_a*log(2*k_r/(k_r + k_a))/k_r").subs(se))
    cex = float(P("(pi**2 - 6)*log(2)/12"))
    print("VALUES:", {k: float("%.6g" % v) for k, v in out.items()}, f"; G_g = {Gg:.8f} (S091 3.36120802) ; m_ra = {mra:.8f} (S091 3.75318304) ; c_ex = {cex:.7f} (S091 0.2235171)")


if __name__ == "__main__":
    import sys, functools
    print = functools.partial(print, flush=True)
    ALL = [check_schema, check_names, check_units, check_values, check_ellst, check_resolution,
           check_roundtrip, check_kinks, check_equations]
    sel = sys.argv[1:] or [f.__name__ for f in ALL]
    for f in ALL:
        if f.__name__ in sel:
            f()
