"""Checks of model.json against the derivations S014, S015, S017, S018."""
import json, re, random, math
import sympy as sp
import pint

M = json.load(open("model.json"))
P = json.load(open("inputs/parameters.json"))["parameters"]
S = {k: json.load(open(f"inputs/{k}_answer.json")) for k in ["S014", "S015", "S017", "S018"]}

x, y, z, t = sp.symbols("x y z t")
X = (x, y, z)
FIELDS = [f["name"] for f in M["fields"]]
AUX = [a["name"] for a in M["aux"]]
PARAMS = [p["name"] for p in M["params"]]
psym = {n: sp.Symbol(n) for n in PARAMS}
Ff = {n: sp.Function(n)(x, y, z, t) for n in FIELDS}
Af = {n: sp.Function(n)(x, y, z) for n in AUX}


def base_locals(keep_funcs=()):
    """Names of model.json expressions -> sympy objects (fields as functions of x,y,z,t)."""
    loc = dict(psym)
    for n, f in Ff.items():
        loc[n] = f
        loc[n + "_t"] = sp.Derivative(f, t)
        for c, v in zip("xyz", X):
            loc[f"grad_{n}_{c}"] = sp.Derivative(f, v)
    for n, f in Af.items():
        loc[n] = f
        for c, v in zip("xyz", X):
            loc[f"grad_{n}_{c}"] = sp.Derivative(f, v)
    loc["Max"] = sp.Max
    loc["sqrt"] = sp.sqrt
    loc["exp"] = sp.exp
    loc["log"] = sp.log
    for fn in M["functions"]:
        if fn["name"] in keep_funcs:
            loc[fn["name"]] = sp.Function(fn["name"])(Ff["T"])
        else:
            loc[fn["name"]] = sp.sympify(fn["expr"], locals=loc)
    return loc


def F1_vec(s, loc):
    return [sp.sympify(re.sub(r"(grad_\w+?)_i\b", r"\1_" + c, s), locals=loc) for c in "xyz"]


def residual(name, loc):
    e = M["equations"][name]
    F0 = sp.sympify(e["F0"], locals=loc)
    F1 = F1_vec(e["F1"], loc)
    return F0, F1, F0 - sum(sp.diff(F1[i], X[i]) for i in range(3))


def deriv_expr(key, extra=None):
    loc = dict(psym)
    for n in ["phi", "T", "rho_v", "psi", "rho_vsI", "cosd"]:
        loc[n] = sp.Function(n)
    for n in ["theta"]:
        loc[n] = sp.Symbol(n)
    if extra:
        loc.update(extra)
    return sp.sympify(S[key]["result_expr"], locals=loc)


def is_zero(e):
    e = sp.simplify(sp.expand(e.doit()))
    return e == 0, e


# ---------------------------------------------------------------- S1 params
def check_params():
    alias = {}
    out = []
    pj = {k: v["value"] for k, v in P.items()}
    for p in M["params"]:
        if "from" in p:
            out.append(f"{p['name']}<-solver:{p['from']}")
            continue
        n = alias.get(p["name"], p["name"])
        if n in pj:
            ok = pj[n] == p["value"]
            out.append(f"{p['name']}={'ok' if ok else 'MISMATCH'}")
        else:
            out.append(f"{p['name']}=NOT_IN_PARAMETERS_JSON(value {p['value']})")
    print("check_params:", "; ".join(out))
    th = math.radians(pj["theta"])
    print("  cos(theta) from parameters.json theta =", math.cos(th), "; cos_theta param =",
          [p["value"] for p in M["params"] if p["name"] == "cos_theta"][0])


# ---------------------------------------------------------------- S2 rho_vsI vs S018
def check_rho_vsI():
    loc = base_locals()
    model = loc["rho_vsI"]
    d = deriv_expr("S018")
    # S018 result: rho_vsI(T) - expr  -> expr = rho_vsI(T) - result
    rhs = sp.Function("rho_vsI")(Ff["T"]) - d
    ok, r = is_zero(model - rhs)
    f = sp.lambdify(Ff["T"], model.subs({psym[k]: P[k]["value"] for k in P if k in psym}))
    print("check_rho_vsI: model - S018 =", r, "; rho_vsI(-20 C) =", f(-20.0),
          "; parameters.json rho_vs =", P["rho_vs"]["value"])


# ---------------------------------------------------------------- S3 phi vs S017
def check_phi():
    loc = base_locals(keep_funcs=("rho_vsI",))
    F0, F1, R = residual("phi", loc)
    d = deriv_expr("S017")
    d = d.replace(sp.Function("cosd"), lambda a: psym["cos_theta"])
    d = d.replace(sp.Function("rho_vsI"), lambda a: sp.Function("rho_vsI")(a))
    ok, r = is_zero(R - d)
    print("check_phi: R_model - S017 result (cosd(theta) -> cos_theta) =", r)


# ---------------------------------------------------------------- S4 water vs S014
def check_water():
    loc = base_locals()
    F0, F1, R = residual("rho_v", loc)
    ok, r = is_zero(R - deriv_expr("S014"))
    w = Af["psi"] * (psym["rho_i"] * Ff["phi"] + (1 - Ff["phi"]) * Ff["rho_v"])
    ok2, r2 = is_zero(F0 - sp.diff(w, t))
    print("check_water: R_model - S014 result =", r, "; F0 - d_t{psi[rho_i phi + (1-phi) rho_v]} =", r2)


# ---------------------------------------------------------------- S5 energy vs S015
def check_energy():
    loc = base_locals()
    F0, F1, R = residual("T", loc)
    ok, r = is_zero(R - deriv_expr("S015"))
    E = loc["C_vol"] * (Ff["T"] + psym["T_abs0"] - psym["T0"]) - psym["rho_i"] * psym["L_sub"] * Af["psi"] * Ff["phi"]
    ok2, r2 = is_zero(F0 - sp.diff(E, t))
    print("check_energy: R_model - S015 result =", r, "; F0 - d_t E =", r2)


# ---------------------------------------------------------------- S6 same rate
def check_same_rate():
    loc = base_locals(keep_funcs=("rho_vsI",))
    pt = sp.Derivative(Ff["phi"], t)
    c = {}
    for n in FIELDS:
        F0 = sp.expand(sp.sympify(M["equations"][n]["F0"], locals=loc))
        c[n] = sp.factor(F0.coeff(pt))
    print("check_same_rate: coefficient of phi_t in F0:", c)
    # water: rho_i*psi*phi_t (ice) ; energy: -rho_i*L*psi*phi_t (latent) ; phi: psi*phi_t
    rw = sp.simplify(c["rho_v"] + Af["psi"] * Ff["rho_v"] - psym["rho_i"] * Af["psi"])
    rT = sp.simplify(c["T"] - Af["psi"] * (psym["C_i"] - psym["C_a"]) * (Ff["T"] + psym["T_abs0"] - psym["T0"])
                     + psym["rho_i"] * psym["L_sub"] * Af["psi"])
    print("  water ice part - rho_i*(psi) =", rw, "; energy latent part + rho_i*L_sub*(psi) =", rT,
          "; phi eq coefficient / psi =", sp.simplify(c["phi"] / Af["psi"]))


# ---------------------------------------------------------------- S7 units
ureg = pint.UnitRegistry()
Q = ureg.Quantity


def unit_of(name):
    for f in M["fields"]:
        if f["name"] == name:
            u = f["units"]
            return ureg("kelvin") if u == "degC" else ureg(u)  # temperature differences: degC ~ K
    for a in M["aux"]:
        if a["name"] == name:
            return ureg(a["units"])
    for p in M["params"]:
        if p["name"] == name:
            return ureg("kelvin") if p["units"] == "degC" else ureg(p["units"])
    raise KeyError(name)


def qty_env():
    env = {}
    for n in PARAMS:
        env[n] = 1.0 * unit_of(n)
    for n in FIELDS + AUX:
        env[n] = 1.0 * unit_of(n)
        env[n + "_t"] = 1.0 * unit_of(n) / ureg.s
        for c in "xyz":
            env[f"grad_{n}_{c}"] = 1.0 * unit_of(n) / ureg.m
    return env


def dim(e, env, where, report):
    """Dimension of a sympy expression; checks that all terms of every sum agree."""
    if e.is_Number:
        return Q(1.0, "")
    if e.is_Symbol:
        return env[str(e)]
    if e.is_Add:
        ds = [dim(a, env, where, report) for a in e.args]
        u0 = ds[0].units
        for d_ in ds[1:]:
            if d_.dimensionality != ds[0].dimensionality:
                report.append(f"MISMATCH in {where}: {u0} vs {d_.units}")
        return ds[0]
    if e.is_Mul:
        r = Q(1.0, "")
        for a in e.args:
            r = r * dim(a, env, where, report)
        return r
    if e.is_Pow:
        b = dim(e.args[0], env, where, report)
        ex = e.args[1]
        if not ex.is_Number:
            report.append(f"symbolic exponent in {where}")
        return b ** float(ex)
    if isinstance(e, (sp.exp, sp.log)):
        a = dim(e.args[0], env, where, report)
        if not a.dimensionless:
            report.append(f"non-dimensionless argument of {e.func} in {where}: {a.units}")
        return Q(1.0, "")
    if isinstance(e, sp.Max):
        ds = [dim(a, env, where, report) for a in e.args]
        return ds[0]
    raise TypeError(e)


def check_units():
    env = qty_env()
    report = []
    floc = {n: sp.Symbol(n) for n in list(env)}
    floc.update({"Max": sp.Max, "sqrt": sp.sqrt, "exp": sp.exp, "log": sp.log})
    for fn in M["functions"]:
        e = sp.sympify(fn["expr"], locals=floc)
        d_ = dim(e, env, fn["name"], report)
        if d_.dimensionality != ureg(fn["units"]).dimensionality:
            report.append(f"function {fn['name']}: {d_.units} declared {fn['units']}")
        env[fn["name"]] = 1.0 * ureg(fn["units"])
        floc[fn["name"]] = sp.Symbol(fn["name"])
    expect = {"phi": "1/s", "T": "J/(m^3*s)", "rho_v": "kg/(m^3*s)"}
    lines = []
    for n, eq in M["equations"].items():
        F0 = sp.sympify(eq["F0"], locals=floc)
        terms = sp.Add.make_args(sp.expand(F0))
        units0 = sorted({str(dim(a, env, n + ".F0", report).to_base_units().units) for a in terms})
        F1 = sp.sympify(re.sub(r"(grad_\w+?)_i\b", r"\1_x", eq["F1"]), locals=floc)
        dF1 = dim(F1, env, n + ".F1", report)
        divF1 = (dF1 / ureg.m).to_base_units()
        target = ureg(expect[n]).to_base_units()
        ok = all(Q(1, u).dimensionality == target.dimensionality for u in units0) and \
            divF1.dimensionality == target.dimensionality
        lines.append(f"{n}: F0 terms {units0}; F1 {dF1.to_base_units().units}; div F1 {divF1.units}; "
                     f"all = {expect[n]}: {ok}")
    for k in ["ice_fraction", "gas_fraction"]:
        d_ = dim(sp.sympify(M["to_contract"][k], locals=floc), env, k, report)
        lines.append(f"{k}: {d_.units or 'dimensionless'}")
    print("check_units:\n  " + "\n  ".join(lines))
    print("  problems:", report if report else "none")
    f1T = (env["k_th"] * env["grad_T_x"]).to("W/m^2")
    f1w = (env["psi"] * env["D_v"] * env["grad_rho_v_x"]).to("kg/(m^2*s)")
    print("  energy F1 in", f1T.units, "; water F1 in", f1w.units)


# ---------------------------------------------------------------- S8 round trip
def check_round_trip():
    pv = {n: p.get("value", None) for n, p in ((p["name"], p) for p in M["params"])}
    rnd = random.Random(1)
    worst = 0.0
    for _ in range(2000):
        psi = rnd.choice([1.0, rnd.random(), 1e-6 * rnd.random() + 1e-9, 0.5])
        phi = rnd.random()
        ice = psi * phi
        gas = psi * (1 - phi)
        back = ice / max(psi, pv["psi_min"])
        worst = max(worst, abs(back - phi))
        assert abs(ice + gas - psi) < 1e-15
    at0 = 0.0 / max(0.0, pv["psi_min"])
    print(f"check_round_trip: max |phi_back - phi| = {worst:.2e} (psi >= 1e-9) ; ice+gas = psi ; phi at psi = 0 -> {at0}")


# ---------------------------------------------------------------- S9 reduction psi = 1
def check_reduction():
    loc = base_locals(keep_funcs=("rho_vsI",))
    sub = {Af["psi"]: 1}
    out = []
    for n in FIELDS:
        F0, F1, R = residual(n, loc)
        R1 = R.subs(sub).doit()
        out.append((n, R1))
    phi_, T_, rv = Ff["phi"], Ff["T"], Ff["rho_v"]
    p = psym
    lap = lambda f: sum(sp.diff(f, v, 2) for v in X)
    # S017 step S7 (pore equation, KP Eq. 33 in [0,1]) with prefactor rho_vs
    R_phi = sp.diff(phi_, t) - 2 * p["eps"] ** 2 / p["tau_sub"] * lap(phi_) - 2 / p["tau_sub"] * phi_ * (1 - phi_) * (2 * phi_ - 1) \
        - 2 * p["alpha_src"] * p["rho_vs"] / p["rho_i"] * (rv - sp.Function("rho_vsI")(T_)) / sp.Function("rho_vsI")(T_) * phi_ ** 2 * (1 - phi_) ** 2
    # S014 step S11
    R_w = sp.diff(p["rho_i"] * phi_ + (1 - phi_) * rv, t) - sum(sp.diff((1 - phi_) * p["D_v"] * sp.diff(rv, v), v) for v in X)
    # current energy (Moure & Fu Eq. 31, xi_T = 1) + stated differences (S015 step S10)
    rho_bar = phi_ * p["rho_i"] + (1 - phi_) * p["rho_a"]
    c_bar = phi_ * p["C_i"] / p["rho_i"] + (1 - phi_) * p["C_a"] / p["rho_a"]
    kk = phi_ * p["k_i"] + (1 - phi_) * p["k_a"]
    R_MF = rho_bar * c_bar * sp.diff(T_, t) - rho_bar * p["L_sub"] * sp.diff(phi_, t) - sum(sp.diff(kk * sp.diff(T_, v), v) for v in X)
    diff_T = (phi_ * p["C_i"] + (1 - phi_) * p["C_a"] - rho_bar * c_bar) * sp.diff(T_, t) \
        + (T_ + p["T_abs0"] - p["T0"]) * (p["C_i"] - p["C_a"]) * sp.diff(phi_, t) + (rho_bar - p["rho_i"]) * p["L_sub"] * sp.diff(phi_, t)
    ref = {"phi": R_phi, "rho_v": R_w, "T": R_MF + diff_T}
    res = []
    for n, R1 in out:
        ok, r = is_zero(R1 - ref[n])
        res.append(f"{n}: R(psi=1) - reference = {r}")
    hc = sp.factor(sp.expand(rho_bar * c_bar - (phi_ * p["C_i"] + (1 - phi_) * p["C_a"])))
    num = {p[k]: P[k]["value"] for k in ["rho_i", "rho_a", "C_i", "C_a"]}
    half = (rho_bar * c_bar).subs(phi_, sp.Rational(1, 2)).subs(num), (phi_ * p["C_i"] + (1 - phi_) * p["C_a"]).subs(phi_, sp.Rational(1, 2)).subs(num)
    print("check_reduction:\n  " + "\n  ".join(res))
    print("  heat-capacity difference blended - volume sum =", hc,
          f"; at phi=1/2: {float(half[0]):.6g} vs {float(half[1]):.6g}, ratio {float(half[0] / half[1]):.3f}")
    print("  current (KP) drive ratio: model/current = rho_vs/rho_vsI(T), = 1 at T = T0 - T_abs0")


# ---------------------------------------------------------------- S10 conservation, form
def check_form():
    names = set(PARAMS) | set(FIELDS) | set(AUX) | {f["name"] for f in M["functions"]}
    names |= {n + "_t" for n in FIELDS} | {f"grad_{n}_{c}" for n in FIELDS + AUX for c in "xyzi"}
    names |= {"exp", "log", "sqrt", "Max", "x", "y", "z", "t"}
    import keyword
    bad = []
    exprs = [f["expr"] for f in M["functions"]] + [e[k] for e in M["equations"].values() for k in ("F0", "F1")] \
        + list(M["to_contract"].values()) + list(M["from_contract"].values())
    for s in exprs:
        for tok in re.findall(r"[A-Za-z_][A-Za-z0-9_]*", s):
            if tok in ("e",):
                continue
            if tok not in names and tok not in ("ice_fraction", "gas_fraction", "rho_v", "T"):
                bad.append(tok)
            if keyword.iskeyword(tok) or tok.startswith("_"):
                bad.append("kw:" + tok)
    nums = sorted({n for s in exprs for n in re.findall(r"(?<![A-Za-z_0-9])\d+\.?\d*(?:e-?\d+)?", s)})
    # time derivatives only in F0, never in F1
    tder = [n for n in M["equations"] if re.search(r"_t\b", M["equations"][n]["F1"])]
    # symbolic exponents
    symexp = [s for s in exprs if re.search(r"\*\*\s*\(?[A-Za-z]", s)]
    print("check_form: undeclared/keyword names:", bad or "none", "; bare numbers:", nums,
          "; time derivative in F1:", tder or "none", "; symbolic exponents:", symexp or "none",
          "; field order:", FIELDS)


if __name__ == "__main__":
    check_params()
    check_rho_vsI()
    check_phi()
    check_water()
    check_energy()
    check_same_rate()
    check_units()
    check_round_trip()
    check_reduction()
    check_form()
