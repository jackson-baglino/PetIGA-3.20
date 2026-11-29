import json, re, math, random
import sympy as sp
import pint

ureg = pint.UnitRegistry()
M = json.load(open("model.json"))
FUNCS = {"exp": sp.exp, "log": sp.log, "sqrt": sp.sqrt, "tanh": sp.tanh, "sinh": sp.sinh,
         "cosh": sp.cosh, "sin": sp.sin, "cos": sp.cos, "Abs": sp.Abs, "Max": sp.Max, "Min": sp.Min, "pi": sp.pi}
UN = {}          # name -> pint quantity (unit only)
SYM = {}


def add(name, units):
    UN[name] = 1.0 * ureg(units)
    SYM[name] = sp.Symbol(name)


for c in "xyz":
    add(c, "m")
add("t", "s")
for f in M["fields"]:
    u = f["name"]
    add(u, f["units"]); add(u + "_t", f"({f['units']})/s")
    for c in "xyz":
        add(f"grad_{u}_{c}", f"({f['units']})/m")
for a in M["aux"]:
    add(a["name"], a["units"])
    for c in "xyz":
        add(f"grad_{a['name']}_{c}", f"({a['units']})/m")
for p in M["params"]:
    add(p["name"], p["units"])


def P(s, extra=None):
    loc = dict(FUNCS); loc.update(SYM)
    if extra:
        loc.update(extra)
    return sp.parse_expr(s, local_dict=loc, evaluate=False)


ERR = []


def dim(e, where):
    """unit of a sympy expression; records every mismatch; None = literal zero (fits any unit)."""
    if e.is_Symbol:
        return UN[e.name]
    if e.is_Number or e in (sp.pi,) or (e.is_number and not e.free_symbols):
        if e == 0:
            return None
        if e.func in (sp.log, sp.exp):
            return 1.0 * ureg.dimensionless
        return 1.0 * ureg.dimensionless
    if isinstance(e, (sp.Add, sp.Max, sp.Min)):
        ds = [dim(a, where) for a in e.args]
        ds = [d for d in ds if d is not None]
        for d in ds[1:]:
            if d.dimensionality != ds[0].dimensionality:
                ERR.append(f"{where}: {type(e).__name__} mixes {ds[0].units} and {d.units} in {e}")
        return ds[0] if ds else None
    if isinstance(e, sp.Mul):
        q = 1.0 * ureg.dimensionless
        for a in e.args:
            d = dim(a, where)
            if d is None:
                return None
            q = q * d
        return q
    if isinstance(e, sp.Pow):
        b = dim(e.base, where)
        if e.exp.is_number:
            return None if b is None else b ** float(e.exp)
        x = dim(e.exp, where)
        if b is not None and not b.dimensionless:
            ERR.append(f"{where}: symbolic power of dimensional base {b.units} in {e}")
        if x is not None and not x.dimensionless:
            ERR.append(f"{where}: dimensional exponent in {e}")
        return 1.0 * ureg.dimensionless
    if e.func in (sp.exp, sp.log, sp.sin, sp.cos, sp.tanh, sp.sinh, sp.cosh):
        d = dim(e.args[0], where)
        if d is not None and not d.dimensionless:
            ERR.append(f"{where}: {e.func.__name__} of {d.units} in {e}")
        return 1.0 * ureg.dimensionless
    if e.func == sp.Abs:
        return dim(e.args[0], where)
    raise ValueError(f"{where}: unhandled {e.func}")


def same(a, b):
    return a is None or a.dimensionality == b.dimensionality


# ------------------------------------------------------------------ checks
def check_units():
    out = []
    for f in M["functions"]:
        d = dim(P(f["expr"]), f["name"])
        decl = 1.0 * ureg(f["units"])
        if not same(d, decl):
            ERR.append(f"function {f['name']}: computed {d.units} declared {decl.units}")
        UN[f["name"]] = decl; SYM[f["name"]] = sp.Symbol(f["name"])
    fu = {f["name"]: 1.0 * ureg(f["units"]) for f in M["fields"]}
    for k, eq in M["equations"].items():
        d0 = dim(P(eq["F0"]), k + ".F0")
        F1 = eq["F1"]
        if isinstance(F1, str):
            F1 = [F1.replace("_i", "_" + c) for c in "xyz"]
        d1 = [dim(P(s), k + ".F1") for s in F1]
        for d in d1:
            if not same(d, d0 * ureg.m):
                ERR.append(f"{k}: F1 {d.units} vs F0*m {(d0*ureg.m).units}")
        out.append(f"{k}: F0 [{d0.units:~}], F1 [{d1[0].units:~}]")
    for p in M["params"]:
        if "resolution" in p:
            r = p["resolution"]
            for s in r["bounds"] + [r["choice"]]:
                d = dim(P(str(s)), p["name"] + ".resolution")
                if not same(d, UN[p["name"]]):
                    ERR.append(f"{p['name']} bound/choice unit {d.units}")
    for f in M["fields"]:
        for key in ("bounds", "test_range"):
            for s in f.get(key, []):
                d = dim(P(str(s)), f["name"] + "." + key)
                if not same(d, fu[f["name"]]):
                    ERR.append(f"{f['name']}.{key}: {d.units}")
    cq = {"ice_fraction": "1", "gas_fraction": "1", "T": M["fields"][3]["units"], "rho_v": "kg/m^3"}
    for k, s in M["to_contract"].items():
        d = dim(P(s), "to_contract." + k)
        if not same(d, 1.0 * ureg(cq[k])):
            ERR.append(f"to_contract {k}: {d.units}")
    saved = dict(UN)
    for k, u in cq.items():
        UN[k] = 1.0 * ureg(u)
    loc = {k: sp.Symbol(k) for k in cq}
    for k, s in M["from_contract"].items():
        d = dim(P(s, loc), "from_contract." + k)
        if not same(d, fu[k]):
            ERR.append(f"from_contract {k}: {d.units}")
    for f in M["fields"]:
        if "grain_value" in f:
            d = dim(P(str(f["grain_value"]), loc), "grain_value." + f["name"])
            if not same(d, fu[f["name"]]):
                ERR.append(f"grain_value {f['name']}: {d.units}")
    UN.clear(); UN.update(saved)
    print("UNITS:", " ; ".join(out), "; mismatches:", len(ERR))
    for e in ERR:
        print("  MISMATCH", e)


def check_names():
    allowed = set(SYM) | set(FUNCS) | {"ice_fraction", "gas_fraction"} | {f["name"] for f in M["functions"]}
    bad, nums = set(), set()
    texts = [f["expr"] for f in M["functions"]]
    for eq in M["equations"].values():
        texts += [eq["F0"]] + ([eq["F1"]] if isinstance(eq["F1"], str) else eq["F1"])
    texts += list(M["to_contract"].values()) + list(M["from_contract"].values())
    for f in M["fields"]:
        texts += [str(s) for s in f.get("bounds", []) + f["test_range"]] + ([str(f["grain_value"])] if "grain_value" in f else [])
    for p in M["params"]:
        if "resolution" in p:
            texts += [str(s) for s in p["resolution"]["bounds"]] + [p["resolution"]["choice"]]
    for s in texts:
        for n in re.findall(r"[A-Za-z_][A-Za-z0-9_]*", s):
            if n not in allowed and not n.endswith("_i"):
                bad.add(n)
        for n in re.findall(r"(?<![A-Za-z_0-9])\d+\.\d*(?:e-?\d+)?|\d+e-?\d+", s):
            nums.add(n)
    print("NAMES: undeclared", sorted(bad), "; non-integer bare numbers", sorted(nums),
          "; bare e:", any(re.search(r"(?<![A-Za-z_0-9])e(?![A-Za-z_0-9])", s) for s in texts))


def num_env(T_C=-73.15, alpha=1e-3, th=math.radians(70)):
    v = {p["name"]: p["value"] for p in M["params"] if "value" in p}
    v.update(temp0=T_C, alpha_c=alpha, theta=th, pi=math.pi)
    for p in M["params"]:
        if "resolution" in p:
            v[p["name"]] = float(P(p["resolution"]["choice"]).subs({SYM[k]: x for k, x in v.items() if k in SYM}).evalf())
    return v


def check_psat():
    """P_vs (with T/T_u and P_u) equals the user-selected law with T in K."""
    v = num_env()
    expr = P(next(f["expr"] for f in M["functions"] if f["name"] == "P_vs").replace("TK", "(T + T_off)"))
    out = []
    for TC in (-80.0, -73.15, -40.0, -10.0, 0.0):
        TK = TC + 273.15
        ref = math.exp(-5865.0 / TK + 22.24 + 0.01375 * TK - 3.403e-05 * TK**2 + 2.697e-08 * TK**3 + 0.6918 * math.log(TK))
        mine = float(expr.subs({SYM[k]: x for k, x in v.items() if k in SYM}).subs(SYM["T"], TC))
        out.append(f"{TC:+.2f}C: {mine:.6e} Pa rel.diff {abs(mine/ref-1):.1e}")
    rho = v["m_w"] * math.exp(-5865.0 / 200 + 22.24 + 0.01375 * 200 - 3.403e-05 * 4e4 + 2.697e-08 * 8e6 + 0.6918 * math.log(200)) / (v["k_B"] * 200)
    print("PSAT:", " ; ".join(out), f"; rho_vs(200 K) = {rho:.4e} kg/m3")


def expand(s, extra=None):
    """substitute every helper function into s (sympy)."""
    e = P(s, extra)
    for f in reversed(M["functions"]):
        e = e.subs(SYM.get(f["name"], sp.Symbol(f["name"])), P(f["expr"]))
    return e


def fsubs_all(e):
    for _ in range(40):
        e2 = e
        for f in M["functions"]:
            e2 = e2.subs(sp.Symbol(f["name"]), P(f["expr"]))
        if e2 == e:
            return e
        e = e2
    return e


def check_storage():
    """dm_dt, de_dt equal the time derivatives of m_t, e_t (S091) on 0<phi<1, 0<psi_s<1/2, with T in degrees C."""
    t = sp.Symbol("t")
    ph, rv, Tc, ps = [sp.Function(n)(t) for n in ("ph", "rv", "Tc", "ps")]
    s = {k: SYM[k] for k in SYM}
    m = s["ell_s"] / s["xi_g"]
    S = (2 * ps) ** m / 2                      # lower branch of S_m
    w = s["delta_w"] + (1 - s["delta_w"]) * S
    ag = s["delta_a"] + (1 - s["delta_a"]) * (1 - ph)
    T0 = s["temp0"] + s["T_off"]; TK = Tc + s["T_off"]
    Cg = s["p_a"] * s["M_a"] * s["c_a"] / (s["k_B"] * s["N_A"] * T0)
    C = s["c_i"] * s["rho_i"] * w * ph + Cg * w * (1 - ph) + s["c_r"] * s["rho_r"] * (1 - w)
    m_t = w * (s["rho_i"] * ph + ag * rv)
    e_t = C * (TK - T0) + s["L_sub"] * w * ag * rv
    rep = {SYM["phi"]: ph, SYM["rho_v"]: rv, SYM["T"]: Tc, SYM["psi_s"]: ps, SYM["phi_t"]: ph.diff(t),
           SYM["rho_v_t"]: rv.diff(t), SYM["T_t"]: Tc.diff(t), SYM["psi_s_t"]: ps.diff(t), SYM["H_g"]: 1}
    out = []
    for name, ref in (("dm_dt", m_t), ("de_dt", e_t)):
        mine = fsubs_all(sp.Symbol(name))
        # branch 0<psi_s<1/2, 0<phi<1: resolve the clamps
        mine = mine.subs(rep)
        mine = mine.replace(sp.Min, lambda *a: _minmax(a, min)).replace(sp.Max, lambda *a: _minmax(a, max))
        d = mine - ref.diff(t)
        d = d.replace(lambda a: isinstance(a, sp.Pow), lambda a: sp.powsimp(sp.expand_power_base(a, force=True), force=True))
        d = sp.simplify(sp.powsimp(sp.expand(d), force=True))
        # numeric spot check as well
        env = num_env(); worst = 0.0
        dd = sp.Symbol("dd")
        random.seed(3)
        for _ in range(5):
            r = {ps: random.uniform(0.05, 0.45), ph: random.uniform(0.05, 0.95), rv: random.uniform(1e-7, 1e-6), Tc: random.uniform(-80, 0)}
            e = (mine - ref.diff(t))
            e = e.subs({ps.diff(t): random.uniform(-1, 1), ph.diff(t): random.uniform(-1e-3, 1e-3), rv.diff(t): random.uniform(-1e-9, 1e-9), Tc.diff(t): random.uniform(-1e-3, 1e-3)})
            e = e.subs(r).subs({SYM[k]: v for k, v in env.items() if k in SYM})
            sc = ref.subs(r).subs({SYM[k]: v for k, v in env.items() if k in SYM})
            worst = max(worst, abs(float(e)) / max(abs(float(sc)), 1e-30))
        out.append(f"{name} - d_t({'m_t' if name == 'dm_dt' else 'e_t'}) = {d} (numeric rel. {worst:.1e})")
    print("STORAGE:", " ; ".join(out))


def _minmax(a, op):
    # numeric branch resolution at a sample point 0<psi_s<1/2, 0<phi<1
    t = sp.Symbol("t")
    pt = {}
    vals = []
    for x in a:
        xs = x
        for fn_, val in (("ps", sp.Rational(3, 10)), ("ph", sp.Rational(2, 5))):
            xs = xs.subs(sp.Function(fn_)(t), val)
        vals.append(float(xs) if not xs.free_symbols else None)
    if all(v is not None for v in vals):
        i = vals.index(op(vals))
        return a[i]
    raise ValueError(a)


def check_equations():
    """F0 - div F1 of each equation equals the S078 residual (sign as stated), 1D in x."""
    x = sp.Symbol("x")
    s = SYM
    out = []
    # generic 1D test: fields as functions of x, gradients as derivatives
    fn = {k: sp.Function(k + "_f")(x) for k in ("psi_s", "phi", "rho_v", "T")}
    rep = {}
    for k, f in fn.items():
        rep[s[k]] = f; rep[s["grad_%s_x" % k]] = f.diff(x); rep[s["grad_%s_y" % k]] = 0; rep[s["grad_%s_z" % k]] = 0
    for c in "yz":
        rep[s["grad_pore_mask_" + c]] = 0

    def res(k):
        eq = M["equations"][k]
        F1 = eq["F1"] if isinstance(eq["F1"], list) else [eq["F1"].replace("_i", "_x")]
        F0 = fsubs_all(P(eq["F0"])).subs(rep)
        F1x = fsubs_all(P(F1[0])).subs(rep)
        return F0 - sp.diff(F1x, x)
    # S078 residuals written directly, with T in K = T + T_off
    TK = fn["T"] + s["T_off"]
    S_ = fsubs_all(sp.Symbol("S_sh")).subs(rep); w = fsubs_all(sp.Symbol("w_wt")).subs(rep)
    ag = fsubs_all(sp.Symbol("a_g")).subs(rep)
    Dv = s["D_wa0"] * (TK / s["T_wa0"]) ** s["n_wa"]
    q = rho_T = fn["rho_v"] * TK
    N = fn["phi"].diff(x) ** 2 + s["delta_a"] ** 2 / s["W"] ** 2
    Gn = fn["phi"].diff(x) * rho_T.diff(x) / N
    J = -Dv / TK * (ag * rho_T.diff(x) + (1 - ag) * fn["phi"].diff(x) * Gn)
    k_ = s["k_i"] * w * fn["phi"] + s["k_a"] * w * (1 - fn["phi"]) + s["k_r"] * (1 - w)
    dm = fsubs_all(sp.Symbol("dm_dt")).subs(rep); de = fsubs_all(sp.Symbol("de_dt")).subs(rep)
    Rm = -dm - sp.diff(S_ * J, x)
    Re = -de - sp.diff(-k_ * fn["T"].diff(x) + s["L_sub"] * S_ * J, x)
    out.append("rho_v: (F0-divF1) + R_m = %s" % sp.simplify(res("rho_v") + Rm))
    out.append("T: (F0-divF1) + R_e = %s" % sp.simplify(res("T") + Re))
    # phase field
    ph = fn["phi"]; TKs = TK
    d0 = s["gamma_iv"] * s["m_w"] / (s["rho_i"] * s["k_B"] * TKs)
    Pvs = s["P_u"] * sp.exp(s["k_p0"] / TKs + s["k_p1"] + s["k_p2"] * TKs + s["k_p3"] * TKs**2 + s["k_p4"] * TKs**3 + s["k_p5"] * sp.log(TKs / s["T_u"]))
    rvs = s["m_w"] * Pvs / (s["k_B"] * TKs)
    U = fn["rho_v"] / rvs - 1
    lam = sp.sqrt(2) * s["W"] * s["rho_i"] * s["k_B"] * TKs / (6 * s["gamma_iv"] * s["m_w"])
    beta = sp.sqrt(2 * sp.pi * s["m_w"] / (s["k_B"] * TKs)) / s["alpha_c"]
    a_e = sp.log(2) / sp.sqrt(2) - s["K_hat"] - sp.pi * s["delta_a"] / 4
    tauS = s["W"]**2 * s["rho_i"] * s["k_B"] * TKs * (s["rho_i"] * beta + a_e * (s["rho_i"] - rvs) * s["W"] / Dv) / (rvs * s["gamma_iv"] * s["m_w"])
    sb = sp.Min(sp.Max(lam * U, -s["s_cap"]), s["s_cap"])
    Q = 1 + s["q_2"] * sb**2 + s["q_4"] * sb**4 + s["q_6"] * sb**6 + s["q_8"] * sb**8
    rfl = s["gamma_iv"] * s["m_w"] / (s["n_rho"] * s["rho_i"] * s["k_B"] * (s["temp0"] + s["T_off"]) * s["L_y"] / 2) * rvs
    Gl = sp.Max(0, s["eps_v"] * rvs / sp.Max(fn["rho_v"], rfl) - 1) * sp.Max(s["phi_t"], 0)
    gpsi = fsubs_all(sp.Symbol("gpsi_n")).subs(rep)
    Rphi = (w * tauS / Q * (s["phi_t"] + Gl) - sp.diff(S_ * s["W"]**2 * ph.diff(x), x) + 2 * S_ * ph * (1 - ph) * (1 - 2 * ph)
            - 30 * S_ * lam * ph**2 * (1 - ph)**2 * U - sp.sqrt(2) * s["W"] * sp.cos(s["theta"]) * ph * (1 - ph) * gpsi)
    dphi = (res("phi") - Rphi).subs(s["c_g"], 30)
    # numeric comparison at random points (symbolic simplify of the full expression is slow)
    vals = num_env()
    worst = 0.0
    random.seed(1)
    for _ in range(5):
        pt = {}
        for k in fn:
            a = [random.uniform(0.3, 0.7) for _ in range(3)]
            base = {"psi_s": 0.8, "phi": 0.5, "rho_v": 1.0e-6, "T": -73.0}[k]
            sc = {"psi_s": 0.1, "phi": 0.2, "rho_v": 1e-9, "T": 0.1}[k]
            pt[fn[k]] = base + sc * (a[0] + a[1] * x * 1e6 + a[2] * (x * 1e6) ** 2)
        e = dphi
        e = e.subs({f: pt[f] for f in pt}).doit()
        e = e.subs({s[k]: v for k, v in vals.items() if k in s}).subs({s["phi_t"]: 1e-4, s["psi_s_t"]: 0, s["grad_psi_s_y"]: 0})
        e = e.subs(x, 0.3e-6)
        ref = Rphi.subs({f: pt[f] for f in pt}).doit().subs({s[k]: v for k, v in vals.items() if k in s}).subs({s["phi_t"]: 1e-4}).subs(x, 0.3e-6)
        worst = max(worst, abs(float(e)) / max(abs(float(ref)), 1e-30))
    out.append("phi: max rel |(F0-divF1) - R_phi| at 5 points = %.1e" % worst)
    print("EQUATIONS:", " ; ".join(out))


def ev(s, env, extra=None):
    e = P(str(s), extra)
    e = e.subs({SYM[k]: v for k, v in env.items() if k in SYM})
    if extra:
        e = e.subs({extra[k]: v for k, v in env.items() if k in extra})
    return float(e.evalf())


def check_roundtrip():
    env = num_env()
    loc = {k: sp.Symbol(k) for k in ("ice_fraction", "gas_fraction")}
    worst, gfin = 0.0, []
    random.seed(2)
    for _ in range(20):
        st = {"psi_s": random.uniform(0.02, 0.98), "phi": random.uniform(0, 1),
              "rho_v": random.uniform(1e-7, 1e-6), "T": random.uniform(-80, 0)}
        e2 = dict(env); e2.update(st)
        c = {k: ev(v, e2) for k, v in M["to_contract"].items()}
        e3 = dict(env); e3.update({"ice_fraction": c["ice_fraction"], "gas_fraction": c["gas_fraction"], "T": c["T"], "rho_v": c["rho_v"]})
        for k, v in M["from_contract"].items():
            back = ev(v, e3, loc)
            worst = max(worst, abs(back - st[k]) / max(abs(st[k]), 1e-12))
        assert 0 <= c["ice_fraction"] <= 1 and 0 <= c["gas_fraction"] and c["ice_fraction"] + c["gas_fraction"] <= 1
    # grain points: contract fractions exactly 0
    e4 = dict(env); e4.update(ice_fraction=0.0, gas_fraction=0.0, T=-50.0, rho_v=0.0)
    for k, v in M["from_contract"].items():
        gfin.append(f"{k}={ev(v, e4, loc):.4g}")
    for f in M["fields"]:
        if "grain_value" in f:
            gfin.append(f"grain_value {f['name']}={ev(f['grain_value'], e4, loc):.4g}")
    print(f"ROUNDTRIP: max rel error over 20 states {worst:.1e} ; fractions in [0,1] and sum <= 1 ; maps at fractions 0: " + ", ".join(gfin))


def check_resolution():
    out, ok = [], True
    for TC in (-80.0, 0.0):
        for al in (1e-4, 1.0):
            for th in [math.radians(a) for a in (20, 45, 89.999, 90, 135, 160)]:
                env = num_env(TC, al, th)
                for p in M["params"]:
                    if "resolution" in p:
                        r = p["resolution"]
                        lo, hi = (ev(b, env) for b in r["bounds"])
                        c = ev(r["choice"], env)
                        if not (lo * (1 - 1e-12) <= c <= hi * (1 + 1e-12)):
                            ok = False; out.append(f"FAIL {p['name']} {lo} {c} {hi} at {TC},{al},{math.degrees(th)}")
    env = num_env(-80.0, 1e-4, math.radians(20))
    for p in M["params"]:
        if "resolution" in p:
            r = p["resolution"]
            lo, hi = (ev(b, env) for b in r["bounds"]); c = ev(r["choice"], env)
            out.append(f"{p['name']}: [{lo*1e6:.4f}, {hi*1e6:.4f}] um, choice {c*1e6:.4f} um, spacing {c/r['elements_per_length']*1e6:.5f} um")
    nodes = 4 * (round(90e-6 / 1.5e-7) + 2) * (round(48e-6 / 1.5e-7) + 2)
    print("RESOLUTION: all choices inside bounds over T in {-80,0} C, alpha_c in {1e-4,1}, theta in [20,160] deg:", ok, ";", " ; ".join(out), "; unknowns 600x320:", nodes)


def check_testrange():
    """lam_c U_s stays inside +-s_cap and rho_v above eps_v rho_vs over the test ranges (away from the kinks)."""
    out = []
    for TC in (-80.0, 0.0):
        env = num_env(TC)
        rlo, rhi = (ev(s, env) for s in M["fields"][2]["test_range"])
        Tlo, Thi = (ev(s, env) for s in M["fields"][3]["test_range"])
        smax = 0
        for T in (Tlo, Thi):
            TK = T + 273.15
            rvs = 2.9915e-26 * math.exp(-5865.0 / TK + 22.24 + 0.01375 * TK - 3.403e-05 * TK**2 + 2.697e-08 * TK**3 + 0.6918 * math.log(TK)) / (1.380649e-23 * TK)
            lam = math.sqrt(2) * 1.5e-7 * 919 * 1.380649e-23 * TK / (6 * 0.109 * 2.9915e-26)
            for r in (rlo, rhi):
                smax = max(smax, abs(lam * (r / rvs - 1)))
        out.append(f"temp0={TC}: max|lam_c U_s| = {smax:.3f} (s_cap 0.5), rho_v/rho_vs >= {rlo/rvs:.3f} (eps_v 1e-3)")
    print("TESTRANGE:", " ; ".join(out))


if __name__ == "__main__":
    check_units()
    check_names()
    check_psat()
    check_storage()
    check_equations()
    check_roundtrip()
    check_resolution()
    check_testrange()
