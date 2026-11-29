"""Checks for the S058 model step. Run: python scratch/check.py"""
import json, math, re
import numpy as np
import sympy as sp
import pint
np.trapz = np.trapezoid

M = json.load(open("model.json"))
ureg = pint.UnitRegistry()
Q_ = ureg.Quantity

FIELDS = [f["name"] for f in M["fields"]]
AUX = [a["name"] for a in M["aux"]]
PAR = {p["name"]: p for p in M["params"]}
FUN = [(f["name"], f["expr"]) for f in M["functions"]]

# numeric values for params (conditions and resolutions at the value rule)
VAL = {n: p["value"] for n, p in PAR.items() if "value" in p}
VAL.update(temp0=-40.0, alpha_c=1e-3, theta=1.2)


def h_budget(v):
    Nf, Lx, Ly, Nu = v["N_f"], v["L_x"], v["L_y"], v["N_u"]
    return (Nf * (Lx + Ly) + math.sqrt(Nf**2 * (Lx + Ly)**2 + (Nu - 4 * Nf) * Nf * Lx * Ly)) / (Nu - 4 * Nf)


VAL["W"] = h_budget(VAL)
VAL["xi_g"] = VAL["c_xi"] * VAL["W"]
VAL["ell_s"] = math.sqrt(2 * (VAL["W"] / 2) / VAL["kappa_gmax"])

ALLNAMES = set(FIELDS) | set(AUX) | set(PAR) | {n for n, _ in FUN} | {"x", "y", "z", "t"}
for u in FIELDS:
    ALLNAMES |= {u + "_t", "grad_%s_x" % u, "grad_%s_y" % u, "grad_%s_z" % u}
for a in AUX:
    ALLNAMES |= {"grad_%s_x" % a, "grad_%s_y" % a, "grad_%s_z" % a}
SYM = {n: sp.Symbol(n) for n in ALLNAMES}
CTR = {n: sp.Symbol(n) for n in ["ice_fraction", "gas_fraction", "T", "rho_v"]}


def P(s, extra=None):
    d = dict(SYM)
    if extra:
        d.update(extra)
    return sp.parse_expr(s, local_dict=d, evaluate=False)


FUNEXPR = {}
for n, e in FUN:
    FUNEXPR[n] = P(e)


def expand_funcs(expr, override=None):
    ov = override or {}
    for n, _ in reversed(FUN):
        rep = ov.get(n, FUNEXPR[n])
        expr = expr.xreplace({SYM[n]: rep})
    # second pass for nested functions
    for _ in range(3):
        for n, _ in reversed(FUN):
            rep = ov.get(n, FUNEXPR[n])
            expr = expr.xreplace({SYM[n]: rep})
    return expr


def full(expr, override=None):
    e = expr
    for _ in range(40):
        e2 = expand_funcs(e, override)
        if e2 == e:
            break
        e = e2
    return e


# ---------------------------------------------------------------- S1 rho_vs
def check_s1():
    v = VAL
    Tc = [v["T_c1"], v["T_c2"], v["T_c3"], v["T_c4"]]
    pc = [v["p_c1"], v["p_c2"], v["p_c3"], v["p_c4"]]
    T4, p4 = Tc[3], pc[3]
    A = np.array([[T4 / T - 1, math.log(T / T4), T / T4 - 1] for T in Tc[:3]])
    r = np.array([math.log(p / p4) for p in pc[:3]])
    c = np.linalg.solve(A, r)
    # model's Cramer functions evaluated numerically
    env = {SYM[k]: val for k, val in v.items() if k in SYM}
    cf = [float(full(SYM["cf_%d" % i]).subs(env)) for i in (1, 2, 3)]
    # Murphy Eq. (7) coefficients (failed-quote claim c001: used here only as a cross-check, not in the model)
    b1, b2, b3 = -5723.265, 3.53068, -0.00728332
    eq7 = lambda T: math.exp(9.550426 + b1 / T + b2 * math.log(T) + b3 * T)
    fit = lambda T: p4 * math.exp(c[0] * (T4 / T - 1) + c[1] * math.log(T / T4) + c[2] * (T / T4 - 1))
    dev = max(abs(fit(T) / eq7(T) - 1) for T in np.linspace(193.15, 273.15, 81))
    rows = [abs(fit(T) / p - 1) for T, p in zip(Tc, pc)]
    # model rho_vs vs m_w p/(k_B T)
    rvs = full(SYM["rho_vs"])
    Tdeg = -80.0
    rv_model = float(rvs.subs(env).subs({SYM["T"]: Tdeg}))
    rv_eq7 = v["m_w"] * eq7(Tdeg + 273.15) / (v["k_B"] * (Tdeg + 273.15))
    print("S1: Cramer vs lstsq coefficients max diff %.1e ; c = %.4f %.5f %.4f ; Eq7 equivalents b1/T4=%.4f b2=%.5f b3*T4=%.4f"
          % (max(abs(a - b) for a, b in zip(c, cf)), *c, b1 / T4, b2, b3 * T4))
    print("    Table rows reproduced: max rel %.1e ; 150 K extrapolation fit/Table-1 = %.2e ; fit vs Eq.(7) on 193-273 K max rel %.2e ; rho_vs(-80 C) model %.4e vs Eq7 %.4e"
          % (max(rows), fit(150.0) / 6.106e-6 - 1, dev, rv_model, rv_eq7))


# ---------------------------------------------------------------- S2 D_v
def check_s2():
    v = VAL
    Dv = lambda T: v["D_0F"] * (T / v["T_D"]) ** v["alpha_D"]
    mass = lambda T: 2.178e-5 * (T / 273.15) ** 1.81
    print("S2: D_v(258 K) = %.4e ; Massman(258 K) = %.4e ; gap D_v/Massman - 1 = %.4f (same at every T: %.4f, %.4f) ; D_v(193.15) = %.4e, D_v(273.15) = %.4e"
          % (Dv(258.0), mass(258.0), Dv(258.0) / mass(258.0) - 1, Dv(193.15) / mass(193.15) - 1, Dv(273.15) / mass(273.15) - 1,
             Dv(193.15), Dv(273.15)))


# ---------------------------------------------------------------- S3 units
def unit_of(name):
    if name in PAR:
        return PAR[name]["units"]
    for f in M["fields"]:
        if f["name"] == name:
            return f["units"]
    for a in M["aux"]:
        if a["name"] == name:
            return a["units"]
    if name in ("x", "y", "z"):
        return "m"
    if name == "t":
        return "s"
    for u in FIELDS + AUX:
        if name == u + "_t":
            return "(%s)/s" % unit_of(u)
        if name.startswith("grad_%s_" % u) and len(name) == len("grad_%s_x" % u):
            return "(%s)/m" % unit_of(u)
    raise KeyError(name)


def qenv():
    env = {}
    for n in ALLNAMES:
        if n in [f for f, _ in FUN]:
            continue
        val = VAL.get(n, None)
        if val is None:
            val = 0.37
        if n == "T":
            val = -40.0
        if n == "psi_s":
            val = 0.7
        if n == "phi":
            val = 0.4
        if n == "rho_v":
            val = 1.0e-4
        if n == "r_phi":
            val = 1e-6
        env[n] = Q_(val, unit_of(n))
    return env


def qeval(e, env):
    if e.is_Symbol:
        return env[e.name]
    if e.is_Number:
        return float(e)
    if e == sp.pi:
        return math.pi
    if isinstance(e, sp.Add):
        out = None
        for a in e.args:
            q = qeval(a, env)
            out = q if out is None else out + q
        return out
    if isinstance(e, sp.Mul):
        out = 1.0
        for a in e.args:
            out = out * qeval(a, env)
        return out
    if isinstance(e, sp.Pow):
        b = qeval(e.args[0], env)
        x = qeval(e.args[1], env)
        if hasattr(x, "to"):
            x = x.to("dimensionless").magnitude
        return b ** float(x)
    if isinstance(e, (sp.Min, sp.Max)):
        vals = [qeval(a, env) for a in e.args]
        qs = [q for q in vals if hasattr(q, "units")]
        un = qs[0].units if qs else None
        mags = []
        for q in vals:
            if hasattr(q, "units"):
                mags.append(q.to(un).magnitude)
            else:
                if un is not None and q != 0 and not Q_(1, un).dimensionless:
                    raise pint.DimensionalityError(un, "dimensionless")
                mags.append(q if un is None else Q_(q, "dimensionless").to(un).magnitude if Q_(1, un).dimensionless else q)
        m = min(mags) if isinstance(e, sp.Min) else max(mags)
        return Q_(m, un) if un is not None else m
    if isinstance(e, sp.Abs):
        return abs(qeval(e.args[0], env))
    fn = {sp.exp: np.exp, sp.log: np.log, sp.sin: np.sin, sp.cos: np.cos}
    for k, f in fn.items():
        if isinstance(e, k):
            a = qeval(e.args[0], env)
            if hasattr(a, "to"):
                a = a.to("dimensionless").magnitude
            return float(f(a))
    raise TypeError(type(e))


def dims(q):
    return str(q.dimensionality) if hasattr(q, "dimensionality") else "dimensionless"


def check_s3():
    env = qenv()
    out = []
    # functions: declared units
    bad = []
    for n, e in FUN:
        q = qeval(FUNEXPR[n], dict(env, **{k: env.get(k) for k in env}))
        env[n] = q if hasattr(q, "units") else Q_(q, "dimensionless")
        want = Q_(1, [f for f in M["functions"] if f["name"] == n][0]["units"])
        if env[n].dimensionality != want.dimensionality:
            bad.append(n)
    out.append("function units mismatched: %s" % bad)
    expect = {"psi_s": "1", "r_phi": "1/s", "phi": "1", "rho_v": "kg/(m^3*s)", "T": "W/m^3"}
    for u, eq in M["equations"].items():
        f0 = P(eq["F0"])
        terms = f0.args if isinstance(f0, sp.Add) else [f0]
        if isinstance(f0, sp.Mul) and f0.args[0] == -1 and isinstance(f0.args[1], sp.Add):
            terms = f0.args[1].args
        tdims = set()
        for tm in terms:
            q = qeval(tm, env)
            q = q if hasattr(q, "units") else Q_(q, "dimensionless")
            tdims.add(str(q.dimensionality))
        q0 = qeval(f0, env)
        q0 = q0 if hasattr(q0, "units") else Q_(q0, "dimensionless")
        ok0 = q0.dimensionality == Q_(1, expect[u]).dimensionality and len(tdims) == 1
        ok1 = True
        if "F1" in eq:
            for comp in eq["F1"]:
                q1 = qeval(P(comp), env)
                q1 = q1 if hasattr(q1, "units") else Q_(q1, "dimensionless")
                ok1 &= (q1 / Q_(1, "m")).dimensionality == Q_(1, expect[u]).dimensionality
        out.append("%s: F0 terms %d dims %s ok=%s, div F1 ok=%s" % (u, len(terms), sorted(tdims), ok0, ok1))
    # named pieces asked for in the work order
    sq = lambda n: env[n]
    out.append("beta_sub [%s] ; r_phi [%s] vs phi_t [%s] ; eps_grad [%s] ; n_phi [%s] ; A_psi [%s] ; grad_phi/n_phi [%s] ; sqrt(2 delta_g/kappa_gmax) [%s]"
               % (dims(sq("beta_sub")), dims(env["r_phi"]), dims(env["phi_t"]), dims(sq("eps_grad")), dims(sq("n_phi")),
                  dims(sq("A_psi")), dims(env["grad_phi_x"] / sq("n_phi")),
                  dims(qeval(P("sqrt(2*(W/2)/kappa_gmax)"), env))))
    # resolution bounds and choices
    for n in ("W", "xi_g", "ell_s"):
        r = PAR[n]["resolution"]
        ds = []
        for b in r["bounds"] + [r["choice"]]:
            q = qeval(P(str(b)), env) if not isinstance(b, (int, float)) else Q_(b, "m")
            ds.append(dims(q))
        out.append("%s bounds/choice dims %s" % (n, ds))
    print("S3: " + " ; ".join(out))


# ---------------------------------------------------------------- S4 equations equal S050
def check_s4():
    x, y, z, t = sp.symbols("x y z t")
    L = 1e-6
    v = dict(VAL)
    TK0 = v["temp0"] + v["T_abs"]
    env_par = {SYM[k]: val for k, val in v.items() if k in SYM}
    rvs_expr = full(SYM["rho_vs"]).subs(env_par)
    rvs0 = float(rvs_expr.subs(SYM["T"], v["temp0"]))
    fld = {
        "psi_s": 0.7 + 0.2 * sp.sin(x / L) * sp.cos(y / L) + 0.05 * sp.sin(z / L),
        "phi": 0.5 + 0.3 * sp.sin((x + 2 * y - z) / L + t / 7.0),
        "rho_v": rvs0 * (1 + 0.002 * sp.sin((2 * x - y) / L + t / 3.0)),
        "T": v["temp0"] + 0.005 * sp.cos((x + y + z) / L + t / 5.0),
    }
    fld["r_phi"] = sp.diff(fld["phi"], t)
    pm = 0.6 + 0.3 * sp.cos(x / L + y / L)
    rep = {SYM["pore_mask"]: pm}
    for c, X in zip("xyz", (x, y, z)):
        rep[SYM["grad_pore_mask_" + c]] = sp.diff(pm, X)
    for u, ex in fld.items():
        rep[SYM[u]] = ex
        rep[SYM[u + "_t"]] = 0 if u == "psi_s" else sp.diff(ex, t)
        for c, X in zip("xyz", (x, y, z)):
            rep[SYM["grad_%s_%s" % (u, c)]] = sp.diff(ex, X)
    ov = {"eps_grad": sp.Integer(0)}

    def M_(s):
        return full(P(s), ov).subs(env_par).xreplace(rep)

    def model_R(u):
        eq = M["equations"][u]
        R = M_(eq["F0"])
        if "F1" in eq:
            for comp, X in zip(eq["F1"], (x, y, z)):
                R = R - sp.diff(M_(comp), X)
        return R

    # S050 residuals written directly (T_K = T + T_abs), same laws for rho_vs and D_v
    g = lambda n: full(SYM[n], ov).subs(env_par).xreplace(rep)
    phi, rv, T, ps = fld["phi"], fld["rho_v"], fld["T"], fld["psi_s"]
    TK = T + v["T_abs"]
    phit = sp.diff(phi, t)
    m = v["ell_s"] / v["xi_g"]
    a = sp.Min(sp.Max(ps, 0), sp.Rational(1, 2))
    b = sp.Max(sp.Min(ps, 1), sp.Rational(1, 2))
    psi = sp.Rational(1, 2) * (2 * a) ** m - sp.Rational(1, 2) * (2 - 2 * b) ** m + sp.Rational(1, 2)
    w = 1e-6 + (1 - 1e-6) * psi
    W = v["W"]
    rvs, Dv, tau, lam, Gl, sig = g("rho_vs"), g("D_v"), g("tau_phi"), g("lam_c"), g("G_lim"), g("sigma_v")
    U = rv / rvs - 1
    X3 = (x, y, z)
    grad = lambda f: [sp.diff(f, X) for X in X3]
    gphi = grad(phi)
    nphi = sp.sqrt(sum(c**2 for c in gphi))
    gpsi = grad(psi)
    J = [-(Dv * (1 - phi) / TK) * sp.diff(rv * TK, X) + sig * (1 / sp.sqrt(2)) * W * (v["rho_i"] - rv) * phit * gp / nphi
         for X, gp in zip(X3, gphi)]
    div = lambda F: sum(sp.diff(Fi, X) for Fi, X in zip(F, X3))
    R_phi = (w * tau * (phit + Gl) - div([psi * W**2 * gp for gp in gphi]) + psi * 2 * phi * (1 - phi) * (1 - 2 * phi)
             - psi * lam * 30 * phi**2 * (1 - phi)**2 * U - sp.sqrt(2) * W * sp.cos(v["theta"]) * phi * (1 - phi) * sp.sqrt(sum(c**2 for c in gpsi)))
    R_m = -sp.diff(w * (v["rho_i"] * phi + (1 - phi) * rv), t) - div([psi * Ji for Ji in J])
    Cg = v["p_gas"] * v["M_a"] * v["c_a"] / (v["N_A"] * v["k_B"] * TK0)
    fi, fg, fr = w * phi, w * (1 - phi), 1 - w
    Cv = fi * v["rho_i"] * v["c_i"] + fg * Cg + fr * v["rho_r"] * v["c_r"]
    kv = fi * v["k_i"] + fg * v["k_a"] + fr * v["k_r"]
    R_e = -sp.diff(Cv * (T - v["temp0"]) + v["L_sub"] * w * (1 - phi) * rv, t) - div(
        [-kv * gT + v["L_sub"] * psi * Ji for gT, Ji in zip(grad(T), J)])
    R_ps = ps - pm - div([v["ell_s"]**2 * c for c in grad(ps)])
    ref = {"psi_s": R_ps, "phi": R_phi, "rho_v": R_m, "T": R_e, "r_phi": fld["r_phi"] - phit}
    pts = [(0.3e-6, 0.7e-6, 0.1e-6, 0.4), (1.1e-6, -0.2e-6, 0.5e-6, 2.0), (-0.6e-6, 0.9e-6, -0.3e-6, 5.5)]
    res = []
    for u in ["psi_s", "r_phi", "phi", "rho_v", "T"]:
        Rm, Rr = model_R(u), ref[u]
        worst, scale = 0.0, 0.0
        for p in pts:
            sub = {x: p[0], y: p[1], z: p[2], t: p[3]}
            a1, a2 = float(sp.N(Rm.subs(sub), 30)), float(sp.N(Rr.subs(sub), 30))
            worst = max(worst, abs(a1 - a2))
            scale = max(scale, abs(a2), abs(a1))
        res.append("%s |R_model - R_S050| = %.1e (scale %.1e)" % (u, worst, scale))
    print("S4: " + " ; ".join(res))


# ---------------------------------------------------------------- S5 eps_grad bounds
def check_s5():
    W = VAL["W"]
    xi = VAL["xi_g"]
    eps = 1 / (10000 * W)
    c = math.sqrt(2) / W
    ph = np.linspace(1e-12, 1 - 1e-12, 2000001)
    gmag = c * ph * (1 - ph)
    loss = np.trapz(1 - gmag / np.sqrt(gmag**2 + eps**2), ph)
    bound = math.sqrt(2) * math.pi * W * eps
    d = np.linspace(-60 * xi, 60 * xi, 2400001)
    g = np.exp(-np.abs(d) / xi) / (2 * xi)
    wl = np.trapz(g - (np.sqrt(g**2 + eps**2) - eps), d)
    wb = 2 * xi * eps * (1 + math.log(1 / (2 * xi * eps)))
    print("S5: eps_grad = %.3e 1/m ; anti-trapping loss %.3e <= bound sqrt2 pi W eps = %.3e : %s ; wetting loss %.3e <= 2 xi eps (1+ln(1/(2 xi eps))) = %.3e : %s ; int |grad psi| = %.6f"
          % (eps, loss, bound, loss <= bound, wl, wb, wl <= wb, np.trapz(g, d)))


# ---------------------------------------------------------------- S6 initial-mass deficit
def check_s6():
    xi = VAL["xi_g"]
    dw = 1e-6
    d = np.linspace(-80 * xi, 80 * xi, 1600001)
    psi = np.where(d < 0, 0.5 * np.exp(np.minimum(d, 0) / xi), 1 - 0.5 * np.exp(-np.maximum(d, 0) / xi))
    w = dw + (1 - dw) * psi
    f = (d > 0).astype(float)  # sharp ice fraction: ice fills the pore side of the wall
    phi0 = np.minimum(1, f / w)
    deficit = np.trapz(f - w * phi0, d)
    # partial ice (f below w) is exact
    f2 = 0.3 * w
    deficit2 = np.trapz(f2 - w * np.minimum(1, f2 / w), d)
    print("S6: deficit per unit contact area = %.6e m ; (1-delta_w) xi_g/2 = %.6e m ; ratio %.6f ; partial-fill deficit %.1e ; xi_g rule 2 eps_M ell_i = %.3e m vs xi_g = %.3e m"
          % (deficit, (1 - dw) * xi / 2, deficit / ((1 - dw) * xi / 2), deficit2, 2 * VAL["eps_M"] * VAL["ell_i"], xi))


# ---------------------------------------------------------------- S7 S_m' and inverse
def check_s7():
    ps, m = sp.symbols("psi_s m_sh", positive=True)
    S = sp.Rational(1, 2) * (2 * ps) ** m
    S2 = 1 - sp.Rational(1, 2) * (2 - 2 * ps) ** m
    d1 = sp.simplify(sp.diff(S, ps) - m * (2 * ps) ** (m - 1))
    d2 = sp.simplify(sp.diff(S2, ps) - m * (2 - 2 * ps) ** (m - 1))
    env = {SYM["ell_s"]: VAL["ell_s"], SYM["xi_g"]: VAL["xi_g"]}
    f_psi = sp.lambdify(SYM["psi_s"], full(SYM["psi"]).subs(env), "mpmath")
    f_dp = sp.lambdify(SYM["psi_s"], full(SYM["dpsi"]).subs(env), "mpmath")
    import mpmath
    err = 0
    for p in np.linspace(0.02, 0.98, 49):
        if abs(p - 0.5) < 1e-9:
            continue
        num = mpmath.diff(lambda q: f_psi(q), p)
        err = max(err, abs(float(num) - float(f_dp(p))))
    print("S7: d/dpsi_s branches minus m(2 min)^(m-1): %s, %s ; max |S_m' numeric - dpsi| on (0,1) = %.1e ; dpsi(-0.1) = %s, dpsi(1.2) = %s"
          % (d1, d2, err, f_dp(-0.1), f_dp(1.2)))


# ---------------------------------------------------------------- S8 contract round trip and grains
def check_s8():
    env = {SYM[k]: val for k, val in VAL.items() if k in SYM}
    toc = {k: P(e).subs(env) for k, e in M["to_contract"].items()}
    frc = {k: P(e, CTR).subs(env) for k, e in M["from_contract"].items()}
    rng = np.random.default_rng(1)
    err = 0
    for _ in range(200):
        st = {SYM["psi_s"]: rng.uniform(0.0, 1.0), SYM["phi"]: rng.uniform(0, 1), SYM["rho_v"]: rng.uniform(1e-7, 1e-3),
              SYM["T"]: rng.uniform(-80, 0), SYM["r_phi"]: 0.0, SYM["pore_mask"]: 1.0}
        c = {CTR[k]: float(e.subs(st)) for k, e in toc.items()}
        for k in ("psi_s", "phi", "rho_v", "T"):
            back = float(frc[k].subs(c).subs({SYM["pore_mask"]: 1.0}))
            err = max(err, abs(back - float(st[SYM[k]])) / max(1.0, abs(float(st[SYM[k]]))) if k != "rho_v" else abs(back / float(st[SYM[k]]) - 1))
    fi = float(toc["ice_fraction"].subs({SYM["psi_s"]: 0.0, SYM["phi"]: 0.0}))
    sums = [float((toc["ice_fraction"] + toc["gas_fraction"]).subs({SYM["psi_s"]: p, SYM["phi"]: q})) for p in (-0.2, 0, 0.5, 1, 1.3) for q in (0, 0.5, 1)]
    gv = {f["name"]: f.get("grain_value") for f in M["fields"]}
    # sharp test input: grain cell and pore cell
    grain = {k: float(frc[k].subs({CTR["ice_fraction"]: 0.0, CTR["gas_fraction"]: 0.0, CTR["T"]: -40.0, CTR["rho_v"]: 1e-4})) if k in ("phi",) else None for k in frc}
    print("S8: round trip max rel error = %.1e ; ice fraction in grain (psi_s=0, phi=0) = %.1e ; ice+gas in [%.2e, %.6f] ; grain values %s ; phi map at ice=gas=0 (guarded) = %s"
          % (err, fi, min(sums), max(sums), gv, grain["phi"]))


# ---------------------------------------------------------------- S9 resolution choices inside bounds
def check_s9():
    rows = []
    allok = True
    for T0 in (-80.0, -40.0, 0.0):
        for a in (1e-4, 1e-3, 1.0):
            for th in np.radians([20, 45, 90, 135, 160]):
                v = dict(VAL, temp0=T0, alpha_c=a, theta=th)
                env = {SYM[k]: val for k, val in v.items() if k in SYM}
                for n in ("W", "xi_g", "ell_s"):
                    r = PAR[n]["resolution"]
                    lo = float(P(str(r["bounds"][0])).subs(env))
                    hi = float(P(str(r["bounds"][1])).subs(env))
                    ch = float(P(str(r["choice"])).subs(env))
                    ok = lo <= ch <= hi
                    allok &= ok
                    if T0 == -40.0 and a == 1e-3 and abs(th - math.radians(20)) < 1e-9:
                        rows.append("%s: lo %.3e choice %.4e hi %.3e mesh h = %.4e" % (n, lo, ch, hi, ch / r["elements_per_length"]))
    v = VAL
    tilt01 = v["A_st"] * (v["W"] / v["ell_s"]) ** v["b_st"]
    print("S9: " + " ; ".join(rows) + " ; all choices inside bounds over T, alpha_c, theta grid: %s ; ell_s/h = %.3f ; wall tilt 0/1 mask = %.1f deg ; ell_s for 2 deg = %.1f h"
          % (allok, v["ell_s"] / v["W"], math.degrees(tilt01), (v["A_st"] / math.radians(2)) ** (1 / v["b_st"])))


# ---------------------------------------------------------------- S10 format: names, lengths, schema, sources
def check_s10():
    import keyword
    import sympy.abc
    try:
        import jsonschema
        jsonschema.validate(M, json.load(open("inputs/model_format.schema.json")))
        sch = "valid"
    except ImportError:
        sch = "jsonschema not installed"
    except Exception as ex:
        sch = "INVALID: %s" % str(ex)[:200]
    declared = set(PAR) | {n for n, _ in FUN} | set(FIELDS) | set(AUX)
    reserved = [n for n in declared if n in sp.__dict__ or not isinstance(sp.sympify(n), sp.Symbol) or keyword.iskeyword(n)]
    # manual schema checks (jsonschema may be missing)
    issues = []
    for k in ("name", "fields", "aux", "params", "equations", "to_contract", "from_contract"):
        if k not in M:
            issues.append("missing " + k)
    pat = re.compile(r"^[A-Za-z][A-Za-z0-9_]{0,47}$")
    for p in M["params"]:
        kinds = [k for k in ("value", "from", "condition", "resolution") if k in p]
        if len(kinds) != 1 or not pat.match(p["name"]):
            issues.append("param " + p["name"])
        if "resolution" in p and set(p["resolution"]) != {"bounds", "choice", "elements_per_length", "derived_in"}:
            issues.append("resolution keys " + p["name"])
    for f in M["fields"]:
        if not {"name", "units", "test_range"} <= set(f) or len(f["test_range"]) != 2:
            issues.append("field " + f["name"])
    if set(M["equations"]) != set(FIELDS):
        issues.append("equations vs fields")
    if set(M["from_contract"]) != set(FIELDS):
        issues.append("from_contract vs fields")
    if "pore_mask" not in AUX:
        issues.append("pore_mask")
    print("     manual schema issues: %s" % issues)
    exprs = []
    for f in M["functions"]:
        exprs.append(f["expr"])
    for eq in M["equations"].values():
        exprs.append(eq["F0"])
        exprs += eq.get("F1", [])
    exprs += list(M["to_contract"].values()) + list(M["from_contract"].values())
    for p in M["params"]:
        if "resolution" in p:
            exprs += [str(b) for b in p["resolution"]["bounds"]] + [str(p["resolution"]["choice"])]
    for f in M["fields"]:
        exprs += [str(b) for b in f["test_range"] + f.get("bounds", [])]
    allowed = ALLNAMES | set(CTR) | {"exp", "log", "sqrt", "tanh", "sinh", "cosh", "sin", "cos", "Abs", "Max", "Min", "pi"}
    undeclared = set()
    bare = set()
    for e in exprs:
        for tok in re.findall(r"(?<![0-9.])[A-Za-z][A-Za-z0-9_]*", e):
            if tok not in allowed:
                undeclared.add(tok)
        for num in re.findall(r"(?<![A-Za-z_0-9.])(\d+\.\d*|\d*\.\d+|\d+e[-+]?\d+)", e):
            bare.add(num)
    lens = max(len(e) for e in exprs)
    # literature sources
    claims = {}
    for f in ("S052", "S053", "S055"):
        d = json.load(open("inputs/%s_claims.json" % f))
        for c in d["claims"]:
            claims["%s:%s" % (f, c["id"])] = c
    src = []
    for p in M["params"]:
        if "source" in p:
            c = claims.get(p["source"])
            num = ("%g" % p["value"])
            src.append("%s=%s %s quote_ok=%s in_text=%s in_quote=%s" % (p["name"], num, p["source"].split(":")[1], c and c["quote_check"]["ok"],
                                                                       c and (num in c["text"] or str(p["value"]) in c["text"] or ("%.5g" % p["value"]) in c["text"] or any(cond.get("text", "").find(num) >= 0 for cond in c.get("conditions", []))),
                                                                       c and num in c["quote"]))
    pj = json.load(open("inputs/parameters.json"))
    flat = {}
    for grp in pj.values():
        if isinstance(grp, dict):
            for k, vv in grp.items():
                if isinstance(vv, dict) and "value" in vv:
                    flat[k] = vv["value"]
    pjok = all(PAR[k]["value"] == flat[k] for k in ("rho_i", "k_i", "c_i", "T_m", "M_a", "k_a", "c_a", "rho_r", "k_r", "c_r", "L_sub", "gamma_iv", "m_w", "k_B", "N_A")) and PAR["p_gas"]["value"] == flat["pressure"]
    print("S10: schema %s ; reserved %s ; undeclared %s ; bare decimals %s ; longest expr %d chars ; parameters.json values equal: %s"
          % (sch, reserved, sorted(undeclared), sorted(bare), lens, pjok))
    print("     sources: " + " | ".join(src))


if __name__ == "__main__":
    check_s1()
    check_s2()
    check_s3()
    check_s5()
    check_s6()
    check_s7()
    check_s8()
    check_s9()
    check_s10()
    check_s4()
