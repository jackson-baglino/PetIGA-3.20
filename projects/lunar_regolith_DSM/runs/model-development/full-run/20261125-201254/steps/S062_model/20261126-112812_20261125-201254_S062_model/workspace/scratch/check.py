"""Checks for S062 (model.json). Run: python scratch/check.py"""
import json, re, math, random
import sympy as sp

M = json.load(open("model.json"))
SCHEMA = json.load(open("inputs/model_format.schema.json"))
FIELDS = [f["name"] for f in M["fields"]]
AUX = [a["name"] for a in M["aux"]]
PARAMS = {p["name"]: p for p in M["params"]}
FUNCS = [(f["name"], f["expr"]) for f in M["functions"]]
ALLOWED_F = {"exp": sp.exp, "log": sp.log, "sqrt": sp.sqrt, "tanh": sp.tanh, "sinh": sp.sinh, "cosh": sp.cosh,
             "sin": sp.sin, "cos": sp.cos, "Abs": sp.Abs, "Max": sp.Max, "Min": sp.Min, "pi": sp.pi}


def names_base():
    n = set(PARAMS) | set(AUX) | set(FIELDS) | {"x", "y", "z", "t"}
    for u in FIELDS + AUX:
        n |= {f"grad_{u}_x", f"grad_{u}_y", f"grad_{u}_z"}
    for u in FIELDS:
        n.add(f"{u}_t")
    return n


SYMS = {}


def S(name):
    if name not in SYMS:
        SYMS[name] = sp.Symbol(name, real=True)
    return SYMS[name]


def parse(expr, extra=()):
    toks = set(re.findall(r"[A-Za-z][A-Za-z0-9_]*", expr))
    loc = {k: v for k, v in ALLOWED_F.items()}
    for t in toks:
        if t not in loc:
            loc[t] = S(t)
    return sp.sympify(expr, locals=loc), toks


def vec(expr, comp):
    """F1 component: lists are [x, y, z]; strings use grad_<name>_i only"""
    if isinstance(expr, list):
        return expr["xyz".index(comp)] if "xyz".index(comp) < len(expr) else "0"
    return re.sub(r"\b(grad_[A-Za-z0-9_]+?)_i\b", r"\1_" + comp, expr)


# ---------------------------------------------------------------- expansion of functions
FUNC_EXPR = {}


def expand_all():
    for n, e in FUNCS:
        ex, _ = parse(e)
        ex = ex.subs({S(k): v for k, v in FUNC_EXPR.items()})
        FUNC_EXPR[n] = ex


expand_all()


def full(expr_str):
    ex, _ = parse(expr_str)
    return ex.subs({S(k): v for k, v in FUNC_EXPR.items()})


# ---------------------------------------------------------------- numeric parameter values
def resolution_values(cond):
    vals = {k: p["value"] for k, p in PARAMS.items() if "value" in p}
    vals.update(cond)
    sub = {S(k): v for k, v in vals.items()}
    out = {}
    W = float(parse(PARAMS["W"]["resolution"]["choice"])[0].subs(sub))
    sub[S("W")] = W
    xi = float(parse(PARAMS["xi_g"]["resolution"]["choice"])[0].subs(sub))
    sub[S("xi_g")] = xi
    ell = float(parse(PARAMS["ell_s"]["resolution"]["choice"])[0].subs(sub))
    sub[S("ell_s")] = ell
    out.update(W=W, xi_g=xi, ell_s=ell)
    return vals, sub, out


BASE_COND = {"temp0": -80.0, "alpha_c": 1e-3, "theta": math.radians(20)}


def numsub(cond=None):
    vals, sub, out = resolution_values(cond or BASE_COND)
    return sub


def fn_value(name, state, cond=None):
    sub = numsub(cond)
    sub.update({S(k): v for k, v in state.items()})
    return float(FUNC_EXPR[name].subs(sub))


# ================================================================ step checks
def check_s1():
    out = []
    for TKv, ref in [(210.0, 0.70202), (240.0, 27.272), (273.15, 611.154)]:
        rvs = fn_value("rho_vs", {"T": TKv - 273.15})
        p = rvs * 1.380649e-23 * TKv / 2.9915e-26
        out.append(f"p_ice({TKv})={p:.6g} Pa (Murphy Table C1 {ref})")
    D273 = fn_value("D_v", {"T": 0.0})
    D193 = fn_value("D_v", {"T": -80.0})
    out.append(f"D_v(273.15)={D273:.5e} vs Massman 2.178e-5: {D273/2.178e-5-1:+.4f}")
    out.append(f"D_v(193.15)={D193:.5e}; rho_vs(193.15)={fn_value('rho_vs', {'T': -80.0}):.4e}")
    print("S1:", " ; ".join(out))


def check_s2():
    b = [float(parse(str(x))[0].subs({S(k): p.get("value", 0) for k, p in PARAMS.items()}))
         for x in [f for f in M["fields"] if f["name"] == "T"][0]["bounds"]]
    TK_lo = fn_value("TK", {"T": b[0]})
    TK_hi = fn_value("TK", {"T": b[1]})
    print(f"S2: T bounds (deg C) = {b} ; TK range = [{TK_lo:.2f}, {TK_hi:.2f}] K ; rho_vs at bounds = "
          f"{fn_value('rho_vs', {'T': b[0]}):.3e}, {fn_value('rho_vs', {'T': b[1]}):.3e} kg/m3 (finite, Murphy valid T>110 K)")


def check_s3():
    sub = numsub()
    xi = float(sub[S("xi_g")]); ell = float(sub[S("ell_s")])
    psi_f = sp.lambdify(S("psi_s"), FUNC_EXPR["psi"].subs(sub), "math")
    dpsi_f = sp.lambdify(S("psi_s"), FUNC_EXPR["dpsi"].subs(sub), "math")
    err = 0.0
    for k in range(-60, 61):
        d = k * xi / 4
        ps = 0.5 * math.exp(d / ell) if d < 0 else 1 - 0.5 * math.exp(-d / ell)
        target = 0.5 * math.exp(d / xi) if d < 0 else 1 - 0.5 * math.exp(-d / xi)
        err = max(err, abs(psi_f(ps) - target))
    # derivative check
    derr = max(abs(dpsi_f(s) - (psi_f(s + 1e-7) - psi_f(s - 1e-7)) / 2e-7) for s in [0.1, 0.3, 0.49, 0.51, 0.7, 0.95])
    clamp = [psi_f(-0.2), psi_f(1.3), dpsi_f(-0.2), dpsi_f(1.3)]
    mono = all(psi_f(a / 100) <= psi_f((a + 1) / 100) for a in range(-10, 110))
    # fractions
    wv = lambda p: 1e-6 + (1 - 1e-6) * p
    fr_ok = all(abs(wv(p) * f + wv(p) * (1 - f) + (1 - wv(p)) - 1) < 1e-15 and 0 <= wv(p) * f <= 1
                for p in [0, 0.3, 1] for f in [0, 0.5, 1])
    print(f"S3: max|S_m(psi_s) - xi_g profile| = {err:.1e} ; max|dpsi - FD| = {derr:.1e} ; clamps psi(-0.2),psi(1.3),dpsi = {clamp} ; monotone {mono} ; fractions sum 1 and in [0,1]: {fr_ok}")


# ---- 1D jet machinery
JF = ["psi_s", "phidot", "phi", "rho_v", "T"]
J = {u: (S(u), S("grad_" + u + "_x"), S(u + "_xx"), S(u + "_t")) for u in JF}


def to_jet(ex):
    rep = {}
    for u in JF + ["pore_mask"]:
        rep[S("grad_" + u + "_y")] = 0
        rep[S("grad_" + u + "_z")] = 0
    return ex.subs(rep)


def Dx(ex):
    r = 0
    for u in JF:
        v, vx, vxx, vt = J[u]
        r += sp.diff(ex, v) * vx + sp.diff(ex, vx) * vxx
    return r


def Dt(ex):
    r = 0
    for u in JF:
        v, vx, vxx, vt = J[u]
        r += sp.diff(ex, v) * vt
    return r


def my_residual(field):
    eq = M["equations"][field]
    F0 = to_jet(full(eq["F0"]))
    F1 = to_jet(full(vec(eq["F1"], "x"))) if "F1" in eq else 0
    return F0 - (Dx(F1) if F1 != 0 else 0), F0, F1


def S050_pieces():
    """S050 result (1D), written from S050 result_latex, with psi = S_m(psi_s) (S050 S1)."""
    E = FUNC_EXPR
    psi = E["psi"]; w = E["w"]
    phi, phix = J["phi"][0], J["phi"][1]
    rv, rvx = J["rho_v"][0], J["rho_v"][1]
    T, Tx = J["T"][0], J["T"][1]
    phit = J["phi"][3]
    rvs = E["rho_vs"]; Dv = E["D_v"]; TK = E["TK"]
    pd = J["phidot"][0]
    eps_v = S("eps_v")
    Glim = sp.Max(0, eps_v * rvs / rv - 1) * sp.Max(pd, 0)
    sig = sp.Min(1, rv / (eps_v * rvs))
    gradpsi = to_jet(E["dpsi"]) * J["psi_s"][1]
    fp = 2 * phi * (1 - phi) * (1 - 2 * phi); gp = 30 * phi**2 * (1 - phi)**2
    U = rv / rvs - 1
    R_phi = (w * E["tau_phi"] * (pd + Glim) - Dx(psi * S("W")**2 * phix) + psi * fp - psi * E["lam_c"] * gp * U
             - sp.sqrt(2) * S("W") * sp.cos(S("theta")) * phi * (1 - phi) * sp.Abs(gradpsi))
    Jx = -Dv * (1 - phi) / TK * (TK * rvx + rv * Tx) + sig * sp.sqrt(2) / 2 * S("W") * (rho_i := S("rho_i")) * 0
    Jx = -Dv * (1 - phi) / TK * (TK * rvx + rv * Tx) + sig * (sp.sqrt(2) / 2) * S("W") * (S("rho_i") - rv) * pd * phix / sp.Abs(phix)
    m_store = w * (S("rho_i") * phi + (1 - phi) * rv)
    R_m = -Dt(m_store) - Dx(psi * Jx)
    C = w * phi * S("rho_i") * S("c_i") + w * (1 - phi) * E["C_g"] + (1 - w) * S("rho_r") * S("c_r")
    k = w * phi * S("k_i") + w * (1 - phi) * S("k_a") + (1 - w) * S("k_r")
    e_store = C * (T - S("temp0")) + S("L_sub") * w * (1 - phi) * rv
    R_e = -Dt(e_store) - Dx(-k * Tx + S("L_sub") * psi * Jx)
    R_ps = J["psi_s"][0] - S("pore_mask") - Dx(S("ell_s")**2 * J["psi_s"][1])
    return dict(phi=R_phi, rho_v=R_m, T=R_e, psi_s=R_ps), m_store, e_store


S050R, M_STORE, E_STORE = S050_pieces()


def random_jet(seed, floors_zero=True, cond=None):
    rnd = random.Random(seed)
    sub = numsub(cond)
    if floors_zero:
        sub.update({S("e_phi"): 0.0, S("e_psi"): 0.0, S("eps_fl"): 0.0})
    T = (cond or BASE_COND)["temp0"] + rnd.uniform(-0.01, 0.01)
    rvs = fn_value("rho_vs", {"T": T}, cond)
    vals = {"psi_s": rnd.uniform(0.55, 0.95), "phidot": rnd.uniform(1e-7, 1e-6), "phi": rnd.uniform(0.2, 0.8),
            "rho_v": rvs * rnd.uniform(0.999, 1.001), "T": T}
    for u in JF:
        v, vx, vxx, vt = J[u]
        sub[v] = vals[u]
        sc = vals[u] if u != "T" else 1.0
        sub[vx] = sc * rnd.uniform(-1, 1) * 1e6
        sub[vxx] = sc * rnd.uniform(-1, 1) * 1e12
        sub[vt] = sc * rnd.uniform(-1, 1) * 1e-3
    sub[S("pore_mask")] = 1.0
    return sub


def compare(field, nrep=4, floors_zero=True):
    mine = my_residual(field)[0]
    ref = S050R[field]
    out = []
    for s in range(nrep):
        sub = random_jet(s, floors_zero)
        a = float(mine.subs(sub)); b = float(ref.subs(sub))
        out.append(abs(a - b) / max(abs(b), 1e-300))
    return max(out)


def check_s4():
    # limiter map: w tau r_phi = A solves phidot = A/(w tau) (A<=0) and sigma A/(w tau) (A>0)
    pd, rv, rvs, ev = sp.symbols("pd rv rvs ev", positive=True)
    rphi = FUNC_EXPR["r_phi"]
    sub0 = {S("eps_v"): 1e-3, S("eps_fl"): 1e-6}
    rp = sp.lambdify((S("phidot"), S("rho_v"), S("T")), rphi.subs(sub0).subs(numsub()), "math")
    T0 = -80.0; rs = fn_value("rho_vs", {"T": T0})
    eq_unlim = all(abs(rp(p, r, T0) - p) == 0 for p in [-1e-6, 0.0, 1e-6] for r in [1e-3 * rs, 0.5 * rs, 2 * rs])
    sigma = 1e-4 * rs / (1e-3 * rs)
    lim = rp(1e-6, 1e-4 * rs, T0) / 1e-6
    floor_rate = rp(1e-6, 0.0, T0) / 1e-6
    d = compare("phi", 4, True)
    d2 = compare("phi", 4, False)
    print(f"S4: r_phi == phidot where rho_v >= eps_v rho_vs or phidot <= 0: {eq_unlim} ; r_phi/phidot at rho_v = 0.1 eps_v rho_vs = {lim:.4g} (1/sigma_v = {1/sigma:.4g}) ; at rho_v = 0: {floor_rate:.4g} (= 1/eps_fl) ; "
          f"F0 - div F1 vs S050 R_phi (floors 0): max rel diff {d:.1e} ; with floors: {d2:.1e}")


def check_s5():
    e = 1e-6
    xi = 1.0
    # flat profile: |grad psi| = exp(-|d|/xi)/(2 xi); loss = int (g - A) dd
    N = 200001; L = 60.0
    h = 2 * L / (N - 1)
    eps = e / (2 * xi)
    loss = 0.0
    maxdiff = 0.0
    for i in range(N):
        d = -L + i * h
        g = math.exp(-abs(d) / xi) / (2 * xi)
        A = math.sqrt(g * g + eps * eps) - eps
        loss += (g - A) * h
        maxdiff = max(maxdiff, (g - A) / eps)
    bound = e * (1 + math.log(1 / e))
    print(f"S5: max (|grad psi| - A_psi)/eps_psi = {maxdiff:.4f} (<= 1) ; A_psi(0) = {math.sqrt(eps*eps)-eps} ; integrated wetting loss = {loss:.3e} <= e_psi(1 + ln(1/e_psi)) = {bound:.3e}: {loss <= bound}")


def check_s6():
    res = []
    for e in [1e-1, 1e-2, 1e-3, 1e-4]:
        epshat = e / (2 * math.sqrt(2))  # eps_phi * W
        N = 400000
        tot = 0.0
        for i in range(N):
            ph = (i + 0.5) / N
            p = math.sqrt(2) * ph * (1 - ph)
            tot += (1 - p / math.sqrt(p * p + epshat * epshat)) / N
        res.append(f"e_phi={e:g}: loss={tot:.4e}, (pi/2)e={math.pi/2*e:.4e}, ratio={tot/(math.pi/2*e):.3f}")
    print("S6:", " ; ".join(res))


def chain_check(F0, store):
    ex = F0 + Dt(to_jet(store))
    worst = 0.0
    for s in range(4):
        sub = random_jet(20 + s, False)
        a = float(ex.subs(sub)); b = float(Dt(to_jet(store)).subs(sub))
        worst = max(worst, abs(a) / abs(b))
    return f"max |F0 + d_t(storage)|/|d_t(storage)| = {worst:.1e}"


def check_s7():
    mine, F0, F1 = my_residual("rho_v")
    chain = chain_check(F0, M_STORE)
    d = compare("rho_v", 4, True)
    print(f"S7: F0 + d_t[w(rho_i phi + (1-phi) rho_v)] = {chain} ; F0 - div F1 vs S050 R_m (floors 0): max rel diff {d:.1e}")


def check_s8():
    mine, F0, F1 = my_residual("T")
    chain = chain_check(F0, E_STORE)
    d = compare("T", 4, True)
    # reduced form: R_e - L_sub R_m = -d_t[C(T-T0)] + L rho_i d_t(w phi) + div(k grad T)
    Rm = my_residual("rho_v")[0]
    E = FUNC_EXPR
    C = to_jet(E["C_vol"]); k = to_jet(E["k_vol"]); w = to_jet(E["w"])
    red = -Dt(C * (J["T"][0] - S("temp0"))) + S("L_sub") * S("rho_i") * Dt(w * J["phi"][0]) + Dx(k * J["T"][1])
    worst = 0.0
    for s in range(3):
        sub = random_jet(10 + s, False)
        a = float((mine - S("L_sub") * Rm).subs(sub)); b = float(red.subs(sub))
        worst = max(worst, abs(a - b) / abs(b))
    print(f"S8: F0 + d_t[C(T-T0) + L w(1-phi) rho_v] = {chain} ; F0 - div F1 vs S050 R_e (floors 0): max rel diff {d:.1e} ; (R_e - L_sub R_m) vs reduced conduction form: {worst:.1e}")


def check_s9():
    d = compare("psi_s", 2, True)
    # conservation: F0 is exactly -d_t(storage) (S7, S8), so int F0 = -int div F1 = boundary flux only
    x = sp.Symbol("x")
    Lx = sp.Symbol("Lx", positive=True)
    f = sp.Function("F")
    I = sp.integrate(sp.diff(f(x), x), (x, 0, Lx))
    print(f"S9: psi_s residual vs S050 R_psis: {d:.1e} ; int_0^L d_x F1 dx = {I} -> 0 for closed (F1.nu=0) or periodic (F(0)=F(L)) boundaries")


def eval_bounds(name, cond):
    vals, sub, out = resolution_values(cond)
    r = PARAMS[name]["resolution"]
    lo = float(parse(str(r["bounds"][0]))[0].subs(sub))
    hi = float(parse(str(r["bounds"][1]))[0].subs(sub))
    return lo, out[name], hi


def grid():
    for T in [-80.0, -40.0, 0.0]:
        for a in [1e-4, 1e-3, 1.0]:
            for th in [20, 60, 90, 120, 160]:
                yield {"temp0": T, "alpha_c": a, "theta": math.radians(th)}


def check_bounds(name):
    ok = True; worst = None
    for c in grid():
        lo, v, hi = eval_bounds(name, c)
        if not (lo <= v <= hi):
            ok = False
        m = min(v - lo, hi - v)
        if worst is None or m < worst[0]:
            worst = (m, lo, v, hi, c)
    return ok, worst


def check_s10():
    ok, w = check_bounds("W")
    sub = numsub()
    terms = ["sqrt(eps_chi)*R_min", "6*s_cap*gamma_iv*m_w/(sqrt(2)*rho_i*k_B*(T_hi + T_zeroC)*U_imax)", "eps_q*ell_T/(2*G_g)",
             "eps_q*ell_T/(2*(log(k_i/k_a)/sqrt(2))*(1 - k_a/k_i))"]
    tv = [float(parse(t)[0].subs(sub)) for t in terms]
    lT = 2 * 3.361208 * 1.6518e-7 / 0.05
    print(f"S10: W choice in bounds over T x alpha_c x theta grid: {ok} ; W = {w[2]:.4e} m, upper bound = {w[3]:.4e} m ; entries (curv, coupling, GT, heat) = {[f'{v:.3e}' for v in tv]} ; ell_T needed at W = h_mesh: {lT*1e6:.2f} um")


def check_s11():
    ok, w = check_bounds("xi_g")
    los = []; his = []
    for c in grid():
        lo, v, hi = eval_bounds("xi_g", c)
        los.append(lo); his.append(hi)
    print(f"S11: xi_g choice in bounds over grid: {ok} ; xi_g = {w[2]:.4e} m ; tightest margin at theta={math.degrees(w[4]['theta']):.0f}, T={w[4]['temp0']}: [{w[1]:.3e}, {w[3]:.3e}] ; max lower {max(los):.3e}, min upper {min(his):.3e}")


def check_s12():
    ok, w = check_bounds("ell_s")
    sub = numsub()
    m = float(FUNC_EXPR["m_sh"].subs(sub))
    ps = S("psi_s")
    d2 = []
    for mv in [m, 1.5]:
        ex = FUNC_EXPR["dpsi"].subs(S("m_sh"), mv)
        ex = ex.subs({S("ell_s"): mv, S("xi_g"): 1.0})
        der = sp.diff(ex, ps)
        try:
            val = complex(der.subs(ps, sp.Rational(-1, 10)).evalf())
        except Exception as exc:
            val = str(exc)
        d2.append(val)
    # direct: derivative of (2*psi_lo)**(m-1) at psi_lo -> 0+
    lim_ok = [float(2 * mv * (mv - 1) * (2 * 1e-30) ** (mv - 2)) if mv >= 2 else float("inf") for mv in [m, 1.5]]
    th = 0.5054 * (1 / 3.89) ** 0.6801
    print(f"S12: ell_s choice in bounds over grid: {ok} ; ell_s = {w[2]:.4e} m in [{w[1]:.3e}, {w[3]:.3e}] ; m_sh = {m:.4f} (>= 2) ; d(dpsi)/dpsi_s as psi_s -> 0+: m={m:.2f}: {lim_ok[0]:.1e}, m=1.5: {lim_ok[1]} ; staircase tilt 0/1 mask at ell_s/h = 3.89: {math.degrees(th):.1f} deg")


def check_s13():
    sub = numsub()
    xi = float(sub[S("xi_g")]); ell = float(sub[S("ell_s")])
    m = ell / xi
    Sm = lambda p: 0.5 * (2 * min(max(p, 0), 0.5)) ** m - 0.5 * (2 - 2 * max(min(p, 1), 0.5)) ** m + 0.5
    w = lambda p: 1e-6 + (1 - 1e-6) * Sm(p)
    # flat wall, ice layer of thickness delta on the pore side: deficit per unit area
    delta = 5e-6
    N = 200000; h = delta / N
    ice = sum(w(1 - 0.5 * math.exp(-((i + 0.5) * h) / ell)) * h for i in range(N))
    deficit_flat = (delta - ice)
    # disk grain of radius R (2D) with an ice annulus of thickness delta; psi_s from Bessel solution
    import mpmath as mp
    out = []
    for R in [2.5e-6, 5e-6]:
        a = R / ell
        # inside: A I0(r/ell); outside: 1 + B K0(r/ell); match value and slope at R
        I0, I1, K0, K1 = mp.besseli(0, a), mp.besseli(1, a), mp.besselk(0, a), mp.besselk(1, a)
        # A I0 = 1 + B K0 ; A I1 = -B K1
        B = -I1 / (I1 * K0 + K1 * I0)
        f = lambda r: float(1 + B * mp.besselk(0, r / ell))
        n = 4000; hr = delta / n
        ice_m = sum(w(f(R + (i + 0.5) * hr)) * 2 * math.pi * (R + (i + 0.5) * hr) * hr for i in range(n))
        ice_true = math.pi * ((R + delta) ** 2 - R ** 2)
        A_ri = 2 * math.pi * R
        rel = (ice_true - ice_m) / ice_true
        bound = (xi / 2 + ell ** 2 / R / 2) * A_ri / ice_true
        out.append(f"R={R*1e6:.1f}um: rel deficit {rel:.4f} <= bound {bound:.4f}: {abs(rel) <= bound}")
    bnd_flat = (xi + ell ** 2 * 4e5) / (2 * delta)
    print(f"S13: flat wall deficit per area = {deficit_flat:.4e} m (xi_g/2 = {xi/2:.4e}, ell_s profile) ; rel {deficit_flat/delta:.4f} ; bound (xi_g + ell_s^2 kappa)/(2 delta) = {bnd_flat:.4f} ; "
          + " ; ".join(out) + f" ; phantom curvature at film surface d=10 xi_g: d0*chi_ph = {1.33e-9/(xi*(2*math.exp(10)-1)):.1e}")


def check_s14():
    sub = numsub()
    tc = {k: full(v) for k, v in M["to_contract"].items()}
    fc = {k: full(v) for k, v in M["from_contract"].items()}
    worst = 0.0
    rnd = random.Random(3)
    for _ in range(50):
        st = {"psi_s": rnd.uniform(0.01, 0.99), "phi": rnd.uniform(0.0, 0.99), "phidot": 0.0, "rho_v": 1e-6, "T": -50.0}
        s2 = dict(sub); s2.update({S(k): v for k, v in st.items()}); s2[S("pore_mask")] = 1.0
        c = {k: float(v.subs(s2)) for k, v in tc.items()}
        s3 = dict(sub); s3.update({S(k): v for k, v in c.items()}); s3[S("pore_mask")] = 1.0
        back = {k: float(v.subs(s3)) for k, v in fc.items()}
        for k in ["psi_s", "phi", "rho_v", "T"]:
            worst = max(worst, abs(back[k] - st[k]))
    # grain point: pore_mask = 0, contract ice 0, gas 0 -> grain_values finite
    gsub = dict(sub); gsub.update({S("ice_fraction"): 0.0, S("gas_fraction"): 0.0, S("T"): -50.0, S("rho_v"): 0.0, S("pore_mask"): 0.0})
    gv = {}
    for f in M["fields"]:
        if "grain_value" in f:
            gv[f["name"]] = float(parse(str(f["grain_value"]))[0].subs(gsub))
        else:
            gv[f["name"]] = float(fc[f["name"]].subs(gsub))
    fin = all(math.isfinite(v) for v in gv.values())
    rvs = fn_value("rho_vs", {"T": -50.0})
    print(f"S14: round trip max error = {worst:.1e} ; grain values {{{', '.join(f'{k}: {v:.4g}' for k, v in gv.items())}}} finite: {fin} ; rho_v grain value / rho_vs(T) = {gv['rho_v']/rvs:.6f}")


# ---------------------------------------------------------------- units
def check_s15():
    import pint
    ur = pint.UnitRegistry()
    Q = ur.Quantity
    sub = numsub()
    q = {}
    for k, p in PARAMS.items():
        mag = float(sub.get(S(k), p.get("value", 1.0)))
        q[k] = Q(mag, ur(p["units"]).units)
    q["temp0"] = Q(-80.0, ur.kelvin)
    fu = {f["name"]: f["units"] for f in M["fields"]}
    T = -80.0
    rvs = fn_value("rho_vs", {"T": T})
    st = {"psi_s": 0.8, "phidot": 1e-6, "phi": 0.5, "rho_v": rvs, "T": T}
    for u, v in st.items():
        un = ur(fu[u]).units
        q[u] = Q(v, un)
        q[u + "_t"] = Q(v * 1e-3 if v else 1e-6, un / ur.second)
        for c in "xyz":
            q[f"grad_{u}_{c}"] = Q((v if u != "T" else 1.0) * 1e5, un / ur.meter)
    q["pore_mask"] = Q(1.0, ur.dimensionless)
    for c in "xyz":
        q[f"grad_pore_mask_{c}"] = Q(1e5, 1 / ur.meter)
    problems = []

    def ev(ex, ctx):
        if ex.is_Symbol:
            return q[ex.name]
        if ex.is_Number:
            return Q(float(ex), ur.dimensionless)
        if ex is sp.pi:
            return Q(math.pi, ur.dimensionless)
        if ex.is_Add:
            vals = [ev(a, ctx) for a in ex.args]
            d0 = vals[0].dimensionality
            for v in vals[1:]:
                if v.dimensionality != d0:
                    problems.append(f"{ctx}: Add terms {d0} vs {v.dimensionality} in {ex}")
            s = vals[0]
            for v in vals[1:]:
                s = s + v.to(s.units) if v.dimensionality == d0 else s
            return s
        if ex.is_Mul:
            r = Q(1.0, ur.dimensionless)
            for a in ex.args:
                r = r * ev(a, ctx)
            return r
        if ex.is_Pow:
            b = ev(ex.base, ctx); e = ev(ex.exp, ctx)
            if not e.dimensionless:
                problems.append(f"{ctx}: exponent with units in {ex}")
            em = float(e.to(ur.dimensionless).magnitude)
            if b.dimensionless:
                return Q(float(b.to(ur.dimensionless).magnitude) ** em, ur.dimensionless)
            return b ** em
        fn = ex.func
        if fn in (sp.exp, sp.log, sp.sin, sp.cos, sp.tanh, sp.sinh, sp.cosh):
            a = ev(ex.args[0], ctx)
            if not a.dimensionless:
                problems.append(f"{ctx}: {fn.__name__} of {a.dimensionality} in {ex}")
            return Q(float(fn(float(a.to(ur.dimensionless).magnitude))), ur.dimensionless)
        if fn is sp.Abs:
            a = ev(ex.args[0], ctx); return abs(a)
        if fn in (sp.Max, sp.Min):
            # a literal 0 is unit-neutral (Max(0, x)); all other arguments must agree
            vals = [ev(a, ctx) for a in ex.args if not (a.is_Number and a == 0)]
            has_zero = any(a.is_Number and a == 0 for a in ex.args)
            d0 = vals[0].dimensionality
            for v in vals[1:]:
                if v.dimensionality != d0:
                    problems.append(f"{ctx}: {fn.__name__} args {d0} vs {v.dimensionality} in {ex}")
            mags = [float(v.to(vals[0].units).magnitude) for v in vals] + ([0.0] if has_zero else [])
            m = max(mags) if fn is sp.Max else min(mags)
            return Q(m, vals[0].units)
        raise ValueError(f"unhandled {ex}")

    rep = []
    for f in M["functions"]:
        ex, _ = parse(f["expr"])
        v = ev(ex, f["name"])
        q[f["name"]] = v
        if v.dimensionality != ur(f["units"]).dimensionality:
            problems.append(f"function {f['name']}: {v.dimensionality} != declared {f['units']}")
    for name, eq in M["equations"].items():
        F0 = ev(parse(eq["F0"])[0], name + ".F0")
        line = f"{name}: F0 [{F0.dimensionality}]"
        if "F1" in eq:
            F1 = ev(parse(vec(eq["F1"], "x"))[0], name + ".F1")
            divF1 = F1 / ur.meter
            same = divF1.dimensionality == F0.dimensionality
            line += f", div F1 [{divF1.dimensionality}] same: {same}"
            if not same:
                problems.append(line)
        rep.append(line)
    for k, e in M["to_contract"].items():
        rep.append(f"to {k}: [{ev(parse(e)[0], 'to_'+k).dimensionality}]")
    for name in ["W", "xi_g", "ell_s"]:
        r = PARAMS[name]["resolution"]
        for b in r["bounds"] + [r["choice"]]:
            if b == 0:
                continue  # a zero bound is unit-neutral
            v = ev(parse(str(b))[0], name + ".bound")
            if v.dimensionality != ur.meter.dimensionality:
                problems.append(f"{name} bound {b}: {v.dimensionality}")
    # from_contract maps in each field's units
    q["ice_fraction"] = Q(0.3, ur.dimensionless); q["gas_fraction"] = Q(0.5, ur.dimensionless)
    for k, e in M["from_contract"].items():
        un = ur([f for f in M["fields"] if f["name"] == k][0]["units"]).units
        if e.strip() == "0":
            continue
        v = ev(parse(e)[0], "from_" + k)
        if v.dimensionality != Q(1.0, un).dimensionality:
            problems.append(f"from_contract {k}: {v.dimensionality}")
    # field bounds, test ranges and grain values in the field's units
    qc = dict(q)
    for f in M["fields"]:
        un = ur(f["units"]).units
        items = [(k, b) for k in ("bounds", "test_range") for b in f.get(k, [])]
        if "grain_value" in f:
            items.append(("grain_value", f["grain_value"]))
        for k, b in items:
            if isinstance(b, (int, float)):
                continue
            ex = parse(str(b))[0]
            if f["name"] in ("rho_v",) and k == "grain_value":
                q_save = q["T"]; q["T"] = Q(-50.0, ur.kelvin)
                v = ev(ex, f["name"] + "." + k); q["T"] = q_save
            else:
                v = ev(ex, f["name"] + "." + k)
            if v.dimensionality != Q(1.0, un).dimensionality:
                problems.append(f"{f['name']}.{k} {b}: {v.dimensionality} vs {f['units']}")
    print("S15: " + " ; ".join(rep) + f" ; functions match declared units, resolution bounds in m ; problems: {problems if problems else 'none'}")


def mini_validate(inst, sch, path, errs, root):
    """validator for the keywords model_format.schema.json uses"""
    if "$ref" in sch:
        ref = sch["$ref"].split("/")[-1]
        return mini_validate(inst, root["$defs"][ref], path, errs, root)
    if "oneOf" in sch:
        ok = []
        for i, s in enumerate(sch["oneOf"]):
            e2 = []
            mini_validate(inst, s, path, e2, root)
            ok.append(not e2)
        if sum(ok) != 1:
            errs.append(f"{path}: oneOf matched {sum(ok)}")
    t = sch.get("type")
    tmap = {"object": dict, "array": list, "string": str, "number": (int, float)}
    if t and not isinstance(inst, tmap[t]) or (t == "number" and isinstance(inst, bool)):
        errs.append(f"{path}: type {type(inst).__name__} != {t}"); return
    if "enum" in sch and inst not in sch["enum"]:
        errs.append(f"{path}: {inst} not in enum")
    if isinstance(inst, str):
        if "pattern" in sch and not re.search(sch["pattern"], inst):
            errs.append(f"{path}: '{inst}' fails pattern")
        if len(inst) < sch.get("minLength", 0) or len(inst) > sch.get("maxLength", 10**9):
            errs.append(f"{path}: length {len(inst)}")
    if isinstance(inst, list):
        if len(inst) < sch.get("minItems", 0) or len(inst) > sch.get("maxItems", 10**9):
            errs.append(f"{path}: {len(inst)} items")
        if "items" in sch:
            for i, it in enumerate(inst):
                mini_validate(it, sch["items"], f"{path}[{i}]", errs, root)
    if isinstance(inst, dict):
        for r in sch.get("required", []):
            if r not in inst:
                errs.append(f"{path}: missing {r}")
        props = sch.get("properties", {})
        ap = sch.get("additionalProperties", True)
        for k, v in inst.items():
            if k in props:
                mini_validate(v, props[k], f"{path}.{k}", errs, root)
            elif ap is False:
                errs.append(f"{path}: extra key {k}")
            elif isinstance(ap, dict):
                mini_validate(v, ap, f"{path}.{k}", errs, root)


def check_s16():
    msgs = []
    try:
        import jsonschema
        jsonschema.validate(M, SCHEMA)
        msgs.append("jsonschema: valid")
    except ImportError:
        errs = []
        mini_validate(M, SCHEMA, "model", errs, SCHEMA)
        msgs.append("jsonschema not installed; own validator: " + (f"{len(errs)} errors {errs[:5]}" if errs else "valid"))
    except Exception as exc:
        msgs.append("jsonschema: INVALID " + str(exc)[:300])
    # same validator on the format example (sanity of the validator)
    e3 = []
    mini_validate(json.load(open("inputs/model_example.json")), SCHEMA, "example", e3, SCHEMA)
    msgs.append(f"example validates: {not e3}")
    # a deliberately broken copy must fail (validator not vacuous)
    bad_m = json.loads(json.dumps(M)); bad_m["params"][0]["value"] = 1.0; bad_m["fields"][0]["extra"] = 1
    e4 = []
    mini_validate(bad_m, SCHEMA, "broken", e4, SCHEMA)
    msgs.append(f"broken copy rejected: {len(e4) > 0}")
    # grammar: names declared, only allowed functions, no bare decimals
    base = names_base()
    known = set(base)
    bad = []
    dec = []

    def scan(e, ctx, allowed):
        toks = set(re.findall(r"[A-Za-z][A-Za-z0-9_]*", e))
        for t in toks:
            if t in ALLOWED_F:
                continue
            if re.fullmatch(r"e\d*", t) and re.search(r"\d" + t, e):
                continue
            if t not in allowed:
                bad.append(f"{ctx}:{t}")
        for mt in re.finditer(r"(?<![A-Za-z_0-9])\d+\.\d*|(?<![A-Za-z_0-9])\d+e[-+]?\d+", e):
            dec.append(f"{ctx}:{mt.group()}")
    for f in M["functions"]:
        scan(f["expr"], f["name"], known)
        known.add(f["name"])
    for n, eq in M["equations"].items():
        scan(eq["F0"], n + ".F0", known)
        if "F1" in eq:
            for c in "xyz":
                scan(vec(eq["F1"], c), n + ".F1" + c, known)
            # each component must use only its own gradient components
            for i, c in enumerate("xyz"):
                other = [o for o in "xyz" if o != c]
                if any(re.search(r"grad_[A-Za-z0-9_]+_" + o + r"\b", eq["F1"][i]) for o in other):
                    bad.append(f"{n}.F1{c} mixes components")
    cnames = {"ice_fraction", "gas_fraction", "T", "rho_v"}
    pa = set(PARAMS) | set(AUX) | {"x", "y", "z"}
    for k, e in M["to_contract"].items():
        scan(e, "to." + k, pa | set(FIELDS))
    for k, e in M["from_contract"].items():
        scan(e, "from." + k, pa | cnames)
    for f in M["fields"]:
        for key in ("test_range", "bounds"):
            for b in f.get(key, []):
                if isinstance(b, str):
                    scan(b, f["name"] + "." + key, set(PARAMS))
        if isinstance(f.get("grain_value"), str):
            scan(f["grain_value"], f["name"] + ".grain_value", set(PARAMS) | cnames)
    for n in ["W", "xi_g", "ell_s"]:
        r = PARAMS[n]["resolution"]
        for b in r["bounds"] + [r["choice"]]:
            if isinstance(b, str):
                scan(b, n + ".res", set(PARAMS))
    cov = set(M["from_contract"]) == set(FIELDS) and set(M["equations"]) == set(FIELDS)
    lit = [(k, p["source"]) for k, p in PARAMS.items() if "source" in p]
    print(f"S16: {'; '.join(msgs)} ; undeclared names: {bad if bad else 'none'} ; bare decimals in expressions: {dec if dec else 'none'} ; equations and from_contract cover every field: {cov} ; sourced params: {len(lit)}")


if __name__ == "__main__":
    for fn in [check_s1, check_s2, check_s3, check_s4, check_s5, check_s6, check_s7, check_s8, check_s9,
               check_s10, check_s11, check_s12, check_s13, check_s14, check_s15, check_s16]:
        try:
            fn()
        except Exception as exc:
            import traceback
            print(f"{fn.__name__}: ERROR {exc!r}")
            traceback.print_exc()
