"""Checks for S178 (model.json from S164 + S174 + S177)."""
import json, math, random, re
import numpy as np

M = json.load(open("model.json"))
S164 = json.load(open("inputs/S164_model.json"))
S107 = json.load(open("inputs/S107_model.json"))
NUM = dict(Min=min, Max=max, Abs=abs, sqrt=math.sqrt, exp=math.exp, log=math.log,
           cos=math.cos, sin=math.sin, tanh=math.tanh, pi=math.pi)
NAME_RE = re.compile(r"[A-Za-z][A-Za-z0-9_]*")
FUNCS = {"Min", "Max", "Abs", "sqrt", "exp", "log", "cos", "sin", "tanh", "sinh", "cosh", "pi"}


def param_env(model, extra=None):
    env = {}
    for p in model["params"]:
        if "value" in p:
            env[p["name"]] = p["value"]
    env.update(dict(temp0=-20.0, alpha_c=1e-2, theta=1.2, W=1.5e-7, xi_g=1.5e-7, ell_s=1.5e-7, R_gmin=2.5e-6))
    if extra:
        env.update(extra)
    return env


def evaluate(model, state, extra=None):
    env = param_env(model, extra)
    env.update(state)
    for f in model.get("functions", []):
        env[f["name"]] = eval(f["expr"], dict(NUM), env)
    out = {}
    for k, e in model["equations"].items():
        F1 = e.get("F1")
        if isinstance(F1, str):
            F1 = [F1.replace("_i", "_" + c) for c in "xyz"]
        out[k] = (eval(e["F0"], dict(NUM), env), [eval(s, dict(NUM), env) for s in F1])
    return out, env


def rand_state(pm=1.0, gpm=(0.0, 0.0, 0.0), phi=None, rho_scale=None, rng=random):
    T = 253.15 + rng.uniform(-0.5, 0.5)
    env = param_env(M)
    Tk = T
    Pvs = env["P_1"] * math.exp(env["k_p0"] / Tk + env["k_p1"] + env["k_p2"] * Tk + env["k_p3"] * Tk**2 + env["k_p4"] * Tk**3 + env["k_p5"] * math.log(Tk))
    rvs = env["m_w"] * Pvs / (env["k_B"] * Tk)
    s = dict(phi=rng.uniform(0.02, 0.98) if phi is None else phi,
             rho_v=rvs * (1 + (rho_scale if rho_scale is not None else rng.uniform(-3e-4, 3e-4))), T_K=T,
             pore_mask=pm, psi_s=pm, psi_s_t=0.0)
    for u, sc in [("phi", 1e6), ("rho_v", 1e-2), ("T_K", 1e3)]:
        s[u + "_t"] = rng.uniform(-1, 1) * 1e-3 * (1 if u != "rho_v" else 1e-6)
        for c in "xyz":
            s[f"grad_{u}_{c}"] = rng.uniform(-1, 1) * sc * (1 if u != "rho_v" else 1e-6)
    for i, c in enumerate("xyz"):
        s[f"grad_pore_mask_{c}"] = gpm[i]
        s[f"grad_psi_s_{c}"] = gpm[i]
    return s


def check_struct():
    """Names declared before use; every param and function used; expression alphabet."""
    declared = {"x", "y", "z", "t"}
    for f in M["fields"]:
        n = f["name"]; declared |= {n, n + "_t"} | {f"grad_{n}_{c}" for c in "xyz"}
    for a in M["aux"]:
        n = a["name"]; declared |= {n} | {f"grad_{n}_{c}" for c in "xyz"}
    pnames = [p["name"] for p in M["params"]]
    declared |= set(pnames)
    used = set()
    undeclared = []
    def scan(expr, decl):
        if not isinstance(expr, str):
            return
        for tok in NAME_RE.findall(re.sub(r"\d+\.?\d*e[-+]?\d+", "0", expr)):
            if tok in FUNCS:
                continue
            used.add(tok)
            if tok not in decl:
                undeclared.append(tok)
    for p in M["params"]:
        if "resolution" in p:
            for b in p["resolution"]["bounds"] + [p["resolution"]["choice"]]:
                scan(b, set(pnames))
    for f in M["functions"]:
        scan(f["expr"], declared)
        declared.add(f["name"])
    for e in M["equations"].values():
        scan(e["F0"], declared)
        for s in e["F1"]:
            scan(s, declared)
    for f in M["fields"]:
        for r in f["test_range"] + f.get("bounds", []):
            scan(r, set(pnames))
    cdecl = set(pnames) | {"phi", "rho_v", "T_K", "pore_mask"}
    for s in M["to_contract"].values():
        scan(s, cdecl)
    for s in M["from_contract"].values():
        scan(s, set(pnames) | {"ice_fraction", "gas_fraction", "T", "rho_v", "pore_mask"})
    unused_p = [p for p in pnames if p not in used]
    unused_f = [f["name"] for f in M["functions"] if f["name"] not in used]
    removed = [n for n in ["eps_g", "eps_gc", "eps_lo", "l_g", "L_s", "J_gx", "sig_g", "phi_e", "dphi_e", "lam_s", "kap", "a_r", "m_t", "e_t", "f_ice", "f_gas"] if n in pnames or n in [f["name"] for f in M["functions"]]]
    bad_chars = [s for s in [f["expr"] for f in M["functions"]] if re.search(r"[^A-Za-z0-9_+\-*/(). ,]", s)]
    try:
        import jsonschema
        jsonschema.validate(M, json.load(open("inputs/model_format.schema.json")))
        sch = "schema valid"
    except ImportError:
        sch = "jsonschema not installed"
    # oneOf by hand
    kinds = [sum(k in p for k in ("value", "from", "condition", "resolution")) for p in M["params"]]
    print("STRUCT:", sch, "; params with exactly one kind:", all(k == 1 for k in kinds),
          "; undeclared:", sorted(set(undeclared)), "; unused params:", unused_p, "; unused functions:", unused_f,
          "; removed names still present:", removed, "; bad chars:", len(bad_chars),
          "; from_contract keys:", sorted(M["from_contract"]), "; fields:", [f["name"] for f in M["fields"]])


def check_sources():
    """Every sourced value appears in the cited input step."""
    import os
    res = []
    for p in M["params"]:
        if "source" not in p:
            continue
        src = p["source"].split(":")[0]
        fn = f"inputs/{src}_answer.json"
        if not os.path.exists(fn):
            res.append((p["name"], src, "MISSING INPUT")); continue
        txt = open(fn).read()
        v = p["value"]
        forms = {repr(v), str(v), f"{v:g}", f"{v:.1e}", f"{v:e}"}
        m, e = f"{v:e}".split("e"); m = m.rstrip("0").rstrip("."); ex = int(e)
        forms |= {f"{m}e{ex}", f"{m}e-0{-ex}" if ex < 0 else f"{m}e{ex}", f"{m}\\\\times10^{{{ex}}}", f"10^{{{ex}}}" if m == "1" else "@@"}
        if v == int(v):
            forms.add(str(int(v)))
        if v < 1 and 1 / v == int(1 / v):
            forms.add(f"1/{int(1 / v)}")
        found = [f for f in forms if f in txt]
        res.append((p["name"], src, bool(found)))
    print("SOURCES:", [r for r in res if r[2] is not True], "; all found:", all(r[2] is True for r in res), "; n =", len(res))


def check_nograin():
    """pore_mask = 1: every F0 and F1 equals S164 and S107 (phi in (0,1), |lam_c U_s| < s_cap - delta_s)."""
    rng = random.Random(1)
    d164 = d107 = 0.0
    for _ in range(300):
        s = rand_state(rng=rng)
        a, envn = evaluate(M, s)
        b, _ = evaluate(S164, s)
        c, _ = evaluate(S107, s)
        assert abs(envn["x_s"]) < 0.495
        for k in a:
            for X, Y in [(b, "164"), (c, "107")]:
                r0 = abs(a[k][0] - X[k][0]) / (abs(X[k][0]) + 1e-300)
                r1 = max(abs(a[k][1][i] - X[k][1][i]) / (max(abs(v) for v in X[k][1]) + 1e-300) for i in range(3))
                if Y == "164":
                    d164 = max(d164, r0, r1)
                else:
                    d107 = max(d107, r0, r1)
    print(f"NOGRAIN: max relative difference of F0, F1 over 300 states: vs S164 {d164:.1e}, vs S107 {d107:.1e}")


def check_phi_flux():
    """phi F1 equals the S174 tensor form; equals S_g W^2 grad phi at S_g = 1; deep grain eps_d W^2 grad phi."""
    import sympy as sp
    W, ed, da, S = sp.symbols("W epsilon_d delta_a S_g", positive=True)
    g = sp.Matrix(sp.symbols("gx gy gz"))
    q = sp.Matrix(sp.symbols("px py pz"))
    I = sp.eye(3)
    P = g * g.T / (g.dot(g) + da**2 / W**2)
    K = W**2 * S * I + W**2 * (1 - S) * (P + ed * (I - P))
    target = K * q
    env = {"W": W, "epsilon_d": ed, "delta_a": da, "S_g": S}
    for i, c in enumerate("xyz"):
        env[f"grad_pore_mask_{c}"] = g[i]; env[f"grad_phi_{c}"] = q[i]
    fd = {f["name"]: f for f in M["functions"]}
    env["N_g"] = sp.sympify(fd["N_g"]["expr"], locals=env)
    env["gp_dot"] = sp.sympify(fd["gp_dot"]["expr"], locals=env)
    diffs = [sp.simplify(sp.sympify(fd[f"Kphi_{c}"]["expr"], locals=env) - target[i]) for i, c in enumerate("xyz")]
    pore = [sp.simplify(target[i].subs(S, 1) - W**2 * q[i]) for i in range(3)]
    deep = [sp.simplify(target[i].subs({S: 0, g[0]: 0, g[1]: 0, g[2]: 0}) - ed * W**2 * q[i]) for i in range(3)]
    print("PHI_FLUX: model - S174 K grad phi:", diffs, "; S_g=1 minus W^2 grad phi:", pore, "; deep grain minus eps_d W^2 grad phi:", deep)


def check_storage():
    """dm_dt and de_dt are exact time derivatives of m_t and e_t for every phi (FD in time), zero phi-part where S_g = 0."""
    rng = random.Random(2)
    worst_m = worst_e = 0.0
    for phi0 in [0.3, 0.9, 1.0 + 1e-6, 1.0 + 2.5e-6 + 1e-7, 1.0 + 5e-6, 1.0 + 1e-5, -0.01]:
        for S in [1.0, 0.6, 0.0]:
            s = rand_state(pm=S, phi=phi0, rng=rng)
            _, env = evaluate(M, s)
            def stored(ph, rv, T):
                st = dict(s, phi=ph, rho_v=rv, T_K=T)
                _, e2 = evaluate(M, st)
                m = e2["rho_i"] * e2["S_g"] * ph + rv * e2["A_v"]
                en = e2["C_v"] * (T - e2["T_0"]) + e2["L_sub"] * rv * e2["A_v"]
                return m, en
            dt = 1e-4
            pt, rt, Tt = 2e-6, 1e-9, 1e-3
            mp, ep = stored(s["phi"] + pt * dt, s["rho_v"] + rt * dt, s["T_K"] + Tt * dt)
            mm, em = stored(s["phi"] - pt * dt, s["rho_v"] - rt * dt, s["T_K"] - Tt * dt)
            s2 = dict(s, phi_t=pt, rho_v_t=rt, T_K_t=Tt)
            _, e2 = evaluate(M, s2)
            fdm = (mp - mm) / (2 * dt); fde = (ep - em) / (2 * dt)
            worst_m = max(worst_m, abs(fdm - e2["dm_dt"]) / (abs(fdm) + 1e-30))
            worst_e = max(worst_e, abs(fde - e2["de_dt"]) / (abs(fde) + 1e-30))
    s = rand_state(pm=0.0, rng=rng)
    s0 = dict(s, rho_v_t=0.0, T_K_t=0.0, phi_t=1.0)
    _, e0 = evaluate(M, s0)
    print(f"STORAGE: max rel |FD - dm_dt| {worst_m:.1e}, |FD - de_dt| {worst_e:.1e} (phi from -0.01 to 1+1e-5, S_g in 0, 0.6, 1); "
          f"at S_g=0 with only phi_t=1: dm_dt = {e0['dm_dt']}, de_dt = {e0['de_dt']}")


def check_gc():
    """g_c equals 1 - phi up to 1 + delta_a/4, dg_c is its derivative, a_s floor."""
    da = 1e-5
    def gc(p):
        v = p - 1 - da / 4
        return 1 - p + min(max(v, 0), da / 2) ** 2 / da + max(v - da / 2, 0)
    def dgc(p):
        v = p - 1 - da / 4
        return -1 + min(max(v, 0), da / 2) / (da / 2)
    ps = np.linspace(1 - 2e-5, 1 + 2e-5, 4001)
    err = max(abs((gc(p + 1e-9) - gc(p - 1e-9)) / 2e-9 - dgc(p)) for p in ps)
    eq = max(abs(gc(p) - (1 - p)) for p in np.linspace(-0.3, 1 + da / 4, 2001))
    amin = min(da + (1 - da) * gc(p) for p in np.linspace(0.9, 1.1, 20001))
    print(f"G_C: max |g_c - (1-phi)| on [-0.3, 1+da/4] {eq:.1e}; max |FD - dg_c| {err:.1e}; min a_s {amin:.6e} vs da(1+da)/2 {da*(1+da)/2:.6e}")


def sbar(x, s, d):
    return x - (max(x - s + d, 0) ** 2 - max(x - s - d, 0) ** 2) / (4 * d) + (max(-x - s + d, 0) ** 2 - max(-x - s - d, 0) ** 2) / (4 * d)


def check_sbar():
    """C1 smooth bound: properties and the largest change."""
    s = 0.5; d = s / 100
    xs = np.linspace(-1.5, 1.5, 300001)
    sb = np.array([sbar(x, s, d) for x in xs])
    clip = np.clip(xs, -s, s)
    ch = np.abs(sb - clip)
    inner = np.abs(xs) <= s - d; outer = np.abs(xs) >= s + d
    der = np.gradient(sb, xs)
    jump = np.max(np.abs(np.diff(der)))
    Q = lambda u: 1 + 1.9582 * u**2 - 7.5986 * u**4 + 24.7965 * u**6 - 34.8477 * u**8
    dQ = np.max(np.abs(Q(sb) - Q(clip)) / Q(clip))
    print(f"SBAR: delta_s = {d}; max change {ch.max():.6e} at x = {xs[ch.argmax()]:.4f} (delta_s/4 = {d/4:.6e}, /s_cap = {ch.max()/s:.4e}); "
          f"change on |x|<=s_cap-delta_s: {ch[inner].max():.1e}; on |x|>=s_cap+delta_s: {ch[outer].max():.1e}; "
          f"max |s_bar| {np.abs(sb).max():.6f}; min slope {der.min():.3e}, max slope {der.max():.6f}; largest slope step between samples {jump:.1e}; "
          f"max relative change of Q_s (hence tau_phi) {dQ:.2e}")


def check_sbar_design():
    """In the W design range |lam_c U_s| <= lam_c(T_off) U_imax, below s_cap - delta_s."""
    env = param_env(M)
    W = env["h_m"]
    d0 = env["gamma_iv"] * env["m_w"] / (env["rho_i"] * env["k_B"] * env["T_off"])
    lam = math.sqrt(2) * W / (6 * d0)
    x = lam * env["U_imax"]
    print(f"SBAR_DESIGN: lam_c(T_off) = {lam:.3f}; lam_c U_imax = {x:.4f}; s_cap - delta_s = {env['s_cap'] - env['s_cap']/100:.4f}; "
          f"unchanged: {x < env['s_cap'] - env['s_cap']/100}; |U_s| where change begins at T_off: {(env['s_cap']*0.99)/lam:.4e}")


def check_eps_c():
    """Bounds, margin and rule for epsilon_c (S177 S11-S13)."""
    da, eq = 1e-5, 0.05
    lo = da * (1 + da) / 2
    hi = lambda l: eq * l / (1 - eq * (1 - l))
    ell = 5 / 90
    gm = math.sqrt(lo * hi(ell))
    val = 10 ** math.floor(math.log10(gm))
    rb = lambda e, l: e / (l + e * (1 - l))
    Lmax = 5e-6 / (1e-4 / eq * (1 - eq) / (1 - 1e-4 / eq * 0 ) ) if False else None
    # largest L_s for which 1e-4 <= eps_hi with l_g = 5 um: solve hi(l) = 1e-4 for l
    l_star = 1e-4 * (1 - eq) / (eq - 1e-4 * eq)
    print(f"EPS_C: lo {lo:.4e}; hi(5/90) {hi(ell):.4e}; hi at 10,25,50,100 um: {[f'{hi(min(l/90,1)):.3e}' for l in (10,25,50,100)]}; "
          f"geo mean {gm:.4e} -> {val:g}; model value {[p['value'] for p in M['params'] if p['name']=='epsilon_c'][0]}; "
          f"margins {hi(ell)/1e-4:.1f} and {1e-4/lo:.1f}; leak r_b 5um {rb(1e-4, ell):.3e}, 50um {rb(1e-4, 50/90):.3e}; "
          f"L_s max with 5 um grains {5e-6/l_star*1e3:.2f} mm")


def check_contract():
    """Contract maps: sums, bounds, finiteness at pore_mask = 0, round trip."""
    env = param_env(M)
    ev = lambda e, d: eval(e, dict(NUM), dict(env, **d))
    worst_rt = 0.0; ok = True
    for pm in [0.0, 1e-7, 1e-6, 0.3, 0.999, 1.0]:
        for phi in [0.0, 0.2, 0.7, 1.0]:
            d = dict(phi=phi, pore_mask=pm, T_K=250.0, rho_v=1e-6)
            fi = ev(M["to_contract"]["ice_fraction"], d); fg = ev(M["to_contract"]["gas_fraction"], d)
            ok &= (0 <= fi <= 1) and (0 <= fg <= 1) and abs(fi + fg - min(max(pm, 0), 1)) < 1e-15
            back = ev(M["from_contract"]["phi"], dict(ice_fraction=fi, gas_fraction=fg, pore_mask=pm, T=-23.15, rho_v=1e-6))
            if pm >= 1e-6:
                worst_rt = max(worst_rt, abs(back - phi))
    g0 = [ev(M["from_contract"]["phi"], dict(ice_fraction=i, gas_fraction=0, pore_mask=0.0)) for i in (0.0, 1e-7, 0.5)]
    Tb = ev(M["from_contract"]["T_K"], dict(T=-20.0)); Tf = ev(M["to_contract"]["T"], dict(T_K=Tb))
    print(f"CONTRACT: fractions in [0,1] and f_ice+f_gas = S_g: {ok}; round-trip max |dphi| for S_g >= delta_w: {worst_rt:.1e}; "
          f"phi at pore_mask=0 for ice_fraction 0, 1e-7, 0.5: {g0}; T round trip: {Tf}")


def check_init_band():
    """1D quadratic B-spline wall: before init phi_h = P_m (=S_g), after phi_h = 1; stored ice rise S_g(1-S_g)."""
    from scipy.interpolate import BSpline
    h = 1.0; p = 2
    n = 12
    t = np.concatenate([[0, 0], np.arange(0, n + 1) * h, [n * h, n * h]])
    ctrl_pm = np.array([1.0] * 7 + [0.0] * 7)
    ctrl_phi0 = ctrl_pm.copy(); ctrl_phi1 = np.ones_like(ctrl_pm)
    xs = np.linspace(0, n * h, 120001)
    Pm = BSpline(t, ctrl_pm, p)(xs); ph0 = BSpline(t, ctrl_phi0, p)(xs); ph1 = BSpline(t, ctrl_phi1, p)(xs)
    S = np.clip(Pm, 0, 1)
    rise = S * ph1 - S * ph0
    print(f"INIT_BAND: max |phi_h(before) - S_g| {np.max(np.abs(ph0 - S)):.1e}; max |phi_h(after) - 1| {np.max(np.abs(ph1 - 1)):.1e}; "
          f"max rise {rise.max():.4f} (S_g(1-S_g) <= 1/4); integral of rise across the wall {float(np.sum((rise[1:] + rise[:-1]) / 2 * np.diff(xs))):.4f} h; "
          f"max |rise - S_g(1-S_g)| {np.max(np.abs(rise - S*(1-S))):.1e}")


def check_units():
    """pint: every function has its declared units; every term of every equation has one unit."""
    import pint
    u = pint.UnitRegistry()
    Q = u.Quantity
    def MAX(*a):
        q = [x if isinstance(x, pint.Quantity) else Q(x, "") for x in a]
        b = q[0].to_base_units().units
        for x in q[1:]:
            if x.magnitude != 0 and x.to_base_units().units != b:
                raise ValueError(f"Max/Min units {q}")
        return q[0] if q[0].magnitude != 0 else q[-1]
    def dl(f):
        def g(x):
            x = x if isinstance(x, pint.Quantity) else Q(x, "")
            return Q(f(x.to("").magnitude), "")
        return g
    def SQ(x):
        return x ** 0.5
    fns = dict(Min=MAX, Max=MAX, Abs=abs, sqrt=SQ, exp=dl(math.exp), log=dl(math.log), cos=dl(math.cos), pi=math.pi)
    env = {}
    for p in M["params"]:
        env[p["name"]] = Q(1.37, p["units"])
    for f in M["fields"]:
        n = f["name"]; env[n] = Q(1.11, f["units"]); env[n + "_t"] = Q(1.11, f["units"] + "/s")
        for c in "xyz":
            env[f"grad_{n}_{c}"] = Q(1.11, f["units"] + "/m")
    env["pore_mask"] = Q(0.5, "")
    for c in "xyz":
        env[f"grad_pore_mask_{c}"] = Q(1.3, "1/m")
    bad = []
    for f in M["functions"]:
        try:
            val = eval(f["expr"], dict(fns), env)
            val = val if isinstance(val, pint.Quantity) else Q(val, "")
            if val.to_base_units().units != Q(1, f["units"]).to_base_units().units:
                bad.append((f["name"], str(val.units), f["units"]))
            env[f["name"]] = Q(1.0, f["units"]) * (val.to(f["units"]).magnitude / max(abs(val.to(f["units"]).magnitude), 1e-300) if False else 1)
        except Exception as ex:
            bad.append((f["name"], repr(ex)))
            env[f["name"]] = Q(1.0, f["units"])
    eqs = {}
    for k, e in M["equations"].items():
        F0 = eval(e["F0"], dict(fns), env)
        F1 = [eval(s, dict(fns), env) for s in e["F1"]]
        u0 = F0.to_base_units().units
        u1 = {str((x / Q(1, "m")).to_base_units().units) for x in F1}
        eqs[k] = (str(u0), u1)
    print("UNITS: functions with wrong units:", bad, "; equations (F0, div F1):", eqs)


if __name__ == "__main__":
    for f in [check_struct, check_sources, check_nograin, check_phi_flux, check_storage, check_gc, check_sbar,
              check_sbar_design, check_eps_c, check_contract, check_init_band, check_units]:
        try:
            f()
        except Exception as ex:
            print(f.__name__, "FAILED:", repr(ex))
