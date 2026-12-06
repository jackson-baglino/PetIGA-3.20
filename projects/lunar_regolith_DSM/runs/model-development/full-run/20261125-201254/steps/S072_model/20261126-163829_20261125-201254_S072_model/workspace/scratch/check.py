"""Checks for S072 (model.json). Each check_sN tests one step of the answer."""
import json, math, re, random
import numpy as np

M = json.load(open("model.json"))
FIELDS = [f["name"] for f in M["fields"]]
PAR = {p["name"]: p for p in M["params"]}
FUN = M["functions"]

# ------------------------------------------------------------------ numeric evaluator
NUMF = {"Min": min, "Max": max, "Abs": abs, "sqrt": math.sqrt, "exp": math.exp, "log": math.log,
        "cos": math.cos, "sin": math.sin, "tanh": math.tanh, "sinh": math.sinh, "cosh": math.cosh, "pi": math.pi}

H_B = None


def param_values(temp0=-80.0, alpha_c=1e-3, theta=math.pi / 2, overrides=None):
    ns = dict(NUMF)
    ns.update({"temp0": temp0, "alpha_c": alpha_c, "theta": theta})
    for p in M["params"]:
        if "value" in p:
            ns[p["name"]] = float(p["value"])
    for p in M["params"]:
        if "resolution" in p:
            ns[p["name"]] = eval(p["resolution"]["choice"], {}, ns)
    if overrides:
        ns.update(overrides)
    return ns


def state_ns(ns, st, fun_over=None):
    """st: dict with fields, their _t, grad_*_x/y/z, pore_mask, grad_pore_mask_*."""
    n = dict(ns)
    n.update({"dphi": 0.0, "pore_mask": 1.0})
    for f in FIELDS + ["pore_mask"]:
        for c in "xyz":
            n.setdefault("grad_%s_%s" % (f, c), 0.0)
        n.setdefault(f + "_t", 0.0)
    n.update(st)
    for fn in FUN:
        if fun_over and fn["name"] in fun_over:
            n[fn["name"]] = fun_over[fn["name"]]
        else:
            n[fn["name"]] = eval(fn["expr"], {}, n)
    return n


def F1vec(expr, n):
    out = []
    for c in "xyz":
        e = re.sub(r"(grad_[A-Za-z0-9_]+?)_i\b", r"\1_" + c, expr)
        out.append(eval(e, {}, n))
    return out


def rand_state(rng, phi=None):
    st = {"psi_s": rng.uniform(0.55, 0.95), "dphi": rng.uniform(-1e-5, 1e-5), "phi": phi if phi is not None else rng.uniform(0.01, 0.99),
          "T": rng.uniform(-80.5, -79.5), "pore_mask": 1.0}
    return st


def rhovs_K(TK):
    b0, b1, b2, b3 = 9.550426, -5723.265, 3.53068, -0.00728332
    return 2.9915e-26 * math.exp(b0 + b1 / TK + b2 * math.log(TK) + b3 * TK) / (1.380649e-23 * TK)


# ------------------------------------------------------------------ S1 laws
def check_s1():
    out = []
    for TC, rv_ref, D_ref, Cg_ref in [(-80.0, 6.1483e-07, 1.1632e-05, 1907.9), (0.0, 4.8479e-03, 2.1780e-05, 1349.1)]:
        ns = param_values(temp0=TC)
        n = state_ns(ns, {"psi_s": 1.0, "dphi": 0.0, "phi": 0.5, "rho_v": 1e-6, "T": TC, "pore_mask": 1.0})
        out.append("T=%.2f K: rho_vs=%.4e (S050 %.4e) D_v=%.4e (S050 %.4e) C_g=%.1f (S050 %.1f) d_0=%.4e lam_c=%.2f tau_S041(a=1e-3)=%.3e s"
                   % (TC + 273.15, n["rho_vs"], rv_ref, n["D_v"], D_ref, n["C_g"], Cg_ref, n["d_0"], n["lam_c"], n["tau_S041"]))
    print("S1: " + " ; ".join(out))


# ------------------------------------------------------------------ S2 S_m product form, derivative, inverse
def check_s2():
    ns = param_values()
    m = ns["ell_s"] / ns["xi_g"]
    xs = np.linspace(-0.2, 1.2, 14001)
    maxd, maxdd = 0.0, 0.0
    for x in xs:
        n = state_ns(ns, {"psi_s": float(x), "phi": 0.5, "rho_v": 1e-6, "T": -80.0, "dphi": 0.0})
        sumf = 0.5 * (2 * min(max(x, 0), 0.5)) ** m - 0.5 * (2 - 2 * max(min(x, 1), 0.5)) ** m + 0.5
        maxd = max(maxd, abs(n["psi"] - sumf))
        hh = 1e-6
        if abs(x) > 2e-6 and abs(x - 0.5) > 2e-6 and abs(x - 1) > 2e-6:
            fd = (state_ns(ns, {"psi_s": float(x + hh), "phi": .5, "rho_v": 1e-6, "T": -80.0})["psi"]
                  - state_ns(ns, {"psi_s": float(x - hh), "phi": .5, "rho_v": 1e-6, "T": -80.0})["psi"]) / (2 * hh)
            maxdd = max(maxdd, abs(n["dpsi"] - fd))
    # round trip psi_s -> fractions -> psi_s via the contract maps
    errs = []
    for x in [0.1, 0.3, 0.5, 0.7, 0.9]:
        n = state_ns(ns, {"psi_s": x, "phi": 0.4, "rho_v": 1e-6, "T": -80.0})
        c = dict(ns)
        c["ice_fraction"] = eval(M["to_contract"]["ice_fraction"], {}, n)
        c["gas_fraction"] = eval(M["to_contract"]["gas_fraction"], {}, n)
        errs.append(abs(eval(M["from_contract"]["psi_s"], {}, c) - x))
    print("S2: m_sh = %.4f ; max|product - S050 sum form| = %.1e ; max|dpsi - finite difference| = %.1e ; psi_s round trip on 0.1..0.9: %.1e"
          % (m, maxd, maxdd, max(errs)))


# ------------------------------------------------------------------ S3 gas factor with rounded corners
def check_s3():
    ns = param_values()
    eta = ns["delta_a"] / 100
    da = ns["delta_a"]
    phis = np.concatenate([np.linspace(-0.1, 1.1, 2001), np.linspace(-3 * eta, 3 * eta, 601), 1 + np.linspace(-3 * eta, 3 * eta, 601)])
    maxdev, maxfd, mid = 0.0, 0.0, 0.0
    for ph in phis:
        n = state_ns(ns, {"psi_s": 1.0, "phi": float(ph), "rho_v": 1e-6, "T": -80.0})
        ag71 = da + (1 - da) * min(max(1 - ph, 0), 1)
        maxdev = max(maxdev, abs(n["a_g"] - ag71))
        if eta <= ph <= 1 - eta:
            mid = max(mid, abs(n["a_g"] - ag71))
        hh = eta * 1e-3
        if min(abs(ph - k) for k in (0.0, eta, 1 - eta, 1.0)) < 2 * hh:
            continue   # a kink of the ramp lies inside the difference stencil
        fd = (state_ns(ns, {"psi_s": 1.0, "phi": float(ph + hh), "rho_v": 1e-6, "T": -80.0})["a_g"]
              - state_ns(ns, {"psi_s": 1.0, "phi": float(ph - hh), "rho_v": 1e-6, "T": -80.0})["a_g"]) / (2 * hh)
        maxfd = max(maxfd, abs(fd - n["da_g"]))
    n0 = state_ns(ns, {"psi_s": 1.0, "phi": 0.0, "rho_v": 1e-6, "T": -80.0})
    n1 = state_ns(ns, {"psi_s": 1.0, "phi": 1.0, "rho_v": 1e-6, "T": -80.0})
    print("S3: eta_a = %.1e ; max|a_g - S071 a_g| = %.2e (eta_a/2 = %.1e, relative to delta_a %.3f) ; on [eta_a, 1-eta_a]: %.1e ; a_g(0) = %.10f, a_g(1) = %.4e ; max|da_g - FD| = %.1e"
          % (eta, maxdev, eta / 2, maxdev / da, mid, n0["a_g"], n1["a_g"], maxfd))


# ------------------------------------------------------------------ S4 floors: anti-trapping normal, wetting gradient, G_lim
def check_s4():
    ns = param_values()
    W = ns["W"]; xi = ns["xi_g"]; ls = ns["ell_s"]; m = ls / xi
    # planar travelling wave: phi_t proportional to Phi', weight of the normal error
    s = np.linspace(-20, 20, 400001)
    Phi = 1 / (1 + np.exp(np.sqrt(2) * s))
    g = np.sqrt(2) / W * Phi * (1 - Phi)
    en = 1 / (1000 * W)
    err_n = np.trapezoid(g * (1 - g / np.sqrt(g ** 2 + en ** 2)), s) / np.trapezoid(g, s)
    # flat wall: psi_s = 1/2 e^{d/ell_s} (d<0), 1 - 1/2 e^{-d/ell_s} (d>0)
    d = np.linspace(-40 * ls, 40 * ls, 800001)
    ps = np.where(d < 0, 0.5 * np.exp(d / ls), 1 - 0.5 * np.exp(-d / ls))
    gps = np.where(d < 0, 0.5 * np.exp(d / ls), 0.5 * np.exp(-d / ls)) / ls
    c_lo = np.clip(ps, 0, 0.5); c_hi = np.clip(ps, 0.5, 1)
    dS = m * (2 * c_lo) ** (m - 1) * (2 - 2 * c_hi) ** (m - 1)
    es = 1 / (1000 * ls)
    exact = np.trapezoid(dS * gps, d)
    reg = np.trapezoid(dS * np.sqrt(gps ** 2 + es ** 2), d)
    # G_lim at rho_v = 0 is finite
    n = state_ns(ns, {"psi_s": 1.0, "phi": 0.5, "rho_v": 0.0, "T": -80.0, "dphi": 1e-6})
    print("S4: anti-trapping flux error from the |grad phi| floor (planar wave) = %.2e ; wetting: int|grad psi| exact %.6f, with floor %.6f, rel. excess %.1e ; G_lim(rho_v=0, dphi=1e-6) = %.3e 1/s (finite)"
          % (err_n, exact, reg, reg / exact - 1, n["G_lim"]))


# ------------------------------------------------------------------ S5 resolution lengths and budget
def check_s5():
    ns = param_values()
    h = ns["W"]
    Lx, Ly = ns["L_x"], ns["L_y"]
    nodes_exact = 5 * (Lx / h + 3) * (Ly / h + 3)
    nx, ny = math.ceil(Lx / h - 1e-9), math.ceil(Ly / h - 1e-9)
    unk = 5 * (nx + 2) * (ny + 2)
    old = 5 * (math.ceil(Lx / 1.6518e-7) + 2) * (math.ceil(Ly / 1.6518e-7) + 2)
    eplx = [p for p in M["params"] if p["name"] == "xi_g"][0]["resolution"]["elements_per_length"]
    epls = [p for p in M["params"] if p["name"] == "ell_s"][0]["resolution"]["elements_per_length"]
    cons = max(abs(ns["xi_g"] / eplx - h), abs(ns["ell_s"] / epls - h)) / h
    worst = {}
    for th_deg in np.linspace(20, 160, 141):
        for a in [1e-4, 1e-3, 1.0]:
            for T in [-80.0, -40.0, 0.0]:
                n = param_values(temp0=T, alpha_c=a, theta=math.radians(th_deg))
                for p in M["params"]:
                    if "resolution" in p:
                        lo = eval(p["resolution"]["bounds"][0], {}, n); hi = eval(p["resolution"]["bounds"][1], {}, n)
                        v = n[p["name"]]
                        marg = min((v - lo) / v, (hi - v) / v)
                        if p["name"] not in worst or marg < worst[p["name"]][0]:
                            worst[p["name"]] = (marg, th_deg, lo, hi)
    parts = ["%s=%.5e m [%.3e, %.3e] min margin %.4f at %.0f deg" % (k, ns[k], v[2], v[3], v[0], v[1]) for k, v in worst.items()]
    print("S5: h_b = %.5e m ; elements %d x %d, unknowns %d <= 800000: %s (S048 h = 0.16518 um with whole elements: %d) ; mesh spacing consistency %.1e ; %s"
          % (h, nx, ny, unk, unk <= 800000, old, cons, " ; ".join(parts)))


# ------------------------------------------------------------------ independent S050/S071 residuals
def ref_terms(n, st):
    """S050 R_phi, S071 R_m, R_e written from their LaTeX, with floors off (pure |grad|)."""
    m = n["ell_s"] / n["xi_g"]
    ps = st["psi_s"]
    psi = 0.5 * (2 * min(max(ps, 0), .5)) ** m - 0.5 * (2 - 2 * max(min(ps, 1), .5)) ** m + 0.5
    w = n["delta_w"] + (1 - n["delta_w"]) * psi
    ph, rv, T, TK = st["phi"], st["rho_v"], st["T"], st["T"] + 273.15
    ag = n["delta_a"] + (1 - n["delta_a"]) * min(max(1 - ph, 0), 1)
    rvs = rhovs_K(TK)
    Dv = 2.178e-5 * (TK / 273.15) ** 1.81
    d0 = 0.109 * 2.9915e-26 / (919 * 1.380649e-23 * TK)
    lam = math.sqrt(2) * n["W"] / (6 * d0)
    beta = math.sqrt(2 * math.pi * 2.9915e-26 / (1.380649e-23 * TK)) / n["alpha_c"]
    tau41 = n["W"] ** 2 * 919 * 1.380649e-23 * TK / (rvs * 0.109 * 2.9915e-26) * (919 * beta + 0.5539003 * (919 - rvs) * n["W"] / Dv)
    U = rv / rvs - 1
    sb = min(max(lam * U, -.5), .5)
    Q = 1 + 1.9582 * sb ** 2 - 7.5986 * sb ** 4 + 24.7965 * sb ** 6 - 34.8477 * sb ** 8
    tau = tau41 / Q
    sig = min(1, rv / (1e-3 * rvs))
    G = max(0, 1e-3 * rvs / rv - 1) * max(st["dphi"], 0)
    gphi = np.array([st["grad_phi_x"], st["grad_phi_y"], 0.0])
    gps = np.array([st["grad_psi_s_x"], st["grad_psi_s_y"], 0.0])
    # S050 S12 / S049 S7: S_m' = m (2 psi_s)^(m-1) below 1/2, m (2 - 2 psi_s)^(m-1) above
    dS = m * (2 * ps) ** (m - 1) if ps <= 0.5 else m * (2 - 2 * ps) ** (m - 1)
    ngpsi = dS * np.linalg.norm(gps)
    fpv = 2 * ph * (1 - ph) * (1 - 2 * ph); gpv = 30 * ph ** 2 * (1 - ph) ** 2
    Rphi_F0 = w * tau * (st["dphi"] + G) + psi * fpv - psi * lam * gpv * U - math.sqrt(2) * n["W"] * math.cos(n["theta"]) * ph * (1 - ph) * ngpsi
    Rphi_F1 = psi * n["W"] ** 2 * gphi
    grv = np.array([st["grad_rho_v_x"], st["grad_rho_v_y"], 0.0]); gT = np.array([st["grad_T_x"], st["grad_T_y"], 0.0])
    J = -Dv * ag / TK * (grv * TK + rv * gT) + sig * (1 / math.sqrt(2)) * n["W"] * (919 - rv) * st["dphi"] * gphi / np.linalg.norm(gphi)
    Fm = psi * J
    # storage rates by the chain rule of S071 S11 (a_g' = -(1 - delta_a) inside (0,1))
    Sm_rate = w * ((919 - (1 - n["delta_a"]) * rv) * st["phi_t"] + ag * st["rho_v_t"])
    Cg = 101325 * 0.0289644 * 1044 / (6.02214076e23 * 1.380649e-23 * (n["temp0"] + 273.15))
    C = w * ph * 919 * 1960 + w * (1 - ph) * Cg + (1 - w) * 2900 * 840
    k = w * ph * 2.29 + w * (1 - ph) * 0.02 + (1 - w) * 1.7
    Se_rate = C * st["T_t"] + (T - n["temp0"]) * w * (919 * 1960 - Cg) * st["phi_t"] + 2.83e6 * w * (-(1 - n["delta_a"]) * rv * st["phi_t"] + ag * st["rho_v_t"])
    Fe = -k * gT + 2.83e6 * psi * J
    return Rphi_F0, Rphi_F1, -Sm_rate, Fm, -Se_rate, Fe


def check_s6():
    rng = random.Random(7)
    worst = {}
    for i in range(400):
        TC = rng.choice([-80.0, -40.0, 0.0])
        ns = param_values(temp0=TC, alpha_c=rng.choice([1e-4, 1e-3, 1.0]), theta=math.radians(rng.uniform(20, 160)))
        st = rand_state(rng)
        st["T"] = TC + rng.uniform(-0.5, 0.5)
        TK = st["T"] + 273.15
        st["rho_v"] = rhovs_K(TK) * rng.uniform(0.98, 1.02) if i % 4 else rhovs_K(TK) * rng.uniform(1e-5, 2e-3)
        for f in ["phi", "psi_s", "rho_v", "T"]:
            sc = {"phi": 1 / ns["W"], "psi_s": 1 / ns["ell_s"], "rho_v": st["rho_v"] / 1e-5, "T": 1e4}[f]
            st["grad_%s_x" % f] = rng.uniform(-1, 1) * sc
            st["grad_%s_y" % f] = rng.uniform(-1, 1) * sc
        st["phi_t"] = rng.uniform(-1e-4, 1e-4); st["rho_v_t"] = rng.uniform(-1e-9, 1e-9); st["T_t"] = rng.uniform(-1e-3, 1e-3)
        n = state_ns(ns, st, fun_over=None)
        # floors off for the comparison: recompute with g_n = g_s = 0
        n0 = state_ns(ns, st, fun_over={"g_n": 0.0, "g_s": 0.0})
        ref = ref_terms(n0, st)
        got = (eval(M["equations"]["phi"]["F0"], {}, n0), np.array(F1vec(M["equations"]["phi"]["F1"], n0)),
               eval(M["equations"]["rho_v"]["F0"], {}, n0), np.array(F1vec(M["equations"]["rho_v"]["F1"], n0)),
               eval(M["equations"]["T"]["F0"], {}, n0), np.array(F1vec(M["equations"]["T"]["F1"], n0)))
        names = ["R_phi F0", "R_phi F1", "R_m F0", "R_m F1", "R_e F0", "R_e F1"]
        for nm, a, b in zip(names, got, ref):
            a = np.atleast_1d(a); b = np.atleast_1d(b)
            rel = np.max(np.abs(a - b)) / max(np.max(np.abs(b)), 1e-300)
            worst[nm] = max(worst.get(nm, 0), rel)
    print("S6: max relative difference model.json vs S050 R_phi / S071 R_m, R_e (floors off, 400 random states, phi in (0.01,0.99)): "
          + ", ".join("%s %.1e" % kv for kv in worst.items()))


# ------------------------------------------------------------------ S7 storage rates are exact time derivatives; R_e - L R_m
def check_s7():
    rng = random.Random(3)
    ns = param_values(temp0=-40.0)
    eta = ns["delta_a"] / 100
    wm, we, wid = 0.0, 0.0, 0.0
    for i in range(300):
        ph = rng.choice([rng.uniform(-0.05, 1.05), rng.uniform(-2 * eta, 2 * eta), 1 + rng.uniform(-2 * eta, 2 * eta)])
        st = {"psi_s": rng.uniform(0.3, 1.0), "phi": ph, "rho_v": rng.uniform(1e-5, 2e-4), "T": rng.uniform(-40.5, -39.5), "dphi": 0.0}
        rates = {"phi_t": rng.uniform(-1, 1), "rho_v_t": rng.uniform(-1e-4, 1e-4), "T_t": rng.uniform(-1, 1)}
        def stor(dt):
            s2 = dict(st); s2["phi"] += dt * rates["phi_t"]; s2["rho_v"] += dt * rates["rho_v_t"]; s2["T"] += dt * rates["T_t"]
            n = state_ns(ns, s2)
            Sm = n["w"] * (ns["rho_i"] * s2["phi"] + n["a_g"] * s2["rho_v"])
            Se = n["C_vol"] * (s2["T"] - ns["temp0"]) + ns["L_sub"] * n["w"] * n["a_g"] * s2["rho_v"]
            return Sm, Se
        # step so that phi moves by eta_a/100: inside one smooth piece of a_g, where the
        # storage is quadratic in dt and the central difference is exact up to round-off
        dt = (eta / 100) / abs(rates["phi_t"])
        (m1, e1), (m0, e0) = stor(dt), stor(-dt)
        st.update(rates)
        n = state_ns(ns, st)
        F0m = eval(M["equations"]["rho_v"]["F0"], {}, n)
        F0e = eval(M["equations"]["T"]["F0"], {}, n)
        # scale: sum of the magnitudes of the rate terms; round-off floor of the difference
        sc_m = n["w"] * (ns["rho_i"] * abs(rates["phi_t"]) + abs(n["da_g"] * st["rho_v"] * rates["phi_t"]) + n["a_g"] * abs(rates["rho_v_t"]))
        sc_e = (n["C_vol"] * abs(rates["T_t"]) + abs((st["T"] - ns["temp0"]) * n["w"] * (ns["rho_i"] * ns["c_i"] - n["C_g"]) * rates["phi_t"])
                + ns["L_sub"] * sc_m)
        wm = max(wm, abs(F0m + (m1 - m0) / (2 * dt)) / sc_m)
        we = max(we, abs(F0e + (e1 - e0) / (2 * dt)) / sc_e)
        # R_e - L_sub R_m = -d_t[C(T-T0)] + L rho_i d_t(w phi) + flux part: check the storage parts
        Cpart = n["C_vol"] * n["T_t"] + (n["T"] - ns["temp0"]) * n["w"] * (ns["rho_i"] * ns["c_i"] - n["C_g"]) * n["phi_t"]
        wid = max(wid, abs((F0e - ns["L_sub"] * F0m) - (-Cpart + ns["L_sub"] * ns["rho_i"] * n["w"] * n["phi_t"])) / abs(ns["L_sub"] * F0m + 1e-300))
    # flux identity
    st = {"psi_s": 0.8, "phi": 0.3, "rho_v": 1e-4, "T": -40.0, "dphi": 1e-6, "grad_phi_x": 1e5, "grad_rho_v_x": 3.0, "grad_T_x": 50.0}
    n = state_ns(ns, st)
    Fm = F1vec(M["equations"]["rho_v"]["F1"], n); Fe = F1vec(M["equations"]["T"]["F1"], n)
    fid = abs(Fe[0] - ns["L_sub"] * Fm[0] - (-n["k_th"] * st["grad_T_x"])) / abs(Fe[0])
    print("S7: F0_m + d_t S_m (incl. corner bands): max rel %.1e ; F0_e + d_t E: %.1e ; storage of R_e - L_sub R_m minus [-d_t(C(T-T_0)) + L_sub rho_i w phi_t]: %.1e ; F1_e - L_sub F1_m + k grad T: %.1e"
          % (wm, we, wid, fid))


# ------------------------------------------------------------------ S8 units (pint)
def check_s8():
    import pint
    u = pint.UnitRegistry()
    Q = u.Quantity
    def dimless(x):
        if isinstance(x, pint.Quantity):
            return x.to("dimensionless").magnitude
        return x
    def mn(a, b):
        if isinstance(a, pint.Quantity) and isinstance(b, pint.Quantity):
            b.to(a.units)
        elif isinstance(a, pint.Quantity) or isinstance(b, pint.Quantity):
            q, c = (a, b) if isinstance(a, pint.Quantity) else (b, a)
            if c != 0:          # a bare 0 carries any unit; any other bare number must meet a dimensionless quantity
                q.to("dimensionless")
            return q
        return a
    PF = {"Min": mn, "Max": mn, "Abs": lambda a: a, "sqrt": lambda a: a ** 0.5,
          "exp": lambda a: Q(math.exp(dimless(a)), ""), "log": lambda a: Q(math.log(abs(dimless(a)) + 1), ""),
          "cos": lambda a: Q(math.cos(dimless(a)), ""), "sin": lambda a: Q(math.sin(dimless(a)), ""), "pi": math.pi}
    ns = dict(PF)
    for p in M["params"]:
        ns[p["name"]] = Q(0.5, p["units"])   # 0.5, not 1, so that no (1 - x) factor vanishes
    fu = {f["name"]: f["units"] for f in M["fields"]}
    for f, un in fu.items():
        ns[f] = Q(1.0, un); ns[f + "_t"] = Q(1.0, un) / u.s
        for c in "xyz":
            ns["grad_%s_%s" % (f, c)] = Q(1.0, un) / u.m
    ns["pore_mask"] = Q(1.0, "");
    for c in "xyz":
        ns["grad_pore_mask_" + c] = Q(1.0, "1/m")
    bad = []
    def powfix(expr):
        return expr
    for fn in FUN:
        try:
            v = eval(fn["expr"], {}, ns)
            if not isinstance(v, pint.Quantity):
                v = Q(v, "")
            v.to(fn["units"])
            ns[fn["name"]] = Q(1.0, fn["units"])
        except Exception as ex:
            bad.append("%s: %s" % (fn["name"], ex)); ns[fn["name"]] = Q(1.0, fn["units"])
    res = []
    for f, eq in M["equations"].items():
        # split F0 into top-level additive terms
        e0 = eq["F0"].strip()
        if e0.startswith("-(") and e0.endswith(")"):
            e0 = e0[2:-1]
        terms = split_terms(e0)
        units0 = set()
        for t in terms:
            v = eval(t, {}, ns)
            v = v if isinstance(v, pint.Quantity) else Q(v, "")
            units0.add(str(v.to_base_units().units))
        if "F1" in eq:
            e1 = re.sub(r"(grad_[A-Za-z0-9_]+?)_i\b", r"\1_x", eq["F1"])
            t1 = split_terms(e1)
            u1 = set()
            for t in t1:
                v = eval(t, {}, ns)
                v = v if isinstance(v, pint.Quantity) else Q(v, "")
                u1.add(str((v / u.m).to_base_units().units))
        else:
            u1 = set()
        res.append("%s: F0 terms %s ; div F1 terms %s ; consistent %s" % (f, sorted(units0), sorted(u1), len(units0 | u1) == 1))
    # to_contract
    tc = []
    for k, e in M["to_contract"].items():
        v = eval(e, {}, ns); v = v if isinstance(v, pint.Quantity) else Q(v, "")
        tc.append("%s [%s]" % (k, v.units))
    print("S8: functions with unit errors: %s ; %s ; contract: %s" % (bad, " | ".join(res), ", ".join(tc)))


def split_terms(expr):
    """Split an expression at top-level + and - (not inside parentheses, not exponent signs)."""
    terms, depth, cur = [], 0, ""
    i = 0
    while i < len(expr):
        ch = expr[i]
        if ch == "(":
            depth += 1
        elif ch == ")":
            depth -= 1
        if depth == 0 and ch in "+-" and cur.strip() and not cur.rstrip().endswith(("*", "/", "e", "(")):
            terms.append(cur); cur = ch if ch == "-" else ""
        else:
            cur += ch
        i += 1
    terms.append(cur)
    return [t for t in terms if t.strip() and t.strip() != "-"]


# ------------------------------------------------------------------ S9 contract round trip and grains
def check_s9():
    ns = param_values()
    rng = random.Random(11)
    err = {"psi_s": 0, "phi": 0, "rho_v": 0, "T": 0, "frac": 0}
    for i in range(500):
        st = {"psi_s": rng.uniform(0.1, 0.9), "phi": rng.uniform(0, 1), "rho_v": rng.uniform(1e-7, 1e-6), "T": rng.uniform(-81, -79), "dphi": 0.0, "pore_mask": 1.0}
        n = state_ns(ns, st)
        c = dict(ns); c["pore_mask"] = 1.0
        for k, e in M["to_contract"].items():
            c[k] = eval(e, {}, n)
        fi, fg = c["ice_fraction"], c["gas_fraction"]
        if not (0 <= fi <= 1 and 0 <= fg <= 1 and fi + fg <= 1):
            err["frac"] += 1
        for f in ["psi_s", "phi", "rho_v", "T"]:
            back = eval(M["from_contract"][f], {}, c)
            err[f] = max(err[f], abs(back - st[f]) / max(abs(st[f]), 1e-12))
    # grain points: contract fractions 0 (or anything), pore_mask = 0
    gv = []
    for fi, fg in [(0.0, 0.0), (0.0, 1e-9), (0.3, 0.0)]:
        c = dict(ns); c.update({"ice_fraction": fi, "gas_fraction": fg, "T": -80.0, "rho_v": 0.0, "pore_mask": 0.0})
        vals = {}
        for f in M["fields"]:
            vals[f["name"]] = eval(f.get("grain_value", M["from_contract"][f["name"]]), {}, c) if "grain_value" in f else None
            vals[f["name"] + "_map"] = eval(M["from_contract"][f["name"]], {}, c)
        gv.append(all(math.isfinite(v) for v in vals.values() if v is not None))
    # fractions at a pure grain state of the model (psi_s = 0)
    n = state_ns(ns, {"psi_s": 0.0, "phi": 0.0, "rho_v": 1e-7, "T": -80.0, "dphi": 0.0})
    fi = eval(M["to_contract"]["ice_fraction"], {}, n); fg = eval(M["to_contract"]["gas_fraction"], {}, n)
    print("S9: round trip max rel errors psi_s %.1e, phi %.1e, rho_v %.1e, T %.1e ; fractions out of range: %d of 500 ; grain maps finite: %s ; grain state f_i = %.1e, f_g = %.1e (= delta_w)"
          % (err["psi_s"], err["phi"], err["rho_v"], err["T"], err["frac"], gv, fi, fg))


def validate(x, s, root, path="$"):
    """Minimal JSON-schema validator for the keywords used by model_format.schema.json."""
    if "$ref" in s:
        ref = s["$ref"].split("/")[1:]
        t = root
        for k in ref:
            t = t[k]
        return validate(x, t, root, path)
    if "oneOf" in s:
        hits = [validate(x, o, root, path) is True for o in s["oneOf"]]
        if sum(hits) != 1:
            return "%s: oneOf matched %d" % (path, sum(hits))
    if "enum" in s and x not in s["enum"]:
        return "%s: not in enum" % path
    t = s.get("type")
    if isinstance(x, dict):
        for r in s.get("required", []):
            if r not in x:
                return "%s: missing %s" % (path, r)
    if t == "object":
        if not isinstance(x, dict):
            return "%s: not object" % path
        props = s.get("properties", {})
        for k, v in x.items():
            if k in props:
                r = validate(v, props[k], root, path + "." + k)
                if r is not True:
                    return r
            elif s.get("additionalProperties") is False:
                return "%s: extra key %s" % (path, k)
            elif isinstance(s.get("additionalProperties"), dict):
                r = validate(v, s["additionalProperties"], root, path + "." + k)
                if r is not True:
                    return r
    elif t == "array":
        if not isinstance(x, list):
            return "%s: not array" % path
        if len(x) < s.get("minItems", 0) or len(x) > s.get("maxItems", 10 ** 9):
            return "%s: bad length" % path
        if "items" in s:
            for i, v in enumerate(x):
                r = validate(v, s["items"], root, "%s[%d]" % (path, i))
                if r is not True:
                    return r
    elif t == "string":
        if not isinstance(x, str):
            return "%s: not string" % path
        if len(x) < s.get("minLength", 0) or len(x) > s.get("maxLength", 10 ** 9):
            return "%s: bad string length" % path
        if "pattern" in s and not re.search(s["pattern"], x):
            return "%s: pattern" % path
    elif t == "number":
        if not isinstance(x, (int, float)) or isinstance(x, bool):
            return "%s: not number" % path
    return True


# ------------------------------------------------------------------ S10 format: schema, names, numbers, sources
def check_s10():
    import sympy
    schema = json.load(open("inputs/model_format.schema.json"))
    ok, msg = validate(M, schema, schema), ""
    if ok is not True:
        msg = str(ok)[:400]; ok = False
    declared = set(FIELDS) | {f + "_t" for f in FIELDS} | {"pore_mask", "x", "y", "z", "t"}
    for f in FIELDS + ["pore_mask"]:
        for c in "xyzi":
            declared.add("grad_%s_%s" % (f, c))
    declared |= set(PAR)
    funcs = {"exp", "log", "sqrt", "tanh", "sinh", "cosh", "sin", "cos", "Abs", "Max", "Min", "pi"}
    exprs = []
    for fn in FUN:
        exprs.append(("function " + fn["name"], fn["expr"], declared)); declared = declared | {fn["name"]}
    allnames = declared
    for f, eq in M["equations"].items():
        for k, v in eq.items():
            if k != "description":
                exprs.append(("eq %s %s" % (f, k), v, allnames))
    contract = {"ice_fraction", "gas_fraction", "T", "rho_v"}
    pnames = set(PAR) | {"pore_mask", "x", "y", "z"}
    for k, v in M["to_contract"].items():
        exprs.append(("to " + k, v, set(FIELDS) | pnames))
    for k, v in M["from_contract"].items():
        exprs.append(("from " + k, v, contract | pnames))
    for fd in M["fields"]:
        for k in ["test_range", "bounds"]:
            for v in fd.get(k, []):
                if isinstance(v, str):
                    exprs.append(("field %s %s" % (fd["name"], k), v, set(PAR)))
        if "grain_value" in fd:
            exprs.append(("grain %s" % fd["name"], fd["grain_value"], contract | set(PAR)))
    for p in M["params"]:
        if "resolution" in p:
            r = p["resolution"]
            for v in r["bounds"] + [r["choice"]]:
                if isinstance(v, str):
                    exprs.append(("resolution " + p["name"], v, set(PAR)))
    undeclared, decimals, bare_e = [], [], []
    for where, e, allowed in exprs:
        for nm in re.findall(r"[A-Za-z_][A-Za-z0-9_]*", e):
            if nm not in allowed and nm not in funcs:
                undeclared.append((where, nm))
        if re.search(r"(?<![A-Za-z_0-9])\d+\.\d*|\d+[eE][-+]?\d+", e):
            decimals.append(where)
        if re.search(r"(?<![A-Za-z_0-9])e(?![A-Za-z_0-9])", e):
            bare_e.append(where)
        sympy.sympify(re.sub(r"\b(Min|Max|Abs)\b", lambda mm: mm.group(1), e), locals={nm: sympy.Symbol(nm) for nm in re.findall(r"[A-Za-z_][A-Za-z0-9_]*", e) if nm not in funcs})
    names = [p["name"] for p in M["params"]] + [f["name"] for f in FUN] + FIELDS
    reserved = [nm for nm in names if nm in dir(sympy) or nm in ("E", "I", "N", "O", "S", "Q", "e")]
    declared_kinks = [nm for nm in names if nm in ("Min", "Max", "Abs")]
    srcs = sorted({p["source"] for p in M["params"] if "source" in p})
    dup = len(names) != len(set(names))
    print("S10: schema valid %s %s ; expressions %d ; undeclared %s ; bare decimals %s ; bare e %s ; reserved names %s ; Min/Max/Abs declared %s ; duplicate names %s ; sources %s"
          % (ok, msg, len(exprs), undeclared[:5], decimals[:5], bare_e, reserved, declared_kinks, dup, srcs))


# ------------------------------------------------------------------ S11 known limits
def check_s11():
    out = []
    ns = param_values(temp0=0.0, alpha_c=1e-4)
    n = state_ns(ns, {"psi_s": 1.0, "phi": 0.5, "rho_v": 1e-3, "T": 0.0})
    out.append("delta_a bounds [%.3e, %.3e] (S071: 3.3e-7, 2.37e-5), r_leak worst (273.15 K, 1e-4) = %.3e" % (n["delta_a_lo"], n["delta_a_hi"], n["r_leak"]))
    for a in [1e-4, 1e-3]:
        ns2 = param_values(temp0=0.0, alpha_c=a)
        n2 = state_ns(ns2, {"psi_s": 1.0, "phi": 0.5, "rho_v": 1e-3, "T": 0.0})
        lk = n2["ell_k"]; W = ns2["W"]; da = ns2["delta_a"]; lnd = math.log(1 / da)
        lpmin = (2 * lk * da + 0.01 * math.sqrt(2) * W * lnd) / (0.01 - da)
        out.append("thinnest ice with <=1%% leak at alpha_c=%g: %.2f um" % (a, lpmin * 1e6))
    for TC in [-80.0, -70.0, -40.0, 0.0]:
        ns3 = param_values(temp0=TC)
        n3 = state_ns(ns3, {"psi_s": 1.0, "phi": 0.5, "rho_v": 1e-3, "T": TC})
        out.append("ro_excess(%.2f K) = %.3g" % (TC + 273.15, n3["ro_excess"]))
    ns4 = param_values()
    n4 = state_ns(ns4, {"psi_s": 1.0, "phi": 0.5, "rho_v": 1e-6, "T": -80.0})
    out.append("loss per area %.3e m, %.2f%% of 5 um layer" % (n4["loss_area"], 100 * n4["loss_area"] / 5e-6))
    out.append("tau_acc %.3e s, tau_ro %.3e s, tau_m %.3e s, f_s %.3f, eps_rho(193 K) %.3e, f_th %.4f, eta_ceil %.2e"
               % (n4["tau_acc"], n4["tau_ro"], n4["tau_m"], n4["f_s"], n4["eps_rho"], n4["f_th"], n4["eta_ceil"]))
    for TC in [-80.0, 0.0]:
        ns5 = param_values(temp0=TC, alpha_c=1e-3)
        n5 = state_ns(ns5, {"psi_s": 1.0, "phi": 0.5, "rho_v": 1e-3, "T": TC})
        out.append("U_cap(%.2f K) = %.4f" % (TC + 273.15, ns5["s_cap"] / n5["lam_c"]))
    print("S11: " + " ; ".join(out))


if __name__ == "__main__":
    for f in [check_s1, check_s2, check_s3, check_s4, check_s5, check_s6, check_s7, check_s8, check_s9, check_s10, check_s11]:
        try:
            f()
        except Exception as ex:
            import traceback; traceback.print_exc()
            print(f.__name__, "FAILED:", ex)
