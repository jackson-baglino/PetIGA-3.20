"""Checks of model.json (S092). One function per checked step."""
import json, re, math, random
import sympy as sp

M = json.load(open("model.json"))
FIELDS = [f["name"] for f in M["fields"]]
AUX = [a["name"] for a in M["aux"]]
PAR = {p["name"]: p for p in M["params"]}
FUN = M["functions"]
CONTRACT = ["ice_fraction", "gas_fraction", "T", "rho_v"]
FUNCS = {"exp": sp.exp, "log": sp.log, "sqrt": sp.sqrt, "tanh": sp.tanh, "sinh": sp.sinh, "cosh": sp.cosh,
         "sin": sp.sin, "cos": sp.cos, "Abs": sp.Abs, "Max": sp.Max, "Min": sp.Min, "pi": sp.pi}
RESERVED = {"E", "I", "N", "S", "O", "Q", "e", "pi", "beta", "gamma", "lambda", "zeta", "Max", "Min"}


def field_names():
    names = set(FIELDS) | set(AUX) | set(PAR) | {"x", "y", "z", "t"}
    for u in FIELDS + AUX:
        names |= {"grad_%s_%s" % (u, c) for c in "xyz"}
    names |= {u + "_t" for u in FIELDS}
    return names


def P(expr, names):
    loc = {n: sp.Symbol(n) for n in names}
    loc.update(FUNCS)
    return sp.sympify(expr, locals=loc, rational=False)


def expand_funcs(e):
    """Substitute every function into e (last to first)."""
    for f in reversed(FUN):
        e = e.subs(sp.Symbol(f["name"]), FEXPR[f["name"]])
    return e


NAMES = field_names()
FEXPR = {}
for f in FUN:
    FEXPR[f["name"]] = P(f["expr"], NAMES | set(FEXPR))


def check_schema():
    try:
        import jsonschema
        jsonschema.validate(M, json.load(open("inputs/model_format.schema.json")))
        ok = "valid"
    except ImportError:
        ok = "jsonschema not installed"
    # names declared, reserved, bare numbers
    undeclared, bare = set(), set()
    known = set(NAMES)
    allexpr = []
    for f in FUN:
        e = P(f["expr"], known)
        undeclared |= {str(s) for s in e.free_symbols} - known
        known.add(f["name"])
        allexpr.append(f["expr"])
    for k, eq in M["equations"].items():
        for kk, v in eq.items():
            if kk == "description":
                continue
            vs = v if isinstance(v, list) else [v]
            for s in vs:
                s2 = re.sub(r"grad_(\w+?)_i\b", r"grad_\1_x", s)
                undeclared |= {str(q) for q in P(s2, known).free_symbols} - known
                allexpr.append(s)
    for k, v in M["to_contract"].items():
        undeclared |= {str(q) for q in P(v, known).free_symbols} - (set(FIELDS) | set(AUX) | set(PAR) | {"x", "y", "z"})
        allexpr.append(v)
    for k, v in M["from_contract"].items():
        undeclared |= {str(q) for q in P(v, known).free_symbols} - (set(CONTRACT) | set(AUX) | set(PAR) | {"x", "y", "z"})
        allexpr.append(v)
    for p in M["params"]:
        if "resolution" in p:
            allexpr += list(map(str, p["resolution"]["bounds"])) + [str(p["resolution"]["choice"])]
    for fl in M["fields"]:
        allexpr += [str(v) for v in fl["test_range"] + fl.get("bounds", [])]
    for s in allexpr:
        for num in re.findall(r"(?<![A-Za-z_0-9.])(\d+\.\d*(?:e-?\d+)?|\d+e-?\d+)", s):
            if num != "273.15":
                bare.add(num)
    names = FIELDS + AUX + list(PAR) + [f["name"] for f in FUN]
    res = sorted(set(names) & RESERVED)
    dup = sorted({n for n in names if names.count(n) > 1})
    print("SCHEMA:", ok, "; undeclared", sorted(undeclared), "; reserved", res, "; duplicates", dup,
          "; non-simple bare numbers", sorted(bare))


def check_sources():
    out = []
    for p in M["params"]:
        if "source" in p:
            txt = open("inputs/%s_answer.json" % p["source"]).read()
            v = p["value"]
            reps = {repr(v), str(v), ("%g" % v), ("%.10g" % v)}
            if float(v).is_integer():
                reps.add(str(int(v)))
            found = [r for r in reps if re.search(r"(?<![0-9])" + re.escape(r) + r"(?![0-9])", txt)]
            out.append("%s=%s:%s" % (p["name"], v, "ok" if found else "MISSING"))
    nosrc = [p["name"] for p in M["params"] if "value" in p and "source" not in p and "parameters.json" not in p.get("description", "")]
    print("SOURCES:", " ; ".join(out), "; valued params without source and not from parameters.json:", nosrc)


def check_storage():
    """dm_dt, dC_dt, de_dt, w_dt equal S091 and the exact time derivatives on 0<phi<1."""
    t = sp.Symbol("t")
    ps, ph, rv, Tc = [sp.Function(n)(t) for n in ("psi_s", "phi", "rho_v", "T")]
    rep = {sp.Symbol("psi_s"): ps, sp.Symbol("phi"): ph, sp.Symbol("rho_v"): rv, sp.Symbol("T"): Tc,
           sp.Symbol("psi_s_t"): ps.diff(t), sp.Symbol("phi_t"): ph.diff(t), sp.Symbol("rho_v_t"): rv.diff(t),
           sp.Symbol("T_t"): Tc.diff(t)}
    sym = {n: sp.Symbol(n) for n in ["rho_i", "delta_a", "delta_w", "c_i", "c_r", "rho_r", "L_sub", "C_g"]}
    # interior branch: 0 < phi < 1 and psi_s < 1/2 (lower branch of S_m) and the upper branch
    out = []
    for branch in ("lower", "upper"):
        e = {}
        for n in ["w_dt", "dm_dt", "dC_dt", "de_dt", "C_v", "w_wt", "a_g", "TK", "T0K"]:
            e[n] = expand_funcs(sp.Symbol(n))
        def sub(x):
            x = x.subs(sp.Symbol("C_g"), sym["C_g"])
            m = sp.Symbol("ell_s") / sp.Symbol("xi_g")
            x = x.replace(sp.Min, lambda *a: sp.Min(*a)).replace(sp.Max, lambda *a: sp.Max(*a))
            return x
        psv = sp.Rational(3, 10) if branch == "lower" else sp.Rational(7, 10)
        phv = sp.Rational(2, 5)
        def ev(x):
            x = sub(x).xreplace(rep)
            # resolve clamps at the interior point by evaluating Min/Max with the branch values
            x = x.replace(lambda q: isinstance(q, (sp.Min, sp.Max)),
                          lambda q: _pick(q, ps, ph, psv, phv))
            return x
        w = ev(e["w_wt"]); ag = ev(e["a_g"])
        m_t = w * (sym["rho_i"] * ph + ag * rv)
        C = ev(e["C_v"])
        Ct = C * (ev(e["TK"]) - ev(e["T0K"]))
        e_t = Ct + sym["L_sub"] * w * ag * rv
        res = [sp.diff(m_t, t) - ev(e["dm_dt"]), sp.diff(Ct, t) - ev(e["dC_dt"]),
               sp.diff(e_t, t) - ev(e["de_dt"]), sp.diff(w, t) - ev(e["w_dt"])]
        scale = [sp.diff(m_t, t), sp.diff(Ct, t), sp.diff(e_t, t), sp.diff(w, t)]
        # numeric evaluation at random states (symbolic powers with exponent ell_s/xi_g do not simplify)
        random.seed(7)
        worst = [0.0] * 4
        for _ in range(20):
            num = {sp.Symbol(n): PAR[n]["value"] for n in PAR if "value" in PAR[n]}
            num.update({sp.Symbol("ell_s"): 6.1237e-7, sp.Symbol("xi_g"): 1.5e-7, sp.Symbol("temp0"): -73.15,
                        sym["C_g"]: 1842.5})
            vals = {ps.diff(t): random.uniform(-1, 1), ph.diff(t): random.uniform(-1, 1),
                    rv.diff(t): random.uniform(-1e-6, 1e-6), Tc.diff(t): random.uniform(-1, 1),
                    ps: psv + random.uniform(-0.1, 0.1), ph: phv + random.uniform(-0.1, 0.1),
                    rv: 6e-7, Tc: -72.5}
            for i in range(4):
                r = float(res[i].subs(vals).subs(num).evalf())
                s = float(scale[i].subs(vals).subs(num).evalf())
                worst[i] = max(worst[i], abs(r) / (abs(s) + 1e-300))
        out.append("%s branch: max rel |d_t m_t - dm_dt| = %.1e, |d_t C_t - dC_dt| = %.1e, |d_t e_t - de_dt| = %.1e, |d_t w - w_dt| = %.1e" % (branch, *worst))
    # literal comparison with S091 entries (H_g = 1)
    s091 = json.load(open("inputs/S091_answer.json"))["result_expr"]
    ok = all(k in s091 for k in ["w_wt(x, y, z, t)*(rho_i*Derivative(phi(x, y, z, t), t) - (1 - delta_a)*H_g(x, y, z, t)*rho_v(x, y, z, t)*Derivative(phi(x, y, z, t), t) + a_g(x, y, z, t)*Derivative(rho_v(x, y, z, t), t))"])
    print("STORAGE:", " | ".join(out), "; S091 dm_dt pattern found:", ok)


def _pick(q, ps, ph, psv, phv):
    args = q.args
    vals = []
    for a in args:
        v = a.subs({ps: psv, ph: phv})
        vals.append(v)
    try:
        idx = vals.index(min(vals) if isinstance(q, sp.Min) else max(vals))
    except TypeError:
        return q
    return args[idx]


def numenv(temp0=-73.15, theta=math.radians(60), alpha=1e-3):
    env = {}
    for n, p in PAR.items():
        if "value" in p:
            env[n] = p["value"]
    env["temp0"] = temp0; env["theta"] = theta; env["alpha_c"] = alpha
    env["pi"] = math.pi
    for n in ["W", "xi_g", "ell_s"]:
        env[n] = eval_expr(PAR[n]["resolution"]["choice"], env)
    return env


def eval_expr(s, env):
    ns = dict(env)
    ns.update({"exp": math.exp, "log": math.log, "sqrt": math.sqrt, "sin": math.sin, "cos": math.cos,
               "Abs": abs, "Max": max, "Min": min, "tanh": math.tanh, "sinh": math.sinh, "cosh": math.cosh, "pi": math.pi})
    return eval(str(s).replace("^", "**"), {"__builtins__": {}}, ns)


def check_resolution():
    lines = []
    worst = True
    for temp0 in (-80.0, -40.0, 0.0):
        for th in (20, 60, 90, 120, 160):
            for al in (1e-4, 1.0):
                env = numenv(temp0, math.radians(th), al)
                for n in ["W", "xi_g", "ell_s"]:
                    r = PAR[n]["resolution"]
                    lo, hi = [eval_expr(b, env) for b in r["bounds"]]
                    c = env[n]
                    if not (lo <= c * (1 + 1e-12) and c <= hi * (1 + 1e-12)):
                        worst = False
                        lines.append("FAIL %s T=%g th=%g: %g %g %g" % (n, temp0, th, lo, c, hi))
    env = numenv(-80.0, math.radians(20), 1e-4)
    for n in ["W", "xi_g", "ell_s"]:
        r = PAR[n]["resolution"]
        lo, hi = [eval_expr(b, env) for b in r["bounds"]]
        lines.append("%s: [%.4g, %.4g] choice %.4g h=%.4g" % (n, lo, hi, env[n], env[n] / r["elements_per_length"]))
    s = 114.5
    Gg = (s**3*(s**2-5*s+10)*math.log(s)/(s-1)**5 + 3*s*(s**2-6*s+1)/(2*(s-1)**4))/math.sqrt(2)
    mra = math.log((1.7+0.02)/0.04) - 0.02*math.log(3.4/1.72)/1.7
    lines.append("G_g=%.8f m_ra=%.8f c_ang=%.7f kappa_gmax=%.1f m=%.4f" % (Gg, mra, (math.pi**2-6)*math.log(2)/12, 1/2.5e-6, env["ell_s"]/env["xi_g"]))
    print("RESOLUTION: all choices inside bounds over T, theta, alpha_c:", worst, ";", " ; ".join(lines))


def check_round_trip():
    env = numenv()
    errs = []
    random.seed(1)
    for _ in range(2000):
        ps = random.uniform(0.0, 1.0); ph = random.uniform(0.0, 1.0)
        st = dict(env, psi_s=ps, phi=ph, T=-73.0, rho_v=6e-7, pore_mask=1.0)
        c = {k: eval_expr(v, st) for k, v in M["to_contract"].items()}
        assert abs(c["ice_fraction"] + c["gas_fraction"]) <= 1 + 1e-15 and c["ice_fraction"] >= 0 and c["gas_fraction"] >= 0
        b = {k: eval_expr(v, dict(env, **c, pore_mask=1.0)) for k, v in M["from_contract"].items()}
        if ps > 0.02 and ps < 0.98:
            errs.append(max(abs(b["psi_s"] - ps), abs(b["phi"] - ph)))
    # grain point: contract ice = gas = 0
    g = {k: eval_expr(v, dict(env, ice_fraction=0.0, gas_fraction=0.0, T=-73.0, rho_v=6e-7, pore_mask=0.0))
         for k, v in M["from_contract"].items() if k != "phi"}
    gv = [f.get("grain_value") for f in M["fields"]]
    # grain edge: contract from a grain-side psi_s
    st = dict(env, psi_s=0.0, phi=0.0, T=-73.0, rho_v=6e-7, pore_mask=0.0)
    c0 = {k: eval_expr(v, st) for k, v in M["to_contract"].items()}
    b0 = {k: eval_expr(v, dict(env, **c0)) for k, v in M["from_contract"].items()}
    print("ROUNDTRIP: max error on 0.02<psi_s<0.98: %.2e ; grain map (ice=gas=0): %s ; grain values %s ; grain node round trip: %s"
          % (max(errs), g, gv, b0))


def check_units():
    import pint
    U = pint.UnitRegistry()
    Q = U.Quantity
    q = {}
    for n, p in PAR.items():
        val = p.get("value", 1.0)
        q[n] = Q(val, p["units"])
    q["temp0"] = Q(-73.15, "K"); q["theta"] = Q(1.0, "radian"); q["alpha_c"] = Q(1e-3, "")
    for n in ["W", "xi_g", "ell_s"]:
        q[n] = Q(1.5e-7, "m")
    fu = {f["name"]: f for f in M["fields"]}
    for f in M["fields"]:
        q[f["name"]] = Q(0.3, f["units"])
        q[f["name"] + "_t"] = Q(0.01, f["units"] + "/s")
        for c in "xyz":
            q["grad_%s_%s" % (f["name"], c)] = Q(10.0, f["units"] + "/m")
    q["T"] = Q(-73.0, "K"); q["rho_v"] = Q(6e-7, "kg/m^3")
    q["pore_mask"] = Q(1.0, ""); q["grad_pore_mask_x"] = Q(0, "1/m")
    for c in "xyz":
        q["grad_pore_mask_" + c] = Q(0.0, "1/m")
    K273 = Q(273.15, "K")

    def mx(*a):
        us = [x.units for x in a if hasattr(x, "units") and x.magnitude != 0]
        assert all(Q(1, u).dimensionality == Q(1, us[0]).dimensionality for u in us), "Max/Min unit mismatch"
        mags = [x.to(us[0]).magnitude if hasattr(x, "units") else x for x in a] if us else a
        return Q(max(mags), us[0]) if us else max(mags)

    def mn(*a):
        us = [x.units for x in a if hasattr(x, "units") and x.magnitude != 0]
        assert all(Q(1, u).dimensionality == Q(1, us[0]).dimensionality for u in us), "Max/Min unit mismatch"
        mags = [x.to(us[0]).magnitude if hasattr(x, "units") else x for x in a] if us else a
        return Q(min(mags), us[0]) if us else min(mags)

    def nexp(x):
        return math.exp(x.to("").magnitude) if hasattr(x, "units") else math.exp(x)

    ns = {"Max": mx, "Min": mn, "sqrt": lambda x: x**0.5, "cos": lambda x: math.cos(x.to("radian").magnitude) if hasattr(x, "units") else math.cos(x),
          "sin": lambda x: math.sin(x.to("radian").magnitude) if hasattr(x, "units") else math.sin(x), "pi": math.pi,
          "exp": nexp, "log": lambda x: math.log(x.to("").magnitude) if hasattr(x, "units") else math.log(x), "Abs": abs}
    bad = []
    for f in M["functions"]:
        expr = f["expr"].replace("273.15", "K273")
        env = dict(q, K273=K273, **ns)
        if f["name"] == "P_vs":
            # law with dimensional arguments of exp/log (parameters.json): the exponent is checked dimensionless term by term
            tk = env["TK"]
            terms = [q["k_p0"] / tk, q["k_p1"], q["k_p2"] * tk, q["k_p3"] * tk**2, q["k_p4"] * tk**3]
            dims = [Q(1, getattr(x, "units", "")).dimensionality for x in terms]
            if any(d != Q(1, "").dimensionality for d in dims):
                bad.append("P_vs exponent")
            q["P_vs"] = Q(math.exp(sum(x.to("").magnitude if hasattr(x, "units") else x for x in terms)
                                   + q["k_p5"].magnitude * math.log(tk.to("K").magnitude)), "Pa")
            continue
        try:
            v = eval(expr, {"__builtins__": {}}, env)
        except Exception as ex:
            bad.append("%s: %s" % (f["name"], ex)); continue
        if not hasattr(v, "units"):
            v = Q(v, "")
        if v.dimensionality != Q(1, f["units"]).dimensionality:
            bad.append("%s: %s vs %s" % (f["name"], v.units, f["units"]))
        q[f["name"]] = v
    # equations: every additive term of F0 has the same units; F1 components
    eqs = []
    env = dict(q, K273=K273, **ns)
    for k, eq in M["equations"].items():
        terms = sp.Add.make_args(expand_funcs_none(eq["F0"]))
        dims = set()
        for tm in terms:
            v = eval(str(tm).replace("273.15", "K273"), {"__builtins__": {}}, env)
            dims.add(str(Q(1, getattr(v, "units", "")).to_base_units().units) if hasattr(v, "units") else "dimensionless")
        F1 = eq["F1"] if isinstance(eq["F1"], list) else [eq["F1"].replace("_i", "_x")]
        d1 = set()
        for s in F1:
            for tm in sp.Add.make_args(expand_funcs_none(s)):
                v = eval(str(tm), {"__builtins__": {}}, env)
                d1.add(str(v.to_base_units().units) if hasattr(v, "units") else "dimensionless")
        eqs.append("%s: F0 terms %s ; F1 terms %s" % (k, sorted(dims), sorted(d1)))
    print("UNITS: function mismatches", bad, ";", " | ".join(eqs))


def expand_funcs_none(s):
    names = NAMES | set(FEXPR)
    return P(s, names)


def check_equations_vs_S078():
    """F0, F1 of phi equal the S078 R_phi, with S087's gpsi_n (floor -> 0 gives |grad S_sh|)."""
    random.seed(3)
    env = numenv()
    worst = 0
    for _ in range(200):
        st = dict(env, psi_s=random.uniform(0.05, 0.95), phi=random.uniform(0.1, 0.9), T=-73.0,
                  rho_v=6.0e-7 * random.uniform(0.98, 1.02), pore_mask=1.0, psi_s_t=0.0, phi_t=random.uniform(-1e-3, 1e-3),
                  rho_v_t=1e-12, T_t=1e-4)
        for u in ["psi_s", "phi", "rho_v", "T"]:
            for c in "xyz":
                st["grad_%s_%s" % (u, c)] = random.uniform(-1, 1) * {"psi_s": 1e6, "phi": 1e6, "rho_v": 1e-3, "T": 1e2}[u]
        for f in FUN:
            st[f["name"]] = eval_expr(f["expr"], st)
        # S078 wetting with |grad S_sh| = dS_sh |grad psi_s|
        gS = st["dS_sh"] * math.sqrt(sum(st["grad_psi_s_" + c]**2 for c in "xyz"))
        fwet78 = math.sqrt(2) * st["W"] * math.cos(st["theta"]) * st["phi"] * (1 - st["phi"]) * gS
        F0_78 = (st["w_wt"] * st["tau_phi"] * (st["phi_t"] + st["G_lim"]) + 2 * st["S_sh"] * st["phi"] * (1 - st["phi"]) * (1 - 2 * st["phi"])
                 - 30 * st["S_sh"] * st["lam_c"] * st["phi"]**2 * (1 - st["phi"])**2 * st["U_s"] - fwet78)
        F0 = eval_expr(M["equations"]["phi"]["F0"], st)
        worst = max(worst, abs(F0 - F0_78) / (abs(F0_78) + 1e-30))
    # flux: tensor form -D/T M grad(rho T)
    import numpy as np
    gphi = np.array([st["grad_phi_" + c] for c in "xyz"]); g = np.array([st["gRT_" + c] for c in "xyz"])
    Nn = gphi @ gphi + st["delta_a"]**2 / st["W"]**2
    Mt = st["a_g"] * np.eye(3) + (1 - st["a_g"]) * np.outer(gphi, gphi) / Nn
    J = -st["D_v"] / st["TK"] * Mt @ g
    Jm = np.array([st["J_" + c] for c in "xyz"])
    print("S078: max rel diff of R_phi F0 vs S078 form (with the delta_a/W floor of S087) = %.2e ; |J - tensor J|/|J| = %.1e ; tau_phi = %.3e s, lam_c = %.2f, C_g = %.1f, eps_rho = %.3e"
          % (worst, np.linalg.norm(J - Jm) / np.linalg.norm(J), st["tau_phi"], st["lam_c"], st["C_g"], st["eps_rho"]))


def check_finite():
    """All F0, F1 finite at test-range states and at grain nodes."""
    out = []
    for case in ("pore", "grain"):
        env = numenv(-80.0, math.radians(20), 1e-4)
        rv = eval_expr(M["fields"][2]["test_range"][0], env)
        st = dict(env, psi_s=0.7 if case == "pore" else 0.0, phi=0.4 if case == "pore" else 0.0, T=-80.2, rho_v=rv if case == "pore" else 0.0,
                  pore_mask=1.0 if case == "pore" else 0.0, psi_s_t=0.0, phi_t=1e-4, rho_v_t=1e-12, T_t=1e-4)
        for u in ["psi_s", "phi", "rho_v", "T"]:
            for c in "xyz":
                st["grad_%s_%s" % (u, c)] = 0.0 if case == "grain" else 1e3
        for f in FUN:
            st[f["name"]] = eval_expr(f["expr"], st)
        vals = []
        for k, eq in M["equations"].items():
            vals.append(eval_expr(eq["F0"], st))
            F1 = eq["F1"] if isinstance(eq["F1"], list) else [eq["F1"].replace("_i", "_x")]
            vals += [eval_expr(s, st) for s in F1]
        out.append("%s: finite %s" % (case, all(math.isfinite(v) for v in vals)))
    print("FINITE:", " ; ".join(out))


if __name__ == "__main__":
    check_schema()
    check_sources()
    check_units()
    check_storage()
    check_equations_vs_S078()
    check_round_trip()
    check_resolution()
    check_finite()
