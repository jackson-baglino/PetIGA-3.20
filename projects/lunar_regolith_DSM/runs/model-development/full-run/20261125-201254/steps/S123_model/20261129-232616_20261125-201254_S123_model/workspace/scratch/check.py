"""Checks for model.json (S123)."""
import json, math, re
import numpy as np
import sympy as sp
import pint

M = json.load(open("model.json"))
S107 = json.load(open("inputs/S107_model.json"))
S120 = json.load(open("inputs/S120_answer.json"))
U = pint.UnitRegistry()

FIELDS = [f["name"] for f in M["fields"]]
AUX = [a["name"] for a in M["aux"]]
PARAMS = {p["name"]: p for p in M["params"]}
FUNCS = M["functions"]
ALLOWED_FUN = {"exp", "log", "sqrt", "tanh", "sinh", "cosh", "sin", "cos", "Abs", "Max", "Min"}


def base_names():
    n = set(["x", "y", "z", "t", "pi"])
    for u in FIELDS:
        n |= {u, u + "_t", "grad_%s_x" % u, "grad_%s_y" % u, "grad_%s_z" % u}
    for a in AUX:
        n |= {a, "grad_%s_x" % a, "grad_%s_y" % a, "grad_%s_z" % a}
    n |= set(PARAMS)
    return n


def idents(expr):
    return set(re.findall(r"[A-Za-z_][A-Za-z0-9_]*", str(expr)))


def check_names():
    known = base_names()
    bad = []
    for f in FUNCS:
        for i in idents(f["expr"]) - ALLOWED_FUN:
            if i not in known:
                bad.append((f["name"], i))
        known.add(f["name"])
    for k, eq in M["equations"].items():
        exprs = [eq["F0"]] + (eq["F1"] if isinstance(eq["F1"], list) else [eq["F1"]])
        for e in exprs:
            for i in idents(e) - ALLOWED_FUN:
                if i not in known and not re.match(r"grad_\w+_i$", i):
                    bad.append((k, i))
    tc_known = set(AUX) | set(PARAMS) | set(FIELDS) | {"x", "y", "z", "pi"}
    for k, e in M["to_contract"].items():
        bad += [("to_contract." + k, i) for i in idents(e) - ALLOWED_FUN if i not in tc_known]
    fc_known = set(AUX) | set(PARAMS) | {"ice_fraction", "gas_fraction", "T", "rho_v", "x", "y", "z", "pi"}
    for k, e in M["from_contract"].items():
        bad += [("from_contract." + k, i) for i in idents(e) - ALLOWED_FUN if i not in fc_known]
    # resolution expressions
    for p in PARAMS.values():
        if "resolution" in p:
            for e in p["resolution"]["bounds"] + [p["resolution"]["choice"]]:
                bad += [(p["name"], i) for i in idents(e) - ALLOWED_FUN if i not in set(PARAMS) | {"pi"}]
    # bare non-simple numbers in expressions
    allexpr = [f["expr"] for f in FUNCS] + list(M["to_contract"].values()) + list(M["from_contract"].values())
    for eq in M["equations"].values():
        allexpr += [eq["F0"]] + (eq["F1"] if isinstance(eq["F1"], list) else [eq["F1"]])
    nums = set()
    for e in allexpr:
        for n in re.findall(r"(?<![A-Za-z_0-9])\d+\.?\d*(?:e-?\d+)?", e):
            nums.add(n)
    sources = {p["name"]: p.get("source") for p in PARAMS.values() if "source" in p}
    eqset = set(M["equations"]) == set(FIELDS) and set(M["from_contract"]) == set(FIELDS)
    print("NAMES: undeclared", bad, "; bare numbers", sorted(nums), "; equation/from_contract keys = fields:", eqset)
    print("NAMES: c_ext", PARAMS["c_ext"].get("value"), PARAMS["c_ext"].get("source"),
          "; c_v present:", "c_v" in PARAMS, "; phi_c present:", any(f["name"] == "phi_c" for f in FUNCS))
    # value 2 in S120
    print("NAMES: S120 result contains 'c_v - 2':", "c_v - 2" in S120["result_expr"])


# ---------------- units ----------------
class Q:
    pass


def qnum(state):
    """namespace of pint quantities for a state"""
    ns = {}
    for p in PARAMS.values():
        u = U(p["units"]) if p["units"] != "1" else U.dimensionless
        if "value" in p:
            ns[p["name"]] = p["value"] * u
    ns.update(state)
    return ns


def Max(*a):
    vals = [x.to(a[0].units).magnitude if hasattr(x, "units") and hasattr(a[0], "units") else x for x in a]
    for x in a[1:]:
        if hasattr(a[0], "units") and hasattr(x, "units"):
            assert a[0].dimensionality == x.dimensionality, ("Max units", a)
    i = int(np.argmax([float(v) for v in vals]))
    return a[i]


def Min(*a):
    for x in a[1:]:
        if hasattr(a[0], "units") and hasattr(x, "units"):
            assert a[0].dimensionality == x.dimensionality, ("Min units", a)
    vals = [x.to(a[0].units).magnitude if hasattr(x, "units") and hasattr(a[0], "units") else x for x in a]
    i = int(np.argmin([float(v) for v in vals]))
    return a[i]


def _dl(x):
    if hasattr(x, "units"):
        return x.to(U.dimensionless).magnitude
    return x


FN = {
    "exp": lambda x: math.exp(_dl(x)) * U.dimensionless,
    "log": lambda x: math.log(_dl(x)) * U.dimensionless,
    "sqrt": lambda x: x ** 0.5,
    "cos": lambda x: math.cos(_dl(x)) * U.dimensionless,
    "sin": lambda x: math.sin(_dl(x)) * U.dimensionless,
    "Abs": abs, "Max": Max, "Min": Min, "pi": math.pi,
}


def ev(expr, ns):
    e = re.sub(r"\*\*\(([^()]*)\)", lambda mm: "**_dl(%s)" % mm.group(1), expr)  # dimensionless exponents
    e = e.replace("**(ell_s/xi_g)", "**_dl(ell_s/xi_g)")
    g = dict(FN)
    g["_dl"] = _dl
    v = eval(e, g, ns)
    if not hasattr(v, "units"):
        v = v * U.dimensionless
    return v


def unit_state(temp0C=-40.0):
    m, s, K, kg = U.m, U.s, U.K, U.kg
    T0 = (temp0C + 273.15)
    st = {
        "temp0": temp0C * K, "alpha_c": 1e-3 * U.dimensionless, "theta": 1.5 * U.dimensionless,
        "W": 1.5e-7 * m, "xi_g": 1.5e-7 * m, "ell_s": math.sqrt(1.5e-7 * 2.5e-6) * m,
        "psi_s": 0.7 * U.dimensionless, "phi": 0.4 * U.dimensionless,
        "rho_v": 1.2e-4 * kg / m ** 3, "T_K": T0 * K,
        "psi_s_t": 0.0 / s, "phi_t": 1e-4 / s, "rho_v_t": 1e-9 * kg / m ** 3 / s, "T_K_t": 1e-4 * K / s,
        "pore_mask": 0.3 * U.dimensionless,
        "x": 0 * m, "y": 0 * m, "z": 0 * m, "t": 0 * s,
    }
    for u, gu in [("psi_s", 1 / m), ("phi", 1 / m), ("rho_v", kg / m ** 4), ("T_K", K / m), ("pore_mask", 1 / m)]:
        for c, v in zip("xyz", (1e5, 2e5, 0.5e5)):
            st["grad_%s_%s" % (u, c)] = v * gu * (1e-4 if u == "rho_v" else 1) * (1e-3 if u == "T_K" else 1)
    return st


def full_ns(temp0C=-40.0, extra=None):
    ns = qnum(unit_state(temp0C))
    if extra:
        ns.update(extra)
    mism = []
    for f in FUNCS:
        v = ev(f["expr"], ns)
        want = U(f["units"]) if f.get("units", "1") != "1" else U.dimensionless
        if v.dimensionality != (1 * want).dimensionality:
            mism.append((f["name"], str(v.units), f["units"]))
        ns[f["name"]] = v
    return ns, mism


def check_units():
    ns, mism = full_ns()
    out = []
    for k, eq in M["equations"].items():
        F0 = ev(eq["F0"], ns)
        F1 = [ev(c, ns) for c in eq["F1"]] if isinstance(eq["F1"], list) else [ev(eq["F1"].replace("_i", "_x"), ns)]
        div = [c / U.m for c in F1]
        same = all(F0.dimensionality == d.dimensionality for d in div)
        out.append("%s F0 [%s] div F1 same: %s" % (k, F0.to_base_units().units, same))
    print("UNITS: functions mismatched", mism, ";", " ; ".join(out))
    fx = ns["F_ex_x"]; fw = ns["S_sh"] * ns["W"] ** 2 * ns["grad_phi_x"]
    print("UNITS: F_ex_x [%s], S W^2 grad phi [%s], same: %s ; D_e [%s]" % (
        fx.to_base_units().units, fw.to_base_units().units, fx.dimensionality == fw.dimensionality,
        ns["D_e"].to_base_units().units))
    for k, e in M["to_contract"].items():
        v = ev(e, ns)
        print("UNITS: to_contract", k, v.to_base_units().units)


# ---------------- symbolic equality with S120 ----------------
def sym_subst(expr, defs, loc):
    e = sp.sympify(expr, locals=loc)
    for _ in range(40):
        e2 = e.xreplace(defs)
        if e2 == e:
            break
        e = e2
    return e


def check_equations():
    names = set()
    for f in FUNCS:
        names |= idents(f["expr"]) | {f["name"]}
    loc = {n: sp.Symbol(n) for n in names | base_names()}
    loc.update({"Max": sp.Max, "Min": sp.Min, "pi": sp.pi, "exp": sp.exp, "log": sp.log, "sqrt": sp.sqrt,
                "cos": sp.cos, "sin": sp.sin, "tanh": sp.tanh, "sinh": sp.sinh, "cosh": sp.cosh, "Abs": sp.Abs})
    defs = {}
    for f in FUNCS:
        defs[sp.Symbol(f["name"])] = sp.sympify(f["expr"], locals=loc)
    sy = lambda e: sp.sympify(e, locals=loc)
    X = lambda e: sym_subst(e, defs, loc)
    # S120 forms (with c_v -> c_ext), written in model names
    s120 = {
        "D_e": "D_v*rho_vs/(c_ext*rho_i)",
        "chi_e": "w_wt*S_sh*Min(Max(1 - pore_mask, 0), 1)",
        "N_psi": "grad_psi_s_x**2 + grad_psi_s_y**2 + grad_psi_s_z**2 + delta_a**2/ell_s**2",
        "G_e": "(grad_psi_s_x*grad_phi_x + grad_psi_s_y*grad_phi_y + grad_psi_s_z*grad_phi_z)/N_psi",
        "F_ex_x": "tau_phi*D_e*chi_e*G_e*grad_psi_s_x",
        "f_ice": "w_wt*phi", "f_gas": "w_wt*a_g",
    }
    res = []
    for k, v in s120.items():
        res.append("%s %s" % (k, sp.simplify(X(k) - X(v)) == 0))
    eq = M["equations"]["phi"]
    F0_ref = "w_wt*tau_phi*(phi_t + G_lim) + S_sh*f_dw - S_sh*lam_c*g_tl*U_s - F_wet"
    ok0 = sp.simplify(X(eq["F0"]) - X(F0_ref)) == 0
    ok0b = eq["F0"] == S107["equations"]["phi"]["F0"]
    ok1 = all(sp.simplify(X(eq["F1"][i]) - X("S_sh*W**2*grad_phi_%s + tau_phi*D_e*chi_e*G_e*grad_psi_s_%s" % (c, c))) == 0
              for i, c in enumerate("xyz"))
    others = all(M["equations"][k] == S107["equations"][k] for k in ("psi_s", "rho_v", "T_K"))
    # functions kept from S107 identical
    f107 = {f["name"]: f["expr"] for f in S107["functions"]}
    fnew = {f["name"]: f["expr"] for f in FUNCS}
    changed = sorted(k for k in f107 if k in fnew and f107[k] != fnew[k])
    removed = sorted(k for k in f107 if k not in fnew)
    added = sorted(k for k in fnew if k not in f107)
    p107 = {p["name"]: p for p in S107["params"]}
    pchanged = sorted(k for k in p107 if k in PARAMS and p107[k] != PARAMS[k])
    print("EQUATIONS vs S120:", ", ".join(res), "; phi F0 equal:", ok0, "(identical to S107:", ok0b, ")",
          "; phi F1 = S W^2 grad phi + F_ex:", ok1, "; psi_s, rho_v, T_K unchanged from S107:", others)
    print("DIFF vs S107: functions changed", changed, "removed", removed, "added", added,
          "; params changed", pchanged, "removed", sorted(set(p107) - set(PARAMS)), "added", sorted(set(PARAMS) - set(p107)))


# ---------------- contract ----------------
def num_ns(temp0C, psi, phi, rho_v, pm=1.0):
    ns = {p["name"]: p["value"] for p in PARAMS.values() if "value" in p}
    ns.update({"temp0": temp0C, "alpha_c": 1e-3, "theta": 1.5, "W": 1.5e-7, "xi_g": 1.5e-7,
               "ell_s": math.sqrt(1.5e-7 * 2.5e-6), "psi_s": psi, "phi": phi, "rho_v": rho_v,
               "T_K": temp0C + 273.15, "pore_mask": pm})
    return ns


G = {"Max": max, "Min": min, "exp": math.exp, "log": math.log, "sqrt": math.sqrt, "cos": math.cos, "pi": math.pi}


def check_contract():
    tc, fc = M["to_contract"], M["from_contract"]
    worst_rt, worst_w, worst_v, nonfin = 0.0, 0.0, 0.0, []
    for psi in np.linspace(0, 1, 41):
        for phi in np.linspace(0, 1, 21):
            ns = num_ns(-40.0, psi, phi, 1.2e-4)
            fi = eval(tc["ice_fraction"], G, ns); fg = eval(tc["gas_fraction"], G, ns)
            # water identity
            w = ns["delta_w"] + (1 - ns["delta_w"]) * eval(
                "((2*Min(Max(psi_s, 0), 1/2))**(ell_s/xi_g)*(1 - (2 - 2*Max(Min(psi_s, 1), 1/2))**(ell_s/xi_g)/2))", G, ns)
            ag = ns["delta_a"] + (1 - ns["delta_a"]) * min(max(1 - phi, 0), 1)
            mt = w * (ns["rho_i"] * phi + ag * ns["rho_v"])
            worst_w = max(worst_w, abs(mt - (ns["rho_i"] * fi + ns["rho_v"] * fg)) / max(mt, 1e-30))
            worst_v = max(worst_v, fi + fg - w)
            cs = dict(ns); cs.update({"ice_fraction": fi, "gas_fraction": fg, "T": -40.0})
            pb = eval(fc["psi_s"], G, cs); fb = eval(fc["phi"], G, cs)
            # compare S(psi_b) to S(psi) and phi where S > 1e-9
            nsb = dict(ns); nsb["psi_s"] = pb
            Sb = eval("((2*Min(Max(psi_s, 0), 1/2))**(ell_s/xi_g)*(1 - (2 - 2*Max(Min(psi_s, 1), 1/2))**(ell_s/xi_g)/2))", G, nsb)
            Sa = (w - ns["delta_w"]) / (1 - ns["delta_w"])
            d = abs(Sb - Sa)
            if Sa > 1e-9:
                d = max(d, abs(fb - phi))
            worst_rt = max(worst_rt, d)
    # harness inputs at grain nodes and pore nodes
    hv = []
    for P, sh in [(0, 0.0), (0, 0.5), (1, 0.0), (1, 0.5), (1, 1.0)]:
        cs = num_ns(-40.0, 0, 0, 1.2e-4)
        cs.update({"ice_fraction": P * sh, "gas_fraction": P * (1 - sh), "T": -40.0})
        pb = eval(fc["psi_s"], G, cs); fb = eval(fc["phi"], G, cs)
        if not (math.isfinite(pb) and math.isfinite(fb)):
            nonfin.append((P, sh))
        hv.append("(%d,%.1f)->(%.6f,%.6f)" % (P, sh, pb, fb))
    gv = {f["name"]: f.get("grain_value") for f in M["fields"]}
    print("CONTRACT: max rel |m_t - (rho_i f_ice + rho_v f_gas)| = %.1e ; max (f_ice+f_gas-w) = %.3e (delta_a = %.0e) ; "
          "max round-trip error = %.1e" % (worst_w, worst_v, PARAMS["delta_a"]["value"], worst_rt))
    print("CONTRACT: harness (P, share)->(psi_b, phi_b):", ", ".join(hv), "; non-finite", nonfin, "; grain_value", gv)


# ---------------- numbers stated in the description ----------------
def rho_vs(TK):
    p = {k: PARAMS[k]["value"] for k in ("k_p0", "k_p1", "k_p2", "k_p3", "k_p4", "k_p5", "P_1", "T_1", "m_w", "k_B")}
    P = p["P_1"] * math.exp(p["k_p0"] / TK + p["k_p1"] + p["k_p2"] * TK + p["k_p3"] * TK ** 2 + p["k_p4"] * TK ** 3
                            + p["k_p5"] * math.log(TK / p["T_1"]))
    return p["m_w"] * P / (p["k_B"] * TK)


def check_numbers():
    di = PARAMS["delta_a"]["value"] * rho_vs(273.15) / PARAMS["rho_i"]["value"]
    print("NUMBERS: water excess delta_a rho_vs(T_hi)/rho_i = %.3e" % di)
    # stiffness ratio tau_phi D_e / W^2 at U = 0 (Q = 1), W = xi_g = h_m
    rows = []
    worst = (0, None)
    for TC in (-80.0, -40.0, 0.0):
        for a in (1e-4, 1e-3, 1.0):
            ns = num_ns(TC, 0.7, 0.4, rho_vs(TC + 273.15))
            ns["alpha_c"] = a
            ns.update({"phi_t": 0.0, "psi_s_t": 0.0, "rho_v_t": 0.0, "T_K_t": 0.0, "pore_mask": 0.0})
            for c in "xyz":
                for u in ("psi_s", "phi", "rho_v", "T_K", "pore_mask"):
                    ns["grad_%s_%s" % (u, c)] = 0.0
            for f in FUNCS:
                ns[f["name"]] = eval(f["expr"], G, ns)
            r = ns["tau_phi"] * ns["D_e"] / ns["W"] ** 2
            rows.append("(%g,%g) %.2e" % (TC, a, r))
            if r > worst[0]:
                worst = (r, (TC, a))
    lo = min(float(s.split()[-1]) for s in rows)
    print("NUMBERS: tau_phi D_e/W^2 at U=0:", " ".join(rows))
    print("NUMBERS: worst %.2e at (T C, alpha_c) = %s ; smallest %.2e" % (worst[0], worst[1], lo))
    c = PARAMS["c_ext"]["value"]
    print("NUMBERS: c_ext = %g inside [1.264, 4.933]: %s" % (c, 1.264 <= c <= 4.933))


def check_test_ranges():
    hits = []
    for TC in (-80.0, -40.0, 0.0):
        lo = rho_vs(TC + 273.15) * (1 - 1e-3); hi = rho_vs(TC + 273.15) * (1 + 1e-3)
        for psi in (0.6, 0.9):
            for phi in (0.2, 0.8):
                for rv in (lo, hi):
                    ns = num_ns(TC, psi, phi, rv)
                    a_g_arg = 1 - phi
                    if not (0 < a_g_arg < 1):
                        hits.append("a_g")
                    if not (0 < psi < 0.5 or 0.5 < psi < 1):
                        hits.append("S_sh")
    print("TESTRANGE: kinks hit at corners:", hits, "; test ranges unchanged from S107:",
          [f["test_range"] for f in M["fields"]] == [f["test_range"] for f in S107["fields"]])


def check_description():
    task = json.load(open("task.json"))["statement"]
    h3 = task.split('marked unconfirmed: "')[1].split('" (2)')[0]
    d = M["description"]
    print("DESCRIPTION: H3 verbatim:", h3 in d, "; H1:", "H1 (" in d, "; H2:", "H2 (" in d,
          "; mentions [1.264, 4.933]/c_ext = 2/S120's c_v/5.3e-11/delta_a = 1e-5/8.2e5:",
          all(s in d for s in ("1.264", "4.933", "c_ext = 2", "S120's c_v", "5.3e-11", "delta_a = 1e-5", "8.2e5")))


if __name__ == "__main__":
    check_description()
    check_names()
    check_units()
    check_equations()
    check_contract()
    check_numbers()
    check_test_ranges()
