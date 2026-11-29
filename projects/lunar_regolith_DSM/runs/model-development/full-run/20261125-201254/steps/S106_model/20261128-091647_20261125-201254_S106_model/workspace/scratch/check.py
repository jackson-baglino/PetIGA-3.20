"""Checks of model.json (S106). Run: python scratch/check.py"""
import json, math, os, re, random
import numpy as np
import sympy as sp
import pint

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
M = json.load(open(os.path.join(ROOT, "model.json")))
PJ = json.load(open(os.path.join(ROOT, "inputs", "parameters.json")))

FIELDS = [f["name"] for f in M["fields"]]
AUX = [a["name"] for a in M["aux"]]
PARAMS = {p["name"]: p for p in M["params"]}
FUNCS = M["functions"]
FNAMES = [f["name"] for f in FUNCS]
ALLOWED_FUN = {"exp", "log", "sqrt", "tanh", "sinh", "cosh", "sin", "cos", "Abs", "Max", "Min"}
NAME_RE = re.compile(r"[A-Za-z_][A-Za-z0-9_]*")
NUM_RE = re.compile(r"(?<![A-Za-z_0-9.])(\d+\.\d*|\d*\.\d+|\d+)([eE][+-]?\d+)?")

# ---------------------------------------------------------------- resolution values used in numerics
H = 1.5e-7
RES = {"W": H, "xi_g": H, "ell_s": math.sqrt(H / 4e5)}


def field_names():
    s = set()
    for u in FIELDS + AUX:
        s |= {u, f"grad_{u}_x", f"grad_{u}_y", f"grad_{u}_z"}
    for u in FIELDS:
        s.add(f"{u}_t")
    return s


# ---------------------------------------------------------------- 1. names, numbers, reserved
def check_names():
    base = field_names() | set(PARAMS) | {"x", "y", "z", "t", "pi"}
    bad, bare_e, bad_num, reserved = [], [], [], []
    sympy_reserved = {"E", "I", "N", "O", "Q", "S", "e", "beta", "gamma", "zeta", "lambda", "lerchphi", "T"}
    for n in list(PARAMS) + FNAMES + FIELDS + AUX:
        if n in sympy_reserved:
            reserved.append(n)
    def scan(expr, known, where, allow_contract=False):
        k = set(known)
        if allow_contract:
            k |= {"ice_fraction", "gas_fraction", "T", "rho_v"}
        for tok in NAME_RE.findall(NUM_RE.sub(" ", str(expr))):
            if tok in ALLOWED_FUN:
                continue
            if tok == "e" or tok == "E":
                bare_e.append(where)
            if tok not in k:
                bad.append((where, tok))
        for m in NUM_RE.finditer(str(expr)):
            txt = m.group(0)
            if "." in txt or "e" in txt.lower():
                bad_num.append((where, txt))
    known = set(base)
    for f in FUNCS:
        scan(f["expr"], known, f["name"])
        known.add(f["name"])
    for fn, eq in M["equations"].items():
        for key in ("F0", "F1"):
            v = eq.get(key)
            for s in (v if isinstance(v, list) else [v]):
                scan(s, known | {f"grad_{u}_i" for u in FIELDS + AUX}, f"eq {fn} {key}")
    base_noF = field_names() | set(PARAMS) | {"x", "y", "z", "t", "pi"}
    no_deriv = set(FIELDS) | set(AUX) | set(PARAMS) | {"x", "y", "z", "t", "pi"}
    for q, s in M["to_contract"].items():
        scan(s, no_deriv, f"to {q}")
    for q, s in M["from_contract"].items():
        scan(s, set(AUX) | set(PARAMS) | {"x", "y", "z", "pi"}, f"from {q}", allow_contract=True)
    for fld in M["fields"]:
        for key in ("test_range", "bounds"):
            for s in fld.get(key, []):
                scan(s, set(PARAMS) | {"pi"}, f"{fld['name']} {key}")
    for p in M["params"]:
        if "resolution" in p:
            r = p["resolution"]
            for s in r["bounds"] + [r["choice"]]:
                scan(s, set(PARAMS) | {"pi"}, f"res {p['name']}")
        keys = [k for k in ("value", "from", "condition", "resolution") if k in p]
        if len(keys) != 1:
            bad.append((p["name"], "oneOf"))
    print("NAMES: undeclared/ordering", bad, "; non-integer bare numbers", bad_num,
          "; bare e", bare_e, "; reserved", reserved,
          "; fields", FIELDS, "; T not a field", "T" not in FIELDS,
          "; equations for every field", sorted(M["equations"]) == sorted(FIELDS),
          "; from_contract for every field", sorted(M["from_contract"]) == sorted(FIELDS))


# ---------------------------------------------------------------- 2. params against parameters.json
def check_params():
    flat = {}
    for grp in PJ.values():
        if isinstance(grp, dict):
            for k, v in grp.items():
                if isinstance(v, dict) and "value" in v:
                    flat[k] = v["value"]
    alias = {"p_a": "pressure"}
    mism, srcs = [], {}
    for n, p in PARAMS.items():
        key = alias.get(n, n)
        if key in flat and not isinstance(flat[key], list):
            if "value" not in p or abs(p["value"] - flat[key]) > 1e-12 * abs(flat[key]):
                mism.append(n)
        if "source" in p:
            srcs.setdefault(p["source"], []).append(n)
    # each sourced number must appear in its step file
    missing = []
    for src, names in srcs.items():
        txt = open(os.path.join(ROOT, "inputs", f"{src}_answer.json")).read()
        for n in names:
            v = PARAMS[n]["value"]
            cands = {repr(v), f"{v:g}", f"{v:.4g}", f"{v:.3g}"}
            # power-of-ten unit conversions (m -> um, K-scale same)
            for scale in (1e6, 1e-5, 1e5, 1e3):
                cands |= {f"{v*scale:g}", f"{v*scale:.4g}", f"{v*scale:.3g}", f"{v*scale:.1f}"}
            if v == 1e-6: cands |= {"10**6", "10^{-6}"}
            if v == 1e-5: cands |= {"10**5", "10^{-5}"}
            if v == 0.001: cands |= {"1/1000", "10^{-3}"}
            if v == 4e5: cands |= {"4.0\\\\times10^5"}
            if not any(c in txt for c in cands):
                missing.append((src, n, v))
    print("PARAMS: parameters.json mismatches", mism, "; sourced numbers not found in their step", missing,
          "; conditions", [n for n, p in PARAMS.items() if "condition" in p],
          "; from", [n for n, p in PARAMS.items() if "from" in p],
          "; resolution", [n for n, p in PARAMS.items() if "resolution" in p])


# ---------------------------------------------------------------- numeric namespace
def _min(*a):
    return np.minimum.reduce([np.asarray(x, dtype=float) for x in a]) if len(a) > 1 else a[0]


def _max(*a):
    return np.maximum.reduce([np.asarray(x, dtype=float) for x in a]) if len(a) > 1 else a[0]


NUMFUN = {"exp": np.exp, "log": np.log, "sqrt": np.sqrt, "tanh": np.tanh, "sinh": np.sinh, "cosh": np.cosh,
          "sin": np.sin, "cos": np.cos, "Abs": np.abs, "Max": _max, "Min": _min, "pi": math.pi}


def pvals(temp0=-40.0, alpha_c=1e-3, theta=math.pi / 2):
    d = {}
    for n, p in PARAMS.items():
        if "value" in p:
            d[n] = p["value"]
    d.update(RES)
    d.update({"temp0": temp0, "alpha_c": alpha_c, "theta": theta})
    return d


def ev(expr, ns):
    e = str(expr).replace("/2", "/2.0") if False else str(expr)
    return eval(e, {"__builtins__": {}}, {**NUMFUN, **ns})


def ev_num(expr, ns):
    # integer division safe: python 3 '/' is true division
    return ev(expr, ns)


# ---------------------------------------------------------------- 3. units
ureg = pint.UnitRegistry()
Q = ureg.Quantity


def uq(units):
    return Q(1.0, units)


class UErr(Exception):
    pass


def u_dimless(x):
    if isinstance(x, pint.Quantity):
        if not x.dimensionless:
            raise UErr(f"non-dimensionless argument {x.units}")
        return float(x.to("").magnitude)
    return x


def _u_mm(pick, *a):
    """a bare number 0 is unit-neutral; every other argument must share one dimensionality"""
    qs = [x if isinstance(x, pint.Quantity) else Q(x, "") for x in a]
    nz = [q for q in qs if not (q.magnitude == 0 and q.dimensionless)] or qs
    for q in nz[1:]:
        if q.dimensionality != nz[0].dimensionality:
            raise UErr(f"Max/Min of {nz[0].units} and {q.units}")
    ref = nz[0].units
    mags = [q.to(ref).magnitude if q.dimensionality == nz[0].dimensionality else 0.0 for q in qs]
    return Q(pick(mags), ref)


def u_max(*a):
    return _u_mm(max, *a)


def u_min(*a):
    return _u_mm(min, *a)


UFUN = {"exp": lambda x: math.exp(min(u_dimless(x), 50)), "log": lambda x: math.log(abs(u_dimless(x)) + 1e-300),
        "sqrt": lambda x: x ** 0.5, "sin": lambda x: math.sin(u_dimless(x)), "cos": lambda x: math.cos(u_dimless(x)),
        "tanh": lambda x: math.tanh(u_dimless(x)), "sinh": lambda x: math.sinh(u_dimless(x)),
        "cosh": lambda x: math.cosh(u_dimless(x)), "Abs": lambda x: abs(x), "Max": u_max, "Min": u_min, "pi": math.pi}


def unit_ns():
    """realistic magnitudes (a test state at -40 C) carrying the declared units"""
    P0 = pvals(temp0=-40.0)
    P0["pore_mask"] = 0.8
    st = {"psi_s": 0.75, "phi": 0.4, "T_K": 233.15}
    st["rho_v"] = float(ev(M["fields"][2]["test_range"][0], P0))
    ns = {}
    for n, p in PARAMS.items():
        ns[n] = Q(P0[n], p["units"])
    fu = {f["name"]: f["units"] for f in M["fields"]}
    fu.update({a["name"]: a["units"] for a in M["aux"]})
    st["pore_mask"] = 0.8
    for u, un in fu.items():
        ns[u] = Q(st[u], un)
        for c in "xyz":
            ns[f"grad_{u}_{c}"] = Q(0.3 * st[u] / 1e-6, un) / ureg.m
    for u in FIELDS:
        ns[f"{u}_t"] = Q(1e-3 * st[u], fu[u]) / ureg.s
    ns.update({"x": Q(1, "m"), "y": Q(1, "m"), "z": Q(1, "m"), "t": Q(1, "s")})
    return ns, fu


def terms(expr):
    """top-level additive terms of a string expression (via sympy, names as plain symbols)"""
    syms = {n: sp.Symbol(n) for n in NAME_RE.findall(expr)}
    for fn in ALLOWED_FUN:
        syms.pop(fn, None)
    loc = {**syms, "Max": sp.Max, "Min": sp.Min, "Abs": sp.Abs, "exp": sp.exp, "log": sp.log, "sqrt": sp.sqrt,
           "sin": sp.sin, "cos": sp.cos, "pi": sp.pi}
    e = sp.sympify(expr, locals=loc)
    return [str(a) for a in sp.Add.make_args(sp.expand(e, mul=True, multinomial=False, power_exp=False, log=False))]


def check_units():
    ns, fu = unit_ns()
    probs, report = [], []
    for f in FUNCS:
        try:
            for term in terms(f["expr"]):
                v = eval(term, {"__builtins__": {}}, {**UFUN, **ns})
                v = v if isinstance(v, pint.Quantity) else Q(v, "")
                if v.dimensionality != uq(f["units"]).dimensionality:
                    probs.append((f["name"], term[:60], str(v.units), f["units"]))
        except UErr as ex:
            probs.append((f["name"], str(ex)))
        ns[f["name"]] = Q(0.9, f["units"])
    for fn, eq in M["equations"].items():
        F1 = eq["F1"]
        comps = F1 if isinstance(F1, list) else [F1.replace("_i", "_x")]
        dims = set()
        for term in terms(eq["F0"]):
            v = eval(term, {"__builtins__": {}}, {**UFUN, **ns})
            v = v if isinstance(v, pint.Quantity) else Q(v, "")
            dims.add(str(v.to_base_units().units))
        for c in comps:
            for term in terms(c):
                v = eval(term, {"__builtins__": {}}, {**UFUN, **ns}) / ureg.m
                dims.add(str(v.to_base_units().units))
        report.append(f"{fn}: {sorted(dims)}")
        if len(dims) != 1:
            probs.append((fn, dims))
    for q, s in M["to_contract"].items():
        v = eval(s, {"__builtins__": {}}, {**UFUN, **ns})
        report.append(f"to {q}: {v.units if isinstance(v, pint.Quantity) else 'dimensionless'}")
    cns = dict(ns)
    cns.update({"ice_fraction": Q(0.3, ""), "gas_fraction": Q(0.4, ""), "T": Q(-40, "K"), "rho_v": Q(1e-6, "kg/m^3")})
    for q, s in M["from_contract"].items():
        v = eval(s, {"__builtins__": {}}, {**UFUN, **cns})
        v = v if isinstance(v, pint.Quantity) else Q(v, "")
        if v.dimensionality != uq(fu[q]).dimensionality:
            probs.append(("from", q, str(v.units)))
    for p in M["params"]:
        if "resolution" in p:
            for s in p["resolution"]["bounds"] + [p["resolution"]["choice"]]:
                v = eval(s, {"__builtins__": {}}, {**UFUN, **ns})
                if v.dimensionality != ureg.m.dimensionality:
                    probs.append(("res", p["name"], str(v.units)))
    for fld in M["fields"]:
        for key in ("test_range", "bounds"):
            for s in fld.get(key, []):
                if s == 0:
                    continue  # a bare 0 is unit-neutral
                v = eval(str(s), {"__builtins__": {}}, {**UFUN, **ns})
                v = v if isinstance(v, pint.Quantity) else Q(v, "")
                if v.dimensionality != uq(fld["units"]).dimensionality:
                    probs.append((fld["name"], key, str(v.units)))
    print("UNITS: problems", probs, ";", " ; ".join(report))


# ---------------------------------------------------------------- 4. round trips (pore_mask fixed)
def to_c(ns):
    return {q: ev(s, ns) for q, s in M["to_contract"].items()}


def from_c(ns, pm):
    out = {}
    for f in M["fields"]:
        v = ev(M["from_contract"][f["name"]], ns)
        if pm == 0 and "grain_value" in f:
            v = ev(str(f["grain_value"]), ns)
        out[f["name"]] = float(v)
    return out


def check_roundtrip():
    rng = random.Random(106)
    err_fc, err_cf, nonfinite = {}, {}, []
    pms = [0.0, 1e-12, 1e-6, 1e-3, 0.5, 1.0]
    for k in range(20):
        temp0 = rng.uniform(-80, 0)
        pm = pms[k % len(pms)] if k < 12 else rng.random()
        P0 = pvals(temp0=temp0, alpha_c=10 ** rng.uniform(-4, 0), theta=rng.uniform(20, 160) * math.pi / 180)
        P0["pore_mask"] = pm
        # field state from the test ranges
        st = {}
        for f in M["fields"]:
            lo, hi = (float(ev(str(s), P0)) for s in f["test_range"])
            st[f["name"]] = rng.uniform(lo, hi)
        c = to_c({**P0, **st})
        back = from_c({**P0, "ice_fraction": c["ice_fraction"], "gas_fraction": c["gas_fraction"], "T": c["T"], "rho_v": c["rho_v"]}, -1)
        for n in FIELDS:
            e = abs(back[n] - st[n]) / max(abs(st[n]), 1e-300)
            err_fc[n] = max(err_fc.get(n, 0), e)
        # contract state consistent with pore_mask, temperature in deg C
        share = rng.random()
        Tc = temp0 + rng.uniform(-0.05, 0.05)
        rv = float(ev(M["fields"][2]["test_range"][0], P0)) * (1 + rng.uniform(0, 2e-3))
        cs = {"ice_fraction": share * pm, "gas_fraction": (1 - share) * pm, "T": Tc, "rho_v": rv}
        fl = from_c({**P0, **cs}, pm)
        c2 = to_c({**P0, **fl})
        for q in cs:
            if q in ("ice_fraction", "gas_fraction"):
                e = abs(c2[q] - cs[q])  # absolute fraction error
            else:
                e = abs(c2[q] - cs[q]) / max(abs(cs[q]), 1e-300)
            err_cf[q] = max(err_cf.get(q, 0), e)
        for v in list(fl.values()) + list(c2.values()) + list(back.values()):
            if not np.isfinite(v):
                nonfinite.append(k)
    # finiteness at the grain edge for every share
    edge = []
    for pm in (0.0, 1e-12, 1e-6, 1e-3):
        for share in (0.0, 0.5, 1.0):
            P0 = pvals(); P0["pore_mask"] = pm
            cs = {"ice_fraction": share * pm, "gas_fraction": (1 - share) * pm, "T": -40.0, "rho_v": 1e-7}
            vals = [float(ev(M["from_contract"][n], {**P0, **cs})) for n in FIELDS]
            fl = from_c({**P0, **cs}, pm)
            c2 = to_c({**P0, **fl})
            if not all(np.isfinite(vals + list(c2.values()))):
                edge.append((pm, share))
    print("ROUNDTRIP: 20 states, pore_mask fixed, T in deg C ; fields->contract->fields max rel err",
          {k: f"{v:.1e}" for k, v in err_fc.items()},
          "; contract->fields->contract max err (fractions abs, T and rho_v rel)", {k: f"{v:.1e}" for k, v in err_cf.items()},
          "; non-finite", nonfinite, "; grain-edge non-finite", edge,
          "; pore_mask in any map:", any("pore_mask" in s for s in list(M["to_contract"].values()) + list(M["from_contract"].values())))


# ---------------------------------------------------------------- 5. symbolic: storage derivatives and equations vs derivation
t = sp.Symbol("t")


def sym_ns():
    """sympy namespace: fields as functions of t, gradients as symbols, functions substituted in order"""
    ns = {n: sp.Symbol(n, positive=True) for n in PARAMS}
    f_t = {}
    for u in FIELDS:
        fu = sp.Function(u)(t)
        ns[u] = fu
        ns[f"{u}_t"] = sp.diff(fu, t)
        for c in "xyz":
            ns[f"grad_{u}_{c}"] = sp.Symbol(f"g{u}{c}")
    ns["pore_mask"] = sp.Symbol("P_m")
    for c in "xyz":
        ns[f"grad_pore_mask_{c}"] = sp.Symbol(f"gP{c}")
    loc = {"Max": sp.Max, "Min": sp.Min, "Abs": sp.Abs, "exp": sp.exp, "log": sp.log, "sqrt": sp.sqrt,
           "sin": sp.sin, "cos": sp.cos, "pi": sp.pi}
    for f in FUNCS:
        ns[f["name"]] = sp.sympify(f["expr"], locals={**loc, **ns})
    return ns, loc


def interior(e):
    """replace clamps by their interior branch: phi in (0,1), psi_s in (1/2,1)"""
    phi, psi = sp.Function("phi")(t), sp.Function("psi_s")(t)
    reps = {sp.Min(sp.Max(1 - phi, 0), 1): 1 - phi, sp.Min(sp.Max(psi, 0), sp.Rational(1, 2)): sp.Rational(1, 2),
            sp.Max(sp.Min(psi, 1), sp.Rational(1, 2)): psi}
    return e.xreplace(reps)


def check_storage():
    ns, loc = sym_ns()
    phi, rv, T, psi = (ns[n] for n in ("phi", "rho_v", "T_K", "psi_s"))
    p = ns
    S = interior(ns["S_sh"])
    w = p["delta_w"] + (1 - p["delta_w"]) * S
    ag = p["delta_a"] + (1 - p["delta_a"]) * (1 - phi)
    Cv = p["c_i"] * p["rho_i"] * w * phi + interior(ns["C_g"]) * w * (1 - phi) + p["c_r"] * p["rho_r"] * (1 - w)
    m_t = w * (p["rho_i"] * phi + ag * rv)
    e_t = Cv * (T - ns["T_0"]) + p["L_sub"] * w * ag * rv
    exprs = {"dm": interior(ns["dm_dt"]) - sp.diff(m_t, t),
             "de": interior(ns["de_dt"]) - sp.diff(e_t, t),
             "de-Ldm": interior(ns["de_dt"] - p["L_sub"] * ns["dm_dt"]) - (sp.diff(Cv * (T - ns["T_0"]), t) - p["L_sub"] * p["rho_i"] * sp.diff(w * phi, t))}
    # numeric evaluation at random interior states (simplify cannot always cancel the S_sh powers)
    rng = random.Random(3)
    worst = {k: 0.0 for k in exprs}
    scale = {"dm": interior(ns["dm_dt"]), "de": interior(ns["de_dt"]), "de-Ldm": interior(ns["de_dt"])}
    derivs = {sp.diff(phi, t): None, sp.diff(rv, t): None, sp.diff(T, t): None, sp.diff(psi, t): None}
    for k in range(30):
        P0 = pvals(temp0=rng.uniform(-80, 0))
        sub = {sp.Symbol(n, positive=True): v for n, v in P0.items() if n in PARAMS}
        dv = {sp.diff(phi, t): rng.uniform(-1, 1) * 1e-3, sp.diff(rv, t): rng.uniform(-1, 1) * 1e-10,
              sp.diff(T, t): rng.uniform(-1, 1) * 1e-3, sp.diff(psi, t): rng.uniform(-1, 1) * 1e-3}
        fv = {phi: rng.uniform(0.05, 0.95), rv: rng.uniform(1e-8, 1e-5), T: P0["temp0"] + 273.15 + rng.uniform(-0.5, 0.5),
              psi: rng.uniform(0.55, 0.95)}
        for key, ex in exprs.items():
            val = float(ex.subs(dv).subs(fv).subs(sub))
            sc = abs(float(scale[key].subs(dv).subs(fv).subs(sub))) + 1e-300
            worst[key] = max(worst[key], abs(val) / sc)
    r1 = sp.simplify(exprs["dm"])
    print("STORAGE: symbolic dm_dt - d_t[w(rho_i phi + a_g rho_v)] =", r1,
          "; numeric max |residual|/|term| over 30 interior states with psi_s_t != 0:", {k: f"{v:.1e}" for k, v in worst.items()},
          "(phi in (0,1), psi_s in (1/2,1))")


def check_equations():
    ns, loc = sym_ns()
    p = ns
    phi, rv, T = ns["phi"], ns["rho_v"], ns["T_K"]
    gphi = [ns[f"grad_phi_{c}"] for c in "xyz"]
    grv = [ns[f"grad_rho_v_{c}"] for c in "xyz"]
    gT = [ns[f"grad_T_K_{c}"] for c in "xyz"]
    # independent transcription of S078 S2 / S087 definitions
    W = p["W"]
    Np = sum(g ** 2 for g in gphi) + p["delta_a"] ** 2 / W ** 2
    grT = [T * grv[i] + rv * gT[i] for i in range(3)]
    Gn = sum(gphi[i] * grT[i] for i in range(3)) / Np
    ag = ns["a_g"]
    Dv = p["D_wa0"] * (T / p["T_wa0"]) ** p["n_wa"]
    J = [-Dv / T * (ag * grT[i] + (1 - ag) * gphi[i] * Gn) for i in range(3)]
    rJ = [sp.simplify(ns[f"J_{c}"] - J[i]) for i, c in enumerate("xyz")]
    # R_phi of S078 S12 (non-divergence part)
    d0 = p["gamma_iv"] * p["m_w"] / (p["rho_i"] * p["k_B"] * T)
    lam = sp.sqrt(2) * W / (6 * d0)
    U = ns["U_s"]
    Ssh = ns["S_sh"]
    F0_ref = ns["w_wt"] * ns["tau_phi"] * (sp.diff(phi, t) + ns["G_lim"]) + Ssh * 2 * phi * (1 - phi) * (1 - 2 * phi) \
        - 30 * Ssh * lam * phi ** 2 * (1 - phi) ** 2 * U - sp.sqrt(2) * W * sp.cos(p["theta"]) * phi * (1 - phi) * ns["gpsi_n"]
    F0 = sp.sympify(M["equations"]["phi"]["F0"], locals={**loc, **ns}).subs(p["c_g"], 30)
    r_phi = sp.simplify(F0 - F0_ref)
    F1phi = sp.sympify(M["equations"]["phi"]["F1"].replace("_i", "_x"), locals={**loc, **ns})
    r_phi1 = sp.simplify(F1phi - W ** 2 * Ssh * gphi[0])
    # tau_S041 and lam_c against S078 forms
    beta = sp.sqrt(2 * sp.pi * p["m_w"] / (p["k_B"] * T)) / p["alpha_c"]
    rvs = ns["rho_vs"]
    tau_ref = W ** 2 * p["rho_i"] * p["k_B"] * T * (p["rho_i"] * beta + (p["a_k"] - sp.pi / 4 * p["delta_a"]) * (p["rho_i"] - rvs) * W / Dv) / (rvs * p["gamma_iv"] * p["m_w"])
    r_tau = sp.simplify(ns["tau_S041"] - tau_ref)
    r_lam = sp.simplify(ns["lam_c"] - sp.sqrt(2) * W * p["rho_i"] * p["k_B"] * T / (6 * p["gamma_iv"] * p["m_w"]))
    # mass and energy: F0 - div F1 with F1 the physical flux; R_e - L R_m
    Fm = [sp.sympify(s, locals={**loc, **ns}) for s in M["equations"]["rho_v"]["F1"]]
    Fe = [sp.sympify(s, locals={**loc, **ns}) for s in M["equations"]["T_K"]["F1"]]
    r_flux = [sp.simplify(Fm[i] - Ssh * J[i]) for i in range(3)]
    r_eflux = [sp.simplify(Fe[i] - (-ns["k_v"] * gT[i] + p["L_sub"] * Fm[i])) for i in range(3)]
    F0m = sp.sympify(M["equations"]["rho_v"]["F0"], locals={**loc, **ns})
    F0e = sp.sympify(M["equations"]["T_K"]["F0"], locals={**loc, **ns})
    r_m = sp.simplify(F0m + ns["dm_dt"])
    r_e = sp.simplify(F0e + ns["de_dt"])
    # psi_s equation
    F0p = sp.sympify(M["equations"]["psi_s"]["F0"], locals={**loc, **ns})
    r_psi = sp.simplify(F0p - (ns["psi_s"] - ns["pore_mask"]))
    print("EQUATIONS: J - S078 S2 =", rJ, "; R_phi F0 - S078 S12 =", r_phi, "; F1_phi - W^2 S_sh dphi =", r_phi1,
          "; tau_S041 - S078 =", r_tau, "; lam_c - S087 =", r_lam,
          "; F1_m - S_sh J =", r_flux, "; F1_e - (-k dT + L F1_m) =", r_eflux,
          "; F0_m + dm_dt =", r_m, "; F0_e + de_dt =", r_e, "; F0_psi - (psi_s - P_m) =", r_psi)


# ---------------------------------------------------------------- 6. resolution lengths
def check_resolution():
    out = []
    ok = True
    for th_deg in np.linspace(20, 160, 29):
        for temp0 in (-80.0, -40.0, 0.0):
            for ac in (1e-4, 1e-3, 1.0):
                P0 = pvals(temp0=temp0, alpha_c=ac, theta=th_deg * math.pi / 180)
                for n in ("W", "xi_g", "ell_s"):
                    r = PARAMS[n]["resolution"]
                    lo, hi = (float(ev(s, P0)) for s in r["bounds"])
                    c = float(ev(r["choice"], P0))
                    if not (lo <= c * (1 + 1e-14) and c <= hi * (1 + 1e-14)):
                        ok = False
                        out.append((n, th_deg, lo, c, hi))
    P0 = pvals(theta=20 * math.pi / 180)
    vals = {n: [float(ev(s, P0)) for s in PARAMS[n]["resolution"]["bounds"]] + [float(ev(PARAMS[n]["resolution"]["choice"], P0))] for n in ("W", "xi_g", "ell_s")}
    print("RESOLUTION: choice inside bounds for theta 20-160 deg, all T and alpha_c:", ok, out[:3],
          "; at 20 deg [lo, hi, choice] um:", {k: [f"{x*1e6:.4f}" for x in v] for k, v in vals.items()},
          "; mesh 600 x 320 at h = 0.15 um: L =", 600 * H * 1e6, "x", 320 * H * 1e6, "um ; elements_per_length",
          [PARAMS[n]["resolution"]["elements_per_length"] for n in ("W", "xi_g", "ell_s")])


# ---------------------------------------------------------------- 7. test ranges, bounds, guards, finiteness
def check_ranges():
    rng = random.Random(7)
    active, nonfin, outside = [], 0, []
    for k in range(4000):
        temp0 = rng.uniform(-80, 0)
        P0 = pvals(temp0=temp0, alpha_c=10 ** rng.uniform(-4, 0), theta=rng.uniform(20, 160) * math.pi / 180)
        P0["pore_mask"] = rng.random()
        st = {}
        for f in M["fields"]:
            lo, hi = (float(ev(str(s), P0)) for s in f["test_range"])
            st[f["name"]] = rng.uniform(lo, hi)
            if "bounds" in f:
                blo, bhi = (float(ev(str(s), P0)) for s in f["bounds"])
                if not (blo < lo and hi < bhi):
                    outside.append(f["name"])
            for c in "xyz":
                st[f"grad_{f['name']}_{c}"] = rng.uniform(-1, 1) * (hi - lo) / 1e-6
            st[f"{f['name']}_t"] = rng.uniform(-1, 1) * 1e-3 * (hi - lo)
        for c in "xyz":
            st[f"grad_pore_mask_{c}"] = rng.uniform(-1, 1) / 1e-6
        ns = {**P0, **st}
        for f in FUNCS:
            ns[f["name"]] = ev(f["expr"], ns)
        lu = ns["lam_c"] * ns["U_s"]
        if abs(lu) >= ns["s_cap"]:
            active.append("s_bar")
        if ns["eps_v"] * ns["rho_vs"] / max(ns["rho_v"], ns["rho_fl"]) - 1 >= 0:
            active.append("G_lim")
        if ns["rho_v"] <= ns["rho_fl"]:
            active.append("rho_fl")
        vals = [ev(eq["F0"], ns) for eq in M["equations"].values()]
        for eq in M["equations"].values():
            F1 = eq["F1"]
            vals += [ev(s, ns) for s in (F1 if isinstance(F1, list) else [F1.replace("_i", "_x")])]
        vals += [ns[f["name"]] for f in FUNCS]
        if not all(np.isfinite(np.asarray(vals, dtype=float))):
            nonfin += 1
    print("RANGES: 4000 random test states ; guards active", sorted(set(active)), "; non-finite states", nonfin,
          "; test_range not strictly inside bounds", sorted(set(outside)))


def check_fnames():
    """functions depending (transitively) on W, xi_g or ell_s, and the input step whose symbol list defines each name"""
    steps = {}
    for s in ("S078", "S085", "S087", "S091", "S103"):
        d = json.load(open(os.path.join(ROOT, "inputs", f"{s}_answer.json")))
        steps[s] = {x["name"] for x in d["symbols"]}
    dep = {}
    for f in FUNCS:
        toks = set(NAME_RE.findall(f["expr"]))
        dep[f["name"]] = bool(toks & {"W", "xi_g", "ell_s"}) or any(dep.get(tk, False) for tk in toks)
    res, missing = {}, []
    for f in FUNCS:
        where = [s for s, names in steps.items() if f["name"] in names]
        if dep[f["name"]]:
            res[f["name"]] = where
            if not where:
                missing.append(f["name"])
    others = [f["name"] for f in FUNCS if not dep[f["name"]] and not any(f["name"] in n for n in steps.values())]
    print("FNAMES: depending on W/xi_g/ell_s:", len(res), "; without a defining input step:", missing,
          "; w_dot present:", "w_dot" in FNAMES, "; w_dt defined in:", res.get("w_dt"),
          "; other functions not named in an input step:", others)


if __name__ == "__main__":
    check_fnames()
    check_names()
    check_params()
    check_units()
    check_roundtrip()
    check_storage()
    check_equations()
    check_resolution()
    check_ranges()
