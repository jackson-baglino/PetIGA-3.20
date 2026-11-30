"""Checks for S022: unit-clean rewrite of the ASHRAE saturation vapor density law."""
import json
import math
import numpy as np
import sympy as sp
import pint

ureg = pint.UnitRegistry()
Q = ureg.Quantity
P = {k: v for k, v in json.load(open("inputs/parameters.json"))["parameters"].items()}
val = lambda k: P[k]["value"]

K0v, K1v, K2v, K3v, K4v, K5v = [val(f"ashrae_K{i}") for i in range(6)]
T_abs0v, T0v = val("T_abs0"), val("T0")
rho_av, bv, p_atmv, rho_vs0v = val("rho_a"), val("b_vs"), val("p_atm"), val("rho_vs")

# unit-carrying quantities, units exactly as parameters.json declares them
K0 = Q(K0v, P["ashrae_K0"]["units"])
K1 = Q(K1v, "dimensionless")
K2 = Q(K2v, "K^-1")
K3 = Q(K3v, "K^-2")
K4 = Q(K4v, "K^-3")
K5 = Q(K5v, "dimensionless")
T_abs0 = Q(T_abs0v, P["T_abs0"]["units"])
T0 = Q(T0v, P["T0"]["units"])
rho_a = Q(rho_av, "kg m^-3")
b = Q(bv, "dimensionless")
p_atm = Q(p_atmv, "Pa")
rho_vs0 = Q(rho_vs0v, "kg m^-3")


# ---------- original solver law (plain numbers, T in degC) ----------
def pvs_orig(Tc):
    TK = Tc + T_abs0v
    return np.exp(K0v / TK + K1v + K2v * TK + K3v * TK**2 + K4v * TK**3 + K5v * np.log(TK))


def rhovs_orig(Tc):
    p = pvs_orig(Tc)
    return rho_av * bv * p / (p_atmv - p)


# ---------- rewritten law ----------
def X_new(Tc):
    TK = Tc + T_abs0v
    return (TK / T0v) ** K5v * np.exp(K0v * (1 / TK - 1 / T0v) + K2v * (TK - T0v)
                                      + K3v * (TK**2 - T0v**2) + K4v * (TK**3 - T0v**3))


def rhovs_new(Tc):
    X = X_new(Tc)
    return rho_av * bv * rho_vs0v * X / (rho_av * bv + rho_vs0v * (1 - X))


def check_s1():
    TK = Q(-20.0, "delta_degC") + T_abs0  # T (degC value, a difference from 0 degC) + T_abs0 -> K
    terms = {"K0/T_K": K0 / TK, "K1": K1, "K2 T_K": K2 * TK, "K3 T_K^2": K3 * TK**2,
             "K4 T_K^3": K4 * TK**3}
    out = []
    for n, q in terms.items():
        out.append(f"{n}: {q.to_base_units().units} dimensionless={q.dimensionless}")
    out.append(f"T+T_abs0 units = {TK.to('K').units}; T_abs0 units = {T_abs0.units}")
    try:
        np.log(TK.magnitude) * ureg.dimensionless
        ok = TK.dimensionless
    except Exception as e:
        ok = str(e)
    out.append(f"ln(T_K): argument dimensionless = {TK.dimensionless} (the defect)")
    out.append("exp(...) is dimensionless, but p_vs is in Pa: implicit factor 1 Pa (the defect)")
    print("S1: " + "; ".join(out))


def check_s3():
    # reference-difference: law(T) - law(T0) symbolically
    TK, T0s, k0, k1, k2, k3, k4, k5 = sp.symbols("T_K T_0 k0 k1 k2 k3 k4 k5", positive=True)
    law = lambda Tt: k0 / Tt + k1 + k2 * Tt + k3 * Tt**2 + k4 * Tt**3 + k5 * sp.log(Tt)
    diff = law(TK) - law(T0s)
    target = (k0 * (1 / TK - 1 / T0s) + k2 * (TK - T0s) + k3 * (TK**2 - T0s**2)
              + k4 * (TK**3 - T0s**3) + k5 * sp.log(TK / T0s))
    r = sp.simplify(sp.expand_log(diff - target, force=True))
    # units of each term of the new exponent
    TKq = Q(-20.0, "delta_degC") + T_abs0
    us = [K0 * (1 / TKq - 1 / T0), K2 * (TKq - T0), K3 * (TKq**2 - T0**2), K4 * (TKq**3 - T0**3), TKq / T0]
    print(f"S3: law(T)-law(T0) - target = {r}; K1 cancels: {sp.diff(diff, k1)}; "
          f"units of [K0(1/TK-1/T0), K2(TK-T0), K3(TK^2-T0^2), K4(TK^3-T0^3), TK/T0] = "
          f"{[str(u.to_base_units().units) or '1' for u in us]} dimensionless={[u.dimensionless for u in us]}")


def check_s5():
    rv, ra, bb, pa, p = sp.symbols("rho_vs0 rho_a b p_atm p", positive=True)
    sol = sp.solve(sp.Eq(rv, ra * bb * p / (pa - p)), p)
    target = pa * rv / (ra * bb + rv)
    p0 = p_atm * rho_vs0 / (rho_a * b + rho_vs0)
    p0_orig = pvs_orig(T0v - T_abs0v)
    lnchk = math.log(p0.to("Pa").magnitude) - (K0v / T0v + K1v + K2v * T0v + K3v * T0v**2
                                                + K4v * T0v**3 + K5v * math.log(T0v))
    print(f"S5: solve -> {sol}; minus target = {sp.simplify(sol[0]-target)}; p_vs(T0) = {p0.to('Pa'):.10g} "
          f"(units {p0.to_base_units().units}); ASHRAE at T0 = {p0_orig:.10g} Pa; rel diff = "
          f"{(p0.to('Pa').magnitude-p0_orig)/p0_orig:.2e}; ln-law residual incl. K1 = {lnchk:.2e}")


def check_s6():
    X, rv, ra, bb, pa = sp.symbols("X rho_vs0 rho_a b p_atm", positive=True)
    p = pa * rv / (ra * bb + rv) * X
    rho = ra * bb * p / (pa - p)
    target = ra * bb * rv * X / (ra * bb + rv * (1 - X))
    print(f"S6: rho_a b p/(p_atm-p) - target = {sp.simplify(rho - target)}; d/dp_atm = "
          f"{sp.simplify(sp.diff(rho, pa))}; value at X=1: {sp.simplify(rho.subs(X, 1))}")


def check_s7():
    # strict unit check of every summed term in the final form
    for Tc in (-40.0, -20.0, 0.0):
        TKq = Q(Tc, "delta_degC") + T_abs0
        expo = K0 * (1 / TKq - 1 / T0) + K2 * (TKq - T0) + K3 * (TKq**2 - T0**2) + K4 * (TKq**3 - T0**3)
        base = TKq / T0
        X = (base.to("dimensionless").magnitude ** K5.magnitude) * math.exp(expo.to("dimensionless").magnitude)
        Xq = Q(X, "dimensionless")
        num = rho_a * b * rho_vs0 * Xq
        d1, d2 = rho_a * b, rho_vs0 * (1 - Xq)
        res = num / (d1 + d2)
    print(f"S7: exponent dimensionless={expo.dimensionless}; power base dimensionless={base.dimensionless}; "
          f"exponent K5 dimensionless={K5.dimensionless}; denominator terms units "
          f"[{d1.units}, {d2.units}] same={d1.dimensionality == d2.dimensionality}; result units {res.units}")


def check_s8():
    Tc = np.linspace(2 * (T0v - T_abs0v), 0.0, 4001)
    a, n = rhovs_orig(Tc), rhovs_new(Tc)
    rel = np.max(np.abs(n - a) / a)
    print(f"S8: T in [{Tc[0]:.2f}, {Tc[-1]:.2f}] degC, 4001 samples: max rel diff = {rel:.2e}; "
          f"rho_vs range new [{n.min():.6e}, {n.max():.6e}] kg/m3; at T0: new {rhovs_new(T0v - T_abs0v):.12e} "
          f"orig {rhovs_orig(T0v - T_abs0v):.12e} param {rho_vs0v:.12e}")


def check_s9():
    o, n = rhovs_orig(0.0), rhovs_new(0.0)
    print(f"S9: rho_v_test_hi = rho_vs(0 degC): orig {o:.9e}, new {n:.9e}, rel diff {(n-o)/o:.2e}; "
          f"S020 printed 5.047249e-03")


def check_names():
    import builtins
    names = ["rho_vs", "rho_vs0", "rho_a", "b_vs", "T", "T_abs0", "T0", "K0", "K2", "K3", "K4", "K5",
             "x", "y", "z", "t"]
    bad = [nm for nm in names if (hasattr(sp, nm) and nm not in ("T",)) or hasattr(builtins, nm)]
    # sympify the result string
    T = sp.Function("T")
    rho_vs = sp.Function("rho_vs")
    loc = {nm: sp.Symbol(nm) for nm in names if nm not in ("T", "rho_vs")}
    loc.update(T=T, rho_vs=rho_vs)
    expr = sp.sympify(open("scratch/result.txt").read().strip(), locals=loc)
    free = sorted(str(s) for s in expr.free_symbols)
    # numeric: at T = -20 degC residual should be ~0 when rho_vs(T) := parameters value
    sub = {loc[k]: v for k, v in dict(rho_vs0=rho_vs0v, rho_a=rho_av, b_vs=bv, T_abs0=T_abs0v, T0=T0v,
                                       K0=K0v, K2=K2v, K3=K3v, K4=K4v, K5=K5v).items()}
    tt = T(*sp.symbols("x y z t"))
    e = expr.subs(sub)
    vals = []
    for Tc in (-40.0, -20.0, 0.0):
        r = e.subs(rho_vs(tt), rhovs_orig(Tc)).subs(tt, Tc)
        vals.append(float(r) / rhovs_orig(Tc))
    print(f"NAMES: clashes {bad}; free symbols {free}; R/rho_vs with original law at -40,-20,0 C = "
          f"{['%.1e' % v for v in vals]}")


if __name__ == "__main__":
    for f in (check_s1, check_s3, check_s5, check_s6, check_s7, check_s8, check_s9, check_names):
        f()
