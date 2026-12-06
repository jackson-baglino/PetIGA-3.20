"""Checks for S018: saturation vapor density over flat ice, rho_vsI(T), T in degC."""
import json
import math
import sympy as sp
import pint

P = {k: v["value"] for k, v in json.load(open("inputs/parameters.json"))["parameters"].items()}
ureg = pint.UnitRegistry()
Q = ureg.Quantity

# symbols
TK, T, T0, Tabs0 = sp.symbols("T_K T T0 T_abs0", positive=True)
K0, K1, K2, K3, K4, K5 = sp.symbols("K0 K1 K2 K3 K4 K5")
rho_a, b, p_atm, p, p0, rho_vs = sp.symbols("rho_a b p_atm p_vs p_vs0 rho_vs", positive=True)
Pa1 = sp.Symbol("p_unit", positive=True)  # 1 Pa, used only to state the solver law
K1u = sp.Symbol("T_unit", positive=True)  # 1 K, used only to state the solver law


def X(Tk):
    """Exponent of the solver's ASHRAE law, T in K made dimensionless by 1 K."""
    return K0 / Tk + K1 + K2 * Tk + K3 * Tk**2 + K4 * Tk**3 + K5 * sp.log(Tk)


def pvs_num(Tk):
    k = [P[f"ashrae_K{i}"] for i in range(6)]
    return math.exp(k[0] / Tk + k[1] + k[2] * Tk + k[3] * Tk**2 + k[4] * Tk**3 + k[5] * math.log(Tk))


def rhovs_solver_num(Tk):
    pv = pvs_num(Tk)
    return P["rho_a"] * P["b_vs"] * pv / (P["p_atm"] - pv)


def Eexpr(Tk):
    return sp.exp(K0 * (1 / Tk - 1 / T0) + K2 * (Tk - T0) + K3 * (Tk**2 - T0**2)
                  + K4 * (Tk**3 - T0**3) + K5 * sp.log(Tk / T0))


def rhovsI_expr(Tc):
    E = Eexpr(Tc + Tabs0)
    return rho_a * b * rho_vs * E / (rho_a * b + rho_vs * (1 - E))


def subsP():
    return {K0: P["ashrae_K0"], K1: P["ashrae_K1"], K2: P["ashrae_K2"], K3: P["ashrae_K3"],
            K4: P["ashrae_K4"], K5: P["ashrae_K5"], rho_a: P["rho_a"], b: P["b_vs"],
            rho_vs: P["rho_vs"], T0: P["T0"], Tabs0: P["T_abs0"], p_atm: P["p_atm"]}


def check_s1():
    # solver law at T0 reproduces parameters.json rho_vs; units of humidity-ratio form
    r = rhovs_solver_num(P["T0"])
    u = (Q(1.341, "kg/m^3") * Q(0.62, "") * Q(100, "Pa") / (Q(101325, "Pa") - Q(100, "Pa"))).to_base_units().units
    print(f"S1: solver law rho_vs(T0) = {r:.16g} ; parameters.json rho_vs = {P['rho_vs']:.16g} ; "
          f"rel diff = {abs(r / P['rho_vs'] - 1):.2e} ; p_vs(T0) = {pvs_num(P['T0']):.6g} Pa ; units rho_a b p/(p_atm-p): {u}")


def check_s2():
    # degC -> K
    t = Q(-20.0, "degC").to("K").magnitude
    print(f"S2: -20 degC in K (pint) = {t:.6g} ; T0 - T_abs0 = {P['T0'] - P['T_abs0']:.6g} degC")


def check_s3():
    # ratio p_vs(T)/p_vs(T0) = E: K1 and the units scales cancel
    ratio = sp.exp(X(TK) - X(T0))
    diff = sp.simplify(sp.expand_log(sp.log(ratio) - sp.log(Eexpr(TK)), force=True))
    # units: each term of the exponent dimensionless when K0[K], K2[1/K], K3[1/K^2], K4[1/K^3], K5[1]
    terms = [Q(-5865, "K") * (1 / Q(250, "K") - 1 / Q(253.15, "K")),
             Q(0.01375, "1/K") * (Q(250, "K") - Q(253.15, "K")),
             Q(-3.403e-5, "1/K^2") * (Q(250, "K")**2 - Q(253.15, "K")**2),
             Q(2.697e-8, "1/K^3") * (Q(250, "K")**3 - Q(253.15, "K")**3),
             Q(0.6918, "") * math.log(250 / 253.15)]
    us = [str(q.to_base_units().units) for q in terms]
    print(f"S3: ln(p_vs(T)/p_vs(T0)) - ln E = {diff} ; exponent term units: {us}")


def check_s4():
    # invert rho_vs = rho_a b p0/(p_atm - p0) for p0
    sol = sp.solve(sp.Eq(rho_vs, rho_a * b * p0 / (p_atm - p0)), p0)
    p0v = float(sol[0].subs(subsP()))
    print(f"S4: p_vs0 = {sol[0]} ; numeric = {p0v:.10g} Pa ; solver p_vs(T0) = {pvs_num(P['T0']):.10g} Pa")


def check_s5():
    # substitute p_vs = p0 E with p0 from S4 into rho_a b p/(p_atm - p)
    E = sp.Symbol("E", positive=True)
    p0s = rho_vs * p_atm / (rho_a * b + rho_vs)
    lhs = rho_a * b * p0s * E / (p_atm - p0s * E)
    rhs = rho_a * b * rho_vs * E / (rho_a * b + rho_vs * (1 - E))
    d = sp.simplify(lhs - rhs)
    at1 = sp.simplify(rhs.subs(E, 1))
    u = (Q(1.341, "kg/m^3") * Q(0.62, "") * Q(8.5e-4, "kg/m^3") /
         (Q(1.341, "kg/m^3") * Q(0.62, "") + Q(8.5e-4, "kg/m^3") * Q(0.1, ""))).to_base_units().units
    print(f"S5: lhs - rhs = {d} ; p_atm in rhs: {rhs.has(p_atm)} ; rhs(E=1) = {at1} ; units: {u}")


def check_s6():
    # final closed form vs solver law at several T (degC); and the value at T0 - T_abs0
    f = sp.lambdify(T, rhovsI_expr(T).subs(subsP()), "math")
    rows = []
    for Tc in [-60.0, -40.0, -25.0, -20.0, -15.0, -5.0, 0.0]:
        a = f(Tc)
        s = rhovs_solver_num(Tc + P["T_abs0"])
        rows.append(f"{Tc:g}C: {a:.6e} rel {abs(a / s - 1):.1e}")
    print("S6: closed form vs solver law: " + " ; ".join(rows) +
          f" ; rho_vsI(T0 - T_abs0) - rho_vs = {f(P['T0'] - P['T_abs0']) - P['rho_vs']:.1e}")


def check_s7():
    # consistency with Clausius-Clapeyron: d ln rho_vsI/dT at T0 vs L/(R_v T0^2) (x p_atm/(p_atm-p) factor)
    expr = rhovsI_expr(T).subs(subsP())
    dln = float(sp.diff(sp.log(expr), T).subs(T, P["T0"] - P["T_abs0"]))
    cc = P["L_sub"] / (P["R_v"] * P["T0"]**2)
    pv = pvs_num(P["T0"])
    corr = P["p_atm"] / (P["p_atm"] - pv)
    cc_full = cc * corr - 1 / P["T0"] * 0  # ideal-gas rho = p/(R_v T) would subtract 1/T; humidity-ratio form does not
    print(f"S7: d ln rho_vsI/dT at T0 = {dln:.5f} 1/K ; L/(R_v T0^2) = {cc:.5f} 1/K ; times p_atm/(p_atm-p_vs) = {cc_full:.5f} 1/K ; "
          f"rel diff = {dln / cc_full - 1:.3f} ; units L/(R_v T^2): {(Q(1, 'J/kg') / (Q(1, 'J/kg/K') * Q(1, 'K')**2)).to_base_units().units}")


def check_s8():
    # Gibbs-Thomson: S017 drive vanishes iff sigma = d0 kappa at v_n = 0 -> rho_v = rho_vsI (1 + d0 kappa)
    rv, rs, d0, kap = sp.symbols("rho_v rho_vsI d0 kappa", positive=True)
    sigma = (rv - rs) / rs
    sol = sp.solve(sp.Eq(sigma, d0 * kap), rv)[0]
    flat = sp.solve(sp.Eq(sigma, 0), rv)[0]
    # S017 result string contains rho_vsI(T(x, y, z, t)) as the declared function
    s17 = json.load(open("inputs/S017_answer.json"))["result_expr"]
    print(f"S8: rho_v at sigma = d0 kappa: {sol} ; flat: rho_v = {flat} ; "
          f"S017 uses rho_vsI(T(x, y, z, t)): {'rho_vsI(T(x, y, z, t))' in s17} ; "
          f"S017 uses rho_vs constant: {'rho_vs/rho_i' in s17} ; d0 kappa at kappa=1e4 1/m: {P['d0'] * 1e4:.2e}")


def check_s9():
    th = P["theta"]
    c = math.cos(math.radians(th))
    print(f"S9: theta = {th} deg ; cos(theta) = {c:.3e} ; cos_theta in parameters.json: {'cos_theta' in P}")


def check_result():
    Tf = sp.Function("T")
    x, y, z, t = sp.symbols("x y z t")
    rhovsI = sp.Function("rho_vsI")
    names = {"T": Tf, "rho_vsI": rhovsI, "x": x, "y": y, "z": z, "t": t, "exp": sp.exp, "log": sp.log}
    for k in ["rho_a", "b_vs", "rho_vs", "T0", "T_abs0", "ashrae_K0", "ashrae_K2", "ashrae_K3", "ashrae_K4", "ashrae_K5"]:
        names[k] = sp.Symbol(k)
    s = open("scratch/result.txt").read().strip()
    R = sp.sympify(s, locals=names)
    vals = {sp.Symbol(k): P[k] for k in ["rho_a", "b_vs", "rho_vs", "T0", "T_abs0", "ashrae_K0", "ashrae_K2",
                                         "ashrae_K3", "ashrae_K4", "ashrae_K5"]}
    Tc = -12.5
    R1 = R.subs(vals).subs(Tf(x, y, z, t), Tc)
    rhs = -(R1.subs(rhovsI(Tc), 0))
    print(f"RESULT: parsed ; free symbols {sorted(map(str, R.free_symbols))} ; "
          f"rho_vsI(-12.5 C) from result = {float(rhs):.6e} ; solver = {rhovs_solver_num(Tc + P['T_abs0']):.6e}")


if __name__ == "__main__":
    for fn in [check_s1, check_s2, check_s3, check_s4, check_s5, check_s6, check_s7, check_s8, check_s9, check_result]:
        fn()
