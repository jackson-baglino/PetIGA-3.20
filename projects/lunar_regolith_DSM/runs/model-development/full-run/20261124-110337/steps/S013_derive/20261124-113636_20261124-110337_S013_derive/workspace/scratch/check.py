"""Checks for the water (vapor + ice) mass balance of candidate C, one function per step."""
import json
import sympy as sp
import pint

ureg = pint.UnitRegistry()
Q = ureg.Quantity

x, y, z, t = sp.symbols("x y z t", real=True)
X = (x, y, z)
psi = sp.Function("psi")(x, y, z)            # fixed in time
phi = sp.Function("phi")(x, y, z, t)
rho_v = sp.Function("rho_v")(x, y, z, t)
T = sp.Function("T")(x, y, z, t)
Dv = sp.Function("D_v")
rho_i = sp.Symbol("rho_i", positive=True)

P = json.load(open("inputs/parameters.json"))["parameters"]

# unit quantities (one per symbol)
U = dict(
    psi=Q(1, ""), phi=Q(1, ""), rho_v=Q(1, "kg/m^3"), rho_i=Q(1, "kg/m^3"),
    D_v=Q(1, "m^2/s"), t=Q(1, "s"), L=Q(1, "m"),
)


def div(F):
    return sum(sp.diff(F[k], X[k]) for k in range(3))


def grad(f):
    return [sp.diff(f, xx) for xx in X]


def same_units(terms, name):
    base = terms[0].to_base_units().units
    for q in terms:
        assert q.to_base_units().units == base, (name, q, base)
    return str(base)


# ---------------------------------------------------------------- S1
def check_s1():
    f_ice, f_gas, f_grain = psi * phi, psi * (1 - phi), 1 - psi
    assert sp.simplify(f_ice + f_gas + f_grain - 1) == 0
    # round trip where psi > 0
    psi_back = f_ice + f_gas
    phi_back = f_ice / (f_ice + f_gas)
    assert sp.simplify(psi_back - psi) == 0
    assert sp.simplify(phi_back - phi) == 0
    print("S1: f_ice+f_gas+f_grain = 1; round trip psi = f_ice+f_gas, phi = f_ice/(f_ice+f_gas) exact (psi>0)")


# ---------------------------------------------------------------- S2
def check_s2():
    W = psi * (rho_i * phi + (1 - phi) * rho_v)
    # pure gas, pure ice, pure grain limits
    assert sp.simplify(W.subs(phi, 0).subs(psi, 1) - rho_v) == 0
    assert sp.simplify(W.subs(phi, 1).subs(psi, 1) - rho_i) == 0
    assert W.subs(psi, 0) == 0
    u = same_units([U["psi"] * U["rho_i"] * U["phi"], U["psi"] * U["phi"] * U["rho_v"]], "S2")
    print("S2: W limits gas->rho_v, ice->rho_i, grain->0; units", u)


# ---------------------------------------------------------------- S3
def check_s3():
    u = same_units([U["psi"] * U["phi"] * U["D_v"] * U["rho_v"] / U["L"],
                    Q(1, "kg m^-2 s^-1")], "S3")
    print("S3: J = -psi(1-phi) D_v grad rho_v has units", u)


# ---------------------------------------------------------------- S4
def check_s4():
    # product rule psi div j = div(psi j) - j . grad psi, for arbitrary j
    j = [sp.Function(f"j{k}")(x, y, z, t) for k in range(3)]
    lhs = psi * div(j)
    rhs = div([psi * jk for jk in j]) - sum(j[k] * grad(psi)[k] for k in range(3))
    assert sp.simplify(sp.expand(lhs - rhs)) == 0
    # with j tangential to the grain surface (j . grad psi = 0), e.g. psi = psi(x), j = (0, j1, j2)
    psix = sp.Function("psi")(x)
    jt = [0, j[1], j[2]]
    assert sp.simplify(psix * div(jt) - div([psix * c for c in jt])) == 0
    print("S4: psi div j = div(psi j) - j.grad psi (identity); with j.grad psi = 0, psi div j = div(psi j)")


# ---------------------------------------------------------------- S5 (1D numerical: no flux through the grain)
def check_s5():
    import numpy as np
    eps = P["eps"]["value"]
    D = P["D_v"]["value"]
    xs = np.linspace(-20e-6, 20e-6, 4001)
    psi_n = 1.0 / (1.0 + np.exp(xs / eps))        # pore at x<0, grain at x>0
    phi_n = np.zeros_like(xs)                     # all gas
    rv = 8.5e-4 * (1 + 0.1 * np.sin(1e5 * xs))   # arbitrary vapor field
    F1 = psi_n * (1 - phi_n) * D * np.gradient(rv, xs)
    print("S5: |F1| at x = -20 um (pore) = %.3e, at x = +20 um (grain) = %.3e kg m^-2 s^-1"
          % (abs(F1[0]), abs(F1[-1])))
    assert abs(F1[-1]) < 1e-9 * abs(F1).max()


# ---------------------------------------------------------------- S6/S7: ice and vapor balances, exchange term
def check_s6():
    F1 = [psi * (1 - phi) * Dv(T) * g for g in grad(rho_v)]
    mdot = psi * rho_i * sp.diff(phi, t)
    R_vap = sp.diff(psi * (1 - phi) * rho_v, t) - div(F1) + mdot
    R_ice = sp.diff(psi * rho_i * phi, t) - mdot
    R_tot = sp.diff(psi * (rho_i * phi + (1 - phi) * rho_v), t) - div(F1)
    assert sp.simplify(R_vap + R_ice - R_tot) == 0
    u = same_units([U["psi"] * U["rho_i"] * U["phi"] / U["t"], Q(1, "kg m^-3 s^-1")], "S6")
    print("S6: R_vapor + R_ice - R_total = 0 exactly; mdot units", u)


def check_s8():
    R_tot = sp.diff(psi * (rho_i * phi + (1 - phi) * rho_v), t) \
        - div([psi * (1 - phi) * Dv(T) * g for g in grad(rho_v)])
    R_exp = psi * (rho_i - rho_v) * sp.diff(phi, t) + psi * (1 - phi) * sp.diff(rho_v, t) \
        - div([psi * (1 - phi) * Dv(T) * g for g in grad(rho_v)])
    assert sp.simplify(sp.expand(R_tot - R_exp)) == 0
    us = same_units([U["psi"] * U["rho_i"] * U["phi"] / U["t"],
                     U["psi"] * U["rho_v"] * U["phi"] / U["t"],
                     U["psi"] * U["phi"] * U["rho_v"] / U["t"],
                     U["psi"] * U["phi"] * U["D_v"] * U["rho_v"] / U["L"] ** 2], "S8")
    print("S8: product rule (dpsi/dt = 0) gives expanded R; all 4 terms in", us)


# ---------------------------------------------------------------- S9: global conservation, periodic 1D box
def check_s9():
    xx, tt = sp.symbols("x t", real=True)
    Lb = 2 * sp.pi
    psi1 = sp.Rational(1, 2) + sp.Rational(2, 5) * sp.cos(xx)
    phi1 = sp.Rational(1, 2) + sp.Rational(1, 4) * sp.sin(xx - tt)
    rv1 = 3 + sp.cos(2 * xx) * sp.exp(-tt)
    T1 = sp.sin(xx)
    D1 = 1 + T1 ** 2  # any positive D(T)
    F1 = psi1 * (1 - phi1) * D1 * sp.diff(rv1, xx)
    W = psi1 * (rho_i * phi1 + (1 - phi1) * rv1)
    # if R = 0 then dW/dt = dF1/dx; integral of dF1/dx over the period is zero
    I_div = sp.integrate(sp.diff(F1, xx), (xx, 0, Lb))
    assert sp.simplify(I_div) == 0
    print("S9: integral over a periodic cell of div F1 =", sp.simplify(I_div), "=> d/dt int W dx = 0")


# ---------------------------------------------------------------- S10: reduction to Moure & Fu Eq. 14 (dry), psi = 1
def check_s10():
    phi_a = 1 - phi
    rho_SE = rho_i  # no liquid water: Moure & Fu Eq. 17 side phi_w = 0
    MF = sp.diff(phi_a * rho_v, t) - div([phi_a * Dv(T) * g for g in grad(rho_v)]) - rho_SE * sp.diff(phi_a, t)
    ours = (psi * (rho_i - rho_v) * sp.diff(phi, t) + psi * (1 - phi) * sp.diff(rho_v, t)
            - div([psi * (1 - phi) * Dv(T) * g for g in grad(rho_v)]))
    ours1 = ours.subs(psi, 1).doit()
    assert sp.simplify(sp.expand(ours1 - MF)) == 0
    print("S10: R(psi=1) - [M&F Eq.14 with phi_a = 1-phi, rho_SE = rho_i] = 0")


# ---------------------------------------------------------------- S11: comparison with Kaempfer & Plapp Eq. 35
def check_s11():
    phiKP = 2 * phi - 1
    DKP = Dv(T) * (1 - phiKP) / 2
    assert sp.simplify(DKP - Dv(T) * (1 - phi)) == 0
    c = sp.Symbol("c")  # rho_vs(T0): constant shift, rho_i u = rho_v - c in the gas
    u = (rho_v - c) / rho_i
    KP = sp.diff(u, t) - div([DKP * g for g in grad(u)]) + sp.Rational(1, 2) * sp.diff(phiKP, t)
    ours1 = (sp.diff((rho_i * phi + (1 - phi) * rho_v), t)
             - div([(1 - phi) * Dv(T) * g for g in grad(rho_v)]))
    diff = sp.simplify(sp.expand(ours1 - rho_i * KP))
    target = -sp.diff(phi * rho_v, t)
    assert sp.simplify(sp.expand(diff - target)) == 0
    print("S11: R(psi=1) - rho_i*[K&P Eq.35 residual] =", sp.simplify(diff))
    # relative size of the extra term at a moving front: rho_v/rho_i
    print("     rho_vs/rho_i = %.3e" % (P["rho_vs"]["value"] / P["rho_i"]["value"]))


def check_s12():
    # D_v(T) with T in degC, from parameters.json defined_by
    Tc = -20.0
    Dval = P["D_v0"]["value"] * ((Tc + P["T_abs0"]["value"]) / P["T_abs0"]["value"]) ** P["D_exp"]["value"]
    print("S12: D_v(-20 C) = %.6e vs parameters.json D_v = %.6e" % (Dval, P["D_v"]["value"]))
    assert abs(Dval / P["D_v"]["value"] - 1) < 1e-9


if __name__ == "__main__":
    for f in [check_s1, check_s2, check_s3, check_s4, check_s5, check_s6, check_s8,
              check_s9, check_s10, check_s11, check_s12]:
        f()
