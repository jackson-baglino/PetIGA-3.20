"""Checks for the S015 energy-equation derivation (smoothed-boundary model B)."""
import json
import sympy as sp
import pint

ureg = pint.UnitRegistry()
P = json.load(open("inputs/parameters.json"))["parameters"]
val = {k: v["value"] for k, v in P.items()}

x, y, z, t = sp.symbols("x y z t")
X = (x, y, z)
phi = sp.Function("phi")(x, y, z, t)
psi = sp.Function("psi")(x, y, z)
T = sp.Function("T")(x, y, z, t)
rho_v = sp.Function("rho_v")(x, y, z, t)
C_i, C_a, C_g, k_i, k_a, k_g, rho_i, rho_a, L, T0, Tabs0, D_v = sp.symbols(
    "C_i C_a C_g k_i k_a k_g rho_i rho_a L_sub T0 T_abs0 D_v", positive=True)

C = psi*phi*C_i + psi*(1 - phi)*C_a + (1 - psi)*C_g
k = psi*phi*k_i + psi*(1 - phi)*k_a + (1 - psi)*k_g
theta = T + Tabs0 - T0           # T - T_r, a temperature difference in K
E = C*theta - rho_i*L*psi*phi
F1 = [k*sp.Derivative(T, xi) for xi in X]
div = lambda F: sum(sp.diff(Fi, xi) for Fi, xi in zip(F, X))
R = sp.diff(E, t) - div(F1)

# pint quantities, one per symbol
Q = dict(
    C_i=val["C_i"]*ureg("J/m^3/K"), C_a=val["C_a"]*ureg("J/m^3/K"), C_g=val["C_g"]*ureg("J/m^3/K"),
    k_i=val["k_i"]*ureg("W/m/K"), k_a=val["k_a"]*ureg("W/m/K"), k_g=val["k_g"]*ureg("W/m/K"),
    rho_i=val["rho_i"]*ureg("kg/m^3"), rho_a=val["rho_a"]*ureg("kg/m^3"), L=val["L_sub"]*ureg("J/kg"),
    theta=1.0*ureg.K, rate=1.0/ureg.s, length=1e-6*ureg.m, D_v=val["D_v"]*ureg("m^2/s"),
    rho_v=val["rho_vs"]*ureg("kg/m^3"))


def check_s1():
    s = sp.simplify(psi*phi + psi*(1 - phi) + (1 - psi))
    print("S1: ice + gas + grain fractions =", s)


def check_s2():
    u = (Q["C_i"], Q["C_a"], Q["C_g"])
    print("S2: units of C terms:", [str(q.units) for q in u], "; same:",
          all(q.dimensionality == u[0].dimensionality for q in u))
    for p_, f_ in ((1, 1), (1, 0), (0, 0)):
        print("   C(psi=%d, phi=%d) =" % (p_, f_), C.subs({psi: p_, phi: f_}))
    c = (0.5*val["C_i"] + 0.5*val["C_a"])
    print("   C(psi=1, phi=1/2) =", c, "J m^-3 K^-1")


def check_s3():
    u = (Q["k_i"], Q["k_a"], Q["k_g"])
    print("S3: units of k terms:", [str(q.units) for q in u], "; same:",
          all(q.dimensionality == u[0].dimensionality for q in u))
    for p_, f_ in ((1, 1), (1, 0), (0, 0)):
        print("   k(psi=%d, phi=%d) =" % (p_, f_), k.subs({psi: p_, phi: f_}))


def check_s4():
    sens = (Q["C_i"]*Q["theta"]).to("J/m^3")
    lat = (Q["rho_i"]*Q["L"]).to("J/m^3")
    print("S4: units sensible C*(T-T_r):", sens.units, "; latent rho_i*L_sub*psi*phi:", lat.units,
          "; same:", sens.dimensionality == lat.dimensionality)
    print("   T_r = T0 - T_abs0 =", val["T0"] - val["T_abs0"], "degC")
    dE = -sp.diff(E, phi)
    print("   -dE/dphi at T = T_r:", sp.simplify(dE.subs(T, T0 - Tabs0)), "(= latent heat per unit ice fraction)")


def check_s5():
    # 1D: d/dt int E dx + [q]_0^l = int (dE/dt + dq/dx) dx ; q = -k dT/dx
    s = sp.symbols("s")
    e = sp.Function("e")(s, t); q = sp.Function("q")(s, t)
    l = sp.symbols("l", positive=True)
    lhs = sp.diff(sp.Integral(e, (s, 0, l)), t).doit() + q.subs(s, l) - q.subs(s, 0)
    rhs = sp.Integral(sp.diff(e, t) + sp.diff(q, s), (s, 0, l)).doit()
    print("S5: (d/dt int e + q(l) - q(0)) - int (e_t + q_s) =", sp.simplify(lhs - rhs))
    fl = (Q["k_i"]*Q["theta"]/Q["length"]).to("W/m^2")
    print("   units of q = -k grad T:", fl.units)


def check_s6():
    F0u = (Q["C_i"]*Q["theta"]*Q["rate"]).to("J/m^3/s")
    F0l = (Q["rho_i"]*Q["L"]*Q["rate"]).to("J/m^3/s")
    F1u = (Q["k_i"]*Q["theta"]/Q["length"]).to("W/m^2")
    divF1 = (F1u/Q["length"]).to("J/m^3/s")
    print("S6: F0 units", F0u.units, "/", F0l.units, "; F1 units", F1u.units, "; div F1 units", divF1.units)
    print("   all residual terms same dimension:",
          F0u.dimensionality == F0l.dimensionality == divF1.dimensionality)


def check_s7():
    expanded = (C*sp.diff(T, t) + theta*psi*(C_i - C_a)*sp.diff(phi, t)
                - rho_i*L*psi*sp.diff(phi, t))
    print("S7: d_t E - expanded =", sp.simplify(sp.diff(E, t) - expanded))
    corr = (val["C_i"] - val["C_a"])/(val["rho_i"]*val["L_sub"])
    print("   (C_i - C_a)/(rho_i L_sub) =", corr, "per K")


def check_s8():
    w = psi*(rho_i*phi + (1 - phi)*rho_v)
    Fw = [psi*(1 - phi)*D_v*sp.Derivative(rho_v, xi) for xi in X]
    Rw = sp.diff(w, t) - div(Fw)
    EA = C*theta + L*psi*(1 - phi)*rho_v
    FA = [k*sp.Derivative(T, xi) + L*psi*(1 - phi)*D_v*sp.Derivative(rho_v, xi) for xi in X]
    RA = sp.diff(EA, t) - div(FA)
    print("S8: E + L_sub*w - E_A =", sp.simplify(E + L*w - EA))
    print("    R + L_sub*R_w - R_A =", sp.simplify((R + L*Rw - RA).doit()))
    print("    units L_sub*F1_w:", (Q["L"]*Q["D_v"]*Q["rho_v"]/Q["length"]).to("W/m^2").units)


def check_s9():
    # 1D, three layers psi: grain | pore | grain; F1 = k T' ; int_0^l d/ds F1 ds = F1(l) - F1(0)
    s = sp.symbols("s")
    l = sp.symbols("l", positive=True)
    # concrete smooth profiles: grain (psi~0) at both ends, pore in the middle
    ps = s**2*(l - s)**2*16/l**4; ph = s/l; TT = sp.sin(s)*sp.exp(-t) + s**3
    kk = ps*ph*k_i + ps*(1 - ph)*k_a + (1 - ps)*k_g
    F = kk*sp.diff(TT, s)
    print("S9: int_0^l dF1/ds ds - (F1(l) - F1(0)) =",
          sp.simplify(sp.integrate(sp.diff(F, s), (s, 0, l)) - (F.subs(s, l) - F.subs(s, 0))))
    print("    k at psi=0:", kk.subs(ps, 0), "(grain conducts; F1 not forced to zero)")
    # steady layered conduction: series flux matches harmonic mean
    a, b = sp.symbols("a b", positive=True)
    print("    no |grad psi| term in R:", not R.has(sp.Abs))


def check_s10():
    R1 = R.subs(psi, 1).doit()
    rho_phi = phi*rho_i + (1 - phi)*rho_a
    c_i, c_a = C_i/rho_i, C_a/rho_a
    cp_phi = phi*c_i + (1 - phi)*c_a
    K = phi*k_i + (1 - phi)*k_a
    phia = 1 - phi
    R_MF = rho_phi*cp_phi*sp.diff(T, t) - div([K*sp.Derivative(T, xi) for xi in X]) + rho_phi*L*sp.diff(phia, t)
    diff_expected = ((phi*C_i + (1 - phi)*C_a - rho_phi*cp_phi)*sp.diff(T, t)
                     + theta*(C_i - C_a)*sp.diff(phi, t) + (rho_phi - rho_i)*L*sp.diff(phi, t))
    print("S10: R(psi=1) - R_MF31(xi_T=1, phi_a=1-phi) - stated differences =",
          sp.simplify((R1 - R_MF - diff_expected).doit()))
    print("     k(psi=1) - K_MF =", sp.simplify(k.subs(psi, 1) - K))


def check_s11():
    rho_phi = phi*rho_i + (1 - phi)*rho_a
    c_i, c_a = C_i/rho_i, C_a/rho_a
    prod = rho_phi*(phi*c_i + (1 - phi)*c_a)
    vf = phi*C_i + (1 - phi)*C_a
    d = sp.factor(sp.simplify(prod - vf))
    print("S11: product - volume sum =", d)
    print("     check vs -phi(1-phi)(rho_i-rho_a)(c_i-c_a):",
          sp.simplify(prod - vf + phi*(1 - phi)*(rho_i - rho_a)*(c_i - c_a)))
    sub = {phi: sp.Rational(1, 2), rho_i: val["rho_i"], rho_a: val["rho_a"], C_i: val["C_i"], C_a: val["C_a"]}
    pv, vv = float(prod.subs(sub)), float(vf.subs(sub))
    print("     at phi=1/2: product =", pv, "; volume sum =", vv, "; ratio =", pv/vv)
    lat = float(((rho_phi - rho_i)/rho_i).subs(sub))
    print("     latent: (rho(phi)-rho_i)/rho_i at phi=1/2 =", lat)


def check_neglected():
    cpv = 4*val["R_v"]  # ideal-gas c_p of a nonlinear triatomic molecule, 4 R_v
    print("vapor sensible heat / air: rho_vs*4R_v/C_a =", val["rho_vs"]*cpv/val["C_a"])
    print("Kirchhoff-type term per K: (C_i-C_a)/(rho_i L) =", (val["C_i"] - val["C_a"])/(val["rho_i"]*val["L_sub"]))
    print("latent heat in vapor storage / ice: rho_vs/rho_i =", val["rho_vs"]/val["rho_i"])


if __name__ == "__main__":
    for f in (check_s1, check_s2, check_s3, check_s4, check_s5, check_s6, check_s7, check_s8,
              check_s9, check_s10, check_s11, check_neglected):
        f()
