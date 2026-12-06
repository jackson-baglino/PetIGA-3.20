"""Checks for the S014 water-equation derivation (smoothed-boundary model B)."""
import json
import sympy as sp
import pint

x, y, z, t = sp.symbols("x y z t", real=True)
X = (x, y, z)
rho_i, D_v = sp.symbols("rho_i D_v", positive=True)
phi = sp.Function("phi")(x, y, z, t)
rho_v = sp.Function("rho_v")(x, y, z, t)
psi = sp.Function("psi")(x, y, z)          # fixed in time (brief sec. 4)

P = json.load(open("inputs/parameters.json"))["parameters"]
ureg = pint.UnitRegistry()


def grad(f):
    return [sp.diff(f, c) for c in X]


def div(v):
    return sum(sp.diff(v[i], X[i]) for i in range(3))


w = rho_i * phi + (1 - phi) * rho_v                 # S1 pore water density
q = [(1 - phi) * D_v * g for g in grad(rho_v)]      # S2 minus vapor flux in pore


def check_s1():
    # units of w and of the contract form psi*phi*rho_i + psi*(1-phi)*rho_v
    r_i = P["rho_i"]["value"] * ureg("kg/m^3")
    r_v = P["rho_vs"]["value"] * ureg("kg/m^3")
    f = 0.5
    m = f * r_i + (1 - f) * r_v
    print("S1: units of w:", m.to_base_units().units, "; value at phi=1/2:", m)


def check_s2():
    # Moure & Fu Eq.17 rho_SE with phi_w = 0, phi_a = 1 - phi_i -> rho_i
    ri, rw, pa, pi_ = sp.symbols("rho_i rho_w phi_a phi_i", positive=True)
    xse = (1 - pa - 2 * pi_) / (1 - pa)
    rse = (ri + rw) / 2 + (rw - ri) / 4 * xse * (3 - xse**2)
    rse2 = sp.simplify(rse.subs(pa, 1 - pi_))
    print("S2: x_SE(phi_w=0) =", sp.simplify(xse.subs(pa, 1 - pi_)), "; rho_SE(phi_w=0) =", rse2)


def check_s3():
    # MF Eq.14 with phi_a = 1-phi, rho_SE = rho_i, moved to one side, equals d_t w - div q
    mf = sp.diff((1 - phi) * rho_v, t) - div(q) - rho_i * sp.diff(1 - phi, t)
    ours = sp.diff(w, t) - div(q)
    print("S3: MF14(two-phase) - (d_t w - div q) =", sp.simplify(mf - ours))
    # units of each term
    Dv = P["D_v"]["value"] * ureg("m^2/s")
    rv = 1e-3 * ureg("kg/m^3")
    L = 1e-6 * ureg("m")
    tt = 1.0 * ureg("s")
    t1 = (P["rho_i"]["value"] * ureg("kg/m^3")) / tt
    t2 = Dv * rv / L**2
    print("S3: units d_t w:", t1.to_base_units().units, "; div q:", t2.to_base_units().units,
          "; same:", t1.dimensionality == t2.dimensionality)


def check_s4():
    # psi times residual, integrated: integrand is psi*(d_t w - div q)
    integrand = psi * (sp.diff(w, t) - div(q))
    print("S4: integrand =", sp.simplify(integrand - psi * sp.diff(w, t) + psi * div(q)) == 0)


def check_s5():
    # product rule psi div q = div(psi q) - q . grad psi
    lhs = psi * div(q)
    rhs = div([psi * qi for qi in q]) - sum(q[i] * grad(psi)[i] for i in range(3))
    print("S5: psi div q - [div(psi q) - q.grad psi] =", sp.simplify(sp.expand(lhs - rhs)))


def check_s6():
    # 1D sharp-limit test: psi = smooth step of width e at x = a (grain for x < a).
    # -int q grad psi dx -> q(a) * (-1)... i.e. tends to the normal flux at the grain surface.
    s, a, e = sp.symbols("s a e", positive=True)
    psi1 = (1 + sp.tanh((s - a) / e)) / 2
    qf = sp.Function("qf")
    # with q(s) = q0 + q1 (s - a): -int_{-inf}^{inf} q psi' ds = -(q0) (odd part integrates to 0)
    q0, q1 = sp.symbols("q0 q1", real=True)
    val = -sp.integrate((q0 + q1 * (s - a)) * sp.diff(psi1, s), (s, -sp.oo, sp.oo))
    print("S6: -int q dpsi/ds ds =", sp.simplify(val),
          "; n_Gamma = -x_hat points into the grain, so q.n_Gamma = -q0 and the term equals -(q.n_Gamma)... ->",
          sp.simplify(val - (-q0)) == 0)
    # |grad psi| form: -q.grad psi = |grad psi| (q.n_Gamma) with n_Gamma = -grad psi/|grad psi|
    g = sp.Matrix(grad(psi))
    ng = -g / sp.sqrt(g.dot(g))
    qv = sp.Matrix(q)
    print("S6: -q.grad psi - |grad psi| q.n_Gamma =", sp.simplify(-qv.dot(g) - sp.sqrt(g.dot(g)) * qv.dot(ng)))


def check_s7():
    # psi*(d_t w - div q) = psi d_t w - div(psi q) + q.grad psi ; with q.n=0 term dropped
    full = psi * (sp.diff(w, t) - div(q))
    sbm = psi * sp.diff(w, t) - div([psi * qi for qi in q]) + sum(q[i] * grad(psi)[i] for i in range(3))
    print("S7: psi*(pore eq) - [psi d_t w - div(psi q) + q.grad psi] =", sp.simplify(sp.expand(full - sbm)))


def check_s8():
    lhs = sp.diff(psi * w, t)
    print("S8: d_t(psi w) - psi d_t w =", sp.simplify(lhs - psi * sp.diff(w, t)))
    # final residual and its unit check
    F0 = sp.diff(psi * w, t)
    F1 = [psi * qi for qi in q]
    R = F0 - div(F1)
    print("S8: R =", R)
    Dv = P["D_v"]["value"] * ureg("m^2/s")
    ri = P["rho_i"]["value"] * ureg("kg/m^3")
    rv = P["rho_vs"]["value"] * ureg("kg/m^3")
    F0u = ri / ureg("s")
    F1u = Dv * rv / ureg("m")
    print("S8: F0 units", F0u.to_base_units().units, "; F1 units", F1u.to_base_units().units,
          "; div F1 units", (F1u / ureg("m")).to_base_units().units)


def check_s9():
    # 1D conservation: int_0^L F0 dx = [F1]_0^L ; with psi(0) = 0 the left flux is zero
    L = sp.symbols("L", positive=True)
    s = sp.symbols("s")
    ph = sp.Function("ph")(s, t)
    rv = sp.Function("rv")(s, t)
    ps = sp.Function("ps")(s)
    F1 = ps * (1 - ph) * D_v * sp.diff(rv, s)
    F0 = sp.diff(ps * (rho_i * ph + (1 - ph) * rv), t)
    # on solutions F0 = d_s F1, so d/dt int m = int d_s F1 = F1(L) - F1(0)
    print("S9: F1 at a point with psi = 0:", F1.subs(ps, 0))
    # concrete test: grain at s = 0 (psi(0) = 0), arbitrary smooth phi, rho_v
    sub = {ps: s**2 / L**2, ph: s * (1 + t**2) / (3 * L), rv: s**3 + t * s**2 + 1}
    F1c = F1.subs(sub).doit()
    tot = sp.integrate(sp.diff(F1c, s), (s, 0, L))
    print("S9: int_0^L dF1/ds ds - F1(L) =", sp.simplify(tot - F1c.subs(s, L)),
          "; F1(0) =", sp.simplify(F1c.subs(s, 0)))


def check_s10():
    F0 = sp.diff(psi * w, t)
    exp = psi * ((rho_i - rho_v) * sp.diff(phi, t) + (1 - phi) * sp.diff(rho_v, t))
    print("S10: F0 - expanded =", sp.simplify(sp.expand(F0 - exp)))


def check_s11():
    F0 = sp.diff(psi * w, t)
    F1 = [psi * qi for qi in q]
    R = F0 - div(F1)
    R1 = R.subs(psi, 1).doit()
    cur = sp.diff((1 - phi) * rho_v, t) - div(q) - rho_i * sp.diff(1 - phi, t)
    print("S11: R(psi=1) - MF Eq.14 two-phase residual =", sp.simplify(R1 - cur))
    # D_v in parameters.json versus the power law at T_0 (numbers from parameters.json only)
    Dv0 = P["D_v0"]["value"]; n = P["D_exp"]["value"]; T0 = P["T0"]["value"]; Ta = P["T_abs0"]["value"]
    print("S11: D_v0 (T0/T_abs0)^n_D =", Dv0 * (T0 / Ta) ** n, "; parameters.json D_v =", P["D_v"]["value"])
    # relative change of D_v over 1 K at T_0 (for a gradient case)
    print("S11: dlnD_v/dT * 1 K =", n / T0)
    print("S11: rho_vs/rho_a =", P["rho_vs"]["value"] / P["rho_a"]["value"])


if __name__ == "__main__":
    for f in [check_s1, check_s2, check_s3, check_s4, check_s5, check_s6, check_s7,
              check_s8, check_s9, check_s10, check_s11]:
        f()
