"""Checks for the water equation of the smoothed-boundary model (task S013)."""
import json
import sympy as sp
import pint

x, y, z, t = sp.symbols("x y z t", real=True)
X = (x, y, z)
rho_i, D_v0, T_abs0, n_D = sp.symbols("rho_i D_v0 T_abs0 n_D", positive=True)
phi = sp.Function("phi")(x, y, z, t)
rho_v = sp.Function("rho_v")(x, y, z, t)
T = sp.Function("T")(x, y, z, t)
psi = sp.Function("psi")(x, y, z)          # fixed grain field, no t dependence (A2)
Dv = D_v0 * ((T + T_abs0) / T_abs0) ** n_D  # parameters.json D_exp, D_v0, T_abs0; T in deg C


def div(F):
    return sum(sp.diff(F[k], X[k]) for k in range(3))


def grad(f):
    return [sp.diff(f, c) for c in X]


# pore-space quantities
w_p = rho_i * phi + (1 - phi) * rho_v                  # water per unit pore volume
j = [-(1 - phi) * Dv * g for g in grad(rho_v)]          # vapor mass flux in the pore (Fick, gas fraction 1-phi)


def check_s2():
    # Moure & Fu Eq. 17: rho_SE on the dry side phi_w = 0 (phi_a = 1 - phi_i) equals rho_i
    rw, ri, pa, pi_ = sp.symbols("rho_w rho_i_ phi_a phi_i", positive=True)
    xSE = (1 - pa - 2 * pi_) / (1 - pa)
    rSE = (ri + rw) / 2 + (rw - ri) / 4 * xSE * (3 - xSE**2)
    dry = sp.simplify(rSE.subs(pa, 1 - pi_))
    print("rho_SE on phi_w = 0:", dry, "; equals rho_i:", sp.simplify(dry - ri) == 0)
    # Eq. 14 with phi_a = 1 - phi, rho_SE = rho_i, written as residual
    phia = 1 - phi
    eq14 = sp.diff(phia * rho_v, t) - div([phia * Dv * g for g in grad(rho_v)]) - rho_i * sp.diff(phia, t)
    print("Eq.14 dry residual:", sp.simplify(eq14 - (sp.diff((1 - phi) * rho_v, t) + rho_i * sp.diff(phi, t)
                                                     - div([(1 - phi) * Dv * g for g in grad(rho_v)]))) == 0)


def check_s3():
    phia = 1 - phi
    eq14 = sp.diff(phia * rho_v, t) - div([phia * Dv * g for g in grad(rho_v)]) - rho_i * sp.diff(phia, t)
    cons = sp.diff(w_p, t) + div(j)
    print("Eq.14(dry) - [d_t w_p + div j] =", sp.simplify(sp.expand(eq14 - cons)))


def check_s6():
    # local SBM balance from the integral form: psi d_t w_p + div(psi j) = d_t(psi w_p) + div(psi j) since d_t psi = 0
    lhs = psi * sp.diff(w_p, t) + div([psi * c for c in j])
    rhs = sp.diff(psi * w_p, t) + div([psi * c for c in j])
    print("psi*d_t w_p - d_t(psi w_p) =", sp.simplify(lhs - rhs), "(uses d_t psi = 0)")
    # with psi depending on t the identity would fail: show the extra term
    psit = sp.Function("psi")(x, y, z, t)
    print("if psi depended on t, difference would be:", sp.simplify(psit * sp.diff(w_p, t) - sp.diff(psit * w_p, t)))


def check_s7():
    # SBM form of Chadwick Eq. 16 (no migration, i_rxn = 0): d_t w_p + (1/psi) div(psi j) = 0
    sbm = sp.diff(w_p, t) + div([psi * c for c in j]) / psi
    cons = sp.diff(psi * w_p, t) + div([psi * c for c in j])
    print("psi*(SBM form) - conservative form =", sp.simplify(sp.expand(psi * sbm - cons)))
    # split: (1/psi) div(psi j) = div j + grad(psi).j/psi
    split = div(j) + sum(sp.diff(psi, X[k]) * j[k] for k in range(3)) / psi
    print("(1/psi)div(psi j) - [div j + grad psi . j / psi] =",
          sp.simplify(sp.expand(div([psi * c for c in j]) / psi - split)))


def check_s8():
    # 1D: integrate psi d_t w + d_x(psi j) = 0 over (-oo, x0). psi -> 0 deep in the grain.
    xx, x0, eps = sp.symbols("xx x0 epsilon", positive=True)
    s = sp.symbols("s", real=True)
    psi1 = (1 + sp.tanh(s / eps)) / 2
    print("psi(-oo) =", sp.limit(psi1, s, -sp.oo), "; psi(+oo) =", sp.limit(psi1, s, sp.oo))
    # flux through the left face of a slab (-L, x0): psi(-L)*j(-L) -> 0 for bounded j
    jb = sp.Symbol("j_b", real=True)  # any bounded flux value
    print("psi*j at the grain-side face, L->oo:", sp.limit(psi1.subs(s, -xx) * jb, xx, sp.oo))
    # steady 1D: d/dx(psi j) = 0 and psi j = 0 at grain side => psi j = 0 => j = 0 where psi > 0
    C = sp.Symbol("C")
    print("steady: psi*j = const = C; C fixed by grain side ->", sp.solve(sp.Eq(C, 0), C), "; so j = 0/psi = 0 in pore")


def check_s9():
    F0 = sp.diff(psi * w_p, t)
    F1 = [psi * (1 - phi) * Dv * g for g in grad(rho_v)]
    R = F0 - div(F1)
    cons = sp.diff(psi * w_p, t) + div([psi * c for c in j])
    print("R - [d_t(psi w_p) + div(psi j)] =", sp.simplify(sp.expand(R - cons)))
    # F1 = -(psi j): the physical vapor flux is q = psi j = -F1
    print("F1 + psi*j =", [sp.simplify(F1[k] + psi * j[k]) for k in range(3)])
    # no phase-change source left: expand F0, collect d_t phi terms
    F0e = sp.expand(F0)
    print("coefficient of d_t phi in F0:", sp.factor(F0e.coeff(sp.diff(phi, t))))
    print("coefficient of d_t rho_v in F0:", sp.factor(F0e.coeff(sp.diff(rho_v, t))))
    # exact conservation: integrate R over a 1D periodic/closed box -> d/dt total = boundary flux
    # (1D numeric check with explicit fields on [0, 1], fluxes F1(0), F1(1))
    s = sp.symbols("s", real=True)
    Lx = 1
    ph = sp.Rational(1, 2) + sp.Rational(1, 4) * sp.sin(2 * sp.pi * s) * sp.exp(-t)
    rv = 1 + sp.Rational(1, 10) * sp.cos(2 * sp.pi * s) * (1 + t)
    ps = sp.Rational(3, 4) + sp.Rational(1, 4) * sp.cos(2 * sp.pi * s)
    D = 2
    W = ps * (3 * ph + (1 - ph) * rv)
    f1 = ps * (1 - ph) * D * sp.diff(rv, s)
    # identity for ANY fields (they need not solve R = 0): int R ds = d/dt int psi w ds - [F1]_0^L
    R1d = sp.diff(W, t) - sp.diff(f1, s)
    intR = sp.integrate(sp.expand(R1d), (s, 0, Lx))
    total_rate = sp.diff(sp.integrate(W, (s, 0, Lx)), t)
    boundary = (f1.subs(s, Lx) - f1.subs(s, 0))
    print("1D periodic, arbitrary fields: int R =", sp.simplify(intR), "; d/dt int(psi w) - [F1] =",
          sp.simplify(total_rate - boundary), "; identity holds:", sp.simplify(intR - (total_rate - boundary)) == 0)
    print("so for solutions (R = 0) with periodic or zero-flux ends, d/dt int(psi w) = [F1] =", sp.simplify(boundary))


def check_units():
    u = pint.UnitRegistry()
    q = {
        "rho_i": 919.0 * u("kg/m^3"),
        "rho_v": 8.486852771236627e-4 * u("kg/m^3"),
        "phi": 0.5 * u.dimensionless,
        "psi": 1.0 * u.dimensionless,
        "D_v": 1.89795430011201e-05 * u("m^2/s"),
        "t": 1.0 * u.s,
        "L": 1.0 * u.m,
    }
    terms = {
        "d_t(psi rho_i phi)": q["psi"] * q["rho_i"] * q["phi"] / q["t"],
        "d_t(psi (1-phi) rho_v)": q["psi"] * (1 - q["phi"]) * q["rho_v"] / q["t"],
        "div(psi (1-phi) D_v grad rho_v)": q["psi"] * (1 - q["phi"]) * q["D_v"] * q["rho_v"] / q["L"] ** 2,
    }
    for k, v in terms.items():
        print(k, "->", v.to_base_units().units)
    F1 = q["psi"] * (1 - q["phi"]) * q["D_v"] * q["rho_v"] / q["L"]
    print("F1 units:", F1.to_base_units().units, "(kg m^-2 s^-1)")
    ok = all(v.to_base_units().units == u("kg/m^3/s").to_base_units().units for v in terms.values())
    print("all terms kg m^-3 s^-1:", ok)
    # D_v(T) formula: dimensionless ratio
    print("(T+T_abs0)/T_abs0 at T=-20 C:", (-20.0 + 273.15) / 273.15,
          "; D_v0*ratio^n_D =", 2.178e-05 * ((-20.0 + 273.15) / 273.15) ** 1.81, "vs parameters.json D_v 1.89795430011201e-05")


def check_reduction():
    F0 = sp.diff(psi * w_p, t)
    F1 = [psi * (1 - phi) * Dv * g for g in grad(rho_v)]
    R = F0 - div(F1)
    R1 = R.subs(psi, 1).doit()
    phia = 1 - phi
    eq14 = sp.diff(phia * rho_v, t) - div([phia * Dv * g for g in grad(rho_v)]) - rho_i * sp.diff(phia, t)
    print("R(psi=1) - MF Eq.14/32 (dry, xi_v = 1) =", sp.simplify(sp.expand(R1 - eq14)))
    xi = sp.Symbol("xi_v", positive=True)
    eq26 = sp.diff(phia * rho_v, t) / xi - div([phia * Dv * g for g in grad(rho_v)]) - rho_i * sp.diff(phia, t)
    print("R(psi=1) - MF Eq.26 (with xi_v) =", sp.factor(sp.simplify(sp.expand(R1 - eq26))))


def check_neglected():
    # Stefan-flow size p_vs/p_atm, from parameters.json values only
    P = json.load(open("inputs/parameters.json"))["parameters"]
    rho_vs = P["rho_vs"]["value"]; Rv = P["R_v"]["value"]; T0 = P["T0"]["value"]; patm = P["p_atm"]["value"]
    pvs = rho_vs * Rv * T0
    print("p_vs = rho_vs R_v T0 =", pvs, "Pa; p_vs/p_atm =", pvs / patm)
    print("rho_vs/rho_i =", rho_vs / P["rho_i"]["value"])
    print("xi_v in parameters.json:", any(k.lower().startswith("xi") for k in P))


if __name__ == "__main__":
    for f in [check_s2, check_s3, check_s6, check_s7, check_s8, check_s9, check_units, check_reduction, check_neglected]:
        print("==", f.__name__)
        f()
