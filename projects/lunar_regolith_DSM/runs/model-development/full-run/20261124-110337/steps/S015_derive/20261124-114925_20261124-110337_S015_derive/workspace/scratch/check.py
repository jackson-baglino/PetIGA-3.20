"""Checks for S015: phi equation of candidate C (smoothed boundary, wetting, grain regularization)."""
import json
import numpy as np
import sympy as sp
import pint

P = {k: v["value"] for k, v in json.load(open("inputs/parameters.json"))["parameters"].items()}
ureg = pint.UnitRegistry()

x, y, z, t, s = sp.symbols("x y z t s", real=True)
eps, tau, lam, rho_i, gam, cth = sp.symbols("eps tau_phi lambda_phi rho_i gamma cos_theta", positive=True)
phi = sp.Function("phi")(x, y, z, t)
psi = sp.Function("psi")(x, y, z)
rho_v = sp.Function("rho_v")(x, y, z, t)
T = sp.Function("T")(x, y, z, t)
rho_vs = sp.Function("rho_vs")

f = lambda p: p**2 * (1 - p)**2 / 2          # double well
fp = lambda p: p * (1 - p) * (1 - 2 * p)    # f'
g = lambda p: p**2 * (1 - p)**2             # coupling function
h = lambda p: 3 * p**2 - 2 * p**3           # wall interpolation
X = (x, y, z)


def grad(u):
    return [sp.diff(u, c) for c in X]


def div(v):
    return sum(sp.diff(vi, c) for vi, c in zip(v, X))


def check_s1():
    p = sp.Symbol("p")
    prof = 1 / (1 + sp.exp(-s / eps))
    res = sp.simplify(eps**2 * sp.diff(prof, s, 2) - fp(prof))
    # excess (nondimensional) energy per area of a flat interface
    dens = eps**2 / 2 * sp.diff(prof, s)**2 + f(prof)
    sig = sp.simplify(sp.integrate(sp.simplify(dens.rewrite(sp.exp)), (s, -sp.oo, sp.oo)))
    print("S1: eps^2 phi'' - f'(phi) for logistic profile =", res, "; sigma_tilde =", sig,
          "; physical scale 6 gamma/eps * sigma_tilde =", sp.simplify(6 * gam / eps * sig))
    assert res == 0 and sp.simplify(sig - eps / 6) == 0


def check_s2():
    # 1D variation of int psi (eps^2/2 phi_s^2 + f(phi)) ds
    ps = sp.Function("psi")(s)
    ph = sp.Function("phi")(s)
    L = ps * (eps**2 / 2 * sp.diff(ph, s)**2 + f(ph))
    el = sp.euler_equations(L, ph, s)[0].lhs  # dL/dphi - d/ds dL/dphi'
    target = ps * sp.diff(f(sp.Symbol('q')), sp.Symbol('q')).subs(sp.Symbol('q'), ph) - sp.diff(ps * eps**2 * sp.diff(ph, s), s)
    print("S2: dF_b/dphi - [psi f'(phi) - d_s(psi eps^2 phi_s)] =", sp.simplify(el - target))
    assert sp.simplify(el - target) == 0


def check_s3():
    ps = sp.Function("psi")(s)
    ph = sp.Function("phi")(s)
    gv = sp.Symbol("gamma_gv/gamma")
    Lw = sp.diff(ps, s) * eps / 6 * (gv - cth * h(ph))   # |grad psi| = psi_s for increasing psi
    el = sp.euler_equations(Lw, ph, s)[0].lhs
    tgt = -eps / 6 * cth * sp.diff(ps, s) * 6 * ph * (1 - ph)
    # wall energy per unit wall area, ice-covered minus gas-covered, physical units
    w = sp.Symbol("w", positive=True)
    psil = 1 / (1 + sp.exp(-s / w))
    I = sp.integrate(sp.diff(psil, s), (s, -sp.oo, sp.oo))
    dE = 6 * gam / eps * eps / 6 * (-cth) * (h(1) - h(0)) * I
    print("S3: dF_w/dphi - [-eps cos(theta) |grad psi| phi(1-phi)] =", sp.simplify(el - tgt),
          "; int |grad psi| ds =", I, "; wall energy ice minus gas per area =", sp.simplify(dE),
          "; h'(phi) =", sp.factor(sp.diff(h(sp.Symbol('p')), sp.Symbol('p'))), "h(0),h(1) =", h(0), h(1))
    assert sp.simplify(el - tgt) == 0 and I == 1


def check_s4():
    # natural BC: integrate the steady 1D equation across a psi layer of width w with phi ~ phi_w constant
    w, phw, A = sp.symbols("w phi_w A", positive=True)
    psil = 1 / (1 + sp.exp(-s / w))
    wall = sp.integrate(eps * cth * sp.diff(psil, s) * phw * (1 - phw), (s, -sp.oo, sp.oo))
    # flux at pore side: psi eps^2 phi_s -> eps^2 phi_s ; balance [psi eps^2 phi_s] + wall = O(w)
    bc = sp.Eq(eps**2 * A, -wall)
    print("S4: eps^2 d_s phi|pore =", sp.solve(bc, A)[0] * eps**2,
          "; times 6 gamma/eps (physical):", sp.simplify(6 * gam / eps * sp.solve(bc, A)[0] * eps**2),
          "; compare Frank Eq.7 form  kappa grad C.n = gamma cos(theta) g'(C) with kappa = 6 gamma eps, g' = 6 phi(1-phi) for n into grain")


def R_pore():
    return (psi * tau * sp.diff(phi, t) + psi * fp(phi)
            - psi * lam * g(phi) * (rho_v - rho_vs(T)) / rho_i
            - eps * cth * sp.sqrt(sum(d**2 for d in grad(psi))) * phi * (1 - phi)
            - div([psi * eps**2 * d for d in grad(phi)]))


def R_reg():
    return R_pore() + (1 - psi) * tau * sp.diff(phi, t)


def check_s5():
    R = R_pore()
    F1 = [psi * eps**2 * d for d in grad(phi)]
    F0 = R + div(F1)
    print("S5: F0 contains no second derivatives:", not any(isinstance(a, sp.Derivative) and sum(c for _, c in a.variable_count) > 1 and a.expr == phi for a in F0.atoms(sp.Derivative)))
    # units: every term dimensionless
    U = {
        "tau d_t phi": (1 * ureg.s) * (1 / ureg.s),
        "psi f'(phi)": 1 * ureg.dimensionless,
        "psi lambda g (rho_v-rho_vs)/rho_i": (1 * ureg.dimensionless) * (1 * ureg.kg / ureg.m**3) / (1 * ureg.kg / ureg.m**3),
        "eps cos(theta) |grad psi| phi(1-phi)": (1 * ureg.m) * (1 / ureg.m),
        "div(psi eps^2 grad phi)": (1 / ureg.m) * (1 * ureg.m**2) * (1 / ureg.m),
    }
    for k, v in U.items():
        print("   units", k, "->", v.to_base_units().units)
        assert v.to_base_units().dimensionless


def check_s6():
    R = R_reg()
    in_grain = sp.simplify(R.subs(psi, 0).doit())
    pore_diff = sp.simplify((R - R_pore()).subs(psi, 1))
    coeff = sp.simplify(sp.diff(R.subs(sp.diff(phi, t), sp.Symbol("phit")), sp.Symbol("phit")))
    print("S6: R_reg at psi=0:", in_grain, "; R_reg - R_pore at psi=1:", pore_diff, "; storage coefficient:", coeff)
    assert pore_diff == 0 and coeff == tau


def check_s7():
    # 1D implicit Jacobian of the phi row: a_s tau_w M + K + diag(psi f''(phi)) (driving term held at a state)
    n = 400
    L = 60 * P["eps"]
    xs = np.linspace(-L / 2, L / 2, n)
    dx = xs[1] - xs[0]
    e = P["eps"]
    psi_ = 1 / (1 + np.exp((xs - 0.0) / e))      # pore at left, grain at right
    phi_ = 1 / (1 + np.exp(-(xs + 15 * e) / e))  # ice in the middle
    phi_ = np.where(xs > 0, 0.0, phi_)
    a_s = 1.0 / 1.0  # 1/dt with dt = 1 s
    tau_ = 1.0
    fpp = 1 - 6 * phi_ + 6 * phi_**2
    psih = 0.5 * (psi_[1:] + psi_[:-1])
    K = np.zeros((n, n))
    for i in range(n - 1):
        k = e**2 * psih[i] / dx**2
        K[i, i] += k; K[i + 1, i + 1] += k; K[i, i + 1] -= k; K[i + 1, i] -= k
    out = {}
    for reg in (False, True):
        w = np.ones(n) * tau_ if reg else psi_ * tau_
        J = np.diag(a_s * w + psi_ * fpp) + K
        sv = np.linalg.svd(J, compute_uv=False)
        out[reg] = (sv.min(), sv.max() / sv.min())
    print("S7: unregularized: min singular value = %.3e, cond = %.3e; regularized: min singular value = %.3e, cond = %.3e"
          % (out[False][0], out[False][1], out[True][0], out[True][1]))
    print("    min psi in sample = %.2e" % psi_.min())


def check_s8():
    # free-energy decrease with no driving term: dF/dt = int (dF/dphi) phi_t, and tau phi_t = -dF/dphi
    mu, pt = sp.symbols("mu phi_t")
    sol = sp.solve(sp.Eq(tau * pt, -mu), pt)[0]
    print("S8: integrand (dF/dphi) phi_t =", sp.simplify(mu * sol), "= -tau phi_t^2 =", sp.simplify(-tau * sol**2))
    assert sp.simplify(mu * sol + tau * sol**2) == 0


def check_s9():
    # K&P Eq. 33 with Phi = 2 phi - 1, u - u_eq = (rho_v - rho_vs(T))/rho_i
    p = sp.Symbol("p")
    pt_, lap = sp.symbols("phi_t lap_phi")
    W, tKP, lKP, du = sp.symbols("W tau_KP lambda_KP du", positive=True)
    Phi = 2 * p - 1
    KP = tKP * 2 * pt_ - (W**2 * 2 * lap + (Phi - Phi**3) + lKP * du * (1 - Phi**2)**2)
    cur = tau * pt_ - (eps**2 * lap - fp(p) + lam * g(p) * du)
    sub = {tKP: 2 * tau, W: sp.sqrt(2) * eps, lKP: lam / 4}
    print("S9: K&P33(Phi=2phi-1) - 4*current =", sp.simplify(sp.expand(KP.subs(sub) - 4 * cur)))
    assert sp.simplify(sp.expand(KP.subs(sub) - 4 * cur)) == 0


def check_s10():
    a1K, a2K, D, a1, a2, d0p, betap = sp.symbols("a1_KP a2_KP D a_1 a_2 d0p betap", positive=True)
    W = sp.sqrt(2) * eps; tKP = 2 * tau; lKP = lam / 4
    d0p_KP = a1K * W / lKP
    bp_KP = a1K * (tKP / (W * lKP) - a2K * W / D)
    sub = {a1K: a1 / (4 * sp.sqrt(2)), a2K: 4 * a2}
    d0p_code = a1 * eps / lam
    bp_code = a1 * (tau / (eps * lam) - a2 * eps / D)
    r1 = sp.simplify(d0p_KP.subs(sub) - d0p_code)
    r2 = sp.simplify(bp_KP.subs(sub) - bp_code)
    print("S10: d0'(K&P 37) - a1 eps/lambda =", r1, "; beta'(K&P 39) - a1(tau/(eps lambda) - a2 eps/D) =", r2,
          "; implied K&P-form constants a1/(4 sqrt2) = %.4f, 4 a2 = %.4f" % (P["a1"] / (4 * np.sqrt(2)), 4 * P["a2"]))
    assert r1 == 0 and r2 == 0
    # solve code relation for lambda, tau
    Dsum = sp.Symbol("Dinv")  # stands for (1/D_heat + 1/D_v)
    lam_s = sp.solve(sp.Eq(d0p, a1 * eps / lam), lam)[0]
    tau_s = sp.solve(sp.Eq(betap, a1 * (tau / (eps * lam_s) - a2 * eps * Dsum)), tau)[0]
    print("     lambda =", lam_s, "; tau =", sp.factor(tau_s))


def check_s11():
    p = P
    d0p = p["d0"] * p["rho_vs"] / p["rho_i"]
    lam_ = p["a1"] * p["eps"] / d0p
    Dh = (p["k_i"] / p["C_i"] + p["k_a"] / p["C_a"]) / 2
    tau_ = p["eps"] * lam_ * (p["beta"] / p["a1"] + p["a2"] * p["eps"] * (1 / Dh + 1 / p["D_v"]))
    # same-form check: eps^2 beta/d0' == eps^2 beta_sigma/d0
    A = p["eps"]**2 * p["beta"] / d0p
    B = p["eps"]**2 * p["beta_sigma"] / p["d0"]
    print("S11: d0' = %.4e m; lambda_phi = %.4e; D_heat = %.4e m2/s; tau_phi = %.4e s" % (d0p, lam_, Dh, tau_))
    print("     eps^2 beta/d0' = %.6e s, eps^2 beta_sigma/d0 = %.6e s, rel diff %.1e" % (A, B, abs(A - B) / A))
    print("     parts of tau/(eps lambda): beta/a1 = %.4e, a2 eps/D_heat = %.4e, a2 eps/D_v = %.4e s/m"
          % (p["beta"] / p["a1"], p["a2"] * p["eps"] / Dh, p["a2"] * p["eps"] / p["D_v"]))
    print("     K&P Eq.42 ratios eps/(D beta): ice %.3f, air %.3f, vapor %.3f"
          % (p["eps"] / (p["k_i"] / p["C_i"] * p["beta"]), p["eps"] / (p["k_a"] / p["C_a"] * p["beta"]), p["eps"] / (p["D_v"] * p["beta"])))
    # units
    u_lam = (1 * ureg.m) * (1 * ureg.kg / ureg.m**3) / ((1 * ureg.m) * (1 * ureg.kg / ureg.m**3))
    u_tau = (1 * ureg.m) * u_lam * ((1 * ureg.s / ureg.m) + (1 * ureg.m) / (1 * ureg.m**2 / ureg.s))
    print("     units lambda:", u_lam.to_base_units().units, "; tau:", u_tau.to_base_units().units)
    assert abs(A - B) / A < 1e-9


def check_s12():
    p = P
    T0 = p["T0"]
    beta_formula = np.sqrt(2 * np.pi * p["m_w"] / (p["k_B"] * T0)) / p["alpha_c"]
    print("S12: beta from Eq.26 formula = %.6e, parameters.json beta = %.6e; beta*rho_i/rho_vs = %.6e vs beta_sigma = %.6e"
          % (beta_formula, p["beta"], beta_formula * p["rho_i"] / p["rho_vs"], p["beta_sigma"]))
    # sharp-interface conversion
    rv, rvsT, rvs0, d0, kap, vn, b = sp.symbols("rho_v rho_vsT rho_vs0 d_0 kappa v_n beta", positive=True)
    u_m_ueq = (rv - rvsT) / rho_i
    eq = sp.Eq(u_m_ueq, d0 * rvs0 / rho_i * kap + b * vn)    # u - u_eq = d0' kappa + beta' v_n
    rv_sol = sp.solve(eq, rv)[0]
    brief = rvsT * (1 + d0 * kap)
    print("     rho_v at v_n=0:", rv_sol.subs(vn, 0), "; minus brief form rho_vs(T)(1+d0 kappa):", sp.factor(rv_sol.subs(vn, 0) - brief))
    print("     density form: rho_i v_n =", sp.simplify((rv_sol - rvs0 * (1 + d0 * kap) - (rvsT - rvs0)) / b) / 1, "(times 1/beta)")
    rel = abs(beta_formula - p["beta"]) / p["beta"]
    print("     FINDING: relative difference beta(formula) vs parameters.json = %.2e (not < 1e-6)" % rel)


def check_s13():
    R = R_reg().subs(psi, 1).doit()
    cur = tau * sp.diff(phi, t) - (eps**2 * sum(sp.diff(phi, c, 2) for c in X) - fp(phi) + lam * g(phi) * (rho_v - rho_vs(T)) / rho_i)
    print("S13: R_reg(psi=1) - current code residual =", sp.simplify(R - cur))
    assert sp.simplify(R - cur) == 0


def check_result():
    R = R_reg()
    s_ = str(R)
    print("RESULT parse ok, free symbols:", sorted(str(a) for a in R.free_symbols))


if __name__ == "__main__":
    for fn in [check_s1, check_s2, check_s3, check_s4, check_s5, check_s6, check_s7, check_s8,
               check_s9, check_s10, check_s11, check_s12, check_s13, check_result]:
        fn()
