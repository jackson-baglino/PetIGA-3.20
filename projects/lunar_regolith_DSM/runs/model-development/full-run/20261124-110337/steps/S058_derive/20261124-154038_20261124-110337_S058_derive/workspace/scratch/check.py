"""Checks for S058: eps-dependent kinetic parameters of the phi equation (candidate C, psi = 1 flat front)."""
import sys
sys.path.insert(0, "scratch")
import sympy as s
import pint
from tw import P, solve, drho_vs0, I_k, tau_S015, tau_new

ureg = pint.UnitRegistry()
x, eps, v, tau, lam, D, rho_i, L, c, A = s.symbols("xi epsilon v tau lambda D rho_i L c A", positive=True)
ph = s.Symbol("phi", positive=True)
phi0 = 1 / (1 + s.exp(-x / eps))
fprime = lambda p: p * (1 - p) * (1 - 2 * p)
g = lambda p: p**2 * (1 - p)**2


def check_s1():
    res = s.simplify(eps**2 * s.diff(phi0, x, 2) - fprime(phi0))
    dphi = s.simplify(s.diff(phi0, x) - phi0 * (1 - phi0) / eps)
    # integrals over xi written in phi: dxi = eps dphi/(phi(1-phi))
    I1 = s.integrate((ph * (1 - ph) / eps)**2 * eps / (ph * (1 - ph)), (ph, 0, 1))
    I2 = s.integrate(g(ph), (ph, 0, 1))
    print("S1: eps^2 phi0'' - f'(phi0) =", res, "; phi0' - phi0(1-phi0)/eps =", dphi,
          "; int phi0'^2 dxi =", I1, "; int g(phi0) phi0' dxi =", I2)


def check_s2():
    d, kap = s.symbols("d kappa")
    # solvability: tau v int phi0'^2 = eps^2 kappa int phi0'^2 + lambda d int g phi0'  (flat: kappa = 0)
    I1, I2 = 1 / (6 * eps), s.Rational(1, 30)
    sol_v = s.solve(s.Eq(tau * v * I1, lam * d * I2), d)[0]
    sol_k = s.solve(s.Eq(0, -eps**2 * kap * I1 + lam * d * I2), d)[0]
    print("S2: kinetic: d =", sol_v, "-> beta =", s.simplify(sol_v / v), "; static: d =", sol_k,
          "-> d0' =", s.simplify(sol_k / kap), "; so a1 =", s.simplify(sol_k / kap * lam / eps),
          "= parameters.json a1 =", P["a1"])


def check_s3():
    e = P["eps"]; a1 = P["a1"]; ri = P["rho_i"]; d0 = P["d0"]; r0 = P["rho_vs"]
    lamv = a1 * e * ri / (d0 * r0)
    d0p = d0 * r0 / ri
    q = (a1 * e * ureg.m * ri * ureg("kg/m^3") / (d0 * ureg.m * r0 * ureg("kg/m^3"))).to_base_units()
    print(f"S3: d0' = {d0p:.4e} m; lambda_phi = {lamv:.4e} (S015 4.5781e+09); a1 eps/d0' = {a1*e/d0p:.4e}; units {q.units}")


def check_s4():
    G, cst = s.symbols("G c_0")
    # quasi-static water eq. in the moving frame: rho_i v phi0' = d/dxi[(1-phi0) D rho_v']
    rv_p = -rho_i * v / D
    lhs = rho_i * v * s.diff(phi0, x)
    rhs = s.diff((1 - phi0) * D * rv_p, x)
    print("S4: with rho_v' = -rho_i v/D: residual =", s.simplify(lhs - rhs),
          "; flux (1-phi0) D rho_v' -> 0 in ice:", s.limit((1 - phi0) * D * rv_p, x, s.oo),
          "; gas-side gradient:", s.limit(rv_p, x, -s.oo))


def check_s5():
    w = 30 * g(phi0) * s.diff(phi0, x)
    # odd symmetry: w(-xi) = w(xi)
    sym = s.simplify(w.subs(x, -x) - w)
    first = s.integrate(30 * g(ph) * eps * s.log(ph / (1 - ph)), (ph, 0, 1))  # int w xi dxi, xi = eps ln(phi/(1-phi))
    norm = s.integrate(30 * g(ph), (ph, 0, 1))
    print("S5: w(-xi) - w(xi) =", sym, "; int w dxi =", norm, "; int w xi dxi =", s.simplify(first))


def check_s6():
    T = s.Function("T")
    k = lambda p: s.Symbol("k_a") + (s.Symbol("k_i") - s.Symbol("k_a")) * p
    q = (c - A * phi0) / k(phi0)
    # check that k T' = c - A phi0 solves d/dxi(k T') = -A phi0' with A = rho_i L v
    print("S6: d/dxi(k q) + A phi0' =", s.simplify(s.diff(k(phi0) * q, x) + A * s.diff(phi0, x)),
          "; gas gradient c/k_a:", s.simplify(s.limit(q, x, -s.oo)),
          "; ice gradient:", s.simplify(s.limit(q, x, s.oo)))


def check_s7():
    r, p, pp = s.symbols("r p pp", positive=True)
    ka = s.Symbol("k_a", positive=True)
    kk = lambda z: ka * (1 + (r - 1) * z)
    # Theta(phi) = eps*[ c * int_0^phi (1/k - 1/k_a) dz/(z(1-z)) - A * int_0^phi dz/((1-z) k) ]
    # int w Theta dxi = 30 int_0^1 g(phi) Theta(phi) dphi ; swap order: inner int_z^1 g = (1-z)^3(6z^2+3z+1)/30
    G = s.integrate(g(pp), (pp, p, 1))
    print("S7: int_p^1 g - (1-p)^3(6p^2+3p+1)/30 =", s.simplify(G - (1 - p)**3 * (6 * p**2 + 3 * p + 1) / 30))
    integrand_c = s.simplify(30 * G * (1 / kk(p) - 1 / ka) / (p * (1 - p)))
    integrand_A = s.simplify(-30 * G / ((1 - p) * kk(p)))
    Ir = s.integrate((1 - p)**2 * (6 * p**2 + 3 * p + 1) / (1 + (r - 1) * p), (p, 0, 1))
    Ir = s.simplify(Ir)
    print("    I(r) closed form =", Ir)
    print("    integrand_c + (r-1)/k_a * Ifun =", s.simplify(integrand_c + (r - 1) / ka * (1 - p)**2 * (6 * p**2 + 3 * p + 1) / (1 + (r - 1) * p)))
    print("    integrand_A + 1/k_a * Ifun =", s.simplify(integrand_A + 1 / ka * (1 - p)**2 * (6 * p**2 + 3 * p + 1) / (1 + (r - 1) * p)))
    rv = P["k_i"] / P["k_a"]
    Inum = float(Ir.subs(r, rv)) if not isinstance(Ir, s.Piecewise) else float(Ir.args[0][0].subs(r, rv))
    print(f"    r = k_i/k_a = {rv}; I(r) closed = {Inum:.10f}; quadrature = {I_k(rv):.10f}")
    # combine: m eps I/k_a * [-(A) - (r-1) c] with c = k_a G_a, A = c - k_i G_i  ->  m eps r I (G_i - G_a)
    Ga, Gi, m, e = s.symbols("G_a G_i m e")
    expr = m * e * Ir * (-(ka * Ga - ka * r * Gi) - (r - 1) * ka * Ga) / ka
    print("    m eps I/k_a[-A-(r-1)c] - m eps r I (G_i-G_a) =", s.simplify(expr - m * e * r * Ir * (Gi - Ga)))
    return Ir


def check_s8():
    # v-part of S7 moved into tau: beta = a1 tau/(eps lam) - rho_vs' L eps I/k_a  ->  tau = eps lam/a1 (beta + rho_vs' L eps I/k_a)
    b, a1, dr, Ib, ka = s.symbols("beta a_1 drho I k_a", positive=True)
    t_new = eps * lam / a1 * (b + dr * L * eps * Ib / ka)
    print("S8: a1 tau/(eps lam) - dr L eps I/k_a - beta =", s.simplify(a1 * t_new / (eps * lam) - dr * L * eps * Ib / ka - b))
    e = P["eps"]
    lamv, tv = tau_new(e)
    l15, t15 = tau_S015(e)
    t0 = e * lamv * P["beta"] / P["a1"]
    print(f"    tau_phi(new) = {tv:.6e} s ; leading term eps lam beta/a1 = {t0:.6e} s ; eps^2 beta_sigma/d0 = {e**2*P['beta_sigma']/P['d0']:.6e} s ;"
          f" heat part / leading = {tv/t0-1:.3e} ; S015 tau_phi = {t15:.6e} s (ratio S015/new = {t15/tv:.5f})")
    # units with pint
    Q = ureg.Quantity
    lead = Q(P["beta"], "s/m")
    heat = Q(drho_vs0(), "kg/m^3/K") * Q(P["L_sub"], "J/kg") * Q(e, "m") / Q(P["k_a"], "W/m/K")
    tau_u = (Q(e, "m") * lamv * (lead + heat * I_k(P["k_i"] / P["k_a"])) / P["a1"]).to("s")
    print(f"    units: beta -> {lead.to_base_units().units}; rho_vs' L eps/k_a -> {heat.to_base_units().units}; tau_phi -> {tau_u:.6e}")


def check_s9():
    T0 = P["T0"]
    K0, K2, K3, K4, K5 = [P["ashrae_K%d" % i] for i in (0, 2, 3, 4, 5)]
    import math
    def rho_vs_K(TK):
        pv = math.exp(K0 / TK + P["ashrae_K1"] + K2 * TK + K3 * TK**2 + K4 * TK**3 + K5 * math.log(TK))
        return P["rho_a"] * P["b_vs"] * pv / (P["p_atm"] - pv)
    hh = 1e-3
    fd = (rho_vs_K(T0 + hh) - rho_vs_K(T0 - hh)) / (2 * hh)
    print(f"S9: drho_vs0 closed form = {drho_vs0():.8e} kg m^-3 K^-1 ; central difference of the ASHRAE law = {fd:.8e} ;"
          f" rel diff {drho_vs0()/fd-1:.1e} ; Clausius-Clapeyron L rho_vs0/(R_v T0^2) = {P['L_sub']*P['rho_vs']/(P['R_v']*T0**2):.5e}")


def check_s10():
    eb = P["eps"]; beta = P["beta"]; r = P["k_i"] / P["k_a"]; I = I_k(r)
    out = []
    for name, fn in (("S015", tau_S015), ("new", tau_new)):
        for fac in (1.0, 0.5):
            e = eb * fac
            lamv, tv = fn(e)
            o = solve(e, tv, lamv, heat=True, h=0.025, eps_b=eb)
            out.append(f"{name} eps={fac}eps_b: beta_eff/beta-1={o['beta_eff']/beta-1:+.3e}")
    print("S10: flat-front traveling wave (h = eps/40, lambda u = 1e-3 at eps_b):", "; ".join(out))
    a = P["a1"] * P["a2"] * eb * (1 / (0.5 * (P["k_i"] / P["C_i"] + P["k_a"] / P["C_a"])) + 1 / P["D_v"]) / beta
    print(f"     S015 predicted offset a1 a2 eps (1/D_heat + 1/D_v)/beta = {a:+.3e} at eps_b, {a/2:+.3e} at eps_b/2")


def check_s11():
    eb = P["eps"]; beta = P["beta"]; r = P["k_i"] / P["k_a"]; I = I_k(r)
    out = []
    for fac in (1.0, 0.5):
        e = eb * fac
        lamv, tv = tau_new(e)
        o = solve(e, tv, lamv, heat=True, h=0.025, eps_b=eb, theta_gas=-0.1)
        pred = P["a1"] * tv / (e * lamv) + o["m"] * e * r * I * (o["G_i"] - o["G_a"]) / o["v"]
        out.append(f"eps={fac}eps_b: G_a={o['G_a']:.1f} K/m, beta_eff/beta-1={o['beta_eff']/beta-1:+.4e}, predicted {pred/beta-1:+.4e}")
    print("S11: imposed gas gradient (theta = -0.1 K at the gas end):", "; ".join(out))
    print(f"     offset length eps I (r-1) = {eb*I*(r-1):.3e} m = {I*(r-1):.3f} eps; at G_a = 3000 K/m: "
          f"delta rho = {drho_vs0()*eb*I*(r-1)*3000:.2e} kg/m3 vs d0 kappa rho_vs0 (kappa=1e5) = {P['d0']*1e5*P['rho_vs']:.2e}")


def check_s12():
    eb = P["eps"]; beta = P["beta"]
    out = []
    for H in (0.25, 0.5, 1.0):
        for fac in (1.0, 0.5):
            e = eb * fac
            lamv, tv = tau_new(e)
            o = solve(e, tv, lamv, heat=True, h=H / fac, eps_b=eb, Sg=48.0 if fac == 1 else 96.0, Si=16.0)
            out.append(f"H={H}eps_b,h/eps={H/fac}: {o['beta_eff']/beta-1:+.2e}")
    print("S12: fixed mesh spacing H (2nd-order finite differences, illustration):", "; ".join(out))


def check_result():
    import importlib
    importlib.import_module("check_result")  # runs scratch/check_result.py: parses result_expr and evaluates it


if __name__ == "__main__":
    for f in (check_s1, check_s2, check_s3, check_s4, check_s5, check_s6, check_s7, check_s8, check_s9, check_s10, check_s11, check_s12, check_result):
        f()
