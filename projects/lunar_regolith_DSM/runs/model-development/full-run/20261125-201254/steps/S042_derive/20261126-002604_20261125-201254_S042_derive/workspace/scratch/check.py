"""Checks for S042: thin-interface analysis of the S039 energy equation (ice and vapor, no grains).
Every function is self-contained (own imports and symbols) and can be rerun alone."""

K_I = 2.29   # W/m/K, parameters.json
K_A = 0.02   # W/m/K, parameters.json


def check_s1():
    """R4 - L_sub*R3 (S039) equals the reduced energy equation."""
    import sympy as sp
    x, t = sp.symbols('x t')
    rho_i, c_i, C_g, k_i, k_a, L, T0, W, a_at = sp.symbols('rho_i c_i C_g k_i k_a L_sub T_0 W a_at', positive=True)
    phi = sp.Function('phi')(x, t)
    rv = sp.Function('rho_v')(x, t)
    T = sp.Function('T')(x, t)
    D = sp.Function('D_v')
    sig = sp.Function('sigma_v')(x, t)
    phit = sp.diff(phi, t)
    J = -D(T) * (1 - phi) / T * sp.diff(rv * T, x) + sig * a_at * W * (rho_i - rv) * phit * sp.sign(sp.diff(phi, x))
    C = phi * rho_i * c_i + (1 - phi) * C_g
    k = phi * k_i + (1 - phi) * k_a
    R3 = sp.diff(rho_i * phi + (1 - phi) * rv, t) + sp.diff(J, x)
    R4 = sp.diff(C * (T - T0) + L * (1 - phi) * rv, t) + sp.diff(-k * sp.diff(T, x) + L * J, x)
    red = sp.diff(C * (T - T0), t) - L * rho_i * sp.diff(phi, t) - sp.diff(k * sp.diff(T, x), x)
    print("S1: R4 - L_sub*R3 - reduced =", sp.expand(R4 - L * R3 - red))


def check_s2():
    """Bulk limits of the reduced energy equation are the S038 bulk heat equations."""
    import sympy as sp
    x, t = sp.symbols('x t')
    rho_i, c_i, C_g, k_i, k_a, L, T0 = sp.symbols('rho_i c_i C_g k_i k_a L_sub T_0', positive=True)
    T = sp.Function('T')(x, t)
    out = []
    for ph, target in [(1, rho_i * c_i * sp.diff(T, t) - k_i * sp.diff(T, x, 2)),
                       (0, C_g * sp.diff(T, t) - k_a * sp.diff(T, x, 2))]:
        C = ph * rho_i * c_i + (1 - ph) * C_g
        k = ph * k_i + (1 - ph) * k_a
        red = sp.diff(C * (T - T0), t) - L * rho_i * 0 - sp.diff(k * sp.diff(T, x), x)
        out.append(sp.simplify(red - target))
    print("S2: ice bulk minus S038 ice eq:", out[0], "; gas bulk minus S038 reduced gas eq:", out[1])


def check_s3():
    """Inner frame: d_t -> -v_n d_r, and O(W^-2) balance d_eta(k d_eta T0)=0 forces T0 const."""
    import sympy as sp
    r, t, v, eta, W = sp.symbols('r t v_n eta W', real=True)
    F = sp.Function('F')
    lhs = sp.diff(F(r - v * t), t)
    rhs = -v * sp.diff(F(r - v * t), r)
    print("S3: d_t F(r - v t) + v d_r F =", sp.simplify(lhs - rhs))
    # leading order: k(eta) T0' = const = c ; bounded T0 at both ends with k -> k_i, k_a needs c = 0
    c = sp.symbols('c')
    T0 = sp.integrate(c / sp.Symbol('k_a', positive=True), (eta, 0, sp.Symbol('Y', positive=True)))
    print("S3: gas-side growth of T0 with flux c:", T0, "-> bounded as Y->oo only if c = 0")


def check_s4():
    """Integrate inner energy balance from the ice side: Phi = phi0 q_i + (1-phi0) q_g."""
    import sympy as sp
    p, v, rho_i, c_i, C_g, L, Ts, T0, qi = sp.symbols('p v_n rho_i c_i C_g L_sub T_s T_0 q_i', real=True)
    C = lambda ph: ph * rho_i * c_i + (1 - ph) * C_g
    # dPhi/dr = -v d/dr[C(phi0)(Ts-T0)] + L rho_i v dphi0/dr ; integrate from phi0=1 (ice) to phi0=p
    Phi = qi - v * (C(p) - C(1)) * (Ts - T0) + L * rho_i * v * (p - 1)
    Leff = rho_i * L - (rho_i * c_i - C_g) * (Ts - T0)
    qg = qi - v * Leff
    print("S4: Phi - [p q_i + (1-p) q_g] =", sp.simplify(sp.expand(Phi - (p * qi + (1 - p) * qg))),
          "; Phi(p=0) - q_g =", sp.simplify(Phi.subs(p, 0) - qg))


def check_s5():
    """Gas-side limit gives the S038 latent-heat balance."""
    import sympy as sp
    v, rho_i, c_i, C_g, L, Ts, T0, k_i, k_a, gi, gg = sp.symbols('v_n rho_i c_i C_g L_sub T_s T_0 k_i k_a g_i g_g', real=True)
    Leff = rho_i * L - (rho_i * c_i - C_g) * (Ts - T0)
    stefan = Leff * v - (k_i * gi - k_a * gg)
    s038 = rho_i * L * v - (k_i * gi - k_a * gg) - (rho_i * c_i - C_g) * (Ts - T0) * v
    print("S5: L_eff v_n - (q_i - q_g) minus S038 R7 =", sp.simplify(stefan - s038))


def check_s6():
    """Excess integrals of the reduced energy density and of the flux vanish."""
    import mpmath as mp
    phi0 = lambda e: (1 - mp.tanh(e / mp.sqrt(2))) / 2
    ex_e = mp.quad(lambda e: phi0(e), [0, mp.inf]) - mp.quad(lambda e: 1 - phi0(e), [-mp.inf, 0])
    print("S6: int (phi0 - Theta(-eta)) d eta =", mp.nstr(ex_e, 3),
          "; flux excess / (q_i - q_g) = int_0^inf phi0 - int_-inf^0 (1-phi0) =", mp.nstr(ex_e, 3))


def check_s7():
    """Domain integral of a divergence vanishes on a periodic domain (energy, 1D example)."""
    import sympy as sp
    x = sp.symbols('x', real=True)
    ell = sp.symbols('ell', positive=True)
    phi = sp.Rational(1, 2) + sp.sin(2 * sp.pi * x / ell) / 3
    T = 200 + sp.cos(2 * sp.pi * x / ell)
    rv = 1 + sp.sin(4 * sp.pi * x / ell) / 2
    k = phi * 2 + (1 - phi) * sp.Rational(1, 50)
    J = -(1 - phi) * sp.diff(rv * T, x) / T
    FE = -k * sp.diff(T, x) + 3 * J
    import mpmath as mp
    f = sp.lambdify(x, sp.diff(FE, x).subs(ell, 1), 'mpmath')
    val = mp.quad(f, [0, 0.25, 0.5, 0.75, 1])
    ends = sp.simplify((FE.subs(x, ell) - FE.subs(x, 0)))
    print("S7: F_E(ell) - F_E(0) =", ends, "; numeric int_0^1 d_x F_E dx =", mp.nstr(val, 3))


def _jump_coeffs(s):
    import mpmath as mp
    kap = lambda p: 1 + (s - 1) * p
    deta = lambda p: 1 / (mp.sqrt(2) * p * (1 - p))  # |d eta / d p|
    # J_g = k_a int[(1-phi0)/k - Theta(eta)/k_a] d eta ; J_i = k_i int[phi0/k - Theta(-eta)/k_i] d eta
    Jg = mp.quad(lambda p: ((1 - p) / kap(p) - 1) * deta(p), [0, 0.5]) + mp.quad(lambda p: (1 - p) / kap(p) * deta(p), [0.5, 1])
    Ji = mp.quad(lambda p: (s * p / kap(p)) * deta(p), [0, 0.5]) + mp.quad(lambda p: (s * p / kap(p) - 1) * deta(p), [0.5, 1])
    return Jg, Ji


def check_s8():
    """Matching of the inner T to the outer extrapolations gives the jump; check via direct eta-quadrature."""
    import mpmath as mp
    s = K_I / K_A
    phi0 = lambda e: (1 - mp.tanh(e / mp.sqrt(2))) / 2
    k = lambda e: K_A * (1 + (s - 1) * phi0(e))
    gg, gi = 1.3, 0.4  # arbitrary outer gradients (K per W)
    qg, qi = K_A * gg, K_I * gi
    Phi = lambda e: phi0(e) * qi + (1 - phi0(e)) * qg
    # finite limits +-40 (tails ~ exp(-40 sqrt2)); infinite limits amplify float/mpf rounding of the constants
    Tg0 = mp.quad(lambda e: Phi(e) / k(e) - qg / K_A, [0, 40])
    Ti0 = -mp.quad(lambda e: Phi(e) / k(e) - qi / K_I, [-40, 0])
    Jg, Ji = _jump_coeffs(s)
    print("S8: (T_g(0)-T_i(0))/W direct =", mp.nstr(Tg0 - Ti0, 10), "; J_g g_g + J_i g_i =", mp.nstr(Jg * gg + Ji * gi, 10))


def check_s9():
    """Closed forms J_g = -ln(s)/sqrt2, J_i = +ln(s)/sqrt2 for linear k."""
    import mpmath as mp
    for s in [2.0, 10.0, K_I / K_A]:
        Jg, Ji = _jump_coeffs(s)
        print("S9: s=%.2f J_g=%s (-ln s/sqrt2=%s) J_i=%s" % (s, mp.nstr(Jg, 10), mp.nstr(-mp.log(s) / mp.sqrt(2), 10), mp.nstr(Ji, 10)))
    print("S9: J_k = ln(k_i/k_a)/sqrt2 =", mp.nstr(mp.log(K_I / K_A) / mp.sqrt(2), 10))


def check_s10():
    """Layered steady conduction with the interface resistance R_W: relative flux error."""
    import sympy as sp
    W, li, lT, ki, ka, Jk, dT = sp.symbols('W ell_i ell_T k_i k_a J_k DeltaT_0', positive=True)
    # at rest q is uniform; jump T_g(0)-T_i(0) = W J_k (g_i - g_g) = W J_k q (1/k_i - 1/k_a)
    q = sp.symbols('q')
    RW = W * Jk * (1 / ki - 1 / ka)
    q_pf = sp.solve(sp.Eq(dT, q * (li / ki + lT / ka) + q * RW), q)[0]
    q_sh = dT / (li / ki + lT / ka)
    rel = sp.simplify((q_pf - q_sh) / q_sh)
    lead = sp.series(rel, W, 0, 2).removeO()
    target = Jk * W * (1 / ka - 1 / ki) / (li / ki + lT / ka)
    print("S10: first-order rel. flux error - target =", sp.simplify(lead - target))
    import math
    jk = math.log(K_I / K_A) / math.sqrt(2)
    for Wv, lTv in [(0.7e-6, 10e-6), (0.7e-6, 100e-6), (0.2e-6, 10e-6)]:
        val = jk * Wv * (1 / K_A - 1 / K_I) / (0 / K_I + lTv / K_A)
        print("S10: W=%.1e ell_T=%.0e (ell_i/k_i -> 0): dq/q = %.4f" % (Wv, lTv, val))


def check_s11():
    """Gibbs-Thomson temperature offset dT_GT = T_GT - T_g(0) = W(G_g g_g + G_i g_i)."""
    import mpmath as mp
    s = K_I / K_A
    kap = lambda p: 1 + (s - 1) * p
    tau_g = lambda p: -mp.log((s + 1) * p / kap(p)) / mp.sqrt(2)
    tau_i = lambda p: -mp.log(kap(p) / ((1 - p) * (s + 1))) / mp.sqrt(2)
    wq = lambda p: 30 * p**2 * (1 - p)**2
    # check tau closed forms against quadrature at one point
    pp = mp.mpf('0.2')
    tg_q = mp.quad(lambda p: -(1 - p) / kap(p) / (mp.sqrt(2) * p * (1 - p)), [0.5, pp])
    ti_q = mp.quad(lambda p: -(s * p) / kap(p) / (mp.sqrt(2) * p * (1 - p)), [0.5, pp])
    TGg = mp.quad(lambda p: wq(p) * tau_g(p), [0, 0.5, 1])
    TGi = mp.quad(lambda p: wq(p) * tau_i(p), [0, 0.5, 1])
    deta = lambda p: 1 / (mp.sqrt(2) * p * (1 - p))
    Tg0_g = mp.quad(lambda p: ((1 - p) / kap(p) - 1) * deta(p), [0, 0.5])
    Tg0_i = mp.quad(lambda p: (s * p / kap(p)) * deta(p), [0, 0.5])
    Gg, Gi = TGg - Tg0_g, TGi - Tg0_i
    print("S11: tau_g(0.2) closed", mp.nstr(tau_g(pp), 10), "quad", mp.nstr(tg_q, 10), "; tau_i closed", mp.nstr(tau_i(pp), 10), "quad", mp.nstr(ti_q, 10))
    print("S11: (T_g(0)-T_*)/W: g_g coeff", mp.nstr(Tg0_g, 8), "(-ln(s+1)/sqrt2 =", mp.nstr(-mp.log(s + 1) / mp.sqrt(2), 8), ") g_i coeff", mp.nstr(Tg0_i, 8))
    print("S11: G_g =", mp.nstr(Gg, 8), "; G_i =", mp.nstr(Gi, 8))
    # size: rest state, g_i = (k_a/k_i) g_g ; W=0.7 um, g_g = 1e4 K/m, dln rho_vs/dT ~ L m_w/(k_B T^2) at 193 K
    gg = 1e4
    dT = 0.7e-6 * (Gg * gg + Gi * gg * K_A / K_I)
    dln = 2.83e6 * 2.9915e-26 / (1.380649e-23 * 193.15**2)
    print("S11: rest example dT_GT = %.3e K ; relative rho_vs offset = %.3e ; d0 chi at R=5um = %.3e" % (
        float(dT), float(dT) * dln, 0.109 * 2.9915e-26 / (919 * 1.380649e-23 * 193.15) / 5e-6))


def check_s12():
    """Harmonic alternative 1/k = phi/k_i + (1-phi)/k_a: rest jump vanishes, latent part does not."""
    import mpmath as mp
    phi0 = lambda e: (1 - mp.tanh(e / mp.sqrt(2))) / 2
    invk = lambda e: phi0(e) / K_I + (1 - phi0(e)) / K_A
    lim = [-40, 0, 40]  # finite limits, tails ~ exp(-40 sqrt2)
    Mg = mp.quad(lambda e: (1 - phi0(e)) * invk(e) - (1 / K_A if e > 0 else 0), lim)
    Mi = mp.quad(lambda e: phi0(e) * invk(e) - (1 / K_I if e < 0 else 0), lim)
    rest = mp.quad(lambda e: invk(e) - (1 / K_A if e > 0 else 1 / K_I), lim)
    pred = mp.quad(lambda e: phi0(e) * (1 - phi0(e)), lim) * (1 / K_I - 1 / K_A)
    print("S12: harmonic k: rest-state excess int(1/k - step) =", mp.nstr(rest, 5),
          "; M_g =", mp.nstr(Mg, 8), "; M_i =", mp.nstr(Mi, 8), "; int phi0(1-phi0)(1/k_i-1/k_a) =", mp.nstr(pred, 8))


def check_s13():
    """Units of every term (pint)."""
    import pint
    u = pint.UnitRegistry()
    rho_i = 919 * u.kg / u.m**3; L = 2.83e6 * u.J / u.kg; v = 1e-9 * u.m / u.s
    k_i = 2.29 * u.W / u.m / u.K; k_a = 0.02 * u.W / u.m / u.K; g = 1e4 * u.K / u.m
    c_i = 1960 * u.J / u.kg / u.K; C_g = 1840 * u.J / u.m**3 / u.K; dT = 1 * u.K; W = 1e-6 * u.m
    terms1 = [rho_i * L * v, k_i * g, k_a * g, (rho_i * c_i - C_g) * dT * v]
    print("S13: R1 terms:", [str(x.to_base_units().units) for x in terms1])
    print("S13: R2/R5 terms:", str(dT.units), str((W * g).to(u.K).units))
    lT = 1e-5 * u.m; li = 1e-5 * u.m
    print("S13: R4 term:", str((W * (1 / k_a - 1 / k_i) / (li / k_i + lT / k_a)).to_base_units().units))
    print("S13: L_eff:", str((rho_i * L).to_base_units().units), str(((rho_i * c_i - C_g) * dT).to_base_units().units))


def check_result():
    """Parse the result string and compare with a symbolic build."""
    import sympy as sp
    import math
    res = open('scratch/result.txt').read().strip()
    names = ['x', 'y', 'z', 't', 'rho_i', 'L_sub', 'c_i', 'C_g', 'k_i', 'k_a', 'T_0', 'W', 'J_k', 'G_g', 'G_i',
             'ell_T', 'ell_i', 'dq_rel']
    ns = {n: sp.Symbol(n) for n in names}
    X = [ns[c] for c in 'xyzt']
    fns = ['v_n', 'T_I', 'dTn_i', 'dTn_g', 'dT_jump', 'dT_GT']
    for f in fns:
        ns[f] = sp.Function(f)
    ns['Derivative'] = sp.Derivative
    R = sp.sympify(res, locals=ns)
    v, TI, gi, gg, dj, dgt = [ns[f](*X) for f in fns]
    s = ns
    jk = math.log(2.29 / 0.02) / math.sqrt(2)
    built = (s['rho_i'] * s['L_sub'] * v - s['k_i'] * gi + s['k_a'] * gg - (s['rho_i'] * s['c_i'] - s['C_g']) * (TI - s['T_0']) * v,
             dj - s['W'] * s['J_k'] * (gi - gg),
             s['J_k'] - jk,
             s['dq_rel'] - s['J_k'] * s['W'] * (1 / s['k_a'] - 1 / s['k_i']) / (s['ell_i'] / s['k_i'] + s['ell_T'] / s['k_a']),
             dgt - s['W'] * (s['G_g'] * gg + s['G_i'] * gi),
             s['G_g'] - 3.361208,
             s['G_i'] + 3.361208)
    print("RESULT: len", len(R), "; diffs:", [sp.N(sp.simplify(a - b), 6) for a, b in zip(R, built)])


if __name__ == '__main__':
    import sys
    fs = [check_s1, check_s2, check_s3, check_s4, check_s5, check_s6, check_s7, check_s8, check_s9,
          check_s10, check_s11, check_s12, check_s13]
    sel = sys.argv[1:]
    for f in fs:
        if not sel or f.__name__ in sel:
            f()
            sys.stdout.flush()
    import os
    if os.path.exists('scratch/result.txt'):
        check_result()
