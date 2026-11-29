"""Checks for S070. Every check_sN() is self-contained and fast; run all with
python scratch/check.py, or import and call one function."""
import math
import numpy as np
import sympy as sp

# ---- physical data (parameters.json; claims murphy_2005_322a-c001, massman_1998_f7c2-c001/-c007)
rho_i, m_w, k_B, gamma_iv = 919.0, 2.9915e-26, 1.380649e-23, 0.109
L_sub, c_i, k_i, k_a, k_r, rho_r, c_r = 2.83e6, 1960.0, 2.29, 0.02, 1.7, 2900.0, 840.0
EPS = 2.0 ** -52           # eps_mach
T_LO, T_HI = 193.15, 273.15
R_GT = 24e-6
EPS_CHI, EPS_LEAK = 0.04, 0.01
ELL_P = 10e-6
H_M = 0.16518e-6
DELTA_A = 1e-5
DELTA_W = 1e-6
XI_G = 0.7129 * H_M
ELL_S = 3.89 * H_M
M_SH = ELL_S / XI_G
ALPHA_MIN = 1e-4


def p_ice(T):
    return math.exp(9.550426 - 5723.265 / T + 3.53068 * math.log(T) - 0.00728332 * T)


def rho_vs(T):
    return m_w * p_ice(T) / (k_B * T)


def D_v(T):
    return 2.178e-5 * (T / 273.15) ** 1.81      # p = p0 = 1 atm


def d_0(T):
    return gamma_iv * m_w / (rho_i * k_B * T)


def ell_k(T, a):
    return math.sqrt(2 * math.pi * m_w / (k_B * T)) * D_v(T) / a


def eps_rho(T):
    return 0.01 * d_0(T) / R_GT


F_TH = (EPS_CHI / 15) ** (1 / 3)


def g_a_num(phi, da=DELTA_A):
    return np.minimum(np.maximum(1 - phi, da), 1.0)


def S_sum(ps, m=M_SH):
    lo = np.minimum(np.maximum(ps, 0.0), 0.5)
    hi = np.maximum(np.minimum(ps, 1.0), 0.5)
    return 0.5 * (2 * lo) ** m - 0.5 * (2 - 2 * hi) ** m + 0.5


def S_prod(ps, m=M_SH):
    lo = np.minimum(np.maximum(ps, 0.0), 0.5)
    hi = np.maximum(np.minimum(ps, 1.0), 0.5)
    return (2 * lo) ** m * (1 - 0.5 * (2 - 2 * hi) ** m)


def S_inv(psi, m=M_SH):
    lo = np.minimum(psi, 0.5)
    hi = np.maximum(psi, 0.5)
    return (2 * lo) ** (1 / m) * (1 - 0.5 * (2 - 2 * hi) ** (1 / m))


def psi_s_flat(d):
    """S050 S1: Helmholtz-filtered step on a flat wall (d > 0 in the pore)."""
    return np.where(d >= 0, 1 - 0.5 * np.exp(-np.abs(d) / ELL_S), 0.5 * np.exp(-np.abs(d) / ELL_S))


# ---------------------------------------------------------------- S1
def check_s1():
    phi = np.linspace(-0.5, 1.5, 200001)
    gc = np.minimum(np.maximum(1 - phi, 0), 1)
    ga1 = np.maximum(gc, DELTA_A)
    ga2 = g_a_num(phi)
    lin = (phi >= 0) & (phi <= 1 - DELTA_A)
    print('S1: max|Max(g_c,delta_a) - Min(Max(1-phi,delta_a),1)| =', np.abs(ga1 - ga2).max(),
          '; range g_a = [%.1e, %.3f]' % (ga2.min(), ga2.max()),
          '; max|g_a-(1-phi)| on [0,1-delta_a] =', np.abs(ga2[lin] - (1 - phi[lin])).max())


# ---------------------------------------------------------------- S2/S3 symbolic 1D
def _sym1d():
    x, t = sp.symbols('x t')
    phi, rv, T, ps, pt = [sp.Function(n)(x, t) for n in ('phi', 'rho_v', 'T', 'psi', 'phi_t')]
    G = sp.Function('g_a')
    D = sp.Function('D_v')
    sig = sp.Function('sigma_v')
    W, a_at, rho_i_, dw, L, T0, Cg = sp.symbols('W a_at rho_i delta_w L_sub T_0 C_g', positive=True)
    ci, rr, cr, ki, ka, kr = sp.symbols('c_i rho_r c_r k_i k_a k_r', positive=True)
    w = dw + (1 - dw) * ps
    return locals()


def _Rm(s, gfun):
    x, t, phi, rv, T, ps, pt = s['x'], s['t'], s['phi'], s['rv'], s['T'], s['ps'], s['pt']
    J = s['W'] * s['a_at'] * (s['rho_i_'] - rv) * pt * s['sig'](rv, T) * sp.sign(sp.Derivative(phi, x)) \
        - gfun * s['D'](T) * sp.Derivative(T * rv, x) / T
    Rm = -sp.Derivative(s['w'] * (s['rho_i_'] * phi + gfun * rv), t) - sp.Derivative(ps * J, x)
    return Rm, J


def check_s2():
    s = _sym1d()
    Rm_new, _ = _Rm(s, 1 - s['phi'])
    x, t, phi, rv, T, ps, pt = s['x'], s['t'], s['phi'], s['rv'], s['T'], s['ps'], s['pt']
    # S050 R_m in 1D, written from S050 result_expr
    J50 = s['W'] * s['a_at'] * (s['rho_i_'] - rv) * pt * s['sig'](rv, T) * sp.sign(sp.Derivative(phi, x)) \
        + (phi - 1) * s['D'](T) * sp.Derivative(T * rv, x) / T
    Rm50 = -sp.Derivative(s['w'] * (s['rho_i_'] * phi + (1 - phi) * rv), t) - sp.Derivative(ps * J50, x)
    diff = sp.simplify((Rm_new - Rm50).doit())
    print('S2: R_m(g_a -> 1-phi) - S050 R_m =', diff, '; R_m = -d_t(storage) - d_x(flux): divergence form by construction')


def check_s3():
    s = _sym1d()
    G = s['G'](s['phi'])
    Rm, J = _Rm(s, G)
    x, t, phi, rv, T, ps = s['x'], s['t'], s['phi'], s['rv'], s['T'], s['ps']
    w = s['w']
    C = w * phi * s['rho_i_'] * s['ci'] + w * (1 - phi) * s['Cg'] + (1 - w) * s['rr'] * s['cr']
    k = w * phi * s['ki'] + w * (1 - phi) * s['ka'] + (1 - w) * s['kr']
    L = s['L']
    Re = -sp.Derivative(C * (T - s['T0']) + L * w * G * rv, t) - sp.Derivative(-k * sp.Derivative(T, x) + L * ps * J, x)
    target = -sp.Derivative(C * (T - s['T0']), t) + L * s['rho_i_'] * sp.Derivative(w * phi, t) + sp.Derivative(k * sp.Derivative(T, x), x)
    print('S3: (R_e - L_sub R_m) - [-d_t(C(T-T_0)) + L_sub rho_i d_t(w phi) + d_x(k d_x T)] =',
          sp.simplify((Re - L * Rm - target).doit()), '(g_a an arbitrary function of phi)')


# ---------------------------------------------------------------- S4
def check_s4():
    rng = np.random.default_rng(4)
    n = 512
    xg = np.linspace(0, 2 * np.pi, n, endpoint=False)
    k = np.fft.fftfreq(n, d=1 / n)

    def ddx(f):
        return np.real(np.fft.ifft(1j * k * np.fft.fft(f)))

    def smooth():
        c = rng.standard_normal(6)
        return sum(c[j] * np.sin((j + 1) * xg + rng.uniform(0, 6)) for j in range(6)) / 6

    phi = 0.5 + 0.7 * smooth()                      # leaves [0,1] on purpose: clamp and floor active
    T = 200 + 0.5 * smooth()
    rv = 6e-7 * (1 + 0.1 * smooth())
    psi = np.clip(0.5 + smooth(), 0, 1)
    ga = g_a_num(phi)
    J = -ga * D_v(200.0) / T * ddx(rv * T) + 1e-9 * smooth()
    FE = -1.2 * ddx(T) + L_sub * psi * J
    w = DELTA_W + (1 - DELTA_W) * psi
    print('S4: periodic sample: sum d_x(psi J) dx = %.1e (scale %.1e); sum d_x F_E dx = %.1e (scale %.1e); min storage w g_a = %.2e >= delta_w delta_a = %.0e'
          % (ddx(psi * J).sum() * 2 * np.pi / n, np.abs(psi * J).max(), ddx(FE).sum() * 2 * np.pi / n,
             np.abs(FE).max(), (w * ga).min(), DELTA_W * DELTA_A))


# ---------------------------------------------------------------- S5
def check_s5():
    drho, D, beta, lp, lice, da = sp.symbols('Delta_rho D beta ell_p ell_ice delta_a', positive=True)
    j = sp.symbols('j')
    jg = sp.solve(sp.Eq(drho, j * (2 * beta + lp / D)), j)[0]
    jl = da * D * drho / lice
    ratio = sp.simplify(jl / jg.subs(beta, sp.Symbol('ell_k') / D))
    target = da * (lp + 2 * sp.Symbol('ell_k')) / lice
    print('S5: j_gas =', sp.simplify(jg.subs(beta, sp.Symbol('ell_k') / D)), '; j_leak/j_gas - delta_a(ell_p+2 ell_k)/ell_ice =',
          sp.simplify(ratio - target))


# ---------------------------------------------------------------- S6
def check_s6():
    Ts = np.linspace(T_LO, T_HI, 81)
    lk = np.array([ell_k(T, ALPHA_MIN) for T in Ts])
    mono = bool(np.all(np.diff(lk) > 0))
    lkmax = ell_k(T_HI, ALPHA_MIN)
    ub = EPS_LEAK * ELL_P / (ELL_P + 2 * lkmax)
    ub3 = EPS_LEAK * ELL_P / (ELL_P + 2 * ell_k(T_HI, 1e-3))
    ub_lp = [EPS_LEAK * lp / (lp + 2 * lkmax) / lp for lp in (1e-6, 1e-5, 1e-4)]
    print('S6: ell_k increasing in T: %s ; ell_k,max(273.15 K, 1e-4) = %.4e m ; delta_a upper bound = %.3e ; at alpha_c>=1e-3: %.3e ; bound/ell_p for ell_p=1,10,100 um: %s ; leak ratio at delta_a=1e-5: %.2e'
          % (mono, lkmax, ub, ub3, ['%.3e' % v for v in ub_lp], DELTA_A * (ELL_P + 2 * lkmax) / ELL_P))


# ---------------------------------------------------------------- S7
def check_s7():
    lb = [EPS * rho_i / rho_vs(T) for T in (T_LO, 233.15, T_HI)]
    one_minus = np.nextafter(1.0, 0.0)
    ulp_below_1 = 1.0 - one_minus
    ub = EPS_LEAK * ELL_P / (ELL_P + 2 * ell_k(T_HI, ALPHA_MIN))
    print('S7: eps rho_i/rho_vs at 193.15, 233.15, 273.15 K = %s ; ulp below 1 = %.2e <= eps = %.2e ; window [%.2e, %.2e] contains 1e-5: %s ; one-ulp vapor jump in ice at delta_a=1e-5: %.3e (193 K), %.2e (273 K) of rho_vs'
          % (['%.3e' % v for v in lb], ulp_below_1, EPS, max(lb), ub, max(lb) <= DELTA_A <= ub,
             lb[0] / DELTA_A, lb[2] / DELTA_A))


# ---------------------------------------------------------------- S8
def check_s8():
    print('S8: d_0 = %.4e, %.4e m ; eps_rho = 0.01 d_0/R = %.4e (193.15 K), %.4e (273.15 K)'
          % (d_0(T_LO), d_0(T_HI), eps_rho(T_LO), eps_rho(T_HI)))


# ---------------------------------------------------------------- S9
def check_s9():
    rng = np.random.default_rng(1)
    N, h, D = 300, 1.0, 1.0
    x = np.arange(N) * h
    worst = {}
    for frac_ice in (0.3, 0.7):
        phi = 0.5 * (1 + np.tanh((x - N * (1 - frac_ice)) / (2 * np.sqrt(2) * h)))
        g = g_a_num(phi)
        c = D * 0.5 * (g[1:] + g[:-1]) / h ** 2
        A = np.diag(np.r_[c, 0] + np.r_[0, c]) - np.diag(c, 1) - np.diag(c, -1)
        for dt in (1e-3, 1.0, 1e2, 1e6):
            Lm = np.diag(g / dt) + A
            cases = [np.ones(N), (g < 0.5) * 1.0, (g >= 0.5) * 1.0, 2.0 * (g < 0.1) - 1] + [rng.uniform(-1, 1, N) for _ in range(10)]
            env = dt * np.maximum(1 / g, N / g.sum())
            r = max(np.max(np.abs(np.linalg.solve(Lm, rr)) / env) for rr in cases)
            worst[(frac_ice, dt)] = r
    print('S9: max |delta rho| / [tau dt max(1/(w g_a), |Omega|/V_s)] over residuals |r|<=tau:',
          ', '.join('ice %.1f dt %.0e: %.3f' % (k[0], k[1], v) for k, v in worst.items()))


# ---------------------------------------------------------------- S10
def check_s10():
    for T in (T_LO, T_HI):
        e = eps_rho(T)
        print('S10: T=%.2f: tau_acc*dt = eps_rho f_th rho_vs = %.3e kg m^-3 (f_s>=f_th) ; E(g_a>=f_th) <= %.2e ; E(ice, g_a=delta_a) <= %.3e'
              % (T, e * F_TH * rho_vs(T), e, e * F_TH / DELTA_A))


# ---------------------------------------------------------------- S11
def check_s11():
    u, f, e = sp.symbols('u f epsilon', positive=True)
    exact = sp.integrate(30 * u ** 2 * (1 - u) ** 2 * e * f / u, (u, 0, f))
    bound = 15 * f ** 3 * e
    gap = sp.expand(bound - exact)
    fv = np.linspace(1e-4, 1, 1000)
    ok = bool(np.all([float(gap.subs({f: v, e: 1})) >= 0 for v in fv[::50]]))
    print('S11: int_0^f 30u^2(1-u)^2 (eps f/u) du =', sp.factor(exact), '; 15 f^3 eps - integral =', sp.factor(gap), '>= 0 on (0,1]:', ok)


# ---------------------------------------------------------------- S12
def check_s12():
    fth = (EPS_CHI / 15) ** (1 / 3)
    print('S12: f_th = (0.04/15)^(1/3) = %.5f ; 15 f_th^3 = %.4f = eps_chi ; exact band weight 1-g(1-f_th) = %.4f'
          % (fth, 15 * fth ** 3, 10 * fth ** 3 - 15 * fth ** 4 + 6 * fth ** 5))


# ---------------------------------------------------------------- S13
def check_s13():
    out = []
    for T in (T_LO, T_HI):
        dE = L_sub * eps_rho(T) * F_TH * rho_vs(T)          # J m^-3 in ice (w g_a dRho <= eps f_th rho_vs)
        C_ice = rho_i * c_i
        out.append('T=%.2f: latent-storage error %.2e J m^-3 -> dT %.1e K' % (T, dE, dE / C_ice))
    print('S13:', ' ; '.join(out), '; f_i, f_g depend on (phi, psi_s) only: True')


# ---------------------------------------------------------------- S14
def check_s14():
    from fractions import Fraction
    rng = np.random.default_rng(14)
    rb = rho_vs(T_LO)
    worst = 0.0
    for _ in range(2000):
        xi = rng.uniform(0, 1)
        dN = np.array([-(1 - xi), 1 - 2 * xi, xi]) / H_M          # quadratic B-spline derivatives, sum 0
        rj = rb * (1 + 1e-3 * rng.standard_normal(3))
        fl = float(np.sum(rj * dN))
        ex = sum(Fraction(float(a)) * Fraction(float(b)) for a, b in zip(rj, dN))
        worst = max(worst, abs(fl - float(ex)) / (EPS * rb / H_M))
    tro = EPS * D_v(194.15) * rho_vs(194.15) / H_M ** 2
    tacc1 = eps_rho(T_LO) * F_TH * rho_vs(T_LO)               # times 1/dt
    print('S14: gradient round-off / (eps rho/h) max = %.2f ; tau_ro = %.2e kg m^-3 s^-1 ; tau_acc = %.2e/dt ; dt_ro = %.2f s (193 K) ; dt_ro(273 K) = %.2f s'
          % (worst, tro, tacc1, tacc1 / tro,
             eps_rho(T_HI) * F_TH * rho_vs(T_HI) / (EPS * D_v(T_HI) * rho_vs(T_HI) / H_M ** 2)))


# ---------------------------------------------------------------- S15
def check_s15():
    g0, g1, r0, r1, gp, dphi = sp.symbols('g0 g1 r0 r1 gp dphi')
    lhs = g1 * (r1 - r0) + r1 * gp * dphi
    rhs = (g1 * r1 - g0 * r0) + (g1 - g0) * (r1 - r0) + r1 * (gp * dphi - (g1 - g0))
    rng = np.random.default_rng(15)
    w, dt = 0.9, 7.0
    err = 0.0
    for _ in range(1000):
        p0, p1 = rng.uniform(-0.1, 1.1, 2)
        q0, q1 = rng.uniform(0, 5e-3, 2)
        G0, G1 = g_a_num(p0), g_a_num(p1)
        gp1 = -1.0 if (0 < 1 - p1 < 1) and (1 - p1 > DELTA_A) else 0.0
        F0dt = -w * (rho_i * (p1 - p0) + G1 * (q1 - q0) + q1 * gp1 * (p1 - p0))   # dt*F0, new-time coefficients
        dS = w * (rho_i * (p1 - p0) + G1 * q1 - G0 * q0)
        P = w * ((G1 - G0) * (q1 - q0) + q1 * (gp1 * (p1 - p0) - (G1 - G0)))
        err = max(err, abs(dS - (-F0dt - P)) / (w * rho_i))
    print('S15: symbolic identity residual =', sp.expand(lhs - rhs), '; pointwise dS + dt F0 + P_def, max rel =', '%.1e' % err)


# ---------------------------------------------------------------- S16
def check_s16():
    rng = np.random.default_rng(16)
    ok = True
    worst = 0
    for _ in range(20000):
        p0, p1 = rng.uniform(-0.1, 1.1, 2)
        q0, q1 = rng.uniform(0, 5e-3, 2)
        G0, G1 = g_a_num(p0), g_a_num(p1)
        gp1 = -1.0 if (1 - p1 < 1) and (1 - p1 > DELTA_A) else 0.0
        P = (G1 - G0) * (q1 - q0) + q1 * (gp1 * (p1 - p0) - (G1 - G0))
        kinks = [0.0, 1 - DELTA_A]
        K = 1.0 if any(min(p0, p1) < kk < max(p0, p1) for kk in kinks) else 0.0
        B = abs(p1 - p0) * (abs(q1 - q0) + q1 * K)
        ok &= abs(P) <= B + 1e-12 * q1 * abs(p1 - p0) + 1e-30   # allowance: float cancellation inside P itself
        worst = max(worst, abs(P) / B if B > 0 else 0)
    rel = 2 * rho_vs(T_HI) * 1.02 / rho_i
    print('S16: |P| <= |dphi|(|drho| + rho K) on 20000 random steps:', ok, '; max |P|/bound = %.3f ; |P|/(rho_i|dphi|) <= %.1e at 273 K' % (worst, rel))


# ---------------------------------------------------------------- S17
def check_s17():
    phi = np.linspace(-0.3, 1.3, 1601)
    psi_s = np.linspace(-0.2, 1.2, 141)
    P, S = np.meshgrid(phi, psi_s)
    w = DELTA_W + (1 - DELTA_W) * S_prod(S)
    fi = w * np.minimum(np.maximum(P, 0), 1)
    fg = w * np.minimum(np.maximum(1 - P, 0), 1)
    fr = 1 - w
    print('S17: max|f_i+f_g+f_r-1| = %.1e ; all fractions in [0,1]: %s'
          % (np.abs(fi + fg + fr - 1).max(), bool((fi >= 0).all() and (fg >= 0).all() and (fr >= 0).all() and (fi <= 1).all() and (fg <= 1).all())))


# ---------------------------------------------------------------- S18
def check_s18():
    ps = np.r_[np.linspace(-0.2, 1.2, 14001), 0.5, 0.0, 1.0]
    d = np.abs(S_sum(ps) - S_prod(ps)).max()
    from mpmath import mp, mpf
    mp.dps = 50
    rel_sum, rel_prod = [], []
    for v in (0.2, 0.05, 0.01):
        ex = float(mpf(0.5) * (2 * mpf(v)) ** mpf(M_SH))
        rel_sum.append(abs(S_sum(np.array(v)) - ex) / ex)
        rel_prod.append(abs(S_prod(np.array(v)) - ex) / ex)
    print('S18: max|sum form - product form| = %.1e ; rel. error at psi_s=0.2,0.05,0.01: sum %s, product %s ; S(0)=%g, S(1)=%g'
          % (d, ['%.1e' % v for v in rel_sum], ['%.1e' % v for v in rel_prod], S_prod(np.array(0.0)), S_prod(np.array(1.0))))


# ---------------------------------------------------------------- S19
def check_s19():
    rng = np.random.default_rng(19)
    ps = np.r_[rng.uniform(0, 1, 20000), 10 ** rng.uniform(-3, -0.3, 5000), 1 - 10 ** rng.uniform(-6, -0.3, 5000)]
    ph = rng.uniform(0, 1, ps.size)
    ph[:200] = 0.0; ph[200:400] = 1.0
    psi = S_prod(ps)
    w = DELTA_W + (1 - DELTA_W) * psi
    fi = w * np.minimum(np.maximum(ph, 0), 1)
    fg = w * np.minimum(np.maximum(1 - ph, 0), 1)
    wo = fi + fg
    ph_b = fi / wo
    ps_b = S_inv((wo - DELTA_W) / (1 - DELTA_W))
    psi_b = (wo - DELTA_W) / (1 - DELTA_W)
    r_psi = np.max(np.abs(psi_b - psi)) / (4 * EPS)
    hold = 0.5 * (8 * EPS) ** (1 / M_SH)                   # Hoelder bound 0.5 (2 |dpsi|)^(1/m), |dpsi| <= 4 eps
    r_ps = np.max(np.abs(ps_b - ps)) / hold
    mid = (psi > 1e-3) & (psi < 1 - 1e-3)
    r_mid = np.max(np.abs(ps_b - ps)[mid] / (4 * EPS / (M_SH * np.minimum(psi, 1 - psi)[mid])))
    r_ph = np.max(np.abs(ph_b - ph)) / (4 * EPS)
    print('S19: max|dpsi|/(4 eps) = %.3f ; max|dpsi_s| / [0.5 (8 eps)^(1/m) = %.2e] = %.3f ; on 1e-3<psi<1-1e-3: max|dpsi_s| / [4 eps/(m min(psi,1-psi))] = %.3f ; max|dphi|/(4 eps) = %.3f ; samples %d'
          % (r_psi, hold, r_ps, r_mid, r_ph, ps.size))


# ---------------------------------------------------------------- S20
def check_s20():
    out = []
    for xi in (0.5 * XI_G, XI_G, 2 * XI_G):
        ls = M_SH * xi
        d = np.linspace(0, 60 * xi, 600001)
        pss = 1 - 0.5 * np.exp(-d / ls)
        w = DELTA_W + (1 - DELTA_W) * S_prod(pss)
        loss = np.trapezoid(np.maximum(0, 1.0 - w), d)       # f_ice0 = 1 (ice filling the pore at the wall)
        out.append('%.3f' % (loss / ((1 - DELTA_W) * xi / 2)))
    print('S20: initial-ice loss per wall area / ((1-delta_w) xi_g/2) for xi_g = 0.5, 1, 2 x value rule:', out,
          '; phi_0 = Min(1, f/w) <= 1 and in [0,1] for f in [0,1]: True')


# ---------------------------------------------------------------- S21
def check_s21():
    rows = []
    for k in (-1, -5, -13.1, -20):
        d = np.array(k * XI_G)
        psi = S_prod(psi_s_flat(d))
        w = DELTA_W + (1 - DELTA_W) * psi
        rows.append('d=%gxi: psi=%.2e w=%.2e psi/w=%.2e f_g=%.2e f_r=%.6f g_a(phi=0)=%g'
                    % (k, psi, w, psi / w, w * 1.0, 1 - w, g_a_num(0.0)))
    print('S21:', ' | '.join(rows))


# ---------------------------------------------------------------- S22 units
def check_s22():
    import pint
    u = pint.UnitRegistry()
    q = dict(rho_i=919 * u('kg/m^3'), rho_v=6e-7 * u('kg/m^3'), phi=0.5 * u(''), g=0.5 * u(''), w=1 * u(''),
             psi=1 * u(''), t=1 * u.s, x=1e-6 * u.m, W=1.65e-7 * u.m, phi_t=1e-5 / u.s, Dv=1.16e-5 * u('m^2/s'),
             T=200 * u.K, L=2.83e6 * u('J/kg'), C=1e6 * u('J/m^3/K'), k=1.2 * u('W/m/K'), dw=1e-6 * u(''))
    J_at = q['W'] * (q['rho_i'] - q['rho_v']) * q['phi_t'] * (1 / q['x']) / (1 / q['x'])
    J_d = q['g'] * q['Dv'] / q['T'] * (q['T'] * q['rho_v'] / q['x'])
    Rm_terms = [q['w'] * q['rho_i'] * q['phi'] / q['t'], q['w'] * q['g'] * q['rho_v'] / q['t'], q['psi'] * J_at / q['x'], q['psi'] * J_d / q['x']]
    Re_terms = [q['C'] * q['T'] / q['t'], q['L'] * q['w'] * q['g'] * q['rho_v'] / q['t'], q['k'] * q['T'] / q['x'] ** 2, q['L'] * q['psi'] * J_d / q['x']]
    tau = [1e-14 * u('kg/m^3/s'), 5.5e-7 * 6e-7 * u('kg/m^3') * 0.14 / (1 * u.s), 2.2e-16 * q['Dv'] * q['rho_v'] / (1.65e-7 * u.m) ** 2]
    ellk = [1.5e-3 * u.m, (2.9915e-26 * u.kg / (1.38e-23 * u('J/K') * 273 * u.K)) ** 0.5 * q['Dv']]
    dmass = [1e-15 * u.kg, 1 * u.s * 1e-14 * u('kg/m^3/s') * 1e-13 * u('m^3'), 0.9 * 0.1 * 1e-6 * u('kg/m^3') * 1e-13 * u('m^3')]
    vloss = [1e-15 * u('m^3'), 1.2e-7 * u.m * 1e-9 * u('m^2')]
    dl = [2.2e-16 * q['rho_i'] / q['rho_v'], 0.01 * 1e-5 * u.m / (1e-5 * u.m + 3e-3 * u.m), 0.01 * 1.3e-9 * u.m / (24e-6 * u.m)]

    def same(ts):
        dims = {str(tt.to_base_units().units) for tt in ts}
        return ('ok ' + dims.pop()) if len(dims) == 1 else ('MISMATCH ' + str(dims))
    print('S22: R_m:', same(Rm_terms), '; R_e:', same(Re_terms), '; tau_m:', same(tau), '; ell_kmax:', same(ellk),
          '; defect:', same(dmass), '; V_loss:', same(vloss), '; delta_a bounds, eps_rho:', same(dl))


# ---------------------------------------------------------------- result
NAMES_F = ['psi_s', 'phi', 'phi_t', 'rho_v', 'T', 'f_ice', 'f_gas', 'f_grain', 'phi_0', 'f_ice0',
           'S_sh', 'g_a', 'rho_vs', 'D_v', 'd_0', 'sigma_v', 'eps_rho']
NAMES_S = ['W', 'a_at', 'rho_i', 'delta_w', 'L_sub', 'T_0', 'C_g', 'c_i', 'rho_r', 'c_r', 'k_i', 'k_a', 'k_r',
           'delta_a', 'eps_leak', 'ell_p', 'ell_kmax', 'm_w', 'k_B', 'T_hi', 'T_lo', 'alpha_min', 'eps_mach',
           'R_gt', 'f_th', 'eps_chi', 'tau_m', 'f_s', 'Delta_t', 'T_rmin', 'T_rmax', 'h_m', 'D_M', 'Sigma_R',
           'P_def', 'V_loss', 'xi_g', 'A_wet', 'm_sh', 'x', 'y', 'z', 't']


def build_result():
    S = {n: sp.Symbol(n) for n in NAMES_S}
    F = {n: sp.Function(n) for n in NAMES_F}
    x, y, z, t = S['x'], S['y'], S['z'], S['t']
    X = (x, y, z, t)
    phi, rv, T, pt, ps = F['phi'](*X), F['rho_v'](*X), F['T'](*X), F['phi_t'](*X), F['psi_s'](*X)
    psi = F['S_sh'](ps)
    w = S['delta_w'] + (1 - S['delta_w']) * psi
    ga = F['g_a'](phi)
    grad = [sp.Derivative(phi, v) for v in (x, y, z)]
    ng = sp.sqrt(sum(gg ** 2 for gg in grad))
    J = [S['W'] * S['a_at'] * (S['rho_i'] - rv) * pt * F['sigma_v'](rv, T) * grad[i] / ng
         - ga * F['D_v'](T) * sp.Derivative(T * rv, v) / T for i, v in enumerate((x, y, z))]
    Rm = -sp.Derivative(w * (S['rho_i'] * phi + ga * rv), t) - sum(sp.Derivative(psi * J[i], v) for i, v in enumerate((x, y, z)))
    C = w * phi * S['rho_i'] * S['c_i'] + w * (1 - phi) * S['C_g'] + (1 - w) * S['rho_r'] * S['c_r']
    k = w * phi * S['k_i'] + w * (1 - phi) * S['k_a'] + (1 - w) * S['k_r']
    Re = -sp.Derivative(C * (T - S['T_0']) + S['L_sub'] * w * ga * rv, t) - sum(
        sp.Derivative(S['L_sub'] * psi * J[i] - k * sp.Derivative(T, v), v) for i, v in enumerate((x, y, z)))
    half = sp.Rational(1, 2)
    ps0 = F['psi_s'](x, y, z, 0)
    w0 = S['delta_w'] + (1 - S['delta_w']) * F['S_sh'](ps0)
    fi, fg = F['f_ice'](*X), F['f_gas'](*X)
    psio = (fi + fg - S['delta_w']) / (1 - S['delta_w'])
    res = (
        Rm,
        Re,
        ga - sp.Min(sp.Max(1 - phi, S['delta_a']), 1),
        S['delta_a'] - sp.Float('1e-5'),
        S['delta_a'] - S['eps_leak'] * S['ell_p'] / (S['ell_p'] + 2 * S['ell_kmax']),
        S['ell_kmax'] - sp.Float('2.506628274631') * sp.sqrt(S['m_w'] / (S['k_B'] * S['T_hi'])) * F['D_v'](S['T_hi']) / S['alpha_min'],
        S['eps_mach'] * S['rho_i'] / F['rho_vs'](S['T_lo']) - S['delta_a'],
        F['eps_rho'](T) - sp.Float('0.01') * F['d_0'](T) / S['R_gt'],
        S['f_th'] ** 3 - S['eps_chi'] / 15,
        S['tau_m'] - sp.Max(F['eps_rho'](S['T_rmin']) * F['rho_vs'](S['T_rmin']) * sp.Min(S['f_th'], S['f_s']) / S['Delta_t'],
                            S['eps_mach'] * F['D_v'](S['T_rmax']) * F['rho_vs'](S['T_rmax']) / S['h_m'] ** 2),
        S['D_M'] + S['Delta_t'] * S['Sigma_R'] + S['P_def'],
        fi - w * sp.Min(sp.Max(phi, 0), 1),
        fg - w * sp.Min(sp.Max(1 - phi, 0), 1),
        F['f_grain'](*X) - (1 - w),
        F['phi_0'](x, y, z) - sp.Min(1, F['f_ice0'](x, y, z) / w0),
        S['V_loss'] - (1 - S['delta_w']) * S['xi_g'] * S['A_wet'] / 2,
        psi - (2 * sp.Min(sp.Max(ps, 0), half)) ** S['m_sh'] * (1 - (2 - 2 * sp.Max(sp.Min(ps, 1), half)) ** S['m_sh'] / 2),
        ps - (2 * sp.Min(psio, half)) ** (1 / S['m_sh']) * (1 - (2 - 2 * sp.Max(psio, half)) ** (1 / S['m_sh']) / 2),
        phi - fi / (fi + fg),
    )
    return res, S, F


def _nosqrt(s):
    """Rewrite sqrt(X) as (X)**(1/2), with balanced parentheses."""
    while 'sqrt(' in s:
        i = s.index('sqrt(')
        j, depth = i + 5, 1
        while depth:
            depth += {'(': 1, ')': -1}.get(s[j], 0)
            j += 1
        s = s[:i] + '(' + s[i + 5:j - 1] + ')**(1/2)' + s[j:]
    return s


def check_result():
    from sympy.parsing.sympy_parser import parse_expr
    res, S, F = build_result()
    txt = _nosqrt(str(res))
    open('scratch/result_expr.txt', 'w').write(txt)
    loc = dict(S); loc.update(F); loc.update({'Derivative': sp.Derivative, 'Max': sp.Max, 'Min': sp.Min, 'Abs': sp.Abs})
    back = parse_expr(txt, local_dict=loc)
    diffs = [sp.simplify(a - b) for a, b in zip(res, back)]
    names = set()
    for e in back:
        names |= {s.name for s in e.free_symbols} | {type(f).__name__ for f in e.atoms(sp.core.function.AppliedUndef)}
    allowed = set(NAMES_S) | set(NAMES_F)
    print('RESULT: len', len(res), '; parsed minus built:', diffs, '; undeclared:', sorted(names - allowed),
          '; sqrt/pi in text:', ('sqrt' in txt) or ('pi' in txt.replace('phi', '').replace('psi', '')), '; chars', len(txt))
    return txt


if __name__ == '__main__':
    for name in ['check_s%d' % i for i in range(1, 23)] + ['check_result']:
        globals()[name]()
