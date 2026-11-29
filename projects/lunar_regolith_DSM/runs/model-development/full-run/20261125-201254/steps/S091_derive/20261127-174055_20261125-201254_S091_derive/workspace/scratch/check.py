"""Checks for S091: time derivatives of the storage arguments (A) and closures (B)."""
import json
import sympy as sp
import mpmath as mp

mp.mp.dps = 30
x, y, z, t = sp.symbols('x y z t', real=True)
X = (x, y, z, t)
phi = sp.Function('phi')(*X)
rho_v = sp.Function('rho_v')(*X)
T = sp.Function('T')(*X)
psi_s = sp.Function('psi_s')(*X)
rho_i, c_i, C_g, c_r, rho_r, L_sub, T_0 = sp.symbols('rho_i c_i C_g c_r rho_r L_sub T_0', positive=True)
delta_w, delta_a, m_sh = sp.symbols('delta_w delta_a m_sh', positive=True)

P = json.load(open('inputs/parameters.json'))
k_i = P['ice']['k_i']['value']; k_a = P['pore_gas_air']['k_a']['value']; k_r = P['regolith']['k_r']['value']


def S_branch_lo(u):  # psi_s in (0, 1/2)
    return sp.Rational(1, 2) * (2 * u) ** m_sh


def S_branch_hi(u):  # psi_s in (1/2, 1)
    return 1 - sp.Rational(1, 2) * (2 - 2 * u) ** m_sh


def dS_formula(c, d):
    return m_sh * ((2 * c) ** (m_sh - 1) + (2 - 2 * d) ** (m_sh - 1) - 1)


def check_s1():
    """w_dt by the chain rule, branch by branch."""
    u = sp.Symbol('u')
    r_lo = sp.simplify(sp.diff(S_branch_lo(u), u) - dS_formula(u, sp.Rational(1, 2)))
    r_hi = sp.simplify(sp.diff(S_branch_hi(u), u) - dS_formula(sp.Rational(1, 2), u))
    # outside [0,1]: S constant, dS formula 0 (m>1)
    r_out_lo = dS_formula(0, sp.Rational(1, 2)).subs(m_sh, 4.0825)
    r_out_hi = dS_formula(sp.Rational(1, 2), 1).subs(m_sh, 4.0825)
    # chain rule on a sample psi_s(t) in each branch
    w_lo = delta_w + (1 - delta_w) * S_branch_lo(psi_s)
    res = sp.diff(w_lo, t) - (1 - delta_w) * dS_formula(psi_s, sp.Rational(1, 2)) * sp.diff(psi_s, t)
    ps = sp.Symbol('ps', positive=True)
    res = sp.simplify(sp.powsimp(sp.expand_power_base(res.subs(sp.diff(psi_s, t), 1).subs(psi_s, ps), force=True), force=True))
    print('S1: branch residuals', r_lo, r_hi, '; dS outside [0,1]:', r_out_lo, r_out_hi,
          '; d_t w - (1-delta_w) dS d_t psi_s (lower branch) =', res)


def a_g_inactive(ph):
    return delta_a + (1 - delta_a) * (1 - ph)


def H_formula(p):
    return (p / abs(p) + (1 - p) / abs(1 - p)) / 2


def check_s2():
    """a_g clamp inactive on [0,1]; H_g formula; chain rule of a_g."""
    clamp = lambda p: min(max(1 - p, 0.0), 1.0)
    pts = [-0.3, -1e-9, 1e-9, 0.25, 0.5, 0.9, 1 - 1e-9, 1 + 1e-9, 1.4]
    hs = [H_formula(p) for p in pts]
    # numeric derivative of the clamp
    eps = 1e-7
    fd = [-(clamp(p + eps) - clamp(p - eps)) / (2 * eps) for p in [-0.3, 0.25, 0.5, 0.9, 1.4]]
    inactive = all(abs(clamp(p) - (1 - p)) < 1e-15 for p in [0, 0.1, 0.5, 0.99, 1.0])
    print('S2: clamp == 1-phi on [0,1]:', inactive, '; H_g at', pts, '=', hs,
          '; FD d clamp/d(-phi) at -0.3,0.25,0.5,0.9,1.4:', [round(v, 6) for v in fd])


def storage_exprs():
    S = sp.Function('S_sh')(*X)  # generic sharpened indicator of psi_s
    w = delta_w + (1 - delta_w) * S
    a_g = a_g_inactive(phi)
    m_t = w * (rho_i * phi + a_g * rho_v)
    C_v = c_i * rho_i * w * phi + C_g * w * (1 - phi) + c_r * rho_r * (1 - w)
    C_t = C_v * (T - T_0)
    e_t = C_t + L_sub * w * a_g * rho_v
    return S, w, a_g, m_t, C_v, C_t, e_t


def chain_forms(S, w, H=1):
    w_dt = (1 - delta_w) * sp.diff(S, t)
    a_g = a_g_inactive(phi)
    ag_dt = -(1 - delta_a) * H * sp.diff(phi, t)
    dm = w_dt * (rho_i * phi + a_g * rho_v) + w * (rho_i * sp.diff(phi, t) + ag_dt * rho_v + a_g * sp.diff(rho_v, t))
    dC = (c_i * rho_i * w * phi + C_g * w * (1 - phi) + c_r * rho_r * (1 - w)) * sp.diff(T, t) + (T - T_0) * (
        w * (c_i * rho_i - C_g) * sp.diff(phi, t) + (c_i * rho_i * phi + C_g * (1 - phi) - c_r * rho_r) * w_dt)
    de = dC + L_sub * (w_dt * a_g * rho_v + w * ag_dt * rho_v + w * a_g * sp.diff(rho_v, t))
    return w_dt, dm, dC, de


def check_s3():
    S, w, a_g, m_t, C_v, C_t, e_t = storage_exprs()
    w_dt, dm, dC, de = chain_forms(S, w)
    print('S3: d_t m_t - dm_dt =', sp.simplify(sp.diff(m_t, t) - dm))


def check_s4():
    S, w, a_g, m_t, C_v, C_t, e_t = storage_exprs()
    w_dt, dm, dC, de = chain_forms(S, w)
    print('S4: d_t C_t - dC_dt =', sp.simplify(sp.diff(C_t, t) - dC))


def check_s5():
    S, w, a_g, m_t, C_v, C_t, e_t = storage_exprs()
    w_dt, dm, dC, de = chain_forms(S, w)
    print('S5: d_t e_t - de_dt =', sp.simplify(sp.diff(e_t, t) - de))


def check_s6():
    """de_dt - L dm_dt = dC_dt - L rho_i d_t(w phi); clamped case; defect-free a.e."""
    S, w, a_g, m_t, C_v, C_t, e_t = storage_exprs()
    Hs = sp.Symbol('H_g')
    w_dt, dm, dC, de = chain_forms(S, w, Hs)  # identity holds for any value of H_g
    r = sp.simplify(de - L_sub * dm - (dC - L_sub * rho_i * (w_dt * phi + w * sp.diff(phi, t))))
    # clamped branch (phi > 1): a_g = delta_a, H = 0
    mt_c = w * (rho_i * phi + delta_a * rho_v)
    dm_c = w_dt * (rho_i * phi + delta_a * rho_v) + w * (rho_i * sp.diff(phi, t) + delta_a * sp.diff(rho_v, t))
    rc = sp.simplify(sp.diff(mt_c, t) - dm_c)
    # 1D periodic numeric: d/dt int m_t = - int d_x F = 0
    import numpy as np
    n = 400; xs = np.linspace(0, 1, n, endpoint=False); dx = 1.0 / n
    F = np.sin(2 * np.pi * xs) + 0.3 * np.cos(6 * np.pi * xs)
    divF = (np.roll(F, -1) - np.roll(F, 1)) / (2 * dx)
    print('S6: (de_dt - L dm_dt) - (dC_dt - L rho_i d_t(w phi)) =', r, '; clamped branch residual =', rc,
          '; periodic sum div F dx =', float(np.sum(divF) * dx))


def check_s7():
    """Units of every term with pint."""
    import pint
    ureg = pint.UnitRegistry()
    q = ureg.Quantity
    v = dict(rho_i=q(919, 'kg/m^3'), rho_v=q(1e-4, 'kg/m^3'), phi=q(0.5, ''), w=q(1, ''), a_g=q(0.5, ''),
             phi_t=q(1e-3, '1/s'), rhov_t=q(1e-8, 'kg/m^3/s'), T_t=q(1e-3, 'K/s'), w_dt=q(0, '1/s'),
             C_v=q(1e6, 'J/m^3/K'), T=q(200, 'K'), T_0=q(200, 'K'), c_i=q(1960, 'J/kg/K'), C_g=q(1900, 'J/m^3/K'),
             c_r=q(840, 'J/kg/K'), rho_r=q(2900, 'kg/m^3'), L=q(2.83e6, 'J/kg'))
    dm_terms = [v['w_dt'] * v['rho_i'] * v['phi'], v['w'] * v['rho_i'] * v['phi_t'], v['w'] * v['phi_t'] * v['rho_v'],
                v['w'] * v['a_g'] * v['rhov_t']]
    dC_terms = [v['C_v'] * v['T_t'], (v['T'] - v['T_0'] + q(1, 'K')) * v['w'] * v['c_i'] * v['rho_i'] * v['phi_t'],
                q(1, 'K') * v['C_g'] * v['w_dt'], q(1, 'K') * v['c_r'] * v['rho_r'] * v['w_dt']]
    de_terms = dC_terms + [v['L'] * t_ for t_ in dm_terms[1:]]
    u = lambda L_: sorted(set(str(t_.to_base_units().units) for t_ in L_))
    p = q(101325, 'Pa'); M = q(0.0289644, 'kg/mol'); ca = q(1044, 'J/kg/K'); kB = q(1.380649e-23, 'J/K')
    NA = q(6.02214076e23, '1/mol'); T0 = q(200, 'K')
    Cg = (p * M * ca / (kB * NA * T0)).to('J/m^3/K')
    print('S7: dm_dt terms:', u(dm_terms), '; dC_dt terms:', u(dC_terms), '; de_dt terms:', u(de_terms),
          '; w_dt:', u([v['w_dt']]), '; C_g:', Cg.units, '; kappa_gmax:', (1 / q(2.5e-6, 'm')).units)


def check_s8():
    """kappa_gmax and C_g values."""
    p = P['conditions']['pressure']['value']; M = P['pore_gas_air']['M_a']['value']
    ca = P['pore_gas_air']['c_a']['value']; kB = P['constants']['k_B']['value']; NA = P['constants']['N_A']['value']
    out = []
    for T0 in (193.15, 200.0, 233.15, 273.15):
        rho = p * M / (kB * NA * T0)
        out.append('T_0=%.2f: rho_a=%.4f kg/m3, C_g=%.1f' % (T0, rho, rho * ca))
    dCg = 1.0 / 193.15
    print('S8: kappa_gmax = 1/2.5um =', 1 / 2.5e-6, 'm^-1 ;', ' ; '.join(out), '; rel. change of C_g per 1 K at 193 K:', round(dCg, 5))


def check_s9():
    """G_g: closed form vs quadrature of the S042 definition."""
    s = sp.Rational(k_i).limit_denominator(10**6) / sp.Rational(k_a).limit_denominator(10**6)
    p = sp.Symbol('p', positive=True)
    sk = sp.Symbol('s_k', positive=True)
    wgt = 30 * p**2 * (1 - p)**2
    # int_0^1 p^n ln p dp = -1/(n+1)^2
    poly = sp.Poly(sp.expand(wgt), p)
    Ilog = sum(cf * sp.Rational(-1, (mon[0] + 1)**2) for mon, cf in zip(poly.monoms(), poly.coeffs()))
    # integration by parts with g(p) = 10p^3 - 15p^4 + 6p^5 (g' = wgt, g(0)=0, g(1)=1)
    g = 10 * p**3 - 15 * p**4 + 6 * p**5
    assert sp.expand(sp.diff(g, p) - wgt) == 0
    aa = sp.Symbol('a', positive=True)
    qq, rr = sp.div(sp.Poly(g * aa, p), sp.Poly(1 + aa * p, p))  # g a = q (1 + a p) + r
    Qp = qq.as_expr(); r0 = rr.as_expr()
    Qint = sp.integrate(Qp, p)
    Ik_a = sp.log(1 + aa) - (Qint.subs(p, 1) - Qint.subs(p, 0)) - r0 * sp.log(1 + aa) / aa
    Ik_s = sp.expand(Ik_a.subs(aa, sk - 1))
    A = sp.factor(sp.together(Ik_s.coeff(sp.log(sk))))
    B = sp.factor(sp.together(sp.expand(Ik_s - Ik_s.coeff(sp.log(sk)) * sp.log(sk))))
    Ik = A * sp.log(sk) + B
    print('S9b: I_k(s) = A ln s + B with A =', A, '; B =', B)
    # spot check of the parts step numerically
    Ik_num = mp.quad(lambda q: 30 * q**2 * (1 - q)**2 * mp.log(1 + (mp.mpf(k_i) / k_a - 1) * q), [0, 1])
    print('S9a: I_k closed at s =', sp.N(Ik.subs(sk, s), 15), ' quad =', mp.nstr(Ik_num, 15))
    Gg_closed = (-Ilog + Ik) / sp.sqrt(2)
    Gg_val = sp.N(Gg_closed.subs(sk, s), 15)
    # direct quadrature of the S042 definition: int g'(phi0) tau_g dp - g_g
    sv = mp.mpf(k_i) / mp.mpf(k_a)
    kap = lambda q: 1 + (sv - 1) * q
    tau_g = lambda q: -mp.log((sv + 1) * q / kap(q)) / mp.sqrt(2)
    tau_i = lambda q: -mp.log(kap(q) / ((1 - q) * (sv + 1))) / mp.sqrt(2)
    g_g = -mp.log(sv + 1) / mp.sqrt(2); g_i = mp.log(sv + 1) / mp.sqrt(2)
    Gg_q = mp.quad(lambda q: 30 * q**2 * (1 - q)**2 * tau_g(q), [0, 0.5, 1]) - g_g
    Gi_q = mp.quad(lambda q: 30 * q**2 * (1 - q)**2 * tau_i(q), [0, 0.5, 1]) - g_i
    # check that tau_g is the integral of the inner flux shape: d tau_g/dp = -1/(sqrt2 p kappa)
    dtg = sp.simplify(sp.diff(-sp.log((sk + 1) * p / (1 + (sk - 1) * p)) / sp.sqrt(2), p) + 1 / (sp.sqrt(2) * p * (1 + (sk - 1) * p)))
    Gg_compact = (sk**3 * (sk**2 - 5 * sk + 10) * sp.log(sk) / (sk - 1)**5 + 3 * sk * (sk**2 - 6 * sk + 1) / (2 * (sk - 1)**4)) / sp.sqrt(2)
    print('S9c: G_g compact - (47/60 + I_k)/sqrt2 =', sp.simplify(Gg_compact - Gg_closed), '; limit s->1:', sp.limit(Gg_compact, sk, 1),
          '; compact value', sp.N(Gg_compact.subs(sk, s), 15))
    print('S9: int 30p^2(1-p)^2 ln p =', Ilog, '; I_k(s) =', Ik, '; G_g closed =', Gg_val,
          '; G_g quad =', mp.nstr(Gg_q, 15), '; G_i quad =', mp.nstr(Gi_q, 15),
          '; |closed - quad| =', mp.nstr(abs(mp.mpf(str(Gg_val)) - Gg_q), 3), '; dtau_g/dp residual =', dtg,
          '; S042 value 3.361208, diff =', mp.nstr(Gg_q - mp.mpf('3.361208'), 3))
    return Ik


def check_s10():
    """m_ra: closed form vs quadrature of the S043 definition on the flat-wall profile."""
    ka, kr = mp.mpf(k_a), mp.mpf(k_r)
    psi = lambda yy: mp.e**yy / 2 if yy < 0 else 1 - mp.e**(-yy) / 2
    k = lambda yy: ka * psi(yy) + kr * (1 - psi(yy))
    M = mp.quad(lambda yy: 1 / k(yy) - 1 / kr, [-mp.inf, 0]) + mp.quad(lambda yy: 1 / k(yy) - 1 / ka, [0, mp.inf])
    mra_q = -ka * M
    mra_c = mp.log((kr + ka) / (2 * ka)) - ka / kr * mp.log(2 * kr / (kr + ka))
    # symbolic antiderivative check on each side
    u, K_a, K_r = sp.symbols('u K_a K_r', positive=True)
    Dl = K_r - K_a
    side_g = sp.simplify(sp.integrate((1 / (K_r - Dl * u) - 1 / K_r) / u, (u, 0, sp.Rational(1, 2))) - sp.log(2 * K_r / (K_r + K_a)) / K_r)
    side_p = sp.simplify(sp.integrate((1 / (K_a + Dl * u) - 1 / K_a) / u, (u, 0, sp.Rational(1, 2))) + sp.log((K_r + K_a) / (2 * K_a)) / K_a)
    # the same with w = delta_w + (1-delta_w) psi (current model), delta_w = 1e-6
    dw = mp.mpf('1e-6')
    kw = lambda yy: ka * (dw + (1 - dw) * psi(yy)) + kr * (1 - dw) * (1 - psi(yy))
    krw = ka * dw + kr * (1 - dw)
    # finite lower limit: the integrand is O(e^y) and the infinite map amplifies the round-off of kw - krw
    Mw = mp.quad(lambda yy: 1 / kw(yy) - 1 / krw, [-90, -20, -5, 0]) + mp.quad(lambda yy: 1 / kw(yy) - 1 / ka, [0, 5, 20, mp.inf])
    print('S10: m_ra quad =', mp.nstr(mra_q, 12), '; closed =', mp.nstr(mra_c, 12), '; diff =', mp.nstr(mra_q - mra_c, 3),
          '; antiderivative residuals', side_g, side_p, '; S043 3.7532 diff =', mp.nstr(mra_c - mp.mpf('3.7532'), 3),
          '; with delta_w weight (grain-side reference k_r): ', mp.nstr(-ka * Mw, 10))


def B_m(m):
    return mp.sqrt(mp.pi) * mp.gamma(m / 2) / mp.gamma((m + 1) / 2)


def bisect(f, lo, hi, n=200):
    flo = f(lo)
    for _ in range(n):
        mid = (lo + hi) / 2
        fm = f(mid)
        if (fm > 0) == (flo > 0):
            lo, flo = mid, fm
        else:
            hi = mid
    return (lo + hi) / 2


def x_leak(m, eps=mp.mpf('0.01')):
    f = lambda xx: (xx / m) * 2**(m - 1) * mp.e**(-xx / 2) / B_m(m) - eps
    return bisect(f, mp.mpf(2), mp.mpf(400))


def b_th(ell, dg):
    f = lambda b: b / 2 - ell * mp.acosh(mp.e**(b / (2 * ell)) / 2) - dg
    return bisect(f, 2 * ell * mp.log(2) * (1 + mp.mpf('1e-12')), 60 * ell)


def check_s11():
    """S048/S049 coefficients and lengths recomputed at h = 0.15 um."""
    h = mp.mpf('0.15e-6'); xi = h; dg = h / 2; kg = 1 / mp.mpf('2.5e-6')
    ell_s = mp.sqrt(2 * dg / kg); m = ell_s / xi
    xl = x_leak(m)
    bmin = mp.mpf('5e-6')
    # leak bound on ell_s: x_leak(m) xi = b_min
    m_up = bisect(lambda mm: x_leak(mm) * xi - bmin, mp.mpf(2), mp.mpf(40), 80)
    # thin-feature bound on ell_s: b_th(ell) = b_min
    ell_thin_up = bisect(lambda ll: b_th(ll, dg) - bmin, mp.mpf('0.3e-6'), mp.mpf('3e-6'), 80)
    # B_m check: integral of sech^m
    Bq = mp.quad(lambda u: mp.sech(u)**m, [-mp.inf, mp.inf])
    # leak law check by direct slab integral at b = x_leak xi
    b = xl * xi
    Sslab = lambda yy: 2**(m - 1) * mp.e**(-b / (2 * xi)) * mp.cosh(yy / ell_s)**m
    G = b / mp.quad(lambda yy: 1 / Sslab(yy), [-b / 2, 0, b / 2])
    # coefficients
    F_hat = mp.log(2) / mp.sqrt(2)
    C_Y = mp.mpf('0.02') / (mp.mpf('16.74') / mp.mpf('69.8')) * mp.mpf('7.013')
    # kernel second moment with the S041 profile, small-a limit of the S048 S7 excess length
    Phi_p2 = lambda e: (mp.sech(e / mp.sqrt(2))**2 / (2 * mp.sqrt(2)))**2
    I0 = mp.quad(Phi_p2, [-mp.inf, mp.inf]); mu2 = mp.quad(lambda e: e**2 * Phi_p2(e), [-mp.inf, mp.inf]) / I0
    lnpsi_int = mp.quad(lambda yy: 1 / (2 * mp.e**yy - 1), [0, mp.inf])
    c_small = mu2 * lnpsi_int / 2
    print('S11: ell_s = %s um, m = %s ; B_m = %s (quad %s) ; x_leak(m) = %s ; x_leak xi_g = %s um ; b_min/x_leak = %s um ; '
          'slab leak at b = x_leak xi_g: %s ; ell_s leak bound: m <= %s, ell_s <= %s um ; b_th(ell_s, delta_g) = %s um ; '
          'ell_s thin bound = %s um ; F_hat = ln2/sqrt2 = %s ; C_Y = %s ; w_psi = 2 ln(100/3) = %s ; kernel mu2 = %s ((pi^2-6)/6 = %s), int psi (ln psi)\'\' = -%s (ln2), '
          'small-a coefficient mu2 ln2/2 = %s vs S048 0.2235172 ; ln2 (pi^2-6)/12 = %s ; B_m at m_up = %s'
          % tuple(mp.nstr(v_, 8) for v_ in [ell_s * 1e6, m, B_m(m), Bq, xl, xl * xi * 1e6, bmin / xl * 1e6, G, m_up, m_up * xi * 1e6,
                                             b_th(ell_s, dg) * 1e6, ell_thin_up * 1e6, F_hat, C_Y, 2 * mp.log(mp.mpf(100) / 3), mu2, (mp.pi**2 - 6) / 6,
                                             lnpsi_int, c_small, mp.log(2) * (mp.pi**2 - 6) / 12, B_m(m_up)]))


def check_result():
    """Parse result_expr, check declared names and length; numeric spot values."""
    import re
    src = open('scratch/result_expr.txt').read().strip()
    decl = json.load(open('scratch/symbols.json'))
    allowed = set(['x', 'y', 'z', 't', 'Derivative', 'exp', 'log', 'sqrt', 'tanh', 'sin', 'cos', 'Max', 'Min', 'Abs', 'pi']) | set(decl)
    names = set(re.findall(r'[A-Za-z_][A-Za-z_0-9]*', src))
    undeclared = sorted(names - allowed)
    ns = {n: sp.Function(n) for n in decl if n not in ('x', 'y', 'z', 't')}
    fn_names = set(re.findall(r'([A-Za-z_][A-Za-z_0-9]*)\(', src))
    loc = {}
    for n in names:
        if n in ('Derivative', 'exp', 'log', 'sqrt', 'tanh', 'sin', 'cos', 'Max', 'Min', 'Abs', 'pi'):
            continue
        loc[n] = sp.Function(n) if n in fn_names else sp.Symbol(n)
    loc.update(dict(x=x, y=y, z=z, t=t))
    expr = sp.sympify(src, locals=loc)
    reserved = [n for n in names if n in ('E', 'e', 'I', 'S', 'N', 'O', 'Q', 'beta', 'gamma', 'lambda')]
    print('RESULT: entries', len(expr), '; chars', len(src), '(< 6000:', len(src) < 6000, ') ; undeclared', undeclared, '; reserved', reserved)
    # (A) parsed entries against direct differentiation (inactive clamp, generic w(t))
    Wf = sp.Function('Wg')(*X)
    ph, rv, TT = loc['phi'](*X), loc['rho_v'](*X), loc['T'](*X)
    ag = loc['delta_a'] + (1 - loc['delta_a']) * (1 - ph)
    Cv = loc['c_i'] * loc['rho_i'] * Wf * ph + loc['C_g'] * Wf * (1 - ph) + loc['c_r'] * loc['rho_r'] * (1 - Wf)
    sub = {loc['w_wt'](*X): Wf, loc['w_dt'](*X): sp.diff(Wf, t), loc['a_g'](*X): ag, loc['H_g'](*X): 1, loc['C_v'](*X): Cv}
    mt = Wf * (loc['rho_i'] * ph + ag * rv)
    Ct = Cv * (TT - loc['T_0'])
    et = Ct + loc['L_sub'] * Wf * ag * rv
    dm = sp.solve(expr[3], loc['dm_dt'](*X))[0].subs(sub)
    dC = sp.solve(expr[4], loc['dC_dt'](*X))[0].subs(sub)
    de = sp.solve(expr[5], loc['de_dt'](*X))[0].subs(loc['dC_dt'](*X), dC).subs(sub)
    print('RESULT(A): parsed dm_dt - d_t m_t =', sp.simplify(dm - sp.diff(mt, t)), '; dC_dt - d_t C_t =', sp.simplify(dC - sp.diff(Ct, t)),
          '; de_dt - d_t e_t =', sp.simplify(de - sp.diff(et, t)))
    # (B) numeric values of the closure entries
    h = 0.15e-6; kg = 4e5
    vals = dict(R_gmin=2.5e-6, kappa_gmax=kg, p_a=101325.0, M_a=0.0289644, c_a=1044.0, k_B=1.380649e-23, N_A=6.02214076e23,
                T_0=200.0, k_i=k_i, k_a=k_a, k_r=k_r, s_k=k_i / k_a, G_g=3.36120802, m_ra=3.75318304, F_hat=0.49012907,
                c_ex=0.22351712, w_psi=7.0131158, dcos_Y=0.02, r_Y=16.74 / 69.8, C_Y=0.5848452, B_m=1.3181756,
                xi_g=h, delta_g=h / 2, ell_s=(2 * (h / 2) / kg) ** 0.5, x_leak=15.613996, eps_leak=0.01, b_lk=2.3420995e-6,
                b_th=1.3980091e-6, b_min=5e-6, ell_st=1.5978356e-6, B_ml=0.6222207, m_l=16.721279, ell_sl=2.5081919e-6)
    vals['m_sh'] = vals['ell_s'] / vals['xi_g']
    vals['C_g'] = vals['p_a'] * vals['M_a'] * vals['c_a'] / (vals['k_B'] * vals['N_A'] * vals['T_0'])
    s_ = {loc[k_]: v_ for k_, v_ in vals.items() if k_ in loc}
    outB = []
    for i in range(7, len(expr)):
        val = float(expr[i].subs(s_))
        outB.append('%d:%.2e' % (i + 1, val))
    print('RESULT(B) values (entries 8-%d; last three are <= 0 bounds):' % len(expr), ' '.join(outB))
    return expr, loc


if __name__ == '__main__':
    import sys
    for f in [check_s1, check_s2, check_s3, check_s4, check_s5, check_s6, check_s7, check_s8, check_s9, check_s10, check_s11]:
        f()
    import os
    if os.path.exists('scratch/result_expr.txt'):
        check_result()
