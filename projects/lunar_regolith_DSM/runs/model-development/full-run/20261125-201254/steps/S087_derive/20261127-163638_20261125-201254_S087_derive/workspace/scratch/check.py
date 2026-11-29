import json
import numpy as np
import sympy as sp
from scipy.integrate import quad, solve_ivp, trapezoid
from scipy.optimize import brentq
from scipy.special import gamma as Gam

P = json.load(open('inputs/parameters.json'))
g = lambda grp, k: P[grp][k]['value']
rho_i = g('ice', 'rho_i'); k_i = g('ice', 'k_i')
k_a = g('pore_gas_air', 'k_a')
gam = g('water_vapor_and_phase_change', 'gamma_iv'); m_w = g('water_vapor_and_phase_change', 'm_w')
kB = g('constants', 'k_B')
kp = [g('user_selected_laws', 'k_p%d' % i) for i in range(6)]
D0 = g('user_selected_laws', 'D_wa0'); Tw0 = g('user_selected_laws', 'T_wa0'); nw = g('user_selected_laws', 'n_wa')
T_lo, T_hi = 193.15, 273.15
eps_mach = np.finfo(float).eps


def Pvs(T):
    return np.exp(kp[0] / T + kp[1] + kp[2] * T + kp[3] * T**2 + kp[4] * T**3 + kp[5] * np.log(T))


def rvs(T):
    return m_w * Pvs(T) / (kB * T)


def Dv(T):
    return D0 * (T / Tw0) ** nw


def d0(T):
    return gam * m_w / (rho_i * kB * T)


def ellk(T, a):
    return np.sqrt(2 * np.pi * m_w / (kB * T)) / a * Dv(T)


s2 = np.sqrt(2.0)
phi0 = lambda e: 0.5 * (1 - np.tanh(e / s2))
dphi0 = lambda e: -1 / (2 * s2) / np.cosh(e / s2) ** 2
gp = lambda p: 30 * p**2 * (1 - p)**2
fp = lambda p: 2 * p * (1 - p) * (1 - 2 * p)

# mesh and lengths of this step
L_x, L_y, N_u, N_f = 90e-6, 48e-6, 800000, 4
n_x, n_y = 600, 320
h = L_x / n_x
W = h
xi = h
kap = 1 / 2.5e-6
dg = h / 2
ell_s = np.sqrt(2 * dg / kap)
m = ell_s / xi
eps_q, eps_c, eps_th, eps_chi, eps_leak, eps_kg, s_cap = 0.05, 0.1, np.deg2rad(2), 0.04, 0.01, 0.05, 0.5
m_ra, J_k, G_g, C_Y = 3.7532, 3.352, 3.3612, 0.5848
ell_T, ell_c, b_min, R_min_test, chi_c = 25e-6, 7e-6, 5e-6, 2.5e-6, 2e5
delta_a, delta_w, eps_v, n_rho, R_ref = 1e-5, 1e-6, 1e-3, 100.0, L_y / 2
ell_p = 10e-6


def B_m(mm):
    return np.sqrt(np.pi) * Gam(mm / 2) / Gam((mm + 1) / 2)


def x_leak(mm, eps=eps_leak):
    f = lambda x: (x / mm) * 2 ** (mm - 1) * np.exp(-x / 2) / B_m(mm) - eps
    return brentq(f, 2.0, 600)  # the leak law peaks at x = 2; the root is on the decreasing side


def b_th(ls, d):
    f = lambda b: b / 2 - ls * np.arccosh(np.exp(b / (2 * ls)) / 2) - d
    return brentq(f, 2 * ls * np.log(2) * 1.0000001, 100 * ls)


def check_ak():
    F = quad(lambda e: 1 - phi0(e), -60, 0)[0]
    Gf = lambda e: quad(lambda x: 1 - phi0(x), 0, e)[0]
    K = quad(lambda e: gp(phi0(e)) * dphi0(e) * Gf(e), -30, 30, limit=400)[0]
    print('AK: F_hat = %.7f (ln2/sqrt2 = %.7f) ; K_hat = %.7f ; a_k = F - K = %.7f ; a_e = a_k - pi/4 delta_a = %.7f'
          % (F, np.log(2) / s2, K, F - K, F - K - np.pi / 4 * delta_a))


def check_g30():
    p, Wd, d = sp.symbols('p W d_0', positive=True)
    Jn = sp.integrate(p**2 * (1 - p)**2, (p, 0, 1))
    c_g = 1 / Jn
    I = sp.integrate(sp.sqrt(2) * p * (1 - p), (p, 0, 1))  # int phi0'^2 d eta with W phi0' = -sqrt2 phi(1-phi)
    lam = sp.simplify(I * Wd / (1 * d))
    # check the profile: W^2 phi'' = f'(phi) for phi0
    e = sp.symbols('eta', real=True)
    ph = (1 - sp.tanh(e / sp.sqrt(2))) / 2
    res = sp.simplify(sp.diff(ph, e, 2) - 2 * ph * (1 - ph) * (1 - 2 * ph))
    res2 = sp.simplify(sp.diff(ph, e) + sp.sqrt(2) * ph * (1 - ph))
    print('G30: int_0^1 p^2(1-p)^2 =', Jn, '; c_g = 1/that =', c_g, '; g(1)-g(0) with g\'=30p^2(1-p)^2:',
          sp.integrate(30 * p**2 * (1 - p)**2, (p, 0, 1)), '; I =', I, '; lam_c = I W/(J d_0) =', lam,
          '; profile residuals', res, res2)


def Q_of_s(s):
    if s == 0:
        return 1.0, 0.0

    def shoot(c):
        r = (-c + np.sqrt(c * c + 8)) / 2
        e0 = 1e-7
        def rhs(t, y):
            return [y[1], -c * y[1] + fp(y[0]) - s * gp(y[0])]
        def low(t, y):
            return y[0] + 0.05
        low.terminal = True
        def turn(t, y):
            return y[1]
        turn.terminal = True
        turn.direction = 1
        sol = solve_ivp(rhs, [0, 200], [1 - e0, -r * e0], events=[low, turn], rtol=1e-12, atol=1e-14,
                        dense_output=True)
        if sol.t_events[0].size:
            return -1.0, sol
        if sol.t_events[1].size:
            return sol.y_events[1][0][0], sol
        return sol.y[0, -1], sol
    c = brentq(lambda c: shoot(c)[0], -2, 2, xtol=1e-14)
    sol = shoot(c)[1]
    t = np.linspace(0, sol.t[-1], 200001)
    y = sol.sol(t)
    mk = y[0] > 1e-9
    I = trapezoid(y[1][mk] ** 2, t[mk])
    return I / (s2 / 6), c * I - s


def check_q():
    ss = np.linspace(0, 0.5, 26)
    Q = np.array([Q_of_s(s)[0] for s in ss])
    A = np.vstack([ss**2, ss**4, ss**6, ss**8]).T
    coef = np.linalg.lstsq(A, Q - 1, rcond=None)[0]
    qS049 = np.array([1.9582, -7.5986, 24.7965, -34.8477])
    so = np.linspace(0.01, 0.49, 13)
    Qo = np.array([Q_of_s(s)[0] for s in so])
    res_mine = np.max(np.abs(1 + np.vstack([so**2, so**4, so**6, so**8]).T @ coef - Qo) / Qo)
    res_S049 = np.max(np.abs(1 + np.vstack([so**2, so**4, so**6, so**8]).T @ qS049 - Qo) / Qo)
    s_small = 0.02
    print('Q: my LSQ fit q2,q4,q6,q8 = %s ; S049 = %s ; off-grid max rel resid: mine %.1e, S049 coefs %.1e ; Taylor q2 ~ (Q(%.2f)-1)/s^2 = %.4f ; Q(0.5) = %.5f'
          % (np.round(coef, 4), qS049, res_mine, res_S049, s_small, (Q_of_s(s_small)[0] - 1) / s_small**2, Q[-1]))


def check_rref():
    er = lambda T: d0(T) / (n_rho * R_ref)
    n_ro = d0(T_lo) * rvs(T_lo) / (R_ref * eps_mach * rho_i)
    print('RREF: R_ref = L_y/2 = %.1f um ; eps_rho = %.4e (193.15 K), %.4e (273.15 K) ; n_rho range [100, %.1f] ; rho_fl(T_lo) = %.3e vs eps_mach rho_i = %.3e'
          % (R_ref * 1e6, er(T_lo), er(T_hi), n_ro, er(T_lo) * rvs(T_lo), eps_mach * rho_i))


def check_eps_v():
    er_lo, er_hi = d0(T_lo) / (n_rho * R_ref), d0(T_hi) / (n_rho * R_ref)
    R_min = W / np.sqrt(eps_chi)
    up = 1 - d0(T_lo) / R_min
    lkmin = ellk(T_lo, 1.0)
    e_neg = 1.266 * er_lo / eps_v * d0(T_lo) / lkmin
    strict = 1.266 * d0(T_lo) / lkmin
    print('EPSV: range eps_rho = %.2e < eps_v < 1 - d0(T_lo)/R_min = %.5f ; e_lim = %.2e ; ell_kmin = %.4e m ; e_neg = %.2e ; eps_v needed for e_neg <= eps_rho: %.4f'
          % (er_lo, up, er_lo / eps_v, lkmin, e_neg, strict))


def check_dw():
    print('DW: delta_w = %.0e ; upper 1e-5 (S048 S11) ; lower eps_mach/delta_a = %.2e ; w a_g min = %.1e ; K_pin <= (2 + xi_g chi_c) delta_w = %.3e'
          % (delta_w, eps_mach / delta_a, delta_w * delta_a, (2 + xi * chi_c) * delta_w))


def check_da():
    ln_t = 0.5 * np.log(2) + 1.5 * np.log(1 / delta_a)
    c_t = s2 * W * ln_t
    lkmax = ellk(T_hi, 1e-4)
    up = eps_leak * (ell_p - c_t) / (ell_p + 2 * lkmax)
    lo = eps_mach * rho_i / rvs(T_lo)
    wet = W / (n_rho * R_ref)
    r_leak = delta_a * (ell_p + 2 * lkmax) / (ell_p - c_t)
    lpm = lambda a: (2 * ellk(T_hi, a) * delta_a + eps_leak * c_t) / (eps_leak - delta_a)
    print('DA: ln_t = %.4f ; c_t = %.4f um ; ell_kmax = %.4e m ; upper (leak) %.3e ; upper (wet floor) W/(n_rho R_ref) = %.3e ; lower (round-off) %.3e ; r_leak = %.3e ; ell_p,min = %.3f um (1e-4), %.3f um (1e-3)'
          % (ln_t, c_t * 1e6, lkmax, up, wet, lo, r_leak, lpm(1e-4) * 1e6, lpm(1e-3) * 1e6))


def check_dS():
    ps, mm = sp.symbols('psi_s m', positive=True)
    S_lo = sp.Rational(1, 2) * (2 * ps) ** mm
    S_hi = 1 - sp.Rational(1, 2) * (2 - 2 * ps) ** mm
    dlo = sp.simplify(sp.diff(S_lo, ps) - mm * (2 * ps) ** (mm - 1))
    dhi = sp.simplify(sp.diff(S_hi, ps) - mm * (2 - 2 * ps) ** (mm - 1))
    # numeric check of the Min/Max form against finite differences
    def S(p, mv):
        c = min(max(p, 0), 0.5); d = max(min(p, 1), 0.5)
        return (2 * c) ** mv * (1 - 0.5 * (2 - 2 * d) ** mv)
    def dS(p, mv):
        c = min(max(p, 0), 0.5); d = max(min(p, 1), 0.5)
        return mv * ((2 * c) ** (mv - 1) + (2 - 2 * d) ** (mv - 1) - 1)
    err = 0
    for p in np.linspace(-0.2, 1.2, 141):
        if abs(p - 0.5) < 1e-3 or abs(p) < 1e-3 or abs(p - 1) < 1e-3:
            continue
        fd = (S(p + 1e-7, m) - S(p - 1e-7, m)) / 2e-7
        err = max(err, abs(fd - dS(p, m)))
    mx = max(dS(p, m) for p in np.linspace(0, 1, 1001))
    print('DS: symbolic branch residuals', dlo, dhi, '; max |FD - dS_sh| = %.1e ; max dS_sh = %.4f (m = %.4f) ; dS_sh(0) = %.1f, dS_sh(1) = %.1f'
          % (err, mx, m, dS(0, m), dS(1, m)))


def check_gpsi():
    p = sp.symbols('p')
    j_wet = sp.integrate(sp.sqrt(2) * p * (1 - p), (p, 0, 1))
    Wd, dd, ct, da = sp.symbols('W d_0 cos_theta delta_a', positive=True)
    lam = sp.sqrt(2) * Wd / (6 * dd)
    dU = sp.simplify(ct * da * j_wet / lam)
    ratio = delta_a * n_rho * R_ref / W
    print('GPSI: int_0^1 sqrt2 p(1-p) dp =', j_wet, '; dU = cos_theta delta_a (sqrt2/6)/lam_c =', dU,
          '; dU/eps_rho = delta_a n_rho R_ref/W = %.3f ; dU at T_lo = %.2e' % (ratio, delta_a * d0(T_lo) / W))


def check_mesh():
    unk = N_f * (n_x + 2) * (n_y + 2)
    print('MESH: h = %.4f um ; unknowns %d (margin %d) ; W/h = %.3f ; xi_g/h = %.3f ; psi width 7.013 xi_g = %.2f spacings ; ell_s = %.4f um = %.3f h ; m = %.4f ; S085 xi_g/h = 0.713'
          % (h * 1e6, unk, N_u - unk, W / h, xi / h, 7.0131 * xi / h, ell_s * 1e6, ell_s / h, m))


def check_xi():
    th = np.deg2rad(20); st, ct = np.sin(th), abs(np.cos(th))
    xl = x_leak(m)
    r = {}
    r['heat ell_T>='] = 2 * m_ra * xi / eps_q
    r['leak b_min>='] = xl * xi
    r['foot ell_c>='] = (xi * ct + 0.4901291 * W) / (eps_c * st)
    r['angle lower'] = 0.2235172 * ct**2 * W**2 * chi_c / (eps_th * st)
    r['Yu ell_c>='] = C_Y * xi / (eps_th * st)
    r['kappa R_g>='] = xi / eps_kg
    print('XI: x_leak(m=%.4f) = %.4f ; ' % (m, xl) + ' ; '.join('%s %.4f um' % (k, v * 1e6) for k, v in r.items())
          + ' ; xi_g kappa_gmax = %.3f (eps_kg 0.05) ; d0/xi_g = %.3e (193), %.3e (273) ; xi_g/(2 b_i) at 5 um = %.3e ; foot gas xi^2|cot|/2 = %.4f um^2'
          % (xi * kap, d0(T_lo) / xi, d0(T_hi) / xi, xi / (2 * 5e-6), 0.5 * xi**2 * ct / st * 1e12))


def check_W():
    U_lim = 6 * s_cap * d0(T_hi) / (s2 * W)
    def U_i(T, a):
        dT = 1.0 * ell_p / 90e-6
        gT = (np.log(rvs(T + 1e-3)) - np.log(rvs(T - 1e-3))) / 2e-3
        lk = ellk(T, a)
        return gT * dT / 2 * lk / (lk + ell_p)
    s_max = max(s2 * W / (6 * d0(T)) * U_i(T, 1e-3) for T in (T_lo, 233.15, T_hi))
    print('W: R_min >= %.4f um ; U_imax <= %.5f ; s_max(alpha=1e-3) = %.4f ; ell_T >= %.3f (heat), %.3f (GT) um'
          % (W / np.sqrt(eps_chi) * 1e6, U_lim, s_max, 2 * J_k * (1 - k_a / k_i) * W / eps_q * 1e6, 2 * G_g * W / eps_q * 1e6))


def check_ells():
    lo = max(h, xi, 0.7471 * h)
    up_curv = np.sqrt(2 * dg / kap)
    # thin-feature: largest ell_s with b_th <= b_min
    up_thin = brentq(lambda l: b_th(l, dg) - b_min, 0.2e-6, 20e-6)
    # leak: largest m with x_leak(m) xi <= b_min
    print('ELLS: x_leak(m) xi_g at m = 1, 4.08, 10, 20, 40: %s um' % [round(x_leak(mm) * xi * 1e6, 3) for mm in (1.0, m, 10.0, 20.0, 40.0)])
    m_up = brentq(lambda mm: x_leak(mm) * xi - b_min, 1.0, 40)
    up_leak = m_up * xi
    bt = b_th(ell_s, dg)
    tilt_fit = 2.10 * (0.7129) ** (np.log(2.10 / 0.36) / np.log(3.89 / 0.7129))
    l2 = 0.7129 * (2.10 / 2.0) ** (1 / (np.log(2.10 / 0.36) / np.log(3.89 / 0.7129)))
    ents = ['h_m - ell_s', 'xi_g - ell_s', '0.7471*h_m - ell_s', 'ell_s - (2*delta_g/kappa_gmax)**(1/2)',
            'b_th(ell_s, delta_g) - b_min', 'xi_g - b_min/x_leak']
    fs = set()
    for en in ents:
        fs |= {str(a) for a in sp.sympify(en, locals={'b_th': sp.Function('b_th')}).free_symbols}
    print('ELLS: names in the ell_s entries:', sorted(fs), '; contains T, alpha_c or theta:',
          bool(fs & {'T', 'T_0', 'alpha_c', 'cos_theta', 'sin_theta', 'theta'}))
    print('ELLS: lower = max(h, xi_g, ell_AA) = %.4f um (ell_AA = %.4f h; tilt at ell=h ~ %.2f deg) ; upper curv %.4f, thin %.4f, leak %.4f um (m <= %.2f) ; range [%.4f, %.4f] um nonempty: %s ; b_th(ell_s) = %.4f um'
          % (lo * 1e6, l2, tilt_fit, up_curv * 1e6, up_thin * 1e6, up_leak * 1e6, m_up, lo * 1e6,
             min(up_curv, up_thin, up_leak) * 1e6, lo <= min(up_curv, up_thin, up_leak), bt * 1e6))


def check_units():
    import pint
    u = pint.UnitRegistry()
    m_ = u.m
    q = dict(W=1.5e-7 * m_, xi=1.5e-7 * m_, ell_s=6e-7 * m_, kap=4e5 / m_, dg=7.5e-8 * m_, d0=1.3e-9 * m_,
             R_ref=24e-6 * m_, ell_T=25e-6 * m_, ell_p=10e-6 * m_, ell_k=1e-3 * m_, b=5e-6 * m_,
             rho_i=919 * u.kg / m_**3, rho_vs=6e-7 * u.kg / m_**3, gam=0.109 * u.J / m_**2, m_w=3e-26 * u.kg,
             kB=1.38e-23 * u.J / u.K, T=200 * u.K, Dv=1e-5 * m_**2 / u.s, beta=8.4 * u.s / m_)
    out = []
    out.append(('eps_rho', (q['gam'] * q['m_w'] / (q['rho_i'] * q['kB'] * q['T'] * q['R_ref'])).to_base_units().units))
    out.append(('ell_s rule', ((2 * q['dg'] / q['kap']) ** 0.5).to_base_units().units))
    out.append(('gpsi floor', (1e-5 / q['W']).to_base_units().units))
    out.append(('N floor', ((1e-5 / q['W']) ** 2).to_base_units().units))
    out.append(('dU', (1e-5 * q['d0'] / q['W']).to_base_units().units))
    out.append(('e_sh', (q['ell_s'] ** 2 * q['kap'] / 2).to_base_units().units))
    out.append(('r_leak', (1e-5 * (q['ell_p'] + 2 * q['ell_k']) / (q['ell_p'] - q['W'])).to_base_units().units))
    out.append(('lam_c', (2 ** 0.5 * q['W'] * q['rho_i'] * q['kB'] * q['T'] / (6 * q['gam'] * q['m_w'])).to_base_units().units))
    tau1 = q['W'] ** 2 * q['rho_i'] * q['kB'] * q['T'] * q['rho_i'] * q['beta'] / (q['rho_vs'] * q['gam'] * q['m_w'])
    tau2 = q['W'] ** 2 * q['rho_i'] * q['kB'] * q['T'] * (q['rho_i'] * q['W'] / q['Dv']) / (q['rho_vs'] * q['gam'] * q['m_w'])
    out.append(('tau terms', (tau1.to_base_units().units, tau2.to_base_units().units)))
    out.append(('e_neg', (q['d0'] / q['ell_k']).to_base_units().units))
    out.append(('xi bound', (0.05 * q['ell_T'] / 2).to_base_units().units))
    print('UNITS: ' + ' ; '.join('%s: %s' % (k, v) for k, v in out))


RESULT = open('scratch/result.txt').read().strip()


def check_result():
    import re
    txt = RESULT
    expr_names = set(re.findall(r'[A-Za-z_][A-Za-z_0-9]*', txt))
    declared = set(json.load(open('scratch/symbols.json')))
    allowed = {'x', 'y', 'z', 't', 'Derivative', 'Min', 'Max'}
    undeclared = sorted(expr_names - declared - allowed)
    reserved = sorted(n for n in expr_names if n in ('e', 'E', 'pi', 'I', 'S', 'N', 'O', 'Q', 'beta', 'gamma', 'lambda'))
    loc = {n: sp.Function(n) for n in expr_names if n not in ('x', 'y', 'z', 't')}
    loc.update({'Derivative': sp.Derivative, 'Min': sp.Min, 'Max': sp.Max})
    for n in ['x', 'y', 'z', 't']:
        loc[n] = sp.Symbol(n)
    # names used without call are symbols
    for n in expr_names:
        if not re.search(r'\b' + n + r'\(', txt) and n not in ('x', 'y', 'z', 't'):
            loc[n] = sp.Symbol(n)
    tup = sp.sympify(txt, locals=loc)
    print('RESULT: entries %d ; chars %d (< 6000: %s) ; undeclared %s ; reserved %s' %
          (len(tup), len(txt), len(txt) < 6000, undeclared, reserved))


def check_values():
    # numeric evaluation of the bound entries (<= 0) at the value rule, 20 deg, test lengths
    th = np.deg2rad(20); st, ct = np.sin(th), abs(np.cos(th))
    ln_t = 0.5 * np.log(2) + 1.5 * np.log(1 / delta_a)
    c_t = s2 * W * ln_t
    lkmax = ellk(T_hi, 1e-4)
    er_lo = d0(T_lo) / (n_rho * R_ref)
    xl = x_leak(m)
    b = {}
    b['unknown budget'] = N_f * (L_x / h + 2) * (L_y / h + 2) - N_u
    b['n_rho >= 100'] = 100 - n_rho
    b['n_rho round-off'] = n_rho - d0(T_lo) * rvs(T_lo) / (R_ref * eps_mach * rho_i)
    b['delta_w up'] = delta_w - 1e-5
    b['delta_w lo'] = eps_mach / delta_a - delta_w
    b['delta_a leak'] = delta_a - eps_leak * (ell_p - c_t) / (ell_p + 2 * lkmax)
    b['delta_a roundoff'] = eps_mach * rho_i / rvs(T_lo) - delta_a
    b['delta_a wet'] = delta_a - W / (n_rho * R_ref)
    b['eps_v lo'] = er_lo - eps_v
    b['eps_v up'] = eps_v - 1 + np.sqrt(eps_chi) * d0(T_lo) / W
    b['W curv'] = W - np.sqrt(eps_chi) * R_min_test
    b['W heat'] = W - eps_q * ell_T / (2 * J_k * (1 - k_a / k_i))
    b['W GT'] = W - eps_q * ell_T / (2 * G_g)
    b['xi mesh'] = h - xi
    b['xi heat'] = xi - eps_q * ell_T / (2 * m_ra)
    b['xi leak'] = xi - b_min / xl
    b['xi foot'] = xi - (eps_c * ell_c * st - 0.4901291 * W) / ct
    b['xi angle lo'] = 0.2235172 * ct**2 * W**2 * chi_c / (eps_th * st) - xi
    b['xi Yu'] = xi - eps_th * st * ell_c / C_Y
    b['xi kappa'] = xi - eps_kg / kap
    b['ell_s mesh'] = h - ell_s
    b['ell_s m>=1'] = xi - ell_s
    b['ell_s AA'] = 0.7471 * h - ell_s
    b['ell_s curv'] = ell_s - np.sqrt(2 * dg / kap)
    b['ell_s thin'] = b_th(ell_s, dg) - b_min
    print('VALUES: ' + ' ; '.join('%s %.3g' % (k, v) for k, v in b.items()))
    print('VALUES: failing (> 0):', [k for k, v in b.items() if v > 1e-18])


if __name__ == '__main__':
    import sys
    names = open('scratch/run_only.txt').read().split() if __import__('os').path.exists('scratch/run_only.txt') else []
    allf = [check_ak, check_g30, check_q, check_rref, check_eps_v, check_dw, check_da, check_dS, check_gpsi,
            check_mesh, check_xi, check_W, check_ells, check_units, check_values, check_result]
    for f in [f for f in allf if not names or f.__name__ in names]:
        try:
            f()
        except Exception as ex:
            print(f.__name__, 'ERROR', repr(ex))
