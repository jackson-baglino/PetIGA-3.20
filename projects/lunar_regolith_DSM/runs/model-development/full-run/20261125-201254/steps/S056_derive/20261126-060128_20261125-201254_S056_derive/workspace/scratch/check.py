"""Checks for S056. One function per checked step. Fast, sample points only."""
import math
import numpy as np
import sympy as sp
from scipy.integrate import quad
from scipy.optimize import brentq

# ---------------- constants (parameters.json) ----------------
k_B = 1.380649e-23
m_w = 2.9915e-26
rho_i = 919.0
gamma_iv = 0.109
p_g = 101325.0          # parameters.json conditions.pressure
k_i, k_a, k_r = 2.29, 0.02, 1.7
# T_C0 = 273.15 K: Celsius offset (massman_1998_f7c2-c011 condition: T0 = 273.15 K = 0 C)
T_C0 = 273.15
T_pts = [T_C0 + c for c in (-80.0, -40.0, 0.0)]
a_pts = [1e-4, 1e-3, 1.0]
th_pts = [20.0, 90.0, 160.0]

# ---------------- literature numbers (passing claims) ----------------
# murphy_2005_322a-c014 (Table C1) and -c007 (triple point); Eq. 6 form from -c006
TAB = [(150.0, 6.106e-6), (180.0, 0.0053975), (210.0, 0.70202), (240.0, 27.272), (273.16, 611.657)]
# Eq. 7 coefficients (claim -c001, quote check FAILED): used for comparison only
EQ7 = (9.550426, -5723.265, 3.53068, -0.00728332)
# D_v: massman_1998_f7c2-c005/-c011 (form), -c006 (alpha = 1.81); fourteau_2021_70f7-c001/-c002/-c006 (D0), -c003 (258 K)
alpha_D, D_F, T_F, p_F = 1.81, 2.0e-5, 258.0, 101325.0
D_massman_failed = 0.2178e-4  # massman c001/c002/c014 (quote check FAILED): comparison only

# carried coefficients
a_k = 0.5539003
eps_v = 1e-3
s_cap = 0.5
# value rule (S048/S049)
L_x, L_y, N_f, N_u = 90e-6, 48e-6, 5, 800000


def fit_b():
    pts = [TAB[1], TAB[2], TAB[3], TAB[4]]
    A = np.array([[1.0, 1.0 / T, math.log(T), T] for T, _ in pts])
    y = np.array([math.log(p) for _, p in pts])
    return np.linalg.solve(A, y)


B = fit_b()


def p_ice(T, b=None):
    b = B if b is None else b
    return math.exp(b[0] + b[1] / T + b[2] * math.log(T) + b[3] * T)


def rho_vs(T):
    return m_w * p_ice(T) / (k_B * T)


def D_v(T):
    return D_F * (p_F / p_g) * (T / T_F) ** alpha_D


def d0(T):
    return gamma_iv * m_w / (rho_i * k_B * T)


def beta(T, a):
    return math.sqrt(2 * math.pi * m_w / (k_B * T)) / a


def h_budget():
    f = lambda h: N_f * (L_x / h + 2) * (L_y / h + 2) - N_u
    return brentq(f, 1e-8, 1e-5, xtol=1e-18)


H = h_budget()
W = H
XI = 0.7129 * H
ELL_S = math.sqrt(2 * (H / 2) / (1 / 2.5e-6))


def lam_c(T):
    return math.sqrt(2) * W / (6 * d0(T))


def tau41(T, a):
    return W ** 2 / (rho_vs(T) * d0(T)) * (rho_i * beta(T, a) + a_k * (rho_i - rho_vs(T)) * W / D_v(T))


def Q(s):
    return 1 + 1.9582 * s ** 2 - 7.5986 * s ** 4 + 24.7965 * s ** 6 - 34.8477 * s ** 8


def gammaT(T, dT=1e-3):
    return (math.log(rho_vs(T + dT)) - math.log(rho_vs(T - dT))) / (2 * dT)


ELL_P = 10e-6
DT_P = 1.0 * ELL_P / 90e-6


def U_i(T, a):
    lk = beta(T, a) * D_v(T)
    return gammaT(T) * DT_P / 2 * lk / (lk + ELL_P)


# ---------------- checks ----------------
def check_s1():
    T, pu, Tu, b0, b1, b2, b3, mw, kB = sp.symbols('T p_u T_u b_0 b_1 b_2 b_3 m_w k_B', positive=True)
    p = pu * sp.exp(b0 + b1 * Tu / T + b2 * sp.log(T / Tu) + b3 * T / Tu)
    r = mw * p / (kB * T)
    # ln p in the c006 form: ln(p/p_u) = b0 + b1 Tu/T + b2 ln(T/Tu) + b3 T/Tu
    lhs = sp.expand_log(sp.log(r * kB * T / (mw * pu)), force=True)
    diff = sp.simplify(lhs - (b0 + b1 * Tu / T + b2 * sp.log(T) - b2 * sp.log(Tu) + b3 * T / Tu))
    import pint
    u = pint.UnitRegistry()
    val = (2.9915e-26 * u.kg * 1 * u.Pa / (1.380649e-23 * u.J / u.K * 200 * u.K)).to('kg/m^3')
    print('S1: ln(rho_vs k_B T/(m_w p_u)) - c006 form =', diff, '; units of m_w p_u/(k_B T):', val.units)


def check_s2():
    resid150 = p_ice(150.0) / 6.106e-6 - 1
    res_nodes = [p_ice(T) / p - 1 for T, p in TAB[1:]]
    print('S2: b0..b3 =', ', '.join('%.6f' % v for v in B), '; node residuals max %.1e' % max(abs(x) for x in res_nodes),
          '; at 150 K (not a node) p_fit/p_tab - 1 = %.2e' % resid150)


def check_s3():
    Ts = np.linspace(193.15, 273.16, 2001)
    rel = [p_ice(T) / p_ice(T, EQ7) - 1 for T in Ts]
    tab7 = [p_ice(T, EQ7) / p - 1 for T, p in TAB]
    print('S3: max |p_fit/p_Eq7 - 1| on 193.15-273.16 K = %.2e (at %.2f K)' % (max(abs(r) for r in rel), Ts[int(np.argmax(np.abs(rel)))]),
          '; Eq7 vs Table C1:', ', '.join('%.1e' % v for v in tab7),
          '; rho_vs(193.15,233.15,273.15) =', ', '.join('%.4e' % rho_vs(T) for T in T_pts))


def check_s4():
    DM = D_massman_failed * (258.0 / 273.15) ** 1.81
    print('S4: D_v(193.15,233.15,273.15) =', ', '.join('%.4e' % D_v(T) for T in T_pts),
          '; Massman 0.2178 cm2/s law at 258 K = %.4e, D_F/that - 1 = %.4f' % (DM, D_F / DM - 1),
          '; ratio at 193.15 K: %.4f' % (D_v(193.15) / (D_massman_failed * (193.15 / 273.15) ** 1.81)))


def check_s5():
    print('S5: T samples =', T_pts, '; T_m(0 degC) + T_C0 =', 0.0 + T_C0)


def check_s6():
    out = []
    for T in T_pts:
        for a in a_pts:
            Ui = U_i(T, a)
            s = lam_c(T) * Ui
            t41 = tau41(T, a)
            out.append('T=%.2f a=%g: lam=%.2f U_i=%.3e s=%.4f tau41=%.3e tau=%.3e' % (T, a, lam_c(T), Ui, s, t41, t41 / Q(min(s, s_cap))))
    smax = max(lam_c(T) * U_i(T, a) for T in T_pts for a in a_pts)
    print('S6:', ' ; '.join(out), '; max s = %.4f' % smax, '; gamma_T =', ', '.join('%.4f' % gammaT(T) for T in T_pts))


def check_s7():
    q, F, wt, sig = sp.symbols('q F w_tau sigma', positive=True)
    # S039 active branch: w tau (phi_t + (1/sigma - 1) phi_t) = F, phi_t > 0
    pt_s039 = sp.solve(sp.Eq(wt * (q + (1 / sig - 1) * q), F), q)[0]
    # new: w tau phi_t = F ; d_t phi = Min(phi_t,0) + sigma Max(phi_t,0) ; F>0 -> sigma F/(w tau)
    new = sig * (F / wt)
    d1 = sp.simplify(pt_s039 - new)
    # F<0 branch: both F/(w tau)
    rfun = lambda qq, sg: min(qq, 0.0) + sg * max(qq, 0.0)
    sigf = lambda rv, rs: max(0.0, min(1.0, rv / (eps_v * rs)))
    rs = rho_vs(193.15)
    vals = [rfun(qq, sigf(0.0, rs)) for qq in (-2.0, -1e-9, 0.0, 1e-9, 3.0)]
    same = all(abs(rfun(qq, sigf(rv, rs)) - (qq if rv >= eps_v * rs else (qq if qq <= 0 else qq * rv / (eps_v * rs)))) < 1e-15
               for qq in (-1.0, 0.5) for rv in (2 * rs, 0.5 * eps_v * rs))
    neg = sigf(-1e-12, rs)
    print('S7: S039 rate - new rate (F>0, 0<rho_v<eps_v rho_vs) =', d1, '; d_t phi at rho_v=0 for phi_t=-2..3:', vals,
          '; all <= 0:', all(v <= 0 for v in vals), '; equals S039 branchwise:', same, '; sig_v(rho_v<0) =', neg)


def check_s8():
    x = sp.symbols('x', real=True)
    rv = sp.Function('rho_v')(x)
    Tf = sp.Function('T')(x)
    ph = sp.Function('phi')(x)
    ps = sp.Function('psi')(x)
    Dv = sp.Function('D_v')(Tf)
    Jd = (ph - 1) * Dv * sp.diff(Tf * rv, x) / Tf
    div = sp.diff(ps * Jd, x)
    # at a first zero of rho_v: rho_v = 0, rho_v' = 0
    sub = div.subs(sp.Derivative(rv, (x, 2)), sp.Symbol('rpp')).subs(sp.Derivative(rv, x), 0).subs(rv, 0)
    target = -ps * Dv * (1 - ph) * sp.Symbol('rpp')
    d = sp.simplify(sub - target)
    # phi bounds: at phi = 0 (min, grad 0), F = psi W^2 lap >= 0 -> phi_t >= 0 -> r >= 0
    rfun = lambda qq, sg: min(qq, 0.0) + sg * max(qq, 0.0)
    ok0 = all(rfun(qq, sg) >= 0 for qq in (0.0, 1.0) for sg in (0.0, 0.5, 1.0))
    ok1 = all(rfun(qq, sg) <= 0 for qq in (0.0, -1.0) for sg in (0.0, 0.5, 1.0))
    print('S8: div(psi J_d) at rho_v=0, grad rho_v=0 minus -psi D_v (1-phi) rho_v\'\' =', d,
          '; sign(r)=sign(phi_t) at phi=0:', ok0, 'at phi=1:', ok1)


def E_psi(e):
    S = math.sqrt(0.25 + e * e)
    return 1 - 2 * S + 2 * e + 2 * e * math.log((e + S) / (2 * e))


def E_psi_num(e):
    f = lambda x: 0.5 * math.exp(-abs(x)) - (math.sqrt(0.25 * math.exp(-2 * abs(x)) + e * e) - e)
    return 2 * quad(f, 0, 60, limit=400)[0]


def E_phi_num(e):
    f = lambda P: 1 - (math.sqrt(2) * P * (1 - P)) / math.sqrt(2 * P * P * (1 - P) ** 2 + e * e)
    return quad(f, 0, 1, limit=400, points=[e, 1 - e])[0]


def check_s9():
    es = [1e-5, 3e-5, 1e-4, 1e-3, 1e-2, 0.1]
    rows = ['e=%g: E_psi closed %.4e num %.4e ; E_phi %.4e (E_phi/e %.3f)' % (e, E_psi(e), E_psi_num(e), E_phi_num(e), E_phi_num(e) / e) for e in es]
    cphi = max(E_phi_num(e) / e for e in np.logspace(-6, -1, 26))
    print('S9:', ' | '.join(rows), '; c_phi = max E_phi/e on [1e-6,0.1] = %.4f' % cphi)


def check_s10():
    eps_thg = math.radians(0.1)
    eg = 3e-5
    out = []
    for th in th_pts:
        c, s = abs(math.cos(math.radians(th))), math.sin(math.radians(th))
        if c < 1e-12:
            out.append('%g deg: no bound' % th)
            continue
        emax = brentq(lambda e: E_psi(e) * c / s - eps_thg, 1e-12, 0.4)
        out.append('%g deg: eps_grad <= %.3e, angle error at 3e-5: %.4f deg' % (th, emax, math.degrees(E_psi(eg) * c / s)))
    cphi = max(E_phi_num(e) / e for e in np.logspace(-6, -1, 26))
    print('S10:', ' ; '.join(out), '; anti-trapping: eps_grad <= 0.05/c_phi = %.3e' % (0.05 / cphi),
          '; E_phi(3e-5) = %.2e' % E_phi_num(eg))


def check_s11():
    Phi = lambda s: 1 / (1 + math.exp(math.sqrt(2) * s))
    s1 = brentq(lambda s: Phi(s) - 0.985, -20, 20)
    s2 = brentq(lambda s: Phi(s) - 0.015, -20, 20)
    wphi = s2 - s1
    wpsi = 2 * math.log(1 / 0.03)
    # S_m'' near 0: m (m-1) 2^m psi^(m-2) -> bounded iff m >= 2
    ps, m = sp.symbols('psi_s m', positive=True)
    Sm = sp.Rational(1, 2) * (2 * ps) ** m
    S2 = sp.simplify(sp.diff(Sm, ps, 2))
    lims = {mm: sp.limit(S2.subs(m, mm), ps, 0, '+') for mm in (sp.Rational(3, 2), 2, 3)}
    print('S11: phi width = %.4f W (sqrt2 ln(197/3) = %.4f) ; psi width = %.4f xi_g ; elements: W %.3f, ell_psi %.3f, ell_s %.3f, psi_s width %.2f'
          % (wphi, math.sqrt(2) * math.log(197 / 3), wpsi, W / H, wpsi * XI / H, ELL_S / H, wpsi * ELL_S / H),
          '; S_m\'\' at psi_s->0+ for m=1.5,2,3:', lims, '; ell_s/xi_g = %.3f' % (ELL_S / XI))


def check_s12():
    # b_th root, explicit log form of arccosh
    dg = H / 2
    f = lambda b: b / 2 - ELL_S * math.log(math.exp(b / (2 * ELL_S)) / 2 + math.sqrt(math.exp(b / ELL_S) / 4 - 1)) - dg
    bth = brentq(f, 2 * ELL_S * math.log(2) * 1.0001, 50 * ELL_S)
    # slab check: psi_s inside = e^{-c} cosh(y/l), contour 1/2
    c = bth / (2 * ELL_S)
    y = ELL_S * math.acosh(math.exp(c) / 2)
    shift = bth / 2 - y
    # flat wall S_m profile
    m = ELL_S / XI
    Sm = lambda p: 0.5 * (2 * min(max(p, 0), 0.5)) ** m - 0.5 * (2 - 2 * max(min(p, 1), 0.5)) ** m + 0.5
    ds = np.linspace(-8 * XI, 8 * XI, 41)
    prof = [Sm(0.5 * math.exp(d / ELL_S) if d < 0 else 1 - 0.5 * math.exp(-d / ELL_S)) - (0.5 * math.exp(d / XI) if d < 0 else 1 - 0.5 * math.exp(-d / XI)) for d in ds]
    # leak root x_leak at m
    Bm = math.sqrt(math.pi) * math.gamma(m / 2) / math.gamma((m + 1) / 2)
    xl = brentq(lambda x: x / m * 2 ** (m - 1) * math.exp(-x / 2) / Bm - 0.01, 2 * m, 200)
    print('S12: b_th = %.4f um (shift check %.3e m vs delta_g %.3e m) ; ell_s ln(ell_s/delta_g) = %.4f um ; flat-wall S_m - xi_g profile max %.1e ; m = %.4f ; x_leak(m) = %.4f'
          % (bth * 1e6, shift, dg, ELL_S * math.log(ELL_S / dg) * 1e6, max(abs(v) for v in prof), m, xl))


def check_s13():
    m = ELL_S / XI
    Sm = lambda p: 0.5 * (2 * min(max(p, 0), 0.5)) ** m - 0.5 * (2 - 2 * max(min(p, 1), 0.5)) ** m + 0.5
    dw = 1e-6
    w = lambda d: dw + (1 - dw) * Sm(0.5 * math.exp(d / ELL_S) if d < 0 else 1 - 0.5 * math.exp(-d / ELL_S))
    # flat wall, ice fills the pore side: f_ice0 = 1 for d>0, 0 for d<0
    lost = quad(lambda d: 1 - min(1.0, 1.0 / w(d)) * w(d), 0, 40 * ELL_S, limit=400)[0]
    gained = quad(lambda d: 0.0, -40 * ELL_S, 0)[0]
    curved = ELL_S ** 2 * (1 / 2.5e-6) / 2
    rel = (lost + curved) / 5e-6
    print('S13: flat-wall ice lost per area = %.4e m, xi_g/2 = %.4e m, ratio %.6f ; curved shift l_s^2 k/2 = %.4e m ; delta_M at b_ice=5um: %.4f'
          % (lost, XI / 2, lost / (XI / 2), curved, rel))


def bounds_at(T, a, th, eg=3e-5):
    c, s = math.cos(math.radians(th)), math.sin(math.radians(th))
    R = {}
    R['curv R_min>='] = W / math.sqrt(0.04)
    Uimax = max(U_i(TT, a) for TT in T_pts)
    R['coupling lam U_i<=0.5'] = lam_c(T) * U_i(T, a)
    R['foot ell_c>='] = (XI * abs(c) + 0.4901291 * W) / (0.1 * s)
    R['angle mine (rad)'] = 0.2235172 * c * c * W ** 2 * (1 / 3.5e-6) / (XI * s)
    R['angle Yu ell_c>='] = 0.5848 * XI / (math.radians(2) * s)
    R['eps_grad angle (deg)'] = math.degrees(E_psi(eg) * abs(c) / s)
    return R


def check_s14():
    out = []
    for T in T_pts:
        for a in a_pts:
            out.append('T=%.2f a=%g: s=%.4f tau=%.3e' % (T, a, lam_c(T) * U_i(T, a), tau41(T, a) / Q(min(lam_c(T) * U_i(T, a), 0.5))))
    for th in th_pts:
        b = bounds_at(273.15, 1e-3, th)
        out.append('theta=%g: foot ell_c>=%.3f um, Yu ell_c>=%.3f um, mine dtheta(chi_c=1/3.5um)=%.3f deg, eps_grad dtheta=%.4f deg'
                   % (th, b['foot ell_c>='] * 1e6, b['angle Yu ell_c>='] * 1e6, math.degrees(b['angle mine (rad)']), b['eps_grad angle (deg)']))
    # U_imax bound from coupling entry at T_hi
    Ucap = [0.5 / lam_c(T) for T in T_pts]
    out.append('U_i,max allowed (s_cap/lam_c) = ' + ', '.join('%.4f' % u for u in Ucap))
    out.append('d0/xi_g = ' + ', '.join('%.3e' % (d0(T) / XI) for T in T_pts))
    out.append('heat W ell_T>= %.2f um, GT W >= %.2f um, xi heat >= %.2f um' % (2 * 3.352 * (1 - k_a / k_i) * W / 0.05 * 1e6, 2 * 3.3612 * W / 0.05 * 1e6, 2 * 3.7532 * XI / 0.05 * 1e6))
    out.append('kappa: 1/kappa_gmax >= %.3f um ; leak b_min >= %.3f um ; staircase 0/1 ell_s needed %.2f um vs %.3f um'
               % (XI / 0.05 * 1e6, 17.486 * XI * 1e6, H * (0.5054 / math.radians(2)) ** (1 / 0.6801) * 1e6, ELL_S * 1e6))
    print('S14:', ' ; '.join(out))


def check_s15():
    nx, ny = L_x / H + 2, L_y / H + 2
    L3 = ((N_u / N_f) ** (1 / 3) - 2) * H
    print('S15: h = %.5f um ; nodes %.1f x %.1f ; unknowns %.1f (budget %d) ; per process %.0f ; W %.4f um, xi_g %.4f um, ell_s %.4f um ; 3D cube side at this h: %.2f um'
          % (H * 1e6, nx, ny, N_f * nx * ny, N_u, N_f * nx * ny / 8, W * 1e6, XI * 1e6, ELL_S * 1e6, L3 * 1e6))


def units_check():
    import pint
    u = pint.UnitRegistry()
    q = dict(W=1e-7 * u.m, xi_g=1e-7 * u.m, rho_i=919 * u.kg / u.m ** 3, rho_v=1e-6 * u.kg / u.m ** 3,
             r=1e-5 / u.s, D=1e-5 * u.m ** 2 / u.s, T=200 * u.K, L=2.8e6 * u.J / u.kg, k=1 * u.W / u.m / u.K,
             C=1e6 * u.J / u.m ** 3 / u.K, tau=1e3 * u.s, ng=1e6 / u.m, gradT=1e3 * u.K / u.m, x=1e-6 * u.m, t=1 * u.s)
    J_d = q['D'] * q['rho_v'] / q['x']
    J_at = q['W'] * q['rho_i'] * q['r'] * (q['ng'] / q['ng'])
    Rm = [q['rho_i'] / q['t'], J_d / q['x'], J_at / q['x']]
    Re = [q['C'] * q['T'] / q['t'], q['L'] * q['rho_v'] / q['t'], q['k'] * q['gradT'] / q['x'], q['L'] * J_at / q['x']]
    Rphi = [q['tau'] * q['r'], q['W'] ** 2 / q['x'] ** 2, q['W'] * q['ng']]
    rvs = (2.99e-26 * u.kg * 1 * u.Pa / (1.38e-23 * u.J / u.K * q['T'])).to_base_units()
    bth = [q['x'], q['x'] * 1.0]
    dims = lambda L: len({str(v.to_base_units().units) for v in L}) == 1
    return dict(R_m=dims(Rm), R_e=dims(Re), R_phi=dims(Rphi), rho_vs=str(rvs.units), J_at=str(J_at.to_base_units().units),
                eps_ratio=str((1e-5 / q['W']).units), sig=str((q['rho_v'] / (1e-3 * q['rho_v'])).to_base_units().units))


def check_s16():
    print('S16: units', units_check())


# ---------------- result ----------------
X = '(x, y, z, t)'
P = 'psi_s' + X
PH = 'phi' + X
PT = 'phi_t' + X
RV = 'rho_v' + X
TT = 'T' + X
PSI = 'S_sh(%s)' % P
WW = '(delta_w + (1 - delta_w)*%s)' % PSI
UU = '(%s/rho_vs(%s) - 1)' % (RV, TT)
C3 = ('x', 'y', 'z')


def div(fmt):
    return ' - '.join('Derivative(%s, %s)' % (fmt.format(c=c), c) for c in C3)


def build_result():
    J = '((%s - 1)*D_v(%s)*Derivative(%s*%s, {c})/%s + W*a_at*(rho_i - %s)*sig_v(%s, %s)*r_phi(%s, %s, %s)*Derivative(%s, {c})/ng_phi%s)' % (
        PH, TT, TT, RV, TT, RV, RV, TT, PT, RV, TT, PH, X)
    Cv = '(%s*%s*rho_i*c_i + %s*(1 - %s)*C_g + (1 - %s)*rho_r*c_r)' % (WW, PH, WW, PH, WW)
    Kv = '(%s*%s*k_i + %s*(1 - %s)*k_a + (1 - %s)*k_r)' % (WW, PH, WW, PH, WW)
    E = []
    E.append('%s - pore_mask(x, y, z) - %s' % (P, div('ell_s**2*Derivative(%s, {c})' % P)))
    E.append('r_phi(%s, %s, %s) - Derivative(%s, t)' % (PT, RV, TT, PH))
    E.append('%s*tau_phi(%s, %s)*%s - %s + 2*%s*%s*(1 - %s)*(1 - 2*%s) - 30*%s*lam_c(%s)*%s**2*(1 - %s)**2*%s - 2**(1/2)*W*cos_theta*%s*(1 - %s)*ng_psi%s'
             % (WW, TT, RV, PT, div('W**2*%s*Derivative(%s, {c})' % (PSI, PH)), PSI, PH, PH, PH, PSI, TT, PH, PH, UU, PH, PH, X))
    E.append('-Derivative(%s*(rho_i*%s + (1 - %s)*%s), t) - %s' % (WW, PH, PH, RV, div(PSI + '*' + J)))
    E.append('-Derivative(%s*(%s - T_0) + L_sub*%s*(1 - %s)*%s, t) - %s' % (Cv, TT, WW, PH, RV, div('(-%s*Derivative(%s, {c}) + L_sub*%s*%s)' % (Kv, TT, PSI, J))))
    # definitions
    E.append('rho_vs(%s) - m_w*p_u*exp(b_0 + b_1*T_u/%s + b_2*log(%s/T_u) + b_3*%s/T_u)/(k_B*%s)' % (TT, TT, TT, TT, TT))
    E += ['b_0 - (%.6f)' % B[0], 'b_1 - (%.4f)' % B[1], 'b_2 - (%.6f)' % B[2], 'b_3 - (%.9f)' % B[3]]
    E.append('D_v(%s) - D_F*(p_F/p_g)*(%s/T_F)**alpha_D' % (TT, TT))
    E.append('alpha_D - 1.81')
    E.append('lam_c(%s) - 2**(1/2)*W*k_B*rho_i*%s/(6*gamma_iv*m_w)' % (TT, TT))
    E.append('tau_S041(%s) - W**2*k_B*rho_i*%s*(2.506628274631*rho_i*(m_w/(k_B*%s))**(1/2)/alpha_c + a_k*(rho_i - rho_vs(%s))*W/D_v(%s))/(gamma_iv*m_w*rho_vs(%s))' % (TT, TT, TT, TT, TT, TT))
    E.append('s_bar(%s, %s) - Min(Max(lam_c(%s)*%s, -s_cap), s_cap)' % (TT, RV, TT, UU))
    sb = 's_bar(%s, %s)' % (TT, RV)
    E.append('tau_phi(%s, %s) - tau_S041(%s)/(1 + 1.9582*%s**2 - 7.5986*%s**4 + 24.7965*%s**6 - 34.8477*%s**8)' % (TT, RV, TT, sb, sb, sb, sb))
    E.append('%s - (0.5*(2*Min(Max(%s, 0), 0.5))**m_sh - 0.5*(2 - 2*Max(Min(%s, 1), 0.5))**m_sh + 0.5)' % (PSI, P, P))
    E.append('m_sh - ell_s/xi_g')
    E.append('sig_v(%s, %s) - Max(0, Min(1, %s/(eps_v*rho_vs(%s))))' % (RV, TT, RV, TT))
    E.append('r_phi(%s, %s, %s) - (Min(%s, 0) + sig_v(%s, %s)*Max(%s, 0))' % (PT, RV, TT, PT, RV, TT, PT))
    E.append('ng_phi%s - (%s + (eps_grad/W)**2)**(1/2)' % (X, ' + '.join('Derivative(%s, %s)**2' % (PH, c) for c in C3)))
    E.append('ng_psi%s - ((%s + (eps_grad/xi_g)**2)**(1/2) - eps_grad/xi_g)' % (X, ' + '.join('Derivative(%s, %s)**2' % (PSI, c) for c in C3)))
    E.append('a_at - 2**(1/2)/2')
    E.append('a_k - 0.5539003')
    E.append('phi_0(x, y, z) - Min(1, f_ice0(x, y, z)/%s)' % WW)
    E.append('b_th/2 - ell_s*log(exp(b_th/(2*ell_s))/2 + (exp(b_th/ell_s)/4 - 1)**(1/2)) - delta_g')
    E.append('ell_phi - 2**(1/2)*log(197/3)*W')
    E.append('ell_psi - 2*log(100/3)*xi_g')
    E.append('ell_pss - 2*log(100/3)*ell_s')
    nE = len(E)
    Bd = []
    Bd.append('W - eps_chi**(1/2)*R_min')
    Bd.append('W - 6*s_cap*gamma_iv*m_w/(2**(1/2)*rho_i*k_B*T_hi*U_imax)')
    Bd.append('W - eps_q*ell_T/(2*J_k*(1 - k_a/k_i))')
    Bd.append('W - eps_q*ell_T/(2*G_g)')
    Bd.append('c_W*h_m - W')
    Bd.append('xi_g - eps_q*ell_T/(2*m_ra)')
    Bd.append('xi_g - b_min/x_leak')
    Bd.append('xi_g*(cos_theta**2)**(1/2) - (eps_c*ell_c*sin_theta - 0.4901291*W)')
    Bd.append('0.2235172*cos_theta**2*W**2*chi_c - eps_th*sin_theta*xi_g')
    Bd.append('C_Y*xi_g - eps_th*sin_theta*ell_c')
    Bd.append('c_xi*h_m - xi_g')
    Bd.append('h_m - ell_psi')
    Bd.append('h_m - ell_s')
    Bd.append('xi_g - eps_kg/kappa_gmax')
    Bd.append('2*xi_g - ell_s')
    Bd.append('h_vox*(A_st/eps_s)**(1/b_st) - ell_s')
    Bd.append('ell_s - (2*delta_g/kappa_gmax)**(1/2)')
    Bd.append('b_th - b_min')
    Bd.append('delta_w - delta_max')
    Bd.append('(1 - 2*(1/4 + eps_grad**2)**(1/2) + 2*eps_grad + 2*eps_grad*log((eps_grad + (1/4 + eps_grad**2)**(1/2))/(2*eps_grad)))*(cos_theta**2)**(1/2) - eps_thg*sin_theta')
    Bd.append('c_phi*eps_grad - eps_at')
    Bd.append('delta_M*b_ice - xi_g/2 - ell_s**2*kappa_gmax/2')
    Bd.append('N_f*(L_x/h_m + 2)*(L_y/h_m + 2) - N_u')
    return E, Bd, nE


RESERVED = {'E', 'I', 'N', 'O', 'Q', 'S', 'beta', 'gamma', 'zeta', 'lambda', 'pi_', 'sqrt', 'exp', 'log'}


def check_result():
    from sympy.parsing.sympy_parser import parse_expr
    E, Bd, nE = build_result()
    allx = E + Bd
    s = '(' + ', '.join(allx) + ')'
    funcs = ['psi_s', 'phi', 'phi_t', 'rho_v', 'T', 'pore_mask', 'S_sh', 'tau_phi', 'tau_S041', 'lam_c', 's_bar', 'rho_vs', 'D_v',
             'sig_v', 'r_phi', 'ng_phi', 'ng_psi', 'phi_0', 'f_ice0']
    loc = {f: sp.Function(f) for f in funcs}
    loc.update({'Min': sp.Min, 'Max': sp.Max, 'Derivative': sp.Derivative, 'exp': sp.exp, 'log': sp.log, 'pi': sp.pi})
    expr = parse_expr(s, local_dict=loc, evaluate=False)
    names = set()
    for e in expr:
        names |= {str(a) for a in e.free_symbols}
    fn = set()
    for e in expr:
        fn |= {type(a).__name__ for a in e.atoms(sp.Function) if isinstance(a, sp.core.function.AppliedUndef)}
    print('RESULT: entries', len(expr), '(definitions/equations %d, bounds %d) ; symbols:' % (nE, len(Bd)), sorted(names))
    print('RESULT: functions', sorted(fn), '; reserved used', sorted(names & RESERVED))
    return s


if __name__ == '__main__':
    import sys
    fns = [check_s1, check_s2, check_s3, check_s4, check_s5, check_s6, check_s7, check_s8, check_s9, check_s10,
           check_s11, check_s12, check_s13, check_s14, check_s15, check_s16, check_result]
    for f in fns:
        f()
    if len(sys.argv) > 1:
        print(build_result())
