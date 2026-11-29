"""Checks for S057. Each check_sN tests one step at sample points. Run: python scratch/check.py"""
import json
import math
import numpy as np
import sympy as sp
from sympy import (Symbol, Function, Derivative, Max, Min, Abs, exp, log, sqrt, Rational, Integer)

x, y, z, t = sp.symbols('x y z t', real=True)
X = (x, y, z, t)
XS = (x, y, z)


def F(name, args=X):
    return Function(name)(*args)


def C(name):
    return Symbol(name, positive=True)


# ---------------------------------------------------------------- constants
PI = 3.141592653589793
k_B_v = 1.380649e-23
m_w_v = 2.9915e-26
rho_i_v = 919.0
gamma_iv_v = 0.109
TK0_v = 273.15            # massman_1998_f7c2-c011
T_lo_v = TK0_v - 80.0
T_hi_v = TK0_v
# Murphy Table C1 (claim murphy_2005_322a-c014): T [K], p_ice [Pa]
TAB_T = np.array([150.0, 180.0, 210.0, 240.0, 273.16])
TAB_P = np.array([6.106e-6, 0.0053975, 0.70202, 27.272, 611.657])
# Fourteau (fourteau_2021_70f7-c002, -c003), Massman exponent (massman_1998_f7c2-c006)
D_F_v, T_F_v, alpha_D_v = 2e-5, 258.0, 1.81
p0_v = pg_v = 101325.0
# value rule (S048/S049)
h_v = (lambda a, b, c: (-b + math.sqrt(b * b - 4 * a * c)) / (2 * a))(8e5 / 5 - 4, -2 * (90e-6 + 48e-6), -90e-6 * 48e-6)
W_v = h_v
xi_v = 0.7129 * h_v
ell_s_v = 3.89 * h_v
m_sh_v = ell_s_v / xi_v
a_k_v = 0.5539003
s_cap_v = 0.5
eps_v_v = 1e-3
delta_w_v = 1e-6


def murphy_fit():
    A = np.vstack([np.ones_like(TAB_T), 1.0 / TAB_T, np.log(TAB_T), TAB_T]).T
    b, *_ = np.linalg.lstsq(A, np.log(TAB_P), rcond=None)
    return b


B_FIT = murphy_fit()


def p_ice_n(T):
    b0, b1, b2, b3 = B_FIT
    return np.exp(b0 + b1 / T + b2 * np.log(T) + b3 * T)


def rho_vs_n(T):
    return m_w_v * p_ice_n(T) / (k_B_v * T)


def gamma_T_n(T):
    b0, b1, b2, b3 = B_FIT
    return -b1 / T**2 + (b2 - 1.0) / T + b3


def D_v_n(T):
    return D_F_v * (p0_v / pg_v) * (T / T_F_v) ** alpha_D_v


def d0_n(T):
    return gamma_iv_v * m_w_v / (rho_i_v * k_B_v * T)


def beta_n(T, a):
    return math.sqrt(2 * PI * m_w_v / (k_B_v * T)) / a


def lam_n(T):
    return math.sqrt(2) * W_v / (6 * d0_n(T))


def tau41_n(T, a):
    return W_v**2 / (rho_vs_n(T) * d0_n(T)) * (rho_i_v * beta_n(T, a)
                                                + a_k_v * (rho_i_v - rho_vs_n(T)) * W_v / D_v_n(T))


def Q_n(s):
    return 1 + 1.9582 * s**2 - 7.5986 * s**4 + 24.7965 * s**6 - 34.8477 * s**8


def Ui_n(T, a, ell_p=10e-6):
    dTp = 1.0 * ell_p / 90e-6
    lk = beta_n(T, a) * D_v_n(T)
    return gamma_T_n(T) * dTp / 2 * lk / (lk + ell_p)


# ---------------------------------------------------------------- symbols
T_K, s_K, p_K, b_K = sp.symbols('T_K s_K p_K b_K', positive=True)
names_c = ("b_0 b_1 b_2 b_3 p_u T_u D_F T_F alpha_D p_0 p_g gamma_iv m_w rho_i k_B alpha_c W a_k a_at "
           "s_cap eps_v eps_grad m_sh ell_s xi_g delta_w cos_theta sin_theta k_i k_a k_r C_g rho_r c_r c_i "
           "L_sub T_0 M_a c_a N_A T_K0 T_hi eps_chi R_min U_imax eps_q ell_T J_k G_g c_W h_m m_ra b_min "
           "eps_leak eps_c ell_c chi_c eps_th C_Y c_xi eps_kg kappa_gmax h_vox A_st b_st eps_s delta_g "
           "delta_max N_f L_x L_y N_u eps_at eps_M ell_ic").split()
S = {n: C(n) for n in names_c}
S['b_1'] = Symbol('b_1', real=True)   # negative
S['b_3'] = Symbol('b_3', real=True)   # negative
S['cos_theta'] = Symbol('cos_theta', real=True)
g = S.__getitem__

# point functions
p_ice, rho_vs, D_v, d_0, beta_sub, lam_c, tau_S041, Q_tw, S_sh, D_sl, G_lk = [
    Function(n) for n in "p_ice rho_vs D_v d_0 beta_sub lam_c tau_S041 Q_tw S_sh D_sl G_lk".split()]

DEF_POINT = {
    'p_ice': (T_K, g('p_u') * exp(sp.Float(f"{B_FIT[0]:.7f}") + sp.Float(f"{B_FIT[1]:.4f}") * g('T_u') / T_K
                                  + sp.Float(f"{B_FIT[2]:.6f}") * log(T_K / g('T_u'))
                                  + sp.Float(f"{B_FIT[3]:.9f}") * T_K / g('T_u'))),
    'rho_vs': (T_K, g('m_w') * p_ice(T_K) / (g('k_B') * T_K)),
    'D_v': (T_K, g('D_F') * (g('p_0') / g('p_g')) * (T_K / g('T_F')) ** g('alpha_D')),
    'd_0': (T_K, g('gamma_iv') * g('m_w') / (g('rho_i') * g('k_B') * T_K)),
    'beta_sub': (T_K, sqrt(2 * sp.Float(PI) * g('m_w') / (g('k_B') * T_K)) / g('alpha_c')),
    'lam_c': (T_K, sqrt(2) * g('W') / (6 * d_0(T_K))),
    'tau_S041': (T_K, g('W')**2 * (g('rho_i') * beta_sub(T_K) + g('a_k') * (g('rho_i') - rho_vs(T_K)) * g('W') / D_v(T_K))
                 / (rho_vs(T_K) * d_0(T_K))),
    'Q_tw': (s_K, 1 + sp.Float('1.9582') * s_K**2 - sp.Float('7.5986') * s_K**4 + sp.Float('24.7965') * s_K**6
             - sp.Float('34.8477') * s_K**8),
    'S_sh': (p_K, (2 * Min(Max(p_K, 0), Rational(1, 2))) ** g('m_sh') / 2
             - (2 - 2 * Max(Min(p_K, 1), Rational(1, 2))) ** g('m_sh') / 2 + Rational(1, 2)),
    'D_sl': (b_K, b_K / 2 - g('ell_s') * log(exp(b_K / (2 * g('ell_s'))) / 2 + sqrt(exp(b_K / g('ell_s')) / 4 - 1))),
    'G_lk': (b_K, b_K / (g('xi_g') * g('m_sh')) * 2 ** (g('m_sh') - 1) * exp(-b_K / (2 * g('xi_g')))
             * sqrt(g('m_sh') / (2 * sp.Float(PI)))),
}

# fields
psi_s, phi, phi_t, rho_v, T = [F(n) for n in "psi_s phi phi_t rho_v T".split()]
pore_mask = F('pore_mask', XS)
f_ice0 = F('f_ice0', XS)
phi_0 = F('phi_0', XS)
TT = T


def grad(f):
    return [Derivative(f, v) for v in (x, y, z)]


def div(vec):
    return sum(Derivative(c, v) for c, v in zip(vec, (x, y, z)))


# field intermediates (functions of x,y,z,t)
IN = ["psi_w", "w_wt", "U_v", "s_bar", "tau_phi", "r_phi", "G_lim", "sigma_v", "q_phi", "g_psi",
      "A_psi", "J_at", "D_g", "J_x", "J_y", "J_z", "k_v", "C_v", "F_wet", "F_tilt"]
I = {n: F(n) for n in IN}
DEF_FIELD = {
    'psi_w': S_sh(psi_s),
    'w_wt': g('delta_w') + (1 - g('delta_w')) * I['psi_w'],
    'U_v': rho_v / rho_vs(TT) - 1,
    's_bar': Min(Max(lam_c(TT) * I['U_v'], -g('s_cap')), g('s_cap')),
    'tau_phi': tau_S041(TT) / Q_tw(I['s_bar']),
    'r_phi': Max(phi_t, 0),
    'G_lim': Max(0, g('eps_v') * rho_vs(TT) / rho_v - 1) * I['r_phi'],
    'sigma_v': Min(1, rho_v / (g('eps_v') * rho_vs(TT))),
    'q_phi': 1 / sqrt(sum(d**2 for d in grad(phi)) + g('eps_grad')**2),
    'g_psi': sum(d**2 for d in grad(I['psi_w'])),
    'A_psi': I['g_psi'] / sqrt(I['g_psi'] + g('eps_grad')**2),
    'J_at': I['sigma_v'] * g('a_at') * g('W') * (g('rho_i') - rho_v) * phi_t * I['q_phi'],
    'D_g': D_v(TT) * (1 - phi) / TT,
    'J_x': -I['D_g'] * Derivative(TT * rho_v, x) + I['J_at'] * Derivative(phi, x),
    'J_y': -I['D_g'] * Derivative(TT * rho_v, y) + I['J_at'] * Derivative(phi, y),
    'J_z': -I['D_g'] * Derivative(TT * rho_v, z) + I['J_at'] * Derivative(phi, z),
    'k_v': I['w_wt'] * phi * g('k_i') + I['w_wt'] * (1 - phi) * g('k_a') + (1 - I['w_wt']) * g('k_r'),
    'C_v': I['w_wt'] * phi * g('rho_i') * g('c_i') + I['w_wt'] * (1 - phi) * g('C_g') + (1 - I['w_wt']) * g('rho_r') * g('c_r'),
    'F_wet': sqrt(2) * g('W') * g('cos_theta') * phi * (1 - phi) * I['A_psi'],
    'F_tilt': I['psi_w'] * lam_c(TT) * 30 * phi**2 * (1 - phi)**2 * I['U_v'],
}
Jv = [I['J_x'], I['J_y'], I['J_z']]
psi_w, w_wt = I['psi_w'], I['w_wt']

R_psis = psi_s - pore_mask - div([g('ell_s')**2 * d for d in grad(psi_s)])
R_phit = phi_t - Derivative(phi, t)
R_phi = (w_wt * I['tau_phi'] * (phi_t + I['G_lim']) - div([psi_w * g('W')**2 * d for d in grad(phi)])
         + psi_w * 2 * phi * (1 - phi) * (1 - 2 * phi) - I['F_tilt'] - I['F_wet'])
R_m = -Derivative(w_wt * (g('rho_i') * phi + (1 - phi) * rho_v), t) - div([psi_w * j for j in Jv])
R_e = (-Derivative(I['C_v'] * (TT - g('T_0')) + g('L_sub') * w_wt * (1 - phi) * rho_v, t)
       - div([-I['k_v'] * dT + g('L_sub') * psi_w * j for dT, j in zip(grad(TT), Jv)]))
R_init = phi_0 - Min(1, f_ice0 / Function('w_wt')(x, y, z, 0))


def point_res(name):
    a, e = DEF_POINT[name]
    return Function(name)(a) - e


def field_res(name):
    return I[name] - DEF_FIELD[name]


COEF = [point_res(n) for n in DEF_POINT] + [
    g('m_sh') - g('ell_s') / g('xi_g'), g('a_at') - sqrt(2) / 2, g('a_k') - sp.Float('0.5539003'),
    g('C_g') - g('p_g') * g('M_a') * g('c_a') / (g('N_A') * g('k_B') * g('T_0')),
]
FIELD_DEF = [field_res(n) for n in IN]
MAIN = [R_psis, R_phit, R_phi, R_m, R_e, R_init]
BOUNDS = [
    g('W') - sqrt(g('eps_chi')) * g('R_min'),
    g('W') - 6 * g('s_cap') * d_0(g('T_hi')) / (sqrt(2) * g('U_imax')),
    g('W') - g('eps_q') * g('ell_T') / (2 * g('J_k') * (1 - g('k_a') / g('k_i'))),
    g('W') - g('eps_q') * g('ell_T') / (2 * g('G_g')),
    g('c_W') * g('h_m') - g('W'),
    g('xi_g') - g('eps_q') * g('ell_T') / (2 * g('m_ra')),
    G_lk(g('b_min')) - g('eps_leak'),
    g('xi_g') * Abs(g('cos_theta')) - (g('eps_c') * g('ell_c') * g('sin_theta') - sp.Float('0.4901291') * g('W')),
    sp.Float('0.2235172') * g('cos_theta')**2 * g('W')**2 * g('chi_c') / (g('eps_th') * g('sin_theta')) - g('xi_g'),
    g('xi_g') - g('eps_th') * g('sin_theta') * g('ell_c') / g('C_Y'),
    g('c_xi') * g('h_m') - g('xi_g'),
    g('xi_g') - g('eps_kg') / g('kappa_gmax'),
    g('xi_g') - g('ell_s'),
    g('h_vox') * (g('A_st') / g('eps_s')) ** (1 / g('b_st')) - g('ell_s'),
    g('ell_s') - sqrt(2 * g('delta_g') / g('kappa_gmax')),
    D_sl(g('b_min')) - g('delta_g'),
    g('delta_w') - g('delta_max'),
    g('N_f') * (g('L_x') / g('h_m') + 2) * (g('L_y') / g('h_m') + 2) - g('N_u'),
    g('eps_grad') - 2 * g('eps_at') / (sp.Float(PI) * g('W')),
    2 * g('xi_g') * g('eps_grad') * Abs(g('cos_theta')) - g('eps_th') * g('sin_theta'),
    g('xi_g') - 2 * g('eps_M') * g('ell_ic') / (1 - g('delta_w')),
]
RESULT = tuple(COEF + FIELD_DEF + MAIN + BOUNDS)


def expand_fields(expr):
    for _ in range(6):
        for n in IN:
            expr = expr.replace(Function(n), lambda *a, n=n: DEF_FIELD[n] if a == X else DEF_FIELD[n].subs(t, a[3]))
    return expr


def expand_all(expr, numeric_point=None):
    """Replace field intermediates and point functions by their definitions."""
    for _ in range(6):
        for n in IN:
            expr = expr.replace(Function(n), lambda *a, n=n: DEF_FIELD[n] if a == X else DEF_FIELD[n].subs(t, a[3]))
    for _ in range(4):
        for n, (arg, e) in DEF_POINT.items():
            expr = expr.replace(Function(n), lambda a, arg=arg, e=e: e.subs(arg, a))
    return expr


# ================================================================== checks
def check_s1():
    b = B_FIT
    rel = p_ice_n(TAB_T) / TAB_P - 1
    vals = {Tv: rho_vs_n(Tv) for Tv in (T_lo_v, 233.15, T_hi_v)}
    # diagnostic only: Murphy Eq. (7) coefficients of claim c001 (quote check failed, not cited)
    m7 = lambda T: np.exp(9.550426 - 5723.265 / T + 3.53068 * np.log(T) - 0.00728332 * T)
    dev = max(abs(p_ice_n(T) / m7(T) - 1) for T in np.linspace(T_lo_v, T_hi_v, 81))
    print(f"S1: LSQ fit of ln p = b0 + b1/T + b2 ln T + b3 T to Table C1 (5 rows): b0={b[0]:.7f} b1={b[1]:.4f} "
          f"b2={b[2]:.6f} b3={b[3]:.9f} ; rel. residuals at 150,180,210,240,273.16 K = "
          + ", ".join(f"{r:+.1e}" for r in rel)
          + " ; rho_vs(193.15, 233.15, 273.15 K) = " + ", ".join(f"{v:.4e}" for v in vals.values())
          + f" kg/m3 ; diagnostic max |fit/Eq7 - 1| on [193.15, 273.15] K = {dev:.1e}")


def check_s2():
    D = {Tv: D_v_n(Tv) for Tv in (T_lo_v, 233.15, T_F_v, T_hi_v)}
    mass = lambda T: 0.2178e-4 * (T / TK0_v) ** 1.81
    diff = D_F_v / mass(T_F_v) - 1
    span = [D_v_n(Tv) / mass(Tv) - 1 for Tv in (T_lo_v, T_hi_v)]
    print("S2: D_v(193.15, 233.15, 258, 273.15 K) = " + ", ".join(f"{v:.4e}" for v in D.values())
          + f" m2/s ; D_v(T_F) = D_F exactly: {abs(D_v_n(T_F_v) - D_F_v) < 1e-20} ; Massman-form diagnostic: "
          f"D_F / Massman(258 K) - 1 = {diff:+.4f} (same at every T: {span[0]:+.4f}, {span[1]:+.4f})")


def check_s3():
    print(f"S3: T_lo = T_K0 - 80 = {T_lo_v:.2f} K ; T_hi = T_K0 = {T_hi_v:.2f} K ; "
          f"T_hi - T_m(parameters, 0 C) = {T_hi_v - (0.0 + TK0_v):.2f} K")


def check_s4():
    out = []
    for Tv in (T_lo_v, 233.15, T_hi_v):
        for a in (1e-4, 1e-3, 1.0):
            out.append(f"T={Tv:.2f},a={a:g}: d0={d0_n(Tv):.4e} beta={beta_n(Tv, a):.3e} lam={lam_n(Tv):.2f} "
                       f"tau41={tau41_n(Tv, a):.3e}s")
    # symbolic: lam_c from d_0 equals S041 form sqrt2 W rho_i k_B T/(6 gamma m_w)
    e = expand_all(lam_c(T_K)) - sqrt(2) * g('W') * g('rho_i') * g('k_B') * T_K / (6 * g('gamma_iv') * g('m_w'))
    print("S4: lam_c - S041 form = " + str(sp.simplify(e)) + " ; " + " | ".join(out))


def check_s5():
    ss = np.linspace(-0.5, 0.5, 2001)
    qmin = Q_n(ss).min()
    out = []
    for Tv in (T_lo_v, T_hi_v):
        for a in (1e-4, 1e-3, 1.0):
            U0 = 0.0
            out.append(f"T={Tv:.2f},a={a:g}: tau(U=0)/tau41={1 / Q_n(0.0):.6f} tau(U=-1)={tau41_n(Tv, a) / Q_n(min(max(-lam_n(Tv), -0.5), 0.5)):.3e}s")
    print(f"S5: min Q on [-0.5,0.5] = {qmin:.6f} ; " + " | ".join(out))


def check_s6():
    ok = True
    rows = []
    for rv in (0.0 + 1e-30, 5e-4, 1e-3, 2e-3, 1.0):
        for pt in (-1.0, 0.0, 1.0):
            rphi = max(pt, 0.0)
            G = max(0.0, 1e-3 * 1.0 / rv - 1) * rphi
            sig = min(1.0, rv / (1e-3 * 1.0))
            if rv >= 1e-3 and (G != 0 or sig != 1):
                ok = False
            if pt <= 0 and G != 0:
                ok = False
            rows.append((rv, pt, G, sig))
    # phi_t + G_lim = phi_t * eps_v rho_vs / rho_v for growth with rho_v < eps_v rho_vs
    pt, rv = sp.symbols('pt rv', positive=True)
    e = sp.simplify(pt + (g('eps_v') * 1 / rv - 1) * pt - pt * g('eps_v') / rv)
    print(f"S6: G_lim = 0 and sigma_v = 1 whenever rho_v >= eps_v rho_vs, and G_lim = 0 whenever phi_t <= 0: {ok} ; "
          f"growth branch phi_t + G_lim - phi_t eps_v rho_vs/rho_v = {e} ; sample (rho_v/rho_vs, phi_t, G, sigma): "
          + ", ".join(f"({r:.0e},{p:+.0f},{G:.2e},{s_:.2e})" for r, p, G, s_ in rows[3:9]))


def S_num(p, m):
    a = min(max(p, 0.0), 0.5)
    b = max(min(p, 1.0), 0.5)
    return 0.5 * (2 * a) ** m - 0.5 * (2 - 2 * b) ** m + 0.5


def check_s7():
    d = np.linspace(-6, 6, 241) * ell_s_v
    ps = np.where(d < 0, 0.5 * np.exp(d / ell_s_v), 1 - 0.5 * np.exp(-d / ell_s_v))
    psi = np.array([S_num(p, m_sh_v) for p in ps])
    prof = np.where(d < 0, 0.5 * np.exp(d / xi_v), 1 - 0.5 * np.exp(-d / xi_v))
    clamp = all(0 <= S_num(p, m) <= 1 for p in (-0.3, 0, 0.2, 0.5, 0.9, 1, 1.4) for m in (1, m_sh_v, 10))
    w = delta_w_v + (1 - delta_w_v) * psi
    print(f"S7: m_sh = ell_s/xi_g = {m_sh_v:.4f} ; flat wall S_sh(psi_s) - xi_g profile max = {abs(psi - prof).max():.1e} ; "
          f"clamped range in [0,1]: {clamp} ; w in [delta_w, 1]: {w.min() >= delta_w_v and w.max() <= 1}")


def E_at(e):
    p = np.linspace(0, 1, 400001)
    gg = math.sqrt(2) * p * (1 - p)
    f = 1 - gg / np.sqrt(gg**2 + e**2)
    return np.trapezoid(f, p)


def check_s8():
    # (i) the regularized normal and wall weight vanish at zero gradient and tend to the exact forms as eps -> 0
    gx, gy, gz, ee = sp.symbols('gx gy gz ee', positive=True)
    gn = sqrt(gx**2 + gy**2 + gz**2)
    lim1 = sp.limit(gx / sqrt(gn**2 + ee**2), ee, 0) - gx / gn
    lim2 = sp.limit(gn**2 / sqrt(gn**2 + ee**2), ee, 0) - gn
    # (ii) anti-trapping integrated error vs sqrt2 eps W
    rows = [(e, E_at(e), math.sqrt(2) * e) for e in (1e-3, 1e-2, 3e-2, 1e-1, 3e-1)]
    ok = all(E <= b for e, E, b in rows)
    grid = np.logspace(-4, 1, 61)
    ratio = np.array([E_at(e) / e for e in grid])
    print(f"   sup E_at/(eps W) on [1e-4, 10] = {ratio.max():.4f} at eps W = {grid[ratio.argmax()]:.3g} ; "
          f"<= pi/2 = {math.pi / 2:.4f}: {ratio.max() <= math.pi / 2} ; E_at/(eps W) at 1e-4 = {ratio[0]:.4f}")
    # (iii) wall weight: exact integral on the flat-wall profile
    xi, eps, d = sp.symbols('xi eps d', positive=True)
    gw = sp.exp(-d / xi) / (2 * xi)
    Ew_side = sp.integrate(gw - gw**2 / sp.sqrt(gw**2 + eps**2), (d, 0, sp.oo))
    Ew = sp.simplify(2 * Ew_side)
    closed = 2 * xi * (1 / (2 * xi) + eps - sp.sqrt(1 / (4 * xi**2) + eps**2))
    diff = [float((Ew - closed).subs({xi: 1.0, eps: ev})) for ev in (0.01, 0.3, 2.0)]
    lead = sp.series(closed.subs(eps, sp.Symbol('u') / xi), sp.Symbol('u'), 0, 2).removeO()
    print(f"S8: eps->0 limits: normal {sp.simplify(lim1)}, wall weight {sp.simplify(lim2)} ; "
          "E_at(eps W) vs sqrt2 eps W: " + ", ".join(f"{e:g}: {E:.3e}<={b:.3e}" for e, E, b in rows)
          + f" (all <=: {ok}) ; E_psi - 2 xi (g_m + eps - sqrt(g_m^2 + eps^2)) = {[f'{v:.1e}' for v in diff]} ; "
          f"leading term {sp.simplify(lead)} (u = eps xi)")


def check_s9():
    d, xi, dw = sp.symbols('d xi delta_w', positive=True)
    one_minus_w = (1 - dw) * sp.exp(-d / xi) / 2
    deficit = sp.integrate(one_minus_w, (d, 0, sp.oo))
    # numerical: ice slab of thickness ell on a flat wall, f = H(d) H(ell - d), w from the S7 profile
    for ell in (2e-6, 5e-6, 10e-6):
        dd = np.linspace(-10 * xi_v, ell + 10 * xi_v, 400001)
        psi = np.where(dd < 0, 0.5 * np.exp(dd / xi_v), 1 - 0.5 * np.exp(-dd / xi_v))
        w = delta_w_v + (1 - delta_w_v) * psi
        f = ((dd >= 0) & (dd <= ell)).astype(float)
        phi0 = np.minimum(1.0, f / w)
        lost = np.trapezoid(f - w * phi0, dd)
        print(f"   ell_ic={ell * 1e6:.0f}um: relative mass error {lost / ell:.4e} vs (1-delta_w) xi_g/(2 ell) = "
              f"{(1 - delta_w_v) * xi_v / (2 * ell):.4e} ; phi0 in [0,1]: {phi0.min() >= 0 and phi0.max() <= 1}")
    print(f"S9: per unit contact area deficit = {sp.simplify(deficit)} ; xi_g bound at eps_M=0.01: "
          f"ell_ic=5um -> {2 * 0.01 * 5e-6 * 1e6:.3f} um, 10um -> {2 * 0.01 * 10e-6 * 1e6:.3f} um (value rule {xi_v * 1e6:.4f} um)")


def check_s10():
    """Field equations: with eps_grad -> 0 they equal the S050 residuals at sample points."""
    s050 = json.load(open("inputs/S050_answer.json"))["result_expr"]
    Tk, rv, pt, ps = sp.symbols('Tk rv pt ps', real=True)
    num = {'W': 0.7, 'rho_i': 3.0, 'eps_v': 0.4, 'delta_w': 0.01, 'cos_theta': 0.3, 'a_at': math.sqrt(0.5),
           'k_i': 2.0, 'k_a': 0.1, 'k_r': 1.5, 'C_g': 1.2, 'c_i': 1.1, 'rho_r': 2.5, 'c_r': 0.9, 'L_sub': 1.7,
           'T_0': 1.9, 's_cap': 0.5, 'm_sh': 2.0}
    rvs = lambda T_: 0.5 + 0.1 * T_
    Dvf = lambda T_: 0.3 + 0.05 * T_
    lamf = lambda T_: 0.8 + 0.1 * T_
    t41 = lambda T_: 1.3 + 0.2 * T_
    Sm = lambda p: DEF_POINT['S_sh'][1].subs({p_K: p, g('m_sh'): num['m_sh']})
    fields = {psi_s: 0.5 + 0.3 * sp.sin(x + y - z), phi: 0.5 + 0.3 * sp.sin(x - 2 * y + z + t),
              phi_t: 0.4 * sp.cos(2 * x + y + t) - 0.05, rho_v: 0.3 + 0.25 * sp.cos(x + z - t), T: 2 + 0.1 * sp.sin(x + y + z + t)}
    # S050 side
    ns050 = {'S_sh': sp.Lambda(ps, Sm(ps)), 'rho_vs': sp.Lambda(Tk, rvs(Tk)), 'D_v': sp.Lambda(Tk, Dvf(Tk)),
             'lam_c': sp.Lambda(Tk, lamf(Tk)), 'tau_S041': sp.Lambda(Tk, t41(Tk)),
             'tau_phi': sp.Lambda((Tk, rv), t41(Tk) / DEF_POINT['Q_tw'][1].subs(s_K, Min(Max(lamf(Tk) * (rv / rvs(Tk) - 1), -0.5), 0.5))),
             'G_lim': sp.Lambda((pt, rv, Tk), Max(0, num['eps_v'] * rvs(Tk) / rv - 1) * Max(pt, 0)),
             'sigma_v': sp.Lambda((rv, Tk), Min(1, rv / (num['eps_v'] * rvs(Tk))))}
    loc = dict(ns050)
    for n in ("psi_s", "phi", "phi_t", "rho_v", "T", "pore_mask"):
        loc[n] = Function(n)
    for n, v in num.items():
        loc[n] = sp.Float(v)
    loc.update({'x': x, 'y': y, 'z': z, 't': t, 'Derivative': Derivative, 'Max': Max, 'Min': Min})
    old = sp.parse_expr(s050, local_dict=loc)
    # mine
    mine = [R_phi, R_m, R_e]
    sub_num = {g(k): v for k, v in num.items()}
    pts = [(0.3, -0.2, 0.5, 0.1), (1.1, 0.4, -0.7, 0.3), (-0.6, 0.9, 0.2, 0.7)]
    res = []
    for k, (mexpr, oexpr) in enumerate(zip(mine, (old[2], old[3], old[4]))):
        me = expand_fields(mexpr)
        me = me.replace(Q_tw, lambda a: DEF_POINT['Q_tw'][1].subs(s_K, a))
        me = me.replace(rho_vs, lambda a: rvs(a)).replace(D_v, lambda a: Dvf(a)).replace(lam_c, lambda a: lamf(a)) \
            .replace(tau_S041, lambda a: t41(a)).replace(S_sh, lambda a: Sm(a))
        me = me.subs(sub_num).subs(g('eps_grad'), 0)
        me = me.subs(fields).doit()
        oe = oexpr.subs(fields).doit()
        for p in pts:
            sb = dict(zip(X, p))
            res.append(float(sp.N(me.subs(sb) - oe.subs(sb))))
    print("S10: (mine at eps_grad = 0) - S050 for R_phi, R_m, R_e at 3 points: " + ", ".join(f"{r:.1e}" for r in res))


def check_s11():
    # periodic 1D sample with eps_grad > 0: integral of the divergence of the physical fluxes vanishes
    N = 4096
    L = 2 * math.pi
    xs = np.linspace(0, L, N, endpoint=False)
    dx = L / N
    k = np.fft.fftfreq(N, d=dx) * 2 * math.pi
    ddx = lambda f: np.real(np.fft.ifft(1j * k * np.fft.fft(f)))
    phi_ = 0.5 + 0.45 * np.tanh(3 * np.sin(xs))
    psi_ = 0.5 + 0.5 * np.tanh(4 * np.cos(xs))
    rv_ = 1e-6 * (1 + 0.3 * np.sin(2 * xs))
    T_ = 200 + 0.2 * np.cos(xs)
    pt_ = 1e-5 * np.cos(3 * xs)
    gp = ddx(phi_)
    q = 1 / np.sqrt(gp**2 + (1e3)**2)
    sig = np.minimum(1, rv_ / (1e-3 * 6e-7))
    J = -D_v_n(T_) * (1 - phi_) / T_ * ddx(T_ * rv_) + sig * 0.7071 * 1.6e-7 * (919 - rv_) * pt_ * q * gp
    w = 1e-6 + (1 - 1e-6) * psi_
    k_ = w * phi_ * 2.29 + w * (1 - phi_) * 0.02 + (1 - w) * 1.7
    FE = -k_ * ddx(T_) + 2.83e6 * psi_ * J
    print(f"S11: periodic sample with eps_grad = 1e3 1/m: sum d_x(psi J) dx = {np.sum(ddx(psi_ * J)) * dx:.2e} "
          f"(scale {np.abs(psi_ * J).max():.1e}) ; sum d_x F_E dx = {np.sum(ddx(FE)) * dx:.2e} (scale {np.abs(FE).max():.1e})")


def check_s12():
    # bounds: at rho_v = 0, sigma_v = 0 so J_at = 0 for any eps_grad; at phi in {0,1} with grad phi = 0 the
    # reaction, tilt and wetting terms vanish
    p = Symbol('p')
    reac = 2 * p * (1 - p) * (1 - 2 * p)
    tilt = 30 * p**2 * (1 - p)**2
    wet = p * (1 - p)
    v = [(e.subs(p, 0), e.subs(p, 1)) for e in (reac, tilt, wet)]
    sig0 = DEF_FIELD['sigma_v'].subs(rho_v, 0)
    jat0 = DEF_FIELD['J_at'].subs(I['sigma_v'], sig0)
    tau_pos = min(tau41_n(Tv, a) / Q_n(s) for Tv in (T_lo_v, T_hi_v) for a in (1e-4, 1.0) for s in np.linspace(-.5, .5, 11)) > 0
    print(f"S12: reaction/tilt/wetting at phi=0,1: {v} ; sigma_v(rho_v=0) = {sig0} ; J_at(rho_v=0) = {jat0} ; tau_phi > 0: {tau_pos}")


# ---------------- units
kg, m_, s_, K_ = sp.symbols('kg m s K', positive=True)
J_ = kg * m_**2 / s_**2
U = {
    'b_0': 1, 'b_1': K_, 'b_2': 1, 'b_3': 1 / K_, 'p_u': J_ / m_**3, 'T_u': K_, 'D_F': m_**2 / s_, 'T_F': K_, 'alpha_D': 1,
    'p_0': J_ / m_**3, 'p_g': J_ / m_**3, 'gamma_iv': J_ / m_**2, 'm_w': kg, 'rho_i': kg / m_**3, 'k_B': J_ / K_,
    'alpha_c': 1, 'W': m_, 'a_k': 1, 'a_at': 1, 's_cap': 1, 'eps_v': 1, 'eps_grad': 1 / m_, 'm_sh': 1, 'ell_s': m_,
    'xi_g': m_, 'delta_w': 1, 'cos_theta': 1, 'sin_theta': 1, 'k_i': J_ / (s_ * m_ * K_), 'k_a': J_ / (s_ * m_ * K_),
    'k_r': J_ / (s_ * m_ * K_), 'C_g': J_ / (m_**3 * K_), 'rho_r': kg / m_**3, 'c_r': J_ / (kg * K_), 'c_i': J_ / (kg * K_),
    'L_sub': J_ / kg, 'T_0': K_, 'M_a': kg, 'c_a': J_ / (kg * K_), 'N_A': 1, 'T_K0': K_, 'T_hi': K_, 'eps_chi': 1,
    'R_min': m_, 'U_imax': 1, 'eps_q': 1, 'ell_T': m_, 'J_k': 1, 'G_g': 1, 'c_W': 1, 'h_m': m_, 'm_ra': 1, 'b_min': m_,
    'eps_leak': 1, 'eps_c': 1, 'ell_c': m_, 'chi_c': 1 / m_, 'eps_th': 1, 'C_Y': 1, 'c_xi': 1, 'eps_kg': 1,
    'kappa_gmax': 1 / m_, 'h_vox': m_, 'A_st': 1, 'b_st': 1, 'eps_s': 1, 'delta_g': m_, 'delta_max': 1, 'N_f': 1,
    'L_x': m_, 'L_y': m_, 'N_u': 1, 'eps_at': 1, 'eps_M': 1, 'ell_ic': m_,
    'T_K': K_, 's_K': 1, 'p_K': 1, 'b_K': m_, 'x': m_, 'y': m_, 'z': m_, 't': s_,
}
# M_a in kg/mol and N_A in 1/mol: mol cancels in M_a/N_A, so both are given mol^0 here
UF = {'p_ice': J_ / m_**3, 'rho_vs': kg / m_**3, 'D_v': m_**2 / s_, 'd_0': m_, 'beta_sub': s_ / m_, 'lam_c': 1,
      'tau_S041': s_, 'Q_tw': 1, 'S_sh': 1, 'D_sl': m_, 'G_lk': 1,
      'psi_s': 1, 'phi': 1, 'phi_t': 1 / s_, 'rho_v': kg / m_**3, 'T': K_, 'pore_mask': 1, 'f_ice0': 1, 'phi_0': 1,
      'psi_w': 1, 'w_wt': 1, 'U_v': 1, 's_bar': 1, 'tau_phi': s_, 'r_phi': 1 / s_, 'G_lim': 1 / s_, 'sigma_v': 1,
      'g_phi': 1 / m_**2, 'q_phi': m_, 'g_psi': 1 / m_**2, 'A_psi': 1 / m_, 'J_at': kg / (m_**2 * s_) * m_,
      'D_g': m_**2 / (s_ * K_), 'J_x': kg / (m_**2 * s_), 'J_y': kg / (m_**2 * s_), 'J_z': kg / (m_**2 * s_),
      'k_v': J_ / (s_ * m_ * K_), 'C_v': J_ / (m_**3 * K_), 'F_wet': 1, 'F_tilt': 1}


class UnitError(Exception):
    pass


def same(a, b):
    r = sp.simplify(sp.powsimp(sp.sympify(a) / sp.sympify(b), force=True))
    return r.free_symbols.isdisjoint({kg, m_, s_, K_})


def units(e):
    if e.is_Number:
        return Integer(1)
    if e.is_Symbol:
        return U[e.name]
    if isinstance(e, Derivative):
        u = units(e.expr)
        for v, n in e.variable_count:
            u = u / U[v.name] ** n
        return u
    if isinstance(e, sp.Add):
        us = [units(a) for a in e.args]
        for u in us[1:]:
            if not same(u, us[0]):
                raise UnitError(f"Add mismatch {us[0]} vs {u} in {str(e)[:120]}")
        return us[0]
    if isinstance(e, sp.Mul):
        u = Integer(1)
        for a in e.args:
            u = u * units(a)
        return sp.powsimp(u, force=True)
    if isinstance(e, sp.Pow):
        ub = units(e.base)
        ue = units(e.exp)
        if not same(ue, 1):
            raise UnitError("dimensioned exponent")
        if ub != 1 and not e.exp.is_Number:
            raise UnitError(f"symbolic power of dimensioned base {e}")
        return sp.powsimp(ub ** e.exp, force=True)
    if isinstance(e, (sp.exp, sp.log)):
        if not same(units(e.args[0]), 1):
            raise UnitError(f"non-dimensionless argument in {e.func}: {units(e.args[0])}")
        return Integer(1)
    if isinstance(e, (Max, Min)):
        us = [units(a) for a in e.args if not (a.is_Number and a == 0)]
        for u in us[1:]:
            if not same(u, us[0]):
                raise UnitError(f"Max/Min mismatch {us}")
        return us[0]
    if isinstance(e, Abs):
        return units(e.args[0])
    if isinstance(e, sp.core.function.AppliedUndef):
        return UF[e.func.__name__]
    raise UnitError(f"unknown node {type(e)}")


def check_s13():
    out = []
    ok = True
    for i, r in enumerate(RESULT):
        try:
            u = units(r)
            out.append(str(u))
        except UnitError as err:
            ok = False
            out.append("FAIL " + str(err))
    labels = ["R_psis", "R_phit", "R_phi", "R_m", "R_e", "R_init"]
    n0 = len(COEF) + len(FIELD_DEF)
    for i, o in enumerate(out):
        if o.startswith("FAIL"):
            print("   entry", i + 1, o)
    print(f"S13: every term of every entry has consistent units: {ok} ; main residual units: "
          + ", ".join(f"{l}=[{out[n0 + j]}]" for j, l in enumerate(labels))
          + f" ; bound entries: " + ", ".join(out[n0 + 6:]))


def check_s14():
    rows = []
    smax = (0, None)
    for Tv in (T_lo_v, 233.15, T_hi_v):
        for a in (1e-4, 1e-3, 1.0):
            Ui = Ui_n(Tv, a)
            s = lam_n(Tv) * Ui
            tau = tau41_n(Tv, a) / Q_n(min(s, 0.5))
            if s > smax[0]:
                smax = (s, (Tv, a))
            rows.append(f"T={Tv:.2f},a={a:g}: gT={gamma_T_n(Tv):.4f} lk={beta_n(Tv, a) * D_v_n(Tv):.3e} Ui={Ui:.3e} s={s:.4f} tau={tau:.3e}")
    print("S14: " + " | ".join(rows) + f" ; largest s = {smax[0]:.4f} at T, alpha_c = {smax[1]} (cap 0.5)")


def bound_values(Tv, a, th_deg):
    th = math.radians(th_deg)
    Ui = Ui_n(Tv, a)
    v = dict(W=W_v, xi_g=xi_v, ell_s=ell_s_v, m_sh=m_sh_v, h_m=h_v, eps_chi=0.04, R_min=2.5e-6, s_cap=0.5, T_hi=Tv,
             U_imax=Ui, eps_q=0.05, ell_T=25e-6, J_k=math.log(2.29 / 0.02) / math.sqrt(2), G_g=3.3612, k_a=0.02, k_i=2.29,
             c_W=1.0, m_ra=3.7532, b_min=5e-6, eps_leak=0.01, eps_c=0.1, ell_c=7e-6, sin_theta=math.sin(th),
             cos_theta=math.cos(th), chi_c=2e5, eps_th=math.radians(2), C_Y=0.5848, c_xi=0.7129, eps_kg=0.05,
             kappa_gmax=1 / 2.5e-6, h_vox=0.0, A_st=0.5054, b_st=0.6801, eps_s=math.radians(2), delta_g=h_v / 2,
             delta_w=1e-6, delta_max=1e-5, N_f=5, L_x=90e-6, L_y=48e-6, N_u=8e5, eps_at=0.01, eps_grad=1e3,
             eps_M=0.01, ell_ic=10e-6, gamma_iv=gamma_iv_v, m_w=m_w_v, rho_i=rho_i_v, k_B=k_B_v)
    return v


def eval_bounds(v):
    subs = {g(k): val for k, val in v.items() if k in S}
    out = []
    for b in BOUNDS:
        e = b.replace(d_0, lambda a: DEF_POINT['d_0'][1].subs(T_K, a)) \
             .replace(D_sl, lambda a: DEF_POINT['D_sl'][1].subs(b_K, a)) \
             .replace(G_lk, lambda a: DEF_POINT['G_lk'][1].subs(b_K, a))
        out.append(float(sp.N(e.subs(subs))))
    return out


def check_s15():
    # explicit slab-shift and leak functions reproduce S049 numbers
    lk = lambda b: DEF_POINT['G_lk'][1].subs({g('xi_g'): xi_v, g('m_sh'): m_sh_v, b_K: b})
    sl = lambda b: DEF_POINT['D_sl'][1].subs({g('ell_s'): ell_s_v, b_K: b})
    from scipy.optimize import brentq
    fsl = sp.lambdify(b_K, sl(b_K) - h_v / 2, 'math')
    flk = sp.lambdify(b_K, lk(b_K) - 0.01, 'math')
    bth = brentq(fsl, 1.5 * ell_s_v, 20 * ell_s_v)
    xl = brentq(flk, 5 * xi_v, 60 * xi_v) / xi_v
    Bm = math.sqrt(math.pi) * math.gamma(m_sh_v / 2) / math.gamma((m_sh_v + 1) / 2)
    print(f"S15: b_th from D_sl = delta_g: {float(bth) * 1e6:.3f} um (S049 1.442) ; x_leak with B_m >= sqrt(2 pi/m): "
          f"{float(xl):.3f} (S049 exact-B_m 17.486) ; B_m = {Bm:.4f} >= sqrt(2pi/m) = {math.sqrt(2 * math.pi / m_sh_v):.4f} ; "
          f"sech(y) >= exp(-y^2/2) on [0,10]: {all(1 / math.cosh(u) >= math.exp(-u * u / 2) - 1e-15 for u in np.linspace(0, 10, 2001))}")
    print("   bound table (entries 1-21, value <= 0 means met), ell_T=25um, ell_c=7um, b_min=5um, area-fraction mask:")
    for Tv in (T_lo_v, 233.15, T_hi_v):
        for a in (1e-4, 1e-3, 1.0):
            vals = eval_bounds(bound_values(Tv, a, 90.0))
            print(f"   T={Tv:.2f} a={a:g} th=90: entry2 = {vals[1]:+.3e} m (W bound {W_v - vals[1]:.3e} m) ; entries > 0: "
                  f"{[(i + 1, f'{vv:.2e}') for i, vv in enumerate(vals) if vv > 0]}")
    for th in (20.0, 45.0, 90.0, 135.0, 160.0):
        vals = eval_bounds(bound_values(T_lo_v, 1e-3, th))
        print(f"   th={th:.0f}: e8={vals[7]:+.3e} e9={vals[8]:+.3e} e10={vals[9]:+.3e} e20={vals[19]:+.3e} ; "
              f"failed entries: {[i + 1 for i, vv in enumerate(vals) if vv > 1e-9 and i != 17]}")
    v = bound_values(T_lo_v, 1e-3, 20.0)
    print(f"   eps_grad caps: anti-trapping 2 eps_at/(pi W) = {2 * 0.01 / (math.pi * W_v):.3e} 1/m ; wetting at 20 deg "
          f"eps_th sin/(2 xi |cos|) = {v['eps_th'] * v['sin_theta'] / (2 * xi_v * abs(v['cos_theta'])):.3e} 1/m ; "
          f"mass entry 21 at ell_ic = 5um: {xi_v - 2 * 0.01 * 5e-6 / (1 - 1e-6):+.3e} m, 10um: {xi_v - 2 * 0.01 * 10e-6 / (1 - 1e-6):+.3e} m")


RESERVED = set(dir(sp)) - {"Derivative", "Max", "Min", "Abs", "exp", "log", "sqrt"}


def result_string():
    return "(" + ", ".join(str(r) for r in RESULT) + ")"


def declared_names():
    return set(names_c) | set(UF) | {'T_K', 's_K', 'p_K', 'b_K', 'x', 'y', 'z', 't'}


def check_result():
    s = result_string()
    loc = {n: Function(n) for n in UF}
    loc.update({n: g(n) for n in names_c})
    loc.update({'T_K': T_K, 's_K': s_K, 'p_K': p_K, 'b_K': b_K, 'x': x, 'y': y, 'z': z, 't': t,
                'Derivative': Derivative, 'Max': Max, 'Min': Min, 'Abs': Abs, 'exp': exp, 'log': log, 'sqrt': sqrt})
    parsed = sp.parse_expr(s, local_dict=loc)
    diffs = [sp.simplify(a - b) for a, b in zip(parsed, RESULT)]
    def num(e):
        e = e.replace(lambda a: isinstance(a, sp.core.function.AppliedUndef), lambda a: sp.Float(0.7))
        e = e.replace(lambda a: isinstance(a, Derivative), lambda a: sp.Float(0.3))
        return complex(sp.N(e.subs({s_: 1.1 for s_ in e.free_symbols if s_ != T_K}).subs(T_K, 200)))
    rel = []
    for d, r in zip(diffs, RESULT):
        if d == 0:
            rel.append(0.0)
        else:
            scale = max(abs(num(a)) for a in sp.Add.make_args(r))
            rel.append(abs(num(d)) / scale)
    print(f"   parsed - built: max relative difference over entries = {max(rel):.1e}")
    diffs = [0 if rr < 1e-12 else 1 for rr in rel]
    print(f"   h (value rule, budget equality) = {h_v * 1e6:.6f} um")
    import re
    toks = set(re.findall(r"[A-Za-z_][A-Za-z_0-9]*", s))
    undeclared = sorted(toks - declared_names() - {"Derivative", "Max", "Min", "Abs", "exp", "log", "sqrt"})
    reserved = sorted((toks & RESERVED) - {"Derivative", "Max", "Min", "Abs", "exp", "log", "sqrt"})
    lens = [len(str(r)) for r in RESULT]
    print(f"RESULT: entries {len(RESULT)} (coef {len(COEF)}, field defs {len(FIELD_DEF)}, main {len(MAIN)}, bounds {len(BOUNDS)}) ; "
          f"parsed - built all zero: {all(d == 0 for d in diffs)} ; undeclared {undeclared} ; reserved {reserved} ; "
          f"chars {len(s)} ; longest entry {max(lens)}")
    open("scratch/result_expr.txt", "w").write(s)


if __name__ == "__main__":
    for f in (check_s1, check_s2, check_s3, check_s4, check_s5, check_s6, check_s7, check_s8, check_s9,
              check_s10, check_s11, check_s12, check_s13, check_s14, check_s15, check_result):
        f()
