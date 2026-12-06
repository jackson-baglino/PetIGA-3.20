"""Checks for S067. Each check_sN tests one step. Run: python scratch/check.py [name ...]"""
import sys
import numpy as np
import sympy as sp

# ---------- shared constants (parameters.json; Murphy Eq. 7 c001; Massman c001, c007) ----------
RHO_I = 919.0
M_W = 2.9915e-26
K_B = 1.380649e-23
GAMMA_IV = 0.109
EPS_MACH = float(np.finfo(float).eps)
TS = [193.15, 233.15, 273.15]
ALPHAS = [1e-4, 1e-3, 1.0]
W_VAL = 0.16518e-6          # W = h (S048/S050 value rule)
XI_G = 0.7129 * 0.16518e-6  # xi_g (S050)
R_ICE = 24e-6               # work order S066.Q3
ELL_P = 10e-6               # S048 A5
EPS_V = 1e-3                # S039 limiter threshold
DELTA_W = 1e-6
M_SH = 5.4566


def p_ice(T):
    return np.exp(9.550426 - 5723.265 / T + 3.53068 * np.log(T) - 0.00728332 * T)


def rho_vs(T):
    return M_W * p_ice(T) / (K_B * T)


def D_v(T):
    return 0.2178e-4 * (T / 273.15) ** 1.81  # p = p0 = 1 atm


def beta_sub(T, a):
    return np.sqrt(2 * np.pi * M_W / (K_B * T)) / a


def ell_k(T, a):
    return beta_sub(T, a) * D_v(T)


def d_0(T):
    return GAMMA_IV * M_W / (RHO_I * K_B * T)


# ---------- S1: floored gas factor ----------
def check_s1():
    da = sp.Symbol('delta_a', positive=True)
    ph = sp.Symbol('phi', real=True)
    Pi = sp.Min(sp.Max(ph, 0), 1)
    g = da + (1 - da) * (1 - Pi)
    vals = [g.subs({ph: v, da: sp.Rational(1, 10**6)}) for v in (-0.3, 0, 0.5, 1, 1.4)]
    lo = min(vals); hi = max(vals)
    g_lin = da + (1 - da) * (1 - ph)
    diff_0 = sp.simplify(g_lin.subs(da, 0) - (1 - ph))
    print('S1: g_a at phi=-0.3,0,0.5,1,1.4 (delta_a=1e-6):', [float(v) for v in vals],
          '; min =', float(lo), '; max =', float(hi), '; g_a(delta_a=0) - (1-phi) =', diff_0)


# ---------- S2: water balance with the floor: product rule ----------
def check_s2():
    t = sp.Symbol('t')
    da, ri = sp.symbols('delta_a rho_i', positive=True)
    w = sp.Function('w')(t)  # time independent in the model; keep general then set dw/dt = 0
    ph = sp.Function('phi')(t)
    rv = sp.Function('rho_v')(t)
    g = da + (1 - da) * (1 - ph)
    S = w * (ri * ph + g * rv)
    lhs = sp.diff(S, t).subs(sp.Derivative(w, t), 0)
    rhs = w * (ri - (1 - da) * rv) * sp.diff(ph, t) + w * g * sp.diff(rv, t)
    jump = sp.simplify((S.subs(ph, 1) - S.subs(ph, 0)) / w)
    print('S2: d_t[w(rho_i phi + g_a rho_v)] - [w(rho_i-(1-delta_a)rho_v) phi_t + w g_a rho_v_t] =',
          sp.simplify(lhs - rhs), '; storage jump ice-gas per w =', jump)


# ---------- S3: energy minus L times water ----------
def check_s3():
    x, t = sp.symbols('x t')
    da, ri, L, T0, dw = sp.symbols('delta_a rho_i L_sub T_0 delta_w', positive=True)
    ps = sp.Function('psi')(x)
    ph = sp.Function('phi')(x, t)
    rv = sp.Function('rho_v')(x, t)
    T = sp.Function('T')(x, t)
    C = sp.Function('C')(x, t)
    k = sp.Function('k')(x, t)
    J = sp.Function('J')(x, t)
    w = dw + (1 - dw) * ps
    g = da + (1 - da) * (1 - ph)
    Rm = -sp.diff(w * (ri * ph + g * rv), t) - sp.diff(ps * J, x)
    Re = -sp.diff(C * (T - T0) + L * w * g * rv, t) - sp.diff(-k * sp.diff(T, x) + L * ps * J, x)
    target = -sp.diff(C * (T - T0), t) + L * ri * sp.diff(w * ph, t) + sp.diff(k * sp.diff(T, x), x)
    print('S3: (R_e - L_sub R_m) - [-d_t(C(T-T_0)) + L_sub rho_i d_t(w phi) + d_x(k d_x T)] =',
          sp.simplify(sp.expand(Re - L * Rm - target)))


# ---------- S4: conservation on a periodic sample (numerical, random fields) ----------
def check_s4():
    rng = np.random.default_rng(1)
    n = 512
    Lx = 20e-6
    xg = np.linspace(0, Lx, n, endpoint=False)
    k = 2 * np.pi / Lx
    def smooth(a):
        return sum(rng.normal() * np.cos(j * k * xg + rng.uniform(0, 6.28)) * a / j**2 for j in range(1, 6))
    phi = np.clip(0.5 + smooth(0.4), 0, 1)
    rv = 6e-7 * (1 + smooth(0.2))
    T = 200 + smooth(0.5)
    psi = np.clip(0.5 + smooth(0.6), 0, 1)
    da = 1e-6
    g = da + (1 - da) * (1 - phi)
    def dx(f):
        return np.real(np.fft.ifft(1j * np.fft.fftfreq(n, Lx / n) * 2 * np.pi * np.fft.fft(f)))
    J = -D_v(T) * g / T * dx(T * rv) + W_VAL * 0.7071 * (RHO_I - (1 - da) * rv) * 1e-3 * dx(phi) / np.sqrt(dx(phi)**2 + 1e6**2)
    FE = -1.2 * dx(T) + 2.83e6 * psi * J
    im = np.sum(dx(psi * J)) * Lx / n
    ie = np.sum(dx(FE)) * Lx / n
    print('S4: periodic: int d_x(psi J_a) dx = %.2e (scale %.1e) ; int d_x F_E dx = %.2e (scale %.1e)'
          % (im, np.max(np.abs(psi * J)), ie, np.max(np.abs(FE))))


# ---------- S5: mass difference from the floor ----------
def check_s5():
    da, ri, ph, rv, w = sp.symbols('delta_a rho_i phi rho_v w', positive=True)
    g = da + (1 - da) * (1 - ph)
    diff = sp.simplify(w * (ri * ph + g * rv) - w * (ri * ph + (1 - ph) * rv) - w * da * ph * rv)
    rel = 1e-6 * rho_vs(273.15) * 1.02 / RHO_I
    print('S5: m_a - m - w delta_a phi rho_v =', diff,
          '; bound delta_a rho_v,max/rho_i at delta_a=1e-6, 273.15 K, U=0.02: %.2e' % rel)


# ---------- S6: leakage through an ice slab in a temperature gradient ----------
def check_s6():
    J, Jl, X = sp.symbols('J J_l X')
    D, Gam, b, lp, R, da = sp.symbols('D_v Gamma beta ell_p R delta_a', positive=True)
    # gap: J = D[Gam lp - 2 b X]/lp ; leak: Jl = da D [Gam 2R + 2 b X]/(2R) ; X = J - Jl
    sol = sp.solve([sp.Eq(J, D * (Gam * lp - 2 * b * X) / lp),
                    sp.Eq(Jl, da * D * (Gam * 2 * R + 2 * b * X) / (2 * R)),
                    sp.Eq(X, J - Jl)], [J, Jl, X], dict=True)[0]
    X0 = sp.simplify(sol[X].subs(da, 0))
    J0 = sp.simplify(sol[J].subs(da, 0))
    lk = sp.Symbol('ell_k', positive=True)
    eX = sp.simplify((sp.diff(sol[X] / X0, da).subs(da, 0)).subs(b, lk / D))
    eJ = sp.simplify((sp.diff(sol[J] / J0, da).subs(da, 0)).subs(b, lk / D))
    eX_claim = -(1 + lk * lp / (R * (lp + 2 * lk)))
    eJ_claim = 2 * lk / lp + lk / R - lk * lp / (R * (lp + 2 * lk))
    print('S6: X0 =', sp.simplify(X0.subs(b, lk / D)), '; dX/X0 per delta_a =', sp.factor(eX),
          '; minus claim =', sp.simplify(eX - eX_claim),
          '; dJ/J0 per delta_a =', sp.factor(eJ), '; minus claim =', sp.simplify(eJ - eJ_claim))
    print('    limit ell_k->oo of dX/X0 per delta_a:', sp.limit(eX, lk, sp.oo))
    # exact (not linearized) solve at worst case
    lkm = ell_k(273.15, 1e-4)
    vals = {D: D_v(273.15), Gam: 1.0, b: beta_sub(273.15, 1e-4), lp: ELL_P, R: R_ICE, da: 1e-6}
    Xe = float(sol[X].subs(vals)); X0e = float(X0.subs(vals)); Je = float(sol[J].subs(vals)); J0e = float(J0.subs(vals))
    print('    exact at 273.15 K, alpha_c=1e-4, delta_a=1e-6: dX/X0 = %.4e (lin %.4e) ; dJ/J0 = %.4e (lin %.4e)'
          % (Xe / X0e - 1, -1e-6 * float(-eX_claim.subs({lk: lkm, lp: ELL_P, R: R_ICE})),
             Je / J0e - 1, 1e-6 * float(eJ_claim.subs({lk: lkm, lp: ELL_P, R: R_ICE}))))


def leak_coef(T, a, lp=ELL_P, R=R_ICE):
    lk = ell_k(T, a)
    cX = 1 + lk * lp / (R * (lp + 2 * lk))
    cJ = 2 * lk / lp + lk / R - lk * lp / (R * (lp + 2 * lk))
    return max(cX, cJ), cX, cJ


# ---------- S7: upper bound on delta_a over T and alpha_c ----------
def check_s7():
    eps_leak = 1e-3
    out = []
    worst = 0
    for T in TS:
        for a in ALPHAS:
            c, cX, cJ = leak_coef(T, a)
            worst = max(worst, c)
            out.append('T=%.2f a=%g: ell_k=%.3e cX=%.4f cJ=%.2f' % (T, a, ell_k(T, a), cX, cJ))
    print('S7:', ' ; '.join(out))
    print('    worst coefficient %.2f -> delta_a <= %.3e (eps_leak=1e-3)' % (worst, eps_leak / worst))
    for lp in (5e-6, 10e-6, 20e-6, 40e-6):
        c = max(leak_coef(T, a, lp=lp)[0] for T in TS for a in ALPHAS)
        print('    ell_p=%g um: worst coef %.2f, delta_a_max %.3e, delta_a_max/ell_p %.3e m^-1' % (lp * 1e6, c, eps_leak / c, eps_leak / c / lp))
    c_exp = max(leak_coef(T, a)[0] for T in TS for a in (1e-3, 1.0))
    print('    expected range alpha_c>=1e-3: worst coef %.2f, delta_a_max %.3e' % (c_exp, eps_leak / c_exp))
    print('    at delta_a=1e-6: worst relative flux error %.2e' % (1e-6 * worst))
    # rho_v output: change across a gap delta_rho = dJ ell_p / D_v, relative to rho_vs
    G = 1.0 / 90e-6
    worst_r = 0
    for T in TS:
        gT = (np.log(rho_vs(T + 0.01)) - np.log(rho_vs(T - 0.01))) / 0.02
        for a in ALPHAS:
            lk = ell_k(T, a)
            cJ = leak_coef(T, a)[2]
            r = 1e-6 * cJ * gT * G * ELL_P**2 / (ELL_P + 2 * lk)
            worst_r = max(worst_r, r)
    print('    rho_v output change across a gap at delta_a=1e-6: max |d rho_v|/rho_vs = %.2e' % worst_r)


# ---------- S8: round-off: tolerance, threshold f_th, lower bound on delta_a ----------
K_TOL = 100.0
C_RHO = 1e-2


def roundoff_numbers(T, a):
    v_max = rho_vs(T) * D_v(T) / (RHO_I * (ELL_P + ell_k(T, a)))
    phit_max = np.sqrt(2) / 4 * v_max / W_VAL
    tol_m = K_TOL * EPS_MACH * RHO_I * phit_max
    eps_rho = C_RHO * d_0(T) / R_ICE
    f_th = tol_m * (2 * R_ICE)**2 / (eps_rho * D_v(T) * rho_vs(T))
    da_min = tol_m * (2 * R_ICE)**2 / (EPS_V * D_v(T) * rho_vs(T))
    return v_max, phit_max, tol_m, eps_rho, f_th, da_min


def check_s8():
    # profile slope: max |Phi'| for Phi = 1/(1+exp(sqrt2 s))
    s = sp.Symbol('s', real=True)
    Phi = 1 / (1 + sp.exp(sp.sqrt(2) * s))
    print('S8: max|dPhi/ds| =', sp.nsimplify(sp.Abs(sp.diff(Phi, s)).subs(s, 0)))
    fmax = 0; dmax = 0
    for T in TS:
        for a in ALPHAS:
            v, pt, tol, er, fth, dmin = roundoff_numbers(T, a)
            fmax = max(fmax, fth); dmax = max(dmax, dmin)
            print('    T=%.2f a=%g: v_max=%.2e phit_max=%.2e tol_m=%.2e eps_rho=%.2e f_th=%.2e delta_a_min=%.2e'
                  % (T, a, v, pt, tol, er, fth, dmin))
    print('    max f_th = %.3e ; max delta_a_min = %.3e ; rho_v error in ice at g_a=1e-6 <= %.2e (x rho_vs)'
          % (fmax, dmax, max(roundoff_numbers(T, a)[2] * (2 * R_ICE)**2 / (1e-6 * D_v(T) * rho_vs(T)) for T in TS for a in ALPHAS)))


# ---------- S9: chain rule with new-time coefficients: per-step storage defect ----------
def check_s9():
    da, ri, w = sp.symbols('delta_a rho_i w', positive=True)
    p0, p1, r0, r1 = sp.symbols('phi_0 phi_1 r_0 r_1')
    S = lambda p, r: w * (ri * p + (da + (1 - da) * (1 - p)) * r)
    chain = w * (ri - (1 - da) * r1) * (p1 - p0) + w * (da + (1 - da) * (1 - p1)) * (r1 - r0)
    defect = sp.factor(sp.expand(S(p1, r1) - S(p0, r0) - chain))
    # round-off: sum of the chain-rule terms vs the storage difference
    pv = np.array([0.3, 0.3 + 1e-6]); rvv = np.array([6e-7, 6.0001e-7])
    dS = 1.0 * (RHO_I * pv[1] + (1e-6 + (1 - 1e-6) * (1 - pv[1])) * rvv[1]) - (RHO_I * pv[0] + (1e-6 + (1 - 1e-6) * (1 - pv[0])) * rvv[0])
    print('S9: S(n+1) - S(n) - chain(new-time coefficients) =', defect,
          '; storage difference with |S|~%.0f computed to +-%.1e' % (RHO_I * 0.3, EPS_MACH * RHO_I * 0.3), '(dS=%.6e)' % dS)


# ---------- S10: 4.8 fractions by construction ----------
def S_new(ps, m):
    a = np.minimum(np.maximum(ps, 0.0), 0.5)
    b = np.maximum(np.minimum(ps, 1.0), 0.5)
    return 0.5 * (2 * a) ** m + 0.5 * (1 - (2 - 2 * b) ** m)


def S_old(ps, m):
    a = np.minimum(np.maximum(ps, 0.0), 0.5)
    b = np.maximum(np.minimum(ps, 1.0), 0.5)
    return 0.5 * (2 * a) ** m - 0.5 * (2 - 2 * b) ** m + 0.5


def S_inv(p, m):
    a = np.minimum(np.maximum(p, 0.0), 0.5)
    b = np.maximum(np.minimum(p, 1.0), 0.5)
    return 0.5 * (2 * a) ** (1 / m) + 0.5 * (1 - (2 - 2 * b) ** (1 / m))


def check_s10():
    rng = np.random.default_rng(2)
    ps = rng.uniform(-0.5, 1.5, 200000)
    ph = rng.uniform(-0.5, 1.5, 200000)
    ok = True
    for m in (1.0, M_SH, 10.0):
        psi = S_new(ps, m)
        w = DELTA_W + (1 - DELTA_W) * psi
        Pi = np.minimum(np.maximum(ph, 0), 1)
        fi = w * Pi; fg = w * (1 - Pi); fr = 1 - w
        ok &= bool(np.all(fi >= 0) and np.all(fg >= 0) and np.all(fr >= 0) and np.all(fi <= 1) and np.all(fg <= 1)
                   and np.all(fr <= 1 - DELTA_W + 1e-16) and np.max(np.abs(fi + fg + fr - 1)) <= 2 * EPS_MACH)
        g = 1e-6 + (1 - 1e-6) * (1 - Pi)
        ok &= bool(np.all(g >= 1e-6 * (1 - 1e-12)) and np.all(g <= 1))
    print('S10: random psi_s, phi in [-0.5,1.5], m=1,5.4566,10: fractions in [0,1], f_r<=1-delta_w, sum=1 within 2 eps, g_a in [delta_a,1]:', ok)


# ---------- S11: cancellation-free S_m ----------
def check_s11():
    x = np.concatenate([np.linspace(-0.2, 1.2, 20001), [1e-4, 1e-3, 0.01]])
    d = np.max(np.abs(S_new(x, M_SH) - S_old(x, M_SH)))
    small = [1e-4, 1e-3, 0.01, 0.05]
    exact = [0.5 * (2 * v) ** M_SH for v in small]
    print('S11: max |S_new - S_old| on [-0.2,1.2] = %.1e' % d)
    for v, e in zip(small, exact):
        print('     psi_s=%g: exact %.4e  new %.4e  old %.4e' % (v, e, S_new(np.array([v]), M_SH)[0], S_old(np.array([v]), M_SH)[0]))
    ps = sp.Symbol('psi_s'); m = sp.Symbol('m', positive=True)
    lo = sp.simplify(sp.Rational(1, 2) * (2 * ps) ** m + sp.Rational(1, 2) * (1 - 1) - sp.Rational(1, 2) * (2 * ps) ** m)
    hi = sp.simplify(sp.Rational(1, 2) + sp.Rational(1, 2) * (1 - (2 - 2 * ps) ** m) - (1 - sp.Rational(1, 2) * (2 - 2 * ps) ** m))
    print('     branch identities (psi_s<=1/2, >=1/2):', lo, hi)


# ---------- S12: inverse of the psi-based contract ----------
def check_s12():
    rng = np.random.default_rng(3)
    ps = np.concatenate([rng.uniform(0, 1, 100000), [0, 1, 0.5, 1e-6, 1 - 1e-6]])
    ph = np.concatenate([rng.uniform(0, 1, 100000), [0, 1, 0.5, 1, 0]])
    psi = S_new(ps, M_SH)
    w = DELTA_W + (1 - DELTA_W) * psi
    fi = w * ph; fg = w * (1 - ph); fr = 1 - w
    w_r = fi + fg
    psi_r = (w_r - DELTA_W) / (1 - DELTA_W)
    ph_r = fi / w_r
    e_psi = np.max(np.abs(psi_r - psi)); e_ph = np.max(np.abs(ph_r - ph))
    psi_s_r = S_inv(psi_r, M_SH)
    Sp = np.where(ps <= 0.5, M_SH * (2 * ps) ** (M_SH - 1), M_SH * (2 - 2 * ps) ** (M_SH - 1))
    mask = Sp > 1e-6
    e_ps = np.max(np.abs(psi_s_r - ps)[mask])
    # predicted bound on psi_s: e_psi / S'
    pred = np.max(4 * EPS_MACH / Sp[mask])
    # exact inverse symbolic
    p, m = sp.symbols('psi m', positive=True)
    inv_lo = sp.simplify(sp.Rational(1, 2) * (2 * (sp.Rational(1, 2) * (2 * p) ** m)) ** (1 / m) - p)
    print('S12: |psi_r - psi| max %.1e (4 eps = %.1e) ; |phi_r - phi| max %.1e ; |psi_s_r - psi_s| max %.1e where S_m\'>1e-6 (predicted <= %.1e) ; symbolic S^-1(S(psi_s)) - psi_s, low branch: %s'
          % (e_psi, 4 * EPS_MACH, e_ph, e_ps, pred, inv_lo))
    # inside grains: f_r -> 1 - delta_w ; phi = 0 there
    w_g = DELTA_W + (1 - DELTA_W) * S_new(np.array([-0.1, 0.0, 1e-5]), M_SH)
    print('     grain values: w =', w_g, ' phi_r = 0/w =', 0.0 / w_g)


# ---------- S13: initial-ice mass error ----------
def check_s13():
    d, xi, ls, m = sp.symbols('d xi_g ell_s m', positive=True)
    # flat-wall psi_s = 1 - exp(-d/ls)/2 for d>0; S_m with m = ls/xi
    psi_s = 1 - sp.exp(-d / ls) / 2
    psi = 1 - sp.Rational(1, 2) * (2 - 2 * psi_s) ** m
    psi = sp.simplify(psi.subs(m, ls / xi))
    dw = sp.Symbol('delta_w', positive=True)
    w = dw + (1 - dw) * psi
    lost = sp.simplify(sp.integrate(sp.simplify(1 - w), (d, 0, sp.oo)))
    print('S13: psi on pore side =', psi, '; int_0^oo (f_ice0 - Min(w, f_ice0)) dd with f_ice0=1 =', lost)
    for name, Sc in (('disk R=24um (2/R)', 2 / R_ICE), ('pore-filling ice, size ell_p (4/ell_p)', 4 / ELL_P),
                     ('sphere R=24um (3/R)', 3 / R_ICE)):
        print('     %s: dM0/M0 <= %.3e' % (name, (1 - DELTA_W) * XI_G / 2 * Sc))
    # numeric check of Min-mapping on a 1D grid with fine resolution
    h = XI_G / 200
    dd = np.arange(-20 * XI_G, 20 * XI_G, h) + h / 2
    ps_ = np.where(dd < 0, 0.5 * np.exp(dd * M_SH / (M_SH * XI_G)), 1 - 0.5 * np.exp(-dd / XI_G))
    wv = DELTA_W + (1 - DELTA_W) * ps_
    f0 = (dd > 0).astype(float)
    phi0 = np.minimum(1.0, f0 / wv)
    lost_num = np.sum(f0 - wv * phi0) * h / XI_G
    print('     1D grid: lost/xi_g = %.6f (claim (1-delta_w)/2 = %.6f)' % (lost_num, (1 - DELTA_W) / 2))


# ---------- S14: rest state: floored flux vanishes ----------
def check_s14():
    x, y, z = sp.symbols('x y z')
    da, c1, c2, Dv = sp.symbols('delta_a c_1 c_2 D_v', positive=True)
    ph = sp.Function('phi')(x, y, z)
    T = c1
    rv = c2
    g = da + (1 - da) * (1 - ph)
    J = [-Dv * g / T * sp.diff(T * rv, v) for v in (x, y, z)]
    print('S14: diffusive J_a for uniform T, rho_v with any phi(x,y,z):', J)


# ---------- S15: units ----------
def check_s15():
    import pint
    u = pint.UnitRegistry()
    q = dict(rho_i=919 * u.kg / u.m**3, rho_v=6e-7 * u.kg / u.m**3, rho_vs=6e-7 * u.kg / u.m**3,
             D=1e-5 * u.m**2 / u.s, T=200 * u.K, W=1.6e-7 * u.m, phi_t=1e-3 / u.s, L=2.83e6 * u.J / u.kg,
             k=1.2 * u.W / u.m / u.K, C=1e6 * u.J / u.m**3 / u.K, t=1 * u.s, x=1e-6 * u.m,
             R=24e-6 * u.m, ell_p=1e-5 * u.m, ell_k=1e-4 * u.m, d0=1.3e-9 * u.m, t_sc=1 * u.s, eps=2.2e-16 * u.dimensionless)
    one = 1 * u.dimensionless
    da = 1e-6 * one; dw = 1e-6 * one; phi = 0.5 * one; w = 0.9 * one
    g = da + (1 - da) * (1 - phi)
    Rm = [(w * (q['rho_i'] * phi + g * q['rho_v']) / q['t']),
          (w * g * q['D'] / q['T'] * q['T'] * q['rho_v'] / q['x']**2),
          (q['W'] * (q['rho_i'] - (1 - da) * q['rho_v']) * q['phi_t'] / q['x'])]
    Re = [q['C'] * q['T'] / q['t'], q['L'] * w * g * q['rho_v'] / q['t'], q['k'] * q['T'] / q['x']**2, q['L'] * Rm[1]]
    tol = 100 * q['eps'] * q['rho_i'] * q['phi_t']
    fth = tol * (2 * q['R'])**2 / (1e-7 * q['D'] * q['rho_vs'])
    damax = 1e-3 / (1 + 2 * q['ell_k'] / q['ell_p'] + q['ell_k'] / q['R'])
    vmax = q['rho_vs'] * q['D'] / (q['rho_i'] * (q['ell_p'] + q['ell_k']))
    phit = vmax / q['W']
    eps_rho = 0.01 * q['d0'] / q['R']
    maxargs = [(q['t_sc'] * q['phi_t']).to('dimensionless'), (1e-3 * q['rho_vs'] / q['rho_v']).to('dimensionless')]
    dM0 = (1 - dw) * 1.2e-7 * u.m / 2 * (2 / q['R'])
    def same(lst):
        dims = {str(v.to_base_units().units) for v in lst}
        return 'ok ' + dims.pop() if len(dims) == 1 else 'MISMATCH %s' % dims
    print('S15: R_m:', same(Rm), '; R_e:', same(Re), '; tol_m:', tol.to_base_units().units,
          '; f_th:', fth.to_base_units().units, '; delta_a_max:', damax.to_base_units().units,
          '; phit_max:', phit.to_base_units().units, '; eps_rho:', eps_rho.to_base_units().units,
          '; Max args (t_sc phi_t, eps_v rho_vs/rho_v):', [str(a.units) for a in maxargs],
          '; dM0/M0:', dM0.to_base_units().units)


def check_result():
    from result import check_result as _cr  # scratch/result.py builds, prints and parses the tuple
    _cr()


ALL = [check_s1, check_s2, check_s3, check_s4, check_s5, check_s6, check_s7, check_s8, check_s9,
       check_s10, check_s11, check_s12, check_s13, check_s14, check_s15, check_result]

if __name__ == '__main__':
    names = sys.argv[1:]
    for f in ALL:
        if not names or f.__name__ in names:
            f()
