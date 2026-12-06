"""Checks for S064 (retry of S063). Self-contained; run: python scratch/check.py"""
import math
import random
import re
import numpy as np
import sympy as sp

x, y, z, t = sp.symbols('x y z t', real=True)
X = (x, y, z, t)

rho_i_v = 919.0
k_B_v = 1.380649e-23
m_w_v = 2.9915e-26
eps_mach = np.finfo(float).eps


def rho_vs_num(T):
    # Murphy and Koop 2005 Eq. (7) (murphy_2005_322a-c001, -c002): p in Pa, T in K
    p = math.exp(9.550426 - 5723.265 / T + 3.53068 * math.log(T) - 0.00728332 * T)
    return m_w_v * p / (k_B_v * T)


def D_v_num(T):
    # Massman 1998 (massman_1998_f7c2-c001, -c007): 0.2178 cm^2/s (T/273.15)^1.81 at 1 atm
    return 0.2178e-4 * (T / 273.15) ** 1.81


def check_s1():
    ph, rv, w = [sp.Function(n)(t) for n in ('phc', 'rv', 'w')]
    da, ri = sp.symbols('delta_a rho_i', positive=True)
    m = ri * ph + (1 - ph + da) * rv
    lhs = sp.diff(w * m, t)
    rhs = w * (1 - ph + da) * sp.diff(rv, t) + w * (ri - rv) * sp.diff(ph, t) + m * sp.diff(w, t)
    d = sp.simplify(lhs - rhs)
    vals = [-3, -1e-12, 0, 0.3, 1 - 1e-15, 1, 1 + 1e-12, 4]
    da_v = 1e-2
    gmin = min(1 - min(max(p, 0.0), 1.0) + da_v for p in vals)
    print('S1: d_t[w m_delta] - [w g_a d_t rho_v + w (rho_i - rho_v) d_t phi_hat + m_delta d_t w] =', d,
          '; min gas factor g_a over phi in [-3,4] =', gmin, '(delta_a =', da_v, ')')


def residuals_1d():
    xx, tt = sp.symbols('x t')
    ps = sp.Function('psi')(xx)
    ph = sp.Function('phc')(xx, tt)
    pt = sp.Function('phi_t')(xx, tt)
    rv = sp.Function('rho_v')(xx, tt)
    T = sp.Function('T')(xx, tt)
    Dv = sp.Function('D_v')(T)
    sg = sp.Function('sigma_v')(rv, T)
    nx = sp.Function('n_x')(xx, tt)
    da, dw, ri, L, ki, ka, kr, Cg, ci, rr, cr, T0, W, aat = sp.symbols(
        'delta_a delta_w rho_i L_sub k_i k_a k_r C_g c_i rho_r c_r T_0 W a_at', positive=True)
    w = dw + (1 - dw) * ps
    ga = 1 - ph + da
    J = -Dv * (1 - ph) / T * sp.diff(rv * T, xx) + sg * aat * W * (ri - rv) * pt * nx
    Rm = -sp.diff(w * (ri * ph + ga * rv), tt) - sp.diff(ps * J, xx)
    C = w * ph * ri * ci + w * (1 - ph) * Cg + (1 - w) * rr * cr
    k = w * ph * ki + w * (1 - ph) * ka + (1 - w) * kr
    FE = -k * sp.diff(T, xx) + L * ps * J
    Re = -sp.diff(C * (T - T0) + L * w * ga * rv, tt) - sp.diff(FE, xx)
    return dict(Rm=Rm, Re=Re, C=C, k=k, w=w, ph=ph, T=T, rv=rv, L=L, ri=ri, T0=T0, xx=xx, tt=tt, J=J, ps=ps,
                da=da, ga=ga)


def check_s2():
    d = residuals_1d()
    vap = -(d['w'] * d['ga'] * sp.diff(d['rv'], d['tt']) + d['w'] * (d['ri'] - d['rv']) * sp.diff(d['ph'], d['tt'])) \
        - sp.diff(d['ps'] * d['J'], d['xx'])
    diff = sp.simplify(sp.expand(d['Rm'] - vap))
    print('S2: R_m - [-(w g_a d_t rho_v + w (rho_i - rho_v) d_t phi_hat) - d_x(psi J)] =', diff,
          '; delta_a in flux J:', d['da'] in d['J'].free_symbols)


def check_s3():
    d = residuals_1d()
    ident = -sp.diff(d['C'] * (d['T'] - d['T0']), d['tt']) + d['L'] * d['ri'] * sp.diff(d['w'] * d['ph'], d['tt']) \
        + sp.diff(d['k'] * sp.diff(d['T'], d['xx']), d['xx'])
    comb = sp.expand(d['Re'] - d['L'] * d['Rm'])
    diff = sp.simplify(comb - sp.expand(ident))
    print('S3: (R_e - L_sub R_m) - [-d_t(C (T-T_0)) + L_sub rho_i d_t(w phi_hat) + d_x(k d_x T)] =', diff,
          '; delta_a left in R_e - L_sub R_m:', d['da'] in comb.free_symbols)


def check_s4():
    n = 4096
    L = 20e-6
    xs = np.arange(n) * L / n
    k0 = 2 * np.pi / L
    rng = np.random.default_rng(1)

    def per(a0, amps):
        f = a0 * np.ones(n)
        for j, a in enumerate(amps, 1):
            f += a * np.sin(j * k0 * xs + rng.uniform(0, 6.28))
        return f

    def dx(f):
        Fh = np.fft.rfft(f)
        kk = 1j * k0 * np.arange(Fh.size)
        return np.fft.irfft(kk * Fh, n)

    psi = np.clip(per(0.6, [0.5, 0.2]), 0, 1)
    phi = per(0.5, [0.9, 0.3])
    phc = np.clip(phi, 0, 1)
    rv = per(6e-7, [1e-7, 5e-8])
    T = per(193.15, [0.3, 0.1])
    J = -D_v_num(T) * (1 - phc) / T * dx(rv * T)
    flux = psi * J
    FE = -(0.6 * dx(T)) + 2.83e6 * flux
    i1 = np.sum(dx(flux)) * L / n
    i2 = np.sum(dx(FE)) * L / n
    print('S4: periodic sample, phi in [%.2f, %.2f] (clamp active): int d_x(psi J) dx = %.1e (flux scale %.1e) ; int d_x F_E dx = %.1e (scale %.1e)'
          % (phi.min(), phi.max(), i1, np.max(np.abs(flux)), i2, np.max(np.abs(FE))))
    out = []
    for T in (193.15, 233.15, 273.15):
        out.append('T=%.2f: delta_a rho_vs/rho_i = %.2e' % (T, 1e-2 * rho_vs_num(T) * (1 + 0.0171) / rho_i_v))
    print('    mass drift per unit ice mass at delta_a=1e-2, U<=0.0171:', ' ; '.join(out))


def check_s5():
    ri, rv, da = sp.symbols('rho_i rho_v delta_a', positive=True)
    m = lambda ph: ri * ph + (1 - ph + da) * rv
    jump = sp.simplify(m(1) - m(0))
    D, kk, A = sp.symbols('D k A', positive=True)
    r = A * sp.exp(-D * kk ** 2 * t / (1 + da)) * sp.sin(kk * x)
    res = sp.simplify((1 + da) * sp.diff(r, t) - D * sp.diff(r, x, 2))
    da_v = 1e-2
    ts = np.linspace(0, 20, 200001)
    err = np.max(np.abs(np.exp(-ts / (1 + da_v)) - np.exp(-ts)))
    tD = [(1e-5) ** 2 / D_v_num(T) for T in (193.15, 273.15)]
    print('S5: storage jump m(1) - m(0) =', jump, '; rescaled-mode residual =', res,
          '; max|mode error|/A = %.4e <= delta_a/e = %.4e : %s ; ell_p^2/D_v = %.1e s (193 K), %.1e s (273 K)'
          % (err, da_v / math.e, err <= da_v / math.e, tD[0], tD[1]))


def bulk_ice_run(da, emax, form, nstep=2000, seed=3):
    """Bulk-ice node (no flux): phi = 1 -/+ solver error up to emax, clamped. Backward Euler.
    form='storage': (m^{n+1} - m^n)/dt = 0 with m = rho_i (1-u) + (u+da) r  (conservative in time)
    form='chain'  : (u+da)(r - r_old)/dt - (rho_i - r)(u - u_old)/dt = 0      (chain rule, new-time coefficients)
    dt cancels in both."""
    ri = rho_i_v
    rv0 = rho_vs_num(193.15)
    m0 = ri + da * rv0
    rng = random.Random(seed)
    u_old, r_old = 0.0, rv0
    wmass = wform = 0.0
    rmin = np.inf
    shift = 0.0
    for _ in range(nstep):
        phi = 1.0 + rng.choice([-1, 1]) * 10 ** rng.uniform(-16, math.log10(emax))
        u = 1.0 - min(max(phi, 0.0), 1.0)
        if form == 'storage':
            r = ((u_old + da) * r_old + ri * (u - u_old)) / (u + da)
        else:
            r = ((u + da) * r_old + ri * (u - u_old)) / ((u + da) + (u - u_old))
        mloc = ri * (1 - u) + (u + da) * r
        formula = (da * rv0 + ri * u) / (u + da)
        wmass = max(wmass, abs(mloc - m0) / m0)
        wform = max(wform, abs(r - formula) / rv0)
        rmin = min(rmin, r)
        shift = max(shift, (r - rv0) / rv0)
        u_old, r_old = u, r
    return wmass, wform, rmin / rv0, shift


def check_s6():
    for form in ('storage', 'chain'):
        for da, emax in ((1e-2, 6.69e-14), (1e-2, 1e-9), (1e-4, 1e-9)):
            wm, wf, rmin, sh = bulk_ice_run(da, emax, form)
            print('S6: %-7s delta_a=%.0e, |phi error|<=%.1e: max rel local-mass error %.1e ; max |rho_v - rho_v(u)|/rho_v0 %.1e ; min rho_v/rho_v0 %.3e ; max shift/rho_v0 %.1e'
                  % (form, da, emax, wm, wf, rmin, sh))
    uu, dd, r0, RI = sp.symbols('u delta_a rho_v0 rho_i', positive=True)
    rr = (dd * r0 + RI * uu) / (uu + dd)
    uo, rs = sp.symbols('u_old r')
    sol_s = sp.solve(sp.Eq((uu + dd) * rs - (uo + dd) * rr.subs(uu, uo) - RI * (uu - uo), 0), rs)[0]
    sol_c = sp.solve(sp.Eq((uu + dd) * (rs - rr.subs(uu, uo)) - (RI - rs) * (uu - uo), 0), rs)[0]
    ex = sp.series(sp.simplify((sol_c - rr).subs(uo, 0)), uu, 0, 3).removeO()
    print('    storage-form BE minus rho_v(u):', sp.simplify(sol_s - rr), '; chain-form BE minus rho_v(u), dip from u_old=0, to O(u^2):',
          sp.factor(sp.simplify(ex)), '; shift rho_v - rho_v0 =', sp.factor(sp.simplify(rr - r0)))


def check_s7():
    eps_t, eps_rho, da = 1e-2, 1e-2, 1e-2
    out = []
    for T in (193.15, 233.15, 273.15):
        rvs = rho_vs_num(T)
        out.append('T=%.2f rho_vs=%.4e eps_phi<=%.2e' % (T, rvs, eps_rho * da * rvs / rho_i_v))
    rvs_lo = rho_vs_num(193.15)
    eps_phi = eps_rho * da * rvs_lo / rho_i_v
    lower = rho_i_v * eps_phi / (eps_rho * rvs_lo)
    ph = sp.symbols('phi')
    fpp1 = sp.diff(2 * ph * (1 - ph) * (1 - 2 * ph), ph).subs(ph, 1)
    print('S7:', ' ; '.join(out), '; binding T = 193.15 K ; delta_a = 1e-2: lower bound %.2e, upper %.0e ; f\'\'(1) = %s -> |phi error| <= |r_phi|/(2 psi), atol_phi <= %.2e'
          % (lower, eps_t, fpp1, 2 * eps_phi))


def check_s8():
    xx = sp.symbols('x')
    rv = sp.Function('rho_v')(xx)
    T = sp.Symbol('T', positive=True)
    ph, ps, Dv = sp.symbols('phc psi D_v', positive=True)
    J = -Dv * (1 - ph) / T * sp.diff(rv * T, xx)
    diff = sp.simplify(sp.diff(ps * J, xx) + ps * Dv * (1 - ph) * sp.diff(rv, xx, 2))
    gmin = min(1 - p + 1e-2 for p in np.linspace(0, 1, 101))
    print('S8: d_x(psi J_d) + psi D_v (1-phi_hat) rho_v\'\' at uniform T, phi_hat, psi =', diff,
          '; min g_a on [0,1] at delta_a=1e-2 =', gmin)


MSH = 5.457
psis_s = sp.Symbol('psis')
m_s = sp.Symbol('m_sh', positive=True)
a_ = sp.Min(sp.Max(psis_s, 0), sp.Rational(1, 2))
b_ = sp.Max(sp.Min(psis_s, 1), sp.Rational(1, 2))
S_new = sp.Rational(1, 2) * (2 * a_) ** m_s + sp.Rational(1, 2) * sp.Max(1 - (2 - 2 * b_) ** m_s, 0)
F_new = sp.Rational(1, 2) * (2 - 2 * b_) ** m_s + sp.Rational(1, 2) * sp.Max(1 - (2 * a_) ** m_s, 0)
S_old = sp.Rational(1, 2) * (2 * a_) ** m_s - sp.Rational(1, 2) * (2 - 2 * b_) ** m_s + sp.Rational(1, 2)


def f_S(expr):
    e = sp.sympify(str(expr), locals={'psis': psis_s, 'm_sh': m_s, 'Max': sp.Max, 'Min': sp.Min})
    return sp.lambdify((psis_s, m_s), e, modules='math'), str(e)


def check_s9():
    mr = sp.Rational(5457, 1000)
    pts = [sp.Rational(1, 10**30), sp.Rational(1, 7), sp.Rational(1, 2), sp.Rational(5, 7), 1 - sp.Rational(1, 10**20)]
    ex = [float(sp.N((S_new - S_old).subs({m_s: mr, psis_s: p}), 50)) for p in pts]
    ex2 = [float(sp.N((S_new + F_new - 1).subs({m_s: mr, psis_s: p}), 50)) for p in pts]
    Sn, sn = f_S(S_new)
    So, _ = f_S(S_old)
    Fn, _ = f_S(F_new)
    for ps in (1e-30, 1e-12):
        exact = 0.5 * (2 * ps) ** MSH
        print('S9: psi_s=%.0e: exact S_m=%.6e, new form=%.6e (rel %.1e), S050 form=%.6e'
              % (ps, exact, Sn(ps, MSH), abs(Sn(ps, MSH) - exact) / exact, So(ps, MSH)))
    print('    psi_s=1-1e-12: exact 1-S_m=%.6e, F_r=%.6e' % (0.5 * (2e-12) ** MSH, Fn(1 - 1e-12, MSH)))
    print('    exact arithmetic: S_new - S_old =', ex, '; S_new + F_r - 1 =', ex2)
    print('    printed new form:', sn)


def contract(ps, ph, rv, Sn, Fn):
    psi = Sn(ps, MSH)
    phc = min(max(ph, 0.0), 1.0)
    return psi * phc, psi * (1.0 - phc), Fn(ps, MSH), max(rv, 0.0)


PSI_MIN = 1e-300


def inverse(fi, fg, fr, rvo):
    s = fi + fg
    ps = 0.5 * (2 * min(s, 0.5)) ** (1 / MSH) + 0.5 * max(1 - (2 * min(fr, 0.5)) ** (1 / MSH), 0.0)
    ph = fi / max(s, PSI_MIN)
    return ps, ph, rvo


def check_s10():
    Sn, _ = f_S(S_new)
    Fn, _ = f_S(F_new)
    rng = random.Random(7)
    ok = True
    worst_sum = 0.0
    for _ in range(200000):
        fi, fg, fr, rvo = contract(rng.uniform(-1, 2), rng.uniform(-1, 2), rng.uniform(-1e-3, 1e-2), Sn, Fn)
        ok &= all(0.0 <= v <= 1.0 for v in (fi, fg, fr)) and rvo >= 0
        worst_sum = max(worst_sum, abs(fi + fg + fr - 1))
    print('S10: 2e5 random states, psi_s in [-1,2], phi in [-1,2], rho_v in [-1e-3,1e-2]: fractions in [0,1] and rho_v_out >= 0:',
          ok, '; max |f_i+f_g+f_r-1| = %.1e (%.1f eps)' % (worst_sum, worst_sum / eps_mach))


def check_s11():
    Sn, _ = f_S(S_new)
    Fn, _ = f_S(F_new)
    rng = random.Random(11)
    pss = [1e-55, 1e-40, 1e-20, 1e-8, 1e-3, 0.25, 0.5, 0.75, 1 - 1e-3, 1 - 1e-8, 1 - 1e-12, 1.0] + \
          [10 ** rng.uniform(-50, 0) for _ in range(3000)] + [1 - 10 ** rng.uniform(-14, 0) for _ in range(3000)]
    phs = [0.0, 1e-300, 1e-17, 1e-9, 0.3, 0.5, 1 - 1e-12, 1.0] + [rng.random() for _ in range(40)]
    rvs = [0.0, 1e-30, 6e-7, 4.85e-3, 1.0]
    e_lo = e_hi = e_ph = e_rv = 0.0
    for ps in pss:
        psi = Sn(ps, MSH)
        for ph in phs:
            for rv in rvs:
                psb, phb, rvb = inverse(*contract(ps, ph, rv, Sn, Fn))
                if ps <= 0.5:
                    e_lo = max(e_lo, abs(psb - ps) / ps)
                else:
                    e_hi = max(e_hi, abs(psb - ps))
                if psi >= PSI_MIN:
                    e_ph = max(e_ph, abs(phb - ph))
                e_rv = max(e_rv, abs(rvb - rv))
    g = [inverse(*contract(ps, 0.0, 6e-7, Sn, Fn)) for ps in (-0.1, 0.0, 1e-70)]
    psi_uf = 0.5 * (2 * PSI_MIN) ** (1 / MSH)
    print('S11: psi_s<=1/2: max rel err %.1e (%.1f eps) ; psi_s>1/2: max abs err %.1e (%.1f eps) ; phi where psi>=1e-300: max abs err %.1e (%.1f eps) ; rho_v: %.1e'
          % (e_lo, e_lo / eps_mach, e_hi, e_hi / eps_mach, e_ph, e_ph / eps_mach, e_rv))
    print('     grain states (psi_s=-0.1, 0, 1e-70; phi=0; rho_v=6e-7) back ->', g,
          '; psi < 1e-300 needs psi_s < %.2e, depth ell_s ln(1/(2 psi_s)) = %.1f um at ell_s = 0.643 um'
          % (psi_uf, 0.643 * math.log(1 / (2 * psi_uf))))


def check_s12():
    dw, da, eta = 1e-6, 1e-2, 1e-10
    print('S12: delta_w delta_a = %.0e >= eta_c = %.0e : %s ; delta_w <= delta_max = 1e-5 : %s ; w/psi - 1 at psi = 1/2: %.1e ; delta_w C_g/(rho_r c_r) = %.1e'
          % (dw * da, eta, dw * da >= eta, dw <= 1e-5, dw * 0.5 / 0.5, dw * 1908 / (2900 * 840)))


def check_s13():
    d, xi, ls = sp.symbols('d xi_g ell_s', positive=True)
    m = ls / xi
    psis_flat = 1 - sp.Rational(1, 2) * sp.exp(-d / ls)
    psi_flat = 1 - sp.Rational(1, 2) * (2 - 2 * psis_flat) ** m
    deficit = sp.simplify(sp.integrate(sp.simplify(1 - psi_flat), (d, 0, sp.oo)))
    h = 0.16518e-6
    xi_v = 0.7129 * h
    ell_v = 0.643e-6
    kap = 4e5
    per_area = (xi_v + ell_v ** 2 * kap) / 2
    e0 = 0.2e6 * per_area + 1e-6
    print('S13: flat wall int_0^inf (1 - psi) dd =', deficit,
          '; (xi_g + ell_s^2 kappa)/2 = %.4f um (xi_g/2 = %.4f, ell_s^2 kappa/2 = %.4f) ; e_0 at A_ic/V_i0 = 0.2/um: %.4f'
          % (per_area * 1e6, xi_v / 2 * 1e6, ell_v ** 2 * kap / 2 * 1e6, e0))


def check_s14():
    cxi = 0.7129
    h_cap = 0.16518e-6
    rows = []
    for AV in (0.05e6, 0.2e6, 0.5e6):
        for eps0 in (0.01, 0.05):
            h_req = 2 * (eps0 - 1e-6) / (AV * (cxi + 1))
            opt = '(a) h=%.3f um' % (h_req * 1e6) if h_req >= h_cap else '(c) e_0=%.4f' % (AV * (cxi + 1) * h_cap / 2 + 1e-6)
            rows.append('A/V=%.2f/um eps_0=%.2f: %s' % (AV * 1e-6, eps0, opt))
    print('S14:', ' ; '.join(rows))


def check_s15():
    import pint
    u = pint.UnitRegistry()
    one = u.dimensionless
    rho_i = 919 * u.kg / u.m ** 3
    rho_v = 6e-7 * u.kg / u.m ** 3
    phi, da, w = 0.5 * one, 1e-2 * one, 1 * one
    tt, L = 1 * u.s, 1e-6 * u.m
    Dv = 1.2e-5 * u.m ** 2 / u.s
    T = 200 * u.K
    W = 1.65e-7 * u.m
    phit = 1e-5 / u.s
    Lsub = 2.83e6 * u.J / u.kg
    C = 1e6 * u.J / u.m ** 3 / u.K
    k = 1.2 * u.W / u.m / u.K
    tm = [w * (rho_i * phi + (1 - phi + da) * rho_v) / tt, Dv * (1 - phi) / T * (rho_v * T / L) / L,
          W * (rho_i - rho_v) * phit / L]
    te = [C * T / tt, Lsub * w * (1 - phi + da) * rho_v / tt, k * T / L / L, Lsub * tm[1]]
    um = {str(q.to(u.kg / u.m ** 3 / u.s).units) for q in tm}
    ue = {str(q.to(u.W / u.m ** 3).units) for q in te}
    lower = (rho_i * (1e-14 * one) / ((1e-2 * one) * rho_v)).to(one)
    V, A = 1e-15 * u.m ** 3, 1e-10 * u.m ** 2
    dM = (da * rho_v * V).to(u.kg)
    dM0 = (rho_i * A * (1e-7 * u.m + (6e-7 * u.m) ** 2 * (4e5 / u.m)) / 2 + 1e-6 * rho_i * V).to(u.kg)
    xi_req = (2 * 0.01 * V / A - (6e-7 * u.m) ** 2 * (4e5 / u.m)).to(u.m)
    print('S15: R_m terms:', um, '; R_e terms:', ue, '; delta_a lower bound:', lower.units, '; mass bound:', dM.units,
          '; initial-ice bound:', dM0.units, '; xi_g,req:', xi_req.units)


FUNCS = ['psi_s', 'phi', 'phi_t', 'rho_v', 'T', 'f_i', 'f_g', 'f_r', 'rho_vout', 'S_sh', 'F_r', 'phi_c',
         'D_v', 'sigma_v', 'rho_vs']


def build_result():
    F = sp.Function
    psi_s, phi, phi_t, rho_v, T = [F(n)(*X) for n in ('psi_s', 'phi', 'phi_t', 'rho_v', 'T')]
    f_i, f_g, f_r, rho_vout = [F(n)(*X) for n in ('f_i', 'f_g', 'f_r', 'rho_vout')]
    S_sh, F_r, phi_c, D_v, sigma_v, rho_vs = [F(n) for n in ('S_sh', 'F_r', 'phi_c', 'D_v', 'sigma_v', 'rho_vs')]
    (delta_a, delta_w, rho_i, L_sub, k_i, k_a, k_r, C_g, c_i, rho_r, c_r, T_0, W, a_at, m_sh, psi_min,
     eps_phi, eps_rho, eps_t, T_lo, eta_c, delta_max, Delta_M, rho_vmax, V_p, Delta_M0, A_ic, xi_g, ell_s,
     kappa_gmax, V_i0, eps_0, c_xi, h_cap) = sp.symbols(
        'delta_a delta_w rho_i L_sub k_i k_a k_r C_g c_i rho_r c_r T_0 W a_at m_sh psi_min '
        'eps_phi eps_rho eps_t T_lo eta_c delta_max Delta_M rho_vmax V_p Delta_M0 A_ic xi_g ell_s '
        'kappa_gmax V_i0 eps_0 c_xi h_cap')
    half = sp.Rational(1, 2)
    psi = S_sh(psi_s)
    ph = phi_c(phi)
    w = delta_w + (1 - delta_w) * psi
    D = sp.Derivative
    gradphi = sp.sqrt(D(phi, x) ** 2 + D(phi, y) ** 2 + D(phi, z) ** 2)
    J = [-D_v(T) * (1 - ph) / T * D(rho_v * T, v) + sigma_v(rho_v, T) * a_at * W * (rho_i - rho_v) * phi_t * D(phi, v) / gradphi
         for v in (x, y, z)]
    R_m = -D(w * (rho_i * ph + (1 - ph + delta_a) * rho_v), t) - sum(D(psi * Jv, v) for Jv, v in zip(J, (x, y, z)))
    C = w * ph * rho_i * c_i + w * (1 - ph) * C_g + (1 - w) * rho_r * c_r
    k = w * ph * k_i + w * (1 - ph) * k_a + (1 - w) * k_r
    R_e = -D(C * (T - T_0) + L_sub * w * (1 - ph + delta_a) * rho_v, t) - sum(
        D(-k * D(T, v) + L_sub * psi * Jv, v) for Jv, v in zip(J, (x, y, z)))
    aa = sp.Min(sp.Max(psi_s, 0), half)
    bb = sp.Max(sp.Min(psi_s, 1), half)
    R_S = S_sh(psi_s) - (half * (2 * aa) ** m_sh + half * sp.Max(1 - (2 - 2 * bb) ** m_sh, 0))
    R_F = F_r(psi_s) - (half * (2 - 2 * bb) ** m_sh + half * sp.Max(1 - (2 * aa) ** m_sh, 0))
    R_pc = phi_c(phi) - sp.Min(sp.Max(phi, 0), 1)
    R_fi = f_i - psi * ph
    R_fg = f_g - psi * (1 - ph)
    R_fr = f_r - F_r(psi_s)
    R_rv = rho_vout - sp.Max(rho_v, 0)
    R_inv_s = psi_s - (half * (2 * sp.Min(f_i + f_g, half)) ** (1 / m_sh)
                       + half * sp.Max(1 - (2 * sp.Min(f_r, half)) ** (1 / m_sh), 0))
    R_inv_p = phi - f_i / sp.Max(f_i + f_g, psi_min)
    B_da_up = delta_a - eps_t
    B_da_lo = rho_i * eps_phi / (eps_rho * rho_vs(T_lo)) - delta_a
    B_dw_up = delta_w - delta_max
    B_dw_lo = eta_c / delta_a - delta_w
    B_M = Delta_M - delta_a * rho_vmax * V_p
    B_M0 = Delta_M0 - rho_i * (A_ic * (xi_g + ell_s ** 2 * kappa_gmax) / 2 + delta_w * V_i0)
    B_xi = xi_g - (2 * (eps_0 - delta_w) * V_i0 / A_ic - ell_s ** 2 * kappa_gmax)
    B_xi_mesh = c_xi * h_cap - xi_g
    return (R_m, R_e, R_S, R_F, R_pc, R_fi, R_fg, R_fr, R_rv, R_inv_s, R_inv_p,
            B_da_up, B_da_lo, B_dw_up, B_dw_lo, B_M, B_M0, B_xi, B_xi_mesh)


from sympy.printing.str import StrPrinter


class NoSqrt(StrPrinter):
    def _print_Pow(self, expr, rational=False):
        if expr.exp == sp.S.Half:
            return '(%s)**(1/2)' % self._print(expr.base)
        if expr.exp == -sp.S.Half:
            return '(%s)**(-1/2)' % self._print(expr.base)
        return super()._print_Pow(expr, rational)


def check_result():
    res = build_result()
    s = NoSqrt().doprint(res)
    loc = {n: sp.Function(n) for n in FUNCS}
    loc.update({'Max': sp.Max, 'Min': sp.Min, 'Derivative': sp.Derivative, 'x': x, 'y': y, 'z': z, 't': t})
    syms = set()
    for e in res:
        syms |= {str(q) for q in e.free_symbols}
    for n in syms:
        loc.setdefault(n, sp.Symbol(n))
    back = sp.sympify(s, locals=loc)
    diffs = [sp.simplify(a - b) for a, b in zip(back, res)]
    toks = set(re.findall(r'[A-Za-z_][A-Za-z_0-9]*', s))
    reserved = [n for n in toks if n in ('I', 'E', 'S', 'N', 'O', 'Q', 'beta', 'gamma', 'zeta', 'lambda', 'pi', 'sqrt', 'Abs')]
    allowed = set(FUNCS) | syms | {'Max', 'Min', 'Derivative', 'x', 'y', 'z', 't'}
    print('RESULT: len', len(res), '; parsed minus built:', diffs, '; reserved', reserved,
          '; undeclared', sorted(toks - allowed), '; chars', len(s))
    print('NAMES:', sorted(toks))
    with open('scratch/result.txt', 'w') as fh:
        fh.write(s)


if __name__ == '__main__':
    for f in (check_s1, check_s2, check_s3, check_s4, check_s5, check_s6, check_s7, check_s8, check_s9,
              check_s10, check_s11, check_s12, check_s13, check_s14, check_s15, check_result):
        f()
