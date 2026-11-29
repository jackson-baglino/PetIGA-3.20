"""Checks for S071. Each check_sN() runs alone (import check; check.check_sN())."""
import sys
import numpy as np
if not hasattr(np, 'trapz'):
    np.trapz = np.trapezoid
import sympy as sp

# ---- numbers (parameters.json, claims) ----
m_w = 2.9915e-26; k_B = 1.380649e-23; rho_i = 919.0; gamma_iv = 0.109
L_sub = 2.83e6; eps_mach = float(np.finfo(float).eps)
T_lo, T_hi = 193.15, 273.15
eps_chi = 0.04; eps_leak = 0.01; ell_p = 10e-6; R_ref = 24e-6
delta_a = 1e-5; delta_w = 1e-6; xi_g = 0.7129 * 0.16518e-6


def p_ice(T):  # Murphy and Koop 2005 Eq. (7), claim murphy_2005_322a-c001, Pa
    return np.exp(9.550426 - 5723.265 / T + 3.53068 * np.log(T) - 0.00728332 * T)


def rho_vs(T):
    return m_w * p_ice(T) / (k_B * T)


def D_v(T):  # Massman 1998, claims massman_1998_f7c2-c001, -c007, at p = p0 = 1 atm
    return 0.2178e-4 * (T / 273.15) ** 1.81


def beta(T, a):
    return np.sqrt(2 * np.pi * m_w / (k_B * T)) / a


def d0(T):
    return gamma_iv * m_w / (rho_i * k_B * T)


f_th = (eps_chi / 15) ** (1 / 3)

phi, rho, da, w, psi, T, Dv, L, ri = sp.symbols('phi rho_v delta_a w psi T D_v L_sub rho_i', real=True)


def a_g_sym(ph, dlt):
    return dlt + (1 - dlt) * sp.Min(sp.Max(1 - ph, 0), 1)


def check_s1():
    f = sp.lambdify((phi, da), a_g_sym(phi, da), 'numpy')
    ph = np.linspace(-0.3, 1.3, 1601)
    v = np.array([f(p, delta_a) for p in ph])
    print("S1: a_g range on phi in [-0.3,1.3]: min", v.min(), "max", v.max(),
          "; a_g(0)=", f(0.0, delta_a), "a_g(1)=", f(1.0, delta_a),
          "; a_g - (1-phi) - delta_a*phi on [0,1] max:",
          max(abs(f(p, delta_a) - (1 - p) - delta_a * p) for p in np.linspace(0, 1, 101)))


def _fields_1d():
    x, t = sp.symbols('x t', real=True)
    ph = sp.Function('phi')(x, t); rv = sp.Function('rho_v')(x, t); Tt = sp.Function('T')(x, t)
    ps = sp.Function('psi')(x); ww = sp.Function('w')(x); ag = sp.Function('a_g')(x, t)
    return x, t, ph, rv, Tt, ps, ww, ag


def check_s2():
    x, t, ph, rv, Tt, ps, ww, ag = _fields_1d()
    Jx_at = sp.Function('J_at')(x, t)
    Rm = lambda a: -sp.diff(ww * (ri * ph + a * rv), t) - sp.diff(ps * (Jx_at - a * Dv * sp.diff(Tt * rv, x) / Tt), x)
    r050 = -sp.diff(ww * (ri * ph + (1 - ph) * rv), t) - sp.diff(ps * (Jx_at + (ph - 1) * Dv * sp.diff(Tt * rv, x) / Tt), x)
    d = sp.simplify(Rm(1 - ph) - r050)
    print("S2: R_m(a_g -> 1-phi, delta_a=0) - S050 R_m =", d)


def check_s3():
    x, t, ph, rv, Tt, ps, ww, ag = _fields_1d()
    C = sp.Function('C')(x, t); k = sp.Function('k')(x, t); Jx = sp.Function('J')(x, t); T0 = sp.Symbol('T_0')
    Rm = -sp.diff(ww * (ri * ph + ag * rv), t) - sp.diff(ps * Jx, x)
    Re = -sp.diff(C * (Tt - T0) + L * ww * ag * rv, t) - sp.diff(-k * sp.diff(Tt, x) + L * ps * Jx, x)
    target = -sp.diff(C * (Tt - T0), t) + L * ri * sp.diff(ww * ph, t) + sp.diff(k * sp.diff(Tt, x), x)
    print("S3: (R_e - L_sub R_m) - [-d_t(C(T-T_0)) + L_sub rho_i d_t(w phi) + div(k grad T)] =",
          sp.simplify(sp.expand(Re - L * Rm - target)))


def check_s4():
    rng = np.random.default_rng(1)
    N = 256; Lx = 20e-6; dx = Lx / N
    xs = np.arange(N) * dx
    k = 2 * np.pi * np.fft.fftfreq(N, d=dx)
    def per(a, s):
        return a + s * sum(rng.normal() * np.cos(2 * np.pi * m * xs / Lx + rng.uniform(0, 6.28)) for m in range(1, 6)) / 5
    ph = np.clip(per(0.5, 0.6), -0.1, 1.1)
    ag = delta_a + (1 - delta_a) * np.clip(1 - ph, 0, 1)
    rv = per(6e-7, 1e-8); Tf = per(200.0, 0.1); psi_ = np.clip(per(0.8, 0.4), 0, 1)
    ddx = lambda f: np.real(np.fft.ifft(1j * k * np.fft.fft(f)))
    J = -D_v(200.0) * ag * ddx(Tf * rv) / Tf
    FE = -(psi_ * 2.29 + 0.02) * ddx(Tf) + L_sub * psi_ * J
    print("S4: periodic sample: int d_x(psi J) dx = %.2e (scale %.1e) ; int d_x F_E dx = %.2e (scale %.1e)" % (
        np.sum(ddx(psi_ * J)) * dx, np.sum(np.abs(ddx(psi_ * J))) * dx, np.sum(ddx(FE)) * dx, np.sum(np.abs(ddx(FE))) * dx))


def check_s5():
    x, t, ph, rv, Tt, ps, ww, ag = _fields_1d()
    S = ww * (ri * ph + ag * rv)
    dS_drho = sp.diff(S.subs(rv, sp.Symbol('r')), sp.Symbol('r'))
    # first-touch: rho_v = 0, d_x rho_v = 0 at the point; diffusive part of -d_x(psi J_d)
    Jd = -ag * Dv * sp.diff(Tt * rv, x) / Tt
    expr = -sp.diff(ps * Jd, x)
    r0 = sp.Symbol('r0'); r2 = sp.Symbol('r2')
    e = expr.subs(sp.Derivative(rv, (x, 2)), r2).subs(sp.Derivative(rv, x), 0).subs(rv, 0)
    e = sp.simplify(e.doit())
    print("S5: dS/drho_v =", dS_drho, "; min w a_g =", delta_w * delta_a,
          "; -d_x(psi J_d) at rho_v=0, d_x rho_v=0:", e)


def check_s6():
    Gi, Gg = sp.symbols('G_i G_g', positive=True)
    lp, lk, D, d = sp.symbols('ell_p ell_k D_v delta_a', positive=True)
    G_ice = d * D / lp
    G_gas = 1 / (lp / D + 2 * lk / D)
    ratio = sp.simplify(G_ice / G_gas)
    print("S6: G_ice/G_gas =", ratio, "; minus delta_a(1+2 ell_k/ell_p):", sp.simplify(ratio - d * (1 + 2 * lk / lp)))
    # numeric slab with tanh interfaces of width W
    W = 0.16518e-6; xs = np.linspace(-3e-6, ell_p + 3e-6, 400001)
    ph = 0.5 * (np.tanh(xs / (np.sqrt(2) * W)) - np.tanh((xs - ell_p) / (np.sqrt(2) * W)))
    ag = delta_a + (1 - delta_a) * np.clip(1 - ph, 0, 1)
    R = np.trapz(1 / ag, xs) - 6e-6  # remove the 6 um of gas outside
    l_eff = ell_p - np.sqrt(2) * W * np.log(1 / delta_a)
    print("    numeric resistance of the slab * delta_a / ell_p = %.6f ; (ell_p - sqrt2 W ln(1/delta_a))/ell_p = %.6f" % (
        R * delta_a / ell_p, l_eff / ell_p))
    # same with the S039 profile and a thinner slab
    for lp in [3e-6, 5e-6]:
        xs = np.linspace(-3e-6, lp + 3e-6, 400001)
        ph = 0.5 * (np.tanh(xs / (np.sqrt(2) * W)) - np.tanh((xs - lp) / (np.sqrt(2) * W)))
        ag = delta_a + (1 - delta_a) * np.clip(1 - ph, 0, 1)
        R = np.trapz(1 / ag, xs) - 6e-6
        print("    ell_p=%.0e: numeric R delta_a = %.4e m ; ell_p - sqrt2 W ln(1/delta_a) = %.4e m" % (
            lp, R * delta_a, lp - np.sqrt(2) * W * np.log(1 / delta_a)))


def check_s7():
    W = 0.16518e-6
    c_t = np.sqrt(2) * W * np.log(1 / delta_a)
    out = []
    worst = (None, 1.0)
    for a in [1e-4, 1e-3, 1.0]:
        for T in [T_lo, 233.15, T_hi]:
            lk = beta(T, a) * D_v(T)
            b = eps_leak * (ell_p - c_t) / (ell_p + 2 * lk)
            out.append("a=%g T=%.2f ell_k=%.3e bound=%.3e" % (a, T, lk, b))
            if b < worst[1]:
                worst = ((a, T, lk), b)
    (a, T, lk), b = worst
    lpmin = (2 * lk * delta_a + eps_leak * c_t) / (eps_leak - delta_a)
    lk3 = beta(T_hi, 1e-3) * D_v(T_hi)
    print("S7: c_t = sqrt2 W ln(1/delta_a) = %.4e m ;" % c_t, " | ".join(out))
    print("    binding: alpha=%g T=%.2f bound=%.3e ; delta_a=1e-5 leak ratio=%.3e ; thinnest ice with <=1%% leak: %.3e m (alpha=1e-4), %.3e m (alpha=1e-3)" % (
        a, T, b, delta_a * (ell_p + 2 * lk) / (ell_p - c_t), lpmin, (2 * lk3 * delta_a + eps_leak * c_t) / (eps_leak - delta_a)))


def check_s8():
    lb = eps_mach * rho_i / rho_vs(T_lo)
    print("S8: rho_vs(193.15)=%.4e ; lower bound eps_mach rho_i/rho_vs = %.3e ; delta_a/lb = %.1f ; round-off rho_v error in ice at delta_a=1e-5: %.3e of rho_vs(193.15), %.3e of rho_vs(273.15)" % (
        rho_vs(T_lo), lb, delta_a / lb, eps_mach * rho_i / (delta_a * rho_vs(T_lo)), eps_mach * rho_i / (delta_a * rho_vs(T_hi))))


def check_s9():
    for T in [T_lo, 233.15, T_hi]:
        print("S9: T=%.2f d_0=%.4e eps_rho=0.01 d_0/R=%.4e" % (T, d0(T), 0.01 * d0(T) / R_ref))


def check_s10():
    u, f = sp.symbols('u f', positive=True)
    gp = 30 * (1 - u) ** 2 * u ** 2  # g'(phi) at phi = 1 - u
    I = sp.integrate(gp * f / u, (u, 0, f))
    print("S10: int_0^f g'(1-u) f/u du =", sp.expand(I), "; leading 15 f^3 ; f_th =", f_th,
          "; 15 f_th^3 =", 15 * f_th ** 3, "; exact at f_th:", float(I.subs(f, f_th)))
    # with the floor a_g = delta_a + (1-delta_a)u the integrand is smaller
    uu = np.linspace(0, f_th, 200001)
    num = np.trapz(30 * (1 - uu) ** 2 * uu ** 2 * f_th / (delta_a + (1 - delta_a) * uu), uu)
    print("     with floor: %.6e ; max relative rho_v error at a_g=delta_a: eps_rho f_th/delta_a = %.3e (193.15 K), %.3e (273.15 K)" % (
        num, 0.01 * d0(T_lo) / R_ref * f_th / delta_a, 0.01 * d0(T_hi) / R_ref * f_th / delta_a))
    # finding: storage round-off vs the budget
    from scipy.optimize import brentq
    g = lambda T: eps_mach * rho_i - 0.01 * d0(T) / R_ref * rho_vs(T) * f_th
    print("     round-off/budget ratio eps_mach rho_i/(eps_rho rho_vs f_th): %.2f (193.15 K), %.3f (233.15 K), %.4f (273.15 K); equal at T=%.2f K" % (
        eps_mach * rho_i / (0.01 * d0(T_lo) / R_ref * rho_vs(T_lo) * f_th),
        eps_mach * rho_i / (0.01 * d0(233.15) / R_ref * rho_vs(233.15) * f_th),
        eps_mach * rho_i / (0.01 * d0(T_hi) / R_ref * rho_vs(T_hi) * f_th), brentq(g, 180, 273)))


def check_s11():
    p0, p1, r0, r1, wv, d, dt = sp.symbols('phi0 phi1 r0 r1 w delta_a dt')
    S = lambda p, r: wv * (ri * p + (1 - (1 - d) * p) * r)  # unclamped a_g = 1 - (1-delta_a) phi
    rate_cr = wv * ((ri - (1 - d) * r1) * (p1 - p0) / dt + (1 - (1 - d) * p1) * (r1 - r0) / dt)
    defect = sp.factor(sp.expand(S(p1, r1) - S(p0, r0) - dt * rate_cr))
    print("S11: S(new) - S(old) - dt * chain-rule rate =", defect)
    # clamped side: a_g constant
    Sc = lambda p, r: wv * (ri * p + d * r)
    rate_c = wv * (ri * (p1 - p0) / dt + d * (r1 - r0) / dt)
    print("     clamped (a_g = delta_a):", sp.simplify(Sc(p1, r1) - Sc(p0, r0) - dt * rate_c))
    # energy storage, same rule (C linear in phi; latent a_g rho_v)
    T0_, T1, Tr, ci, Cg, Cr = sp.symbols('T0 T1 T_r c_i C_g C_r')
    E = lambda p, r, Tt: (wv * p * ri * ci + wv * (1 - p) * Cg + Cr) * (Tt - Tr) + L * wv * (1 - (1 - d) * p) * r
    rate_E = ((wv * ri * ci - wv * Cg) * (T1 - Tr) * (p1 - p0) + (wv * p1 * ri * ci + wv * (1 - p1) * Cg + Cr) * (T1 - T0_)
              - L * wv * (1 - d) * r1 * (p1 - p0) + L * wv * (1 - (1 - d) * p1) * (r1 - r0)) / dt
    print("     energy:", sp.factor(sp.expand(E(p1, r1, T1) - E(p0, r0, T0_) - dt * rate_E)))


def check_s12():
    rng = np.random.default_rng(3)
    N = 2000
    w_ = rng.uniform(1e-6, 1, N); dphi = rng.uniform(-0.3, 0.3, N); drho = rng.uniform(-2e-7, 2e-7, N)
    dM = np.sum(w_ * (1 - delta_a) * dphi * drho)
    bound = (1 - delta_a) * np.max(np.abs(drho)) * np.sum(w_ * np.abs(dphi))
    moved = rho_i * np.sum(w_ * np.abs(dphi))
    print("S12: |dM| = %.3e <= bound %.3e : %s ; |dM|/(moved ice mass) = %.3e <= max|drho|/rho_i = %.3e ; ceiling rho_vs(273.15)*1.02/rho_i = %.3e" % (
        abs(dM), bound, abs(dM) <= bound, abs(dM) / moved, np.max(np.abs(drho)) / rho_i, rho_vs(T_hi) * 1.02 / rho_i))


def check_s13():
    eps_m, t_r, r_v, P_def, f_s, dt = sp.symbols('epsilon_m t_r r_v P_def f_s Delta_t', positive=True)
    d, em = sp.symbols('delta_a epsilon_mach', positive=True)
    E_def = (1 - d) * t_r * dt * r_v * P_def / (ri * f_s)
    E_ro = em * t_r / dt
    tau_acc = sp.solve(sp.Eq(E_def, eps_m), dt)[0]
    tau_ro = sp.solve(sp.Eq(E_ro, eps_m), dt)[0]
    print("S13: tau_acc =", tau_acc, "; tau_ro =", tau_ro, "; E_def(tau_ro)/eps_m =", sp.simplify(E_def.subs(dt, tau_ro) / eps_m),
          "; equals tau_ro/tau_acc:", sp.simplify(E_def.subs(dt, tau_ro) / eps_m - tau_ro / tau_acc) == 0)
    vals = {eps_m: 1e-6, t_r: 1e5, r_v: 1e-10, P_def: 1e-4, f_s: 0.4, d: 1e-5, em: eps_mach, ri: rho_i}
    ta = float(tau_acc.subs(vals)); tr = float(tau_ro.subs(vals))
    print("     typical: tau_acc = %.3e s, tau_ro = %.3e s, tau_m = Max = %.3e s" % (ta, tr, max(ta, tr)))


def S_m(ps, m):
    c1 = np.minimum(np.maximum(ps, 0), 0.5); c2 = np.maximum(np.minimum(ps, 1), 0.5)
    return 0.5 * (2 * c1) ** m - 0.5 * (2 - 2 * c2) ** m + 0.5


def S_prod(ps, m):
    c1 = np.minimum(np.maximum(ps, 0), 0.5); c2 = np.maximum(np.minimum(ps, 1), 0.5)
    return (2 * c1) ** m * (1 - 0.5 * (2 - 2 * c2) ** m)


def S_inv(p, m):
    return 0.5 * (2 * np.minimum(p, 0.5)) ** (1 / m) + 0.5 - 0.5 * (2 - 2 * np.maximum(p, 0.5)) ** (1 / m)


def check_s14():
    m = 0.643 / 0.11776
    ps = np.linspace(-0.3, 1.3, 3201)
    dprod = np.max(np.abs(S_m(ps, m) - S_prod(ps, m)))
    rng = np.random.default_rng(5)
    pss = rng.uniform(0, 1, 10000); phs = rng.uniform(0, 1, 10000)
    wv = delta_w + (1 - delta_w) * S_prod(pss, m)
    fi = wv * phs; fg = wv * (1 - phs); fr = 1 - wv
    wb = fi + fg
    ps_back = S_inv((wb - delta_w) / (1 - delta_w), m)
    ph_back = fi / (fi + fg)
    mid = (pss > 0.1) & (pss < 0.9)
    worst = pss[np.argmax(np.abs(ps_back - pss))]
    # exact arithmetic round trip with sympy at the worst point
    pS = sp.Rational(str(round(worst, 6))); mS = sp.Rational(643, 117760) * 1000
    psi_ex = (2 * sp.Min(pS, sp.Rational(1, 2))) ** mS * (1 - sp.Rational(1, 2) * (2 - 2 * sp.Max(pS, sp.Rational(1, 2))) ** mS)
    back_ex = sp.Rational(1, 2) * (2 * sp.Min(psi_ex, sp.Rational(1, 2))) ** (1 / mS) + sp.Rational(1, 2) - sp.Rational(1, 2) * (2 - 2 * sp.Max(psi_ex, sp.Rational(1, 2))) ** (1 / mS)
    print("S14: max|sum form - product form| = %.1e ; sum of fractions - 1: %.1e ; round trip psi_s err %.1e (worst at psi_s=%.4f; %.1e on 0.1<psi_s<0.9), phi err %.1e ; exact-arithmetic round trip at worst point: %.1e ; S_inv(S(psi_s)) at psi_s=-0.2,1.2: %.3f, %.3f" % (
        dprod, np.max(np.abs(fi + fg + fr - 1)), np.max(np.abs(ps_back - pss)), worst, np.max(np.abs(ps_back - pss)[mid]),
        np.max(np.abs(ph_back - phs)), float(sp.N(back_ex - pS, 30)), S_inv(S_prod(-0.2, m), m), S_inv(S_prod(1.2, m), m)))


def check_s15():
    dd, xg, dw = sp.symbols('d xi_g delta_w', positive=True)
    one_minus_w = (1 - dw) * sp.Rational(1, 2) * sp.exp(-dd / xg)  # 1 - w on the pore side of a flat wall
    loss = sp.integrate(one_minus_w, (dd, 0, sp.oo))
    print("S15: int_0^oo (1 - w) dd =", sp.simplify(loss))
    # numeric: flat wall psi_s = 1 - exp(-d/ell_s)/2, psi = S_m(psi_s), ice fills the pore side (f_ice0 = 1 for d > 0)
    ell_s = 0.643e-6; m = ell_s / xi_g
    d = np.linspace(0, 40 * xi_g, 400001)
    psis = 1 - 0.5 * np.exp(-d / ell_s)
    wv = delta_w + (1 - delta_w) * S_prod(psis, m)
    lossnum = np.trapz(1 - np.minimum(1, 1 / wv) * wv, d)
    print("     numeric loss / (xi_g/2) = %.6f ; relative loss for a 5 um ice layer on one wall: %.3e" % (
        lossnum / (xi_g / 2), lossnum / 5e-6))


def check_s16():
    import pint
    u = pint.UnitRegistry()
    q = dict(rho_i=919 * u('kg/m^3'), rho_v=6e-7 * u('kg/m^3'), w=1 * u(''), a_g=1 * u(''), phi=0.5 * u(''),
             t=1 * u.s, x=1 * u.m, D_v=1e-5 * u('m^2/s'), T=200 * u.K, W=1.6e-7 * u.m, phi_t=1e-5 / u.s,
             L=2.83e6 * u('J/kg'), C=1e6 * u('J/m^3/K'), k=1 * u('W/m/K'), sigma=1 * u(''))
    Rm_terms = [q['w'] * (q['rho_i'] * q['phi'] + q['a_g'] * q['rho_v']) / q['t'],
                q['a_g'] * q['D_v'] * q['T'] * q['rho_v'] / q['x'] / q['T'] / q['x'],
                q['W'] * q['rho_i'] * q['phi_t'] * q['sigma'] / q['x']]
    Re_terms = [q['C'] * q['T'] / q['t'], q['L'] * q['w'] * q['a_g'] * q['rho_v'] / q['t'],
                q['k'] * q['T'] / q['x'] ** 2, q['L'] * Rm_terms[1]]
    def same(ts):
        return all(tt.to_base_units().units == ts[0].to_base_units().units for tt in ts), ts[0].to_base_units().units
    lk = (2 * np.pi * m_w * u.kg / (k_B * u('J/K') * 273.15 * u.K)) ** 0.5 * 2e-5 * u('m^2/s')
    tau_acc = 1e-6 * q['rho_i'] * 0.4 / (1e5 * u.s * 1e-10 * u('kg/m^3/s') * 1e-4 / u.s)
    tau_ro = eps_mach * 1e5 * u.s / 1e-6
    loss = xi_g * u.m * 1e-10 * u('m^2') / 2
    print("S16: R_m terms same units:", same(Rm_terms), "; R_e:", same(Re_terms),
          "; ell_k:", lk.to_base_units().units, "; eps_mach rho_i/rho_vs:", (eps_mach * q['rho_i'] / q['rho_v']).to_base_units().units,
          "; tau_acc:", tau_acc.to_base_units().units, "; tau_ro:", tau_ro.units, "; V_loss:", loss.to_base_units().units,
          "; d_0/R:", (gamma_iv * u('J/m^2') * m_w * u.kg / (q['rho_i'] * k_B * u('J/K') * q['T']) / (24e-6 * u.m)).to_base_units().units)


def check_result():
    import json
    ans = json.load(open('scratch/answer_expr.json'))
    names = set(ans['declared']) | {'x', 'y', 'z', 't', 'Derivative', 'Max', 'Min', 'Abs'}
    from sympy.parsing.sympy_parser import parse_expr
    loc = {n: sp.Function(n) for n in ans['functions']}
    loc.update({n: sp.Symbol(n) for n in ans['declared'] if n not in ans['functions']})
    loc.update({'Max': sp.Max, 'Min': sp.Min, 'Abs': sp.Abs, 'Derivative': sp.Derivative,
                'x': sp.Symbol('x'), 'y': sp.Symbol('y'), 'z': sp.Symbol('z'), 't': sp.Symbol('t')})
    e = sp.Tuple(*parse_expr(ans['expr'], local_dict=loc, evaluate=False))
    used = {s.name for s in e.free_symbols} | {type(f).__name__ for f in e.atoms(sp.Function) if isinstance(f, sp.core.function.AppliedUndef)}
    print("RESULT: len", len(e), "; undeclared:", sorted(used - names), "; E or e or pi used:",
          [n for n in ('e', 'E', 'pi', 'I') if n in ans['expr'].replace('(', ' ').replace(')', ' ').replace('*', ' ').replace(',', ' ').split()],
          "; chars", len(ans['expr']))


if __name__ == '__main__':
    names = sys.argv[1:] or sorted([n for n in dir() if n.startswith('check_s')], key=lambda n: int(n[7:])) + ['check_result']
    for name in names:
        try:
            globals()[name if name.startswith('check') else 'check_' + name]()
        except Exception as exc:
            print(name, "FAILED:", repr(exc))
