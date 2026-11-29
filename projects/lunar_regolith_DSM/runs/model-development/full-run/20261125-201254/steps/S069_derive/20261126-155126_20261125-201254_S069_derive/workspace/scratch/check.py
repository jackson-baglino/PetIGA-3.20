"""Checks for S069: vapor-gas floor delta_a, its bounds, tolerance, mass defect, output contract."""
import numpy as np
import sympy as sp

# ---------------- constants (parameters.json) and cited laws ----------------
k_B = 1.380649e-23
m_w = 2.9915e-26
rho_i = 919.0
gamma_iv = 0.109
L_sub = 2.83e6
p_atm = 101325.0
EPS = 2.0**-52          # IEEE binary64 machine epsilon
T_lo, T_hi = 193.15, 273.15
R_d = 24e-6             # half of the 48 um sample width
ell_p = 10e-6
eps_leak, eps_chi = 0.01, 0.04
W = 0.16518e-6
h = 0.16518e-6
xi_g = 0.7129 * h
ell_s = 3.89 * h
delta_w = 1e-6
delta_a = 1e-5


def p_ice(T):  # Murphy & Koop 2005 Eq. (7), claim murphy_2005_322a-c001
    return np.exp(9.550426 - 5723.265 / T + 3.53068 * np.log(T) - 0.00728332 * T)


def rho_vs(T):
    return m_w * p_ice(T) / (k_B * T)


def D_v(T):  # Massman 1998, claims massman_1998_f7c2-c001, -c007
    return 2.178e-5 * (101325.0 / p_atm) * (T / 273.15) ** 1.81


def beta(T, a):
    return np.sqrt(2 * np.pi * m_w / (k_B * T)) / a


def d0(T):
    return gamma_iv * m_w / (rho_i * k_B * T)


# symbols
phi, rv, ri, w, da, Dv, T, L, psi = sp.symbols('phi rho_v rho_i w delta_a D_v T L_sub psi', real=True)
x, t = sp.symbols('x t', real=True)


def g_a_expr(ph, d):
    return d + (1 - d) * sp.Min(sp.Max(1 - ph, 0), 1)


def check_s1():
    vals = []
    for p in [-0.3, 0.0, 0.2, 0.5, 0.9, 1.0, 1.4]:
        vals.append(float(g_a_expr(sp.Float(p), sp.Float(delta_a))))
    lin = [float(g_a_expr(sp.Float(p), da).subs(da, delta_a)) - (1 - (1 - delta_a) * p) for p in np.linspace(0, 1, 11)]
    print("S1: g_a at phi=-0.3,0,0.2,0.5,0.9,1,1.4:", ["%.6g" % v for v in vals],
          "; min =", min(vals), "(= delta_a:", min(vals) == delta_a, ") max =", max(vals),
          "; linear 1-(1-delta_a)phi on [0,1], max dev = %.1e" % max(abs(np.array(lin))))


def check_s2():
    P = sp.Function('phi')(x, t)
    RV = sp.Function('rho_v')(x, t)
    ga = da + (1 - da) * (1 - P)          # g_a on 0<phi<1
    storage = w * (ri * P + ga * RV)
    lhs = sp.diff(storage, t)
    dga = sp.diff(da + (1 - da) * (1 - phi), phi)
    rhs = w * (ri + RV * dga) * sp.diff(P, t) + w * ga * sp.diff(RV, t)
    print("S2: d_t[w(rho_i phi + g_a rho_v)] - [w(rho_i + rho_v g_a')phi_t + w g_a rho_v,t] =", sp.simplify(lhs - rhs),
          "; g_a' =", dga, "; storage coefficient of rho_v,t at phi=1:", sp.simplify((w * ga).subs(P, 1)))


def check_s3():
    P = sp.Function('phi')(x, t)
    RV = sp.Function('rho_v')(x, t)
    TT = sp.Function('T')(x, t)
    C = sp.Function('C')(x, t)
    k = sp.Function('k')(x, t)
    J = sp.Function('J')(x, t)
    T0 = sp.Symbol('T_0')
    ga = sp.Function('g_a')(x, t)
    Rm = -sp.diff(w * (ri * P + ga * RV), t) - sp.diff(psi * J, x)
    Re = -sp.diff(C * (TT - T0) + L * w * ga * RV, t) - sp.diff(-k * sp.diff(TT, x) + L * psi * J, x)
    target = -sp.diff(C * (TT - T0), t) + L * ri * sp.diff(w * P, t) + sp.diff(k * sp.diff(TT, x), x)
    print("S3: (R_e - L_sub R_m) - [-d_t(C(T-T_0)) + L_sub rho_i d_t(w phi) + div(k grad T)] =", sp.simplify(sp.expand(Re - L * Rm - target)),
          "; g_a left in difference:", (sp.expand(Re - L * Rm)).has(ga))


def check_s4():
    # periodic 1D sample, spectral derivative; integrals of the flux divergences vanish
    n = 256
    X = np.linspace(0, 48e-6, n, endpoint=False)
    kx = 2 * np.pi * np.fft.fftfreq(n, d=X[1] - X[0])
    dx = lambda f: np.real(np.fft.ifft(1j * kx * np.fft.fft(f)))
    rng = np.random.default_rng(1)
    sm = lambda a: np.real(np.fft.ifft(np.fft.fft(a) * np.exp(-(kx * 2e-6) ** 2)))
    ph = np.clip(0.5 + 3 * sm(rng.standard_normal(n)), 0, 1)
    ps = np.clip(0.7 + 3 * sm(rng.standard_normal(n)), 0, 1)
    Tf = 200 + 0.5 * sm(rng.standard_normal(n))
    rvf = rho_vs(Tf) * (1 + 0.01 * sm(rng.standard_normal(n)))
    ga = delta_a + (1 - delta_a) * np.clip(1 - ph, 0, 1)
    J = -D_v(Tf) * ga / Tf * dx(Tf * rvf)
    k = 1.0 + ph
    FE = -k * dx(Tf) + L_sub * ps * J
    Im = np.sum(dx(ps * J)) * (X[1] - X[0])
    Ie = np.sum(dx(FE)) * (X[1] - X[0])
    print("S4: periodic sample with g_a: int d_x(psi J) dx = %.2e (scale %.1e) ; int d_x F_E dx = %.2e (scale %.1e)"
          % (Im, np.max(abs(ps * J)) * 48e-6, Ie, np.max(abs(FE)) * 48e-6))


def check_s5():
    ga1 = delta_a + (1 - delta_a) * 0.0
    print("S5: storage coefficient w g_a >= delta_w delta_a =", delta_w * delta_a, "; at phi=1, w=1:", ga1,
          "; diffusivity floor delta_a D_v(193.15) = %.3e m^2/s" % (delta_a * D_v(T_lo)))


def check_s6():
    dr, D, b, lp, li = sp.symbols('Delta_rho D_v beta_sub ell_p ell_ice', positive=True)
    q_leak = da * D * dr / li
    q_phys = dr / (2 * b + lp / D)       # sublimation + gas gap + deposition, in series
    ratio = sp.simplify(q_leak / q_phys)
    target = da * (lp + 2 * b * D) / li
    # numeric 1D check of the series resistance: steady flux through gas gap with HK ends
    Dn, bn, ln, drn = 1.16e-5, 84.0, 10e-6, 1e-9
    # unknowns rho_a, rho_b at the gap ends: q = (rho_s1 - rho_a)/b = D (rho_a - rho_b)/l = (rho_b - rho_s2)/b
    A = np.array([[1 / bn + Dn / ln, -Dn / ln], [-Dn / ln, Dn / ln + 1 / bn]])
    rhs = np.array([drn / bn, 0.0])
    ra, rb = np.linalg.solve(A, rhs)
    qn = (drn - ra) / bn
    print("S6: q_leak/q_phys - delta_a(ell_p + 2 ell_k)/ell_ice =", sp.simplify(ratio - target),
          "; numeric series flux / formula = %.12f" % (qn / (drn / (2 * bn + ln / Dn))))


def check_s7():
    Ts = np.array([193.15, 233.15, 273.15])
    lk = beta(Ts, 1e-4) * D_v(Ts)
    lk3 = beta(Ts, 1e-3) * D_v(Ts)
    lkmax = beta(T_hi, 1e-4) * D_v(T_hi)
    bound = lambda lp, l: eps_leak * lp / (lp + 2 * l)
    print("S7: ell_k(alpha=1e-4) at 193,233,273 K = %s m (max at 273.15 K: %.4e)" % (np.array2string(lk, precision=4), lkmax),
          "; delta_a,max(ell_p=10um) = %.4e" % bound(10e-6, lkmax),
          "; alpha_c=1e-3: %.4e" % bound(10e-6, lk3[-1]),
          "; ell_p = 5, 10, 100 um: %s" % ", ".join("%.3e" % bound(l, lkmax) for l in [5e-6, 10e-6, 100e-6]),
          "; smallest ell_p for delta_a=1e-5: %.3e m" % (2 * lkmax * delta_a / (eps_leak - delta_a)))


def check_s8():
    e = [0.01 * d0(T_) / R_d for T_ in (193.15, 233.15, 273.15)]
    print("S8: d_0(193.15) = %.4e m ; eps_rho at 193.15, 233.15, 273.15 K = %s" % (d0(193.15), ", ".join("%.4e" % v for v in e)))


def check_s9():
    # 1D slab -D g e'' = r on (-R, R), e(+-R)=0, uniform r: max e = r R^2/(2 D g) <= r R^2/(D g)
    n = 2001
    X = np.linspace(-R_d, R_d, n)
    hh = X[1] - X[0]
    D, g, r = D_v(T_lo), 0.3, 1e-9
    main = 2 * np.ones(n - 2)
    off = -np.ones(n - 3)
    A = (D * g / hh ** 2) * (np.diag(main) + np.diag(off, 1) + np.diag(off, -1))
    e = np.linalg.solve(A, r * np.ones(n - 2))
    print("S9: slab max error = %.4e ; r R^2/(2 D g) = %.4e ; bound r R^2/(D g) = %.4e ; within bound: %s"
          % (e.max(), r * R_d ** 2 / (2 * D * g), r * R_d ** 2 / (D * g), e.max() <= r * R_d ** 2 / (D * g)))


def check_s10():
    f, g, p = sp.symbols('f g p', positive=True)
    # contribution of the relaxed region phi > 1-f: int 30 phi^2 (1-phi)^2 * (f/(1-phi)) dphi, (1-phi)=g
    exact = sp.integrate(30 * (1 - g) ** 2 * g ** 2 * f / g, (g, 0, f))
    bound = 15 * f ** 3
    full = sp.integrate(30 * p ** 2 * (1 - p) ** 2, (p, 0, 1))
    fth = (eps_chi / 15) ** (1 / 3)
    print("S10: int g'(phi) dphi over (0,1) =", full, "; relaxed-region integral =", sp.factor(exact),
          "; bound 15 f^3 - exact =", sp.factor(sp.expand(bound - exact)), "(>= 0 for 0<f<1)",
          "; f_th = (eps_chi/15)^(1/3) = %.5f ; exact contribution at f_th = %.4f" % (fth, float(exact.subs(f, fth))))


def tol_abs(Tl):
    fth = (eps_chi / 15) ** (1 / 3)
    return 0.01 * d0(Tl) / R_d * fth * rho_vs(Tl) * D_v(Tl) / R_d ** 2


def check_s11():
    fth = (eps_chi / 15) ** (1 / 3)
    epsr = 0.01 * d0(T_lo) / R_d
    print("S11: tau_m(193.15) = %.4e, tau_m(233.15) = %.4e, tau_m(273.15) = %.4e kg m^-3 s^-1"
          % (tol_abs(193.15), tol_abs(233.15), tol_abs(273.15)),
          "; relaxed error at g=f_th: %.4e (= eps_rho %.4e)" % (tol_abs(T_lo) * R_d ** 2 / (fth * D_v(T_lo) * rho_vs(T_lo)), epsr),
          "; delta_a,min^A = eps_rho f_th = %.4e" % (epsr * fth))


def check_s12():
    epsr = 0.01 * d0(T_lo) / R_d
    q = rho_vs(T_lo) / rho_i
    out = []
    for K in (1.0, 100.0):
        fR = 1 / (1 + (epsr / (K * EPS) - 1) * q)
        daR = K * EPS / q / (1 - K * EPS)
        out.append("K=%g: f_th^R=%.4f (15 f^3=%.3f), delta_a,min^R=%.4e" % (K, fR, 15 * fR ** 3, daR))
    print("S12: rho_vs/rho_i at 193.15 K = %.4e ; eps_rho/eps_mach = %.4e ;" % (q, epsr / EPS), " ; ".join(out))


def check_s13():
    fth = (eps_chi / 15) ** (1 / 3)
    epsr = 0.01 * d0(T_lo) / R_d
    damin = max(EPS * rho_i / rho_vs(T_lo), epsr * fth)
    damax = eps_leak * ell_p / (ell_p + 2 * beta(T_hi, 1e-4) * D_v(T_hi))
    ratios = []
    for Tl in (193.15, 213.15, 233.15, 253.15, 272.15):
        for a in (1e-4, 1e-3, 1.0):
            Th = Tl + 1.0
            # round-off of an R_m row: diffusion stencil terms and the fastest ice storage term
            r_ro = EPS * (D_v(Th) * rho_vs(Th) * (1 + 0.0121) / h ** 2 + rho_vs(Th) / (beta(Th, a) * W))
            ratios.append(tol_abs(Tl) / r_ro)
    print("S13: delta_a,min = %.4e ; delta_a,max = %.4e ; choice delta_a = %.1e inside: %s ; margins %.1f (upper), %.1f (lower)"
          % (damin, damax, delta_a, damin <= delta_a <= damax, damax / delta_a, delta_a / damin),
          "; tau_m / round-off over T_lo in 193..272 K, alpha 1e-4..1: min %.3e max %.3e" % (min(ratios), max(ratios)))


def check_s14():
    fth = (eps_chi / 15) ** (1 / 3)
    epsr = 0.01 * d0(T_lo) / R_d
    gg = np.linspace(delta_a, fth, 10001)
    pt = 30 * (1 - gg) ** 2 * gg ** 2 * epsr * fth / gg
    C_min = 1.3e6   # J m^-3 K^-1, lower end of ice/grain mixture (ice rho c = 1.8e6)
    dT = L_sub * fth * epsr * rho_vs(273.15) / C_min
    print("S14: bulk-ice rho_v relative error eps_rho f_th/delta_a = %.4e ; max pointwise drive error g'(phi) dU in relaxed region = %.4e (= %.3f eps_rho; at interface centre g'=1.875)"
          % (epsr * fth / delta_a, pt.max(), pt.max() / epsr),
          "; latent-storage temperature error <= %.2e K" % dT)


def check_s15():
    r0, r1, p0, p1 = sp.symbols('rho_v0 rho_v1 phi0 phi1', real=True)
    ga = lambda p: da + (1 - da) * (1 - p)
    m = lambda p, r: ri * p + ga(p) * r
    exact = w * (m(p1, r1) - m(p0, r0))
    chain = w * ((ri + r1 * sp.diff(ga(phi), phi)) * (p1 - p0) + ga(p1) * (r1 - r0))
    defect = sp.factor(sp.expand(exact - chain))
    rvmax = rho_vs(T_hi) * (1 + 0.0121)
    print("S15: exact storage change - chain rule (new-time coefficients) =", defect,
          "; target (1-delta_a) w Delta_rho Delta_phi - defect =", sp.simplify(defect - (1 - da) * w * (r1 - r0) * (p1 - p0)),
          "; eta_m = rho_v,max/rho_i = %.3e" % (rvmax / rho_i))


def check_s16():
    d, xi, dw = sp.symbols('d xi_g delta_w', positive=True)
    psi_pore = 1 - sp.Rational(1, 2) * sp.exp(-d / xi)
    wpore = dw + (1 - dw) * psi_pore
    loss = sp.integrate(1 - wpore, (d, 0, sp.oo))
    # numeric: S_m(psi_s) on a flat wall, psi_s = 1 - exp(-d/ell_s)/2
    m = ell_s / xi_g
    dd = np.linspace(0, 40 * xi_g, 400001)
    ps = 1 - 0.5 * np.exp(-dd / ell_s)
    S = 1 - 0.5 * (2 - 2 * ps) ** m
    wn = delta_w + (1 - delta_w) * S
    num = np.trapezoid(np.maximum(0, 1 - wn), dd)
    print("S16: int_0^inf Max(0, 1 - w) dd =", sp.simplify(loss), "; numeric with S_m(psi_s): %.6e vs (1-delta_w) xi_g/2 = %.6e"
          % (num, (1 - delta_w) * xi_g / 2), "; relative to ice of thickness ell_p: %.3e" % ((1 - delta_w) * xi_g / 2 / ell_p))


def S_prod(ps, m):
    a = np.minimum(np.maximum(ps, 0.0), 0.5)
    b = np.maximum(np.minimum(ps, 1.0), 0.5)
    return (2 * a) ** m * (2 - (2 - 2 * b) ** m) / 2


def S_inv(p, m):
    a = np.minimum(p, 0.5)
    b = np.maximum(p, 0.5)
    return (2 * a) ** (1 / m) * (2 - (2 - 2 * b) ** (1 / m)) / 2


def check_s17():
    ps_ = sp.Symbol('psi_s')
    msym = sp.Symbol('m_sh')
    expr = (2 * sp.Min(sp.Max(ps_, 0), sp.Rational(1, 2))) ** msym * (2 - (2 - 2 * sp.Max(sp.Min(ps_, 1), sp.Rational(1, 2))) ** msym) / 2
    printed = str(expr)
    reparsed = sp.sympify(printed, locals={'psi_s': ps_, 'm_sh': msym})
    n_add_top = isinstance(reparsed, sp.Add)
    m = ell_s / xi_g
    # S050 form evaluated in two term orders
    def s050_orders(p):
        a = min(max(p, 0.0), 0.5); b = max(min(p, 1.0), 0.5)
        A = 0.5 * (2 * a) ** m; B = 0.5 * (2 - 2 * b) ** m
        return (A - B) + 0.5, A + (0.5 - B), (0.5 - B) + A
    deep = 1e-4
    o = s050_orders(deep)
    exactv = 0.5 * (2 * deep) ** m
    pr = S_prod(np.array([deep]), m)[0]
    pr2 = (2 - (2 - 2 * 0.5) ** m) * (2 * deep) ** m / 2
    print("S17: printed form:", printed, "; top-level Add after reparse:", n_add_top,
          "; parse round trip diff:", sp.simplify(reparsed - expr),
          "; psi_s=1e-4: exact %.6e ; S050 orders %.3e, %.3e, %.3e ; product form %.6e (rel err %.1e), reordered %.6e"
          % (exactv, o[0], o[1], o[2], pr, abs(pr / exactv - 1), pr2))


def check_s18():
    m = ell_s / xi_g
    rng = np.random.default_rng(3)
    ps = np.concatenate([rng.uniform(0, 1, 20000), np.linspace(0, 1, 2001)])
    ph = np.concatenate([rng.uniform(0, 1, 20000), np.linspace(0, 1, 2001)])
    psi_ = S_prod(ps, m)
    w_ = delta_w + (1 - delta_w) * psi_
    gc = np.minimum(np.maximum(1 - ph, 0), 1)
    fi = w_ * (1 - gc)
    fg = w_ * gc
    w2 = fi + fg
    ph2 = fi / w2
    psi2 = (w2 - delta_w) / (1 - delta_w)
    ps2 = S_inv(psi2, m)
    # derivative of S_m for the stated round-off bound
    Sp = np.where(ps <= 0.5, m * (2 * ps) ** (m - 1), m * (2 - 2 * ps) ** (m - 1))
    bound = 4 * EPS / np.maximum(Sp, 1e-300)
    errw = np.max(abs(w2 - w_) / w_)
    errphi = np.max(abs(ph2 - ph))
    errpsi = np.max(abs(psi2 - psi_))
    viol = np.sum(abs(ps2 - ps) > np.minimum(bound, 1.0) + 4 * EPS)
    ok = abs(ps2 - ps) <= 1e-10
    print("S18: round trip: max rel err w %.1e, phi %.1e, psi %.1e ; psi_s within 4 eps/S_m' bound violations: %d of %d ; psi_s err <= 1e-10 where S_m' >= 1e-5: %s ; grain point psi_s=0: f_i=%.1e f_g=%.1e f_r=%.6f"
          % (errw, errphi, errpsi, viol, ps.size, bool(np.all(ok[Sp >= 1e-5])),
             0.0, delta_w * 1.0, 1 - delta_w))


def check_s19():
    import pint
    u = pint.UnitRegistry()
    q = {
        'rho_i': 919 * u.kg / u.m ** 3, 'rho_v': 6e-7 * u.kg / u.m ** 3, 'phi_t': 1e-5 / u.s, 'rho_vt': 1e-12 * u.kg / u.m ** 3 / u.s,
        'D': 1.16e-5 * u.m ** 2 / u.s, 'T': 200 * u.K, 'L': 2.83e6 * u.J / u.kg, 'k': 1.2 * u.W / u.m / u.K, 'C': 1e6 * u.J / u.m ** 3 / u.K,
        'len': 1e-7 * u.m, 'W': 1.65e-7 * u.m, 'beta': 8.4 * u.s / u.m, 'R': 24e-6 * u.m, 'ellp': 1e-5 * u.m, 'xi': 1.2e-7 * u.m,
        'mw': 2.99e-26 * u.kg, 'kB': 1.38e-23 * u.J / u.K, 'gam': 0.109 * u.J / u.m ** 2,
    }
    Rm = [q['rho_i'] * q['phi_t'], q['rho_v'] * q['phi_t'], q['rho_vt'], q['D'] * q['rho_v'] / q['len'] ** 2,
          q['W'] * q['rho_i'] * q['phi_t'] / q['len']]
    Re = [q['C'] * q['T'] / u.s, q['L'] * q['rho_vt'], q['k'] * q['T'] / q['len'] ** 2, q['L'] * q['D'] * q['rho_v'] / q['len'] ** 2]
    ok_m = all(r.to('kg/m^3/s').dimensionality == Rm[0].dimensionality for r in Rm)
    ok_e = all(r.to('W/m^3').dimensionality == Re[0].dimensionality for r in Re)
    lk = (q['beta'] * q['D']).to('m')
    ratio = (q['ellp'] / (q['ellp'] + 2 * lk)).to('dimensionless')
    d0q = (q['gam'] * q['mw'] / (q['rho_i'] * q['kB'] * q['T'])).to('m')
    epsr = (0.01 * d0q / q['R']).to('dimensionless')
    tau = (epsr * q['rho_v'] * q['D'] / q['R'] ** 2).to('kg/m^3/s')
    beta_u = (u.Quantity(np.sqrt(2 * np.pi), '') * (q['mw'] / (q['kB'] * q['T'])) ** 0.5).to('s/m')
    col = (EPS * q['rho_i'] / q['rho_v']).to('dimensionless')
    loss = ((1 - delta_w) * q['xi'] / 2).to('m')
    print("S19: R_m terms in kg m^-3 s^-1:", ok_m, "; R_e terms in W m^-3:", ok_e, "; ell_k:", lk.units, "; leak ratio:", ratio.units,
          "; eps_rho:", epsr.units, "; tau_m:", tau.units, "; beta_sub:", beta_u.units, "; column ratio:", col.units, "; loss per area:", loss.units)


if __name__ == '__main__':
    for f in [check_s1, check_s2, check_s3, check_s4, check_s5, check_s6, check_s7, check_s8, check_s9, check_s10,
              check_s11, check_s12, check_s13, check_s14, check_s15, check_s16, check_s17, check_s18, check_s19]:
        try:
            f()
        except Exception as e:
            print(f.__name__, "FAILED:", repr(e))
