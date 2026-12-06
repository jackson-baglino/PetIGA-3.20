"""Checks for S077: anti-trapping reformulated as normal-enhanced diffusion.

Every check function is self-contained and fast. Constants are copied from the
inputs (parameters.json via S071/S050 symbol tables) with their source noted.
"""
import numpy as np
import sympy as sp

# ---------------------------------------------------------------- constants
M_W = 2.9915e-26        # kg, parameters.json (via S071 symbols)
K_B = 1.380649e-23      # J/K, parameters.json
RHO_I = 919.0           # kg/m^3, parameters.json
W_VAL = 1.6518e-7       # m, value rule W = h (S048/S050)
DELTA_A = 1e-5          # S071 S7
C_N = 1e-5              # value rule of this step (S14): c_n = delta_a
EPS_LEAK = 0.01         # S071 A6
ELL_P = 1e-5            # S071 A6 / S048 A5
EPS_F = 0.01            # this step, A4
F_HAT = np.sqrt(2) / 2 * np.log(2)   # S041 S7
TS = [193.15, 233.15, 273.15]
ALPHAS = [1e-4, 1e-3, 1.0]


def D_v(T):
    # Massman 1998 law as written in S071 symbols (claims massman_1998_f7c2-c001, -c007)
    return 0.2178e-4 * (T / 273.15) ** 1.81


def ell_k(T, a):
    return np.sqrt(2 * np.pi * M_W / (K_B * T)) * D_v(T) / a


def _profile(eta):
    from scipy.special import expit
    s2 = np.sqrt(2.0)
    return expit(-s2 * eta), expit(s2 * eta)   # phi_0, 1 - phi_0 (accurate in ice tail)


def _interface_integrals(c_n, delta_a, mode):
    from scipy.integrate import cumulative_trapezoid
    eta = np.linspace(-80, 80, 800001)
    p, u = _profile(eta)
    ag = delta_a + (1 - delta_a) * u
    if mode == 'normal':
        g2 = 2 * p ** 2 * u ** 2
        r = g2 / (g2 + c_n ** 2)
        s = u / (ag + (1 - ag) * r)
    elif mode == 'AT':
        s = u * u / ag
    else:
        s = u
    dphi = -np.sqrt(2) * p * u
    gp = 30 * p ** 2 * u ** 2
    i0 = np.argmin(abs(eta))
    G = cumulative_trapezoid(s, eta, initial=0.0)
    G = G - G[i0]
    Fp = np.trapezoid((1 - s)[eta >= 0], eta[eta >= 0])
    Fm = np.trapezoid(s[eta <= 0], eta[eta <= 0])
    IG = np.trapezoid(gp * dphi * G, eta)
    return Fp, Fm, IG, Fp - IG


def _leak_length(c_n, delta_a, lp, W, mode):
    L = lp / 2 + 40 * W
    xx = np.linspace(-L, L, 1000001)
    eta = (np.abs(xx) - lp / 2) / W
    p, u = _profile(eta)
    ag = delta_a + (1 - delta_a) * u
    if mode == 'normal':
        g2 = 2 * p ** 2 * u ** 2
        r = g2 / (g2 + c_n ** 2)
        M = ag + (1 - ag) * r
    else:
        M = ag
    R = np.trapezoid(1 / M, xx)
    return delta_a * (R - (2 * L - lp))


# ---------------------------------------------------------------- S1
def check_s1():
    x, t = sp.symbols('x t')
    W, w, tau, psi, lam, Uu, G = sp.symbols('W w tau psi lam U G', positive=True)
    phi = sp.Function('phi')(x, t)
    pt = sp.Symbol('pt')
    Rphi = w * tau * (pt + G) - sp.diff(psi * W ** 2 * sp.diff(phi, x), x) \
        + psi * 2 * phi * (1 - phi) * (1 - 2 * phi) - psi * lam * 30 * phi ** 2 * (1 - phi) ** 2 * Uu
    sol = sp.solve(sp.Eq(Rphi, 0), pt)[0]
    has2 = sol.has(sp.Derivative(phi, (x, 2)))
    print('S1: d_t phi from R_phi =', sp.simplify(sol), '; contains d_xx phi:', has2)


# ---------------------------------------------------------------- S2
def check_s2():
    r, t, v, rho_i, rho_v, da = sp.symbols('r t v rho_i rho_v delta_a', real=True)
    P = sp.Function('P')
    xi = r - v * t
    ph = P(xi)
    ag = da + (1 - da) * (1 - ph)
    S = rho_i * ph + ag * rho_v             # storage (w = 1 away from grains), rho_v uniform at leading order
    # -d_t S - d_r J = 0  =>  d_r J = -d_t S = v d_r S  =>  J = v (S - S_ice)
    S_ice = (rho_i * ph + ag * rho_v).subs(ph, 1)
    J = v * (S - S_ice)
    resid = sp.simplify(-sp.diff(S, t) - sp.diff(J, r))
    target = -v * (1 - ph) * (rho_i - (1 - da) * rho_v)
    print('S2: -d_t S - d_r J =', resid, '; J - target =', sp.simplify(J - target))


# ---------------------------------------------------------------- S3
def check_s3():
    p, v, W, rho_i, rho_v, da, D = sp.symbols('p v W rho_i rho_v delta_a D', positive=True)
    a_at = 1 / sp.sqrt(2)
    phit = v * sp.sqrt(2) * p * (1 - p) / W          # d_t phi = -v d_r phi_0, d_r phi_0 = -sqrt2 p(1-p)/W
    J_at = a_at * W * (rho_i - rho_v) * phit * (-1)  # grad phi/|grad phi| = -e_r
    J_tot = -v * (1 - p) * (rho_i - (1 - da) * rho_v)
    J_d = J_tot - J_at
    ag = da + (1 - da) * (1 - p)
    grad = sp.simplify(J_d / (-D * ag))            # d_r rho_v (T uniform)
    grad0 = sp.simplify(grad.subs(da, 0))
    target = v * (rho_i - rho_v) * (1 - p) / D
    print('S3: J_at =', sp.factor(J_at), '; J_d(delta_a=0) =', sp.factor(J_d.subs(da, 0)),
          '; d_r rho_v - v(rho_i-rho_v)(1-phi0)/D =', sp.simplify(grad0 - target))


# ---------------------------------------------------------------- S4
def check_s4():
    a, gx, gy, en = sp.symbols('a g_x g_y epsilon_n', positive=True)
    gvec = sp.Matrix([gx, gy])
    n2 = gx ** 2 + gy ** 2
    M = a * sp.eye(2) + (1 - a) * gvec * gvec.T / (n2 + en ** 2)
    ev = [sp.simplify(e) for e in M.eigenvals().keys()]
    tang = sp.simplify(M * sp.Matrix([-gy, gx]) - a * sp.Matrix([-gy, gx]))
    norm = sp.simplify((M * gvec)[0] / gx)
    gas = sp.simplify(M.subs(a, 1) - sp.eye(2))
    print('S4: eigenvalues', ev, '; M t - a t =', list(tang), '; normal eigenvalue', norm,
          '; M(a_g=1) - I =', list(gas))


# ---------------------------------------------------------------- S5
def check_s5():
    p, v, rho_i, rho_v, da, D, Mn = sp.symbols('p v rho_i rho_v delta_a D M_n', positive=True)
    J_tot = -v * (1 - p) * (rho_i - (1 - da) * rho_v)
    grad = sp.simplify(J_tot / (-D * Mn))
    target = v * (rho_i - rho_v) * (1 - p) / D
    diff = sp.simplify(grad.subs({Mn: 1, da: 0}) - target)
    rel = sp.simplify((grad.subs(Mn, 1) - target) / target)
    print('S5: d_r rho_v =', grad, '; (M_n=1, delta_a=0) minus S3 target =', diff,
          '; relative change from delta_a with M_n=1 =', rel)


# ---------------------------------------------------------------- S6
def check_s6():
    tgt = _interface_integrals(0, 0, 'target')
    at = _interface_integrals(0, DELTA_A, 'AT')
    print('S6: target (S041) Fp=%.8f Fm=%.8f IG=%.8f a_k=%.8f' % tgt)
    print('    S071 anti-trapping with delta_a: Fp=%.8f Fm=%.8f a_k=%.8f' % (at[0], at[1], at[3]))
    for c in [1e-4, 2e-5, 1e-5, 1e-6, 1e-7]:
        Fp, Fm, IG, ak = _interface_integrals(c, DELTA_A, 'normal')
        print('    c_n=%.0e: Fp-F=%.3e (-pi c/4=%.3e) Fm-F=%.4e (pi c/(4 sqrt da)=%.4e) IG-IG0=%.1e a_k-0.5539003=%.3e'
              % (c, Fp - F_HAT, -np.pi * c / 4, Fm - F_HAT, np.pi * c / (4 * np.sqrt(DELTA_A)), IG - tgt[2], ak - 0.5539003))


# ---------------------------------------------------------------- S7
def check_s7():
    x, t = sp.symbols('x t')
    L, rho_i, T0 = sp.symbols('L_sub rho_i T_0')
    w = sp.Function('w')(x)
    psi = sp.Function('psi')(x)
    phi = sp.Function('phi')(x, t)
    rv = sp.Function('rho_v')(x, t)
    T = sp.Function('T')(x, t)
    ag = sp.Function('a_g')(x, t)
    C = sp.Function('C')(x, t)
    k = sp.Function('k')(x, t)
    Jany = sp.Function('J')(x, t)        # any water flux, e.g. the new normal-enhanced one
    Rm = -sp.diff(w * (rho_i * phi + ag * rv), t) - sp.diff(psi * Jany, x)
    Re = -sp.diff(C * (T - T0) + L * w * ag * rv, t) - sp.diff(-k * sp.diff(T, x) + L * psi * Jany, x)
    red = sp.simplify(Re - L * Rm - (-sp.diff(C * (T - T0), t) + L * rho_i * sp.diff(w * phi, t) + sp.diff(k * sp.diff(T, x), x)))
    print('S7: (R_e - L_sub R_m) - [conduction + latent source] =', red, '; J present:', red.has(Jany))
    # tangential mobility a_g: surface-diffusion excess integral unchanged (S041 S14 with q = 1 - phi0)
    from scipy.integrate import quad
    from scipy.special import expit
    Qp = quad(lambda e: (1 - expit(-np.sqrt(2) * e)) - 1, 0, 60)[0]
    Qm = quad(lambda e: 1 - expit(-np.sqrt(2) * e), -60, 0)[0]
    print('    tangential excess Q+ + Q- =', Qp + Qm)


# ---------------------------------------------------------------- S8
def check_s8():
    x, y = sp.symbols('x y', real=True)
    h11, h12, h22, t1, t2, t11, t12, t22 = sp.symbols('h11 h12 h22 t1 t2 t11 t12 t22', real=True)
    p0, p1, p2, p11, p12, p22, s0, s1, s2_, T0 = sp.symbols('p0 p1 p2 p11 p12 p22 s0 s1 s2 T0', real=True)
    da, en = sp.symbols('delta_a epsilon_n', positive=True)
    Dv = sp.Function('D_v')
    rho = (h11 * x ** 2 + 2 * h12 * x * y + h22 * y ** 2) / 2        # first zero: rho = 0, grad rho = 0
    T = T0 + t1 * x + t2 * y + t11 * x ** 2 + t12 * x * y + t22 * y ** 2
    ph = p0 + p1 * x + p2 * y + p11 * x ** 2 + p12 * x * y + p22 * y ** 2
    psi = s0 + s1 * x + s2_ * y
    ag = da + (1 - da) * (1 - ph)                 # interior of the clamp
    gp = sp.Matrix([sp.diff(ph, x), sp.diff(ph, y)])
    g = sp.Matrix([sp.diff(rho * T, x), sp.diff(rho * T, y)])
    M = ag * sp.eye(2) + (1 - ag) * gp * gp.T / (gp.dot(gp) + en ** 2)
    J = -(Dv(T) / T) * M * g
    divF = sp.diff(psi * J[0], x) + sp.diff(psi * J[1], y)
    at0 = divF.subs({x: 0, y: 0})
    H = sp.Matrix([[h11, h12], [h12, h22]])
    M0 = M.subs({x: 0, y: 0})
    target = -(s0 * Dv(T0)) * (M0[0, 0] * H[0, 0] + 2 * M0[0, 1] * H[0, 1] + M0[1, 1] * H[1, 1])
    print('S8: div(psi J) at a first zero minus -psi D_v (M:H) =', sp.simplify(at0 - target))
    rng = np.random.default_rng(0)
    worst = np.inf
    for _ in range(20000):
        a = rng.uniform(1e-5, 1)
        gg = rng.normal(size=2) * 10 ** rng.uniform(-8, 1)
        e = 10 ** rng.uniform(-6, 0)
        Mn = a * np.eye(2) + (1 - a) * np.outer(gg, gg) / (gg @ gg + e ** 2)
        B = rng.normal(size=(2, 2))
        Hn = B @ B.T
        worst = min(worst, np.sum(Mn * Hn) / np.trace(Hn))
    print('    min over 20000 random PSD H of (M:H)/tr H =', '%.3e' % worst, '(>= 0: %s)' % (worst >= 0))


# ---------------------------------------------------------------- S9
def check_s9():
    rng = np.random.default_rng(1)
    n = 400
    L = 9e-5
    xx = np.arange(n) * L / n
    hgrid = L / n
    k = 2 * np.pi / L
    phi = 0.5 + 0.45 * np.sin(k * xx) + 0.04 * np.sin(3 * k * xx + 1)
    psi = 0.6 + 0.39 * np.cos(2 * k * xx)
    T = 200 + 0.5 * np.sin(k * xx + 0.3)
    rv = 6e-7 * (1 + 0.01 * np.sin(k * xx + 2))
    ag = DELTA_A + (1 - DELTA_A) * np.clip(1 - phi, 0, 1)
    dphi = (np.roll(phi, -1) - np.roll(phi, 1)) / (2 * hgrid)
    g = (np.roll(rv * T, -1) - np.roll(rv * T, 1)) / (2 * hgrid)
    en = C_N / W_VAL
    Mn = ag + (1 - ag) * dphi ** 2 / (dphi ** 2 + en ** 2)
    J = -(D_v(T) / T) * Mn * g
    F = psi * J
    FE = -(2.29 * phi + 0.02 * (1 - phi)) * (np.roll(T, -1) - np.roll(T, 1)) / (2 * hgrid) + 2.83e6 * F
    sm = np.sum((np.roll(F, -1) - F) / hgrid) * hgrid
    se = np.sum((np.roll(FE, -1) - FE) / hgrid) * hgrid
    print('S9: periodic sample: int d_x(psi J) = %.2e (scale %.1e) ; int d_x F_E = %.2e (scale %.1e)'
          % (sm, np.max(abs(F)), se, np.max(abs(FE))))


# ---------------------------------------------------------------- S10
def check_s10():
    rng = np.random.default_rng(2)
    worst = np.inf
    for _ in range(20000):
        a = rng.uniform(1e-5, 1)
        gp = rng.normal(size=3) * 10 ** rng.uniform(-8, 2)
        e = 10 ** rng.uniform(-6, 2)
        M = a * np.eye(3) + (1 - a) * np.outer(gp, gp) / (gp @ gp + e ** 2)
        g = rng.normal(size=3)
        worst = min(worst, (g @ M @ g) / (a * g @ g))
    print('S10: min of g.M.g / (a_g |g|^2) over 20000 random cases = %.6f (>= 1: %s)' % (worst, worst >= 1 - 1e-12))


# ---------------------------------------------------------------- S11
def check_s11():
    worst = 0
    out = []
    for T in TS:
        for a in ALPHAS:
            WL = W_VAL / ell_k(T, a)
            e = np.pi * C_N / 4 * WL
            worst = max(worst, e)
            out.append('T=%.2f a=%.0e W/ell_k=%.3e e_kin<=%.2e' % (T, a, WL, e))
    print('S11: ' + ' ; '.join(out) + ' ; max %.2e' % worst)


# ---------------------------------------------------------------- S12
def check_s12():
    dF = np.pi * C_N / (4 * np.sqrt(DELTA_A))
    out = []
    for T in TS:
        for a in ALPHAS:
            WL = W_VAL / ell_k(T, a)
            out.append('T=%.2f a=%.0e jump/(rho_i beta v)=%.2e' % (T, a, (dF - 0) * WL))
    print('S12: dF_-/F_hat = %.3e ; ' % (dF / F_HAT) + ' ; '.join(out))


# ---------------------------------------------------------------- S13
def check_s13():
    Lag = _leak_length(0, DELTA_A, ELL_P, W_VAL, 'ag')
    out = ['S071 (a_g only): shortening %.4e vs sqrt2 W ln(1/da) %.4e' % (ELL_P - Lag, np.sqrt(2) * W_VAL * np.log(1 / DELTA_A))]
    for c in [1e-3, 1e-5, 1e-7, 1e-9]:
        Ln = _leak_length(c, DELTA_A, ELL_P, W_VAL, 'normal')
        form = np.sqrt(2) * W_VAL * np.log(np.sqrt(2) / (c * np.sqrt(DELTA_A)))
        out.append('c_n=%.0e: shortening %.4e formula %.4e' % (c, ELL_P - Ln, form))
    print('S13: ' + ' ; '.join(out))
    Dn = np.sqrt(2) * W_VAL * np.log(np.sqrt(2) / (C_N * np.sqrt(DELTA_A)))
    rows = []
    for T in TS:
        for a in ALPHAS:
            lk = ell_k(T, a)
            rl = DELTA_A * (ELL_P + 2 * lk) / (ELL_P - Dn)
            bound = EPS_LEAK * (ELL_P - Dn) / (ELL_P + 2 * lk)
            lpmin = (2 * lk * DELTA_A + EPS_LEAK * Dn) / (EPS_LEAK - DELTA_A)
            rows.append('T=%.2f a=%.0e r_leak=%.2e da_bound=%.2e lp_min=%.2e' % (T, a, rl, bound, lpmin))
    print('     ln_n = %.3f, Delta_n = %.4e m ; ' % (np.log(np.sqrt(2) / (C_N * np.sqrt(DELTA_A))), Dn) + ' ; '.join(rows))


# ---------------------------------------------------------------- S14
def check_s14():
    lkmax = ell_k(273.15, 1e-4)
    cmax = 4 * EPS_F * F_HAT * np.sqrt(DELTA_A) / np.pi
    X = ELL_P - DELTA_A * (ELL_P + 2 * lkmax) / EPS_LEAK
    cmin = np.sqrt(2 / DELTA_A) * np.exp(-X / (np.sqrt(2) * W_VAL))
    Fp, Fm, IG, ak = _interface_integrals(cmax, DELTA_A, 'normal')
    print('S14: ell_kmax=%.4e ; c_n upper = %.3e (numeric dF_-/F_hat there = %.4f) ; c_n lower = %.2e ; value c_n = %.0e within: %s'
          % (lkmax, cmax, (Fm - F_HAT) / F_HAT, cmin, C_N, cmin < C_N < cmax))


# ---------------------------------------------------------------- S15
def check_s15():
    phi, rv, rho_i, da, w = sp.symbols('phi rho_v rho_i delta_a w')
    ag = da + (1 - da) * (1 - phi)
    S_new = w * (rho_i * phi + ag * rv)
    S_071 = w * (rho_i * phi + (da + (1 - da) * (1 - phi)) * rv)
    p0, p1, r0, r1 = sp.symbols('phi0 phi1 r0 r1')
    Sf = sp.Lambda((phi, rv), S_new)
    defect = sp.factor(Sf(p1, r1) - Sf(p0, r0) - (sp.diff(S_new, phi).subs({phi: p1, rv: r1}) * (p1 - p0)
                                                  + sp.diff(S_new, rv).subs({phi: p1, rv: r1}) * (r1 - r0)))
    print('S15: storage new - S071 =', sp.simplify(S_new - S_071), '; chain-rule defect =', defect)
    # monotonicity of w tau (p + G_lim(p)) in p = d_t phi
    rng = np.random.default_rng(3)
    ok = True
    for _ in range(2000):
        eps_v = 1e-3
        rvs = 10 ** rng.uniform(-7, -2)
        rvv = rvs * 10 ** rng.uniform(-6, 0.1)
        tau = 10 ** rng.uniform(-2, 6)
        ww = 10 ** rng.uniform(-6, 0)
        ps = np.sort(rng.normal(size=2) * 1e-3)
        f = [ww * tau * (q + max(0, eps_v * rvs / rvv - 1) * max(q, 0)) for q in ps]
        ok = ok and f[1] >= f[0]
    print('     w tau (p + G_lim(p)) nondecreasing in p over 2000 cases:', ok)


# ---------------------------------------------------------------- S16
def check_s16():
    m = 5.457
    dw = 1e-6

    def Sm(ps):
        return (2 * np.minimum(np.maximum(ps, 0), 0.5)) ** m * (1 - 0.5 * (2 - 2 * np.maximum(np.minimum(ps, 1), 0.5)) ** m)

    def Sinv(q):
        return 0.5 * (2 * np.minimum(q, 0.5)) ** (1 / m) + 0.5 - 0.5 * (2 - 2 * np.maximum(q, 0.5)) ** (1 / m)

    ps = np.linspace(0.1, 0.9, 801)
    ph = np.linspace(0, 1, 801)
    PS, PH = np.meshgrid(ps, ph)
    w = dw + (1 - dw) * Sm(PS)
    fi, fg = w * PH, w * (1 - PH)
    ps_b = Sinv((fi + fg - dw) / (1 - dw))
    ph_b = fi / (fi + fg)
    print('S16: round trip on 0.1<=psi_s<=0.9: max|psi_s err| = %.1e, max|phi err| = %.1e ; fields: psi_s, phi, rho_v, T (no phi_t)'
          % (np.max(abs(ps_b - PS)), np.max(abs(ph_b - PH))))
    # clamped psi_s: same w, so every equation except R_psis sees the same psi
    print('     S_m(-0.2) = %.1f = S_m(0); S_m(1.2) = %.1f = S_m(1)' % (Sm(np.array(-0.2)), Sm(np.array(1.2))))


# ---------------------------------------------------------------- S17
def check_s17():
    import pint
    ureg = pint.UnitRegistry()
    Q = ureg.Quantity
    D = Q(1.16e-5, 'm^2/s')
    T = Q(200, 'K')
    rv = Q(6e-7, 'kg/m^3')
    grad_phi = Q(1e6, '1/m')
    grad_g = Q(1e-3, 'kg/m^3*K/m')       # grad(rho_v T)
    W = Q(1.65e-7, 'm')
    en = 1e-5 / W
    t1 = D / T * grad_g
    t2 = D / T * (grad_phi * grad_g) * grad_phi / (grad_phi ** 2 + en ** 2)
    rho_i = Q(919, 'kg/m^3')
    dt = Q(1, 's')
    st = rho_i / dt
    divJ = t1 / Q(1, 'm')
    L = Q(2.83e6, 'J/kg')
    k = Q(2.29, 'W/m/K')
    eflux = k * Q(1, 'K/m')
    lflux = L * t1
    ok1 = t1.dimensionality == t2.dimensionality == Q(1, 'kg/m^2/s').dimensionality
    ok2 = st.dimensionality == divJ.dimensionality
    ok3 = eflux.dimensionality == lflux.dimensionality == Q(1, 'W/m^2').dimensionality
    e_kin = (1e-5 * W / Q(1e-4, 'm')).to('dimensionless')
    Dn = (2 ** 0.5 * W * 17.6).to('m')
    print('S17: J terms kg m^-2 s^-1:', ok1, '; R_m terms equal:', ok2, '; F_E terms W m^-2:', ok3,
          '; eps_n =', en.to('1/m').units, '; e_kin', e_kin.units, '; Delta_n', Dn.units)


# ---------------------------------------------------------------- result
def build_result():
    X = '(x, y, z, t)'
    phi = 'phi' + X
    rv = 'rho_v' + X
    T = 'T' + X
    ps = 'psi_s' + X
    Ssh = 'S_sh(%s)' % ps
    w = '(delta_w + (1 - delta_w)*%s)' % Ssh
    ag = 'a_g(%s)' % phi
    ks = ['x', 'y', 'z']
    dphi = {k: 'Derivative(%s, %s)' % (phi, k) for k in ks}
    g = {k: 'Derivative(%s*%s, %s)' % (T, rv, k) for k in ks}
    dot = '(' + ' + '.join('%s*%s' % (dphi[k], g[k]) for k in ks) + ')'
    den = '(' + ' + '.join('%s**2' % dphi[k] for k in ks) + ' + c_n**2/W**2)'
    J = {k: '(-D_v(%s)/%s*(%s*%s + (1 - %s)*%s*%s/%s))' % (T, T, ag, g[k], ag, dot, dphi[k], den) for k in ks}
    R_psis = '%s - pore_mask(x, y, z) - ' % ps + ' - '.join(
        'Derivative(ell_s**2*Derivative(%s, %s), %s)' % (ps, k, k) for k in ks)
    phit = 'Derivative(%s, t)' % phi
    gradpsi = '(' + ' + '.join('Derivative(%s, %s)**2' % (Ssh, k) for k in ks) + ')**(1/2)'
    R_phi = ('%s*tau_phi(%s, %s)*(%s + G_lim(%s, %s, %s)) - ' % (w, T, rv, phit, phit, rv, T)
             + ' - '.join('Derivative(W**2*%s*%s, %s)' % (Ssh, dphi[k], k) for k in ks)
             + ' + 2*%s*%s*(1 - %s)*(1 - 2*%s)' % (Ssh, phi, phi, phi)
             + ' - 30*%s*lam_c(%s)*%s**2*(1 - %s)**2*(%s/rho_vs(%s) - 1)' % (Ssh, T, phi, phi, rv, T)
             + ' - 2**(1/2)*W*cos_theta*%s*(1 - %s)*%s' % (phi, phi, gradpsi))
    R_m = ('-Derivative(%s*(rho_i*%s + %s*%s), t) - ' % (w, phi, ag, rv)
           + ' - '.join('Derivative(%s*%s, %s)' % (Ssh, J[k], k) for k in ks))
    C = '(c_i*rho_i*%s*%s + C_g*%s*(1 - %s) + c_r*rho_r*(1 - %s))' % (w, phi, w, phi, w)
    kk = '(k_i*%s*%s + k_a*%s*(1 - %s) + k_r*(1 - %s))' % (w, phi, w, phi, w)
    R_e = ('-Derivative(%s*(%s - T_0) + L_sub*%s*%s*%s, t) - ' % (C, T, w, ag, rv)
           + ' - '.join('Derivative(-%s*Derivative(%s, %s) + L_sub*%s*%s, %s)' % (kk, T, k, Ssh, J[k], k) for k in ks))
    fi = 'f_i' + X
    fg = 'f_g' + X
    rels = [
        'eps_n - c_n/W',
        'c_n - delta_a',
        'c_n - eps_F*F_hat*delta_a**(1/2)/0.785398163397448',
        'delta_a - eps_leak*(ell_p - 2**(1/2)*W*ln_n)/(ell_p + 2*ell_kmax)',
        'Delta_n - 2**(1/2)*W*ln_n',
        'dak + 0.785398163397448*c_n',
        'dFm - 0.785398163397448*c_n/delta_a**(1/2)',
        'e_kin - 0.785398163397448*c_n*W/ell_k',
        '%s - %s*%s' % (fi, w, phi),
        '%s - %s*(1 - %s)' % (fg, w, phi),
        'f_r%s - (1 - %s)' % (X, w),
        '%s - S_inv((%s + %s - delta_w)/(1 - delta_w))' % (ps, fi, fg),
        '%s - %s/(%s + %s)' % (phi, fi, fi, fg),
    ]
    return '(' + ', '.join([R_psis, R_phi, R_m, R_e] + rels) + ')'


DECLARED = ['x', 'y', 'z', 't', 'Derivative', 'phi', 'rho_v', 'T', 'psi_s', 'S_sh', 'delta_w', 'a_g', 'c_n', 'W',
            'D_v', 'pore_mask', 'ell_s', 'tau_phi', 'G_lim', 'lam_c', 'rho_vs', 'cos_theta', 'rho_i', 'c_i', 'C_g',
            'c_r', 'rho_r', 'k_i', 'k_a', 'k_r', 'T_0', 'L_sub', 'eps_n', 'delta_a', 'eps_F', 'F_hat', 'eps_leak',
            'ell_p', 'ln_n', 'ell_kmax', 'Delta_n', 'dak', 'dFm', 'e_kin', 'ell_k', 'f_i', 'f_g', 'f_r', 'S_inv']


def check_result():
    import re
    s = build_result()
    names = set(re.findall(r'[A-Za-z_][A-Za-z_0-9]*', s))
    undeclared = sorted(names - set(DECLARED))
    bad = sorted(names & {'E', 'e', 'pi', 'I', 'N', 'S', 'O', 'Q', 'beta', 'gamma', 'sqrt', 'exp', 'log', 'Max', 'Min', 'phi_t'})
    from sympy.parsing.sympy_parser import parse_expr
    loc = {n: sp.Function(n) for n in ['phi', 'rho_v', 'T', 'psi_s', 'S_sh', 'a_g', 'D_v', 'pore_mask', 'tau_phi',
                                       'G_lim', 'lam_c', 'rho_vs', 'f_i', 'f_g', 'f_r', 'S_inv']}
    for n in DECLARED:
        if n not in loc and n != 'Derivative':
            loc[n] = sp.Symbol(n)
    loc['Derivative'] = sp.Derivative
    tup = parse_expr(s, local_dict=loc)
    # 1D consistency of the flux: x-component with y, z gradients zero
    x, y, z, t = [loc[n] for n in 'xyzt']
    print('RESULT: len', len(tup), '; undeclared', undeclared, '; reserved/forbidden used', bad, '; chars', len(s),
          '; phi_t-free:', 'phi_t' not in s)
    print(s)


if __name__ == '__main__':
    for f in [check_s1, check_s2, check_s3, check_s4, check_s5, check_s6, check_s7, check_s8, check_s9, check_s10,
              check_s11, check_s12, check_s13, check_s14, check_s15, check_s16, check_s17, check_result]:
        f()
