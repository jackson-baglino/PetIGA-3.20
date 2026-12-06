"""Checks for S038: sharp-interface free-boundary problem, its nondimensional form and its scales."""
import math
import sympy as sp
import pint

ureg = pint.UnitRegistry()
Q = ureg.Quantity

# ---------------- parameters.json ----------------
P = dict(rho_i=919.0, k_i=2.29, c_i=1960.0, M_a=0.0289644, k_a=0.02, c_a=1044.0,
         rho_r=2900.0, k_r=1.7, c_r=840.0, L_sub=2.83e6, gamma_iv=0.109, m_w=2.9915e-26,
         k_B=1.380649e-23, N_A=6.02214076e23, p_gas=101325.0)
# ---------------- literature ----------------
# Murphy and Koop 2005 Eq. (7) (murphy_2005_322a-c001), T in K, p in Pa, T > 110 K
b0, b1, b2, b3 = 9.550426, -5723.265, 3.53068, -0.00728332
# Massman 1998 (massman_1998_f7c2-c001, -c004, -c006, -c003)
D_M = 0.2178e-4  # m^2/s (0.2178 cm^2/s)
T_M = 273.15
p_M = 101325.0
alpha_D = 1.81


def p_ice(T):
    return math.exp(b0 + b1 / T + b2 * math.log(T) + b3 * T)


def rho_vs(T):
    return P['m_w'] * p_ice(T) / (P['k_B'] * T)


def D_v(T, p=P['p_gas']):
    return D_M * (p_M / p) * (T / T_M) ** alpha_D


def d_0(T):
    return P['gamma_iv'] * P['m_w'] / (P['rho_i'] * P['k_B'] * T)


def beta_sub(T, ac):
    return math.sqrt(2 * math.pi * P['m_w'] / (P['k_B'] * T)) / ac


# ---------------- symbolic set-up ----------------
x, y, z, t = sp.symbols('x y z t', real=True)
X = (x, y, z)
args = (x, y, z, t)
rho_v = sp.Function('rho_v')(*args)
T_g = sp.Function('T_g')(*args)
T_i = sp.Function('T_i')(*args)
T_r = sp.Function('T_r')(*args)
v_n = sp.Function('v_n')(*args)
chi = sp.Function('chi')(*args)
n = [sp.Function(f'n_{c}')(*args) for c in 'xyz']
m = [sp.Function(f'm_{c}')(*args) for c in 'xyz']
D_vf = sp.Function('D_v')
rho_vsf = sp.Function('rho_vs')
(rho_i, k_i, c_i, k_a, k_r, rho_r, c_r, L_sub, gamma_iv, m_w, k_B, alpha_c, T_ref, C_g,
 gamma_rv, gamma_ri, p_gas, p_M_s, T_M_s, D_M_s, M_a, c_a, N_A) = sp.symbols(
    'rho_i k_i c_i k_a k_r rho_r c_r L_sub gamma_iv m_w k_B alpha_c T_ref C_g '
    'gamma_rv gamma_ri p_gas p_M T_M D_M M_a c_a N_A', positive=True)
TWO_PI = sp.Float(2 * math.pi, 16)


def grad(f):
    return [sp.Derivative(f, c) for c in X]


def div(F):
    return sum(sp.Derivative(Fc, c) for Fc, c in zip(F, X))


def dot(a, b):
    return sum(ai * bi for ai, bi in zip(a, b))


# full mole-fraction flux of vapor in air at uniform p
xv = rho_v * k_B * T_g / (m_w * p_gas)          # mole fraction
cn = p_gas / (k_B * T_g)                         # number density of gas
j_full = [-m_w * cn * D_vf(T_g) * sp.diff(xv, c) for c in X]
j = [-(D_vf(T_g) / T_g) * sp.Derivative(rho_v * T_g, c) for c in X]
d0_expr = gamma_iv * m_w / (rho_i * k_B * T_g)
beta_expr = (TWO_PI * m_w / (k_B * T_g)) ** sp.Rational(1, 2) / alpha_c
C_i = rho_i * c_i
C_r = rho_r * c_r


def check_s1():
    """Mole-fraction Fick flux equals -(D/T) grad(rho_v T) and splits into Fick + thermal term."""
    for a, b in zip(j_full, j):
        assert sp.simplify(a - b.doit()) == 0
    split = [-D_vf(T_g) * sp.diff(rho_v, c) - D_vf(T_g) * rho_v / T_g * sp.diff(T_g, c) for c in X]
    for a, b in zip(j, split):
        assert sp.simplify(a.doit() - b) == 0
    # units: rho_v k_B T/(m_w p) dimensionless; j in kg m^-2 s^-1
    xv_u = Q(1e-6, 'kg/m^3') * Q(1.38e-23, 'J/K') * Q(200, 'K') / (Q(3e-26, 'kg') * Q(1e5, 'Pa'))
    ju = Q(2e-5, 'm^2/s') / Q(200, 'K') * Q(1e-6, 'kg/m^3') * Q(200, 'K') / Q(1, 'm')
    print('S1: full mole-fraction flux = -(D/T) grad(rho_v T) = -D grad rho_v - D rho_v grad T/T: OK;',
          'x_v units', xv_u.to_base_units().units, '; j units', ju.to('kg/m^2/s').units)


def check_s2():
    """Extra (thermal) term relative to the Fick term in a temperature gradient: 1/(L m_w/(k_B T) - 1)."""
    Ts = sp.symbols('T', positive=True)
    # rho_vs ~ exp(-L m_w/(k_B T))/T times const (Clausius-Clapeyron, ideal gas)
    dlnr = L_sub * m_w / (k_B * Ts ** 2) - 1 / Ts
    ratio = sp.simplify((1 / Ts) / dlnr)
    print('S2: ratio (thermal term)/(Fick term) =', ratio)
    for T in (193.15, 273.15):
        cc = float(ratio.subs({L_sub: P['L_sub'], m_w: P['m_w'], k_B: P['k_B'], Ts: T}))
        # same ratio from the cited law itself (numerical derivative)
        h = 1e-3
        dln = (math.log(rho_vs(T + h)) - math.log(rho_vs(T - h))) / (2 * h)
        print(f'   T={T}: Clausius-Clapeyron ratio {cc:.4f}; Murphy-Koop ratio {1/(T*dln):.4f}')


def check_s3():
    """Vapor mass balance: conservation form, units."""
    R1 = sp.Derivative(rho_v, t) + div(j)
    print('S3: R1 =', R1)
    u1 = Q(1e-6, 'kg/m^3') / Q(1, 's')
    u2 = Q(1e-6, 'kg/m^2/s') / Q(1, 'm')
    assert u1.dimensionality == u2.dimensionality
    print('   terms in', u1.to_base_units().units)


def check_s4():
    """Energy equations in gas, ice, grain: conservation form and units."""
    R2 = C_g * sp.Derivative(T_g, t) + L_sub * sp.Derivative(rho_v, t) - div([k_a * g for g in grad(T_g)]) + L_sub * div(j)
    R3 = C_i * sp.Derivative(T_i, t) - div([k_i * g for g in grad(T_i)])
    R4 = C_r * sp.Derivative(T_r, t) - div([k_r * g for g in grad(T_r)])
    # gas equation reduces to C_g T_t = div(k_a grad T) using R1
    R1 = sp.Derivative(rho_v, t) + div(j)
    red = sp.simplify(R2 - L_sub * R1 - (C_g * sp.Derivative(T_g, t) - div([k_a * g for g in grad(T_g)])))
    assert red == 0
    terms = [Q(1.8e6, 'J/m^3/K') * Q(1, 'K/s'), Q(2.83e6, 'J/kg') * Q(1, 'kg/m^3/s'),
             Q(2.29, 'W/m/K') * Q(1, 'K/m^2'), Q(2.83e6, 'J/kg') * Q(1, 'kg/m^2/s') / Q(1, 'm')]
    for q in terms:
        assert q.dimensionality == terms[0].dimensionality
    print('S4: R2 - L*R1 = C_g T_t - div(k_a grad T): reduction OK; all terms in', terms[0].to('W/m^3').units)


def check_s5():
    """Gibbs-Thomson / Hertz-Knudsen condition units and d_0, beta_sub definitions."""
    a3 = Q(P['m_w'], 'kg') / Q(P['rho_i'], 'kg/m^3')
    d0 = Q(P['gamma_iv'], 'J/m^2') * a3 / (Q(P['k_B'], 'J/K') * Q(193.15, 'K'))
    beta = (2 * math.pi * Q(P['m_w'], 'kg') / (Q(P['k_B'], 'J/K') * Q(193.15, 'K'))) ** 0.5
    t1 = Q(1e-6, 'kg/m^3')
    t2 = Q(1e-6, 'kg/m^3') * d0 * Q(1e6, '1/m')
    t3 = Q(P['rho_i'], 'kg/m^3') * beta.to('s/m') * Q(1e-9, 'm/s')
    for q in (t2, t3):
        assert q.dimensionality == t1.dimensionality
    print('S5: d_0 =', d0.to('m'), '; beta_sub(alpha=1) =', beta.to('s/m'), '; all GT/HK terms in kg/m^3')


def check_s6():
    """Mass balance with density jump: 1D Leibniz check of total water conservation."""
    s = sp.Function('s')(t)
    Lb = sp.symbols('L_b', positive=True)
    xx = sp.symbols('xx')
    rv = sp.Function('rv')(xx, t)
    jf = sp.Function('jf')(xx, t)
    # d/dt [ int_0^s rho_i dx + int_s^L rho_v dx ] with drho_v/dt = -dj/dx
    dM = rho_i * sp.diff(s, t) - rv.subs(xx, s) * sp.diff(s, t) - (jf.subs(xx, Lb) - jf.subs(xx, s))
    # closed end j(L)=0; jump (rho_i - rho_v) v_n + j.n = 0 with n = +x, v_n = ds/dt
    dM = dM.subs(jf.subs(xx, Lb), 0)
    dM = dM.subs(jf.subs(xx, s), -(rho_i - rv.subs(xx, s)) * sp.diff(s, t))
    assert sp.simplify(dM) == 0
    print('S6: dM/dt =', sp.simplify(dM), '(water mass conserved with (rho_i - rho_v) v_n + j.n = 0)')


def check_s7():
    """Energy jump with T_ref-referenced term: 1D Leibniz check of total energy conservation."""
    s = sp.Function('s')(t)
    Lb = sp.symbols('L_b', positive=True)
    xx = sp.symbols('xx')
    Ti = sp.Function('Ti')(xx, t)
    Tg = sp.Function('Tg')(xx, t)
    rv = sp.Function('rv')(xx, t)
    jf = sp.Function('jf')(xx, t)
    Ts = sp.symbols('T_s')  # common interface temperature
    sd = sp.diff(s, t)
    Fi = lambda X_: -k_i * sp.diff(Ti, xx).subs(xx, X_)
    Fg = lambda X_: (-k_a * sp.diff(Tg, xx) + L_sub * jf).subs(xx, X_)
    # dE/dt = boundary terms from Leibniz + interior conservation, closed outer ends (F=0 at 0 and L)
    dE = (C_i * (Ts - T_ref) * sd - (C_g * (Ts - T_ref) + L_sub * rv.subs(xx, s)) * sd
          - (Fi(s) - 0) - (0 - Fg(s)))
    dE = dE.subs(jf.subs(xx, s), -(rho_i - rv.subs(xx, s)) * sd)
    jump = (rho_i * L_sub * sd - (k_i * sp.diff(Ti, xx).subs(xx, s) - k_a * sp.diff(Tg, xx).subs(xx, s))
            - (C_i - C_g) * (Ts - T_ref) * sd)
    res = sp.simplify(dE + jump)
    assert res == 0
    print('S7: dE/dt = -(R7) exactly; dE/dt = 0 when R7 = 0:', res == 0)
    u = [Q(919 * 2.83e6, 'J/m^3') * Q(1e-9, 'm/s'), Q(2.29, 'W/m/K') * Q(1, 'K/m'),
         Q(1.8e6, 'J/m^3/K') * Q(1, 'K') * Q(1e-9, 'm/s')]
    for q in u:
        assert q.dimensionality == u[0].dimensionality
    print('   terms in', u[0].to('W/m^2').units)


def check_s8():
    """Curvature sign: chi = div n is +2/R for an ice sphere with outward n."""
    R = sp.symbols('R', positive=True)
    r = sp.sqrt(x ** 2 + y ** 2 + z ** 2)
    nn = [x / r, y / r, z / r]
    val = sp.simplify(sum(sp.diff(nc, c) for nc, c in zip(nn, X)).subs(z, sp.sqrt(R ** 2 - x ** 2 - y ** 2)))
    print('S8: div n on sphere of radius R =', val)
    r2 = sp.sqrt(x ** 2 + y ** 2)
    val2 = sp.simplify(sp.diff(x / r2, x) + sp.diff(y / r2, y))
    print('   2D disk: div n =', val2, '(=1/R)')


def check_s9():
    """Young's law: n.m = cos(theta) for a spherical cap on a flat grain."""
    R, h = sp.symbols('R h', real=True)
    rc = sp.sqrt(R ** 2 - h ** 2)
    nvec = sp.Matrix([rc, 0, -h]) / R     # outward ice normal at contact point, center at (0,0,h)
    mvec = sp.Matrix([0, 0, 1])           # grain normal into pore
    ndm = (nvec.T * mvec)[0]
    # contact angle through the ice: angle between grain plane (pointing into ice, -x direction)
    # and the ice-surface tangent pointing into the ice cap (up the cap)
    tan_ice = sp.Matrix([h, 0, rc]) / R   # tangent perpendicular to n in the x-z plane, upward
    floor_into_ice = sp.Matrix([-1, 0, 0])
    costh = (tan_ice.T * floor_into_ice)[0]
    assert sp.simplify(ndm - costh) == 0
    print('S9: n.m =', sp.simplify(ndm), '= cos(theta) =', sp.simplify(costh))
    u = Q(0.109, 'J/m^2')
    print('   Young terms in', u.units)


def check_s10():
    """Saturation density from Murphy-Koop Eq. 7 and check values, and the diffusivity law."""
    for T, ref in ((210.0, 0.70202), (240.0, 27.272), (273.15, 611.154)):
        print(f'S10: p_ice({T}) = {p_ice(T):.6g} Pa (Table C1: {ref})')
        assert abs(p_ice(T) / ref - 1) < 2e-4
    for T in (193.15, 273.15):
        print(f'   T={T}: p_ice={p_ice(T):.4g} Pa, rho_vs={rho_vs(T):.4g} kg/m3, D_v={D_v(T):.4g} m2/s')


def nondim():
    ell, Dr, rs, dT = sp.symbols('ell D_r rho_s Delta_T', positive=True)
    return ell, Dr, rs, dT


def check_s11():
    """Nondimensional vapor equation: scaling."""
    ell, Dr, rs, dT = nondim()
    xt, tt, u, th = sp.symbols('xt tt u th')
    # 1D: rho_v = rs*U(xt,tt), T = T_ref + dT*Th(xt,tt), x = ell xt, t = ell^2/Dr tt, D = Dr*Dt
    U = sp.Function('U')
    Th = sp.Function('Th')
    Dt = sp.Function('Dt')
    xs = sp.symbols('xs')
    ts = sp.symbols('ts')
    rv = rs * U(xs / ell, ts * Dr / ell ** 2)
    Tv = T_ref + dT * Th(xs / ell, ts * Dr / ell ** 2)
    Dv = Dr * Dt(Tv)
    jx = -(Dv / Tv) * sp.diff(rv * Tv, xs)
    R1 = sp.diff(rv, ts) + sp.diff(jx, xs)
    R1s = sp.simplify(R1 * ell ** 2 / (Dr * rs))
    # expected dimensionless form
    eps = dT / T_ref
    Xs, Ts_ = sp.symbols('Xs Ts_')
    Ue = U(Xs, Ts_)
    The = Th(Xs, Ts_)
    jt = -(Dt(T_ref * (1 + eps * The)) / (1 + eps * The)) * sp.diff(Ue * (1 + eps * The), Xs)
    R1e = sp.diff(Ue, Ts_) + sp.diff(jt, Xs)
    R1e = R1e.subs({Xs: xs / ell, Ts_: ts * Dr / ell ** 2}).doit()
    diff = sp.simplify(R1s - R1e)
    print('S11: scaled R1 minus nondimensional form =', diff)


def check_s12():
    """Nondimensional interface conditions: GT/HK, mass jump, energy jump."""
    ell, Dr, rs, dT = nondim()
    V = Dr * rs / (rho_i * ell)
    vt, u, chit, rst, jt = sp.symbols('vt u chit rst jt')
    Tg = sp.symbols('T_gs', positive=True)
    lk = beta_expr.subs(T_g, Tg) * Dr
    GT = rs * u - rs * rst * (1 + d0_expr.subs(T_g, Tg) * chit / ell) - rho_i * beta_expr.subs(T_g, Tg) * V * vt
    GTe = rs * (u - rst * (1 + (d0_expr.subs(T_g, Tg) / ell) * chit) - (lk / ell) * vt)
    assert sp.simplify(GT - GTe) == 0
    MJ = (rho_i - rs * u) * V * vt + jt * Dr * rs / ell
    MJe = (Dr * rs / ell) * ((1 - rs * u / rho_i) * vt + jt)
    assert sp.simplify(MJ - MJe) == 0
    gi, gg, th = sp.symbols('gi gg th')
    EJ = rho_i * L_sub * V * vt - (k_i * dT / ell * gi - k_a * dT / ell * gg) - (C_i - C_g) * dT * th * V * vt
    St = L_sub * Dr * rs / (k_i * dT)
    EJe = (k_i * dT / ell) * (St * vt - (gi - (k_a / k_i) * gg) - (C_i - C_g) * Dr * rs / (rho_i * k_i) * th * vt)
    assert sp.simplify(EJ - EJe) == 0
    print('S12: GT/HK, mass-jump and energy-jump scalings verified; groups d_0/ell, beta_sub D_r/ell, rho_s/rho_i,',
          'L D_r rho_s/(k_i dT), k_a/k_i, (C_i-C_g) D_r rho_s/(rho_i k_i)')


def check_s13():
    """Evaluate capillary and kinetic lengths and time scales at -80 C and 0 C."""
    out = {}
    for T in (193.15, 273.15):
        rho_a = P['p_gas'] * P['M_a'] / (P['N_A'] * P['k_B'] * T)
        Cg = rho_a * P['c_a']
        D = D_v(T)
        print(f'S13: T = {T} K: d_0 = {d_0(T):.4g} m; D_v = {D:.4g} m2/s; rho_vs = {rho_vs(T):.4g} kg/m3; '
              f'rho_a = {rho_a:.4g} kg/m3; C_g = {Cg:.4g} J/m3/K')
        for ac in (1e-4, 1.0):
            b = beta_sub(T, ac)
            print(f'      alpha_c = {ac:g}: beta_sub = {b:.4g} s/m; ell_k = beta_sub D_v = {b*D:.4g} m')
            out[(T, ac)] = b * D
        for ell in (1e-5, 1e-4):
            tD = ell ** 2 / D
            ti = ell ** 2 * P['rho_i'] * P['c_i'] / P['k_i']
            tr = ell ** 2 * P['rho_r'] * P['c_r'] / P['k_r']
            ta = ell ** 2 * Cg / P['k_a']
            tg = ell ** 2 * P['rho_i'] / (D * rho_vs(T))
            print(f'      ell = {ell:g} m: tau_D = {tD:.3g} s; tau_th ice = {ti:.3g} s, grain = {tr:.3g} s, '
                  f'air = {ta:.3g} s; tau_ice = ell^2 rho_i/(D rho_vs) = {tg:.3g} s')
        St = P['L_sub'] * D * rho_vs(T) / (P['k_i'] * 1.0)
        print(f'      L D rho_vs/(k_i * 1 K) = {St:.3g}; rho_vs/rho_i = {rho_vs(T)/P["rho_i"]:.3g}; '
              f'eps_T = 1K/T = {1/T:.3g}')
    return out


def check_neglected():
    """Sizes of neglected effects."""
    for T in (193.15, 273.15):
        xv = p_ice(T) / P['p_gas']
        Lmol = 46782.5 + 35.8925 * T - 0.07414 * T ** 2 + 541.5 * math.exp(-(T / 123.75) ** 2)
        print(f'NEG: T={T}: x_v = {xv:.3g} (Stefan-flow factor 1/(1-x_v)-1 = {xv/(1-xv):.3g}); '
              f'L_ice(T) MK05 = {Lmol:.1f} J/mol = {Lmol/0.0180153:.4g} J/kg')
        # GT linearization error at R = 0.1 um, 3D sphere chi = 2/R
        c = 2 / 1e-7
        print(f'     GT linearization error (d0 chi)^2/2 at R = 0.1 um: {(d_0(T)*c)**2/2:.3g}')
        # sensible heat carried by vapor relative to latent: c_pv*dT/L with dT=1 K (no c_pv given; use C_g-like bound 2000 J/kg/K)
        print(f'     variation of rho_a over 1 K: {1/T:.3g}')
    print('     L_sub(param)/L(273.15 MK05) =', P['L_sub'] / ((46782.5 + 35.8925 * 273.15 - 0.07414 * 273.15 ** 2
                                                              + 541.5 * math.exp(-(273.15 / 123.75) ** 2)) / 0.0180153))


def result_tuple():
    R1 = sp.Derivative(rho_v, t) + div(j)
    R2 = (C_g * sp.Derivative(T_g, t) + L_sub * sp.Derivative(rho_v, t) - div([k_a * g for g in grad(T_g)])
          + L_sub * div(j))
    R3 = C_i * sp.Derivative(T_i, t) - div([k_i * g for g in grad(T_i)])
    R4 = C_r * sp.Derivative(T_r, t) - div([k_r * g for g in grad(T_r)])
    R5 = rho_v - rho_vsf(T_g) * (1 + d0_expr * chi) - rho_i * beta_expr * v_n
    R6 = (rho_i - rho_v) * v_n + dot(j, n)
    R7 = rho_i * L_sub * v_n - (k_i * dot(grad(T_i), n) - k_a * dot(grad(T_g), n)) - (C_i - C_g) * (T_i - T_ref) * v_n
    R8 = T_i - T_g
    R9 = chi - div(n)
    R10 = dot(j, m)
    R11 = T_r - T_g
    R12 = k_r * dot(grad(T_r), m) - k_a * dot(grad(T_g), m)
    R13 = T_r - T_i
    R14 = k_r * dot(grad(T_r), m) - k_i * dot(grad(T_i), m)
    R15 = gamma_iv * dot(n, m) - (gamma_rv - gamma_ri)
    R16 = D_vf(T_g) - D_M_s * (p_M_s / p_gas) * (T_g / T_M_s) ** sp.Float('1.81', 15)
    R17 = C_g - p_gas * M_a * c_a / (N_A * k_B * T_ref)
    return (R1, R2, R3, R4, R5, R6, R7, R8, R9, R10, R11, R12, R13, R14, R15, R16, R17)


def check_result():
    tup = result_tuple()
    s = '(' + ', '.join(sp.sstr(r) for r in tup) + ')'
    # round-trip parse
    names = {str(f.func) for r in tup for f in r.atoms(sp.Function) if not isinstance(f, sp.Derivative)}
    syms = {str(a) for r in tup for a in r.free_symbols}
    print('RESULT names: functions', sorted(names), 'symbols', sorted(syms))
    F = '(x, y, z, t)'
    rv, Tg, Ti, Tr, vn, ch = (f'rho_v{F}', f'T_g{F}', f'T_i{F}', f'T_r{F}', f'v_n{F}', f'chi{F}')
    D = f'D_v({Tg})'
    jc = {c: f'(-{D}/{Tg}*Derivative({rv}*{Tg}, {c}))' for c in 'xyz'}
    divj = ' + '.join(f'Derivative({jc[c]}, {c})' for c in 'xyz')
    lap = lambda k, T: ' + '.join(f'Derivative({k}*Derivative({T}, {c}), {c})' for c in 'xyz')
    ndot = lambda v, T: ' + '.join(f'{v}_{c}{F}*Derivative({T}, {c})' for c in 'xyz')
    jdot = lambda v: ' + '.join(f'{v}_{c}{F}*{jc[c]}' for c in 'xyz')
    parts = [
        f'Derivative({rv}, t) + {divj}',
        f'C_g*Derivative({Tg}, t) + L_sub*Derivative({rv}, t) - ({lap("k_a", Tg)}) + L_sub*({divj})',
        f'rho_i*c_i*Derivative({Ti}, t) - ({lap("k_i", Ti)})',
        f'rho_r*c_r*Derivative({Tr}, t) - ({lap("k_r", Tr)})',
        f'{rv} - rho_vs({Tg})*(1 + gamma_iv*m_w/(rho_i*k_B*{Tg})*{ch}) - rho_i*(6.283185307179586*m_w/(k_B*{Tg}))**0.5/alpha_c*{vn}',
        f'(rho_i - {rv})*{vn} + {jdot("n")}',
        f'rho_i*L_sub*{vn} - (k_i*({ndot("n", Ti)}) - k_a*({ndot("n", Tg)})) - (rho_i*c_i - C_g)*({Ti} - T_ref)*{vn}',
        f'{Ti} - {Tg}',
        f'{ch} - (' + ' + '.join(f'Derivative(n_{c}{F}, {c})' for c in 'xyz') + ')',
        f'{jdot("m")}',
        f'{Tr} - {Tg}',
        f'k_r*({ndot("m", Tr)}) - k_a*({ndot("m", Tg)})',
        f'{Tr} - {Ti}',
        f'k_r*({ndot("m", Tr)}) - k_i*({ndot("m", Ti)})',
        f'gamma_iv*(' + ' + '.join(f'n_{c}{F}*m_{c}{F}' for c in 'xyz') + ') - (gamma_rv - gamma_ri)',
        f'D_v({Tg}) - D_M*(p_M/p_gas)*({Tg}/T_M)**1.81',
        f'C_g - p_gas*M_a*c_a/(N_A*k_B*T_ref)',
    ]
    s = '(' + ', '.join(parts) + ')'
    assert 'sqrt' not in s and 'exp' not in s and 'pi' not in s.replace('p_', '')
    ns = {str(f.func): f.func for r in tup for f in r.atoms(sp.Function) if not isinstance(f, sp.Derivative)}
    ns.update({str(a): a for r in tup for a in r.free_symbols})
    ns['Derivative'] = sp.Derivative
    parsed = sp.sympify(s, locals=ns)
    assert len(parsed) == len(tup)
    for k, (a, b) in enumerate(zip(parsed, tup)):
        d = sp.simplify((a - b).doit())
        # numeric spot check at a sample state to separate float rounding from real differences
        vals = {a: 1.3 + 0.1 * i for i, a in enumerate(sorted(d.free_symbols, key=str))}
        dn = d.subs({f: 0.7 for f in d.atoms(sp.Function)}).subs(vals).evalf() if d != 0 else 0
        print(f'   R{k+1}: hand string minus symbolic: zero symbolically? {d == 0}; numeric value {dn}')
    open('scratch/result_expr.txt', 'w').write(s)
    print('RESULT length', len(s))


if __name__ == '__main__':
    check_s1(); check_s2(); check_s3(); check_s4(); check_s5(); check_s6(); check_s7(); check_s8()
    check_s9(); check_s10(); check_s11(); check_s12(); check_s13(); check_neglected(); check_result()
