"""Checks for S152: smooth residual and determined unknowns inside grains.
Run: python scratch/check.py
"""
import json, math
import sympy as sp

M = json.load(open('inputs/S142_model.json'))

# ---------------------------------------------------------------- model loader
FIELD = ['phi', 'rho_v', 'T_K']
base = {}
for f in FIELD:
    base[f] = sp.Symbol(f)
    base[f + '_t'] = sp.Symbol(f + '_t')
    for c in 'xyz':
        base['grad_%s_%s' % (f, c)] = sp.Symbol('grad_%s_%s' % (f, c))
base['pore_mask'] = sp.Symbol('pore_mask')
for c in 'xyz':
    base['grad_pore_mask_' + c] = sp.Symbol('grad_pore_mask_' + c)
PARAM = {}
for p in M['params']:
    base[p['name']] = sp.Symbol(p['name'])
    if 'value' in p:
        PARAM[p['name']] = p['value']
base['pi'] = sp.pi
FUN = [(f['name'], f['expr']) for f in M['functions']]
FUN_NAMES = [n for n, _ in FUN]


def sym_funcs(extra=None):
    """Functions as symbols (unexpanded), each expr parsed with symbols."""
    loc = dict(base)
    for n, _ in FUN:
        loc[n] = sp.Symbol(n)
    parsed = {n: sp.sympify(e, locals=loc) for n, e in FUN}
    return loc, parsed


def full_funcs():
    """Fully substituted functions (functions replaced by their expressions)."""
    loc = dict(base)
    out = {}
    for n, e in FUN:
        out[n] = sp.sympify(e, locals=loc)
        loc[n] = out[n]
    return loc, out


def numeric_state(state):
    """Evaluate every function at a numeric state; returns dict name->float."""
    vals = dict(PARAM)
    vals.update(state)
    loc, parsed = sym_funcs()
    for n, _ in FUN:
        expr = parsed[n]
        subs = {s: vals[str(s)] for s in expr.free_symbols}
        vals[n] = float(expr.subs(subs).evalf(30))
    return vals


def rho_vs_num(T):
    k = [PARAM['k_p%d' % i] for i in range(6)]
    P = math.exp(k[0] / T + k[1] + k[2] * T + k[3] * T**2 + k[4] * T**3 + k[5] * math.log(T))
    return PARAM['m_w'] * P / (PARAM['k_B'] * T)


def tau_S041_num(T, al):
    W = PARAM['W'] if 'W' in PARAM else 1.5e-7
    beta = math.sqrt(2 * math.pi * PARAM['m_w'] / (PARAM['k_B'] * T)) / al
    d0 = PARAM['gamma_iv'] * PARAM['m_w'] / (PARAM['rho_i'] * PARAM['k_B'] * T)
    Dv = PARAM['D_wa0'] * (T / PARAM['T_wa0'])**PARAM['n_wa']
    a_e = PARAM['a_k'] - math.pi * PARAM['delta_a'] / 4
    rvs = rho_vs_num(T)
    return W**2 * (PARAM['rho_i'] * beta + a_e * (PARAM['rho_i'] - rvs) * W / Dv) / (rvs * d0)


PARAM.setdefault('W', 1.5e-7)
UNKNOWN = set(base[k] for k in base if any(k.startswith(f) or k == 'grad_%s' % f for f in FIELD)
              and k not in PARAM)


# ---------------------------------------------------------------- S1
def wall_state(Sg, gradPm, phi, T=263.15, theta=math.radians(90)):
    st = {'pore_mask': Sg, 'grad_pore_mask_x': gradPm, 'grad_pore_mask_y': 0.0, 'grad_pore_mask_z': 0.0,
          'phi': phi, 'rho_v': rho_vs_num(T), 'T_K': T, 'phi_t': 0.0, 'rho_v_t': 0.0, 'T_K_t': 0.0,
          'temp0': T - PARAM['T_off'], 'alpha_c': 1.0, 'theta': theta}
    for f in FIELD:
        for c in 'xyz':
            st['grad_%s_%s' % (f, c)] = 0.0
    return st


def deps_of(name, parsed, memo={}):
    """set of function names a function depends on (transitively)."""
    if name in memo:
        return memo[name]
    d = set()
    for s in parsed[name].free_symbols:
        if str(s) in parsed:
            d |= {str(s)} | deps_of(str(s), parsed)
    memo[name] = d
    return d


def check_s1():
    loc, parsed = sym_funcs()
    # which functions contain Min/Max/Abs, and in which unknowns
    nonsmooth = {}
    for n, _ in FUN:
        atoms = [a for a in parsed[n].atoms(sp.Min, sp.Max, sp.Abs)]
        if atoms:
            nonsmooth[n] = atoms
    # equations: which nonsmooth functions they reach
    eqs = {}
    for f, e in M['equations'].items():
        for part, ex in [('F0', e['F0'])] + [('F1%s' % c, x) for c, x in zip('xyz', e['F1'])]:
            ee = sp.sympify(ex, locals=loc)
            names = set()
            for s in ee.free_symbols:
                if str(s) in parsed:
                    names |= {str(s)} | deps_of(str(s), parsed)
            eqs['%s.%s' % (f, part)] = sorted(n for n in names if n in nonsmooth)
    ns_in_eq = sorted(set(sum(eqs.values(), [])))
    print('S1: functions with Min/Max/Abs reached by some F0/F1:', ns_in_eq)
    for k in ['phi.F0', 'phi.F1x', 'rho_v.F0', 'rho_v.F1x', 'T_K.F0', 'T_K.F1x']:
        print('   ', k, eqs[k])
    # Evaluate kink arguments at the flat-ice-on-flat-wall state (theta = 90 and 20 deg)
    h = PARAM['h_m']
    pts = []
    for u in [0.0, math.sqrt(2e-6), 0.1, 0.5, 1.0]:   # grain side: S_g = u^2/2, |grad| = u/h
        pts.append(('grain-side u=%.3g' % u, u * u / 2, u / h, 1.0))
    for u in [0.5, 0.0]:                             # pore side: S_g = 1 - u^2/2
        pts.append(('pore-side u=%.3g' % u, 1 - u * u / 2, u / h, 1.0))
    pts.append(('pore gas', 1.0, 0.0, 0.0))
    pts.append(('pore interface', 1.0, 0.0, 0.5))
    report = {}
    for label, Sg, g, ph in pts:
        vals = numeric_state(wall_state(Sg, g, ph))
        for n, atoms in nonsmooth.items():
            if n not in ns_in_eq:
                continue
            for a in atoms:
                unk = bool(a.free_symbols & UNKNOWN) or any(str(s) in parsed and (parsed[str(s)].free_symbols & UNKNOWN) for s in a.free_symbols)
                args = [float(x.subs({s: vals[str(s)] for s in x.free_symbols}).evalf(30)) for x in a.args]
                scale = max(1e-300, max(abs(x) for x in args))
                gap = abs(args[0] - args[1]) if len(args) == 2 else abs(args[0])
                atk = gap <= 1e-12   # absolute: round-off level
                key = (n, str(a))
                report.setdefault(key, []).append((label, 'KINK' if atk else 'smooth', unk))
    for (n, a), lst in report.items():
        kinks = [l for l, s, u in lst if s == 'KINK']
        print('   %-8s %-60s depends on unknowns: %s ; at kink at: %s' % (n, a[:60], lst[0][2], kinks if kinks else 'none'))
    # multipliers of kinked ramps: kap at S_g = 1
    v = numeric_state(wall_state(1.0, 0.0, 1.0))
    print('   kap at S_g=1:', v['kap'], '; G_lim at saturation:', v['G_lim'], '; s_bar at saturation:', v['s_bar'])
    return eqs


# ---------------------------------------------------------------- S2
def check_s2():
    loc, full = full_funcs()
    rv, rvt = base['rho_v'], base['rho_v_t']
    out = []
    for f, e in M['equations'].items():
        F0 = sp.sympify(e['F0'], locals=loc)
        lin = sp.simplify(sp.diff(F0, rvt, 2)) == 0
        coeff = sp.diff(F0, rvt)
        mixed = sp.diff(coeff, rv)
        F1_has = any(rvt in sp.sympify(x, locals=loc).free_symbols for x in e['F1'])
        out.append((f, lin, sp.simplify(mixed) == 0, F1_has, sorted(str(s) for s in coeff.free_symbols & UNKNOWN)))
    print('S2: per equation (field, F0 linear in rho_v_t, d2F0/drho_v drho_v_t == 0, rho_v_t in F1, unknowns in coeff of rho_v_t):')
    for o in out:
        print('   ', o)


# ---------------------------------------------------------------- S3
dw, da = sp.symbols('delta_w delta_a', positive=True)
Sg, ph, rv, rvt, pht, sh, rho_i_ = sp.symbols('S_g phi rho_v rho_v_t phi_t s rho_i', real=True)


def map_syms(sig):
    w = dw + (1 - dw) * Sg
    lam = w / (dw + (1 - dw) * sig)
    kap = (1 - dw) * (1 - sig) / (1 - sig + dw / 2)
    a = sig - dw
    return w, lam, kap, a


def check_s3():
    # piece phi >= a + delta_w, Sg >= delta_w (sigma = Sg)
    w, lam, kap, a = map_syms(Sg)
    phe = lam * (ph - kap * (dw / 2 + ph - a - dw))
    phe1 = phe.subs(ph, 1)
    r1 = sp.simplify(phe1 - w)
    r2 = sp.simplify((w - phe) - lam * (1 - kap) * (1 - ph))
    dphe = sp.diff(phe, ph)
    r3 = sp.simplify(dphe - lam * (1 - kap))
    # deep grain sigma = delta_w, Sg = 0
    wd, lamd, kapd, ad = map_syms(dw)
    wd = wd.subs(Sg, 0); lamd = lamd.subs(Sg, 0)
    slope = sp.series(sp.simplify(lamd * (1 - kapd)), dw, 0, 2).removeO()
    # combined Jacobian column of dm_dt in rho_v (rho_v_t = s*(rho_v - old)) with S_g J = 0
    a_s = da + (1 - da) * (1 - phe / w)
    dm = (rho_i_ - (1 - da) * rv) * dphe * pht + w * a_s * rvt
    rvold = sp.Symbol('rho_v_old')
    comb = sp.diff(dm.subs(rvt, sh * (rv - rvold)), rv)
    r4 = sp.simplify(comb - (sh * w * a_s - (1 - da) * dphe * pht))
    # pointwise ODE: rho_v_t from dm = 0
    rvt_sol = sp.solve(sp.Eq(dm, 0), rvt)[0]
    r5 = sp.simplify(rvt_sol + (rho_i_ - (1 - da) * rv) * dphe * pht / (w * a_s))
    print('S3: phi_e(1)-w =', r1, '; (w-phi_e) - lam(1-kap)(1-phi) =', r2, '; phi_e\' - lam(1-kap) =', r3)
    print('    deep-grain slope lam(1-kap) to O(dw^2):', slope)
    print('    combined column - (s w a_s - (1-da) phi_e\' phi_t) =', r4, '; rho_v_t + (rho_i-(1-da)rho_v)phi_e\'phi_t/(w a_s) =', r5)


# ---------------------------------------------------------------- S4
def check_s4():
    for T in [193.15, 233.15, 263.15, 273.15]:
        r = rho_vs_num(T)
        A1 = PARAM['rho_i'] / r
        Aice = PARAM['rho_i'] / (r * (PARAM['delta_a'] / 0.75))
        print('S4: T=%.2f rho_vs=%.3e  amplification rho_i/rho_vs = %.2e ; at phi->1 in grain rho_i/(rho_vs*4 delta_a/3) = %.2e ; dphi for 1e4..1e5: %.1e..%.1e'
              % (T, r, A1, Aice, 1e4 / Aice, 1e5 / Aice))
    # FD amplification: relative error of a sum
    print('    FD: relative error of c1+c2 = eps*(|c1|+|c2|)/|c1+c2|; 1e-4 -> 3e-2 needs (|c1|+|c2|)/|c1+c2| =', 3e-2 / 1e-4)


# ---------------------------------------------------------------- S5 (C1)
def check_s5():
    G2, W, ct = sp.symbols('G2 W c_theta', nonnegative=True)
    Sg_ = sp.Symbol('S_g', nonnegative=True)
    old = sp.sqrt(2) * W * ct * ph * (1 - ph) * sp.sqrt(G2 + da**2 / W**2)
    new = sp.sqrt(2) * W * ct * ph * (1 - ph) * sp.sqrt(G2 + Sg_**2 * da**2 / W**2)
    same_pore = sp.simplify(old - new.subs(Sg_, 1)) == 0
    deep = sp.simplify(new.subs({Sg_: 0, G2: 0}))
    # bound sqrt(G2+b^2) - sqrt(G2+S^2 b^2) <= b (1 - S), numeric scan
    import random
    worst = 0.0
    for _ in range(20000):
        g = 10**random.uniform(-3, 14); S = random.random(); b = 1e-5 / 1.5e-7
        diff = math.sqrt(g + b * b) - math.sqrt(g + S * S * b * b)
        worst = max(worst, diff / (b * (1 - S) + 1e-300))
    print('S5: pore identity', same_pore, '; deep-grain F_wet =', deep, '; max [Delta sqrt]/[b(1-S_g)] =', round(worst, 6),
          '; bound sqrt2/4 delta_a =', math.sqrt(2) / 4 * 1e-5)
    # deep grain: w tau (phi_t + G_lim) = 0 has the unique root phi_t = 0 for any g >= 0
    roots = set()
    for g in [0.0, 0.5, 10.0, 1e6]:
        f = lambda x: x + g * max(x, 0.0)
        lo, hi = -1.0, 1.0
        for _ in range(200):
            mid = (lo + hi) / 2
            if f(mid) > 0: hi = mid
            else: lo = mid
        roots.add(round((lo + hi) / 2, 12))
    print('    deep grain: roots of phi_t + G_lim(phi_t) = 0 for g in {0,0.5,10,1e6}:', roots)
    # phi in [0,1]: new F_wet vanishes at phi = 0, 1
    print('    F_wet(phi=0), F_wet(phi=1):', new.subs(ph, 0), new.subs(ph, 1))


# ---------------------------------------------------------------- S6 (C2)
def check_s6():
    x = sp.Symbol('x'); eg, Dv = sp.symbols('epsilon_g D_v', positive=True)
    Sgf = sp.Function('S_g')(x); u = sp.Function('rho_v')(x)
    Jg = -eg * (1 - Sgf) * Dv * sp.diff(u, x)
    no_grain = sp.simplify(Jg.subs(Sgf, 1).doit())
    # max principle at an interior min: u'=0, u''>=0
    divJ = sp.diff(-Jg, x)
    at_min = sp.simplify(divJ.subs(sp.Derivative(u, x), 0))
    print('S6: J_g at S_g=1:', no_grain, '; -div J_g at a point with drho_v/dx = 0:', at_min)
    # conservation over a closed 1D domain: integral of div of a flux that vanishes at both ends
    L = sp.Symbol('L', positive=True)
    q = sp.Function('q')(x)
    tot = sp.integrate(sp.diff(q, x), (x, 0, L))
    print('    integral of d(flux)/dx over (0,L) =', tot, '(zero when the normal flux vanishes at 0 and L)')


# ---------------------------------------------------------------- S7 slab
def check_s7():
    s = sp.Symbol('s'); l, qv, eg, Dv = sp.symbols('ell q epsilon_g D_v', positive=True)
    u = sp.Function('u')
    sol = sp.dsolve(sp.Eq(eg * Dv * u(s).diff(s, 2), qv), u(s), ics={u(s).diff(s).subs(s, 0): 0, u(l): 0})
    dep = sp.simplify(sol.rhs.subs(s, 0))
    print('S7: slab eps_g D_v u\'\' = q, u\'(0)=0, u(ell)=0 -> u(0) =', dep)


# ---------------------------------------------------------------- S8 bounds
def Qmax():
    q = [PARAM['q_2'], PARAM['q_4'], PARAM['q_6'], PARAM['q_8']]
    best = 0
    for i in range(1001):
        sb = -0.5 + i / 1000
        Q = 1 + q[0] * sb**2 + q[1] * sb**4 + q[2] * sb**6 + q[3] * sb**8
        best = max(best, Q)
    return best


def check_s8():
    dwn = PARAM['delta_w']; h = PARAM['h_m']; W = PARAM['W']
    # F_wet / w at the outer band edge, p = 2: S_g = u^2/2, |grad P_m| = u/h
    best = 0
    for i in range(1, 200001):
        u = i / 200000
        val = math.sqrt(2) * W * 0.25 * (u / h) / (dwn + (1 - dwn) * u * u / 2)
        best = max(best, val)
    print('S8: max_u F_wet/(w |cos theta|) =', round(best, 2), '; 1/(4 sqrt(delta_w)) * W/h =', round(W / h / (4 * math.sqrt(dwn)), 2))
    # phi_e' <= 2 delta_w for S_g <= 1/2 on the piece phi >= S_g
    mx = 0
    for i in range(0, 5001):
        sig = max(i / 10000, dwn)
        Sgv = i / 10000
        w = dwn + (1 - dwn) * Sgv
        lam = w / (dwn + (1 - dwn) * sig)
        kap = (1 - dwn) * (1 - sig) / (1 - sig + dwn / 2)
        mx = max(mx, lam * (1 - kap) / dwn)
    print('    max phi_e\'/delta_w on S_g in [0,1/2], phi >= S_g: %.6f' % mx)
    cphi = math.sqrt(3) / 9 + PARAM['s_cap'] * PARAM['c_g'] / 16 + math.cos(math.radians(20)) * W / (4 * h * math.sqrt(dwn))
    Qm = Qmax()
    print('    c_phi(20 deg) = %.3f ; c_phi(90 deg) = %.3f ; Q_s max = %.4f' % (cphi, math.sqrt(3) / 9 + 0.9375, Qm))
    lo_max = 0
    rows = []
    for T in [193.15, 213.15, 233.15, 253.15, 263.15, 273.15]:
        for al in [1.0, 1e-3, 1e-4]:
            Dv = PARAM['D_wa0'] * (T / PARAM['T_wa0'])**PARAM['n_wa']
            phidot = cphi * Qm / tau_S041_num(T, al)
            lo = 2 * PARAM['rho_i'] * dwn * phidot * h**2 / (Dv * PARAM['U_imax'] * rho_vs_num(T))
            rows.append((T, al, lo))
            lo_max = max(lo_max, lo)
    for r in rows:
        if r[1] == 1.0:
            print('    T=%.2f alpha=1: eps_lo = %.3e' % (r[0], r[2]))
    hi = PARAM['eps_q'] * 5e-6 / 9e-5
    print('    eps_lo max over T in [193.15,273.15], alpha in [1e-4,1] = %.3e ; eps_hi = eps_q l_g/L_s = %.3e ; sqrt(lo*hi) = %.3e ; eps_g = 1e-3 inside: %s'
          % (lo_max, hi, math.sqrt(lo_max * hi), lo_max <= 1e-3 <= hi))
    # mesh rule: limit h = W -> 0 (drop the W^3 term of tau_S041): eps_lo -> 2 rho_i dw cphi Qm d_0 /(beta D_v U_imax)
    lim = 0
    for T in [193.15, 233.15, 273.15]:
        beta = math.sqrt(2 * math.pi * PARAM['m_w'] / (PARAM['k_B'] * T))
        d0 = PARAM['gamma_iv'] * PARAM['m_w'] / (PARAM['rho_i'] * PARAM['k_B'] * T)
        Dv = PARAM['D_wa0'] * (T / PARAM['T_wa0'])**PARAM['n_wa']
        lim = max(lim, 2 * PARAM['rho_i'] * dwn * cphi * Qm * d0 / (PARAM['rho_i'] * beta * Dv * PARAM['U_imax']))
    print('    eps_lo in the limit h = W -> 0 (alpha = 1): %.3e (still <= eps_hi: %s)' % (lim, lim <= hi))
    eg = math.sqrt(lim * hi)
    print('    value rule eps_g = sqrt(eps_lo_sup * eps_hi) = %.4e -> eps_g = 1.7e-3 ; inside [%.3e, %.3e]: %s'
          % (eg, lim, hi, lim <= 1.7e-3 <= hi))
    print('    at h_m: depression/rho_vs = %.2e ; series leak at l_g = 5 um: %.2e ; at 50 um: %.2e'
          % (PARAM['U_imax'] * lo_max / 1.7e-3, 1.7e-3 * 18, 1.7e-3 * 1.8))
    # Newton/step effect: per-step relative depression with eps_g = 1e-3 at the worst case
    print('    depression / rho_vs at eps_g=1e-3, worst case: %.2e (<= U_imax = %.3f)' % (PARAM['U_imax'] * lo_max / 1e-3, PARAM['U_imax']))
    # grain-side storage time vs leak: w a_s rho_v_t vs eps_g D_v / l^2
    print('    leak rate eps_g D_v/h^2 at 193 K: %.2e s^-1' % (1e-3 * PARAM['D_wa0'] * (193.15 / 273.15)**1.81 / h**2))
    # leak through a grain layer: relative to a pore flux over L_s
    print('    leak relative error (series, l_g = 5 um, L_s = 90 um) = eps_g L_s/l_g = %.3e ; at l_g = 50 um: %.3e' % (1e-3 * 18, 1e-3 * 1.8))


# ---------------------------------------------------------------- units
def check_units():
    import pint
    U = pint.UnitRegistry()
    rho = U('kg/m^3'); D = U('m^2/s'); m = U('m'); one = U('dimensionless'); s = U('s')
    eg = 1 * one; Sg_ = 1 * one
    Jg = eg * (1 - Sg_) * D * rho / m
    divJg = Jg / m
    dm = rho / s
    print('UNITS: J_g', Jg.to_base_units().units, '; div J_g', divJg.to_base_units().units, '; dm_dt', dm.units,
          '; same:', divJg.dimensionality == dm.dimensionality)
    L = U('J/kg')
    eflux = L * Jg; kgrad = U('W/(m*K)') * U('K/m')
    print('    L_sub J_g', eflux.to('W/m^2'), '; k grad T', kgrad.to('W/m^2'), '; same:', eflux.dimensionality == kgrad.dimensionality)
    W_ = 1 * m; da_ = 1 * one; g = 1 / m
    Fw = W_ * (g**2 + Sg_**2 * da_**2 / W_**2)**0.5
    print('    F_wet units:', Fw.to_base_units().units)
    lo = (rho * one * (1 / s) * m**2) / (D * one * rho)
    print('    eps_lo units:', lo.to_base_units().units)


if __name__ == '__main__':
    check_s1(); check_s2(); check_s3(); check_s4(); check_s5(); check_s6(); check_s7(); check_s8(); check_units()
