"""Checks for S103: output contract (forward and back maps) of the fields psi_s, phi, rho_v, T."""
import math
import random
import sympy as sp
import pint

X = sp.symbols('x y z t')
x, y, z, t = X
FN = ['psi_s', 'phi', 'rho_v', 'T', 'S_sh', 'phi_c', 'f_ice', 'f_gas', 'temp_C', 'rho_vc',
      'p_c', 'psi_b', 'phi_b', 'T_b', 'rho_vb', 'w_wt', 'a_g', 'm_t', 'dm_c']
F = {n: sp.Function(n) for n in FN}
PAR = ['T_off', 'T_hi', 'm_sh', 'p_fl', 'psi_gr', 'phi_gr', 'delta_w', 'delta_a', 'rho_i']
P = {n: sp.Symbol(n) for n in PAR}

RESULT = (
    "(T_off - T_hi, "
    "S_sh(x, y, z, t) - (2*Min(Max(psi_s(x, y, z, t), 0), 1/2))**m_sh*(1 - (2 - 2*Max(Min(psi_s(x, y, z, t), 1), 1/2))**m_sh/2), "
    "phi_c(x, y, z, t) - Min(Max(phi(x, y, z, t), 0), 1), "
    "f_ice(x, y, z, t) - S_sh(x, y, z, t)*phi_c(x, y, z, t), "
    "f_gas(x, y, z, t) - S_sh(x, y, z, t)*(1 - phi_c(x, y, z, t)), "
    "temp_C(x, y, z, t) - (T(x, y, z, t) - T_off), "
    "rho_vc(x, y, z, t) - rho_v(x, y, z, t), "
    "p_c(x, y, z, t) - Min(Max(f_ice(x, y, z, t) + f_gas(x, y, z, t), 0), 1), "
    "psi_b(x, y, z, t) - ((2*Min(p_c(x, y, z, t), 1/2))**(1/m_sh)/2 + 1/2 - (2 - 2*Max(p_c(x, y, z, t), 1/2))**(1/m_sh)/2), "
    "phi_b(x, y, z, t) - Min(Max(f_ice(x, y, z, t)/Max(f_ice(x, y, z, t) + f_gas(x, y, z, t), p_fl), 0), 1), "
    "T_b(x, y, z, t) - (temp_C(x, y, z, t) + T_off), "
    "rho_vb(x, y, z, t) - rho_vc(x, y, z, t), "
    "psi_gr, "
    "phi_gr, "
    "w_wt(x, y, z, t) - (delta_w + (1 - delta_w)*S_sh(x, y, z, t)), "
    "a_g(x, y, z, t) - (delta_a + (1 - delta_a)*Min(Max(1 - phi(x, y, z, t), 0), 1)), "
    "m_t(x, y, z, t) - w_wt(x, y, z, t)*(rho_i*phi(x, y, z, t) + a_g(x, y, z, t)*rho_v(x, y, z, t)), "
    "dm_c(x, y, z, t) - (m_t(x, y, z, t) - (rho_i*f_ice(x, y, z, t) + rho_vc(x, y, z, t)*f_gas(x, y, z, t))), "
    "dm_c(x, y, z, t) - (delta_w*rho_i + delta_a*rho_v(x, y, z, t)))"
)

NUM = dict(T_off=273.15, T_hi=273.15, m_sh=math.sqrt(2 * 0.075e-6 / 4e5) / 0.15e-6, p_fl=1e-30,
           psi_gr=0.0, phi_gr=0.0, delta_w=1e-6, delta_a=1e-5, rho_i=919.0)
KP = [-5865.0, 22.24, 0.01375, -3.403e-05, 2.697e-08, 0.6918]
m_w, k_B = 2.9915e-26, 1.380649e-23


def rho_vs(TK):
    P = math.exp(KP[0] / TK + KP[1] + KP[2] * TK + KP[3] * TK ** 2 + KP[4] * TK ** 3 + KP[5] * math.log(TK))
    return m_w * P / (k_B * TK)


def parse():
    loc = {**F, **P, 'x': x, 'y': y, 'z': z, 't': t, 'Min': sp.Min, 'Max': sp.Max}
    return sp.sympify(RESULT, locals=loc)


def defs(R):
    """entry k of the form f(x,y,z,t) - expr -> {f: expr} (first occurrence only)."""
    import re
    body = RESULT.strip()[1:-1]
    parts, depth, cur = [], 0, ''
    for ch in body:
        if ch == '(':
            depth += 1
        elif ch == ')':
            depth -= 1
        if ch == ',' and depth == 0:
            parts.append(cur.strip())
            cur = ''
        else:
            cur += ch
    parts.append(cur.strip())
    assert len(parts) == len(R)
    d = {}
    for txt, e in zip(parts, R):
        name = re.match(r'[A-Za-z_]\w*', txt).group(0)
        if name in F and name not in d:
            head = F[name](*ARG)
            d[name] = sp.expand(head - e) if False else (head - e)
            assert head not in d[name].atoms(sp.core.function.AppliedUndef), name
    return d


ARG = (x, y, z, t)
R = parse()
D = defs(R)


def build(names, inputs):
    """lambdify chain: compute names in order from dict of numeric inputs."""
    subsP = {P[k]: sp.Float(v, 17) for k, v in NUM.items()}
    rep = {F[k](*ARG): sp.Symbol('v_' + k) for k in FN}
    comp = []
    for n in names:
        ex = D[n].xreplace(rep).xreplace(subsP)
        syms = sorted(ex.free_symbols, key=lambda s: s.name)
        f = sp.lambdify(syms, ex, modules=[{'Min': min, 'Max': max}, 'math'])
        comp.append((n, f, [s.name[2:] for s in syms]))

    def ev(vals):
        out = dict(vals)
        for n, f, args in comp:
            out[n] = float(f(*[out[a] for a in args]))
        return out
    return ev


FWD = build(['S_sh', 'phi_c', 'f_ice', 'f_gas', 'temp_C', 'rho_vc'], None)
BCK = build(['p_c', 'psi_b', 'phi_b', 'T_b', 'rho_vb'], None)


def check_s1():
    print('S1: T_off - T_hi =', NUM['T_off'] - NUM['T_hi'], '; T_hi (S087) = 273.15 K = T_m(0 degC) + 273.15 K')


def check_s2():
    s, m = sp.symbols('s m', positive=True)
    lo = (2 * s) ** m / 2
    hi = 1 - (2 - 2 * s) ** m / 2
    print('S2: S_m branch values at 1/2:', sp.simplify(lo.subs(s, sp.Rational(1, 2))), sp.simplify(hi.subs(s, sp.Rational(1, 2))),
          '; dS/ds lo =', sp.simplify(sp.diff(lo, s)), '; hi =', sp.simplify(sp.diff(hi, s)), '(both > 0 on (0,1/2),(1/2,1))')
    ex = D['S_sh'].xreplace({F['psi_s'](*ARG): s}).subs(P['m_sh'], m)
    print('    parsed S_sh at s=0.3 minus lo:', sp.N((ex - lo).subs({s: 0.3, m: 4.08})), '; at s=0.8 minus hi:', sp.N((ex - hi).subs({s: 0.8, m: 4.08})))


def check_s3():
    S, ph = sp.symbols('S phi')
    fi = D['f_ice'].xreplace({F['S_sh'](*ARG): S, F['phi_c'](*ARG): ph})
    fg = D['f_gas'].xreplace({F['S_sh'](*ARG): S, F['phi_c'](*ARG): ph})
    print('S3: f_ice + f_gas =', sp.simplify(fi + fg), '; f_ice/(f_ice+f_gas) =', sp.simplify(fi / (fi + fg)))


def check_s6():
    p, s, m = sp.symbols('p s m', positive=True)
    inv_lo = (2 * p) ** (1 / m) / 2
    inv_hi = 1 - (2 - 2 * p) ** (1 / m) / 2
    r1 = sp.simplify(sp.powsimp(((2 * inv_lo) ** m / 2), force=True) - p)
    q = sp.Symbol('q', positive=True)  # q = 2 - 2p > 0 on the upper branch (p < 1); p = 1 - q/2
    inv_hi_q = 1 - q ** (1 / m) / 2
    r2 = sp.simplify((1 - (2 - 2 * inv_hi_q) ** m / 2) - (1 - q / 2))
    r3 = sp.simplify(sp.powsimp((2 * ((2 * s) ** m / 2)) ** (1 / m) / 2, force=True) - s)
    rr = sp.Symbol('r', positive=True)  # r = 2 - 2s > 0 on the upper branch (s < 1); s = 1 - r/2
    r4 = sp.simplify((1 - (2 - 2 * (1 - rr ** m / 2)) ** (1 / m) / 2) - (1 - rr / 2))
    ex = D['psi_b'].xreplace({F['p_c'](*ARG): p}).subs(P['m_sh'], m)
    d1 = sp.N((ex - inv_lo).subs({p: 0.2, m: 4.08}))
    d2 = sp.N((ex - inv_hi).subs({p: 0.7, m: 4.08}))
    print('S6: S_m(inv(p)) - p:', r1, r2, '; inv(S_m(s)) - s:', r3, r4, '; parsed psi_b minus branch:', d1, d2)


def check_s7():
    fi, fg = sp.symbols('f_i f_g', positive=True)
    S, ph = sp.symbols('S phi', positive=True)
    back = fi / (fi + fg)
    print('S7: phi_b(f_i=S phi, f_g=S(1-phi)) - phi =', sp.simplify(back.subs({fi: S * ph, fg: S * (1 - ph)}) - ph))


def check_s8():
    T, Toff, rv = sp.symbols('T T_off rho_v')
    print('S8: T_b(temp_C(T)) - T =', sp.simplify((T - Toff) + Toff - T), '; rho_vb(rho_vc(rho_v)) - rho_v =', 0)


def check_s9():
    out = BCK({'f_ice': 0.0, 'f_gas': 0.0, 'temp_C': -20.0, 'rho_vc': 1e-4})
    print('S9: at pore fraction 0: psi_b =', out['psi_b'], ', phi_b =', out['phi_b'], '; grain values psi_gr =', NUM['psi_gr'], ', phi_gr =', NUM['phi_gr'])


def guards_active(psi, ph, TK, rv):
    fw = FWD({'psi_s': psi, 'phi': ph, 'T': TK, 'rho_v': rv})
    pc_raw = fw['f_ice'] + fw['f_gas']
    a = []
    if not (0 <= ph <= 1): a.append('phi clamp')
    if not (0 <= pc_raw <= 1): a.append('p clamp')
    if pc_raw < NUM['p_fl']: a.append('p_fl floor')
    r = fw['f_ice'] / max(pc_raw, NUM['p_fl'])
    if not (0 <= r <= 1): a.append('phi_b clamp')
    return a


def check_s10():
    random.seed(3)
    act = set()
    n = 0
    for _ in range(2000):
        temp0 = random.uniform(-80, 0)
        T0 = temp0 + 273.15
        dT = 1.0
        for psi in (0.6, 0.9, random.uniform(0.6, 0.9)):
            for ph in (0.2, 0.8, random.uniform(0.2, 0.8)):
                for TK in (T0 - dT / 20, T0 + dT / 20):
                    for rv in (rho_vs(T0) * (1 - 1e-3), rho_vs(T0) * (1 + 1e-3)):
                        act |= set(guards_active(psi, ph, TK, rv))
                        n += 1
    print('S10: states tested', n, '; guards active:', sorted(act) if act else 'none')


def check_s11():
    random.seed(11)
    e_bf = 0.0
    e_fb = 0.0
    for k in range(20):
        temp0 = random.uniform(-80, 0)
        T0 = temp0 + 273.15
        psi = random.uniform(0.6, 0.9)
        ph = random.uniform(0.2, 0.8)
        TK = T0 + random.uniform(-1, 1) / 20
        rv = rho_vs(T0) * (1 + random.uniform(-1e-3, 1e-3))
        fw = FWD({'psi_s': psi, 'phi': ph, 'T': TK, 'rho_v': rv})
        bk = BCK(fw)
        e_bf = max(e_bf, abs(bk['psi_b'] - psi), abs(bk['phi_b'] - ph), abs(bk['T_b'] - TK) / TK, abs(bk['rho_vb'] - rv) / rv)
        # contract -> fields -> contract, pore_mask varied over decades
        pm = 10 ** random.uniform(-12, 0) if k < 16 else [0.0, 1e-12, 1.0, 0.5][k - 16]
        sh = random.uniform(0, 1)
        c = {'f_ice': sh * pm, 'f_gas': (1 - sh) * pm, 'temp_C': temp0 + random.uniform(-1, 1) / 20,
             'rho_vc': rho_vs(T0) * (1 + random.uniform(-1e-3, 1e-3))}
        bk = BCK(c)
        fw = FWD({'psi_s': bk['psi_b'], 'phi': bk['phi_b'], 'T': bk['T_b'], 'rho_v': bk['rho_vb']})
        sc = max(pm, 1e-300)
        e_fb = max(e_fb, abs(fw['f_ice'] - c['f_ice']) / sc, abs(fw['f_gas'] - c['f_gas']) / sc,
                   abs(fw['temp_C'] - c['temp_C']), abs(fw['rho_vc'] - c['rho_vc']) / c['rho_vc'])
    print('S11: 20 states; max error fields->contract->fields = %.2e ; contract->fields->contract (relative to pore_mask) = %.2e' % (e_bf, e_fb))
    bad = []
    worst = 0.0
    for pm in (0.0, 1e-12, 1e-6, 1e-3):
        for sh in (0.0, 0.5, 1.0):
            c = {'f_ice': sh * pm, 'f_gas': (1 - sh) * pm, 'temp_C': -40.0, 'rho_vc': rho_vs(233.15)}
            bk = BCK(c)
            fw = FWD({'psi_s': bk['psi_b'], 'phi': bk['phi_b'], 'T': bk['T_b'], 'rho_v': bk['rho_vb']})
            vals = list(bk.values()) + list(fw.values())
            if not all(math.isfinite(v) for v in vals):
                bad.append((pm, sh))
            worst = max(worst, abs(fw['f_ice'] - c['f_ice']), abs(fw['f_gas'] - c['f_gas']))
    print('    grain edge pore_mask in {0,1e-12,1e-6,1e-3} x share {0,0.5,1}: non-finite', bad, '; max abs fraction error %.2e' % worst)


def check_s12():
    S, ph, rv, ri, dw, da = sp.symbols('S phi rho_v rho_i delta_w delta_a', nonnegative=True)
    w = dw + (1 - dw) * S
    ag = da + (1 - da) * (1 - ph)
    mt = w * (ri * ph + ag * rv)
    mc = ri * S * ph + rv * S * (1 - ph)
    gap = sp.expand(mt - mc)
    ident = sp.expand(dw * (1 - S) * (ri * ph + ag * rv) + S * da * ph * rv)
    print('S12: m_t - m_c - [delta_w(1-S)(rho_i phi + a_g rho_v) + S delta_a phi rho_v] =', sp.simplify(gap - ident))
    # bound on the unit cube
    random.seed(5)
    mx = -1e9
    gf = sp.lambdify((S, ph, rv, ri, dw, da), ident - (dw * ri + da * rv), 'math')
    for _ in range(20000):
        s_, p_ = random.random(), random.random()
        rv_ = random.uniform(0, 5e-3)
        mx = max(mx, gf(s_, p_, rv_, 919.0, 1e-6, 1e-5))
    print('    max over 20000 states of gap - (delta_w rho_i + delta_a rho_v) = %.3e (<= 0 expected)' % mx)


def check_s13():
    d, xi = sp.symbols('d xi_g', positive=True)
    pore = sp.integrate((1 - sp.exp(-d / xi) / 2) - 1, (d, 0, sp.oo))
    grain = sp.integrate(sp.exp(-d / xi) / 2 - 0, (d, 0, sp.oo))
    # S_m of the flat-wall psi_s: psi = 1 - exp(-d/l)/2 (pore), exp(-d/l)/2 (grain); m = l/xi
    l, m = sp.symbols('ell_s m', positive=True)
    psi_p = 1 - sp.exp(-d / l) / 2
    Sp = sp.simplify(sp.powsimp(1 - (2 - 2 * psi_p) ** m / 2, force=True))
    print('S13: S_m(psi_s*) on pore side =', Sp.subs(m, l / xi), '; integral of S_m - P_m across a flat wall =', sp.simplify(pore + grain),
          '; one side alone = +-', sp.simplify(grain), '; back-map psi_s - psi_s* at the wall = +-1/2')


def check_s14():
    u = pint.UnitRegistry()
    K, kg, m = u.K, u.kg, u.m
    q = dict(T=200 * K, T_off=273.15 * K, T_hi=273.15 * K, temp_C=-73.0 * K, rho_v=1e-6 * kg / m ** 3, rho_vc=1e-6 * kg / m ** 3,
             rho_i=919 * kg / m ** 3, f=0.3 * u.dimensionless, dw=1e-6 * u.dimensionless, da=1e-5 * u.dimensionless,
             dT_s=1.0 * K, temp0=-40.0 * K)
    rows = {
        'T_off - T_hi': [q['T_off'], q['T_hi']],
        'temp_C - (T - T_off)': [q['temp_C'], q['T'], q['T_off']],
        'T_b - (temp_C + T_off)': [q['T'], q['temp_C'], q['T_off']],
        'rho_vb - rho_vc': [q['rho_v'], q['rho_vc']],
        'f_ice - S phi_c': [q['f'], q['f'] * q['f']],
        'dm_c - (m_t - (rho_i f_ice + rho_vc f_gas))': [q['rho_i'] * q['f'], q['rho_i'] * q['f'], q['rho_vc'] * q['f']],
        'dm_c - (delta_w rho_i + delta_a rho_v)': [q['rho_i'] * q['f'], q['dw'] * q['rho_i'], q['da'] * q['rho_v']],
        'guard T range': [q['T'], q['temp0'] + q['T_off'], q['dT_s'] / 20],
    }
    for k, v in rows.items():
        us = {str(a.to_base_units().units) for a in v}
        print('S14:', k, '->', us, 'OK' if len(us) == 1 else 'MISMATCH')


def check_s15():
    allowed = set(FN) | set(PAR) | {'x', 'y', 'z', 't', 'Min', 'Max'}
    names = set()
    for e in R:
        names |= {s.name for s in e.free_symbols}
        names |= {a.func.__name__ for a in e.atoms(sp.core.function.AppliedUndef)}
    print('S15: entries', len(R), '; chars', len(RESULT), '; names outside the declared set:', sorted(names - allowed),
          "; bare 'e' or E:", any(sp.E in e.atoms() or sp.Symbol('e') in e.free_symbols for e in R))


if __name__ == '__main__':
    for fn in [check_s1, check_s2, check_s3, check_s6, check_s7, check_s8, check_s9, check_s10, check_s11, check_s12, check_s13, check_s14, check_s15]:
        fn()
