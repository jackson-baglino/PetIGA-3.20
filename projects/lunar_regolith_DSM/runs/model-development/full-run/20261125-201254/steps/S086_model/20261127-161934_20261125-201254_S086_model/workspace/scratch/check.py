"""Checks for S086 (model.json). Run: python scratch/check.py"""
import json
import math
import random

import numpy as np
import sympy as sp

M = json.load(open('model.json'))
P = {p['name']: p for p in M['params']}
FIELDS = [f['name'] for f in M['fields']]
FUN = [(f['name'], f['expr'], f.get('units')) for f in M['functions']]

# numbers for evaluation
VAL = {n: p['value'] for n, p in P.items() if 'value' in p}
H = 1.5e-7


def resolution_values(VAL):
    v = dict(VAL)
    ns = {**v, 'sqrt': math.sqrt, 'pi': math.pi, 'Min': min, 'Max': max}
    v['W'] = eval(P['W']['resolution']['choice'], ns)
    ns['W'] = v['W']
    v['xi_g'] = eval(P['xi_g']['resolution']['choice'], ns)
    v['ell_s'] = eval(P['ell_s']['resolution']['choice'], ns)
    return v


RV = resolution_values(VAL)


def law_rho_vs(TK):
    kp = [VAL['k_p%d' % i] for i in range(6)]
    P_vs = math.exp(kp[0] / TK + kp[1] + kp[2] * TK + kp[3] * TK ** 2 + kp[4] * TK ** 3 + kp[5] * math.log(TK))
    return VAL['m_w'] * P_vs / (VAL['k_B'] * TK)


def law_D(TK):
    return VAL['D_wa0'] * (TK / VAL['T_wa0']) ** VAL['n_wa']


# ---------------------------------------------------------------- S1 value rule
def check_value_rule():
    W, xi, ell = RV['W'], RV['xi_g'], RV['ell_s']
    m = ell / xi
    nx, ny = round(90e-6 / H), round(48e-6 / H)
    unknowns = 4 * (nx + 2) * (ny + 2)
    epl = {n: P[n]['resolution']['elements_per_length'] for n in ('W', 'xi_g', 'ell_s')}
    spac = {n: RV[n] / epl[n] for n in epl}
    print('VALUE: W = %.4f um, xi_g = %.4f um, ell_s = %.4f um, m_sh = %.4f, delta_g = %.3f um ; mesh %d x %d, '
          'unknowns %d (<= 800000: %s) ; spacing choice/epl: %s' % (
              W * 1e6, xi * 1e6, ell * 1e6, m, H / 2 * 1e6, nx, ny, unknowns, unknowns <= 800000,
              {k: '%.4f um' % (v * 1e6) for k, v in spac.items()}))


# ---------------------------------------------------------------- laws
def check_laws():
    out = []
    for T in (193.15, 233.15, 273.15):
        out.append('T=%.2f rho_vs=%.4e D_v=%.4e' % (T, law_rho_vs(T), law_D(T)))
    print('LAWS:', ' ; '.join(out), '; S085 reference rho_vs(193.15)=6.1531e-07, rho_vs(273.15)=4.8498e-03, D_v(193.15)=1.1632e-05')


# ---------------------------------------------------------------- x_leak root
def check_xleak():
    from scipy.optimize import brentq
    from scipy.special import gamma as G
    m = RV['ell_s'] / RV['xi_g']

    def f(x, m):
        Bm = math.sqrt(math.pi) * G(m / 2) / G((m + 1) / 2)
        return x / m * 2 ** (m - 1) * math.exp(-x / 2) / Bm - 0.01
    r = brentq(f, 5, 60, args=(m,))
    r85 = brentq(f, 5, 60, args=(5.7713,))
    print('XLEAK: m = %.4f -> x_leak = %.4f (file %.4f) ; S085 check m=5.7713 -> %.4f (S085 17.9196)' % (
        m, r, VAL['x_leak'], r85))
    return r


# ---------------------------------------------------------------- known limits
def check_limits():
    W, xi = RV['W'], RV['xi_g']
    da = VAL['delta_a']
    ln_t = math.log(math.sqrt(2) * da ** -1.5)
    c_t = math.sqrt(2) * W * ln_t
    Thi, Tlo = 273.15, 193.15

    def ell_k(T, a):
        return math.sqrt(2 * math.pi * VAL['m_w'] / (VAL['k_B'] * T)) * law_D(T) / a
    lkmax = ell_k(Thi, 1e-4)
    ell_p, eps_leak = 1e-5, 0.01
    bound = eps_leak * (ell_p - c_t) / (ell_p + 2 * lkmax)
    ratio = da * (ell_p + 2 * lkmax) / (ell_p - c_t)
    lpmin = [(eps_leak * c_t + 2 * da * ell_k(Thi, a)) / (eps_leak - da) for a in (1e-4, 1e-3)]
    lo_bound = 2.220446e-16 * VAL['rho_i'] / law_rho_vs(Tlo)
    loss = xi / (2 * 5e-6)

    # tilt
    def tilt(T, a):
        d0 = VAL['gamma_iv'] * VAL['m_w'] / (VAL['rho_i'] * VAL['k_B'] * T)
        h = 1e-3
        gT = (math.log(law_rho_vs(T + h)) - math.log(law_rho_vs(T - h))) / (2 * h)
        dTp = 1.0 * ell_p / 90e-6
        lk = ell_k(T, a)
        U = gT * dTp / 2 * lk / (lk + ell_p)
        return math.sqrt(2) * W / (6 * d0) * U, U
    s193, U193 = tilt(193.15, 1e-3)
    s_all = [tilt(T, a)[0] for T in (193.15, 233.15, 273.15) for a in (1e-3, 1.0)]
    print('LIMITS: ln_t = %.4f ; c_t = %.4f um ; ell_kmax = %.4e m ; delta_a upper bound = %.4e (delta_a = 1e-5 meets: %s), '
          'lower bound = %.3e ; leak ratio = %.4e ; thinnest ice <=1%%: %.3f um (1e-4), %.3f um (1e-3) ; loss 5 um layer = %.4f%% ; '
          'tilt 193 K a=1e-3: s = %.4f (U_i = %.4e) ; max tilt all = %.4f (< s_cap 0.5: %s)' % (
              ln_t, c_t * 1e6, lkmax, bound, da <= bound, lo_bound, ratio, lpmin[0] * 1e6, lpmin[1] * 1e6,
              loss * 100, s193, U193, max(s_all), max(s_all) < 0.5))


def check_test_minimums():
    W, xi, ell = RV['W'], RV['xi_g'], RV['ell_s']
    v = VAL
    lT_W = 2 * v['J_k'] * (1 - v['k_a'] / v['k_i']) * W / v['eps_q']
    lT_G = 2 * v['G_g'] * W / v['eps_q']
    lT_xi = 2 * v['m_ra'] * xi / v['eps_q']
    th = math.radians(20)
    lc_foot = (xi * abs(math.cos(th)) + v['c_foot'] * W) / (v['eps_c'] * math.sin(th))
    lc_yu = v['C_Y'] * xi / ((math.pi / 90) * math.sin(th))
    d0 = [v['gamma_iv'] * v['m_w'] / (v['rho_i'] * v['k_B'] * T) for T in (193.15, 273.15)]
    st = v['A_st'] * (H / ell) ** v['b_st']
    print('TESTMIN: ell_T >= %.2f um (heat W), %.2f um (GT W), %.2f um (xi_g) ; ell_c >= %.3f um (foot), %.3f um (Yu) ; '
          'd0/xi_g = %.3f%%..%.3f%% ; staircase 0/1 tilt = %.2f deg (needs ell_s >= %.3f um)' % (
              lT_W * 1e6, lT_G * 1e6, lT_xi * 1e6, lc_foot * 1e6, lc_yu * 1e6, d0[1] / xi * 100, d0[0] / xi * 100,
              math.degrees(st), H * (v['A_st'] / (math.pi / 90)) ** (1 / v['b_st']) * 1e6))


# ---------------------------------------------------------------- bounds vs choice
def check_bounds():
    ns = {**RV, 'sqrt': math.sqrt, 'pi': math.pi, 'Min': min, 'Max': max, 'Abs': abs, 'cos': math.cos,
          'sin': math.sin}
    res = {}
    for n in ('W', 'xi_g', 'ell_s'):
        worst = []
        for th_deg in np.linspace(20, 160, 141):
            ns['theta'] = math.radians(th_deg)
            lo, hi = [eval(b, ns) for b in P[n]['resolution']['bounds']]
            c = eval(P[n]['resolution']['choice'], ns)
            worst.append((lo <= c * (1 + 1e-12), c <= hi * (1 + 1e-12), lo, hi, th_deg))
        ok_lo = all(w[0] for w in worst)
        ok_hi = all(w[1] for w in worst)
        lo_max = max(w[2] for w in worst)
        hi_min = min(w[3] for w in worst)
        res[n] = 'choice %.4f um in [%.4f, %.4f] um: lo %s hi %s' % (RV[n] * 1e6, lo_max * 1e6, hi_min * 1e6,
                                                                     ok_lo, ok_hi)
    # area-fraction mask for ell_s
    ns2 = dict(ns)
    ns2['h_vox'] = 0.0
    lo_af = eval(P['ell_s']['resolution']['bounds'][0].replace('h_vox*', '0*'), ns2)
    print('BOUNDS:', ' ; '.join('%s: %s' % kv for kv in res.items()),
          '; ell_s lower bound with an area-fraction mask (staircase term 0): %.4f um' % (lo_af * 1e6))


# ---------------------------------------------------------------- names and parsing
RESERVED = {'e', 'E', 'I', 'S', 'N', 'Q', 'O', 'beta', 'gamma', 'zeta', 'lambda', 'Max', 'Min', 'Abs'}
FUNCS = {'exp', 'log', 'sqrt', 'tanh', 'sinh', 'cosh', 'sin', 'cos', 'Abs', 'Max', 'Min'}


def base_names():
    names = set(P) | {a['name'] for a in M['aux']} | {'x', 'y', 'z', 't', 'pi'}
    for f in FIELDS:
        names |= {f, f + '_t', 'grad_%s_x' % f, 'grad_%s_y' % f, 'grad_%s_z' % f}
    names |= {'grad_pore_mask_x', 'grad_pore_mask_y', 'grad_pore_mask_z'}
    return names


def names_in(expr):
    import re
    toks = set(re.findall(r'[A-Za-z_][A-Za-z0-9_]*', expr))
    return toks - FUNCS


def check_names():
    known = base_names()
    bad, declared = [], [n for n in list(P) + [f[0] for f in FUN] + FIELDS]
    for n, e, _ in FUN:
        und = names_in(e) - known
        if und:
            bad.append((n, und))
        known.add(n)
    for f, eq in M['equations'].items():
        for e in [eq['F0']] + eq['F1']:
            und = names_in(e) - known
            if und:
                bad.append((f, und))
    contract = {'ice_fraction', 'gas_fraction', 'T', 'rho_v'}
    tc_known = set(P) | {'pore_mask', 'x', 'y', 'z', 'pi'} | set(FIELDS)
    for k, e in M['to_contract'].items():
        und = names_in(e) - tc_known
        if und:
            bad.append(('to_' + k, und))
    fc_known = set(P) | {'pore_mask', 'x', 'y', 'z', 'pi'} | contract
    for k, e in M['from_contract'].items():
        und = names_in(e) - fc_known
        if und:
            bad.append(('from_' + k, und))
    for f in M['fields']:
        und = names_in(str(f.get('grain_value', 0))) - fc_known
        if und:
            bad.append(('grain_' + f['name'], und))
    for p in M['params']:
        if 'resolution' in p:
            for e in p['resolution']['bounds'] + [p['resolution']['choice']]:
                und = names_in(str(e)) - (set(P) | {'pi'})
                if und:
                    bad.append(('res_' + p['name'], und))
    reserved = sorted(set(declared) & RESERVED)
    # bare numbers that are not integers or simple fractions inside expressions
    import re
    all_exprs = [e for _, e, _ in FUN] + [e for eq in M['equations'].values() for e in [eq['F0']] + eq['F1']] + \
        list(M['to_contract'].values()) + list(M['from_contract'].values()) + \
        [str(x) for p in M['params'] if 'resolution' in p for x in p['resolution']['bounds'] + [p['resolution']['choice']]] + \
        [str(x) for f in M['fields'] for x in f['test_range'] + f.get('bounds', []) + [f.get('grain_value', 0)]]
    decimals = sorted({m for e in all_exprs for m in re.findall(r'(?<![A-Za-z_0-9])\d+\.\d+|\d+e-?\d+', e)})
    try:
        import jsonschema
        jsonschema.validate(M, json.load(open('inputs/model_format.schema.json')))
        schema = 'valid'
    except ImportError:
        import re as _re
        errs = []
        sch = json.load(open('inputs/model_format.schema.json'))
        if set(M) - set(sch['properties']) or set(sch['required']) - set(M):
            errs.append('top-level keys')
        if not _re.match(sch['properties']['name']['pattern'], M['name']):
            errs.append('name')
        pk = set(sch['properties']['params']['items']['properties'])
        for p in M['params']:
            kinds = [k for k in ('value', 'from', 'condition', 'resolution') if k in p]
            if len(kinds) != 1 or set(p) - pk or not _re.match(r'^[A-Za-z][A-Za-z0-9_]{0,47}$', p['name']):
                errs.append(p['name'])
            if 'resolution' in p and set(p['resolution']) != {'bounds', 'choice', 'elements_per_length', 'derived_in'}:
                errs.append(p['name'] + ' resolution keys')
        fk = set(sch['properties']['fields']['items']['properties'])
        errs += [f['name'] for f in M['fields'] if set(f) - fk or len(f['test_range']) != 2]
        errs += [f['name'] for f in M['functions'] if set(f) - {'name', 'units', 'description', 'expr'} or len(f['expr']) > 6000]
        errs += [k for k, eq in M['equations'].items() if set(eq) - {'F0', 'F1', 'description'} or k not in FIELDS]
        if set(M['to_contract']) != {'ice_fraction', 'gas_fraction', 'T', 'rho_v'}:
            errs.append('to_contract')
        if set(M['from_contract']) != set(FIELDS):
            errs.append('from_contract')
        if M['aux'][0]['name'] != 'pore_mask':
            errs.append('aux')
        schema = 'jsonschema not installed; manual structural check errors: %s' % errs
    except Exception as ex:
        schema = 'INVALID: %s' % str(ex)[:300]
    print('NAMES: undeclared %s ; reserved names declared %s ; decimal numbers inside expressions %s ; schema %s ; '
          'fields %s ; functions %d ; params %d' % (bad, reserved, decimals, schema, FIELDS, len(FUN), len(P)))


# ---------------------------------------------------------------- sympy expansion of the model
LOC = {'Max': sp.Max, 'Min': sp.Min, 'Abs': sp.Abs, 'pi': sp.pi, 'exp': sp.exp, 'log': sp.log, 'sqrt': sp.sqrt,
       'cos': sp.cos, 'sin': sp.sin, 'tanh': sp.tanh, 'sinh': sp.sinh, 'cosh': sp.cosh}


def sym(name):
    return sp.Symbol(name, real=True)


def model_exprs():
    loc = dict(LOC)
    for n in base_names():
        if n != 'pi':
            loc[n] = sym(n)
    for n, e, _ in FUN:
        loc[n] = sp.sympify(e, locals=loc)
    eqs = {}
    for f, eq in M['equations'].items():
        eqs[f] = (sp.sympify(eq['F0'], locals=loc), [sp.sympify(c, locals=loc) for c in eq['F1']])
    return loc, eqs


def s078_exprs():
    """S078 residual pieces transcribed independently from S078 result_latex (T in K = T + T_C0)."""
    s = {n: sym(n) for n in base_names() if n != 'pi'}
    T = s['T'] + s['T_C0']
    T0 = s['temp0'] + s['T_C0']
    m = s['ell_s'] / s['xi_g']
    ps = s['psi_s']
    S_m = sp.Piecewise((0, ps <= 0), ((2 * ps) ** m / 2, ps <= sp.Rational(1, 2)),
                       (1 - (2 - 2 * ps) ** m / 2, ps <= 1), (1, True))
    w = s['delta_w'] + (1 - s['delta_w']) * S_m
    da = s['delta_a']
    a_g = da + (1 - da) * sp.Piecewise((1, s['phi'] <= 0), (1 - s['phi'], s['phi'] <= 1), (0, True))
    gphi = [s['grad_phi_%s' % c] for c in 'xyz']
    grT = [T * s['grad_rho_v_%s' % c] + s['rho_v'] * s['grad_T_%s' % c] for c in 'xyz']
    N = sum(g ** 2 for g in gphi) + da ** 2 / s['W'] ** 2
    Gn = sum(a * b for a, b in zip(gphi, grT)) / N
    kp = [s['k_p%d' % i] for i in range(6)]
    rho_vs = s['m_w'] * sp.exp(kp[0] / T + kp[1] + kp[2] * T + kp[3] * T ** 2 + kp[4] * T ** 3 + kp[5] * sp.log(T)) / (s['k_B'] * T)
    D_v = s['D_wa0'] * (T / s['T_wa0']) ** s['n_wa']
    J = [-D_v / T * (a_g * grT[i] + (1 - a_g) * gphi[i] * Gn) for i in range(3)]
    k = s['k_i'] * w * s['phi'] + s['k_a'] * w * (1 - s['phi']) + s['k_r'] * (1 - w)
    C_g = s['p_atm'] * s['M_a'] * s['c_a'] / (s['N_A'] * s['k_B'] * T0)
    C = s['c_i'] * s['rho_i'] * w * s['phi'] + C_g * w * (1 - s['phi']) + s['c_r'] * s['rho_r'] * (1 - w)
    d0 = s['gamma_iv'] * s['m_w'] / (s['rho_i'] * s['k_B'] * T)
    lam = sp.sqrt(2) * s['W'] / (6 * d0)
    beta = sp.sqrt(2 * sp.pi * s['m_w'] / (s['k_B'] * T)) / s['alpha_c']
    a_e = sp.Float('0.5538925')
    tau41 = s['W'] ** 2 / (rho_vs * d0) * (s['rho_i'] * beta + a_e * (s['rho_i'] - rho_vs) * s['W'] / D_v)
    U = s['rho_v'] / rho_vs - 1
    sbar = sp.Min(sp.Max(lam * U, -sp.Rational(1, 2)), sp.Rational(1, 2))
    Q = 1 + 1.9582 * sbar ** 2 - 7.5986 * sbar ** 4 + 24.7965 * sbar ** 6 - 34.8477 * sbar ** 8
    tau = tau41 / Q
    eps_rho = sp.Rational(1, 100) * d0.subs(s['T'], s['temp0']) / s['R_ref']
    Glim = sp.Max(0, s['eps_v'] * rho_vs / sp.Max(s['rho_v'], eps_rho * rho_vs) - 1) * sp.Max(s['phi_t'], 0)
    gps = [s['grad_psi_s_%s' % c] for c in 'xyz']
    dS = sp.diff(S_m, ps)
    gpsi_norm = dS * sp.sqrt(sum(g ** 2 for g in gps))
    ph = s['phi']
    F0_phi = w * tau * (s['phi_t'] + Glim) + S_m * 2 * ph * (1 - ph) * (1 - 2 * ph) \
        - S_m * lam * 30 * ph ** 2 * (1 - ph) ** 2 * U - sp.sqrt(2) * s['W'] * sp.cos(s['theta']) * ph * (1 - ph) * gpsi_norm
    F1_phi = [S_m * s['W'] ** 2 * g for g in gphi]
    # storages, time derivative by the chain rule over (phi, rho_v, T, psi_s)
    store_m = w * (s['rho_i'] * ph + a_g * s['rho_v'])
    store_e = C * (s['T'] - s['temp0']) + s['L_sub'] * w * a_g * s['rho_v']

    def dt(expr):
        return sum(sp.diff(expr, s[u]) * s[u + '_t'] for u in ('phi', 'rho_v', 'T', 'psi_s'))
    F0_m = -dt(store_m)
    F1_m = [S_m * Ji for Ji in J]
    F0_e = -dt(store_e)
    F1_e = [-k * s['grad_T_%s' % c] + s['L_sub'] * S_m * J[i] for i, c in enumerate('xyz')]
    F0_psi = s['psi_s'] - s['pore_mask']
    F1_psi = [s['ell_s'] ** 2 * g for g in gps]
    return s, {'psi_s': (F0_psi, F1_psi), 'phi': (F0_phi, F1_phi), 'rho_v': (F0_m, F1_m), 'T': (F0_e, F1_e)}


def random_state(rng, T_C=-80.0, alpha=1e-3, theta_deg=20.0):
    v = dict(RV)
    v.update(temp0=T_C, alpha_c=alpha, theta=math.radians(theta_deg))
    TK = T_C + 273.15
    rvs = law_rho_vs(TK)
    v['phi'] = rng.uniform(0.05, 0.95)
    v['psi_s'] = rng.uniform(0.05, 0.95)
    v['rho_v'] = rvs * rng.uniform(0.996, 1.004)
    v['T'] = T_C + rng.uniform(-0.005, 0.005)
    v['pore_mask'] = rng.choice([0.0, 1.0])
    for f, sc in (('phi', 1e6), ('psi_s', 1e6), ('rho_v', rvs * 1e5), ('T', 1e3)):
        for c in 'xyz':
            v['grad_%s_%s' % (f, c)] = rng.uniform(-1, 1) * sc
    v['grad_pore_mask_x'] = v['grad_pore_mask_y'] = v['grad_pore_mask_z'] = 0.0
    v['phi_t'] = rng.uniform(-1, 1) * 1e-4
    v['rho_v_t'] = rng.uniform(-1, 1) * rvs * 1e-4
    v['T_t'] = rng.uniform(-1, 1) * 1e-4
    v['psi_s_t'] = 0.0
    v['x'] = v['y'] = v['z'] = v['t'] = 0.0
    return v


def check_vs_s078():
    loc, eqs = model_exprs()
    s, ref = s078_exprs()
    rng = random.Random(1)
    worst = {f: 0.0 for f in eqs}
    for T_C, alpha, th in ((-80.0, 1e-3, 20.0), (-40.0, 1.0, 90.0), (-0.5, 1e-4, 160.0)):
        for _ in range(6):
            v = random_state(rng, T_C, alpha, th)
            sub = {sym(k): val for k, val in v.items() if sym(k) in s.values() or True}
            for f in eqs:
                for a, b in zip([eqs[f][0]] + eqs[f][1], [ref[f][0]] + ref[f][1]):
                    va = float(sp.N(a.subs(sub)))
                    vb = float(sp.N(b.subs(sub)))
                    rel = abs(va - vb) / max(abs(va), abs(vb), 1e-300)
                    worst[f] = max(worst[f], rel)
    print('S078: max relative difference model vs S078 transcription over (F0, F1x, F1y, F1z), 18 random states '
          '(193/233/272.65 K, alpha_c 1e-3/1/1e-4, 20/90/160 deg):', {k: '%.1e' % v for k, v in worst.items()},
          '; a_e used in model = %.7f' % float(VAL['a_k'] - math.pi * VAL['delta_a'] / 4))


def check_conservation():
    """R_e - L_sub R_m = conduction + ice latent source, with the model's own F0, F1."""
    loc, eqs = model_exprs()
    s = {n: sym(n) for n in base_names() if n != 'pi'}
    F0m, F1m = eqs['rho_v']
    F0e, F1e = eqs['T']
    L = s['L_sub']
    # F0 part
    w = loc['w_wt']
    C = loc['C_v']
    lhs0 = sp.simplify(F0e - L * F0m - (-(loc['C_v_t'] * (s['T'] - s['temp0']) + C * s['T_t']) + L * s['rho_i'] * w * s['phi_t']))
    lhs1 = [sp.simplify(F1e[i] - L * F1m[i] - (-loc['k_v'] * s['grad_T_%s' % c])) for i, c in enumerate('xyz')]
    # periodic 1D integral of d_x F1 with smooth periodic fields
    x = sp.Symbol('x')
    rng = random.Random(3)
    v = random_state(rng)
    Lp = 4e-6
    k = 2 * sp.pi / Lp
    fld = {'phi': 0.5 + 0.4 * sp.sin(k * x), 'psi_s': 0.7 + 0.2 * sp.cos(k * x),
           'rho_v': v['rho_v'] * (1 + 0.003 * sp.sin(2 * k * x)), 'T': v['T'] + 0.003 * sp.cos(k * x)}
    sub = {}
    for f, ex in fld.items():
        sub[sym(f)] = ex
        sub[sym('grad_%s_x' % f)] = sp.diff(ex, x)
        sub[sym('grad_%s_y' % f)] = 0
        sub[sym('grad_%s_z' % f)] = 0
    other = {sym(n): val for n, val in v.items() if n not in fld and not n.startswith('grad_')}
    res = []
    for F1 in (F1m[0], F1e[0]):
        g = F1.subs(sub).subs(other)
        fx = sp.lambdify(x, g, 'mpmath')
        import mpmath
        mpmath.mp.dps = 30
        integral = fx(Lp) - fx(0)  # int_0^Lp d_x F1 dx
        scale = max(abs(fx(Lp * i / 7)) for i in range(7))
        res.append((float(integral), float(scale)))
    print('CONSERV: (R_e - L R_m) F0 part - [-(C_t (T-T_0) + C T_t) + L rho_i w phi_t] = %s ; F1 part - (-k grad T) = %s ; '
          'periodic int d_x(psi J) = %.1e (scale %.1e), int d_x F_E = %.1e (scale %.1e)' % (
              lhs0, lhs1, res[0][0], res[0][1], res[1][0], res[1][1]))


# ---------------------------------------------------------------- helper identities
def check_helpers():
    loc, _ = model_exprs()
    ps = sym('psi_s')
    S = loc['S_sh']
    dS = loc['dS_sh']
    vals = []
    for m in (1.5, 5.726, 9.0):
        for p in (-0.2, 0.01, 0.2, 0.49, 0.51, 0.8, 0.99, 1.3):
            sub = {sym('ell_s'): m, sym('xi_g'): 1.0, ps: p}
            h = 1e-7
            num = (float(S.subs({**sub, ps: p + h})) - float(S.subs({**sub, ps: p - h}))) / (2 * h)
            vals.append(abs(num - float(dS.subs(sub))) / max(1.0, abs(num)))
    # sum form equality (S050) for p in [0,1]
    diffs = []
    for p in np.linspace(0, 1, 21):
        m = 5.726
        Ssum = (2 * min(p, 0.5)) ** m / 2 + 0.5 - (2 - 2 * max(p, 0.5)) ** m / 2
        diffs.append(abs(Ssum - float(S.subs({sym('ell_s'): m, sym('xi_g'): 1.0, ps: p}))))
    # floor of |grad psi_s|
    W = RV['W']
    gfl = VAL['delta_a'] / W
    m = RV['ell_s'] / RV['xi_g']
    err_max = math.sqrt(2) * W * m * gfl / 4
    size = gfl * RV['ell_s'] ** 2
    print('HELPERS: max|dS_sh - numeric dS/dpsi_s| = %.1e ; max|product - sum form| = %.1e ; gradient floor delta_a/W = %.1f m^-1, '
          'max change of the wetting term sqrt2 W m g_fl/4 = %.1e, width of the region it acts on ~ g_fl ell_s^2 = %.1e m' % (
              max(vals), max(diffs), gfl, err_max, size))


# ---------------------------------------------------------------- contract
def ev(expr, ns):
    return eval(expr, {'Min': min, 'Max': max, 'Abs': abs, 'sqrt': math.sqrt, 'pi': math.pi, 'exp': math.exp,
                       'log': math.log, 'cos': math.cos, 'sin': math.sin, **ns})


def check_contract():
    ns = dict(RV)
    err_psi, err_phi, sumbad = 0.0, 0.0, 0.0
    for ps in np.linspace(0.05, 0.95, 37):
        for ph in np.linspace(0.0, 1.0, 11):
            ns.update(psi_s=float(ps), phi=float(ph), T=-50.0, rho_v=1e-5, pore_mask=1.0)
            fi = ev(M['to_contract']['ice_fraction'], ns)
            fg = ev(M['to_contract']['gas_fraction'], ns)
            sumbad = max(sumbad, max(0.0, fi + fg - 1), max(0.0, -fi), max(0.0, -fg))
            back = dict(RV, ice_fraction=fi, gas_fraction=fg, T=-50.0, rho_v=1e-5, pore_mask=1.0)
            err_psi = max(err_psi, abs(ev(M['from_contract']['psi_s'], back) - ps))
            err_phi = max(err_phi, abs(ev(M['from_contract']['phi'], back) - ph))
    # grains: zero fractions, pore_mask = 0
    g = dict(RV, ice_fraction=0.0, gas_fraction=0.0, T=-50.0, rho_v=0.0, pore_mask=0.0)
    grain = {f['name']: ev(str(f.get('grain_value')), g) for f in M['fields']}
    maps = {k: ev(e, g) for k, e in M['from_contract'].items()}
    finite = all(math.isfinite(v) for v in list(grain.values()) + list(maps.values()))
    print('CONTRACT: round trip on 0.05<=psi_s<=0.95, 0<=phi<=1: psi_s err %.1e, phi err %.1e ; fractions in [0,1] with '
          'sum <= 1 (max violation %.1e) ; at pore_mask=0 with zero fractions: maps %s, grain values %s, finite %s' % (
              err_psi, err_phi, sumbad, maps, grain, finite))


# ---------------------------------------------------------------- units
def check_units():
    import pint
    ur = pint.UnitRegistry()
    Q = ur.Quantity

    def unit(u):
        return Q(1.0, u if u != '1' else 'dimensionless')

    def chk_same(a, b):
        a = a if isinstance(a, ur.Quantity) else Q(a, '')
        b = b if isinstance(b, ur.Quantity) else Q(b, '')
        if a.dimensionality != b.dimensionality:
            raise ValueError('mismatch %s vs %s' % (a.units, b.units))
        return a, b

    def Max(a, b):
        a, b = chk_same(a, b)
        return a if a.m >= b.to(a.units).m else b

    def Min(a, b):
        a, b = chk_same(a, b)
        return a if a.m <= b.to(a.units).m else b

    def dimless(a):
        a = a if isinstance(a, ur.Quantity) else Q(a, '')
        if not a.dimensionless:
            raise ValueError('not dimensionless: %s' % a.units)
        return a.to('').m

    def log_(a):
        return Q(math.log(dimless(a)), '')

    ns = {'Max': Max, 'Min': Min, 'Abs': abs, 'exp': lambda a: Q(math.exp(dimless(a)), ''),
          'log': log_, 'sqrt': lambda a: a ** 0.5, 'cos': lambda a: Q(math.cos(dimless(a)), ''),
          'sin': lambda a: Q(math.sin(dimless(a)), ''), 'pi': math.pi}
    v = random_state(random.Random(5))
    for p in M['params']:
        val = v.get(p['name'], RV.get(p['name'], 1.0))
        ns[p['name']] = Q(val, p['units'] if p['units'] != '1' else '')
    fu = {f['name']: f['units'] for f in M['fields']}
    for f in M['fields']:
        n = f['name']
        ns[n] = Q(v[n], fu[n] if fu[n] != '1' else '')
        ns[n + '_t'] = ns[n] / Q(1, 's')
        if n == 'psi_s':
            ns[n + '_t'] = Q(1e-9, '1/s')
        for c in 'xyz':
            ns['grad_%s_%s' % (n, c)] = Q(v['grad_%s_%s' % (n, c)], (fu[n] if fu[n] != '1' else '') + '/m' if fu[n] != '1' else '1/m')
    ns['pore_mask'] = Q(v['pore_mask'], '')
    bad = []
    for n, e, u in FUN:
        try:
            val = eval(e, ns)
            val = val if isinstance(val, ur.Quantity) else Q(val, '')
            if val.dimensionality != unit(u).dimensionality:
                bad.append((n, str(val.units), u))
            ns[n] = val
        except Exception as ex:
            bad.append((n, str(ex)))
    if bad:
        print('UNITS: function failures', bad)
    report = []
    for f, eq in M['equations'].items():
        F0 = eval(eq['F0'], ns)
        F0 = F0 if isinstance(F0, ur.Quantity) else Q(F0, '')
        # each additive term of F0: check via sympy split
        terms = sp.Add.make_args(sp.sympify(eq['F0'], locals={**LOC, **{k: sp.Symbol(k) for k in ns if k not in LOC}}))
        tu = set()
        for tm in terms:
            tv = eval(str(tm).replace('Max(', 'Max(').replace('Min(', 'Min('), ns)
            tv = tv if isinstance(tv, ur.Quantity) else Q(tv, '')
            tu.add(str(tv.to_base_units().units))
        divF1 = [(eval(c, ns) / Q(1, 'm')) for c in eq['F1']]
        same = all(d.dimensionality == F0.dimensionality for d in divF1) and len(tu) == 1
        report.append('%s: F0 [%s] terms %d same %s, div F1 same %s' % (f, F0.to_base_units().units, len(terms), len(tu) == 1, same))
    # bounds, choices, test ranges
    rb = []
    for n in ('W', 'xi_g', 'ell_s'):
        for e in P[n]['resolution']['bounds'] + [P[n]['resolution']['choice']]:
            val = eval(e, {**ns, 'theta': Q(0.5, '')})
            rb.append(str(val.to_base_units().units))
    tr = [str(eval(x, ns).to_base_units().units) for x in M['fields'][2]['test_range']]
    print('UNITS: function mismatches %s ; %s ; resolution bounds/choices units %s ; rho_v test range %s' % (
        bad, ' ; '.join(report), sorted(set(rb)), sorted(set(tr))))


if __name__ == '__main__':
    check_value_rule()
    check_laws()
    check_xleak()
    check_limits()
    check_test_minimums()
    check_bounds()
    check_names()
    check_helpers()
    check_contract()
    check_units()
    check_conservation()
    check_vs_s078()
