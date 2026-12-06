import json, re, math, random
import numpy as np
import sympy as sp
import pint

M = json.load(open('model.json'))
U = pint.UnitRegistry()
FN = {'exp': sp.exp, 'log': sp.log, 'sqrt': sp.sqrt, 'tanh': sp.tanh, 'sinh': sp.sinh, 'cosh': sp.cosh,
      'sin': sp.sin, 'cos': sp.cos, 'Abs': sp.Abs, 'Max': sp.Max, 'Min': sp.Min, 'pi': sp.pi}
FIELDS = [f['name'] for f in M['fields']]
PAR = {p['name']: p for p in M['params']}
FUNCS = M['functions']
CONTRACT = ['ice_fraction', 'gas_fraction', 'T', 'rho_v']


def names_in(s):
    return set(re.findall(r'[A-Za-z][A-Za-z0-9_]*', s)) - set(FN)


def P(s):
    loc = {n: sp.Symbol(n) for n in names_in(s)}
    loc.update(FN)
    return sp.sympify(s, locals=loc, rational=True)


def base_names():
    b = set(PAR) | {a['name'] for a in M['aux']} | {'x', 'y', 'z', 't'}
    for f in FIELDS + [a['name'] for a in M['aux']]:
        b |= {f, 'grad_%s_x' % f, 'grad_%s_y' % f, 'grad_%s_z' % f}
    for f in FIELDS:
        b.add(f + '_t')
    return b


def check_schema():
    # jsonschema is not installed: check the schema's rules by hand
    s = json.load(open('inputs/model_format.schema.json'))
    errs = []
    top = s['properties']
    errs += ['missing ' + k for k in s['required'] if k not in M]
    errs += ['extra ' + k for k in M if k not in top]
    if not re.fullmatch(top['name']['pattern'], M['name']):
        errs.append('name pattern')
    pat = s['$defs']['name']['pattern']
    for sect, req in (('fields', top['fields']['items']), ('aux', top['aux']['items']), ('params', top['params']['items']),
                      ('functions', top['functions']['items'])):
        for it in M[sect]:
            errs += ['%s.%s missing %s' % (sect, it.get('name'), k) for k in req['required'] if k not in it]
            errs += ['%s.%s extra %s' % (sect, it.get('name'), k) for k in it if k not in req['properties']]
            if not re.fullmatch(pat, it['name']):
                errs.append('pattern ' + it['name'])
            if sect == 'params':
                n = sum(k in it for k in ('value', 'from', 'condition', 'resolution'))
                if n != 1:
                    errs.append('oneOf ' + it['name'])
                if 'resolution' in it:
                    rq = req['properties']['resolution']
                    errs += ['res extra ' + k for k in it['resolution'] if k not in rq['properties']]
                    errs += ['res missing ' + k for k in rq['required'] if k not in it['resolution']]
                if 'condition' in it and it['condition'] not in ('alpha_c', 'theta'):
                    errs.append('condition ' + it['name'])
            if sect == 'fields':
                if len(it['test_range']) != 2 or ('bounds' in it and len(it['bounds']) != 2):
                    errs.append('range len ' + it['name'])
    if 'pore_mask' not in [a['name'] for a in M['aux']]:
        errs.append('no pore_mask')
    fnames = [f['name'] for f in M['fields']]
    if set(M['equations']) != set(fnames):
        errs.append('equations keys')
    for k, e in M['equations'].items():
        errs += ['eq extra ' + x for x in e if x not in ('F0', 'F1', 'F1x', 'F1y', 'F1z', 'description')]
    if set(M['to_contract']) != {'ice_fraction', 'gas_fraction', 'T', 'rho_v'}:
        errs.append('to_contract keys')
    if set(M['from_contract']) != set(fnames):
        errs.append('from_contract keys')
    longest = max(len(x) for x in re.findall(r'"([^"]*)"', json.dumps(M)))
    print('SCHEMA: rule violations', errs, '; longest string', longest, '(max 6000)')


def check_names():
    allowed = base_names()
    bad = []
    for f in FUNCS:
        u = names_in(f['expr']) - allowed
        if u:
            bad.append((f['name'], u))
        allowed.add(f['name'])
    for k, e in M['equations'].items():
        for s in [e['F0']] + e['F1']:
            u = names_in(s) - allowed
            if u:
                bad.append((k, u))
    tob = base_names() - {f + '_t' for f in FIELDS}
    for k, s in M['to_contract'].items():
        u = names_in(s) - tob
        if u:
            bad.append(('to:' + k, u))
    fromb = set(PAR) | {'pore_mask', 'x', 'y', 'z'} | set(CONTRACT)
    for k, s in M['from_contract'].items():
        u = names_in(s) - fromb
        if u:
            bad.append(('from:' + k, u))
    allexpr = json.dumps(M)
    bare_e = [m for m in re.findall(r'"[^"]*"', allexpr) if re.search(r'(?<![A-Za-z0-9_.])e(?![A-Za-z0-9_])', m)]
    reserved = {'e', 'E', 'I', 'N', 'O', 'Q', 'S', 'beta', 'gamma', 'lambda', 'zeta', 'x', 'y', 'z', 't', 'pi'}
    resv = [n for n in list(PAR) + [f['name'] for f in FUNCS] + FIELDS if n in reserved or n.startswith('grad_')
            or any(n == f + '_t' for f in FIELDS)]
    dup = len(set(PAR) | {f['name'] for f in FUNCS} | set(FIELDS)) != len(PAR) + len(FUNCS) + len(FIELDS)
    nums = []
    for s in [f['expr'] for f in FUNCS] + [x for e in M['equations'].values() for x in [e['F0']] + e['F1']] + \
            list(M['to_contract'].values()) + list(M['from_contract'].values()):
        for n in re.findall(r'(?<![A-Za-z_0-9])\d+\.\d*|\d+e-?\d+', s):
            nums.append(n)
    print('NAMES: undeclared', bad, '; reserved/clashing', resv, '; duplicate names', dup,
          '; bare e', bare_e, '; non-integer bare numbers', nums)


# ---------- units
def Q(units):
    return U.Quantity(1.0, units)


def uval(expr, env):
    if expr.is_Symbol:
        return env[str(expr)]
    if expr.is_Number:
        return U.Quantity(float(expr), '')
    if expr == sp.pi:
        return U.Quantity(math.pi, '')
    a = [uval(x, env) for x in expr.args]
    if expr.is_Add:
        for x in a[1:]:
            assert x.dimensionality == a[0].dimensionality, ('ADD mismatch', expr, [y.units for y in a])
        return a[0]
    if expr.is_Mul:
        r = a[0]
        for x in a[1:]:
            r = r * x
        return r
    if expr.is_Pow:
        b, p = a
        assert p.dimensionless
        pe = expr.args[1]
        if pe.is_Rational or pe.is_Integer:
            return U.Quantity(1.0, b.units) ** float(pe)
        assert b.dimensionless, ('POW of dimensional base by symbol', expr)
        return U.Quantity(1.0, '')
    f = expr.func
    if f in (sp.Max, sp.Min):
        a = [x for x, y in zip(a, expr.args) if not (y.is_Number and y == 0)]  # 0 carries any unit
        for x in a[1:]:
            assert x.dimensionality == a[0].dimensionality, ('MAXMIN mismatch', expr)
        return a[0]
    if f == sp.Abs:
        return a[0]
    if f in (sp.exp, sp.log, sp.sin, sp.cos, sp.tanh, sp.sinh, sp.cosh):
        assert a[0].dimensionless, ('transcendental of dimensional', expr, a[0].units)
        return U.Quantity(1.0, '')
    raise ValueError(expr)


def unit_env():
    env = {}
    for p in M['params']:
        env[p['name']] = Q(p['units'])
    for f in M['fields'] + M['aux']:
        env[f['name']] = Q(f['units'])
        for c in 'xyz':
            env['grad_%s_%s' % (f['name'], c)] = Q(f['units']) / U.m
        env[f['name'] + '_t'] = Q(f['units']) / U.s
    for c in 'xyz':
        env[c] = Q('m')
    env['t'] = Q('s')
    return env


def terms(e):
    e = sp.expand(e) if False else e
    return sp.Add.make_args(e)


def check_units():
    env = unit_env()
    out = []
    # params with expressions (resolution bounds, test ranges)
    for p in M['params']:
        if 'resolution' in p:
            r = p['resolution']
            for s in r['bounds'] + [r['choice']]:
                v = uval(P(s), env) if isinstance(s, str) else Q('m')
                assert v.dimensionality == Q(p['units']).dimensionality, (p['name'], s, v.units)
    for f in FUNCS:
        v = uval(P(f['expr']), env)
        ok = v.dimensionality == Q(f['units']).dimensionality
        if not ok:
            out.append(('FUNC', f['name'], str(v.units), f['units']))
        env[f['name']] = Q(f['units'])
    eqs = {}
    for k, e in M['equations'].items():
        f0 = P(e['F0'])
        u0 = uval(f0, env)
        # every additive term of F0 (after expanding one level of functions is not needed: functions checked above)
        for tm in sp.Add.make_args(f0):
            assert uval(tm, env).dimensionality == u0.dimensionality
        uf1 = [uval(P(s), env) for s in e['F1']]
        for tm in [x for s in e['F1'] for x in sp.Add.make_args(P(s))]:
            assert uval(tm, env).dimensionality == uf1[0].dimensionality
        div = uf1[0] / U.m
        eqs[k] = (str(u0.to_base_units().units), str(div.to_base_units().units), u0.dimensionality == div.dimensionality)
    for f in M['fields']:
        for s in f['test_range'] + f.get('bounds', []):
            if isinstance(s, str):
                v = uval(P(s), env)
                assert v.dimensionality == Q(f['units']).dimensionality, (f['name'], s)
    for k, s in M['to_contract'].items():
        v = uval(P(s), env)
        want = {'ice_fraction': '', 'gas_fraction': '', 'T': 'K', 'rho_v': 'kg/m^3'}[k]
        assert v.dimensionality == Q(want).dimensionality, k
    env2 = dict(env)
    env2.update({'ice_fraction': Q(''), 'gas_fraction': Q(''), 'T': Q('K'), 'rho_v': Q('kg/m^3')})
    for k, s in M['from_contract'].items():
        v = uval(P(s), env2)
        assert v.dimensionality == Q([f['units'] for f in M['fields'] if f['name'] == k][0]).dimensionality, k
    print('UNITS: function unit mismatches', out, '; equations F0 vs div F1:', eqs,
          '; resolution bounds, test ranges, contract maps: OK')


# ---------- numeric evaluation helpers
def num_params(temp0=-40.0, alpha=1e-3, theta=math.radians(90)):
    v = {p['name']: p['value'] for p in M['params'] if 'value' in p}
    v['temp0'] = temp0
    v['alpha_c'] = alpha
    v['theta'] = theta
    h = v['h_m']
    v['W'] = h
    v['xi_g'] = h
    v['ell_s'] = math.sqrt(h / v['kappa_gmax'])
    return v


def lam(s, names):
    e = P(s)
    syms = [sp.Symbol(n) for n in names]
    return sp.lambdify(syms, e, modules=[{'Max': np.maximum, 'Min': np.minimum, 'Abs': np.abs}, 'numpy'])


def to_c(state, pv):
    names = list(pv) + FIELDS + ['pore_mask']
    env = dict(pv)
    env.update(state)
    return {k: lam(s, names)(*[env[n] for n in names]) for k, s in M['to_contract'].items()}


def from_c(c, pm, pv):
    names = list(pv) + CONTRACT + ['pore_mask']
    env = dict(pv)
    env.update(c)
    env['pore_mask'] = pm
    out = {}
    for k, s in M['from_contract'].items():
        val = np.asarray(lam(s, names)(*[env[n] for n in names]), dtype=float)
        gv = [f.get('grain_value') for f in M['fields'] if f['name'] == k][0]
        if gv is not None:
            val = np.where(np.asarray(pm) == 0, float(gv), val)
        out[k] = val
    return out


def check_roundtrip():
    rng = np.random.default_rng(1)
    worst1 = {k: 0.0 for k in FIELDS}
    worst2 = {k: 0.0 for k in CONTRACT}
    nonfin = []
    for temp0 in (-80.0, -40.0, 0.0):
        pv = num_params(temp0)
        T0 = temp0 + pv['T_off']
        rvs = pv['m_w'] * math.exp(pv['k_p0'] / T0 + pv['k_p1'] + pv['k_p2'] * T0 + pv['k_p3'] * T0 ** 2 +
                                   pv['k_p4'] * T0 ** 3 + pv['k_p5'] * math.log(T0)) / (pv['k_B'] * T0)
        n = 20
        # conditioning near psi_s = 1: psi error ~ eps_mach / S_m'(psi_s)
        for pc in (0.99, 0.999):
            pv1 = num_params(temp0)
            s1 = {'psi_s': np.array([pc]), 'phi': np.array([0.5]), 'T': np.array([T0]), 'rho_v': np.array([rvs]),
                  'pore_mask': np.array([1.0])}
            b1 = from_c(to_c(s1, pv1), np.array([1.0]), pv1)
            if temp0 == -80.0:
                mm = pv1['ell_s'] / pv1['xi_g']
                print('  conditioning: psi_s = %g -> error %.1e ; eps/S_m\' = %.1e' % (
                    pc, abs(b1['psi_s'][0] - pc), 2.2e-16 / (mm * (2 - 2 * pc) ** (mm - 1))))
        st = {'psi_s': np.concatenate([[0.0, 1.0, 0.5, 1e-3, 0.6, 0.9], rng.uniform(0, 0.95, n - 6)]),
              'phi': np.concatenate([[0.0, 1.0, 0.3, 1.0, 0.0], rng.uniform(0, 1, n - 5)]),
              'T': T0 + rng.uniform(-0.5, 0.5, n), 'rho_v': rvs * rng.uniform(0.5, 1.5, n)}
        st['pore_mask'] = np.ones(n)
        c = to_c(st, pv)
        b = from_c(c, np.ones(n), pv)
        for k in FIELDS:
            err = np.abs(b[k] - st[k])
            if k == 'phi':  # phi is not recoverable where the pore fraction is 0 (psi_s = 0): grain
                err = np.where(st['psi_s'] > 0, err, 0)
            sc = {'psi_s': 1, 'phi': 1, 'T': T0, 'rho_v': rvs}[k]
            worst1[k] = max(worst1[k], float(np.max(err / sc)))
        # contract -> fields -> contract, harness states
        pm = np.concatenate([[0.0, 1e-12, 1e-6, 1e-3, 0.5, 1.0], 10 ** rng.uniform(-12, 0, n - 6)])
        share = np.concatenate([[0, 0.5, 1, 0.5, 0, 1], rng.uniform(0, 1, n - 6)])
        cc = {'ice_fraction': share * pm, 'gas_fraction': (1 - share) * pm, 'T': temp0 + rng.uniform(-0.5, 0.5, n),
              'rho_v': rvs * rng.uniform(0.5, 1.5, n)}
        f = from_c(cc, pm, pv)
        f['pore_mask'] = pm
        c2 = to_c(f, pv)
        for k in CONTRACT:
            if k in ('ice_fraction', 'gas_fraction'):
                e = np.abs(c2[k] - cc[k]) / np.maximum(pm, 1e-300)
                e = np.where(pm > 0, e, np.abs(c2[k] - cc[k]))
            else:
                e = np.abs(c2[k] - cc[k]) / {'T': 1.0, 'rho_v': rvs}[k]
            worst2[k] = max(worst2[k], float(np.max(e)))
        # finiteness at the grain edge
        for p in (0.0, 1e-12, 1e-6, 1e-3):
            for sh in (0.0, 0.5, 1.0):
                cc = {'ice_fraction': np.array([sh * p]), 'gas_fraction': np.array([(1 - sh) * p]),
                      'T': np.array([temp0]), 'rho_v': np.array([rvs])}
                f = from_c(cc, np.array([p]), pv)
                f['pore_mask'] = np.array([p])
                c2 = to_c(f, pv)
                for d in (f, c2):
                    for k, v in d.items():
                        if not np.all(np.isfinite(v)):
                            nonfin.append((p, sh, k))
    print('ROUNDTRIP: 20 states x 3 temperatures; fields->contract->fields max rel error', worst1,
          '; contract->fields->contract (fractions relative to pore_mask)', worst2,
          '; all below 1e-10:', max(list(worst1.values()) + list(worst2.values())) < 1e-10,
          '; non-finite at pore_mask 0,1e-12,1e-6,1e-3:', nonfin)


def check_resolution():
    rows = []
    bad = []
    for temp0 in (-80.0, 0.0):
        for alpha in (1e-4, 1.0):
            for thd in (20, 45, 90, 135, 160):
                pv = num_params(temp0, alpha, math.radians(thd))
                pv['T_0'] = temp0 + pv['T_off']
                for name in ('W', 'xi_g', 'ell_s'):
                    r = PAR[name]['resolution']
                    nm = list(pv)
                    lo = float(lam(r['bounds'][0], nm)(*[pv[n] for n in nm]))
                    hi = float(lam(r['bounds'][1], nm)(*[pv[n] for n in nm]))
                    ch = float(lam(r['choice'], nm)(*[pv[n] for n in nm]))
                    if not (lo <= ch * (1 + 1e-12) and ch <= hi * (1 + 1e-12)):
                        bad.append((name, temp0, alpha, thd, lo, ch, hi))
                    if thd == 20 and alpha == 1e-4:
                        rows.append('%s T0=%g: [%.4g, %.4g] choice %.4g' % (name, temp0, lo, hi, ch))
    print('RESOLUTION:', '; '.join(rows), '; choice outside bounds:', bad)


def check_sources():
    srcs = {}
    for f in ['S078', 'S085', 'S087', 'S091', 'S103']:
        srcs[f] = open('inputs/%s_answer.json' % f).read()
    bad = []
    for p in M['params']:
        if 'source' in p:
            v = p['value']
            txt = srcs[p['source']]
            reps = {repr(v), str(v), '%g' % v, json.dumps(v)}
            if float(v) == int(v):
                reps.add(str(int(v)))
            # also accept the value in micrometres
            if p['units'] == 'm':
                reps |= {('%g' % (v * 1e6)).rstrip('0').rstrip('.')}
            if not any(r in txt for r in reps):
                bad.append((p['name'], v, p['source']))
    print('SOURCES: params whose number is not found in the cited step:', bad)


# ---------- equations against the derivation (1D symbolic)
def subs_functions(expr, extra=None):
    d = {}
    for f in FUNCS:
        e = P(f['expr']).xreplace(d)
        d[sp.Symbol(f['name'])] = e
    return expr.xreplace(d)


def check_equations():
    X, t = sp.symbols('X t', real=True)
    ps, ph, rv, TT = [sp.Function(n)(X, t) for n in ('psi_s', 'phi', 'rho_v', 'T')]
    pm = sp.Function('pore_mask')(X)
    rep = {sp.Symbol('psi_s'): ps, sp.Symbol('phi'): ph, sp.Symbol('rho_v'): rv, sp.Symbol('T'): TT,
           sp.Symbol('pore_mask'): pm}
    for n, f in (('psi_s', ps), ('phi', ph), ('rho_v', rv), ('T', TT)):
        rep[sp.Symbol('grad_%s_x' % n)] = sp.diff(f, X)
        rep[sp.Symbol('grad_%s_y' % n)] = 0
        rep[sp.Symbol('grad_%s_z' % n)] = 0
        rep[sp.Symbol(n + '_t')] = sp.diff(f, t)
    rep[sp.Symbol('H_g')] = 1

    def R(field):
        e = M['equations'][field]
        f0 = subs_functions(P(e['F0'])).xreplace(rep)
        f1 = subs_functions(P(e['F1'][0])).xreplace(rep)
        return f0 - sp.diff(f1, X)

    S = sp.symbols
    W, ell_s, xi_g, dw, da, rho_i, L, kk = S('W ell_s xi_g delta_w delta_a rho_i L_sub k_B')
    m = ell_s / xi_g
    Sm = lambda u: (2 * sp.Min(sp.Max(u, 0), sp.Rational(1, 2))) ** m * (1 - (2 - 2 * sp.Max(sp.Min(u, 1), sp.Rational(1, 2))) ** m / 2)
    psi = Sm(ps)
    w = dw + (1 - dw) * psi
    ag = da + (1 - da) * (1 - ph)          # clamp inactive for 0 < phi < 1
    # material laws from the derivation text
    T0 = S('temp0') + S('T_off')
    Pvs = S('P_u') * sp.exp(S('k_p0') / TT + S('k_p1') + S('k_p2') * TT + S('k_p3') * TT ** 2 + S('k_p4') * TT ** 3 + S('k_p5') * sp.log(TT / S('T_u')))
    rvs = S('m_w') * Pvs / (kk * TT)
    Dv = S('D_wa0') * (TT / S('T_wa0')) ** S('n_wa')
    d0 = S('gamma_iv') * S('m_w') / (rho_i * kk * TT)
    Cg = S('p_a') * S('M_a') * S('c_a') / (kk * S('N_A') * T0)
    # S078 S2 flux in 1D: M = a_g + (1-a_g) phi_x^2/N
    q = sp.diff(rv * TT, X)
    N = sp.diff(ph, X) ** 2 + da ** 2 / W ** 2
    J = -Dv / TT * (ag * q + (1 - ag) * sp.diff(ph, X) * (sp.diff(ph, X) * q / N))
    # S078 S3 balances
    m_t = w * (rho_i * ph + ag * rv)
    kv = S('k_i') * w * ph + S('k_a') * w * (1 - ph) + S('k_r') * (1 - w)
    Cv = S('c_i') * rho_i * w * ph + Cg * w * (1 - ph) + S('c_r') * S('rho_r') * (1 - w)
    e_t = Cv * (TT - T0) + L * w * ag * rv
    Rm = -sp.diff(m_t, t) - sp.diff(psi * J, X)
    Re = -sp.diff(e_t, t) - sp.diff(-kv * sp.diff(TT, X) + L * psi * J, X)
    Rpsi = ps - pm - sp.diff(ell_s ** 2 * sp.diff(ps, X), X)
    # S078 S12 / S087 S10-S11 phase field
    lam_c = sp.sqrt(2) * W / (6 * d0)
    beta = sp.sqrt(2 * sp.pi * S('m_w') / (kk * TT)) / S('alpha_c')
    a_e = S('a_k') - sp.pi / 4 * da
    tau41 = W ** 2 / (rvs * d0) * (rho_i * beta + a_e * (rho_i - rvs) * W / Dv)
    Us = rv / rvs - 1
    sb = sp.Min(sp.Max(lam_c * Us, -S('s_cap')), S('s_cap'))
    Qs = 1 + S('q_2') * sb ** 2 + S('q_4') * sb ** 4 + S('q_6') * sb ** 6 + S('q_8') * sb ** 8
    eps_rho = S('gamma_iv') * S('m_w') / (S('n_rho') * rho_i * kk * T0 * S('R_ref'))
    Glim = sp.Max(0, S('eps_v') * rvs / sp.Max(rv, eps_rho * rvs) - 1) * sp.Max(sp.diff(ph, t), 0)
    dS = sp.diff(Sm(sp.Symbol('u')), sp.Symbol('u')).subs(sp.Symbol('u'), ps)
    gpsi = sp.sqrt(dS ** 2 * sp.diff(ps, X) ** 2 + da ** 2 / W ** 2)
    Rphi = (w * tau41 / Qs * (sp.diff(ph, t) + Glim) - sp.diff(psi * W ** 2 * sp.diff(ph, X), X)
            + psi * 2 * ph * (1 - ph) * (1 - 2 * ph) - psi * lam_c * 30 * ph ** 2 * (1 - ph) ** 2 * Us
            - sp.sqrt(2) * W * sp.cos(S('theta')) * ph * (1 - ph) * gpsi)
    vals = {S('c_g'): 30}
    res = {}
    rng = random.Random(3)
    pv = num_params(-40.0, 1e-3, 1.2)
    # numeric comparison at random points with smooth test profiles in (0,1), psi_s on each branch
    for name, mine, ref in (('psi_s', R('psi_s'), Rpsi), ('phi', R('phi'), Rphi), ('rho_v', R('rho_v'), Rm), ('T', R('T'), Re)):
        diff = (mine - ref).subs(vals)
        worst = 0.0
        scale = 0.0
        for k in range(6):
            x0, t0 = rng.uniform(0, 1), rng.uniform(0, 1)
            c0 = 0.3 if k % 2 else 0.8
            prof = {ps: c0 + 0.05 * sp.sin(X + t), ph: sp.Rational(1, 2) + sp.Rational(1, 5) * sp.sin(2 * X - t),
                    rv: 1.0e-7 * (1 + sp.Rational(1, 10) * sp.cos(X + 2 * t)), TT: 230 + sp.sin(X - t) / 10,
                    pm: sp.Rational(1, 2) + sp.cos(X) / 3}
            dd = diff.subs(prof).doit()
            rr = ref.subs(vals).subs(prof).doit()
            numsub = {sp.Symbol(k2): v2 for k2, v2 in pv.items()}
            dv = complex(dd.subs(numsub).subs({X: x0, t: t0}).evalf(30))
            rv_ = complex(rr.subs(numsub).subs({X: x0, t: t0}).evalf(30))
            worst = max(worst, abs(dv))
            scale = max(scale, abs(rv_))
        res[name] = '%.1e (residual scale %.1e)' % (worst, scale)
    print('EQUATIONS: |model residual - derivation residual| at 6 random points (1D, psi_s on both branches):', res)


def check_storage():
    """dm_dt and de_dt equal the exact time derivatives of m_t and e_t for 0<phi<1 (H_g = 1)."""
    t = sp.Symbol('t')
    ps, ph, rv, TT = [sp.Function(n)(t) for n in ('psi_s', 'phi', 'rho_v', 'T')]
    rep = {sp.Symbol('psi_s'): ps, sp.Symbol('phi'): ph, sp.Symbol('rho_v'): rv, sp.Symbol('T'): TT}
    for n, f in (('psi_s', ps), ('phi', ph), ('rho_v', rv), ('T', TT)):
        rep[sp.Symbol(n + '_t')] = sp.diff(f, t)
        for c in 'xyz':
            rep[sp.Symbol('grad_%s_%s' % (n, c))] = 0
    fm = {f['name']: f for f in FUNCS}
    dm = subs_functions(P('dm_dt')).xreplace(rep)
    de = subs_functions(P('de_dt')).xreplace(rep)
    m_t = subs_functions(P('w_wt*(rho_i*phi + a_g*rho_v)')).xreplace(rep)
    e_t = subs_functions(P('C_v*(T - T_0) + L_sub*w_wt*a_g*rho_v')).xreplace(rep)
    out = []
    pv = num_params()
    numsub = {sp.Symbol(k): v for k, v in pv.items()}
    for (a, b, lab) in ((dm, m_t, 'mass'), (de, e_t, 'energy')):
        worst = 0
        for c0 in (0.3, 0.8):
            prof = {ps: c0 + 0.1 * t, ph: sp.Rational(1, 2) + t / 5, rv: 1e-7 * (1 + t), TT: 233 + t}
            d1 = a.subs(prof).doit()
            d2 = sp.diff(b.subs(prof), t)
            v = abs(complex((d1 - d2).subs(numsub).subs(t, sp.Rational(1, 7)).evalf(30)))
            s_ = abs(complex(d2.subs(numsub).subs(t, sp.Rational(1, 7)).evalf(30)))
            worst = max(worst, v / s_)
        out.append('%s rel diff %.1e' % (lab, worst))
    # energy minus latent: de - L dm - (dC - L rho_i d(w phi)) symbolic
    print('STORAGE: chain-rule F0 vs d/dt of stored quantity:', out)


def check_massgap():
    rng = np.random.default_rng(5)
    pv = num_params()
    n = 20000
    st = {'psi_s': rng.uniform(0, 1, n), 'phi': rng.uniform(0, 1, n), 'T': 233 + rng.uniform(-.5, .5, n),
          'rho_v': rng.uniform(0, 2e-7, n), 'pore_mask': np.ones(n)}
    c = to_c(st, pv)
    m = ell = None
    mm = pv['ell_s'] / pv['xi_g']
    lo = np.minimum(np.maximum(st['psi_s'], 0), .5)
    hi = np.maximum(np.minimum(st['psi_s'], 1), .5)
    S = (2 * lo) ** mm * (1 - (2 - 2 * hi) ** mm / 2)
    w = pv['delta_w'] + (1 - pv['delta_w']) * S
    ag = pv['delta_a'] + (1 - pv['delta_a']) * (1 - st['phi'])
    mt = w * (pv['rho_i'] * st['phi'] + ag * st['rho_v'])
    gap = mt - (pv['rho_i'] * c['ice_fraction'] + c['rho_v'] * c['gas_fraction'])
    bound = pv['delta_w'] * pv['rho_i'] + pv['delta_a'] * st['rho_v']
    print('MASSGAP: min gap %.3e (>= 0 expected), max(gap - bound) %.3e (<= 0 expected)' % (gap.min(), (gap - bound).max()))


if __name__ == '__main__':
    import sys
    fs = sys.argv[1:] or ['check_schema', 'check_names', 'check_units', 'check_sources', 'check_resolution',
                          'check_roundtrip', 'check_massgap', 'check_storage', 'check_equations']
    for f in fs:
        globals()[f]()
