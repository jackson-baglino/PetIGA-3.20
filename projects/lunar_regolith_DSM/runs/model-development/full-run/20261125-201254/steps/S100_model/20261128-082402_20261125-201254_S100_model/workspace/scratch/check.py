"""Checks of model.json (S100). Run: python scratch/check.py"""
import json, math, re, random, keyword
import sympy as sp
from sympy.parsing.sympy_parser import parse_expr, standard_transformations

M = json.load(open('model.json'))
FIELDS = [f['name'] for f in M['fields']]
AUX = [a['name'] for a in M['aux']]
PARAMS = [p['name'] for p in M['params']]
FUNCS = [f['name'] for f in M['functions']]
ALLOWED_FN = {'exp', 'log', 'sqrt', 'tanh', 'sinh', 'cosh', 'sin', 'cos', 'Abs', 'Max', 'Min'}
CONTRACT = ['ice_fraction', 'gas_fraction', 'T', 'rho_v']
NUM_RE = re.compile(r'(?<![A-Za-z0-9_.])(\d+\.\d*(?:[eE][+-]?\d+)?|\.\d+(?:[eE][+-]?\d+)?|\d+[eE][+-]?\d+|\d+)')
NAME_RE = re.compile(r'[A-Za-z_][A-Za-z0-9_]*')


def names_in(expr):
    s = NUM_RE.sub(' ', expr)
    return set(NAME_RE.findall(s))


def vec(expr, comp):
    return re.sub(r'(grad_[A-Za-z0-9_]+?)_i\b', r'\1_' + comp, expr)


def F1_list(eq):
    if 'F1' in eq:
        if isinstance(eq['F1'], list):
            return (eq['F1'] + ['0', '0', '0'])[:3]
        return [vec(eq['F1'], c) for c in 'xyz']
    return [eq.get('F1' + c, '0') for c in 'xyz']


# ---------------------------------------------------------------- schema
def check_schema():
    try:
        import jsonschema
        jsonschema.validate(M, json.load(open('inputs/model_format.schema.json')))
        print('SCHEMA: valid')
    except ImportError:
        print('SCHEMA: jsonschema not installed; skipped')


# ---------------------------------------------------------------- names
def check_names():
    field_names = set(FIELDS) | {u + '_t' for u in FIELDS} | {
        'grad_%s_%s' % (u, c) for u in FIELDS + AUX for c in 'xyz'} | set(AUX)
    base = set(PARAMS) | {'x', 'y', 'z', 't', 'pi'} | ALLOWED_FN
    problems = []
    declared = FIELDS + AUX + PARAMS + FUNCS
    reserved = [n for n in declared if hasattr(sp, n) or keyword.iskeyword(n) or n in ('e', 'E', 'I', 'N', 'O', 'Q', 'S')]
    dup = [n for n in declared if declared.count(n) > 1]
    bare = []
    known = base | field_names
    exprs = []
    for f in M['functions']:
        exprs.append(('fn ' + f['name'], f['expr'], known))
        known = known | {f['name']}
    for k, eq in M['equations'].items():
        exprs.append(('F0 ' + k, eq['F0'], known))
        for c, s in zip('xyz', F1_list(eq)):
            exprs.append(('F1%s %s' % (c, k), s, known - {u + '_t' for u in FIELDS}))
    nofn = base | set(FIELDS) | set(AUX)
    for k, s in M['to_contract'].items():
        exprs.append(('to ' + k, s, nofn))
    for k, s in M['from_contract'].items():
        exprs.append(('from ' + k, s, base | set(CONTRACT) | set(AUX)))
    for p in M['params']:
        if 'resolution' in p:
            r = p['resolution']
            for s in r['bounds'] + [r['choice']]:
                if isinstance(s, str):
                    exprs.append(('res ' + p['name'], s, base))
    for f in M['fields']:
        for key in ('test_range', 'bounds'):
            for s in f.get(key, []):
                if isinstance(s, str):
                    exprs.append((key + ' ' + f['name'], s, base))
    for where, s, allowed in exprs:
        und = names_in(s) - allowed
        if und:
            problems.append((where, sorted(und)))
        for n in NUM_RE.findall(s):
            if not re.fullmatch(r'\d+', n):
                bare.append((where, n))
        if re.search(r'(?<![A-Za-z0-9_])e(?![A-Za-z0-9_])', NUM_RE.sub(' ', s)):
            bare.append((where, 'bare e'))
    used = set()
    for _, s, _ in exprs:
        used |= names_in(s)
    unused_p = [p for p in PARAMS if p not in used]
    unused_f = [f for f in FUNCS if f not in used]
    print('NAMES: expressions', len(exprs), '; undeclared', problems, '; reserved', reserved,
          '; duplicates', dup, '; non-integer bare numbers', bare,
          '; unused params', unused_p, '; unused functions', unused_f)


# ---------------------------------------------------------------- numeric environment
def _mx(*a):
    return max(a)


def _mn(*a):
    return min(a)


NUMENV = {'Max': _mx, 'Min': _mn, 'Abs': abs, 'exp': math.exp, 'log': math.log, 'sqrt': math.sqrt,
          'sin': math.sin, 'cos': math.cos, 'tanh': math.tanh, 'sinh': math.sinh, 'cosh': math.cosh,
          'pi': math.pi, '__builtins__': {}}


def ev(s, env):
    if not isinstance(s, str):
        return float(s)
    return eval(s, dict(NUMENV), env)


def param_env(temp0, alpha_c, theta):
    env = {}
    for p in M['params']:
        if 'value' in p:
            env[p['name']] = float(p['value'])
    env['temp0'] = temp0
    env['alpha_c'] = alpha_c
    env['theta'] = theta
    for p in M['params']:
        if 'resolution' in p:
            env[p['name']] = ev(p['resolution']['choice'], env)
    return env


def full_env(penv, state, aux):
    env = dict(penv)
    env.update(state)
    env.update(aux)
    env.update({'x': 0.0, 'y': 0.0, 'z': 0.0, 't': 0.0})
    for f in M['functions']:
        env[f['name']] = ev(f['expr'], env)
    return env


def residual_parts(env):
    out = {}
    for k, eq in M['equations'].items():
        out[k] = (ev(eq['F0'], env), [ev(s, env) for s in F1_list(eq)])
    return out


CONDS = [(t0, a, th) for t0 in (-80.0, -40.0, 0.0) for a in (1e-4, 1e-3, 1.0)
         for th in (math.radians(20), math.radians(90), math.radians(160))]


def random_state(penv, rng, pm=1.0):
    st = {}
    for f in M['fields']:
        lo, hi = (ev(v, penv) for v in f['test_range'])
        st[f['name']] = rng.uniform(lo, hi)
        rs = 1e-3 * (hi - lo)
        st[f['name'] + '_t'] = rng.uniform(-rs, rs)
        for c in 'xyz':
            st['grad_%s_%s' % (f['name'], c)] = rng.uniform(-1, 1) * (hi - lo) / 1e-6
    aux = {'pore_mask': pm, 'grad_pore_mask_x': 0.0, 'grad_pore_mask_y': 0.0, 'grad_pore_mask_z': 0.0}
    return st, aux


# ---------------------------------------------------------------- resolution lengths
def check_resolution():
    worst = {}
    for t0, a, th in CONDS:
        penv = param_env(t0, a, th)
        for p in M['params']:
            if 'resolution' in p:
                r = p['resolution']
                lo, hi = (ev(b, penv) for b in r['bounds'])
                ch = ev(r['choice'], penv)
                ok = lo <= ch <= hi and all(map(math.isfinite, (lo, ch)))
                w = worst.setdefault(p['name'], [True, 1e9, -1e9, 1e9])
                w[0] &= ok
                w[1] = min(w[1], ch - lo)
                w[2] = max(w[2], ch)
                w[3] = min(w[3], hi - ch)
    print('RESOLUTION:', ' ; '.join('%s choice %.4e m inside bounds at all %d conditions: %s (min margin lo %.3e, hi %.3e)'
                                    % (k, v[2], len(CONDS), v[0], v[1], v[3]) for k, v in worst.items()))


# ---------------------------------------------------------------- finiteness
def check_finite():
    rng = random.Random(1)
    nbad = 0
    n = 0
    for t0, a, th in CONDS:
        penv = param_env(t0, a, th)
        for k in range(5):
            st, aux = random_state(penv, rng)
            env = full_env(penv, st, aux)
            for key, (f0, f1) in residual_parts(env).items():
                n += 1
                if not all(math.isfinite(v) for v in [f0] + f1):
                    nbad += 1
        # grain and boundary states: psi_s 0..small, phi 0, rho_v 0 and rho_vs, zero gradients
        for ps in (0.0, 1e-12, 1e-6, 1e-3, 0.3):
            for rv in (0.0, None):
                st, aux = random_state(penv, rng, pm=0.0)
                st.update({'psi_s': ps, 'phi': 0.0, 'T': penv['temp0'] + penv['T_off']})
                if rv is not None:
                    st['rho_v'] = rv
                for kk in list(st):
                    if kk.startswith('grad_'):
                        st[kk] = 0.0
                env = full_env(penv, st, aux)
                for key, (f0, f1) in residual_parts(env).items():
                    n += 1
                    if not all(math.isfinite(v) for v in [f0] + f1):
                        nbad += 1
                        print('  non-finite', key, ps, rv)
    print('FINITE: residual evaluations', n, '; non-finite', nbad)


# ---------------------------------------------------------------- contract
def to_contract(penv, st, pm):
    env = dict(penv); env.update(st); env['pore_mask'] = pm
    env.update({'x': 0.0, 'y': 0.0, 'z': 0.0})
    return {k: ev(s, env) for k, s in M['to_contract'].items()}


def from_contract(penv, c, pm):
    env = dict(penv); env.update(c); env['pore_mask'] = pm
    env.update({'x': 0.0, 'y': 0.0, 'z': 0.0})
    out = {}
    for f in M['fields']:
        if pm == 0 and 'grain_value' in f:
            out[f['name']] = ev(f['grain_value'], env)
        else:
            out[f['name']] = ev(M['from_contract'][f['name']], env)
    return out


def check_contract():
    rng = random.Random(7)
    maxerr = {f: 0.0 for f in FIELDS}
    for t0, a, th in [(-80.0, 1e-3, 1.2), (-40.0, 1.0, 0.5), (0.0, 1e-4, 2.6)]:
        penv = param_env(t0, a, th)
        for k in range(20):
            st, _ = random_state(penv, rng)
            st = {f: st[f] for f in FIELDS}
            c = to_contract(penv, st, 1.0)
            back = from_contract(penv, c, 1.0)
            for f in M['fields']:
                lo, hi = (ev(v, penv) for v in f['test_range'])
                err = abs(back[f['name']] - st[f['name']]) / max(abs(st[f['name']]), 1e-300) \
                    if f['name'] in ('rho_v', 'T') else abs(back[f['name']] - st[f['name']])
                maxerr[f['name']] = max(maxerr[f['name']], err)
    print('ROUNDTRIP: 20 states x 3 conditions, max error (abs for psi_s, phi; rel for rho_v, T):',
          {k: '%.2e' % v for k, v in maxerr.items()}, '; all < 1e-10:', all(v < 1e-10 for v in maxerr.values()))
    # fractions sum and range
    penv = param_env(-40.0, 1e-3, 1.0)
    okf = True
    for ps in (0.0, 1e-6, 0.3, 0.5, 0.7, 1.0):
        for ph in (0.0, 0.3, 1.0):
            c = to_contract(penv, {'psi_s': ps, 'phi': ph, 'T': 233.0, 'rho_v': 1e-5}, 1.0)
            okf &= 0 <= c['ice_fraction'] <= 1 and 0 <= c['gas_fraction'] <= 1 and c['ice_fraction'] + c['gas_fraction'] <= 1 + 1e-15
    print('FRACTIONS: 0 <= ice, gas and ice + gas <= 1 on psi_s, phi grid:', okf)
    # grain guard
    bad = []
    states = [{'ice_fraction': 0.0, 'gas_fraction': 0.0}, {'ice_fraction': 0.0, 'gas_fraction': 1e-12},
              {'ice_fraction': 1e-12, 'gas_fraction': 0.0}, {'ice_fraction': 1.0, 'gas_fraction': 0.0},
              {'ice_fraction': 0.6, 'gas_fraction': 0.6}, {'ice_fraction': -1e-15, 'gas_fraction': 0.0},
              {'ice_fraction': 0.0, 'gas_fraction': 1.0}]
    for pm in (0.0, 1e-12, 1e-6, 1e-3):
        for ps in (0.0, 1e-12, 1e-6, 1e-3):
            states.append(to_contract(penv, {'psi_s': ps, 'phi': 0.0, 'T': 233.0, 'rho_v': 1e-5}, pm))
        for c in states:
            cc = dict(c); cc.setdefault('T', 233.15); cc.setdefault('rho_v', 1e-5)
            out = from_contract(penv, cc, pm)
            if not all(math.isfinite(v) for v in out.values()):
                bad.append((pm, c, out))
    print('GRAIN: from_contract finite at pore_mask 0, 1e-12, 1e-6, 1e-3 for', len(states), 'contract states each:', not bad, bad[:2])
    # guard inactive: compare guarded maps with the pure inverse on psi_s in [3/5, 9/10], phi in [1/5, 4/5]
    m = penv['ell_s'] / penv['xi_g']
    dmax = 0.0
    for i in range(200):
        ps = 0.6 + 0.3 * i / 199
        ph = 0.2 + 0.6 * ((i * 37) % 200) / 199
        c = to_contract(penv, {'psi_s': ps, 'phi': ph, 'T': 233.0, 'rho_v': 1e-5}, 1.0)
        p = (c['ice_fraction'] + c['gas_fraction'] - penv['delta_w']) / (1 - penv['delta_w'])
        pure_ps = 0.5 + 0.5 - (2 - 2 * p) ** (1 / m) / 2  # branch p >= 1/2 of S_m^-1
        pure_ph = c['ice_fraction'] / (c['ice_fraction'] + c['gas_fraction'])
        out = from_contract(penv, c, 1.0)
        dmax = max(dmax, abs(out['psi_s'] - pure_ps), abs(out['phi'] - pure_ph))
    print('GUARD: max |guarded - unguarded inverse| on psi_s in [3/5,9/10], phi in [1/5,4/5]: %.1e' % dmax)


# ---------------------------------------------------------------- units
def check_units():
    import pint
    ureg = pint.UnitRegistry()
    Q = ureg.Quantity

    def unit(s):
        return ureg.Quantity(1, s.replace('^', '**'))

    def mx(*a):
        return _cmp(max, a)

    def mn(*a):
        return _cmp(min, a)

    def _cmp(fn, a):
        qs = [v for v in a if isinstance(v, ureg.Quantity)]
        u = qs[0].units if qs else None
        mags = []
        for v in a:
            if isinstance(v, ureg.Quantity):
                mags.append(v.to(u).magnitude)
            else:
                assert v == 0 or u is None or Q(1, u).dimensionless, 'Max/Min of number with dimensional quantity'
                mags.append(v)
        r = fn(mags)
        return Q(r, u) if u is not None else r

    def dl(v):
        return v.to('dimensionless').magnitude if isinstance(v, ureg.Quantity) else v

    def ang(v):
        return v.to('radian').magnitude if isinstance(v, ureg.Quantity) else v

    UENV = {'Max': mx, 'Min': mn, 'Abs': abs, 'exp': lambda v: math.exp(dl(v)), 'log': lambda v: math.log(dl(v)),
            'sqrt': lambda v: v ** 0.5, 'sin': lambda v: math.sin(ang(v)), 'cos': lambda v: math.cos(ang(v)),
            'tanh': lambda v: math.tanh(dl(v)), 'pi': math.pi, '__builtins__': {}}

    def uev(s, env):
        return eval(s, dict(UENV), env) if isinstance(s, str) else s

    penv = param_env(-73.15, 1e-3, 1.4)
    env = {}
    for p in M['params']:
        env[p['name']] = Q(penv[p['name']], p['units'].replace('^', '**'))
    rng = random.Random(3)
    st, aux = random_state(penv, rng)
    for f in M['fields']:
        u = f['units'].replace('^', '**')
        env[f['name']] = Q(st[f['name']], u)
        env[f['name'] + '_t'] = Q(st[f['name'] + '_t'], u + '/s')
        for c in 'xyz':
            env['grad_%s_%s' % (f['name'], c)] = Q(st['grad_%s_%s' % (f['name'], c)], u + '/m')
    env['pore_mask'] = Q(1.0, 'dimensionless')
    for c in 'xyz':
        env['grad_pore_mask_' + c] = Q(0.0, '1/m')
        env[c] = Q(0.0, 'm')
    env['t'] = Q(0.0, 's')
    bad = []
    for f in M['functions']:
        try:
            v = uev(f['expr'], env)
            if not isinstance(v, ureg.Quantity):
                v = Q(v, 'dimensionless')
            if v.dimensionality != unit(f['units']).dimensionality:
                bad.append((f['name'], str(v.units), f['units']))
            env[f['name']] = v
        except Exception as ex:
            bad.append((f['name'], 'error', repr(ex)))
            env[f['name']] = Q(ev(f['expr'], {k: (vv.magnitude if hasattr(vv, 'magnitude') else vv) for k, vv in env.items()}), f['units'].replace('^', '**'))
    eqs = []
    for k, eq in M['equations'].items():
        try:
            f0 = uev(eq['F0'], env)
            f0 = f0 if isinstance(f0, ureg.Quantity) else Q(f0, 'dimensionless')
            f1 = [uev(s, env) for s in F1_list(eq)]
            f1 = [v for v in f1 if isinstance(v, ureg.Quantity) and v.magnitude != 0 or isinstance(v, ureg.Quantity)]
            ok = all((v / Q(1, 'm')).dimensionality == f0.dimensionality for v in f1)
            eqs.append('%s: F0 [%s], div F1 same: %s' % (k, f0.to_base_units().units, ok))
            if not ok:
                bad.append((k, 'F1 units'))
        except Exception as ex:
            bad.append((k, 'error', repr(ex)))
    # resolution bounds and test ranges
    for p in M['params']:
        if 'resolution' in p:
            r = p['resolution']
            for s in r['bounds'] + [r['choice']]:
                try:
                    v = uev(s, env)
                    if v.dimensionality != unit(p['units']).dimensionality:
                        bad.append((p['name'], s[:30], str(v.units)))
                except Exception as ex:
                    bad.append((p['name'], 'bound error', repr(ex)))
    for f in M['fields']:
        for s in f['test_range'] + f.get('bounds', []):
            if isinstance(s, str):
                v = uev(s, env)
                if v.dimensionality != unit(f['units']).dimensionality:
                    bad.append((f['name'], 'range', str(v.units)))
    # contract maps
    for k, s in M['to_contract'].items():
        v = uev(s, env)
        tgt = {'ice_fraction': '1', 'gas_fraction': '1', 'T': 'K', 'rho_v': 'kg/m**3'}[k]
        v = v if isinstance(v, ureg.Quantity) else Q(v, 'dimensionless')
        if v.dimensionality != unit(tgt).dimensionality:
            bad.append(('to ' + k, str(v.units)))
    cenv = dict(env)
    cenv.update({'ice_fraction': Q(0.3, ''), 'gas_fraction': Q(0.4, ''), 'T': Q(233.0, 'K'), 'rho_v': Q(1e-5, 'kg/m**3')})
    for k, s in M['from_contract'].items():
        v = uev(s, cenv)
        v = v if isinstance(v, ureg.Quantity) else Q(v, 'dimensionless')
        tgt = [f['units'] for f in M['fields'] if f['name'] == k][0]
        if v.dimensionality != unit(tgt).dimensionality:
            bad.append(('from ' + k, str(v.units)))
    print('UNITS: functions', len(M['functions']), 'checked ;', ' ; '.join(eqs), '; problems:', bad)


# ---------------------------------------------------------------- symbolic model
X, Y, Z, TT = sp.symbols('x y z t')
FN = {u: sp.Function(u) for u in FIELDS}
PM = sp.Function('pore_mask')
PSYM = {p: sp.Symbol(p) for p in PARAMS}


def model_sym():
    loc = {'x': X, 'y': Y, 'z': Z, 't': TT, 'pi': sp.pi, 'Max': sp.Max, 'Min': sp.Min, 'Abs': sp.Abs,
           'exp': sp.exp, 'log': sp.log, 'sqrt': sp.sqrt, 'sin': sp.sin, 'cos': sp.cos}
    loc.update(PSYM)
    for u in FIELDS:
        f = FN[u](X, Y, Z, TT)
        loc[u] = f
        loc[u + '_t'] = sp.Derivative(f, TT)
        for c, s in zip('xyz', (X, Y, Z)):
            loc['grad_%s_%s' % (u, c)] = sp.Derivative(f, s)
    loc['pore_mask'] = PM(X, Y, Z)
    for f in M['functions']:
        loc[f['name']] = parse_expr(f['expr'], local_dict=loc, transformations=standard_transformations, evaluate=False)
    res = {}
    for k, eq in M['equations'].items():
        F0 = parse_expr(eq['F0'], local_dict=loc, transformations=standard_transformations)
        F1 = [parse_expr(s, local_dict=loc, transformations=standard_transformations) for s in F1_list(eq)]
        res[k] = (F0, F1)
    return loc, res


def check_conservation():
    loc, res = model_sym()
    # interior (0<phi<1) definitions with generic S(psi_s)
    S = sp.Function('Sg')
    psi, ph, rv, T = (FN[u](X, Y, Z, TT) for u in FIELDS)
    p = PSYM
    w = p['delta_w'] + (1 - p['delta_w']) * S(psi)
    ag = p['delta_a'] + (1 - p['delta_a']) * (1 - ph)
    Cg = sp.Symbol('Cg')
    C = p['c_i'] * p['rho_i'] * w * ph + Cg * w * (1 - ph) + p['c_r'] * p['rho_r'] * (1 - w)
    T0 = sp.Symbol('T0')
    m_t = w * (p['rho_i'] * ph + ag * rv)
    e_t = C * (T - T0) + p['L_sub'] * w * ag * rv
    # model F0s with S_sh -> Sg, dS_sh -> Sg', a_g clamp -> interior, H_g = 1, C_g -> Cg, T_0 -> T0
    rep = {}
    F0m, F0e = res['rho_v'][0], res['T'][0]

    def to_generic(e):
        e = e.replace(lambda a: isinstance(a, sp.Min) and any(isinstance(b, sp.Max) and (1 - ph) in b.args for b in a.args), lambda a: 1 - ph)
        return e

    # build generic expressions by re-parsing the needed function strings with overrides
    over = dict(loc)
    over['S_sh'] = S(psi)
    over['dS_sh'] = sp.Derivative(S(psi), psi).doit() if False else sp.diff(S(psi), TT) / sp.Derivative(psi, TT)
    over['C_g'] = Cg
    over['T_0'] = T0
    over['a_g'] = ag
    over['H_g'] = sp.Integer(1)
    for name in ['w_wt', 'w_dt', 'k_v', 'C_v', 'dm_dt', 'dC_dt', 'de_dt']:
        fexpr = [f['expr'] for f in M['functions'] if f['name'] == name][0]
        over[name] = parse_expr(fexpr, local_dict=over, transformations=standard_transformations)
    r1 = sp.simplify(over['dm_dt'] - sp.diff(m_t, TT))
    r2 = sp.simplify(over['de_dt'] - sp.diff(e_t, TT))
    r3 = sp.simplify(over['de_dt'] - p['L_sub'] * over['dm_dt'] - (sp.diff(C * (T - T0), TT) - p['L_sub'] * p['rho_i'] * sp.diff(w * ph, TT)))
    F1m, F1e = res['rho_v'][1], res['T'][1]
    r4 = [sp.simplify(F1e[i] - p['L_sub'] * F1m[i] - loc['k_v'] * sp.Derivative(T, s)) for i, s in enumerate((X, Y, Z))]
    print('CONSERVATION: dm_dt - d_t[w(rho_i phi + a_g rho_v)] =', r1, '; de_dt - d_t[C(T-T_0) + L w a_g rho_v] =', r2,
          '; (de_dt - L dm_dt) - (d_t C(T-T_0) - L rho_i d_t(w phi)) =', r3, '; F1_T - L F1_rho_v - k grad T =', r4)


def check_vs_derivations():
    """Numeric comparison of model residuals with S078 R_psi, R_phi, R_m, R_e (S087 wetting floor accounted)."""
    loc, res = model_sym()
    s78 = json.load(open('inputs/S078_answer.json'))['result_expr']
    tup = parse_expr(s78, transformations=standard_transformations, evaluate=False)
    tup = [sp.sympify(e) for e in tup]
    defs = ['S_sh', 'w_wt', 'a_g', 'N_pr', 'G_n', 'J_x', 'J_y', 'J_z', 'k_v', 'C_v', 'U_s', 'rho_fl', 'G_lim',
            's_bar', 'tau_phi', 'lam_c', 'tau_S041']
    sub = {}
    for i, name in enumerate(defs):
        e = tup[i]
        calls = [a for a in e.atoms(sp.Function) if type(a).__name__ == name]
        assert len(calls) == 1, (name, calls)
        sol = sp.solve(e, calls[0])
        sub[calls[0]] = sol[0]
    ae = sp.Symbol('a_e')
    sub[ae] = sp.solve(tup[17], ae)[0]
    R_psi, R_phi, R_m, R_e = tup[18], tup[19], tup[20], tup[21]

    def expand_defs(e):
        for _ in range(12):
            e2 = e.xreplace(sub)
            if e2 == e:
                break
            e = e2
        return e
    R78 = [expand_defs(r) for r in (R_psi, R_phi, R_m, R_e)]
    # wetting term of S078 (to swap for the S087 floored form)
    Sx = sub[[k for k in sub if type(k).__name__ == 'S_sh'][0]]
    gS78 = sp.sqrt(sum(sp.Derivative(Sx, s) ** 2 for s in (X, Y, Z)))
    ph = FN['phi'](X, Y, Z, TT)
    wet78 = sp.sqrt(2) * sp.Symbol('W') * sp.Symbol('cos_theta') * ph * (1 - ph) * gS78

    # numbers
    t0, alpha, th = -40.0, 1e-3, math.radians(70)
    penv = param_env(t0, alpha, th)
    T0 = penv['temp0'] + penv['T_off']
    numsub = {PSYM[k]: v for k, v in penv.items() if k in PSYM}
    Cg = penv['p_a'] * penv['M_a'] * penv['c_a'] / (penv['k_B'] * penv['N_A'] * T0)
    epsr = penv['gamma_iv'] * penv['m_w'] / (penv['n_rho'] * penv['rho_i'] * penv['k_B'] * T0 * penv['L_y'] / 2)
    numsub.update({sp.Symbol('m_sh'): penv['ell_s'] / penv['xi_g'], sp.Symbol('cos_theta'): math.cos(th),
                   sp.Symbol('C_g'): Cg, sp.Symbol('T_0'): T0, sp.Symbol('eps_rho'): epsr})
    Ts = sp.Symbol('Tq')
    Pvs = penv['P_unit'] * sp.exp(penv['k_p0'] / Ts + penv['k_p1'] + penv['k_p2'] * Ts + penv['k_p3'] * Ts ** 2
                                  + penv['k_p4'] * Ts ** 3 + penv['k_p5'] * sp.log(Ts / penv['T_unit']))
    rvs = sp.Lambda(Ts, penv['m_w'] * Pvs / (penv['k_B'] * Ts))
    Dv = sp.Lambda(Ts, penv['D_wa0'] * (Ts / penv['T_wa0']) ** penv['n_wa'])
    rv0 = float(rvs(T0))
    kk = 1 / 0.4e-6
    arg = kk * (X + sp.Rational(7, 10) * Y - sp.Rational(3, 10) * Z) + sp.Rational(1, 1000) * TT
    arg2 = kk * (sp.Rational(1, 2) * X - Y + sp.Rational(2, 5) * Z) - sp.Rational(1, 500) * TT
    concrete = {
        'psi_s': sp.Rational(3, 4) + sp.Rational(1, 10) * sp.sin(arg),
        'phi': sp.Rational(1, 2) + sp.Rational(1, 5) * sp.sin(arg2),
        'rho_v': rv0 * (1 + sp.Rational(3, 1000) * sp.cos(arg + arg2)),
        'T': T0 + sp.Rational(1, 200) * sp.cos(arg - arg2),
    }
    lam = {FN[u]: sp.Lambda((X, Y, Z, TT), concrete[u]) for u in FIELDS}
    pmexpr = sp.Lambda((X, Y, Z), sp.Rational(9, 10) + sp.Rational(1, 20) * sp.cos(kk * X))
    rvsF, DvF = sp.Function('rho_vs'), sp.Function('D_v')
    pmF = sp.Function('pore_mask')

    def numeric(e, pts):
        e = e.subs(numsub)
        e = e.replace(rvsF, rvs).replace(DvF, Dv).replace(pmF, pmexpr)
        for u in FIELDS:
            e = e.replace(FN[u], lam[FN[u]])
        e = e.doit()
        return [complex(e.subs({X: a, Y: b, Z: c, TT: d}).evalf(30)).real for (a, b, c, d) in pts]

    pts = [(0.1e-6, 0.23e-6, 0.05e-6, 10.0), (0.37e-6, -0.11e-6, 0.2e-6, 500.0), (-0.2e-6, 0.4e-6, -0.13e-6, 3000.0)]
    # model residuals F0 - div F1 (signs: model = R078 for psi_s, phi; model = -R078 for rho_v, T)
    mod = {}
    for k, (F0, F1) in res.items():
        mod[k] = F0 - sum(sp.Derivative(F1[i], s) for i, s in enumerate((X, Y, Z)))
    wetm = loc['F_wet']
    out = []
    for k, r78, sgn, extra in [('psi_s', R78[0], 1, 0), ('phi', R78[1], 1, wetm - wet78),
                               ('rho_v', R78[2], -1, 0), ('T', R78[3], -1, 0)]:
        a = numeric(mod[k], pts)
        b = numeric(sgn * r78 - extra, pts)
        # scale: largest single term of the model F0
        sc = max(abs(v) for v in numeric(res[k][0], pts)) + max(abs(v) for v in a) + 1e-300
        rel = max(abs(x - y) for x, y in zip(a, b)) / sc
        out.append('%s: model %s ; S078 %s ; rel diff %.1e' % (k, ['%.4e' % v for v in a], ['%.4e' % v for v in b], rel))
    wd = numeric(wetm - wet78, pts)
    print('VS_S078:', ' | '.join(out), '| wetting floor difference (S087 S10):', ['%.2e' % v for v in wd])


if __name__ == '__main__':
    check_schema()
    check_names()
    check_resolution()
    check_finite()
    check_contract()
    check_units()
    check_conservation()
    check_vs_derivations()
