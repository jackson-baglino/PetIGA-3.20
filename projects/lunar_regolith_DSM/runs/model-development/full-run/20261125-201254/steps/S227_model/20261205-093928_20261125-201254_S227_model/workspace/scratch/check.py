"""Checks for S227: model.json = S202 + S221/S223 edits + diagnostics."""
import json, re, math
import numpy as np
import sympy as sp

M = json.load(open('model.json'))
S = json.load(open('inputs/S202_model.json'))
FUNCS = ['exp', 'log', 'sqrt', 'tanh', 'sinh', 'cosh', 'sin', 'cos', 'Abs', 'Max', 'Min', 'pi']


def byname(lst):
    return {e['name']: e for e in lst}


# ---------------------------------------------------------------- diff
def check_diff():
    """Every difference between S202 and model.json, listed."""
    out = []
    pm, ps = byname(M['params']), byname(S['params'])
    for n in sorted(set(pm) | set(ps)):
        a, b = ps.get(n), pm.get(n)
        if a is None or b is None:
            out.append(('param', n, 'added' if a is None else 'removed'))
            continue
        for k in sorted(set(a) | set(b)):
            if k != 'description' and a.get(k) != b.get(k):
                out.append(('param', n, k, a.get(k), b.get(k)))
    fm, fs = byname(M['functions']), byname(S['functions'])
    for n in fm:
        if n not in fs:
            out.append(('function', n, 'added'))
        elif fm[n]['expr'] != fs[n]['expr'] or fm[n].get('units') != fs[n].get('units'):
            out.append(('function', n, 'expr changed'))
    for n in fs:
        if n not in fm:
            out.append(('function', n, 'removed'))
    order_s = [n for n in fs]
    order_m = [n for n in fm if n in fs]
    out.append(('function order of S202 names kept', order_s == order_m))
    for k in ['fields', 'aux', 'to_contract', 'from_contract']:
        a, b = S[k], M[k]
        if k == 'fields':
            a = [{kk: vv for kk, vv in f.items() if kk != 'description'} for f in a]
            b = [{kk: vv for kk, vv in f.items() if kk != 'description'} for f in b]
        out.append((k, 'unchanged' if a == b else 'CHANGED'))
    for n in S['equations']:
        a = {k: v for k, v in S['equations'][n].items() if k != 'description'}
        b = {k: v for k, v in M['equations'][n].items() if k != 'description'}
        out.append(('equation', n, 'F0/F1 text unchanged' if a == b else 'CHANGED'))
    print('check_diff:')
    for o in out:
        print('  ', o)


# ---------------------------------------------------------------- symbolic Kphi
def check_kphi():
    Sg, dw, ed, W, Pn = sp.symbols('S_g delta_w epsilon_d W P_n', real=True)
    gx, px = sp.symbols('gpm_x gphi_x', real=True)
    chi_min = sp.Min(1, Sg / dw)
    chi_sqrt = (1 + Sg / dw - sp.sqrt((1 - Sg / dw) ** 2)) / 2
    # equality of the two chi_b forms on a grid of S_g in [0, 1]
    dmax = 0.0
    for s in np.concatenate([np.linspace(0, 1, 2001), np.linspace(0, 3e-6, 301)]):
        a = float(chi_min.subs({Sg: s, dw: 1e-6}))
        b = float(chi_sqrt.subs({Sg: s, dw: 1e-6}))
        dmax = max(dmax, abs(a - b))
    expr = M['functions'][[f['name'] for f in M['functions']].index('Kphi_x')]['expr']
    loc = {'W': W, 'chi_b': sp.Symbol('chi_b'), 'epsilon_d': ed, 'grad_pore_mask_x': gx, 'P_n': Pn, 'grad_phi_x': px}
    K_file = sp.sympify(expr, locals=loc)
    K_s223 = W ** 2 * (1 - sp.Symbol('chi_b')) * ((1 - ed) * gx * Pn + ed * px)
    print('check_kphi: Kphi_x(file) - Kphi_x(S223 S10) =', sp.simplify(K_file - K_s223),
          '; max |Min form - sqrt form of chi_b| on S_g in [0,1]:', f'{dmax:.1e}',
          '; prefactor 1-chi_b at S_g=1:', (1 - chi_min).subs({Sg: 1, dw: sp.Rational(1, 10**6)}),
          '(S202: 0) ; at S_g=0:', (1 - chi_min).subs({Sg: 0, dw: sp.Rational(1, 10**6)}), '(S202: 1)')


# ---------------------------------------------------------------- numeric evaluator
def env_from(model, state):
    env = dict(state)
    env.update({'exp': np.exp, 'log': np.log, 'sqrt': np.sqrt, 'tanh': np.tanh, 'sinh': np.sinh,
                'cosh': np.cosh, 'sin': np.sin, 'cos': np.cos, 'Abs': np.abs, 'pi': math.pi,
                'Max': lambda *a: np.maximum.reduce(np.broadcast_arrays(*a)) if len(a) > 2 else np.maximum(*a),
                'Min': lambda *a: np.minimum.reduce(np.broadcast_arrays(*a)) if len(a) > 2 else np.minimum(*a)})
    for p in model['params']:
        if 'value' in p:
            env[p['name']] = p['value']
    for p in model['params']:
        if 'resolution' in p:
            env[p['name']] = eval(p['resolution']['choice'], {}, env)
    for f in model['functions']:
        env[f['name']] = eval(f['expr'], {}, env)
    return env


def rand_state(rng, n, pm, gpm):
    st = {'temp0': rng.uniform(-80, 0, n), 'alpha_c': 10 ** rng.uniform(-4, 0, n),
          'theta': rng.uniform(20, 160, n) * math.pi / 180}
    T0 = st['temp0'] + 273.15
    st['phi'] = rng.uniform(0.05, 0.95, n)
    st['q_c'] = pm * st['phi']
    st['T_K'] = T0 + rng.uniform(-0.5, 0.5, n)
    rvs = 1.0 * np.exp(-5865.0 / st['T_K'] + 22.24 + 0.01375 * st['T_K'] - 3.403e-05 * st['T_K'] ** 2
                       + 2.697e-08 * st['T_K'] ** 3 + 0.6918 * np.log(st['T_K'])) * 2.9915e-26 / (1.380649e-23 * st['T_K'])
    st['rho_v'] = rvs * (1 + rng.uniform(-1e-3, 1e-3, n))
    st['pore_mask'] = pm
    for c in 'xyz':
        st['grad_pore_mask_' + c] = gpm[c]
        for u in ['phi', 'q_c', 'rho_v', 'T_K']:
            st[f'grad_{u}_{c}'] = rng.normal(0, 1, n) * {'phi': 3e6, 'q_c': 3e6, 'rho_v': 1e-3, 'T_K': 1e3}[u]
    for u, sc in [('phi', 1e-3), ('q_c', 1e-3), ('rho_v', 1e-9), ('T_K', 1e-3)]:
        st[u + '_t'] = rng.normal(0, sc, n)
    st['x'] = st['y'] = st['z'] = st['t'] = 0.0 * pm
    return st


def residuals(model, env):
    out = {}
    for n, e in model['equations'].items():
        out[n + '.F0'] = eval(e['F0'], {}, env)
        if 'F1' in e:
            for k, c in enumerate(e['F1']):
                out[f'{n}.F1{k}'] = eval(c, {}, env)
    return out


def check_identity():
    """New vs S202 residuals: same in the pore (S_g=1) and the core (S_g=0); band differs only via phi flux."""
    import copy
    S5 = copy.deepcopy(S)
    for p in S5['params']:
        if p['name'] == 'eps_c':
            p['value'] = 1e-05
    for ref_label, REF in [('S202', S), ('S202 with eps_c = 1e-5', S5)]:
        _identity(REF, ref_label)


def _identity(REF, ref_label):
    rng = np.random.default_rng(1)
    n = 4000
    res = {}
    for label, pm, g in [('pore', np.ones(n), 0.0), ('core', np.zeros(n), 6.7e6), ('band', rng.uniform(1e-3, 0.999, n), 6.7e6)]:
        gpm = {'x': g * rng.normal(0, 1, n), 'y': g * rng.normal(0, 1, n), 'z': 0 * pm}
        st = rand_state(rng, n, pm, gpm)
        st_eps = dict(st)
        rm = residuals(M, env_from(M, st))
        rs = residuals(REF, env_from(REF, st))
        diffs = {}
        for k in rm:
            scale = np.max(np.abs(rs[k])) + 1e-300
            diffs[k] = float(np.max(np.abs(rm[k] - rs[k])) / scale)
        res[label] = {k: v for k, v in diffs.items() if v > 1e-13}
    print(f'check_identity: residual entries that differ from {ref_label} (max rel diff > 1e-13):')
    for k, v in res.items():
        print('  ', k, {kk: f'{vv:.2e}' for kk, vv in v.items()} if v else 'none')


# ---------------------------------------------------------------- eps_c bound
def check_eps_c():
    eps = [p for p in M['params'] if p['name'] == 'eps_c'][0]['value']
    da = [p for p in M['params'] if p['name'] == 'delta_a'][0]['value']
    Wp = [p for p in M['params'] if p['name'] == 'W'][0]['resolution']
    env = env_from(M, {'temp0': -80.0, 'alpha_c': 1.0, 'theta': 1.0, 'phi': 0.5, 'q_c': 0.5, 'rho_v': 1e-6, 'T_K': 200.0,
                       'pore_mask': 1.0, **{f'grad_{u}_{c}': 0.0 for u in ['phi', 'q_c', 'rho_v', 'T_K', 'pore_mask'] for c in 'xyz'},
                       **{u + '_t': 0.0 for u in ['phi', 'q_c', 'rho_v', 'T_K']}, 'x': 0, 'y': 0, 'z': 0, 't': 0})
    h_hi = float(eval(Wp['bounds'][1], {}, env))
    r_max, L_c = 1e-3, 1e-4
    lines = []
    for h, n in [(1.5e-7, 33), (h_hi, int(5e-6 // h_hi)), (h_hi, int(round(5e-6 / h_hi)))]:
        l_g = n * h
        b = (1 - eps) / 2
        I_g = math.atan(math.sqrt(b / eps)) / math.sqrt(eps * b)
        I_p = math.atanh(math.sqrt(b)) / math.sqrt(b)
        R = (L_c - l_g - 2 * h) + (l_g - 2 * h) / eps + 2 * h * (I_g + I_p)
        bound = r_max * (l_g - 2 * h) / L_c
        lines.append(f'h={h:.4e} n={n} bound={bound:.3e} eps_c-bound={eps - bound:.2e} r_b={L_c / R:.3e}')
    print('check_eps_c: eps_c =', eps, '= delta_a:', eps == da, '; coarsest declared h = W upper bound =', f'{h_hi:.4e}', ';', ' ; '.join(lines))


def check_floor():
    da = 1e-5
    eps = 1e-5
    phi = np.linspace(-0.5, 1.5, 400001)
    v = phi - 1 - da / 4
    B = np.minimum(np.maximum(v, 0), da / 2) ** 2 / da + np.maximum(v - da / 2, 0)
    a_s = da + (1 - da) * (1 - phi + B)
    rng = np.random.default_rng(2)
    Sg = rng.uniform(0, 1, 200000)
    a = rng.choice(a_s, 200000)
    lam_t = Sg * a + eps * (1 - Sg)
    lam_n_lo = Sg * np.minimum(a, 1) + eps * (1 - Sg)
    print('check_floor: min a_s =', f'{a_s.min():.6e}', '; delta_a(1+delta_a)/2 =', f'{da * (1 + da) / 2:.6e}',
          '; min lam_t over random (S_g, phi):', f'{lam_t.min():.3e}', '; min lower bound of lam_n:', f'{lam_n_lo.min():.3e}',
          '; floor min(delta_a(1+delta_a)/2, eps_c) =', f'{min(da * (1 + da) / 2, eps):.3e}')


# ---------------------------------------------------------------- diagnostics
def check_diag():
    fm = byname(M['functions'])
    syms = {n: sp.Symbol(n) for n in ['phi', 'phi_t', 'w_b', 'tau_phi', 'G_lim', 'S_g', 'a_s', 'eps_c', 'rho_v', 'T_K',
                                      'grad_pore_mask_x', 'grad_pore_mask_y', 'grad_pore_mask_z']}
    P = sp.sqrt(syms['grad_pore_mask_x'] ** 2 + syms['grad_pore_mask_y'] ** 2 + syms['grad_pore_mask_z'] ** 2)
    ref = {'R_lim': syms['w_b'] * syms['tau_phi'] * syms['G_lim'],
           'g_w': (1 - syms['phi']) * P,
           'phi_w': syms['phi'] * P,
           'lam_t': syms['S_g'] * syms['a_s'] + syms['eps_c'] * (1 - syms['S_g']),
           'Theta_w': syms['rho_v'] * syms['T_K'],
           'T_K_out': syms['T_K']}
    out = {k: sp.simplify(sp.sympify(fm[k]['expr'], locals=syms) - v) for k, v in ref.items()}
    # g_w_t is d/dt of g_w with phi = phi(t), pore_mask fixed
    t = sp.Symbol('t')
    ph = sp.Function('phi')(t)
    gw_t = sp.diff(sp.sympify(fm['g_w']['expr'], locals=syms).subs(syms['phi'], ph), t).subs(sp.Derivative(ph, t), syms['phi_t']).subs(ph, syms['phi'])
    out['g_w_t - d g_w/dt'] = sp.simplify(sp.sympify(fm['g_w_t']['expr'], locals=syms) - gw_t)
    out['phi_w + g_w - |grad P_m|'] = sp.simplify(sp.sympify(fm['phi_w']['expr'], locals=syms) + sp.sympify(fm['g_w']['expr'], locals=syms) - P)
    # diagnostics not used in any residual
    diag = ['R_lim', 'g_w', 'g_w_t', 'phi_w', 'lam_t', 'Theta_w', 'T_K_out']
    used = set()
    texts = [f['expr'] for f in M['functions']] + [e['F0'] for e in M['equations'].values()] + \
            [c for e in M['equations'].values() for c in e.get('F1', [])] + list(M['to_contract'].values())
    for d in diag:
        if any(re.search(r'\b' + d + r'\b', tx) for tx in texts):
            used.add(d)
    print('check_diag: file - derivation:', out, '; diagnostics used in a residual or other function:', sorted(used))


# ---------------------------------------------------------------- contract vs stored water
def check_contract():
    rng = np.random.default_rng(3)
    n = 20000
    pm = np.concatenate([np.ones(n // 2), rng.uniform(0, 1, n // 2)])
    gpm = {'x': 0 * pm, 'y': 0 * pm, 'z': 0 * pm}
    st = rand_state(rng, n, pm, gpm)
    st['phi'] = rng.uniform(0, 1, n)
    st['q_c'] = pm * st['phi']
    env = env_from(M, st)
    ice = eval(M['to_contract']['ice_fraction'], {}, env)
    gas = eval(M['to_contract']['gas_fraction'], {}, env)
    m_t = env['rho_i'] * st['q_c'] + st['rho_v'] * env['A_v']
    m_out = env['rho_i'] * ice + st['rho_v'] * gas
    d = m_t - m_out - 1e-5 * st['rho_v'] * st['q_c']
    print('check_contract: constrained state q_c = S_g phi: max |m_t - m_out - delta_a rho_v q_c| / m_t =',
          f'{np.max(np.abs(d) / np.maximum(m_t, 1e-300)):.1e}', '; max (ice+gas - S_g):', f'{np.max(ice + gas - pm):.1e}',
          '; contract maps identical to S202:', M['to_contract'] == S['to_contract'] and M['from_contract'] == S['from_contract'])


# ---------------------------------------------------------------- units
def check_units():
    import pint
    ureg = pint.UnitRegistry()
    Q = ureg.Quantity
    env = {}
    for p in M['params']:
        env[p['name']] = Q(1.0 if 'value' not in p else (p['value'] if p['value'] != 0 else 1.0), p['units'])
    env['temp0'] = Q(-50.0, 'K')
    env['alpha_c'] = Q(0.1, '1'); env['theta'] = Q(1.0, '1')
    env['W'] = Q(1.5e-7, 'm')
    fu = {'phi': '1', 'q_c': '1', 'rho_v': 'kg/m**3', 'T_K': 'K'}
    vals = {'phi': 0.5, 'q_c': 0.4, 'rho_v': 1e-5, 'T_K': 223.0}
    for u, un in fu.items():
        env[u] = Q(vals[u], un)
        env[u + '_t'] = Q(1e-3 * vals[u], un + '/s' if un != '1' else '1/s')
        for c in 'xyz':
            env[f'grad_{u}_{c}'] = Q(1e3 * vals[u], f'({un})/m' if un != '1' else '1/m')
    env['pore_mask'] = Q(0.7, '1')
    for c in 'xyz':
        env['grad_pore_mask_' + c] = Q(1e6, '1/m')

    def mx(a, b, f):
        a = a if hasattr(a, 'units') else Q(a, b.units if hasattr(b, 'units') else '1')
        b = b if hasattr(b, 'units') else Q(b, a.units)
        if a.dimensionality != b.dimensionality:
            raise ValueError(f'Max/Min unit mismatch {a.units} vs {b.units}')
        b = b.to(a.units)
        return a if f(a.magnitude, b.magnitude) else b

    def dl(fn):
        def g(x):
            x = x if hasattr(x, 'units') else Q(x, '1')
            return Q(fn(x.to('dimensionless').magnitude), '1')
        return g
    G = {'Max': lambda a, b: mx(a, b, lambda p, q: p >= q), 'Min': lambda a, b: mx(a, b, lambda p, q: p <= q),
         'sqrt': lambda x: x ** 0.5, 'Abs': abs, 'exp': dl(math.exp), 'log': dl(math.log), 'cos': dl(math.cos),
         'sin': dl(math.sin), 'tanh': dl(math.tanh), 'pi': math.pi}
    errs = []
    for f in M['functions']:
        try:
            v = eval(f['expr'], G, env)
            v = v if hasattr(v, 'units') else Q(v, '1')
            if v.dimensionality != Q(1, f['units']).dimensionality:
                errs.append((f['name'], str(v.units), f['units']))
            env[f['name']] = Q(v.to(f['units']).magnitude, f['units'])
        except Exception as e:
            errs.append((f['name'], repr(e)))
    eqd = {}
    for n, e in M['equations'].items():
        F0 = eval(e['F0'], G, env); F0 = F0 if hasattr(F0, 'units') else Q(F0, '1')
        d = [str(F0.dimensionality)]
        for c in e.get('F1', []):
            F1 = eval(c, G, env); F1 = F1 if hasattr(F1, 'units') else Q(F1, '1')
            if (F1 / Q(1, 'm')).dimensionality != F0.dimensionality:
                errs.append((n, 'F1/m', str(F1.units), str(F0.units)))
        eqd[n] = d[0]
    new = ['chi_b', 'Kphi_x', 'R_lim', 'g_w', 'g_w_t', 'phi_w', 'lam_t', 'Theta_w', 'T_K_out']
    print('check_units: unit errors:', errs, '; new/changed functions:',
          {k: str(env[k].units) for k in new}, '; F0 dims:', eqd)


# ---------------------------------------------------------------- names, numbers, sources, schema
def check_names():
    declared = set(FUNCS) | {'x', 'y', 'z', 't'}
    for f in M['fields']:
        u = f['name']; declared |= {u, u + '_t'} | {f'grad_{u}_{c}' for c in 'xyz'}
    for a in M['aux']:
        declared |= {a['name']} | {f"grad_{a['name']}_{c}" for c in 'xyz'}
    declared |= {p['name'] for p in M['params']}
    undeclared, bare = [], []
    seen = set(declared)
    for f in M['functions']:
        for tok in re.findall(r'[A-Za-z_][A-Za-z0-9_]*', f['expr']):
            if tok not in seen:
                undeclared.append((f['name'], tok))
        for num in re.findall(r'(?<![A-Za-z_0-9.])\d+\.\d*(?:e-?\d+)?|\d+e-?\d+', f['expr']):
            bare.append((f['name'], num))
        seen.add(f['name'])
    texts = [e['F0'] for e in M['equations'].values()] + [c for e in M['equations'].values() for c in e.get('F1', [])]
    for tx in texts:
        for tok in re.findall(r'[A-Za-z_][A-Za-z0-9_]*', tx):
            if tok not in seen:
                undeclared.append(('eq', tok))
    ctr = {'ice_fraction', 'gas_fraction', 'T', 'rho_v'}
    for tx in M['from_contract'].values():
        for tok in re.findall(r'[A-Za-z_][A-Za-z0-9_]*', tx):
            if tok not in declared | ctr:
                undeclared.append(('from_contract', tok))
    # sources: each sourced number appears in the cited input step
    missing = []
    for p in M['params']:
        s = p.get('source')
        if s and s.startswith('S') and ':' not in s:
            try:
                txt = open(f'inputs/{s}_answer.json').read()
            except FileNotFoundError:
                missing.append((p['name'], s, 'step not in inputs'))
                continue
            v = p['value']
            forms = {repr(v), str(v), f'{v:g}', f'{v:.0e}', f'{v:e}'}
            if not any(fm in txt for fm in forms):
                missing.append((p['name'], s, v))
    eps = [p for p in M['params'] if p['name'] == 'eps_c'][0]
    s221 = open('inputs/S221_answer.json').read()
    print('check_names: undeclared:', undeclared, '; bare decimals in functions:', bare,
          '; one equation and one from_contract per field:',
          set(M['equations']) == {f['name'] for f in M['fields']} == set(M['from_contract']),
          '; eps_c source', eps['source'], 'contains 1e-05:', '1e-05' in s221,
          '; sourced params whose step is not an input or lacks the number:', len(missing), sorted({(m[1], m[2] if isinstance(m[2], str) else 'number missing') for m in missing}),
          [m[0] for m in missing if not isinstance(m[2], str)])


def check_schema():
    try:
        import jsonschema
    except ImportError:
        print('check_schema: jsonschema not installed'); return
    sch = json.load(open('inputs/model_format.schema.json'))
    errs = sorted(jsonschema.Draft202012Validator(sch).iter_errors(M), key=lambda e: e.path)
    print('check_schema: errors', [e.message[:120] for e in errs])


if __name__ == '__main__':
    check_diff(); check_kphi(); check_identity(); check_eps_c(); check_floor(); check_diag()
    check_contract(); check_units(); check_names(); check_schema()
