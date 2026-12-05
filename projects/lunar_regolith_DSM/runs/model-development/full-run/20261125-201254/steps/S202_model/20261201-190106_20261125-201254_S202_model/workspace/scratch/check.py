"""Checks for the S202 model file. Each check_* runs on its own in a few seconds."""
import json, re, random, math, sys
import sympy as sp
from sympy.parsing.sympy_parser import parse_expr

M = json.load(open('model.json'))
OLD = json.load(open('inputs/S180_model.json'))
FUNCS = {'exp': sp.exp, 'log': sp.log, 'sqrt': sp.sqrt, 'tanh': sp.tanh, 'sinh': sp.sinh, 'cosh': sp.cosh,
         'sin': sp.sin, 'cos': sp.cos, 'Abs': sp.Abs, 'Max': sp.Max, 'Min': sp.Min, 'pi': sp.pi}
NAME_RE = re.compile(r'[A-Za-z][A-Za-z0-9_]*')


def base_names(model):
    names = {'x', 'y', 'z', 't'}
    for f in model['fields']:
        u = f['name']
        names |= {u, u + '_t'} | {f'grad_{u}_{c}' for c in 'xyz'}
    for a in model['aux']:
        names |= {a['name']} | {f"grad_{a['name']}_{c}" for c in 'xyz'}
    names |= {p['name'] for p in model['params']}
    return names


def P(expr, extra=None):
    names = set(NAME_RE.findall(expr)) - set(FUNCS)
    loc = dict(FUNCS)
    loc.update({n: sp.Symbol(n) for n in names})
    if extra:
        loc.update(extra)
    return parse_expr(expr, local_dict=loc, evaluate=True)


def expand_model(model):
    """sympy expressions of every function with earlier functions substituted."""
    fx = {}
    for f in model.get('functions', []):
        e = P(f['expr'])
        e = e.xreplace({sp.Symbol(k): v for k, v in fx.items()})
        fx[f['name']] = e
    return fx


def full(model, expr, fx=None):
    fx = fx if fx is not None else expand_model(model)
    return P(expr).xreplace({sp.Symbol(k): v for k, v in fx.items()})


def param_values(model, temp0=-40.0, alpha_c=0.01, theta=1.4):
    v = {}
    for p in model['params']:
        if 'value' in p:
            v[p['name']] = p['value']
        elif p.get('from') == 'temp0':
            v[p['name']] = temp0
        elif p.get('condition') == 'alpha_c':
            v[p['name']] = alpha_c
        elif p.get('condition') == 'theta':
            v[p['name']] = theta
    for p in model['params']:
        if 'resolution' in p:
            v[p['name']] = float(P(p['resolution']['choice']).subs(v))
    return v


# ---------------------------------------------------------------- names and sources
def check_names():
    names = base_names(M)
    declared = set(names)
    bad = []
    for f in M['functions']:
        used = set(NAME_RE.findall(f['expr'])) - set(FUNCS)
        miss = used - declared
        if miss:
            bad.append((f['name'], miss))
        declared.add(f['name'])
    for k, eq in M['equations'].items():
        for e in [eq['F0']] + list(eq.get('F1', [])):
            miss = set(NAME_RE.findall(e)) - set(FUNCS) - declared
            if miss:
                bad.append((k, miss))
    cn = {'ice_fraction', 'gas_fraction', 'T', 'rho_v'}
    basic = {p['name'] for p in M['params']} | {'pore_mask', 'x', 'y', 'z'}
    for k, e in M['to_contract'].items():
        miss = set(NAME_RE.findall(e)) - set(FUNCS) - basic - {f['name'] for f in M['fields']}
        if miss:
            bad.append(('to_' + k, miss))
    for k, e in M['from_contract'].items():
        miss = set(NAME_RE.findall(e)) - set(FUNCS) - basic - cn
        if miss:
            bad.append(('from_' + k, miss))
    # bare numbers: only integers or simple fractions
    floats = []
    for where, e in ([(f['name'], f['expr']) for f in M['functions']] +
                     [(k, eq['F0']) for k, eq in M['equations'].items()] +
                     [(k, c) for k, eq in M['equations'].items() for c in eq.get('F1', [])] +
                     list(M['to_contract'].items()) + list(M['from_contract'].items())):
        floats += [(where, s) for s in re.findall(r'(?<![A-Za-z_0-9])\d+\.\d*|\d+e-?\d+', e)]
    fields_ok = all(set(M['equations']) == {f['name'] for f in M['fields']} for _ in [0])
    fc_ok = set(M['from_contract']) == {f['name'] for f in M['fields']}
    nosrc = [p['name'] for p in M['params'] if not any(k in p for k in ('source', 'from', 'condition', 'resolution'))
             and 'parameters.json' not in p.get('description', '')]
    print('undeclared names:', bad, '; bare non-integer numbers:', floats,
          '; one equation per field:', fields_ok, '; from_contract for every field:', fc_ok,
          '; params without a cited source:', nosrc)


def check_sources():
    out = []
    for p in M['params']:
        if 'source' in p:
            txt = open(f"inputs/{p['source']}_answer.json").read()
            v = p['value']
            c = {repr(v), f'{v:g}', f'{v:.3g}'} | ({str(int(v))} if v == int(v) else set())
            mant, ex = f'{v:e}'.split('e')
            mant = mant.rstrip('0').rstrip('.')
            c |= {f'{mant}e{int(ex)}', f'{mant}\\\\times10^{{{int(ex)}}}'}
            out.append((p['name'], any(s in txt for s in c)))
    pj = json.load(open('inputs/parameters.json'))
    flat = {}
    def walk(d):
        for k, w in d.items():
            if isinstance(w, dict):
                if 'value' in w and not isinstance(w['value'], list):
                    flat[k] = w['value']
                walk(w)
    walk(pj)
    flat['p_a'] = pj['conditions']['pressure']['value']
    flat['P_1'] = 1.0
    flat['T_1'] = 1.0
    mism = [p['name'] for p in M['params'] if 'parameters.json' in p.get('description', '') and 'value' in p
            and 'source' not in p and abs(p['value'] - flat.get(p['name'], float('nan'))) > 0]
    print('sourced params whose number is in the cited step:', sum(o[1] for o in out), 'of', len(out),
          [o for o in out if not o[1]], '; parameters.json params not equal to the file:', mism)


def check_schema():
    try:
        import jsonschema
        sch = json.load(open('inputs/model_format.schema.json'))
        jsonschema.validate(M, sch)
        print('schema: valid (jsonschema)')
    except ImportError:
        sch = json.load(open('inputs/model_format.schema.json'))
        errs = []
        top = sch['properties']
        errs += [k for k in sch['required'] if k not in M] + [k for k in M if k not in top]
        for part in ('fields', 'aux', 'params', 'functions'):
            item = top[part]['items']
            for it in M[part]:
                errs += [(part, it.get('name'), 'missing ' + k) for k in item.get('required', []) if k not in it]
                errs += [(part, it.get('name'), 'extra ' + k) for k in it if k not in item['properties']]
                if not re.fullmatch(r'[A-Za-z][A-Za-z0-9_]{0,47}', it['name']):
                    errs.append((part, it['name'], 'bad name'))
        for p in M['params']:
            n = sum(k in p for k in ('value', 'from', 'condition', 'resolution'))
            if n != 1:
                errs.append(('param oneOf', p['name']))
        for k, eq in M['equations'].items():
            errs += [(k, 'extra ' + x) for x in eq if x not in ('F0', 'F1', 'F1x', 'F1y', 'F1z', 'description')]
        errs += [k for k in top['to_contract']['required'] if k not in M['to_contract']]
        errs += [k for k in M['to_contract'] if k not in top['to_contract']['properties']]
        if not re.fullmatch(r'[A-Za-z][A-Za-z0-9_]{0,31}', M['name']):
            errs.append('model name')
        longest = max(len(e) for e in [f['expr'] for f in M['functions']] + list(M['to_contract'].values()))
        print('schema (jsonschema not installed; structural check of required keys, extra keys, names, param oneOf):',
              'errors', errs, '; longest expression', longest, 'chars (limit 6000)')


# ---------------------------------------------------------------- units
def check_units():
    import pint
    ureg = pint.UnitRegistry()
    def dim(u):
        return dict(ureg.parse_expression(u).dimensionality)
    D = {}
    for f in M['fields']:
        d = dim(f['units'])
        D[f['name']] = d
        D[f['name'] + '_t'] = mul(d, dim('1/s'))
        for c in 'xyz':
            D[f'grad_{f["name"]}_{c}'] = mul(d, dim('1/m'))
    for a in M['aux']:
        D[a['name']] = dim(a['units'])
        for c in 'xyz':
            D[f'grad_{a["name"]}_{c}'] = mul(dim(a['units']), dim('1/m'))
    for p in M['params']:
        D[p['name']] = dim(p['units'])
    for c in 'xyz':
        D[c] = dim('m')
    D['t'] = dim('s')
    errs = []
    for f in M['functions']:
        try:
            d = dims(P(f['expr']), D)
        except Exception as e:
            errs.append((f['name'], str(e))); continue
        if d is not None and norm(d) != norm(dim(f['units'])):
            errs.append((f['name'], 'declared', f['units'], 'computed', d))
        D[f['name']] = dim(f['units'])
    eqd = {}
    for k, eq in M['equations'].items():
        d0 = dims(P(eq['F0']), D)
        for c in eq.get('F1', []):
            d1 = dims(P(c), D)
            if norm(mul(d1, dim('1/m'))) != norm(d0):
                errs.append((k, 'F1/m vs F0', d1, d0))
        eqd[k] = d0
    print('unit errors:', errs)
    print('F0 units:', {k: ureg.Quantity(1, ureg.Unit('dimensionless')).units if not v else
                        ' '.join(f'{a}^{b:g}' for a, b in sorted(v.items())) for k, v in eqd.items()})


def mul(a, b, s=1):
    r = dict(a)
    for k, v in b.items():
        r[k] = r.get(k, 0) + s * v
    return {k: v for k, v in r.items() if abs(v) > 1e-12}


def norm(d):
    return tuple(sorted((k, round(v, 9)) for k, v in d.items() if abs(v) > 1e-12))


def dims(e, D):
    """dimension dict of a sympy expression; None for a bare number (compatible with anything)."""
    if e.is_Number or e in (sp.pi,):
        return None
    if e.is_Symbol:
        return D[str(e)]
    if e.is_Add or isinstance(e, (sp.Max, sp.Min)):
        ds = [dims(a, D) for a in e.args]
        ds = [d for d in ds if d is not None]
        if not ds:
            return None
        for d in ds[1:]:
            if norm(d) != norm(ds[0]):
                raise ValueError(f'mismatched terms in {str(e)[:80]}: {ds[0]} vs {d}')
        return ds[0]
    if e.is_Mul:
        r = {}
        for a in e.args:
            d = dims(a, D)
            if d is not None:
                r = mul(r, d)
        return r
    if e.is_Pow:
        b, x = e.args
        db = dims(b, D)
        if x.is_Number:
            return None if db is None else {k: v * float(x) for k, v in db.items()}
        if db and norm(db):
            raise ValueError(f'dimensional base with symbolic exponent: {e}')
        dx = dims(x, D)
        if dx and norm(dx):
            raise ValueError(f'dimensional exponent: {e}')
        return {}
    if isinstance(e, sp.Abs):
        return dims(e.args[0], D)
    if isinstance(e, (sp.exp, sp.log, sp.sin, sp.cos, sp.tanh, sp.sinh, sp.cosh)):
        d = dims(e.args[0], D)
        if d and norm(d):
            raise ValueError(f'dimensional argument: {e}')
        return {}
    raise ValueError(f'unhandled {type(e)}')


# ---------------------------------------------------------------- numeric evaluation helpers
def evaluator(model, exprs):
    fx = expand_model(model)
    out = {}
    for k, e in exprs.items():
        ex = full(model, e, fx)
        syms = sorted(ex.free_symbols, key=str)
        f = sp.lambdify(syms, ex, modules=[{'Min': min, 'Max': max, 'Abs': abs}, 'math'])
        out[k] = (f, [str(s) for s in syms])
    return out


def ev(fs, key, vals):
    f, names = fs[key]
    return f(*[vals[n] for n in names])


def random_state(rng, pm, gpm, pv, q_eq_phi=False):
    T0 = pv['temp0'] + pv['T_off']
    s = {'phi': rng.uniform(0.02, 0.98), 'T_K': T0 + rng.uniform(-0.5, 0.5),
         'pore_mask': pm}
    rvs = pv['m_w'] * pv['P_1'] * math.exp(pv['k_p0'] / s['T_K'] + pv['k_p1'] + pv['k_p2'] * s['T_K'] +
                                           pv['k_p3'] * s['T_K'] ** 2 + pv['k_p4'] * s['T_K'] ** 3 +
                                           pv['k_p5'] * math.log(s['T_K'] / pv['T_1'])) / (pv['k_B'] * s['T_K'])
    s['rho_v'] = rvs * (1 + rng.uniform(-3e-3, 3e-3))
    s['q_c'] = s['phi'] * min(max(pm, 0), 1) if q_eq_phi else rng.uniform(0, 1)
    for u in ['phi', 'q_c', 'rho_v', 'T_K']:
        sc = {'phi': 1e6, 'q_c': 1e6, 'rho_v': 1e6 * rvs, 'T_K': 1e6}[u]
        s[u + '_t'] = rng.uniform(-1, 1) / sc
        for c in 'xyz':
            s[f'grad_{u}_{c}'] = rng.uniform(-1, 1) * {'phi': 1e6, 'q_c': 1e6, 'rho_v': 1e6 * rvs, 'T_K': 1e3}[u]
    for c in 'xyz':
        s[f'grad_pore_mask_{c}'] = gpm[c]
    s.update(pv)
    s['x'] = s['y'] = s['z'] = s['t'] = 0.0
    return s


# ---------------------------------------------------------------- identity with S180 away from grains
def check_s180_identity():
    """pore_mask = 1, grad pore_mask = 0, q_c = phi (the relation at S_g = 1), phi in [0,1]:
    every F0 and F1 equals the S180 one; also the q_c residual is 0."""
    rng = random.Random(1)
    new = {}
    old = {}
    for k in ['phi', 'rho_v', 'T_K']:
        new[k + '_F0'] = M['equations'][k]['F0']
        old[k + '_F0'] = OLD['equations'][k]['F0']
        for i, c in enumerate('xyz'):
            new[f'{k}_F1{c}'] = M['equations'][k]['F1'][i]
            old[f'{k}_F1{c}'] = OLD['equations'][k]['F1'][i]
    new['q_F0'] = M['equations']['q_c']['F0']
    fn, fo = evaluator(M, new), evaluator(OLD, old)
    pvn, pvo = param_values(M), param_values(OLD)
    worst = {}
    for temp0 in (-80.0, -40.0, -1.0):
        for th in (math.radians(20), math.radians(90), math.radians(160)):
            for _ in range(40):
                pvn = param_values(M, temp0, 0.01, th)
                pvo = param_values(OLD, temp0, 0.01, th)
                s = random_state(rng, 1.0, {'x': 0, 'y': 0, 'z': 0}, pvn, q_eq_phi=True)
                s['q_c_t'] = s['phi_t']
                for c in 'xyz':
                    s[f'grad_q_c_{c}'] = s[f'grad_phi_{c}']
                so = dict(s); so.update(pvo)
                for k in old:
                    a, b = ev(fn, k, s), ev(fo, k, so)
                    r = abs(a - b) / max(abs(b), 1e-300)
                    worst[k] = max(worst.get(k, 0), r if abs(b) > 0 else abs(a))
                worst['q_F0'] = max(worst.get('q_F0', 0), abs(ev(fn, 'q_F0', s)))
    print('max relative difference to S180 at pore_mask = 1 (q_c = phi):',
          {k: f'{v:.1e}' for k, v in worst.items()})


# ---------------------------------------------------------------- S200 forms
def check_s200_forms():
    """The functions equal the S200 result forms (symbolic)."""
    fx = expand_model(M)
    S = sp.Symbol
    Sg, q, phi, da, dw, ed, W = S('S_g'), S('q_c'), S('phi'), S('delta_a'), S('delta_w'), S('epsilon_d'), S('W')
    Bc = S('B_c')
    sub_sg = {S('S_g'): Sg}
    def fnc(n):
        f = [g for g in M['functions'] if g['name'] == n][0]
        return P(f['expr'])
    res = {}
    res['A_v'] = sp.simplify(fnc('A_v') - (Sg - (1 - da) * (q - Sg * Bc)))
    res['C_v'] = sp.simplify(fnc('C_v') - (S('c_i') * S('rho_i') * q + S('C_g') * (Sg - q) + S('c_r') * S('rho_r') * (1 - Sg)))
    res['k_v'] = sp.simplify(fnc('k_v') - (S('k_i') * q + S('k_a') * (Sg - q) + S('k_r') * (1 - Sg)))
    res['w_b'] = sp.simplify(fnc('w_b') - (dw + (1 - dw) * sp.Max(0, 1 - (1 - Sg) / dw)))
    # Kphi: new (S200 P_n form) minus S180 form, with the functions expanded
    fo = expand_model(OLD)
    kd = []
    for c in 'xyz':
        kd.append(sp.simplify(sp.expand(fx[f'Kphi_{c}'] - fo[f'Kphi_{c}'])))
    res['Kphi - S180 Kphi'] = kd
    # g_c identical to S180
    res['g_c - S180 g_c'] = sp.simplify(fx['g_c'] - fo['g_c'])
    res['a_s - S180 a_s'] = sp.simplify(fx['a_s'] - fo['a_s'])
    # pore flux J unchanged
    res['J - S180 J'] = [sp.simplify(fx[f'J_{c}'] - fo[f'J_{c}']) for c in 'xyz']
    res['tau_phi - S180'] = sp.simplify(fx['tau_phi'] - fo['tau_phi'])
    res['F_wet - S180'] = sp.simplify(fx['F_wet'] - fo['F_wet'])
    # w_wt gone, initialization gone
    exprs = [f['expr'] for f in M['functions']] + [e for eq in M['equations'].values()
                                                     for e in [eq['F0']] + list(eq.get('F1', []))]
    res['w_wt used'] = any('w_wt' in NAME_RE.findall(e) for e in exprs) or any(f['name'] == 'w_wt' for f in M['functions'])
    res['q_c flux'] = M['equations']['q_c'].get('F1', 'none')
    print(res)


# ---------------------------------------------------------------- exact rates and conservation form
def check_rates():
    """dm_dt and de_dt are the chain-rule time derivatives of m_t and e_t; F1 holds no time derivative."""
    t = sp.Symbol('t')
    q, ph, rv, TK = [sp.Function(n)(t) for n in ('q', 'ph', 'rv', 'TK')]
    S = sp.Symbol
    Sg, da = S('S_g'), S('delta_a')
    B = sp.Function('B')
    Av = Sg - (1 - da) * (q - Sg * B(ph))
    Cv = S('c_i') * S('rho_i') * q + S('C_g') * (Sg - q) + S('c_r') * S('rho_r') * (1 - Sg)
    m = S('rho_i') * q + rv * Av
    e = Cv * (TK - S('T_0')) + S('L_sub') * rv * Av
    rep = {sp.Symbol('q_c'): q, sp.Symbol('phi'): ph, sp.Symbol('rho_v'): rv, sp.Symbol('T_K'): TK,
           sp.Symbol('q_c_t'): q.diff(t), sp.Symbol('phi_t'): ph.diff(t), sp.Symbol('rho_v_t'): rv.diff(t),
           sp.Symbol('T_K_t'): TK.diff(t), sp.Symbol('A_v'): Av, sp.Symbol('C_v'): Cv,
           sp.Symbol('dB_c'): sp.Subs(B(sp.Symbol('u')).diff(sp.Symbol('u')), sp.Symbol('u'), ph)}
    fdm = [f for f in M['functions'] if f['name'] == 'dm_dt'][0]['expr']
    fde = [f for f in M['functions'] if f['name'] == 'de_dt'][0]['expr']
    r1 = sp.simplify((P(fdm).xreplace(rep) - m.diff(t)).doit())
    r2 = sp.simplify((P(fde).xreplace(rep) - e.diff(t)).doit())
    # B_c' is the derivative of B_c, piecewise: compare numerically
    v = sp.Symbol('v')
    fx = {}
    for name in ('B_c', 'dB_c'):
        fx[name] = P([f for f in M['functions'] if f['name'] == name][0]['expr']).subs(sp.Symbol('v_c'), v)
    dav = 1e-5
    Bf = sp.lambdify(v, fx['B_c'].subs(da, dav), modules=[{'Min': min, 'Max': max}, 'math'])
    dBf = sp.lambdify(v, fx['dB_c'].subs(da, dav), modules=[{'Min': min, 'Max': max}, 'math'])
    errs = []
    for vv in [(x + 0.5) * dav / 40 for x in range(-40, 80)]:
        hh = dav * 1e-5
        errs.append(abs((Bf(vv + hh) - Bf(vv - hh)) / (2 * hh) - dBf(vv)))
    tnames = [f['name'] + '_t' for f in M['fields']]
    fx_all = expand_model(M)
    f1_t = []
    for k, eq in M['equations'].items():
        for c in eq.get('F1', []):
            syms = {str(s) for s in full(M, c, fx_all).free_symbols}
            f1_t += [k] if syms & set(tnames) else []
    f0_t = {k: sorted({str(s) for s in full(M, eq['F0'], fx_all).free_symbols} & set(tnames))
            for k, eq in M['equations'].items()}
    print('dm_dt - d m_t/dt:', r1, '; de_dt - d e_t/dt:', r2,
          '; max |dB_c - numerical B_c\'| (away from kinks):', f'{max(errs):.1e}',
          '; equations with a time derivative in F1:', f1_t, '; time derivatives in F0:', f0_t)


# ---------------------------------------------------------------- q_c relation bounds
def check_qc_relation():
    fx = expand_model(M)
    rel = sp.solve(P(M['equations']['q_c']['F0']), sp.Symbol('q_c'))
    e = rel[0].xreplace({sp.Symbol(k): v for k, v in fx.items()})
    f = sp.lambdify([sp.Symbol('phi'), sp.Symbol('pore_mask')], e, modules=[{'Min': min, 'Max': max}, 'math'])
    rng = random.Random(3)
    lo = hi = 0.0
    dev = 0.0
    for _ in range(20000):
        ph, pm = rng.uniform(-0.5, 1.5), rng.uniform(-0.2, 1.2)
        sg = min(max(pm, 0), 1)
        qq = f(ph, pm)
        lo = min(lo, qq)
        hi = max(hi, qq - sg)
        if 0 <= ph <= 1:
            dev = max(dev, abs(qq - sg * ph))
    print('q_c from the relation:', rel, '; min q_c:', lo, '; max (q_c - S_g):', hi,
          '; max |q_c - S_g phi| for phi in [0,1]:', dev)


# ---------------------------------------------------------------- contract
def contract_fns():
    to = {k: sp.lambdify(sorted(P(e).free_symbols, key=str), P(e), modules=[{'Min': min, 'Max': max}, 'math'])
          for k, e in M['to_contract'].items()}
    to_args = {k: [str(s) for s in sorted(P(e).free_symbols, key=str)] for k, e in M['to_contract'].items()}
    fr = {k: sp.lambdify(sorted(P(e).free_symbols, key=str), P(e), modules=[{'Min': min, 'Max': max}, 'math'])
          for k, e in M['from_contract'].items()}
    fr_args = {k: [str(s) for s in sorted(P(e).free_symbols, key=str)] for k, e in M['from_contract'].items()}
    pv = param_values(M)
    gv = {f['name']: (None if f.get('grain_value') is None else float(P(str(f['grain_value'])).subs(pv)))
          for f in M['fields']}
    def T(u):
        d = dict(pv); d.update(u)
        return {k: to[k](*[d[a] for a in to_args[k]]) for k in to}
    def Fr(c, pm):
        d = dict(pv); d.update(c); d['pore_mask'] = pm
        out = {}
        for k in fr:
            if pm == 0 and gv[k] is not None:
                out[k] = gv[k]
            else:
                out[k] = fr[k](*[d[a] for a in fr_args[k]])
        return out
    return T, Fr, pv


_TR = {}


def test_range_sample(rng, pv):
    key = pv['temp0']
    if key not in _TR:
        _TR[key] = {f['name']: [float(P(str(v)).subs(pv)) for v in f['test_range']] for f in M['fields']}
    return {k: rng.uniform(lo, hi) for k, (lo, hi) in _TR[key].items()}


def check_roundtrip():
    T, Fr, pv = contract_fns()
    rng = random.Random(5)
    w1 = {k: 0.0 for k in ('phi', 'q_c', 'rho_v', 'T_K')}
    for _ in range(20000):
        u = test_range_sample(rng, pv)
        u['pore_mask'] = 1.0
        b = Fr(T(u), 1.0)
        for k in w1:
            w1[k] = max(w1[k], abs(b[k] - u[k]) / abs(u[k]))
    # constrained states q_c = phi over the whole [0,1]
    w2 = {k: 0.0 for k in w1}
    for _ in range(5000):
        u = test_range_sample(rng, pv)
        u['phi'] = rng.uniform(0, 1); u['q_c'] = u['phi']; u['pore_mask'] = 1.0
        b = Fr(T(u), 1.0)
        for k in w2:
            w2[k] = max(w2[k], abs(b[k] - u[k]))
    # second forward conversion, 0 <= pore_mask <= 1, arbitrary states (also off the relation and off the ranges)
    w3 = 0.0
    w3a = [0.0, 0.0]
    bnd = [0.0, 0.0, 0.0]
    for _ in range(20000):
        pm = rng.choice([rng.uniform(0, 1), 10 ** rng.uniform(-12, 0), 0.0, 1.0])
        u = test_range_sample(rng, pv)
        u['phi'] = rng.uniform(-0.2, 1.2); u['q_c'] = rng.uniform(-0.2, 1.2); u['pore_mask'] = pm
        c1 = T(u)
        c2 = T(dict(Fr(c1, pm), pore_mask=pm))
        w3 = max(w3, max(abs(c2[k] - c1[k]) / max(abs(c1[k]), 1e-300) if c1[k] else abs(c2[k]) for k in c1))
        w3a[0] = max(w3a[0], max(abs(c2[k] - c1[k]) for k in ('ice_fraction', 'gas_fraction')))
        if pm >= 1e-6:
            w3a[1] = max(w3a[1], max(abs(c2[k] - c1[k]) / max(abs(c1[k]), 1e-300) if c1[k] else abs(c2[k]) for k in c1))
        sg = min(max(pm, 0), 1)
        bnd[0] = min(bnd[0], c1['ice_fraction'], c1['gas_fraction'])
        bnd[1] = max(bnd[1], c1['ice_fraction'] + c1['gas_fraction'] - sg)
        bnd[2] = max(bnd[2], c1['ice_fraction'] - sg)
    # states from from_contract must lie in [0, S_g] for q_c and [0,1] for phi, for any data
    qb = [0.0, 0.0]
    fin = True
    for _ in range(5000):
        pm = rng.choice([0.0, 1.0, rng.uniform(0, 1)])
        c = {'ice_fraction': rng.uniform(-0.5, 1.5), 'gas_fraction': rng.uniform(-0.5, 1.5),
             'T': rng.uniform(-80, 0), 'rho_v': rng.uniform(0, 1e-3)}
        b = Fr(c, pm)
        sg = min(max(pm, 0), 1)
        qb[0] = min(qb[0], b['q_c'], b['phi'])
        qb[1] = max(qb[1], b['q_c'] - sg, b['phi'] - 1)
        fin &= all(math.isfinite(v) for v in b.values())
    # raw maps finite at pore_mask = 0 (without grain_value)
    d = dict(pv); d.update({'ice_fraction': 0.0, 'gas_fraction': 0.0, 'T': -40.0, 'rho_v': 1e-5, 'pore_mask': 0.0})
    raw0 = {k: float(P(e).subs(d)) for k, e in M['from_contract'].items()}
    tr0 = T({'phi': 0.5, 'q_c': 0.3, 'rho_v': 1e-5, 'T_K': 233.15, 'pore_mask': 0.0})
    # gridded data: gas = pore_mask - ice gives phi = ice/S_g (S180 map)
    gm = 0.0
    for _ in range(2000):
        pm = rng.uniform(1e-3, 1); I = rng.uniform(0, pm)
        b = Fr({'ice_fraction': I, 'gas_fraction': pm - I, 'T': -40.0, 'rho_v': 1e-5}, pm)
        gm = max(gm, abs(b['phi'] - I / pm), abs(b['q_c'] - I))
    print('pore_mask = 1, test ranges: max relative round-trip error', {k: f'{v:.1e}' for k, v in w1.items()})
    print('pore_mask = 1, q_c = phi in [0,1]: max abs error', {k: f'{v:.1e}' for k, v in w2.items()})
    print('second forward conversion, pore_mask in [0,1] (incl. 1e-12..1, 0): max relative change of outputs', f'{w3:.1e}',
          '; max absolute change of the fractions', f'{w3a[0]:.1e}', '; max relative change for pore_mask >= 1e-6', f'{w3a[1]:.1e}')
    print('outputs: min(ice, gas) =', bnd[0], '; max(ice + gas - S_g) =', f'{bnd[1]:.1e}', '; max(ice - S_g) =', f'{bnd[2]:.1e}')
    print('from_contract of arbitrary data: min(q_c, phi) =', qb[0], '; max(q_c - S_g, phi - 1) =', qb[1], '; finite:', fin)
    print('raw maps at pore_mask = 0:', raw0, '; to_contract at pore_mask = 0:', tr0)
    print('gridded data with gas = pore_mask - ice: max |phi - ice/S_g|, |q_c - ice| =', f'{gm:.1e}')


def check_test_ranges():
    """outputs in [0,1] with ice + gas <= 1 over the test ranges, ranges away from the kinks."""
    T, Fr, pv = contract_fns()
    rng = random.Random(7)
    lo, hi, s = 1, 0, 0
    for temp0 in (-80.0, -1.0):
        pv2 = param_values(M, temp0)
        for _ in range(5000):
            u = test_range_sample(rng, pv2)
            u['pore_mask'] = rng.choice([1.0, rng.uniform(0, 1)])
            c = T(u)
            lo = min(lo, c['ice_fraction'], c['gas_fraction'])
            hi = max(hi, c['ice_fraction'], c['gas_fraction'])
            s = max(s, c['ice_fraction'] + c['gas_fraction'])
    rng_ = {f['name']: [float(P(str(v)).subs(param_values(M))) for v in f['test_range']] for f in M['fields']}
    b = {f['name']: f.get('bounds') for f in M['fields']}
    print('over the test ranges: min fraction', lo, 'max fraction', hi, 'max(ice+gas)', s)
    print('test ranges at -40 C:', rng_, '; bounds:', b)


def check_all():
    for f in [check_schema, check_names, check_sources, check_units, check_s180_identity, check_s200_forms,
              check_rates, check_qc_relation, check_roundtrip, check_test_ranges]:
        print('==', f.__name__)
        f()


if __name__ == '__main__':
    if len(sys.argv) > 1:
        globals()[sys.argv[1]]()
    else:
        check_all()
