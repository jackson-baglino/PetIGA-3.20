"""Checks of model.json (S028). One function per checked step."""
import json, re, math, keyword
import numpy as np
import sympy as sp
import pint

M = json.load(open('model.json'))
P = json.load(open('inputs/parameters.json'))['parameters']
SCHEMA = json.load(open('inputs/model_format.schema.json'))
ureg = pint.UnitRegistry()
X, Y, Z, t = sp.symbols('x y z t')
COMP = ['x', 'y', 'z']
FIELDS = [f['name'] for f in M['fields']]
AUX = [a['name'] for a in M['aux']]
PARAMS = {p['name']: p for p in M['params']}
FUNCS = M['functions']


def all_exprs():
    out = []
    for f in FUNCS:
        out.append(('function ' + f['name'], f['expr']))
    for k, e in M['equations'].items():
        out.append((k + '.F0', e['F0']))
        out.append((k + '.F1', e['F1']))
    for k, e in M['to_contract'].items():
        out.append(('to_contract.' + k, e))
    for k, e in M['from_contract'].items():
        out.append(('from_contract.' + k, e))
    for f in M['fields']:
        for key in ('test_range', 'bounds'):
            for e in f.get(key, []):
                if isinstance(e, str):
                    out.append((f['name'] + '.' + key, e))
        if 'grain_value' in f:
            out.append((f['name'] + '.grain_value', str(f['grain_value'])))
    return out


def check_schema():
    try:
        import jsonschema
        jsonschema.validate(M, SCHEMA)
        print('SCHEMA: model.json validates against model_format.schema.json')
    except ImportError:
        print('SCHEMA: jsonschema not installed; manual structural check instead')
    probs = []
    pr = SCHEMA['properties']
    probs += ['missing ' + k for k in SCHEMA['required'] if k not in M]
    probs += ['extra top key ' + k for k in M if k not in pr]
    namepat = re.compile(SCHEMA['$defs']['name']['pattern'])
    if not re.match(pr['name']['pattern'], M['name']):
        probs.append('model name')
    for sec, req in (('fields', pr['fields']['items']), ('aux', pr['aux']['items']),
                     ('params', pr['params']['items']), ('functions', pr['functions']['items'])):
        for it in M[sec]:
            probs += ['%s %s missing %s' % (sec, it.get('name'), k) for k in req['required'] if k not in it]
            probs += ['%s %s extra %s' % (sec, it.get('name'), k) for k in it if k not in req['properties']]
            if not namepat.match(it['name']):
                probs.append('bad name ' + it['name'])
    enum = pr['params']['items']['properties']['from']['enum']
    for p in M['params']:
        if ('value' in p) == ('from' in p):
            probs.append('param %s needs exactly one of value/from' % p['name'])
        if 'from' in p and p['from'] not in enum:
            probs.append('param %s from not in enum' % p['name'])
    if set(M['equations']) != set(FIELDS):
        probs.append('equations keys != fields')
    for k, e in M['equations'].items():
        probs += ['eq %s extra %s' % (k, kk) for kk in e if kk not in ('F0', 'F1', 'F1x', 'F1y', 'F1z', 'description')]
    if set(M['to_contract']) != {'ice_fraction', 'gas_fraction', 'T', 'rho_v'}:
        probs.append('to_contract keys')
    if set(M['from_contract']) != set(FIELDS):
        probs.append('from_contract keys != fields')
    if 'psi' not in AUX:
        probs.append('no psi aux')
    print('SCHEMA (manual): problems found:', probs)


def check_names():
    declared = FIELDS + AUX + list(PARAMS) + [f['name'] for f in FUNCS]
    bad = [n for n in declared if n in sp.__dict__ or keyword.iskeyword(n) or n in dir(__builtins__)]
    dup = sorted({n for n in declared if declared.count(n) > 1})
    print('NAMES: %d declared; reserved/keyword clashes: %s; duplicates: %s' % (len(declared), bad, dup))
    print('NAMES: function named cos_theta present:', any(f['name'] == 'cos_theta' for f in FUNCS),
          '; cos_theta is param with value', PARAMS['cos_theta'].get('value'), PARAMS['cos_theta']['units'])
    txt = json.dumps({k: M[k] for k in ('equations', 'functions', 'to_contract', 'from_contract')})
    print('NAMES: "pi" token in expressions:', bool(re.search(r'\bpi\b', txt)), '; "180" in expressions:', '180' in txt)
    # every name used in an expression is declared or a generated name
    gen = set()
    for n in FIELDS:
        gen |= {n + '_t'} | {'grad_%s_%s' % (n, c) for c in COMP + ['i']}
    for n in AUX:
        gen |= {'grad_%s_%s' % (n, c) for c in COMP + ['i']}
    contract = {'ice_fraction', 'gas_fraction'}
    allowed_fn = {'exp', 'log', 'sqrt', 'tanh', 'sinh', 'cosh', 'sin', 'cos', 'Abs', 'Max', 'Min'}
    undeclared = set()
    for where, e in all_exprs():
        for tok in re.findall(r'[A-Za-z_][A-Za-z0-9_]*', e):
            if tok not in set(declared) | gen | contract | allowed_fn | {'x', 'y', 'z', 't'}:
                undeclared.add((where, tok))
    print('NAMES: undeclared tokens:', sorted(undeclared))


def check_literals():
    pat = re.compile(r'(?<![A-Za-z_0-9.])(\d+\.\d*|\.\d+|\d+[eE][-+]?\d+)')
    found = [(w, m) for w, e in all_exprs() for m in pat.findall(e)]
    ints = sorted({m for w, e in all_exprs() for m in re.findall(r'(?<![A-Za-z_0-9.])\d+(?![.\deE])', e)})
    print('LITERALS: bare non-integer literals in expressions:', found)
    print('LITERALS: bare integers used:', ints)
    nums = [(f['name'], k, e) for f in M['fields'] for k in ('test_range',) for e in f[k]]
    print('LITERALS: test_range entries (all numbers):', nums, all(isinstance(e, (int, float)) for _, _, e in nums))


def check_params():
    keymap = {p['name']: re.search(r'\[parameters.json (\w+)\]', p.get('description', '')) for p in M['params']}
    rows, ok = [], True
    for p in M['params']:
        if 'from' in p:
            rows.append('%s<-solver %s' % (p['name'], p['from']))
            continue
        key = keymap[p['name']].group(1)
        same = p['value'] == P[key]['value']
        ok &= same
        rows.append('%s=%r (%s %s)' % (p['name'], p['value'], key, 'equal' if same else 'DIFFERENT'))
    print('PARAMS: all values equal parameters.json:', ok)
    print('PARAMS:', '; '.join(rows))
    print('PARAMS: eps is', PARAMS['eps'])


# ---------- symbolic model in the derivations' functional form ----------
psiF, phiF, TF, rvF = [sp.Function(n) for n in ('psi', 'phi', 'T', 'rho_v')]
DvF, rvsF = sp.Function('D_v'), sp.Function('rho_vs')
FLD = {'phi': phiF(X, Y, Z, t), 'T': TF(X, Y, Z, t), 'rho_v': rvF(X, Y, Z, t)}
PSI = psiF(X, Y, Z)


def model_locals(keep_functions=('D_v', 'rho_vs'), keep_symbols=('lambda_phi', 'tau_phi')):
    loc = {n: sp.Symbol(n) for n in PARAMS}
    for n, f in FLD.items():
        loc[n] = f
        loc[n + '_t'] = sp.Derivative(f, t)
        for c, s in zip(COMP, (X, Y, Z)):
            loc['grad_%s_%s' % (n, c)] = sp.Derivative(f, s)
    loc['psi'] = PSI
    for c, s in zip(COMP, (X, Y, Z)):
        loc['grad_psi_%s' % c] = sp.Derivative(PSI, s)
    for f in FUNCS:
        n = f['name']
        if n == 'D_v' and 'D_v' in keep_functions:
            loc[n] = DvF(FLD['T'])
        elif n == 'rho_vs' and 'rho_vs' in keep_functions:
            loc[n] = rvsF(FLD['T'])
        elif n in keep_symbols:
            loc[n] = sp.Symbol(n)
        else:
            loc[n] = sp.sympify(f['expr'], locals=loc)
    return loc


def residual(field, loc):
    e = M['equations'][field]
    F0 = sp.sympify(e['F0'], locals=loc)
    div = 0
    for c, s in zip(COMP, (X, Y, Z)):
        comp = re.sub(r'grad_(\w+?)_i\b', r'grad_\1_%s' % c, e['F1'])
        div += sp.diff(sp.sympify(comp, locals=loc), s)
    return F0 - div


def deriv_expr(step):
    s = json.load(open('inputs/%s_answer.json' % step))['result_expr']
    loc = {'psi': psiF, 'phi': phiF, 'T': TF, 'rho_v': rvF, 'D_v': DvF, 'rho_vs': rvsF}
    return sp.sympify(s, locals=loc)


def check_eq_phi():
    d = sp.simplify((residual('phi', model_locals()) - deriv_expr('S015')).doit())
    print('EQ phi: model residual - S015 result_expr =', d)


def check_eq_T():
    d = sp.simplify((residual('T', model_locals()) - deriv_expr('S016')).doit())
    print('EQ T: model residual - S016 result_expr =', d)


def check_eq_rho_v():
    d = sp.simplify((residual('rho_v', model_locals()) - deriv_expr('S014')).doit())
    print('EQ rho_v: model residual - S014 result_expr =', d)


def check_functions():
    loc = model_locals(keep_functions=(), keep_symbols=())
    s22 = json.load(open('inputs/S022_answer.json'))['result_expr']
    l2 = {'T': TF, 'rho_vs': sp.Function('rho_vs')}
    e22 = sp.sympify(s22, locals=l2)          # rho_vs(T) - law
    law22 = rvsF(FLD['T']) - e22
    print('FUNC rho_vs: model - S022 law =', sp.simplify(loc['rho_vs'] - law22))
    Tc = FLD['T']
    s = {k: sp.Symbol(k) for k in PARAMS}
    dv = s['D_v0'] * ((Tc + s['T_abs0']) / s['T_abs0']) ** s['n_D']
    print('FUNC D_v: model - S013 S12 =', sp.simplify(loc['D_v'] - dv))
    lam = s['a1'] * s['eps'] * s['rho_i'] / (s['d0'] * s['rho_vs0'])
    Dh = (s['k_i'] / s['C_i'] + s['k_a'] / s['C_a']) / 2
    tau = s['eps'] * lam * (s['beta_hk'] / s['a1'] + s['a2'] * s['eps'] * (1 / Dh + 1 / s['D_v0T']))
    print('FUNC lambda_phi, tau_phi, D_heat: model - S015 S11 =', sp.simplify(loc['lambda_phi'] - lam),
          sp.simplify(loc['tau_phi'] - tau), sp.simplify(loc['D_heat'] - Dh))
    p, f = sp.symbols('psi_s phi_s')
    C = loc['C_vol'].subs({PSI: p, FLD['phi']: f})
    k = loc['k_eff'].subs({PSI: p, FLD['phi']: f})
    Cs = p * f * s['C_i'] + p * (1 - f) * s['C_a'] + (1 - p) * s['C_g']
    ks = p * f * s['k_i'] + p * (1 - f) * s['k_a'] + (1 - p) * s['k_g']
    print('FUNC C_vol, k_eff: model - S016 S1/S2 =', sp.simplify(C - Cs), sp.simplify(k - ks))


def numeric_env(Tc=-20.0, eps=None):
    """Plain-float values of params (eps from parameters.json) and functions at T = Tc degC."""
    env = {p['name']: p['value'] for p in M['params'] if 'value' in p}
    env['eps'] = P['eps']['value'] if eps is None else eps
    env.update({'T': Tc, 'psi': 1.0, 'phi': 0.5, 'rho_v': P['rho_vs']['value'],
                'grad_psi_x': 0.0, 'grad_psi_y': 0.0, 'grad_psi_z': 0.0})
    for f in FUNCS:
        env[f['name']] = float(sp.sympify(f['expr'], locals={k: sp.Symbol(k) for k in env}).subs(
            {sp.Symbol(k): v for k, v in env.items()}).evalf())
    return env


def check_eps_values():
    env = numeric_env()
    print('EPS: eps = %.4e m: lambda_phi = %.4e, tau_phi = %.4e s, D_heat = %.4e m2/s (S015 S11 printed 4.5781e+09, 5.8604e+03, 7.7785e-06)'
          % (env['eps'], env['lambda_phi'], env['tau_phi'], env['D_heat']))
    print('EPS: D_v(-20 C) = %.9e vs parameters.json D_v %.9e; rho_vs(-20 C) = %.12e vs rho_vs %.12e'
          % (env['D_v'], P['D_v']['value'], env['rho_vs'], P['rho_vs']['value']))
    env2 = numeric_env(eps=2 * P['eps']['value'])
    print('EPS: at 2 eps: lambda_phi ratio %.6f, tau_phi ratio %.6f' % (env2['lambda_phi'] / env['lambda_phi'], env2['tau_phi'] / env['tau_phi']))


def check_units():
    U = lambda s: ureg.Quantity(1.0, s) if s != '1' else 1.0
    q = {}
    for p in M['params']:
        mag = p.get('value', P['eps']['value'] if p['name'] == 'eps' else 1.0)
        q[p['name']] = mag * U(p['units']) if p['units'] != '1' else float(mag)
    q['psi'] = 0.7
    for c in COMP:
        q['grad_psi_' + c] = 1e5 * ureg('1/m')
    vals = {'phi': 0.4, 'T': -20.0, 'rho_v': 8e-4}
    funits = {'phi': '1', 'T': 'K', 'rho_v': 'kg/m^3'}   # T as a temperature difference from 0 C (S022 A3)
    for n in FIELDS:
        q[n] = vals[n] * U(funits[n]) if funits[n] != '1' else vals[n]
        q[n + '_t'] = 1e-3 * (U(funits[n]) if funits[n] != '1' else 1.0) / ureg.s
        for c in COMP:
            q['grad_%s_%s' % (n, c)] = 1e3 * (U(funits[n]) if funits[n] != '1' else 1.0) / ureg.m
    mods = [{'exp': np.exp, 'sqrt': np.sqrt}, 'numpy']
    syms = lambda keys: [sp.Symbol(k) for k in keys]

    def ev(expr):
        e = sp.sympify(expr, locals={k: sp.Symbol(k) for k in q})
        keys = sorted(str(s) for s in e.free_symbols)
        return sp.lambdify(syms(keys), e, modules=mods)(*[q[k] for k in keys])

    def units(v):
        return str(ureg.Quantity(v).to_base_units().units) if hasattr(v, 'units') else 'dimensionless'

    for f in FUNCS:
        q[f['name']] = ev(f['expr'])
        want = f['units']
        got = q[f['name']]
        ok = (ureg.Quantity(got).to(want) is not None) if want != '1' else (not hasattr(got, 'units') or ureg.Quantity(got).dimensionless)
        print('UNITS function %-14s declared %-10s computed %s ok=%s' % (f['name'], want, units(got), ok))
    target = {'phi': ('1', 'm'), 'T': ('J/(m^3*s)', 'W/m^2'), 'rho_v': ('kg/(m^3*s)', 'kg/(m^2*s)')}
    for n, e in M['equations'].items():
        terms = sp.Add.make_args(sp.sympify(e['F0'], locals={k: sp.Symbol(k) for k in q}))
        res = []
        for term in terms:
            v = ev(str(term))
            ok = ureg.Quantity(v).dimensionless if target[n][0] == '1' else ureg.Quantity(v).check(ureg(target[n][0]).dimensionality)
            res.append(ok)
        f1 = ev(e['F1'].replace('_i', '_x'))
        ok1 = ureg.Quantity(f1).check(ureg(target[n][1]).dimensionality)
        ok1d = ureg.Quantity(f1 / ureg.m).check(ureg(target[n][0]).dimensionality) if target[n][0] != '1' else ureg.Quantity(f1 / ureg.m).dimensionless
        print('UNITS eq %-5s: %d F0 terms in %s: %s; F1 in %s: %s; div F1 in F0 units: %s'
              % (n, len(terms), target[n][0], res, target[n][1], ok1, ok1d))


def _eval(expr, env):
    e = sp.sympify(expr, locals={k: sp.Symbol(k) for k in env})
    return float(e.subs({sp.Symbol(k): v for k, v in env.items()}))


def check_contract():
    fv = {f['name']: f for f in M['fields']}
    base = {'T': -20.0, 'rho_v': P['rho_vs']['value']}
    worst_rt, finite = 0.0, True
    rows = []
    for psi in [0.0, 1e-12, 1e-6, 1e-3, 1.0]:
        for share in [0.0, 0.5, 1.0]:
            c = dict(base, ice_fraction=share * psi, gas_fraction=(1 - share) * psi, psi=psi)
            fields = {}
            for n, e in M['from_contract'].items():
                if psi == 0.0 and 'grain_value' in fv[n]:
                    fields[n] = _eval(str(fv[n]['grain_value']), c)
                else:
                    fields[n] = _eval(e, c)
            env = dict(fields, psi=psi)
            back = {k: _eval(e, env) for k, e in M['to_contract'].items()}
            finite &= all(math.isfinite(v) for v in list(fields.values()) + list(back.values()))
            if psi > 0:
                err = max(abs(back[k] - c[k]) for k in back)
                worst_rt = max(worst_rt, err)
            rows.append('psi=%g s=%g phi=%g ice+gas-psi=%.1e' % (psi, share, fields['phi'], back['ice_fraction'] + back['gas_fraction'] - psi))
    print('CONTRACT: all from/to maps finite at psi in {0,1e-12,1e-6,1e-3,1} x share {0,0.5,1}:', finite)
    print('CONTRACT: round trip contract->fields->contract max error where psi>0: %.2e' % worst_rt)
    print('CONTRACT:', '; '.join(rows))
    # fields -> contract -> fields
    w = 0.0
    for psi in [1e-12, 1e-6, 1e-3, 0.3, 1.0]:
        for phi in [0.0, 0.25, 0.5, 1.0]:
            env = dict(base, phi=phi, psi=psi)
            c = {k: _eval(e, env) for k, e in M['to_contract'].items()}
            c['psi'] = psi
            back = _eval(M['from_contract']['phi'], c)
            w = max(w, abs(back - phi))
    print('CONTRACT: round trip fields->contract->fields max |phi error| where psi>0: %.2e' % w)
    p, f = sp.symbols('psi phi')
    tc = M['to_contract']
    s = sp.simplify(sp.sympify(tc['ice_fraction'], locals={'psi': p, 'phi': f}) + sp.sympify(tc['gas_fraction'], locals={'psi': p, 'phi': f}) - p)
    print('CONTRACT: ice_fraction + gas_fraction - psi =', s, '; grain_value of phi =', fv['phi'].get('grain_value'))


def check_test_range():
    env = numeric_env(Tc=0.0)
    T0, Ta = P['T0']['value'], P['T_abs0']['value']
    print('RANGE: 2(T0 - T_abs0) = %r degC; model T test_range %s' % (2 * (T0 - Ta), M['fields'][1]['test_range']))
    print('RANGE: rho_vs(0 C) from the model function = %r; model rho_v test_range %s' % (env['rho_vs'], M['fields'][2]['test_range']))
    lo = numeric_env(Tc=-40.0)
    print('RANGE: on T in [-40,0]: rho_vs in [%.4e, %.4e], D_v in [%.4e, %.4e], T+T_abs0 min %.2f K'
          % (lo['rho_vs'], env['rho_vs'], lo['D_v'], env['D_v'], -40 + Ta))
    print('RANGE: phi test_range', M['fields'][0]['test_range'], 'bounds', M['fields'][0].get('bounds'))


if __name__ == '__main__':
    for fn in [check_schema, check_names, check_literals, check_params, check_functions, check_eq_phi,
               check_eq_T, check_eq_rho_v, check_eps_values, check_units, check_contract, check_test_range]:
        print('---', fn.__name__)
        fn()
