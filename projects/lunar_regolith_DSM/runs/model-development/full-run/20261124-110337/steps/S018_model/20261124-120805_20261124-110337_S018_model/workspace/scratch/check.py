import json, re, itertools
import numpy as np
import sympy as sp

M = json.load(open('model.json'))
P = json.load(open('inputs/parameters.json'))['parameters']
SCHEMA = json.load(open('inputs/model_format.schema.json'))
ANS = {k: json.load(open(f'inputs/{k}_answer.json')) for k in ['S013', 'S014', 'S015', 'S016']}

x, y, z, t = sp.symbols('x y z t')
FIELDS = [f['name'] for f in M['fields']]
PARAMS = {p['name']: p for p in M['params']}
FUNCS = [f['name'] for f in M['functions']]
ALLOWED_FUN = {'exp': sp.exp, 'log': sp.log, 'sqrt': sp.sqrt, 'tanh': sp.tanh, 'sinh': sp.sinh,
               'cosh': sp.cosh, 'sin': sp.sin, 'cos': sp.cos, 'Abs': sp.Abs, 'Max': sp.Max, 'Min': sp.Min}


def declared_names():
    n = set(FIELDS) | {f + '_t' for f in FIELDS} | set(PARAMS) | set(FUNCS) | {'x', 'y', 'z', 't', 'psi'}
    for u in FIELDS + ['psi']:
        n |= {f'grad_{u}_{c}' for c in 'xyz'}
    return n


def parse(s, extra=None):
    loc = {k: sp.Symbol(k) for k in declared_names() | (extra or set())}
    loc.update(ALLOWED_FUN)
    return sp.sympify(s, locals=loc)


def check_schema():
    try:
        import jsonschema
        jsonschema.validate(M, SCHEMA)
        print('schema: model.json validates against model_format.schema.json')
    except ImportError:
        print('schema: jsonschema not installed; manual check of required keys:',
              all(k in M for k in SCHEMA['required']), [('test_range' in f) for f in M['fields']])


def check_names():
    names = declared_names()
    bad = []
    order_ok = True
    known = set(FIELDS) | {f + '_t' for f in FIELDS} | set(PARAMS) | {'x', 'y', 'z', 't', 'psi'}
    for u in FIELDS + ['psi']:
        known |= {f'grad_{u}_{c}' for c in 'xyz'}
    for f in M['functions']:
        fs = {str(s) for s in parse(f['expr']).free_symbols}
        if not fs <= known:
            order_ok = False; bad.append((f['name'], fs - known))
        known.add(f['name'])
    exprs = []
    for k, e in M['equations'].items():
        exprs.append(e['F0'])
        exprs.append(e['F1'].replace('_i', '_x'))
    exprs += list(M['to_contract'].values())
    for e in exprs:
        fs = {str(s) for s in parse(e).free_symbols}
        if not fs <= names:
            bad.append((e, fs - names))
    # bare numbers
    nums = set()
    allexpr = exprs + [f['expr'] for f in M['functions']] + list(M['from_contract'].values())
    for f in M['fields']:
        allexpr += [str(v) for v in f['test_range']] + [str(v) for v in f.get('bounds', [])]
    for e in allexpr:
        nums |= set(re.findall(r'(?<![A-Za-z_0-9])\d+\.?\d*(?:e-?\d+)?', e))
    print('names: undeclared =', bad, '; functions in order:', order_ok, '; bare numbers =', sorted(nums))


def check_params():
    mapping = {'rho_i': 'rho_i', 'rho_a': 'rho_a', 'k_i': 'k_i', 'k_a': 'k_a', 'k_g': 'k_g', 'C_i': 'C_i',
               'C_a': 'C_a', 'C_g': 'C_g', 'L_sub': 'L_sub', 'T_abs0': 'T_abs0', 'T0': 'T0', 'p_atm': 'p_atm',
               'b_vs': 'b_vs', 'ashrae_K0': 'ashrae_K0', 'ashrae_K1': 'ashrae_K1', 'ashrae_K2': 'ashrae_K2',
               'ashrae_K3': 'ashrae_K3', 'ashrae_K4': 'ashrae_K4', 'ashrae_K5': 'ashrae_K5', 'D_v0': 'D_v0',
               'D_exp': 'D_exp', 'D_v0T': 'D_v', 'rho_vs0': 'rho_vs', 'd0': 'd0', 'beta': 'beta', 'a1': 'a1',
               'a2': 'a2'}
    mism = [(m, PARAMS[m]['value'], P[p]['value']) for m, p in mapping.items() if PARAMS[m]['value'] != P[p]['value']]
    unmapped = [n for n, p in PARAMS.items() if n not in mapping and 'value' in p]
    print('params: values equal parameters.json:', not mism, mism, '; not from parameters.json:', unmapped,
          '; from solver:', [(n, p['from']) for n, p in PARAMS.items() if 'from' in p])


def numeric_env(T_C=-20.0):
    env = {n: p['value'] for n, p in PARAMS.items() if 'value' in p}
    env['eps'] = P['eps']['value']; env['temp0'] = -20.0
    env['T'] = T_C
    env['grad_psi_x'] = env['grad_psi_y'] = env['grad_psi_z'] = 0.0
    env['psi'] = 1.0; env['phi'] = 0.5
    vals = {}
    for f in M['functions']:
        e = parse(f['expr']).subs({sp.Symbol(k): v for k, v in {**env, **vals}.items()})
        vals[f['name']] = float(e)
    return env, vals


def check_functions():
    env, v = numeric_env(-20.0)
    print('functions at -20 C: rho_vs = %.10e (parameters.json %.10e, rel %.1e); D_v = %.10e (parameters.json %.10e, rel %.1e)'
          % (v['rho_vs'], P['rho_vs']['value'], v['rho_vs'] / P['rho_vs']['value'] - 1,
             v['D_v'], P['D_v']['value'], v['D_v'] / P['D_v']['value'] - 1))
    print('  lambda_phi = %.4e, tau_phi = %.4e s, D_heat = %.4e (S015 S11: 4.5781e+09, 5.8604e+03, 7.7785e-06)'
          % (v['lambda_phi'], v['tau_phi'], v['D_heat']))
    # S015 formulas symbolic
    a1, a2, eps, rho_i, d0, rho_vs0, beta, D_heat, D_v0T = sp.symbols('a1 a2 eps rho_i d0 rho_vs0 beta D_heat D_v0T')
    lam_m = parse(M['functions'][FUNCS.index('lambda_phi')]['expr'])
    tau_m = parse(M['functions'][FUNCS.index('tau_phi')]['expr']).subs(sp.Symbol('lambda_phi'), lam_m)
    lam_d = a1 * eps * rho_i / (d0 * rho_vs0)
    tau_d = eps * lam_d * (beta / a1 + a2 * eps * (1 / D_heat + 1 / D_v0T))
    print('  lambda_phi - S015 = %s ; tau_phi - S015 = %s' % (sp.simplify(lam_m - lam_d), sp.simplify(tau_m - tau_d)))
    vp = numeric_env(-19.0)[1]['rho_vs'] / v['rho_vs']; vm = numeric_env(-21.0)[1]['rho_vs'] / v['rho_vs']
    print('  rho_vs(T)/rho_vs0 over T test range [-21, -19] C: %.4f .. %.4f (rho_v test range 0.9 .. 1.1)' % (vm, vp))


def model_residuals():
    """Build F0 - div F1 for every field with fields as functions of (x,y,z,t), psi of (x,y,z).
    D_v, rho_vs, tau_phi, lambda_phi are kept as in the derivations (undefined functions / symbols)."""
    X = (x, y, z)
    Fn = {u: sp.Function(u)(x, y, z, t) for u in FIELDS}
    psi = sp.Function('psi')(x, y, z)
    Dv = sp.Function('D_v'); rvs = sp.Function('rho_vs')
    keep = {'D_v': Dv(Fn['T']), 'rho_vs': rvs(Fn['T']), 'tau_phi': sp.Symbol('tau_phi'),
            'lambda_phi': sp.Symbol('lambda_phi')}

    def sub(e, comp=None):
        e = parse(e)
        # functions, expanded in order except kept ones
        for f in reversed(M['functions']):
            if f['name'] in keep:
                e = e.subs(sp.Symbol(f['name']), keep[f['name']])
            else:
                e = e.subs(sp.Symbol(f['name']), parse(f['expr']))
        for f in M['functions']:
            if f['name'] in keep:
                e = e.subs(sp.Symbol(f['name']), keep[f['name']])
        rep = {}
        for u in FIELDS:
            rep[sp.Symbol(u + '_t')] = sp.Derivative(Fn[u], t)
            for c, xc in zip('xyz', X):
                rep[sp.Symbol(f'grad_{u}_{c}')] = sp.Derivative(Fn[u], xc)
            rep[sp.Symbol(u)] = Fn[u]
        for c, xc in zip('xyz', X):
            rep[sp.Symbol(f'grad_psi_{c}')] = sp.Derivative(psi, xc)
        rep[sp.Symbol('psi')] = psi
        return e.subs(rep)

    R = {}
    for u, eq in M['equations'].items():
        F0 = sub(eq['F0'])
        div = sum(sp.diff(sub(eq['F1'].replace('_i', '_' + c)), xc) for c, xc in zip('xyz', X))
        R[u] = F0 - div
    return R, Fn, psi


def deriv_expr(key):
    psi = sp.Function('psi'); loc = {'psi': psi, 'phi': sp.Function('phi'), 'T': sp.Function('T'),
                                     'rho_v': sp.Function('rho_v'), 'D_v': sp.Function('D_v'),
                                     'rho_vs': sp.Function('rho_vs')}
    for s in ['tau_phi', 'lambda_phi', 'rho_i', 'eps', 'cos_theta', 'C_i', 'C_a', 'C_g', 'k_i', 'k_a', 'k_g',
              'L_sub', 'T_abs0', 'T0']:
        loc[s] = sp.Symbol(s)
    return sp.sympify(ANS[key]['result_expr'], locals=loc)


def check_equations():
    R, Fn, psi = model_residuals()
    for u, key in [('rho_v', 'S014'), ('phi', 'S015'), ('T', 'S016')]:
        d = sp.simplify(sp.expand(R[u].doit() - deriv_expr(key).doit()))
        print(f'equation {u}: model residual - {key} result_expr = {d}')
    # S014 = S013 + d_t G
    G = (1 - psi * (1 - Fn['phi'])) * Fn['rho_v']
    d = sp.simplify(sp.expand(R['rho_v'].doit() - deriv_expr('S013').doit() - sp.diff(G, t)))
    print('  water: model - (S013 + d_t G) =', d)


def check_units():
    import pint
    ureg = pint.UnitRegistry(); Q = ureg.Quantity
    q = {}
    for n, p in PARAMS.items():
        q[n] = Q(p.get('value', 1.0) if 'value' in p else 1.0, p['units'])
    q['eps'] = Q(P['eps']['value'], 'm'); q['temp0'] = Q(-20.0, 'K')  # dimension only (degC differences = K)
    q['T'] = Q(253.15 - 273.15, 'K')  # T as a temperature-dimension quantity for dimensional analysis
    q['phi'] = Q(0.5, ''); q['rho_v'] = Q(8.5e-4, 'kg/m^3'); q['psi'] = Q(0.7, '')
    for u, un in [('phi', ''), ('T', 'K'), ('rho_v', 'kg/m^3')]:
        q[u + '_t'] = Q(1e-3, un) / ureg.s
        for c in 'xyz':
            q[f'grad_{u}_{c}'] = Q(1e3, un) / ureg.m
    for c in 'xyz':
        q[f'grad_psi_{c}'] = Q(1e5, '1/m')
    funs = {'exp': lambda a: np.exp(a.to('').magnitude), 'log': lambda a: np.log(a.to('').magnitude),
            'sqrt': lambda a: a ** 0.5}

    def ev(e):
        e = parse(e)
        syms = sorted(e.free_symbols, key=str)
        f = sp.lambdify(syms, e, modules=[funs, 'math'])
        return f(*[q[str(s)] for s in syms])

    ok = True
    for f in M['functions']:
        val = ev(f['expr'])
        val = val if hasattr(val, 'units') else Q(val, '')
        good = val.dimensionality == Q(1, f['units']).dimensionality
        ok &= good
        q[f['name']] = val
        print(f'  function {f["name"]}: {val.units:~} vs declared {f["units"]}: {good}')
    target = {'phi': '', 'T': 'J/(m^3*s)', 'rho_v': 'kg/(m^3*s)'}
    for u, eq in M['equations'].items():
        terms = sp.Add.make_args(parse(eq['F0']))
        us = []
        for term in terms:
            v = ev(str(term)); v = v if hasattr(v, 'units') else Q(v, '')
            us.append(v.dimensionality == Q(1, target[u]).dimensionality)
        f1 = ev(eq['F1'].replace('_i', '_x')); f1 = f1 if hasattr(f1, 'units') else Q(f1, '')
        divu = (f1 / ureg.m).dimensionality == Q(1, target[u]).dimensionality
        ok &= all(us) and divu
        print(f'  equation {u}: F0 terms in {target[u] or "1"}: {us}; F1 units {f1.to_base_units().units:~}, div F1 matches: {divu}')
    print('units: all consistent:', ok)


def check_contract():
    tc = {k: parse(v) for k, v in M['to_contract'].items()}
    psi, phi = sp.Symbol('psi'), sp.Symbol('phi')
    print('contract: ice + gas - psi =', sp.simplify(tc['ice_fraction'] + tc['gas_fraction'] - psi))
    rng = {f['name']: f['test_range'] for f in M['fields']}
    lo, hi = [float(v) for v in rng['phi']]
    g = np.linspace(0, 1, 201); gp = np.linspace(lo, hi, 201)
    PS, PH = np.meshgrid(g, gp)
    fi = sp.lambdify((psi, phi), tc['ice_fraction'])(PS, PH)
    fg = sp.lambdify((psi, phi), tc['gas_fraction'])(PS, PH)
    print('  over psi in [0,1], phi in test_range [%g, %g]: ice in [%.3g, %.3g], gas in [%.3g, %.3g]; T, rho_v do not enter the fractions: %s'
          % (lo, hi, fi.min(), fi.max(), fg.min(), fg.max(),
             not ({sp.Symbol('T'), sp.Symbol('rho_v')} & (tc['ice_fraction'].free_symbols | tc['gas_fraction'].free_symbols))))
    # symbolic bound: on the box, bilinear -> extremes at corners
    corners = [(a, b, float(tc['ice_fraction'].subs({psi: a, phi: b})), float(tc['gas_fraction'].subs({psi: a, phi: b})))
               for a in (0, 1) for b in (lo, hi)]
    print('  corner values (psi, phi, ice, gas):', corners)
    # round trip
    ice, gas = sp.symbols('ice_fraction gas_fraction')
    fc = {k: sp.sympify(v, locals={'ice_fraction': ice, 'gas_fraction': gas, 'T': sp.Symbol('T'), 'rho_v': sp.Symbol('rho_v')})
          for k, v in M['from_contract'].items()}
    back = fc['phi'].subs({ice: tc['ice_fraction'], gas: tc['gas_fraction']})
    print('  round trip phi -> contract -> phi: simplify(back - phi) =', sp.simplify(back - phi), '(psi > 0); at psi = 0:',
          back.subs(psi, 0))


def check_ranges():
    env, v = numeric_env()
    rng = {}
    for f in M['fields']:
        rng[f['name']] = [float(parse(str(a)).subs({sp.Symbol(k): val for k, val in env.items()})) for a in f['test_range']]
    print('test ranges (numeric):', rng)
    # positivity of C_vol, k_eff on test box
    Cmin = min(float(parse('psi*phi*C_i + psi*(1 - phi)*C_a + (1 - psi)*C_g').subs({**{sp.Symbol(k): val for k, val in env.items() if k not in ('psi', 'phi')}, sp.Symbol('psi'): a, sp.Symbol('phi'): b}))
               for a in (0, 1) for b in rng['phi'])
    print('  min C_vol on box = %.1f J/m^3/K (>0); p_vs/p_atm at -19 C = %.2e (denominator p_atm - p_vs > 0)'
          % (Cmin, numeric_env(-19.0)[1]['p_vs'] / PARAMS['p_atm']['value']))


if __name__ == '__main__':
    for fn in [check_schema, check_names, check_params, check_functions, check_equations, check_units,
               check_contract, check_ranges]:
        print('---', fn.__name__)
        fn()
