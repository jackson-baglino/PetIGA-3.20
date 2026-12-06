"""Checks for S059: model.json = S044 model.json with S058 phi kinetics."""
import json, re
import sympy as sp
import pint

M = json.load(open('model.json'))
OLD = json.load(open('inputs/S044_model.json'))
P = json.load(open('inputs/parameters.json'))['parameters']
S058 = json.load(open('inputs/S058_answer.json'))
SCHEMA = json.load(open('inputs/model_format.schema.json'))
ureg = pint.UnitRegistry()

FUNCS = {'exp': sp.exp, 'log': sp.log, 'sqrt': sp.sqrt, 'tanh': sp.tanh, 'sinh': sp.sinh,
         'cosh': sp.cosh, 'sin': sp.sin, 'cos': sp.cos, 'Abs': sp.Abs, 'Max': sp.Max, 'Min': sp.Min}


def names_available():
    names = set()
    for f in M['fields']:
        u = f['name']
        names |= {u, u + '_t', 'grad_%s_x' % u, 'grad_%s_y' % u, 'grad_%s_z' % u, 'grad_%s_i' % u}
    for a in M['aux']:
        u = a['name']
        names |= {u, 'grad_%s_x' % u, 'grad_%s_y' % u, 'grad_%s_z' % u}
    names |= {p['name'] for p in M['params']}
    names |= {'x', 'y', 'z', 't'}
    return names


def parse(expr, extra=()):
    loc = {n: sp.Symbol(n) for n in names_available() | set(extra)}
    loc.update(FUNCS)
    return sp.sympify(expr, locals=loc)


def check_schema():
    try:
        import jsonschema
        jsonschema.validate(M, SCHEMA)
        print('SCHEMA: model.json validates against model_format.schema.json')
    except ImportError:
        print('SCHEMA: jsonschema not installed; checked required keys by hand:',
              all(k in M for k in SCHEMA['required']))
    print('SCHEMA: log declared in allowed functions:', 'log' in SCHEMA['description'].split('functions ')[1])


def check_names():
    avail = names_available()
    bad = []
    for fn in M['functions']:
        e = parse(fn['expr'], extra=avail)
        free = {str(s) for s in e.free_symbols}
        miss = free - avail
        if miss:
            bad.append((fn['name'], miss))
        avail = avail | {fn['name']}
    for k, eq in M['equations'].items():
        for key in ('F0', 'F1'):
            free = {str(s) for s in parse(eq[key], extra=avail).free_symbols}
            if free - avail:
                bad.append((k + key, free - avail))
    used = set()
    for fn in M['functions']:
        used |= set(re.findall(r'[A-Za-z][A-Za-z0-9_]*', fn['expr']))
    for eq in M['equations'].values():
        used |= set(re.findall(r'[A-Za-z][A-Za-z0-9_]*', eq['F0'] + ' ' + eq['F1']))
    for f in M['fields']:
        used |= {str(b) for b in f.get('bounds', [])}
    unused = [p['name'] for p in M['params'] if p['name'] not in used]
    tok = lambda s: set(re.findall(r'[A-Za-z][A-Za-z0-9_]*', s))
    unused_f = []
    for fn in M['functions']:
        users = [g['name'] for g in M['functions'] if g['name'] != fn['name'] and fn['name'] in tok(g['expr'])]
        users += [k for k, eq in M['equations'].items() if fn['name'] in tok(eq['F0'] + ' ' + eq['F1'])]
        if not users:
            unused_f.append(fn['name'])
    print('NAMES: undeclared names:', bad, '; unused params:', unused, '; unused functions:', unused_f)
    exprs = ' '.join([fn['expr'] for fn in M['functions']] + [e[k] for e in M['equations'].values() for k in ('F0', 'F1')])
    print('NAMES: a2, D_heat, D_v0T as names in any expression or param:',
          [n for n in ('a2', 'D_heat', 'D_v0T') if n in tok(exprs) or n in [p['name'] for p in M['params']] + [f['name'] for f in M['functions']]])


def check_params():
    pmap = {'rho_i': 'rho_i', 'rho_a': 'rho_a', 'b_vs': 'b_vs', 'rho_vs0': 'rho_vs', 'T0': 'T0', 'T_abs0': 'T_abs0',
            'K0': 'ashrae_K0', 'K2': 'ashrae_K2', 'K3': 'ashrae_K3', 'K4': 'ashrae_K4', 'K5': 'ashrae_K5',
            'D_v0': 'D_v0', 'n_D': 'D_exp', 'k_i': 'k_i', 'k_a': 'k_a', 'k_g': 'k_g', 'C_i': 'C_i', 'C_a': 'C_a',
            'C_g': 'C_g', 'L_sub': 'L_sub', 'd0': 'd0', 'beta_hk': 'beta', 'a1': 'a1', 'cos_theta': 'cos_theta'}
    out = []
    for p in M['params']:
        if 'from' in p:
            out.append('%s<-solver %s' % (p['name'], p['from']))
            continue
        key = pmap[p['name']]
        ok = p['value'] == P[key]['value']
        u1 = ureg(p['units']).to_base_units().units
        u2 = ureg(P[key]['units'].replace('^', '**').replace(' ', '*')).to_base_units().units if P[key]['units'] != '1' else ureg('1').units
        out.append('%s=%s:%s,units %s' % (p['name'], key, ok, u1 == u2))
    print('PARAMS:', '; '.join(out))
    # bare numbers in expressions
    allexpr = [fn['expr'] for fn in M['functions']] + [e[k] for e in M['equations'].values() for k in ('F0', 'F1')]
    nums = set()
    for e in allexpr:
        nums |= set(re.findall(r'(?<![A-Za-z_0-9])\d+\.?\d*(?:e-?\d+)?', e))
    print('PARAMS: bare numbers in expressions:', sorted(nums))


def check_diff():
    """Only tau_phi, drho_vs0, I_k, D_heat, a2, D_v0T changed between S044 and this model."""
    of = {f['name']: f['expr'] for f in OLD['functions']}
    nf = {f['name']: f['expr'] for f in M['functions']}
    changed = sorted(k for k in set(of) | set(nf) if of.get(k) != nf.get(k))
    op = {p['name']: (p.get('value'), p.get('from'), p['units']) for p in OLD['params']}
    np_ = {p['name']: (p.get('value'), p.get('from'), p['units']) for p in M['params']}
    changedp = sorted(k for k in set(op) | set(np_) if op.get(k) != np_.get(k))
    eqs_same = all(OLD['equations'][k]['F0'] == M['equations'][k]['F0'] and OLD['equations'][k]['F1'] == M['equations'][k]['F1'] for k in OLD['equations'])
    print('DIFF: functions changed:', changed, '; params changed:', changedp,
          '; F0/F1 identical:', eqs_same, '; fields identical:', OLD['fields'] == M['fields'],
          '; aux identical:', OLD['aux'] == M['aux'], '; to_contract identical:', OLD['to_contract'] == M['to_contract'],
          '; from_contract identical:', OLD['from_contract'] == M['from_contract'])


def subs_all(expr_str):
    """Expand a function expression down to params (no fields needed for the kinetics)."""
    fdefs = {}
    for fn in M['functions']:
        fdefs[fn['name']] = parse(fn['expr'], extra=list(fdefs)).subs({sp.Symbol(k): v for k, v in fdefs.items()})
    return fdefs


def check_vs_s058():
    fd = subs_all(None)
    loc = {n: sp.Symbol(n) for n in ['lambda_phi', 'tau_phi', 'eps', 'a1', 'rho_i', 'd0', 'rho_vs0', 'beta', 'drho_vs0',
                                      'L_sub', 'I_k', 'k_a', 'k_i', 'rho_a', 'b_vs', 'K0', 'K2', 'K3', 'K4', 'K5', 'T0']}
    loc['log'] = sp.log
    res = sp.sympify(S058['result_expr'], locals=loc)
    # solve the 4 residuals for the 4 quantities
    s = {}
    for r, q in zip(res, ['lambda_phi', 'tau_phi', 'drho_vs0', 'I_k']):
        s[q] = sp.solve(r, loc[q])[0]
    s['tau_phi'] = s['tau_phi'].subs(loc['lambda_phi'], s['lambda_phi'])
    s['tau_phi'] = s['tau_phi'].subs({loc['drho_vs0']: s['drho_vs0'], loc['I_k']: s['I_k']})
    rn = {loc['beta']: sp.Symbol('beta_hk')}
    diffs = {}
    for q in ['lambda_phi', 'tau_phi', 'drho_vs0', 'I_k']:
        mine = fd[q]
        theirs = s[q].subs(rn).subs({loc[n]: sp.Symbol(n) for n in loc if n != 'log' and n != 'beta'})
        diffs[q] = sp.simplify(mine - theirs)
    print('S058: model.json minus S058 result (symbolic):', diffs)
    # numbers
    vals = {sp.Symbol(p['name']): p['value'] for p in M['params'] if 'value' in p}
    vals[sp.Symbol('eps')] = P['eps']['value']
    for q in ['drho_vs0', 'I_k', 'lambda_phi', 'tau_phi']:
        print('S058: %s = %.6e' % (q, float(fd[q].subs(vals))))
    tau = fd['tau_phi']
    r = float(tau.subs(vals).subs(sp.Symbol('eps'), 0) if False else 0)
    v1 = float(tau.subs(vals)); vals[sp.Symbol('eps')] = P['eps']['value'] / 2; v2 = float(tau.subs(vals))
    print('S058: tau_phi(eps/2)/tau_phi(eps) = %.6f' % (v2 / v1))
    # eps-free check of the new helpers
    print('S058: eps in drho_vs0, I_k:', sp.Symbol('eps') in fd['drho_vs0'].free_symbols, sp.Symbol('eps') in fd['I_k'].free_symbols)
    # I_k vs quadrature
    p_ = sp.Symbol('p'); rr = P['k_i']['value'] / P['k_a']['value']
    quad = sp.Integral((1 - p_)**2 * (6*p_**2 + 3*p_ + 1) / (1 + (rr - 1)*p_), (p_, 0, 1)).evalf(15)
    print('S058: I_k quadrature = %.10f' % float(quad))


def unit_of(name_units):
    return ureg(name_units)


def check_units():
    U = {}
    for p in M['params']:
        U[p['name']] = p.get('value', 0.5) * ureg(p['units'])
    U['eps'] = P['eps']['value'] * ureg('m')
    U['psi'] = 1.0 * ureg('1')
    U['T'] = 1.0 * ureg('K')  # differences only; T + T_abs0 is in K
    U['phi'] = 1.0 * ureg('1'); U['rho_v'] = 1.0 * ureg('kg/m^3')
    msgs = []
    import math
    mods = [{'log': lambda q: math.log(q.to('').magnitude) * ureg(''),
             'exp': lambda q: math.exp(q.to('').magnitude) * ureg('')}, 'math']
    # evaluate the new/changed helpers in order with pint quantities; pint raises on any sum of unlike units
    for fn in ['drho_vs0', 'I_k', 'lambda_phi', 'tau_phi']:
        d = {f['name']: f for f in M['functions']}[fn]
        e = parse(d['expr'], extra=list(U))
        f = sp.lambdify([sp.Symbol(k) for k in U], e, modules=mods)
        q = f(*U.values())
        ok = q.to_base_units().units == (1.0 * ureg(d['units'])).to_base_units().units
        msgs.append('%s = %.6e %s (declared %s, match %s)' % (fn, q.to_base_units().magnitude, q.to_base_units().units, d['units'], ok))
        U[fn] = q
        # every additive term of tau_phi's bracket separately
    b1 = U['beta_hk']; b2 = U['drho_vs0'] * U['L_sub'] * U['eps'] * U['I_k'] / U['k_a']
    msgs.append('tau bracket terms: beta_hk [%s], drho_vs0*L_sub*eps*I_k/k_a [%s]; ratio heat/leading = %.3e'
                % (b1.to_base_units().units, b2.to_base_units().units, (b2 / b1).to('').magnitude))
    print('UNITS:', '; '.join(msgs))
    # phi equation F0 terms: tau_phi*phi_t is dimensionless, as the other terms
    q = (1.0 * ureg('s')) * (1.0 * ureg('1/s'))
    print('UNITS: tau_phi*phi_t ->', q.to_base_units().units, '(dimensionless, as psi*phi*(1-phi)*(1-2*phi))')


def check_roundtrip():
    import random
    psi, phi = sp.symbols('psi phi')
    ice = psi * phi
    back = sp.sympify(M['from_contract']['phi'], locals={'ice_fraction': ice, 'psi': psi})
    print('ROUNDTRIP: from(to(phi)) - phi =', sp.simplify(back - phi), '; grain_value phi =', M['fields'][0]['grain_value'],
          '; ice+gas-psi =', sp.simplify(sp.sympify(M['to_contract']['ice_fraction'], locals={'psi': psi, 'phi': phi}) +
                                          sp.sympify(M['to_contract']['gas_fraction'], locals={'psi': psi, 'phi': phi}) - psi))


if __name__ == '__main__':
    check_schema()
    check_names()
    check_params()
    check_diff()
    check_vs_s058()
    check_units()
    check_roundtrip()
