import json, re, math
import sympy as sp

new = json.load(open('model.json'))
old = json.load(open('inputs/S154_model.json'))
s142 = json.load(open('inputs/S142_model.json'))


def check_diff():
    diffs = []
    for k in set(new) | set(old):
        if k in ('params', 'description'):
            continue
        if new.get(k) != old.get(k):
            diffs.append(k)
    pn = {p['name']: p for p in new['params']}
    po = {p['name']: p for p in old['params']}
    pdiff = [n for n in set(pn) | set(po) if pn.get(n) != po.get(n)]
    order_same = [p['name'] for p in new['params']] == [p['name'] for p in old['params']]
    print('DIFF: top-level keys differing (besides params, description):', diffs,
          '; params differing:', pdiff, '; param order same:', order_same)


def check_eps_g():
    p = [q for q in new['params'] if q['name'] == 'eps_g'][0]
    kinds = [k for k in ('value', 'from', 'condition', 'resolution') if k in p]
    res = [q['name'] for q in new['params'] if 'resolution' in q]
    s152 = open('inputs/S152_answer.json').read()
    print('EPS_G: kinds', kinds, '; value', p['value'], '; source', p['source'],
          '; units', p['units'], '; resolution params', res,
          "; '1.7e-3' in S152:", '1.7e-3' in s152,
          "; '1.02' in S152:", '1.02\\\\times10^{-3}' in s152 or '1.02e-3' in s152)
    W = [q for q in new['params'] if q['name'] == 'W'][0]
    print('   W choice', W['resolution']['choice'], 'elements_per_length',
          W['resolution']['elements_per_length'], '-> mesh spacing h = h_m = 1.5e-7 m')


def check_bounds():
    pv = {q['name']: q.get('value') for q in new['params']}
    hi = pv['eps_q'] * pv['l_g'] / pv['L_s']
    lo = pv['eps_lo']
    g = pv['eps_g']
    gm = math.sqrt(lo * hi)
    print('BOUNDS: eps_lo = %.3e <= eps_g = %.2e <= eps_hi = %.4e: %s ; geometric mean %.4e -> %.1e ; margins %.2f, %.2f ; eps_g == eps_gc: %s'
          % (lo, g, hi, lo <= g <= hi, gm, float('%.1e' % gm), g / lo, hi / g, g == pv['eps_gc']))


def check_nograin():
    # J_g with pore_mask = 1 must vanish; equations identical to S154 so S154's S142 identity carries
    eps_g, D, gx, pm = sp.symbols('eps_g D_v grad_rho_v_x pore_mask')
    S_g = sp.Min(sp.Max(pm, 0), 1)
    Jg = -eps_g * (1 - S_g) * D * gx
    eq_same = new['equations'] == old['equations']
    fn_same = new['functions'] == old['functions']
    # compare with S142 equations at no grain: only names J_g* added
    diffs = []
    for f in ('phi', 'rho_v', 'T_K'):
        for i in range(3):
            a = new['equations'][f]['F1'][i]
            b = s142['equations'][f]['F1'][i]
            if a != b:
                ea = sp.sympify(a.replace('J_gx', '0').replace('J_gy', '0').replace('J_gz', '0'))
                eb = sp.sympify(b)
                diffs.append(sp.simplify(ea - eb))
        if new['equations'][f]['F0'] != s142['equations'][f]['F0']:
            diffs.append('F0 ' + f)
    print('NOGRAIN: J_g at pore_mask=1:', Jg.subs(pm, 1), '; equations identical to S154:', eq_same,
          '; functions identical to S154:', fn_same,
          '; F1 minus S142 with J_g=0:', diffs)


def check_units():
    import pint
    u = pint.UnitRegistry()
    eps_g = 0.0017 * u.dimensionless
    D = 1.1e-5 * u('m**2/s')
    grad = 1e-6 * u('kg/m**4')
    Jg = -eps_g * D * grad
    L = 2.83e6 * u('J/kg')
    kgrad = 1.0 * u('W/(m*K)') * 1e3 * u('K/m')
    print('UNITS: J_g', Jg.to_base_units().units, '; same as kg/(m^2 s):',
          Jg.dimensionality == u('kg/(m**2*s)').dimensionality,
          '; L_sub J_g vs k grad T:', (L * Jg).dimensionality == kgrad.dimensionality)


def check_struct():
    try:
        import jsonschema
        sch = json.load(open('inputs/model_format.schema.json'))
        jsonschema.validate(new, sch)
        js = 'valid'
    except ImportError:
        js = 'jsonschema not installed'
    names = set()
    for f in new['fields']:
        n = f['name']
        names |= {n, n + '_t', 'grad_%s_x' % n, 'grad_%s_y' % n, 'grad_%s_z' % n}
    for a in new['aux']:
        n = a['name']
        names |= {n, 'grad_%s_x' % n, 'grad_%s_y' % n, 'grad_%s_z' % n}
    names |= {p['name'] for p in new['params']} | {'x', 'y', 'z', 't', 'pi'}
    builtins = {'exp', 'log', 'sqrt', 'tanh', 'sinh', 'cosh', 'sin', 'cos', 'Abs', 'Max', 'Min'}
    undeclared = []
    exprs = []
    for fn in new['functions']:
        toks = set(re.findall(r'[A-Za-z][A-Za-z0-9_]*', fn['expr']))
        undeclared += [t for t in toks - names - builtins]
        exprs.append(fn['expr'])
        names.add(fn['name'])
    for e in new['equations'].values():
        exprs += [e['F0']] + e['F1']
    for e in exprs[len(new['functions']):]:
        undeclared += list(set(re.findall(r'[A-Za-z][A-Za-z0-9_]*', e)) - names - builtins)
    allx = ' '.join(exprs + list(new['to_contract'].values()) + list(new['from_contract'].values()))
    for p in new['params']:
        if 'resolution' in p:
            allx += ' ' + ' '.join(map(str, p['resolution']['bounds'])) + ' ' + str(p['resolution']['choice'])
    for f in new['fields']:
        allx += ' ' + ' '.join(map(str, f['test_range'] + f.get('bounds', [])))
    used = set(re.findall(r'[A-Za-z][A-Za-z0-9_]*', allx))
    unused = [p['name'] for p in new['params'] if p['name'] not in used]
    print('STRUCT:', js, '; undeclared', sorted(set(undeclared)), '; params not used in any expression', unused)


if __name__ == '__main__':
    check_diff()
    check_eps_g()
    check_bounds()
    check_nograin()
    check_units()
    check_struct()
