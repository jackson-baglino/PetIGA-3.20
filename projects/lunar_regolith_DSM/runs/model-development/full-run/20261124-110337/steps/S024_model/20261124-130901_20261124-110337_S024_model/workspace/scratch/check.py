"""Checks of model.json (S024). One function per checked step."""
import json
import re
import itertools
import numpy as np
import sympy as sp
import pint

M = json.load(open('model.json'))
P = json.load(open('inputs/parameters.json'))['parameters']
SCHEMA = json.load(open('inputs/model_format.schema.json'))
SOLVER_PARAMS = {'temp0', 'phase_lo', 'phase_hi', 'eps'}
FIELDS = [f['name'] for f in M['fields']]
AUX = [a['name'] for a in M['aux']]
PARAMS = {p['name']: p for p in M['params']}
FUNCS = M['functions']
ALLOWED_FUNCS = {'exp': sp.exp, 'log': sp.log, 'sqrt': sp.sqrt, 'tanh': sp.tanh, 'sinh': sp.sinh,
                 'cosh': sp.cosh, 'sin': sp.sin, 'cos': sp.cos, 'Abs': sp.Abs, 'Max': sp.Max, 'Min': sp.Min}
X3 = ['x', 'y', 'z']


def base_names():
    names = []
    for f in FIELDS + AUX:
        names += [f] + ['grad_%s_%s' % (f, c) for c in X3]
    names += [f + '_t' for f in FIELDS]
    names += list(PARAMS) + ['x', 'y', 'z', 't']
    return names


def parse(expr, extra=()):
    loc = {n: sp.Symbol(n) for n in list(base_names()) + list(extra)}
    loc.update(ALLOWED_FUNCS)
    return sp.sympify(expr, locals=loc)


def func_table():
    """functions in order, each substituted to base names"""
    tab = {}
    for fn in FUNCS:
        e = parse(fn['expr'], extra=tab.keys())
        e = e.subs({sp.Symbol(k): v for k, v in tab.items()})
        tab[fn['name']] = e
    return tab


def expand_vec(F1, comp):
    """schema rule: in a vector string every grad_<name>_i stands for component i"""
    return re.sub(r'\b(grad_[A-Za-z0-9_]+?)_i\b', r'\1_' + comp, F1)


def full(expr, keep=()):
    """substitute the helper functions, except those in keep (left as plain symbols)"""
    tab = func_table()
    e = parse(expr, extra=tab.keys())
    return e.subs({sp.Symbol(k): v for k, v in tab.items() if k not in keep})


OPAQUE = ('rho_vs', 'D_v', 'tau_phi', 'lambda_phi')


# ---------------------------------------------------------------------------
def check_schema():
    """hand-written validation of the schema's rules (jsonschema is not installed)"""
    errs = []
    props = SCHEMA['properties']
    for k in SCHEMA['required']:
        if k not in M:
            errs.append('missing ' + k)
    for k in M:
        if k not in props:
            errs.append('extra top-level key ' + k)
    if not re.fullmatch(props['name']['pattern'], M['name']):
        errs.append('model name')
    namepat = SCHEMA['$defs']['name']['pattern']
    sub = lambda sec: props[sec]['items']['properties']
    for sec in ('fields', 'aux', 'params', 'functions'):
        req = props[sec]['items']['required']
        for it in M[sec]:
            for k in req:
                if k not in it:
                    errs.append('%s %s missing %s' % (sec, it.get('name'), k))
            for k in it:
                if k not in sub(sec):
                    errs.append('%s %s extra key %s' % (sec, it.get('name'), k))
            if not re.fullmatch(namepat, it['name']):
                errs.append('bad name ' + it['name'])
    for p in M['params']:
        if ('value' in p) == ('from' in p):
            errs.append('param oneOf ' + p['name'])
        if 'from' in p and p['from'] not in sub('params')['from']['enum']:
            errs.append('param from ' + p['name'])
    for f in M['fields']:
        for key in ('test_range', 'bounds'):
            if key in f and len(f[key]) != 2:
                errs.append('%s %s length' % (f['name'], key))
    for fname, eq in M['equations'].items():
        if fname not in FIELDS or 'F0' not in eq:
            errs.append('equation ' + fname)
        for k in eq:
            if k not in ('F0', 'F1', 'F1x', 'F1y', 'F1z', 'description'):
                errs.append('equation key ' + k)
    if set(M['equations']) != set(FIELDS):
        errs.append('one equation per field')
    if set(M['to_contract']) != set(props['to_contract']['required']):
        errs.append('to_contract keys')
    if set(M['from_contract']) != set(FIELDS):
        errs.append('from_contract keys')
    if 'psi' not in AUX:
        errs.append('aux psi')
    allstr = [f['expr'] for f in FUNCS] + [e[k] for e in M['equations'].values() for k in ('F0', 'F1')] \
        + list(M['to_contract'].values()) + list(M['from_contract'].values())
    if any(not (1 <= len(s) <= 6000) for s in allstr):
        errs.append('expr length')
    print('SCHEMA (hand-written rules): errors =', errs, '; fields =', FIELDS, '; T, rho_v present:',
          {'T', 'rho_v'} <= set(FIELDS))


def check_test_ranges():
    out = []
    for f in M['fields']:
        for e in f['test_range']:
            ok = (isinstance(e, (int, float)) and not isinstance(e, bool)) or (isinstance(e, str) and e in SOLVER_PARAMS)
            out.append((f['name'], e, ok))
    print('TEST_RANGE entries (field, value, plain number or solver param):')
    for o in out:
        print('  ', o)
    print('ALL OK:', all(o[2] for o in out))


def check_range_values():
    """recompute the numeric entries independently, with the original ASHRAE law, at extra precision"""
    import mpmath as mp
    mp.mp.dps = 40
    g = lambda k: mp.mpf(repr(P[k]['value']))
    T0, Ta = g('T0'), g('T_abs0')
    temp0 = mp.mpf(-20)
    Tlo = 2 * (T0 - Ta)
    TK = Ta + 0
    Kc = [g('ashrae_K%d' % i) for i in range(6)]
    pvs = mp.e ** (Kc[0] / TK + Kc[1] + Kc[2] * TK + Kc[3] * TK ** 2 + Kc[4] * TK ** 3 + Kc[5] * mp.log(TK))
    rho = g('rho_a') * g('b_vs') * pvs / (g('p_atm') - pvs)
    # S022 form at 0 degC
    X = (TK / T0) ** Kc[5] * mp.e ** (Kc[0] * (1 / TK - 1 / T0) + Kc[2] * (TK - T0) + Kc[3] * (TK ** 2 - T0 ** 2) + Kc[4] * (TK ** 3 - T0 ** 3))
    rho22 = g('rho_a') * g('b_vs') * g('rho_vs') * X / (g('rho_a') * g('b_vs') + g('rho_vs') * (1 - X))
    tr = {f['name']: f['test_range'] for f in M['fields']}
    print('T_lo: 2(T0 - T_abs0) = %s ; 2*temp0 = %s ; model.json %r' % (mp.nstr(Tlo, 20), mp.nstr(2 * temp0, 20), tr['T'][0]))
    print('rho_v_hi: ASHRAE(0 degC) = %s ; S022 form = %s ; model.json %r' % (mp.nstr(rho, 20), mp.nstr(rho22, 20), tr['rho_v'][1]))
    print('not narrowed: T_lo <= 2(T0-T_abs0)+1e-12:', tr['T'][0] <= Tlo + mp.mpf('1e-12'),
          '; rho_v_hi >= ASHRAE*(1-1e-15):', mp.mpf(repr(tr['rho_v'][1])) >= rho * (1 - mp.mpf('1e-15')),
          '; rel diff rho_v_hi vs ASHRAE = %s' % mp.nstr((mp.mpf(repr(tr['rho_v'][1])) - rho) / rho, 3))
    print('phi range', tr['phi'], '; T range', tr['T'], '; rho_v range', tr['rho_v'])


def check_fractions():
    ice = parse(M['to_contract']['ice_fraction'])
    gas = parse(M['to_contract']['gas_fraction'])
    ps, ph = sp.Symbol('psi'), sp.Symbol('phi')
    lo, hi = M['fields'][0]['test_range']
    fi = sp.lambdify((ps, ph), ice)
    fg = sp.lambdify((ps, ph), gas)
    g = np.linspace(0, 1, 201)
    PS, PH = np.meshgrid(g, np.linspace(lo, hi, 201))
    I, G = fi(PS, PH), fg(PS, PH)
    print('FRACTIONS over psi in [0,1], phi in [%s,%s]: ice in [%.3e, %.3e], gas in [%.3e, %.3e], grain in [%.3e, %.3e]'
          % (lo, hi, I.min(), I.max(), G.min(), G.max(), (1 - PS).min(), (1 - PS).max()))
    print('  max |ice+gas-psi| = %.1e ; symbolic ice+gas-psi = %s' % (np.abs(I + G - PS).max(), sp.simplify(ice + gas - ps)))


def check_roundtrip():
    ps, ph, T, rv = sp.symbols('psi phi T rho_v')
    tc = {k: parse(v) for k, v in M['to_contract'].items()}
    ice, gas = sp.symbols('ice_fraction gas_fraction')
    loc = {'ice_fraction': ice, 'gas_fraction': gas, 'T': T, 'rho_v': rv, 'psi': ps}
    fc = {k: sp.sympify(v, locals=loc) for k, v in M['from_contract'].items()}
    sub = {ice: tc['ice_fraction'], gas: tc['gas_fraction'], T: tc['T'], rv: tc['rho_v']}
    sym = {k: sp.simplify(fc[k].subs(sub) - sp.Symbol(k)) for k in fc}
    rng = np.random.default_rng(0)
    trs = {f['name']: [float(e) for e in f['test_range']] for f in M['fields']}
    n = 20000
    st = {k: rng.uniform(*trs[k], n) for k in ('phi', 'T', 'rho_v')}
    psv = rng.uniform(1e-6, 1, n)
    err = 0.0
    for k in fc:
        fk = sp.lambdify((ice, gas, T, rv, ps), fc[k] + 0 * ice, 'numpy')
        back = fk(psv * st['phi'], psv * (1 - st['phi']), st['T'], st['rho_v'], psv)
        err = max(err, float(np.max(np.abs(back - st[k]) / np.maximum(1.0, np.abs(st[k])))))
    print('ROUND TRIP: symbolic field_back - field =', sym, '; numeric max rel err (20000 states, psi in (0,1]) = %.1e' % err)
    with np.errstate(all='ignore'):
        f0 = sp.lambdify((ice, gas), fc['phi'], 'numpy')(np.float64(0), np.float64(0))
    print('  at psi = 0 (ice = gas = 0) phi_back =', f0, '(0/0: undefined in the grain)')


def check_params():
    mapping = {'rho_i': 'rho_i', 'k_i': 'k_i', 'k_a': 'k_a', 'k_g': 'k_g', 'C_i': 'C_i', 'C_a': 'C_a', 'C_g': 'C_g',
               'L_sub': 'L_sub', 'T_abs0': 'T_abs0', 'T0': 'T0', 'rho_a': 'rho_a', 'b_vs': 'b_vs', 'rho_vs0': 'rho_vs',
               'K0': 'ashrae_K0', 'K2': 'ashrae_K2', 'K3': 'ashrae_K3', 'K4': 'ashrae_K4', 'K5': 'ashrae_K5',
               'D_v0': 'D_v0', 'n_D': 'D_exp', 'D_v0T': 'D_v', 'd0': 'd0', 'beta_hk': 'beta', 'a1': 'a1', 'a2': 'a2'}
    ureg = pint.UnitRegistry()
    bad = []
    for n, p in PARAMS.items():
        if 'from' in p:
            continue
        if n == 'cos_theta':
            th = P['theta']['value']
            print('  cos_theta = %r ; cos(theta=%s deg) = %.1e' % (p['value'], th, np.cos(np.deg2rad(th))))
            continue
        k = mapping[n]
        same_val = p['value'] == P[k]['value']
        pu = ureg.Quantity(1, p['units'])
        ju = ureg.Quantity(1, P[k]['units'].replace(' ', '*').replace('^', '**'))
        same_u = pu.dimensionality == ju.dimensionality and abs(pu.to(ju.units).magnitude - 1) < 1e-12
        if not (same_val and same_u):
            bad.append((n, k, same_val, same_u))
    froms = {n: p['from'] for n, p in PARAMS.items() if 'from' in p}
    # bare numbers in expressions
    exprs = [f['expr'] for f in FUNCS] + [e[k] for e in M['equations'].values() for k in ('F0', 'F1')] \
        + list(M['to_contract'].values()) + list(M['from_contract'].values())
    nums = sorted({tok for ex in exprs for tok in re.findall(r'(?<![A-Za-z_0-9])\d+(?:\.\d+)?(?:e-?\d+)?', ex)})
    print('PARAMS: mismatches with parameters.json (value or units):', bad, '; from solver:', froms)
    print('  bare numbers in expressions:', nums)


RESERVED = set(dir(sp)) | {'lambda', 'gamma', 'beta', 'E', 'I', 'N', 'O', 'S', 'Q', 'pi', 'zeta', 'C', 'Abs'}


def check_names():
    names = FIELDS + AUX + list(PARAMS) + [f['name'] for f in FUNCS]
    clash = [n for n in names if n in RESERVED]
    under = [n for n in names if n.startswith('_')]
    # every name in every expression is declared
    tab_names = [f['name'] for f in FUNCS]
    undeclared = set()
    known = set(base_names()) | set(tab_names) | set(ALLOWED_FUNCS)
    exprs = [f['expr'] for f in FUNCS] + [expand_vec(e[k], c) for e in M['equations'].values() for k in ('F0', 'F1') for c in X3] \
        + list(M['to_contract'].values())
    for ex in exprs:
        for tok in re.findall(r'[A-Za-z][A-Za-z0-9_]*', ex):
            if tok not in known and not re.fullmatch(r'e\d+', tok):
                undeclared.add(tok)
    print('NAMES: reserved clashes', clash, '; leading underscore', under, '; undeclared tokens', sorted(undeclared))
    eps_dep = [f['name'] for f in FUNCS if 'eps' in str(full(f['expr']).free_symbols)]
    print('  eps-dependent named quantities:', eps_dep)


# ---------- equations against the derivations ----------
x, y, z, t = sp.symbols('x y z t')
phiF, TF, rvF = [sp.Function(n)(x, y, z, t) for n in ('phi', 'T', 'rho_v')]
psiF = sp.Function('psi')(x, y, z)


def to_functions(e):
    """replace base names by functions of x,y,z,t; opaque rho_vs and D_v become functions of T"""
    sub = {sp.Symbol('rho_vs'): sp.Function('rho_vs')(TF), sp.Symbol('D_v'): sp.Function('D_v')(TF)}
    for n, F in (('phi', phiF), ('T', TF), ('rho_v', rvF), ('psi', psiF)):
        sub[sp.Symbol(n)] = F
        for c, X in zip(X3, (x, y, z)):
            sub[sp.Symbol('grad_%s_%s' % (n, c))] = sp.diff(F, X)
        if n != 'psi':
            sub[sp.Symbol(n + '_t')] = sp.diff(F, t)
    return e.subs(sub)


def model_residual(field, keep=OPAQUE):
    eq = M['equations'][field]
    F0 = to_functions(full(eq['F0'], keep))
    div = sum(sp.diff(to_functions(full(expand_vec(eq['F1'], c), keep)), X) for c, X in zip(X3, (x, y, z)))
    return F0 - div


def deriv_residual(name):
    s = json.load(open('inputs/%s_answer.json' % name))['result_expr']
    loc = {k: sp.Symbol(k) for k in PARAMS}
    loc.update({'phi': sp.Function('phi'), 'T': sp.Function('T'), 'rho_v': sp.Function('rho_v'),
                'psi': sp.Function('psi'), 'x': x, 'y': y, 'z': z, 't': t, 'Derivative': sp.Derivative,
                'rho_vs': sp.Function('rho_vs'), 'D_v': sp.Function('D_v'),
                'tau_phi': sp.Symbol('tau_phi'), 'lambda_phi': sp.Symbol('lambda_phi')})
    return sp.sympify(s, locals=loc).doit()


def deriv_funcs():
    tab = func_table()
    Dv = lambda Targ: to_functions(tab['D_v']).subs(TF, Targ)
    rvs = lambda Targ: to_functions(tab['rho_vs']).subs(TF, Targ)
    return Dv, rvs, tab


def check_eq_rho_v():
    d = sp.expand(model_residual('rho_v') - deriv_residual('S014'))
    print('EQ rho_v: model residual - S014 result =', d)
    tab = func_table()
    s13 = sp.sympify('D_v0*((T + T_abs0)/T_abs0)**n_D', locals={**{k: sp.Symbol(k) for k in PARAMS}, 'T': sp.Symbol('T')})
    print('  D_v helper - S013 S12 law =', sp.simplify(tab['D_v'] - s13))


def check_eq_T():
    d = sp.expand(model_residual('T') - deriv_residual('S016'))
    print('EQ T: model residual - S016 result =', d)


def check_eq_phi():
    tab = func_table()
    d = sp.expand(model_residual('phi') - deriv_residual('S015'))
    print('EQ phi: model residual - S015 result (rho_vs, tau_phi, lambda_phi as named) =', d)
    # S015 S11 formulas for lambda and tau
    lam_s = sp.sympify('a1*eps*rho_i/(d0*rho_vs0)', locals={k: sp.Symbol(k) for k in PARAMS})
    kk = {k: sp.Symbol(k) for k in PARAMS}
    Dh = (kk['k_i'] / kk['C_i'] + kk['k_a'] / kk['C_a']) / 2
    tau_s = kk['eps'] * lam_s * (kk['beta_hk'] / kk['a1'] + kk['a2'] * kk['eps'] * (1 / Dh + 1 / kk['D_v0T']))
    print('  lambda_phi - S015 S11 =', sp.simplify(tab['lambda_phi'] - lam_s), '; tau_phi - S015 S11 =', sp.simplify(tab['tau_phi'] - tau_s))
    num = {sp.Symbol(k): (p['value'] if 'value' in p else 8.584e-07) for k, p in PARAMS.items()}
    print('  at parameters.json eps: lambda_phi = %.4e, tau_phi = %.4e s' % (float(tab['lambda_phi'].subs(num)), float(tab['tau_phi'].subs(num))))


def check_rho_vs():
    Dv, rvs, tab = deriv_funcs()
    R = json.load(open('inputs/S022_answer.json'))['result_expr']
    loc = {k: sp.Symbol(k) for k in PARAMS}
    loc.update({'T': sp.Function('T'), 'rho_vs': sp.Function('rho_vs'), 'x': x, 'y': y, 'z': z, 't': t})
    e = sp.sympify(R, locals=loc)
    e = e.subs(sp.Function('rho_vs')(TF), rvs(TF))
    print('RHO_VS: S022 residual with model rho_vs, symbolic =', sp.simplify(e))
    num = {sp.Symbol(k): p['value'] for k, p in PARAMS.items() if 'value' in p}
    vals = [float(e.subs(TF, Tc).subs(num)) for Tc in (-40, -20, 0)]
    print('RHO_VS: S022 residual with model rho_vs at T = -40, -20, 0 degC:', vals)
    print('  rho_vs(-20) = %.10e vs parameters.json rho_vs %.10e' % (float(rvs(TF).subs(TF, -20).subs(num)), P['rho_vs']['value']))
    print('  D_v(-20) = %.10e vs parameters.json D_v %.10e' % (float(Dv(TF).subs(TF, -20).subs(num)), P['D_v']['value']))


def check_reduction():
    out = {}
    for f in FIELDS:
        R1 = model_residual(f).subs(psiF, 1).doit()
        out[f] = R1
    print('REDUCTION psi=1:')
    for f, r in out.items():
        print('  ', f, ':', sp.factor_terms(sp.expand(r)))


def check_conservation():
    """F0 of T and rho_v is the time derivative of a density"""
    tab = func_table()
    H = to_functions(full('C_vol*(T + T_abs0 - T0) - L_sub*rho_i*psi*phi'))
    W = to_functions(full('psi*rho_i*phi + rho_v'))
    F0T = to_functions(full(M['equations']['T']['F0']))
    F0w = to_functions(full(M['equations']['rho_v']['F0']))
    print('CONSERVATION: F0_T - d_t H =', sp.simplify(F0T - sp.diff(H, t)), '; F0_rho_v - d_t W_r =', sp.simplify(F0w - sp.diff(W, t)))


# ---------- units ----------
def check_units():
    u = pint.UnitRegistry()
    q = {}
    for n, p in PARAMS.items():
        q[n] = u.Quantity(1.0, p['units'])
    fu = {'phi': '1', 'T': 'delta_degC', 'rho_v': 'kg/m^3', 'psi': '1'}
    for n, un in fu.items():
        q[n] = u.Quantity(1.0, un)
        for c in X3:
            q['grad_%s_%s' % (n, c)] = u.Quantity(1.0, un) / u.m
        if n != 'psi':
            q[n + '_t'] = u.Quantity(1.0, un) / u.s
    fns = {'exp': lambda a: (np.exp(a.to('').magnitude) * u.dimensionless),
           'sqrt': lambda a: a ** 0.5}
    report = []

    def ev(expr):
        return eval(expr.replace('^', '**'), {**fns}, q)

    for fn in FUNCS:
        val = ev(fn['expr'])
        want = u.Quantity(1.0, fn['units'])
        ok = val.dimensionality == want.dimensionality
        q[fn['name']] = val
        report.append(('fn ' + fn['name'], str(val.units), ok))
    targets = {'phi': ('1', '1*m'), 'T': ('J/(m^3*s)', 'W/m^2'), 'rho_v': ('kg/(m^3*s)', 'kg/(m^2*s)')}
    for f, eq in M['equations'].items():
        F0u, F1u = targets[f]
        terms = sp.Add.make_args(sp.expand(parse(eq['F0'], extra=[g['name'] for g in FUNCS])))
        for tm in terms:
            val = ev(str(tm))
            report.append(('%s F0 term %s' % (f, tm), str(val.units), val.dimensionality == u.Quantity(1, F0u).dimensionality))
        val = ev(expand_vec(eq['F1'], 'x'))
        report.append(('%s F1' % f, str(val.units), val.dimensionality == u.Quantity(1, F1u).dimensionality))
    allok = all(r[2] for r in report)
    for r in report:
        print('  ', r)
    print('UNITS all consistent:', allok)


if __name__ == '__main__':
    import sys
    fs = sys.argv[1:] or ['check_schema', 'check_test_ranges', 'check_range_values', 'check_fractions',
                          'check_roundtrip', 'check_params', 'check_names', 'check_rho_vs', 'check_eq_rho_v',
                          'check_eq_T', 'check_eq_phi', 'check_conservation', 'check_reduction', 'check_units']
    for f in fs:
        print('==', f)
        try:
            globals()[f]()
        except Exception as e:
            print('FAILED', type(e).__name__, e)
