"""Checks for S023 model.json: schema, names, parameter values, strict units,
equality with the S014/S015/S016/S022 derivation results, fractions, ranges."""
import json, math
import sympy as sp
from sympy.parsing.sympy_parser import parse_expr
import pint

ureg = pint.UnitRegistry()
M = json.load(open('model.json'))
P = json.load(open('inputs/parameters.json'))['parameters']
FUNCS = {'exp': sp.exp, 'log': sp.log, 'sqrt': sp.sqrt, 'tanh': sp.tanh, 'sinh': sp.sinh,
         'cosh': sp.cosh, 'sin': sp.sin, 'cos': sp.cos, 'Abs': sp.Abs, 'Max': sp.Max, 'Min': sp.Min}
FIELDS = [f['name'] for f in M['fields']]
AUX = [a['name'] for a in M['aux']]


def U(s):
    # A3 (S022): T in degC counts as a difference from 0 degC in unit checks
    if s == 'degC':
        s = 'delta_degC'
    return ureg.parse_units(s if s != '1' else 'dimensionless')


def local(names):
    d = {n: sp.Symbol(n) for n in names}
    d.update(FUNCS)
    return d


# ---------- units of every name ----------
UN = {'x': U('m'), 'y': U('m'), 'z': U('m'), 't': U('s')}
for f in M['fields'] + M['aux']:
    u = U(f['units'])
    UN[f['name']] = u
    UN[f['name'] + '_t'] = u / ureg.s
    for c in 'xyz':
        UN['grad_%s_%s' % (f['name'], c)] = u / ureg.m
for p in M['params']:
    UN[p['name']] = U(p['units'])
for fn in M['functions']:
    UN[fn['name']] = U(fn['units'])
ALL = list(UN)


class UnitError(Exception):
    pass


def units(e, where):
    """Strict units: Add terms same units, exp/log/sin.. args dimensionless,
    symbolic exponents need dimensionless base and exponent."""
    if e.is_Number:
        return ureg.dimensionless
    if e.is_Symbol:
        return UN[str(e)]
    if e.is_Add:
        us = [units(a, where) for a in e.args]
        d0 = (1 * us[0]).dimensionality
        for a, u in zip(e.args, us):
            if (1 * u).dimensionality != d0:
                raise UnitError('%s: terms with different units: %s [%s] vs %s [%s]' % (where, e.args[0], us[0], a, u))
        return us[0]
    if e.is_Mul:
        u = ureg.dimensionless
        for a in e.args:
            u = u * units(a, where)
        return u
    if e.is_Pow:
        b, x = e.args
        ub = units(b, where)
        ux = units(x, where)
        if not (1 * ux).dimensionless:
            raise UnitError('%s: dimensional exponent in %s' % (where, e))
        if x.is_Number:
            return ub ** float(x)
        if not (1 * ub).dimensionless:
            raise UnitError('%s: dimensional base with symbolic exponent in %s' % (where, e))
        return ureg.dimensionless
    if isinstance(e, (sp.exp, sp.log, sp.sin, sp.cos, sp.tanh, sp.sinh, sp.cosh)):
        ua = units(e.args[0], where)
        if not (1 * ua).dimensionless:
            raise UnitError('%s: %s of a dimensional argument %s [%s]' % (where, e.func, e.args[0], ua))
        return ureg.dimensionless
    if isinstance(e, (sp.Max, sp.Min)):
        return units(sp.Add(*e.args), where)
    if isinstance(e, sp.Abs):
        return units(e.args[0], where)
    raise UnitError('%s: unknown node %s' % (where, e.func))


def same(u1, u2):
    return (1 * u1).to(u2).magnitude == 1.0 if (1 * u1).dimensionality == (1 * u2).dimensionality else False


def P_(s, extra=()):
    return parse_expr(s, local_dict=local(ALL + list(extra)))


def check_schema_names():
    import re
    ok = True
    names = FIELDS + AUX + [p['name'] for p in M['params']] + [f['name'] for f in M['functions']]
    bad = [n for n in names if not re.match(r'^[A-Za-z][A-Za-z0-9_]*$', n)]
    dup = sorted({n for n in names if names.count(n) > 1})
    clash = [n for n in names if n in dir(sp) and n not in ('beta',)]  # beta is a sympy function name
    # every expression uses only declared names
    undeclared = set()
    exprs = []
    for f in M['functions']:
        exprs.append(f['expr'])
    for k, eq in M['equations'].items():
        exprs.append(eq['F0'])
        exprs.append(eq['F1'].replace('_i', '_x'))
    for k, v in M['to_contract'].items():
        exprs.append(v)
    for e in exprs:
        ex = P_(e)
        undeclared |= {str(s) for s in ex.free_symbols} - set(ALL)
    try:
        import jsonschema
        jsonschema.validate(M, json.load(open('inputs/model_format.schema.json')))
        sch = 'valid'
    except ImportError:
        sch = 'jsonschema not installed'
    except Exception as ex:
        sch = 'INVALID: %s' % ex
    print('SCHEMA:', sch, '; bad names', bad, '; duplicates', dup, '; sympy-name clashes', clash,
          '; undeclared names', sorted(undeclared), '; unknowns', FIELDS, '; equations', list(M['equations']))


def check_params():
    vals = {}
    for k, v in P.items():
        vals.setdefault(v['value'], []).append(k)
    rows = []
    for p in M['params']:
        if 'from' in p:
            rows.append('%s from %s' % (p['name'], p['from']))
        else:
            src = vals.get(p['value'])
            rows.append('%s=%r <- %s' % (p['name'], p['value'], src if src else 'NOT IN parameters.json'))
    print('PARAMS:\n  ' + '\n  '.join(rows))


def check_units():
    out = []
    # functions: expression units = declared units
    for f in M['functions']:
        u = units(P_(f['expr']), 'function ' + f['name'])
        out.append('fn %s: %s (declared %s) %s' % (f['name'], u, f['units'], same(u, U(f['units']))))
    target = {'phi': U('1/s'), 'T': U('J/(m^3*s)'), 'rho_v': U('kg/(m^3*s)')}
    for k, eq in M['equations'].items():
        f0 = P_(eq['F0'])
        terms = sp.Add.make_args(sp.expand(f0, deep=False, mul=False))
        tu = [units(t, 'F0 ' + k) for t in sp.Add.make_args(f0)]
        u0 = units(f0, 'F0 ' + k)
        f1 = [P_(eq['F1'].replace('_i', '_' + c)) for c in 'xyz']
        u1 = units(f1[0], 'F1 ' + k)
        out.append('eq %s: F0 terms %s -> %s; F1 %s; F1/m %s; match target %s; F0 vs divF1 %s' % (
            k, sorted({str(x) for x in tu}), u0, u1, u1 / ureg.m,
            same(u0, target[k]) if k != 'phi' else same(u0, U('1')), same(u0, u1 / ureg.m)))
    print('UNITS:\n  ' + '\n  '.join(out))


def check_units_rhovs():
    """Strict units of the S022 form at every node; also show that the old form fails."""
    e = P_([f for f in M['functions'] if f['name'] == 'X_vs'][0]['expr'])
    arg = [a for a in sp.preorder_traversal(e) if isinstance(a, sp.exp)][0].args[0]
    ta = [str(units(t, 'exp arg')) for t in sp.Add.make_args(arg)]
    UN['K1'] = U('1')
    old = P_('exp(K0/T_K + K1 + K2*T_K + K3*T_K**2 + K4*T_K**3 + K5*log(T_K))')
    try:
        units(old, 'old ASHRAE form')
        msg = 'old form accepted (unexpected)'
    except UnitError as ex:
        msg = 'old form rejected: ' + str(ex)
    print('RHOVS UNITS: exp-argument terms', ta, '; power base T_K/T0', units(P_('T_K/T0'), 'b'),
          '; denominator terms', [str(units(t, 'd')) for t in sp.Add.make_args(P_('rho_a*b_vs + rho_vs0*(1 - X_vs)'))],
          ';', msg)


# ---------- symbolic comparison with the derivations ----------
x, y, z, t = sp.symbols('x y z t')


def to_functions(expr_str, fn_keep=('tau_phi', 'lambda_phi')):
    """model expression -> expression in phi(x,y,z,t), ... with derivatives; functions substituted
    in order except those in fn_keep."""
    F = {n: sp.Function(n)(x, y, z, t) for n in FIELDS}
    Pf = sp.Function('psi')(x, y, z)
    sub = {}
    for n in FIELDS:
        sub[sp.Symbol(n)] = F[n]
        sub[sp.Symbol(n + '_t')] = sp.diff(F[n], t)
        for c, X in zip('xyz', (x, y, z)):
            sub[sp.Symbol('grad_%s_%s' % (n, c))] = sp.diff(F[n], X)
    sub[sp.Symbol('psi')] = Pf
    for c, X in zip('xyz', (x, y, z)):
        sub[sp.Symbol('grad_psi_%s' % c)] = sp.diff(Pf, X)
    e = P_(expr_str)
    for f in reversed(M['functions']):
        if f['name'] not in fn_keep:
            e = e.subs(sp.Symbol(f['name']), P_(f['expr']))
    return e.subs(sub)


def residual(k):
    eq = M['equations'][k]
    F0 = to_functions(eq['F0'])
    F1 = [to_functions(eq['F1'].replace('_i', '_' + c)) for c in 'xyz']
    return F0 - sum(sp.diff(F1[i], X) for i, X in enumerate((x, y, z)))


def derivation(fname):
    a = json.load(open('inputs/' + fname))
    names = ALL + ['T_abs0', 'K1', 'L_sub', 'n_D']
    d = local(names)
    for n in FIELDS:
        d[n] = sp.Function(n)
    d['psi'] = sp.Function('psi')
    d['rho_vs'] = sp.Function('rho_vs')
    d['D_v'] = sp.Function('D_v')
    d['Derivative'] = sp.Derivative
    d.update({'x': x, 'y': y, 'z': z, 't': t})
    return parse_expr(a['result_expr'], local_dict=d)


def laws(e):
    """Replace the derivation's rho_vs(T) and D_v(T) by S022 and S013 S12 laws, then evaluate derivatives."""
    Tf = sp.Function('T')(x, y, z, t)
    rv = to_functions('rho_vs', fn_keep=())
    dv = to_functions('D_v', fn_keep=())
    e = e.subs(sp.Function('rho_vs')(Tf), rv).subs(sp.Function('D_v')(Tf), dv)
    return e.doit()


def zero(e):
    e = sp.expand(e)
    if e == 0:
        return '0'
    # numerical spot check with random values for derivatives/functions
    return 'NONZERO (%d terms)' % len(sp.Add.make_args(e))


def check_eq_phi():
    d = laws(derivation('S015_answer.json'))
    r = residual('phi')
    print('EQ phi: model residual - S015 result (rho_vs -> S022 form) =', zero(r - d))


def check_eq_T():
    d = laws(derivation('S016_answer.json'))
    print('EQ T: model residual - S016 result =', zero(residual('T') - d))


def check_eq_rho_v():
    d = laws(derivation('S014_answer.json'))
    print('EQ rho_v: model residual - S014 result (D_v law S013 S12) =', zero(residual('rho_v') - d))


def check_rho_vs_S022():
    a = json.load(open('inputs/S022_answer.json'))
    d = local(ALL + ['T_abs0'])
    d['T'] = sp.Function('T')
    d['rho_vs'] = sp.Function('rho_vs')
    d.update({'x': x, 'y': y, 'z': z, 't': t})
    R = parse_expr(a['result_expr'], local_dict=d)
    Tf = sp.Function('T')(x, y, z, t)
    mine = to_functions('rho_vs', fn_keep=())
    diff = sp.simplify(R.subs(sp.Function('rho_vs')(Tf), mine))
    # numeric: compare with the original ASHRAE law over the S020 T range
    pv = {k: P['ashrae_K%d' % i]['value'] for i, k in enumerate(['K0', 'K1', 'K2', 'K3', 'K4', 'K5'])}
    num = {p['name']: p['value'] for p in M['params'] if 'value' in p}
    f = sp.lambdify(sp.Symbol('T'), P_('rho_vs').subs(sp.Symbol('rho_vs'), P_(M['functions'][2]['expr']))
                    .subs(sp.Symbol('X_vs'), P_(M['functions'][1]['expr'])).subs(sp.Symbol('T_K'), P_('T + T_abs0')).subs(
        {sp.Symbol(k): v for k, v in num.items()}))
    worst = 0
    for i in range(401):
        T = -40 + 0.1 * i
        TK = T + 273.15
        p = math.exp(pv['K0'] / TK + pv['K1'] + pv['K2'] * TK + pv['K3'] * TK ** 2 + pv['K4'] * TK ** 3 + pv['K5'] * math.log(TK))
        orig = P['rho_a']['value'] * P['b_vs']['value'] * p / (P['p_atm']['value'] - p)
        worst = max(worst, abs(f(T) - orig) / orig)
    print('RHOVS: S022 residual with model rho_vs =', diff, '; rho_vs(-20 C) =', f(-20.0),
          'vs parameters.json', P['rho_vs']['value'], '; max rel diff to original ASHRAE law on [-40,0] C = %.2e' % worst)


def check_ranges_and_eps():
    num = {sp.Symbol(p['name']): p['value'] for p in M['params'] if 'value' in p}
    num[sp.Symbol('eps')] = P['eps']['value']
    out = []
    for f in M['fields']:
        lo, hi = [float(P_(str(v)).subs(num)) for v in f['test_range']]
        out.append('%s test_range [%.6g, %.6g]' % (f['name'], lo, hi))
    fn = {f['name']: P_(f['expr']) for f in M['functions']}
    D_heat = fn['D_heat'].subs(num)
    lam = fn['lambda_phi'].subs(num)
    tau = fn['tau_phi'].subs(sp.Symbol('lambda_phi'), lam).subs(sp.Symbol('D_heat'), D_heat).subs(num)
    print('RANGES:', '; '.join(out), '| at parameters.json eps: D_heat = %.4e, lambda_phi = %.4e, tau_phi = %.4e s' % (
        float(D_heat), float(lam), float(tau)))


def check_contract():
    ph, ps = sp.symbols('phi psi', nonnegative=True)
    ice = P_(M['to_contract']['ice_fraction']).subs({sp.Symbol('phi'): ph, sp.Symbol('psi'): ps})
    gas = P_(M['to_contract']['gas_fraction']).subs({sp.Symbol('phi'): ph, sp.Symbol('psi'): ps})
    back = parse_expr(M['from_contract']['phi'], local_dict={'ice_fraction': ice, 'gas_fraction': gas})
    print('CONTRACT: ice+gas-psi =', sp.simplify(ice + gas - ps), '; phi_back - phi (psi>0) =',
          sp.simplify(back - ph), '; T, rho_v identity:',
          M['to_contract']['T'] == 'T' and M['from_contract']['T'] == 'T',
          M['to_contract']['rho_v'] == 'rho_v' and M['from_contract']['rho_v'] == 'rho_v',
          '; at psi=0 phi_back =', back.subs(ps, 0))


def check_reduction():
    """At psi = 1 the phi residual equals the current code's phi equation (S015 S13)."""
    Pf = sp.Function('psi')(x, y, z)
    r = residual('phi').subs(Pf, 1).doit()
    ph = sp.Function('phi')(x, y, z, t)
    rv = sp.Function('rho_v')(x, y, z, t)
    tau, lam, eps, rho_i, rs = sp.symbols('tau_phi lambda_phi eps rho_i rho_vs')
    cur = (tau * sp.diff(ph, t) - eps ** 2 * sum(sp.diff(ph, X, 2) for X in (x, y, z))
           + ph * (1 - ph) * (1 - 2 * ph) - lam * ph ** 2 * (1 - ph) ** 2 * (rv - rs) / rho_i)
    rvs = to_functions('rho_vs', fn_keep=())
    print('REDUCTION psi=1: phi residual - current code phi equation =', zero(r - cur.subs(rs, rvs)))


ALLCHECKS = [check_schema_names, check_params, check_units, check_units_rhovs, check_rho_vs_S022,
             check_eq_phi, check_eq_T, check_eq_rho_v, check_ranges_and_eps, check_contract, check_reduction]

if __name__ == '__main__':
    import sys
    sel = sys.argv[1:]
    for c in ALLCHECKS:
        if not sel or c.__name__ in sel:
            c()
