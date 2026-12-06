"""Checks of model.json against the schema, parameters.json, pint units and the derivations S014, S015, S017, S018."""
import json, keyword, math, random, re
import sympy as sp
from sympy.parsing.sympy_parser import parse_expr
import pint

M = json.load(open('model.json'))
P = json.load(open('inputs/parameters.json'))['parameters']
SCHEMA = json.load(open('inputs/model_format.schema.json'))
ureg = pint.UnitRegistry()

FIELDS = [f['name'] for f in M['fields']]
AUX = [a['name'] for a in M['aux']]
PARAMS = [p['name'] for p in M['params']]
FUNCS = [f['name'] for f in M['functions']]
ALLOWED_FUN = {'exp': sp.exp, 'log': sp.log, 'sqrt': sp.sqrt, 'tanh': sp.tanh, 'sinh': sp.sinh,
               'cosh': sp.cosh, 'sin': sp.sin, 'cos': sp.cos, 'Abs': sp.Abs, 'Max': sp.Max, 'Min': sp.Min}


def names_all():
    n = []
    for u in FIELDS:
        n += [u, u + '_t'] + ['grad_%s_%s' % (u, c) for c in 'xyz']
    for a in AUX:
        n += [a] + ['grad_%s_%s' % (a, c) for c in 'xyz']
    return n + PARAMS + FUNCS + ['x', 'y', 'z', 't']


SYM = {n: sp.Symbol(n) for n in names_all()}


def P_(s):
    d = dict(SYM)
    d.update(ALLOWED_FUN)
    return parse_expr(s, local_dict=d, evaluate=True)


def F1_components(s):
    return [s.replace('grad_phi_i', 'grad_phi_' + c).replace('grad_T_i', 'grad_T_' + c)
            .replace('grad_rho_v_i', 'grad_rho_v_' + c) for c in 'xyz']


def all_exprs():
    out = [('function ' + f['name'], f['expr']) for f in M['functions']]
    for k, e in M['equations'].items():
        out.append(('F0 ' + k, e['F0']))
        out += [('F1%s %s' % (c, k), s) for c, s in zip('xyz', F1_components(e['F1']))]
    out += [('to_contract ' + k, v) for k, v in M['to_contract'].items()]
    return out


def check_schema():
    try:
        import jsonschema
        jsonschema.validate(M, SCHEMA)
        ok = 'jsonschema: valid'
    except ImportError:
        ok = 'jsonschema not installed'
    names = FIELDS + AUX + PARAMS + FUNCS
    bad = [n for n in names if keyword.iskeyword(n) or n.startswith('_') or not re.fullmatch(r'[A-Za-z][A-Za-z0-9_]*', n)]
    dup = len(names) != len(set(names))
    # every token in every expression is declared or an allowed function
    undeclared = set()
    for lab, s in all_exprs() + [('from ' + k, v) for k, v in M['from_contract'].items()]:
        for tok in re.findall(r'[A-Za-z_][A-Za-z0-9_]*', s):
            if tok not in SYM and tok not in ALLOWED_FUN and tok not in ('ice_fraction', 'gas_fraction'):
                undeclared.add((lab, tok))
    print('check_schema:', ok, '; bad names:', bad, '; duplicates:', dup, '; undeclared tokens:', sorted(undeclared),
          '; equations for every field:', sorted(M['equations']) == sorted(FIELDS))


def check_params():
    rows = []
    for p in M['params']:
        if 'from' in p:
            rows.append('%s from solver %s' % (p['name'], p['from']))
            continue
        if p['name'] in P:
            ok = P[p['name']]['value'] == p['value']
            rows.append('%s=%s equal:%s' % (p['name'], p['value'], ok))
        else:
            rows.append('%s=%s NOT IN parameters.json' % (p['name'], p['value']))
    th = P['theta']['value']
    print('check_params:', '; '.join(rows))
    print('  cos(theta) at parameters.json theta =', th, 'deg:', math.cos(math.radians(th)))


def units_table():
    U = {}
    for f in M['fields']:
        u = ureg(f['units']).units if f['units'] != '1' else ureg.dimensionless
        U[f['name']] = u
        U[f['name'] + '_t'] = u / ureg.s
        for c in 'xyz':
            U['grad_%s_%s' % (f['name'], c)] = u / ureg.m
    for a in M['aux']:
        U[a['name']] = ureg.dimensionless
        for c in 'xyz':
            U['grad_%s_%s' % (a['name'], c)] = 1 / ureg.m
    for p in M['params']:
        U[p['name']] = ureg.dimensionless if p['units'] == '1' else ureg(p['units']).units
    U.update({'x': ureg.m, 'y': ureg.m, 'z': ureg.m, 't': ureg.s})
    return U


class UnitError(Exception):
    pass


def dim(e, U, log):
    """Units of a SymPy expression, checking every Add term by term and every exp/log argument."""
    if e.is_Number:
        return ureg.dimensionless
    if e.is_Symbol:
        return U[e.name]
    if e.is_Add:
        ds = [dim(a, U, log) for a in e.args]
        d0 = ds[0]
        for a, d in zip(e.args, ds):
            if (1 * d).dimensionality != (1 * d0).dimensionality:
                raise UnitError('Add mismatch: %s [%s] vs %s [%s]' % (e.args[0], d0, a, d))
        return d0
    if e.is_Mul:
        r = ureg.dimensionless
        for a in e.args:
            r = r * dim(a, U, log)
        return r
    if e.is_Pow:
        b = dim(e.args[0], U, log)
        ex = e.args[1]
        if not ex.is_Number:
            if (1 * dim(ex, U, log)).dimensionality or (1 * b).dimensionality:
                raise UnitError('symbolic exponent with units: %s' % e)
            return ureg.dimensionless
        return b ** float(ex)
    if isinstance(e, (sp.exp, sp.log)):
        d = dim(e.args[0], U, log)
        log.append('%s argument units: %s' % (type(e).__name__, (1 * d).to_reduced_units().units if (1*d).dimensionality else 'dimensionless'))
        if (1 * d).dimensionality:
            raise UnitError('%s of a dimensional argument %s [%s]' % (type(e).__name__, e.args[0], d))
        return ureg.dimensionless
    raise UnitError('unhandled node %s' % type(e))


def check_units():
    U = units_table()
    log = []
    for f in M['functions']:
        d = dim(P_(f['expr']), U, log)
        decl = ureg.dimensionless if f.get('units', '1') == '1' else ureg(f['units']).units
        ok = (1 * d).dimensionality == (1 * decl).dimensionality
        print('check_units: function %-8s -> %-40s declared %-14s same: %s' % (f['name'], (1 * d).to_reduced_units().units, f.get('units'), ok))
        U[f['name']] = decl
    target = {'phi': (1 / ureg.s, ureg.m / ureg.s), 'T': (ureg.W / ureg.m ** 3, ureg.W / ureg.m ** 2),
              'rho_v': (ureg.kg / ureg.m ** 3 / ureg.s, ureg.kg / ureg.m ** 2 / ureg.s)}
    for k, e in M['equations'].items():
        F0 = sp.expand(P_(e['F0']), deep=False)
        terms = sp.Add.make_args(F0)
        tu = [(1 * dim(a, U, log)).to(target[k][0]).units for a in terms]
        print('check_units: %s F0: %d terms, units %s, all = %s: %s' % (
            k, len(terms), sorted(set(str(x) for x in tu)), target[k][0], all(str(x) == str(tu[0]) for x in tu)))
        for c, s in zip('xyz', F1_components(e['F1'])):
            d1 = (1 * dim(P_(s), U, log)).to(target[k][1]).units
            divd = (1 * d1 / ureg.m).to(target[k][0]).units
            print('   %s F1%s units %s ; div F1 units %s' % (k, c, d1, divd))
    for k, s in M['to_contract'].items():
        print('check_units: to_contract %s -> %s' % (k, (1 * dim(P_(s), U, log)).units))
    print('check_units: exp/log arguments:', sorted(set(log)))
    # the exponent of Esat term by term
    ex = P_(M['functions'][1]['expr']).args[0]
    print('check_units: Esat exponent terms:', [str((1 * dim(a, U, [])).dimensionality) or 'dimensionless' for a in sp.Add.make_args(ex)])


# ---------- comparison with the derivations ----------
x, y, z, t = sp.symbols('x y z t')
phiF, TF, rvF = [sp.Function(n)(x, y, z, t) for n in ('phi', 'T', 'rho_v')]
psiF = sp.Function('psi')(x, y, z)
FIELD_F = {'phi': phiF, 'T': TF, 'rho_v': rvF}


def to_pde(s):
    e = P_(s)
    # substitute functions in reverse order so later ones expand earlier ones
    for f in reversed(M['functions']):
        e = e.subs(SYM[f['name']], P_(f['expr']))
    for f in reversed(M['functions']):
        e = e.subs(SYM[f['name']], P_(f['expr']))
    rep = {}
    for n, F in FIELD_F.items():
        rep[SYM[n]] = F
        rep[SYM[n + '_t']] = sp.Derivative(F, t)
        for c, v in zip('xyz', (x, y, z)):
            rep[SYM['grad_%s_%s' % (n, c)]] = sp.Derivative(F, v)
    rep[SYM['psi']] = psiF
    for c, v in zip('xyz', (x, y, z)):
        rep[SYM['grad_psi_' + c]] = sp.Derivative(psiF, v)
    return e.xreplace(rep)


def residual(k):
    e = M['equations'][k]
    F0 = to_pde(e['F0'])
    F1 = [to_pde(s) for s in F1_components(e['F1'])]
    return F0 - sum(sp.diff(Fi, v) for Fi, v in zip(F1, (x, y, z)))


def parse_deriv(path):
    s = json.load(open(path))['result_expr']
    d = {n: sp.Symbol(n) for n in PARAMS}
    d.update({'phi': sp.Function('phi'), 'T': sp.Function('T'), 'rho_v': sp.Function('rho_v'),
              'psi': sp.Function('psi'), 'rho_vsI': sp.Function('rho_vsI'), 'cosd': sp.Function('cosd'),
              'theta': sp.Symbol('theta'), 'x': x, 'y': y, 'z': z, 't': t,
              'Derivative': sp.Derivative, 'exp': sp.exp, 'log': sp.log})
    return parse_expr(s, local_dict=d)


def P2S(e):
    """Map derivation parameter symbols onto the model's symbols (same names)."""
    return e.xreplace({sp.Symbol(n): SYM[n] for n in PARAMS})


def diff_zero(a, b):
    d = sp.expand((a - b).doit())
    if d != 0:
        d = sp.simplify(d)
    return d


def check_water():
    R = residual('rho_v')
    D = P2S(parse_deriv('inputs/S014_answer.json'))
    print('check_water: model residual - S014 result =', diff_zero(R, D))


def check_energy():
    R = residual('T')
    D = P2S(parse_deriv('inputs/S015_answer.json'))
    print('check_energy: model residual - S015 result =', diff_zero(R, D))


def rho_vsI_law(arg):
    R18 = P2S(parse_deriv('inputs/S018_answer.json'))
    Tq = sp.Function('T')(x, y, z, t)
    law = sp.Function('rho_vsI')(Tq) - R18  # S018: R = rho_vsI(T) - law
    return law.xreplace({Tq: arg})


def check_rho_vsI():
    Ts = sp.Symbol('Tsym')
    law18 = rho_vsI_law(Ts)
    e = P_('rho_vsI')
    for f in reversed(M['functions']):
        e = e.subs(SYM[f['name']], P_(f['expr']))
    e = e.subs(SYM['T'], Ts)
    print('check_rho_vsI: model rho_vsI - S018 law =', sp.simplify(e - law18))
    vals = {SYM[p['name']]: p['value'] for p in M['params'] if 'value' in p}
    f = sp.lambdify(Ts, e.subs(vals))
    # independent solver form, from parameters.json directly (with K1 and p_atm)
    K = [P['ashrae_K%d' % i]['value'] for i in range(6)]
    def solver(TC):
        TK = TC + P['T_abs0']['value']
        pv = math.exp(K[0] / TK + K[1] + K[2] * TK + K[3] * TK ** 2 + K[4] * TK ** 3 + K[5] * math.log(TK))
        return P['rho_a']['value'] * P['b_vs']['value'] * pv / (P['p_atm']['value'] - pv)
    rows = ['%g C: %.6e rel %.1e' % (TC, f(TC), f(TC) / solver(TC) - 1) for TC in (-40, -25, -20, -15, -5)]
    print('check_rho_vsI: vs solver law:', ' ; '.join(rows))
    print('check_rho_vsI: rho_vsI(temp0=-20) - rho_vs =', f(-20.0) - P['rho_vs']['value'])


def check_phi():
    R = residual('phi')
    D = P2S(parse_deriv('inputs/S017_answer.json'))
    D = D.replace(sp.Function('cosd'), lambda a: SYM['cos_theta'])
    D = D.replace(sp.Function('rho_vsI'), lambda a: rho_vsI_law(a))
    print('check_phi: model residual - S017 result (rho_vsI from S018, cosd(theta) -> cos_theta) =', diff_zero(R, D))


def check_same_rate():
    r = sp.Symbol('r')
    out = []
    for k in FIELDS:
        F0 = P_(M['equations'][k]['F0'])
        F0r = sp.expand(F0.subs(SYM['phi_t'], r / SYM['psi']))
        out.append('%s: dF0/d(psi phi_t) = %s' % (k, sp.factor(sp.diff(F0r, r))))
    print('check_same_rate:', ' ; '.join(out))


def check_contract():
    tc = {k: P_(v) for k, v in M['to_contract'].items()}
    print('check_contract: ice + gas - psi =', sp.simplify(tc['ice_fraction'] + tc['gas_fraction'] - SYM['psi']))
    ice, gas = sp.symbols('ice_fraction gas_fraction')
    d = dict(SYM); d.update({'ice_fraction': ice, 'gas_fraction': gas})
    back = {k: parse_expr(v, local_dict=d) for k, v in M['from_contract'].items()}
    sub = {ice: tc['ice_fraction'], gas: tc['gas_fraction'], SYM['T']: tc['T'], SYM['rho_v']: tc['rho_v']}
    # T and rho_v in from_contract mean the contract quantities
    res = {k: sp.simplify(v.xreplace(sub) - SYM[k]) for k, v in back.items()}
    random.seed(1)
    worst = 0
    for _ in range(1000):
        st = {SYM['phi']: random.uniform(-0.1, 1.1), SYM['psi']: random.uniform(1e-3, 1), SYM['T']: random.uniform(-30, -10),
              SYM['rho_v']: random.uniform(1e-4, 2e-3)}
        for k, v in back.items():
            worst = max(worst, abs(float(v.xreplace(sub).subs(st)) - float(st[SYM[k]])))
    print('check_contract: round trip symbolic', res, '; numeric max error over 1000 states (psi in [1e-3,1]):', worst)


def check_reduction():
    out = []
    for k in FIELDS:
        e = M['equations'][k]
        F0 = P_(e['F0']).subs({SYM['psi']: 1, SYM['grad_psi_x']: 0, SYM['grad_psi_y']: 0, SYM['grad_psi_z']: 0})
        F1 = P_(F1_components(e['F1'])[0]).subs(SYM['psi'], 1)
        out.append('%s: F0=%s ; F1x=%s' % (k, F0, F1))
    print('check_reduction (psi=1):\n  ' + '\n  '.join(out))


if __name__ == '__main__':
    for fn in (check_schema, check_params, check_units, check_rho_vsI, check_water, check_energy, check_phi,
               check_same_rate, check_contract, check_reduction):
        fn()
