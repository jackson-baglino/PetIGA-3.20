"""Checks of model.json (S059). Each check_* function tests one step of the answer."""
import json
import math
import re
import itertools

import sympy as sp
from sympy.parsing.sympy_parser import parse_expr

M = json.load(open('model.json'))
SCHEMA = json.load(open('inputs/model_format.schema.json'))
FUNCS = {'exp': sp.exp, 'log': sp.log, 'sqrt': sp.sqrt, 'tanh': sp.tanh, 'sinh': sp.sinh,
         'cosh': sp.cosh, 'sin': sp.sin, 'cos': sp.cos, 'Abs': sp.Abs, 'Max': sp.Max, 'Min': sp.Min}
IDENT = re.compile(r'[A-Za-z_][A-Za-z0-9_]*')
FIELDS = [f['name'] for f in M['fields']]
AUX = [a['name'] for a in M['aux']]
PARAMS = {p['name']: p for p in M['params']}
FNAMES = [f['name'] for f in M['functions']]
COMP = ['x', 'y', 'z']


def idents(s):
    return set(IDENT.findall(s)) - set(FUNCS) - {'pi'}


def parse(s, extra=None):
    loc = {n: sp.Symbol(n) for n in idents(s)}
    loc.update(FUNCS)
    loc['pi'] = sp.pi
    if extra:
        loc.update(extra)
    return parse_expr(s, local_dict=loc)


def all_exprs():
    """(where, string, allowed-name set) for every expression in the file."""
    base = set(FIELDS) | set(AUX) | set(PARAMS) | {'x', 'y', 'z', 't'}
    grads = {f'grad_{n}_{c}' for n in FIELDS + AUX for c in COMP}
    rates = {f'{n}_t' for n in FIELDS}
    out = []
    seen = set()
    for f in M['functions']:
        out.append((f"function {f['name']}", f['expr'], base | seen | rates))
        seen.add(f['name'])
    for k, e in M['equations'].items():
        out.append((f'{k}.F0', e['F0'], base | seen | grads | rates))
        if 'F1' in e:
            out.append((f'{k}.F1', e['F1'], base | seen | grads | {f'grad_{n}_i' for n in FIELDS + AUX}))
    for k, e in M['to_contract'].items():
        out.append((f'to_contract.{k}', e, base))
    contract = {'ice_fraction', 'gas_fraction', 'T', 'rho_v'}
    for k, e in M['from_contract'].items():
        out.append((f'from_contract.{k}', e, contract | set(AUX) | set(PARAMS) | {'x', 'y', 'z'}))
    for fl in M['fields']:
        for key in ('test_range', 'bounds'):
            for v in fl.get(key, []):
                if isinstance(v, str):
                    out.append((f"field {fl['name']}.{key}", v, set(PARAMS)))
        if isinstance(fl.get('grain_value'), str):
            out.append((f"field {fl['name']}.grain_value", fl['grain_value'], set(PARAMS) | contract))
    for p in M['params']:
        r = p.get('resolution')
        if r:
            for v in r['bounds'] + [r['choice']]:
                if isinstance(v, str):
                    out.append((f"resolution {p['name']}", v, set(PARAMS)))
    return out


def validate(inst, sch, path='$'):
    """Minimal JSON-schema validator for the keywords used in model_format.schema.json."""
    errs = []
    if '$ref' in sch:
        ref = sch['$ref'].split('/')[-1]
        return validate(inst, SCHEMA['$defs'][ref], path)
    known = {'$schema', '$id', 'title', 'description', 'type', 'required', 'additionalProperties', 'properties',
             'items', 'minItems', 'maxItems', 'pattern', 'enum', 'oneOf', 'minLength', 'maxLength', '$defs'}
    unk = set(sch) - known
    if unk:
        errs.append(f'{path}: validator does not know {unk}')
    t = sch.get('type')
    tmap = {'object': dict, 'array': list, 'string': str}
    if t == 'number':
        if not (isinstance(inst, (int, float)) and not isinstance(inst, bool)):
            return [f'{path}: not a number']
    elif t in tmap and not isinstance(inst, tmap[t]):
        return [f'{path}: not {t}']
    if 'enum' in sch and inst not in sch['enum']:
        errs.append(f'{path}: {inst!r} not in enum')
    if isinstance(inst, str):
        if 'pattern' in sch and not re.search(sch['pattern'], inst):
            errs.append(f'{path}: pattern {sch["pattern"]} fails for {inst!r}')
        if len(inst) < sch.get('minLength', 0) or len(inst) > sch.get('maxLength', 10 ** 9):
            errs.append(f'{path}: length {len(inst)}')
    if isinstance(inst, list):
        if len(inst) < sch.get('minItems', 0) or len(inst) > sch.get('maxItems', 10 ** 9):
            errs.append(f'{path}: {len(inst)} items')
        if 'items' in sch:
            for i, it in enumerate(inst):
                errs += validate(it, sch['items'], f'{path}[{i}]')
    if isinstance(inst, dict):
        for r in sch.get('required', []):
            if r not in inst:
                errs.append(f'{path}: missing {r}')
        props = sch.get('properties', {})
        ap = sch.get('additionalProperties', True)
        for k, v in inst.items():
            if k in props:
                errs += validate(v, props[k], f'{path}.{k}')
            elif ap is False:
                errs.append(f'{path}: key {k} not allowed')
            elif isinstance(ap, dict):
                errs += validate(v, ap, f'{path}.{k}')
    if 'oneOf' in sch:
        n_ok = sum(1 for s in sch['oneOf'] if not validate(inst, s, path))
        if n_ok != 1:
            errs.append(f'{path}: oneOf matched {n_ok} branches')
    return errs


def check_schema():
    errs = validate(M, SCHEMA)
    # self-test of the validator on deliberately broken copies
    import copy
    b1 = copy.deepcopy(M); b1['extra'] = 1
    b2 = copy.deepcopy(M); b2['params'][0]['from'] = 'temp0'
    b3 = copy.deepcopy(M); b3['fields'][0]['test_range'] = [0.1]
    b4 = copy.deepcopy(M); del b4['to_contract']['rho_v']
    b5 = copy.deepcopy(M); b5['params'][0]['value'] = '919'
    selftest = [len(validate(b, SCHEMA)) > 0 for b in (b1, b2, b3, b4, b5)]
    ex = json.load(open('inputs/model_example.json'))
    print('SCHEMA: errors:', errs, '; validator rejects 5 broken copies:', selftest, '; example file errors:', validate(ex, SCHEMA))
    eq_keys = set(M['equations'])
    fc_keys = set(M['from_contract'])
    resol = [p['name'] for p in M['params'] if 'resolution' in p]
    nums_ok = all(isinstance(p.get('value', 0.0), (int, float)) for p in M['params'])
    epl_ok = all(isinstance(PARAMS[n]['resolution']['elements_per_length'], (int, float)) for n in resol)
    print('SCHEMA (structure): equations keyed by every field:', eq_keys == set(FIELDS),
          '; from_contract for every field:', fc_keys == set(FIELDS), '; aux pore_mask:', AUX == ['pore_mask'],
          '; values are JSON numbers:', nums_ok, '; elements_per_length numbers:', epl_ok,
          '; resolution params:', resol,
          '; conditions:', [p['name'] for p in M['params'] if 'condition' in p],
          '; from temp0:', [p['name'] for p in M['params'] if 'from' in p],
          '; literature params with source:', [p['name'] for p in M['params'] if 'source' in p])


def check_names():
    bad, reserved, decimals = [], set(), []
    declared = set(FIELDS) | set(AUX) | set(PARAMS) | set(FNAMES)
    for n in declared:
        if hasattr(sp, n):
            reserved.add(n)
    num = re.compile(r'(?<![A-Za-z_0-9])(\d+\.\d*|\d*\.\d+|\d+[eE][-+]?\d+)')
    for where, s, allowed in all_exprs():
        und = idents(s) - allowed
        if und:
            bad.append((where, sorted(und)))
        if num.search(s):
            decimals.append((where, num.findall(s)))
        parse(s)
    dup = len(declared) != len(FIELDS) + len(AUX) + len(PARAMS) + len(FNAMES)
    print('NAMES: expressions parsed:', len(all_exprs()), '; undeclared:', bad, '; reserved SymPy names:', sorted(reserved),
          '; decimal literals in expressions:', decimals, '; duplicate names:', dup)


# ---------------------------------------------------------------- units
import pint
ureg = pint.UnitRegistry()
Q = ureg.Quantity


def uq(u):
    return Q(1.0, ureg.dimensionless) if u == '1' else Q(1.0, u)


class UnitError(Exception):
    pass


def walk(e, env):
    if e.is_Number or e == sp.pi:
        return Q(float(e), ureg.dimensionless)
    if e.is_Symbol:
        return env[e.name]
    if e.is_Add:
        terms = [walk(a, env) for a in e.args]
        d0 = terms[0].dimensionality
        for tm in terms[1:]:
            if tm.dimensionality != d0:
                raise UnitError(f'Add mismatch {d0} vs {tm.dimensionality} in {e}')
        return terms[0]
    if e.is_Mul:
        r = Q(1.0, ureg.dimensionless)
        for a in e.args:
            r = r * walk(a, env)
        return r
    if e.is_Pow:
        b = walk(e.args[0], env)
        x = walk(e.args[1], env)
        if not x.dimensionless:
            raise UnitError(f'exponent with units in {e}')
        if b.dimensionless:
            return Q(1.0, ureg.dimensionless)
        if not e.args[1].is_Number:
            raise UnitError(f'non-numeric power of dimensional base in {e}')
        return b ** float(e.args[1])
    if isinstance(e, (sp.Max, sp.Min)):
        terms = [walk(a, env) for a in e.args if not (a.is_Number and a == 0)]  # a literal 0 fits any units
        for tm in terms[1:]:
            if tm.dimensionality != terms[0].dimensionality:
                raise UnitError(f'Max/Min mismatch in {e}')
        return terms[0]
    if isinstance(e, sp.Abs):
        return walk(e.args[0], env)
    if isinstance(e, (sp.exp, sp.log, sp.sin, sp.cos, sp.tanh, sp.sinh, sp.cosh)):
        a = walk(e.args[0], env)
        if not a.dimensionless:
            raise UnitError(f'{e.func} of {a.units} in {e}')
        return Q(1.0, ureg.dimensionless)
    raise UnitError(f'unhandled {type(e)}')


def unit_env():
    env = {'x': Q(1.0, 'm'), 'y': Q(1.0, 'm'), 'z': Q(1.0, 'm'), 't': Q(1.0, 's')}
    for f in M['fields'] + M['aux']:
        u = uq(f['units'])
        env[f['name']] = u
        env[f['name'] + '_t'] = u / Q(1.0, 's')
        for c in COMP + ['i']:
            env[f'grad_{f["name"]}_{c}'] = u / Q(1.0, 'm')
    for p in M['params']:
        env[p['name']] = uq(p['units'])
    return env


def check_units():
    env = unit_env()
    lines = []
    for f in M['functions']:
        got = walk(parse(f['expr']), env)
        want = uq(f['units'])
        if got.dimensionality != want.dimensionality:
            lines.append(f"FUNCTION {f['name']} declared {want.units} got {got.units}")
        env[f['name']] = want
    for k, e in M['equations'].items():
        f0 = walk(parse(e['F0']), env)
        msg = f'{k}: F0 [{f0.to_base_units().units}]'
        if 'F1' in e:
            f1 = walk(parse(e['F1']), env)
            divf1 = f1 / Q(1.0, 'm')
            ok = divf1.dimensionality == f0.dimensionality
            msg += f', F1 [{f1.to_base_units().units}], div F1 matches F0: {ok}'
        lines.append(msg)
    for k, e in M['to_contract'].items():
        lines.append(f'to_contract.{k} [{walk(parse(e), env).to_base_units().units}]')
    for p in M['params']:
        r = p.get('resolution')
        if r:
            dims = [walk(parse(v), env).dimensionality if isinstance(v, str) else None for v in r['bounds'] + [r['choice']]]
            lines.append(f"{p['name']} bounds/choice dims: {[str(d) for d in dims]}")
    for fl in M['fields']:
        for key in ('test_range', 'bounds'):
            for v in fl.get(key, []):
                if isinstance(v, str):
                    d = walk(parse(v), env)
                    if d.dimensionality != uq(fl['units']).dimensionality:
                        lines.append(f"{fl['name']}.{key} units {d.units} != {fl['units']}")
    print('UNITS: every Add, Max/Min and function argument checked term by term ;', ' ; '.join(lines))


# ---------------------------------------------------------------- numeric environment
def param_values(temp0=-40.0, alpha_c=1e-3, theta=1.2, overrides=None):
    v = {p['name']: p['value'] for p in M['params'] if 'value' in p}
    v.update(temp0=temp0, alpha_c=alpha_c, theta=theta)
    if overrides:
        v.update(overrides)
    for n in ('W', 'xi_g', 'ell_s'):
        v[n] = float(parse(PARAMS[n]['resolution']['choice']).subs(v))
    return v


def fn_chain():
    """List of (Symbol, sympy expr) in order."""
    return [(sp.Symbol(f['name']), parse(f['expr'])) for f in M['functions']]


def expand_functions(e):
    for s, ex in reversed(fn_chain()):
        e = e.subs(s, ex)
    return e


# ---------------------------------------------------------------- comparison with S050
def s050_residuals(pv):
    x, y, z, t = sp.symbols('x y z t')
    d = json.load(open('inputs/S050_answer.json'))
    Pfun = {n: sp.Function(n) for n in ['psi_s', 'phi_t', 'phi', 'rho_v', 'T', 'pore_mask']}
    TT, r, a, p = sp.symbols('TT r a p')
    num = {k: sp.Float(v) for k, v in pv.items()}
    m = num['ell_s'] / num['xi_g']
    rvs = sp.Lambda(TT, num['m_w'] * num['p_unit'] * sp.exp(num['b0'] + num['b1'] / TT + num['b2'] * sp.log(TT / num['T_unit']) + num['b3'] * TT) / (num['k_B'] * TT))
    Dv = sp.Lambda(TT, num['D_M'] * (num['p_M'] / num['p_gas']) * (TT / num['T_off']) ** num['n_D'])
    lam = sp.Lambda(TT, sp.sqrt(2) * num['W'] * num['rho_i'] * num['k_B'] * TT / (6 * num['gamma_iv'] * num['m_w']))
    d0 = lambda TTT: num['gamma_iv'] * num['m_w'] / (num['rho_i'] * num['k_B'] * TTT)
    beta = lambda TTT: sp.sqrt(2 * sp.pi * num['m_w'] / (num['k_B'] * TTT)) / num['alpha_c']
    t41 = sp.Lambda(TT, num['W'] ** 2 / (rvs(TT) * d0(TT)) * (num['rho_i'] * beta(TT) + num['a_k'] * (num['rho_i'] - rvs(TT)) * num['W'] / Dv(TT)))
    sbar = sp.Lambda((TT, r), sp.Min(sp.Max(lam(TT) * (r / rvs(TT) - 1), -num['s_cap']), num['s_cap']))
    Qf = lambda s: 1 + num['q_2'] * s ** 2 - num['q_4'] * s ** 4 + num['q_6'] * s ** 6 - num['q_8'] * s ** 8
    loc = dict(Pfun)
    loc.update({
        'S_sh': sp.Lambda(p, sp.Rational(1, 2) * (2 * sp.Min(sp.Max(p, 0), sp.Rational(1, 2))) ** m
                          - sp.Rational(1, 2) * (2 - 2 * sp.Max(sp.Min(p, 1), sp.Rational(1, 2))) ** m + sp.Rational(1, 2)),
        'G_lim': sp.Lambda((a, r, TT), sp.Max(0, num['eps_v'] * rvs(TT) / r - 1) * sp.Max(a, 0)),
        'sigma_v': sp.Lambda((r, TT), sp.Min(1, r / (num['eps_v'] * rvs(TT)))),
        'tau_phi': sp.Lambda((TT, r), t41(TT) / Qf(sbar(TT, r))),
        'lam_c': lam, 'rho_vs': rvs, 'D_v': Dv, 'tau_S041': t41, 's_bar': sbar,
        'x': x, 'y': y, 'z': z, 't': t,
    })
    T0K = num['temp0'] + num['T_off']
    sym = {'W': num['W'], 'ell_s': num['ell_s'], 'xi_g': num['xi_g'], 'delta_w': num['delta_w'], 'rho_i': num['rho_i'],
           'a_at': 1 / sp.sqrt(2), 'L_sub': num['L_sub'], 'k_a': num['k_a'], 'k_i': num['k_i'], 'k_r': num['k_r'],
           'T_0': T0K, 'C_g': num['p_gas'] * num['M_a'] * num['c_a'] / (num['N_A'] * num['k_B'] * T0K),
           'c_i': num['c_i'], 'c_r': num['c_r'], 'rho_r': num['rho_r'], 'cos_theta': sp.cos(num['theta']),
           'a_k': num['a_k'], 'alpha_c': num['alpha_c'], 'gamma_iv': num['gamma_iv'], 'm_w': num['m_w'], 'k_B': num['k_B'],
           'm_sh': m}
    loc.update(sym)
    R = parse_expr(d['result_expr'], local_dict=loc)
    return R, Pfun, (x, y, z, t)


def concrete_fields(case, pv, X):
    x, y, z, t = X
    k = 2.0e6
    ph = lambda c: c[0] * x * k + c[1] * y * k + c[2] * z * k + c[3] * t * 1e-2
    rvs0 = float(parse(f"m_w*p_unit*exp(b0 + b1/TK + b2*log(TK/T_unit) + b3*TK)/(k_B*TK)").subs(pv).subs('TK', pv['temp0'] + pv['T_off']))
    Tc = pv['temp0'] + 0.3 * sp.sin(ph((0.3, 0.7, 0.2, 1.1)))
    rv_scale = 1.0 if case == 'free' else 5e-4
    return {
        'psi_s': 0.75 + 0.15 * sp.sin(ph((1.0, 0.4, 0.3, 0.0))),
        'phi': 0.5 + 0.3 * sp.sin(ph((0.2, 1.3, 0.5, 0.7))),
        'phidot': 2e-6 * (1.2 + sp.sin(ph((0.9, 0.1, 0.6, 0.3)))),
        'rho_v': rvs0 * rv_scale * (1 + 0.002 * sp.sin(ph((0.5, 0.5, 1.0, 0.4)))),
        'T': Tc,
        'pore_mask': 0.8 + 0.1 * sp.cos(ph((0.6, 0.2, 0.9, 0.0))),
    }


def model_residual(field, fc, pv, X, floors_zero=True):
    x, y, z, t = X
    e = M['equations'][field]
    sub = {}
    for n, ex in fc.items():
        sub[sp.Symbol(n)] = ex
        sub[sp.Symbol(n + '_t')] = sp.diff(ex, t)
        for c, v in zip(COMP, X[:3]):
            sub[sp.Symbol(f'grad_{n}_{c}')] = sp.diff(ex, v)
    pnum = {sp.Symbol(k): v for k, v in pv.items()}
    if floors_zero:
        pnum[sp.Symbol('g_fl')] = 0
        pnum[sp.Symbol('eps_fl')] = 0
    F0 = expand_functions(parse(e['F0'])).subs(sub).subs(pnum)
    div = 0
    if 'F1' in e:
        for c, v in zip(COMP, X[:3]):
            s = e['F1'].replace('_i', '_' + c) if isinstance(e['F1'], str) else e['F1']
            F1c = expand_functions(parse(s)).subs(sub).subs(pnum)
            div += sp.diff(F1c, v)
    return F0 - div


def check_s050_match():
    out = []
    for case, temp0, alpha, theta in [('free', -40.0, 1e-3, 1.2), ('limited', -75.0, 1.0, 2.6)]:
        pv = param_values(temp0, alpha, theta)
        R, Pfun, X = s050_residuals(pv)
        fc = concrete_fields(case, pv, X)
        x, y, z, t = X
        TK = fc['T'] + pv['T_off']
        repl = {Pfun['psi_s'](x, y, z, t): fc['psi_s'], Pfun['phi_t'](x, y, z, t): fc['phidot'],
                Pfun['phi'](x, y, z, t): fc['phi'], Pfun['rho_v'](x, y, z, t): fc['rho_v'],
                Pfun['T'](x, y, z, t): TK, Pfun['pore_mask'](x, y, z): fc['pore_mask']}
        pairs = [('psi_s', 0, 1.0), ('phidot', 1, 1.0), ('phi', 2, 1.0), ('rho_v', 3, 1.0), ('T', 4, 1.0)]
        pts = [(1.1e-7, 2.3e-7, 0.7e-7, 3.0), (4.4e-7, -1.9e-7, 2.2e-7, 10.0)]
        for name, idx, sgn in pairs:
            ref = R[idx].subs(repl).doit()
            mine = model_residual(name, fc, pv, X)
            for pt in pts:
                s = dict(zip(X, pt))
                a = complex(sp.N(ref.subs(s))).real
                b = complex(sp.N(mine.subs(s))).real
                scale = max(abs(a), abs(b), 1e-300)
                out.append(f'{case}/{name}: S050 {a:.6e} model {b:.6e} rel diff {abs(a - b) / scale:.1e}')
        # limiter active?
        sig = float(parse('rho_v/(eps_v*rho_vs)').subs('rho_vs', parse("m_w*p_unit*exp(b0 + b1/TK + b2*log(TK/T_unit) + b3*TK)/(k_B*TK)")).subs({'rho_v': fc['rho_v'], 'TK': TK}).subs(dict(zip(X, pts[0]))).subs(pv))
        out.append(f'{case}: rho_v/(eps_v rho_vs) = {sig:.3f}')
    print('S050 MATCH:', ' | '.join(out))


def check_floors():
    """Size of the two floors: change of R_phi and of the fluxes when g_fl and eps_fl take their file values."""
    out = []
    for case in ('free', 'limited'):
        pv = param_values(-40.0, 1e-3, 1.2)
        X = sp.symbols('x y z t')
        fc = concrete_fields(case, pv, X)
        pt = dict(zip(X, (1.1e-7, 2.3e-7, 0.7e-7, 3.0)))
        for name in ('phi', 'rho_v', 'T'):
            a = float(sp.N(model_residual(name, fc, pv, X, floors_zero=True).subs(pt)))
            b = float(sp.N(model_residual(name, fc, pv, X, floors_zero=False).subs(pt)))
            out.append(f'{case}/{name}: rel change {abs(a - b) / max(abs(a), 1e-300):.1e}')
    print('FLOORS:', ' ; '.join(out))


# ---------------------------------------------------------------- resolution lengths
def check_bounds():
    worst = {}
    for temp0, alpha, thdeg in itertools.product([-80.0, -40.0, 0.0], [1e-4, 1e-3, 1.0], [20, 45, 90, 135, 160]):
        pv = param_values(temp0, alpha, math.radians(thdeg))
        for n in ('W', 'xi_g', 'ell_s'):
            r = PARAMS[n]['resolution']
            lo = float(sp.N(parse(r['bounds'][0]).subs(pv))) if isinstance(r['bounds'][0], str) else r['bounds'][0]
            hi = float(sp.N(parse(r['bounds'][1]).subs(pv)))
            c = pv[n]
            m_lo, m_hi = c - lo, (hi - c) / c
            w = worst.setdefault(n, [math.inf, math.inf, None, None])
            if m_lo < w[0]:
                w[0], w[2] = m_lo, (temp0, alpha, thdeg)
            if m_hi < w[1]:
                w[1], w[3] = m_hi, (temp0, alpha, thdeg)
    pv = param_values()
    h = pv['W']
    msg = [f"h = {h:.5e} m, W = {pv['W']:.5e}, xi_g = {pv['xi_g']:.5e} (xi_g/h = {pv['xi_g'] / h:.4f}), ell_s = {pv['ell_s']:.5e} (ell_s/h = {pv['ell_s'] / h:.4f}), m = {pv['ell_s'] / pv['xi_g']:.3f}"]
    for n, (mlo, mhi, wlo, whi) in worst.items():
        msg.append(f'{n}: min(choice - lo) = {mlo:.3e} m at {wlo}; min (hi - choice)/choice = {mhi:.4f} at {whi}')
    nu = pv['N_f'] * (pv['L_x'] / h + 2) * (pv['L_y'] / h + 2)
    bth = pv['ell_s'] * math.log(pv['ell_s'] / (h / 2))
    msg.append(f'unknowns at h: {nu:.1f} (N_u = {pv["N_u"]:.0f}); b_th = ell_s ln(2 ell_s/h) = {bth:.3e} m <= b_min {pv["b_min"]:.1e}: {bth <= pv["b_min"]}')
    print('BOUNDS:', ' ; '.join(msg))


# ---------------------------------------------------------------- output contract
def check_contract():
    pv = param_values()
    tc = {k: parse(v) for k, v in M['to_contract'].items()}
    fc = {k: parse(v) for k, v in M['from_contract'].items()}
    err = 0.0
    frac_ok = True
    for ps in [0.05, 0.3, 0.49, 0.51, 0.7, 0.93, 0.999]:
        for ph in [0.0, 0.2, 0.5, 0.9, 1.0]:
            st = {'psi_s': ps, 'phi': ph, 'T': -40.0, 'rho_v': 1e-4, 'phidot': 0.0}
            c = {k: float(sp.N(v.subs(st).subs(pv))) for k, v in tc.items()}
            frac_ok &= (-1e-15 <= c['ice_fraction'] <= 1) and (-1e-15 <= c['gas_fraction'] <= 1) and c['ice_fraction'] + c['gas_fraction'] <= 1 + 1e-15
            back = {k: float(sp.N(v.subs({sp.Symbol(a): b for a, b in c.items()}).subs(pv))) for k, v in fc.items()}
            e_here = max(abs(back['psi_s'] - ps), abs(back['phi'] - ph), abs(back['T'] + 40.0), abs(back['rho_v'] - 1e-4))
            if e_here > err:
                err, where = e_here, (ps, ph)
            if ps < 0.99:
                err_mid = max(locals().get('err_mid', 0.0), e_here)
    grain = {'ice_fraction': 0.0, 'gas_fraction': 0.0, 'T': -40.0, 'rho_v': 1e-4}
    vals = {}
    for k, v in fc.items():
        val = sp.N(v.subs({sp.Symbol(a): b for a, b in grain.items()}).subs(pv))
        gv = next((f.get('grain_value') for f in M['fields'] if f['name'] == k), None)
        vals[k] = (str(val), gv)
    finite = all((v[0] not in ('nan', 'zoo', 'oo')) or v[1] is not None for v in vals.values())
    print(f'CONTRACT: round-trip max error {err:.1e} at (psi_s, phi) = {where}; for psi_s <= 0.93: {err_mid:.1e} ; fractions in [0,1] with sum <= 1: {frac_ok} ; grain point (map, grain_value): {vals} ; finite in grains: {finite}')


def check_test_ranges():
    out = []
    for temp0 in (-80.0, 0.0):
        pv = param_values(temp0, 1e-3, 1.2)
        rvs = float(sp.N(parse(M['fields'][3]['test_range'][0]).subs(pv)))
        rvs1 = float(sp.N(parse(M['fields'][3]['test_range'][1]).subs(pv)))
        TKs = [temp0 - 1e-3 + pv['T_off'], temp0 + 1e-3 + pv['T_off']]
        rv = lambda TK: pv['m_w'] * math.exp(pv['b0'] + pv['b1'] / TK + pv['b2'] * math.log(TK) + pv['b3'] * TK) / (pv['k_B'] * TK)
        Umax = max(abs(rvs / rv(TKs[1]) - 1), abs(rvs1 / rv(TKs[0]) - 1))
        lam = math.sqrt(2) * pv['W'] * pv['rho_i'] * pv['k_B'] * TKs[1] / (6 * pv['gamma_iv'] * pv['m_w'])
        out.append(f'T0={temp0}: max|U| = {Umax:.2e}, max lam_c|U| = {lam * Umax:.3f} (clip at {pv["s_cap"]}); W that reaches the clip: {pv["W"] * pv["s_cap"] / (lam * Umax):.2e} m ; sigma_v arg ~ {1 / pv["eps_v"]:.0f}')
    print('TEST RANGES:', ' ; '.join(out))


if __name__ == '__main__':
    check_schema()
    check_names()
    check_units()
    check_contract()
    check_bounds()
    check_test_ranges()
    check_s050_match()
    check_floors()
