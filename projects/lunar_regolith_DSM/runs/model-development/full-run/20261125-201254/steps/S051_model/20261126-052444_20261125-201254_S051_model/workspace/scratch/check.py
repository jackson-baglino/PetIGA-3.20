"""Checks for S051 (model.json). Run: python scratch/check.py"""
import json, math, re, itertools
import numpy as np
import sympy as sp
import pint
from scipy.integrate import quad
from scipy.optimize import brentq

ureg = pint.UnitRegistry()
Q_ = ureg.Quantity
MODEL = json.load(open('model.json'))
SCHEMA = json.load(open('inputs/model_format.schema.json'))
ALLOWED_FUN = {'exp': sp.exp, 'log': sp.log, 'sqrt': sp.sqrt, 'tanh': sp.tanh, 'sinh': sp.sinh, 'cosh': sp.cosh,
               'sin': sp.sin, 'cos': sp.cos, 'Abs': sp.Abs, 'Max': sp.Max, 'Min': sp.Min, 'pi': sp.pi}
FIELDS = [f['name'] for f in MODEL['fields']]
AUX = [a['name'] for a in MODEL['aux']]
PARAMS = {p['name']: p for p in MODEL['params']}
FUNCS = [f['name'] for f in MODEL['functions']]
CONTRACT = ['ice_fraction', 'gas_fraction', 'T', 'rho_v']


def field_names():
    n = []
    for u in FIELDS:
        n += [u, u + '_t', 'grad_%s_x' % u, 'grad_%s_y' % u, 'grad_%s_z' % u]
    for a in AUX:
        n += [a, 'grad_%s_x' % a, 'grad_%s_y' % a, 'grad_%s_z' % a]
    return n


def parse(s, names):
    loc = {k: sp.Symbol(k) for k in names}
    loc.update(ALLOWED_FUN)
    return sp.sympify(s, locals=loc)


# ------------------------------------------------------------------ schema
def check_schema():
    errs = []
    name_re = re.compile(r'^[A-Za-z][A-Za-z0-9_]{0,47}$')
    top = SCHEMA['properties']
    for k in SCHEMA['required']:
        if k not in MODEL:
            errs.append('missing ' + k)
    for k in MODEL:
        if k not in top:
            errs.append('extra top key ' + k)
    if not re.match(top['name']['pattern'], MODEL['name']):
        errs.append('model name')
    fprops = top['fields']['items']['properties']
    for f in MODEL['fields']:
        for k in f:
            if k not in fprops:
                errs.append('field key ' + k)
        for k in ['name', 'units', 'test_range']:
            if k not in f:
                errs.append('field missing ' + k)
        if not name_re.match(f['name']):
            errs.append('field name ' + f['name'])
    pprops = top['params']['items']['properties']
    for p in MODEL['params']:
        for k in p:
            if k not in pprops:
                errs.append('param key %s in %s' % (k, p['name']))
        kinds = [k for k in ['value', 'from', 'condition', 'resolution'] if k in p]
        if len(kinds) != 1:
            errs.append('param oneOf ' + p['name'])
        if 'resolution' in p:
            r = p['resolution']
            for k in ['bounds', 'choice', 'elements_per_length', 'derived_in']:
                if k not in r:
                    errs.append('resolution missing %s %s' % (k, p['name']))
            for k in r:
                if k not in pprops['resolution']['properties']:
                    errs.append('resolution extra ' + k)
        if 'condition' in p and p['condition'] not in ['alpha_c', 'theta']:
            errs.append('condition enum')
        if not name_re.match(p['name']):
            errs.append('param name ' + p['name'])
    for f in MODEL['functions']:
        for k in f:
            if k not in ['name', 'units', 'description', 'expr']:
                errs.append('function key ' + k)
    for k, e in MODEL['equations'].items():
        if k not in FIELDS:
            errs.append('equation for unknown field ' + k)
        for kk in e:
            if kk not in ['F0', 'F1', 'F1x', 'F1y', 'F1z', 'description']:
                errs.append('eq key ' + kk)
    if set(MODEL['equations']) != set(FIELDS):
        errs.append('one equation per field')
    if set(MODEL['to_contract']) != set(CONTRACT):
        errs.append('to_contract keys')
    if set(MODEL['from_contract']) != set(FIELDS):
        errs.append('from_contract keys')
    if 'pore_mask' not in AUX:
        errs.append('pore_mask')
    lens = []
    def walk(o):
        if isinstance(o, str):
            lens.append(len(o))
        elif isinstance(o, dict):
            [walk(v) for k, v in o.items() if k != 'description']
        elif isinstance(o, list):
            [walk(v) for v in o]
    walk(MODEL['equations']); walk(MODEL['functions']); walk(MODEL['to_contract']); walk(MODEL['from_contract'])
    names = FIELDS + AUX + list(PARAMS) + FUNCS
    dup = [n for n in set(names) if names.count(n) > 1]
    print('SCHEMA: errors', errs, '; duplicate names', dup, '; longest expression', max(lens), 'chars (limit 6000)')


# ------------------------------------------------------------------ names, reserved words, bare numbers
def check_names():
    base = field_names() + list(PARAMS) + ['x', 'y', 'z', 't']
    undeclared, floats = [], []
    known = list(base)
    for f in MODEL['functions']:
        e = parse(f['expr'], known)
        bad = [str(s) for s in e.free_symbols if str(s) not in known]
        undeclared += bad
        floats += [(f['name'], str(a)) for a in e.atoms(sp.Float)]
        known.append(f['name'])
    for k, eq in MODEL['equations'].items():
        for kk in ['F0', 'F1']:
            if kk in eq:
                for c in 'xyz':
                    e = parse(eq[kk].replace('_i', '_' + c) if kk == 'F1' else eq[kk], known)
                    undeclared += [str(s) for s in e.free_symbols if str(s) not in known]
                    floats += [(k, str(a)) for a in e.atoms(sp.Float)]
                if kk == 'F1':
                    e = parse(eq[kk].replace('_i', '_x'), known)
                    tder = [str(s) for s in e.free_symbols if str(s).endswith('_t') and str(s)[:-2] in FIELDS]
                    if tder:
                        undeclared.append('time derivative in F1: %s' % tder)
    cn = [n for n in base if not n.startswith('grad_')] + CONTRACT
    for k, s in MODEL['to_contract'].items():
        e = parse(s, [n for n in FIELDS + AUX + list(PARAMS) + ['x', 'y', 'z']])
        undeclared += [str(v) for v in e.free_symbols if str(v) not in FIELDS + AUX + list(PARAMS)]
        floats += [('to_' + k, str(a)) for a in e.atoms(sp.Float)]
    for k, s in MODEL['from_contract'].items():
        e = parse(s, CONTRACT + AUX + list(PARAMS))
        undeclared += [str(v) for v in e.free_symbols if str(v) not in CONTRACT + AUX + list(PARAMS)]
        floats += [('from_' + k, str(a)) for a in e.atoms(sp.Float)]
    declared = FIELDS + AUX + list(PARAMS) + FUNCS
    reserved = []
    for n in declared:
        try:
            v = sp.sympify(n)
            if not isinstance(v, sp.Symbol) or n in dir(sp):
                reserved.append(n)
        except Exception:
            reserved.append(n)
    clash = [f + '_t' for f in FIELDS if f + '_t' in declared]
    print('NAMES: undeclared', sorted(set(undeclared)), '; reserved', reserved, '; field_t clashes', clash,
          '; bare non-integer numbers in expressions', floats)


# ------------------------------------------------------------------ pint evaluator
def qeval(e, env):
    if isinstance(e, sp.Symbol):
        return env[str(e)]
    if e is sp.pi:
        return math.pi
    if isinstance(e, sp.Number):
        return float(e)
    if isinstance(e, sp.Add):
        vals = [qeval(a, env) for a in e.args]
        tot = vals[0]
        for v in vals[1:]:
            tot = tot + v
        return tot
    if isinstance(e, sp.Mul):
        tot = 1.0
        for a in e.args:
            tot = tot * qeval(a, env)
        return tot
    if isinstance(e, sp.Pow):
        b = qeval(e.args[0], env)
        p = qeval(e.args[1], env)
        if isinstance(p, pint.Quantity):
            p = p.to('dimensionless').magnitude
        return b ** p
    fname = type(e).__name__
    args = [qeval(a, env) for a in e.args]
    if fname in ('exp', 'log', 'sin', 'cos', 'tanh', 'sinh', 'cosh'):
        a = args[0]
        if isinstance(a, pint.Quantity):
            a = a.to('dimensionless').magnitude
        return getattr(np, fname)(a)
    if fname == 'Abs':
        return abs(args[0])
    if fname in ('Max', 'Min'):
        nz = [a for a in args if isinstance(a, pint.Quantity)]
        if nz:
            u = nz[0].to_base_units().units
            mags = []
            for a in args:
                if isinstance(a, pint.Quantity):
                    mags.append(a.to(u).magnitude)
                else:
                    if a != 0 and not Q_(1, u).dimensionless:
                        raise pint.DimensionalityError(u, 'dimensionless')
                    mags.append(a)
            m = max(mags) if fname == 'Max' else min(mags)
            return Q_(m, u)
        return max(args) if fname == 'Max' else min(args)
    raise ValueError('unknown ' + fname)


def unit_of(s):
    return ureg(s).units if s != '1' else ureg.dimensionless


FIELD_UNITS = {f['name']: f['units'] for f in MODEL['fields']}


def base_env(cond, state, h_override=None):
    """cond: temp0 (C), alpha_c, theta (rad); state: dict of field values and grads (floats, SI)."""
    env = {}
    for n, p in PARAMS.items():
        u = unit_of(p['units'])
        if 'value' in p:
            env[n] = Q_(p['value'], u)
    if h_override:
        env['h_m'] = Q_(h_override, 'm')
    env['temp0'] = Q_(cond['temp0'], 'K')
    env['alpha_c'] = Q_(cond['alpha_c'], 'dimensionless')
    env['theta'] = Q_(cond['theta'], 'radian')
    for n, p in PARAMS.items():
        if 'resolution' in p:
            env[n] = qeval(parse(p['resolution']['choice'], list(env)), env).to('m')
    for u in FIELDS:
        un = unit_of(FIELD_UNITS[u])
        env[u] = Q_(state[u], un)
        env[u + '_t'] = Q_(state.get(u + '_t', 0.0), un / ureg.s)
        for c in 'xyz':
            env['grad_%s_%s' % (u, c)] = Q_(state.get('grad_%s_%s' % (u, c), 0.0), un / ureg.m)
    env['pore_mask'] = Q_(state.get('pore_mask', 1.0), 'dimensionless')
    for c in 'xyz':
        env['grad_pore_mask_' + c] = Q_(state.get('grad_pore_mask_' + c, 0.0), '1/m')
    for f in MODEL['functions']:
        env[f['name']] = qeval(parse(f['expr'], list(env)), env)
    return env


def eq_terms(env):
    out = {}
    for k, eq in MODEL['equations'].items():
        F0 = qeval(parse(eq['F0'], list(env)), env)
        F1 = [qeval(parse(eq['F1'].replace('_i', '_' + c), list(env)), env) if 'F1' in eq else None for c in 'xyz']
        out[k] = (F0, F1)
    return out


EXPECT = {'psi_s': 'dimensionless', 'dphi': '1/s', 'phi': 'dimensionless', 'rho_v': 'kg/m^3/s', 'T': 'W/m^3'}


def typical_state(cond, rv_factor=1.003):
    TK = cond['temp0'] + 273.15
    rvs = 2.9915e-26 * math.exp(9.550426 - 5723.265 / TK + 3.53068 * math.log(TK) - 0.00728332 * TK) / (1.380649e-23 * TK)
    return {'psi_s': 0.8, 'dphi': 2e-5, 'phi': 0.4, 'rho_v': rvs * rv_factor, 'T': cond['temp0'] + 0.003,
            'phi_t': 2e-5, 'rho_v_t': rvs * 1e-4, 'T_t': 1e-4,
            'grad_psi_s_x': 3e5, 'grad_psi_s_y': -1e5, 'grad_phi_x': 2e6, 'grad_phi_y': 1e6,
            'grad_rho_v_x': rvs * 1e3, 'grad_rho_v_y': -rvs * 5e2, 'grad_T_x': 1e4, 'grad_T_y': -2e3, 'pore_mask': 1.0}


def check_units():
    cond = {'temp0': -40.0, 'alpha_c': 1e-3, 'theta': 1.2}
    env = base_env(cond, typical_state(cond))
    fbad = []
    for f in MODEL['functions']:
        q = env[f['name']]
        q = q if isinstance(q, pint.Quantity) else Q_(q, 'dimensionless')
        if q.dimensionality != Q_(1, unit_of(f['units'])).dimensionality:
            fbad.append((f['name'], str(q.units), f['units']))
    out = []
    terms = eq_terms(env)
    for k, (F0, F1) in terms.items():
        F0q = F0 if isinstance(F0, pint.Quantity) else Q_(F0, 'dimensionless')
        ok0 = F0q.dimensionality == Q_(1, EXPECT[k]).dimensionality
        ok1 = True
        if F1[0] is not None:
            for c in F1:
                cq = c if isinstance(c, pint.Quantity) else Q_(c, 'dimensionless')
                ok1 &= (cq / ureg.m).dimensionality == Q_(1, EXPECT[k]).dimensionality
        out.append('%s: F0 %s, div F1 %s [%s]' % (k, 'ok' if ok0 else 'BAD', 'ok' if ok1 else 'BAD', EXPECT[k]))
    # every term of each F0 separately
    termbad = []
    for k, eq in MODEL['equations'].items():
        e = sp.expand(parse(eq['F0'], list(env)), deep=False)
        for a in sp.Add.make_args(e):
            q = qeval(a, env)
            q = q if isinstance(q, pint.Quantity) else Q_(q, 'dimensionless')
            if q.dimensionality != Q_(1, EXPECT[k]).dimensionality:
                termbad.append((k, str(a)))
    pbad = []
    for n, p in PARAMS.items():
        try:
            unit_of(p['units'])
        except Exception:
            pbad.append(n)
    print('UNITS: functions with wrong units', fbad, '; unparsable param units', pbad, '; ' + ' ; '.join(out),
          '; F0 terms with wrong units', termbad)


# ------------------------------------------------------------------ comparison with S050
def numeric_params(cond, eps_zero):
    env = base_env(cond, typical_state(cond))
    vals = {}
    for n, p in PARAMS.items():
        v = env[n]
        vals[n] = float(v.to_base_units().magnitude) if isinstance(v, pint.Quantity) else float(v)
    vals['temp0'] = cond['temp0']
    vals['T_C0'] = 273.15
    vals['T_m'] = 0.0
    if eps_zero:
        vals['eps_grad'] = 0.0
        vals['eps_fl'] = 0.0
    return vals


def my_residuals(vals, conc):
    """conc: dict name -> sympy expr in x,y,z,t for fields (my names) and pore_mask."""
    x, y, z, t = sp.symbols('x y z t')
    sub = {}
    for u in FIELDS:
        sub[u] = conc[u]
        sub[u + '_t'] = sp.diff(conc[u], t)
        for c, X in zip('xyz', (x, y, z)):
            sub['grad_%s_%s' % (u, c)] = sp.diff(conc[u], X)
    sub['pore_mask'] = conc['pore_mask']
    for c, X in zip('xyz', (x, y, z)):
        sub['grad_pore_mask_' + c] = sp.diff(conc['pore_mask'], X)
    for n, v in vals.items():
        sub[n] = sp.Float(v, 30)
    sub['x'], sub['y'], sub['z'], sub['t'] = x, y, z, t
    for f in MODEL['functions']:
        sub[f['name']] = parse(f['expr'], list(sub)).subs({sp.Symbol(k): v for k, v in sub.items()}, simultaneous=True)
    R = {}
    for k, eq in MODEL['equations'].items():
        F0 = parse(eq['F0'], list(sub)).subs({sp.Symbol(kk): v for kk, v in sub.items()}, simultaneous=True)
        div = 0
        if 'F1' in eq:
            for c, X in zip('xyz', (x, y, z)):
                F1c = parse(eq['F1'].replace('_i', '_' + c), list(sub)).subs({sp.Symbol(kk): v for kk, v in sub.items()}, simultaneous=True)
                div += sp.diff(F1c, X)
        R[k] = F0 - div
    return R


def s050_residuals(vals, conc_K):
    x, y, z, t = sp.symbols('x y z t')
    d = json.load(open('inputs/S050_answer.json'))
    TT, RV, PT, PP = sp.symbols('TT RV PT PP')
    n = {k: sp.Float(v, 30) for k, v in vals.items()}
    rvs = lambda T: n['m_w'] * sp.exp(n['mk_b0'] + n['mk_b1'] / T + n['mk_b2'] * sp.log(T) + n['mk_b3'] * T) / (n['k_B'] * T)
    Dv = lambda T: n['D_M'] * (n['p_M'] / n['p_gas']) * (T / n['T_M']) ** n['n_M']
    lam = lambda T: sp.sqrt(2) * n['W'] * n['rho_i'] * n['k_B'] * T / (6 * n['gamma_iv'] * n['m_w'])
    t41 = lambda T: n['W'] ** 2 * n['k_B'] * n['rho_i'] * (n['W'] * n['a_k'] * (n['rho_i'] - rvs(T)) / Dv(T)
                                                            + sp.sqrt(2 * sp.pi) * sp.sqrt(n['m_w']) * n['rho_i'] * sp.sqrt(1 / T) / (n['alpha_c'] * sp.sqrt(n['k_B']))) * T / (n['gamma_iv'] * n['m_w'] * rvs(T))
    sbar = lambda T, R: sp.Min(sp.Max(lam(T) * (R / rvs(T) - 1), -sp.Rational(1, 2)), sp.Rational(1, 2))
    Qf = lambda s: -34.8477 * s ** 8 + 24.7965 * s ** 6 - 7.5986 * s ** 4 + 1.9582 * s ** 2 + 1
    m = n['ell_s'] / n['xi_g']
    loc = {
        'psi_s': sp.Lambda((x, y, z, t), conc_K['psi_s']),
        'phi_t': sp.Lambda((x, y, z, t), conc_K['dphi']),
        'phi': sp.Lambda((x, y, z, t), conc_K['phi']),
        'rho_v': sp.Lambda((x, y, z, t), conc_K['rho_v']),
        'T': sp.Lambda((x, y, z, t), conc_K['T']),
        'pore_mask': sp.Lambda((x, y, z), conc_K['pore_mask']),
        'S_sh': sp.Lambda(PP, sp.Rational(1, 2) * (2 * sp.Min(sp.Max(PP, 0), sp.Rational(1, 2))) ** m
                          - sp.Rational(1, 2) * (2 - 2 * sp.Max(sp.Min(PP, 1), sp.Rational(1, 2))) ** m + sp.Rational(1, 2)),
        'rho_vs': sp.Lambda(TT, rvs(TT)), 'D_v': sp.Lambda(TT, Dv(TT)), 'lam_c': sp.Lambda(TT, lam(TT)),
        'tau_phi': sp.Lambda((TT, RV), t41(TT) / Qf(sbar(TT, RV))),
        'sigma_v': sp.Lambda((RV, TT), sp.Min(1, RV / (n['eps_v'] * rvs(TT)))),
        'G_lim': sp.Lambda((PT, RV, TT), sp.Max(0, n['eps_v'] * rvs(TT) / RV - 1) * sp.Max(PT, 0)),
        'cos_theta': sp.cos(n['theta']), 'T_0': n['temp0'] + n['T_C0'], 'a_at': 1 / sp.sqrt(2),
        'C_g': n['p_gas'] * n['M_a'] * n['c_a'] / (n['N_A'] * n['k_B'] * (n['temp0'] + n['T_C0'])),
        'x': x, 'y': y, 'z': z, 't': t,
    }
    for k in ['ell_s', 'W', 'delta_w', 'rho_i', 'L_sub', 'k_a', 'k_i', 'k_r', 'c_i', 'c_r', 'rho_r', 'k_B', 'gamma_iv', 'm_w', 'alpha_c', 'xi_g']:
        loc[k] = n[k]
    tup = sp.sympify(d['result_expr'], locals=loc)
    return [sp.Expr.doit(tup[i]) for i in range(5)]


def check_s050():
    x, y, z, t = sp.symbols('x y z t')
    L = sp.Float(2e-6, 30)
    out = []
    for case in ['normal', 'limiter']:
        cond = {'temp0': -40.0, 'alpha_c': 1e-3, 'theta': 1.2}
        TK0 = cond['temp0'] + 273.15
        rvs0 = 2.9915e-26 * math.exp(9.550426 - 5723.265 / TK0 + 3.53068 * math.log(TK0) - 0.00728332 * TK0) / (1.380649e-23 * TK0)
        TK = TK0 + sp.Float(0.05) * sp.sin(x / L) * sp.sin(y / L + 1) + sp.Float(0.02) * sp.cos(z / L) + sp.Float(1e-3) * t
        amp = 1 if case == 'normal' else 1e-4
        conc = {
            'psi_s': sp.Float(0.75) + sp.Float(0.15) * sp.sin(x / L) * sp.cos(y / L + sp.Float(0.2)) + sp.Float(0.05) * sp.cos(z / L),
            'dphi': sp.Float(1e-5) * (1 + sp.Float(0.5) * sp.cos(x / L - y / L + z / L)),
            'phi': sp.Float(0.5) + sp.Float(0.3) * sp.sin(x / L + y / (2 * L) + z / (3 * L) + t / 100),
            'rho_v': sp.Float(rvs0 * amp, 30) * (1 + sp.Float(0.004 if case == 'normal' else 0.3) * sp.cos(x / L + 2 * y / L - z / L) + sp.Float(1e-4) * t),
            'pore_mask': sp.Float(0.8) + sp.Float(0.1) * sp.sin(2 * x / L + y / L),
        }
        mine = dict(conc); mine['T'] = TK - 273.15
        s050 = dict(conc); s050['T'] = TK
        names = ['psi_s', 'dphi', 'phi', 'rho_v', 'T']
        for eps_zero in (True, False):
            vals = numeric_params(cond, eps_zero)
            Rm = my_residuals(vals, mine)
            Rs = s050_residuals(vals, s050)
            pts = [(0.3, 0.7, 0.2, 0.0), (1.1, -0.4, 0.5, 3.0)]
            rel = []
            for i, k in enumerate(names):
                worst = 0
                for p in pts:
                    sb = {x: p[0] * L, y: p[1] * L, z: p[2] * L, t: p[3]}
                    a = sp.N(Rm[k].subs(sb), 25)
                    b = sp.N(Rs[i].subs(sb), 25)
                    worst = max(worst, float(abs(a - b) / max(abs(a), abs(b), 1e-300)))
                rel.append('%s %.1e' % (k, worst))
            out.append('%s, eps %s: %s' % (case, 'off' if eps_zero else 'on', ', '.join(rel)))
    print('S050 COMPARISON (relative difference of residuals at 2 points): ' + ' ; '.join(out))


# ------------------------------------------------------------------ resolution bounds over the conditions
def check_bounds():
    fails, rows = [], []
    for th_deg in [20, 30, 45, 60, 89.9, 90, 120, 150, 160]:
        for temp0 in [-80, 0]:
            for a in [1e-4, 1]:
                cond = {'temp0': temp0, 'alpha_c': a, 'theta': math.radians(th_deg)}
                env = base_env(cond, typical_state(cond))
                for n in ['W', 'xi_g', 'ell_s']:
                    r = PARAMS[n]['resolution']
                    lo = qeval(parse(r['bounds'][0], list(env)), env).to('m').magnitude
                    hi = qeval(parse(r['bounds'][1], list(env)), env).to('m').magnitude
                    ch = env[n].to('m').magnitude
                    if not (lo <= ch * (1 + 1e-12) and ch <= hi * (1 + 1e-12)):
                        fails.append((n, th_deg, temp0, a, lo, ch, hi))
                    if th_deg in (20, 90) and temp0 == 0 and a == 1:
                        rows.append('%s(%g deg): [%.4g, %.4g] choice %.4g um' % (n, th_deg, lo * 1e6, hi * 1e6, ch * 1e6))
    env = base_env({'temp0': -40, 'alpha_c': 1e-3, 'theta': 1.0}, typical_state({'temp0': -40}))
    h = env['h_m'].to('m').magnitude
    epl = {n: env[n].to('m').magnitude / PARAMS[n]['resolution']['elements_per_length'] / h for n in ['W', 'xi_g', 'ell_s']}
    print('BOUNDS: failures', fails, '; ' + ' ; '.join(rows), '; h from each mesh rule / h_m:', {k: round(v, 4) for k, v in epl.items()},
          '; m = ell_s/xi_g = %.4f' % (env['ell_s'] / env['xi_g']).to('').magnitude)


# ------------------------------------------------------------------ minimum feature sizes in resolution lengths
def check_features():
    v = {n: p['value'] for n, p in PARAMS.items() if 'value' in p}
    W = v['c_W'] * v['h_m']; xi = v['c_xi'] * v['h_m']; ls = math.sqrt(v['h_m'] / v['kappa_gmax'])
    th = math.radians(20)
    f = {}
    f['ell_T (heat, W)'] = (2 * v['J_k'] * (1 - v['k_a'] / v['k_i']) / v['eps_q'], 'W', W)
    f['ell_T (GT offset, W)'] = (2 * v['G_g'] / v['eps_q'], 'W', W)
    f['ell_T (heat, xi_g)'] = (2 * v['m_ra'] / v['eps_q'], 'xi_g', xi)
    f['b_min (leak)'] = (v['x_leak'], 'xi_g', xi)
    f['R_min (curvature)'] = (1 / math.sqrt(v['eps_chi']), 'W', W)
    f['1/kappa_gmax'] = (1 / v['eps_kg'], 'xi_g', xi)
    f['ell_c (Yu, 20/160 deg)'] = (v['C_Y'] / (v['eps_th'] * math.sin(th)), 'xi_g', xi)
    cf_xi = abs(math.cos(th)) / (v['eps_c'] * math.sin(th)); cf_W = v['c_foot'] / (v['eps_c'] * math.sin(th))
    dg = v['h_m'] / 2
    bth = brentq(lambda b: b / 2 - ls * math.acosh(math.exp(b / (2 * ls)) / 2) - dg, 1.4 * ls, 20 * ls)
    parts = ['%s >= %.2f %s = %.3f um' % (k, c, u, c * L * 1e6) for k, (c, u, L) in f.items()]
    parts.append('ell_c (foot, 20/160 deg) >= %.2f xi_g + %.2f W = %.3f um' % (cf_xi, cf_W, (cf_xi * xi + cf_W * W) * 1e6))
    parts.append('b (thin feature) >= b_th = %.3f ell_s = %.3f um' % (bth / ls, bth * 1e6))
    print('FEATURES: ' + ' ; '.join(parts))


# ------------------------------------------------------------------ finiteness over conditions and grain states
def check_finite():
    bad, n = [], 0
    for temp0 in [-80, -40, 0]:
        for a in [1e-4, 1e-3, 1]:
            for th in [math.radians(20), math.radians(90), math.radians(160)]:
                cond = {'temp0': temp0, 'alpha_c': a, 'theta': th}
                ts = typical_state(cond)
                grain = {k: 0.0 for k in ts}; grain['T'] = temp0; grain['pore_mask'] = 0.0
                over = dict(ts); over['psi_s'] = -0.05; over['phi'] = 1.0; over['rho_v'] = 0.0
                for st in (ts, grain, over):
                    env = base_env(cond, st)
                    for k, (F0, F1) in eq_terms(env).items():
                        vals = [F0] + [c for c in F1 if c is not None]
                        for q in vals:
                            m = q.to_base_units().magnitude if isinstance(q, pint.Quantity) else q
                            n += 1
                            if not np.isfinite(m):
                                bad.append((temp0, a, th, k))
                    tp = env['tau_phi'].to('s').magnitude
                    if not tp > 0:
                        bad.append(('tau<=0', temp0, a))
    print('FINITE: %d values evaluated (typical, grain psi_s=phi=rho_v=0 with zero gradients, overshoot psi_s=-0.05 phi=1 rho_v=0); non-finite or tau_phi<=0:' % n, bad)


# ------------------------------------------------------------------ contract round trip and grain values
def contract_eval(cond, st):
    env = base_env(cond, st)
    out = {}
    for k, s in MODEL['to_contract'].items():
        q = qeval(parse(s, list(env)), env)
        out[k] = q.to_base_units().magnitude if isinstance(q, pint.Quantity) else q
    return out, env


def from_eval(cond, c, pm):
    env = base_env(cond, typical_state(cond))
    for k in ['ice_fraction', 'gas_fraction']:
        env[k] = Q_(c[k], 'dimensionless')
    env['T'] = Q_(c['T'], 'K'); env['rho_v'] = Q_(c['rho_v'], 'kg/m^3'); env['pore_mask'] = Q_(pm, '')
    res = {}
    for f in MODEL['fields']:
        if pm == 0 and 'grain_value' in f:
            s = str(f['grain_value'])
        else:
            s = MODEL['from_contract'][f['name']]
        q = qeval(parse(s, list(env)), env)
        res[f['name']] = q.to_base_units().magnitude if isinstance(q, pint.Quantity) else q
    return res


def check_contract():
    cond = {'temp0': -40, 'alpha_c': 1e-3, 'theta': 1.2}
    rng = np.random.default_rng(1)
    err, err_deep, psi_at_worst = 0, 0, None
    for _ in range(200):
        st = typical_state(cond)
        st['psi_s'] = rng.uniform(0.0, 1.0); st['phi'] = rng.uniform(0, 1)
        c, env = contract_eval(cond, st)
        back = from_eval(cond, c, 1.0)
        e = max(abs(back['psi_s'] - st['psi_s']), abs(back['phi'] - st['phi']))
        psi = env['psi_w'].magnitude if isinstance(env['psi_w'], pint.Quantity) else env['psi_w']
        if min(psi, 1 - psi) >= 1e-9:
            err = max(err, e)
        elif e > err_deep:
            err_deep, psi_at_worst = e, psi
        assert 0 <= c['ice_fraction'] <= 1 and 0 <= c['gas_fraction'] <= 1 and c['ice_fraction'] + c['gas_fraction'] <= 1 + 1e-15
    grain = from_eval(cond, {'ice_fraction': 0.0, 'gas_fraction': 0.0, 'T': -40.0, 'rho_v': 1e-7}, 0.0)
    nograinmask = from_eval(cond, {'ice_fraction': 0.0, 'gas_fraction': 0.0, 'T': -40.0, 'rho_v': 1e-7}, 0.3)
    over = from_eval(cond, {'ice_fraction': 0.9, 'gas_fraction': 0.0, 'T': -40.0, 'rho_v': 1e-7}, 1.0)
    print('CONTRACT: round trip max error %.1e where min(psi, 1-psi) >= 1e-9, %.1e elsewhere (worst at psi = %.15g, where psi_s is lost to rounding of psi) ; fractions in [0,1], sum <= 1 ; grain (pore_mask=0) ->' % (err, err_deep, psi_at_worst or 0),
          {k: round(v, 6) for k, v in grain.items()}, '; ice+gas=0 at pore_mask=0.3 ->', {k: round(v, 6) for k, v in nograinmask.items()},
          '; ice 0.9 > w -> phi =', over['phi'])


# ------------------------------------------------------------------ initial mapping: mass effects
def check_initial_mass():
    xi = 0.7129 * 1.6518e-7; dw = 1e-6
    psi = lambda d: 0.5 * math.exp(d / xi) if d < 0 else 1 - 0.5 * math.exp(-d / xi)
    w = lambda d: dw + (1 - dw) * psi(d)
    loss = quad(lambda d: 1 - min(1.0, w(d)), 0, 60 * xi)[0]
    Phi = lambda s: 1 / (1 + math.exp(math.sqrt(2) * s))
    rows = []
    for R_W in [5, 10, 20, 40]:
        W = 1.0; R = R_W * W
        dA = quad(lambda r: 2 * math.pi * r * (Phi((r - R) / W) - (1.0 if r < R else 0.0)), 0, R + 40 * W, points=[R], limit=400)[0]
        rows.append('R/W=%d: dA/A=%.5f vs pi^2/6 (W/R)^2=%.5f' % (R_W, dA / (math.pi * R ** 2), math.pi ** 2 / 6 / R_W ** 2))
    print('INITIAL MASS: flat-wall deficit of phi0 = Min(1, f/w) with f = 1 in the pore: %.4f xi_g (expected (1-delta_w)/2) ; sharp disk relaxed to the W profile: %s'
          % (loss / xi, ' ; '.join(rows)))


# ------------------------------------------------------------------ regularization errors
def check_regularization():
    out = []
    for eps in [1e-6, 1e-3]:
        m = 5.457
        S1 = lambda p: m * (2 * p) ** (m - 1) if p < 0.5 else m * (2 - 2 * p) ** (m - 1)
        # flat wall, ell = 1: psi_s = e^d/2 (d<0), g = l|psi_s'| = psi_s ; 1 - e^-d/2 (d>0), g = 1 - psi_s
        def integrand(d, reg):
            ps = 0.5 * math.exp(d) if d < 0 else 1 - 0.5 * math.exp(-d)
            g = ps if d < 0 else 1 - ps
            gg = math.sqrt(g * g + eps * eps) if reg else g
            return S1(ps) * gg
        exact = quad(lambda d: integrand(d, False), -60, 0)[0] + quad(lambda d: integrand(d, False), 0, 60)[0]
        regd = quad(lambda d: integrand(d, True), -60, 0, limit=400)[0] + quad(lambda d: integrand(d, True), 0, 60, limit=400)[0]
        # anti-trapping: integral of |phi'| g/sqrt(g^2+eps^2) over the Phi profile, W = 1
        dPhi = lambda s: math.sqrt(2) * math.exp(math.sqrt(2) * s) / (1 + math.exp(math.sqrt(2) * s)) ** 2
        at = quad(lambda s: dPhi(s) * (1 - dPhi(s) / math.sqrt(dPhi(s) ** 2 + eps ** 2)), -40, 40, limit=400, points=[0])[0]
        out.append('eps=%g: wetting integral %.6f (exact %.6f), rel change %.2e (2m/(m-1) eps = %.2e) ; anti-trapping rel change %.2e (sqrt2 eps = %.2e)'
                   % (eps, regd, exact, regd / exact - 1, 2 * m / (m - 1) * eps, at, math.sqrt(2) * eps))
    print('REGULARIZATION: ' + ' ; '.join(out))


if __name__ == '__main__':
    check_schema()
    check_names()
    check_units()
    check_bounds()
    check_features()
    check_finite()
    check_contract()
    check_initial_mass()
    check_regularization()
    check_s050()
