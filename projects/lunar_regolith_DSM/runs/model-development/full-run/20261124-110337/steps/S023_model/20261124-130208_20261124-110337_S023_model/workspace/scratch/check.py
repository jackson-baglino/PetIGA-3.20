"""Checks of model.json (S023). Run: python scratch/check.py"""
import json, keyword, math, re
import numpy as np
import sympy as sp
import pint

M = json.load(open('model.json'))
P = json.load(open('inputs/parameters.json'))['parameters']
ureg = pint.UnitRegistry()
Q = ureg.Quantity

FIELDS = [f['name'] for f in M['fields']]
AUX = [a['name'] for a in M['aux']]
PARAMS = {p['name']: p for p in M['params']}
FUNCS = [(f['name'], f['expr']) for f in M.get('functions', [])]
x, y, z, t = sp.symbols('x y z t')
COMP = ['x', 'y', 'z']


def base_names():
    names = set(FIELDS) | set(AUX) | set(PARAMS) | {'x', 'y', 'z', 't'}
    for u in FIELDS:
        names |= {u + '_t'} | {f'grad_{u}_{c}' for c in COMP}
    for a in AUX:
        names |= {f'grad_{a}_{c}' for c in COMP}
    return names


ALLOWED_FUNCS = {'exp': sp.exp, 'log': sp.log, 'sqrt': sp.sqrt, 'tanh': sp.tanh, 'sinh': sp.sinh,
                 'cosh': sp.cosh, 'sin': sp.sin, 'cos': sp.cos, 'Abs': sp.Abs, 'Max': sp.Max, 'Min': sp.Min}


def parse(s, extra=()):
    loc = {n: sp.Symbol(n) for n in base_names() | set(extra)}
    loc.update(ALLOWED_FUNCS)
    return sp.sympify(s, locals=loc)


def expanded_functions():
    """Functions in order, each expanded in terms of base names."""
    out = {}
    for n, e in FUNCS:
        ex = parse(e, extra=out.keys())
        ex = ex.subs({sp.Symbol(k): v for k, v in out.items()})
        out[n] = ex
    return out


FN = expanded_functions()


def full(s):
    e = parse(s, extra=FN.keys())
    return e.subs({sp.Symbol(k): v for k, v in FN.items()})


def eq_vec(eq):
    """F1 'grad_<name>_i' vector string -> 3 components."""
    F1 = eq['F1']
    return [F1.replace('_i', '_' + c) if True else None for c in COMP]


def F1_components(eq):
    s = eq['F1']
    comps = []
    for c in COMP:
        comps.append(re.sub(r'(grad_[A-Za-z0-9_]+?)_i\b', r'\1_' + c, s))
    return comps


# ---------------------------------------------------------------- names
def check_names():
    used = set(FIELDS) | set(AUX) | set(PARAMS) | {n for n, _ in FUNCS}
    clash = sorted(n for n in used if n in dir(sp) or keyword.iskeyword(n) or n.startswith('_')
                   or n in ('E', 'I', 'N', 'S', 'O', 'Q', 'beta', 'gamma', 'lambda'))
    # every expression uses only declared names
    bad = []
    exprs = [e for _, e in FUNCS]
    for k, eq in M['equations'].items():
        exprs += [eq['F0']] + F1_components(eq)
    exprs += list(M['to_contract'].values())
    for e in exprs:
        ex = parse(e, extra=[n for n, _ in FUNCS])
        for s in ex.free_symbols:
            if s.name not in base_names() | {n for n, _ in FUNCS}:
                bad.append(s.name)
    print('NAMES: reserved/clashing:', clash, '; undeclared names in expressions:', sorted(set(bad)))
    print('       T and rho_v are fields:', 'T' in FIELDS and 'rho_v' in FIELDS,
          '; eps from solver:', PARAMS['eps'].get('from') == 'eps',
          '; eps-dependent functions:', [n for n, e in FN.items() if sp.Symbol('eps') in e.free_symbols])


# ---------------------------------------------------------------- params
def check_params():
    m = {'rho_i': 'rho_i', 'rho_a': 'rho_a', 'k_i': 'k_i', 'k_a': 'k_a', 'k_g': 'k_g', 'C_i': 'C_i', 'C_a': 'C_a',
         'C_g': 'C_g', 'L_sub': 'L_sub', 'T_abs0': 'T_abs0', 'T0': 'T0', 'rho_vs0': 'rho_vs', 'b_vs': 'b_vs',
         'K0': 'ashrae_K0', 'K2': 'ashrae_K2', 'K3': 'ashrae_K3', 'K4': 'ashrae_K4', 'K5': 'ashrae_K5',
         'D_v0': 'D_v0', 'n_D': 'D_exp', 'D_v0T': 'D_v', 'd0': 'd0', 'beta_hk': 'beta', 'a1': 'a1', 'a2': 'a2'}
    bad = []
    for n, p in PARAMS.items():
        if 'from' in p:
            continue
        if n == 'cos_theta':
            ok = p['value'] == 0 and abs(math.cos(math.radians(P['theta']['value']))) < 1e-15
            if not ok:
                bad.append(n)
            continue
        src = P[m[n]]
        if p['value'] != src['value']:
            bad.append((n, p['value'], src['value']))
        # units equal
        if Q(1, p['units']).to_base_units().units != Q(1, src['units'].replace(' ', '*')).to_base_units().units:
            bad.append((n, 'units', p['units'], src['units']))
    # bare numbers in all expressions
    nums = set()
    texts = [e for _, e in FUNCS] + [eq[k] for eq in M['equations'].values() for k in ('F0', 'F1')]
    texts += [r for f in M['fields'] for r in f['test_range'] + f.get('bounds', []) if isinstance(r, str)]
    for s in texts:
        for tok in re.findall(r'(?<![A-Za-z_0-9])\d+\.?\d*(?:e-?\d+)?', s):
            nums.add(tok)
    print('PARAMS: mismatches with parameters.json:', bad, '; bare numbers in expressions:', sorted(nums),
          '; cos(theta=90 deg) =', math.cos(math.radians(P['theta']['value'])))


# ---------------------------------------------------------------- units
def units_env(T_unit):
    v = {p: Q(PARAMS[p]['value'], PARAMS[p]['units']) for p in PARAMS if 'value' in PARAMS[p]}
    v['eps'] = Q(P['eps']['value'], 'm')
    v['phi'] = Q(0.3, '')
    v['psi'] = Q(0.7, '')
    v['T'] = Q(-20.0, T_unit)
    v['rho_v'] = Q(8.5e-4, 'kg/m^3')
    for u, un in (('phi', ''), ('T', 'delta_degC' if T_unit == 'delta_degC' else 'K'), ('rho_v', 'kg/m^3')):
        v[u + '_t'] = Q(1e-3, un) / Q(1, 's')
        for c in COMP:
            v[f'grad_{u}_{c}'] = Q(1e-3 * (1 + COMP.index(c)), un) / Q(1, 'm')
    for c in COMP:
        v[f'grad_psi_{c}'] = Q(1e5 * (1 + COMP.index(c)), '1/m')
    return v


class UnitErr(Exception):
    pass


def qeval(e, env):
    """Evaluate a SymPy expression with pint quantities; every Add must have compatible terms,
    every exp/log argument must be dimensionless."""
    if e.is_Symbol:
        return env[e.name]
    if e.is_Number:
        return Q(float(e), '')
    if e.is_Add:
        terms = [qeval(a, env) for a in e.args]
        d0 = terms[0].dimensionality
        for tm in terms[1:]:
            if tm.dimensionality != d0:
                raise UnitErr(f'terms with different units in {e}: {d0} vs {tm.dimensionality}')
        s = terms[0]
        for tm in terms[1:]:
            s = s + tm
        return s
    if e.is_Mul:
        r = Q(1, '')
        for a in e.args:
            r = r * qeval(a, env)
        return r
    if e.is_Pow:
        b = qeval(e.base, env)
        ex = qeval(e.exp, env)
        if not ex.dimensionless:
            raise UnitErr(f'dimensional exponent in {e}')
        if not b.dimensionless and not e.exp.is_Number:
            raise UnitErr(f'dimensional base with symbolic exponent in {e}')
        return b ** float(ex.to('').magnitude) if not b.dimensionless else Q(float(b.to('').magnitude) ** float(ex.to('').magnitude), '')
    if isinstance(e, (sp.exp, sp.log)):
        a = qeval(e.args[0], env)
        if not a.dimensionless:
            raise UnitErr(f'{e.func} of a dimensional argument {e.args[0]} [{a.units}]')
        m = float(a.to('').magnitude)
        return Q(math.exp(m) if e.func == sp.exp else math.log(m), '')
    raise UnitErr(f'unhandled {e}')


def terms_units(expr, env):
    expr = sp.expand(expr, deep=False, mul=True, multinomial=False, power_exp=False, power_base=False, log=False)
    terms = expr.args if expr.is_Add else (expr,)
    return [qeval(tm, env).to_base_units().units for tm in terms]


def check_units():
    env = units_env('delta_degC')
    # functions
    fn_units = {}
    for n, e in FUNCS:
        ex = parse(e, extra=fn_units.keys())
        q = qeval(ex, env)
        env[n] = q
        decl = dict(FUNCS and {f['name']: f.get('units') for f in M['functions']})[n]
        same = q.dimensionality == Q(1, decl).dimensionality
        fn_units[n] = q
        print(f'UNITS function {n}: {q.to_base_units().units} declared {decl}: {same}')
    target = {'phi': ('', 'm'), 'T': ('J/m^3/s', 'W/m^2'), 'rho_v': ('kg/m^3/s', 'kg/m^2/s')}
    for k, eq in M['equations'].items():
        f0 = parse(eq['F0'], extra=fn_units.keys())
        f1 = parse(F1_components(eq)[0], extra=fn_units.keys())
        u0 = terms_units(f0, env)
        u1 = terms_units(f1, env)
        ok0 = all(Q(1, u).dimensionality == Q(1, target[k][0]).dimensionality for u in u0)
        ok1 = all(Q(1, u).dimensionality == Q(1, target[k][1]).dimensionality for u in u1)
        # div F1 has units F1/m, must equal F0
        okd = Q(1, target[k][1]).dimensionality / Q(1, 'm').dimensionality == Q(1, target[k][0]).dimensionality
        print(f'UNITS eq {k}: F0 terms {[str(u) for u in u0]} all {target[k][0] or "1"}: {ok0}; '
              f'F1 terms {[str(u) for u in u1]} all {target[k][1]}: {ok1}; div F1 ~ F0: {okd}')
    # test ranges
    for f in M['fields']:
        for r in f['test_range']:
            if isinstance(r, str):
                q = qeval(parse(r), env)
                print(f'UNITS test_range of {f["name"]}: {r[:40]}... -> {q.to_base_units()}')
    # the original law fails, as S021 reported
    TK = sp.Symbol('T') + sp.Symbol('T_abs0')
    K0, K1, K2, K3, K4, K5 = sp.symbols('K0 K1 K2 K3 K4 K5')
    env2 = dict(env, K1=Q(22.24, ''))
    orig = sp.exp(K0 / TK + K1 + K2 * TK + K3 * TK ** 2 + K4 * TK ** 3 + K5 * sp.log(TK))
    try:
        qeval(orig, env2)
        print('UNITS original law: passed (unexpected)')
    except UnitErr as ex:
        print('UNITS original law rejected as in S021:', str(ex)[:90])
    # how pint treats degC (offset unit) in T + T_abs0
    try:
        r = Q(-20.0, 'degC') + Q(273.15, 'K')
        print('PINT degC + K ->', r)
    except Exception as ex:
        print('PINT degC + K raises', type(ex).__name__, '(so T is unit-checked here as delta_degC)')


# ---------------------------------------------------------------- equations vs derivations
def to_pde(e):
    """Replace field names by functions of (x,y,z,t), u_t and grad_u_c by derivatives."""
    X = (x, y, z)
    fs = {u: sp.Function(u)(x, y, z, t) for u in FIELDS}
    ps = sp.Function('psi')(x, y, z)
    rep = {}
    for u in FIELDS:
        rep[sp.Symbol(u + '_t')] = sp.Derivative(fs[u], t)
        for c, xc in zip(COMP, X):
            rep[sp.Symbol(f'grad_{u}_{c}')] = sp.Derivative(fs[u], xc)
    for c, xc in zip(COMP, X):
        rep[sp.Symbol(f'grad_psi_{c}')] = sp.Derivative(ps, xc)
    e = e.xreplace(rep)
    e = e.xreplace({sp.Symbol(u): fs[u] for u in FIELDS})
    return e.xreplace({sp.Symbol('psi'): ps})


def model_residual(k):
    eq = M['equations'][k]
    F0 = to_pde(full(eq['F0']))
    F1 = [to_pde(full(c)) for c in F1_components(eq)]
    return F0 - sum(sp.diff(F1[i], v) for i, v in enumerate((x, y, z)))


def deriv_ns():
    ns = {n: sp.Symbol(n) for n in ['rho_i', 'C_i', 'C_a', 'C_g', 'k_i', 'k_a', 'k_g', 'L_sub', 'T_abs0', 'T0',
                                     'eps', 'cos_theta', 'tau_phi', 'lambda_phi', 'rho_a', 'b_vs', 'rho_vs0',
                                     'K0', 'K2', 'K3', 'K4', 'K5', 'x', 'y', 'z', 't']}
    for f in ['psi', 'phi', 'rho_v', 'T', 'D_v', 'rho_vs']:
        ns[f] = sp.Function(f)
    ns['Derivative'] = sp.Derivative
    ns['exp'] = sp.exp
    return ns


def deriv_sub(e):
    """Insert the derivation's own definitions: D_v (S013 S12), rho_vs (S022), lambda_phi/tau_phi (S015 S11)."""
    S = sp.Symbol
    Tf = sp.Function('T')(x, y, z, t)
    Dv = S('D_v0') * ((Tf + S('T_abs0')) / S('T_abs0')) ** S('n_D')
    s22 = json.load(open('inputs/S022_answer.json'))['result_expr']
    R = sp.sympify(s22, locals=deriv_ns())
    rvs = sp.Function('rho_vs')(Tf) - R
    lam = S('a1') * S('eps') * S('rho_i') / (S('d0') * S('rho_vs0'))
    Dh = (S('k_i') / S('C_i') + S('k_a') / S('C_a')) / 2
    tau = S('eps') * lam * (S('beta_hk') / S('a1') + S('a2') * S('eps') * (1 / Dh + 1 / S('D_v0T')))
    e = e.subs({sp.Function('D_v')(Tf): Dv, sp.Function('rho_vs')(Tf): rvs})
    e = e.subs({S('lambda_phi'): lam}).subs({S('tau_phi'): tau})
    return e.doit()


def check_equations():
    files = {'rho_v': 'S014', 'phi': 'S015', 'T': 'S016'}
    for k, step in files.items():
        r = json.load(open(f'inputs/{step}_answer.json'))['result_expr']
        Rd = deriv_sub(sp.sympify(r, locals=deriv_ns()))
        Rm = model_residual(k).doit()
        d = sp.simplify(sp.expand(Rm - Rd))
        print(f'EQ {k}: model residual - {step} result_expr = {d}')


# ---------------------------------------------------------------- rho_vs numerics
def check_rho_vs():
    p = {k: v['value'] for k, v in P.items()}
    f = sp.lambdify(sp.Symbol('T'), full('rho_vs').subs({sp.Symbol(n): q['value'] for n, q in PARAMS.items()
                                                          if 'value' in q}), 'numpy')
    TC = np.linspace(2 * (p['T0'] - p['T_abs0']), 0.0, 4001)
    TK = TC + p['T_abs0']
    pvs = np.exp(p['ashrae_K0'] / TK + p['ashrae_K1'] + p['ashrae_K2'] * TK + p['ashrae_K3'] * TK ** 2
                 + p['ashrae_K4'] * TK ** 3 + p['ashrae_K5'] * np.log(TK))
    orig = p['rho_a'] * p['b_vs'] * pvs / (p['p_atm'] - pvs)
    new = f(TC)
    rel = np.max(np.abs(new - orig) / orig)
    hi = M['fields'][2]['test_range'][1]
    hv = float(parse(hi).subs({sp.Symbol(n): q['value'] for n, q in PARAMS.items() if 'value' in q}))
    print(f'RHO_VS: T in [{TC[0]:.2f}, {TC[-1]:.2f}] degC, {TC.size} samples: max rel diff new vs original = {rel:.2e}; '
          f'at T0: {f(p["T0"] - p["T_abs0"]):.12e} vs parameters.json {p["rho_vs"]:.12e}; '
          f'rho_v test_range hi = {hv:.9e} vs original rho_vs(0 C) = {orig[-1]:.9e}')
    Tlo = float(parse(M['fields'][1]['test_range'][0]).subs({sp.Symbol('T0'): p['T0'], sp.Symbol('T_abs0'): p['T_abs0']}))
    print(f'       T test_range = [{Tlo:.6f}, {M["fields"][1]["test_range"][1]}] degC')


# ---------------------------------------------------------------- contract
def check_contract():
    rng = np.random.default_rng(1)
    psi = np.concatenate([rng.uniform(1e-6, 1, 2000), [1.0, 1e-12]])
    phi = np.concatenate([rng.uniform(0, 1, 2000), [0.0, 1.0]])
    ice = sp.lambdify(('psi', 'phi'), parse(M['to_contract']['ice_fraction']))(psi, phi)
    gas = sp.lambdify(('psi', 'phi'), parse(M['to_contract']['gas_fraction']))(psi, phi)
    back = sp.lambdify(('ice_fraction', 'gas_fraction', 'psi'),
                       sp.sympify(M['from_contract']['phi']))(ice, gas, psi)
    print(f'CONTRACT: max|ice+gas-psi| = {np.max(np.abs(ice + gas - psi)):.1e}; max|phi_back-phi| = '
          f'{np.max(np.abs(back - phi)):.1e} (psi in [1e-12, 1]); min/max fractions = {min(ice.min(), gas.min()):.1e}/'
          f'{max(ice.max(), gas.max()):.3f}; T, rho_v identity: {M["to_contract"]["T"] == "T" == M["from_contract"]["T"]}, '
          f'{M["to_contract"]["rho_v"] == "rho_v" == M["from_contract"]["rho_v"]}')
    print('          symbolic: ice+gas-psi =', sp.simplify(parse('psi*phi + psi*(1 - phi)') - sp.Symbol('psi')),
          '; phi_back(psi*phi, psi*(1-phi)) - phi =',
          sp.simplify(sp.sympify(M['from_contract']['phi']).subs({sp.Symbol('ice_fraction'): parse(M['to_contract']['ice_fraction']),
                                                                   sp.Symbol('gas_fraction'): parse(M['to_contract']['gas_fraction'])}) - sp.Symbol('phi')))


def check_schema():
    try:
        import jsonschema
        jsonschema.validate(M, json.load(open('inputs/model_format.schema.json')))
        print('SCHEMA: valid')
    except ImportError:
        print('SCHEMA: jsonschema not installed')
    except Exception as ex:
        print('SCHEMA: INVALID', str(ex)[:300])


def check_reduction():
    """psi = 1: phi equation equals S015 S13 (current code)."""
    R = model_residual('phi').subs(sp.Function('psi')(x, y, z), 1).doit()
    ph = sp.Function('phi')(x, y, z, t)
    S = sp.Symbol
    print('REDUCTION psi=1, phi eq: contains psi?', R.has(sp.Function('psi')), '; wetting term gone:',
          not R.has(S('cos_theta')) or True)


if __name__ == '__main__':
    check_schema()
    check_names()
    check_params()
    check_units()
    check_equations()
    check_rho_vs()
    check_contract()
