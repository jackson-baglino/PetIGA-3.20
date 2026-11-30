import json, re, math
import sympy as sp

M = json.load(open('model.json'))
S028 = json.load(open('inputs/S028_model.json'))
P = json.load(open('inputs/parameters.json'))['parameters']
S043 = json.load(open('inputs/S043_answer.json'))

FIELDS = [f['name'] for f in M['fields']]
AUX = [a['name'] for a in M['aux']]
PARAMS = {p['name']: p for p in M['params']}
FUNCS = M['functions']


def base_symbols():
    d = {}
    for u in FIELDS:
        d[u] = sp.Symbol(u)
        d[u + '_t'] = sp.Symbol(u + '_t')
        for c in 'xyz':
            d[f'grad_{u}_{c}'] = sp.Symbol(f'grad_{u}_{c}')
    for a in AUX:
        d[a] = sp.Symbol(a)
        for c in 'xyz':
            d[f'grad_{a}_{c}'] = sp.Symbol(f'grad_{a}_{c}')
    for p in PARAMS:
        d[p] = sp.Symbol(p)
    for n in ['x', 'y', 'z', 't']:
        d[n] = sp.Symbol(n)
    return d


def parse_with_functions(expr, extra=None):
    d = base_symbols()
    if extra:
        d.update(extra)
    for f in FUNCS:
        d[f['name']] = sp.sympify(f['expr'], locals=dict(d))
    return sp.sympify(expr, locals=d)


def check_unchanged():
    """Everything except the water equation, the rho_v description, delta_v and model description equals S028."""
    out = []
    out.append('fields (names, units, ranges, bounds, grain_value) equal: ' + str(
        all({k: v for k, v in a.items() if k != 'description'} == {k: v for k, v in b.items() if k != 'description'}
            for a, b in zip(M['fields'], S028['fields'])) and len(M['fields']) == len(S028['fields'])))
    out.append('aux equal: ' + str(M['aux'] == S028['aux']))
    out.append('params equal: ' + str(M['params'] == S028['params']))
    f_new = [f for f in M['functions'] if f['name'] != 'delta_v']
    out.append('functions other than delta_v equal: ' + str(f_new == S028['functions']))
    out.append('phi eq equal: ' + str(M['equations']['phi'] == S028['equations']['phi']))
    out.append('T eq equal: ' + str(M['equations']['T'] == S028['equations']['T']))
    out.append('to_contract equal: ' + str(M['to_contract'] == S028['to_contract']))
    out.append('from_contract equal: ' + str(M['from_contract'] == S028['from_contract']))
    out.append('eps from: ' + str(PARAMS['eps'].get('from')))
    out.append('name: ' + M['name'])
    print('UNCHANGED: ' + '; '.join(out))


def check_delta_v():
    f = [f for f in FUNCS if f['name'] == 'delta_v'][0]
    d = base_symbols()
    e = sp.sympify(f['expr'], locals=d)
    val = e.subs({d['rho_vs0']: PARAMS['rho_vs0']['value'], d['rho_i']: PARAMS['rho_i']['value']})
    pj = P['rho_vs']['value'] / P['rho_i']['value']
    print(f"DELTA_V: expr = {e}; depends on eps: {d['eps'] in e.free_symbols}; value = {float(val):.6e}; "
          f"parameters.json rho_vs/rho_i = {pj:.6e}; S043 S8 value 9.234878e-07; rho_vs0 == params rho_vs: "
          f"{PARAMS['rho_vs0']['value'] == P['rho_vs']['value']}; rho_i == params rho_i: "
          f"{PARAMS['rho_i']['value'] == P['rho_i']['value']}; labels present: "
          f"{'Chosen, not derived uniquely' in f['description'] and 'Consistent, not validated' in f['description']}")


def check_eq_rho_v():
    """Residual F0 - div F1 of model.json versus S043 result_expr, in 3D, with sympy functions."""
    X, Y, Z, t = sp.symbols('x y z t')
    phi = sp.Function('phi')(X, Y, Z, t)
    T = sp.Function('T')(X, Y, Z, t)
    rv = sp.Function('rho_v')(X, Y, Z, t)
    psi = sp.Function('psi')(X, Y, Z)
    Dv = sp.Function('D_v')
    rho_i, delta_v = sp.symbols('rho_i delta_v')
    fieldsf = {'phi': phi, 'T': T, 'rho_v': rv}
    sub = {}
    for u, fu in fieldsf.items():
        sub[u] = fu
        sub[u + '_t'] = sp.diff(fu, t)
        for c, v in zip('xyz', (X, Y, Z)):
            sub[f'grad_{u}_{c}'] = sp.diff(fu, v)
    sub['psi'] = psi
    for c, v in zip('xyz', (X, Y, Z)):
        sub[f'grad_psi_{c}'] = sp.diff(psi, v)
    sub['rho_i'] = rho_i
    sub['delta_v'] = delta_v
    sub['D_v'] = Dv(T)
    eq = M['equations']['rho_v']
    F0 = sp.sympify(eq['F0'], locals=sub)
    divF1 = 0
    for c, v in zip('xyz', (X, Y, Z)):
        loc = dict(sub)
        for u in fieldsf:
            loc[f'grad_{u}_i'] = sub[f'grad_{u}_{c}']
        divF1 += sp.diff(sp.sympify(eq['F1'], locals=loc), v)
    R_model = F0 - divF1
    loc43 = {'phi': sp.Function('phi'), 'T': sp.Function('T'), 'rho_v': sp.Function('rho_v'),
             'psi': sp.Function('psi'), 'D_v': Dv, 'rho_i': rho_i, 'delta_v': delta_v,
             'x': X, 'y': Y, 'z': Z, 't': t}
    R43 = sp.sympify(S043['result_expr'], locals=loc43)
    diff = sp.simplify(sp.expand((R_model - R43).doit()))
    # conservation form: R = d_t[W + delta_v rho_v] - div F1
    W = psi * (rho_i * phi + (1 - phi) * rv)
    cons = sp.simplify(sp.expand(sp.diff(W + delta_v * rv, t) - divF1 - R_model))
    # F1 at psi = 0
    F1_at0 = [sp.sympify(eq['F1'], locals={**sub, 'grad_rho_v_i': sub[f'grad_rho_v_{c}']}).subs(psi, 0) for c in 'xyz']
    # coefficient of d_t rho_v and of d_t phi
    a, b = sp.symbols('a b')
    F0s = F0.subs({sp.diff(rv, t): a, sp.diff(phi, t): b})
    print(f"EQ rho_v: model residual - S043 result_expr = {diff}; d_t(W + delta_v rho_v) - div F1 - R_model = {cons}; "
          f"F1 at psi=0 = {F1_at0}; storage weight = {sp.factor(sp.diff(F0s, a))}; exchange coef = {sp.factor(sp.diff(F0s, b))}")


def check_conservation_numeric():
    """1D periodic finite-volume sample: d/dt int (W + delta_v rho_v) = int div F1 = 0 for any state."""
    import random
    random.seed(1)
    N = 50
    h = 1.0 / N
    rho_i = PARAMS['rho_i']['value']
    dv = PARAMS['rho_vs0']['value'] / rho_i
    psi = [1 / (1 + math.exp(-10 * math.sin(2 * math.pi * i * h))) for i in range(N)]
    phi = [random.random() for _ in range(N)]
    rv = [1e-3 * random.random() for _ in range(N)]
    Dv = 2e-5
    F1 = []
    for i in range(N):
        j = (i + 1) % N
        F1.append(0.5 * (psi[i] * (1 - phi[i]) + psi[j] * (1 - phi[j])) * Dv * (rv[j] - rv[i]) / h)
    div = [(F1[i] - F1[i - 1]) / h for i in range(N)]
    print(f"CONS: sum h*divF1 = {sum(div) * h:.3e} (so with R=0, d/dt sum h (W + delta_v rho_v) = 0); delta_v = {dv:.4e}")


def check_units():
    import pint
    ureg = pint.UnitRegistry()
    Q = ureg.Quantity
    U = {}
    for p in M['params']:
        U[p['name']] = Q(1.0, p['units'])
    U['phi'] = Q(0.5, '1'); U['psi'] = Q(0.5, '1')
    U['T'] = Q(1.0, 'delta_degC')
    U['rho_v'] = Q(1e-3, 'kg/m^3')
    for f in M['fields']:
        pass
    U['phi_t'] = Q(1.0, '1/s'); U['T_t'] = Q(1.0, 'delta_degC/s'); U['rho_v_t'] = Q(1.0, 'kg/m^3/s')
    U['grad_rho_v_i'] = Q(1.0, 'kg/m^4')
    funcU = {f['name']: Q(1.0, f['units']) for f in FUNCS}
    env = dict(U); env.update(funcU)
    terms = ['psi*(rho_i - rho_v)*phi_t', '(psi*(1 - phi) + delta_v)*rho_v_t']
    out = []
    target = ureg('kg/(m^3*s)')
    for tt in terms:
        q = eval(tt, {}, env)
        out.append(f"{tt} -> {q.to_base_units().units} ok={q.dimensionality == target.dimensionality}")
    F1 = eval('psi*(1 - phi)*D_v*grad_rho_v_i', {}, env)
    out.append(f"F1 ok={F1.dimensionality == ureg('kg/(m^2*s)').dimensionality}")
    divF1 = F1 / Q(1.0, 'm')
    out.append(f"div F1 ok={divF1.dimensionality == target.dimensionality}")
    # rho_i - rho_v: same units
    out.append(f"rho_i-rho_v ok={(U['rho_i'] - U['rho_v']).dimensionality == ureg('kg/m^3').dimensionality}")
    # delta_v from its params
    dv = U['rho_vs0'] / U['rho_i']
    out.append(f"delta_v from params dimensionless={dv.dimensionless}; declared units {funcU['delta_v'].units}")
    print('UNITS eq rho_v: ' + '; '.join(out))


def check_literals():
    exprs = []
    for f in FUNCS:
        exprs.append(f['expr'])
    for e in M['equations'].values():
        exprs += [e['F0'], e['F1']]
    exprs += list(M['to_contract'].values()) + list(M['from_contract'].values())
    bad = []
    ints = set()
    for e in exprs:
        for tok in re.findall(r'(?<![A-Za-z_0-9])(\d+\.?\d*(?:[eE][-+]?\d+)?)', e):
            if re.fullmatch(r'\d+', tok):
                ints.add(tok)
            else:
                bad.append(tok)
    declared = set(base_symbols()) | {f['name'] for f in FUNCS} | {'sqrt', 'exp', 'log', 'tanh', 'sinh', 'cosh', 'sin', 'cos', 'Abs', 'Max', 'Min'}
    declared |= {f'grad_{u}_i' for u in FIELDS}
    contract = {'ice_fraction', 'gas_fraction'}
    undeclared = set()
    for e in exprs:
        for name in re.findall(r'[A-Za-z_][A-Za-z0-9_]*', e):
            if name not in declared and name not in contract and not re.fullmatch(r'e', name):
                undeclared.add(name)
    # every function uses only earlier names
    order_ok = True
    seen = set(base_symbols())
    for f in FUNCS:
        for name in re.findall(r'[A-Za-z_][A-Za-z0-9_]*', f['expr']):
            if name not in seen and name not in {'sqrt', 'exp'}:
                order_ok = False
        seen.add(f['name'])
    print(f"LITERALS: bare non-integer literals: {bad}; bare integers: {sorted(ints)}; undeclared tokens: {sorted(undeclared)}; "
          f"functions use only earlier names: {order_ok}")


def check_schema():
    try:
        import jsonschema
        schema = json.load(open('inputs/model_format.schema.json'))
        jsonschema.validate(M, schema)
        print('SCHEMA: jsonschema validation passed')
    except ImportError:
        # manual structural check of the parts this step changed
        probs = []
        for f in FUNCS:
            if set(f) - {'name', 'units', 'description', 'expr'}:
                probs.append(f['name'])
            if not re.fullmatch(r'[A-Za-z][A-Za-z0-9_]{0,47}', f['name']):
                probs.append(f['name'])
        e = M['equations']['rho_v']
        if set(e) - {'F0', 'F1', 'F1x', 'F1y', 'F1z', 'description'}:
            probs.append('rho_v eq keys')
        if set(M) - {'name', 'description', 'fields', 'aux', 'params', 'functions', 'equations', 'to_contract', 'from_contract', 'compare_with'}:
            probs.append('top keys')
        names = [f['name'] for f in FUNCS] + list(PARAMS) + FIELDS + AUX
        if len(names) != len(set(names)):
            probs.append('duplicate names')
        print(f'SCHEMA (manual, jsonschema not installed): problems: {probs}')


def check_contract():
    ok = True
    errs = []
    for psi in [0.0, 1e-12, 1e-6, 1e-3, 0.5, 1.0]:
        for share in [0.0, 0.5, 1.0]:
            ice = psi * share; gas = psi - ice
            env = {'ice_fraction': ice, 'gas_fraction': gas, 'T': -20.0, 'rho_v': 8e-4, 'psi': psi}
            fld = {}
            for f in M['fields']:
                if psi == 0 and 'grain_value' in f:
                    fld[f['name']] = float(eval(str(f['grain_value']), {}, env))
                else:
                    fld[f['name']] = float(eval(M['from_contract'][f['name']], {}, env))
                ok &= math.isfinite(fld[f['name']])
            env2 = dict(fld); env2['psi'] = psi
            back = {k: float(eval(v, {}, env2)) for k, v in M['to_contract'].items()}
            ok &= all(math.isfinite(v) for v in back.values())
            errs.append(abs(back['ice_fraction'] - ice) + abs(back['gas_fraction'] - gas) + abs(back['ice_fraction'] + back['gas_fraction'] - psi))
    print(f"CONTRACT: finite at all sample points incl. psi=0: {ok}; max round-trip error: {max(errs):.2e}")


if __name__ == '__main__':
    check_unchanged()
    check_delta_v()
    check_eq_rho_v()
    check_conservation_numeric()
    check_units()
    check_literals()
    check_schema()
    check_contract()
