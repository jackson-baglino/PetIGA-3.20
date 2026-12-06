import json, math, random, re
import sympy as sp

M = json.load(open('model.json'))
P = json.load(open('inputs/parameters.json'))['parameters']
x, y, z, t = sp.symbols('x y z t')
X = (x, y, z)
FIELDS = [f['name'] for f in M['fields']]
fun = {n: sp.Function(n)(x, y, z, t) for n in FIELDS}
psiF = sp.Function('psi')(x, y, z)
PNAMES = [p['name'] for p in M['params']]
psyms = {n: sp.Symbol(n) for n in PNAMES}


def base_locals():
    L = dict(psyms)
    for n in FIELDS:
        L[n] = fun[n]
        L[n + '_t'] = sp.Derivative(fun[n], t)
        for i, c in enumerate('xyz'):
            L['grad_%s_%s' % (n, c)] = sp.Derivative(fun[n], X[i])
    L['psi'] = psiF
    for i, c in enumerate('xyz'):
        L['grad_psi_' + c] = sp.Derivative(psiF, X[i])
    for n in ['exp', 'log', 'sqrt']:
        L[n] = getattr(sp, n)
    return L


def functions(keep=()):
    L = base_locals()
    out = {}
    for f in M['functions']:
        if f['name'] in keep:
            L[f['name']] = sp.Symbol(f['name'])
            continue
        e = sp.sympify(f['expr'], locals=L)
        L[f['name']] = e
        out[f['name']] = e
    return L, out


def residual(name, keep=()):
    L, _ = functions(keep)
    eq = M['equations'][name]
    F0 = sp.sympify(eq['F0'], locals=L)
    div = 0
    for i, c in enumerate('xyz'):
        s = eq['F1'].replace('_i', '_' + c)
        div += sp.Derivative(sp.sympify(s, locals=L), X[i])
    return F0 - div


def deriv_locals(L):
    D = dict(psyms)
    D.update({'phi': sp.Function('phi'), 'T': sp.Function('T'), 'rho_v': sp.Function('rho_v'),
              'psi': sp.Function('psi'), 'Derivative': sp.Derivative, 'x': x, 'y': y, 'z': z, 't': t})
    return D


def load_result(fn):
    return json.load(open('inputs/' + fn))['result_expr']


def check_params():
    """every param value equals a parameters.json value"""
    vals = {k: v['value'] for k, v in P.items()}
    bad = []
    for p in M['params']:
        if 'value' in p:
            hits = [k for k, v in vals.items() if v == p['value']]
            if not hits:
                bad.append(p['name'])
            else:
                print('  param %-8s = %r  <- parameters.json %s' % (p['name'], p['value'], hits))
        else:
            print('  param %-8s from solver %s' % (p['name'], p['from']))
    print('PARAMS: not found in parameters.json:', bad)


def check_bare_numbers():
    """no bare non-integer, non-simple-fraction numbers in expressions"""
    exprs = [f['expr'] for f in M['functions']]
    for e in M['equations'].values():
        exprs += [e['F0'], e['F1']]
    exprs += list(M['to_contract'].values()) + list(M['from_contract'].values())
    for f in M['fields']:
        exprs += [str(v) for v in f['test_range'] + f.get('bounds', [])]
    found = set()
    for e in exprs:
        for m in re.findall(r'(?<![A-Za-z_0-9])\d+\.?\d*(?:e-?\d+)?', e):
            found.add(m)
    print('BARE numbers in expressions:', sorted(found))


def check_phi():
    """phi equation of model.json equals S015 result (cos_theta kept symbolic)"""
    R = residual('phi', keep=('cos_theta',)).doit()
    L, fns = functions(keep=('cos_theta',))
    D = deriv_locals(L)
    D['cos_theta'] = sp.Symbol('cos_theta')
    D['lambda_phi'] = fns['lambda_phi']
    D['tau_phi'] = fns['tau_phi']
    D['rho_vs'] = sp.Lambda(sp.Symbol('TT'), fns['rho_vs'].subs(fun['T'], sp.Symbol('TT')))
    Rd = sp.sympify(load_result('S015_answer.json'), locals=D).doit()
    Rd = Rd.subs(sp.Symbol('TT'), fun['T'])
    d = sp.simplify(sp.expand(R - Rd))
    print('PHI: model residual - S015 result =', d)
    print('PHI: cos_theta function in model.json =', sp.sympify(fns['cos_theta'] if 'cos_theta' in fns else
          [f['expr'] for f in M['functions'] if f['name'] == 'cos_theta'][0]),
          '; cos(90 deg) =', sp.cos(sp.pi / 2))


def check_water():
    """water equation equals S014 result"""
    R = residual('rho_v').doit()
    L, fns = functions()
    D = deriv_locals(L)
    TT = sp.Symbol('TT')
    D['D_v'] = sp.Lambda(TT, fns['D_v'].subs(fun['T'], TT))
    Rd = sp.sympify(load_result('S014_answer.json'), locals=D).doit()
    d = sp.simplify(sp.expand(R - Rd))
    print('WATER: model residual - S014 result =', d)


def check_energy():
    """energy equation equals S016 result"""
    R = residual('T').doit()
    L, fns = functions()
    D = deriv_locals(L)
    Rd = sp.sympify(load_result('S016_answer.json'), locals=D).doit()
    d = sp.simplify(sp.expand(R - Rd))
    print('ENERGY: model residual - S016 result =', d)


def num_params():
    v = {p['name']: p['value'] for p in M['params'] if 'value' in p}
    v['eps'] = P['eps']['value']
    return v


def check_material_laws():
    """rho_vs(T) ratio form vs direct ASHRAE; D_v(-20 C); lambda_phi, tau_phi values"""
    v = num_params()
    L, fns = functions()
    sub = {psyms[k]: val for k, val in v.items()}
    K1 = P['ashrae_K1']['value']
    for Tc in [-20.0, -25.0, -15.0]:
        rv = float(fns['rho_vs'].subs(sub).subs(fun['T'], Tc))
        TKv = Tc + v['T_abs0']
        pvs = math.exp(v['K0'] / TKv + K1 + v['K2'] * TKv + v['K3'] * TKv ** 2 + v['K4'] * TKv ** 3 + v['K5'] * math.log(TKv))
        rd = v['rho_a'] * v['b_vs'] * pvs / (v['p_atm'] - pvs)
        print('RHOVS: T = %g C: model %.10e, direct ASHRAE %.10e, rel diff %.2e' % (Tc, rv, rd, abs(rv - rd) / rd))
    rv0 = float(fns['rho_vs'].subs(sub).subs(fun['T'], v['T0'] - v['T_abs0']))
    print('RHOVS: model rho_vs(T0) = %.12e, parameters.json rho_vs = %.12e' % (rv0, P['rho_vs']['value']))
    dv = float(fns['D_v'].subs(sub).subs(fun['T'], v['T0'] - v['T_abs0']))
    print('DV: D_v(T0) = %.10e vs parameters.json D_v = %.10e' % (dv, P['D_v']['value']))
    print('LAMBDA_PHI = %.5e ; TAU_PHI = %.5e s (S015 S11: 4.5781e+09, 5.8604e+03)' %
          (float(fns['lambda_phi'].subs(sub)), float(fns['tau_phi'].subs(sub))))


def check_units():
    """pint units of every F0 term and F1 per equation (T treated as a K-sized quantity)"""
    import pint
    u = pint.UnitRegistry()
    U = {p['name']: u.Quantity(1, p['units']) for p in M['params']}
    U['psi'] = u.Quantity(1, '1')
    U['phi'] = u.Quantity(1, '1')
    U['T'] = u.Quantity(1, 'K')
    U['rho_v'] = u.Quantity(1, 'kg/m^3')
    for n in ['phi', 'T', 'rho_v']:
        U[n + '_t'] = U[n] / u.s
        for c in 'xyz':
            U['grad_%s_%s' % (n, c)] = U[n] / u.m
    for c in 'xyz':
        U['grad_psi_' + c] = 1 / u.m
    # functions: evaluate units term by term
    U['TK'] = u.Quantity(1, 'K')
    U['p_vs0'] = (U['p_atm'] * U['rho_vs0'] / (U['rho_a'] * U['b_vs'] + U['rho_vs0'])).to_base_units()
    args = [U['K0'] / U['TK'], U['K2'] * U['TK'], U['K3'] * U['TK'] ** 2, U['K4'] * U['TK'] ** 3, U['TK'] / U['T0']]
    print('UNITS exponent of p_vs terms:', [str(a.to_base_units().units) for a in args])
    U['p_vs'] = U['p_vs0']
    U['rho_vs'] = U['rho_a'] * U['b_vs'] * U['p_vs'] / (U['p_atm'] - U['p_vs'])
    U['D_v'] = U['D_v0'] * (U['TK'] / U['T_abs0']) ** 1
    U['D_heat'] = U['k_i'] / U['C_i'] + U['k_a'] / U['C_a']
    U['lambda_phi'] = U['a1'] * U['eps'] * U['rho_i'] / (U['d0'] * U['rho_vs0'])
    U['tau_phi'] = U['eps'] * U['lambda_phi'] * (U['beta'] / U['a1'] + U['a2'] * U['eps'] * (1 / U['D_heat'] + 1 / U['D_v0T']))
    U['cos_theta'] = u.Quantity(1, '1')
    U['grad_psi_abs'] = 1 / u.m
    U['C'] = U['C_i']
    U['k'] = U['k_i']
    for f in M['functions']:
        print('  function %-12s -> %s (declared %s)' % (f['name'], U[f['name']].to_base_units().units,
                                                     u.Quantity(1, f['units']).to_base_units().units))
    for name, eq in M['equations'].items():
        F0 = sp.sympify(eq['F0'])
        terms = sp.Add.make_args(sp.expand(F0))
        res = []
        for term in terms:
            q = sp.lambdify(sorted(term.free_symbols, key=str), term, modules=[{'sqrt': lambda a: a ** 0.5}])
            syms = sorted(term.free_symbols, key=str)
            val = q(*[U[str(s)] for s in syms])
            res.append(str(u.Quantity(val).to_base_units().units) if hasattr(val, 'units') else 'number')
        F1 = sp.sympify(eq['F1'].replace('_i', '_x'))
        syms = sorted(F1.free_symbols, key=str)
        f1 = sp.lambdify(syms, F1)(*[U[str(s)] for s in syms]).to_base_units()
        divF1 = (f1 / u.m).to_base_units()
        print('UNITS %s: F0 terms %s ; F1 %s ; div F1 %s' % (name, sorted(set(res)), f1.units, divF1.units))


def check_roundtrip():
    """to_contract(from_contract) and back, random states with psi in (0, 1]"""
    random.seed(1)
    err = 0.0
    for _ in range(1000):
        psi = random.uniform(1e-6, 1)
        phi = random.uniform(0, 1)
        ice = psi * phi; gas = psi * (1 - phi)
        phi2 = eval(M['from_contract']['phi'], {}, {'ice_fraction': ice, 'gas_fraction': gas})
        ice2 = eval(M['to_contract']['ice_fraction'], {}, {'psi': psi, 'phi': phi2})
        gas2 = eval(M['to_contract']['gas_fraction'], {}, {'psi': psi, 'phi': phi2})
        err = max(err, abs(phi2 - phi), abs(ice2 - ice), abs(gas2 - gas), abs(ice2 + gas2 - psi))
    print('ROUNDTRIP: max error over 1000 states (psi in [1e-6,1]) = %.2e; at psi = 0 the phi rule is 0/0' % err)


def check_reduction():
    """psi = 1: phi equation equals the current code's; water equals rho_i * K&P Eq. 35 form"""
    one = {psiF: 1}
    R = residual('phi', keep=('cos_theta', 'tau_phi', 'lambda_phi', 'rho_vs')).subs(one).doit()
    tau, lam, rvs, eps, rho_i = [sp.Symbol(n) for n in ['tau_phi', 'lambda_phi', 'rho_vs', 'eps', 'rho_i']]
    ph = fun['phi']
    cur = tau * sp.diff(ph, t) - eps ** 2 * sum(sp.diff(ph, c, 2) for c in X) + ph * (1 - ph) * (1 - 2 * ph) \
        - lam * ph ** 2 * (1 - ph) ** 2 * (fun['rho_v'] - rvs) / rho_i
    print('REDUCTION phi(psi=1) - current code =', sp.simplify(sp.expand(R - cur)))
    Rw = residual('rho_v', keep=('D_v',)).subs(one).doit()
    Dv = sp.Symbol('D_v')
    u_ = (fun['rho_v'] - sp.Symbol('rho_vs0')) / rho_i
    PhiKP = 2 * ph - 1
    DKP = Dv * (1 - PhiKP) / 2
    kp35 = sp.diff(u_, t) - sum(sp.diff(DKP * sp.diff(u_, c), c) for c in X) + sp.diff(PhiKP, t) / 2
    print('REDUCTION water(psi=1) - rho_i*KP35 =', sp.simplify(sp.expand(Rw - rho_i * kp35)))


def check_schema():
    try:
        import jsonschema
    except ImportError:
        print('SCHEMA: jsonschema not installed; manual structural check')
        S = json.load(open('inputs/model_format.schema.json'))
        assert set(S['required']) <= set(M), 'missing top-level keys'
        assert set(M) <= set(S['properties']), 'extra top-level keys'
        pat = re.compile(r'^[A-Za-z][A-Za-z0-9_]{0,47}$')
        names = [f['name'] for f in M['fields']] + [a['name'] for a in M['aux']] + PNAMES + [f['name'] for f in M['functions']]
        assert all(pat.match(n) for n in names), 'bad name'
        assert len(names) == len(set(names)), 'duplicate name'
        for p in M['params']:
            assert ('value' in p) != ('from' in p)
            if 'from' in p:
                assert p['from'] in S['properties']['params']['items']['properties']['from']['enum']
        assert set(M['equations']) == set(FIELDS)
        assert set(M['from_contract']) == set(FIELDS)
        assert set(M['to_contract']) == {'ice_fraction', 'gas_fraction', 'T', 'rho_v'}
        allowed = set(names) | {n + '_t' for n in FIELDS} | {'x', 'y', 'z', 't'} | \
            {'grad_%s_%s' % (n, c) for n in FIELDS + ['psi'] for c in 'xyz'} | \
            {'exp', 'log', 'sqrt', 'tanh', 'sinh', 'cosh', 'sin', 'cos', 'Abs', 'Max', 'Min'}
        allowed_vec = allowed | {'grad_%s_i' % n for n in FIELDS + ['psi']}
        used = set()
        for f in M['functions']:
            used |= set(re.findall(r'[A-Za-z_][A-Za-z0-9_]*', f['expr']))
        for e in M['equations'].values():
            used |= set(re.findall(r'[A-Za-z_][A-Za-z0-9_]*', e['F0'] + ' ' + e['F1']))
        print('SCHEMA: undeclared names in expressions:', sorted(used - allowed_vec))
        cn = {'ice_fraction', 'gas_fraction', 'T', 'rho_v', 'psi'} | set(PNAMES)
        for v in M['from_contract'].values():
            print('SCHEMA: from_contract undeclared:', sorted(set(re.findall(r'[A-Za-z_][A-Za-z0-9_]*', v)) - cn))
        print('SCHEMA: manual structural check passed')
        import pint
        u = pint.UnitRegistry()
        try:
            r = u.Quantity(-20, 'degC') + u.Quantity(273.15, 'K')
            print('PINT degC + K ->', r)
        except Exception as e:
            print('PINT degC + K raises', type(e).__name__)
        return
    S = json.load(open('inputs/model_format.schema.json'))
    jsonschema.validate(M, S)
    print('SCHEMA: model.json validates against model_format.schema.json')


if __name__ == '__main__':
    for f in [check_schema, check_params, check_bare_numbers, check_phi, check_water, check_energy,
              check_material_laws, check_units, check_roundtrip, check_reduction]:
        print('==', f.__name__)
        try:
            f()
        except Exception as e:
            print('ERROR in', f.__name__, type(e).__name__, e)
