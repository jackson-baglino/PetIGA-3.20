import json, re, math, random
import sympy as sp
import pint

M = json.load(open('model.json'))
P = json.load(open('inputs/parameters.json'))['parameters']
x, y, z, t = sp.symbols('x y z t')
X3 = (x, y, z)
FIELDS = [f['name'] for f in M['fields']]
AUX = [a['name'] for a in M['aux']]
PARAMS = {p['name']: p for p in M['params']}


def vec_components(s):
    return [re.sub(r'grad_([A-Za-z0-9_]+?)_i\b', r'grad_\1_' + c, s) for c in 'xyz']


def parse(s, ns):
    return sp.sympify(s, locals=ns)


def sym_namespace(override=()):
    """Fields as functions of (x,y,z,t), psi of (x,y,z); params as symbols; functions substituted."""
    ns = {}
    for f in FIELDS:
        F = sp.Function(f)(x, y, z, t)
        ns[f] = F
        ns[f + '_t'] = F.diff(t)
        for c, v in zip('xyz', X3):
            ns['grad_%s_%s' % (f, c)] = F.diff(v)
    for a in AUX:
        A = sp.Function(a)(x, y, z)
        ns[a] = A
        for c, v in zip('xyz', X3):
            ns['grad_%s_%s' % (a, c)] = A.diff(v)
    for p in PARAMS:
        ns[p] = sp.Symbol(p)
    for fn in M['functions']:
        if fn['name'] in override:
            ns[fn['name']] = override[fn['name']]
        else:
            ns[fn['name']] = parse(fn['expr'], ns)
    return ns


def residual(eq, ns):
    e = M['equations'][eq]
    F0 = parse(e['F0'], ns)
    comps = [parse(c, ns) for c in vec_components(e['F1'])]
    return F0 - sum(c.diff(v) for c, v in zip(comps, X3))


def check_names():
    names = FIELDS + AUX + list(PARAMS) + [f['name'] for f in M['functions']]
    clash = [n for n in names if n in dir(sp) or n in ('lambda', 'beta', 'gamma', 'pi', 'E', 'I', 'N', 'S', 'O', 'Q')]
    print('NAMES: %d names; clashes with SymPy namespace: %s' % (len(names), clash))
    # every symbol in every expression is declared
    allowed = set(names) | {'x', 'y', 'z', 't'}
    for f in FIELDS:
        allowed |= {f + '_t'} | {'grad_%s_%s' % (f, c) for c in 'xyz'}
    for a in AUX:
        allowed |= {'grad_%s_%s' % (a, c) for c in 'xyz'}
    exprs = [fn['expr'] for fn in M['functions']]
    for e in M['equations'].values():
        exprs += [e['F0']] + vec_components(e['F1'])
    exprs += list(M['to_contract'].values()) + list(M['from_contract'].values())
    funcs = {'exp', 'log', 'sqrt', 'tanh', 'sinh', 'cosh', 'sin', 'cos', 'Abs', 'Max', 'Min'}
    contract = {'ice_fraction', 'gas_fraction', 'T', 'rho_v'}
    bad = set()
    for s in exprs:
        for tok in re.findall(r'[A-Za-z_][A-Za-z0-9_]*', s):
            if tok not in allowed and tok not in funcs and tok not in contract:
                bad.add(tok)
    print('NAMES: undeclared tokens in expressions: %s' % sorted(bad))


def check_params():
    mapping = {'rho_i': 'rho_i', 'rho_a': 'rho_a', 'k_i': 'k_i', 'k_a': 'k_a', 'k_g': 'k_g', 'C_i': 'C_i',
               'C_a': 'C_a', 'C_g': 'C_g', 'L_sub': 'L_sub', 'T_abs0': 'T_abs0', 'T0': 'T0', 'D_v0': 'D_v0',
               'n_D': 'D_exp', 'D_vT0': 'D_v', 'rho_vs0': 'rho_vs', 'b_vs': 'b_vs', 'K0': 'ashrae_K0',
               'K2': 'ashrae_K2', 'K3': 'ashrae_K3', 'K4': 'ashrae_K4', 'K5': 'ashrae_K5', 'd0': 'd0',
               'beta_dens': 'beta', 'a1': 'a1', 'a2': 'a2', 'theta': 'theta'}
    bad = []
    for n, p in PARAMS.items():
        if 'from' in p:
            continue
        if n not in mapping or P[mapping[n]]['value'] != p['value']:
            bad.append(n)
    print('PARAMS: %d valued params, all equal to parameters.json: %s; from-solver: %s'
          % (sum('value' in p for p in PARAMS.values()), bad == [], [n for n, p in PARAMS.items() if 'from' in p]))
    # bare numbers in equations / functions
    nums = set()
    for fn in M['functions']:
        nums |= set(re.findall(r'(?<![A-Za-z_0-9])\d+\.?\d*(?:e-?\d+)?', fn['expr']))
    for e in M['equations'].values():
        nums |= set(re.findall(r'(?<![A-Za-z_0-9])\d+\.?\d*(?:e-?\d+)?', e['F0'] + e['F1']))
    print('PARAMS: bare numbers in functions and equations: %s' % sorted(nums))


def derivation_namespace():
    ns = {}
    for f in FIELDS:
        ns[f] = sp.Function(f)
    ns['psi'] = sp.Function('psi')
    ns['D_v'] = sp.Function('D_v')
    ns['rho_vs'] = sp.Function('rho_vs')
    ns['Derivative'] = sp.Derivative
    for n in ['x', 'y', 'z', 't', 'rho_i', 'tau_phi', 'lambda_phi', 'eps', 'cos_theta', 'C_i', 'C_a', 'C_g',
              'k_i', 'k_a', 'k_g', 'L_sub', 'T_abs0', 'T0']:
        ns[n] = sp.Symbol(n)
    return ns


def check_equations():
    Tf = sp.Function('T')(x, y, z, t)
    over = {'rho_vs': sp.Function('rho_vs')(Tf), 'D_v': sp.Function('D_v')(Tf),
            'lambda_phi': sp.Symbol('lambda_phi'), 'tau_phi': sp.Symbol('tau_phi'),
            'cos_theta': sp.Symbol('cos_theta')}
    ns = sym_namespace(over)
    dns = derivation_namespace()
    for eq, step in [('phi', 'S015'), ('T', 'S016'), ('rho_v', 'S014')]:
        d = json.load(open('inputs/%s_answer.json' % step))['result_expr']
        Rd = sp.sympify(d, locals=dns).doit()
        Rm = residual(eq, ns).doit()
        print('EQ %s: model residual - %s result_expr = %s' % (eq, step, sp.simplify(sp.expand(Rm - Rd))))


def check_functions():
    ns = sym_namespace()
    T = sp.Function('T')(x, y, z, t)
    TK = T + sp.Symbol('T_abs0')
    s = {k: sp.Symbol(k) for k in ['T0', 'T_abs0', 'K0', 'K2', 'K3', 'K4', 'K5', 'rho_a', 'b_vs', 'rho_vs0',
                                   'D_v0', 'n_D', 'a1', 'a2', 'eps', 'rho_i', 'd0', 'beta_dens', 'k_i', 'k_a',
                                   'C_i', 'C_a', 'D_vT0']}
    X = (TK / s['T0'])**s['K5'] * sp.exp(s['K0']*(1/TK - 1/s['T0']) + s['K2']*(TK - s['T0'])
                                        + s['K3']*(TK**2 - s['T0']**2) + s['K4']*(TK**3 - s['T0']**3))
    rvs = s['rho_a']*s['b_vs']*s['rho_vs0']*X/(s['rho_a']*s['b_vs'] + s['rho_vs0']*(1 - X))
    print('FUNC rho_vs - S022: %s' % sp.simplify(ns['rho_vs'] - rvs))
    print('FUNC D_v - S013 S12: %s' % sp.simplify(ns['D_v'] - s['D_v0']*(TK/s['T_abs0'])**s['n_D']))
    lam = s['a1']*s['eps']*s['rho_i']/(s['d0']*s['rho_vs0'])
    Dh = (s['k_i']/s['C_i'] + s['k_a']/s['C_a'])/2
    tau = s['eps']*lam*(s['beta_dens']/s['a1'] + s['a2']*s['eps']*(1/Dh + 1/s['D_vT0']))
    print('FUNC lambda_phi - S015 S11: %s ; tau_phi - S015 S11: %s'
          % (sp.simplify(ns['lambda_phi'] - lam), sp.simplify(ns['tau_phi'] - tau)))
    # numbers
    num = {n: p['value'] for n, p in PARAMS.items() if 'value' in p}
    num['eps'] = P['eps']['value']
    f = sp.lambdify([T], rvs.subs({sp.Symbol(k): v for k, v in num.items()}))
    print('FUNC rho_vs(-20 C) = %.10e (parameters.json %.10e); rho_vs(0 C) = %.10e (rho_v test_range hi %.10e)'
          % (f(-20.0), P['rho_vs']['value'], f(0.0), M['fields'][2]['test_range'][1]))
    print('FUNC lambda_phi = %.4e, tau_phi = %.4e s at parameters.json eps; cos_theta = %.3e'
          % (float(lam.subs({sp.Symbol(k): v for k, v in num.items()})),
             float(tau.subs({sp.Symbol(k): v for k, v in num.items()})),
             math.cos(90.0*3.141592653589793/180)))


# ---------- units with pint ----------
U = pint.UnitRegistry()
Q = U.Quantity


def unit_env():
    env = {}
    fu = {'phi': '1', 'T': 'K', 'rho_v': 'kg/m**3'}   # T counted as a difference from 0 C (S022 A3)
    val = {'phi': 0.5, 'T': -20.0, 'rho_v': 8.5e-4}
    for f, u in fu.items():
        env[f] = Q(val[f], u)
        env[f + '_t'] = Q(1e-3, u + '/s') if u != '1' else Q(1e-3, '1/s')
        for c in 'xyz':
            env['grad_%s_%s' % (f, c)] = Q(1.0, '(%s)/m' % u)
    env['psi'] = Q(0.7, '1')
    for c in 'xyz':
        env['grad_psi_' + c] = Q(1e5, '1/m')
    for n, p in PARAMS.items():
        v = p.get('value', {'eps': 8.584e-7, 'phase_lo': 0.0, 'phase_hi': 1.0}.get(n))
        env[n] = Q(v, p['units'])
    return env


def ev(e, env):
    if e.is_Number:
        return float(e)
    if e.is_Symbol:
        return env[str(e)]
    if e.is_Add:
        r = ev(e.args[0], env)
        for a in e.args[1:]:
            r = r + ev(a, env)       # pint raises DimensionalityError on mismatch
        return r
    if e.is_Mul:
        r = 1.0
        for a in e.args:
            r = r * ev(a, env)
        return r
    if e.is_Pow:
        b = ev(e.args[0], env)
        ex = ev(e.args[1], env)
        if hasattr(ex, 'units'):
            ex = ex.to('dimensionless').magnitude
        return b ** float(ex)
    if isinstance(e, (sp.exp, sp.cos)):
        a = ev(e.args[0], env)
        a = a.to('dimensionless').magnitude if hasattr(a, 'units') else a
        return Q(float(sp.exp(a) if isinstance(e, sp.exp) else math.cos(a)), '1')
    raise ValueError(e)


def check_units():
    env = unit_env()
    syms = {n: sp.Symbol(n) for n in env}
    for fn in M['functions']:
        e = sp.sympify(fn['expr'], locals=syms)
        q = ev(e, env)
        env[fn['name']] = q
        syms[fn['name']] = sp.Symbol(fn['name'])
        ok = Q(1, fn['units']).dimensionality == (q.dimensionality if hasattr(q, 'units') else Q(1, '1').dimensionality)
        if not ok:
            print('UNITS function %s: declared %s, got %s' % (fn['name'], fn['units'], q.units))
    target0 = {'phi': '1', 'T': 'J/(m**3*s)', 'rho_v': 'kg/(m**3*s)'}
    target1 = {'phi': 'm', 'T': 'W/m**2', 'rho_v': 'kg/(m**2*s)'}
    for eq, e in M['equations'].items():
        F0 = sp.sympify(e['F0'], locals=syms)
        terms = F0.args if F0.is_Add else (F0,)
        d0 = [str(Q(ev(a, env)).to(target0[eq]).units) for a in terms]
        F1 = sp.sympify(vec_components(e['F1'])[0], locals=syms)
        d1 = str(Q(ev(F1, env)).to(target1[eq]).units)
        print('UNITS %s: %d F0 terms all -> %s ; F1 -> %s ; div F1 -> %s' %
              (eq, len(terms), set(d0), d1, (Q(ev(F1, env)) / Q(1, 'm')).to(target0[eq]).units))


# ---------- contract maps ----------
def num_env():
    env = {n: p['value'] for n, p in PARAMS.items() if 'value' in p}
    env.update({'eps': 8.584e-7, 'phase_lo': 0.0, 'phase_hi': 1.0})
    return env


def evalmap(s, env):
    return eval(compile(s, '<map>', 'eval'), {'__builtins__': {}}, env)


def from_contract(c, psi):
    env = num_env(); env.update(c); env['psi'] = psi
    out = {}
    for f in M['fields']:
        if psi == 0 and 'grain_value' in f:
            gv = f['grain_value']
            out[f['name']] = float(gv) if not isinstance(gv, str) else evalmap(gv, env)
        else:
            out[f['name']] = evalmap(M['from_contract'][f['name']], env)
    return out


def to_contract(u, psi):
    env = num_env(); env.update(u); env['psi'] = psi
    return {k: evalmap(v, env) for k, v in M['to_contract'].items()}


def check_contract():
    # which maps divide by psi
    for f in FIELDS:
        s = M['from_contract'][f]
        e = sp.sympify(s, locals={'psi': sp.Symbol('psi'), 'ice_fraction': sp.Symbol('ice_fraction'),
                                  'gas_fraction': sp.Symbol('gas_fraction'), 'T': sp.Symbol('T'),
                                  'rho_v': sp.Symbol('rho_v')})
        divides = sp.Symbol('psi') in sp.denom(sp.together(e)).free_symbols
        has_gv = any(fd['name'] == f and 'grain_value' in fd for fd in M['fields'])
        print('MAP from_contract %s = %s : divides by psi = %s, grain_value given = %s' % (f, s, divides, has_gv))
    # identity ice + gas = psi (symbolic)
    ps, ph = sp.symbols('psi phi')
    print('MAP ice+gas-psi = %s' % sp.simplify(sp.sympify(M['to_contract']['ice_fraction'], locals={'psi': ps, 'phi': ph})
                                               + sp.sympify(M['to_contract']['gas_fraction'], locals={'psi': ps, 'phi': ph}) - ps))
    # raw pore map at psi = 0 (the S024 failure)
    try:
        evalmap(M['from_contract']['phi'], dict(num_env(), ice_fraction=0.0, gas_fraction=0.0, T=-20.0, rho_v=8.5e-4, psi=0.0))
        print('MAP raw pore map at psi=0: no error')
    except ZeroDivisionError as err:
        print('MAP raw pore map at psi=0 (without grain_value): ZeroDivisionError (%s)' % err)
    # finiteness over the required grid
    allfinite = True
    rows = []
    for psi in [0.0, 1e-12, 1e-6, 1e-3, 1.0]:
        for share in [0.0, 0.5, 1.0]:
            c = {'ice_fraction': share*psi, 'gas_fraction': (1 - share)*psi, 'T': -20.0, 'rho_v': 8.4868e-4}
            u = from_contract(c, psi)
            c2 = to_contract(u, psi)
            vals = list(u.values()) + list(c2.values())
            fin = all(math.isfinite(v) for v in vals)
            allfinite &= fin
            err = max(abs(c2[k] - c[k]) for k in c)
            rows.append('psi=%g s=%g phi=%g err=%.1e' % (psi, share, u['phi'], err))
    print('MAP finite at psi in {0,1e-12,1e-6,1e-3,1} x share {0,0.5,1}: %s' % allfinite)
    print('MAP ' + '; '.join(rows))
    # also to_contract at psi=0 for any phi in the test range
    print('MAP to_contract at psi=0, phi in {0,0.5,1}: %s' %
          [to_contract({'phi': p, 'T': -20.0, 'rho_v': 8.5e-4}, 0.0) for p in (0.0, 0.5, 1.0)])
    # round trip where psi > 0 on random states
    random.seed(1)
    e1 = e2 = 0.0
    for _ in range(20000):
        psi = random.choice([1e-12, 1e-6, 1e-3, 1.0, random.random()])
        if psi == 0:
            continue
        u = {'phi': random.random(), 'T': random.uniform(-40, 0), 'rho_v': random.uniform(0, 5.047e-3)}
        u2 = from_contract(to_contract(u, psi), psi)
        e1 = max(e1, max(abs(u2[k] - u[k]) / max(1.0, abs(u[k])) for k in u))
        share = random.random()
        c = {'ice_fraction': share*psi, 'gas_fraction': (1 - share)*psi, 'T': random.uniform(-40, 0), 'rho_v': random.uniform(0, 5e-3)}
        c2 = to_contract(from_contract(c, psi), psi)
        e2 = max(e2, max(abs(c2[k] - c[k]) for k in c))
    print('MAP round trip (psi>0, 20000 random): max rel err fields->contract->fields = %.2e ; contract->fields->contract = %.2e' % (e1, e2))


def check_reduction():
    ns = sym_namespace({'rho_vs': sp.Function('rho_vs')(sp.Function('T')(x, y, z, t)),
                        'D_v': sp.Function('D_v')(sp.Function('T')(x, y, z, t))})
    psi = sp.Function('psi')(x, y, z)
    for eq in FIELDS:
        R = residual(eq, ns).subs(psi, 1).doit()
        print('RED %s at psi=1: grad psi terms present = %s' % (eq, any(isinstance(a, sp.Derivative) and a.expr == 1 for a in R.atoms(sp.Derivative))))


def check_schema():
    try:
        import jsonschema
        jsonschema.validate(M, json.load(open('inputs/model_format.schema.json')))
        print('SCHEMA: model.json valid against model_format.schema.json')
    except ImportError:
        print('SCHEMA: jsonschema not installed; skipped')


def check_grain():
    """Inside a grain (psi = 0, grad psi = 0): does phi enter the T and rho_v residuals or the contract?"""
    ns = {}
    syms = {}
    for f in FIELDS:
        for suf in ['', '_t'] + ['_g' + c for c in 'xyz']:
            pass
    # build with plain symbols
    names = {}
    for f in FIELDS:
        names[f] = sp.Symbol(f); names[f + '_t'] = sp.Symbol(f + '_t')
        for c in 'xyz':
            names['grad_%s_%s' % (f, c)] = sp.Symbol('grad_%s_%s' % (f, c))
    names['psi'] = sp.Symbol('psi')
    for c in 'xyz':
        names['grad_psi_' + c] = sp.Symbol('grad_psi_' + c)
    for p in PARAMS:
        names[p] = sp.Symbol(p)
    for fn in M['functions']:
        names[fn['name']] = sp.sympify(fn['expr'], locals=names)
    sub = {names['psi']: 0, names['grad_psi_x']: 0, names['grad_psi_y']: 0, names['grad_psi_z']: 0}
    phis = [names['phi'], names['phi_t']] + [names['grad_phi_' + c] for c in 'xyz']
    for eq, e in M['equations'].items():
        F0 = sp.sympify(e['F0'], locals=names).subs(sub)
        F1 = [sp.sympify(c, locals=names).subs(sub) for c in vec_components(e['F1'])]
        dep = sorted(str(s) for s in (F0.free_symbols | set().union(*[c.free_symbols for c in F1])) & set(phis))
        print('GRAIN %s at psi=0: F0 = %s ; F1 = %s ; phi-dependence: %s' % (eq, sp.simplify(F0), [sp.simplify(c) for c in F1], dep))


if __name__ == '__main__':
    check_grain()
    check_schema()
    check_names()
    check_params()
    check_functions()
    check_equations()
    check_units()
    check_contract()
