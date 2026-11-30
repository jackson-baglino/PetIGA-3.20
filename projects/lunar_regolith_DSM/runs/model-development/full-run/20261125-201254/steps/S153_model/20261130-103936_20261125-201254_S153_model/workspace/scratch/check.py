"""Checks for the S153 model file: S142 + exactly the S152 changes."""
import json, re, math, random
import numpy as np
import sympy as sp

M = json.load(open('model.json'))
O = json.load(open('inputs/S142_model.json'))
A152 = json.load(open('inputs/S152_answer.json'))
TXT152 = open('inputs/S152_answer.json').read()

FUNCS_ALLOWED = {'exp', 'log', 'sqrt', 'tanh', 'sinh', 'cosh', 'sin', 'cos', 'Abs', 'Max', 'Min', 'pi'}


def names_of(model):
    fields = [f['name'] for f in model['fields']]
    aux = [a['name'] for a in model['aux']]
    params = [p['name'] for p in model['params']]
    funcs = [f['name'] for f in model['functions']]
    return fields, aux, params, funcs


def tokens(s):
    return set(re.findall(r'(?<![0-9.])\b[A-Za-z_][A-Za-z0-9_]*\b', s))


# ---------------------------------------------------------------- structure
def check_structure():
    fields, aux, params, funcs = names_of(M)
    base = set(params) | {'x', 'y', 'z', 't'} | FUNCS_ALLOWED
    var = set()
    for u in fields + aux:
        var |= {u} | {f'grad_{u}_{c}' for c in 'xyz'}
    for u in fields:
        var.add(f'{u}_t')
    undeclared = []
    defined = set(base) | var
    for f in M['functions']:
        bad = tokens(f['expr']) - defined
        if bad:
            undeclared.append((f['name'], sorted(bad)))
        defined.add(f['name'])
    for k, e in M['equations'].items():
        for s in [e['F0']] + list(e['F1']):
            bad = tokens(s) - defined
            if bad:
                undeclared.append((k, sorted(bad)))
    for p in M['params']:
        r = p.get('resolution')
        if r:
            for s in r['bounds'] + [r['choice']]:
                bad = tokens(str(s)) - set(params) - FUNCS_ALLOWED
                if bad:
                    undeclared.append((p['name'], sorted(bad)))
    allstr = json.dumps({k: M[k] for k in ['functions', 'equations', 'to_contract', 'from_contract', 'fields']})
    bare_e = re.findall(r'(?<![A-Za-z0-9_.])e(?![A-Za-z0-9_])', ''.join(
        [f['expr'] for f in M['functions']] + [s for e in M['equations'].values() for s in [e['F0']] + e['F1']]
        + list(M['to_contract'].values()) + list(M['from_contract'].values())))
    # diff vs S142
    on = {f['name']: f for f in O['functions']}
    mn = {f['name']: f for f in M['functions']}
    f_changed = sorted(k for k in on if k in mn and on[k]['expr'] != mn[k]['expr'])
    f_added = sorted(set(mn) - set(on))
    f_removed = sorted(set(on) - set(mn))
    op = {p['name']: p for p in O['params']}
    mp = {p['name']: p for p in M['params']}
    p_changed = sorted(k for k in op if k in mp and op[k] != mp[k])
    p_added = sorted(set(mp) - set(op))
    eq_changed = []
    for k in O['equations']:
        if O['equations'][k]['F0'] != M['equations'][k]['F0']:
            eq_changed.append(k + '.F0')
        if O['equations'][k]['F1'] != M['equations'][k]['F1']:
            eq_changed.append(k + '.F1')
    same_fields = O['fields'] == M['fields'] and O['aux'] == M['aux']
    same_contract = O['to_contract'] == M['to_contract'] and O['from_contract'] == M['from_contract']
    order_ok = [f['name'] for f in M['functions'] if f['name'] not in f_added] == [f['name'] for f in O['functions']]
    # names: new names must be defined in S152 symbols
    s152_names = {s['name'] for s in A152['symbols']}
    new_names_ok = all(n in s152_names for n in f_added + p_added)
    # unused params
    used = set()
    for f in M['functions']:
        used |= tokens(f['expr'])
    for e in M['equations'].values():
        for s in [e['F0']] + e['F1']:
            used |= tokens(s)
    for p in M['params']:
        if 'resolution' in p:
            for s in p['resolution']['bounds'] + [p['resolution']['choice']]:
                used |= tokens(str(s))
    for fld in M['fields']:
        for s in fld['test_range'] + fld.get('bounds', []):
            used |= tokens(str(s))
    for s in list(M['to_contract'].values()) + list(M['from_contract'].values()):
        used |= tokens(s)
    unused = sorted(set(params) - used)
    print('STRUCT: undeclared', undeclared, '; bare e', len(bare_e), '; unused params', unused)
    print('DIFF vs S142: functions changed', f_changed, '; added', f_added, '; removed', f_removed,
          '; params changed', p_changed, '; added', p_added, '; equations changed', eq_changed,
          '; fields/aux same', same_fields, '; contract maps same', same_contract, '; function order kept', order_ok,
          '; new names defined in S152', new_names_ok)


# ---------------------------------------------------------------- S152 result parsing
xs, ys, zs, ts = sp.symbols('x y z t')


def s152_entries():
    expr = sp.sympify(A152['result_expr'], locals={'x': xs, 'y': ys, 'z': zs, 't': ts,
                                                   'S_g': sp.Function('S_g'), 'D_v': sp.Function('D_v'),
                                                   'rho_vs': sp.Function('rho_vs'), 'tau_S041': sp.Function('tau_S041'),
                                                   'Q_max': sp.Symbol('Q_max'), 'E': sp.Symbol('E')})
    return list(expr)


def to_syms(e):
    """Replace f(x,y,z,t) by Symbol f, Derivative(f, c) by grad_f_c; keep composite derivatives."""
    rep = {}
    for d in e.atoms(sp.Derivative):
        if isinstance(d.expr, sp.core.function.AppliedUndef):
            c = str(d.variables[0])
            rep[d] = sp.Symbol(f'grad_{d.expr.func.__name__}_{c}')
    e = e.xreplace(rep)
    rep = {f: sp.Symbol(f.func.__name__) for f in e.atoms(sp.core.function.AppliedUndef)}
    return e.xreplace(rep)


def P(s):
    names = tokens(s)
    loc = {n: sp.Symbol(n) for n in names if n not in FUNCS_ALLOWED}
    return sp.sympify(s, locals=loc)


def check_c1():
    ent = s152_entries()
    e1 = to_syms(ent[0])                       # F_wet - (...) = 0
    target = sp.solve(e1, sp.Symbol('F_wet'))[0]
    fn = {f['name']: f['expr'] for f in M['functions']}
    model = P(fn['F_wet'])
    diff = sp.simplify(model - target)
    old = P({f['name']: f['expr'] for f in O['functions']}['F_wet'])
    pore = sp.simplify(model.subs(sp.Symbol('S_g'), 1) - old)
    deep = model.subs({sp.Symbol('S_g'): 0, sp.Symbol('grad_pore_mask_x'): 0,
                       sp.Symbol('grad_pore_mask_y'): 0, sp.Symbol('grad_pore_mask_z'): 0})
    print('C1: model F_wet - S152 entry 1 =', diff, '; at S_g=1 minus S142 F_wet =', pore, '; deep grain F_wet =', deep)


def check_c2():
    ent = s152_entries()
    fn = {f['name']: f['expr'] for f in M['functions']}
    res = []
    for i, c in enumerate('xyz'):
        e = to_syms(ent[1 + i])
        tgt = sp.solve(e, sp.Symbol(f'J_g{c}'))[0]
        res.append(sp.simplify(P(fn[f'J_g{c}']) - tgt))
    # water and energy fluxes
    out = []
    for k, sign, idx in [('rho_v', -1, 4), ('T_K', 1, 5)]:
        e = ent[idx]
        comp = {}
        for d in e.atoms(sp.Derivative):
            if not isinstance(d.expr, sp.core.function.AppliedUndef):
                comp[str(d.variables[0])] = to_syms(d.expr)
        for j, c in enumerate('xyz'):
            out.append(sp.simplify(P(M['equations'][k]['F1'][j]) - sign * comp[c]))
        # F0
        f0 = to_syms(e.subs({d: 0 for d in e.atoms(sp.Derivative) if not isinstance(d.expr, sp.core.function.AppliedUndef)}))
        out.append(sp.simplify(P(M['equations'][k]['F0']) - f0))
    print('C2: J_g components minus S152 entries 2-4:', res, '; rho_v F1(x,y,z), F0 and T_K F1(x,y,z), F0 minus S152 entries 5, 6:', out)
    # zero at S_g = 1 and grain ellipticity
    jg = P(fn['J_gx'])
    print('C2: J_gx at S_g=1:', jg.subs(sp.Symbol('S_g'), 1), '; d(-F1_rho_v,x... water flux)/d grad_rho_v_x at S_g=0, J_x->0:',
          sp.diff(P(M['equations']['rho_v']['F1'][0]).subs({sp.Symbol('J_gx'): jg}).subs({sp.Symbol('S_g'): 0}),
                  sp.Symbol('grad_rho_v_x')))


# ---------------------------------------------------------------- numeric evaluator
def _max(*a):
    return max(a)


def _min(*a):
    return min(a)


NS = {'Max': _max, 'Min': _min, 'Abs': abs, 'sqrt': math.sqrt, 'exp': math.exp, 'log': math.log,
      'cos': math.cos, 'sin': math.sin, 'tanh': math.tanh, 'sinh': math.sinh, 'cosh': math.cosh, 'pi': math.pi}


def param_env(model, temp0=-73.15, alpha_c=0.5, theta=1.2):
    env = dict(NS)
    for p in model['params']:
        if 'value' in p:
            env[p['name']] = p['value']
    env['temp0'] = temp0
    env['alpha_c'] = alpha_c
    env['theta'] = theta
    for p in model['params']:
        if 'resolution' in p:
            env[p['name']] = eval(str(p['resolution']['choice']), env)
    return env


def evaluate(model, state, env0):
    env = dict(env0)
    env.update(state)
    for f in model['functions']:
        env[f['name']] = eval(f['expr'], env)
    out = {}
    for k, e in model['equations'].items():
        out[k] = [eval(e['F0'], env)] + [eval(s, env) for s in e['F1']]
    return out, env


def rand_state(env, pm=1.0, gpm=(0.0, 0.0, 0.0), rng=random):
    T0 = env['temp0'] + env['T_off']
    rvs = env['m_w'] * env['P_1'] * math.exp(env['k_p0'] / T0 + env['k_p1'] + env['k_p2'] * T0 + env['k_p3'] * T0 ** 2
                                             + env['k_p4'] * T0 ** 3 + env['k_p5'] * math.log(T0 / env['T_1'])) / (env['k_B'] * T0)
    s = {'phi': rng.uniform(0.05, 0.95), 'rho_v': rvs * rng.uniform(0.99, 1.01), 'T_K': T0 + rng.uniform(-0.5, 0.5),
         'pore_mask': pm, 'grad_pore_mask_x': gpm[0], 'grad_pore_mask_y': gpm[1], 'grad_pore_mask_z': gpm[2]}
    for u, sc in [('phi', 1e5), ('rho_v', rvs * 1e4), ('T_K', 1e3)]:
        for c in 'xyz':
            s[f'grad_{u}_{c}'] = rng.uniform(-1, 1) * sc
    s['phi_t'] = rng.uniform(-1, 1) * 1e-3
    s['rho_v_t'] = rng.uniform(-1, 1) * rvs * 1e-4
    s['T_K_t'] = rng.uniform(-1, 1) * 1e-3
    s['x'] = s['y'] = s['z'] = s['t'] = 0.0
    return s


def check_no_grain():
    rng = random.Random(1)
    worst = {k: [0.0] * 4 for k in M['equations']}
    n = 0
    for temp0 in [-80.0, -40.0, -0.5]:
        for alpha_c in [1e-4, 1e-2, 1.0]:
            for theta in [math.radians(20), math.radians(90), math.radians(160)]:
                envM = param_env(M, temp0, alpha_c, theta)
                envO = param_env(O, temp0, alpha_c, theta)
                for _ in range(6):
                    s = rand_state(envM, 1.0, (0.0, 0.0, 0.0), rng)
                    a, _e = evaluate(M, s, envM)
                    b, _e = evaluate(O, s, envO)
                    n += 1
                    for k in a:
                        for i in range(4):
                            d = abs(a[k][i] - b[k][i]) / max(abs(b[k][i]), 1e-300)
                            worst[k][i] = max(worst[k][i], d)
    print(f'NOGRAIN: {n} random states with pore_mask = 1, grad pore_mask = 0; max relative |S153 - S142| per [F0, F1x, F1y, F1z]:',
          {k: [float('%.1e' % v) for v in w] for k, w in worst.items()})


def check_grain_states():
    """Where pore_mask < 1: only the rho_v and T_K F1 and phi F0 (via F_wet) differ, by the S152 terms."""
    rng = random.Random(2)
    mx = {'phiF0': 0.0, 'rhoF1': 0.0, 'TF1': 0.0, 'others': 0.0}
    for _ in range(40):
        pm = rng.uniform(0, 1)
        g = (rng.uniform(-1, 1) / 1.5e-7, rng.uniform(-1, 1) / 1.5e-7, 0.0)
        envM = param_env(M, rng.uniform(-80, 0), 10 ** rng.uniform(-4, 0), math.radians(rng.uniform(20, 160)))
        envO = param_env(O, envM['temp0'], envM['alpha_c'], envM['theta'])
        s = rand_state(envM, pm, g, rng)
        a, ea = evaluate(M, s, envM)
        b, eb = evaluate(O, s, envO)
        Sg = ea['S_g']
        fw_exp = math.sqrt(2) * ea['W'] * ea['cos_theta'] * s['phi'] * (1 - s['phi']) * math.sqrt(
            g[0] ** 2 + g[1] ** 2 + Sg ** 2 * ea['delta_a'] ** 2 / ea['W'] ** 2)
        mx['phiF0'] = max(mx['phiF0'], abs((a['phi'][0] - b['phi'][0]) - (eb['F_wet'] - fw_exp)) / max(abs(b['phi'][0]), 1e-30))
        for i, c in enumerate('xyz'):
            jg = -ea['eps_g'] * (1 - Sg) * ea['D_v'] * s[f'grad_rho_v_{c}']
            ref = abs(b['rho_v'][1 + i]) + abs(jg) + 1e-300
            mx['rhoF1'] = max(mx['rhoF1'], abs(a['rho_v'][1 + i] - (b['rho_v'][1 + i] - jg)) / ref)
            ref = abs(b['T_K'][1 + i]) + abs(ea['L_sub'] * jg) + 1e-300
            mx['TF1'] = max(mx['TF1'], abs(a['T_K'][1 + i] - (b['T_K'][1 + i] - ea['L_sub'] * jg)) / ref)
        for k, i in [('phi', 1), ('phi', 2), ('phi', 3), ('rho_v', 0), ('T_K', 0)]:
            mx['others'] = max(mx['others'], abs(a[k][i] - b[k][i]) / max(abs(b[k][i]), 1e-300))
    print('GRAIN: 40 states with pore_mask in [0,1]: max relative residual of (S153 - S142) against the S152 terms:',
          {k: float('%.1e' % v) for k, v in mx.items()})


# ---------------------------------------------------------------- units (pint)
def check_units():
    import pint
    ur = pint.UnitRegistry()
    Q = ur.Quantity

    def qmax(*a):
        a = list(a)
        u = next((x.units for x in a if isinstance(x, ur.Quantity)), None)
        a = [x if isinstance(x, ur.Quantity) or u is None else Q(x, u) for x in a]
        return max(a)

    def qmin(*a):
        a = list(a)
        u = next((x.units for x in a if isinstance(x, ur.Quantity)), None)
        a = [x if isinstance(x, ur.Quantity) or u is None else Q(x, u) for x in a]
        return min(a)

    def wrap(f):
        def g(x):
            if isinstance(x, ur.Quantity):
                x = x.to('dimensionless').magnitude
            return f(x)
        return g

    env = {'Max': qmax, 'Min': qmin, 'Abs': abs, 'sqrt': np.sqrt, 'exp': wrap(math.exp), 'log': wrap(math.log),
           'cos': wrap(math.cos), 'sin': wrap(math.sin), 'pi': math.pi}
    for p in M['params']:
        v = p.get('value', None)
        if v is None:
            v = {'temp0': -73.15, 'alpha_c': 0.5, 'theta': 1.2}.get(p['name'])
        if v is None:
            v = 1.7e-3 if p['name'] == 'eps_g' else 1.5e-7
        env[p['name']] = Q(v, p['units'])
    fu = {'phi': '1', 'rho_v': 'kg/m**3', 'T_K': 'K', 'pore_mask': '1'}
    vals = {'phi': 0.5, 'rho_v': 1e-6, 'T_K': 200.0, 'pore_mask': 0.3}
    for u, un in fu.items():
        env[u] = Q(vals[u], un)
        for c in 'xyz':
            env[f'grad_{u}_{c}'] = Q(0.3e5, f'({un})/m')
        env[f'{u}_t'] = Q(2e-4, f'({un})/s')
    bad = []
    for f in M['functions']:
        v = eval(f['expr'], env)
        if not isinstance(v, ur.Quantity):
            v = Q(v, '1')
        if v.dimensionality != Q(1, f['units']).dimensionality:
            bad.append((f['name'], str(v.units), f['units']))
        env[f['name']] = Q(v.to(f['units']).magnitude, f['units']) if v.dimensionality == Q(1, f['units']).dimensionality else v
    eqd = {}
    for k, e in M['equations'].items():
        f0 = eval(e['F0'], env)
        f0 = f0 if isinstance(f0, ur.Quantity) else Q(f0, '1')
        dims = [f0.dimensionality]
        for s in e['F1']:
            v = eval(s, env)
            v = v if isinstance(v, ur.Quantity) else Q(v, '1')
            dims.append((v / ur.m).dimensionality)
        eqd[k] = (all(d == dims[0] for d in dims), str(f0.to_base_units().units))
    # term-wise check of the new flux terms
    t1 = (env['S_g'] * env['J_x']).dimensionality == env['J_gx'].dimensionality
    t2 = (env['k_v'] * env['grad_T_K_x']).dimensionality == (env['L_sub'] * env['J_gx']).dimensionality
    t3 = (env['J_gx'] / ur.m).dimensionality == env['dm_dt'].dimensionality
    rb = []
    for p in M['params']:
        if 'resolution' in p:
            for s in p['resolution']['bounds'] + [p['resolution']['choice']]:
                v = eval(str(s), env)
                v = v if isinstance(v, ur.Quantity) else Q(v, '1')
                rb.append((p['name'], v.dimensionality == Q(1, p['units']).dimensionality))
    print('UNITS: functions with wrong units', bad, '; equations (F0 and F1/m same units, F0 units):', eqd,
          '; S_g J_x ~ J_gx', t1, '; k_v grad T ~ L_sub J_gx', t2, '; div J_g ~ dm_dt', t3, '; resolution bounds/choice units ok', rb)


# ---------------------------------------------------------------- round trip
def check_roundtrip():
    rng = random.Random(3)
    worst_phi = worst_f = 0.0
    finite = True
    env0 = param_env(M)
    for k in range(40):
        pm = [0.0, 1.0, rng.uniform(0, 1), rng.uniform(0, 1e-6), 1 - rng.uniform(0, 1e-6)][k % 5]
        phi = rng.uniform(0, 1)
        s = dict(env0)
        s.update({'phi': phi, 'pore_mask': pm, 'rho_v': 1e-6, 'T_K': 250.0})
        ic = eval(M['to_contract']['ice_fraction'], s)
        gc = eval(M['to_contract']['gas_fraction'], s)
        Tc = eval(M['to_contract']['T'], s)
        rv = eval(M['to_contract']['rho_v'], s)
        b = dict(env0)
        b.update({'ice_fraction': ic, 'gas_fraction': gc, 'T': Tc, 'rho_v': rv, 'pore_mask': pm})
        phib = eval(M['from_contract']['phi'], b)
        Tk = eval(M['from_contract']['T_K'], b)
        rvb = eval(M['from_contract']['rho_v'], b)
        s2 = dict(s)
        s2['phi'] = phib
        ic2 = eval(M['to_contract']['ice_fraction'], s2)
        worst_phi = max(worst_phi, abs(phib - phi))
        worst_f = max(worst_f, abs(ic2 - ic))
        finite &= all(math.isfinite(v) for v in [ic, gc, Tc, rv, phib, Tk, rvb])
        assert abs(Tk - 250.0) < 1e-12 and rvb == 1e-6
    same = M['to_contract'] == O['to_contract'] and M['from_contract'] == O['from_contract']
    keys = sorted(M['from_contract']) == sorted(f['name'] for f in M['fields'])
    print(f'ROUNDTRIP: 40 states (pore_mask in {{0, 1, random, near 0, near 1}}): max |phi_b - phi| = {worst_phi:.2e} ; '
          f'max |f_ice(phi_b) - f_ice| = {worst_f:.1e} ; T_K and rho_v exact ; all finite {finite} ; maps identical to S142 {same} ; '
          f'from_contract covers every field {keys}')


# ---------------------------------------------------------------- eps_g numbers and sources
def check_eps_g():
    p = {q['name']: q for q in M['params']}
    env = param_env(M)
    lo = eval(p['eps_g']['resolution']['bounds'][0], env)
    hi = eval(p['eps_g']['resolution']['bounds'][1], env)
    ch = eval(p['eps_g']['resolution']['choice'], env)
    gm = math.sqrt(lo * hi)
    leak5 = ch * env['L_s'] / env['l_g']
    leak50 = ch * env['L_s'] / 50e-6
    print(f'EPS_G: bounds [{lo:.3e}, {hi:.3e}] ; choice {ch:.2e} inside {lo <= ch <= hi} ; geometric mean {gm:.4e} -> 1.7e-3 ; '
          f'series leak {leak5:.3e} (5 um), {leak50:.3e} (50 um) ; elements_per_length {p["eps_g"]["resolution"]["elements_per_length"]} ; '
          f'derived_in {p["eps_g"]["resolution"]["derived_in"]}')
    # each sourced new value appears in S152
    for n, pats in [('eps_lo', ['1.02e-3', '1.02\\\\times10^{-3}']), ('l_g', ['5e-06']), ('L_s', ['9e-05'])]:
        print('SOURCE', n, p[n]['value'], p[n]['source'], any(s in TXT152 for s in pats))
    # every sourced param of S142 kept identically
    op = {q['name']: q for q in O['params']}
    print('SOURCES kept from S142:', all(op[k] == p[k] for k in op))


# ---------------------------------------------------------------- conservation in 1-D
def check_conservation():
    X, L = sp.symbols('X L', positive=True)
    q = sp.Function('q')
    print('CONS: int_0^L d(flux)/dX dX =', sp.integrate(sp.diff(q(X), X), (X, 0, L)),
          '; water F1 and energy F1 contain J_g with factors -1 and -L_sub:',
          [sp.diff(P(M['equations']['rho_v']['F1'][0]), sp.Symbol('J_gx')),
           sp.diff(P(M['equations']['T_K']['F1'][0]), sp.Symbol('J_gx'))])


if __name__ == '__main__':
    for f in [check_structure, check_c1, check_c2, check_units, check_no_grain, check_grain_states,
              check_roundtrip, check_eps_g, check_conservation]:
        print('==', f.__name__)
        f()
