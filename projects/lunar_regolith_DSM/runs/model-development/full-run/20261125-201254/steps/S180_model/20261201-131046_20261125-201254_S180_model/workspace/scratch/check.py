"""Checks of model.json (S180). One function per checked step."""
import json, math, random, re
import sympy as sp
from sympy.parsing.sympy_parser import parse_expr

M = json.load(open('model.json'))
S107 = json.load(open('inputs/S107_model.json'))
PJ = json.load(open('inputs/parameters.json'))
FUNCS = {'exp': sp.exp, 'log': sp.log, 'sqrt': sp.sqrt, 'tanh': sp.tanh, 'sinh': sp.sinh,
         'cosh': sp.cosh, 'sin': sp.sin, 'cos': sp.cos, 'Abs': sp.Abs, 'Max': sp.Max, 'Min': sp.Min,
         'pi': sp.pi}
NAME_RE = re.compile(r'[A-Za-z][A-Za-z0-9_]*')


def P(s):
    names = set(NAME_RE.findall(str(s))) - set(FUNCS)
    loc = dict(FUNCS)
    loc.update({n: sp.Symbol(n) for n in names})
    return parse_expr(str(s), local_dict=loc, evaluate=True)


def field_names(model):
    out = []
    for f in model['fields']:
        u = f['name']
        out += [u, u + '_t'] + ['grad_%s_%s' % (u, c) for c in 'xyz']
    for a in model['aux']:
        out += [a['name']] + ['grad_%s_%s' % (a['name'], c) for c in 'xyz']
    return out


def model_exprs(model):
    """All (label, expr string) pairs with their allowed-name context."""
    items = []
    for fn in model.get('functions', []):
        items.append(('function ' + fn['name'], fn['expr']))
    for k, eq in model['equations'].items():
        items.append(('F0 ' + k, eq['F0']))
        F1 = eq.get('F1')
        if isinstance(F1, list):
            for i, c in enumerate(F1):
                items.append(('F1 %s %d' % (k, i), c))
    return items


# ---------------------------------------------------------------- schema
def check_schema():
    try:
        import jsonschema
    except ImportError:
        print('jsonschema not installed; schema not checked')
        return
    sch = json.load(open('inputs/model_format.schema.json'))
    jsonschema.validate(M, sch)
    print('model.json validates against model_format.schema.json: True')


# ---------------------------------------------------------------- names
def check_names():
    params = [p['name'] for p in M['params']]
    base = set(field_names(M)) | set(params) | {'x', 'y', 'z', 't'}
    defined = set(base)
    bad = []
    for fn in M['functions']:
        used = set(NAME_RE.findall(fn['expr'])) - set(FUNCS)
        if used - defined:
            bad.append((fn['name'], used - defined))
        defined.add(fn['name'])
    for lab, e in model_exprs(M):
        if lab.startswith('function'):
            continue
        used = set(NAME_RE.findall(e)) - set(FUNCS)
        if used - defined:
            bad.append((lab, used - defined))
    # contracts
    tc_allowed = set([f['name'] for f in M['fields']]) | {a['name'] for a in M['aux']} | set(params) | {'x', 'y', 'z'}
    for k, e in M['to_contract'].items():
        used = set(NAME_RE.findall(e)) - set(FUNCS)
        if used - tc_allowed:
            bad.append(('to_contract ' + k, used - tc_allowed))
    fc_allowed = {'ice_fraction', 'gas_fraction', 'T', 'rho_v'} | {a['name'] for a in M['aux']} | set(params) | {'x', 'y', 'z'}
    for k, e in M['from_contract'].items():
        used = set(NAME_RE.findall(e)) - set(FUNCS)
        if used - fc_allowed:
            bad.append(('from_contract ' + k, used - fc_allowed))
    print('undeclared names:', bad)
    # unused params and functions
    alltext = ' '.join(e for _, e in model_exprs(M))
    alltext += ' ' + ' '.join(M['to_contract'].values()) + ' ' + ' '.join(M['from_contract'].values())
    for f in M['fields']:
        alltext += ' ' + ' '.join(str(v) for v in f['test_range'] + f.get('bounds', []))
    for p in M['params']:
        if 'resolution' in p:
            alltext += ' ' + ' '.join(str(v) for v in p['resolution']['bounds']) + ' ' + str(p['resolution']['choice'])
    used = set(NAME_RE.findall(alltext))
    unused_p = [p for p in params if p not in used]
    # a function counts as used if a later expression (not its own) uses it
    unused_f = []
    for fn in M['functions']:
        others = alltext.replace(fn['expr'], '')
        if fn['name'] not in set(NAME_RE.findall(others)):
            unused_f.append(fn['name'])
    print('unused params:', unused_p, '; unused functions:', unused_f)
    gone = [n for n in ['eps_g', 'eps_gc', 'eps_lo', 'l_g', 'L_s', 'sig_g', 'a_r', 'lam_s', 'kap', 'phi_e', 'dphi_e', 'J_gx'] if n in used or n in params]
    print('removed names still present:', gone)
    # bare numbers in expressions (only integers and simple fractions allowed)
    nums = set()
    for _, e in model_exprs(M):
        for m in re.finditer(r'(?<![A-Za-z_0-9])(\d+\.\d*|\d*\.\d+|\d+e-?\d+)', e):
            nums.add(m.group(0))
    print('non-integer bare numbers in expressions:', sorted(nums))


# ---------------------------------------------------------------- units
def check_units():
    import pint
    ureg = pint.UnitRegistry()
    U = {}
    for f in M['fields']:
        u = ureg(f['units']).units if f['units'] != '1' else ureg.dimensionless
        U[f['name']] = 1 * u
        U[f['name'] + '_t'] = 1 * u / ureg.s
        for c in 'xyz':
            U['grad_%s_%s' % (f['name'], c)] = 1 * u / ureg.m
    for a in M['aux']:
        U[a['name']] = 1 * ureg.dimensionless
        for c in 'xyz':
            U['grad_%s_%s' % (a['name'], c)] = 1 / ureg.m
    for p in M['params']:
        U[p['name']] = 1 * (ureg(p['units']) if p['units'] != '1' else ureg.dimensionless)

    def D(e):
        if e.is_Number or e in (sp.pi,):
            return 1 * ureg.dimensionless
        if e.is_Symbol:
            return U[e.name]
        if e.is_Add:
            ds = [D(a) for a in e.args]
            for d in ds[1:]:
                if d.dimensionality != ds[0].dimensionality:
                    raise ValueError('Add mismatch %s: %s vs %s' % (e, ds[0].units, d.units))
            return ds[0]
        if e.is_Mul:
            r = 1 * ureg.dimensionless
            for a in e.args:
                r = r * D(a)
            return r
        if e.is_Pow:
            b, x = e.args
            if x.is_Number:
                return D(b) ** float(x)
            if D(b).dimensionality or D(x).dimensionality:
                raise ValueError('symbolic power of dimensional base %s' % e)
            return 1 * ureg.dimensionless
        if isinstance(e, (sp.Min, sp.Max)):
            ds = [D(a) for a in e.args if not (a.is_Number and a == 0)]
            for d in ds[1:]:
                if d.dimensionality != ds[0].dimensionality:
                    raise ValueError('Min/Max mismatch %s' % e)
            return ds[0] if ds else 1 * ureg.dimensionless
        if isinstance(e, (sp.exp, sp.log, sp.cos, sp.sin, sp.tanh)):
            if D(e.args[0]).dimensionality:
                raise ValueError('transcendental of dimensional arg %s' % e)
            return 1 * ureg.dimensionless
        raise ValueError('unknown node %s' % type(e))

    bad = []
    for fn in M['functions']:
        d = D(P(fn['expr']))
        decl = ureg(fn['units']) if fn['units'] != '1' else 1 * ureg.dimensionless
        if d.dimensionality != decl.dimensionality:
            bad.append((fn['name'], str(d.units), fn['units']))
        U[fn['name']] = 1 * decl.units if hasattr(decl, 'units') else decl
    res = {}
    fu = {f['name']: f for f in M['fields']}
    for k, eq in M['equations'].items():
        d0 = D(P(eq['F0']))
        d1 = [D(P(c)) for c in eq['F1']]
        same = all((c / ureg.m).dimensionality == d0.dimensionality for c in d1)
        res[k] = (str(d0.to_base_units().units), same)
    # each term of each F0 and F1
    terms = {}
    for k, eq in M['equations'].items():
        terms[k] = sorted({str(D(a).to_base_units().units) for a in sp.Add.make_args(P(eq['F0']))})
        terms[k + ' F1x'] = sorted({str(D(a).to_base_units().units) for a in sp.Add.make_args(sp.expand(P(eq['F1'][0])))})
    print('function unit mismatches:', bad)
    print('F0 units and F1/m same as F0:', res)
    print('units of the terms:', terms)
    # contracts dimensionless
    print('to_contract ice/gas dimensionless:', [D(P(M['to_contract'][k])).dimensionless for k in ['ice_fraction', 'gas_fraction']])


# ---------------------------------------------------------------- params
def check_params():
    flat = {}

    def walk(d):
        for k, v in d.items():
            if isinstance(v, dict):
                if 'value' in v and isinstance(v['value'], (int, float)):
                    flat[k] = v['value']
                walk(v)
    walk(PJ)
    flat['p_a'] = PJ['conditions']['pressure']['value']
    flat['P_1'] = 1.0
    flat['T_1'] = 1.0
    out = []
    for p in M['params']:
        if 'value' in p and 'source' not in p:
            ok = p['name'] in flat and abs(flat[p['name']] - p['value']) <= 1e-12 * abs(p['value'])
            if not ok:
                out.append(p['name'])
    print('parameters.json values that do not match:', out)
    # sourced numbers appear in their source step file
    miss = []
    for p in M['params']:
        if 'source' in p:
            f = 'inputs/%s_answer.json' % p['source']
            txt = open(f).read()
            v = p['value']
            forms = {repr(v), '%g' % v, '%.4g' % v, '%.3e' % v, '%.1e' % v, '%.0e' % v, str(v).rstrip('0').rstrip('.')}
            forms |= {s.replace('e-0', 'e-') for s in forms}
            if not any(s in txt for s in forms):
                miss.append((p['name'], p['source'], v))
    print('sourced params whose number is not found in the source file text:', miss)


# ---------------------------------------------------------------- S179 transcription
def _s179_entries():
    A = json.load(open('inputs/S179_answer.json'))
    x, y, z, t = sp.symbols('x y z t')
    loc = {}
    for n in ['T_K', 'rho_v', 's_bar', 'x_s', 'pos', 'lambda_c', 'U_s', 'N_g', 'pore_mask', 'phi', 'S_g',
              'Kphi_x', 'Kphi_y', 'Kphi_z']:
        loc[n] = sp.Function(n)
    for n in ['delta_s', 's_cap', 'Delta_sbar', 'T_hi', 'U_imax', 'delta_a', 'W', 'epsilon_d']:
        loc[n] = sp.Symbol(n)
    loc.update({'x': x, 'y': y, 'z': z, 't': t, 'Derivative': sp.Derivative})
    tup = parse_expr(A['result_expr'], local_dict=loc, evaluate=False)
    pm = loc['pore_mask'](x, y, z)
    ph = loc['phi'](x, y, z, t)
    rep = {}
    for c, s in zip('xyz', (x, y, z)):
        rep[sp.Derivative(pm, s)] = sp.Symbol('grad_pore_mask_' + c)
        rep[sp.Derivative(ph, s)] = sp.Symbol('grad_phi_' + c)
    rep[loc['N_g'](x, y, z)] = sp.Symbol('N_g')
    rep[loc['S_g'](x, y, z)] = sp.Symbol('S_g')
    return tup, rep, loc, (x, y, z, t)


def check_kphi():
    tup, rep, loc, (x, y, z, t) = _s179_entries()
    out = []
    for i, c in zip((6, 7, 8), 'xyz'):
        e = sp.sympify(tup[i]).doit() if False else tup[i]
        e = e.xreplace(rep)
        K = loc['Kphi_' + c](x, y, z, t)
        rhs = sp.solve(sp.Eq(e, 0), K)[0]
        mine = P([f for f in M['functions'] if f['name'] == 'Kphi_' + c][0]['expr'])
        out.append(sp.simplify(rhs - mine))
    e5 = tup[5].xreplace(rep)
    ng = sp.solve(sp.Eq(e5, 0), sp.Symbol('N_g'))[0]
    mine_ng = P([f for f in M['functions'] if f['name'] == 'N_g'][0]['expr'])
    print('S179 Kphi - model Kphi (x,y,z):', out, '; S179 N_g - model N_g:', sp.simplify(ng - mine_ng))
    F1 = [P(c) for c in M['equations']['phi']['F1']]
    print('phi F1 - (S_g W^2 grad phi + Kphi):', [sp.simplify(F1[i] - (sp.Symbol('S_g') * sp.Symbol('W')**2 * sp.Symbol('grad_phi_' + c) + sp.Symbol('Kphi_' + c))) for i, c in enumerate('xyz')])
    # S174 total tensor: S_g W^2 I + K_g equals the S174 result flux
    gp = sp.Matrix(sp.symbols('grad_pore_mask_x grad_pore_mask_y grad_pore_mask_z'))
    gf = sp.Matrix(sp.symbols('grad_phi_x grad_phi_y grad_phi_z'))
    Sg, W, ed, da = sp.symbols('S_g W epsilon_d delta_a')
    Pm = gp * gp.T / (gp.dot(gp) + da**2 / W**2)
    Kg = W**2 * (1 - Sg) * (Pm + ed * (sp.eye(3) - Pm))
    subsN = {sp.Symbol('N_g'): gp.dot(gp) + da**2 / W**2}
    mineK = sp.Matrix([P(f['expr']).subs(subsN) for f in M['functions'] if f['name'] in ('Kphi_x', 'Kphi_y', 'Kphi_z')])
    print('K_g grad phi (S174 S5) - model Kphi:', list(sp.simplify(Kg * gf - mineK)))


def check_sbar():
    tup, rep, loc, (x, y, z, t) = _s179_entries()
    e = tup[1]
    xs = sp.Symbol('x_s')
    e = e.replace(lambda a: isinstance(a, sp.Function) and a.func == loc['x_s'], lambda a: xs)
    e = e.replace(lambda a: isinstance(a, sp.Function) and a.func == loc['pos'], lambda a: sp.Max(a.args[0], 0))
    sb = loc['s_bar'](loc['T_K'](x, y, z, t), loc['rho_v'](x, y, z, t))
    rhs = sb - e
    mine = P([f for f in M['functions'] if f['name'] == 's_bar'][0]['expr'])
    vals = {sp.Symbol('s_cap'): 0.5, sp.Symbol('delta_s'): 0.005}
    f1 = sp.lambdify(xs, rhs.subs(vals), 'math')
    f2 = sp.lambdify(xs, mine.subs(vals), 'math')
    pts = [i / 1000.0 for i in range(-1000, 1001)] + [0.495 + i * 1e-4 for i in range(101)]
    print('max |S179 s_bar - model s_bar| on [-1, 1]:', max(abs(f1(v) - f2(v)) for v in pts))
    clip = lambda v: min(max(v, -0.5), 0.5)
    d = [(abs(f2(v) - clip(v)), v) for v in pts]
    print('max |s_bar - clip|:', max(d)[0], 'at x_s =', max(d)[1],
          '; max outside 0.495<|x_s|<0.505:', max(a for a, v in d if not (0.495 < abs(v) < 0.505)))
    Q = lambda s: 1 + 1.9582 * s**2 - 7.5986 * s**4 + 24.7965 * s**6 - 34.8477 * s**8
    print('max relative change of tau_phi (= of 1/Q_s):', max(abs(Q(clip(v)) / Q(f2(v)) - 1) for v in pts))


# ---------------------------------------------------------------- storage rates
def check_storage():
    t = sp.Symbol('t')
    ph, rv, TK = sp.Function('phi')(t), sp.Function('rho_v')(t), sp.Function('T_K')(t)
    rho_i, da, ec, Sg, L, ci, Cg, cr, rr, T0 = sp.symbols('rho_i delta_a eps_c S_g L_sub c_i C_g c_r rho_r T_0')
    v = ph - 1 - da / 4
    branches = {'phi<=1+da/4': 1 - ph, 'bend': 1 - ph + v**2 / da, 'beyond': 1 - ph + (da / 2)**2 / da + v - da / 2}
    dgb = {'phi<=1+da/4': -1, 'bend': -1 + v / (da / 2), 'beyond': 0}
    out = {}
    for b, g in branches.items():
        a_s = da + (1 - da) * g
        A = Sg * a_s + ec * (1 - Sg)
        m = rho_i * Sg * ph + rv * A
        Cv = ci * rho_i * Sg * ph + Cg * Sg * (1 - ph) + cr * rr * (1 - Sg)
        e = Cv * (TK - T0) + L * rv * A
        sub = {sp.Symbol('rho_i'): rho_i}
        dm = P(M['functions'][[f['name'] for f in M['functions']].index('dm_dt')]['expr'])
        de = P(M['functions'][[f['name'] for f in M['functions']].index('de_dt')]['expr'])
        rp = {sp.Symbol('dg_c'): dgb[b], sp.Symbol('A_v'): A, sp.Symbol('C_v'): Cv,
              sp.Symbol('phi_t'): sp.diff(ph, t), sp.Symbol('rho_v_t'): sp.diff(rv, t), sp.Symbol('T_K_t'): sp.diff(TK, t),
              sp.Symbol('phi'): ph, sp.Symbol('rho_v'): rv, sp.Symbol('T_K'): TK}
        out[b] = (sp.simplify(sp.diff(m, t) - dm.subs(rp)), sp.simplify(sp.diff(e, t) - de.subs(rp)))
    print('d m_t/dt - dm_dt, d e_t/dt - de_dt per g_c branch:', out)
    # g_c and dg_c functions match the branches numerically, and dg_c is the derivative of g_c
    fn = {f['name']: f['expr'] for f in M['functions']}
    gc = P(fn['g_c']).subs(sp.Symbol('v_c'), P(fn['v_c']))
    dgc = P(fn['dg_c']).subs(sp.Symbol('v_c'), P(fn['v_c']))
    f = sp.lambdify(sp.Symbol('phi'), gc.subs(sp.Symbol('delta_a'), 1e-5), 'math')
    fd = sp.lambdify(sp.Symbol('phi'), dgc.subs(sp.Symbol('delta_a'), 1e-5), 'math')
    pts = [1 + k * 1e-6 for k in range(-20, 20)] + [0.0, 0.3, 0.7, 1.0]
    h = 1e-9
    print('max |FD(g_c) - dg_c| around the bend:', max(abs((f(p + h) - f(p - h)) / (2 * h) - fd(p)) for p in pts if abs(p - 1 - 2.5e-6) > 2e-9 and abs(p - 1 - 7.5e-6) > 2e-9),
          '; dg_c on [0, 1+da/4]:', {fd(p) for p in [0.0, 0.5, 1.0, 1 + 2.5e-6]},
          '; max |g_c - (1-phi)| on [0,1]:', max(abs(f(p) - (1 - p)) for p in [i / 100 for i in range(101)]))


# ---------------------------------------------------------------- numeric evaluator
def evaluate(model, env, overrides=None):
    env = dict(env)
    for p in model['params']:
        if 'value' in p and p['name'] not in env:
            env[p['name']] = p['value']
    if overrides:
        env.update(overrides)
    mods = [{'Min': min, 'Max': max, 'Abs': abs}, 'math']
    for fn in model['functions']:
        e = P(fn['expr'])
        syms = sorted(e.free_symbols, key=lambda s: s.name)
        env[fn['name']] = float(sp.lambdify(syms, e, mods)(*[env[s.name] for s in syms]))
    out = {}
    for k, eq in model['equations'].items():
        vals = []
        for e in [eq['F0']] + (eq['F1'] if isinstance(eq['F1'], list) else [eq['F1'].replace('_i', '_%s' % c) for c in 'xyz']):
            ee = P(e)
            syms = sorted(ee.free_symbols, key=lambda s: s.name)
            vals.append(float(sp.lambdify(syms, ee, mods)(*[env[s.name] for s in syms])))
        out[k] = vals
    return out, env


def rand_state(rng, Us_scale):
    temp0 = rng.uniform(-80, 0)
    TK = temp0 + 273.15 + rng.uniform(-0.05, 0.05)
    P_vs = math.exp(-5865.0 / TK + 22.24 + 0.01375 * TK - 3.403e-05 * TK**2 + 2.697e-08 * TK**3 + 0.6918 * math.log(TK))
    rvs = 2.9915e-26 * P_vs / (1.380649e-23 * TK)
    env = {'temp0': temp0, 'alpha_c': 10 ** rng.uniform(-4, 0), 'theta': math.radians(rng.uniform(20, 160)),
           'W': 1.5e-7, 'phi': rng.uniform(0.01, 0.99), 'rho_v': rvs * (1 + rng.uniform(-1, 1) * Us_scale), 'T_K': TK,
           'phi_t': rng.uniform(-1, 1) * 1e-3, 'rho_v_t': rng.uniform(-1, 1) * 1e-9, 'T_K_t': rng.uniform(-1, 1) * 1e-3,
           'pore_mask': 1.0, 'x': 0.0, 'y': 0.0, 'z': 0.0, 't': 0.0}
    for u, s in (('phi', 1e6), ('rho_v', rvs * 1e3), ('T_K', 1e3)):
        for c in 'xyz':
            env['grad_%s_%s' % (u, c)] = rng.uniform(-1, 1) * s
    for c in 'xyz':
        env['grad_pore_mask_' + c] = 0.0
    return env


def check_no_grain():
    rng = random.Random(1)
    s107_extra = {'psi_s': 1.0, 'psi_s_t': 0.0, 'grad_psi_s_x': 0.0, 'grad_psi_s_y': 0.0, 'grad_psi_s_z': 0.0,
                  'ell_s': 3e-7, 'xi_g': 1.5e-7, 'R_gmin': 2.5e-6}
    worst = 0.0
    worst_band = 0.0
    nb = 0
    for k in range(300):
        env = rand_state(rng, 1e-3)
        a, ea = evaluate(M, env)
        b, eb = evaluate(S107, dict(env, **s107_extra))
        for key in a:
            for va, vb in zip(a[key], b[key]):
                worst = max(worst, abs(va - vb) / max(abs(vb), 1e-300))
    # states with |x_s| inside the smoothing band
    for k in range(200):
        env = rand_state(rng, 0.0)
        e0 = evaluate(M, env)[1]
        target = rng.uniform(0.494, 0.506) * rng.choice([-1, 1])
        env['rho_v'] = e0['rho_vs'] * (1 + target / e0['lam_c'])
        a, ea = evaluate(M, env)
        b, eb = evaluate(S107, dict(env, **s107_extra))
        if 0.495 < abs(ea['x_s']) < 0.505:
            nb += 1
        worst_band = max(worst_band, abs(ea['tau_phi'] / eb['tau_phi'] - 1))
    print('pore_mask = 1, |U_s| <= 1e-3, 300 random states: max relative |model - S107| over every F0 and F1 component:', '%.2e' % worst)
    print('|x_s| in [0.494, 0.506] (%d of 200 inside the band): max relative tau_phi change vs S107: %.3e' % (nb, worst_band))


# ---------------------------------------------------------------- contract maps
def check_contract():
    tc = {k: P(v) for k, v in M['to_contract'].items()}
    fc = {k: P(v) for k, v in M['from_contract'].items()}
    mods = [{'Min': min, 'Max': max}, 'math']
    fi = sp.lambdify([sp.Symbol('phi'), sp.Symbol('pore_mask')], tc['ice_fraction'], mods)
    fg = sp.lambdify([sp.Symbol('phi'), sp.Symbol('pore_mask')], tc['gas_fraction'], mods)
    bp = sp.lambdify([sp.Symbol('ice_fraction'), sp.Symbol('pore_mask'), sp.Symbol('delta_w')], fc['phi'], mods)
    err, mn, mx_sum = 0.0, 1.0, 0.0
    for S in [1e-6, 1e-3, 0.1, 0.5, 0.9, 1.0]:
        for i in range(101):
            ph = i / 100
            I, G = fi(ph, S), fg(ph, S)
            mn = min(mn, I, G)
            mx_sum = max(mx_sum, I + G - S)
            err = max(err, abs(bp(I, S, 1e-6) - ph))
    print('round trip max |phi back - phi| for S_g >= delta_w:', err, '; min of fractions:', mn, '; max (ice + gas - S_g):', mx_sum)
    print('at pore_mask = 0: ice, gas at phi = 1:', fi(1.0, 0.0), fg(1.0, 0.0), '; back map phi for ice_fraction 0 and 0.3:', bp(0.0, 0.0, 1e-6), bp(0.3, 0.0, 1e-6))
    print('to_contract ice - S_g*Min(Max(phi,0),1):', sp.simplify(tc['ice_fraction'] - sp.Min(sp.Max(sp.Symbol('pore_mask'), 0), 1) * sp.Min(sp.Max(sp.Symbol('phi'), 0), 1)))


# ---------------------------------------------------------------- one-time initialization bound
def check_init():
    s, h, n = sp.symbols('S h n', positive=True)
    print('max of S(1-S) on [0,1]:', sp.maximum(s * (1 - s), s, sp.Interval(0, 1)))
    # partition of unity: phi_h = sum_pore N_j phi_j + sum_grain N_j phi_j, P_m = sum_pore N_j
    # rise of counted ice = S_g * sum_grain N_j (phi0_j - 0) <= S_g * sum_grain N_j = S_g (1 - S_g)
    # quadratic B-spline step across a flat wall along a mesh direction (uniform knots, spacing h)
    knots = [sp.Integer(k) for k in range(-3, 8)]
    xx = sp.Symbol('xx')
    basis = sp.bspline_basis_set(2, knots, xx)
    # control j is a pore control for j >= 4 (P_m = 1), a grain control for j < 4
    Pm = sum(basis[j] for j in range(4, len(basis)))
    # the basis is complete (sums to 1) only on [knots[2], knots[-3]] = [-1, 5]
    tot = sum(basis)
    print('partition of unity on [-1,5]:', {float(tot.subs(xx, sp.Rational(k, 7))) for k in range(-7, 35)})
    integ = sp.integrate(sp.piecewise_fold(Pm * (1 - Pm)), (xx, -1, 5))
    print('int S_g (1 - S_g) dn across the wall, in units of h:', sp.nsimplify(integ), '=', float(integ))
    vals = [float(Pm.subs(xx, sp.Rational(k, 20))) for k in range(-20, 101)]
    print('P_m range across the band:', min(vals), max(vals), '; width of 0<P_m<1 in h:', sum(1 for v in vals if 0 < v < 1) / 20)
    # rise with the S177 map f_ice = S_g phi when grain controls go 0 -> c in [0,1]
    c = sp.Symbol('c')
    phi_before = Pm * 1 + (1 - Pm) * 0
    phi_after = Pm * 1 + (1 - Pm) * c
    rise = sp.simplify(Pm * (phi_after - phi_before) - c * Pm * (1 - Pm))
    print('rise - c S_g (1 - S_g):', rise)


# ---------------------------------------------------------------- numerical coefficients
def check_coefficients():
    kB, mw, ri, gam = 1.380649e-23, 2.9915e-26, 919.0, 0.109
    W = 1.5e-7
    ub = min(math.sqrt(0.04) * 2.5e-6, 0.05 * 2.5e-5 / (2 * 3.352 * (1 - 0.02 / 2.29)), 0.05 * 2.5e-5 / (2 * 3.36120802),
             6 * 0.5 * gam * mw / (math.sqrt(2) * ri * kB * 273.15 * 0.008))
    print('W bounds [h_m, upper]: [1.5e-07, %.4e]; choice h_m inside: %s' % (ub, 1.5e-7 <= W <= ub))
    da, eq = 1e-5, 0.05
    elo = da * (1 + da) / 2
    l = 5 / 90
    ehi = eq * l / (1 - eq * (1 - l))
    gm = math.sqrt(elo * ehi)
    print('eps_c: lo %.4e hi(5/90) %.4e geo mean %.4e -> 10^floor(log10) = %g; margins %.1f, %.1f' % (elo, ehi, gm, 10 ** math.floor(math.log10(gm)), ehi / 1e-4, 1e-4 / elo))
    rb = 1e-4 / (l + 1e-4 * (1 - l))
    l50 = 50 / 90
    print('leak r_b 5 um: %.3e, 50 um: %.3e; L_s at which eps_hi = 1e-4 (5 um grains): %.3e m' % (rb, 1e-4 / (l50 + 1e-4 * (1 - l50)), 5e-6 * (eq * (1 - 1e-4)) / (1e-4 * (1 - eq))))
    lam = math.sqrt(2) * W * ri * kB * 273.15 / (6 * gam * mw)
    print('delta_s bound s_cap - lam_c(T_hi) U_imax = %.4f; delta_s = 0.005 = s_cap/100 inside: %s' % (0.5 - lam * 0.008, 0.005 <= 0.5 - lam * 0.008))
    print('epsilon_d in [100 delta_w, 0.1 deg sin 20 deg] = [%.2e, %.3e]: %s' % (100e-6, math.radians(0.1) * math.sin(math.radians(20)), 1e-4 <= 2.5e-4 <= math.radians(0.1) * math.sin(math.radians(20))))
    print('A_v floor min(da(1+da)/2, eps_c) = %.5e' % min(elo, 1e-4))


if __name__ == '__main__':
    for f in [check_schema, check_names, check_units, check_params, check_kphi, check_sbar, check_storage,
              check_no_grain, check_contract, check_init, check_coefficients]:
        print('---', f.__name__)
        try:
            f()
        except Exception as ex:
            print('FAILED:', type(ex).__name__, ex)
