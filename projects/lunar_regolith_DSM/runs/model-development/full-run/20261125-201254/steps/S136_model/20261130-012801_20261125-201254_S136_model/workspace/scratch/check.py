"""Checks of model.json (S136). Run: python scratch/check.py"""
import json, re, math, random
import sympy as sp
import pint
import mpmath as mp

mp.mp.dps = 50
ureg = pint.UnitRegistry()
M = json.load(open('model.json'))
OLD = json.load(open('inputs/S123_model.json'))
FUNCS = ['exp', 'log', 'sqrt', 'tanh', 'sinh', 'cosh', 'sin', 'cos', 'Abs', 'Max', 'Min']


def names_of(model):
    fields = [f['name'] for f in model['fields']]
    aux = [a['name'] for a in model['aux']]
    params = [p['name'] for p in model['params']]
    funcs = [f['name'] for f in model.get('functions', [])]
    base = list(params) + ['x', 'y', 'z', 't']
    for u in fields + aux:
        base += [u] + [f'grad_{u}_{c}' for c in 'xyz']
    for u in fields:
        base.append(f'{u}_t')
    return fields, aux, params, funcs, base


def symtab(model):
    fields, aux, params, funcs, base = names_of(model)
    loc = {n: sp.Symbol(n) for n in base + funcs + ['ice_fraction', 'gas_fraction', 'T']}
    loc.update({'Max': sp.Max, 'Min': sp.Min, 'Abs': sp.Abs, 'exp': sp.exp, 'log': sp.log, 'sqrt': sp.sqrt,
                'tanh': sp.tanh, 'sinh': sp.sinh, 'cosh': sp.cosh, 'sin': sp.sin, 'cos': sp.cos, 'pi': sp.pi})
    return loc


def P(s, loc):
    return sp.parse_expr(str(s), local_dict=loc, evaluate=True)


def expanded(model):
    """function name -> expression in base names only"""
    loc = symtab(model)
    out = {}
    for f in model['functions']:
        e = P(f['expr'], loc)
        e = e.subs({sp.Symbol(k): v for k, v in out.items()})
        out[f['name']] = e
    return out, loc


def full(expr_str, model, exp=None):
    if exp is None:
        exp, loc = expanded(model)
    loc = symtab(model)
    e = P(expr_str, loc)
    return e.subs({sp.Symbol(k): v for k, v in exp.items()})


# ---------------------------------------------------------------- names
def check_names():
    fields, aux, params, funcs, base = names_of(M)
    declared = set(base)
    bad = []
    tok = re.compile(r'[A-Za-z_][A-Za-z0-9_]*')
    def scan(s, where, allowed):
        for w in tok.findall(str(s)):
            if w in FUNCS or w == 'pi' or w in allowed:
                continue
            if re.fullmatch(r'e\d*', w):
                continue
            bad.append((where, w))
    avail = set(declared)
    for f in M['functions']:
        scan(f['expr'], 'fn ' + f['name'], avail)
        avail.add(f['name'])
    for k, e in M['equations'].items():
        for s in [e['F0']] + list(e['F1']):
            scan(s, 'eq ' + k, avail)
    no_t = set(declared) - {f'{u}_t' for u in fields}
    no_grad = {n for n in set(params) | set(fields) | set(aux) | {'x', 'y', 'z'}}
    for k, s in M['to_contract'].items():
        scan(s, 'to ' + k, no_grad)
    for k, s in M['from_contract'].items():
        scan(s, 'from ' + k, set(params) | set(aux) | {'ice_fraction', 'gas_fraction', 'T', 'rho_v', 'x', 'y', 'z'})
    for p in M['params']:
        if 'resolution' in p:
            r = p['resolution']
            for s in r['bounds'] + [r['choice']]:
                scan(s, 'res ' + p['name'], set(params))
    for f in M['fields']:
        for s in f.get('test_range', []) + f.get('bounds', []):
            scan(s, 'field ' + f['name'], set(params))
    # F1 must not have time derivatives
    tder = [(k, s) for k, e in M['equations'].items() for s in e['F1'] if re.search(r'\b\w+_t\b', s)]
    # bare numbers
    nums = set()
    for f in M['functions']:
        nums |= set(re.findall(r'(?<![A-Za-z_0-9.])\d+\.?\d*(?:e-?\d+)?', f['expr']))
    for e in M['equations'].values():
        for s in [e['F0']] + list(e['F1']):
            nums |= set(re.findall(r'(?<![A-Za-z_0-9.])\d+\.?\d*(?:e-?\d+)?', s))
    for s in M['to_contract'].values():
        nums |= set(re.findall(r'(?<![A-Za-z_0-9.])\d+\.?\d*(?:e-?\d+)?', s))
    eqs_match_fields = sorted(M['equations']) == sorted(fields)
    removed = ['psi_s', 'xi_g', 'ell_s', 'c_ext', 'S_sh', 'dS_sh', 'gpsi_n', 'w_dt', 'chi_e', 'N_psi', 'G_e',
               'F_ex_x', 'F_ex_y', 'F_ex_z', 'D_e', 'm_sh']
    def strip(o):
        if isinstance(o, dict):
            return {k: strip(v) for k, v in o.items() if k != 'description'}
        if isinstance(o, list):
            return [strip(v) for v in o]
        return o
    txt = json.dumps(strip(M))
    present = [r for r in removed if re.search(r'"%s"|\b%s\b' % (r, r), txt)]
    # schema
    try:
        import jsonschema
        jsonschema.validate(M, json.load(open('inputs/model_format.schema.json')))
        sch = 'valid'
    except ImportError:
        sch = 'jsonschema not installed'
    except Exception as ex:
        sch = 'INVALID: ' + str(ex)[:200]
    print(f"NAMES: undeclared {bad} ; time derivatives in F1 {tder} ; equations = fields: {eqs_match_fields} ; "
          f"bare numbers {sorted(nums)} ; removed names still present {present} ; schema: {sch}")
    # sources
    nosrc = [p['name'] for p in M['params'] if 'value' in p and 'source' not in p
             and 'parameters.json' not in p.get('description', '')]
    res = [(p['name'], p['resolution']['choice'], p['resolution']['elements_per_length'])
           for p in M['params'] if 'resolution' in p]
    print(f"PARAMS: value params without a source {nosrc} ; resolution lengths {res}")


# ---------------------------------------------------------------- units
def dims_table(model):
    t = {}
    for f in model['fields']:
        u = ureg(f['units']).to_base_units()
        t[f['name']] = 1 * u.units
        t[f['name'] + '_t'] = 1 * u.units / ureg.s
        for c in 'xyz':
            t[f'grad_{f["name"]}_{c}'] = 1 * u.units / ureg.m
    for a in model['aux']:
        u = ureg(a['units']).to_base_units()
        t[a['name']] = 1 * u.units
        for c in 'xyz':
            t[f'grad_{a["name"]}_{c}'] = 1 * u.units / ureg.m
    for p in model['params']:
        t[p['name']] = 1 * ureg(p['units']).to_base_units().units
    for c in 'xyz':
        t[c] = 1 * ureg.m
    t['t'] = 1 * ureg.s
    return t


class Wild:  # bare zero: compatible with anything
    pass


def udim(e, t):
    if e.is_Number:
        return Wild() if e == 0 else 1 * ureg.dimensionless
    if e is sp.pi:
        return 1 * ureg.dimensionless
    if e.is_Symbol:
        return t[e.name]
    if isinstance(e, sp.Add):
        ds = [udim(a, t) for a in e.args]
        ds = [d for d in ds if not isinstance(d, Wild)]
        for d in ds[1:]:
            if d.dimensionality != ds[0].dimensionality:
                raise ValueError(f'Add mismatch {ds[0].units} vs {d.units} in {e}')
        return ds[0] if ds else Wild()
    if isinstance(e, sp.Mul):
        r = 1 * ureg.dimensionless
        for a in e.args:
            d = udim(a, t)
            if isinstance(d, Wild):
                return Wild()
            r = r * d
        return r
    if isinstance(e, sp.Pow):
        b = udim(e.base, t)
        if not e.exp.is_Number:
            if not udim(e.exp, t).dimensionless or not b.dimensionless:
                raise ValueError(f'non-numeric power of dimensional base {e}')
            return 1 * ureg.dimensionless
        return b ** float(e.exp)
    if isinstance(e, (sp.Max, sp.Min)):
        ds = [udim(a, t) for a in e.args]
        ds = [d for d in ds if not isinstance(d, Wild)]
        for d in ds[1:]:
            if d.dimensionality != ds[0].dimensionality:
                raise ValueError(f'Max/Min mismatch in {e}')
        return ds[0] if ds else Wild()
    if isinstance(e, sp.Abs):
        return udim(e.args[0], t)
    if isinstance(e, (sp.exp, sp.log, sp.sin, sp.cos, sp.tanh, sp.sinh, sp.cosh)):
        d = udim(e.args[0], t)
        if not isinstance(d, Wild) and not d.dimensionless:
            raise ValueError(f'dimensional argument in {e}: {d.units}')
        return 1 * ureg.dimensionless
    raise ValueError(f'unhandled {type(e)} {e}')


def check_units():
    t = dims_table(M)
    loc = symtab(M)
    mism = []
    for f in M['functions']:
        d = udim(P(f['expr'], loc), t)
        want = ureg(f['units']).to_base_units()
        if isinstance(d, Wild) or d.dimensionality != want.dimensionality:
            mism.append((f['name'], str(getattr(d, 'units', d)), f['units']))
        t[f['name']] = 1 * want.units
    out = []
    for k, e in M['equations'].items():
        d0 = udim(P(e['F0'], loc), t)
        # each additive term of F0
        terms0 = [str(udim(a, t).to_base_units().units) for a in sp.Add.make_args(P(e['F0'], loc))]
        d1 = [udim(P(s, loc), t) / ureg.m for s in e['F1']]
        same = all(x.dimensionality == d0.dimensionality for x in d1)
        out.append(f"{k}: F0 {d0.to_base_units().units} terms {terms0}; div F1 same: {same}")
    # resolution bounds and contract
    for p in M['params']:
        if 'resolution' in p:
            r = p['resolution']
            for s in r['bounds'] + [r['choice']]:
                d = udim(P(s, loc), t)
                if d.dimensionality != ureg.m.dimensionality:
                    mism.append(('res ' + p['name'], str(d.units), 'm'))
    for k, s in M['to_contract'].items():
        d = udim(P(s, loc), t)
        out.append(f"to_contract {k}: {d.to_base_units().units}")
    print('UNITS: functions mismatched', mism, ';', ' | '.join(out))


# ---------------------------------------------------------------- S135 equality
def s135_reference():
    """S135 result written with plain symbols (from S135 result_expr, S4/S5/S6/S9)."""
    s = sp.symbols
    phi, P_m, dw, da, rho_i, rho_v, T_K, T_0 = s('phi pore_mask delta_w delta_a rho_i rho_v T_K T_0')
    c_i, C_g, c_r, rho_r, k_i, k_a, k_r, L_sub, W, theta = s('c_i C_g c_r rho_r k_i k_a k_r L_sub W theta')
    Sg = sp.Min(sp.Max(P_m, 0), 1)
    w = dw + (1 - dw) * Sg
    Rd = lambda X: sp.Min(sp.Max(X, 0), dw) ** 2 / (2 * dw) + sp.Max(X - dw, 0)
    phie = phi - Rd(phi - Sg + dw) + Rd(phi - 1 + dw * Sg) + Rd(dw - Sg)
    a_s = da + (1 - da) * sp.Min(sp.Max(1 - phie / w, 0), 1)
    f_ice = phie
    f_gas = w * a_s
    m_t = rho_i * f_ice + rho_v * f_gas
    C_v = c_i * rho_i * phie + C_g * (w - phie) + c_r * rho_r * (1 - w)
    e_t = C_v * (T_K - T_0) + L_sub * rho_v * f_gas
    k_v = k_i * phie + k_a * (w - phie) + k_r * (1 - w)
    gx, gy, gz = s('grad_pore_mask_x grad_pore_mask_y grad_pore_mask_z')
    F_wet = sp.sqrt(2) * W * sp.cos(theta) * phi * (1 - phi) * sp.sqrt(gx**2 + gy**2 + gz**2 + da**2 / W**2)
    return dict(S_g=Sg, w_wt=w, phi_e=phie, a_s=a_s, m_t=m_t, C_v=C_v, e_t=e_t, k_v=k_v, F_wet=F_wet,
                f_ice=f_ice, f_gas=f_gas)


def check_s135():
    exp, loc = expanded(M)
    ref = s135_reference()
    T_0 = sp.Symbol('T_0')
    res = {}
    for k in ['S_g', 'w_wt', 'phi_e', 'a_s', 'm_t', 'C_v', 'e_t', 'k_v', 'F_wet']:
        mine = exp[k]
        r = ref[k].subs(T_0, exp['T_0']).subs(sp.Symbol('C_g'), exp['C_g'])
        res[k] = sp.simplify(mine - r) == 0
    # J and phi equation against S135 result
    phi, rv, TK = sp.symbols('phi rho_v T_K')
    gp = [sp.Symbol(f'grad_phi_{c}') for c in 'xyz']
    gr = [sp.Symbol(f'grad_rho_v_{c}') for c in 'xyz']
    gT = [sp.Symbol(f'grad_T_K_{c}') for c in 'xyz']
    W, da = sp.symbols('W delta_a')
    grT = [TK * gr[i] + rv * gT[i] for i in range(3)]
    Gn = sum(gp[i] * grT[i] for i in range(3)) / (sum(g**2 for g in gp) + da**2 / W**2)
    a_s = exp['a_s']
    Jref = [-exp['D_v'] * (a_s * grT[i] + (1 - a_s) * gp[i] * Gn) / TK for i in range(3)]
    res['J'] = all(sp.simplify(exp[f'J_{c}'] - Jref[i]) == 0 for i, c in enumerate('xyz'))
    Sg = exp['S_g']
    eq = M['equations']
    F0 = full(eq['phi']['F0'], M, exp)
    F0ref = (exp['w_wt'] * exp['tau_phi'] * (sp.Symbol('phi_t') + exp['G_lim']) + Sg * exp['f_dw']
             - Sg * exp['lam_c'] * exp['g_tl'] * exp['U_s'] - ref['F_wet'])
    res['phi F0'] = sp.simplify(F0 - F0ref) == 0
    res['phi F1'] = all(sp.simplify(full(eq['phi']['F1'][i], M, exp) - Sg * W**2 * gp[i]) == 0 for i in range(3))
    res['water F1'] = all(sp.simplify(full(eq['rho_v']['F1'][i], M, exp) + Sg * Jref[i]) == 0 for i in range(3))
    kv = ref['k_v']
    res['energy F1'] = all(sp.simplify(full(eq['T_K']['F1'][i], M, exp)
                                       - (kv * gT[i] - sp.Symbol('L_sub') * Sg * Jref[i])) == 0 for i in range(3))
    print('S135 EQUALITY:', ' ; '.join(f'{k} {v}' for k, v in res.items()))


# ---------------------------------------------------------------- storage rates
PVAL = {p['name']: p['value'] for p in M['params'] if 'value' in p}


def numeric_env(T_C=-40.0, alpha=1e-2, theta=1.2):
    env = dict(PVAL)
    env.update(temp0=T_C, alpha_c=alpha, theta=theta, W=PVAL['h_m'])
    return env


def evalf(e, env):
    return sp.N(e.subs({sp.Symbol(k): sp.Float(v, 50) for k, v in env.items()}), 40)


def check_rates():
    """Compare dm_dt and de_dt with central differences of m_t, e_t along a random path, in 50-digit arithmetic."""
    exp, loc = expanded(M)
    env = numeric_env()
    rng = random.Random(3)
    worst_m = worst_e = 0.0
    eps = sp.Float('1e-25', 50)
    n = 0
    for trial in range(40):
        Pm = rng.choice([1.0, rng.uniform(0, 1)])
        Sg = min(max(Pm, 0), 1)
        # phi either well inside or within the ramps
        phi0 = rng.choice([rng.uniform(0, 1) * Sg, Sg - 1e-6 * rng.uniform(0, 1), rng.uniform(0, 1)])
        st = dict(pore_mask=Pm, phi=phi0, rho_v=2e-4 * (1 + 1e-3 * rng.uniform(-1, 1)),
                  T_K=env['temp0'] + 273.15 + 0.3 * rng.uniform(-1, 1))
        rt = dict(phi=rng.uniform(-1, 1) * 1e-3, rho_v=1e-8 * rng.uniform(-1, 1), T_K=1e-3 * rng.uniform(-1, 1))
        s0 = dict(env, **st)
        def at(sgn):
            d = dict(s0)
            for k in rt:
                d[k] = sp.Float(st[k], 50) + sgn * eps * sp.Float(rt[k], 50)
            return d
        mp_, mm_ = evalf(exp['m_t'], at(1)), evalf(exp['m_t'], at(-1))
        ep_, em_ = evalf(exp['e_t'], at(1)), evalf(exp['e_t'], at(-1))
        d = dict(s0, phi_t=rt['phi'], rho_v_t=rt['rho_v'], T_K_t=rt['T_K'])
        dm = evalf(exp['dm_dt'], d)
        de = evalf(exp['de_dt'], d)
        fdm = (mp_ - mm_) / (2 * eps)
        fde = (ep_ - em_) / (2 * eps)
        sm = abs(rho_scale := 919 * abs(rt['phi']) + 1e-12)
        worst_m = max(worst_m, float(abs(dm - fdm)) / sm)
        worst_e = max(worst_e, float(abs(de - fde)) / (2e6 * abs(rt['T_K']) + 919 * 2e3 * abs(rt['phi'])))
        n += 1
    print(f'RATES: {n} random states (incl. ramps, grain side): max rel |dm_dt - d m_t/dt| = {worst_m:.1e} ; '
          f'max rel |de_dt - d e_t/dt| = {worst_e:.1e}')


# ---------------------------------------------------------------- no grain = S107 (via S123)
def check_nograin():
    exp, loc = expanded(M)
    oexp, oloc = expanded(OLD)
    env = numeric_env()
    env_old = dict(env)
    env_old.update(xi_g=PVAL['h_m'], ell_s=(PVAL['h_m'] * PVAL['R_gmin']) ** 0.5, c_ext=2.0)
    rng = random.Random(5)
    worst = {}
    for trial in range(30):
        st = dict(phi=rng.uniform(-0.3, 1.3), rho_v=2e-4 * (1 + 1e-2 * rng.uniform(-1, 1)),
                  T_K=env['temp0'] + 273.15 + rng.uniform(-1, 1), phi_t=rng.uniform(-1, 1) * 1e-3,
                  rho_v_t=rng.uniform(-1, 1) * 1e-8, T_K_t=rng.uniform(-1, 1) * 1e-3)
        for u in ['phi', 'rho_v', 'T_K']:
            for c in 'xyz':
                st[f'grad_{u}_{c}'] = rng.uniform(-1, 1) * {'phi': 1e6, 'rho_v': 1e-2, 'T_K': 1e3}[u]
        new = dict(env, **st, pore_mask=1.0, grad_pore_mask_x=0.0, grad_pore_mask_y=0.0, grad_pore_mask_z=0.0)
        old = dict(env_old, **st, pore_mask=1.0, grad_pore_mask_x=0.0, grad_pore_mask_y=0.0, grad_pore_mask_z=0.0,
                   psi_s=1.0, psi_s_t=0.0, grad_psi_s_x=0.0, grad_psi_s_y=0.0, grad_psi_s_z=0.0)
        for k in ['phi', 'rho_v', 'T_K']:
            for j, (a, b) in enumerate(zip([M['equations'][k]['F0']] + M['equations'][k]['F1'],
                                           [OLD['equations'][k]['F0']] + OLD['equations'][k]['F1'])):
                va = evalf(full(a, M, exp), new)
                vb = evalf(full(b, OLD, oexp), old)
                key = f'{k}[{"F0" if j == 0 else "F1" + "xyz"[j - 1]}]'
                rel = float(abs(va - vb) / max(abs(vb), sp.Float('1e-300')))
                worst[key] = max(worst.get(key, 0.0), rel)
    print('NO GRAIN (pore_mask = 1) vs S123 at psi_s = 1 (= S107):',
          ', '.join(f'{k} {v:.0e}' for k, v in worst.items()))


# ---------------------------------------------------------------- contract on a 1D quadratic B-spline wall
def bspline2(xi):
    """uniform quadratic B-spline centered at 0 (support [-1.5, 1.5])"""
    a = abs(xi)
    if a < 0.5:
        return 0.75 - a * a
    if a < 1.5:
        return 0.5 * (1.5 - a) ** 2
    return 0.0


def check_contract():
    tc = M['to_contract']
    loc = symtab(M)
    fi = sp.lambdify([sp.Symbol('phi'), sp.Symbol('pore_mask'), sp.Symbol('delta_w')], P(tc['ice_fraction'], loc),
                     modules=[{'Max': max, 'Min': min}, 'math'])
    fg = sp.lambdify([sp.Symbol('phi'), sp.Symbol('pore_mask'), sp.Symbol('delta_w')], P(tc['gas_fraction'], loc),
                     modules=[{'Max': max, 'Min': min}, 'math'])
    back = sp.lambdify([sp.Symbol('ice_fraction')], P(M['from_contract']['phi'], loc),
                       modules=[{'Max': max, 'Min': min}, 'math'])
    dw, da = PVAL['delta_w'], PVAL['delta_a']
    rng = random.Random(11)
    n = 24  # control points, wall between point 11 and 12 (grain on the left)
    Pc = [0.0] * 12 + [1.0] * 12
    worst_i = worst_g = worst_vol = 0.0
    nonfinite = 0
    minf = 1.0
    maxsum = 0.0
    for state in range(100):
        Ic, Gc = [], []
        for A in range(n):
            if Pc[A] == 0:
                Ic.append(0.0); Gc.append(0.0)
            else:
                i = rng.choice([0.0, 1.0, rng.uniform(0, 1)])
                Ic.append(i); Gc.append(1 - i)
        phiA = [back(i) for i in Ic]
        for k in range(2001):
            s = 9.0 + 6.0 * k / 2000  # coordinate in units of h (control points at A)
            N = [bspline2(s - A) for A in range(n)]
            Pm = sum(N[A] * Pc[A] for A in range(n))
            ph = sum(N[A] * phiA[A] for A in range(n))
            Ih = sum(N[A] * Ic[A] for A in range(n))
            Gh = sum(N[A] * Gc[A] for A in range(n))
            a, g = fi(ph, Pm, dw), fg(ph, Pm, dw)
            if not (math.isfinite(a) and math.isfinite(g)):
                nonfinite += 1
            w = dw + (1 - dw) * min(max(Pm, 0), 1)
            worst_i = max(worst_i, abs(a - Ih))
            worst_g = max(worst_g, abs(g - Gh))
            worst_vol = max(worst_vol, abs(a + g - w))
            minf = min(minf, a, g)
            maxsum = max(maxsum, a + g)
    # round trip at pore points (S_g = 1)
    rt = max(abs(back(fi(p, 1.0, dw)) - p) for p in [i / 100 for i in range(101)])
    # grain points: any phi stores nothing, maps finite
    gr = max(abs(fi(p, 0.0, dw)) for p in [i / 100 for i in range(101)])
    grg = max(abs(fg(p, 0.0, dw) - dw) for p in [i / 100 for i in range(101)])
    print(f'CONTRACT: 100 harness states on a quadratic B-spline wall: max |f_ice - I_h| = {worst_i:.2e} '
          f'({worst_i / dw:.2f} delta_w) ; max |f_gas - G_h| = {worst_g:.2e} ({worst_g / dw:.2f} delta_w) ; '
          f'max |f_ice + f_gas - w| = {worst_vol:.1e} ; min fraction = {minf:.1e} ; max sum = {maxsum:.6f} ; '
          f'non-finite {nonfinite} ; round trip at S_g = 1: {rt:.1e} ; grain points: |f_ice| <= {gr:.1e}, '
          f'|f_gas - delta_w| <= {grg:.1e}')


def check_counts():
    """water and energy counted through the outputs vs the conserved m_t, e_t"""
    exp, loc = expanded(M)
    tc = M['to_contract']
    fI = full(tc['ice_fraction'], M, exp)
    fG = full(tc['gas_fraction'], M, exp)
    rho_i, rho_v, c_i, C_g, c_r, rho_r, L, TK, da = sp.symbols('rho_i rho_v c_i C_g c_r rho_r L_sub T_K delta_a')
    T0 = exp['T_0']
    Cg = exp['C_g']
    water = rho_i * fI + rho_v * fG
    E = (c_i * rho_i * fI + Cg * fG + c_r * rho_r * (1 - fI - fG)) * (TK - T0) + L * rho_v * fG
    rng = random.Random(7)
    env = numeric_env()
    gw = ge = gsens = 0.0
    for k in range(60):
        Pm = rng.choice([1.0, 0.0, rng.uniform(0, 1)])
        Sg = Pm
        st = dict(env, pore_mask=Pm, phi=rng.uniform(0, 1) * (Sg if rng.random() < 0.7 else 1),
                  rho_v=2e-4 * (1 + 1e-3 * rng.uniform(-1, 1)), T_K=env['temp0'] + 273.15 + rng.uniform(-1, 1))
        fi = evalf(fI, st)
        rv = sp.Float(st['rho_v'], 50)
        dw_ = evalf(water - exp['m_t'] + da * rho_v * fI, st)
        de_ = evalf(E - exp['e_t'] + L * da * rho_v * fI, st)
        gw = max(gw, float(abs(dw_)) / 919)
        ge = max(ge, float(abs(de_)) / 1e6)
    rvs_hi = PVAL['m_w'] * PVAL['P_1'] * math.exp(PVAL['k_p0'] / 273.15 + PVAL['k_p1'] + PVAL['k_p2'] * 273.15
                                                  + PVAL['k_p3'] * 273.15**2 + PVAL['k_p4'] * 273.15**3
                                                  + PVAL['k_p5'] * math.log(273.15)) / (PVAL['k_B'] * 273.15)
    print(f'COUNTS: max |rho_i f_ice + rho_v f_gas - (m_t - delta_a rho_v f_ice)| / rho_i = {gw:.1e} ; '
          f'max |E_out - (e_t - L_sub delta_a rho_v f_ice)| / 1e6 J m^-3 = {ge:.1e} ; rho_vs(T_hi) = {rvs_hi:.3e} '
          f'kg m^-3 ; water offset delta_a rho_vs(T_hi)/rho_i = {PVAL["delta_a"] * rvs_hi / PVAL["rho_i"]:.2e} ; '
          f'energy offset L_sub delta_a rho_vs(T_hi) = {PVAL["L_sub"] * PVAL["delta_a"] * rvs_hi:.2e} J m^-3')


def check_ranges():
    """test-range corners away from kinks, at pore_mask = 1"""
    rows = []
    for f in M['fields']:
        rows.append((f['name'], f['test_range'], f.get('bounds'), f.get('grain_value')))
    old = {f['name']: f for f in OLD['fields']}
    same = all(f['test_range'] == old[f['name']]['test_range'] and f.get('bounds') == old[f['name']].get('bounds')
               for f in M['fields'])
    lo, hi = 1 / 5, 4 / 5
    dw = PVAL['delta_w']
    kinks = [abs(p - 1 + dw) for p in (lo, hi)] + [abs(p) for p in (lo, hi)] + [abs(1 - p) for p in (lo, hi)]
    print(f'RANGES: test_range and bounds unchanged from S123: {same} ; distance of phi corners to the nearest '
          f'kink at pore_mask = 1: {min(kinks):.2f} ; grain_value phi = {old["phi"].get("grain_value")}')


if __name__ == '__main__':
    check_names()
    check_units()
    check_s135()
    check_rates()
    check_nograin()
    check_contract()
    check_counts()
    check_ranges()
