"""Checks of model.json (S228). Run: python scratch/check.py"""
import json, re, math, random
import sympy as sp

M = json.load(open('model.json'))
B = json.load(open('inputs/S202_model.json'))
INPUTS = ['S087', 'S091', 'S174', 'S177', 'S179', 'S200', 'S221', 'S223', 'S224', 'S225', 'S226']

FIELDS = [f['name'] for f in M['fields']]
fn = {f['name']: f for f in M['functions']}
bfn = {f['name']: f for f in B['functions']}


def names():
    s = set()
    for u in FIELDS:
        s |= {u, u + '_t', *[f'grad_{u}_{c}' for c in 'xyz']}
    for a in M['aux']:
        s |= {a['name'], *[f'grad_{a["name"]}_{c}' for c in 'xyz']}
    s |= {p['name'] for p in M['params']}
    return s


LOC = {'Min': sp.Min, 'Max': sp.Max, 'Abs': sp.Abs, 'sqrt': sp.sqrt, 'exp': sp.exp, 'log': sp.log,
       'cos': sp.cos, 'sin': sp.sin, 'tanh': sp.tanh, 'pi': sp.pi}


def S(e, extra=None):
    loc = dict(LOC)
    for n in names() | set(fn) | (extra or set()):
        loc[n] = sp.Symbol(n)
    return sp.sympify(e, locals=loc)


def expand_fn(expr, funcs):
    """substitute functions (in reverse order) until none left"""
    order = [f['name'] for f in funcs]
    d = {f['name']: f['expr'] for f in funcs}
    e = S(expr, set(order))
    for _ in range(40):
        syms = {s.name for s in e.free_symbols} & set(order)
        if not syms:
            return e
        e = e.subs({sp.Symbol(n): S(d[n], set(order)) for n in syms})
    raise RuntimeError('recursion')


def check_schema():
    try:
        import jsonschema
    except ImportError:
        print('jsonschema not installed: manual structural check of the schema rules')
        sch = json.load(open('inputs/model_format.schema.json'))
        errs = []
        top = sch['properties']
        errs += [k for k in M if k not in top]
        errs += [k for k in sch['required'] if k not in M]
        pat = re.compile(r'^[A-Za-z][A-Za-z0-9_]{0,47}$')
        for f in M['fields']:
            errs += [('field key', f['name'], k) for k in f if k not in top['fields']['items']['properties']]
            errs += [('field missing', f['name'], k) for k in ('name', 'units', 'test_range') if k not in f]
        for p in M['params']:
            errs += [('param key', p['name'], k) for k in p if k not in top['params']['items']['properties']]
            kinds = [k for k in ('value', 'from', 'condition', 'resolution') if k in p]
            if len(kinds) != 1:
                errs.append(('param oneOf', p['name'], kinds))
            if 'resolution' in p:
                errs += [('resolution missing', k) for k in ('bounds', 'choice', 'elements_per_length', 'derived_in') if k not in p['resolution']]
        for f in M['functions']:
            errs += [('function key', f['name'], k) for k in f if k not in ('name', 'units', 'description', 'expr')]
            if len(f['expr']) > 6000:
                errs.append(('expr too long', f['name']))
        for n in [x['name'] for x in M['fields'] + M['aux'] + M['params'] + M['functions']]:
            if not pat.match(n):
                errs.append(('bad name', n))
        allnames = [x['name'] for x in M['fields'] + M['aux'] + M['params'] + M['functions']]
        dup = {n for n in allnames if allnames.count(n) > 1}
        for k, eq in M['equations'].items():
            errs += [('eq key', k, kk) for kk in eq if kk not in ('F0', 'F1', 'F1x', 'F1y', 'F1z', 'description')]
            for e in eq.get('F1', []):
                if re.search(r'_t\b', e):
                    errs.append(('time derivative in F1', k))
        errs += [('to_contract missing', k) for k in ('ice_fraction', 'gas_fraction', 'T', 'rho_v') if k not in M['to_contract']]
        errs += [('from_contract missing', u) for u in FIELDS if u not in M['from_contract']]
        print('structural errors:', errs, '; duplicate names:', dup, '; name', M['name'], 'ok:', bool(re.match(r'^[A-Za-z][A-Za-z0-9_]{0,31}$', M['name'])))
        # time derivatives inside functions used by F1
        order = [f['name'] for f in M['functions']]
        def deps(e):
            seen = set(); stack = [s.name for s in S(e, set(order)).free_symbols]
            while stack:
                s = stack.pop()
                if s in seen: continue
                seen.add(s)
                if s in fn: stack += [x.name for x in S(fn[s]['expr'], set(order)).free_symbols]
            return seen
        tdF1 = {k: sorted(x for x in set().union(*[deps(e) for e in eq.get('F1', ['0'])]) if x.endswith('_t') and x[:-2] in FIELDS)
                for k, eq in M['equations'].items()}
        print('time derivatives reachable from F1:', tdF1)
        return
    sch = json.load(open('inputs/model_format.schema.json'))
    jsonschema.validate(M, sch)
    # names defined before use
    known = names()
    bad = []
    for f in M['functions']:
        used = {s.name for s in S(f['expr'], set(fn)).free_symbols}
        if not used <= known:
            bad.append((f['name'], used - known))
        known.add(f['name'])
    for k, eq in M['equations'].items():
        for e in [eq['F0']] + eq.get('F1', []):
            used = {s.name for s in S(e).free_symbols}
            if not used <= known:
                bad.append((k, used - known))
    print('schema valid; functions/equations using undefined names:', bad)
    print('equation keys == fields:', set(M['equations']) == set(FIELDS))


def check_diff():
    """every change against S202 listed"""
    out = []
    for f in M['functions']:
        if f['name'] not in bfn:
            out.append(('new function', f['name']))
        elif S(f['expr'], set(fn)) != S(bfn[f['name']]['expr'], set(fn)):
            out.append(('changed function', f['name']))
    bp = {p['name']: p for p in B['params']}
    for p in M['params']:
        q = bp.get(p['name'])
        if q is None:
            out.append(('new param', p['name']))
            continue
        for k in ('value', 'source', 'from', 'condition'):
            if p.get(k) != q.get(k):
                out.append((f'param {k}', p['name'], q.get(k), '->', p.get(k)))
        if p.get('resolution') != q.get('resolution'):
            out.append(('param resolution', p['name'], q['resolution']['derived_in'], '->', p['resolution']['derived_in']))
    for k in M['equations']:
        if M['equations'][k]['F0'] != B['equations'][k]['F0'] or M['equations'][k].get('F1') != B['equations'][k].get('F1'):
            out.append(('changed equation text', k))
    print('to_contract identical to S202:', M['to_contract'] == B['to_contract'])
    print('from_contract identical to S202:', M['from_contract'] == B['from_contract'])
    print('fields identical to S202:', [{k: v for k, v in f.items() if k != 'description'} for f in M['fields']] ==
          [{k: v for k, v in f.items() if k != 'description'} for f in B['fields']])
    for o in out:
        print('  ', o)


def check_kphi():
    """S223 S10: K_phi = W^2 (1 - chi_b)[(1-eps_d) grad P_m P_n + eps_d grad phi], chi_b = min(1, S_g/delta_w)"""
    Sg, dw = sp.symbols('S_g delta_w')
    chi_model = S(fn['chi_b']['expr'])
    chi_s223 = (1 + Sg / dw - sp.sqrt((1 - Sg / dw) ** 2)) / 2
    vals = [0, 1e-7, 5e-7, 1e-6, 2e-6, 0.3, 1]
    diffs = [float((chi_model - chi_s223).subs({sp.Symbol('S_g'): v, sp.Symbol('delta_w'): 1e-6})) for v in vals]
    print('chi_b(model) - chi_b(S223 sqrt form) at S_g in', vals, ':', diffs)
    for c in 'xyz':
        e = expand_fn(fn['Kphi_' + c]['expr'], M['functions'][:[f['name'] for f in M['functions']].index('Kphi_x')] + [fn['chi_b']])
        W, ed, gp, gpm = sp.symbols('W epsilon_d grad_phi_' + c + ' grad_pore_mask_' + c)
        Pn = S(fn['P_n']['expr']).subs(sp.Symbol('N_g'), S(fn['N_g']['expr']))
        ref = W ** 2 * (1 - S(fn['chi_b']['expr']).subs(sp.Symbol('S_g'), S(fn['S_g']['expr']))) * ((1 - ed) * gpm * Pn + ed * gp)
        print(f'Kphi_{c} - S223 S10 form:', sp.simplify(e - ref))
    # S202 vs new prefactor
    old = S(bfn['Kphi_x']['expr']); new = S(fn['Kphi_x']['expr'])
    print('Kphi_x(new) - Kphi_x(S202) =', sp.factor(new - old))


def check_eqs():
    """phi equation F0/F1 text equal to S223 result; other equations equal S202"""
    phi = M['equations']['phi']
    ref_F0 = 'w_b*tau_phi*(phi_t + G_lim) + S_g*f_dw - S_g*lam_c*g_tl*U_s - F_wet'
    print('phi F0 - S223 result F0:', sp.simplify(S(phi['F0']) - S(ref_F0)))
    for i, c in enumerate('xyz'):
        print(f'phi F1_{c} - (S_g W^2 grad_phi_{c} + Kphi_{c}):', sp.simplify(S(phi['F1'][i]) - S(f'S_g*W**2*grad_phi_{c} + Kphi_{c}')))
    for k in ('q_c', 'rho_v', 'T_K'):
        same = M['equations'][k]['F0'] == B['equations'][k]['F0'] and M['equations'][k].get('F1') == B['equations'][k].get('F1')
        print(f'{k} equation text identical to S202:', same)


def check_conservation():
    """F0 of water and energy = exact time derivative of m_t, e_t (unchanged from S202/S200 S5)"""
    t = sp.Symbol('t')
    q, ph, rv, TK = [sp.Function(n)(t) for n in ('q', 'phi', 'rv', 'TK')]
    Sg, da, ri, ci, Cg, cr, rr, L, T0 = sp.symbols('S_g delta_a rho_i c_i C_g c_r rho_r L_sub T_0')
    Bc = sp.Function('B')(t)   # B_c(phi(t)); chain rule dB/dt = B_c' phi_t applied below
    Av = Sg - (1 - da) * (q - Sg * Bc)
    mt = ri * q + rv * Av
    Cv = ci * ri * q + Cg * (Sg - q) + cr * rr * (1 - Sg)
    et = Cv * (TK - T0) + L * rv * Av
    dB = sp.Symbol('dB_c')
    subs = {sp.Derivative(Bc, t): dB * sp.Derivative(ph, t)}
    dm = sp.diff(mt, t).subs(subs)
    de = sp.diff(et, t).subs(subs)
    rep = {sp.Derivative(q, t): sp.Symbol('q_c_t'), sp.Derivative(ph, t): sp.Symbol('phi_t'),
           sp.Derivative(rv, t): sp.Symbol('rho_v_t'), sp.Derivative(TK, t): sp.Symbol('T_K_t'),
           q: sp.Symbol('q_c'), ph: sp.Symbol('phi'), rv: sp.Symbol('rho_v'), TK: sp.Symbol('T_K')}
    dm = dm.subs(rep).subs(Bc, sp.Symbol('B_c'))
    de = de.subs(rep).subs(Bc, sp.Symbol('B_c'))
    Avs = S(fn['A_v']['expr']); Cvs = S(fn['C_v']['expr'])
    mod_dm = S(fn['dm_dt']['expr']).subs(sp.Symbol('A_v'), Avs)
    mod_de = S(fn['de_dt']['expr']).subs({sp.Symbol('A_v'): Avs, sp.Symbol('C_v'): Cvs})
    print('dm_dt - d/dt m_t:', sp.simplify(mod_dm - dm))
    print('de_dt - d/dt e_t:', sp.simplify(mod_de - de))
    print('rho_v F1 = -Jw:', M['equations']['rho_v']['F1'] == ['-Jw_x', '-Jw_y', '-Jw_z'],
          '; T_K F1 = k_v grad T_K - L_sub Jw:', M['equations']['T_K']['F1'] == [f'k_v*grad_T_K_{c} - L_sub*Jw_{c}' for c in 'xyz'])
    names_w = ['dm_dt', 'de_dt', 'Jw_x', 'J_x', 'Jc_x', 'A_v', 'k_v', 'C_v']
    order = [f['name'] for f in M['functions']]
    dep = {}
    for n in names_w:
        e = S(fn[n]['expr'], set(order))
        seen = set(); stack = [s.name for s in e.free_symbols]
        while stack:
            s = stack.pop()
            if s in seen: continue
            seen.add(s)
            if s in fn: stack += [x.name for x in S(fn[s]['expr'], set(order)).free_symbols]
        dep[n] = bool(seen & {'chi_b', 'Kphi_x', 'rgm_w', 'g_w', 'R_lim', 'lambda_t', 'lambda_n', 'Theta_w', 'T_K_out', 'phi_w', 'g_w_t', 'tau_phi_out'})
    print('water/energy functions depending on chi_b, K_phi or any diagnostic:', dep)


def check_diag():
    """diagnostics: lambda_t, lambda_n are the eigenvalues of M_w (S226 S2); g_w_t = d/dt g_w; finiteness"""
    Sg, a, ec, da, W = sp.symbols('S_g a_s eps_c delta_a W')
    gx, gy, gz = sp.symbols('grad_phi_x grad_phi_y grad_phi_z')
    g = sp.Matrix([gx, gy, gz]); N = gx**2 + gy**2 + gz**2 + da**2 / W**2
    # J/( -D_v/T_K ) = a_s G + (1-a_s) g (g.G)/N  -> tensor
    Mw = Sg * (a * sp.eye(3) + (1 - a) * g * g.T / N) + ec * (1 - Sg) * sp.eye(3)
    lam_n = S(fn['lambda_n']['expr']).subs(sp.Symbol('N_pr'), N)
    lam_t = S(fn['lambda_t']['expr'])
    rn = sp.simplify(Mw * g - lam_n.subs({sp.Symbol('a_s'): a}) * g)
    tvec = sp.Matrix([gy, -gx, 0])
    rt = sp.simplify(Mw * tvec - lam_t * tvec)
    print('M_w grad phi - lambda_n grad phi:', list(rn), '; M_w t - lambda_t t:', list(rt))
    # check J_w = -(D_v/T_K) M_w grad(rho_v T_K) against model J_x, Jc_x
    G = sp.Matrix(sp.symbols('grT_x grT_y grT_z'))
    Dv, TK = sp.symbols('D_v T_K')
    Gn = (g.T * G)[0] / N
    Jmod = [S(fn['J_' + c]['expr']).subs({sp.Symbol('G_n'): Gn}) for c in 'xyz']
    Jcmod = [S(fn['Jc_' + c]['expr']) for c in 'xyz']
    Jw = [Sg * Jmod[i] + Jcmod[i] for i in range(3)]
    ref = -(Dv / TK) * Mw * G
    print('model J_w - (-(D_v/T_K) M_w grad Theta):', [sp.simplify(Jw[i] - ref[i]) for i in range(3)])
    # g_w_t
    t = sp.Symbol('t'); ph = sp.Function('phi')(t)
    gw = S(fn['g_w']['expr']).subs(sp.Symbol('phi'), ph)
    print('g_w_t - d/dt g_w:', sp.simplify(S(fn['g_w_t']['expr']).subs(sp.Symbol('phi_t'), sp.diff(ph, t)) - sp.diff(gw, t)))
    print('phi_w + g_w - rgm_w:', sp.simplify(S(fn['phi_w']['expr']) + S(fn['g_w']['expr']) - S('rgm_w', {'rgm_w'})))
    # finiteness/differentiability of rgm_w: d/dx sqrt(N_g) at grad pore_mask = 0
    px = sp.Symbol('grad_pore_mask_x')
    Ng = S(fn['N_g']['expr'])
    d = sp.diff(sp.sqrt(Ng), px).subs({px: 0, sp.Symbol('grad_pore_mask_y'): 0, sp.Symbol('grad_pore_mask_z'): 0})
    v = sp.sqrt(Ng).subs({px: 0, sp.Symbol('grad_pore_mask_y'): 0, sp.Symbol('grad_pore_mask_z'): 0, sp.Symbol('delta_a'): 1e-5, sp.Symbol('W'): 1.5e-7})
    print('rgm_w at grad P_m = 0:', float(v), '1/m (= delta_a/W); d rgm_w/d grad_pore_mask_x there:', d)
    # offset of int g_w per unit wall area for a gas layer of thickness 25 um
    print('offset delta_a L/W for L = 25 um:', 1e-5 * 25e-6 / 1.5e-7)


def check_floor():
    """S226 S3, S4: a_s floor delta_a(1+delta_a)/2 above phi = 1 + 3 delta_a/4; lambda_min floor"""
    da = 1e-5
    def a_s(phi):
        v = phi - 1 - da / 4
        Bc = min(max(v, 0), da / 2) ** 2 / da + max(v - da / 2, 0)
        return da + (1 - da) * (1 - phi + Bc)
    for ph in (1.0, 1 + da / 4, 1 + 3 * da / 4, 1 + da, 1.25):
        print(f'  a_s(phi = 1 + {ph - 1:.2e}) = {a_s(ph):.7e}')
    print('delta_a(1+delta_a)/2 =', da * (1 + da) / 2, '; min(that, eps_c = 1e-5) =', min(da * (1 + da) / 2, 1e-5))
    random.seed(1)
    lo = 1e9
    for _ in range(200000):
        ph = random.uniform(-0.5, 1.5); Sg = random.random(); r = random.random()
        a = a_s(ph)
        lt = Sg * a + 1e-5 * (1 - Sg); ln = Sg * (a + (1 - a) * r) + 1e-5 * (1 - Sg)
        lo = min(lo, lt, ln)
    print('min over 2e5 random states of min(lambda_t, lambda_n):', lo)


def check_sources():
    """every value param with a source cites an input step containing the number; lam_c and W cite input steps"""
    bad = []
    pj = json.load(open('inputs/parameters.json'))
    flat = json.dumps(pj)
    for p in M['params']:
        if 'value' not in p:
            continue
        src = p.get('source')
        v = p['value']
        if src is None:
            # must be from parameters.json
            reps = {repr(v), str(v), f'{v:g}', f'{v:.6g}'}
            if not any(r in flat for r in reps):
                bad.append((p['name'], v, 'not found in parameters.json'))
            continue
        step = src.split(':')[0]
        if step not in INPUTS:
            bad.append((p['name'], src, 'not an input'))
            continue
        txt = open(f'inputs/{step}_answer.json').read()
        mant, ex = f'{v:e}'.split('e')
        ex = int(ex)
        mant_s = mant.rstrip('0').rstrip('.')
        cands = {repr(v), str(v), f'{v:g}', mant_s + f'e-0{-ex}' if ex < 0 else '',
                 mant_s + '\\\\times10^{' + str(ex) + '}', '10^{' + str(ex) + '}' if mant_s == '1' else '',
                 f'1/10**{-ex}' if mant_s == '1' and ex < 0 else '', f'1/{int(round(1/v))}' if 0 < v < 1 else ''}
        # micrometre forms
        if 1e-8 < abs(v) < 1e-4:
            um = v * 1e6
            cands |= {f'{um:g}\\\\,\\\\mu', f'{um:g} um', f'={um:g}', f'{um:.2f}'.rstrip('0').rstrip('.') + '\\\\,\\\\mu'}
        cands.discard('')
        hit = [c for c in cands if c in txt]
        if not hit:
            bad.append((p['name'], v, src, 'number not found'))
        else:
            print(f'  {p["name"]:10s} = {v:<12g} source {src}: found as {hit[:2]}')
    print('params whose source check failed:', bad)
    print('W derived_in:', [p for p in M['params'] if p['name'] == 'W'][0]['resolution']['derived_in'],
          'all inputs:', all(s in INPUTS for s in [p for p in M['params'] if p['name'] == 'W'][0]['resolution']['derived_in']))
    t087 = open('inputs/S087_answer.json').read()
    print('S087 S2 defines lambda_c = sqrt2 W/(6 d_0):', '\\\\lambda_c=\\\\frac{IW}{d_0}=\\\\frac{\\\\sqrt2W}{6d_0}' in t087)


def check_units():
    import pint
    ureg = pint.UnitRegistry()
    Q = ureg.Quantity
    env = {}
    random.seed(3)
    for f in M['fields']:
        mag = {'phi': 0.4, 'q_c': 0.15, 'rho_v': 1e-3, 'T_K': 250.0}[f['name']]
        u = ureg(f['units']).units if f['units'] != '1' else ureg.dimensionless
        env[f['name']] = Q(mag, u)
        env[f['name'] + '_t'] = Q(1e-3 * mag, u / ureg.s)
        for c in 'xyz':
            env[f'grad_{f["name"]}_{c}'] = Q(mag * 1e5 * (1 + 0.1 * 'xyz'.index(c)), u / ureg.m)
    env['pore_mask'] = Q(0.7, 'dimensionless')
    for c in 'xyz':
        env[f'grad_pore_mask_{c}'] = Q(2e6, '1/m')
    for p in M['params']:
        u = ureg(p['units']).units if p['units'] != '1' else ureg.dimensionless
        val = p.get('value', {'temp0': -20.0, 'alpha_c': 0.1, 'theta': 1.2}.get(p.get('from') or p.get('condition'), 1.5e-7))
        env[p['name']] = Q(val, u)

    def same(a, b):
        # a bare 0 is compatible with any units
        if not isinstance(a, pint.Quantity) and a == 0 and isinstance(b, pint.Quantity):
            a = Q(0, b.units)
        if not isinstance(b, pint.Quantity) and b == 0 and isinstance(a, pint.Quantity):
            b = Q(0, a.units)
        A = a if isinstance(a, pint.Quantity) else Q(a, 'dimensionless')
        Bq = b if isinstance(b, pint.Quantity) else Q(b, 'dimensionless')
        if A.dimensionality != Bq.dimensionality:
            raise pint.DimensionalityError(A.units, Bq.units)
        return A, Bq.to(A.units)

    def Max(*xs):
        A = xs[0]; out = A
        for x in xs[1:]:
            A2, X = same(out, x); out = A2 if A2.magnitude >= X.magnitude else X
        return out
    def Min(*xs):
        out = xs[0]
        for x in xs[1:]:
            A2, X = same(out, x); out = A2 if A2.magnitude <= X.magnitude else X
        return out
    def dl(x):
        X = x if isinstance(x, pint.Quantity) else Q(x, 'dimensionless')
        return X.to('dimensionless').magnitude
    fns = {'Max': Max, 'Min': Min, 'Abs': abs, 'sqrt': lambda x: x ** 0.5,
           'exp': lambda x: math.exp(dl(x)), 'log': lambda x: math.log(dl(x)),
           'cos': lambda x: math.cos(dl(x)), 'sin': lambda x: math.sin(dl(x)), 'tanh': lambda x: math.tanh(dl(x)), 'pi': math.pi}

    def ev(e):
        e2 = re.sub(r'\*\*\s*(n_wa)', r'**dl(\1)', e)
        return eval(e2, {**fns, 'dl': dl}, env)

    bad = []
    for f in M['functions']:
        try:
            v = ev(f['expr'])
            V = v if isinstance(v, pint.Quantity) else Q(v, 'dimensionless')
            want = ureg(f['units']) if f['units'] != '1' else Q(1, 'dimensionless')
            if V.dimensionality != want.dimensionality:
                bad.append((f['name'], str(V.units), f['units']))
            env[f['name']] = V
        except Exception as ex:
            bad.append((f['name'], 'error', str(ex)[:120]))
    print('functions with unit mismatch or error:', bad)
    for k, eq in M['equations'].items():
        F0 = ev(eq['F0']); F0 = F0 if isinstance(F0, pint.Quantity) else Q(F0, 'dimensionless')
        msg = f'{k}: F0 [{F0.to_base_units().units:~}]'
        if 'F1' in eq:
            for c, e in zip('xyz', eq['F1']):
                F1 = ev(e); F1 = F1 if isinstance(F1, pint.Quantity) else Q(F1, 'dimensionless')
                ok = (F1 / ureg.m).dimensionality == F0.dimensionality
                msg += f' ; div F1_{c} [{(F1 / ureg.m).units:~}] same: {ok}'
        print(msg)
    for k in ('rho_v', 'T_K'):
        pass
    print('rho_v F0 units = kg/(m^3 s):', ev(M['equations']['rho_v']['F0']).dimensionality == ureg('kg/m**3/s').dimensionality,
          '; T_K F0 units = W/m^3:', ev(M['equations']['T_K']['F0']).dimensionality == ureg('W/m**3').dimensionality)
    for k, e in M['to_contract'].items():
        v = ev(e); v = v if isinstance(v, pint.Quantity) else Q(v, 'dimensionless')
        print(f'to_contract {k}: [{v.units:~}]')


def check_contract():
    """to_contract finite where pore_mask = 0; round trip in the pore (maps unchanged from S202)"""
    pm_vals = [0.0, 1e-7, 0.5, 1.0]
    env0 = {p['name']: p['value'] for p in M['params'] if 'value' in p}
    env0.update({'Min': min, 'Max': max})
    worst = 0
    random.seed(5)
    for pm in pm_vals:
        for _ in range(2000):
            ph = random.uniform(-0.2, 1.2); qc = random.uniform(-0.1, 1.1)
            e = dict(env0, pore_mask=pm, phi=ph, q_c=qc, T_K=250.0, rho_v=1e-3)
            ice = eval(M['to_contract']['ice_fraction'], {}, e); gas = eval(M['to_contract']['gas_fraction'], {}, e)
            assert math.isfinite(ice) and math.isfinite(gas)
            Sg = min(max(pm, 0), 1)
            assert -1e-15 <= ice <= Sg + 1e-15 and -1e-15 <= gas <= Sg - ice + 1e-15
            if pm == 1.0 and 0 <= qc <= ph <= 1:
                e2 = dict(env0, pore_mask=pm, ice_fraction=ice, gas_fraction=gas, T=250 - 273.15, rho_v=1e-3)
                ph2 = eval(M['from_contract']['phi'], {}, e2); q2 = eval(M['from_contract']['q_c'], {}, e2)
                worst = max(worst, abs(ph2 - ph), abs(q2 - qc))
    print('to_contract finite and 0 <= ice <= S_g, 0 <= gas <= S_g - ice for 8000 states incl. pore_mask = 0; '
          'round-trip max error (pore, 0 <= q_c <= phi <= 1):', worst)


if __name__ == '__main__':
    for name in ['check_schema', 'check_diff', 'check_sources', 'check_kphi', 'check_eqs', 'check_conservation',
                 'check_diag', 'check_floor', 'check_units', 'check_contract']:
        print('=====', name)
        globals()[name]()
