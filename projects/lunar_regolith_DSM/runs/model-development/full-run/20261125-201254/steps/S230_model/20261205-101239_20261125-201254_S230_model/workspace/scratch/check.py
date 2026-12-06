"""Fast checks of model.json (S230). Every check evaluates at a small fixed set of states or compares
strings; no random sampling, no symbolic simplification, no loops over meshes or files."""
import json, math, re, time

M = json.load(open('model.json'))
S202 = json.load(open('inputs/S202_model.json'))
PJ = json.load(open('inputs/parameters.json'))

FIELDS = [f['name'] for f in M['fields']]
AUX = [a['name'] for a in M['aux']]
PARAMS = {p['name']: p for p in M['params']}
FUNCS = M['functions']

DEC = re.compile(r'(?<![A-Za-z_0-9])(\d+\.\d+|\d+(\.\d+)?[eE][-+]?\d+)')


# ---------------- numeric evaluator (floats, plain Python) ----------------
def _num_ns():
    return {'Max': max, 'Min': min, 'Abs': abs, 'sqrt': math.sqrt, 'exp': math.exp, 'log': math.log,
            'cos': math.cos, 'sin': math.sin, 'tanh': math.tanh, 'sinh': math.sinh, 'cosh': math.cosh,
            'pi': math.pi}


def state(phi=0.5, q_c=0.15, rho_v=1.0e-3, T_K=253.15, pm=1.0, gpm=(0.0, 0.0, 0.0), gphi=(2.0e6, 1.0e6, 0.0),
          temp0=-20.0, theta=1.2, alpha_c=0.1, phi_t=1e-4, q_c_t=1e-5, rho_v_t=1e-9, T_K_t=1e-4):
    v = {}
    for name, p in PARAMS.items():
        if 'value' in p:
            v[name] = p['value']
    v.update(temp0=temp0, theta=theta, alpha_c=alpha_c, W=PARAMS['h_m']['value'])
    v.update(phi=phi, q_c=q_c, rho_v=rho_v, T_K=T_K, pore_mask=pm,
             phi_t=phi_t, q_c_t=q_c_t, rho_v_t=rho_v_t, T_K_t=T_K_t, x=0.0, y=0.0, z=0.0, t=0.0)
    for i, c in enumerate('xyz'):
        v['grad_pore_mask_' + c] = gpm[i]
        v['grad_phi_' + c] = gphi[i]
        v['grad_q_c_' + c] = 0.0
        v['grad_rho_v_' + c] = [1e-3, -2e-3, 0.0][i]
        v['grad_T_K_' + c] = [10.0, 5.0, 0.0][i]
    return v


def evaluate(model, v):
    ns = _num_ns()
    ns.update(v)
    for f in model['functions']:
        ns[f['name']] = eval(f['expr'], {'__builtins__': {}}, ns)
    out = {}
    for k, e in model['equations'].items():
        F0 = eval(e['F0'], {'__builtins__': {}}, ns)
        F1 = [eval(s, {'__builtins__': {}}, ns) for s in e.get('F1', [])]
        out[k] = (F0, F1)
    return ns, out


def rel(a, b):
    return abs(a - b) / max(abs(a), abs(b), 1e-300)


# ---------------- checks ----------------
def check_edits():
    """List every difference to S202: functions, equations, params, fields, contract."""
    f202 = {f['name']: f['expr'] for f in S202['functions']}
    fnew = {f['name']: f['expr'] for f in M['functions']}
    changed = sorted(k for k in f202 if k in fnew and f202[k] != fnew[k])
    added = [k for k in fnew if k not in f202]
    removed = [k for k in f202 if k not in fnew]
    eq_changed = sorted(k for k in S202['equations']
                        if json.dumps({a: b for a, b in S202['equations'][k].items() if a != 'description'}) !=
                        json.dumps({a: b for a, b in M['equations'][k].items() if a != 'description'}))
    p202 = {p['name']: {a: b for a, b in p.items() if a != 'description'} for p in S202['params']}
    pnew = {p['name']: {a: b for a, b in p.items() if a != 'description'} for p in M['params']}
    p_changed = sorted(k for k in set(p202) | set(pnew) if p202.get(k) != pnew.get(k))
    fl202 = [{a: b for a, b in f.items() if a != 'description'} for f in S202['fields']]
    flnew = [{a: b for a, b in f.items() if a != 'description'} for f in M['fields']]
    contract_same = (S202['to_contract'] == M['to_contract'] and S202['from_contract'] == M['from_contract'])
    expected = (changed == ['Kphi_x', 'Kphi_y', 'Kphi_z'] and
                added == ['chi_b', 'g_w', 'R_lim', 'lam_t', 'lam_n', 'Theta_w'] and removed == [] and
                eq_changed == [] and p_changed == ['eps_c'] and fl202 == flnew and contract_same and
                M['aux'] == S202['aux'])
    print('changed functions:', changed, '; added:', added, '; removed:', removed,
          '; equations changed:', eq_changed, '; params changed:', p_changed,
          '(eps_c %g -> %g)' % ([p['value'] for p in S202['params'] if p['name'] == 'eps_c'][0],
                                PARAMS['eps_c']['value']),
          '; fields same:', fl202 == flnew, '; contract maps same:', contract_same,
          '; only the expected edits:', expected)
    return expected


def check_s223():
    """S223 change: Kphi prefactor 1 - chi_b; chi_b values; Kphi new vs S202 at fixed states."""
    out = []
    for S in [0.0, 5e-7, 1e-6, 0.3, 1.0]:
        v = state(pm=S, gpm=(3e6, 1e6, 0.0))
        ns, _ = evaluate(M, v)
        ns2, _ = evaluate(S202, v)
        out.append((S, ns['chi_b'], ns['Kphi_x'], ns2['Kphi_x']))
    core_same = rel(out[0][2], out[0][3]) == 0.0
    band_zero = all(o[2] == 0.0 for o in out if o[0] >= 1e-6)
    sliver = out[1][1] == 0.5
    print('S_g, chi_b, Kphi_x new, Kphi_x S202:', ['(%g, %g, %.3e, %.3e)' % o for o in out],
          '; core equal to S202:', core_same, '; zero for S_g >= delta_w:', band_zero,
          '; chi_b at delta_w/2 = 1/2:', sliver)
    return core_same and band_zero and sliver


def check_identity():
    """Every F0 and F1 equals S202 where pore_mask = 1 with zero gradient (S223 S21) and in the core
    (pore_mask = 0, where 1 - chi_b = 1 - S_g = 1); they differ only through Kphi for 0 < S_g < 1."""
    worst = {}
    cases = [dict(pm=1.0, gpm=(0, 0, 0), phi=0.4, q_c=0.4),
             dict(pm=1.0, gpm=(0, 0, 0), phi=0.9, q_c=0.9, T_K=200.0, temp0=-73.0, theta=2.6),
             dict(pm=0.0, gpm=(2e6, 0, 0), phi=0.3, q_c=0.0, theta=0.4)]
    for c in cases:
        _, a = evaluate(M, state(**c))
        _, b = evaluate(S202, state(**c))
        for k in a:
            d = max([rel(a[k][0], b[k][0])] + [rel(x, y) for x, y in zip(a[k][1], b[k][1])])
            worst[k] = max(worst.get(k, 0.0), d)
    vb = state(pm=0.5, gpm=(3e6, 0, 0))
    _, a = evaluate(M, vb)
    _, b = evaluate(S202, vb)
    band_diff = {k: max([rel(x, y) for x, y in zip(a[k][1], b[k][1])] + [rel(a[k][0], b[k][0])]) for k in a}
    ok = all(w == 0.0 for w in worst.values()) and band_diff['rho_v'] == 0 and band_diff['T_K'] == 0
    print('max relative difference to S202 at pore_mask = 1 and in the core:', worst,
          '; in the band (pore_mask = 1/2):', {k: '%.2e' % d for k, d in band_diff.items()},
          '(only phi differs):', ok)
    return ok


def check_s221():
    """eps_c = delta_a; S221 leak ratio for n = 33 controls, l_g = n h_m, L_c = 100 um, and the sufficient bound."""
    eps = PARAMS['eps_c']['value']
    da = PARAMS['delta_a']['value']
    h = PARAMS['h_m']['value']
    L, lg, rmax = 100e-6, 33 * h, 1e-3
    b = (1 - eps) / 2
    Ig = math.atan(math.sqrt(b / eps)) / math.sqrt(eps * b)
    Ip = math.atanh(math.sqrt(b)) / math.sqrt(b)
    R = (L - lg - 2 * h) + (lg - 2 * h) / eps + 2 * h * (Ig + Ip)
    rb = L / R
    bound = rmax * (lg - 2 * h) / L
    print('eps_c = %g, delta_a = %g, equal: %s ; r_b = %.4e (< r_max %g) ; bound %.4e, eps_c below: %s'
          % (eps, da, eps == da, rb, rmax, bound, eps < bound))
    return eps == da and rb < rmax and eps < bound


def check_floor():
    """S226 floor: lam_t, lam_n >= Min(delta_a (1 + delta_a)/2, eps_c) over a small fixed set of states."""
    da = PARAMS['delta_a']['value']
    floor = min(da * (1 + da) / 2, PARAMS['eps_c']['value'])
    mins = []
    for phi in [-0.5, 0.0, 0.5, 1.0, 1 + da / 2, 1 + da, 1.25, 1.5]:
        for S in [0.0, 0.5, 1.0]:
            for g in [(0, 0, 0), (1e7, 0, 0)]:
                ns, _ = evaluate(M, state(phi=phi, pm=S, gphi=g))
                mins.append(min(ns['lam_t'], ns['lam_n']))
    m = min(mins)
    print('min(lam_t, lam_n) over 48 fixed states: %.6e ; floor Min(delta_a(1+delta_a)/2, eps_c) = %.6e ; '
          'ratio %.6f' % (m, floor, m / floor))
    return m >= floor * (1 - 1e-12)


def check_diagnostics():
    """Diagnostics as settled: g_w uses N_g, lam_n uses N_pr, R_lim = w_b tau_phi G_lim, tau_phi is S202's;
    no equation or other function uses a diagnostic; no time derivative of a diagnostic is declared."""
    fn = {f['name']: f['expr'] for f in FUNCS}
    diag = ['g_w', 'R_lim', 'lam_t', 'lam_n', 'Theta_w']
    tok = lambda s: set(re.findall(r'[A-Za-z][A-Za-z0-9_]*', s))
    users = [f['name'] for f in FUNCS if f['name'] not in diag and tok(f['expr']) & set(diag)]
    eq_users = [k for k, e in M['equations'].items()
                if tok(e['F0'] + ' '.join(e.get('F1', []))) & set(diag + ['chi_b']) - {'chi_b'}]
    s202tau = {f['name']: f['expr'] for f in S202['functions']}['tau_phi']
    no_rates = not any(n in fn for n in ['g_w_t', 'phi_w_t', 'dg_w', 'phi_w'])
    ns, _ = evaluate(M, state(pm=0.5, gpm=(4e6, 0, 0), phi=0.25))
    gw_expect = (1 - 0.25) * math.sqrt(4e6 ** 2 + (PARAMS['delta_a']['value'] / PARAMS['h_m']['value']) ** 2)
    ok = ('N_g' in tok(fn['g_w']) and 'N_pr' in tok(fn['lam_n']) and fn['R_lim'] == 'w_b*tau_phi*G_lim' and
          fn['tau_phi'] == s202tau and not users and not eq_users and no_rates and rel(ns['g_w'], gw_expect) < 1e-15)
    print('g_w uses N_g:', 'N_g' in tok(fn['g_w']), '; lam_n uses N_pr:', 'N_pr' in tok(fn['lam_n']),
          '; R_lim:', fn['R_lim'], '; tau_phi as S202:', fn['tau_phi'] == s202tau,
          '; functions using a diagnostic:', users, '; equations using a diagnostic:', eq_users,
          '; time derivatives of diagnostics declared:', not no_rates,
          '; g_w at a band state %.6e vs (1-phi)sqrt(N_g) %.6e' % (ns['g_w'], gw_expect))
    return ok


def _contract(model, v):
    ns = _num_ns(); ns.update(v)
    return {k: eval(e, {'__builtins__': {}}, ns) for k, e in model['to_contract'].items()}


def _back(model, c, v):
    ns = _num_ns(); ns.update(v); ns.update(c)
    out = {k: eval(e, {'__builtins__': {}}, ns) for k, e in model['from_contract'].items()}
    if v['pore_mask'] == 0:
        for f in model['fields']:
            if 'grain_value' in f:
                out[f['name']] = f['grain_value']
    return out


def check_contract():
    """Round trip at pore_mask = 1 at the corners of the test ranges; second forward conversion for a few
    pore_mask values; fractions in range; finite in grains."""
    errs, idem, frac_ok, finite = 0.0, 0.0, True, True
    for phi in [0.2, 0.8]:
        for q in [0.1, 0.2]:
            for pm in [1.0, 0.5, 1e-7, 0.0]:
                v = state(phi=phi, q_c=q, pm=pm, rho_v=1.2e-3, T_K=250.0)
                c = _contract(M, v)
                b = _back(M, c, v)
                if pm == 1.0:
                    errs = max(errs, *(rel(b[k], v[k]) for k in ['phi', 'q_c', 'rho_v', 'T_K']))
                v2 = dict(v); v2.update(b)
                c2 = _contract(M, v2)
                idem = max(idem, abs(c2['ice_fraction'] - c['ice_fraction']),
                           abs(c2['gas_fraction'] - c['gas_fraction']))
                S = min(max(pm, 0), 1)
                frac_ok &= (0 <= c['ice_fraction'] <= S and 0 <= c['gas_fraction'] and
                            c['ice_fraction'] + c['gas_fraction'] <= S + 1e-15)
                finite &= all(math.isfinite(x) for x in list(c.values()) + list(b.values()))
    ok = errs < 1e-14 and idem < 1e-15 and frac_ok and finite
    print('round trip at pore_mask = 1 (test-range corners): max rel error %.1e ; second forward conversion: '
          'max change %.1e ; 0 <= ice, gas and ice + gas <= S_g: %s ; finite incl. pore_mask = 0: %s'
          % (errs, idem, frac_ok, finite))
    return ok


# ---------- units with pint ----------
def check_units():
    import pint
    u = pint.UnitRegistry()
    Q = u.Quantity

    def same(a, b):
        da = a.dimensionality if isinstance(a, Q) else u.dimensionless.dimensionality
        db = b.dimensionality if isinstance(b, Q) else u.dimensionless.dimensionality
        return da == db

    def mx(*a):
        qs = [x for x in a if isinstance(x, Q)]
        ref = qs[0] if qs else a[0]
        for x in a:
            if not (same(x, ref) or (not isinstance(x, Q) and x == 0)):
                raise ValueError('Max/Min of mixed units')
        return ref

    def dl(fun):
        def g(x):
            if isinstance(x, Q):
                x = x.to('dimensionless').magnitude
            return fun(x)
        return g

    def sq(x):
        return x ** 0.5

    ns = {'Max': mx, 'Min': mx, 'Abs': lambda x: x, 'sqrt': sq, 'exp': dl(math.exp), 'log': dl(math.log),
          'cos': dl(math.cos), 'sin': dl(math.sin), 'tanh': dl(math.tanh), 'pi': math.pi}
    v = state()
    funits = {f['name']: f['units'] for f in M['fields']}
    for p in M['params']:
        ns[p['name']] = Q(v[p['name']], p['units'])
    for f in M['fields']:
        n = f['name']; un = u(funits[n])
        ns[n] = Q(v[n], un.units if isinstance(un, Q) else '')
        ns[n + '_t'] = ns[n] / u.s
        for c in 'xyz':
            ns['grad_%s_%s' % (n, c)] = Q(v['grad_%s_%s' % (n, c)], ns[n].units / u.m)
    ns['pore_mask'] = Q(v['pore_mask'], '')
    for c in 'xyz':
        ns['grad_pore_mask_' + c] = Q(v['grad_pore_mask_' + c], '1/m')
    errors = []
    for f in FUNCS:
        try:
            val = eval(f['expr'], {'__builtins__': {}}, ns)
        except Exception as ex:
            errors.append((f['name'], str(ex)[:80])); ns[f['name']] = Q(1, f['units']); continue
        if not same(val, Q(1, f['units'])):
            errors.append((f['name'], 'declared %s got %s' % (f['units'], getattr(val, 'units', '1'))))
        ns[f['name']] = val if isinstance(val, Q) else Q(val, '')
    expect = {'phi': '1', 'q_c': '1', 'rho_v': 'kg/m**3/s', 'T_K': 'W/m**3'}
    for k, e in M['equations'].items():
        F0 = eval(e['F0'], {'__builtins__': {}}, ns)
        if not same(F0, Q(1, expect[k])):
            errors.append((k, 'F0 %s' % F0.units))
        for s in e.get('F1', []):
            F1 = eval(s, {'__builtins__': {}}, ns)
            if not same(F1, Q(1, expect[k]) * u.m):
                errors.append((k, 'F1 %s' % F1.units))
    for k, e in M['to_contract'].items():
        val = eval(e, {'__builtins__': {}}, ns)
        want = {'ice_fraction': '1', 'gas_fraction': '1', 'T': 'K', 'rho_v': 'kg/m**3'}[k]
        if not same(val, Q(1, want)):
            errors.append(('to_contract ' + k, str(getattr(val, 'units', ''))))
    print('unit errors (every term of every function, F0, F1/m and contract map; pint raises on any sum of '
          'unlike terms):', errors)
    return not errors


def check_names():
    """Every name declared; one equation and one from_contract map per field; no bare decimal in expressions
    or descriptions; functions use only earlier functions."""
    allowed = set(['pi', 'exp', 'log', 'sqrt', 'tanh', 'sinh', 'cosh', 'sin', 'cos', 'Abs', 'Max', 'Min',
                   'x', 'y', 'z', 't'])
    allowed |= set(PARAMS)
    for n in FIELDS:
        allowed |= {n, n + '_t'} | {'grad_%s_%s' % (n, c) for c in 'xyz'}
    for n in AUX:
        allowed |= {n} | {'grad_%s_%s' % (n, c) for c in 'xyz'}
    tok = lambda s: set(re.findall(r'[A-Za-z][A-Za-z0-9_]*', s))
    undeclared = []
    exprs = []
    seen = set(allowed)
    for f in FUNCS:
        bad = tok(f['expr']) - seen
        if bad: undeclared.append((f['name'], sorted(bad)))
        seen.add(f['name']); exprs.append(f['expr'])
    for k, e in M['equations'].items():
        for s in [e['F0']] + e.get('F1', []):
            bad = tok(s) - seen
            if bad: undeclared.append((k, sorted(bad)))
            exprs.append(s)
    contract_names = {'ice_fraction', 'gas_fraction', 'T', 'rho_v'}
    for k, s in M['to_contract'].items():
        bad = tok(s) - (set(PARAMS) | set(FIELDS) | set(AUX) | {'Max', 'Min'})
        if bad: undeclared.append(('to ' + k, sorted(bad)))
        exprs.append(s)
    for k, s in M['from_contract'].items():
        bad = tok(s) - (set(PARAMS) | set(AUX) | contract_names | {'Max', 'Min'})
        if bad: undeclared.append(('from ' + k, sorted(bad)))
        exprs.append(s)
    for f in M['fields']:
        exprs += [str(x) for x in f['test_range'] + f.get('bounds', [])]
    exprs += [str(x) for x in PARAMS['W']['resolution']['bounds']]
    bare = [m.group(0) for s in exprs for m in DEC.finditer(s)]
    descs = [M['description']] + [x.get('description', '') for x in M['fields'] + M['aux'] + M['params'] + FUNCS]
    descs += [e.get('description', '') for e in M['equations'].values()]
    desc_dec = [m.group(0) for s in descs for m in DEC.finditer(s)]
    one_eq = sorted(M['equations']) == sorted(FIELDS) and sorted(M['from_contract']) == sorted(FIELDS)
    names_unique = len(set(FIELDS) | set(AUX) | set(PARAMS) | {f['name'] for f in FUNCS}) == \
        len(FIELDS) + len(AUX) + len(PARAMS) + len(FUNCS)
    print('undeclared names:', undeclared, '; bare decimals in expressions:', bare,
          '; decimal literals in descriptions:', desc_dec, '; one equation and one from_contract per field:',
          one_eq, '; names unique:', names_unique, '; longest expression', max(len(s) for s in exprs))
    return not undeclared and not bare and not desc_dec and one_eq and names_unique


def check_sources():
    """Each param with a source: the number appears in that step's input file (string search);
    each parameters.json param equals the file; conditions and resolution have no value."""
    def forms(x):
        s = {repr(x), str(x), '%g' % x, '%.10g' % x, format(x, 'e')}
        s |= {f.replace('e-0', 'e-').replace('e+0', 'e+') for f in s}
        if float(x).is_integer():
            s.add(str(int(x)))
        return s
    texts = {}
    missing = []
    for p in M['params']:
        if 'source' in p:
            sid = p['source'].split(':')[0]
            if sid not in texts:
                try:
                    texts[sid] = open('inputs/%s_answer.json' % sid).read()
                except OSError:
                    texts[sid] = ''
            if not any(f in texts[sid] for f in forms(p['value'])):
                missing.append((p['name'], p['source']))
    flat = {}
    for g, d in PJ.items():
        if isinstance(d, dict):
            for k, e in d.items():
                if isinstance(e, dict) and 'value' in e:
                    flat[k] = e['value']
    pjmap = {'p_a': 'pressure'}
    mism = []
    for p in M['params']:
        key = pjmap.get(p['name'], p['name'])
        if 'parameters.json' in p.get('description', '') and key in flat and 'value' in p:
            if float(flat[key]) != float(p['value']):
                mism.append(p['name'])
    nosrc = [p['name'] for p in M['params'] if 'value' in p and 'source' not in p and
             'parameters.json' not in p.get('description', '')]
    cond_ok = all('value' not in p for p in M['params'] if 'condition' in p or 'resolution' in p or 'from' in p)
    n_src = sum('source' in p for p in M['params'])
    print('sourced params: %d, number not found in cited step: %s ; parameters.json params not equal: %s ; '
          'value params with no source: %s ; conditions/resolution/from without value: %s'
          % (n_src, missing, mism, nosrc, cond_ok))
    return not missing and not mism and not nosrc and cond_ok


def check_schema():
    """Validate against inputs/model_format.schema.json (jsonschema if installed, else structural)."""
    sch = json.load(open('inputs/model_format.schema.json'))
    try:
        import jsonschema
        errs = [e.message[:100] for e in jsonschema.Draft202012Validator(sch).iter_errors(M)]
        how = 'jsonschema'
    except ImportError:
        how = 'structural'
        errs = [k for k in sch['required'] if k not in M]
        errs += [k for k in M if k not in sch['properties']]
        for p in M['params']:
            if sum(k in p for k in ['value', 'from', 'condition', 'resolution']) != 1:
                errs.append('param ' + p['name'])
        for f in M['fields']:
            errs += ['field ' + f['name'] for k in f if k not in sch['properties']['fields']['items']['properties']]
    print('schema check (%s): errors %s' % (how, errs))
    return not errs


def check_s202_rates():
    """F0 of the water and energy equations is still the exact time derivative of m_t, e_t: finite-difference
    of m_t, e_t along one fixed state path at two step sizes (no symbolic work)."""
    def stored(v):
        ns, _ = evaluate(M, v)
        A_v = ns['A_v']; C_v = ns['C_v']
        m_t = v['rho_i'] * v['q_c'] + v['rho_v'] * A_v
        e_t = C_v * (v['T_K'] - ns['T_0']) + v['L_sub'] * v['rho_v'] * A_v
        return m_t, e_t, ns
    v0 = state(pm=0.7, phi=0.4, q_c=0.25)
    rates = dict(phi=v0['phi_t'], q_c=v0['q_c_t'], rho_v=v0['rho_v_t'], T_K=v0['T_K_t'])
    res = []
    for dt in [1e-2, 1e-3]:
        vp = dict(v0); vm = dict(v0)
        for k, r in rates.items():
            vp[k] = v0[k] + r * dt; vm[k] = v0[k] - r * dt
        mp, ep, _ = stored(vp); mm, em, _ = stored(vm)
        _, _, ns = stored(v0)
        res.append((rel((mp - mm) / (2 * dt), ns['dm_dt']), rel((ep - em) / (2 * dt), ns['de_dt'])))
    ok = all(a < 1e-6 and b < 1e-6 for a, b in res)
    print('relative difference of dm_dt, de_dt to central differences of m_t, e_t (dt = 1e-2, 1e-3):',
          ['(%.1e, %.1e)' % r for r in res])
    return ok


ALL = [check_edits, check_s223, check_identity, check_s221, check_floor, check_diagnostics, check_contract,
       check_units, check_names, check_sources, check_schema, check_s202_rates]

if __name__ == '__main__':
    for c in ALL:
        t0 = time.time()
        r = c()
        print('  -> %s: %s (%.3f s)' % (c.__name__, 'PASS' if r else 'FAIL', time.time() - t0))
