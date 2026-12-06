"""Checks of model.json (S140). Self-contained; each check runs in well under 30 s; no symbolic simplification."""
import json, math, re, random, time, os, sys

M = json.load(open('model.json'))
OLD = json.load(open('inputs/S123_model.json'))
S107 = json.load(open('inputs/S107_model.json'))
TOK = re.compile(r'[A-Za-z][A-Za-z0-9_]*')
BUILTIN = {'exp', 'log', 'sqrt', 'tanh', 'sinh', 'cosh', 'sin', 'cos', 'Abs', 'Max', 'Min', 'pi'}

# ------------------------------------------------------------------ float evaluator
def fns(lib=math):
    return {'exp': lib.exp, 'log': lib.log, 'sqrt': lib.sqrt, 'tanh': lib.tanh, 'sinh': lib.sinh,
            'cosh': lib.cosh, 'sin': lib.sin, 'cos': lib.cos, 'Abs': abs, 'Max': max, 'Min': min, 'pi': lib.pi}

def param_values(model, temp0=-30.0, alpha_c=1e-2, theta=1.2):
    v = {}
    for p in model['params']:
        if 'value' in p: v[p['name']] = p['value']
    v['temp0'] = temp0; v['alpha_c'] = alpha_c; v['theta'] = theta
    ns = dict(fns()); ns.update(v)
    for p in model['params']:  # resolution choices, in order
        if 'resolution' in p:
            v[p['name']] = eval(str(p['resolution']['choice']), {}, ns); ns[p['name']] = v[p['name']]
    return v

def evaluate(model, state, pv, lib=math):
    ns = dict(fns(lib)); ns.update(pv); ns.update(state)
    for f in model.get('functions', []):
        ns[f['name']] = eval(f['expr'], {}, ns)
    return ns

def eqs(model, ns):
    out = {}
    for k, e in model['equations'].items():
        if k == 'psi_s':
            continue  # S107's decoupled smoothing equation, absent from the new model
        F1 = e['F1'] if isinstance(e['F1'], list) else [re.sub(r'(grad_\w+?)_i\b', r'\1_' + c, e['F1']) for c in 'xyz']
        out[k] = (eval(e['F0'], {}, ns), [eval(c, {}, ns) for c in F1])
    return out

def rand_state(rng, pore=None, fields=('phi', 'rho_v', 'T_K'), pv=None):
    T = pv['temp0'] + pv['T_off'] + rng.uniform(-0.5, 0.5)
    rvs = pv['m_w'] * pv['P_1'] * math.exp(pv['k_p0']/T + pv['k_p1'] + pv['k_p2']*T + pv['k_p3']*T**2 + pv['k_p4']*T**3 + pv['k_p5']*math.log(T/pv['T_1'])) / (pv['k_B']*T)
    s = {'phi': rng.uniform(0.05, 0.95), 'rho_v': rvs*(1 + rng.uniform(-3e-3, 3e-3)), 'T_K': T,
         'pore_mask': rng.uniform(0, 1) if pore is None else pore}
    s['phi_t'] = rng.uniform(-1e-3, 1e-3); s['rho_v_t'] = rvs*rng.uniform(-1e-5, 1e-5); s['T_K_t'] = rng.uniform(-1e-3, 1e-3)
    for f, sc in (('phi', 1/pv['W']), ('rho_v', rvs/1e-5), ('T_K', 1e3), ('pore_mask', 1/pv['W'])):
        for c in 'xyz':
            s[f'grad_{f}_{c}'] = rng.uniform(-1, 1)*sc*(0.3 if f == 'phi' else 1)
    s['x'] = s['y'] = s['z'] = 0.0; s['t'] = 0.0
    return s

# ------------------------------------------------------------------ checks
def check_schema():
    schema = json.load(open('inputs/model_format.schema.json'))
    try:
        import jsonschema
        jsonschema.validate(M, schema); msg = 'jsonschema: valid'
    except ImportError:
        errs = []
        top = schema['properties']; errs += [k for k in M if k not in top]; errs += [k for k in schema['required'] if k not in M]
        namepat = re.compile(r'^[A-Za-z][A-Za-z0-9_]{0,47}$')
        for f in M['fields']:
            errs += [('field key', k) for k in f if k not in schema['properties']['fields']['items']['properties']]
            errs += [('field req', f['name'])] if not all(k in f for k in ('name', 'units', 'test_range')) else []
        for p in M['params']:
            errs += [('param key', k) for k in p if k not in schema['properties']['params']['items']['properties']]
            if sum(k in p for k in ('value', 'from', 'condition', 'resolution')) != 1: errs.append(('oneOf', p['name']))
            if 'resolution' in p and not all(k in p['resolution'] for k in ('bounds', 'choice', 'elements_per_length', 'derived_in')):
                errs.append(('resolution', p['name']))
        for f in M['functions']:
            errs += [('function key', k) for k in f if k not in ('name', 'units', 'description', 'expr')]
        allnames = [x['name'] for k in ('fields', 'aux', 'params', 'functions') for x in M[k]]
        errs += [('name', n) for n in allnames if not namepat.match(n)]
        errs += [('duplicate', n) for n in set(allnames) if allnames.count(n) > 1]
        errs += [('equation for', f['name']) for f in M['fields'] if f['name'] not in M['equations']]
        errs += [('from_contract for', f['name']) for f in M['fields'] if f['name'] not in M['from_contract']]
        errs += [('to_contract', k) for k in ('ice_fraction', 'gas_fraction', 'T', 'rho_v') if k not in M['to_contract']]
        msg = f'jsonschema not installed; manual check of the schema rules: errors {errs}'
    lens = max(len(x) for x in list(M['to_contract'].values()) + list(M['from_contract'].values()))
    print('SCHEMA:', msg, '; fields', [f['name'] for f in M['fields']], '; equations', list(M['equations']),
          '; from_contract keys', sorted(M['from_contract']), '; initialize entry:', 'initialize' in M, '; max contract expr length', lens)

def check_names():
    fields = [f['name'] for f in M['fields']]; aux = [a['name'] for a in M['aux']]
    params = [p['name'] for p in M['params']]
    base = set(fields) | {f + '_t' for f in fields} | set(aux) | set(params) | {'x', 'y', 'z', 't'} | BUILTIN
    for u in fields + aux:
        base |= {f'grad_{u}_{c}' for c in 'xyz'}
    undeclared = []; declared = set(base); used = set()
    for f in M['functions']:
        toks = set(TOK.findall(f['expr'])); used |= toks
        undeclared += [(f['name'], t) for t in toks - declared]
        declared.add(f['name'])
    for k, e in M['equations'].items():
        for s in [e['F0']] + list(e['F1']):
            toks = set(TOK.findall(s)); used |= toks; undeclared += [(k, t) for t in toks - declared]
    cnames = {'ice_fraction', 'gas_fraction', 'T', 'rho_v'}
    for k, s in M['to_contract'].items():
        toks = set(TOK.findall(s)); used |= toks
        undeclared += [('to:' + k, t) for t in toks - (set(fields) | set(aux) | set(params) | BUILTIN)]
    for k, s in M['from_contract'].items():
        toks = set(TOK.findall(s)); used |= toks
        undeclared += [('from:' + k, t) for t in toks - (cnames | set(aux) | set(params) | BUILTIN)]
    for p in M['params']:
        if 'resolution' in p:
            for b in p['resolution']['bounds'] + [p['resolution']['choice']]:
                used |= set(TOK.findall(str(b)))
    for f in M['fields']:
        for b in f.get('bounds', []) + f['test_range']:
            used |= set(TOK.findall(str(b)))
    removed = ['chi_c', 'm_ra', 'b_min', 'x_leak', 'ell_st', 'ell_sl', 'R_gmin', 'c_ext', 'xi_g', 'ell_s', 'm_sh', 'dC_dt',
               'C_v_t', 'S_sh', 'dS_sh', 'gpsi_n', 'w_dt', 'chi_e', 'N_psi', 'G_e', 'F_ex_x', 'F_ex_y', 'F_ex_z', 'D_e', 'psi_s', 'a_g']
    declared_names = set(fields) | set(aux) | set(params) | {f['name'] for f in M['functions']}
    present = [n for n in removed if n in used or n in declared_names]
    unref_p = [p for p in params if p not in used]
    unref_f = [f['name'] for f in M['functions'] if f['name'] not in used]
    # were the removed ones referenced by any expression of the new model? (rule (3))
    print('NAMES: undeclared', undeclared, '; removed names still present', present,
          '; unreferenced params', unref_p, '; unreferenced functions', unref_f,
          '; W kept with bounds/choice/mesh rule:', [ (p['resolution']['choice'], p['resolution']['elements_per_length'], p['resolution']['derived_in']) for p in M['params'] if p['name']=='W'])

def _num_variants(x):
    out = {repr(x), str(x), f'{x:g}', f'{x:.6g}', f'{x:e}'}
    if x == int(x): out |= {str(int(x))}
    m = f'{x:e}'.split('e'); mant = m[0].rstrip('0').rstrip('.'); ex = int(m[1])
    out |= {f'{mant}e{ex}', f'{mant}e-{abs(ex):02d}' if ex < 0 else f'{mant}e+{ex:02d}', f'{mant}e{ex:+03d}'}
    if abs(ex) <= 9:
        out |= {f'{mant}e-{abs(ex)}' if ex < 0 else f'{mant}e{ex}'}
    return out

def check_sources():
    files = {f.split('_')[0]: open(os.path.join('inputs', f)).read() for f in os.listdir('inputs') if f.endswith('_answer.json')}
    res = []
    for p in M['params']:
        src = p.get('source')
        if src is None: continue
        step = src.split(':')[0]
        txt = files.get(step, '')
        found = [v for v in _num_variants(p['value']) if v in txt]
        res.append((p['name'], src, bool(found)))
    bad = [r for r in res if not r[2]]
    pj = json.load(open('inputs/parameters.json'))
    def walk(d, acc):
        for k, v in d.items():
            if isinstance(v, dict):
                if 'value' in v and not isinstance(v['value'], list): acc[k] = v['value']
                walk(v, acc)
        return acc
    pjv = walk(pj, {})
    mism = [(p['name'], p['value'], pjv[p['name']]) for p in M['params'] if p['name'] in pjv and 'value' in p and p['value'] != pjv[p['name']]]
    nosrc = [p['name'] for p in M['params'] if 'value' in p and 'source' not in p and p['name'] not in pjv]
    print('SOURCES:', len(res), 'sourced params; value not found in cited step:', bad,
          '; parameters.json mismatches:', mism, '; valued params without source and not in parameters.json:', nosrc)
    # functions using W must cite an input step
    uses_W = []
    names_W = {'W'}
    for f in M['functions']:
        if set(TOK.findall(f['expr'])) & names_W:
            names_W.add(f['name'])
            cites = re.findall(r'S\d{3}', f.get('description', ''))
            ok = [c for c in cites if c in files]
            uses_W.append((f['name'], ok))
    print('SOURCES: functions depending on W and their cited input steps:', uses_W,
          '; any without a citation:', [n for n, c in uses_W if not c])

def top_terms(s):
    """Split an expression into its additive terms at parenthesis depth 0."""
    out, depth, cur = [], 0, ''
    i = 0
    while i < len(s):
        ch = s[i]
        if ch == '(': depth += 1
        if ch == ')': depth -= 1
        if depth == 0 and ch in '+-' and cur.strip() and not cur.rstrip().endswith(('*', '/', 'e')):
            out.append(cur); cur = ch if ch == '-' else ''
        else:
            cur += ch
        i += 1
    out.append(cur)
    return [t.strip() for t in out if t.strip()]

def check_units():
    import pint
    ureg = pint.UnitRegistry(); Q = ureg.Quantity
    def U(s): return ureg('dimensionless') if s == '1' else ureg(s)
    def same(args):
        qs = [a for a in args if isinstance(a, ureg.Quantity)]
        u = qs[0].units if qs else ureg.dimensionless
        mags = []
        for a in args:
            if isinstance(a, ureg.Quantity): mags.append(a.to(u).magnitude)
            elif a == 0 or (1*u).dimensionless: mags.append(a)
            else: raise pint.DimensionalityError(u, 'number')
        return mags, u
    def Max(*a): m, u = same(a); return Q(max(m), u)
    def Min(*a): m, u = same(a); return Q(min(m), u)
    def dl(x): return x.to('dimensionless').magnitude if isinstance(x, ureg.Quantity) else x
    lib = {'exp': lambda x: math.exp(dl(x)), 'log': lambda x: math.log(dl(x)), 'sqrt': lambda x: x**0.5,
           'cos': lambda x: math.cos(dl(x)), 'sin': lambda x: math.sin(dl(x)), 'tanh': lambda x: math.tanh(dl(x)),
           'Abs': abs, 'Max': Max, 'Min': Min, 'pi': math.pi}
    pv = param_values(M)
    ns = dict(lib)
    for p in M['params']:
        ns[p['name']] = Q(pv[p['name']], U(p['units']))
    rng = random.Random(1); s = rand_state(rng, 0.6, pv=pv)
    fu = {f['name']: f['units'] for f in M['fields']}; fu['pore_mask'] = '1'
    for k, v in s.items():
        if k in ('x', 'y', 'z'): ns[k] = Q(v, 'm'); continue
        if k == 't': ns[k] = Q(v, 's'); continue
        if k.startswith('grad_'):
            fld = k[5:-2]; ns[k] = Q(v, U(fu[fld]) / ureg.m)
        elif k.endswith('_t'):
            ns[k] = Q(v, U(fu[k[:-2]]) / ureg.s)
        else:
            ns[k] = Q(v, U(fu[k]))
    bad = []
    for f in M['functions']:
        try:
            val = eval(f['expr'], {}, ns)
            if not isinstance(val, ureg.Quantity): val = Q(val, 'dimensionless')
            if val.dimensionality != U(f['units']).dimensionality: bad.append((f['name'], str(val.units), f['units']))
            ns[f['name']] = val
        except Exception as ex:
            bad.append((f['name'], 'ERROR', repr(ex)[:80]))
    rep = []
    for k, e in M['equations'].items():
        F0 = eval(e['F0'], {}, ns)
        F0 = F0 if isinstance(F0, ureg.Quantity) else Q(F0, '')
        terms = top_terms(e['F0'])
        tu = []
        for t in terms:
            v = eval(t, {}, ns); v = v if isinstance(v, ureg.Quantity) else Q(v, '')
            tu.append(str(v.to_base_units().units))
        f1u = []
        for c in e['F1']:
            for t in top_terms(c):
                v = eval(t.strip(), {}, ns); v = (v if isinstance(v, ureg.Quantity) else Q(v, '')) / Q(1, 'm')
                f1u.append(str(v.to_base_units().units))
        ok = all(x == tu[0] for x in tu + f1u)
        rep.append(f"{k}: F0 terms {sorted(set(tu))}, div F1 terms {sorted(set(f1u))}, consistent={ok}")
    # contract units
    cu = []
    for k in ('ice_fraction', 'gas_fraction'):
        v = eval(M['to_contract'][k], {}, ns); cu.append((k, str(Q(1, '').units if not isinstance(v, ureg.Quantity) else v.units)))
    print('UNITS: function unit mismatches', bad, ';', ' ; '.join(rep), '; contract', cu)

def check_s107():
    pv = param_values(M); pv7 = param_values(S107)
    rng = random.Random(7); worst = {}
    for i in range(200):
        s = rand_state(rng, 1.0, pv=pv)
        for c in 'xyz': s[f'grad_pore_mask_{c}'] = 0.0
        if i % 2 == 0: s['phi'] = rng.choice([rng.uniform(-0.2, 0.0), rng.uniform(1.0, 1.2), s['phi']])
        s7 = dict(s); s7['psi_s'] = 1.0; s7['psi_s_t'] = 0.0
        for c in 'xyz': s7[f'grad_psi_s_{c}'] = 0.0
        a = eqs(M, evaluate(M, s, pv)); b = eqs(S107, evaluate(S107, s7, pv7))
        for k in a:
            va = [a[k][0]] + a[k][1]; vb = [b[k][0]] + b[k][1]
            sc = max(abs(x) for x in vb) or 1.0
            err = max(abs(x - y) for x, y in zip(va, vb)) / sc
            worst[k] = max(worst.get(k, 0), err)
    print('S107: pore_mask = 1, 200 states (half with phi outside [0,1]): max relative |new - S107| per equation:',
          {k: f'{v:.1e}' for k, v in worst.items()}, '; psi_s equation absent:', 'psi_s' not in M['equations'])

def s139_reference(s, pv):
    """Independent transcription of the S139 result tuple (not read from model.json)."""
    dw, da = pv['delta_w'], pv['delta_a']
    Sg = min(max(s['pore_mask'], 0), 1); w = dw + (1 - dw)*Sg; sig = max(Sg, dw); a = sig - dw
    lam = w/(dw + (1 - dw)*sig); kap = (1 - dw)*(1 - sig)/(1 - sig + dw/2)
    X = s['phi'] - a
    Rd = min(max(X, 0), dw)**2/(2*dw) + max(X - dw, 0); rd = min(max(X, 0), dw)/dw
    pe = lam*(s['phi'] - kap*Rd); dpe = lam*(1 - kap*rd)
    a_s = da + (1 - da)*min(max(1 - pe/w, 0), 1)
    ns = evaluate(M, s, pv)  # physical laws reused: rho_vs, D_v, tau_phi, G_lim, etc. are unchanged S107 functions
    T, rv = s['T_K'], s['rho_v']; T0 = pv['temp0'] + pv['T_off']
    Cg = ns['C_g']
    Cv = pv['c_i']*pv['rho_i']*pe + Cg*(w - pe) + pv['c_r']*pv['rho_r']*(1 - w)
    kv = pv['k_i']*pe + pv['k_a']*(w - pe) + pv['k_r']*(1 - w)
    gphi = [s[f'grad_phi_{c}'] for c in 'xyz']; grT = [T*s[f'grad_rho_v_{c}'] + rv*s[f'grad_T_K_{c}'] for c in 'xyz']
    Gn = sum(p*q for p, q in zip(gphi, grT))/(sum(p*p for p in gphi) + da**2/pv['W']**2)
    J = [-ns['D_v']*(a_s*grT[i] + (1 - a_s)*gphi[i]*Gn)/T for i in range(3)]
    dm = (pv['rho_i'] - (1 - da)*rv)*dpe*s['phi_t'] + w*a_s*s['rho_v_t']
    de = Cv*s['T_K_t'] + (T - T0)*(pv['c_i']*pv['rho_i'] - Cg)*dpe*s['phi_t'] + pv['L_sub']*(w*a_s*s['rho_v_t'] - (1 - da)*rv*dpe*s['phi_t'])
    gP = math.sqrt(sum(s[f'grad_pore_mask_{c}']**2 for c in 'xyz') + da**2/pv['W']**2)
    Fw = math.sqrt(2)*pv['W']*math.cos(pv['theta'])*s['phi']*(1 - s['phi'])*gP
    ph = s['phi']; fdw = 2*ph*(1 - ph)*(1 - 2*ph); gtl = pv['c_g']*ph**2*(1 - ph)**2
    Rphi0 = w*ns['tau_phi']*(s['phi_t'] + ns['G_lim']) + Sg*fdw - Sg*ns['lam_c']*gtl*ns['U_s'] - Fw
    ref = {'phi': (Rphi0, [Sg*pv['W']**2*g for g in gphi]),
           'rho_v': (dm, [-Sg*j for j in J]),
           'T_K': (de, [kv*s[f'grad_T_K_{c}'] - pv['L_sub']*Sg*J[i] for i, c in enumerate('xyz')])}
    fice = min(max(pe, 0), w)
    return ref, {'ice_fraction': fice, 'gas_fraction': w - fice, 'm_t': pv['rho_i']*pe + rv*w*a_s,
                 'e_t': Cv*(T - T0) + pv['L_sub']*rv*w*a_s}

def check_s139():
    pv = param_values(M); rng = random.Random(3); worst = {}; wc = 0.0
    for i in range(400):
        s = rand_state(rng, None, pv=pv)
        if i % 4 == 1: s['phi'] = s['pore_mask'] + rng.uniform(-2e-6, 2e-6)   # inside the ramp
        if i % 4 == 2: s['phi'] = rng.uniform(s['pore_mask'], 1)            # grain-side phi above S_g
        if i % 4 == 3: s['pore_mask'] = rng.choice([0.0, 1.0, rng.uniform(0, 3e-6)])
        ns = evaluate(M, s, pv); a = eqs(M, ns); ref, con = s139_reference(s, pv)
        for k in a:
            va = [a[k][0]] + a[k][1]; vb = [ref[k][0]] + ref[k][1]
            sc = max(abs(x) for x in vb) or 1.0
            worst[k] = max(worst.get(k, 0), max(abs(x - y) for x, y in zip(va, vb))/sc)
        cns = dict(fns()); cns.update(pv); cns.update(s)
        for k in ('ice_fraction', 'gas_fraction'):
            wc = max(wc, abs(eval(M['to_contract'][k], {}, cns) - con[k]))
        for k in ('m_t', 'e_t'):
            worst[k] = max(worst.get(k, 0), abs(ns[k] - con[k])/abs(con[k]))
        wc = max(wc, abs(ns['f_ice'] - con['ice_fraction']), abs(ns['f_gas'] - con['gas_fraction']))
    print('S139: 400 states (pore_mask in [0,1], ramp, grain-side phi, S_g < delta_w): max relative |model - S139 transcription|:',
          {k: f'{v:.1e}' for k, v in worst.items()}, '; to_contract fractions max abs diff', f'{wc:.1e}')

def check_rates():
    import mpmath as mp
    mp.mp.dps = 70
    pv = param_values(M); pvm = {k: mp.mpf(v) for k, v in pv.items()}
    rng = random.Random(11); wm = we = 0.0; n = 0
    for i in range(60):
        s = rand_state(rng, None, pv=pv)
        if i % 3 == 1: s['phi'] = s['pore_mask'] - 1e-6 + rng.uniform(0.05e-6, 0.95e-6)
        if i % 3 == 2: s['phi'] = rng.uniform(s['pore_mask'], 1)
        sm = {k: mp.mpf(v) for k, v in s.items()}
        lib = fns(mp); lib['Abs'] = abs
        base = evaluate(M, sm, pvm, mp)
        h = mp.mpf('1e-20')
        def at(sg):
            st = dict(sm)
            for f in ('phi', 'rho_v', 'T_K'): st[f] = sm[f] + sg*h*sm[f + '_t']
            return evaluate(M, st, pvm, mp)
        p, q = at(1), at(-1)
        dm = (p['m_t'] - q['m_t'])/(2*h); de = (p['e_t'] - q['e_t'])/(2*h)
        em = float(abs(dm - base['dm_dt'])/(abs(dm) + mp.mpf('1e-30')))
        if em > wm: wm = em; worst = (s['pore_mask'], s['phi'], float(base['phi_e']), float(base['w_wt']))
        we = max(we, float(abs(de - base['de_dt'])/(abs(de) + mp.mpf('1e-30')))); n += 1
    print(f'RATES: {n} states (70 digits, central difference, ramp and grain-side cases): max rel |dm_dt - d_t m_t| = {wm:.1e} at (pore_mask, phi, phi_e, w) = {worst} ; max rel |de_dt - d_t e_t| = {we:.1e}')

def check_roundtrip():
    pv = param_values(M); rng = random.Random(2026); errs = {'phi': 0, 'rho_v': 0, 'T_K': 0}; failures = []
    t0 = time.time()
    for i in range(20):
        s = {'pore_mask': rng.uniform(0, 1), 'phi': rng.uniform(0, 1)}
        s['T_K'] = pv['temp0'] + pv['T_off'] + rng.uniform(-0.5, 0.5)
        s['rho_v'] = rng.uniform(1e-7, 5e-3)
        ns = dict(fns()); ns.update(pv); ns.update(s)
        c = {k: eval(v, {}, ns) for k, v in M['to_contract'].items()}
        ns2 = dict(fns()); ns2.update(pv); ns2.update(c); ns2['pore_mask'] = s['pore_mask']
        back = {k: eval(v, {}, ns2) for k, v in M['from_contract'].items()}
        for k in errs:
            e = abs(back[k] - s[k]) / max(abs(s[k]), 1e-300) if k != 'phi' else abs(back[k] - s[k])
            errs[k] = max(errs[k], e)
            if e > 1e-8: failures.append((k, s))
    # also: harness-like states (pore nodes S_g = 1, grain nodes 0) and phi_b range over a dense sweep
    lo, hi = 1.0, 0.0; nst = 0
    for i in range(20000):
        pm = rng.choice([rng.uniform(0, 1), rng.uniform(0, 3e-6), 1 - rng.uniform(0, 3e-6)])
        ph = rng.choice([rng.uniform(0, 1), 0.0, 1.0, pm + rng.uniform(-2e-6, 2e-6)])
        ph = min(max(ph, 0.0), 1.0)
        ns = dict(fns()); ns.update(pv); ns.update({'pore_mask': pm, 'phi': ph})
        f = eval(M['to_contract']['ice_fraction'], {}, ns)
        ns2 = dict(fns()); ns2.update(pv); ns2.update({'ice_fraction': f, 'pore_mask': pm})
        b = eval(M['from_contract']['phi'], {}, ns2); lo = min(lo, b); hi = max(hi, b); nst += 1
    print('ROUNDTRIP: 20 random states, pore_mask in [0,1]: max error phi (abs) %.1e, rho_v (rel) %.1e, T_K (rel) %.1e ; failures (> 1e-8): %d ; %d sweep states: phi_b in [%.3e, 1 + %.1e] ; time %.2f s'
          % (errs['phi'], errs['rho_v'], errs['T_K'], len(failures), nst, lo, hi - 1, time.time() - t0))
    # grain point: contract maps finite at pore_mask = 0, ice_fraction 0 for the grain value phi = 0
    ns = dict(fns()); ns.update(pv); ns.update({'pore_mask': 0.0, 'phi': 0.0, 'T_K': 250.0, 'rho_v': 1e-4})
    c = {k: eval(v, {}, ns) for k, v in M['to_contract'].items()}
    ns2 = dict(fns()); ns2.update(pv); ns2.update(c); ns2['pore_mask'] = 0.0
    b = {k: eval(v, {}, ns2) for k, v in M['from_contract'].items()}
    gv = {f['name']: f.get('grain_value') for f in M['fields']}
    print('ROUNDTRIP: grain point (pore_mask = 0, phi = grain value 0):', {k: f'{v:.3e}' for k, v in c.items()},
          '; back maps finite:', all(math.isfinite(v) for v in b.values()), '; grain values', gv)

if __name__ == '__main__':
    for fn in (check_schema, check_names, check_sources, check_units, check_s107, check_s139, check_rates, check_roundtrip):
        t0 = time.time()
        try:
            fn()
        except Exception as ex:
            import traceback; traceback.print_exc()
        print(f'  [{fn.__name__}: {time.time() - t0:.2f} s]')
