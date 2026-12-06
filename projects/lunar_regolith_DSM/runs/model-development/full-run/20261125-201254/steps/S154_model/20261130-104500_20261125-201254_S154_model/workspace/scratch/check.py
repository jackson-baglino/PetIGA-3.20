import json, re, glob, os, random, math
import sympy as sp

M = json.load(open('model.json'))
B = json.load(open('inputs/S142_model.json'))
DIM = 'xyz'
FUNCS = {'exp': sp.exp, 'log': sp.log, 'sqrt': sp.sqrt, 'tanh': sp.tanh, 'sinh': sp.sinh, 'cosh': sp.cosh,
         'sin': sp.sin, 'cos': sp.cos, 'Abs': sp.Abs, 'Max': sp.Max, 'Min': sp.Min, 'pi': sp.pi}
TOK = re.compile(r'[A-Za-z_][A-Za-z0-9_]*')


def base_names(m):
    names = set()
    for f in m['fields']:
        u = f['name']
        names |= {u, u + '_t'} | {'grad_%s_%s' % (u, c) for c in DIM}
    for a in m['aux']:
        names |= {a['name']} | {'grad_%s_%s' % (a['name'], c) for c in DIM}
    names |= {p['name'] for p in m['params']}
    names |= {'x', 'y', 'z', 't'}
    return names


def expand(m, expr):
    """Substitute functions recursively into a sympy expression."""
    loc = dict(FUNCS)
    for n in base_names(m):
        loc[n] = sp.Symbol(n)
    for f in m['functions']:
        loc[f['name']] = sp.sympify(f['expr'], locals=loc)
    return sp.sympify(expr, locals=loc), loc


def eq_list(m):
    out = []
    for k, e in m['equations'].items():
        out.append((k, 'F0', e['F0']))
        F1 = e['F1']
        for i, c in enumerate(F1):
            out.append((k, 'F1' + DIM[i], c))
    return out


def all_exprs(m):
    ex = [f['expr'] for f in m['functions']] + [x[2] for x in eq_list(m)]
    ex += list(m['to_contract'].values()) + list(m['from_contract'].values())
    for f in m['fields']:
        ex += [str(v) for v in f['test_range'] + f.get('bounds', [])]
    for p in m['params']:
        if 'resolution' in p:
            ex += [str(v) for v in p['resolution']['bounds']] + [str(p['resolution']['choice'])]
    return ex


def check_struct():
    try:
        import jsonschema
        jsonschema.validate(M, json.load(open('inputs/model_format.schema.json')))
        sch = 'schema valid'
    except ImportError:
        sch = 'jsonschema not installed'
    names = base_names(M)
    undeclared = set()
    declared = set(names)
    for f in M['functions']:
        undeclared |= {t for t in TOK.findall(f['expr']) if t not in declared and t not in FUNCS}
        declared.add(f['name'])
    contract = {'ice_fraction', 'gas_fraction', 'T', 'rho_v'}
    for e in all_exprs(M):
        undeclared |= {t for t in TOK.findall(e) if t not in declared and t not in FUNCS and t not in contract}
    bare_e = [e for e in all_exprs(M) if re.search(r'(?<![A-Za-z0-9_])e(?![A-Za-z0-9_])', e)]
    sci = [e for e in all_exprs(M) if re.search(r'[0-9.]e[-+]?[0-9]', e)]
    decimals = [e for e in all_exprs(M) if re.search(r'[0-9]\.[0-9]', e)]
    used = set()
    for e in all_exprs(M):
        used |= set(TOK.findall(e))
    unused = [p['name'] for p in M['params'] if p['name'] not in used]
    print('STRUCT:', sch, '; undeclared', sorted(undeclared), '; bare e', len(bare_e), '; sci-notation numbers in exprs', len(sci),
          '; decimal numbers in exprs', len(decimals), '; unused params', unused)


def check_c1_c2():
    loc = {n: sp.Symbol(n) for n in base_names(M)}
    S = sp.Min(sp.Max(loc['pore_mask'], 0), 1)
    Fw_s152 = sp.sqrt(2) * loc['W'] * sp.cos(loc['theta']) * loc['phi'] * (1 - loc['phi']) * sp.sqrt(
        loc['grad_pore_mask_x']**2 + loc['grad_pore_mask_y']**2 + loc['grad_pore_mask_z']**2 + S**2 * loc['delta_a']**2 / loc['W']**2)
    Fw, _ = expand(M, 'F_wet')
    Dv = loc['D_wa0'] * (loc['T_K'] / loc['T_wa0'])**loc['n_wa']
    r = [sp.simplify(Fw - Fw_s152)]
    for c in DIM:
        Jg, _ = expand(M, 'J_g' + c)
        r.append(sp.simplify(Jg + loc['eps_g'] * (1 - S) * Dv * loc['grad_rho_v_' + c]))
    # equations: water F1 = -(S_g J + J_g), energy F1 = k_v grad T - L_sub (S_g J + J_g)
    for i, c in enumerate(DIM):
        F1r, _ = expand(M, M['equations']['rho_v']['F1'][i])
        F1T, _ = expand(M, M['equations']['T_K']['F1'][i])
        J, _ = expand(M, 'S_g*J_%s + J_g%s' % (c, c))
        kv, _ = expand(M, 'k_v*grad_T_K_' + c)
        r.append(sp.simplify(F1r + J))
        r.append(sp.simplify(F1T - kv + loc['L_sub'] * J))
    print('C1/C2 vs S152 result: residuals', r)


def check_conservation():
    # energy F1 = k_v grad T_K + L_sub * (water F1): the latent flux is L_sub times the water flux
    out = []
    for i, c in enumerate(DIM):
        a, _ = expand(M, M['equations']['T_K']['F1'][i])
        b, _ = expand(M, 'k_v*grad_T_K_%s + L_sub*(%s)' % (c, M['equations']['rho_v']['F1'][i]))
        out.append(sp.simplify(a - b))
    # F0 = d/dt of stored quantities, numeric chain-rule check for phi in [0,1]
    loc = {n: sp.Symbol(n) for n in base_names(M)}
    tt = sp.Symbol('tt')
    errs = []
    random.seed(3)
    for k in range(30):
        vals = numeric_params()
        pm = random.choice([1.0, 0.0, random.random()])
        p0, r0, T0 = random.random(), 7e-4 * (1 + 0.01 * random.random()), 250 + random.random()
        pt, rt, Tt = random.uniform(-1, 1) * 1e-3, 1e-9, 1e-3
        sub = dict(vals); sub.update({'pore_mask': pm})
        for nm, fn in [('m_t', 'dm_dt'), ('e_t', 'de_dt')]:
            st, _ = expand(M, nm)
            rate, _ = expand(M, fn)
            ss = {loc[q]: v for q, v in sub.items() if q in loc}
            st = st.subs(ss)
            path = {loc['phi']: p0 + pt * tt, loc['rho_v']: r0 + rt * tt, loc['T_K']: T0 + Tt * tt}
            d = sp.diff(st.subs(path), tt).subs(tt, 0)
            rv = rate.subs(ss).subs({loc['phi']: p0, loc['rho_v']: r0, loc['T_K']: T0, loc['phi_t']: pt,
                                     loc['rho_v_t']: rt, loc['T_K_t']: Tt})
            d = float(d); rv = float(rv)
            errs.append(abs(d - rv) / max(abs(d), 1e-300))
    print('CONSERVATION: energy F1 - (k_v grad T + L_sub water F1) =', out, '; max rel |F0 - d(stored)/dt| over 30 states =', '%.1e' % max(errs))


def numeric_params(m=M):
    v = {}
    for p in m['params']:
        if 'value' in p:
            v[p['name']] = p['value']
    v.update({'temp0': -20.0, 'alpha_c': 0.1, 'theta': 1.2, 'W': 1.5e-7, 'eps_g': 1.7e-3})
    return v


def check_no_grain():
    loc = {n: sp.Symbol(n) for n in base_names(M)}
    sub = {loc['pore_mask']: 1}
    sub.update({loc['grad_pore_mask_' + c]: 0 for c in DIM})
    a = eq_list(M); b = eq_list(B)
    res = []
    for (k, w, ea), (k2, w2, eb) in zip(a, b):
        assert (k, w) == (k2, w2)
        x, _ = expand(M, ea); y, _ = expand(B, eb)
        d = sp.simplify(x.subs(sub) - y.subs(sub))
        res.append('%s.%s:%s' % (k, w, d))
    # also: which terms differ when grains are present (expected only F_wet, J_g)
    diff = [(k, w) for (k, w, ea), (_, _, eb) in zip(a, b) if ea != eb]
    fdiff = [f['name'] for f in M['functions'] if f['name'] not in {g['name'] for g in B['functions']} or
             f['expr'] != {g['name']: g['expr'] for g in B['functions']}[f['name']]]
    print('NOGRAIN symbolic differences model - S142 at pore_mask = 1:', res, '; equation strings changed', diff, '; functions changed or new', fdiff)


def check_units():
    import pint
    U = pint.UnitRegistry()
    q = {}
    for f in M['fields']:
        u = U(f['units']).units
        q[f['name']] = 1.0 * u
        q[f['name'] + '_t'] = 1.0 * u / U.s
        for c in DIM:
            q['grad_%s_%s' % (f['name'], c)] = 1.0 * u / U.m
    for a in M['aux']:
        q[a['name']] = 1.0 * U(a['units']).units
        for c in DIM:
            q['grad_%s_%s' % (a['name'], c)] = 1.0 * U(a['units']).units / U.m
    for p in M['params']:
        q[p['name']] = 1.0 * U(p['units']).units
    bad = []
    # evaluate each function with unit-carrying values (dimension check only), magnitudes set to typical values
    mags = {'phi': 0.5, 'rho_v': 7e-4, 'T_K': 253.0, 'pore_mask': 0.6}
    mags.update(numeric_params())
    for k in list(q):
        q[k] = mags.get(k, 1e-3 if k.endswith('_t') or k.startswith('grad') else 1.0) * q[k].units

    def ev(expr):
        env = {'sqrt': lambda z: z**0.5, 'exp': lambda z: math.exp(z.to('').magnitude) * U.dimensionless if hasattr(z, 'to') else math.exp(z),
               'log': lambda z: math.log(z.to('').magnitude) * U.dimensionless, 'cos': lambda z: math.cos(z.to('').magnitude) * U.dimensionless,
               'Max': lambda *a: max(a), 'Min': lambda *a: min(a), 'pi': math.pi}
        env.update(q)
        return eval(expr.replace('^', '**'), {'__builtins__': {}}, env)
    for f in M['functions']:
        try:
            val = ev(f['expr'])
            val = val if hasattr(val, 'units') else val * U.dimensionless
            ok = val.dimensionality == U(f['units']).dimensionality
        except Exception as ex:
            ok = False; val = str(ex)
        if not ok:
            bad.append((f['name'], str(val)))
        q[f['name']] = val.to(U(f['units']).units) if ok else 1.0 * U(f['units']).units
    eqs = []
    for k, e in M['equations'].items():
        F0 = ev(e['F0']); F0 = F0 if hasattr(F0, 'units') else F0 * U.dimensionless
        terms = []
        for c in e['F1']:
            F1 = ev(c); F1 = F1 if hasattr(F1, 'units') else F1 * U.dimensionless
            terms.append((F1 / U.m).dimensionality == F0.dimensionality)
        eqs.append('%s: F0 [%s], div F1 same %s' % (k, F0.units, all(terms)))
    # term-level check of the new flux and of each additive term in the F1 entries
    tj = [ev('S_g*J_x').dimensionality == ev('J_gx').dimensionality,
          ev('k_v*grad_T_K_x').dimensionality == ev('L_sub*J_gx').dimensionality,
          (ev('J_gx') / U.m).dimensionality == ev('dm_dt').dimensionality]
    print('UNITS: functions with wrong units', bad, ';', ' ; '.join(eqs), '; J_g vs S_g J, L_sub J_g vs k grad T, div J_g vs dm_dt:', tj)


def check_sources():
    texts = {os.path.basename(f).split('_')[0]: open(f).read() for f in glob.glob('inputs/S*_answer.json')}

    def forms(v):
        s = {repr(v), str(v), '%g' % v}
        if v == int(v):
            s.add(str(int(v)))
        for k in range(1, 8):
            s.add(('%.*e' % (k, v)).replace('e-0', 'e-').replace('e+0', 'e+'))
            s.add('%.*e' % (k, v))
        return s
    missing = []
    for p in M['params']:
        if 'source' in p:
            sid = p['source']
            t = texts.get(sid)
            ok = t is not None and any(re.search(r'(?<![0-9.])' + re.escape(f) + r'(?![0-9])', t) for f in forms(p['value']))
            if not ok:
                missing.append((p['name'], sid))
        if 'resolution' in p:
            for sid in p['resolution']['derived_in']:
                if sid not in texts:
                    missing.append((p['name'], 'derived_in ' + sid))
    # functions depending (transitively) on a resolution param must cite an input step that names them
    res = {p['name'] for p in M['params'] if 'resolution' in p}
    dep = {}
    for f in M['functions']:
        toks = set(TOK.findall(f['expr']))
        dep[f['name']] = bool(toks & res) or any(dep.get(t, False) for t in toks)
    uncited = []
    for f in M['functions']:
        if dep[f['name']]:
            cited = re.findall(r'S[0-9]{3}', f.get('description', ''))
            if not any(c in texts and re.search(r'\b' + re.escape(f['name']) + r'\b', texts[c]) for c in cited):
                uncited.append(f['name'])
    named = {n: [c for c in re.findall(r'S[0-9]{3}', {g['name']: g for g in M['functions']}[n]['description'])
                 if c in texts and re.search(r'\b' + n + r'\b', texts[c])] for n in ['N_pr', 'Q_s', 'F_wet', 'J_gx']}
    print('SOURCES: sourced params whose value is not in the cited input', missing, '; resolution-dependent functions without a naming citation',
          uncited, '; citing inputs that name them', named)


def check_numbers():
    v = numeric_params()
    hi = v['eps_q'] * v['l_g'] / v['L_s']
    print('NUMBERS: eps_hi = %.4e ; eps_lo = %.3e <= eps_gc = %.1e <= eps_hi: %s ; sqrt(eps_lo eps_hi) = %.4e ; leak 5 um = %.4f, 50 um = %.5f'
          % (hi, v['eps_lo'], v['eps_gc'], v['eps_lo'] <= v['eps_gc'] <= hi, math.sqrt(v['eps_lo'] * hi),
             v['eps_gc'] * v['L_s'] / v['l_g'], v['eps_gc'] * v['L_s'] / 50e-6))


def check_roundtrip():
    loc = dict(FUNCS)
    for n in base_names(M) | {'ice_fraction', 'gas_fraction', 'T'}:
        loc[n] = sp.Symbol(n)
    vals = numeric_params()
    tc = {k: sp.lambdify([loc['phi'], loc['rho_v'], loc['T_K'], loc['pore_mask']],
                         sp.sympify(e, locals=loc).subs({loc[k2]: v for k2, v in vals.items()}), 'math') for k, e in M['to_contract'].items()}
    fc = {k: sp.lambdify([loc['ice_fraction'], loc['gas_fraction'], loc['T'], loc['rho_v'], loc['pore_mask']],
                         sp.sympify(e, locals=loc).subs({loc[k2]: v for k2, v in vals.items()}), 'math') for k, e in M['from_contract'].items()}
    random.seed(7)
    worst = [0, 0, 0]; finite = True
    states = [(random.random(), random.choice([1.0, 0.0, random.random(), 1e-7])) for _ in range(40)] + [(0, 0), (1, 0), (0, 1), (1, 1), (0.3, 1e-6)]
    for p, pm in states:
        r, T = 7e-4, 253.0
        I, G, Tc, rv = (tc[k](p, r, T, pm) for k in ['ice_fraction', 'gas_fraction', 'T', 'rho_v'])
        pb = fc['phi'](I, G, Tc, rv, pm); Tb = fc['T_K'](I, G, Tc, rv, pm); rb = fc['rho_v'](I, G, Tc, rv, pm)
        finite &= all(map(math.isfinite, [I, G, Tc, rv, pb, Tb, rb]))
        worst[0] = max(worst[0], abs(pb - p)); worst[1] = max(worst[1], abs(Tb - T) / T); worst[2] = max(worst[2], abs(rb - r) / r)
    same = all(M[k] == B[k] for k in ['to_contract', 'from_contract'])
    print('ROUNDTRIP: %d states: max |phi_b - phi| = %.2e ; max rel T_K %.1e ; max rel rho_v %.1e ; all finite %s ; contract maps identical to S142: %s'
          % (len(states), worst[0], worst[1], worst[2], finite, same))


if __name__ == '__main__':
    for f in [check_struct, check_units, check_c1_c2, check_no_grain, check_conservation, check_sources, check_numbers, check_roundtrip]:
        f()
