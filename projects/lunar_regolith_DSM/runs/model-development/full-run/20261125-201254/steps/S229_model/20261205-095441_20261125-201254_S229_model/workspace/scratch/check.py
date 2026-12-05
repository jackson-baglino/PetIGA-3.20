import json, re, math, random
import sympy as sp

M = json.load(open('model.json'))
OLD = json.load(open('inputs/S202_model.json'))
DIAG = ['g_w', 'R_lim', 'lam_t', 'lam_n', 'Theta_w']

FUNCS = {'Min': sp.Min, 'Max': sp.Max, 'Abs': sp.Abs, 'exp': sp.exp, 'log': sp.log, 'sqrt': sp.sqrt,
         'tanh': sp.tanh, 'sinh': sp.sinh, 'cosh': sp.cosh, 'sin': sp.sin, 'cos': sp.cos, 'pi': sp.pi}


def base_names(m):
    n = []
    for f in m['fields']:
        u = f['name']; n += [u, u + '_t', 'grad_%s_x' % u, 'grad_%s_y' % u, 'grad_%s_z' % u]
    for a in m['aux']:
        u = a['name']; n += [u, 'grad_%s_x' % u, 'grad_%s_y' % u, 'grad_%s_z' % u]
    n += [p['name'] for p in m['params']] + ['x', 'y', 'z', 't']
    return n


def parse(e, loc):
    return sp.sympify(e, locals=loc)


def expand_model(m):
    loc = dict(FUNCS)
    for n in base_names(m):
        loc[n] = sp.Symbol(n, real=True)
    fx = {}
    for f in m['functions']:
        ex = parse(f['expr'], {**loc, **{k: v for k, v in fx.items()}})
        fx[f['name']] = ex
    return loc, fx


def eqs(m, loc, fx):
    out = {}
    d = {**loc, **fx}
    for k, e in m['equations'].items():
        F0 = parse(e['F0'], d)
        F1 = [parse(c, d) for c in e.get('F1', [])]
        out[k] = (F0, F1)
    return out


def check_edits():
    of = {f['name']: f['expr'] for f in OLD['functions']}
    nf = {f['name']: f['expr'] for f in M['functions']}
    changed = sorted(k for k in nf if k in of and nf[k] != of[k])
    added = [k for k in nf if k not in of]
    removed = [k for k in of if k not in nf]
    op = {p['name']: (p.get('value'), p.get('source')) for p in OLD['params']}
    npar = {p['name']: (p.get('value'), p.get('source')) for p in M['params']}
    pch = {k: (op[k], npar[k]) for k in npar if k in op and op[k] != npar[k]}
    eqch = [k for k in M['equations'] if {a: b for a, b in M['equations'][k].items() if a != 'description'}
            != {a: b for a, b in OLD['equations'][k].items() if a != 'description'}]
    fch = [f['name'] for f, g in zip(M['fields'], OLD['fields'])
           if {a: b for a, b in f.items() if a != 'description'} != {a: b for a, b in g.items() if a != 'description'}]
    print('changed functions:', changed, '; added:', added, '; removed:', removed)
    print('changed params:', pch, '; changed equation strings:', eqch, '; changed fields (besides text):', fch)
    print('contract maps identical to S202:', M['to_contract'] == OLD['to_contract'] and M['from_contract'] == OLD['from_contract'],
          '; aux identical (besides text):', [{k: v for k, v in a.items() if k != 'description'} for a in M['aux']] ==
          [{k: v for k, v in a.items() if k != 'description'} for a in OLD['aux']])


def check_s223():
    loc, fx = expand_model(M)
    S, dw = sp.symbols('S_g delta_w', positive=True)
    chi_s223 = (1 + S / dw - sp.sqrt((1 - S / dw) ** 2)) / 2
    mx = 0
    for s in [0, 1e-9, 5e-7, 1e-6, 2e-6, 0.3, 1]:
        a = float(sp.Min(1, s / 1e-6)); b = float(chi_s223.subs({S: s, dw: 1e-6}))
        mx = max(mx, abs(a - b))
    print('max |Min(1,S_g/delta_w) - S223 sqrt form| over samples:', mx)
    # Kphi vs S223 result
    W, ed = loc['W'], loc['epsilon_d']
    Pn = fx['P_n']; chib = fx['chi_b']
    diffs = []
    for c in 'xyz':
        ref = W ** 2 * (1 - chib) * ((1 - ed) * loc['grad_pore_mask_' + c] * Pn + ed * loc['grad_phi_' + c])
        diffs.append(sp.simplify(fx['Kphi_' + c] - ref))
    print('Kphi - S223 result:', diffs)
    # prefactor values
    pm = loc['pore_mask']; dwv = {loc['delta_w']: 1e-6}
    pref = {s: float((1 - chib).subs(dwv).subs(pm, s)) for s in [1, 0.4, 1e-6, 5e-7, 0]}
    print('prefactor 1 - chi_b (delta_w = 1e-6) at pore_mask', pref)
    # in the band the phi flux changes by exactly -W^2 (S_g - chi_b)... only through (chi_b - S_g) times the extension
    lO, fO = expand_model(OLD)
    d = sp.simplify(fx['Kphi_x'] - fO['Kphi_x'].subs({lO[k]: loc[k] for k in lO if k in loc and isinstance(lO[k], sp.Symbol)}))
    ext = (1 - ed) * loc['grad_pore_mask_x'] * Pn + ed * loc['grad_phi_x']
    print('Kphi_x(S229) - Kphi_x(S202) - W^2 (S_g - chi_b) ext =', sp.simplify(d - W ** 2 * (fx['S_g'] - chib) * ext))


def check_diag():
    loc, fx = expand_model(M)
    g2 = sum(loc['grad_phi_' + c] ** 2 for c in 'xyz')
    S = fx['S_g']; a_s = fx['a_s']
    ref = {
        'g_w': (1 - loc['phi']) * sp.sqrt(sum(loc['grad_pore_mask_' + c] ** 2 for c in 'xyz')),
        'R_lim': fx['w_b'] * fx['tau_phi'] * fx['G_lim'],
        'lam_t': S * a_s + loc['eps_c'] * (1 - S),
        'lam_n': S * (a_s + (1 - a_s) * g2 / (g2 + loc['delta_a'] ** 2 / loc['W'] ** 2)) + loc['eps_c'] * (1 - S),
        'Theta_w': loc['rho_v'] * loc['T_K'],
    }
    print({k: sp.simplify(fx[k] - v) for k, v in ref.items()})
    print('tau_phi - tau_S041/Q_s (S225):', sp.simplify(fx['tau_phi'] - fx['tau_S041'] / fx['Q_s']))
    # no residual uses a diagnostic
    E = eqs(M, loc, fx)
    used = {}
    for k, (F0, F1) in E.items():
        allsyms = F0.free_symbols.union(*[c.free_symbols for c in F1]) if F1 else F0.free_symbols
        used[k] = sorted(str(s) for s in allsyms if str(s) in DIAG)
    txt = json.dumps(M['equations'])
    raw = [d for d in DIAG if re.search(r'\b%s\b' % d, txt)]
    print('diagnostic names in equation strings:', raw, '; in expanded residuals:', used)
    other = [f['name'] for f in M['functions'] if f['name'] not in DIAG and any(re.search(r'\b%s\b' % d, f['expr']) for d in DIAG)]
    print('non-diagnostic functions using a diagnostic:', other)


def numeric_env(loc, pm, gpm, rng):
    vals = {}
    for p in M['params']:
        if 'value' in p: vals[p['name']] = p['value']
    vals.update({'temp0': rng.uniform(-80, 0), 'alpha_c': 10 ** rng.uniform(-4, 0), 'theta': rng.uniform(0.35, 2.79), 'W': 1.5e-7})
    T0 = vals['temp0'] + 273.15
    phi = rng.uniform(0.2, 0.8)
    vals.update({'phi': phi, 'q_c': phi * pm, 'rho_v': 1e-4 * rng.uniform(0.5, 2), 'T_K': T0 + rng.uniform(-0.05, 0.05),
                 'pore_mask': pm, 'x': 0, 'y': 0, 'z': 0, 't': 0})
    for u in ['phi', 'q_c', 'rho_v', 'T_K']:
        vals[u + '_t'] = rng.uniform(-1, 1) * 1e-3 * (vals[u] if u != 'T_K' else 1)
        for c in 'xyz':
            vals['grad_%s_%s' % (u, c)] = rng.uniform(-1, 1) * (1e6 if u == 'phi' else (1e-3 if u == 'rho_v' else 1e3))
    for c in 'xyz':
        vals['grad_pore_mask_' + c] = gpm[c]
    return {loc[k]: v for k, v in vals.items() if k in loc}


def check_identity():
    """Away from grains (pore_mask = 1, zero gradient), q_c = phi: every F0, F1 equals S202. In the band, only phi F1 differs."""
    rng = random.Random(1)
    lN, fN = expand_model(M); lO, fO = expand_model(OLD)
    EN = eqs(M, lN, fN); EO = eqs(OLD, lO, fO)
    def rel(a, b):
        return abs(a - b) / max(abs(a), abs(b), 1e-300)
    res = {}
    for case, pm, gpm in [('pore', 1.0, {'x': 0, 'y': 0, 'z': 0}), ('band', 0.4, {'x': 4e6, 'y': -2e6, 'z': 0}),
                          ('core', 0.0, {'x': 0, 'y': 0, 'z': 0})]:
        mx = {}
        for _ in range(20):
            env = numeric_env(lN, pm, gpm, rng)
            envO = {lO[str(k)]: v for k, v in env.items()}
            for k in EN:
                F0n = float(EN[k][0].subs(env)); F0o = float(EO[k][0].subs(envO))
                mx[(k, 'F0')] = max(mx.get((k, 'F0'), 0), rel(F0n, F0o))
                for i, (a, b) in enumerate(zip(EN[k][1], EO[k][1])):
                    mx[(k, 'F1')] = max(mx.get((k, 'F1'), 0), rel(float(a.subs(env)), float(b.subs(envO))))
        res[case] = {'%s %s' % kk: '%.1e' % v for kk, v in mx.items()}
    for c, v in res.items():
        print(c, v)


# ---------------- units -----------------
def check_units():
    import pint
    ureg = pint.UnitRegistry()
    U = {}
    for f in M['fields']:
        u = ureg.parse_units(f['units']); n = f['name']
        U[n] = u; U[n + '_t'] = u / ureg.s
        for c in 'xyz': U['grad_%s_%s' % (n, c)] = u / ureg.m
    for a in M['aux']:
        u = ureg.parse_units(a['units']); n = a['name']; U[n] = u
        for c in 'xyz': U['grad_%s_%s' % (n, c)] = u / ureg.m
    for p in M['params']: U[p['name']] = ureg.parse_units(p['units'])
    errs = []
    one = ureg.dimensionless

    def same(a, b):
        return (1 * a).dimensionality == (1 * b).dimensionality

    def ev(e, where):
        if e.is_Number:
            return ('num', e)
        if e.is_Symbol:
            if str(e) == 'pi': return one
            return U[str(e)]
        if e is sp.pi:
            return one
        args = [ev(a, where) for a in e.args]
        def un(x): return one if isinstance(x, tuple) else x
        if e.is_Add:
            dims = [a for a in args if not isinstance(a, tuple)]
            nums = [a for a in args if isinstance(a, tuple) and a[1] != 0]
            ref = dims[0] if dims else one
            for d in dims[1:]:
                if not same(d, ref): errs.append((where, str(e)[:80], str(d), str(ref)))
            if nums and not same(ref, one): errs.append((where, 'number added to ' + str(ref), str(e)[:60], ''))
            return ref
        if e.is_Mul:
            r = one
            for a in args: r = r * un(a)
            return r
        if e.is_Pow:
            b, x = args
            if not isinstance(x, tuple) and not (same(x, one) and same(un(b), one)):
                errs.append((where, 'symbolic exponent on a dimensional base or dimensional exponent', str(e)[:60], ''))
            return un(b) ** float(e.args[1]) if e.args[1].is_Number else un(b)
        if isinstance(e, (sp.Min, sp.Max)):
            dims = [a for a in args if not isinstance(a, tuple)]
            nums = [a for a in args if isinstance(a, tuple) and a[1] != 0]
            ref = dims[0] if dims else one
            for d in dims[1:]:
                if not same(d, ref): errs.append((where, 'Min/Max ' + str(e)[:60], str(d), str(ref)))
            if nums and not same(ref, one): errs.append((where, 'Min/Max number vs ' + str(ref), str(e)[:60], ''))
            return ref
        if isinstance(e, sp.Abs):
            return un(args[0])
        if isinstance(e, (sp.exp, sp.log, sp.sin, sp.cos, sp.tanh, sp.sinh, sp.cosh)):
            if not same(un(args[0]), one): errs.append((where, 'non-dimensionless argument', str(e)[:60], str(args[0])))
            return one
        raise ValueError(type(e))

    loc = dict(FUNCS)
    for n in base_names(M): loc[n] = sp.Symbol(n)
    for f in M['functions']:
        ex = sp.sympify(f['expr'], locals=loc)
        u = ev(ex, f['name']); u = one if isinstance(u, tuple) else u
        U[f['name']] = ureg.parse_units(f['units'])
        if not same(u, U[f['name']]): errs.append((f['name'], 'declared', f['units'], str(u)))
        loc[f['name']] = sp.Symbol(f['name'])
    out = {}
    for k, e in M['equations'].items():
        u0 = ev(sp.sympify(e['F0'], locals=loc), k + ' F0'); u0 = one if isinstance(u0, tuple) else u0
        for i, c in enumerate(e.get('F1', [])):
            u1 = ev(sp.sympify(c, locals=loc), k + ' F1'); u1 = one if isinstance(u1, tuple) else u1
            if not same(u1 / ureg.m, u0): errs.append((k, 'F1/m vs F0', str(u1), str(u0)))
        out[k] = str((1 * u0).to_base_units().units)
    print('unit errors:', errs)
    print('F0 units:', out)
    print('diagnostic units:', {d: str(U[d]) for d in DIAG})


# ---------------- names, sources, numbers -----------------
def walk_nums(obj, path=''):
    if isinstance(obj, dict):
        for k, v in obj.items(): yield from walk_nums(v, path + '.' + k)
    elif isinstance(obj, list):
        for i, v in enumerate(obj): yield from walk_nums(v, path + '[%d]' % i)
    elif isinstance(obj, (int, float)) and not isinstance(obj, bool):
        yield path, obj


def check_names():
    pat_dec = re.compile(r'(?<![A-Za-z_\d.])\d+\.\d+([eE][-+]?\d+)?|(?<![A-Za-z_\d.])\d+[eE][-+]?\d+')
    pat_int = re.compile(r'(?<![A-Za-z_\d.])\d+(?![\d.eE])')
    descs = [('model', M['description'])]
    for sec in ['fields', 'aux', 'params', 'functions']:
        for it in M[sec]: descs.append((sec + ':' + it['name'], it.get('description', '')))
    for k, e in M['equations'].items(): descs.append(('equations.' + k, e['description']))
    bad = [(w, m.group(0)) for w, d in descs for m in pat_dec.finditer(d)]
    ints = sorted(set(m.group(0) for w, d in descs for m in pat_int.finditer(d)))
    print('decimal or exponent numbers in descriptions:', bad)
    print('integers appearing in description formulas:', ints)
    print("'1e-5' in equations.rho_v.description:", '1e-5' in M['equations']['rho_v']['description'])
    # expression numbers
    exprs = [f['expr'] for f in M['functions']]
    for e in M['equations'].values(): exprs += [e['F0']] + e.get('F1', [])
    exprs += list(M['to_contract'].values()) + list(M['from_contract'].values())
    for f in M['fields']: exprs += [str(x) for x in f['test_range'] + f.get('bounds', [])]
    for p in M['params']:
        if 'resolution' in p: exprs += [str(x) for x in p['resolution']['bounds']] + [p['resolution']['choice']]
    bare = sorted(set(m.group(0) for e in exprs for m in pat_dec.finditer(e)))
    print('bare non-integer numbers in expressions:', bare)
    # undeclared names
    allowed = set(base_names(M)) | set(FUNCS) | {f['name'] for f in M['functions']} | {'ice_fraction', 'gas_fraction', 'T'}
    und = set()
    for e in exprs:
        for n in re.findall(r'[A-Za-z][A-Za-z0-9_]*', e):
            if n not in allowed and not re.fullmatch(r'[eE]\d*', n): und.add(n)
    print('undeclared names:', sorted(und))
    # function order
    seen = set(base_names(M)) | set(FUNCS); late = []
    for f in M['functions']:
        for n in re.findall(r'[A-Za-z][A-Za-z0-9_]*', f['expr']):
            if n in {g['name'] for g in M['functions']} and n not in seen: late.append((f['name'], n))
        seen.add(f['name'])
    print('functions used before definition:', late)
    print('one equation per field:', set(M['equations']) == {f['name'] for f in M['fields']},
          '; from_contract for every field:', set(M['from_contract']) == {f['name'] for f in M['fields']})


def num_variants(v):
    s = set([repr(v), str(v), '%g' % v, '%.10g' % v])
    if v != 0:
        e = int(math.floor(math.log10(abs(v)))); mant = v / 10 ** e
        if abs(mant - round(mant)) < 1e-12:
            mi = int(round(mant))
            s |= {'%de-%02d' % (mi, -e) if e < 0 else '', '%de-%d' % (mi, -e) if e < 0 else '',
                  '10^{%d}' % e if mi == 1 else '%d\\times10^{%d}' % (mi, e)}
    return {x for x in s if x}


def check_sources():
    P = json.load(open('inputs/parameters.json'))
    pnums = [v for _, v in walk_nums(P)]
    missing, notfound = [], []
    for p in M['params']:
        if 'value' not in p: continue
        if 'source' in p:
            txt = open('inputs/%s_answer.json' % p['source']).read()
            if not any(x in txt for x in num_variants(p['value'])): notfound.append((p['name'], p['source'], p['value']))
        else:
            if not any(abs(p['value'] - v) <= 1e-12 * max(1, abs(v)) for v in pnums): missing.append(p['name'])
    print('params with source whose number is not found in the cited step:', notfound)
    print('unsourced params not equal to a parameters.json number:', missing)
    ec = [p for p in M['params'] if p['name'] == 'eps_c'][0]
    print('eps_c:', ec['value'], ec['source'], '; delta_a:', [p['value'] for p in M['params'] if p['name'] == 'delta_a'][0])


def check_schema():
    try:
        import jsonschema
        sch = json.load(open('inputs/model_format.schema.json'))
        errs = [e.message for e in jsonschema.Draft202012Validator(sch).iter_errors(M)]
        print('jsonschema errors:', errs)
    except ImportError:
        sch = json.load(open('inputs/model_format.schema.json'))
        errs = [k for k in sch['required'] if k not in M] + [k for k in M if k not in sch['properties']]
        namep = re.compile(sch['$defs']['name']['pattern'])
        for f in M['fields']:
            errs += [('field', f['name'], k) for k in ['name', 'units', 'test_range'] if k not in f]
            errs += [('field key', f['name'], k) for k in f if k not in sch['properties']['fields']['items']['properties']]
        pk = sch['properties']['params']['items']['properties']
        for p in M['params']:
            kinds = [k for k in ['value', 'from', 'condition', 'resolution'] if k in p]
            if len(kinds) != 1: errs.append(('param oneOf', p['name'], kinds))
            errs += [('param key', p['name'], k) for k in p if k not in pk]
            if 'resolution' in p:
                errs += [('resolution', k) for k in ['bounds', 'choice', 'elements_per_length', 'derived_in'] if k not in p['resolution']]
        for f in M['functions']:
            errs += [('function key', f['name'], k) for k in f if k not in ['name', 'units', 'description', 'expr']]
        names = [x['name'] for s in ['fields', 'aux', 'params', 'functions'] for x in M[s]]
        errs += [('bad name', n) for n in names if not namep.fullmatch(n)]
        errs += [('duplicate name', n) for n in set(names) if names.count(n) > 1]
        errs += [('expr too long', len(e)) for e in [f['expr'] for f in M['functions']] if len(e) > 6000]
        errs += [k for k in sch['properties']['to_contract']['required'] if k not in M['to_contract']]
        print('jsonschema not installed; structural check errors:', errs)


def check_contract():
    """to_contract and from_contract finite at pore_mask = 0, and the round trip at pore_mask = 1 (unchanged S202 maps)."""
    loc = dict(FUNCS)
    names = base_names(M) + ['ice_fraction', 'gas_fraction', 'T']
    for n in names: loc[n] = sp.Symbol(n)
    vals = {p['name']: p['value'] for p in M['params'] if 'value' in p}
    rng = random.Random(3); worst = 0; finite = True
    for _ in range(200):
        pm = rng.choice([0.0, 1.0, rng.random()])
        q = rng.uniform(0.1, 0.2); ph = rng.uniform(0.2, 0.8)
        env = {**vals, 'pore_mask': pm, 'q_c': q, 'phi': ph, 'rho_v': 1e-4, 'T_K': 250.0}
        out = {k: float(sp.sympify(e, locals=loc).subs({loc[a]: b for a, b in env.items() if a in loc})) for k, e in M['to_contract'].items()}
        env2 = {**vals, 'pore_mask': pm, 'ice_fraction': out['ice_fraction'], 'gas_fraction': out['gas_fraction'], 'T': out['T'], 'rho_v': out['rho_v']}
        back = {k: float(sp.sympify(e, locals=loc).subs({loc[a]: b for a, b in env2.items() if a in loc})) for k, e in M['from_contract'].items()}
        finite &= all(math.isfinite(v) for v in list(out.values()) + list(back.values()))
        if pm == 1.0:
            worst = max(worst, abs(back['phi'] - ph), abs(back['q_c'] - q), abs(back['T_K'] - 250), abs(back['rho_v'] - 1e-4))
    print('all maps finite (incl. pore_mask = 0):', finite, '; max round-trip error at pore_mask = 1:', '%.1e' % worst)


if __name__ == '__main__':
    for fn in [check_edits, check_s223, check_diag, check_identity, check_units, check_names, check_sources, check_schema, check_contract]:
        print('==', fn.__name__); fn()
