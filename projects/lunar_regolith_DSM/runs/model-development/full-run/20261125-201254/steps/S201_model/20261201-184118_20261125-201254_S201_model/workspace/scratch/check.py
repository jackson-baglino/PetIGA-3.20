import json, re, random
import sympy as sp

M = json.load(open('model.json'))
OLD = json.load(open('inputs/S180_model.json'))
FUN = {'exp': sp.exp, 'log': sp.log, 'sqrt': sp.sqrt, 'tanh': sp.tanh, 'sinh': sp.sinh, 'cosh': sp.cosh,
       'sin': sp.sin, 'cos': sp.cos, 'Abs': sp.Abs, 'Max': sp.Max, 'Min': sp.Min, 'pi': sp.pi}


def base_names(m):
    n = set()
    for f in m['fields']:
        u = f['name']
        n |= {u, u + '_t', 'grad_%s_x' % u, 'grad_%s_y' % u, 'grad_%s_z' % u}
    for a in m['aux']:
        u = a['name']
        n |= {u, 'grad_%s_x' % u, 'grad_%s_y' % u, 'grad_%s_z' % u}
    n |= {p['name'] for p in m['params']}
    n |= {'x', 'y', 'z', 't'}
    return n


def parse(s, loc):
    return sp.sympify(s, locals={**FUN, **loc})


def expand(m, subs_fields=None):
    """Return dict name->sympy expr of every function, fully expanded in base symbols."""
    syms = {n: sp.Symbol(n) for n in base_names(m)}
    out = {}
    for f in m['functions']:
        e = parse(f['expr'], {**syms, **{k: sp.Symbol('FN_' + k) for k in out}})
        e = e.subs({sp.Symbol('FN_' + k): v for k, v in out.items()})
        out[f['name']] = e
    return syms, out


def eq_expr(m, s):
    syms, fn = expand(m)
    e = parse(s, {**syms, **{k: sp.Symbol('FN_' + k) for k in fn}})
    return e.subs({sp.Symbol('FN_' + k): v for k, v in fn.items()})


def check_names():
    """every name used in an expression is declared before use"""
    known = base_names(M)
    bad = []
    tok = re.compile(r'[A-Za-z_][A-Za-z0-9_]*')
    for f in M['functions']:
        for w in tok.findall(f['expr']):
            if w not in known and w not in FUN:
                bad.append((f['name'], w))
        known.add(f['name'])
    exprs = []
    for k, e in M['equations'].items():
        exprs.append(e['F0']); exprs += e.get('F1', [])
    for w in tok.findall(' '.join(exprs)):
        if w not in known and w not in FUN:
            bad.append(('eq', w))
    tc_known = {f['name'] for f in M['fields']} | {a['name'] for a in M['aux']} | {p['name'] for p in M['params']}
    for k, e in M['to_contract'].items():
        for w in tok.findall(e):
            if w not in tc_known and w not in FUN:
                bad.append(('to_contract', w))
    fc_known = {'ice_fraction', 'gas_fraction', 'T', 'rho_v'} | {a['name'] for a in M['aux']} | {p['name'] for p in M['params']}
    for k, e in M['from_contract'].items():
        for w in tok.findall(e):
            if w not in fc_known and w not in FUN:
                bad.append(('from_contract', w))
    eqk = set(M['equations']); fk = [f['name'] for f in M['fields']]
    print('undeclared:', bad, '; equations == fields:', eqk == set(fk), '; from_contract keys == fields:',
          set(M['from_contract']) == set(fk), '; time derivatives in F1:',
          [c for e in M['equations'].values() for c in e.get('F1', []) if re.search(r'_t\b', c)])


def check_schema():
    try:
        import jsonschema
    except ImportError:
        print('jsonschema not installed'); return
    s = json.load(open('inputs/model_format.schema.json'))
    jsonschema.validate(M, s)
    print('schema: valid')


def check_s2_qc_equation():
    syms, fn = expand(M)
    F0 = eq_expr(M, M['equations']['q_c']['F0'])
    q = syms['q_c']
    print('R_q =', F0, '; dR/dq_c =', sp.diff(F0, q), '; dR/dq_c_t =', sp.diff(F0, syms['q_c_t']),
          '; F1:', M['equations']['q_c'].get('F1', 'none'))


def check_s5_rates():
    """dm_dt, de_dt equal the exact time derivatives of m_t, e_t (S200 S5)"""
    syms, fn = expand(M)
    tt = sp.Symbol('tt')
    q, ph, rv, TK = [sp.Function(n)(tt) for n in ('q', 'ph', 'rv', 'TK')]
    rep = {syms['q_c']: q, syms['phi']: ph, syms['rho_v']: rv, syms['T_K']: TK}
    A_v = fn['A_v'].subs(rep)
    C_v = fn['C_v'].subs(rep)
    m_t = syms['rho_i'] * q + rv * A_v
    e_t = C_v * (TK - fn['T_0']) + syms['L_sub'] * rv * A_v
    back = {sp.Derivative(q, tt): syms['q_c_t'], sp.Derivative(ph, tt): syms['phi_t'],
            sp.Derivative(rv, tt): syms['rho_v_t'], sp.Derivative(TK, tt): syms['T_K_t']}
    inv = {v: k for k, v in rep.items()}
    dm = sp.diff(m_t, tt).subs(back).subs(inv)
    de = sp.diff(e_t, tt).subs(back).subs(inv)
    # differentiate through Min/Max numerically: compare at random points on each branch of v_c
    rnd = random.Random(1)
    worst = [0, 0]
    for k in range(300):
        vals = {s: rnd.uniform(0.1, 2) for s in syms.values()}
        vals[syms['pore_mask']] = rnd.uniform(-0.2, 1.2)
        da = 1e-5
        vals[syms['delta_a']] = da
        vals[syms['phi']] = rnd.choice([rnd.uniform(0, 1), 1 + da / 4 + rnd.uniform(0, da / 2), 1 + rnd.uniform(da, 3 * da)])
        for d, F0 in ((dm, fn['dm_dt']), (de, fn['de_dt'])):
            a = complex(sp.N(d.doit().subs(vals))).real
            b = float(F0.subs(vals))
            worst[d is de] = max(worst[d is de], abs(a - b) / (abs(b) + 1e-30))
    # symbolic on the physical branch (B_c = 0)
    br = {sp.Symbol('delta_a'): sp.Rational(1, 100000)}
    print('max rel |d m_t/dt - dm_dt| over 300 random points (3 branches):', '%.1e' % worst[0],
          '; |d e_t/dt - de_dt|:', '%.1e' % worst[1])


def check_s4_vs_S180():
    """with q_c = S_g phi: A_v, C_v, k_v, dm_dt, de_dt equal S180's minus exactly the removed grain storage eps_c (1-S_g)"""
    syms, fn = expand(M)
    so, fo = expand(OLD)
    SG = fn['S_g']
    sub = {syms['q_c']: SG * syms['phi'], syms['q_c_t']: SG * syms['phi_t']}
    eps = so['eps_c']
    rnd = random.Random(2)
    res = {}
    for n, extra in (('A_v', -eps * (1 - SG)), ('C_v', 0), ('k_v', 0),
                     ('dm_dt', -eps * (1 - SG) * syms['rho_v_t']),
                     ('de_dt', -so['L_sub'] * eps * (1 - SG) * syms['rho_v_t'])):
        w = 0
        for k in range(200):
            vals = {s: rnd.uniform(0.1, 2) for s in syms.values()}
            vals[syms['pore_mask']] = rnd.uniform(-0.2, 1.2)
            vals[syms['delta_a']] = 1e-5
            vals[syms['eps_c']] = 1e-4
            vals[syms['phi']] = rnd.choice([rnd.uniform(0, 1), 1 + rnd.uniform(0, 3e-5)])
            a = float(fn[n].subs(sub).subs(vals))
            b = float((fo[n] + extra).subs(vals))
            w = max(w, abs(a - b) / (abs(b) + 1e-30))
        res[n] = '%.1e' % w
    print('max rel diff new(q_c=S_g phi) - [S180 - removed grain storage]:', res)


def check_away_from_grains():
    """at pore_mask = 1, grad pore_mask = 0, q_c = phi: every F0, F1 equals S180's"""
    syms, fn = expand(M)
    sub = {syms['pore_mask']: 1, syms['grad_pore_mask_x']: 0, syms['grad_pore_mask_y']: 0,
           syms['grad_pore_mask_z']: 0}
    subq = {syms['q_c']: syms['phi'], syms['q_c_t']: syms['phi_t']}
    out = {}
    rnd = random.Random(3)
    for k in ('phi', 'rho_v', 'T_K'):
        en, eo = M['equations'][k], OLD['equations'][k]
        pairs = [(en['F0'], eo['F0'])] + list(zip(en['F1'], eo['F1']))
        w = 0
        for a_s, b_s in pairs:
            a = eq_expr(M, a_s).subs(sub).subs(subq)
            b = eq_expr(OLD, b_s).subs(sub)
            for i in range(40):
                vals = {s: rnd.uniform(0.1, 2) for s in syms.values()}
                vals[syms['phi']] = rnd.uniform(0, 1)
                vals[syms['delta_a']] = 1e-5; vals[syms['delta_w']] = 1e-6; vals[syms['s_cap']] = 0.5
                vals[syms['delta_s']] = 5e-3
                av, bv = float(a.subs(vals)), float(b.subs(vals))
                w = max(w, abs(av - bv) / (abs(bv) + 1e-30))
        out[k] = '%.1e' % w
    print('max rel diff to S180 at S_g = 1, q_c = phi:', out, '; q_c residual there:',
          eq_expr(M, M['equations']['q_c']['F0']).subs(sub))


def check_wb():
    syms, fn = expand(M)
    wb = fn['w_b']; wo = expand(OLD)[1]['w_wt']
    pm = syms['pore_mask']; dw = syms['delta_w']
    vals = [(-0.1), 0, 0.5, 1 - 1e-6, 1 - 5e-7, 1, 1.1]
    print('w_b at pore_mask', vals, ':', [float(wb.subs({pm: v, dw: 1e-6})) for v in vals],
          '; max(w_b - w_wt):', max(float((wb - wo).subs({pm: v / 1000, dw: 1e-6})) for v in range(-100, 1101)))


def check_contract():
    syms, fn = expand(M)
    ice, gas, T, rv = sp.symbols('ice_fraction gas_fraction T rho_v')
    loc = {**{p['name']: sp.Symbol(p['name']) for p in M['params']}, 'pore_mask': syms['pore_mask'],
           'ice_fraction': ice, 'gas_fraction': gas, 'T': T, 'rho_v': rv}
    q = parse(M['from_contract']['q_c'], loc)
    to_i = parse(M['to_contract']['ice_fraction'], {'q_c': q})
    to_g = parse(M['to_contract']['gas_fraction'], {'q_c': q, 'pore_mask': syms['pore_mask']})
    rows = []
    for pmv, iv in ((1, 0.3), (1, 1), (0, 0), (0.5, 0.5), (1, 1.2), (1, -0.1)):
        s = {syms['pore_mask']: pmv, ice: iv}
        rows.append((pmv, iv, float(to_i.subs(s)), float(to_g.subs(s))))
    fin = [float(parse(M['from_contract'][k], loc).subs({syms['pore_mask']: 0, ice: 0, gas: 0, T: -20, rv: 1e-4,
                                                       sp.Symbol('delta_w'): 1e-6, sp.Symbol('T_off'): 273.15}))
           for k in M['from_contract']]
    print('(pore_mask, ice in) -> (ice out, gas out):', rows, '; from_contract at a grain point:', fin)


# ---------------- units with pint
def check_units():
    import pint
    U = pint.UnitRegistry()
    syms, _ = expand(M)
    q = {}
    for f in M['fields']:
        u = U.Quantity(1, f['units'])
        q[f['name']] = u; q[f['name'] + '_t'] = u / U.s
        for c in 'xyz':
            q['grad_%s_%s' % (f['name'], c)] = u / U.m
    for a in M['aux']:
        u = U.Quantity(1, a['units']); q[a['name']] = u
        for c in 'xyz':
            q['grad_%s_%s' % (a['name'], c)] = u / U.m
    for p in M['params']:
        q[p['name']] = U.Quantity(1, p['units'])
    q['T_off'] = U.Quantity(1, 'K')

    def dim(e):
        if e.is_Number or e in (sp.pi,):
            return U.Quantity(1, '')
        if e.is_Symbol:
            return q[e.name]
        if e.is_Add:
            ds = [dim(a) for a in e.args]
            for d in ds[1:]:
                if d.dimensionality != ds[0].dimensionality:
                    raise ValueError('Add mismatch %s: %s vs %s' % (e, ds[0].units, d.units))
            return ds[0]
        if e.is_Mul:
            r = U.Quantity(1, '')
            for a in e.args:
                r = r * dim(a)
            return r
        if e.is_Pow:
            b, x = e.args
            if x.is_Number:
                return dim(b) ** float(x)
            if not dim(b).dimensionless or not dim(x).dimensionless:
                raise ValueError('symbolic power of dimensional base %s' % e)
            return U.Quantity(1, '')
        if isinstance(e, (sp.Max, sp.Min)):
            ds = [dim(a) for a in e.args]
            nz = [d for d, a in zip(ds, e.args) if not (a.is_Number and a == 0)]
            for d in nz[1:]:
                if d.dimensionality != nz[0].dimensionality:
                    raise ValueError('Max/Min mismatch %s' % e)
            return nz[0]
        if isinstance(e, sp.Abs):
            return dim(e.args[0])
        if isinstance(e, (sp.exp, sp.log, sp.sin, sp.cos, sp.tanh)):
            d = dim(e.args[0])
            if not d.dimensionless:
                raise ValueError('transcendental of dimensional arg %s (%s)' % (e, d.units))
            return U.Quantity(1, '')
        raise ValueError('unknown node %s' % type(e))

    bad = []
    for f in M['functions']:
        e = parse(f['expr'], {k: sp.Symbol(k) for k in q})
        try:
            d = dim(e)
            if d.dimensionality != U.Quantity(1, f['units']).dimensionality:
                bad.append((f['name'], str(d.units), f['units']))
        except Exception as ex:
            bad.append((f['name'], str(ex)))
        q[f['name']] = U.Quantity(1, f['units'])
    rep = {}
    for k, e in M['equations'].items():
        d0 = dim(parse(e['F0'], {n: sp.Symbol(n) for n in q}))
        d1 = [dim(parse(c, {n: sp.Symbol(n) for n in q})) / U.m for c in e.get('F1', [])]
        ok = all(d.dimensionality == d0.dimensionality for d in d1)
        rep[k] = (str(d0.to_base_units().units), ok)
    print('function unit mismatches:', bad, '; equation F0 units and F0 ~ div F1:', rep)


if __name__ == '__main__':
    for f in (check_schema, check_names, check_units, check_s2_qc_equation, check_wb, check_s4_vs_S180,
              check_s5_rates, check_away_from_grains, check_contract):
        print('==', f.__name__)
        f()
