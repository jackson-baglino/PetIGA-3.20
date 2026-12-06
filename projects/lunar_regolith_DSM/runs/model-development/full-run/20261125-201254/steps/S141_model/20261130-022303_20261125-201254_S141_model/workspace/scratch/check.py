"""Self-contained checks of model.json (S141). Run: python scratch/check.py"""
import json, re, glob, math, random, time
import sympy as sp

M = json.load(open('model.json'))
OLD = json.load(open('inputs/S123_model.json'))
FUNCS_ALLOWED = {'exp', 'log', 'sqrt', 'tanh', 'sinh', 'cosh', 'sin', 'cos', 'Abs', 'Max', 'Min', 'pi'}
SPLOC = {'Min': sp.Min, 'Max': sp.Max, 'Abs': sp.Abs, 'sqrt': sp.sqrt, 'exp': sp.exp, 'log': sp.log,
         'cos': sp.cos, 'sin': sp.sin, 'tanh': sp.tanh, 'sinh': sp.sinh, 'cosh': sp.cosh, 'pi': sp.pi}


def tokens(expr):
    return set(re.findall(r'[A-Za-z_][A-Za-z0-9_]*', expr))


def base_names(model):
    names = {'x', 'y', 'z', 't'}
    for f in model['fields']:
        n = f['name']
        names |= {n, n + '_t', 'grad_%s_x' % n, 'grad_%s_y' % n, 'grad_%s_z' % n}
    for a in model['aux']:
        n = a['name']
        names |= {n, 'grad_%s_x' % n, 'grad_%s_y' % n, 'grad_%s_z' % n}
    names |= {p['name'] for p in model['params']}
    return names


def sym(name):
    return sp.Symbol(name, real=True)


def expanded(model, subs_extra=None):
    """dict name -> sympy expression of every function, with earlier functions substituted."""
    loc = dict(SPLOC)
    for n in base_names(model):
        loc[n] = sym(n)
    out = {}
    for f in model['functions']:
        e = sp.sympify(f['expr'], locals=loc)
        e = e.xreplace(out)
        if subs_extra:
            e = e.xreplace(subs_extra)
        out[sym(f['name'])] = e
    return out, loc


def eq_parts(model, fexp, loc):
    res = {}
    for k, e in model['equations'].items():
        F0 = sp.sympify(e['F0'], locals=loc).xreplace(fexp)
        F1 = [sp.sympify(c, locals=loc).xreplace(fexp) for c in e['F1']]
        res[k] = (F0, F1)
    return res


def same(a, b, pts):
    """exact if the difference cancels; otherwise max relative numeric difference over random points."""
    d = a - b
    if d == 0:
        return 0.0
    syms = sorted(d.free_symbols | a.free_symbols, key=str)
    worst = 0.0
    fa = sp.lambdify(syms, a, 'mpmath')
    fb = sp.lambdify(syms, b, 'mpmath')
    for p in pts:
        va = fa(*[p[str(s)] for s in syms]); vb = fb(*[p[str(s)] for s in syms])
        scale = max(abs(va), abs(vb), 1e-300)
        worst = max(worst, float(abs(va - vb) / scale))
    return worst


def param_values(model, temp0=-40.0, alpha=1e-2, theta=1.2):
    v = {}
    for p in model['params']:
        if 'value' in p:
            v[p['name']] = p['value']
    v['temp0'] = temp0; v['alpha_c'] = alpha; v['theta'] = theta
    for p in model['params']:
        if 'resolution' in p:
            v[p['name']] = eval(p['resolution']['choice'], {}, dict(v))
    return v


def random_points(n, seed, model, pore=None):
    rnd = random.Random(seed)
    pts = []
    for i in range(n):
        v = param_values(model, temp0=rnd.uniform(-80, 0), alpha=10 ** rnd.uniform(-4, 0), theta=rnd.uniform(0.35, 2.79))
        T0 = v['temp0'] + v['T_off']
        TK = T0 * (1 + rnd.uniform(-2e-4, 2e-4))
        Pvs = v['P_1'] * math.exp(v['k_p0'] / TK + v['k_p1'] + v['k_p2'] * TK + v['k_p3'] * TK ** 2 + v['k_p4'] * TK ** 3 + v['k_p5'] * math.log(TK / v['T_1']))
        rvs = v['m_w'] * Pvs / (v['k_B'] * TK)
        v.update({'phi': rnd.uniform(0, 1), 'rho_v': rvs * (1 + rnd.uniform(-5e-3, 5e-3)), 'T_K': TK,
                  'pore_mask': rnd.uniform(0, 1) if pore is None else pore,
                  'phi_t': rnd.uniform(-1, 1) * 1e-3, 'rho_v_t': rnd.uniform(-1, 1) * 1e-9, 'T_K_t': rnd.uniform(-1, 1) * 1e-3,
                  'psi_s': 1.0, 'psi_s_t': 0.0, 'x': 0, 'y': 0, 'z': 0, 't': 0})
        for f, s in [('phi', 1e6), ('rho_v', 1e3 * rvs), ('T_K', 1e3), ('pore_mask', 1e6), ('psi_s', 0.0)]:
            for c in 'xyz':
                v['grad_%s_%s' % (f, c)] = rnd.uniform(-1, 1) * s
        if pore is not None:
            for c in 'xyz':
                v['grad_pore_mask_' + c] = 0.0
        pts.append(v)
    return pts


# ---------------------------------------------------------------- checks
def check_names():
    t = time.time()
    allowed = base_names(M) | FUNCS_ALLOWED
    undeclared = set(); decimals = set()
    exprs = []
    for f in M['functions']:
        exprs.append(f['expr']); allowed_now = allowed
        undeclared |= tokens(f['expr']) - allowed
        allowed = allowed | {f['name']}
    for e in M['equations'].values():
        exprs += [e['F0']] + e['F1']
        undeclared |= set().union(*[tokens(s) for s in [e['F0']] + e['F1']]) - allowed
    contract_in = base_names(M) - {n for n in base_names(M) if n.endswith('_t') or n.startswith('grad_')} | FUNCS_ALLOWED
    for s in M['to_contract'].values():
        undeclared |= tokens(s) - contract_in
    back_in = (contract_in - {f['name'] for f in M['fields']}) | {'ice_fraction', 'gas_fraction', 'T', 'rho_v'}
    for s in M['from_contract'].values():
        undeclared |= tokens(s) - back_in
    for p in M['params']:
        if 'resolution' in p:
            for s in p['resolution']['bounds'] + [p['resolution']['choice']]:
                if isinstance(s, str):
                    undeclared |= tokens(s) - (base_names(M) | FUNCS_ALLOWED)
    allstr = exprs + list(M['to_contract'].values()) + list(M['from_contract'].values())
    for s in allstr:
        for num in re.findall(r'(?<![A-Za-z_0-9.])\d+\.\d*(?:e-?\d+)?|(?<![A-Za-z_0-9.])\d+e-?\d+', s):
            decimals.add(num)
    bare = sorted({n for s in allstr for n in re.findall(r'(?<![A-Za-z_0-9.])\d+(?![.\deA-Za-z_])', s)}, key=int)
    fnames = [f['name'] for f in M['functions']]
    print('NAMES: undeclared', sorted(undeclared), '; decimal numbers', sorted(decimals), '; bare integers', bare,
          '; duplicate functions', sorted({n for n in fnames if fnames.count(n) > 1}),
          '; gP_n present:', 'gP_n' in json.dumps(M), '; psi_s present:', 'psi_s' in json.dumps(M),
          '; fields', [f['name'] for f in M['fields']], '; equations', list(M['equations']),
          '; (%.1f s)' % (time.time() - t))


def check_unreferenced():
    used = set()
    blobs = [f['expr'] for f in M['functions']] + [s for e in M['equations'].values() for s in [e['F0']] + e['F1']]
    blobs += list(M['to_contract'].values()) + list(M['from_contract'].values())
    for p in M['params']:
        if 'resolution' in p:
            blobs += [str(b) for b in p['resolution']['bounds']] + [str(p['resolution']['choice'])]
    for f in M['fields']:
        blobs += [str(b) for b in f.get('bounds', [])] + [str(b) for b in f['test_range']]
    for b in blobs:
        used |= tokens(b)
    unref_p = [p['name'] for p in M['params'] if p['name'] not in used]
    unref_f = [f['name'] for f in M['functions'] if f['name'] not in used]
    print('UNREFERENCED: params', unref_p, '; functions (diagnostic only)', unref_f)


def check_resolution_named():
    res = {p['name'] for p in M['params'] if 'resolution' in p}
    dep = {}
    for f in M['functions']:
        tk = tokens(f['expr'])
        dep[f['name']] = bool(tk & res) or any(dep.get(n, False) for n in tk)
    named = {}
    for fn in sorted(glob.glob('inputs/S*_answer.json')):
        d = json.load(open(fn))
        sid = re.search(r'(S\d+)_answer', fn).group(1)
        for s in d.get('symbols', []):
            named.setdefault(s['name'], []).append(sid)
    rows = []; missing = []
    for f in M['functions']:
        if dep[f['name']]:
            src = named.get(f['name'], [])
            rows.append('%s<-%s' % (f['name'], ','.join(src)))
            if not src:
                missing.append(f['name'])
    print('RESOLUTION: lengths', sorted(res), '; functions depending on them:', ' ; '.join(rows))
    print('RESOLUTION: missing a naming input derivation:', missing, '; gP_n named in any input:', 'gP_n' in named)


def _s139_parts():
    d = json.load(open('inputs/S139_answer.json'))
    s = d['result_expr']
    s = s.replace('D_v(T_K(x, y, z, t))', 'D_v')
    s = s.replace('(x, y, z, t)', '').replace('(x, y, z)', '')
    s = re.sub(r'Derivative\(([A-Za-z_][A-Za-z0-9_]*), ([xyz])\)', r'grad_\1_\2', s)
    s = re.sub(r'Derivative\(([A-Za-z_][A-Za-z0-9_]*), t\)', r'\1_t', s)
    body = s.strip()[1:-1]
    parts, depth, cur = [], 0, ''
    for ch in body:
        if ch == '(':
            depth += 1
        elif ch == ')':
            depth -= 1
        if ch == ',' and depth == 0:
            parts.append(cur.strip()); cur = ''
        else:
            cur += ch
    parts.append(cur.strip())
    return parts


def check_vs_S139():
    t = time.time()
    fexp, loc = expanded(M)
    Dv = sp.Function('Dv')
    loc2 = dict(loc); loc2['Derivative'] = Dv; loc2['I_c'] = sym('ice_fraction')
    for n in ['g_b', 'u_c', 'phi_b', 'R_phi', 'sig_g', 'a_r', 'lam_s', 'kap', 'phi_e', 'dphi_e', 'a_s', 'S_g',
              'w_wt', 'f_ice', 'f_gas', 'm_t', 'C_v', 'e_t', 'k_v', 'G_n', 'J_x', 'J_y', 'J_z', 'dm_dt', 'de_dt',
              'F_wet', 'tau_phi', 'G_lim', 'f_dw', 'g_tl', 'U_s', 'lam_c', 'D_v', 'T_0', 'C_g']:
        loc2[n] = sym(n)
    defs, eqs = {}, []
    for p in _s139_parts():
        if ', 0)' in p and p.split('(')[0] in ('phi', 'rho_v', 'T_K'):
            continue
        e = sp.sympify(p, locals=loc2)
        if e.atoms(Dv):
            eqs.append(e)
        else:
            name = re.match(r'([A-Za-z_][A-Za-z0-9_]*)', p).group(1)
            if sym(name) not in defs:
                defs[sym(name)] = sym(name) - e
    # S139 leaves the S107 laws (tau_phi, G_lim, ...) as names: take them from the model
    keepS107 = {k: v for k, v in fexp.items() if str(k) in ('tau_phi', 'G_lim', 'f_dw', 'g_tl', 'U_s', 'lam_c', 'D_v', 'T_0', 'C_g')}
    full = {}
    for k, v in defs.items():
        e = v
        for _ in range(12):
            e2 = e.xreplace(full).xreplace(keepS107).xreplace(defs)
            if e2 == e:
                break
            e = e2
        full[k] = e
    pts = random_points(20, 1, M)
    for p in pts:
        p['ice_fraction'] = random.Random(int(p['phi'] * 1e9)).uniform(0, 1)
    out = []
    for n in ['S_g', 'w_wt', 'sig_g', 'a_r', 'lam_s', 'kap', 'phi_e', 'dphi_e', 'a_s', 'f_ice', 'f_gas', 'm_t',
              'C_v', 'e_t', 'k_v', 'G_n', 'J_x', 'J_y', 'J_z', 'dm_dt', 'de_dt', 'F_wet']:
        out.append('%s %s' % (n, same(fexp[sym(n)], full[sym(n)], pts)))
    print('S139 DEFS (0 = identical expression trees):', ' ; '.join(out))
    mine = eq_parts(M, fexp, loc)
    xs = [sym('x'), sym('y'), sym('z')]
    res = []
    for e in eqs:
        e = e.xreplace(full).xreplace(keepS107)
        dvs = list(e.atoms(Dv))
        F0 = e.xreplace({d: 0 for d in dvs})
        F1 = [0, 0, 0]
        for d in dvs:
            c = sp.expand(e).coeff(d)
            F1[xs.index(d.args[1])] = -c * d.args[0]
        if F0.has(sym('phi_t')) and F0.has(sym('rho_v_t')) and F0.has(sym('T_K_t')):
            key = 'T_K'
        elif F0.has(sym('rho_v_t')):
            key = 'rho_v'
        else:
            key = 'phi'
        m0, m1 = mine[key]
        d0 = same(m0, F0, pts)
        d1 = max(same(m1[i], F1[i], pts) if F1[i] != 0 or m1[i] != 0 else 0.0 for i in range(3))
        res.append('%s F0 %s F1 %s' % (key, d0, d1))
    print('S139 EQUATIONS (F0, F1 differences):', ' ; '.join(res))
    # contract maps
    fwd_ice = sp.sympify(M['to_contract']['ice_fraction'], locals=loc)
    fwd_gas = sp.sympify(M['to_contract']['gas_fraction'], locals=loc)
    back = sp.sympify(M['from_contract']['phi'], locals=dict(loc, ice_fraction=sym('ice_fraction')))
    print('S139 CONTRACT: ice_fraction vs S139 f_ice', same(fwd_ice, full[sym('f_ice')], pts),
          '; gas_fraction vs S139 f_gas', same(fwd_gas, full[sym('f_gas')], pts),
          '; from_contract phi vs Min(Max(S139 phi_b,0),1)', same(back, sp.Min(sp.Max(full[sym('phi_b')], 0), 1), pts),
          '; (%.1f s)' % (time.time() - t))


def check_no_grain():
    t = time.time()
    v = param_values(OLD)
    msh = v['ell_s'] / v['xi_g']
    old_sub = {sym('psi_s'): sp.Integer(1), sym('psi_s_t'): 0, sym('grad_psi_s_x'): 0, sym('grad_psi_s_y'): 0,
               sym('grad_psi_s_z'): 0, sym('pore_mask'): 1, sym('ell_s'): sp.Float(v['ell_s'], 30),
               sym('xi_g'): sp.Float(v['xi_g'], 30)}
    oexp, oloc = expanded(OLD, old_sub)
    oeq = eq_parts(OLD, oexp, oloc)
    oeq = {k: (a.xreplace(old_sub), [c.xreplace(old_sub) for c in b]) for k, (a, b) in oeq.items()}
    new_sub = {sym('pore_mask'): 1, sym('grad_pore_mask_x'): 0, sym('grad_pore_mask_y'): 0, sym('grad_pore_mask_z'): 0}
    nexp, nloc = expanded(M, new_sub)
    neq = eq_parts(M, nexp, nloc)
    neq = {k: (a.xreplace(new_sub), [c.xreplace(new_sub) for c in b]) for k, (a, b) in neq.items()}
    pts = random_points(20, 2, M, pore=1.0)
    out = []
    for k in ['phi', 'rho_v', 'T_K']:
        d0 = same(sp.simplify(neq[k][0]), sp.simplify(oeq[k][0]), pts)
        d1 = max(same(neq[k][1][i], oeq[k][1][i], pts) for i in range(3))
        out.append('%s F0 %.1e F1 %.1e' % (k, d0, d1))
    print('NO GRAIN vs S123 at psi_s = 1 (= S107; m_sh = %.3f):' % msh, ' ; '.join(out), '; (%.1f s)' % (time.time() - t))


def check_units():
    import pint
    ur = pint.UnitRegistry()
    Q = ur.Quantity
    v = param_values(M)
    q = {}
    for p in M['params']:
        q[p['name']] = Q(v[p['name']], p['units'])
    T0 = v['temp0'] + v['T_off']
    fv = {'phi': 0.5, 'rho_v': 1e-4, 'T_K': T0}
    for f in M['fields']:
        n = f['name']; u = ur(f['units'])
        q[n] = Q(fv[n], f['units'])
        q[n + '_t'] = Q(1e-6 * fv[n] + 1e-12, f['units'] + '/s')
        for c in 'xyz':
            q['grad_%s_%s' % (n, c)] = Q(1e3 * fv[n] + 1e-3, f['units'] + '/m')
    q['pore_mask'] = Q(0.7, '');
    for c in 'xyz':
        q['grad_pore_mask_' + c] = Q(1e5, '1/m')

    def unify(args):
        us = [a for a in args if isinstance(a, ur.Quantity)]
        ref = us[0].units if us else ur.dimensionless
        out = []
        for a in args:
            if not isinstance(a, ur.Quantity):
                if a != 0 and not ur(str(ref)).dimensionless:
                    raise ValueError('number %r against %s' % (a, ref))
                a = Q(a, ref)
            out.append(a.to(ref))
        return out
    def Max(*a):
        a = unify(a); return max(a, key=lambda z: z.magnitude)
    def Min(*a):
        a = unify(a); return min(a, key=lambda z: z.magnitude)
    def dl(z):
        if isinstance(z, ur.Quantity):
            return z.to('').magnitude
        return z
    ns = {'Max': Max, 'Min': Min, 'Abs': abs, 'sqrt': lambda z: z ** 0.5, 'exp': lambda z: math.exp(dl(z)),
          'log': lambda z: math.log(dl(z)), 'cos': lambda z: math.cos(dl(z)), 'sin': lambda z: math.sin(dl(z)), 'pi': math.pi}
    bad = []
    for f in M['functions']:
        val = eval(f['expr'], ns, q)
        if not isinstance(val, ur.Quantity):
            val = Q(val, '')
        if val.dimensionality != ur(f['units']).dimensionality:
            bad.append((f['name'], str(val.units), f['units']))
        q[f['name']] = val.to(f['units'])
    eqo = []
    for k, e in M['equations'].items():
        u0 = eval(e['F0'], ns, q); u0 = u0 if isinstance(u0, ur.Quantity) else Q(u0, '')
        terms = [t for t in re.split(r'(?<=[\w)])\s[+-]\s', e['F0'])]
        tu = set()
        for tt in terms:
            r = eval(tt, ns, q); r = r if isinstance(r, ur.Quantity) else Q(r, '')
            tu.add(str(r.to_base_units().units))
        fu = set()
        for c in e['F1']:
            for tt in re.split(r'(?<=[\w)])\s[+-]\s', c.lstrip('-')):
                r = eval(tt, ns, q); r = r if isinstance(r, ur.Quantity) else Q(r, '')
                fu.add(str((r / Q(1, 'm')).to_base_units().units))
        eqo.append('%s F0 terms %s ; div F1 terms %s ; consistent %s' % (k, sorted(tu), sorted(fu), len(tu | fu) == 1))
    # resolution bounds of W
    for p in M['params']:
        if 'resolution' in p:
            for b in p['resolution']['bounds']:
                r = eval(b, ns, q)
                eqo.append('%s bound %s' % (p['name'], r.to('m')))
    print('UNITS: functions with wrong units', bad)
    for s in eqo:
        print('UNITS:', s)


def _ev(expr, env):
    ns = {'Min': min, 'Max': max, 'Abs': abs, 'sqrt': math.sqrt, 'exp': math.exp, 'log': math.log,
          'cos': math.cos, 'sin': math.sin, 'pi': math.pi}
    return eval(expr, ns, env)


def check_contract():
    t = time.time()
    v = param_values(M)
    rnd = random.Random(7)
    worst_phi = worst_fi = worst_vol = 0.0; minslope = 1.0; nonfinite = []; inrange = True
    states = []
    for i in range(20):
        pm = 0.0 if i < 4 else (1.0 if i < 8 else rnd.uniform(0, 1))
        states.append((pm, rnd.uniform(0, 1), rnd.uniform(-80, 0), rnd.uniform(1e-7, 5e-3)))
    for pm, ph, Tc, rv in states:
        env = dict(v, pore_mask=pm, phi=ph, T_K=Tc + v['T_off'], rho_v=rv)
        fi = _ev(M['to_contract']['ice_fraction'], env); fg = _ev(M['to_contract']['gas_fraction'], env)
        Tco = _ev(M['to_contract']['T'], env); rvo = _ev(M['to_contract']['rho_v'], env)
        w = v['delta_w'] + (1 - v['delta_w']) * min(max(pm, 0), 1)
        worst_vol = max(worst_vol, abs(fi + fg - w))
        inrange &= (0 <= fi <= 1 and 0 <= fg <= 1 and fi + fg <= 1)
        benv = dict(v, pore_mask=pm, ice_fraction=fi, gas_fraction=fg, T=Tco, rho_v=rvo)
        pb = _ev(M['from_contract']['phi'], benv)
        Tb = _ev(M['from_contract']['T_K'], benv); rb = _ev(M['from_contract']['rho_v'], benv)
        fi2 = _ev(M['to_contract']['ice_fraction'], dict(env, phi=pb))
        worst_phi = max(worst_phi, abs(pb - ph)); worst_fi = max(worst_fi, abs(fi2 - fi))
        if abs(Tb - env['T_K']) > 1e-9 or rb != rv:
            nonfinite.append(('T/rho', pm))
        for z in (fi, fg, pb):
            if not math.isfinite(z):
                nonfinite.append(pm)
    # harness states: pore nodes (1, I + G = 1) and grain nodes (0, 0)
    hp = []
    for I in [0.0, 0.25, 0.5, 0.97, 1.0]:
        hp.append(abs(_ev(M['from_contract']['phi'], dict(v, pore_mask=1.0, ice_fraction=I, gas_fraction=1 - I, T=-40.0, rho_v=1e-4)) - I))
    hg = _ev(M['from_contract']['phi'], dict(v, pore_mask=0.0, ice_fraction=0.0, gas_fraction=0.0, T=-40.0, rho_v=1e-4))
    # guard: out-of-image inputs stay in [0,1]
    gmin, gmax = 1, 0
    for pm in [0, 1e-7, 0.3, 1]:
        for I in [-0.1, 0, 0.5, 1, 1.2]:
            g = _ev(M['from_contract']['phi'], dict(v, pore_mask=pm, ice_fraction=I, gas_fraction=0.0, T=0.0, rho_v=0.0))
            gmin, gmax = min(gmin, g), max(gmax, g)
    print('CONTRACT: 20 random states (4 at pore_mask = 0, 4 at 1): max |phi_b - phi| = %.2e ; max |f_ice(phi_b) - f_ice| = %.2e ;'
          ' max |f_ice + f_gas - w| = %.1e ; fractions in [0,1], sum <= 1: %s ; non-finite or T/rho mismatch %s'
          % (worst_phi, worst_fi, worst_vol, inrange, nonfinite))
    print('CONTRACT: harness pore nodes max |phi_b - I| = %.1e ; grain node phi_b = %.1e ; guarded back map range over out-of-image inputs [%g, %g] ; (%.2f s)'
          % (max(hp), hg, gmin, gmax, time.time() - t))


def check_sources():
    pj = json.load(open('inputs/parameters.json'))
    flat = {}
    def walk(d):
        for k, x in d.items():
            if isinstance(x, dict):
                if 'value' in x and not isinstance(x['value'], list):
                    flat[x.get('symbol', k)] = x['value']
                walk(x)
    walk(pj)
    flat['p_a'] = pj['conditions']['pressure']['value']
    mism, nosrc, srcbad = [], [], []
    for p in M['params']:
        if 'value' not in p:
            continue
        if 'source' in p:
            txt = open('inputs/%s_answer.json' % p['source'].split(':')[0]).read()
            reps = {repr(p['value']), str(p['value']), ('%g' % p['value']), ('%.10g' % p['value'])}
            if p['value'] == int(p['value']):
                reps.add(str(int(p['value'])))
            if not any(r in txt for r in reps):
                srcbad.append(p['name'])
        elif p['name'] in flat:
            if abs(flat[p['name']] - p['value']) > 1e-12 * abs(p['value']):
                mism.append(p['name'])
        elif p['name'] not in ('P_1', 'T_1'):
            nosrc.append(p['name'])
    print('SOURCES: parameters.json mismatches', mism, '; value params without source or parameters.json entry', nosrc,
          '; sourced numbers not found in their derivation', srcbad,
          '; derived_in of W', [p['resolution']['derived_in'] for p in M['params'] if 'resolution' in p])


def check_test_ranges():
    out = []
    for temp0 in (-80.0, 0.0):
        v = param_values(M, temp0=temp0, alpha=1e-4)
        env0 = dict(v)
        for f in M['fields']:
            pass
        lo = {f['name']: _ev(str(f['test_range'][0]), env0) for f in M['fields']}
        hi = {f['name']: _ev(str(f['test_range'][1]), env0) for f in M['fields']}
        margins = []
        for ph in (lo['phi'], hi['phi']):
            for rv in (lo['rho_v'], hi['rho_v']):
                for TK in (lo['T_K'], hi['T_K']):
                    env = dict(v, phi=ph, rho_v=rv, T_K=TK, pore_mask=1.0)
                    for fn in M['functions']:
                        if any(s in fn['expr'] for s in ('grad_', '_t')) and fn['name'] not in ():
                            continue
                        env[fn['name']] = _ev(fn['expr'], env)
                    margins.append((env['phi'] - env['a_r'], 1 - env['phi_e'] / env['w_wt'], env['lam_c'] * env['U_s'],
                                    env['eps_v'] * env['rho_vs'] / max(env['rho_v'], env['rho_fl']) - 1))
        out.append('temp0=%g: phi - a_r max %.3f (<0) ; 1 - phi_e/w in [%.2f, %.2f] ; |lam_c U| max %.3f (< s_cap 0.5) ; limiter arg max %.3f (<0)'
                   % (temp0, max(m[0] for m in margins), min(m[1] for m in margins), max(m[1] for m in margins),
                      max(abs(m[2]) for m in margins), max(m[3] for m in margins)))
    print('TESTRANGE:', ' | '.join(out))


if __name__ == '__main__':
    for fn in [check_names, check_unreferenced, check_resolution_named, check_vs_S139, check_no_grain, check_units,
               check_contract, check_sources, check_test_ranges]:
        t = time.time()
        fn()
        print('   [%s %.1f s]' % (fn.__name__, time.time() - t))
