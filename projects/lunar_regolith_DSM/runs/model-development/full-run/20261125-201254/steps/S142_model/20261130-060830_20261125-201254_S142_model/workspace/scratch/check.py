"""Self-contained checks of model.json (S142). Each check runs in well under 30 s; no symbolic simplification
of the full system is done (expressions are evaluated numerically, small pieces compared symbolically)."""
import json, math, random, re, time, os, sys
import numpy as np

M = json.load(open('model.json'))
S123 = json.load(open('inputs/S123_model.json'))
S107 = json.load(open('inputs/S107_model.json'))
PARAMS = {p['name']: p for p in M['params']}
FUN = M['functions']
FUNNAMES = [f['name'] for f in FUN]
FIELDS = [f['name'] for f in M['fields']]
TOK = re.compile(r'[A-Za-z_][A-Za-z0-9_]*')
BUILTIN = {'exp', 'log', 'sqrt', 'tanh', 'sinh', 'cosh', 'sin', 'cos', 'Abs', 'Max', 'Min', 'pi'}

# run settings for numeric evaluation (h_m from the file; W = choice = h_m)
COND = {'alpha_c': 1e-3, 'theta': 1.2, 'temp0': -40.0}


def param_values(model, extra=None):
    v = {}
    for p in model['params']:
        if 'value' in p:
            v[p['name']] = p['value']
    v.update(COND)
    v['W'] = v['h_m']
    if extra:
        v.update(extra)
    return v


def make_ns(lib):
    if lib == 'mp':
        import mpmath as mp
        return {'exp': mp.exp, 'log': mp.log, 'sqrt': mp.sqrt, 'cos': mp.cos, 'sin': mp.sin, 'tanh': mp.tanh,
                'sinh': mp.sinh, 'cosh': mp.cosh, 'Abs': abs, 'Max': max, 'Min': min, 'pi': mp.pi}
    return {'exp': math.exp, 'log': math.log, 'sqrt': math.sqrt, 'cos': math.cos, 'sin': math.sin, 'tanh': math.tanh,
            'sinh': math.sinh, 'cosh': math.cosh, 'Abs': abs, 'Max': max, 'Min': min, 'pi': math.pi}


def E(expr, ns):
    return eval(expr.replace('^', '**'), {'__builtins__': {}}, ns)


def eval_model(model, state, lib='float', extra=None):
    ns = make_ns(lib)
    ns.update(param_values(model, extra))
    ns.update(state)
    for f in model.get('functions', []):
        ns[f['name']] = E(f['expr'], ns)
    return ns


def comp(F1, i):
    if isinstance(F1, list):
        return F1[i] if i < len(F1) else '0'
    return F1.replace('_i', '_' + 'xyz'[i])


def random_state(rng, pm=None, lib='float'):
    T0 = COND['temp0'] + 273.15
    s = {}
    s['phi'] = rng.uniform(0.0, 1.0)
    s['T_K'] = T0 + rng.uniform(-0.05, 0.05)
    ns = eval_model(M, {'T_K': s['T_K'], 'phi': 0.5, 'rho_v': 1.0, 'pore_mask': 1.0, 'phi_t': 0, 'rho_v_t': 0, 'T_K_t': 0,
                        **{f'grad_{u}_{c}': 0.0 for u in ['phi', 'rho_v', 'T_K', 'pore_mask'] for c in 'xyz'}})
    s['rho_v'] = ns['rho_vs'] * rng.uniform(0.999, 1.001)
    s['pore_mask'] = rng.uniform(0, 1) if pm is None else pm
    for u, sc in [('phi', 1e4), ('rho_v', 1e4 * s['rho_v']), ('T_K', 1e5), ('pore_mask', 1e6)]:
        for c in 'xyz':
            s[f'grad_{u}_{c}'] = rng.uniform(-sc, sc)
    s['phi_t'] = rng.uniform(-1e-3, 1e-3)
    s['rho_v_t'] = rng.uniform(-1e-3, 1e-3) * s['rho_v']
    s['T_K_t'] = rng.uniform(-1e-3, 1e-3)
    return s


# ------------------------------------------------------------------------------------------------ S1
def check_structure():
    """names declared, removed names unreferenced, no psi_s, required keys, bare numbers."""
    t0 = time.time()
    declared = set(FIELDS) | {a['name'] for a in M['aux']} | set(PARAMS) | {'x', 'y', 'z', 't'}
    der = set()
    for u in FIELDS + [a['name'] for a in M['aux']]:
        der |= {f'grad_{u}_{c}' for c in 'xyz'}
    for u in FIELDS:
        der.add(u + '_t')
    undeclared, order_err = [], []
    known = set(declared) | der | BUILTIN
    exprs = []
    for f in FUN:
        for tkn in TOK.findall(f['expr']):
            if tkn not in known:
                (order_err if tkn in FUNNAMES else undeclared).append((f['name'], tkn))
        known.add(f['name'])
        exprs.append(f['expr'])
    for k, eq in M['equations'].items():
        for e in [eq['F0']] + [comp(eq['F1'], i) for i in range(3)]:
            exprs.append(e)
            undeclared += [(k, tkn) for tkn in TOK.findall(e) if tkn not in known]
    contract = set(['ice_fraction', 'gas_fraction', 'T', 'rho_v'])
    for k, e in M['to_contract'].items():
        exprs.append(e)
        undeclared += [('to_' + k, tkn) for tkn in TOK.findall(e) if tkn not in declared | BUILTIN]
    for k, e in M['from_contract'].items():
        exprs.append(e)
        undeclared += [('from_' + k, tkn) for tkn in TOK.findall(e) if tkn not in declared | BUILTIN | contract]
    for p in M['params']:
        if 'resolution' in p:
            for e in p['resolution']['bounds'] + [p['resolution']['choice']]:
                undeclared += [(p['name'], tkn) for tkn in TOK.findall(str(e)) if tkn not in set(PARAMS) | BUILTIN]
    alltext = ' '.join(exprs)
    removed = ['psi_s', 'xi_g', 'ell_s', 'c_ext', 'chi_c', 'm_ra', 'b_min', 'x_leak', 'ell_st', 'ell_sl', 'R_gmin',
               'm_sh', 'S_sh', 'dS_sh', 'w_dt', 'gpsi_n', 'chi_e', 'N_psi', 'G_e', 'F_ex_x', 'D_e', 'C_v_t', 'dC_dt', 'a_g']
    still = [n for n in removed if re.search(r'\b' + n + r'\b', alltext) or n in PARAMS or n in FUNNAMES or n in FIELDS]
    unused_params = [n for n in PARAMS if not re.search(r'\b' + n + r'\b', alltext + ' ' + ' '.join(
        str(b) for p in M['params'] if 'resolution' in p for b in p['resolution']['bounds']))]
    nums = sorted(set(re.findall(r'(?<![A-Za-z_0-9.])\d+(?:\.\d+)?(?:e-?\d+)?', alltext)))
    keys_ok = set(M) >= {'name', 'fields', 'aux', 'params', 'equations', 'to_contract', 'from_contract'}
    eqs_ok = sorted(M['equations']) == sorted(FIELDS) and sorted(M['from_contract']) == sorted(FIELDS)
    lens = max(len(e) for e in exprs)
    print(f"STRUCT: fields {FIELDS} ; equations/from_contract keys match fields: {eqs_ok} ; required keys: {keys_ok} ; "
          f"undeclared {undeclared} ; used before defined {order_err} ; removed names still present {still} ; "
          f"unused params {unused_params} ; bare numbers {nums} ; longest expr {lens} chars ; "
          f"pore_mask aux default {M['aux'][0]['default']} ; {time.time() - t0:.2f} s")


# ------------------------------------------------------------------------------------------------ S2
def check_sources():
    """every sourced param value appears in its input step; derived_in steps are inputs; W-dependent functions cite a step naming them."""
    t0 = time.time()
    txt = {f[:4]: open('inputs/' + f).read() for f in os.listdir('inputs') if f.endswith('_answer.json')}
    txt['S107'] += open('inputs/S107_model.json').read()
    bad = []
    for p in M['params']:
        if 'source' in p:
            v = p['value']
            t = txt.get(p['source'])
            cands = {repr(v), str(v), '%g' % v, '%.10g' % v}
            if t is None or not any(c in t for c in cands):
                bad.append((p['name'], v, p['source']))
    der = [(p['name'], d, d in txt) for p in M['params'] if 'resolution' in p for d in p['resolution']['derived_in']]
    # functions depending (transitively) on W
    depW, uncited = set(), []
    for f in FUN:
        toks = set(TOK.findall(f['expr']))
        if 'W' in toks or toks & depW:
            depW.add(f['name'])
    for n in sorted(depW):
        d = next(f['description'] for f in FUN if f['name'] == n)
        steps = re.findall(r'S\d{3}', d)
        ok = any(s in txt and re.search(r'\b' + n + r'\b', txt[s]) for s in steps)
        if not ok:
            uncited.append(n)
    print(f"SOURCES: sourced params whose value is not in the cited input: {bad} ; derived_in {der} ; "
          f"functions depending on W: {sorted(depW)} ; not citing an input step that names them: {uncited} ; {time.time() - t0:.2f} s")


# ------------------------------------------------------------------------------------------------ S3
def check_units():
    t0 = time.time()
    import pint
    ureg = pint.UnitRegistry()
    Q = ureg.Quantity
    U = lambda s: ureg('dimensionless') if s == '1' else ureg(s)

    def _mm(fn):
        def f(*a):
            qs = [x for x in a if isinstance(x, pint.Quantity)]
            u0 = qs[0].units if qs else ureg.dimensionless
            # a bare 0 is unit-free (it carries the units of the other argument); other bare numbers are dimensionless
            a = [x if isinstance(x, pint.Quantity) else Q(x, u0 if x == 0 else 'dimensionless') for x in a]
            u = a[0].units
            mags = [x.to(u).magnitude for x in a]
            return Q(fn(mags), u)
        return f

    def _dl(fn):
        def f(x):
            x = x if isinstance(x, pint.Quantity) else Q(x, 'dimensionless')
            return Q(fn(x.to('dimensionless').magnitude), 'dimensionless')
        return f
    ns = {'exp': _dl(math.exp), 'log': _dl(math.log), 'cos': _dl(math.cos), 'sin': _dl(math.sin),
          'sqrt': lambda x: x ** 0.5, 'Abs': abs, 'Max': _mm(max), 'Min': _mm(min), 'pi': math.pi}
    pv = param_values(M)
    for p in M['params']:
        ns[p['name']] = Q(pv[p['name']], U(p['units']))
    st = random_state(random.Random(3), pm=0.6)
    for fl in M['fields'] + [{'name': 'pore_mask', 'units': '1'}]:
        u = U(fl['units'])
        ns[fl['name']] = Q(st[fl['name']], u)
        for c in 'xyz':
            ns[f'grad_{fl["name"]}_{c}'] = Q(st[f'grad_{fl["name"]}_{c}'], u / ureg.m)
        if fl['name'] != 'pore_mask':
            ns[fl['name'] + '_t'] = Q(st[fl['name'] + '_t'], u / ureg.s)
    bad = []
    for f in FUN:
        val = E(f['expr'], ns)
        val = val if isinstance(val, pint.Quantity) else Q(val, 'dimensionless')
        if val.dimensionality != U(f['units']).dimensionality:
            bad.append((f['name'], str(val.units), f['units']))
        ns[f['name']] = Q(val.to(U(f['units'])).magnitude, U(f['units']))
    out = []
    for k, eq in M['equations'].items():
        F0 = E(eq['F0'], ns)
        terms = [F0] + [E(comp(eq['F1'], i), ns) / ureg.m for i in range(3)]
        dims = {str(Q(1, x.units if isinstance(x, pint.Quantity) else 'dimensionless').to_base_units().units) for x in terms}
        out.append((k, sorted(dims)))
    # term-by-term in F0 of each equation (split on top-level + and -)
    print(f"UNITS: functions with wrong units {bad} ; equations (F0 and each div F1 term, base units) {out} ; {time.time() - t0:.2f} s")


# ------------------------------------------------------------------------------------------------ S4
def _s139_tuple():
    import sympy as sp
    d = json.load(open('inputs/S139_answer.json'))['result_expr']
    x, y, z, t = sp.symbols('x y z t')
    tup = sp.Tuple(*sp.sympify(d))
    reps = {}
    for der in tup.atoms(sp.Derivative):
        f = der.expr
        if isinstance(f, sp.core.function.AppliedUndef):
            v = der.variables[0]
            name = f.func.__name__
            reps[der] = sp.Symbol(f'{name}_t' if v == t else f'grad_{name}_{v}')
    tup = tup.xreplace(reps)
    reps2 = {}
    for f in tup.atoms(sp.core.function.AppliedUndef):
        reps2[f] = sp.Symbol(f.func.__name__)
    tup = tup.xreplace(reps2)
    return tup


def check_s139():
    """each S139 definition, with all symbols set to the model's values, has residual 0 at random states;
    the three field equations match S139 term by term."""
    t0 = time.time()
    import sympy as sp
    tup = _s139_tuple()
    rng = random.Random(7)
    worst = {}
    skipped = []
    for k in range(40):
        st = random_state(rng)
        st['phi'] = rng.choice([rng.uniform(0, 1), 1 - rng.uniform(0, 3e-6), rng.uniform(0.999, 1.0)])
        st['pore_mask'] = rng.choice([rng.uniform(0, 1), rng.uniform(0, 3e-6), 1.0, 0.0])
        ns = eval_model(M, st)
        for i, el in enumerate(tup):
            if el.atoms(sp.Derivative):
                if k == 0:
                    skipped.append(i)
                continue
            names = [s.name for s in el.free_symbols]
            if any(n not in ns for n in names) or 'g_b' in names or 'u_c' in names or 'phi_b' in names or 'I_c' in names \
                    or 'rho_vc' in names or 'T_c' in names:
                if k == 0:
                    skipped.append(i)
                continue
            f = sp.lambdify(sorted(names), el, modules=[{'Min': min, 'Max': max}, 'math'])
            val = f(*[ns[n] for n in sorted(names)])
            lead = el.as_ordered_terms()[0]
            scale = max(abs(float(sp.lambdify(sorted(names), a, 'math')(*[ns[n] for n in sorted(names)])))
                        for a in sp.Add.make_args(el)) if not el.atoms(sp.Min, sp.Max) else 1.0
            key = str(sorted([n for n in names if n in FUNNAMES or n in ('dm_dt', 'de_dt')])[:1] or names[:1])
            worst[i] = max(worst.get(i, 0.0), abs(val) / max(scale, 1e-300))
    # field equations: compare strings symbolically (small expressions only)
    W, S_g = sp.symbols('W S_g')
    eqok = []
    s139_phi = 'w_wt*tau_phi*(phi_t + G_lim) + S_g*f_dw - S_g*lam_c*g_tl*U_s - F_wet'
    eqok.append(sp.simplify(sp.sympify(M['equations']['phi']['F0']) - sp.sympify(s139_phi)) == 0)
    eqok.append(all(sp.sympify(comp(M['equations']['phi']['F1'], i)) == sp.sympify(f'S_g*W**2*grad_phi_{c}') for i, c in enumerate('xyz')))
    eqok.append(M['equations']['rho_v']['F0'] == 'dm_dt')
    eqok.append(all(sp.sympify(comp(M['equations']['rho_v']['F1'], i)) == sp.sympify(f'-S_g*J_{c}') for i, c in enumerate('xyz')))
    eqok.append(M['equations']['T_K']['F0'] == 'de_dt')
    eqok.append(all(sp.sympify(comp(M['equations']['T_K']['F1'], i)) == sp.sympify(f'k_v*grad_T_K_{c} - L_sub*S_g*J_{c}') for i, c in enumerate('xyz')))
    print(f"S139: {len(tup)} tuple entries; definitions checked {len(worst)}, max relative residual over 40 states "
          f"{max(worst.values()):.1e} ; skipped (PDEs with Derivative of products, or back-map/initial entries) {skipped} ; "
          f"field equations equal S139 term by term [phiF0, phiF1, rhoF0, rhoF1, TF0, TF1]: {eqok} ; {time.time() - t0:.2f} s")


# ------------------------------------------------------------------------------------------------ S5
def check_no_grain():
    """pore_mask = 1: F0, F1 of phi, rho_v, T_K equal S107's with psi_s = 1, grad psi_s = 0, psi_s_t = 0."""
    t0 = time.time()
    rng = random.Random(11)
    worst = {}
    extra107 = {'xi_g': 1.5e-7, 'ell_s': math.sqrt(1.5e-7 * 2.5e-6)}
    for k in range(50):
        st = random_state(rng, pm=1.0)
        st['phi'] = rng.uniform(-0.2, 1.2) if k % 5 == 0 else rng.uniform(0, 1)
        for c in 'xyz':
            st[f'grad_pore_mask_{c}'] = 0.0
        a = eval_model(M, st)
        st107 = dict(st, psi_s=1.0, psi_s_t=0.0, **{f'grad_psi_s_{c}': 0.0 for c in 'xyz'})
        b = eval_model(S107, st107, extra=extra107)
        for eq in ['phi', 'rho_v', 'T_K']:
            for j, (ea, eb) in enumerate([(M['equations'][eq]['F0'], S107['equations'][eq]['F0'])] +
                                         [(comp(M['equations'][eq]['F1'], i), comp(S107['equations'][eq]['F1'], i)) for i in range(3)]):
                va, vb = E(ea, a), E(eb, b)
                worst[(eq, j)] = max(worst.get((eq, j), 0), abs(va - vb) / max(abs(vb), 1e-300))
    print(f"NOGRAIN: max relative |model - S107| over 50 states (phi in [-0.2,1.2] for 10 of them): "
          + ', '.join(f'{e}[{"F0" if j == 0 else "F1" + "xyz"[j - 1]}] {v:.1e}' for (e, j), v in worst.items())
          + f" ; {time.time() - t0:.2f} s")


# ------------------------------------------------------------------------------------------------ S6
def check_rates():
    """dm_dt and de_dt equal d/dt of m_t and e_t along random paths (mpmath, 50 digits, central difference)."""
    t0 = time.time()
    import mpmath as mp
    mp.mp.dps = 50
    rng = random.Random(5)
    wm = we = 0
    for k in range(60):
        st = random_state(rng)
        if k % 3 == 1:   # inside the ramp
            st['pore_mask'] = rng.uniform(0, 1)
            sig = max(st['pore_mask'], 1e-6)
            st['phi'] = sig - 1e-6 + rng.uniform(0.05, 0.95) * 1e-6
        if k % 3 == 2:   # above the ramp
            st['pore_mask'] = rng.uniform(0, 0.9)
            st['phi'] = rng.uniform(st['pore_mask'] + 1e-5, 1)
        st = {kk: mp.mpf(v) for kk, v in st.items()}
        h = mp.mpf('1e-20')
        def at(s):
            s2 = dict(st)
            for u in ['phi', 'rho_v', 'T_K']:
                s2[u] = st[u] + s * st[u + '_t']
            return eval_model(M, s2, lib='mp')
        p, m_, c = at(h), at(-h), at(0)
        dm = (p['m_t'] - m_['m_t']) / (2 * h)
        de = (p['e_t'] - m_['e_t']) / (2 * h)
        wm = max(wm, abs(dm - c['dm_dt']) / max(abs(c['dm_dt']), mp.mpf('1e-40')))
        we = max(we, abs(de - c['de_dt']) / max(abs(c['de_dt']), mp.mpf('1e-40')))
    print(f"RATES: 60 states (20 in each piece of phi_e): max rel |dm_dt - d m_t/dt| = {float(wm):.1e} ; "
          f"max rel |de_dt - d e_t/dt| = {float(we):.1e} ; {time.time() - t0:.2f} s")


# ------------------------------------------------------------------------------------------------ S7
def check_roundtrip():
    """20 random states, pore_mask in [0,1]: fields -> to_contract -> from_contract -> fields."""
    t0 = time.time()
    rng = random.Random(2026)
    ns0 = make_ns('float')
    ns0.update(param_values(M))
    err = {'phi': 0, 'T_K': 0, 'rho_v': 0}
    fice = 0
    vol = 0
    finite = True
    rows = []
    for k in range(20):
        st = random_state(rng)
        st['phi'] = rng.uniform(0, 1)
        st['pore_mask'] = rng.uniform(0, 1)
        ns = dict(ns0, **st)
        c = {kk: E(e, ns) for kk, e in M['to_contract'].items()}
        finite &= all(math.isfinite(v) for v in c.values())
        nsb = dict(ns0, pore_mask=st['pore_mask'], **{f'grad_pore_mask_{q}': st[f'grad_pore_mask_{q}'] for q in 'xyz'},
                   ice_fraction=c['ice_fraction'], gas_fraction=c['gas_fraction'], T=c['T'], rho_v=c['rho_v'])
        b = {kk: E(e, nsb) for kk, e in M['from_contract'].items()}
        err['phi'] = max(err['phi'], abs(b['phi'] - st['phi']))
        err['T_K'] = max(err['T_K'], abs(b['T_K'] - st['T_K']) / st['T_K'])
        err['rho_v'] = max(err['rho_v'], abs(b['rho_v'] - st['rho_v']) / st['rho_v'])
        c2 = E(M['to_contract']['ice_fraction'], dict(ns0, **dict(st, phi=b['phi'])))
        fice = max(fice, abs(c2 - c['ice_fraction']))
        w = 1e-6 + (1 - 1e-6) * st['pore_mask']
        vol = max(vol, abs(c['ice_fraction'] + c['gas_fraction'] - w))
    # extremes: grain and pore nodes, phi at 0 and 1
    ext = 0
    for pm in [0.0, 1e-7, 0.5, 1.0]:
        for ph in [0.0, 1e-7, 0.5, 1 - 1e-7, 1.0]:
            ns = dict(ns0, phi=ph, pore_mask=pm, T_K=233.15, rho_v=1e-4)
            c = {kk: E(e, ns) for kk, e in M['to_contract'].items()}
            finite &= all(math.isfinite(v) for v in c.values())
            b = E(M['from_contract']['phi'], dict(ns0, pore_mask=pm, ice_fraction=c['ice_fraction'], gas_fraction=c['gas_fraction'], T=c['T'], rho_v=c['rho_v']))
            ext = max(ext, abs(b - ph))
    # harness states: pore nodes (I, 1-I), grain nodes (0, 0)
    harness = []
    for I in [0.0, 0.3, 1.0]:
        harness.append(E(M['from_contract']['phi'], dict(ns0, pore_mask=1.0, ice_fraction=I, gas_fraction=1 - I)))
    harness.append(E(M['from_contract']['phi'], dict(ns0, pore_mask=0.0, ice_fraction=0.0, gas_fraction=0.0)))
    tol = {'phi': 1e-9, 'T_K': 1e-14, 'rho_v': 1e-14}
    ok = {k: err[k] <= tol[k] for k in err}
    print(f"ROUNDTRIP: 20 random states, pore_mask in [0,1]: max |phi_b - phi| = {err['phi']:.2e} (tol 1e-9, "
          f"round-off / (0.75 delta_w)) ; max rel T_K {err['T_K']:.1e} ; max rel rho_v {err['rho_v']:.1e} ; pass {ok} ; "
          f"max |f_ice(phi_b) - f_ice| = {fice:.1e} ; max |f_ice + f_gas - w| = {vol:.1e} ; "
          f"20 extreme states (pore_mask 0..1, phi 0..1) max |phi_b - phi| = {ext:.1e} ; all contract values finite: {finite} ; "
          f"harness phi_b at pore nodes I=0,0.3,1 and grain node: {[round(h, 15) for h in harness]} ; {time.time() - t0:.2f} s")


# ------------------------------------------------------------------------------------------------ S8
def check_numbers():
    """sizes stated in the description."""
    t0 = time.time()
    pv = param_values(M)
    T = pv['T_off']
    P = pv['P_1'] * math.exp(pv['k_p0'] / T + pv['k_p1'] + pv['k_p2'] * T + pv['k_p3'] * T ** 2 + pv['k_p4'] * T ** 3 + pv['k_p5'] * math.log(T / pv['T_1']))
    rvs = pv['m_w'] * P / (pv['k_B'] * T)
    gap = pv['delta_a'] * rvs / pv['rho_i']
    h, p = pv['h_m'], 2
    th = [math.radians(a) for a in (20, 30, 150, 160)]
    chi_c = 2.0e5   # S123 value (S087), used only here to re-evaluate the S135 S15 number
    bound = [(math.pi ** 2 - 6) * math.log(2) / 12 * math.cos(a) ** 2 * h ** 2 * chi_c / ((2 * math.pi / 180) * math.sin(a)) for a in th]
    xi_eq = math.sqrt(p / 24) * h
    shift = p * h ** 2 * (1 / 2.5e-6) / 24
    dM = 4.478e-10
    Wb = E(PARAMS['W']['resolution']['bounds'][1], dict(make_ns('float'), **pv))
    Wb_old = E(PARAMS['W']['resolution']['bounds'][1], dict(make_ns('float'), **dict(pv, G_g=3.36120802)))
    print(f"NUMBERS: rho_vs(T_off) = {rvs:.4e} ; delta_a rho_vs/rho_i = {gap:.2e} ; contact bound at 20,30,150,160 deg = "
          f"{[f'{b:.2e}' for b in bound]} ; xi_eq = sqrt(p/24) h = {xi_eq:.2e} ; band half-width p h/2 = {p * h / 2:.2e} ; "
          f"curved shift p h^2 kappa/24 = {shift:.1e} ; L_sub dM = {pv['L_sub'] * dM:.2e} ; 1.5 delta_w = {1.5 * pv['delta_w']:.1e} ; "
          f"1/delta_w = {1 / pv['delta_w']:.0e} ; W upper bound with G_g = 3.361208: {Wb:.6e}, with 3.36120802: {Wb_old:.6e} ; "
          f"W choice h_m = {h:.2e} inside: {h <= Wb} ; {time.time() - t0:.2f} s")


# ------------------------------------------------------------------------------------------------ S9
def check_diff_s123():
    """what changed relative to S123."""
    a = {f['name']: f['expr'] for f in S123['functions']}
    b = {f['name']: f['expr'] for f in FUN}
    pa = {p['name']: p for p in S123['params']}
    pb = PARAMS
    W_same = {k: pa['W']['resolution'][k] == pb['W']['resolution'][k] for k in ['bounds', 'choice', 'elements_per_length']}
    print(f"DIFF vs S123: functions removed {sorted(set(a) - set(b))} ; added {sorted(set(b) - set(a))} ; "
          f"changed {sorted(k for k in set(a) & set(b) if a[k] != b[k])} ; params removed {sorted(set(pa) - set(pb))} ; "
          f"param values changed {sorted(k for k in set(pa) & set(pb) if pa[k].get('value') != pb[k].get('value'))} ; "
          f"W bounds/choice/mesh rule unchanged {W_same} ; fields {[f['name'] for f in S123['fields']]} -> {FIELDS}")


if __name__ == '__main__':
    for fn in [check_structure, check_sources, check_units, check_s139, check_no_grain, check_rates, check_roundtrip,
               check_numbers, check_diff_s123]:
        fn()
