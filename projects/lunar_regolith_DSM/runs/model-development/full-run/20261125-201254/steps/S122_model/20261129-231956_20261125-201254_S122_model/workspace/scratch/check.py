"""Checks of model.json (S122). Run: python scratch/check.py"""
import json, math, re
import sympy as sp

M = json.load(open('model.json'))
OLD = json.load(open('inputs/S107_model.json'))
STEPS = ['S047', 'S048', 'S049', 'S050', 'S078', 'S085', 'S087', 'S091', 'S103', 'S107', 'S120']
TXT = {s: open(f'inputs/{s}_answer.json', encoding='utf-8').read() for s in STEPS}
FUNCS = {'exp': sp.exp, 'log': sp.log, 'sqrt': sp.sqrt, 'tanh': sp.tanh, 'sinh': sp.sinh, 'cosh': sp.cosh,
         'sin': sp.sin, 'cos': sp.cos, 'Abs': sp.Abs, 'Max': sp.Max, 'Min': sp.Min, 'pi': sp.pi}


def P(expr, extra=None):
    loc = dict(FUNCS)
    for n in re.findall(r'[A-Za-z][A-Za-z0-9_]*', str(expr)):
        if n not in loc:
            loc[n] = sp.Symbol(n)
    return sp.sympify(str(expr), locals=loc)


def base_names():
    s = set()
    for f in M['fields']:
        n = f['name']
        s |= {n, n + '_t', 'grad_%s_x' % n, 'grad_%s_y' % n, 'grad_%s_z' % n}
    for a in M['aux']:
        n = a['name']
        s |= {n, 'grad_%s_x' % n, 'grad_%s_y' % n, 'grad_%s_z' % n}
    s |= {p['name'] for p in M['params']}
    s |= {'x', 'y', 'z', 't'}
    return s


def check_schema():
    try:
        import jsonschema
    except ImportError:
        print('SCHEMA: jsonschema not installed; skipped')
        return
    sch = json.load(open('inputs/model_format.schema.json'))
    jsonschema.validate(M, sch)
    print('SCHEMA: model.json validates against model_format.schema.json')


def check_schema_manual():
    sch = json.load(open('inputs/model_format.schema.json'))
    bad = []
    if set(M) - set(sch['properties']):
        bad.append(('top keys', set(M) - set(sch['properties'])))
    if set(sch['required']) - set(M):
        bad.append(('missing top', set(sch['required']) - set(M)))
    nm = re.compile(r'^[A-Za-z][A-Za-z0-9_]{0,47}$')
    for f in M['fields']:
        if set(f) - set(sch['properties']['fields']['items']['properties']) or not nm.match(f['name']):
            bad.append(('field', f['name']))
    for p in M['params']:
        if set(p) - set(sch['properties']['params']['items']['properties']) or not nm.match(p['name']):
            bad.append(('param keys', p['name']))
        if sum(k in p for k in ('value', 'from', 'condition', 'resolution')) != 1:
            bad.append(('param oneOf', p['name']))
        if 'resolution' in p and set(p['resolution']) != {'bounds', 'choice', 'elements_per_length', 'derived_in'}:
            bad.append(('resolution keys', p['name']))
    for f in M['functions']:
        if set(f) - {'name', 'units', 'description', 'expr'} or not nm.match(f['name']) or len(f['expr']) > 6000:
            bad.append(('function', f['name']))
    for k, e in M['equations'].items():
        if set(e) - {'F0', 'F1', 'F1x', 'F1y', 'F1z', 'description'} or 'F0' not in e:
            bad.append(('equation', k))
    if set(M['to_contract']) != {'ice_fraction', 'gas_fraction', 'T', 'rho_v'}:
        bad.append(('to_contract keys',))
    if not re.match(r'^[A-Za-z][A-Za-z0-9_]{0,31}$', M['name']):
        bad.append(('name',))
    if sorted(M['equations']) != sorted(f['name'] for f in M['fields']):
        bad.append(('one equation per field',))
    if not any(a['name'] == 'pore_mask' for a in M['aux']):
        bad.append(('pore_mask',))
    print('SCHEMA (manual): problems:', bad)


def check_names():
    known = base_names()
    bad = []
    for f in M['functions']:
        fs = {str(x) for x in P(f['expr']).free_symbols}
        if not fs <= known:
            bad.append((f['name'], fs - known))
        known.add(f['name'])
    for k, e in M['equations'].items():
        F1 = e.get('F1')
        if isinstance(F1, str):
            F1 = [F1.replace('_i', '_' + c) for c in 'xyz']
        exprs = [e['F0']] + (F1 if isinstance(F1, list) else [])
        for x in exprs:
            fs = {str(s) for s in P(x).free_symbols}
            if not fs <= known:
                bad.append(('eq ' + k, fs - known))
    # contract: fields, aux, params, coordinates only (no functions, no derivatives)
    nf = {f['name'] for f in M['fields']} | {a['name'] for a in M['aux']} | {p['name'] for p in M['params']} | {'x', 'y', 'z', 't'}
    for k, x in M['to_contract'].items():
        fs = {str(s) for s in P(x).free_symbols}
        if not fs <= nf:
            bad.append(('to_contract ' + k, fs - nf))
    nb = {'ice_fraction', 'gas_fraction', 'T', 'rho_v'} | {a['name'] for a in M['aux']} | {p['name'] for p in M['params']} | {'x', 'y', 'z', 't'}
    for k, x in M['from_contract'].items():
        fs = {str(s) for s in P(x).free_symbols}
        if not fs <= nb:
            bad.append(('from_contract ' + k, fs - nb))
    for f in M['fields']:
        if 'grain_value' in f:
            fs = {str(s) for s in P(f['grain_value']).free_symbols}
            if not fs <= nb:
                bad.append(('grain_value ' + f['name'], fs - nb))
    print('NAMES: undeclared names:', bad)
    print('NAMES: from_contract for every field:', sorted(M['from_contract']) == sorted(f['name'] for f in M['fields']),
          '; grain_value for every field:', all('grain_value' in f for f in M['fields']))


# ------------------------------------------------------------ units
import pint
U = pint.UnitRegistry()


def unit_of(u):
    return U.Quantity(1.0, U.parse_units(u) if u != '1' else U.dimensionless).to_base_units().units


def dim(e, env):
    """Return the base-units of a sympy expression; raise on inconsistency."""
    if e.is_Number or e in (sp.pi,):
        return U.dimensionless
    if e.is_Symbol:
        return env[str(e)]
    if e.is_Add:
        ds = [dim(a, env) for a in e.args]
        for d in ds[1:]:
            if U.Quantity(1, d).dimensionality != U.Quantity(1, ds[0]).dimensionality:
                raise ValueError('Add mismatch %s: %s' % (e, ds))
        return ds[0]
    if e.is_Mul:
        d = U.dimensionless
        for a in e.args:
            d = d * dim(a, env)
        return U.Quantity(1, d).to_base_units().units
    if e.is_Pow:
        b, x = e.args
        db = dim(b, env)
        if x.is_Number:
            return U.Quantity(1, db ** float(x)).to_base_units().units
        dx = dim(x, env)
        if not (U.Quantity(1, db).dimensionless and U.Quantity(1, dx).dimensionless):
            raise ValueError('non-numeric power of dimensional base: %s' % e)
        return U.dimensionless
    if isinstance(e, (sp.Max, sp.Min)):
        # a bare 0 is compatible with any unit
        ds = [dim(a, env) for a in e.args if not (a.is_Number and a == 0)]
        for d in ds[1:]:
            if U.Quantity(1, d).dimensionality != U.Quantity(1, ds[0]).dimensionality:
                raise ValueError('Max/Min mismatch %s' % e)
        return ds[0]
    if isinstance(e, sp.Abs):
        return dim(e.args[0], env)
    if isinstance(e, (sp.exp, sp.log, sp.sin, sp.cos, sp.tanh, sp.sinh, sp.cosh)):
        if not U.Quantity(1, dim(e.args[0], env)).dimensionless:
            raise ValueError('transcendental of dimensional argument: %s' % e)
        return U.dimensionless
    raise ValueError('unhandled %s' % type(e))


def env_units():
    env = {}
    for f in M['fields']:
        u = unit_of(f['units'])
        env[f['name']] = u
        env[f['name'] + '_t'] = U.Quantity(1, u / U.s).to_base_units().units
        for c in 'xyz':
            env['grad_%s_%s' % (f['name'], c)] = U.Quantity(1, u / U.m).to_base_units().units
    for a in M['aux']:
        u = unit_of(a['units'])
        env[a['name']] = u
        for c in 'xyz':
            env['grad_%s_%s' % (a['name'], c)] = U.Quantity(1, u / U.m).to_base_units().units
    for p in M['params']:
        env[p['name']] = unit_of(p['units'])
    for c in 'xyz':
        env[c] = U.m.to_base_units() if hasattr(U.m, 'to_base_units') else U.Quantity(1, U.m).units
    env['t'] = U.Quantity(1, U.s).units
    return env


def same(a, b):
    return U.Quantity(1, a).dimensionality == U.Quantity(1, b).dimensionality


def check_units():
    env = env_units()
    bad = []
    for f in M['functions']:
        try:
            d = dim(P(f['expr']), env)
        except ValueError as ex:
            bad.append((f['name'], str(ex)[:120]))
            d = unit_of(f['units'])
        if not same(d, unit_of(f['units'])):
            bad.append((f['name'], 'declared %s, computed %s' % (f['units'], d)))
        env[f['name']] = unit_of(f['units'])
    # equations: each term of F0 and of every F1 component; F0 and F1/length must agree
    for k, e in M['equations'].items():
        F0 = P(e['F0'])
        terms = F0.args if F0.is_Add else [F0]
        d0 = [dim(tm, env) for tm in terms]
        F1 = e['F1']
        if isinstance(F1, str):
            F1 = [F1.replace('_i', '_x')]
        d1 = []
        for c in F1:
            ce = P(c)
            d1 += [dim(tm, env) for tm in (ce.args if ce.is_Add else [ce])]
        ref = d0[0]
        ok = all(same(d, ref) for d in d0) and all(same(U.Quantity(1, d / U.m).units, ref) for d in d1)
        print('UNITS: eq %-6s F0 terms %d, F1 terms %d, all consistent: %s ; F0 unit %s' % (k, len(d0), len(d1), ok, ref))
        if not ok:
            bad.append(('eq ' + k, [str(d) for d in d0], [str(d) for d in d1]))
    # resolution bounds and choices are lengths
    for p in M['params']:
        if 'resolution' in p:
            r = p['resolution']
            for x in r['bounds'] + [r['choice']]:
                if not same(dim(P(x), env), unit_of('m')):
                    bad.append(('resolution ' + p['name'], x))
    # contract maps
    for k, x in M['to_contract'].items():
        d = dim(P(x), env)
        want = {'ice_fraction': '1', 'gas_fraction': '1', 'T': 'K', 'rho_v': 'kg/m**3'}[k]
        if not same(d, unit_of(want)):
            bad.append(('to_contract ' + k, d))
    envb = dict(env)
    envb.update({'ice_fraction': U.dimensionless, 'gas_fraction': U.dimensionless, 'T': unit_of('K'), 'rho_v': unit_of('kg/m**3')})
    for f in M['fields']:
        for x in [M['from_contract'][f['name']], f['grain_value']]:
            if not same(dim(P(x), envb), unit_of(f['units'])):
                bad.append(('from_contract/grain ' + f['name'], x))
    print('UNITS: problems:', bad)


# ------------------------------------------------------------ S120 equality
def fexpand(name_list=None):
    """Substitute functions recursively into sympy expressions."""
    sub = {}
    for f in M['functions']:
        e = P(f['expr']).xreplace(sub)
        sub[sp.Symbol(f['name'])] = e
    return sub


def check_s120():
    sub = fexpand()
    S = sp.Symbol
    gx, gy, gz = S('grad_psi_s_x'), S('grad_psi_s_y'), S('grad_psi_s_z')
    px, py, pz = S('grad_phi_x'), S('grad_phi_y'), S('grad_phi_z')
    Npsi = gx**2 + gy**2 + gz**2 + S('delta_a')**2 / S('ell_s')**2
    Ge = (gx*px + gy*py + gz*pz) / Npsi
    De = S('D_v')*S('rho_vs')/(S('c_v')*S('rho_i'))
    chie = S('w_wt')*S('S_sh')*sp.Min(sp.Max(1 - S('pore_mask'), 0), 1)
    tau = S('tau_phi')
    # compare at the level of named functions (one substitution layer)
    defs = {f['name']: P(f['expr']) for f in M['functions']}
    r = []
    r.append(sp.simplify(defs['D_e'] - De) == 0)
    r.append(sp.simplify(defs['N_psi'] - Npsi) == 0)
    r.append(sp.simplify(defs['G_e'].subs(S('N_psi'), Npsi) - Ge) == 0)
    r.append(sp.simplify(defs['chi_e'] - chie) == 0)
    r.append(sp.simplify(defs['tau_e'].subs(S('D_e'), De) - S('xi_g')**2/De) == 0)
    for c, g in zip('xyz', (gx, gy, gz)):
        r.append(sp.simplify(defs['F_ex_' + c].subs({S('D_e'): De, S('chi_e'): chie, S('G_e'): Ge}) - tau*De*chie*Ge*g) == 0)
    eq = M['equations']['phi']
    F0_ref = S('w_wt')*tau*(S('phi_t') + S('G_lim')) + S('S_sh')*S('f_dw') - S('S_sh')*S('lam_c')*S('g_tl')*S('U_s') - S('F_wet')
    r.append(sp.simplify(P(eq['F0']) - F0_ref) == 0)
    for c, pc in zip('xyz', (px, py, pz)):
        r.append(sp.simplify(P(eq['F1']['xyz'.index(c)]) - (S('S_sh')*S('W')**2*pc + S('F_ex_' + c))) == 0)
    # other equations unchanged from S107
    same_eq = all(M['equations'][k] == OLD['equations'][k] for k in ('psi_s', 'rho_v', 'T_K'))
    print('S120: D_e, N_psi, G_e, chi_e, tau_e, F_ex_x/y/z, F0_phi, F1_phi x/y/z equal S120:', r, '; psi_s, rho_v, T_K equations unchanged from S107:', same_eq)
    # F_ex vanishes where pore_mask = 1
    print('S120: F_ex_x at pore_mask = 1 ->', sp.simplify(sub[S('F_ex_x')].subs(S('pore_mask'), 1)))
    # no relaxation / signed-distance terms: no new symbol in F0 of phi
    print('S120: F0 of phi identical to S107:', eq['F0'] == OLD['equations']['phi']['F0'])


# ------------------------------------------------------------ contract
def check_contract():
    S = sp.Symbol
    sub = fexpand()
    d = {f['name']: P(f['expr']) for f in M['functions']}
    water = sp.simplify(d['m_t'] - (S('rho_i')*d['f_ice'] + S('rho_v')*d['f_gas']))
    print('CONTRACT: m_t - (rho_i f_ice + rho_v f_gas) with f_ice = w phi, f_gas = w a_g:', water)
    # to_contract equals the functions f_ice, f_gas
    for k, fn in (('ice_fraction', 'f_ice'), ('gas_fraction', 'f_gas')):
        diff = sp.simplify(P(M['to_contract'][k]) - sub[S(fn)])
        print('CONTRACT: to_contract %s - %s (expanded) =' % (k, fn), diff)
    # numeric: excess, round trip, grain values
    import numpy as np
    pv = {p['name']: p['value'] for p in M['params'] if 'value' in p}
    pv.update({'ell_s': math.sqrt(pv['h_m']*pv['R_gmin']), 'xi_g': pv['h_m'], 'W': pv['h_m']})
    msh = pv['ell_s']/pv['xi_g']
    Sm = lambda ps: (2*min(max(ps, 0), .5))**msh*(1 - (2 - 2*max(min(ps, 1), .5))**msh/2)
    dw, da = pv['delta_w'], pv['delta_a']
    to = {k: sp.lambdify([S('psi_s'), S('phi'), S('rho_v'), S('T_K')], P(M['to_contract'][k]).subs({S(n): v for n, v in pv.items()}), 'math') for k in M['to_contract']}
    fr = {k: sp.lambdify([S('ice_fraction'), S('gas_fraction'), S('rho_v'), S('T')], P(M['from_contract'][k]).subs({S(n): v for n, v in pv.items()}), 'math') for k in M['from_contract']}
    maxex, maxsum, err_S, err_phi = 0, 0, 0, 0
    rng = np.random.default_rng(1)
    for _ in range(4000):
        ps, ph = rng.uniform(0, 1), rng.uniform(0, 1)
        fi, fg = to['ice_fraction'](ps, ph, 1e-3, 250), to['gas_fraction'](ps, ph, 1e-3, 250)
        w = dw + (1 - dw)*Sm(ps)
        maxex = max(maxex, fi + fg - w - da*w*ph)
        maxsum = max(maxsum, fi + fg - 1)
        psb, phb = fr['psi_s'](fi, fg, 1e-3, -23), fr['phi'](fi, fg, 1e-3, -23)
        err_S = max(err_S, abs(Sm(psb) - Sm(ps)))
        if Sm(ps) > 1e-9:
            err_phi = max(err_phi, abs(phb - ph))
    print('CONTRACT: max |f_ice+f_gas-w-delta_a w phi| = %.1e ; max (f_ice+f_gas-1) = %.3e (<= delta_a = %.0e)' % (abs(maxex), maxsum, da))
    print('CONTRACT: round trip max |S_m(psi_b)-S_m(psi)| = %.1e ; max |phi_b - phi| (S_m > 1e-9) = %.1e' % (err_S, err_phi))
    # harness inputs at a grain node and pore nodes
    for (fi, fg) in [(0, 0), (0, 1), (0.5, 0.5), (1, 0)]:
        print('CONTRACT: harness (ice, gas) = (%g, %g) -> psi_s %.6f, phi %.6f' % (fi, fg, fr['psi_s'](fi, fg, 1e-3, -23), fr['phi'](fi, fg, 1e-3, -23)))
    print('CONTRACT: grain values', {f['name']: f['grain_value'] for f in M['fields']})


# ------------------------------------------------------------ numbers
def rho_vs_K(T, pv):
    Pv = pv['P_1']*math.exp(pv['k_p0']/T + pv['k_p1'] + pv['k_p2']*T + pv['k_p3']*T**2 + pv['k_p4']*T**3 + pv['k_p5']*math.log(T/pv['T_1']))
    return pv['m_w']*Pv/(pv['k_B']*T)


def check_numbers():
    pv = {p['name']: p['value'] for p in M['params'] if 'value' in p}
    Thi = 273.15
    print('EXCESS: water carried by the a_g floor under ice, delta_a rho_vs(T_hi)/rho_i = %.2e' % (pv['delta_a']*rho_vs_K(Thi, pv)/pv['rho_i']))
    W = pv['h_m']; xi = pv['h_m']
    out = []
    worst = (0, None)
    for TC in (-80, -40, 0):
        T = TC + 273.15
        for ac in (1e-4, 1e-3, 1.0):
            rvs = rho_vs_K(T, pv)
            Dv = pv['D_wa0']*(T/pv['T_wa0'])**pv['n_wa']
            beta = math.sqrt(2*math.pi*pv['m_w']/(pv['k_B']*T))/ac
            d0 = pv['gamma_iv']*pv['m_w']/(pv['rho_i']*pv['k_B']*T)
            a_e = pv['a_k'] - math.pi*pv['delta_a']/4
            tS = W**2*(pv['rho_i']*beta + a_e*(pv['rho_i'] - rvs)*W/Dv)/(rvs*d0)
            De = Dv*rvs/(pv['c_v']*pv['rho_i'])
            for Q, lab in ((1.0, 'Q=1'), (1.26596, 'Q=Qmax')):
                r = tS/Q*De/W**2
                if lab == 'Q=1':
                    out.append('(%d C, %g) %.2e' % (TC, ac, r))
                    if r > worst[0]:
                        worst = (r, (TC, ac))
    print('STIFF: tau_phi D_e/W^2 at Q = 1:', '; '.join(out))
    print('STIFF: worst', '%.2e' % worst[0], 'at (T C, alpha_c) =', worst[1])
    # c_v bounds of S120 at the model values
    k_n, eps_n, eps_e, Qmax = 0.3161, 0.25, 0.1, 1.26596
    d0lo = pv['gamma_iv']*pv['m_w']/(pv['rho_i']*pv['k_B']*193.15)
    a_e = pv['a_k'] - math.pi*pv['delta_a']/4
    ub = eps_e*a_e*(1 - rho_vs_K(273.15, pv)/pv['rho_i'])*W**3/(Qmax*xi**2*d0lo)
    print('CV: bounds [%.3f, %.3f], c_v = %g inside: %s' % (k_n/eps_n, ub, pv['c_v'], k_n/eps_n <= pv['c_v'] <= ub))


# ------------------------------------------------------------ provenance
def forms(v):
    out = {repr(v)}
    for fmt in ['%g', '%.1e', '%.2e', '%.3e', '%.4e', '%.5e', '%.6e', '%.7e', '%.8e', '%.4g', '%.5g', '%.6g', '%.7g', '%.8g', '%.9g']:
        s = fmt % v
        out |= {s, s.replace('e-0', 'e-').replace('e+0', 'e').replace('e+', 'e')}
    if v == int(v):
        out.add(str(int(v)))
    return out


def check_provenance():
    bad = []
    for p in M['params']:
        if 'source' in p:
            s = p['source']
            if s not in TXT:
                bad.append((p['name'], s, 'not an input'))
                continue
            if not any(re.search(r'(?<![0-9.])' + re.escape(f) + r'(?![0-9])', TXT[s]) for f in forms(p['value'])):
                bad.append((p['name'], s, 'number not found'))
        if 'resolution' in p:
            for s in p['resolution']['derived_in']:
                if s not in TXT:
                    bad.append((p['name'], s, 'derived_in not an input'))
    pj = open('inputs/parameters.json').read()
    nosrc = [p['name'] for p in M['params'] if 'value' in p and 'source' not in p and not any(re.search(r'(?<![0-9.])' + re.escape(f) + r'(?![0-9])', pj) for f in forms(p['value']))]
    print('PROV: params with source failing:', bad)
    print('PROV: value params without source whose number is not in parameters.json:', nosrc)
    # functions that depend on a resolution length: named in an input derivation?
    res = {p['name'] for p in M['params'] if 'resolution' in p}
    syms = set()
    for s in STEPS:
        syms |= {y['name'] for y in json.load(open(f'inputs/{s}_answer.json'))['symbols']}
    dep = {}
    for f in M['functions']:
        fs = {str(x) for x in P(f['expr']).free_symbols}
        dep[f['name']] = bool(fs & res) or any(dep.get(n, False) for n in fs)
    missing = [n for n, d in dep.items() if d and n not in syms]
    notnamed = [n for n in dep if n not in syms]
    print('PROV: functions depending on a resolution length:', sum(dep.values()), '; not named in an input derivation:', missing)
    print('PROV: functions not named in any input derivation (any dependence):', notnamed)


def check_diff():
    po = {p['name']: p for p in OLD['params']}
    pn = {p['name']: p for p in M['params']}
    ch = [n for n in pn if n in po and {k: v for k, v in pn[n].items() if k not in ('source', 'description')} != {k: v for k, v in po[n].items() if k not in ('source', 'description')}]
    fo = {f['name']: f['expr'] for f in OLD['functions']}
    fn = {f['name']: f['expr'] for f in M['functions']}
    print('DIFF: params added', sorted(set(pn) - set(po)), 'removed', sorted(set(po) - set(pn)), 'value/units changed', ch)
    print('DIFF: functions added', [n for n in fn if n not in fo], 'removed', [n for n in fo if n not in fn],
          'changed', [n for n in fn if n in fo and fn[n] != fo[n]])
    print('DIFF: fields bounds/test_range unchanged:', all({k: v for k, v in a.items() if k in ('name', 'units', 'bounds', 'test_range')} == {k: v for k, v in b.items() if k in ('name', 'units', 'bounds', 'test_range')} for a, b in zip(M['fields'], OLD['fields'])))


if __name__ == '__main__':
    check_schema()
    check_schema_manual()
    check_names()
    check_units()
    check_s120()
    check_contract()
    check_numbers()
    check_provenance()
    check_diff()
