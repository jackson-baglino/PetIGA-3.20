"""Checks of model.json: schema, names, units (pint), equations vs derivations (SymPy), contract maps, bounds."""
import json, os, math, random
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
M = json.load(open(os.path.join(HERE, '..', 'model.json')))
FUN = {'exp': sp.exp, 'log': sp.log, 'sqrt': sp.sqrt, 'tanh': sp.tanh, 'sinh': sp.sinh, 'cosh': sp.cosh,
       'sin': sp.sin, 'cos': sp.cos, 'Abs': sp.Abs, 'Max': sp.Max, 'Min': sp.Min, 'pi': sp.pi}
FIELDS = [f['name'] for f in M['fields']]
PNAMES = [p['name'] for p in M['params']]
FNAMES = [f['name'] for f in M['functions']]


def base_names():
    s = set(PNAMES) | {'x', 'y', 'z', 't', 'pore_mask'}
    for a in M['aux']:
        for c in ['', '_x', '_y', '_z']:
            s.add('grad_' + a['name'] + c if c else a['name'])
    for f in FIELDS:
        s |= {f, f + '_t', 'grad_%s_x' % f, 'grad_%s_y' % f, 'grad_%s_z' % f}
    return s


def parse(e):
    loc = dict(FUN)
    for n in base_names() | set(FNAMES) | {'ice_fraction', 'gas_fraction', 'T', 'rho_v', 'grad_T_K_i'}:
        loc[n] = sp.Symbol(n)
    return sp.sympify(e, locals=loc)


def check_schema():
    try:
        import jsonschema
        sch = json.load(open(os.path.join(HERE, '..', 'inputs', 'model_format.schema.json')))
        jsonschema.validate(M, sch)
        print('SCHEMA: valid')
    except ImportError:
        print('SCHEMA: jsonschema not installed; skipped')


def check_names():
    known = base_names()
    bad = []
    for f in M['functions']:
        free = {str(s) for s in parse(f['expr']).free_symbols}
        bad += [(f['name'], n) for n in free - known]
        known.add(f['name'])
    for k, eq in M['equations'].items():
        F1 = eq['F1']
        exprs = [eq['F0']] + (F1 if isinstance(F1, list) else [F1.replace('_i', '_x')])
        for i, e in enumerate(exprs):
            free = {str(s) for s in parse(e).free_symbols}
            bad += [(k, n) for n in free - known]
            if i > 0 and any(n.endswith('_t') and n[:-2] in FIELDS for n in free):
                bad.append((k, 'time derivative in F1'))
    reserved = [n for n in PNAMES + FNAMES + FIELDS if n in ('e', 'E', 'I', 'N', 'S', 'Q', 'O', 'T', 't', 'x', 'y', 'z', 'pi', 'beta', 'gamma', 'lambda')]
    # F1 of functions with time derivatives
    print('NAMES: undeclared/illegal', bad, '; reserved', reserved, '; fields', FIELDS)


# ---------------- units with pint ----------------
import pint
U = pint.UnitRegistry()
Q_ = U.Quantity


def unit_env(state):
    env = {}
    for p in M['params']:
        env[p['name']] = Q_(state.get(p['name'], p.get('value', 1.0)), p['units'])
    for f in M['fields']:
        u = U(f['units'])
        v = state[f['name']]
        env[f['name']] = Q_(v, f['units'])
        env[f['name'] + '_t'] = Q_(v * 1e-3, f['units']) / U.s
        for c in 'xyz':
            env['grad_%s_%s' % (f['name'], c)] = Q_(v * 1e5 * (1 + 0.3 * 'xyz'.index(c)), f['units']) / U.m
    env['pore_mask'] = Q_(1.0, '')
    for c in 'xyz':
        env['grad_pore_mask_' + c] = Q_(1e5, '1/m')
    return env


def ev(e, env):
    if isinstance(e, sp.Symbol):
        return env[str(e)]
    if e.is_Number or e == sp.pi:
        return Q_(float(e), '')
    if isinstance(e, sp.Add):
        terms = [ev(a, env) for a in e.args]
        out = terms[0]
        for tm in terms[1:]:
            out = out + tm  # raises on mismatched units
        return out
    if isinstance(e, sp.Mul):
        out = Q_(1.0, '')
        for a in e.args:
            out = out * ev(a, env)
        return out
    if isinstance(e, sp.Pow):
        b = ev(e.args[0], env)
        x = ev(e.args[1], env)
        assert x.dimensionless, 'exponent with units'
        xm = float(x.to('').magnitude)
        if b.dimensionless:
            return Q_(float(b.to('').magnitude) ** xm, '')
        return b ** xm
    if isinstance(e, (sp.Max, sp.Min)):
        vals = [ev(a, env) for a in e.args]
        # a bare 0 carries any unit (it is the zero of every quantity)
        nz = [v for a, v in zip(e.args, vals) if not (a.is_Number and a == 0)]
        u0 = nz[0].units
        vals = [v if not (a.is_Number and a == 0) else Q_(0.0, u0) for a, v in zip(e.args, vals)]
        mags = [v.to(u0).magnitude for v in vals]
        return Q_((max if isinstance(e, sp.Max) else min)(mags), u0)
    if isinstance(e, sp.Abs):
        v = ev(e.args[0], env)
        return abs(v)
    f = {sp.exp: math.exp, sp.log: math.log, sp.cos: math.cos, sp.sin: math.sin, sp.tanh: math.tanh}
    for k, fn in f.items():
        if isinstance(e, k):
            v = ev(e.args[0], env)
            assert v.dimensionless, '%s of dimensional %s' % (k, v)
            return Q_(fn(float(v.to('').magnitude)), '')
    raise ValueError('unhandled %s' % e)


STATE = {'temp0': -40.0, 'alpha_c': 1e-3, 'theta': math.pi / 2, 'W': 1.5e-7, 'xi_g': 1.5e-7, 'ell_s': 6.124e-7,
         'psi_s': 0.8, 'phi': 0.4, 'rho_v': 1.3e-4, 'T_K': 233.15}


def check_units():
    env = unit_env(STATE)
    bad = []
    for f in M['functions']:
        v = ev(parse(f['expr']), env)
        if v.dimensionality != U(f['units']).dimensionality:
            bad.append((f['name'], str(v.units), f['units']))
        env[f['name']] = v
    res = {}
    for k, eq in M['equations'].items():
        F0 = ev(parse(eq['F0']), env)
        F1 = eq['F1']
        comps = F1 if isinstance(F1, list) else [F1.replace('_i', '_' + c) for c in 'xyz']
        F1v = [ev(parse(c), env) for c in comps]
        divu = (F1v[0] / U.m)
        ok = F0.dimensionality == divu.dimensionality and all(c.dimensionality == F1v[0].dimensionality for c in F1v)
        res[k] = (str(F0.to_base_units().units), ok)
    print('UNITS: functions mismatched', bad, '; equations (F0 units, F0 ~ div F1):', res)
    return env


def check_values():
    env = unit_env(STATE)
    for f in M['functions']:
        env[f['name']] = ev(parse(f['expr']), env)
    show = ['T_0', 'm_sh', 'rho_vs', 'D_v', 'd_0', 'C_g', 'eps_rho', 'lam_c', 'tau_S041', 'tau_phi', 'S_sh', 'w_wt', 'k_v', 'C_v']
    print('VALUES at -40 C:', ' ; '.join('%s=%.4g %s' % (n, env[n].magnitude, env[n].units) for n in show))


# ------------- symbolic checks against the derivations -------------
def check_storage():
    t = sp.Symbol('t')
    phi, rv, TK, ps = [sp.Function(n)(t) for n in ('phi', 'rho_v', 'T_K', 'psi_s')]
    sub = {}
    fdef = {f['name']: f['expr'] for f in M['functions']}
    syms = {n: sp.Symbol(n) for n in PNAMES}
    # build expressions on the interior branch (0<phi<1, 1/2<psi_s<1): explicit forms
    m = sp.Symbol('m_sh', positive=True)
    dw, da, ri, rvs = syms['delta_w'], syms['delta_a'], syms['rho_i'], None
    S = 1 - (2 - 2 * ps) ** m / 2
    w = dw + (1 - dw) * S
    ag = da + (1 - da) * (1 - phi)
    mt = w * (ri * phi + ag * rv)
    loc = {'phi': phi, 'rho_v': rv, 'T_K': TK, 'phi_t': phi.diff(t), 'rho_v_t': rv.diff(t), 'T_K_t': TK.diff(t),
           'psi_s_t': ps.diff(t), 'w_wt': w, 'a_g': ag, 'dS_sh': S.diff(ps) if False else m * (2 - 2 * ps) ** (m - 1),
           'delta_w': dw, 'delta_a': da, 'rho_i': ri}
    wdt = sp.sympify(fdef['w_dt'], locals={**{k: v for k, v in loc.items()}, **syms})
    loc['w_dt'] = wdt
    dm = sp.sympify(fdef['dm_dt'], locals={**syms, **loc})
    r1 = sp.simplify(dm - mt.diff(t))
    Cg, ci, cr, rr, L, T0 = [syms[n] if n in syms else sp.Symbol(n) for n in ('C_g', 'c_i', 'c_r', 'rho_r', 'L_sub', 'T_0')]
    Cv = ci * ri * w * phi + Cg * w * (1 - phi) + cr * rr * (1 - w)
    et = Cv * (TK - T0) + L * w * ag * rv
    loc.update({'C_v': Cv, 'C_g': Cg, 'T_0': T0, 'L_sub': L})
    dC = sp.sympify(fdef['dC_dt'], locals={**syms, **loc})
    loc['dC_dt'] = dC
    de = sp.sympify(fdef['de_dt'], locals={**syms, **loc})
    r2 = sp.simplify(de - et.diff(t))
    r3 = sp.simplify((de - L * dm) - (Cv * TK.diff(t) + (TK - T0) * Cv.diff(t) - L * ri * (w * phi).diff(t)))
    # numerical evaluation at random points (simplify cannot always close these)
    random.seed(3)
    mx = [0.0, 0.0, 0.0]
    for _ in range(20):
        vals = {}
        for fn_, nm in ((phi, 'p'), (rv, 'r'), (TK, 'T'), (ps, 's')):
            base = {'p': random.uniform(.05, .95), 'r': random.uniform(1e-6, 1e-3), 'T': random.uniform(193, 273), 's': random.uniform(.55, .95)}[nm]
            vals[fn_.diff(t)] = random.uniform(-1, 1) * base
            vals[fn_] = base
        num = {m: random.uniform(1.5, 6), dw: 1e-6, da: 1e-5, ri: 919, Cg: 1500, ci: 1960, cr: 840, rr: 2900, L: 2.83e6, T0: 230}
        for i, r in enumerate((r1, r2, r3)):
            sc = 2.83e6 * 919 if i else 919.0
            val = float(r.subs(vals).subs(num).evalf())
            mx[i] = max(mx[i], abs(val) / sc)
    print('STORAGE: max relative |dm_dt - d_t m_t|, |de_dt - d_t e_t|, |(de_dt - L dm_dt) - (d_t C_t - L rho_i d_t(w phi))| over 20 random states (psi_s_t != 0 included):',
          ['%.1e' % v for v in mx])


def check_equations():
    # compare F0 - div F1 (1D, x) with S078 residuals written by hand from S078 S3/S12
    x = sp.Symbol('x')
    fdef = [(f['name'], f['expr']) for f in M['functions']]
    names = ['phi', 'rho_v', 'T_K', 'psi_s', 'pore_mask']
    fx = {n: sp.Function(n)(x) for n in names}
    loc = dict(FUN)
    for n in PNAMES:
        loc[n] = sp.Symbol(n)
    for n in names:
        loc[n] = fx[n]
        loc['grad_%s_x' % n] = fx[n].diff(x)
        loc['grad_%s_y' % n] = 0
        loc['grad_%s_z' % n] = 0
    for n in ('phi', 'rho_v', 'T_K', 'psi_s'):
        loc[n + '_t'] = sp.Symbol(n + '_t')
    for n, e in fdef:
        loc[n] = sp.sympify(e, locals=loc)
    eq = M['equations']
    res = {}
    # mass: S078 R_m = -dm/dt - d/dx(S J_x)  ->  F0 - dF1/dx = -R_m
    F0 = sp.sympify(eq['rho_v']['F0'], locals=loc); F1 = sp.sympify(eq['rho_v']['F1'][0], locals=loc)
    Rm = -loc['dm_dt'] - (loc['S_sh'] * loc['J_x']).diff(x)
    res['rho_v'] = sp.simplify((F0 - F1.diff(x)) + Rm) == 0
    F0 = sp.sympify(eq['T_K']['F0'], locals=loc); F1 = sp.sympify(eq['T_K']['F1'][0], locals=loc)
    Re = -loc['de_dt'] - (-loc['k_v'] * fx['T_K'].diff(x) + loc['L_sub'] * loc['S_sh'] * loc['J_x']).diff(x)
    res['T_K'] = sp.simplify((F0 - F1.diff(x)) + Re) == 0
    F0 = sp.sympify(eq['phi']['F0'], locals=loc); F1 = sp.sympify(eq['phi']['F1'].replace('_i', '_x'), locals=loc)
    W = loc['W']; ph = fx['phi']; S = loc['S_sh']
    Rphi = (loc['w_wt'] * loc['tau_phi'] * (loc['phi_t'] + loc['G_lim']) - (S * W ** 2 * ph.diff(x)).diff(x)
            + S * 2 * ph * (1 - ph) * (1 - 2 * ph) - 30 * S * loc['lam_c'] * ph ** 2 * (1 - ph) ** 2 * loc['U_s']
            - sp.sqrt(2) * W * sp.cos(loc['theta']) * ph * (1 - ph) * loc['gpsi_n'])
    d = (F0 - F1.diff(x)) - Rphi.subs(loc['c_g'], 30)
    res['phi'] = sp.simplify(d.subs(loc['c_g'], 30)) == 0
    F0 = sp.sympify(eq['psi_s']['F0'], locals=loc); F1 = sp.sympify(eq['psi_s']['F1'].replace('_i', '_x'), locals=loc)
    res['psi_s'] = sp.simplify((F0 - F1.diff(x)) - (fx['psi_s'] - fx['pore_mask'] - (loc['ell_s'] ** 2 * fx['psi_s'].diff(x)).diff(x))) == 0
    # flux components against S078 J_x
    Dv, ag, T = loc['D_v'], loc['a_g'], fx['T_K']
    g = (fx['rho_v'] * T).diff(x)
    N = ph.diff(x) ** 2 + loc['delta_a'] ** 2 / W ** 2
    Jref = -Dv / T * (ag * g + (1 - ag) * ph.diff(x) * (ph.diff(x) * g / N))
    res['J_x'] = sp.simplify(loc['J_x'] - Jref) == 0
    # S087 forms of lam_c and tau_S041
    kB, rho_i, gam, mw = loc['k_B'], loc['rho_i'], loc['gamma_iv'], loc['m_w']
    lam87 = sp.sqrt(2) * W * rho_i * kB * T / (6 * gam * mw)
    tau87 = W ** 2 * rho_i * kB * T * (rho_i * loc['beta_sub'] + loc['a_e'] * (rho_i - loc['rho_vs']) * W / Dv) / (loc['rho_vs'] * gam * mw)
    res['lam_c'] = sp.simplify(loc['lam_c'] - lam87) == 0
    res['tau_S041'] = sp.simplify(loc['tau_S041'] - tau87) == 0
    print('EQUATIONS equal S078/S087 forms:', res)


# ------------- contract maps -------------
def evalf(e, env):
    return float(parse(e).subs(env).evalf()) if not isinstance(e, (int, float)) else float(e)


def numenv(extra):
    env = {sp.Symbol(p['name']): p['value'] for p in M['params'] if 'value' in p}
    env.update({sp.Symbol('W'): 1.5e-7, sp.Symbol('xi_g'): 1.5e-7, sp.Symbol('ell_s'): math.sqrt(1.5e-7 * 2.5e-6)})
    env.update({sp.Symbol(k): v for k, v in extra.items()})
    return env


def check_contract():
    tc, fc = M['to_contract'], M['from_contract']
    nonfinite = []
    for pm in (0.0, 1e-12, 1e-6, 1e-3, 0.5, 1.0):
        for sh in (0.0, 0.5, 1.0):
            env = numenv({'ice_fraction': sh * pm, 'gas_fraction': (1 - sh) * pm, 'T': -40.0, 'rho_v': 1.3e-4, 'pore_mask': pm})
            for k, e in fc.items():
                v = evalf(e, env)
                if not math.isfinite(v):
                    nonfinite.append((pm, sh, k))
    # round trips
    random.seed(1)
    e1 = e2 = 0.0
    for _ in range(20):
        st = {'psi_s': random.uniform(0.02, 0.98), 'phi': random.uniform(0, 1), 'rho_v': 1e-4, 'T_K': 230.0}
        env = numenv(st)
        c = {k: evalf(e, env) for k, e in tc.items()}
        env2 = numenv({**c})
        back = {k: evalf(e, env2) for k, e in fc.items()}
        e1 = max(e1, max(abs(back[k] - st[k]) for k in st))
        pm = random.choice([0.0, 1e-12, 1e-6, 1e-3, 0.5, 1.0]); sh = random.uniform(0, 1)
        cin = {'ice_fraction': sh * pm, 'gas_fraction': (1 - sh) * pm, 'T': -30.0, 'rho_v': 1e-4}
        env = numenv(cin)
        flds = {k: evalf(e, env) for k, e in fc.items()}
        env2 = numenv(flds)
        cout = {k: evalf(e, env2) for k, e in tc.items()}
        e2 = max(e2, max(abs(cout[k] - cin[k]) for k in cin))
    # grain values equal the maps at pore fraction 0
    env = numenv({'ice_fraction': 0.0, 'gas_fraction': 0.0, 'T': -40.0, 'rho_v': 0.0})
    gv = {f['name']: (f['grain_value'], evalf(fc[f['name']], env)) for f in M['fields'] if 'grain_value' in f}
    uses_mask = {k: 'pore_mask' in e for k, e in list(tc.items()) + list(fc.items())}
    print('CONTRACT: non-finite', nonfinite, '; max |back(fwd)-id| = %.2e ; max |fwd(back)-id| = %.2e' % (e1, e2),
          '; grain_value vs map at 0:', gv, '; maps using pore_mask:', [k for k, v in uses_mask.items() if v])


def check_bounds():
    out = []
    for p in M['params']:
        if 'resolution' not in p:
            continue
        r = p['resolution']
        worst = []
        for T0 in (-80.0, -40.0, 0.0):
            for th in (20, 45, 90, 135, 160):
                for a in (1e-4, 1e-3, 1.0):
                    env = numenv({'temp0': T0, 'theta': th * math.pi / 180, 'alpha_c': a})
                    lo, hi = evalf(r['bounds'][0], env), evalf(r['bounds'][1], env)
                    ch = evalf(r['choice'], env)
                    worst.append((lo <= ch * (1 + 1e-12)) and (ch <= hi))
        env = numenv({'temp0': -40.0, 'theta': math.pi / 9, 'alpha_c': 1e-3})
        out.append('%s choice %.4g in [%.4g, %.4g] at 20 deg: all conditions ok=%s' % (
            p['name'], evalf(r['choice'], env), evalf(r['bounds'][0], env), evalf(r['bounds'][1], env), all(worst)))
    env = numenv({})
    h = min(evalf(p['resolution']['choice'], env) / p['resolution']['elements_per_length'] for p in M['params'] if 'resolution' in p)
    print('BOUNDS:', ' ; '.join(out), '; mesh h = min choice/epl = %.4g m -> %d x %d elements' % (h, round(90e-6 / h), round(48e-6 / h)))


def check_test_ranges():
    # guards inactive at test-range corners for each temp0
    acts = []
    for T0 in (-80.0, -40.0, 0.0):
        env = numenv({'temp0': T0})
        rng = {f['name']: [evalf(v, env) for v in f['test_range']] for f in M['fields']}
        for ps in rng['psi_s']:
            for ph in rng['phi']:
                for rv in rng['rho_v']:
                    for TK in rng['T_K']:
                        e = numenv({'temp0': T0, 'psi_s': ps, 'phi': ph, 'rho_v': rv, 'T_K': TK, 'alpha_c': 1e-3, 'theta': 1.0})
                        loc = {}
                        for f in M['functions']:
                            if f['name'] in ('G_lim', 'w_dt', 'gpsi_n', 'F_wet', 'N_pr', 'G_n', 'dm_dt', 'dC_dt', 'de_dt') or f['name'].startswith(('J_', 'grT')):
                                continue
                            v = float(parse(f['expr']).subs(loc).subs(e).evalf())
                            loc[sp.Symbol(f['name'])] = v
                        lc, U_ = loc[sp.Symbol('lam_c')], loc[sp.Symbol('U_s')]
                        if abs(lc * U_) >= 0.5: acts.append(('s_bar', T0))
                        rvs = loc[sp.Symbol('rho_vs')]
                        if rv < loc[sp.Symbol('rho_fl')] or rv < 1e-3 * rvs: acts.append(('G_lim', T0))
                        for f in M['fields']:
                            b = f.get('bounds')
                            if b:
                                v = {'psi_s': ps, 'phi': ph, 'rho_v': rv}[f['name']]
                                if not (evalf(b[0], e) < v < evalf(b[1], e)): acts.append(('bounds', f['name']))
    print('TESTRANGE: corners checked over temp0 in -80,-40,0; guards/bounds active:', acts)


if __name__ == '__main__':
    check_schema()
    check_names()
    check_units()
    check_values()
    check_storage()
    check_equations()
    check_contract()
    check_bounds()
    check_test_ranges()
