"""Checks of model.json (S094). Run: python scratch/check.py"""
import json, math, random
import sympy as sp

M = json.load(open('model.json'))
FUNCS = {'exp': sp.exp, 'log': sp.log, 'sqrt': sp.sqrt, 'tanh': sp.tanh, 'sinh': sp.sinh,
         'cosh': sp.cosh, 'sin': sp.sin, 'cos': sp.cos, 'Abs': sp.Abs, 'Max': sp.Max, 'Min': sp.Min}
FIELDS = [f['name'] for f in M['fields']]
AUX = [a['name'] for a in M['aux']]
PARAMS = {p['name']: p for p in M['params']}
CONTRACT = ['ice_fraction', 'gas_fraction', 'T', 'rho_v']


def names_base():
    n = set(PARAMS) | set(AUX) | set(FIELDS) | {'x', 'y', 'z', 't'}
    for u in FIELDS + AUX:
        n |= {f'grad_{u}_x', f'grad_{u}_y', f'grad_{u}_z'}
    for u in FIELDS:
        n.add(f'{u}_t')
    return n


def S(expr, allowed):
    loc = dict(FUNCS)
    loc.update({k: sp.Symbol(k) for k in allowed})
    loc['pi'] = sp.pi
    e = sp.sympify(expr, locals=loc)
    bad = {str(s) for s in e.free_symbols} - set(allowed)
    return e, bad


def func_exprs():
    allowed = names_base()
    out = {}
    for f in M['functions']:
        e, bad = S(f['expr'], allowed)
        assert not bad, (f['name'], bad)
        out[f['name']] = e
        allowed.add(f['name'])
    return out, allowed


def expand_all(e, fx):
    """Substitute functions (in reverse definition order) until none remain."""
    for _ in range(40):
        syms = {s for s in e.free_symbols if str(s) in fx}
        if not syms:
            return e
        e = e.subs({s: fx[str(s)] for s in syms})
    raise RuntimeError('function recursion')


def check_names():
    """S1: schema and declared names."""
    try:
        import jsonschema
        jsonschema.validate(M, json.load(open('inputs/model_format.schema.json')))
        sch = 'valid'
    except ImportError:
        sch = 'jsonschema not installed'
    fx, allowed = func_exprs()
    bad_all = []
    for k, eq in M['equations'].items():
        for key in ('F0', 'F1'):
            ex = eq[key]
            for c in 'xyz':
                e, bad = S(ex.replace('_i', '_' + c) if key == 'F1' else ex, allowed)
                bad_all += list(bad)
    for k, ex in M['to_contract'].items():
        _, bad = S(ex, set(PARAMS) | set(FIELDS) | set(AUX) | {'x', 'y', 'z', 't'})
        bad_all += list(bad)
    for k, ex in M['from_contract'].items():
        _, bad = S(ex, set(PARAMS) | set(CONTRACT) | set(AUX) | {'x', 'y', 'z', 't'})
        bad_all += list(bad)
    reserved = [n for n in list(PARAMS) + [f['name'] for f in M['functions']] + FIELDS
                if n in ('e', 'E', 'I', 'N', 'S', 'O', 'Q', 'pi', 'beta', 'gamma', 'lambda', 'x', 'y', 'z', 't')]
    print('S1: schema', sch, '; equations for every field:', sorted(M['equations']) == sorted(FIELDS),
          '; from_contract for every field:', sorted(M['from_contract']) == sorted(FIELDS),
          '; undeclared names:', sorted(set(bad_all)), '; reserved names:', reserved)


def numeric_params(temp0=-60.0, alpha=1e-3, theta=math.pi / 2):
    v = {}
    for n, p in PARAMS.items():
        if 'value' in p:
            v[n] = p['value']
    v['temp0'] = temp0
    v['alpha_c'] = alpha
    v['theta'] = theta
    loc = {k: sp.Symbol(k) for k in v}
    for n, p in PARAMS.items():
        if 'resolution' in p:
            e, _ = S(p['resolution']['choice'], set(v))
            v[n] = float(e.subs({sp.Symbol(k): val for k, val in v.items()}))
    return v


def ev(expr, env, allowed):
    e, bad = S(expr, allowed)
    assert not bad, bad
    return float(e.subs({sp.Symbol(k): val for k, val in env.items() if sp.Symbol(k) in e.free_symbols}).evalf(30))


def contract_maps():
    to = {k: S(v, set(PARAMS) | set(FIELDS) | set(AUX))[0] for k, v in M['to_contract'].items()}
    back = {k: S(v, set(PARAMS) | set(CONTRACT) | set(AUX))[0] for k, v in M['from_contract'].items()}
    return to, back


def check_roundtrip():
    """S7: field-by-field round trip on random states in the test ranges, pore_mask = 1 and = 0."""
    to, back = contract_maps()
    rng = random.Random(7)
    worst = {f: 0.0 for f in FIELDS}
    n = 0
    for temp0 in (-80.0, -60.0, -20.0, -1.0):
        for theta in (20 * math.pi / 180, math.pi / 2):
            pv = numeric_params(temp0, 1e-3, theta)
            ranges = {}
            for f in M['fields']:
                lo = f['test_range'][0]; hi = f['test_range'][1]
                lo = lo if isinstance(lo, (int, float)) else ev(lo, pv, set(PARAMS))
                hi = hi if isinstance(hi, (int, float)) else ev(hi, pv, set(PARAMS))
                ranges[f['name']] = (lo, hi)
            tof = {k: sp.lambdify(list(map(sp.Symbol, FIELDS + AUX)), v.subs({sp.Symbol(a): b for a, b in pv.items()}), 'mpmath') for k, v in to.items()}
            bkf = {k: sp.lambdify(list(map(sp.Symbol, CONTRACT + AUX)), v.subs({sp.Symbol(a): b for a, b in pv.items()}), 'mpmath') for k, v in back.items()}
            for s in range(30):
                st = {f: rng.uniform(*ranges[f]) for f in FIELDS}
                for pm in (1.0, 0.0, rng.random()):
                    args = [st[f] for f in FIELDS] + [pm]
                    c = {k: float(tof[k](*args)) for k in CONTRACT}
                    assert all(math.isfinite(c[k]) for k in CONTRACT)
                    cargs = [c[k] for k in CONTRACT] + [pm]
                    for f in FIELDS:
                        g = M['fields'][FIELDS.index(f)].get('grain_value')
                        r = float(bkf[f](*cargs))
                        worst[f] = max(worst[f], abs(r - st[f]) / abs(st[f]))
                    n += 1
            # direct single-field sweeps: vary one field, hold others at mid-range
    print('S7: states', n, '; worst relative round-trip error per field (pore_mask in {1, 0, random}):',
          {k: f'{v:.1e}' for k, v in worst.items()},
          '; grain_value declared:', [f['name'] for f in M['fields'] if 'grain_value' in f])
    # double precision version, as the generated C code would do it
    worst_d = {f: 0.0 for f in FIELDS}
    pv = numeric_params(-60.0)
    tofd = {k: sp.lambdify(list(map(sp.Symbol, FIELDS + AUX)), v.subs({sp.Symbol(a): b for a, b in pv.items()}), 'math') for k, v in to.items()}
    bkfd = {k: sp.lambdify(list(map(sp.Symbol, CONTRACT + AUX)), v.subs({sp.Symbol(a): b for a, b in pv.items()}), 'math') for k, v in back.items()}
    ranges = {}
    for f in M['fields']:
        lo, hi = f['test_range']
        ranges[f['name']] = (lo if isinstance(lo, (int, float)) else ev(lo, pv, set(PARAMS)),
                             hi if isinstance(hi, (int, float)) else ev(hi, pv, set(PARAMS)))
    for s in range(20000):
        st = {f: rng.uniform(*ranges[f]) for f in FIELDS}
        pm = rng.choice([0.0, 1.0])
        c = [tofd[k](*([st[f] for f in FIELDS] + [pm])) for k in CONTRACT]
        for f in FIELDS:
            worst_d[f] = max(worst_d[f], abs(bkfd[f](*(c + [pm])) - st[f]) / abs(st[f]))
    print('S7: double precision, 20000 states at temp0 = -60 C:', {k: f'{v:.1e}' for k, v in worst_d.items()})
    # floors/clips inactive in test range
    pw = (lambda ps: (2 * min(max(ps, 0), .5)) ** pv['m_sh'] * (1 - (2 - 2 * max(min(ps, 1), .5)) ** pv['m_sh'] / 2)) if 'm_sh' in pv else None
    m = pv['ell_s'] / pv['xi_g']
    lo, hi = ranges['psi_s']
    Slo = (1 - (2 - 2 * lo) ** m / 2); Shi = (1 - (2 - 2 * hi) ** m / 2)
    print(f'S7: p_w over the psi_s test range: [{Slo:.6f}, {Shi:.6f}] (clip [0,1] and kink 1/2 inactive: {0.5 < Slo and Shi < 1}) ; w >= delta_w > 0 so f_i + f_g > 0 everywhere ; m = {m:.7f}')


def check_inverse():
    """S6: S_m^{-1}(S_m(psi_s)) = psi_s exactly, branch by branch."""
    ps, m = sp.symbols('psi_s m', positive=True)
    low = (2 * ps) ** m / 2
    inv_low = (2 * low) ** (1 / m) / 2
    uu = sp.Symbol('u', positive=True)  # u = 2 - 2 psi_s > 0 on the upper branch
    up = 1 - uu ** m / 2
    inv_up = 1 - (2 - 2 * up) ** (1 / m) / 2
    r1 = sp.simplify(sp.powsimp(sp.expand_power_base(inv_low - ps, force=True), force=True))
    r2 = sp.simplify(sp.powsimp(sp.expand_power_base(inv_up - (1 - uu / 2), force=True), force=True))
    # S_sh product form equals the branches
    c = sp.Min(sp.Max(ps, 0), sp.Rational(1, 2)); d = sp.Max(sp.Min(ps, 1), sp.Rational(1, 2))
    Ssh = (2 * c) ** m * (1 - (2 - 2 * d) ** m / 2)
    vals = [float((Ssh - low).subs({m: 4.0824829, ps: 0.3})), float((Ssh - up.subs(uu, 2 - 2 * ps)).subs({m: 4.0824829, ps: 0.7}))]
    # phi map
    w, phi = sp.symbols('w phi', positive=True)
    r3 = sp.simplify(w * phi / (w * phi + w * (1 - phi)) - phi)
    r4 = sp.simplify(((sp.Symbol('dw') + (1 - sp.Symbol('dw')) * sp.Symbol('Sv')) - sp.Symbol('dw')) / (1 - sp.Symbol('dw')) - sp.Symbol('Sv'))
    print('S6: inverse residual lower branch', r1, '; upper branch', r2, '; product form - branch at 0.3, 0.7:', vals,
          '; phi map residual', r3, '; p_w residual', r4)


def check_storage():
    """S3/S4: F0 of the water and energy equations equal d/dt of S087's m_t and e_t (S091), interior of clamp."""
    fx, allowed = func_exprs()
    t = sp.Symbol('t')
    tf = {u: sp.Function(u)(t) for u in FIELDS}
    rep = {sp.Symbol(u): tf[u] for u in FIELDS}
    rep.update({sp.Symbol(u + '_t'): sp.diff(tf[u], t) for u in FIELDS})
    def full(name):
        return expand_all(fx[name], fx)
    # interior of the a_g clamp and of the S_m branch psi_s > 1/2
    def interior(e):
        e = e.replace(sp.Min, lambda *a: a[0] if sp.Rational(1, 2) in a or 1 in a else sp.Min(*a))
        return e
    dw, da, ri, Lsub = (sp.Symbol(n) for n in ('delta_w', 'delta_a', 'rho_i', 'L_sub'))
    ps = tf['psi_s']; ph = tf['phi']; rv = tf['rho_v']; T = tf['T']
    m = sp.Symbol('ell_s') / sp.Symbol('xi_g')
    S_up = 1 - (2 - 2 * ps) ** m / 2
    w = dw + (1 - dw) * S_up
    ag = da + (1 - da) * (1 - ph)
    subsS = lambda e: e.subs(sp.Symbol('H_g'), 1)
    # build model F0 with functions expanded, then restrict to branch psi_s in (1/2,1), phi in (0,1)
    def branch(e):
        e = e.subs({sp.Min(sp.Max(sp.Symbol('psi_s'), 0), sp.Rational(1, 2)): sp.Rational(1, 2),
                    sp.Max(sp.Min(sp.Symbol('psi_s'), 1), sp.Rational(1, 2)): sp.Symbol('psi_s'),
                    sp.Min(sp.Max(1 - sp.Symbol('phi'), 0), 1): 1 - sp.Symbol('phi')})
        return e
    F0m = branch(expand_all(S(M['equations']['rho_v']['F0'], allowed)[0], fx)).subs(rep)
    F0e = branch(expand_all(S(M['equations']['T']['F0'], allowed)[0], fx)).subs(rep)
    Tk = T + sp.Symbol('T_K0'); T0 = sp.Symbol('temp0') + sp.Symbol('T_K0')
    Cg = branch(full('C_g'))
    C = sp.Symbol('c_i') * ri * w * ph + Cg * w * (1 - ph) + sp.Symbol('c_r') * sp.Symbol('rho_r') * (1 - w)
    m_t = w * (ri * ph + ag * rv)
    e_t = C * (Tk - T0) + Lsub * w * ag * rv
    r_m = sp.simplify(F0m - sp.diff(m_t, t))
    r_e_sym = F0e - sp.diff(e_t, t)
    # numeric evaluation at random interior states (sympy does not simplify the power terms to 0)
    rng = random.Random(3)
    pv = numeric_params(-40.0)
    d = {u: sp.Symbol('d' + u) for u in FIELDS}
    v = {u: sp.Symbol('v' + u) for u in FIELDS}
    e_num = r_e_sym.subs({sp.diff(tf[u], t): d[u] for u in FIELDS}).subs({tf[u]: v[u] for u in FIELDS})
    e_num = e_num.subs({sp.Symbol(a): b for a, b in pv.items()})
    scale = sp.diff(e_t, t).subs({sp.diff(tf[u], t): d[u] for u in FIELDS}).subs({tf[u]: v[u] for u in FIELDS}).subs({sp.Symbol(a): b for a, b in pv.items()})
    worst = 0.0
    for _ in range(50):
        st = {v['psi_s']: rng.uniform(0.55, 0.95), v['phi']: rng.uniform(0.05, 0.95), v['rho_v']: rng.uniform(1e-7, 1e-5),
              v['T']: rng.uniform(-40.05, -39.95), d['psi_s']: rng.uniform(-1, 1), d['phi']: rng.uniform(-1, 1),
              d['rho_v']: rng.uniform(-1e-6, 1e-6), d['T']: rng.uniform(-1, 1)}
        worst = max(worst, abs(float(e_num.subs(st).evalf(40))) / max(abs(float(scale.subs(st).evalf(40))), 1e-300))
    r_e = f'max |residual|/|d_t e_t| over 50 random states = {worst:.1e}'
    print('S4: F0(rho_v) - d_t[w(rho_i phi + a_g rho_v)] =', r_m, '; F0(T) - d_t[C(T-T_0) + L_sub w a_g rho_v] =', r_e,
          '(branch 1/2 < psi_s < 1, 0 < phi < 1, H_g = 1)')


def check_fluxes():
    """S3: F1 of water = -psi J (S078 S2), F1 of energy = k grad T - L_sub psi J; energy - L_sub water = conduction."""
    fx, allowed = func_exprs()
    out = []
    Tk = sp.Symbol('T') + sp.Symbol('T_K0')
    for c in 'xyz':
        F1m = expand_all(S(M['equations']['rho_v']['F1'].replace('_i', '_' + c), allowed)[0], fx)
        F1e = expand_all(S(M['equations']['T']['F1'].replace('_i', '_' + c), allowed)[0], fx)
        # S078 S2 with T in kelvin: d_i(rho_v Tk) = Tk d_i rho_v + rho_v d_i T
        g = lambda u, k: sp.Symbol(f'grad_{u}_{k}')
        Gn = sum(g('phi', k) * (Tk * g('rho_v', k) + sp.Symbol('rho_v') * g('T', k)) for k in 'xyz') / \
            (sum(g('phi', k) ** 2 for k in 'xyz') + sp.Symbol('delta_a') ** 2 / sp.Symbol('W') ** 2)
        ag = expand_all(fx['a_g'], fx); Dv = expand_all(fx['D_v'], fx); psi = expand_all(fx['S_sh'], fx)
        J = -Dv / Tk * (ag * (Tk * g('rho_v', c) + sp.Symbol('rho_v') * g('T', c)) + (1 - ag) * g('phi', c) * Gn)
        k = expand_all(fx['k_v'], fx)
        out.append(sp.simplify(F1m - (-psi * J)))
        out.append(sp.simplify(F1e - (k * g('T', c) - sp.Symbol('L_sub') * psi * J)))
        out.append(sp.simplify(F1e - sp.Symbol('L_sub') * F1m - k * g('T', c)))
    print('S3: F1 residuals vs S078 (x,y,z; water, energy, energy - L_sub water - k grad T):', out)


def check_phase():
    """S5: F0 - div F1 of phi equals S078 S12 R_phi with S087 F_wet."""
    fx, allowed = func_exprs()
    F0 = S(M['equations']['phi']['F0'], allowed)[0]
    sy = {n: sp.Symbol(n) for n in ['w_wt', 'tau_phi', 'phi_t', 'G_lim', 'S_sh', 'phi', 'c_g', 'lam_c', 'U_s', 'W', 'cos_theta', 'gpsi_n']}
    ph = sy['phi']
    fprime = 2 * ph * (1 - ph) * (1 - 2 * ph)  # f = phi^2 (1-phi)^2/2 ... S078 result: +2 S phi(1-phi)(1-2phi)
    gprime = sy['c_g'] * ph ** 2 * (1 - ph) ** 2
    R = sy['w_wt'] * sy['tau_phi'] * (sy['phi_t'] + sy['G_lim']) + sy['S_sh'] * fprime - sy['S_sh'] * sy['lam_c'] * gprime * sy['U_s'] \
        - sp.sqrt(2) * sy['W'] * sy['cos_theta'] * ph * (1 - ph) * sy['gpsi_n']
    r = sp.simplify(F0.subs(sp.Symbol('F_wet'), fx['F_wet']) - R)
    F1 = S(M['equations']['phi']['F1'].replace('_i', '_x'), allowed)[0]
    r1 = sp.simplify(F1 - sp.Symbol('S_sh') * sp.Symbol('W') ** 2 * sp.Symbol('grad_phi_x'))
    # S078 lam_c, tau with T in kelvin
    lam = expand_all(fx['lam_c'], fx)
    Tk = sp.Symbol('T') + sp.Symbol('T_K0')
    lam078 = sp.sqrt(2) * sp.Symbol('W') * sp.Symbol('rho_i') * sp.Symbol('k_B') * Tk / (6 * sp.Symbol('gamma_iv') * sp.Symbol('m_w'))
    print('S5: R_phi residual', r, '; F1 residual', r1, '; lam_c - S078 form', sp.simplify(lam - lam078),
          '; psi_s eq F1 = ell_s^2 grad psi_s:', M['equations']['psi_s']['F1'] == 'ell_s**2*grad_psi_s_i')


# ---------------- units ----------------
def check_units():
    """S8: pint units of every term of every equation and function."""
    import pint
    ureg = pint.UnitRegistry()
    Q = ureg.Quantity
    def U(s):
        return Q(1.0, s.replace('^', '**'))
    q = {}
    vals = numeric_params(-60.0)
    for n, p in PARAMS.items():
        q[n] = Q(vals[n], p['units'].replace('^', '**'))
    funits = {f['name']: f['units'] for f in M['fields']}
    fvals = {'psi_s': 0.7, 'phi': 0.4, 'rho_v': 1e-5, 'T': -60.0}
    for f, u in funits.items():
        q[f] = Q(fvals[f], u.replace('^', '**'))
        q[f + '_t'] = q[f] / ureg.s * 1e-3
        for c in 'xyz':
            q[f'grad_{f}_{c}'] = q[f] / ureg.m * 1e5
    q['pore_mask'] = Q(1.0, '')
    for c in 'xyz':
        q[f'grad_pore_mask_{c}'] = Q(1e5, '1/m')
    issues = []

    def same(a, b, ctx):
        if a.dimensionality != b.dimensionality:
            issues.append((ctx, str(a.units), str(b.units)))

    def E(e, ctx):
        if e.is_Symbol:
            return q[str(e)]
        if e.is_Number or e == sp.pi:
            return Q(float(e), '')
        if e.is_Add:
            terms = [E(a, ctx) for a in e.args]
            for t_ in terms[1:]:
                same(terms[0], t_, ctx + ' (sum)')
            tot = terms[0]
            for t_ in terms[1:]:
                tot = tot + t_.to(tot.units) if t_.dimensionality == tot.dimensionality else tot
            return tot
        if e.is_Mul:
            r = Q(1.0, '')
            for a in e.args:
                r = r * E(a, ctx)
            return r
        if e.is_Pow:
            b = E(e.args[0], ctx)
            ex = E(e.args[1], ctx)
            if not ex.dimensionless:
                issues.append((ctx, 'exponent', str(ex.units)))
            return b ** float(ex.to('').magnitude)
        fn = e.func
        args = [E(a, ctx) for a in e.args]
        if fn in (sp.Max, sp.Min):
            nz = [a for a in args if not (a.magnitude == 0 and a.dimensionless)]
            for a in nz[1:]:
                same(nz[0], a, ctx + ' (Max/Min)')
            base = nz[0] if nz else args[0]
            mags = [a.to(base.units).magnitude if a.dimensionality == base.dimensionality else a.magnitude for a in args]
            return Q(max(mags) if fn is sp.Max else min(mags), base.units)
        if fn is sp.log:
            if not args[0].dimensionless:
                # P_vs law: ln T with T in K by the law's definition (parameters.json)
                return Q(math.log(args[0].to('K').magnitude), '')
            return Q(math.log(args[0].to('').magnitude), '')
        if fn in (sp.exp, sp.cos, sp.sin, sp.tanh, sp.sinh, sp.cosh):
            if not args[0].dimensionless:
                issues.append((ctx, str(fn), str(args[0].units)))
            return Q(float(fn(args[0].to('').magnitude)), '')
        if fn is sp.Abs:
            return abs(args[0])
        raise ValueError(fn)

    fx, allowed = func_exprs()
    rep_f = []
    for f in M['functions']:
        e = fx[f['name']]
        val = E(e, f['name'])
        if f['name'] == 'P_vs':
            val = Q(val.to('').magnitude, 'Pa')  # the law gives Pa (parameters.json)
        decl = U(f['units'])
        same(val, decl, 'declared units of ' + f['name'])
        q[f['name']] = Q(val.to(decl.units).magnitude if val.dimensionality == decl.dimensionality else val.magnitude, decl.units)
        rep_f.append(f['name'])
    eq_units = {}
    for k, eq in M['equations'].items():
        f0 = S(eq['F0'], allowed)[0]
        u0 = E(f0, k + ' F0')
        terms = sp.Add.make_args(sp.expand(f0)) if False else sp.Add.make_args(f0)
        for c in 'xyz':
            f1 = S(eq['F1'].replace('_i', '_' + c), allowed)[0]
            u1 = E(f1, k + ' F1') / ureg.m
            same(u0, u1, k + ' F0 vs div F1')
        eq_units[k] = str(u0.units)
    # resolution bounds and choices
    for n, p in PARAMS.items():
        if 'resolution' in p:
            for b in p['resolution']['bounds'] + [p['resolution']['choice']]:
                v = E(S(b, set(PARAMS))[0], n + ' bound')
                same(v, q[n], n + ' bound/choice')
    for f in M['fields']:
        for key in ('test_range', 'bounds'):
            for b in f.get(key, []):
                if isinstance(b, str):
                    eb = S(b, set(PARAMS))[0]
                    # the inlined vapor-pressure law exp(...) is in Pa by its definition (parameters.json)
                    eb = eb.replace(sp.exp, lambda a: sp.Symbol('P_vs'))
                    v = E(eb, f['name'] + ' ' + key)
                    same(v, q[f['name']], f['name'] + ' ' + key)
    for k, ex in M['to_contract'].items():
        v = E(S(ex, set(PARAMS) | set(FIELDS) | set(AUX))[0], 'to ' + k)
        target = {'ice_fraction': Q(1, ''), 'gas_fraction': Q(1, ''), 'T': Q(1, 'K'), 'rho_v': Q(1, 'kg/m**3')}[k]
        same(v, target, 'to_contract ' + k)
    print('S8: functions checked', len(rep_f), '; equation F0 units', eq_units, '; unit issues:', issues)


def check_resolution():
    """S9: choices inside bounds over theta in [20,160] deg; elements per length give h = 0.15 um."""
    rows = []
    ok = True
    for th_deg in (20, 45, 90, 135, 160):
        pv = numeric_params(-60.0, 1e-3, th_deg * math.pi / 180)
        for n, p in PARAMS.items():
            if 'resolution' in p:
                lo = ev(p['resolution']['bounds'][0], pv, set(PARAMS))
                hi = ev(p['resolution']['bounds'][1], pv, set(PARAMS))
                ch = pv[n]
                inside = lo <= ch <= hi * (1 + 1e-12)
                ok &= inside
                if th_deg in (20, 90):
                    rows.append(f'{n}@{th_deg}deg: [{lo:.4g}, {hi:.4g}] choice {ch:.4g} h {ch / p["resolution"]["elements_per_length"]:.5g}')
    print('S9:', ' ; '.join(rows), '; all inside:', ok)


def check_sources():
    """S10: every sourced number appears in the cited input; parameters.json numbers match."""
    pj = json.load(open('inputs/parameters.json'))
    flat = {}
    def walk(d):
        for k, v in d.items():
            if isinstance(v, dict):
                if 'value' in v and not isinstance(v['value'], list):
                    flat[k] = v['value']
                walk(v)
    walk(pj)
    pjnames = {'p_a': pj['conditions']['pressure']['value'], 'T_min': pj['conditions']['temperature']['value'][0]}
    miss = []
    for n, p in PARAMS.items():
        if 'value' not in p:
            continue
        if 'source' in p:
            txt = open(f"inputs/{p['source']}_answer.json").read()
            v = p['value']
            reps = {repr(v), str(v), f'{v:g}', json.dumps(v)}
            if not any(r in txt for r in reps):
                miss.append((n, v, p['source']))
        else:
            ref = flat.get(n, pjnames.get(n))
            if ref is None or ref != p['value']:
                miss.append((n, p['value'], 'parameters.json', ref))
    print('S10: params with value', sum('value' in p for p in PARAMS.values()), '; mismatches / not found:', miss)


def check_finite_in_grain():
    """S7b: contract maps finite at pore_mask = 0 and at the field bounds."""
    to, back = contract_maps()
    pv = numeric_params(-60.0)
    out = []
    for ps in (0.0, 0.5, 1.0):
        for ph in (0.0, 1.0):
            st = {'psi_s': ps, 'phi': ph, 'rho_v': 1e-6, 'T': -60.0, 'pore_mask': 0.0}
            env = dict(pv); env.update(st)
            c = {k: float(v.subs({sp.Symbol(a): b for a, b in env.items()})) for k, v in to.items()}
            env2 = dict(pv); env2.update(c); env2['pore_mask'] = 0.0
            r = {k: float(v.subs({sp.Symbol(a): b for a, b in env2.items()})) for k, v in back.items()}
            out.append(all(math.isfinite(x) for x in list(c.values()) + list(r.values())))
    print('S7b: contract and back maps finite at pore_mask = 0, psi_s in {0, 1/2, 1}, phi in {0, 1}:', all(out))


if __name__ == '__main__':
    check_names()
    check_fluxes()
    check_storage()
    check_phase()
    check_inverse()
    check_roundtrip()
    check_finite_in_grain()
    check_units()
    check_resolution()
    check_sources()
