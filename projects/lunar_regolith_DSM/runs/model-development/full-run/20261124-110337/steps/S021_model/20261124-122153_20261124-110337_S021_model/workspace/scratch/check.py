"""Checks for model.json (task S021). Run: python scratch/check.py"""
import json, math, re, itertools
import sympy as sp
import pint

M = json.load(open('model.json'))
P = json.load(open('inputs/parameters.json'))['parameters']
ureg = pint.UnitRegistry()

x, y, z, t = sp.symbols('x y z t')
FIELDS = [f['name'] for f in M['fields']]
AUX = [a['name'] for a in M['aux']]
PARAMS = {p['name']: p for p in M['params']}
FUNCS = [f['name'] for f in M.get('functions', [])]
ALLOWED_FUN = {'exp', 'log', 'sqrt', 'tanh', 'sinh', 'cosh', 'sin', 'cos', 'Abs', 'Max', 'Min'}
X = ['x', 'y', 'z']


def base_names():
    names = set(PARAMS) | {'x', 'y', 'z', 't'}
    for u in FIELDS:
        names |= {u, u + '_t'} | {f'grad_{u}_{c}' for c in X}
    for a in AUX:
        names |= {a} | {f'grad_{a}_{c}' for c in X}
    return names


def tokens(expr):
    return set(re.findall(r'[A-Za-z_][A-Za-z0-9_]*', expr))


def vec_components(s):
    return [re.sub(r'(grad_[A-Za-z0-9_]+?)_i\b', r'\1_' + c, s) for c in X]


# ---------------------------------------------------------------- schema / names
def check_schema():
    try:
        import jsonschema
        jsonschema.validate(M, json.load(open('inputs/model_format.schema.json')))
        print('SCHEMA: model.json validates against model_format.schema.json')
    except ImportError:
        print('SCHEMA: jsonschema not installed; skipped')


def check_names():
    known = base_names()
    bad = []
    for f in M['functions']:
        bad += [(f['name'], n) for n in tokens(f['expr']) - known - ALLOWED_FUN if not re.match(r'^\d', n)]
        known.add(f['name'])
    for u, eq in M['equations'].items():
        for s in [eq['F0']] + vec_components(eq['F1']):
            bad += [(u, n) for n in tokens(s) - known - ALLOWED_FUN]
    ckn = set(PARAMS) | set(AUX) | set(FIELDS) | {'x', 'y', 'z', 't'}
    for k, s in M['to_contract'].items():
        bad += [('to_contract.' + k, n) for n in tokens(s) - ckn - ALLOWED_FUN]
    cfn = {'ice_fraction', 'gas_fraction', 'T', 'rho_v'} | set(AUX) | set(PARAMS) | {'x', 'y', 'z'}
    for k, s in M['from_contract'].items():
        bad += [('from_contract.' + k, n) for n in tokens(s) - cfn - ALLOWED_FUN]
    for fld in M['fields']:
        for e in fld['test_range'] + fld.get('bounds', []):
            if isinstance(e, str):
                bad += [('range.' + fld['name'], n) for n in tokens(e) - set(PARAMS) - ALLOWED_FUN]
    # bare numbers in expressions
    allexpr = [f['expr'] for f in M['functions']] + [e for q in M['equations'].values() for e in (q['F0'], q['F1'])]
    allexpr += [e for fld in M['fields'] for e in fld['test_range'] if isinstance(e, str)]
    nums = set()
    for s in allexpr:
        nums |= set(re.findall(r'(?<![A-Za-z_0-9.])(\d+\.?\d*(?:e-?\d+)?)', s))
    print('NAMES: undeclared names:', bad, '; bare numbers used:', sorted(nums),
          '; equations for every field:', sorted(M['equations']) == sorted(FIELDS),
          '; from_contract for every field:', sorted(M['from_contract']) == sorted(FIELDS))


def check_params():
    pmap = {'rho_i': 'rho_i', 'k_i': 'k_i', 'k_a': 'k_a', 'k_g': 'k_g', 'C_i': 'C_i', 'C_a': 'C_a', 'C_g': 'C_g',
            'L_sub': 'L_sub', 'T_abs0': 'T_abs0', 'T0': 'T0', 'D_v0': 'D_v0', 'D_exp': 'D_exp', 'D_v0T': 'D_v',
            'rho_a': 'rho_a', 'b_vs': 'b_vs', 'p_atm': 'p_atm', 'rho_vs0': 'rho_vs', 'd0': 'd0', 'beta_hk': 'beta',
            'a1': 'a1', 'a2': 'a2'}
    for i in range(6):
        pmap[f'ashrae_K{i}'] = f'ashrae_K{i}'
    out = []
    for name, p in PARAMS.items():
        if 'from' in p:
            out.append(f'{name}<-solver:{p["from"]}')
            continue
        if name == 'cos_theta':
            v = math.cos(math.radians(P['theta']['value']))
            out.append(f'cos_theta={p["value"]} vs cos(theta)={v:.1e}')
            continue
        src = P[pmap[name]]
        ok = p['value'] == src['value']
        u_ok = ureg(p['units']).to_base_units().units == ureg(src['units'].replace('^', '**')).to_base_units().units \
            if src['units'] not in ('1', 'degree') else p['units'] == '1'
        if not (ok and u_ok):
            out.append(f'MISMATCH {name}: {p["value"]} {p["units"]} vs {src["value"]} {src["units"]}')
    print('PARAMS: all value params equal parameters.json in value and units except as listed:', out)


# ---------------------------------------------------------------- symbolic build
def build(keep=()):
    """Return sympy F0, F1 per field with fields as functions of (x,y,z,t)."""
    F = {u: sp.Function(u)(x, y, z, t) for u in FIELDS}
    A = {a: sp.Function(a)(x, y, z) for a in AUX}
    loc = {}
    for u in FIELDS:
        loc[u] = F[u]; loc[u + '_t'] = sp.Derivative(F[u], t)
        for c, v in zip(X, (x, y, z)):
            loc[f'grad_{u}_{c}'] = sp.Derivative(F[u], v)
    for a in AUX:
        loc[a] = A[a]
        for c, v in zip(X, (x, y, z)):
            loc[f'grad_{a}_{c}'] = sp.Derivative(A[a], v)
    for p in PARAMS:
        loc[p] = sp.Symbol(p)
    for f in M['functions']:
        if f['name'] in keep:
            loc[f['name']] = keep[f['name']]
        else:
            loc[f['name']] = sp.sympify(f['expr'], locals=loc)
    out = {}
    for u, eq in M['equations'].items():
        F0 = sp.sympify(eq['F0'], locals=loc)
        F1 = [sp.sympify(s, locals=loc) for s in vec_components(eq['F1'])]
        out[u] = (F0, F1, F0 - sum(sp.diff(F1[i], v) for i, v in enumerate((x, y, z))))
    return out, loc


def deriv_residual(fname):
    r = json.load(open(f'inputs/{fname}'))['result_expr']
    loc = {n: sp.Function(n) for n in ['phi', 'psi', 'T', 'rho_v', 'D_v', 'rho_vs']}
    return sp.sympify(r, locals=loc).doit()


def keep_atoms():
    Tf = sp.Function('T')(x, y, z, t)
    return {'D_v': sp.Function('D_v')(Tf), 'rho_vs': sp.Function('rho_vs')(Tf),
            'tau_phi': sp.Symbol('tau_phi'), 'lambda_phi': sp.Symbol('lambda_phi')}


def check_phi_eq():
    eqs, _ = build(keep_atoms())
    d = sp.simplify(sp.expand(eqs['phi'][2] - deriv_residual('S015_answer.json')))
    print('PHI: model F0 - div F1 minus S015 result_expr =', d)


def check_T_eq():
    eqs, _ = build(keep_atoms())
    d = sp.simplify(sp.expand(eqs['T'][2] - deriv_residual('S016_answer.json').subs(sp.Symbol('L_sub'), sp.Symbol('L_sub'))))
    print('ENERGY: model F0 - div F1 minus S016 result_expr =', d)


def check_rho_v_eq():
    eqs, _ = build(keep_atoms())
    d = sp.simplify(sp.expand(eqs['rho_v'][2] - deriv_residual('S014_answer.json')))
    print('WATER: model F0 - div F1 minus S014 result_expr =', d)


def check_functions():
    """Material laws and eps-dependent parameters against their derivation formulas, symbolically and numerically."""
    _, loc = build()
    S = {p: sp.Symbol(p) for p in PARAMS}
    Tf = sp.Function('T')(x, y, z, t)
    # S013 S12
    dv_ref = S['D_v0'] * ((Tf + S['T_abs0']) / S['T_abs0']) ** S['D_exp']
    # S015 S11
    lam_ref = S['a1'] * S['eps'] * S['rho_i'] / (S['d0'] * S['rho_vs0'])
    Dh = (S['k_i'] / S['C_i'] + S['k_a'] / S['C_a']) / 2
    tau_ref = S['eps'] * lam_ref * (S['beta_hk'] / S['a1'] + S['a2'] * S['eps'] * (1 / Dh + 1 / S['D_v0T']))
    # S015 symbol rho_vs / parameters.json b_vs defined_by
    TK = Tf + S['T_abs0']
    pvs = sp.exp(S['ashrae_K0'] / TK + S['ashrae_K1'] + S['ashrae_K2'] * TK + S['ashrae_K3'] * TK ** 2
                 + S['ashrae_K4'] * TK ** 3 + S['ashrae_K5'] * sp.log(TK))
    rvs_ref = S['rho_a'] * S['b_vs'] * pvs / (S['p_atm'] - pvs)
    diffs = [sp.simplify(loc['D_v'] - dv_ref), sp.simplify(loc['lambda_phi'] - lam_ref),
             sp.simplify(loc['tau_phi'] - tau_ref), sp.simplify(loc['rho_vs'] - rvs_ref)]
    num = {S[p]: PARAMS[p]['value'] for p in PARAMS if 'value' in PARAMS[p]}
    num[S['eps']] = P['eps']['value']
    Tr = PARAMS['T0']['value'] - PARAMS['T_abs0']['value']
    vals = dict(lam=float(loc['lambda_phi'].subs(num)), tau=float(loc['tau_phi'].subs(num)),
                rvsT0=float(loc['rho_vs'].subs(num).subs(Tf, Tr)), DvT0=float(loc['D_v'].subs(num).subs(Tf, Tr)))
    print('FUNCS: model - derivation (D_v, lambda_phi, tau_phi, rho_vs):', diffs,
          '; lambda_phi = %.4e, tau_phi = %.4e s (S015: 4.5781e+09, 5.8604e+03)' % (vals['lam'], vals['tau']),
          '; rho_vs(T0) = %.10e vs rho_vs0 %.10e; D_v(T0) = %.10e vs D_v0T %.10e' % (
              vals['rvsT0'], PARAMS['rho_vs0']['value'], vals['DvT0'], PARAMS['D_v0T']['value']))


# ---------------------------------------------------------------- units
class UnitError(Exception):
    pass


def units_of(e, U):
    if e.is_Number:
        return ureg.dimensionless
    if e.is_Symbol:
        return U[e.name]
    if e.is_Add:
        us = [units_of(a, U) for a in e.args]
        for u in us[1:]:
            if (1 * u).to_base_units().units != (1 * us[0]).to_base_units().units:
                raise UnitError(f'Add mismatch in {e}: {[str(v) for v in us]}')
        return us[0]
    if e.is_Mul:
        r = ureg.dimensionless
        for a in e.args:
            r = r * units_of(a, U)
        return r
    if e.is_Pow:
        b, ex = e.args
        ub = units_of(b, U)
        if ex.is_Number:
            return ub ** float(ex)
        if (1 * ub).dimensionless and (1 * units_of(ex, U)).dimensionless:
            return ureg.dimensionless
        raise UnitError(f'non-numeric power of dimensioned base: {e}')
    if isinstance(e, (sp.exp, sp.log, sp.cos, sp.sin, sp.tanh)):
        ua = units_of(e.args[0], U)
        if not (1 * ua).dimensionless:
            raise UnitError(f'{e.func} of dimensioned argument ({ua})')
        return ureg.dimensionless
    raise UnitError(f'unhandled {e}')


def unit_table():
    U = {}
    for p, d in PARAMS.items():
        U[p] = ureg(d['units']).units
    for f in M['fields']:
        uu = ureg.kelvin if f['units'] == 'degC' else ureg(f['units']).units  # degC differences are K
        U[f['name']] = uu; U[f['name'] + '_t'] = uu / ureg.s
        for c in X:
            U[f'grad_{f["name"]}_{c}'] = uu / ureg.m
    for a in M['aux']:
        U[a['name']] = ureg(a['units']).units
        for c in X:
            U[f'grad_{a["name"]}_{c}'] = ureg(a['units']).units / ureg.m
    return U


def check_units():
    U = unit_table()
    syms = {n: sp.Symbol(n) for n in U}
    msgs = []
    for f in M['functions']:
        e = sp.sympify(f['expr'], locals=syms)
        try:
            u = units_of(e, U)
            ok = (1 * u).to_base_units().units == (1 * ureg(f['units'])).to_base_units().units
            msgs.append(f"{f['name']}: {'ok' if ok else 'DECLARED ' + f['units'] + ' != ' + str(u)}")
        except UnitError as err:
            msgs.append(f"{f['name']}: NOT HOMOGENEOUS ({err})")
        U[f['name']] = ureg(f['units']).units
        syms[f['name']] = sp.Symbol(f['name'])
    want = {'phi': ureg.dimensionless, 'T': ureg('J/(m^3*s)').units, 'rho_v': ureg('kg/(m^3*s)').units}
    flux = {'phi': ureg.m, 'T': ureg('W/m^2').units, 'rho_v': ureg('kg/(m^2*s)').units}
    for u, eq in M['equations'].items():
        F0 = sp.expand(sp.sympify(eq['F0'], locals=syms))
        F1 = sp.expand(sp.sympify(vec_components(eq['F1'])[0], locals=syms))
        t0 = [str((1 * units_of(a, U)).to(want[u]).units) for a in sp.Add.make_args(F0)]
        t1 = [str((1 * units_of(a, U)).to(flux[u]).units) for a in sp.Add.make_args(F1)]
        msgs.append(f'{u}: F0 terms {sorted(set(t0))} ({len(t0)} terms), F1 {sorted(set(t1))}')
    for fld in M['fields']:
        for e in fld['test_range']:
            if isinstance(e, str):
                try:
                    msgs.append(f"range {fld['name']}: {units_of(sp.sympify(e, locals=syms), U)}")
                except UnitError as err:
                    msgs.append(f"range {fld['name']}: NOT HOMOGENEOUS ({err})")
    print('UNITS: ' + ' | '.join(msgs))


# ---------------------------------------------------------------- ranges / contract
def numeric_env():
    env = {p: d['value'] for p, d in PARAMS.items() if 'value' in d}
    env['eps'] = P['eps']['value']
    return env


def ev(s, env):
    return float(sp.sympify(s).subs(env)) if isinstance(s, str) else float(s)


def check_contract():
    env = numeric_env()
    lo, hi = [ev(v, env) for v in M['fields'][0]['test_range']]
    ice = sp.sympify(M['to_contract']['ice_fraction']); gas = sp.sympify(M['to_contract']['gas_fraction'])
    back = sp.sympify(M['from_contract']['phi'])
    ps, ph = sp.symbols('psi phi')
    fi = sp.lambdify((ps, ph), ice); fg = sp.lambdify((ps, ph), gas)
    fb = sp.lambdify((sp.Symbol('ice_fraction'), sp.Symbol('gas_fraction')), back)
    grid = [0, 1e-12, 0.01, 0.3, 0.5, 0.77, 0.999, 1]
    phis = [lo, hi] + [lo + (hi - lo) * s for s in (1e-9, 0.1, 0.25, 0.5, 0.75, 0.9, 1 - 1e-9)]
    mn, mx, sumerr, rt, nan = 1, 0, 0, 0, 0
    for a, b in itertools.product(grid, phis):
        I, G = fi(a, b), fg(a, b)
        mn = min(mn, I, G, 1 - a); mx = max(mx, I, G, 1 - a); sumerr = max(sumerr, abs(I + G - a))
        if a > 0:
            rt = max(rt, abs(fb(I, G) - b))
        else:
            nan += 1
    print(f'CONTRACT: phi test_range [{lo}, {hi}]; {len(grid)*len(phis)} samples: min fraction {mn}, max fraction {mx}, '
          f'max |ice+gas-psi| {sumerr:.1e}; round trip max |phi_back-phi| (psi>0) {rt:.1e}; '
          f'psi = 0 points where from_contract phi is 0/0: {nan}; symbolic ice+gas-psi = {sp.simplify(ice+gas-ps)}, '
          f'phi_back - phi = {sp.simplify(back.subs({sp.Symbol("ice_fraction"): ice, sp.Symbol("gas_fraction"): gas}) - ph)}')


def check_ranges():
    env = numeric_env()
    rngs = {f['name']: [ev(v, env) for v in f['test_range']] for f in M['fields']}
    _, loc = build()
    Tf = sp.Function('T')(x, y, z, t)
    sym_env = {sp.Symbol(k): v for k, v in env.items()}
    rvs = sp.lambdify(Tf, loc['rho_vs'].subs(sym_env)); dv = sp.lambdify(Tf, loc['D_v'].subs(sym_env))
    Tlo, Thi = rngs['T']
    Ts = [Tlo + (Thi - Tlo) * s for s in [0, 0.001, 0.25, 0.5, 0.75, 0.999, 1]]
    pv = [rvs(T) for T in Ts]; dvs = [dv(T) for T in Ts]
    mono = all(b > a for a, b in zip(pv, pv[1:]))
    # coefficient signs over psi, phi in [0,1] and samples inside the ranges
    C = sp.lambdify(sp.symbols('psi phi'), sp.sympify(M['functions'][8]['expr']).subs(sym_env))
    K = sp.lambdify(sp.symbols('psi phi'), sp.sympify(M['functions'][9]['expr']).subs(sym_env))
    pts = [0, 0.2, 0.5, 0.8, 1]
    cmin = min(C(a, b) for a in pts for b in pts); kmin = min(K(a, b) for a in pts for b in pts)
    # samples of each field inside its range
    inside = all(lo <= lo + (hi - lo) * s <= hi for lo, hi in rngs.values() for s in (0, 0.3, 0.6, 1))
    print('RANGES: test ranges', {k: [float('%.6e' % v) for v in r] for k, r in rngs.items()},
          '(S020: phi [0,1], T [-40,0] degC, rho_v [0, 5.047249e-03])',
          '; on T range: min T+T_abs0 = %.2f K, rho_vs from %.4e to %.6e (increasing %s), D_v from %.4e to %.4e'
          % (Tlo + env['T_abs0'], pv[0], pv[-1], mono, min(dvs), max(dvs)),
          '; rho_vs(T_hi) - rho_v test_hi = %.1e' % (pv[-1] - rngs['rho_v'][1]),
          '; min C_vol = %.3f, min k_eff = %.3f on [0,1]^2; samples inside ranges: %s' % (cmin, kmin, inside))


def check_reduction():
    eqs, _ = build(keep_atoms())
    psi = sp.Function('psi')(x, y, z)
    out = {}
    for u in FIELDS:
        r = eqs[u][2].subs(psi, 1).doit()
        out[u] = r
    # psi=1: phi eq must be current code's eq; compare to S015 S13
    Ff = {n: sp.Function(n)(x, y, z, t) for n in FIELDS}
    ph, T, rv = Ff['phi'], Ff['T'], Ff['rho_v']
    tau, lam, eps, rho_i = sp.symbols('tau_phi lambda_phi eps rho_i')
    lap = sum(sp.diff(ph, v, 2) for v in (x, y, z))
    cur = tau * sp.diff(ph, t) - eps**2 * lap + ph*(1-ph)*(1-2*ph) - lam*ph**2*(1-ph)**2*(rv - sp.Function('rho_vs')(T))/rho_i
    print('REDUCTION: phi eq at psi=1 minus current code (S015 S13) =', sp.simplify(sp.expand(out['phi'] - cur)))


if __name__ == '__main__':
    for f in [check_schema, check_names, check_params, check_phi_eq, check_T_eq, check_rho_v_eq,
              check_functions, check_units, check_contract, check_ranges, check_reduction]:
        try:
            f()
        except Exception as e:
            print(f.__name__, 'FAILED:', type(e).__name__, e)
