"""Checks for model.json (task S088)."""
import json, re, math, random
import numpy as np
import sympy as sp

M = json.load(open('model.json'))
PJ = json.load(open('inputs/parameters.json'))
FIELDS = [f['name'] for f in M['fields']]
AUX = [a['name'] for a in M['aux']]
PAR = {p['name']: p for p in M['params']}
FUN = [(f['name'], f['expr']) for f in M['functions']]
FUNITS = {f['name']: f.get('units') for f in M['functions']}
ALLOWED_F = {'exp': sp.exp, 'log': sp.log, 'sqrt': sp.sqrt, 'tanh': sp.tanh, 'sinh': sp.sinh,
             'cosh': sp.cosh, 'sin': sp.sin, 'cos': sp.cos, 'Abs': sp.Abs, 'Max': sp.Max, 'Min': sp.Min}
RESERVED = {'e', 'E', 'I', 'S', 'N', 'O', 'Q', 'x', 'y', 'z', 't', 'pi', 'oo', 'lambda', 'beta', 'gamma',
            'zeta', 'exp', 'log', 'sqrt', 'sin', 'cos'}

def field_names():
    n = []
    for u in FIELDS + AUX:
        n += [u, 'grad_%s_x' % u, 'grad_%s_y' % u, 'grad_%s_z' % u]
    n += ['%s_t' % u for u in FIELDS]
    return n

def P(s, extra=()):
    loc = {k: sp.Symbol(k) for k in list(PAR) + field_names() + [f for f, _ in FUN] + ['x', 'y', 'z', 't'] + list(extra)}
    loc.update(ALLOWED_F)
    loc['pi'] = sp.pi
    return sp.sympify(s, locals=loc)

def expand(expr):
    """substitute functions (in reverse order) until none remain"""
    names = {f for f, _ in FUN}
    fexpr = {f: P(e) for f, e in FUN}
    for _ in range(60):
        syms = {s.name for s in expr.free_symbols} & names
        if not syms:
            return expr
        expr = expr.subs({sp.Symbol(n): fexpr[n] for n in syms})
    raise RuntimeError('function recursion')

def all_exprs():
    out = []
    for f, e in FUN:
        out.append(('function ' + f, e))
    for k, eq in M['equations'].items():
        out.append(('F0 ' + k, eq['F0']))
        F1 = eq['F1']
        if isinstance(F1, str):
            for c in 'xyz':
                out.append(('F1%s %s' % (c, k), F1.replace('_i', '_' + c)))
        else:
            for c, s in zip('xyz', F1):
                out.append(('F1%s %s' % (c, k), s))
    for k, s in M['to_contract'].items():
        out.append(('to ' + k, s))
    for k, s in M['from_contract'].items():
        out.append(('from ' + k, s))
    for f in M['fields']:
        for key in ('test_range', 'bounds'):
            for s in f.get(key, []):
                out.append(('%s %s' % (key, f['name']), str(s)))
        if 'grain_value' in f:
            out.append(('grain_value ' + f['name'], f['grain_value']))
    for p in M['params']:
        if 'resolution' in p:
            r = p['resolution']
            out.append(('bounds lo ' + p['name'], str(r['bounds'][0])))
            out.append(('bounds hi ' + p['name'], str(r['bounds'][1])))
            out.append(('choice ' + p['name'], str(r['choice'])))
    return out

# --------------------------------------------------------------------------
def check_schema():
    """manual check of the schema rules (jsonschema is not installed)"""
    sch = json.load(open('inputs/model_format.schema.json'))
    errs = []
    for k in sch['required']:
        if k not in M: errs.append('missing ' + k)
    for k in M:
        if k not in sch['properties']: errs.append('extra ' + k)
    namepat = re.compile(r'^[A-Za-z][A-Za-z0-9_]{0,47}$')
    fp = sch['properties']['fields']['items']['properties']
    for f in M['fields']:
        if set(f) - set(fp): errs.append('field keys ' + str(set(f) - set(fp)))
        if not namepat.match(f['name']): errs.append('name ' + f['name'])
        if len(f['test_range']) != 2 or ('bounds' in f and len(f['bounds']) != 2): errs.append('range ' + f['name'])
    pp = sch['properties']['params']['items']['properties']
    for p in M['params']:
        if set(p) - set(pp): errs.append('param keys ' + p['name'])
        kinds = [k for k in ('value', 'from', 'condition', 'resolution') if k in p]
        if len(kinds) != 1: errs.append('oneOf ' + p['name'])
        if 'resolution' in p and set(p['resolution']) != {'bounds', 'choice', 'elements_per_length', 'derived_in'}: errs.append('res ' + p['name'])
        if not namepat.match(p['name']): errs.append('name ' + p['name'])
    for f in M['functions']:
        if not namepat.match(f['name']) or len(f['expr']) > 6000: errs.append('fn ' + f['name'])
    for k, eq in M['equations'].items():
        if set(eq) - {'F0', 'F1', 'description'}: errs.append('eq ' + k)
    if set(M['to_contract']) != {'ice_fraction', 'gas_fraction', 'T', 'rho_v'}: errs.append('to_contract keys')
    if not re.match(r'^[A-Za-z][A-Za-z0-9_]{0,31}$', M['name']): errs.append('model name')
    if not any(a['name'] == 'pore_mask' for a in M['aux']): errs.append('pore_mask')
    if set(M['equations']) != set(FIELDS) or set(M['from_contract']) != set(FIELDS): errs.append('eq/from keys')
    longest = max(len(s) for _, s in all_exprs())
    print('SCHEMA: errors', errs, '; fields', FIELDS, '; longest expression', longest, 'chars')

def check_names():
    """every name declared and allowed where used; no reserved names; only simple bare numbers"""
    declared_f = []
    bad = []
    contract = ['ice_fraction', 'gas_fraction', 'T', 'rho_v']
    for label, s in all_exprs():
        e = P(s, extra=contract)
        names = {a.name for a in e.free_symbols}
        if label.startswith('function '):
            allowed = set(PAR) | set(field_names()) | set(declared_f) | {'x', 'y', 'z', 't'}
            declared_f.append(label.split()[1])
        elif label.startswith(('F0', 'F1')):
            allowed = set(PAR) | set(field_names()) | {f for f, _ in FUN} | {'x', 'y', 'z', 't'}
            if label.startswith('F1'):
                allowed -= {'%s_t' % u for u in FIELDS}
        elif label.startswith('to '):
            allowed = set(PAR) | set(FIELDS) | set(AUX) | {'x', 'y', 'z'}
        elif label.startswith(('from ', 'grain_value')):
            allowed = set(PAR) | set(AUX) | set(contract) | {'x', 'y', 'z'}
        else:
            allowed = set(PAR)
        if names - allowed:
            bad.append((label, sorted(names - allowed)))
        # bare numbers: integers and simple fractions only
        for num in re.findall(r'(?<![A-Za-z_0-9])(\d+\.\d*|\d*\.\d+|\d+e[-+]?\d+)', s):
            bad.append((label, 'non-simple number ' + num))
    # F1 must not use any function that uses a time derivative
    fexp = {}
    for k, eq in M['equations'].items():
        F1 = eq['F1'] if isinstance(eq['F1'], list) else [eq['F1']]
        for s in F1:
            ex = expand(P(s.replace('_i', '_x')))
            tn = {a.name for a in ex.free_symbols if a.name.endswith('_t') and a.name[:-2] in FIELDS}
            if tn:
                bad.append(('F1 ' + k, 'time derivative ' + str(tn)))
    allnames = list(PAR) + [f for f, _ in FUN] + FIELDS + AUX
    res = sorted(set(allnames) & RESERVED)
    dup = sorted({n for n in allnames if allnames.count(n) > 1})
    print('NAMES: expressions', len(all_exprs()), '; undeclared/illegal', bad, '; reserved', res, '; duplicates', dup)

# ---- units ---------------------------------------------------------------
import pint
ureg = pint.UnitRegistry()
Q_ = ureg.Quantity

def unit_env():
    env = {}
    rr = random.Random(3)
    for n, p in PAR.items():
        env[n] = Q_(rr.uniform(0.2, 0.45), p['units'])
    for f in M['fields']:
        u = Q_(0.7, f['units'])
        env[f['name']] = u
        for c in 'xyz':
            env['grad_%s_%s' % (f['name'], c)] = u / ureg.m
        env['%s_t' % f['name']] = u / ureg.s
    for a in M['aux']:
        env[a['name']] = Q_(0.7, a['units'])
        for c in 'xyz':
            env['grad_%s_%s' % (a['name'], c)] = Q_(0.7, a['units']) / ureg.m
    return env

LOG_IN_K = []

def ueval(e, env):
    if e.is_Number:
        return float(e)
    if e is sp.pi:
        return math.pi
    if e.is_Symbol:
        return env[e.name]
    if e.is_Add:
        args = [ueval(a, env) for a in e.args]
        tot = args[0]
        for a in args[1:]:
            tot = tot + a  # pint raises on mismatch
        return tot
    if e.is_Mul:
        out = 1.0
        for a in e.args:
            out = out * ueval(a, env)
        return out
    if e.is_Pow:
        b = ueval(e.args[0], env)
        x = ueval(e.args[1], env)
        if isinstance(x, pint.Quantity):
            x = x.to('dimensionless').magnitude
        return b ** float(x)
    fname = type(e).__name__
    args = [ueval(a, env) for a in e.args]
    if fname in ('Max', 'Min'):
        dims = {str(a.dimensionality) for a in args if isinstance(a, pint.Quantity)}
        if len(dims) > 1:
            raise ValueError('Max/Min units differ: %s' % dims)
        qs = [a for a in args if isinstance(a, pint.Quantity)]
        nz = [a for a in args if not isinstance(a, pint.Quantity) and a != 0]
        if qs and nz and not all(q.dimensionless for q in qs):
            raise ValueError('Max/Min mixes a dimensioned quantity with a nonzero number')
        return qs[0] if qs else args[0]
    if fname == 'Abs':
        return args[0]
    if fname == 'log' and isinstance(args[0], pint.Quantity) and args[0].dimensionality == ureg.K.dimensionality:
        LOG_IN_K.append(str(e))
        return 1.0
    a = args[0]
    if isinstance(a, pint.Quantity):
        a = a.to('dimensionless').magnitude
    return float(getattr(math, fname.lower())(a))

def dimstr(q):
    return str(q.dimensionality) if isinstance(q, pint.Quantity) else '1'

def check_units():
    env = unit_env()
    bad = []
    # functions: computed units must match declared units
    for f, s in FUN:
        q = ueval(P(s), env)
        q = q if isinstance(q, pint.Quantity) else Q_(q, '')
        if q.dimensionality != Q_(1.0, FUNITS[f]).dimensionality:
            bad.append((f, str(q.units), FUNITS[f]))
        env[f] = Q_(1.0, FUNITS[f])
    rep = []
    for k, eq in M['equations'].items():
        f0 = ueval(P(eq['F0']), env)
        F1 = eq['F1'] if isinstance(eq['F1'], list) else [eq['F1'].replace('_i', '_' + c) for c in 'xyz']
        for s in F1:
            f1 = ueval(P(s), env)
            d1 = (f1 / ureg.m) if isinstance(f1, pint.Quantity) else Q_(f1, '1/m')
            d0 = f0 if isinstance(f0, pint.Quantity) else Q_(f0, '')
            if d1.dimensionality != d0.dimensionality:
                bad.append(('eq ' + k, dimstr(d0), dimstr(d1)))
        rep.append('%s: F0 [%s]' % (k, (f0 if isinstance(f0, pint.Quantity) else Q_(f0, '')).to_base_units().units))
    for k, s in M['to_contract'].items():
        q = ueval(P(s), env)
        rep.append('to %s [%s]' % (k, dimstr(q)))
    for p in M['params']:
        if 'resolution' in p:
            for s in p['resolution']['bounds'] + [p['resolution']['choice']]:
                q = ueval(P(str(s)), env)
                if dimstr(q) != '[length]':
                    bad.append((p['name'], s))
    print('UNITS:', ' ; '.join(rep), '; mismatches', bad, '; log of a temperature in K (law convention):', len(LOG_IN_K))

# ---- equations against S078/S087 -------------------------------------------
X, Y, Tt = sp.symbols('x y t')
VAL = {n: p['value'] for n, p in PAR.items() if 'value' in p}
VAL.update({'temp0': -40.0, 'alpha_c': 0.01, 'theta': 1.2})
VAL['W'] = VAL['L_x'] / 600
VAL['xi_g'] = VAL['L_x'] / 600
VAL['ell_s'] = math.sqrt(VAL['L_x'] / (600 * VAL['kappa_gmax']))
# smooth test fields (all in the open admissible ranges; psi_s inside (1/2, 1) and (0, 1/2) both used)
L = 1e-6
def test_fields(branch):
    ps0 = 0.75 if branch == 'hi' else 0.3
    return {
        'psi_s': ps0 + 0.1*sp.sin(X/L + 0.3) * sp.cos(Y/L) * (1 + Tt/1000),
        'phi': sp.Rational(1, 2) + sp.Rational(3, 10)*sp.tanh(X/L - Y/(2*L) + Tt/100),
        'rho_v': 1.7e-5*(1 + 0.003*sp.sin(X/L + Y/(3*L) + Tt/50)),
        'T': -40 + 0.01*sp.cos(X/(2*L)) * sp.sin(Y/L + Tt/20),
        'pore_mask': sp.Rational(1, 2) + sp.sin(X/L)/3,
    }

def model_residual(eq, fld):
    sub = {}
    for u, ex in fld.items():
        sub[sp.Symbol(u)] = ex
        sub[sp.Symbol('grad_%s_x' % u)] = sp.diff(ex, X)
        sub[sp.Symbol('grad_%s_y' % u)] = sp.diff(ex, Y)
        sub[sp.Symbol('grad_%s_z' % u)] = 0
        sub[sp.Symbol('%s_t' % u)] = sp.diff(ex, Tt)
    vals = {sp.Symbol(k): v for k, v in VAL.items()}
    F0 = expand(P(eq['F0'])).subs(sub).subs(vals)
    F1 = eq['F1'] if isinstance(eq['F1'], list) else [eq['F1'].replace('_i', '_' + c) for c in 'xyz']
    F1x = expand(P(F1[0])).subs(sub).subs(vals)
    F1y = expand(P(F1[1])).subs(sub).subs(vals)
    return F0 - sp.diff(F1x, X) - sp.diff(F1y, Y)

def reference_residuals(fld):
    """S078 result (as consolidated by S087) written directly, with T in K = T + 273.15"""
    v = {k: sp.Float(val) for k, val in VAL.items()}
    psi_s, phi, rho_v, Tc, Pm = fld['psi_s'], fld['phi'], fld['rho_v'], fld['T'], fld['pore_mask']
    TK = Tc + v['T_abs']; T0K = v['temp0'] + v['T_abs']
    m = v['ell_s'] / v['xi_g']
    c = sp.Min(sp.Max(psi_s, 0), sp.Rational(1, 2)); d = sp.Max(sp.Min(psi_s, 1), sp.Rational(1, 2))
    Ssh = (2*c)**m * (1 - (2 - 2*d)**m/2)
    w = v['delta_w'] + (1 - v['delta_w'])*Ssh
    ag = v['delta_a'] + (1 - v['delta_a'])*sp.Min(sp.Max(1 - phi, 0), 1)
    rvs = v['m_w']*sp.exp(v['k_p0']/TK + v['k_p1'] + v['k_p2']*TK + v['k_p3']*TK**2 + v['k_p4']*TK**3 + v['k_p5']*sp.log(TK))/(v['k_B']*TK)
    Dv = v['D_wa0']*(TK/v['T_wa0'])**v['n_wa']
    d0 = v['gamma_iv']*v['m_w']/(v['rho_i']*v['k_B']*TK)
    beta = sp.sqrt(2*sp.pi*v['m_w']/(v['k_B']*TK))/v['alpha_c']
    Cg = v['p_gas']*v['M_a']*v['c_a']/(v['N_A']*v['k_B']*T0K)
    eps_rho = v['gamma_iv']*v['m_w']/(v['n_rho']*v['rho_i']*v['k_B']*T0K*v['R_ref'])
    W = v['W']; da = v['delta_a']
    Np = sp.diff(phi, X)**2 + sp.diff(phi, Y)**2 + da**2/W**2
    gx, gy = sp.diff(rho_v*TK, X), sp.diff(rho_v*TK, Y)
    Gn = (sp.diff(phi, X)*gx + sp.diff(phi, Y)*gy)/Np
    Jx = -Dv*(ag*gx + (1 - ag)*sp.diff(phi, X)*Gn)/TK
    Jy = -Dv*(ag*gy + (1 - ag)*sp.diff(phi, Y)*Gn)/TK
    k = v['k_i']*w*phi + v['k_a']*w*(1 - phi) + v['k_r']*(1 - w)
    C = v['c_i']*v['rho_i']*w*phi + Cg*w*(1 - phi) + v['c_r']*v['rho_r']*(1 - w)
    Us = rho_v/rvs - 1
    Glim = sp.Max(0, v['eps_v']*rvs/sp.Max(rho_v, eps_rho*rvs) - 1)*sp.Max(sp.diff(phi, Tt), 0)
    lam = sp.sqrt(2)*W*v['rho_i']*v['k_B']*TK/(6*v['gamma_iv']*v['m_w'])
    ae = 0.5539003 - 0.7853982*da
    tau41 = W**2*v['rho_i']*v['k_B']*TK*(v['rho_i']*beta + ae*(v['rho_i'] - rvs)*W/Dv)/(rvs*v['gamma_iv']*v['m_w'])
    sb = sp.Min(sp.Max(lam*Us, -sp.Rational(1, 2)), sp.Rational(1, 2))
    tau = tau41/(1 + 1.9582*sb**2 - 7.5986*sb**4 + 24.7965*sb**6 - 34.8477*sb**8)
    dS = m*((2*c)**(m - 1) + (2 - 2*d)**(m - 1) - 1)
    gpsi = sp.sqrt(dS**2*(sp.diff(psi_s, X)**2 + sp.diff(psi_s, Y)**2) + da**2/W**2)
    Fwet = sp.sqrt(2)*W*sp.cos(v['theta'])*phi*(1 - phi)*gpsi
    R = {}
    R['psi_s'] = psi_s - Pm - sp.diff(v['ell_s']**2*sp.diff(psi_s, X), X) - sp.diff(v['ell_s']**2*sp.diff(psi_s, Y), Y)
    R['phi'] = (w*tau*(sp.diff(phi, Tt) + Glim) - sp.diff(W**2*Ssh*sp.diff(phi, X), X) - sp.diff(W**2*Ssh*sp.diff(phi, Y), Y)
                + 2*Ssh*phi*(1 - phi)*(1 - 2*phi) - 30*Ssh*lam*phi**2*(1 - phi)**2*Us - Fwet)
    mt = w*(v['rho_i']*phi + ag*rho_v)
    R['rho_v'] = -sp.diff(mt, Tt) - sp.diff(Ssh*Jx, X) - sp.diff(Ssh*Jy, Y)
    et = C*(Tc - v['temp0']) + v['L_sub']*w*ag*rho_v
    R['T'] = -sp.diff(et, Tt) - sp.diff(-k*sp.diff(Tc, X) + v['L_sub']*Ssh*Jx, X) - sp.diff(-k*sp.diff(Tc, Y) + v['L_sub']*Ssh*Jy, Y)
    return R, dict(w=w, ag=ag, mt=mt, et=et, k=k, Jx=Jx, Jy=Jy, Ssh=Ssh)

PTS = [(0.3e-6, -0.2e-6, 5.0), (1.1e-6, 0.7e-6, 0.0), (-0.8e-6, 1.9e-6, 30.0)]

def check_equations():
    out = []
    for br in ('hi', 'lo'):
        fld = test_fields(br)
        R, _ = reference_residuals(fld)
        for k, eq in M['equations'].items():
            Rm = model_residual(eq, fld)
            worst = 0.0
            for (xx, yy, tt) in PTS:
                a = float(Rm.subs({X: xx, Y: yy, Tt: tt}).evalf(30))
                b = float(R[k].subs({X: xx, Y: yy, Tt: tt}).evalf(30))
                worst = max(worst, abs(a - b) / max(abs(b), 1e-300))
            out.append('%s/%s rel diff %.1e' % (k, br, worst))
    print('EQS: model F0 - div F1 vs S078/S087 residual:', ' ; '.join(out))

def check_conservation():
    """dm_dt and de_dt are the exact time derivatives of m_t and e_t; R_e - L_sub R_m is conduction + ice latent source"""
    fld = test_fields('hi')
    sub = {}
    for u, ex in fld.items():
        sub[sp.Symbol(u)] = ex
        for c, var in (('x', X), ('y', Y)):
            sub[sp.Symbol('grad_%s_%s' % (u, c))] = sp.diff(ex, var)
        sub[sp.Symbol('grad_%s_z' % u)] = 0
        sub[sp.Symbol('%s_t' % u)] = sp.diff(ex, Tt)
    vals = {sp.Symbol(k): v for k, v in VAL.items()}
    get = lambda n: expand(sp.Symbol(n)).subs(sub).subs(vals)
    worst = []
    for st, dt in (('m_t', 'dm_dt'), ('e_t', 'de_dt')):
        a = sp.diff(get(st), Tt); b = get(dt)
        worst.append(max(abs(float((a - b).subs({X: p[0], Y: p[1], Tt: p[2]}).evalf(30))) / abs(float(a.subs({X: p[0], Y: p[1], Tt: p[2]}).evalf(30)) + 1e-300) for p in PTS))
    # symbolic: R_e - L_sub R_m
    eqm, eqe = M['equations']['rho_v'], M['equations']['T']
    f0 = sp.simplify(expand(P(eqe['F0'])) - sp.Symbol('L_sub')*expand(P(eqm['F0'])))
    f1 = [sp.simplify(expand(P(a)) - sp.Symbol('L_sub')*expand(P(b))) for a, b in zip(eqe['F1'], eqm['F1'])]
    kv = expand(sp.Symbol('k_v'))
    cond = [sp.simplify(f1[i] + kv*sp.Symbol('grad_T_' + c)) for i, c in enumerate('xy')]
    print('CONS: rel |d_t m_t - dm_dt| = %.1e ; rel |d_t e_t - de_dt| = %.1e ; F1(R_e) - L_sub F1(R_m) + k grad T =' % tuple(worst), cond,
          '; F0(R_e) - L_sub F0(R_m) contains rho_v_t:', sp.Symbol('rho_v_t') in sp.expand(f0).free_symbols)

# ---- contract round trip ---------------------------------------------------
def lamb(s, names):
    e = P(s, extra=['ice_fraction', 'gas_fraction'])
    return sp.lambdify([sp.Symbol(n) for n in names], e.subs({sp.Symbol(k): v for k, v in VAL.items()}),
                       modules=[{'Max': np.maximum, 'Min': np.minimum, 'Abs': np.abs}, 'numpy'])

def check_roundtrip():
    rng = np.random.default_rng(1)
    n = 200000
    VAL['temp0'] = -40.0
    fin = ['psi_s', 'phi', 'rho_v', 'T', 'pore_mask']
    to = {k: lamb(s, fin) for k, s in M['to_contract'].items()}
    cn = ['ice_fraction', 'gas_fraction', 'T', 'rho_v', 'pore_mask']
    back = {k: lamb(s, cn) for k, s in M['from_contract'].items()}
    gv = {f['name']: lamb(f['grain_value'], cn) for f in M['fields']}
    res = []
    for label, lo_ps, hi_ps in (('test_range', 0.6, 0.95), ('full [0,1]', 1e-3, 1.0)):
        st = {'psi_s': rng.uniform(lo_ps, hi_ps, n), 'phi': rng.uniform(0, 1, n),
              'rho_v': rng.uniform(0, 1e-4, n), 'T': rng.uniform(-80, 0, n),
              'pore_mask': rng.integers(0, 2, n).astype(float)}
        args = [st[k] for k in fin]
        c = {k: np.broadcast_to(f(*args), (n,)).astype(float) for k, f in to.items()}
        res.append('%s fractions: min ice %.1e, min gas %.1e, max sum-1 %.1e' % (label, c['ice_fraction'].min(), c['gas_fraction'].min(), (c['ice_fraction'] + c['gas_fraction']).max() - 1))
        cargs = [c['ice_fraction'], c['gas_fraction'], c['T'], c['rho_v'], st['pore_mask']]
        for f in FIELDS:
            mp = np.broadcast_to(back[f](*cargs), (n,))
            g = np.broadcast_to(gv[f](*cargs), (n,))
            val = np.where(st['pore_mask'] == 0, g, mp)
            err = np.max(np.abs(val - st[f]) / np.maximum(np.abs(st[f]), 1e-30 if f != 'psi_s' else 1))
            res.append('%s %s %.1e' % (label, f, err))
    # finiteness for contract input with zero fractions in a grain
    z = np.zeros(4)
    fz = [back[f](z, z, z - 40, z, z) for f in FIELDS] + [gv[f](z, z, z - 40, z, z) for f in FIELDS]
    print('ROUNDTRIP: max error (relative; absolute for psi_s):', ' ; '.join(res), '; finite at zero fractions:', all(np.all(np.isfinite(a)) for a in fz))

# ---- parameter values and resolution bounds ---------------------------------
def check_values():
    flat = {}
    for g, d in PJ.items():
        if isinstance(d, dict):
            for k, v in d.items():
                if isinstance(v, dict) and 'value' in v and not isinstance(v['value'], list):
                    flat[k] = v['value']
    alias = {'p_gas': PJ['conditions']['pressure']['value'], 'T_lo_C': PJ['conditions']['temperature']['value'][0]}
    mism = []
    used = 0
    for n, p in PAR.items():
        ref = alias.get(n, flat.get(n))
        if ref is not None:
            used += 1
            if p['value'] != ref:
                mism.append((n, p['value'], ref))
    vals = {sp.Symbol(k): v for k, v in VAL.items() if k not in ('temp0',)}
    out = []
    for Tc in (-80.0, -73.15, 0.0):
        s = dict(vals); s[sp.Symbol('T')] = Tc; s[sp.Symbol('temp0')] = Tc
        r = [float(expand(sp.Symbol(n)).subs(s)) for n in ('rho_vs', 'D_v', 'd_0', 'lam_c', 'C_g', 'eps_rho')]
        out.append('T=%g C: rho_vs %.4g, D_v %.4g, d_0 %.4g, lam_c %.4g, C_g %.5g, eps_rho %.4g' % ((Tc,) + tuple(r)))
    print('VALUES: params matched to parameters.json', used, '; mismatches', mism, '; eps_v =', PAR['eps_v']['value'], ';', ' ; '.join(out))

def check_resolution():
    out = []
    ok = True
    for T0 in (-80.0, -40.0, 0.0):
        for th in np.radians([20, 45, 89.999, 90, 135, 160]):
            env = dict(VAL); env.update({'temp0': T0, 'theta': th})
            sub = {sp.Symbol(k): v for k, v in env.items() if k not in ('W', 'xi_g', 'ell_s')}
            ch = {}
            for n in ('W', 'xi_g', 'ell_s'):
                ch[n] = float(P(PAR[n]['resolution']['choice']).subs(sub))
            sub.update({sp.Symbol(k): v for k, v in ch.items()})
            for n in ('W', 'xi_g', 'ell_s'):
                r = PAR[n]['resolution']
                lo = float(P(str(r['bounds'][0])).subs(sub)); hi = float(P(str(r['bounds'][1])).subs(sub))
                if not (lo <= ch[n] * (1 + 1e-12) and ch[n] <= hi * (1 + 1e-12)):
                    ok = False; out.append('FAIL %s T0=%g th=%.1f: %g not in [%g, %g]' % (n, T0, np.degrees(th), ch[n], lo, hi))
            if T0 == -80.0 and abs(np.degrees(th) - 20) < 1e-6:
                for n in ('W', 'xi_g', 'ell_s'):
                    r = PAR[n]['resolution']
                    lo = float(P(str(r['bounds'][0])).subs(sub)); hi = float(P(str(r['bounds'][1])).subs(sub))
                    out.append('%s = %.4g in [%.4g, %.4g] m, h = %.4g m' % (n, ch[n], lo, hi, ch[n] / r['elements_per_length']))
    print('RES: all choices inside bounds over T0 in {-80,-40,0} C and theta in [20,160] deg:', ok, ';', ' ; '.join(out))

if __name__ == '__main__':
    for f in (check_schema, check_names, check_units, check_values, check_resolution, check_roundtrip, check_conservation, check_equations):
        try:
            f()
        except Exception as ex:
            import traceback; traceback.print_exc()
            print(f.__name__, 'FAILED:', repr(ex))
