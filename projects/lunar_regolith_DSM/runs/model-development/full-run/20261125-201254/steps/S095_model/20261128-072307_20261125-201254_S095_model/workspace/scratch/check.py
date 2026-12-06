"""Checks of model.json (S095). Run: python scratch/check.py"""
import json, math, os, re, random
import sympy as sp
from sympy.parsing.sympy_parser import parse_expr
import pint

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, '..')
M = json.load(open(os.path.join(ROOT, 'model.json')))
SCHEMA = json.load(open(os.path.join(ROOT, 'inputs', 'model_format.schema.json')))
ureg = pint.UnitRegistry()

FUNCS = {'exp': sp.exp, 'log': sp.log, 'sqrt': sp.sqrt, 'tanh': sp.tanh, 'sinh': sp.sinh, 'cosh': sp.cosh,
         'sin': sp.sin, 'cos': sp.cos, 'Abs': sp.Abs, 'Max': sp.Max, 'Min': sp.Min, 'pi': sp.pi}
fields = [f['name'] for f in M['fields']]
aux = [a['name'] for a in M['aux']]
params = {p['name']: p for p in M['params']}
funcs = [(f['name'], f['expr'], f.get('units')) for f in M['functions']]
CONTRACT = ['ice_fraction', 'gas_fraction', 'T', 'rho_v']

def base_names():
    n = {}
    for f in M['fields']:
        u = f['name']; n[u] = f['units']; n[u + '_t'] = f'({f["units"]})/s'
        for c in 'xyz': n[f'grad_{u}_{c}'] = f'({f["units"]})/m'
    for a in M['aux']:
        n[a['name']] = a['units']
        for c in 'xyz': n[f'grad_{a["name"]}_{c}'] = f'({a["units"]})/m'
    for p in M['params']: n[p['name']] = p['units']
    for c in 'xyz': n[c] = 'm'
    n['t'] = 's'
    return n

BASE = base_names()
ALLNAMES = dict(BASE)
for (nm, e, u) in funcs: ALLNAMES[nm] = u
LD = {k: sp.Symbol(k) for k in ALLNAMES}
LD.update(FUNCS)

def P(s, extra=()):
    d = dict(LD)
    for k in extra: d[k] = sp.Symbol(k)
    return parse_expr(str(s), local_dict=d)

# ---------------- units engine ----------------
class UErr(Exception): pass
def U(s): return ureg.parse_units(s) if s not in ('1',) else ureg.dimensionless
def dims(e, umap):
    if e.is_Number or e in (sp.pi,) or isinstance(e, sp.NumberSymbol): return ('num', ureg.dimensionless, e)
    if e.is_Symbol: return ('q', umap[str(e)], None)
    if isinstance(e, sp.Add):
        us = [dims(a, umap) for a in e.args]
        ref = [u for u in us if not (u[0] == 'num' and u[2] == 0)]
        d0 = (1 * ref[0][1]).dimensionality
        for u in ref:
            if (1 * u[1]).dimensionality != d0: raise UErr(f'Add mismatch in {e}: {[str(x[1]) for x in ref]}')
        return ('q', ref[0][1], None)
    if isinstance(e, sp.Mul):
        u = ureg.dimensionless
        for a in e.args: u = u * dims(a, umap)[1]
        return ('q', u, None)
    if isinstance(e, sp.Pow):
        b = dims(e.base, umap); ex = e.exp
        if ex.is_Number: return ('q', b[1] ** float(ex), None)
        if not (1 * b[1]).dimensionless: raise UErr(f'non-numeric power of dimensional base in {e}')
        if not (1 * dims(ex, umap)[1]).dimensionless: raise UErr(f'dimensional exponent in {e}')
        return ('q', ureg.dimensionless, None)
    if isinstance(e, (sp.exp, sp.log, sp.sin, sp.cos, sp.tanh, sp.sinh, sp.cosh)):
        a = dims(e.args[0], umap)
        if not (1 * a[1]).dimensionless: raise UErr(f'dimensional argument of {e.func}: {a[1]} in {e}')
        return ('q', ureg.dimensionless, None)
    if isinstance(e, sp.Abs): return dims(e.args[0], umap)
    if isinstance(e, (sp.Max, sp.Min)):
        us = [dims(a, umap) for a in e.args]
        ref = [u for u in us if not (u[0] == 'num' and u[2] == 0)]
        d0 = (1 * ref[0][1]).dimensionality
        for u in ref:
            if (1 * u[1]).dimensionality != d0: raise UErr(f'{e.func} argument mismatch in {e}')
        return ('q', ref[0][1], None)
    raise UErr(f'unknown node {type(e)} {e}')

def same(u1, u2):
    return (1 * u1).to_base_units().units == (1 * u2).to_base_units().units or \
        abs(((1 * u1) / (1 * u2)).to_base_units().magnitude - 1) < 1e-12 and ((1 * u1) / (1 * u2)).dimensionless

def check_units():
    umap = {k: U(v) for k, v in BASE.items()}
    bad = []
    for (nm, e, u) in funcs:
        got = dims(P(e), umap)[1]
        if not same(got, U(u)): bad.append(f'{nm}: got {got}, declared {u}')
        umap[nm] = U(u)
    eqs = []
    for fn, eq in M['equations'].items():
        f0 = dims(P(eq['F0']), umap)[1]
        f1s = [dims(P(c), umap)[1] for c in eq['F1']]
        ok = all(same(f1 / ureg.m, f0) for f1 in f1s)
        eqs.append(f'{fn}: F0 [{(1*f0).to_base_units().units}] div F1 ok={ok}')
        if not ok: bad.append(f'equation {fn}')
    # test ranges, bounds, resolution bounds/choices
    for f in M['fields']:
        for key in ('test_range', 'bounds'):
            for v in f.get(key, []):
                if isinstance(v, str):
                    g = dims(P(v), umap)[1]
                    if not same(g, U(f['units'])): bad.append(f'{f["name"]} {key} {g}')
    for p in M['params']:
        r = p.get('resolution')
        if r:
            for v in r['bounds'] + [r['choice']]:
                g = dims(P(v), umap)[1]
                if not same(g, U(p['units'])): bad.append(f'{p["name"]} resolution {g}')
    # contract
    cu = {'ice_fraction': '1', 'gas_fraction': '1', 'T': 'K', 'rho_v': 'kg/m**3'}
    for k, v in M['to_contract'].items():
        g = dims(P(v), umap)[1]
        if not same(g, U(cu[k])): bad.append(f'to_contract {k}')
    um2 = dict(umap); um2.update({k: U(v) for k, v in cu.items()})
    for k, v in M['from_contract'].items():
        g = dims(P(v, CONTRACT), um2)[1]
        if not same(g, U(BASE[k])): bad.append(f'from_contract {k}')
    print('UNITS:', ' ; '.join(eqs), '; functions, test ranges, bounds, resolution, contract checked; failures:', bad)
    # explicit key ones
    for nm in ['P_vs', 'rho_vs', 'U_s', 'tau_S041', 'G_lim', 's_bar', 'rho_fl']:
        print(f'   {nm}: [{umap[nm]}]')

# ---------------- lint ----------------
def all_exprs():
    out = []
    for f in M['fields']:
        for k in ('test_range', 'bounds'):
            out += [(f'{f["name"]}.{k}', v) for v in f.get(k, []) if isinstance(v, str)]
        if 'grain_value' in f: out.append((f'{f["name"]}.grain_value', f['grain_value']))
    for p in M['params']:
        r = p.get('resolution')
        if r: out += [(p['name'] + '.res', v) for v in r['bounds'] + [r['choice']]]
    out += [(n, e) for (n, e, u) in funcs]
    for k, eq in M['equations'].items():
        out.append((k + '.F0', eq['F0'])); out += [(k + '.F1', c) for c in eq['F1']]
    out += [('to.' + k, v) for k, v in M['to_contract'].items()]
    out += [('from.' + k, v) for k, v in M['from_contract'].items()]
    return out

def check_lint():
    try:
        import jsonschema
        jsonschema.validate(M, SCHEMA); sch = 'valid'
    except ImportError:
        sch = 'jsonschema not installed'
    except Exception as ex:
        sch = 'INVALID: ' + str(ex)[:200]
    dec = re.compile(r'(?<![A-Za-z_0-9])(\d+\.\d*|\.\d+|\d+[eE][-+]?\d+)')
    decs, undeclared, bare_e = [], [], []
    known = set(ALLNAMES) | set(FUNCS) | set(CONTRACT)
    defined = set(BASE)
    for (nm, e, u) in funcs:
        for tok in re.findall(r'[A-Za-z_][A-Za-z0-9_]*', e):
            if tok not in FUNCS and tok not in defined: undeclared.append(f'{nm}:{tok}')
        defined.add(nm)
    for (where, s) in all_exprs():
        if dec.search(s): decs.append(where)
        for tok in re.findall(r'[A-Za-z_][A-Za-z0-9_]*', s):
            if tok not in known: undeclared.append(f'{where}:{tok}')
            if tok in ('e', 'E', 'I', 'N', 'O', 'Q', 'S'): bare_e.append(f'{where}:{tok}')
    reserved = [n for n in ALLNAMES if n in ('e', 'E', 'I', 'N', 'O', 'Q', 'S', 'pi', 'x', 'y', 'z', 't', 'beta', 'gamma', 'lambda', 'zeta')
                and n not in ('x', 'y', 'z', 't')]
    fn_t = [n for (n, e, u) in funcs if n.endswith('_t')]
    eqs_ok = sorted(M['equations']) == sorted(fields) and sorted(M['from_contract']) == sorted(fields)
    srcs = sorted({p.get('source') for p in M['params'] if p.get('source')})
    print(f'LINT: schema {sch} ; bare decimals in expressions: {decs} ; undeclared/out-of-order: {undeclared} ; '
          f'reserved names: {reserved} ; bare e/E/I/N/O/Q/S: {bare_e} ; function names ending _t: {fn_t} ; '
          f'one equation and one back map per field: {eqs_ok} ; sources used: {srcs}')

# ---------------- numeric evaluation ----------------
def num(p):
    return p.get('value')

def param_env(temp0, alpha_c, theta):
    env = {}
    for p in M['params']:
        if 'value' in p: env[p['name']] = p['value']
    env['temp0'] = temp0; env['alpha_c'] = alpha_c; env['theta'] = theta
    for p in M['params']:
        r = p.get('resolution')
        if r: env[p['name']] = ev(r['choice'], env)
    return env

MODS = [{'Min': min, 'Max': max, 'Abs': abs}, 'math']
_cache = {}
def ev(s, env, extra=()):
    key = (s, tuple(sorted(env)))
    e = P(s, extra)
    syms = sorted(e.free_symbols, key=str)
    f = sp.lambdify(syms, e, modules=MODS)
    return f(*[env[str(x)] for x in syms])

def eval_all(state, env):
    E = dict(env); E.update(state)
    for (nm, e, u) in funcs: E[nm] = ev(e, E)
    out = {}
    for k, eq in M['equations'].items():
        out[k] = (ev(eq['F0'], E), [ev(c, E) for c in eq['F1']])
    return out, E

def rand_state(env, rng, psi=None, phi=None):
    TC = env['temp0']; TK = TC + 273.15
    pvs = math.exp(-5865.0 / TK + 22.24 + 0.01375 * TK - 3.403e-05 * TK**2 + 2.697e-08 * TK**3 + 0.6918 * math.log(TK))
    rvs = 2.9915e-26 * pvs / (1.380649e-23 * TK)
    s = {'psi_s': psi if psi is not None else rng.uniform(0.6, 0.9),
         'phi': phi if phi is not None else rng.uniform(0.2, 0.8),
         'rho_v': rvs * rng.uniform(1 - 1e-3, 1 + 1e-3),
         'T': TC + rng.uniform(-0.05, 0.05), 'pore_mask': 1.0}
    s['psi_s_t'] = 0.0
    s['phi_t'] = rng.uniform(-1e-4, 1e-4); s['rho_v_t'] = rvs * rng.uniform(-1e-6, 1e-6); s['T_t'] = rng.uniform(-1e-4, 1e-4)
    for u, sc in (('psi_s', 1e5), ('phi', 3e6), ('rho_v', rvs * 1e2), ('T', 1e3), ('pore_mask', 1e5)):
        for c in 'xyz': s[f'grad_{u}_{c}'] = rng.uniform(-1, 1) * sc
    for c in 'xyz': s[c] = 0.0
    s['t'] = 0.0
    return s, rvs

def check_laws():
    out = []
    for TC in (-80.0, -40.0, 0.0):
        env = param_env(TC, 1e-3, 1.4)
        s, rvs = rand_state(env, random.Random(1))
        s['T'] = TC   # exact temperature for the law values
        _, E = eval_all(s, env)
        TK = TC + 273.15
        out.append(f'T={TK:.2f} K: P_vs={E["P_vs"]:.4e} Pa rho_vs={E["rho_vs"]:.4e} kg/m3 D_v={E["D_v"]:.4e} '
                   f'C_g={E["C_g"]:.1f} eps_rho={E["eps_rho"]:.4e} lam_c={E["lam_c"]:.2f} tau_S041={E["tau_S041"]:.3e} s')
    print('LAWS: ' + ' ; '.join(out) + ' ; S085 reference rho_vs(193.15)=6.1531e-07, rho_vs(273.15)=4.8498e-03')

# ---------------- reference transcription (independent of model.json strings) ----------------
def ref_parts(s, env):
    """F0 and F1 transcribed from S078 S2/S3/S12, S087 S9-S11, S091 S4-S6, with T_K = T + 273.15."""
    g = lambda k: s[k]
    TK = s['T'] + 273.15; T0 = env['temp0'] + 273.15
    W, xi, ls = env['W'], env['xi_g'], env['ell_s']; m = ls / xi
    dw, da = 1e-6, 1e-5
    mw, kB, ri = 2.9915e-26, 1.380649e-23, 919.0
    Pvs = math.exp(-5865.0 / TK + 22.24 + 0.01375 * TK - 3.403e-05 * TK**2 + 2.697e-08 * TK**3 + 0.6918 * math.log(TK))
    rvs = mw * Pvs / (kB * TK)
    Dv = 2.178e-05 * (TK / 273.15) ** 1.81
    beta = math.sqrt(2 * math.pi * mw / (kB * TK)) / env['alpha_c']
    d0 = 0.109 * mw / (ri * kB * TK)
    ps = s['psi_s']; c = min(max(ps, 0), 0.5); d = max(min(ps, 1), 0.5)
    Sm = (2 * c) ** m * (1 - (2 - 2 * d) ** m / 2)
    dS = m * ((2 * c) ** (m - 1) + (2 - 2 * d) ** (m - 1) - 1)
    w = dw + (1 - dw) * Sm
    phi = s['phi']; rv = s['rho_v']
    ag = da + (1 - da) * min(max(1 - phi, 0), 1)
    gp = [g('grad_phi_' + c_) for c_ in 'xyz']
    gq = [TK * g('grad_rho_v_' + c_) + rv * g('grad_T_' + c_) for c_ in 'xyz']
    N = sum(x * x for x in gp) + da**2 / W**2
    Gn = sum(a * b for a, b in zip(gp, gq)) / N
    J = [-Dv / TK * (ag * gq[i] + (1 - ag) * gp[i] * Gn) for i in range(3)]
    Cg = 101325.0 * 0.0289644 * 1044.0 / (1.380649e-23 * 6.02214076e23 * T0)
    k = 2.29 * w * phi + 0.02 * w * (1 - phi) + 1.7 * (1 - w)
    C = 1960.0 * ri * w * phi + Cg * w * (1 - phi) + 840.0 * 2900.0 * (1 - w)
    lam = math.sqrt(2) * W * ri * kB * TK / (6 * 0.109 * mw)
    ae = 0.4901291 + 0.0637712 - 0.7853982 * da
    tauS = W**2 * ri * kB * TK * (ri * beta + ae * (ri - rvs) * W / Dv) / (rvs * 0.109 * mw)
    Us = rv / rvs - 1
    sb = min(max(lam * Us, -0.5), 0.5)
    Q = 1 + 1.9582 * sb**2 - 7.5986 * sb**4 + 24.7965 * sb**6 - 34.8477 * sb**8
    tau = tauS / Q
    eps_rho = 0.109 * mw / (100 * ri * kB * T0 * 24e-6)
    Glim = max(0, 1e-3 * rvs / max(rv, eps_rho * rvs) - 1) * max(s['phi_t'], 0)
    gps = math.sqrt(dS**2 * sum(g('grad_psi_s_' + c_) ** 2 for c_ in 'xyz') + da**2 / W**2)
    Fwet = math.sqrt(2) * W * math.cos(env['theta']) * phi * (1 - phi) * gps
    Rphi0 = w * tau * (s['phi_t'] + Glim) + Sm * 2 * phi * (1 - phi) * (1 - 2 * phi) - Sm * lam * 30 * phi**2 * (1 - phi)**2 * Us - Fwet
    # storage: direct time derivative of m_t and e_t along a straight path (central difference)
    def stores(h):
        ph = phi + s['phi_t'] * h; r = rv + s['rho_v_t'] * h; Tc = s['T'] + s['T_t'] * h
        a = da + (1 - da) * min(max(1 - ph, 0), 1)
        Ch = 1960.0 * ri * w * ph + Cg * w * (1 - ph) + 840.0 * 2900.0 * (1 - w)
        return w * (ri * ph + a * r), Ch * (Tc - env['temp0']) + 2830000.0 * w * a * r
    # m_t and e_t are quadratic in h along the path, so the central difference is exact for any h;
    # a large h (phi moves by <= 1e-3, inside (0,1)) keeps round-off of the increments small.
    hh = 10.0
    (m1, e1), (m2, e2) = stores(hh), stores(-hh)
    dm = (m1 - m2) / (2 * hh); de = (e1 - e2) / (2 * hh)
    return {'psi_s': (ps - s['pore_mask'], [ls**2 * g('grad_psi_s_' + c_) for c_ in 'xyz']),
            'phi': (Rphi0, [Sm * W**2 * x for x in gp]),
            'rho_v': (-dm, [Sm * x for x in J]),
            'T': (-de, [-k * g('grad_T_' + c_) + 2830000.0 * Sm * J[i] for i, c_ in enumerate('xyz')])}

def check_equivalence():
    rng = random.Random(7); worst = {k: 0.0 for k in fields}; n = 0
    for TC in (-80.0, -40.0, 0.0):
        for alpha in (1e-4, 1e-3, 1.0):
            for th in (math.radians(20), math.radians(90), math.radians(160)):
                env = param_env(TC, alpha, th)
                for _ in range(4):
                    s, _ = rand_state(env, rng)
                    mod, _ = eval_all(s, env); ref = ref_parts(s, env); n += 1
                    for k in fields:
                        a = [mod[k][0]] + mod[k][1]; b = [ref[k][0]] + ref[k][1]
                        for x, y in zip(a, b):
                            sc = max(abs(y), 1e-300)
                            worst[k] = max(worst[k], abs(x - y) / sc)
    print(f'EQUIV: {n} random states over T, alpha_c, theta; max relative |model - derivation| per equation (F0 and F1 parts): '
          + ', '.join(f'{k} {v:.1e}' for k, v in worst.items()))

def check_storage_identity():
    """S091 S8: de_dt - L_sub dm_dt = dC_dt - L_sub rho_i d_t(w phi)."""
    rng = random.Random(3); worst = 0
    env = param_env(-40.0, 1e-3, 1.4)
    for _ in range(20):
        s, _ = rand_state(env, rng)
        _, E = eval_all(s, env)
        lhs = E['de_dt'] - E['L_sub'] * E['dm_dt']
        rhs = E['dC_dt'] - E['L_sub'] * E['rho_i'] * (E['w_dt'] * s['phi'] + E['w_wt'] * s['phi_t'])
        worst = max(worst, abs(lhs - rhs) / (abs(E['L_sub'] * E['dm_dt']) + 1e-300))
    print(f'STORAGE: max |(de_dt - L dm_dt) - (dC_dt - L rho_i d_t(w phi))| / |L dm_dt| = {worst:.1e}')

# ---------------- round trip ----------------
def to_c(s, env):
    E = dict(env); E.update(s)
    return {k: ev(v, E) for k, v in M['to_contract'].items()}

def from_c(c, env, pm):
    E = dict(env); E.update(c); E['pore_mask'] = pm
    out = {}
    for f in M['fields']:
        if pm == 0 and 'grain_value' in f: out[f['name']] = float(ev(f['grain_value'], E, CONTRACT))
        else: out[f['name']] = ev(M['from_contract'][f['name']], E, CONTRACT)
    return out

def check_roundtrip():
    rng = random.Random(11); worst = {k: 0.0 for k in fields}; n = 0
    pw_inner = []
    for TC in (-80.0, -40.0, 0.0):
        env = param_env(TC, 1e-3, 1.4)
        grid = [(p, f) for p in (0.6, 0.75, 0.9) for f in (0.2, 0.5, 0.8)]
        for _ in range(60): grid.append((None, None))
        for (ps, ph) in grid:
            s, _ = rand_state(env, rng, ps, ph)
            c = to_c(s, env); b = from_c(c, env, 1.0); n += 1
            for k in fields: worst[k] = max(worst[k], abs(b[k] - s[k]) / abs(s[k]))
            pw_inner.append((c['ice_fraction'] + c['gas_fraction'] - 1e-6) / (1 - 1e-6))
    print(f'ROUNDTRIP: {n} pore states in the test ranges at T0 = -80, -40, 0 C ; max relative error: '
          + ', '.join(f'{k} {v:.1e}' for k, v in worst.items())
          + f' ; p_w range [{min(pw_inner):.6f}, {max(pw_inner):.6f}] -> floors Max(.,0), Min(.,1) inactive: {0 < min(pw_inner) and max(pw_inner) < 1}'
          + f' ; branch selector picks the upper branch (p_w > 1/2): {min(pw_inner) > 0.5} ; grain_value used: no (pore_mask = 1)')
    # exactness in high precision (mpmath), one state
    import mpmath as mp
    mp.mp.dps = 50
    m = mp.mpf(M and param_env(-40.0, 1e-3, 1.4)['ell_s']) / mp.mpf(param_env(-40.0, 1e-3, 1.4)['xi_g'])
    errs = []
    for ps in (mp.mpf('0.6'), mp.mpf('0.75'), mp.mpf('0.9')):
        Sm = 1 - (2 - 2 * ps) ** m / 2; w = mp.mpf('1e-6') + (1 - mp.mpf('1e-6')) * Sm
        phi = mp.mpf('0.3'); fi, fg = w * phi, w * (1 - phi)
        p = (fi + fg - mp.mpf('1e-6')) / (1 - mp.mpf('1e-6'))
        psb = (2 * min(p, mp.mpf(1) / 2)) ** (1 / m) / 2 + mp.mpf(1) / 2 - (2 - 2 * max(p, mp.mpf(1) / 2)) ** (1 / m) / 2
        errs.append(float(abs(psb - ps))); errs.append(float(abs(fi / (fi + fg) - phi)))
    print(f'ROUNDTRIP(50 digits): max |back(forward(u)) - u| = {max(errs):.1e} (exact inverse; float errors above are round-off)')
    # grains: finiteness of every map
    env = param_env(-40.0, 1e-3, 1.4); fin = True
    for ps in (0.0, 0.02, 0.3, 0.49):
        s, _ = rand_state(env, rng, ps, 0.0); s['pore_mask'] = 0.0
        c = to_c(s, env); fin &= all(math.isfinite(v) for v in c.values())
        b = from_c(c, env, 0.0); fin &= all(math.isfinite(v) for v in b.values())
    c0 = {'ice_fraction': 0.0, 'gas_fraction': 0.0, 'T': -40.0, 'rho_v': 1e-5}
    b0 = from_c(c0, env, 0.0); fin &= all(math.isfinite(v) for v in b0.values())
    print(f'GRAINS: to_contract and from_contract finite where pore_mask = 0 (incl. ice = gas = 0): {fin} ; back map there: {b0}')

def check_kinks():
    """Kinks are away from the test ranges."""
    rng = random.Random(5); ok = dict(sbar=True, glim=True, rfl=True, ag=True)
    for TC in (-80.0, -40.0, 0.0):
        for alpha in (1e-4, 1.0):
            env = param_env(TC, alpha, 1.4)
            for _ in range(50):
                s, _ = rand_state(env, rng)
                _, E = eval_all(s, env)
                ok['sbar'] &= abs(E['lam_c'] * E['U_s']) < 0.5
                ok['glim'] &= E['eps_v'] * E['rho_vs'] / max(s['rho_v'], E['rho_fl']) - 1 < 0
                ok['rfl'] &= s['rho_v'] > E['rho_fl']
                ok['ag'] &= 0 < 1 - s['phi'] < 1
    print('KINKS inactive over the test ranges:', ok)

def check_resolution():
    rows = []; allok = True
    for TC in (-80.0, 0.0):
        for alpha in (1e-4, 1.0):
            for deg in (20, 45, 90, 135, 160):
                env = param_env(TC, alpha, math.radians(deg))
                for nm in ('W', 'xi_g', 'ell_s'):
                    r = params[nm]['resolution']
                    lo, hi = ev(r['bounds'][0], env), ev(r['bounds'][1], env); ch = env[nm]
                    ok = lo <= ch * (1 + 1e-12) and ch <= hi * (1 + 1e-12)
                    allok &= ok
                    if TC == -80.0 and alpha == 1.0 and deg in (20, 90):
                        rows.append(f'{nm}@{deg}deg [{lo*1e6:.4f}, {hi*1e6:.4f}] um choice {ch*1e6:.4f}')
    env = param_env(-40.0, 1e-3, 1.4)
    print('RESOLUTION:', ' ; '.join(rows), f'; m_sh = {env["ell_s"]/env["xi_g"]:.4f} ; h = {env["L_x"]/600*1e6:.4f} um ; '
          f'choice inside bounds for T0 in {{-80, 0}} C, alpha_c in {{1e-4, 1}}, theta 20-160 deg: {allok}')

if __name__ == '__main__':
    check_lint()
    check_units()
    check_laws()
    check_equivalence()
    check_storage_identity()
    check_roundtrip()
    check_kinks()
    check_resolution()
