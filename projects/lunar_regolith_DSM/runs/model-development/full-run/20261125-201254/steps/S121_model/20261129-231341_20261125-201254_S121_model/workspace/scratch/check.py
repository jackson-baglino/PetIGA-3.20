"""Checks of model.json (S121). Run: python scratch/check.py"""
import json, math
import sympy as sp
import pint

ureg = pint.UnitRegistry()
Q = ureg.Quantity
M = json.load(open('model.json'))
OLD = json.load(open('inputs/S107_model.json'))
ALLOWED_F = {'exp', 'log', 'sqrt', 'tanh', 'sinh', 'cosh', 'sin', 'cos', 'Abs', 'Max', 'Min'}
DIRS = 'xyz'


def parse(s):
    loc = {n: sp.Symbol(n) for n in names_all()}
    loc.update({'pi': sp.pi, 'Max': sp.Max, 'Min': sp.Min, 'Abs': sp.Abs, 'exp': sp.exp, 'log': sp.log,
                'sqrt': sp.sqrt, 'tanh': sp.tanh, 'sinh': sp.sinh, 'cosh': sp.cosh, 'sin': sp.sin, 'cos': sp.cos})
    return sp.sympify(s, locals=loc, evaluate=False)


def base_names():
    n = set()
    for f in M['fields']:
        u = f['name']
        n |= {u, u + '_t'} | {f'grad_{u}_{d}' for d in DIRS}
    for a in M['aux']:
        n |= {a['name']} | {f"grad_{a['name']}_{d}" for d in DIRS}
    n |= {p['name'] for p in M['params']}
    n |= {'x', 'y', 'z', 't'}
    return n


def names_all():
    return base_names() | {f['name'] for f in M['functions']} | {'ice_fraction', 'gas_fraction', 'T', 'rho_v'}


# ------------------------------------------------------------------ names
def check_names():
    known = base_names()
    bad = []
    for f in M['functions']:
        e = parse(f['expr'])
        for s in e.free_symbols:
            if s.name not in known:
                bad.append((f['name'], s.name))
        for fn in e.atoms(sp.Function):
            if type(fn).__name__ not in ALLOWED_F:
                bad.append((f['name'], type(fn).__name__))
        known.add(f['name'])
    for k, eq in M['equations'].items():
        F1 = eq.get('F1', [])
        F1 = F1 if isinstance(F1, list) else [F1.replace('_i', '_' + d) for d in DIRS]
        exprs = [eq['F0']] + F1
        for s in exprs:
            for sym in parse(s).free_symbols:
                if sym.name not in known:
                    bad.append((k, sym.name))
    nf = {f['name'] for f in M['fields']}
    contract_ok = set(M['equations']) == nf and set(M['from_contract']) == nf
    cnames = base_names() - {n for n in base_names() if n.startswith('grad_') or n.endswith('_t')}
    cnames -= {f['name'] for f in M['fields']}
    for k, s in M['to_contract'].items():
        for sym in parse(s).free_symbols:
            if sym.name not in base_names() or sym.name.startswith('grad_') or sym.name.endswith('_t'):
                bad.append(('to_contract.' + k, sym.name))
    for k, s in M['from_contract'].items():
        for sym in parse(s).free_symbols:
            if sym.name not in cnames | {'ice_fraction', 'gas_fraction', 'T', 'rho_v'}:
                bad.append(('from_contract.' + k, sym.name))
    dup = [n for n in names_all() if [p['name'] for p in M['params']].count(n) > 1]
    print('NAMES: undeclared/illegal', bad, '; duplicate params', dup, '; equations/from_contract cover fields:',
          contract_ok)


# ------------------------------------------------------------------ units
def qty_env(temp0=-40.0, pore=0.5):
    env = {}
    T0 = temp0 + 273.15
    Pvs = math.exp(-5865.0 / T0 + 22.24 + 0.01375 * T0 - 3.403e-05 * T0 ** 2 + 2.697e-08 * T0 ** 3 + 0.6918 * math.log(T0))
    rvs = 2.9915e-26 * Pvs / (1.380649e-23 * T0)
    typ = {'psi_s': 0.8, 'phi': 0.5, 'rho_v': rvs * 1.0005, 'T_K': T0}
    for f in M['fields']:
        u = ureg(f['units'])
        u = u.units if hasattr(u, 'units') else ureg.dimensionless
        n = f['name']
        env[n] = Q(typ[n], u)
        env[n + '_t'] = Q(1e-3 * typ[n], u / ureg.s)
        for i, d in enumerate(DIRS):
            env[f'grad_{n}_{d}'] = Q(typ[n] * (0.3 + 0.2 * i) * 1e5, u / ureg.m)
    env['pore_mask'] = Q(pore, '')
    for d in DIRS:
        env[f'grad_pore_mask_{d}'] = Q(1e6, '1/m')
    res = {'W': 1.5e-7, 'xi_g': 1.5e-7, 'ell_s': math.sqrt(1.5e-7 * 2.5e-6)}
    for p in M['params']:
        u = ureg(p['units'])
        u = u.units if hasattr(u, 'units') else ureg.dimensionless
        if 'value' in p:
            v = p['value']
        elif p.get('from') == 'temp0':
            v = temp0
        elif p.get('condition') == 'alpha_c':
            v = 0.01
        elif p.get('condition') == 'theta':
            v = 1.4
        else:
            v = res[p['name']]
        env[p['name']] = Q(v, u)
    for c in 'xyz':
        env[c] = Q(1e-6, 'm')
    env['t'] = Q(1.0, 's')
    return env


def ev(e, env):
    if e.is_Symbol:
        return env[e.name]
    if e == sp.pi:
        return Q(math.pi, '')
    if e.is_Number:
        return Q(float(e), '')
    args = e.args
    if e.is_Add:
        vals = [ev(a, env) for a in args]
        out = vals[0]
        for v in vals[1:]:
            if v.dimensionality != out.dimensionality:
                raise ValueError(f'add mismatch {out.units} vs {v.units} in {e}')
            out = out + v.to(out.units)
        return out
    if e.is_Mul:
        out = Q(1.0, '')
        for a in args:
            out = out * ev(a, env)
        return out
    if e.is_Pow:
        b = ev(args[0], env)
        x = ev(args[1], env)
        if not x.dimensionless:
            raise ValueError(f'dimensional exponent in {e}')
        xv = float(x.to('').magnitude)
        if b.dimensionless:
            return Q(float(b.to('').magnitude) ** xv, '')
        return b ** xv
    name = type(e).__name__
    vals = [ev(a, env) for a in args]
    if name in ('Max', 'Min'):
        # a literal 0 carries no units (Max(0, x))
        dims = [v for a, v in zip(args, vals) if not (a.is_Number and a == 0)]
        vals = [Q(0.0, dims[0].units) if (a.is_Number and a == 0) else v for a, v in zip(args, vals)]
        for v in vals[1:]:
            if v.dimensionality != vals[0].dimensionality:
                raise ValueError(f'{name} mismatch in {e}')
        mags = [v.to(vals[0].units).magnitude for v in vals]
        return Q((max if name == 'Max' else min)(mags), vals[0].units)
    if name == 'Abs':
        return abs(vals[0])
    if name == 'sqrt':
        return vals[0] ** 0.5
    if not vals[0].dimensionless:
        raise ValueError(f'dimensional argument of {name} in {e}')
    a = float(vals[0].to('').magnitude)
    return Q(getattr(math, name)(a), '')


def eval_functions(env):
    bad = []
    for f in M['functions']:
        try:
            v = ev(parse(f['expr']), env)
        except Exception as ex:
            bad.append((f['name'], str(ex)))
            continue
        want = ureg(f['units'])
        want = want.units if hasattr(want, 'units') else ureg.dimensionless
        if v.dimensionality != Q(1, want).dimensionality:
            bad.append((f['name'], str(v.units), f['units']))
        env[f['name']] = v
    return bad


def check_units():
    env = qty_env()
    bad = eval_functions(env)
    eqs = {}
    for k, eq in M['equations'].items():
        F0 = ev(parse(eq['F0']), env)
        F1 = eq['F1'] if isinstance(eq['F1'], list) else [eq['F1'].replace('_i', '_' + d) for d in DIRS]
        divs = [ev(parse(c), env) / Q(1, 'm') for c in F1]
        ok = all(d.dimensionality == F0.dimensionality for d in divs)
        eqs[k] = (str(F0.to_base_units().units), ok)
    print('UNITS: functions mismatched', bad, '; equations (F0 units, div F1 same):', eqs)
    fe = env['F_ex_x']
    sw = ev(parse('S_sh*W**2*grad_phi_x'), env)
    print('UNITS: F_ex_x', fe.to_base_units().units, '; S_sh W^2 grad phi', sw.to_base_units().units, '; same:',
          fe.dimensionality == sw.dimensionality, '; D_e', env['D_e'].to_base_units().units, '; tau_e', env['tau_e'].to('s'))


# ------------------------------------------------------------------ equations vs S120
def check_equations():
    s = {n: sp.Symbol(n) for n in names_all()}
    sub = {}
    for f in M['functions']:
        sub[f['name']] = parse(f['expr'])

    def expand(name):
        e = sp.Symbol(name)
        for _ in range(40):
            e2 = e.xreplace({sp.Symbol(k): v for k, v in sub.items()})
            if e2 == e:
                break
            e = e2
        return e
    g = lambda u, d: s[f'grad_{u}_{d}']
    D_e = s['D_v'] * s['rho_vs'] / (s['c_v'] * s['rho_i'])
    chi_e = s['w_wt'] * s['S_sh'] * sp.Min(sp.Max(1 - s['pore_mask'], 0), 1)
    Npsi = sum(g('psi_s', d) ** 2 for d in DIRS) + s['delta_a'] ** 2 / s['ell_s'] ** 2
    G_e = sum(g('psi_s', d) * g('phi', d) for d in DIRS) / Npsi
    ok = []
    for i, d in enumerate(DIRS):
        target = s['S_sh'] * s['W'] ** 2 * g('phi', d) + s['tau_phi'] * D_e * chi_e * G_e * g('psi_s', d)
        F1 = parse(M['equations']['phi']['F1'][i])
        F1 = F1.xreplace({sp.Symbol(k): parse(sub[k].__str__()) if False else sub[k] for k in
                          ('F_ex_x', 'F_ex_y', 'F_ex_z')})
        F1 = F1.xreplace({sp.Symbol(k): sub[k] for k in ('D_e', 'chi_e', 'G_e')})
        F1 = F1.xreplace({sp.Symbol('N_psi'): sub['N_psi']})
        ok.append(sp.simplify(F1 - target) == 0)
    F0_same = M['equations']['phi']['F0'] == OLD['equations']['phi']['F0']
    others = all(M['equations'][k] == OLD['equations'][k] for k in ('psi_s', 'rho_v', 'T_K'))
    print('EQUATIONS: phi F1 equals S120 S4 (x,y,z):', ok, '; phi F0 unchanged from S107:', F0_same,
          '; psi_s, rho_v, T_K equations unchanged:', others)


def check_unchanged():
    oldf = {f['name']: f for f in OLD['functions']}
    newf = {f['name']: f for f in M['functions']}
    changed = [n for n in oldf if n in newf and oldf[n]['expr'] != newf[n]['expr']]
    removed = [n for n in oldf if n not in newf]
    added = [n for n in newf if n not in oldf]
    oldp = {p['name']: p for p in OLD['params']}
    newp = {p['name']: p for p in M['params']}
    pchanged = [n for n in oldp if n in newp and oldp[n] != newp[n]]
    padded = [n for n in newp if n not in oldp]
    keep = ['a_g', 'w_wt', 'S_sh', 'm_t', 'e_t', 'dm_dt', 'de_dt', 'dC_dt', 'C_v', 'k_v', 'J_x', 'tau_phi',
            'lam_c', 'd_0', 'rho_vs', 'U_s', 'G_lim', 'F_wet']
    print('UNCHANGED: functions with changed expr', changed, '; removed', removed, '; added', added,
          '; params changed', pchanged, '; params added', padded,
          '; energy/GT/a_g functions identical:', all(oldf[k]['expr'] == newf[k]['expr'] for k in keep))


# ------------------------------------------------------------------ contract
def check_contract():
    phi, w, rv, ri, da, dw = sp.symbols('phi w rho_v rho_i delta_a delta_w', real=True)
    ag = da + (1 - da) * (1 - phi)  # a_g on phi in [0,1]
    fi, fg = w * phi, w * ag
    mt = w * (ri * phi + ag * rv)
    print('CONTRACT: m_t - (rho_i f_ice + rho_v f_gas) =', sp.simplify(mt - (ri * fi + rv * fg)),
          '; f_ice + f_gas - w - delta_a w phi =', sp.simplify(fi + fg - w - da * w * phi))
    # numeric round trips through the model.json strings
    pv = {p['name']: p.get('value') for p in M['params']}
    pv.update({'W': 1.5e-7, 'xi_g': 1.5e-7, 'ell_s': math.sqrt(1.5e-7 * 2.5e-6)})

    def fnum(s, extra):
        e = parse(s)
        e = e.subs({sp.Symbol(k): v for k, v in pv.items() if v is not None})
        e = e.subs({sp.Symbol(k): v for k, v in extra.items()})
        return float(e)
    err_fb, err_bf, nonfinite = 0.0, 0.0, []
    for psi in [0.0, 0.05, 0.3, 0.5, 0.7, 0.95, 1.0]:
        for ph in [0.0, 0.2, 0.5, 0.9, 1.0]:
            st = {'psi_s': psi, 'phi': ph, 'rho_v': 1e-4, 'T_K': 230.0}
            fi_ = fnum(M['to_contract']['ice_fraction'], st)
            fg_ = fnum(M['to_contract']['gas_fraction'], st)
            c = {'ice_fraction': fi_, 'gas_fraction': fg_, 'T': -43.15, 'rho_v': 1e-4}
            psb = fnum(M['from_contract']['psi_s'], c)
            phb = fnum(M['from_contract']['phi'], c)
            # compare in S_m (psi_s itself is not recoverable where S_m is flat), and phi where S_m > 1e-9
            msh = pv['ell_s'] / pv['xi_g']
            Sm = lambda p: (2 * min(max(p, 0), 0.5)) ** msh * (1 - (2 - 2 * max(min(p, 1), 0.5)) ** msh / 2)
            err_fb = max(err_fb, abs(Sm(psb) - Sm(psi)))
            if Sm(psi) > 1e-9:
                err_bf = max(err_bf, abs(phb - ph))
    # harness inputs incl. grain points: all finite
    gv = {}
    for P in [0.0, 1.0]:
        for share in [0.0, 0.5, 1.0]:
            c = {'ice_fraction': P * share, 'gas_fraction': P * (1 - share), 'T': -40.0, 'rho_v': 1e-4}
            r = tuple(round(fnum(M['from_contract'][k], c), 6) for k in ('psi_s', 'phi'))
            if not all(math.isfinite(x) for x in r):
                nonfinite.append((P, share))
            gv[(P, share)] = r
    print('CONTRACT: max |S_m(psi_b) - S_m(psi)| =', f'{err_fb:.1e}', '; max |phi_b - phi| =', f'{err_bf:.1e}',
          '; harness (pore_mask, share) -> (psi_b, phi_b):', gv, '; non-finite', nonfinite,
          '; grain_value psi_s, phi:', [f.get('grain_value') for f in M['fields'] if f['name'] in ('psi_s', 'phi')])


def rho_vs(T):
    P = math.exp(-5865.0 / T + 22.24 + 0.01375 * T - 3.403e-05 * T ** 2 + 2.697e-08 * T ** 3 + 0.6918 * math.log(T))
    return 2.9915e-26 * P / (1.380649e-23 * T)


def check_excess():
    da, Umax, ri = 1e-5, 0.008, 919.0
    r = rho_vs(273.15)
    m_ex = da * r * (1 + Umax)
    print('EXCESS: rho_vs(T_hi) =', f'{r:.4e}', 'kg/m3 ; volume excess max delta_a =', da,
          '; water excess max delta_a rho_vs(T_hi)(1+U_imax) =', f'{m_ex:.3e}', 'kg/m3 ; / rho_i =', f'{m_ex / ri:.3e}',
          '; without (1+U):', f'{da * r / ri:.3e}')


def check_cv():
    env = qty_env()
    eval_functions(env)
    lo = env['c_v_lo'].to('').magnitude
    hi = env['c_v_hi'].to('').magnitude
    cv = [p['value'] for p in M['params'] if p['name'] == 'c_v'][0]
    tau = {}
    for T0 in (-80.0, -40.0, 0.0):
        e = qty_env(T0)
        eval_functions(e)
        tau[T0] = f"{e['tau_e'].to('s').magnitude:.3g}"
    print('CV: c_v_lo =', f'{lo:.4f}', '; c_v_hi =', f'{hi:.4f}', '; c_v =', cv, 'inside:', lo <= cv <= hi,
          '; tau_e [s] at temp0 -80,-40,0:', tau)


def check_stiffness():
    out = {}
    for T0 in (-80.0, 0.0):
        e = qty_env(T0)
        for p in M['params']:
            if p.get('condition') == 'alpha_c':
                e[p['name']] = Q(1e-4, '')
        e['rho_v'] = Q(rho_vs(T0 + 273.15), 'kg/m**3')
        eval_functions(e)
        r = (e['tau_phi'] * e['D_e'] / e['W'] ** 2).to('').magnitude
        out[T0] = f'{r:.2e}'
    print('STIFF: tau_phi D_e / W^2 at alpha_c = 1e-4, U = 0, temp0 -80, 0:', out)


def check_test_ranges():
    ok = True
    for T0 in (-80.0, -40.0, 0.0):
        for ps in (0.6, 0.9):
            for ph in (0.2, 0.8):
                for rf in (1 - 1e-3, 1 + 1e-3):
                    e = qty_env(T0, pore=0.5)
                    e['psi_s'] = Q(ps, '')
                    e['phi'] = Q(ph, '')
                    e['rho_v'] = Q(rho_vs(T0 + 273.15) * rf, 'kg/m**3')
                    eval_functions(e)
                    if not (0 < ph < 1 and e['S_sh'].magnitude > 0 and e['N_psi'].magnitude > 0):
                        ok = False
                    if abs((e['lam_c'] * e['U_s']).to('').magnitude) >= 0.5:
                        ok = False
    print('TESTRANGE: corners inside, no kink of the new terms or tilt clip active:', ok)


if __name__ == '__main__':
    check_names()
    check_units()
    check_equations()
    check_unchanged()
    check_contract()
    check_excess()
    check_cv()
    check_stiffness()
    check_test_ranges()
