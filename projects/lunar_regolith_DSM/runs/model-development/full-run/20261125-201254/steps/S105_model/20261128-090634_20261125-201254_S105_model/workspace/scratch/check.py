"""Checks of model.json (S105). Run: python scratch/check.py"""
import json, math, re, random
import numpy as np
import sympy as sp
import pint

M = json.load(open('model.json'))
U = pint.UnitRegistry()
FIELDS = [f['name'] for f in M['fields']]
AUX = [a['name'] for a in M['aux']]
PARAMS = {p['name']: p for p in M['params']}
FUNCS = [(f['name'], f['expr']) for f in M.get('functions', [])]
CONTRACT = ['ice_fraction', 'gas_fraction', 'T', 'rho_v']
FUNC_ALLOWED = {'exp', 'log', 'sqrt', 'tanh', 'sinh', 'cosh', 'sin', 'cos', 'Abs', 'Max', 'Min', 'pi'}
NAME_RE = re.compile(r'[A-Za-z][A-Za-z0-9_]*')


def field_names():
    names = set(FIELDS) | set(AUX) | set(PARAMS) | {'x', 'y', 'z', 't'}
    for u in FIELDS:
        names |= {u + '_t', 'grad_%s_x' % u, 'grad_%s_y' % u, 'grad_%s_z' % u, 'grad_%s_i' % u}
    for a in AUX:
        names |= {'grad_%s_x' % a, 'grad_%s_y' % a, 'grad_%s_z' % a}
    return names


def all_exprs():
    out = []
    for f in M['fields']:
        for k in ('test_range', 'bounds'):
            for v in f.get(k, []):
                if isinstance(v, str):
                    out.append(('field %s %s' % (f['name'], k), v, 'param'))
        if isinstance(f.get('grain_value'), str):
            out.append(('grain', f['grain_value'], 'contract'))
    for p in M['params']:
        r = p.get('resolution')
        if r:
            for v in r['bounds'] + [r['choice']]:
                if isinstance(v, str):
                    out.append(('res %s' % p['name'], v, 'param'))
    for n, e in FUNCS:
        out.append(('func %s' % n, e, 'func:' + n))
    for k, eq in M['equations'].items():
        out.append(('eq %s F0' % k, eq['F0'], 'eq'))
        F1 = eq['F1']
        for e in (F1 if isinstance(F1, list) else [F1]):
            out.append(('eq %s F1' % k, e, 'eq'))
    for k, e in M['to_contract'].items():
        out.append(('to %s' % k, e, 'to'))
    for k, e in M['from_contract'].items():
        out.append(('from %s' % k, e, 'from'))
    return out


def check_names():
    fn_order = [n for n, _ in FUNCS]
    base = field_names()
    bad = []
    used = set()
    for where, e, kind in all_exprs():
        if re.search(r'(?<![A-Za-z0-9_.])e(?![A-Za-z0-9_])', e) or re.search(r'\bE\b', e):
            bad.append((where, 'bare e'))
        toks = set(NAME_RE.findall(re.sub(r'\d+\.?\d*e[-+]?\d+', '', e)))
        used |= toks
        if kind == 'param':
            ok = set(PARAMS) | FUNC_ALLOWED
        elif kind.startswith('func:'):
            i = fn_order.index(kind[5:])
            ok = base | set(fn_order[:i]) | FUNC_ALLOWED
        elif kind == 'eq':
            ok = base | set(fn_order) | FUNC_ALLOWED
        elif kind == 'to':
            ok = set(FIELDS) | set(AUX) | set(PARAMS) | {'x', 'y', 'z', 't'} | FUNC_ALLOWED
        else:
            ok = set(CONTRACT) | set(AUX) | set(PARAMS) | {'x', 'y', 'z', 't'} | FUNC_ALLOWED
        for tkn in toks - ok:
            bad.append((where, tkn))
    declared = FIELDS + AUX + list(PARAMS) + [n for n, _ in FUNCS]
    reserved = {'T', 'ice_fraction', 'gas_fraction', 'x', 'y', 'z', 't', 'pi', 'e', 'E', 'I', 'N', 'O', 'Q', 'S',
                'beta', 'gamma', 'zeta', 'lambda'} | FUNC_ALLOWED
    res_hits = [n for n in declared if n in reserved]
    tclash = [n for n in declared if n.startswith('grad_') or any(n == u + '_t' for u in FIELDS)]
    dup = [n for n in declared if declared.count(n) > 1]
    unused = [p for p in PARAMS if p not in used]
    print('NAMES: undeclared/bad', bad, '; reserved', res_hits, '; _t/grad clashes', tclash,
          '; duplicates', sorted(set(dup)), '; unused params', unused,
          '; field named T:', 'T' in FIELDS)
    try:
        import jsonschema
        jsonschema.validate(M, json.load(open('inputs/model_format.schema.json')))
        print('SCHEMA: valid')
    except ImportError:
        print('SCHEMA: jsonschema not installed')


# ---------------- numeric values -------------------------------------------------------------
def param_values(temp0=-40.0, alpha_c=1e-3, theta=math.radians(70)):
    v = {}
    for n, p in PARAMS.items():
        if 'value' in p:
            v[n] = float(p['value'])
    v['temp0'] = temp0
    v['alpha_c'] = alpha_c
    v['theta'] = theta
    loc = {k: sp.Float(val, 30) for k, val in v.items()}
    for n, p in PARAMS.items():
        if 'resolution' in p:
            v[n] = float(sp.sympify(p['resolution']['choice'], locals=dict(loc)).evalf(30))
    return v


def S(e, extra=None):
    names = {n: sp.Symbol(n) for n in NAME_RE.findall(e) if n not in FUNC_ALLOWED}
    names.update({'Min': sp.Min, 'Max': sp.Max, 'Abs': sp.Abs, 'pi': sp.pi})
    if extra:
        names.update(extra)
    return sp.sympify(e, locals=names)


# ---------------- units ----------------------------------------------------------------------
def qty(units, mag):
    return U.Quantity(mag, U.parse_units(units) if units != '1' else U.dimensionless)


def unit_env():
    pv = param_values()
    env = {}
    for n, p in PARAMS.items():
        env[n] = qty(p['units'], pv[n])
    T0 = pv['temp0'] + pv['T_off']
    typical = {'psi_s': 0.75, 'phi': 0.5, 'rho_v': 1.0e-7, 'T_K': T0}
    for f in M['fields']:
        u = f['units']
        env[f['name']] = qty(u, typical[f['name']])
        env[f['name'] + '_t'] = qty(u, typical[f['name']] * 1e-3) / U.second
        for c, s in zip('xyz', (1.0, 0.7, 0.3)):
            env['grad_%s_%s' % (f['name'], c)] = qty(u, typical[f['name']] * s * 1e5) / U.meter
    env['pore_mask'] = qty('1', 1.0)
    return env


class UnitErr(Exception):
    pass


def ueval(ex, env):
    if ex.is_Number or ex is sp.pi:
        return U.Quantity(float(ex), U.dimensionless)
    if ex.is_Symbol:
        return env[str(ex)]
    args = [ueval(a, env) for a in ex.args]
    if isinstance(ex, sp.Add):
        d0 = args[0].dimensionality
        for a in args[1:]:
            if a.dimensionality != d0:
                raise UnitErr('Add mismatch %s vs %s in %s' % (d0, a.dimensionality, ex))
        out = args[0]
        for a in args[1:]:
            out = out + a.to(args[0].units)
        return out
    if isinstance(ex, sp.Mul):
        out = args[0]
        for a in args[1:]:
            out = out * a
        return out
    if isinstance(ex, sp.Pow):
        b, p = args
        if not p.dimensionless:
            raise UnitErr('exponent with units in %s' % ex)
        pe = float(p.to('').magnitude)
        if b.dimensionless:
            return U.Quantity(float(b.to('').magnitude) ** pe, U.dimensionless)
        return b ** pe
    if isinstance(ex, (sp.Min, sp.Max)):
        # a bare 0 carries any unit (0 kg/m^3 = 0 1/s = 0)
        nz = [a for a, e in zip(args, ex.args) if not (e.is_Number and e == 0)]
        args = [U.Quantity(0.0, nz[0].units) if (e.is_Number and e == 0) else a for a, e in zip(args, ex.args)]
        d0 = args[0].dimensionality
        for a in args[1:]:
            if a.dimensionality != d0:
                raise UnitErr('Min/Max mismatch in %s' % ex)
        mags = [a.to(args[0].units).magnitude for a in args]
        return U.Quantity(min(mags) if isinstance(ex, sp.Min) else max(mags), args[0].units)
    if isinstance(ex, sp.Abs):
        return abs(args[0])
    fn = {sp.exp: math.exp, sp.log: math.log, sp.sin: math.sin, sp.cos: math.cos, sp.tanh: math.tanh}
    for k, f in fn.items():
        if isinstance(ex, k):
            a = args[0]
            if not a.dimensionless:
                raise UnitErr('%s of dimensioned arg %s' % (k, ex.args[0]))
            return U.Quantity(f(float(a.to('').magnitude)), U.dimensionless)
    raise UnitErr('unknown node %s' % type(ex))


def check_units():
    env = unit_env()
    msgs = []
    for n, e in FUNCS:
        q = ueval(S(e), env)
        decl = dict(FUNCS)
        want = [f for f in M['functions'] if f['name'] == n][0]['units']
        ok = q.dimensionality == qty(want, 1).dimensionality
        if not ok:
            msgs.append('func %s: %s != %s' % (n, q.dimensionality, want))
        env[n] = q
    for k, eq in M['equations'].items():
        F0 = S(eq['F0'])
        terms = sp.Add.make_args(sp.expand(F0, deep=False, mul=False, multinomial=False)) if False else F0.args if isinstance(F0, sp.Add) else (F0,)
        d0 = ueval(F0, env)
        F1 = eq['F1'] if isinstance(eq['F1'], list) else [eq['F1'].replace('_i', '_x')]
        for c in F1:
            q1 = ueval(S(c), env) / U.meter
            if q1.dimensionality != d0.dimensionality:
                msgs.append('eq %s: F0 %s vs divF1 %s' % (k, d0.dimensionality, q1.dimensionality))
        msgs.append('%s: F0 %s' % (k, d0.to_base_units().units))
    for k, e in M['to_contract'].items():
        q = ueval(S(e), env)
        msgs.append('to %s: %s' % (k, q.to_base_units().units))
    cenv = dict(env)
    cenv.update({'ice_fraction': qty('1', 0.3), 'gas_fraction': qty('1', 0.4), 'T': qty('K', -40.0),
                 'rho_v': qty('kg/m^3', 1e-7)})
    for k, e in M['from_contract'].items():
        q = ueval(S(e), cenv)
        fu = [f for f in M['fields'] if f['name'] == k][0]['units']
        if q.dimensionality != qty(fu, 1).dimensionality:
            msgs.append('from %s WRONG %s' % (k, q.dimensionality))
    for f in M['fields']:
        for kk in ('test_range', 'bounds'):
            for v in f.get(kk, []):
                if not isinstance(v, str) and v == 0:
                    continue  # a bare 0 carries any unit
                q = ueval(S(str(v)), env)
                if q.dimensionality != qty(f['units'], 1).dimensionality:
                    msgs.append('%s %s WRONG' % (f['name'], kk))
    for n, p in PARAMS.items():
        r = p.get('resolution')
        if r:
            for v in r['bounds'] + [r['choice']]:
                q = ueval(S(str(v)), env)
                if q.dimensionality != U.meter.dimensionality:
                    msgs.append('res %s WRONG %s' % (n, q.dimensionality))
    print('UNITS:', ' ; '.join(msgs))
    print('UNITS: any WRONG/mismatch:', any(('WRONG' in m) or ('!=' in m) or ('vs divF1' in m) for m in msgs))


# ---------------- equivalence with the derivation (strong residuals) -----------------------------
x, y, z, t = sp.symbols('x y z t')
L = sp.Rational(3, 10) * sp.Float('1e-6')


def test_fields(T0):
    s = lambda a, b, c, d: sp.sin(a * x / L + b * y / L + c * z / L + d * t)
    return {
        'psi_s': sp.Rational(3, 4) + sp.Rational(1, 10) * s(1, 2, 1, 1),
        'phi': sp.Rational(1, 2) + sp.Rational(1, 5) * s(2, -1, 1, sp.Rational(1, 2)),
        'rho_v': sp.Float('1.0e-7') * (1 + sp.Rational(1, 100) * s(-1, 1, 2, 2)) * (1 + 0 * x),
        'T_K': T0 + sp.Rational(1, 50) * s(1, 1, -1, 3),
    }


def model_residuals(pv, fl):
    """F0 - div F1 for each equation, with the fields replaced by explicit functions."""
    sub = {sp.Symbol(k): sp.Float(v, 30) for k, v in pv.items()}
    for u, ex in fl.items():
        sub[sp.Symbol(u)] = ex
        sub[sp.Symbol(u + '_t')] = sp.diff(ex, t)
        for c, X in zip('xyz', (x, y, z)):
            sub[sp.Symbol('grad_%s_%s' % (u, c))] = sp.diff(ex, X)
    sub[sp.Symbol('pore_mask')] = sp.Rational(9, 10)
    fdef = {}
    for n, e in FUNCS:
        fdef[sp.Symbol(n)] = S(e).xreplace(fdef).xreplace(sub) if False else S(e).xreplace({**sub, **fdef})
    full = {**sub, **fdef}
    out = {}
    for k, eq in M['equations'].items():
        F0 = S(eq['F0']).xreplace(full)
        F1 = eq['F1']
        comps = F1 if isinstance(F1, list) else [F1.replace('_i', '_' + c) for c in 'xyz']
        div = sum(sp.diff(S(c).xreplace(full), X) for c, X in zip(comps, (x, y, z)))
        out[k] = F0 - div
    return out


def reference_residuals(pv, fl):
    """S078 residuals (entries R_psi_s, R_phi, R_m, R_e) with the S087 function entries and the
    parameters.json laws, parsed from the input answer files."""
    s078 = json.load(open('inputs/S078_answer.json'))['result_expr']
    s087 = json.load(open('inputs/S087_answer.json'))['result_expr']
    Fn = {n: sp.Function(n) for n in ['psi_s', 'phi', 'rho_v', 'T', 'pore_mask', 'S_sh', 'w_wt', 'a_g', 'N_pr',
                                      'G_n', 'J_x', 'J_y', 'J_z', 'k_v', 'C_v', 'U_s', 'rho_fl', 'G_lim', 's_bar',
                                      'tau_phi', 'lam_c', 'tau_S041', 'D_v', 'rho_vs', 'beta_sub', 'd_0', 'dS_sh',
                                      'gpsi_n', 'F_wet', 'Q_s', 'm_t', 'C_v_t', 'e_t', 'f_i', 'f_g', 'f_r', 'p_w',
                                      'T_out', 'rho_out', 'phi_0', 'f_ice0', 'b_th']}
    loc = dict(Fn)
    loc.update({'x': x, 'y': y, 'z': z, 't': t, 'Min': sp.Min, 'Max': sp.Max, 'Derivative': sp.Derivative,
                'pi': sp.pi})
    t78 = sp.sympify(s078, locals=loc)
    t87 = sp.sympify(s087, locals=loc)
    # function entries written "F(args) - def" or "F(args) + ...": the head name is the text before '('
    def split_top(s):
        s = s.strip()[1:-1]
        parts, depth, cur = [], 0, ''
        for ch in s:
            if ch == '(':
                depth += 1
            elif ch == ')':
                depth -= 1
            if ch == ',' and depth == 0:
                parts.append(cur)
                cur = ''
            else:
                cur += ch
        parts.append(cur)
        return [p.strip() for p in parts]

    defs = {}
    for text, names in ((s078, ('U_s', 'rho_fl', 'G_lim')),
                        (s087, ('S_sh', 'dS_sh', 'gpsi_n', 'F_wet', 'w_wt', 'a_g', 'N_pr', 'G_n', 'J_x', 'J_y',
                                'J_z', 'k_v', 'C_v', 'lam_c', 'tau_S041', 's_bar', 'Q_s', 'tau_phi', 'm_t',
                                'C_v_t', 'e_t'))):
        for part in split_top(text):
            head = part.split('(')[0]
            if head in names:
                ent = sp.sympify(part, locals=loc)
                call = [a for a in sp.preorder_traversal(ent)
                        if isinstance(a, sp.core.function.AppliedUndef) and a.func.__name__ == head][0]
                defs[head] = call - ent
    # S078 R_psi_s, R_phi, R_m, R_e are the entries containing ell_s**2 / W**2*S_sh / Derivative(w_wt*... , t)
    Rpsi = [e for e in t78 if e.has(sp.Symbol('ell_s')) and e.has(Fn['pore_mask'](x, y, z))][0]
    Rphi = [e for e in t78 if e.has(sp.Symbol('cos_theta')) and e.has(Fn['tau_phi'](x, y, z, t))][0]
    Rm = [e for e in t78 if e.has(sp.Symbol('rho_i')) and isinstance(e, sp.Add) and any(
        isinstance(a, sp.Mul) and a.has(sp.Derivative) and a.has(Fn['J_x'](x, y, z, t)) for a in e.args)
          and not e.has(sp.Symbol('L_sub'))][0]
    Re = [e for e in t78 if e.has(sp.Symbol('L_sub')) and e.has(Fn['k_v'](x, y, z, t)) and e.has(sp.Derivative)][0]
    T0 = pv['temp0'] + pv['T_off']
    P = {k: sp.Float(v, 30) for k, v in pv.items()}
    P['cos_theta'] = sp.cos(P['theta'])
    P['T_0'] = sp.Float(T0, 30)
    P['m_sh'] = P['ell_s'] / P['xi_g']
    P['C_g'] = P['p_a'] * P['M_a'] * P['c_a'] / (P['k_B'] * P['N_A'] * P['T_0'])
    P['a_e'] = P['a_k'] - sp.Float('0.7853982') * P['delta_a']
    P['eps_rho'] = P['gamma_iv'] * P['m_w'] / (P['n_rho'] * P['rho_i'] * P['k_B'] * P['T_0'] * P['R_ref'])
    fx = {'psi_s': fl['psi_s'], 'phi': fl['phi'], 'rho_v': fl['rho_v'], 'T': fl['T_K']}

    def laws(Tq):
        Pvs = P['P_unit'] * sp.exp(P['k_p0'] / Tq + P['k_p1'] + P['k_p2'] * Tq + P['k_p3'] * Tq ** 2 +
                                   P['k_p4'] * Tq ** 3 + P['k_p5'] * sp.log(Tq / P['T_unit']))
        return {'rho_vs': P['m_w'] * Pvs / (P['k_B'] * Tq), 'D_v': P['D_wa0'] * (Tq / P['T_wa0']) ** P['n_wa'],
                'beta_sub': sp.sqrt(2 * sp.pi * P['m_w'] / (P['k_B'] * Tq)) / P['alpha_c'],
                'd_0': P['gamma_iv'] * P['m_w'] / (P['rho_i'] * P['k_B'] * Tq)}

    def expand_defs(e, depth=0):
        for _ in range(12):
            new = e
            for n, d in defs.items():
                new = new.replace(Fn[n], lambda *a, d=d: d)
            for n in ('rho_vs', 'D_v', 'beta_sub', 'd_0'):
                new = new.replace(Fn[n], lambda Tq, n=n: laws(Tq)[n])
            if new == e:
                break
            e = new
        return e

    def realize(e):
        e = expand_defs(e)
        # S078 writes the time-independent functions with one argument (S_sh(psi_s(...)), a_g(phi(...))):
        # those were replaced above through 'replace' with lambda *a. Now the fields.
        e = e.replace(Fn['pore_mask'], lambda *a: sp.Rational(9, 10))
        for n, ex in fx.items():
            e = e.replace(Fn[n], lambda *a, ex=ex: ex)
        e = e.xreplace({sp.Symbol(k): v for k, v in P.items()}).doit()
        return e

    out = {'psi_s': realize(Rpsi), 'phi': realize(Rphi), 'rho_v': realize(Rm), 'T_K': realize(Re)}
    # S087 replaced the S078 wetting term sqrt2 W cos phi(1-phi)|grad S| by F_wet (floored norm, S087 S10)
    wet078 = sp.sqrt(2) * P['W'] * P['cos_theta'] * fx['phi'] * (1 - fx['phi']) * sp.sqrt(
        sum(sp.diff(realize(Fn['S_sh'](x, y, z, t)), X) ** 2 for X in (x, y, z)))
    wet087 = realize(Fn['F_wet'](x, y, z, t))
    return out, wet078, wet087, defs


def check_equations():
    for temp0, alpha, th in ((-40.0, 1e-3, math.radians(70)), (-75.0, 1.0, math.radians(150))):
        pv = param_values(temp0, alpha, th)
        fl = test_fields(sp.Float(temp0 + pv['T_off'], 30))
        mine = model_residuals(pv, fl)
        ref, w78, w87, defs = reference_residuals(pv, fl)
        sign = {'psi_s': 1, 'phi': 1, 'rho_v': -1, 'T_K': -1}
        pts = [{x: sp.Float('1.1e-7'), y: sp.Float('-0.4e-7'), z: sp.Float('0.9e-7'), t: sp.Float('0.3')},
               {x: sp.Float('-2.3e-7'), y: sp.Float('1.7e-7'), z: sp.Float('0.2e-7'), t: sp.Float('1.9')}]
        rep = []
        for p in pts:
            for k in mine:
                a = sp.N(mine[k].subs(p), 25)
                b = sp.N((sign[k] * ref[k] + (-(w87 - w78) if k == 'phi' else 0)).subs(p), 25)
                rep.append('%s rel diff %.1e (|R| %.2e)' % (k, float(abs(a - b) / max(abs(b), 1e-300)), float(abs(b))))
        print('EQS temp0=%g alpha_c=%g theta=%.0f deg:' % (temp0, alpha, math.degrees(th)), ' ; '.join(rep))
    print('EQS: S087 definitions found:', sorted(defs))


# ---------------- contract maps ----------------------------------------------------------------
def lamb(e, names):
    ex = S(e)
    syms = [sp.Symbol(n) for n in names]
    return sp.lambdify(syms, ex, modules=[{'Min': min, 'Max': max, 'Abs': abs}, 'math'])


def contract_funcs(pv):
    pn = list(pv)
    fn_names = FIELDS + AUX + pn
    to = {k: lamb(e, fn_names) for k, e in M['to_contract'].items()}
    cn = CONTRACT + AUX + pn
    fr = {k: lamb(e, cn) for k, e in M['from_contract'].items()}
    gv = {f['name']: f.get('grain_value') for f in M['fields']}

    def fwd(st, pm):
        args = [st[u] for u in FIELDS] + [pm] + [pv[k] for k in pn]
        return {k: f(*args) for k, f in to.items()}

    def back(c, pm):
        args = [c[k] for k in CONTRACT] + [pm] + [pv[k] for k in pn]
        out = {}
        for u, f in fr.items():
            if pm == 0 and gv.get(u) is not None:
                out[u] = float(gv[u])
            else:
                out[u] = f(*args)
        return out
    return fwd, back


def check_contract():
    random.seed(7)
    worst_c, worst_f = {k: 0.0 for k in CONTRACT}, {u: 0.0 for u in FIELDS}
    pms = [0.0, 1e-12, 1e-6, 1e-3, 0.5, 1.0] + [10 ** random.uniform(-12, 0) for _ in range(14)]
    for i, pm in enumerate(pms):
        temp0 = random.uniform(-80, 0)
        pv = param_values(temp0, 10 ** random.uniform(-4, 0), math.radians(random.uniform(20, 160)))
        fwd, back = contract_funcs(pv)
        share = random.choice([0.0, 1.0, random.random()])
        TC = round(random.uniform(-80.0, 0.0), 1)
        c = {'ice_fraction': share * pm, 'gas_fraction': (1 - share) * pm, 'T': TC,
             'rho_v': 10 ** random.uniform(-9, -2.3)}
        c2 = fwd(back(c, pm), pm)
        for k in CONTRACT:
            worst_c[k] = max(worst_c[k], abs(c2[k] - c[k]))
        st = {'psi_s': random.random(), 'phi': random.random(), 'rho_v': 10 ** random.uniform(-9, -2.3),
              'T_K': pv['T_off'] + temp0 + random.uniform(-0.5, 0.5)}
        if pm == 0:
            st['psi_s'] = st['phi'] = 0.0
        st2 = back(fwd(st, pm), pm)
        for u in FIELDS:
            worst_f[u] = max(worst_f[u], abs(st2[u] - st[u]))
    print('ROUNDTRIP contract->fields->contract (20 states, T in deg C) max abs err:',
          {k: '%.2e' % v for k, v in worst_c.items()})
    print('ROUNDTRIP fields->contract->fields max abs err:', {k: '%.2e' % v for k, v in worst_f.items()})
    print('ROUNDTRIP all below 1e-10:', max(list(worst_c.values()) + list(worst_f.values())) < 1e-10)
    # example from the work order: -20.0 deg C
    pv = param_values(-20.0)
    fwd, back = contract_funcs(pv)
    c = {'ice_fraction': 0.3, 'gas_fraction': 0.7, 'T': -20.0, 'rho_v': 1e-6}
    b = back(c, 1.0)
    print('EXAMPLE: T = -20.0 deg C -> T_K =', repr(b['T_K']), '-> T =', repr(fwd(b, 1.0)['T']))
    # finiteness at the grain edge
    bad = []
    for pm in (0.0, 1e-12, 1e-6, 1e-3):
        for share in (0.0, 0.5, 1.0):
            c = {'ice_fraction': share * pm, 'gas_fraction': (1 - share) * pm, 'T': -20.0, 'rho_v': 1e-7}
            b = back(c, pm)
            f = fwd(b, pm)
            # also the raw map (without grain_value) at pm = 0
            fr_raw = {k: lamb(e, CONTRACT + AUX + list(pv))(*([c[k2] for k2 in CONTRACT] + [pm] + list(pv.values())))
                      for k, e in M['from_contract'].items()}
            vals = list(b.values()) + list(f.values()) + list(fr_raw.values())
            if not all(math.isfinite(v) for v in vals):
                bad.append((pm, share))
    print('FINITE at pore_mask 0,1e-12,1e-6,1e-3 (shares 0,1/2,1; with and without grain_value): non-finite', bad)


# ---------------- resolution bounds -----------------------------------------------------------
def check_resolution():
    rep = []
    allok = True
    for temp0 in (-80.0, -40.0, 0.0):
        for a in (1e-4, 1e-3, 1.0):
            for th in (20, 45, 90, 135, 160):
                pv = param_values(temp0, a, math.radians(th))
                loc = {k: sp.Float(v, 30) for k, v in pv.items()}
                for n, p in PARAMS.items():
                    r = p.get('resolution')
                    if not r:
                        continue
                    lo = float(S(str(r['bounds'][0])).xreplace({sp.Symbol(k): v for k, v in loc.items()}).evalf())
                    hi = float(S(str(r['bounds'][1])).xreplace({sp.Symbol(k): v for k, v in loc.items()}).evalf())
                    ch = pv[n]
                    ok = lo <= ch * (1 + 1e-12) and ch <= hi * (1 + 1e-12)
                    allok &= ok
                    if temp0 == 0.0 and a == 1e-4 and th in (20, 90):
                        rep.append('%s: [%.4g, %.4g] um, choice %.4g um, h/elements %.4g um' % (
                            n, lo * 1e6, hi * 1e6, ch * 1e6, ch / r['elements_per_length'] * 1e6))
    print('RES (worst corner T=0 C, alpha_c=1e-4):', ' ; '.join(rep))
    print('RES: choice inside bounds over 45 condition corners:', allok)


if __name__ == '__main__':
    check_names()
    check_units()
    check_contract()
    check_resolution()
    check_equations()
