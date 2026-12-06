"""Checks for model.json (S073). Run: python scratch/check.py"""
import json, math, re, random
import numpy as np
import sympy as sp
from sympy.parsing.sympy_parser import parse_expr

M = json.load(open('model.json'))
PJ = json.load(open('inputs/parameters.json'))
x, y, z, t = sp.symbols('x y z t', real=True)

FIELDS = [f['name'] for f in M['fields']]
AUX = [a['name'] for a in M['aux']]
PARAMS = {p['name']: p for p in M['params']}
FUNCS = M['functions']

BASE = {}
for n in FIELDS + AUX:
    BASE[n] = sp.Symbol(n, real=True)
    for c in 'xyz':
        BASE[f'grad_{n}_{c}'] = sp.Symbol(f'grad_{n}_{c}', real=True)
for n in FIELDS:
    BASE[f'{n}_t'] = sp.Symbol(f'{n}_t', real=True)
for n in PARAMS:
    BASE[n] = sp.Symbol(n, real=True)
BASE.update({'x': x, 'y': y, 'z': z, 't': t, 'Min': sp.Min, 'Max': sp.Max, 'Abs': sp.Abs, 'sqrt': sp.sqrt,
             'exp': sp.exp, 'log': sp.log, 'sin': sp.sin, 'cos': sp.cos, 'tanh': sp.tanh, 'sinh': sp.sinh,
             'cosh': sp.cosh, 'pi': sp.pi})


def SYM(k):
    return BASE[k] if k in BASE and isinstance(BASE[k], sp.Symbol) else sp.Symbol(k)


def P(s, extra=None):
    d = dict(BASE)
    if extra:
        d.update(extra)
    return parse_expr(s, local_dict=d, evaluate=True)


FUN = {}
for f in FUNCS:
    FUN[f['name']] = P(f['expr'], {k: v for k, v in FUN.items()})
FS = {SYM(k): v for k, v in FUN.items()}


def PF(s):
    """parse with functions substituted (fully expanded)"""
    return P(s, FUN)


def pval(n, theta=None, alpha=None, temp0=None):
    p = PARAMS[n]
    if 'value' in p:
        return p['value']
    raise KeyError(n)


def numeric_params(temp0=-80.0, alpha_c=1e-3, theta=math.pi / 2, eps_n=None):
    vals = {}
    for n, p in PARAMS.items():
        if 'value' in p:
            vals[n] = p['value']
    vals['temp0'] = temp0
    vals['alpha_c'] = alpha_c
    vals['theta'] = theta
    if eps_n is not None:
        vals['eps_n'] = eps_n
    for n, p in PARAMS.items():
        if 'resolution' in p:
            vals[n] = float(P(p['resolution']['choice']).subs({SYM(k): v for k, v in vals.items()}))
    return vals


def subsP(e, vals):
    return e.subs({SYM(k): v for k, v in vals.items()})


# ======================================================================================= S1 params
def check_s1():
    flat = {}
    for grp, d in PJ.items():
        if isinstance(d, dict):
            for k, v in d.items():
                if isinstance(v, dict) and 'value' in v:
                    flat[k] = v['value']
    pj_map = {'rho_i': 'rho_i', 'k_i': 'k_i', 'c_i': 'c_i', 'k_a': 'k_a', 'c_a': 'c_a', 'M_a': 'M_a', 'rho_r': 'rho_r',
              'k_r': 'k_r', 'c_r': 'c_r', 'L_sub': 'L_sub', 'gamma_iv': 'gamma_iv', 'm_w': 'm_w', 'k_B': 'k_B', 'N_A': 'N_A',
              'p_gas': 'pressure'}
    bad = [n for n, k in pj_map.items() if PARAMS[n]['value'] != flat[k]]
    T_range = PJ['conditions']['temperature']['value']
    ok_T = PARAMS['T_lo_C']['value'] == T_range[0] and PARAMS['T_hi_C']['value'] == T_range[1]
    ok_a = PARAMS['alpha_cmin']['value'] == PJ['conditions']['condensation_coefficient']['value'][0]
    # literature: claim must be quote-checked and its record must hold the number (power-of-ten conversion allowed)
    lit = []
    for n, p in PARAMS.items():
        if 'source' in p:
            sid, cid = p['source'].split(':')
            C = {c['id']: c for c in json.load(open(f'inputs/{sid}_claims.json'))['claims']}[cid]
            blob = json.dumps({k: v for k, v in C.items() if k != 'quote_check'})
            v = abs(p['value'])
            found = False
            for sc in range(-8, 9):
                vv = v * 10.0 ** sc
                for s in {f'{vv:.10g}', f'{vv:g}', repr(round(vv, 10))}:
                    if s in blob:
                        found = True
            lit.append((n, p['source'], C['quote_check']['ok'], found))
    nosrc = [n for n, p in PARAMS.items() if 'value' in p and 'Source' not in p.get('description', '') and 'source' not in p
             and 'by definition' not in p.get('description', '')]
    print('S1: parameters.json mismatches:', bad, '; T range ok:', ok_T, '; alpha_cmin ok:', ok_a)
    print('    literature (param, claim, quote_ok, number in claim record):', lit)
    print('    value params without a stated source:', nosrc)


# ======================================================================================= S2 laws
def check_s2():
    v = numeric_params()
    rvs = subsP(FUN['rho_vs'], v)
    Dv = subsP(FUN['D_v'], v)
    Cg = subsP(FUN['C_g'], v)
    out = []
    for TK, ref_r, ref_D in [(193.15, 6.1483e-07, 1.1632e-05), (273.15, 4.8479e-03, 2.1780e-05)]:
        r = float(rvs.subs(BASE['T'], TK - 273.15))
        D = float(Dv.subs(BASE['T'], TK - 273.15))
        out.append(f'T={TK}: rho_vs={r:.5e} (S050 {ref_r:.4e}), D_v={D:.5e} (S050 {ref_D:.4e})')
    # Murphy-Koop Table C1 value 0.70202 Pa at 210 K (S052 c014 record)
    p210 = float(subsP(FUN['rho_vs'] * BASE['k_B'] * (BASE['T'] + BASE['T_K0']) / BASE['m_w'], v).subs(BASE['T'], 210 - 273.15))
    Cg_v = float(Cg.subs(v))
    print('S2:', ' ; '.join(out), f'; p_ice(210 K) = {p210:.5f} Pa (Table C1 0.70202) ; C_g(193.15 K) = {Cg_v:.1f} (S050 1907.9)')


# ======================================================================================= S3 sharpening and inverse
def check_s3():
    ps = sp.Symbol('psi_s', real=True)
    m = 4.53088530287655
    Sprod = sp.lambdify(ps, FUN['S_sh'].subs({BASE['ell_s']: m, BASE['xi_g']: 1}), 'numpy')
    Ssum = lambda q: 0.5 * (2 * np.minimum(np.maximum(q, 0), .5)) ** m - 0.5 * (2 - 2 * np.maximum(np.minimum(q, 1), .5)) ** m + 0.5
    qq = np.linspace(-0.3, 1.3, 20001)
    d = np.max(np.abs(Sprod(qq) - Ssum(qq)))
    print(f'S3: max |product form - S050 sum form| on [-0.3,1.3] = {d:.1e} (m = {m:.4f})')


# ======================================================================================= S4 derivative of S_sh
def check_s4():
    ps, m = sp.symbols('psi_s m_sh', positive=True)
    lo = sp.Rational(1, 2) * (2 * ps) ** m
    hi = 1 - sp.Rational(1, 2) * (2 - 2 * ps) ** m
    Sp = m * (2 * sp.Max(0, sp.Min(ps, 1 - ps))) ** (m - 1)
    r1 = sp.simplify(sp.diff(lo, ps) - m * (2 * ps) ** (m - 1))
    r2 = sp.simplify(sp.diff(hi, ps) - m * (2 - 2 * ps) ** (m - 1))
    f = sp.lambdify((ps, m), Sp, 'numpy')
    mv = 4.53088530287655
    errs = []
    for q in [0.1, 0.3, 0.49, 0.51, 0.7, 0.95]:
        exact = mv * (2 * q) ** (mv - 1) if q < .5 else mv * (2 - 2 * q) ** (mv - 1)
        errs.append(abs(f(q, mv) - exact) / exact)
    outside = [f(q, mv) for q in (-0.2, 0.0, 1.0, 1.3)]
    print(f'S4: d/dpsi of the two pieces minus m(2psi)^(m-1), m(2-2psi)^(m-1): {r1}, {r2} ; '
          f'max rel. err of m(2 Max(0,Min(psi,1-psi)))^(m-1): {max(errs):.1e} ; value at psi=-0.2,0,1,1.3: {outside}')


# ======================================================================================= S5 storage chain rule
def check_s5():
    tt = sp.Symbol('tt')
    fp = {n: sp.Function(n + '_f')(tt) for n in ['psi_s', 'phi', 'rho_v', 'T']}
    # on 0 < phi < 1 the clamp is inactive: a_g = delta_a + (1-delta_a)(1-phi)
    sub_ag = {sp.Min(sp.Max(1 - BASE['phi'], 0), 1): 1 - BASE['phi']}
    m = BASE['m_sh'] if 'm_sh' in BASE else sp.Symbol('m_sh')
    # use the 1/2 < psi_s < 1 branch for S_sh (both branches checked through S4)
    ellr = BASE['ell_s'] / BASE['xi_g']
    S_hi = 1 - (2 - 2 * BASE['psi_s']) ** ellr / 2
    rep = {}
    def branch(e):
        e = e.subs(sp.Max(sp.Min(BASE['psi_s'], 1), sp.Rational(1, 2)), BASE['psi_s'])
        e = e.subs(sp.Min(sp.Max(BASE['psi_s'], 0), sp.Rational(1, 2)), sp.Rational(1, 2))
        e = e.subs(sp.Max(0, sp.Min(BASE['psi_s'], 1 - BASE['psi_s'])), 1 - BASE['psi_s'])
        e = e.subs(sub_ag)
        return e
    w = branch(FUN['w_wt'])
    ag = branch(FUN['a_g'])
    Cv = branch(FUN['C_v'])
    Sm = w * (BASE['rho_i'] * BASE['phi'] + ag * BASE['rho_v'])
    Se = Cv * (BASE['T'] - BASE['temp0']) + BASE['L_sub'] * w * ag * BASE['rho_v']
    tosub = {BASE[n]: fp[n] for n in fp}
    dt = {BASE[n + '_t']: sp.diff(fp[n], tt) for n in fp}
    res = []
    for name, S in (('rho_v', Sm), ('T', Se)):
        F0 = branch(PF(M['equations'][name]['F0']))
        lhs = F0.subs(tosub).subs(dt)
        rhs = -sp.diff(S.subs(tosub), tt)
        vals = {BASE[k]: v for k, v in numeric_params().items()}
        num = {fp['psi_s']: 0.71, fp['phi']: 0.37, fp['rho_v']: 6.2e-7, fp['T']: -79.6,
               sp.diff(fp['psi_s'], tt): 1e-3, sp.diff(fp['phi'], tt): 2e-5, sp.diff(fp['rho_v'], tt): 3e-11,
               sp.diff(fp['T'], tt): 1e-4}
        a = complex((lhs.subs(vals)).subs(num).evalf()).real
        b = complex((rhs.subs(vals)).subs(num).evalf()).real
        res.append(f'{name}: F0 = {a:.6e}, -d_t(storage) = {b:.6e}, rel diff {abs(a - b) / abs(b):.1e}')
    print('S5:', ' ; '.join(res))


# ======================================================================================= S6/S7 equations against S050/S071
def ref_residuals():
    """S050 R_psis, R_phi and S071 R_m, R_e, parsed from their result_expr, with the S050 symbol definitions."""
    s050 = json.load(open('inputs/S050_answer.json'))['result_expr']
    s071 = json.load(open('inputs/S071_answer.json'))['result_expr']
    names = ['phi', 'phi_t', 'rho_v', 'T', 'psi_s', 'pore_mask', 'a_g', 'S_sh', 'sigma_v', 'D_v', 'rho_vs', 'G_lim',
             'tau_phi', 'lam_c', 'tau_S041', 's_bar']
    fdict = {n: sp.Function(n) for n in names}
    sy = {n: sp.Symbol(n, real=True) for n in ['W', 'a_at', 'rho_i', 'delta_w', 'delta_a', 'c_i', 'C_g', 'c_r', 'rho_r',
                                                'T_0', 'L_sub', 'k_i', 'k_a', 'k_r', 'cos_theta', 'ell_s']}
    loc = dict(fdict); loc.update(sy); loc.update({'x': x, 'y': y, 'z': z, 't': t, 'Derivative': sp.Derivative,
                                                    'Min': sp.Min, 'Max': sp.Max})
    e50 = parse_expr(s050, local_dict=loc, evaluate=False)
    e71 = parse_expr(s071, local_dict=loc, evaluate=False)
    return e50, e71, fdict, sy


def check_s6(dim3=True):
    e50, e71, fdict, sy = ref_residuals()
    R_psis, R_phi = e50[0], e50[2]
    R_m, R_e = e71[1], e71[2]
    random.seed(3)
    out = []
    for (temp0, alpha, th) in [(-80.0, 1e-3, math.radians(20)), (-40.0, 1.0, math.radians(90)), (0.0, 1e-4, math.radians(160))]:
        v = numeric_params(temp0, alpha, th, eps_n=0.0)
        TK0 = v['T_K0']; T0K = temp0 + TK0
        W = v['W']; k = 1 / (3 * W); om = 1e-3
        rvs0 = float(subsP(FUN['rho_vs'], v).subs(BASE['T'], temp0))
        ex = {
            'phi': sp.Rational(1, 2) + sp.Rational(1, 5) * sp.sin(k * (x + 2 * y - z) + om * t),
            'psi_s': sp.Rational(3, 4) + sp.Rational(1, 10) * sp.cos(k * (2 * x - y + z) + om * t),
            'phidot': 1e-5 * (1 + sp.sin(k * (x - y) + om * t) / 2),
            'rho_v': rvs0 * (1 + sp.sin(k * (y + z) + om * t) / 300),
            'TK': T0K + sp.cos(k * (x + y + z) + om * t) / 10,
        }
        pt = {x: 0.3 * W, y: 0.7 * W, z: 0.2 * W, t: 1.0}
        # ---- reference (T in K)
        TKs = sp.Symbol('TKs'); rvs_s = sp.Symbol('rvs_s')
        m_w, k_B, rho_i, gam = v['m_w'], v['k_B'], v['rho_i'], v['gamma_iv']
        rho_vs_L = sp.Lambda(TKs, m_w / (k_B * TKs) * sp.exp(9.550426 - 5723.265 / TKs + 3.53068 * sp.log(TKs) - 0.00728332 * TKs))
        D_v_L = sp.Lambda(TKs, 2.178e-5 * (TKs / 273.15) ** 1.81)
        lam_L = sp.Lambda(TKs, sp.sqrt(2) * W * rho_i * k_B * TKs / (6 * gam * m_w))
        a_k = 0.5539003
        t41_L = sp.Lambda(TKs, W ** 2 * rho_i * k_B * TKs / (rho_vs_L(TKs) * gam * m_w) *
                          (rho_i * sp.sqrt(2 * sp.pi * m_w / (k_B * TKs)) / alpha + a_k * (rho_i - rho_vs_L(TKs)) * W / D_v_L(TKs)))
        rv_s, ph_s, pt_s, ps_s = sp.symbols('rv_s ph_s pt_s ps_s')
        sbar = lambda TT, rv: sp.Min(sp.Max(lam_L(TT) * (rv / rho_vs_L(TT) - 1), -0.5), 0.5)
        Q = lambda s: 1 + 1.9582 * s ** 2 - 7.5986 * s ** 4 + 24.7965 * s ** 6 - 34.8477 * s ** 8
        m = v['ell_s'] / v['xi_g']
        repl = {
            fdict['rho_vs']: rho_vs_L, fdict['D_v']: D_v_L, fdict['lam_c']: lam_L,
            fdict['tau_phi']: sp.Lambda((TKs, rv_s), t41_L(TKs) / Q(sbar(TKs, rv_s))),
            fdict['sigma_v']: sp.Lambda((rv_s, TKs), sp.Min(1, rv_s / (v['eps_v'] * rho_vs_L(TKs)))),
            fdict['G_lim']: sp.Lambda((pt_s, rv_s, TKs), sp.Max(0, v['eps_v'] * rho_vs_L(TKs) / rv_s - 1) * sp.Max(pt_s, 0)),
            fdict['a_g']: sp.Lambda(ph_s, v['delta_a'] + (1 - v['delta_a']) * sp.Min(sp.Max(1 - ph_s, 0), 1)),
            fdict['S_sh']: sp.Lambda(ps_s, (2 * sp.Min(sp.Max(ps_s, 0), sp.Rational(1, 2))) ** m *
                                     (1 - (2 - 2 * sp.Max(sp.Min(ps_s, 1), sp.Rational(1, 2))) ** m / 2)),
        }
        symv = {sy['W']: W, sy['a_at']: v['a_at'], sy['rho_i']: rho_i, sy['delta_w']: v['delta_w'], sy['c_i']: v['c_i'],
                sy['C_g']: float(subsP(FUN['C_g'], v)), sy['c_r']: v['c_r'], sy['rho_r']: v['rho_r'], sy['T_0']: T0K,
                sy['L_sub']: v['L_sub'], sy['k_i']: v['k_i'], sy['k_a']: v['k_a'], sy['k_r']: v['k_r'],
                sy['cos_theta']: math.cos(th), sy['ell_s']: v['ell_s'], sy['delta_a']: v['delta_a']}
        fld = {fdict['phi'](x, y, z, t): ex['phi'], fdict['psi_s'](x, y, z, t): ex['psi_s'],
               fdict['phi_t'](x, y, z, t): ex['phidot'], fdict['rho_v'](x, y, z, t): ex['rho_v'],
               fdict['T'](x, y, z, t): ex['TK'], fdict['pore_mask'](x, y, z): sp.Rational(9, 10)}

        def evref(R):
            R = R.subs(repl).subs(symv)
            R = R.subs(fld).doit()
            return float(sp.N(R.subs(pt)))
        # ---- model
        Tc = ex['TK'] - TK0
        fm = {'psi_s': ex['psi_s'], 'phidot': ex['phidot'], 'phi': ex['phi'], 'rho_v': ex['rho_v'], 'T': Tc}

        def evmodel(name):
            e = M['equations'][name]
            F0 = PF(e['F0'])
            F1 = [PF(c) for c in e.get('F1', [])]
            rep = {BASE['pore_mask']: sp.Rational(9, 10)}
            for c in 'xyz':
                rep[BASE[f'grad_pore_mask_{c}']] = 0
            for n, f in fm.items():
                rep[BASE[n]] = f
                rep[BASE[n + '_t']] = sp.diff(f, t)
                for c, var in zip('xyz', (x, y, z)):
                    rep[BASE[f'grad_{n}_{c}']] = sp.diff(f, var)
            pv = {BASE[kk]: vv for kk, vv in v.items()}
            F0n = F0.subs(pv).subs(rep)
            val = float(sp.N(F0n.subs(pt)))
            for c, var in zip(range(len(F1)), (x, y, z)):
                Fc = F1[c].subs(pv).subs(rep)
                val -= float(sp.N(sp.diff(Fc, var).subs(pt)))
            scale = abs(float(sp.N(F0n.subs(pt))))
            return val, scale
        pairs = [('psi_s', R_psis, 1.0), ('phi', R_phi, 1.0), ('rho_v', R_m, 1.0), ('T', R_e, 1.0)]
        row = []
        for name, R, sgn in pairs:
            a, sc = evmodel(name)
            b = evref(R)
            row.append(f'{name}: model {a:.6e} ref {b:.6e} rel {abs(a - b) / max(abs(b), 1e-300):.1e}')
        out.append(f'[T0={temp0} C, alpha={alpha}, theta={math.degrees(th):.0f}] ' + ' | '.join(row))
    print('S6: model F0 - div F1 against S050 R_psis, R_phi and S071 R_m, R_e (eps_n = 0):')
    for o in out:
        print('   ', o)


# ======================================================================================= S7 effect of the gradient floor
def check_s7():
    W = numeric_params()['W']; ell_s = numeric_params()['ell_s']; eps = PARAMS['eps_n']['value']
    # 1D tanh profile of S041 S3: phi0 = (1 - tanh(r/(sqrt2 W)))/2; |phi'| max = 1/(2 sqrt2 W)
    r = np.linspace(-6 * W, 6 * W, 2001)
    g = np.abs(-1 / (2 * math.sqrt(2) * W) / np.cosh(r / (math.sqrt(2) * W)) ** 2)
    fac = g / np.sqrt(g ** 2 + (eps / W) ** 2)
    phit = g  # phi_t = v |phi'| up to v: the anti-trapping weight is phi_t * fac
    flux_rel = np.trapezoid(phit * (1 - fac), r) / np.trapezoid(phit, r)
    print(f'S7: center factor |grad phi|/sqrt(|grad phi|^2+(eps_n/W)^2) - 1 = {fac[1000] - 1:.1e} ; '
          f'phi_t-weighted relative change of the anti-trapping flux over the profile = {flux_rel:.1e} ; '
          f'floor of |grad psi_s| = eps_n/ell_s = {eps / ell_s:.3e} 1/m vs wall gradient ~1/(2 ell_s) = {1 / (2 * ell_s):.3e} 1/m')


# ======================================================================================= S8 conservation identities
def check_s8():
    Fm = [PF(c) for c in M['equations']['rho_v']['F1']]
    Fe = [PF(c) for c in M['equations']['T']['F1']]
    r1 = [sp.simplify(Fe[i] - BASE['L_sub'] * Fm[i] + FUN['k_v'] * BASE[f'grad_T_{c}']) for i, c in enumerate('xyz')]
    F0m = PF(M['equations']['rho_v']['F0']); F0e = PF(M['equations']['T']['F0'])
    w = FUN['w_wt']
    SP = PF(M['equations']['rho_v']['F0']).coeff(BASE['psi_s_t'])  # not used directly
    # expected: F0e - L F0m = -[C T_t + (T-T0)(dC/dphi phi_t + dC/dpsi psi_t)] + L rho_i (w phi_t + w_psi phi psi_t)
    Sprime = P("m_sh*(2*Max(0, Min(psi_s, 1 - psi_s)))**(m_sh - 1)", FUN)
    wpsi = (1 - BASE['delta_w']) * Sprime
    dCdphi = w * (BASE['rho_i'] * BASE['c_i'] - FUN['C_g'])
    dCdw = BASE['phi'] * BASE['rho_i'] * BASE['c_i'] + (1 - BASE['phi']) * FUN['C_g'] - BASE['rho_r'] * BASE['c_r']
    expect = -(FUN['C_v'] * BASE['T_t'] + (BASE['T'] - BASE['temp0']) * (dCdphi * BASE['phi_t'] + dCdw * wpsi * BASE['psi_s_t'])) \
        + BASE['L_sub'] * BASE['rho_i'] * (w * BASE['phi_t'] + wpsi * BASE['phi'] * BASE['psi_s_t'])
    r2 = sp.simplify(sp.expand(F0e - BASE['L_sub'] * F0m - expect))
    # periodic 1D: integral of d/dx F1 over one period is zero (F1 built from the model strings)
    v = numeric_params()
    L = 40 * v['W']; kx = 2 * math.pi / L
    rvs0 = float(subsP(FUN['rho_vs'], v).subs(BASE['T'], -80.0))
    prof = {'psi_s': 0.75 + 0.2 * sp.cos(kx * x), 'phi': 0.5 + 0.45 * sp.sin(kx * x), 'phidot': 1e-5 * (1 + sp.sin(2 * kx * x)),
            'rho_v': rvs0 * (1 + sp.sin(kx * x) / 200), 'T': -80 + sp.cos(kx * x) / 10}
    rep = {}
    for n, f in prof.items():
        rep[BASE[n]] = f
        rep[BASE[f'grad_{n}_x']] = sp.diff(f, x)
        rep[BASE[f'grad_{n}_y']] = 0; rep[BASE[f'grad_{n}_z']] = 0
    pv = {BASE[kk]: vv for kk, vv in v.items()}
    fm = sp.lambdify(x, Fm[0].subs(pv).subs(rep), 'numpy')
    fe = sp.lambdify(x, Fe[0].subs(pv).subs(rep), 'numpy')
    print(f'S8: F1_T - L_sub F1_rho_v + k grad T = {r1} ; (F0_T - L_sub F0_rho_v) - [reduced energy storage] = {r2} ; '
          f'periodic: F1_m(L)-F1_m(0) = {fm(L) - fm(0.0):.1e} (scale {abs(fm(L / 4)):.1e}), F1_E(L)-F1_E(0) = {fe(L) - fe(0.0):.1e} (scale {abs(fe(L / 4)):.1e})')


# ======================================================================================= S9 units
import pint
ureg = pint.UnitRegistry()


def Q(mag, u):
    return ureg.Quantity(mag, ureg.parse_units(u) if u != '1' else ureg.dimensionless)


def unit_env():
    env = {}
    for f in M['fields']:
        u = f['units']
        env[f['name']] = Q(1.0, u)
        env[f['name'] + '_t'] = Q(1.0, u) / ureg.s
        for c in 'xyz':
            env[f'grad_{f["name"]}_{c}'] = Q(1.0, u) / ureg.m
    for a in M['aux']:
        env[a['name']] = Q(1.0, a['units'])
        for c in 'xyz':
            env[f'grad_{a["name"]}_{c}'] = Q(1.0, a['units']) / ureg.m
    for n, p in PARAMS.items():
        mag = p.get('value', 1.0)
        if mag == 0:
            mag = 1.0
        env[n] = Q(abs(mag) if n not in ('T_lo_C',) else 1.0, p['units'])
    env['theta'] = Q(1.0, '1')
    return env


class UnitErr(Exception):
    pass


def ueval(e, env, where):
    if e.is_Number:
        return Q(float(e), '1')
    if e is sp.pi:
        return Q(math.pi, '1')
    if e.is_Symbol:
        return env[str(e)]
    if isinstance(e, sp.Add):
        terms = [ueval(a, env, where) for a in e.args]
        d0 = terms[0].dimensionality
        for tm in terms[1:]:
            if tm.dimensionality != d0:
                raise UnitErr(f'{where}: Add with {d0} and {tm.dimensionality}: {e}')
        return terms[0]
    if isinstance(e, sp.Mul):
        r = Q(1.0, '1')
        for a in e.args:
            r = r * ueval(a, env, where)
        return r
    if isinstance(e, sp.Pow):
        b = ueval(e.args[0], env, where)
        ex = e.args[1]
        if ex.is_Number:
            return b ** float(ex)
        exq = ueval(ex, env, where)
        if not (b.dimensionless and exq.dimensionless):
            raise UnitErr(f'{where}: non-numeric power of dimensioned base: {e}')
        return Q(1.0, '1')
    if isinstance(e, (sp.Min, sp.Max)):
        terms = [ueval(a, env, where) for a in e.args]
        for tm in terms[1:]:
            if tm.dimensionality != terms[0].dimensionality:
                raise UnitErr(f'{where}: Min/Max with mixed units: {e}')
        return terms[0]
    if isinstance(e, sp.Abs):
        return ueval(e.args[0], env, where)
    if isinstance(e, (sp.exp, sp.log, sp.sin, sp.cos, sp.tanh, sp.sinh, sp.cosh)):
        a = ueval(e.args[0], env, where)
        if not a.dimensionless:
            raise UnitErr(f'{where}: argument of {e.func} not dimensionless: {a.units}')
        return Q(1.0, '1')
    raise UnitErr(f'{where}: unhandled {type(e)}')


def check_s9():
    env = unit_env()
    expect = {'psi_s': '1', 'phidot': '1/s', 'phi': '1', 'rho_v': 'kg/(m^3*s)', 'T': 'W/m^3'}
    out = []
    ok_all = True
    for name, e in M['equations'].items():
        try:
            F0 = ueval(PF(e['F0']), env, name + ' F0')
            dims = [str(F0.to_base_units().units)]
            same = F0.dimensionality == Q(1, expect[name]).dimensionality
            for i, c in enumerate(e.get('F1', [])):
                F1 = ueval(PF(c), env, name + f' F1[{i}]') / ureg.m
                same = same and F1.dimensionality == Q(1, expect[name]).dimensionality
            out.append(f'{name}: {"ok" if same else "MISMATCH"} [{F0.to_base_units().units}]')
            ok_all = ok_all and same
        except UnitErr as er:
            out.append(f'{name}: ERROR {er}')
            ok_all = False
    for f in FUNCS:
        try:
            q = ueval(FUN[f['name']], env, f['name'])
            if q.dimensionality != Q(1, f['units']).dimensionality:
                out.append(f'func {f["name"]}: MISMATCH {q.units} vs {f["units"]}')
                ok_all = False
        except UnitErr as er:
            out.append(f'func {f["name"]}: ERROR {er}')
            ok_all = False
    for n, p in PARAMS.items():
        if 'resolution' in p:
            r = p['resolution']
            for s in r['bounds'] + [r['choice']]:
                if isinstance(s, str):
                    q = ueval(P(s), env, n)
                    if q.dimensionality != ureg.m.dimensionality:
                        out.append(f'{n} bound {s[:40]}: {q.units}'); ok_all = False
    for f in M['fields']:
        for s in f['test_range'] + f.get('bounds', []):
            if isinstance(s, str):
                q = ueval(P(s), env, f['name'] + ' range')
                if q.dimensionality != Q(1, f['units']).dimensionality:
                    out.append(f'{f["name"]} range {s[:30]}: {q.units}'); ok_all = False
    for k, s in M['to_contract'].items():
        q = ueval(P(s), env, k)
        uexp = {'ice_fraction': '1', 'gas_fraction': '1', 'T': 'K', 'rho_v': 'kg/m^3'}[k]
        if q.dimensionality != Q(1, uexp).dimensionality:
            out.append(f'to_contract {k}: {q.units}'); ok_all = False
    print('S9: units:', ' ; '.join(out), '; functions, resolution bounds, test ranges, contract: all consistent' if ok_all else '; FAILURES above')


# ======================================================================================= S10 resolution lengths
def check_s10():
    out = []
    hb = PARAMS['h_b']['value']
    worst = {}
    allok = True
    for deg in np.linspace(20, 160, 141):
        th = math.radians(deg)
        v = numeric_params(theta=th)
        pv = {SYM(k): val for k, val in v.items()}
        for n, p in PARAMS.items():
            if 'resolution' not in p:
                continue
            r = p['resolution']
            lo = float(P(str(r['bounds'][0])).subs(pv)); hi = float(P(str(r['bounds'][1])).subs(pv))
            ch = float(P(str(r['choice'])).subs(pv))
            h = ch / r['elements_per_length']
            ok = lo <= ch <= hi and r['elements_per_length'] >= 1 and abs(h - hb) / hb < 1e-6
            allok = allok and ok
            marg = min(ch - lo, hi - ch) / ch
            if n not in worst or marg < worst[n][0]:
                worst[n] = (marg, deg, lo, ch, hi, h)
    for n, (marg, deg, lo, ch, hi, h) in worst.items():
        out.append(f'{n}: worst margin {marg:.4f} at {deg:.0f} deg: lo {lo:.5e} <= choice {ch:.5e} <= hi {hi:.5e}, h = {h:.5e}')
    # individual entries at the binding angle (20 deg) for xi_g
    v = numeric_params(theta=math.radians(20))
    ent = {
        'heat xi': v['eps_q'] * v['ell_T'] / (2 * v['m_ra']), 'leak': v['b_min'] / v['x_leak'],
        'foot': (v['eps_c'] * v['ell_c'] * math.sin(math.radians(20)) - v['F_hat'] * v['W']) / abs(math.cos(math.radians(20))),
        'Yu': v['eps_th'] * math.sin(math.radians(20)) * v['ell_c'] / v['C_Y'], 'kappa_g': v['eps_kg'] / v['kappa_gmax'],
        'xi<=ell_s': v['ell_s']}
    entW = {'curv': math.sqrt(v['eps_chi']) * v['R_min'],
            'coupling': v['s_lam'] * v['gamma_iv'] * v['m_w'] / (v['I_W'] * v['rho_i'] * v['k_B'] * (v['T_hi_C'] + v['T_K0']) * v['U_imax']),
            'heat W': v['eps_q'] * v['ell_T'] / (2 * v['J_k'] * (1 - v['k_a'] / v['k_i'])), 'GT W': v['eps_q'] * v['ell_T'] / (2 * v['G_g'])}
    # leak root and thin-feature bound with the chosen m
    m = v['ell_s'] / v['xi_g']
    Bm = math.sqrt(math.pi) * math.gamma(m / 2) / math.gamma((m + 1) / 2)
    leak_at_root = (v['x_leak'] / m) * 2 ** (m - 1) * math.exp(-v['x_leak'] / 2) / Bm
    from scipy.optimize import brentq
    ls, dg = v['ell_s'], v['delta_g']
    bth = brentq(lambda b: b / 2 - ls * math.acosh(math.exp(b / (2 * ls)) / 2) - dg, 2 * ls * math.log(2) * 1.0001, 50 * ls)
    # S071 delta_a bounds with W = h_b
    TKhi = v['T_hi_C'] + v['T_K0']; TKlo = v['T_lo_C'] + v['T_K0']
    lkmax = math.sqrt(2 * math.pi * v['m_w'] / (v['k_B'] * TKhi)) * v['D_M'] * (TKhi / v['T_M']) ** v['n_D'] / v['alpha_cmin']
    da = v['delta_a']; ell_p = 1e-5
    up = 0.01 * (ell_p - math.sqrt(2) * v['W'] * math.log(1 / da)) / (ell_p + 2 * lkmax)
    rvs_lo = float(subsP(FUN['rho_vs'], v).subs(BASE['T'], v['T_lo_C']))
    lo_da = v['eps_mach'] * v['rho_i'] / rvs_lo
    print('S10:', ' ; '.join(out), '; all inside over 20..160 deg with >= 1 element per length and h = h_b:', allok)
    print('     xi_g upper entries at 20 deg [m]:', {k: f'{q:.4e}' for k, q in ent.items()}, '; W upper entries:', {k: f'{q:.4e}' for k, q in entW.items()})
    print(f'     leak ratio at x_leak (m={m:.4f}): {leak_at_root:.6f} ; b_th = {bth:.3e} m <= b_min {v["b_min"]:.1e}: {bth <= v["b_min"]} ; '
          f'delta_a = {da:.0e} in [{lo_da:.3e}, {up:.3e}] (S071 S7/S8 at W = h_b): {lo_da < da < up} ; ell_kmax = {lkmax:.4e} m')


# ======================================================================================= S11 contract round trip
def lam(s, names):
    e = P(s)
    return sp.lambdify([SYM(n) for n in names], e, modules=[{'Min': np.minimum, 'Max': np.maximum, 'Abs': np.abs}, 'numpy'])


def check_s11():
    v = numeric_params()
    pnames = [n for n in v]
    pvals = [v[n] for n in pnames]
    fn = FIELDS + AUX + pnames
    to = {k: lam(s, fn) for k, s in M['to_contract'].items()}
    cn = ['ice_fraction', 'gas_fraction', 'T', 'rho_v'] + AUX + pnames
    fr = {k: lam(s, cn) for k, s in M['from_contract'].items()}
    gv = {f['name']: f.get('grain_value') for f in M['fields']}
    rng = np.random.default_rng(7)
    N = 200000
    st = {
        'psi_s': np.concatenate([rng.uniform(0, 1, N // 2), rng.uniform(1e-3, 0.999, N // 4), 10 ** rng.uniform(-3, -1, N // 4)]),
        'phidot': rng.uniform(-1e-4, 1e-4, N), 'phi': rng.uniform(0, 1, N),
        'rho_v': rng.uniform(0, 5e-3, N), 'T': rng.uniform(-81, 1, N)}
    pm = np.concatenate([np.zeros(N // 4), rng.uniform(0, 1, N // 4), np.ones(N // 2)])
    rng.shuffle(pm)
    args = [st[n] for n in FIELDS] + [pm] + [np.full(N, q) for q in pvals]
    con = {k: np.broadcast_to(f(*args), (N,)).astype(float) for k, f in to.items()}
    fin_to = all(np.all(np.isfinite(c)) for c in con.values())
    cargs = [con['ice_fraction'], con['gas_fraction'], con['T'], con['rho_v'], pm] + [np.full(N, q) for q in pvals]
    back = {k: np.broadcast_to(f(*cargs), (N,)).astype(float) for k, f in fr.items()}
    fin_back = all(np.all(np.isfinite(b)) for b in back.values())
    ps = st['psi_s']
    sel = (ps >= 1e-3) & (ps <= 0.999)
    err = {n: np.max(np.abs(back[n] - st[n])) for n in ['phi', 'rho_v', 'T']}
    err_ps = np.max(np.abs(back['psi_s'][sel] - ps[sel]))
    err_ps_rel = np.max(np.abs(back['psi_s'][sel] - ps[sel]) / np.minimum(ps[sel], 1 - ps[sel]))
    # fields -> contract -> fields -> contract
    args2 = [back[n] for n in FIELDS] + [pm] + [np.full(N, q) for q in pvals]
    con2 = {k: np.broadcast_to(f(*args2), (N,)).astype(float) for k, f in to.items()}
    err_c = {k: np.max(np.abs(con2[k] - con[k])) for k in con}
    gm = pm == 0
    err_grain = {n: np.max(np.abs(back[n][gm] - st[n][gm])) for n in ['phi', 'rho_v', 'T']}
    # contract states given by a test: f_i + f_g in [delta_w, 1], plus grain states (0, 0)
    fi = rng.uniform(0, 1, N); fg = rng.uniform(0, 1, N) * (1 - fi)
    tot = fi + fg
    fi = np.where(tot < 1e-6, 1e-6, fi)
    c3 = [fi, fg, rng.uniform(-80, 0, N), rng.uniform(0, 5e-3, N), pm] + [np.full(N, q) for q in pvals]
    b3 = {k: np.broadcast_to(f(*c3), (N,)).astype(float) for k, f in fr.items()}
    a4 = [b3[n] for n in FIELDS] + [pm] + [np.full(N, q) for q in pvals]
    c4 = {k: np.broadcast_to(f(*a4), (N,)).astype(float) for k, f in to.items()}
    err3 = {'ice_fraction': np.max(np.abs(c4['ice_fraction'] - fi)), 'gas_fraction': np.max(np.abs(c4['gas_fraction'] - fg))}
    g0 = [np.zeros(4), np.zeros(4), np.full(4, -50.), np.full(4, 1e-5), np.zeros(4)] + [np.full(4, q) for q in pvals]
    b0 = {k: np.broadcast_to(f(*g0), (4,)).astype(float) for k, f in fr.items()}
    print(f'S11: fields->contract->fields on {N} random states (25% pore_mask=0, 25% partial): finite to {fin_to}, back {fin_back} ; '
          f'max err phi {err["phi"]:.1e}, rho_v {err["rho_v"]:.1e}, T {err["T"]:.1e}, psi_s {err_ps:.1e} on 1e-3<=psi_s<=0.999 '
          f'(relative to distance from 0 or 1: {err_ps_rel:.1e}); at pore_mask=0: {", ".join(f"{k} {q:.1e}" for k, q in err_grain.items())} ; '
          f'contract->fields->contract: {", ".join(f"{k} {q:.1e}" for k, q in err_c.items())} ; test contract states: '
          f'{", ".join(f"{k} {q:.1e}" for k, q in err3.items())} ; grain contract (0,0): psi_s={b0["psi_s"][0]}, phi={b0["phi"][0]}, phidot={b0["phidot"][0]} ; grain_value used: {any(g is not None for g in gv.values())}')


# ======================================================================================= S12 format, names, numbers
ALLOWED_FUNCS_FROM_INPUTS = None


def input_symbol_names():
    names = set()
    import os
    for f in os.listdir('inputs'):
        if f.endswith('_answer.json'):
            d = json.load(open('inputs/' + f))
            for s in d.get('symbols', []):
                names.add(s['name'])
    return names


def manual_schema():
    errs = []
    nm = re.compile(r'^[A-Za-z][A-Za-z0-9_]{0,47}$')
    top = {'name', 'description', 'fields', 'aux', 'params', 'functions', 'equations', 'to_contract', 'from_contract'}
    if set(M) - top:
        errs.append(f'extra top keys {set(M) - top}')
    for k in ['name', 'fields', 'aux', 'params', 'equations', 'to_contract', 'from_contract']:
        if k not in M:
            errs.append('missing ' + k)
    if not re.match(r'^[A-Za-z][A-Za-z0-9_]{0,31}$', M['name']):
        errs.append('model name')
    for f in M['fields']:
        if set(f) - {'name', 'units', 'description', 'test_range', 'rate_scale', 'grain_value', 'bounds'}:
            errs.append('field keys ' + f['name'])
        if not nm.match(f['name']) or len(f['test_range']) != 2 or ('bounds' in f and len(f['bounds']) != 2):
            errs.append('field ' + f['name'])
    if not any(a['name'] == 'pore_mask' for a in M['aux']):
        errs.append('pore_mask missing')
    for p in M['params']:
        if set(p) - {'name', 'units', 'description', 'value', 'from', 'condition', 'resolution', 'source'}:
            errs.append('param keys ' + p['name'])
        if sum(k in p for k in ('value', 'from', 'condition', 'resolution')) != 1 or not nm.match(p['name']):
            errs.append('param oneOf ' + p['name'])
        if 'from' in p and p['from'] != 'temp0':
            errs.append('from ' + p['name'])
        if 'condition' in p and p['condition'] not in ('alpha_c', 'theta'):
            errs.append('condition ' + p['name'])
        if 'resolution' in p:
            r = p['resolution']
            if set(r) != {'bounds', 'choice', 'elements_per_length', 'derived_in'} or len(r['bounds']) != 2 \
                    or not isinstance(r['elements_per_length'], (int, float)) or not r['derived_in']:
                errs.append('resolution ' + p['name'])
    for f in M['functions']:
        if set(f) - {'name', 'units', 'description', 'expr'} or not nm.match(f['name']) or len(f['expr']) > 6000:
            errs.append('function ' + f['name'])
    if set(M['equations']) != set(FIELDS):
        errs.append('equations keys')
    for k, e in M['equations'].items():
        if set(e) - {'F0', 'F1', 'F1x', 'F1y', 'F1z', 'description'} or 'F0' not in e:
            errs.append('equation ' + k)
        for s in [e['F0']] + list(e.get('F1', [])):
            if len(s) > 6000:
                errs.append('expr too long ' + k)
    if set(M['to_contract']) != {'ice_fraction', 'gas_fraction', 'T', 'rho_v'}:
        errs.append('to_contract keys')
    if set(M['from_contract']) != set(FIELDS):
        errs.append('from_contract keys')
    names = FIELDS + AUX + list(PARAMS) + [f['name'] for f in FUNCS]
    if len(names) != len(set(names)):
        errs.append('duplicate names')
    clash = [n for n in FIELDS if any(n == g + '_t' for g in FIELDS)]
    if clash:
        errs.append(f'field names clash with time derivatives {clash}')
    return 'ok' if not errs else str(errs)


def check_s12():
    try:
        import jsonschema
        jsonschema.validate(M, json.load(open('inputs/model_format.schema.json')))
        sch = 'valid'
    except ImportError:
        sch = 'jsonschema not installed; manual: ' + manual_schema()
    except Exception as er:
        sch = 'INVALID: ' + str(er)[:200]
    declared = set(BASE) | set(FUN)
    exprs = []
    for f in FUNCS:
        exprs.append(('func ' + f['name'], f['expr']))
    for n, e in M['equations'].items():
        exprs.append((n + ' F0', e['F0']))
        for c in e.get('F1', []):
            exprs.append((n + ' F1', c))
    for k, s in M['to_contract'].items():
        exprs.append(('to ' + k, s))
    for k, s in M['from_contract'].items():
        exprs.append(('from ' + k, s))
    for n, p in PARAMS.items():
        if 'resolution' in p:
            for s in p['resolution']['bounds'] + [p['resolution']['choice']]:
                if isinstance(s, str):
                    exprs.append(('res ' + n, s))
    for f in M['fields']:
        for s in f['test_range'] + f.get('bounds', []):
            if isinstance(s, str):
                exprs.append(('range ' + f['name'], s))
    undeclared, bare = set(), []
    cnames = {'ice_fraction', 'gas_fraction'}
    for w, s in exprs:
        for tok in re.findall(r'[A-Za-z_][A-Za-z0-9_]*', s):
            if tok not in declared and tok not in cnames:
                undeclared.add(tok)
        # numbers: only integers; a fraction a/b must be a/b with small integers
        for mt in re.finditer(r'(?<![A-Za-z_0-9.])(\d+\.\d*|\d*\.\d+|\d+)([eE][-+]?\d+)?', s):
            tok = mt.group(0)
            if '.' in tok or 'e' in tok.lower():
                bare.append((w, tok))
            elif int(tok) > 2:
                prev = s[:mt.start()].rstrip()
                nxt = s[mt.end():].lstrip()
                if prev.endswith('**') or nxt.startswith('/'):
                    continue   # integer exponent, or numerator of a simple fraction
                if not prev.endswith('/'):
                    bare.append((w, tok))
                elif int(tok) > 128:
                    bare.append((w, tok))
    ints = sorted({tok for w, s in exprs for tok in re.findall(r'(?<![A-Za-z_0-9.])\d+(?![.\d])', s)}, key=int)
    reserved = {'e', 'E', 'I', 'N', 'O', 'Q', 'S', 'pi', 'beta', 'gamma', 'zeta', 'lambda', 'Min', 'Max', 'Abs', 'x', 'y', 'z', 't'}
    used_res = [n for n in list(PARAMS) + [f['name'] for f in FUNCS] + FIELDS if n in reserved]
    insyms = input_symbol_names()
    not_in_inputs = [f['name'] for f in FUNCS if f['name'] not in insyms]
    print(f'S12: schema {sch} ; undeclared names {sorted(undeclared)} ; non-integer or large bare numbers {bare} ; '
          f'integers used bare {ints} ; reserved names declared {used_res} ; functions not named in an input derivation {not_in_inputs} ; '
          f'grain_value fields {[f["name"] for f in M["fields"] if "grain_value" in f]}')


# ======================================================================================= S13 finiteness and test ranges
def check_s13():
    import itertools
    hv = sp.Heaviside
    out = []
    bad = []
    v = numeric_params(temp0=-40.0, alpha_c=1e-2, theta=math.radians(60))
    pv = {BASE[k]: q for k, q in v.items()}
    rvs = float(subsP(FUN['rho_vs'], v).subs(BASE['T'], -40.0))
    varnames = [n for n in BASE if isinstance(BASE[n], sp.Symbol) and (n in FIELDS or n.endswith('_t') or n.startswith('grad_'))]
    states = []
    for ps, ph, pm in itertools.product([0.0, 0.3, 1.0], [0.0, 0.6, 1.0], [0.0, 1.0]):
        st = {n: 0.0 for n in varnames}
        st.update({'psi_s': ps, 'phi': ph, 'phidot': 0.0, 'rho_v': rvs, 'T': -40.0, 'pore_mask': pm})
        states.append(st)
    for name, e in M['equations'].items():
        exprs = [PF(e['F0'])] + [PF(c) for c in e.get('F1', [])]
        for ex in exprs:
            exn = ex.subs(pv)
            der = [sp.diff(exn, BASE[n]) for n in varnames if exn.has(BASE[n])]
            fns = [sp.lambdify([BASE[n] for n in varnames + ['pore_mask']], q,
                               modules=[{'Heaviside': lambda a, h0=0.0: np.heaviside(a, 0.0), 'Min': min, 'Max': max}, 'numpy'])
                   for q in [exn] + der]
            for st in states:
                for f in fns:
                    with np.errstate(all='ignore'):
                        val = f(*[st[n] for n in varnames + ['pore_mask']])
                    if not np.isfinite(val):
                        bad.append((name, st['psi_s'], st['phi']))
    # test ranges away from the kinks, at temp0 = -80, -40, 0 and alpha_c over its range
    kink = []
    for temp0 in (-80.0, -40.0, 0.0):
        for a in (1e-4, 1.0):
            vv = numeric_params(temp0=temp0, alpha_c=a)
            r0 = float(P(M['fields'][3]['test_range'][0]).subs({SYM(k): q for k, q in vv.items()}))
            r1 = float(P(M['fields'][3]['test_range'][1]).subs({SYM(k): q for k, q in vv.items()}))
            for TT in (temp0 - 1 / 64, temp0 + 1 / 64):
                for rv in (r0, r1):
                    lamU = float(subsP(FUN['lam_c'] * FUN['U'], vv).subs({BASE['T']: TT, BASE['rho_v']: rv}))
                    sig = float(subsP(rv / (BASE['eps_v'] * FUN['rho_vs']), vv).subs({BASE['T']: TT}))
                    kink.append((abs(lamU) / vv['s_cap'], sig))
    worst_tilt = max(k[0] for k in kink); min_sig = min(k[1] for k in kink)
    print(f'S13: non-finite residual or Jacobian entries at degenerate states (zero gradients, psi_s in {{0,0.3,1}}, phi in {{0,0.6,1}}, '
          f'pore_mask in {{0,1}}): {len(bad)} {bad[:3]} ; test ranges: largest |lam_c U|/s_cap = {worst_tilt:.3f} (<1 keeps off the clip), '
          f'smallest rho_v/(eps_v rho_vs) = {min_sig:.1f} (>1 keeps off the limiter); phi in [1/4,3/4] off the a_g clamp; '
          f'psi_s in [2/3,9/10] off the clamps; phidot > 0 off Max(phidot,0)')


if __name__ == '__main__':
    import sys
    which = sys.argv[1:] or ['s1', 's2', 's3', 's4', 's5', 's7', 's8', 's9', 's10', 's11', 's12', 's13', 's6']
    for w in which:
        globals()['check_' + w]()
