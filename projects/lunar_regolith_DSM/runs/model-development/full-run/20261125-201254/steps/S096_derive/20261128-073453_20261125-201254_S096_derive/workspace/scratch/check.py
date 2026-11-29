"""Checks for S096: output contract (round trip) and provenance of 30, ell_st, ell_sl.
Self-contained: sympy, numpy, mpmath, pint only."""
import math
import random
import numpy as np
import sympy as sp
import mpmath as mp

# ---------------- numbers used (S087 / S091 / parameters.json) ----------------
h = 0.15e-6                 # mesh spacing (S087 A2)
xi_g_v = h                  # S087 S8
delta_g_v = h / 2           # S087 S8
kappa_v = 1 / 2.5e-6        # S091 S10
ell_s_v = math.sqrt(2 * delta_g_v / kappa_v)
m_v = ell_s_v / xi_g_v
delta_w_v = 1e-6            # S087 S6
b_min_v = 5e-6              # S091 A5
eps_leak_v = 0.01           # S091 A5
kp = dict(k0=-5865.0, k1=22.24, k2=0.01375, k3=-3.403e-05, k4=2.697e-08, k5=0.6918)
m_w_v = 2.9915e-26
k_B_v = 1.380649e-23


def rho_vs_num(T):
    P = math.exp(kp['k0'] / T + kp['k1'] + kp['k2'] * T + kp['k3'] * T**2 + kp['k4'] * T**3 + kp['k5'] * math.log(T))
    return m_w_v * P / (k_B_v * T)


# ---------------- the result string (part A + part B) ----------------
F = "(x, y, z, t)"
ps, ph, rv, TT = "psi_s" + F, "phi" + F, "rho_v" + F, "T" + F
fi, fg, fr, To, ro = "f_i" + F, "f_g" + F, "f_r" + F, "T_out" + F, "rho_out" + F
S_expr = f"(2*Min(Max({ps}, 0), 1/2))**m_sh*(1 - (2 - 2*Max(Min({ps}, 1), 1/2))**m_sh/2)"
w_expr = f"(delta_w + (1 - delta_w)*{S_expr})"
p_expr = f"(({fi} + {fg} - delta_w)/(1 - delta_w))"
psi_back = (f"(2*Min(Max({p_expr}, 0), 1/2))**(1/m_sh)/2 + 1/2 - "
            f"(2 - 2*Max(Min({p_expr}, 1), 1/2))**(1/m_sh)/2")
ENTRIES = [
    # forward maps (fields -> outputs)
    f"{fi} - {w_expr}*{ph}",
    f"{fg} - {w_expr}*(1 - {ph})",
    f"{fr} - (1 - {w_expr})",
    f"{To} - {TT}",
    f"{ro} - {rv}",
    # back maps (outputs -> fields), under the field's own name
    f"{ps} - ({psi_back})",
    f"{ph} - {fi}/({fi} + {fg})",
    f"{TT} - {To}",
    f"{rv} - {ro}",
    # parameters the maps use
    "m_sh - ell_s/xi_g",
    "ell_s - (2*delta_g/kappa_gmax)**(1/2)",
    "kappa_gmax - 400000",
    "delta_w - 1/10**6",
    # part B
    "c_g*(1/3 - 2/4 + 1/5) - 1",
    "c_g - 30",
    "b_min/2 - ell_st*log(exp(b_min/(2*ell_st))/2 + sqrt(exp(b_min/ell_st)/4 - 1)) - delta_g",
    "ell_st - 0.00000159784",
    "b_min*2**(m_l - 1)*exp(-b_min/(2*xi_g))/(xi_g*m_l*B_ml) - eps_leak",
    "B_ml - 0.6222207",
    "ell_sl - m_l*xi_g",
    "ell_sl - 0.00000250819",
    "b_min - 5/10**6",
    "delta_g - 75/10**9",
    "xi_g - 15/10**8",
    "eps_leak - 1/100",
]
RESULT = "(" + ", ".join(ENTRIES) + ")"

x, y, z, t = sp.symbols('x y z t')
FN = ['psi_s', 'phi', 'rho_v', 'T', 'f_i', 'f_g', 'f_r', 'T_out', 'rho_out']
CONST = ['m_sh', 'delta_w', 'ell_s', 'xi_g', 'c_g', 'b_min', 'ell_st', 'delta_g', 'm_l', 'B_ml',
         'eps_leak', 'ell_sl', 'kappa_gmax']
ns = {n: sp.Function(n) for n in FN}
ns.update({n: sp.Symbol(n) for n in CONST})
ns.update(dict(x=x, y=y, z=z, t=t, Min=sp.Min, Max=sp.Max, exp=sp.exp, log=sp.log, sqrt=sp.sqrt))


def parsed():
    return sp.sympify(RESULT, locals=ns)


# Plain-float versions of the maps, written independently of the string
def S_num(ps_, m):
    c = min(max(ps_, 0.0), 0.5)
    d = max(min(ps_, 1.0), 0.5)
    return (2 * c)**m * (1 - (2 - 2 * d)**m / 2)


def Sinv_num(p, m):
    c = min(max(p, 0.0), 0.5)
    d = max(min(p, 1.0), 0.5)
    return (2 * c)**(1 / m) / 2 + 0.5 - (2 - 2 * d)**(1 / m) / 2


def check_s1():
    """Forward maps: f_i+f_g+f_r = 1, f_i+f_g = w; S_m branches."""
    ps_, ph_, m, dw = sp.symbols('psi phi m delta_w', positive=True)
    Slo = (2 * ps_)**m / 2
    Shi = 1 - (2 - 2 * ps_)**m / 2
    S = sp.Function('S')(ps_)
    w = dw + (1 - dw) * S
    fi_, fg_, fr_ = w * ph_, w * (1 - ph_), 1 - w
    print("S1: f_i+f_g+f_r-1 =", sp.simplify(fi_ + fg_ + fr_ - 1), "; f_i+f_g-w =", sp.simplify(fi_ + fg_ - w),
          "; S_lo(1/2) =", Slo.subs(ps_, sp.Rational(1, 2)), "; S_hi(1/2) =", Shi.subs(ps_, sp.Rational(1, 2)))
    # product form equals the branches
    vals = []
    for p in [0.0, 0.1, 0.3, 0.5, 0.6, 0.75, 0.9, 1.0]:
        br = (2 * p)**m_v / 2 if p <= 0.5 else 1 - (2 - 2 * p)**m_v / 2
        vals.append(abs(S_num(p, m_v) - br))
    print("S1: max |product form - branch| on [0,1] =", max(vals), "; m =", round(m_v, 7))


def check_s2():
    """Monotonicity of S_m and the branch inverses."""
    p, q, m, r = sp.symbols('p q m r', positive=True)   # r = 2 - 2q > 0 on q < 1
    lo_inv = (2 * q)**(1 / m) / 2
    hi_inv = 1 - r**(1 / m) / 2
    r_lo = sp.simplify(sp.powsimp(((2 * lo_inv)**m / 2 - q), force=True))
    r_hi = sp.simplify(sp.powdenest(1 - (2 - 2 * hi_inv)**m / 2 - (1 - r / 2), force=True))
    dS_lo = sp.diff((2 * p)**m / 2, p)
    dS_hi = sp.diff(1 - (2 - 2 * p)**m / 2, p)
    print("S2: S(S^-1(q)) - q: lower", r_lo, ", upper", r_hi,
          "; dS lower =", sp.simplify(dS_lo), "; dS upper =", sp.simplify(dS_hi))
    g = np.linspace(0, 1, 100001)
    Sg = np.array([S_num(v, m_v) for v in g])
    dif = np.diff(Sg)
    flat = g[1:][dif <= 0]
    print("S2: strictly increasing in exact arithmetic (dS > 0 on (0,1)); float grid step 1e-5: non-increasing steps",
          len(flat), "all at psi_s >=", flat.min() if len(flat) else None)


def check_range():
    """Range of psi_s on which the float round trip stays below 1e-10 (finding: S saturates near 1)."""
    rng = random.Random(7)
    good = []
    for ps_ in np.concatenate([np.logspace(-6, -1, 60), np.linspace(0.1, 0.9, 81), 1 - np.logspace(-1, -6, 60)]):
        e = 0.0
        for _ in range(5):
            phv = rng.uniform(0.2, 0.8)
            w = delta_w_v + (1 - delta_w_v) * S_num(ps_, m_v)
            pw = (w * phv + w * (1 - phv) - delta_w_v) / (1 - delta_w_v)
            e = max(e, abs(Sinv_num(pw, m_v) - ps_) / ps_)
        good.append((ps_, e))
    ok = [p for p, e in good if e < 1e-10]
    bad_hi = [p for p, e in good if e >= 1e-10 and p > 0.5]
    bad_lo = [p for p, e in good if e >= 1e-10 and p < 0.5]
    print(f"RANGE: rel err < 1e-10 for sampled psi_s in [{min(ok):.2e}, {max(ok):.6f}] ; fails above {min(bad_hi) if bad_hi else None} ; fails below {max(bad_lo) if bad_lo else None}")
    # estimate of the upper limit: 2e-16/(m (2(1-psi))^(m-1)) = 1e-10 * psi
    up = 1 - 0.5 * (2.2e-16 / (1e-10 * m_v))**(1 / (m_v - 1))
    print(f"RANGE: estimate upper limit 1 - (eps/(1e-10 m))^(1/(m-1))/2 = {up:.5f}")


def check_s3():
    """Back map of psi_s and phi: symbolic composition on each branch."""
    ps_, ph_, m, dw = sp.symbols('psi phi m delta_w', positive=True)
    for name, Sb, inv in [("lower", (2 * ps_)**m / 2, lambda q: (2 * q)**(1 / m) / 2),
                          ("upper", 1 - (2 - 2 * ps_)**m / 2, lambda q: 1 - (2 - 2 * q)**(1 / m) / 2)]:
        w = dw + (1 - dw) * Sb
        p = sp.simplify((w * ph_ + w * (1 - ph_) - dw) / (1 - dw))
        back = sp.simplify(sp.powdenest(inv(p), force=True))
        print(f"S3: {name}: p_w - S = {sp.simplify(p - Sb)} ; psi back - psi = {sp.simplify(back - ps_)}")
    w = sp.Symbol('w', positive=True)
    print("S3: phi back - phi =", sp.simplify(w * ph_ / (w * ph_ + w * (1 - ph_)) - ph_))


def lam_maps():
    R = parsed()
    sub = {}
    fw = {}
    P = sp.symbols('PS PH RV TT FI FG FR TO RO')
    rep = {ns['psi_s'](x, y, z, t): P[0], ns['phi'](x, y, z, t): P[1], ns['rho_v'](x, y, z, t): P[2],
           ns['T'](x, y, z, t): P[3], ns['f_i'](x, y, z, t): P[4], ns['f_g'](x, y, z, t): P[5],
           ns['f_r'](x, y, z, t): P[6], ns['T_out'](x, y, z, t): P[7], ns['rho_out'](x, y, z, t): P[8]}
    cst = {ns['m_sh']: sp.Float(m_v, 17), ns['delta_w']: sp.Rational(1, 10**6)}
    E = [sp.expand_func(e.xreplace(rep).xreplace(cst)) for e in R]
    # forward: output = output - entry ; back: field = field - entry
    fwd = [P[4] - E[0], P[5] - E[1], P[6] - E[2], P[7] - E[3], P[8] - E[4]]
    bck = [P[0] - E[5], P[1] - E[6], P[3] - E[7], P[2] - E[8]]
    mods = [{'Min': min, 'Max': max}, 'math']
    f_fwd = sp.lambdify(P[:4], fwd, modules=mods)
    f_bck = sp.lambdify(P[4:], bck, modules=mods)
    return f_fwd, f_bck


def check_roundtrip():
    """20 random states, forward then back, using the parsed result string."""
    f_fwd, f_bck = lam_maps()
    rng = random.Random(96)
    worst = dict(psi_s=0.0, phi=0.0, T=0.0, rho_v=0.0)
    dT_s = 1.0
    for temp0 in [193.15, 233.15, 273.15]:
        for _ in range(20):
            s = dict(psi_s=rng.uniform(0.6, 0.9), phi=rng.uniform(0.2, 0.8),
                     T=temp0 + rng.uniform(-dT_s / 20, dT_s / 20),
                     rho_v=rho_vs_num(temp0) * (1 + rng.uniform(-1e-3, 1e-3)))
            o = f_fwd(s['psi_s'], s['phi'], s['rho_v'], s['T'])
            b = f_bck(*o)
            back = dict(psi_s=b[0], phi=b[1], T=b[2], rho_v=b[3])
            for k in worst:
                worst[k] = max(worst[k], abs(back[k] - s[k]) / abs(s[k]))
    print("ROUNDTRIP: worst rel error per field (60 states, 20 per temp0):",
          {k: f"{v:.2e}" for k, v in worst.items()}, "; all < 1e-10:", all(v < 1e-10 for v in worst.values()))
    # also with the float maps written independently and other exponents
    for m in [1.5, 4.0824829, 8.0, 16.72]:
        e = 0.0
        for _ in range(20):
            p0 = rng.uniform(0.6, 0.9)
            w = delta_w_v + (1 - delta_w_v) * S_num(p0, m)
            phv = rng.uniform(0.2, 0.8)
            pw = (w * phv + w * (1 - phv) - delta_w_v) / (1 - delta_w_v)
            e = max(e, abs(Sinv_num(pw, m) - p0) / p0)
        print(f"ROUNDTRIP: m = {m}: worst psi_s rel error {e:.2e}")


def check_grain():
    """Finite maps at pore_mask = 0 (deep grain: psi_s -> 0, w -> delta_w); with and without the clamp."""
    f_fwd, f_bck = lam_maps()
    for ps_v in [0.0, 1e-300, 1e-12, 1e-3]:
        for ph_v in [0.0, 0.3]:
            o = f_fwd(ps_v, ph_v, 1e-7, 200.0)
            b = f_bck(*o)
            print(f"GRAIN: psi_s={ps_v:g}, phi={ph_v}: f_i={o[0]:.3e} f_g={o[1]:.3e} f_r={o[2]:.9f} -> back psi_s={b[0]:.3e} phi={b[1]:.3e} finite={all(math.isfinite(v) for v in list(o)+list(b))}")
    # rounding: f_i + f_g slightly below delta_w gives p_w < 0
    o = (0.0, delta_w_v * (1 - 1e-12), 0.0, 200.0, 1e-7)
    b = f_bck(*o)
    p = (o[0] + o[1] - delta_w_v) / (1 - delta_w_v)
    try:
        unclamped = (2 * min(p, 0.5))**(1 / m_v) / 2
    except Exception as ex:
        unclamped = repr(ex)
    print(f"GRAIN: p_w = {p:.2e} < 0: clamped back psi_s = {b[0]}, unclamped value = {unclamped}")


def check_units():
    import pint
    u = pint.UnitRegistry()
    one = u.dimensionless
    psi, phi, dw = 0.7 * one, 0.4 * one, 1e-6 * one
    w = dw + (1 - dw) * psi
    T, rho = 200 * u.K, 6e-7 * u.kg / u.m**3
    print("UNITS: f_i", (w * phi).units, "; f_g", (w * (1 - phi)).units, "; p_w", ((w - dw) / (1 - dw)).units,
          "; T_out", T.units, "; rho_out", rho.units)
    bmin, ell, dg, xg = 5e-6 * u.m, 1.6e-6 * u.m, 75e-9 * u.m, 0.15e-6 * u.m
    arg = (bmin / ell).to('')
    term = bmin / 2 - ell * np.log(np.exp(arg.m / 2) / 2 + np.sqrt(np.exp(arg.m) / 4 - 1)) - dg
    print("UNITS: thin-feature equation", term.units, "; leak ratio", (bmin / (xg * 16.7)).to('').units,
          "; ell_sl = m_l xi_g", (16.7 * xg).units)


def check_g30():
    p = sp.symbols('p')
    I = sp.integrate(p**2 * (1 - p)**2, (p, 0, 1))
    g = sp.integrate(30 * p**2 * (1 - p)**2, p)
    print("G30: int_0^1 p^2(1-p)^2 dp =", I, "; Beta(3,3) =", sp.gamma(3)**2 / sp.gamma(6),
          "; c_g = 1/I =", 1 / I, "; g = ", sp.expand(g), "; g(1)-g(0) =", g.subs(p, 1) - g.subs(p, 0))


def check_thin():
    """Slab solution of psi_s - ell^2 psi'' = P_m for a grain of thickness b, and the 1/2-contour shift."""
    yy, b, l = sp.symbols('y b ell', positive=True)
    inside = sp.exp(-b / (2 * l)) * sp.cosh(yy / l)          # P_m = 0 inside
    outside = 1 - sp.sinh(b / (2 * l)) * sp.exp(-yy / l)      # P_m = 1 outside (y > b/2)
    r_in = sp.simplify(inside - l**2 * sp.diff(inside, yy, 2))
    r_out = sp.simplify(outside - l**2 * sp.diff(outside, yy, 2) - 1)
    jv = sp.simplify((inside - outside).subs(yy, b / 2).rewrite(sp.exp))
    jd = sp.simplify((sp.diff(inside, yy) - sp.diff(outside, yy)).subs(yy, b / 2).rewrite(sp.exp))
    zz = sp.exp(b / (2 * l)) / 2
    ystar = l * sp.log(zz + sp.sqrt(zz**2 - 1))
    rc = sp.simplify((inside.subs(yy, ystar) - sp.Rational(1, 2)).rewrite(sp.exp))
    print("THIN: ODE residual inside", r_in, ", outside", r_out, "; jumps at y=b/2: value", jv, ", slope", jd,
          "; psi_s(y*) - 1/2 =", rc, "; (z^2-1) form:", sp.simplify(zz**2 - 1 - (sp.exp(b / l) / 4 - 1)))


def shift(b, l):
    zv = mp.e**(b / (2 * l)) / 2
    return b / 2 - l * mp.log(zv + mp.sqrt(zv**2 - 1))


def check_ellst():
    mp.mp.dps = 30
    f = lambda l: shift(b_min_v, l) - delta_g_v
    l_st = mp.findroot(f, (1.0e-6, 2.5e-6), solver='bisect')
    print(f"ELLST: ell_st = {mp.nstr(l_st, 10)} m ; stated 1.59784e-06 ; rel diff {float(abs(l_st - 1.59784e-6) / 1.59784e-6):.1e}")
    print("ELLST: shift(b_min, ell) increasing in ell:", all(shift(b_min_v, a) < shift(b_min_v, a * 1.01) for a in [0.3e-6, 0.6e-6, 1e-6, 1.5e-6, 2e-6]),
          "; shift(b, ell_st) decreasing in b:", all(shift(bb, l_st) > shift(bb * 1.01, l_st) for bb in [3.5e-6, 5e-6, 8e-6, 20e-6]),
          f"; shift at ell_s = {ell_s_v*1e6:.4f} um: {float(shift(b_min_v, ell_s_v))*1e9:.3f} nm (delta_g = 75 nm)")


def Bm(m):
    return mp.sqrt(mp.pi) * mp.gamma(m / 2) / mp.gamma((m + 1) / 2)


def leak(xv, m):
    return xv / m * 2**(m - 1) * mp.e**(-xv / 2) / Bm(m)


def check_leaklaw():
    """Derive the leak law: series resistance of D*psi across a thin grain, psi = S_m(psi_s), ell_s = m xi_g."""
    mp.mp.dps = 30
    m = mp.mpf(m_v)
    print("LEAKLAW: B_m quad =", mp.nstr(mp.quad(lambda s: mp.sech(s)**m, [-mp.inf, 0, mp.inf]), 9),
          "; sqrt(pi)Gamma(m/2)/Gamma((m+1)/2) =", mp.nstr(Bm(m), 9))
    xg = mp.mpf(xi_g_v)
    l = m * xg
    for b in [2.342e-6, 5e-6]:
        b = mp.mpf(b)
        psi = lambda yv: (2 * mp.e**(-b / (2 * l)) * mp.cosh(yv / l))**m / 2
        Rint = mp.quad(lambda yv: 1 / psi(yv), [-b / 2, 0, b / 2])
        print(f"LEAKLAW: b = {float(b)*1e6:.3f} um: direct b/int(1/psi) = {mp.nstr(b / Rint, 8)} ; law (x/m)2^(m-1)e^(-x/2)/B_m = {mp.nstr(leak(b / xg, m), 8)}")


def check_ellsl():
    mp.mp.dps = 30
    xv = mp.mpf(b_min_v) / mp.mpf(xi_g_v)
    m_l = mp.findroot(lambda m: leak(xv, m) - eps_leak_v, (5, 40), solver='bisect')
    print(f"ELLSL: x = b_min/xi_g = {mp.nstr(xv, 8)} ; m_l = {mp.nstr(m_l, 9)} ; B_ml = {mp.nstr(Bm(m_l), 9)} ; ell_sl = m_l xi_g = {mp.nstr(m_l * xi_g_v, 9)} m ; stated 2.50819e-06 ; rel diff {float(abs(m_l*xi_g_v - 2.50819e-6)/2.50819e-6):.1e}")
    print("ELLSL: leak increasing in m:", all(leak(xv, a) < leak(xv, a + 0.5) for a in [2, 4, 8, 12, 16, 20]),
          "; leak at m =", round(m_v, 4), ":", mp.nstr(leak(xv, mp.mpf(m_v)), 4))


def check_result():
    import re
    R = sp.Tuple(*parsed())
    allowed = set(FN) | set(CONST) | {'x', 'y', 'z', 't'}
    names = {s.name for s in R.free_symbols} | {f.func.__name__ for f in R.atoms(sp.Function)
                                               if isinstance(f, sp.core.function.AppliedUndef)}
    reserved = [n for n in names if n in ('e', 'E', 'I', 'pi', 'N', 'S', 'O', 'Q')]
    print("RESULT: entries", len(R), "; chars", len(RESULT), "; undeclared", sorted(names - allowed),
          "; reserved", reserved, "; exponent-notation floats:", bool(re.search(r"\de[-+]?\d", RESULT)))
    # numeric values of part B
    vals = {ns['b_min']: 5e-6, ns['delta_g']: 75e-9, ns['xi_g']: 15e-8, ns['eps_leak']: 0.01,
            ns['ell_st']: 1.59784e-6, ns['ell_sl']: 2.50819e-6, ns['m_l']: 2.50819e-6 / 15e-8,
            ns['B_ml']: 0.6222207, ns['c_g']: 30, ns['kappa_gmax']: 4e5, ns['delta_w']: 1e-6,
            ns['ell_s']: ell_s_v, ns['m_sh']: m_v}
    for i in range(9, len(R)):
        print(f"RESULT: entry {i+1}: {float(R[i].subs(vals)):.3e}")


if __name__ == "__main__":
    for fn in [check_s1, check_s2, check_range, check_s3, check_roundtrip, check_grain, check_units, check_g30,
               check_thin, check_ellst, check_leaklaw, check_ellsl, check_result]:
        fn()
    print("RESULT_EXPR:", RESULT)
