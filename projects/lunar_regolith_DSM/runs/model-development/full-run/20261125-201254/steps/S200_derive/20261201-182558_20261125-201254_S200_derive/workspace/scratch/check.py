"""Checks for S200. Self-contained: stdlib, numpy, scipy, sympy only."""
import math
import numpy as np
import sympy as sp
from scipy.interpolate import BSpline
from scipy.linalg import eigh, solve

# ---------------------------------------------------------------- symbols
phi, q, S, rho_v, T, T0, c = sp.symbols('phi q S rho_v T T_0 c', real=True)
rho_i, L, ci, Cg, cr, rr, da, dw = sp.symbols('rho_i L_sub c_i C_g c_r rho_r delta_a delta_w', positive=True)
t = sp.symbols('t', real=True)


def Bc(p):
    """C1 bend of S177 S3 in the variable v = phi - 1 - delta_a/4 (exact sympy form)."""
    v = p - 1 - da / 4
    return sp.Min(sp.Max(v, 0), da / 2) ** 2 / da + sp.Max(v - da / 2, 0)


def check_s1():
    # partition of unity in the band: phi_h = S*1 + c*(1-S) under pore ice; stored ice S*phi_h
    phih = S + c * (1 - S)
    stored = sp.expand(S * phih)
    need = sp.factor(S - stored)
    print('S180 stored ice under pore ice with grain controls c:', stored,
          '; deficit S_g - stored:', need, '; at c=0:', sp.factor(need.subs(c, 0)))


def check_s2():
    Rq = q - S * phi
    print('dR_q/dq =', sp.diff(Rq, q), '; dR_q/dq_t = 0 (no time derivative) ; solved q =', sp.solve(Rq, q))


def check_s3():
    # 1D quadratic splines: q_h^0 = sum N_j I_j with 0 <= I_j <= P_j  =>  0 <= q_h <= S_g
    B, dB, xq, wq, Pc, g = basis()
    rng = np.random.default_rng(0)
    worst_lo, worst_hi = 0.0, 0.0
    for _ in range(200):
        I = Pc * rng.random(Pc.size)
        qh = B @ I
        Sg = B @ Pc
        worst_lo = min(worst_lo, qh.min())
        worst_hi = max(worst_hi, (qh - Sg).max())
    full = np.max(np.abs(B @ Pc - B @ Pc))
    print('random admissible data: min q_h^0 =', worst_lo, ' max (q_h^0 - S_g) =', f'{worst_hi:.2e}',
          '; full ice (I_j = P_j): max |S_g - q_h^0| =', full)


def check_s4():
    Av = S - (1 - da) * (q - S * Bc(phi))
    as180 = da + (1 - da) * (1 - phi + Bc(phi))
    d1 = sp.simplify((Av - as180).subs({S: 1, q: phi}))
    m = rho_i * q + rho_v * Av
    m180 = rho_i * phi + rho_v * as180
    d2 = sp.simplify((m - m180).subs({S: 1, q: phi}))
    Cv = ci * rho_i * q + Cg * (S - q) + cr * rr * (1 - S)
    Cv180 = ci * rho_i * S * phi + Cg * S * (1 - phi) + cr * rr * (1 - S)
    d3 = sp.simplify((Cv - Cv180).subs(q, S * phi))
    # on the physical branch phi <= 1 + da/4 the bend is zero
    Avp = Av.subs(phi, sp.Rational(1, 2))
    print('A_v - a_s(S180) at S_g=1,q=phi:', d1, '; m_t - m_t(S180):', d2, '; C_v - C_v(S180) with q=S_g phi:', d3,
          '; A_v on physical branch:', sp.expand(Avp))
    # A_v floor with q = S phi on all branches
    f = sp.lambdify((phi, S), (Av.subs(q, S * phi)).subs(da, 1e-5), 'math')
    vals = [f(p, s) / s for p in np.linspace(0, 1.01, 2021) for s in [1e-3, 0.3, 1.0]]
    print('min A_v/S_g over phi in [0,1.01]:', f'{min(vals):.6e}', '(delta_a(1+delta_a)/2 = 5.00005e-06)')


def check_s5():
    # B(phi) replaced on each branch by a generic cubic stand-in; B' is its derivative
    b0, b1, b2, b3 = sp.symbols('b0:4')
    P, Q, R, TT = [sp.Function(n)(t) for n in ('phi', 'q', 'rho', 'T')]
    Bst = lambda p: b0 + b1 * p + b2 * p ** 2 + b3 * p ** 3
    Av = S - (1 - da) * (Q - S * Bst(P))
    m = rho_i * Q + R * Av
    Cv = ci * rho_i * Q + Cg * (S - Q) + cr * rr * (1 - S)
    e = Cv * (TT - T0) + L * R * Av
    Pt, Qt, Rt, Tt = [sp.Derivative(f, t) for f in (P, Q, R, TT)]
    Bp = sp.diff(Bst(P), P)
    F0m = rho_i * Qt + Av * Rt - (1 - da) * R * (Qt - S * Bp * Pt)
    F0e = Cv * Tt + (TT - T0) * (ci * rho_i - Cg) * Qt + L * (Av * Rt - (1 - da) * R * (Qt - S * Bp * Pt))
    print('d m_t/dt - F0_water:', sp.simplify(sp.diff(m, t) - F0m), '; d e_t/dt - F0_energy:', sp.simplify(sp.diff(e, t) - F0e))
    # bend branches: B' on each branch
    v = sp.Symbol('v')
    print('B_c branches (v = phi-1-da/4): v<=0: B=0, B\'=0; 0<v<da/2: B=v^2/da, B\'=2v/da; v>=da/2: B=v-da/4, B\'=1 ;',
          'continuity of B, B\' at v=da/2:', sp.simplify((v ** 2 / da - (v - da / 4)).subs(v, da / 2)),
          sp.simplify((2 * v / da - 1).subs(v, da / 2)))
    print('time derivatives in F0: phi_t, q_t, rho_v_t, T_K_t only; F1 contains none (no gradient of a time derivative)')
    # bend derivative continuity numeric
    f = sp.lambdify(phi, Bc(phi).subs(da, 1e-5), 'math')
    xs = np.linspace(1 - 1e-5, 1 + 2e-5, 3001)
    fd = np.gradient([f(x) for x in xs], xs)
    print('max |d B_c/dphi| on phi<=1+da/4:', max(abs(fd[i]) for i, x in enumerate(xs[:-1]) if x < 1 + 2.4e-6))


def check_s6():
    w_new = lambda s: 1e-6 + (1 - 1e-6) * max(0.0, 1 - (1 - s) / 1e-6)
    w_old = lambda s: 1e-6 + (1 - 1e-6) * s
    ss = np.concatenate([np.linspace(0, 1, 100001), 1 - np.logspace(-12, -1, 200)])
    print('w_b(1) =', w_new(1.0), '; max(w_b - w_S180) over S_g in [0,1]:', max(w_new(s) - w_old(s) for s in ss),
          '; w_b at S_g = 1 - 1e-6:', w_new(1 - 1e-6), '; at 0.5:', w_new(0.5))
    # sliver of the band where w_b > delta_w: 1 - S_g < delta_w, S_g = 1 - xi^2/2 near the pore edge
    print('band sliver with w_b > delta_w, in units of h: sqrt(2 delta_w) =', f'{math.sqrt(2e-6):.2e}')


def check_s7():
    Wv, ct, g, lam, U = sp.symbols('W cos_theta g lambda_c U_s')
    fdw = 2 * phi * (1 - phi) * (1 - 2 * phi)
    gtl = 30 * phi ** 2 * (1 - phi) ** 2
    Fw = sp.sqrt(2) * Wv * ct * phi * (1 - phi) * g
    loc = S * fdw - S * lam * gtl * U - Fw
    print('local terms at phi=1:', sp.simplify(loc.subs(phi, 1)), '; at phi=0:', sp.simplify(loc.subs(phi, 0)),
          '; q at phi=1:', (S * phi).subs(phi, 1), '; gas S_g - q:', sp.simplify(S - S * 1))


# ------------------------------------------------------------- 1D Galerkin p=2 across a flat wall
Lh = 12
NEL = 2 * Lh
KN = np.concatenate([[-Lh] * 3, np.arange(-Lh + 1, Lh), [Lh] * 3]).astype(float)
NC = len(KN) - 3
GREV = np.array([(KN[j + 1] + KN[j + 2]) / 2 for j in range(NC)])
DW, DA, ED = 1e-6, 1e-5, 2.5e-4


def basis():
    gx, gw = np.polynomial.legendre.leggauss(6)
    xq, wq = [], []
    for e in range(NEL):
        a, b = -Lh + e, -Lh + e + 1
        xq.append((a + b) / 2 + (b - a) / 2 * gx)
        wq.append((b - a) / 2 * gw)
    xq, wq = np.concatenate(xq), np.concatenate(wq)
    B = np.zeros((xq.size, NC))
    dB = np.zeros((xq.size, NC))
    for j in range(NC):
        cc = np.zeros(NC); cc[j] = 1
        bs = BSpline(KN, cc, 2)
        B[:, j] = bs(xq)
        dB[:, j] = bs.derivative()(xq)
    Pc = (GREV < 0).astype(float)
    g = dB @ Pc
    return B, dB, xq, wq, Pc, g


BAS = basis()


def wfun(Sg, mode):
    if mode == 'old':
        return DW + (1 - DW) * Sg
    return DW + (1 - DW) * np.maximum(0.0, 1 - (1 - Sg) / DW)


def coeffs(costh):
    B, dB, xq, wq, Pc, g = BAS
    Sg = np.clip(B @ Pc, 0, 1)
    p = g ** 2 / (g ** 2 + DA ** 2)
    K = Sg + (1 - Sg) * (p + ED * (1 - p))
    gr = np.sqrt(g ** 2 + Sg ** 2 * DA ** 2)
    return Sg, K, gr


def residual(pc, pc0, dt, costh, mode):
    B, dB, xq, wq, Pc, g = BAS
    Sg, K, gr = coeffs(costh)
    w = wfun(Sg, mode)
    ph, ph0, dph = B @ pc, B @ pc0, dB @ pc
    loc = w * (ph - ph0) / dt + Sg * 2 * ph * (1 - ph) * (1 - 2 * ph) - math.sqrt(2) * costh * ph * (1 - ph) * gr
    return B.T @ (wq * loc) + dB.T @ (wq * K * dph)


def be_step(pc0, dt, costh, mode, guess=None):
    x = pc0.copy() if guess is None else guess.copy()
    for it in range(60):
        r = residual(x, pc0, dt, costh, mode)
        J = np.zeros((NC, NC))
        for j in range(NC):
            e = np.zeros(NC); e[j] = 1e-7
            J[:, j] = (residual(x + e, pc0, dt, costh, mode) - residual(x - e, pc0, dt, costh, mode)) / 2e-7
        dx = solve(J, -r)
        x += dx
        if np.max(np.abs(dx)) < 1e-13:
            break
    return x, it


def project_q(pc):
    B, dB, xq, wq, Pc, g = BAS
    Sg = np.clip(B @ Pc, 0, 1)
    M = B.T @ (wq[:, None] * B)
    return solve(M, B.T @ (wq * Sg * (B @ pc)))


def lin_eig(costh, mode, state):
    B, dB, xq, wq, Pc, g = BAS
    Sg, K, gr = coeffs(costh)
    w = wfun(Sg, mode)
    V = 2 * Sg + math.sqrt(2) * costh * gr if state == 1 else 2 * Sg - math.sqrt(2) * costh * gr
    A = dB.T @ (wq[:, None] * K[:, None] * dB) + B.T @ (wq[:, None] * V[:, None] * B)
    M = B.T @ (wq[:, None] * w[:, None] * B)
    return eigh(A, M, eigvals_only=True)[0]


ANG = [20, 60, 90, 120, 140, 160]


def check_s8():
    out = {}
    for a in ANG:
        ct = math.cos(math.radians(a))
        out[a] = (round(lin_eig(ct, 'old', 1), 4), round(lin_eig(ct, 'new', 1), 4), round(lin_eig(ct, 'new', 0), 4))
    print('lowest decay rate x tau (ice state S180 w, ice state w_b, gas state w_b):', out)


def check_s9():
    B, dB, xq, wq, Pc, g = BAS
    Sg = np.clip(B @ Pc, 0, 1)
    band = np.sum(wq * Sg * (1 - Sg))
    print('S180 band change int S_g(1-S_g) dn / h =', f'{band:.5f}', '(7/30 =', f'{7/30:.5f})')
    for dt in [0.01, 1.0]:
        res = []
        for a in ANG:
            ct = math.cos(math.radians(a))
            p0 = Pc.copy()                      # from_contract: pore controls 1, grain controls 0
            q0 = Pc.copy()                      # counted ice from contract: q_j = I_j = P_j
            p1, _ = be_step(p0, dt, ct, 'new')
            q1 = project_q(p1)
            draw = np.sum(wq * (B @ q1 - B @ q0))   # int (q^1 - q^0) dn  (units h)
            po, _ = be_step(p0, dt, ct, 'old')
            drawo = np.sum(wq * Sg * (B @ po - 1))
            res.append((a, f'{draw:.1e}', f'{np.max(np.abs(p1 - 1)):.1e}', f'{drawo:.3f}'))
        print(f'dt={dt} tau: (angle, water drawn by step 1 with q [h], max|phi_j - 1| after step 1, S180-weight ice change [h]):', res)
    # local deficit S_g (1 - phi_h) after step 1 and its decay over later steps (theta = 160, worst)
    ct = math.cos(math.radians(160))
    p = Pc.copy()
    hist = []
    for k in range(40):
        p, _ = be_step(p, 0.01, ct, 'new')
        if k in (0, 4, 39):
            hist.append((k + 1, f'{np.max(Sg * (1 - B @ p)):.1e}', f'{np.sum(wq * Sg * (1 - B @ p)):.1e}'))
    print('theta=160, dt=0.01 tau: (step, max local S_g(1-phi_h), int S_g(1-phi_h) dn [h]):', hist)
    pf = Pc.copy()
    for k in range(5):
        pf, _ = be_step(pf, 0.01, ct, 'new')
    print('largest local deficit over the band at step 1 for all angles, dt=0.01:',
          f'{max(np.max(Sg * (1 - B @ be_step(Pc.copy(), 0.01, math.cos(math.radians(a)), "new")[0])) for a in ANG):.1e}')


def check_s16():
    # 2D: int S_g (1 - S_g) dA per unit wall length for staircase walls at angle a (tensor p=2 splines)
    n = 40
    kn = np.concatenate([[0] * 3, np.arange(1, n), [n] * 3]).astype(float)
    nc = len(kn) - 3
    gv = np.array([(kn[j + 1] + kn[j + 2]) / 2 for j in range(nc)])
    gx, gw = np.polynomial.legendre.leggauss(5)
    xq = np.concatenate([e + 0.5 + 0.5 * gx for e in range(n)])
    wq = np.concatenate([0.5 * gw for e in range(n)])
    Bm = np.zeros((xq.size, nc))
    for j in range(nc):
        cc = np.zeros(nc); cc[j] = 1
        Bm[:, j] = BSpline(kn, cc, 2)(xq)
    out = []
    for a in [0, 10, 20, 30, 45]:
        ta = math.tan(math.radians(a))
        res = []
        for off in np.linspace(0, 1, 5, endpoint=False):
            Pc = ((gv[None, :] - n / 2 - off) - ta * (gv[:, None] - n / 2) < 0).astype(float)  # rows x, cols y
            Sg = Bm @ Pc @ Bm.T
            band = Sg * (1 - Sg)
            # interior x-range [10, 30] to avoid ends; wall length = 20/cos(a)
            mask = (xq > 10) & (xq < 30)
            I = np.sum((wq[mask][:, None] * wq[None, :]) * band[mask, :])
            res.append(I / (20 / math.cos(math.radians(a))))
        out.append((a, f'{min(res):.4f}', f'{max(res):.4f}'))
    print('per unit wall length, int S_g(1-S_g) dA / h, (angle, min, max over offsets):', out, '; 7/30 =', f'{7/30:.4f}')


def check_s10():
    B, dB, xq, wq, Pc, g = BAS
    for a in ANG:
        ct = math.cos(math.radians(a))
        # advancing: pore became ice, band and grain still gas
        p = Pc.copy(); mn, mx = 1, 0
        for k in range(20):
            p, _ = be_step(p, 1.0, ct, 'new'); mn, mx = min(mn, p.min()), max(mx, p.max())
        gas = np.sum(wq * Sg_(B, Pc) * (1 - B @ p))
        # receding: pore became gas, band and grain still ice
        r = 1 - Pc
        r1, _ = be_step(r, 1.0, ct, 'new')
        left = np.sum(wq * Sg_(B, Pc) * (B @ r1))
        r5 = r1.copy()
        for k in range(9):
            r5, _ = be_step(r5, 1.0, ct, 'new')
        left = f'{left:.1e} h after 1 step, {np.sum(wq * Sg_(B, Pc) * (B @ r5)):.1e}'
        print(f'theta={a}: advancing, 20 steps dt=tau: controls in [{mn:.6f},{mx:.6f}], band gas int S_g(1-phi) = {gas:.1e} h;'
              f' receding: ice left int S_g phi = {left} h after 10 steps, step-1 controls in [{r1.min():.2e},{r1.max():.6f}]')


def Sg_(B, Pc):
    return np.clip(B @ Pc, 0, 1)


def check_s11():
    w = sp.Symbol('w', positive=True)
    pt = sp.Symbol('phi_t')
    R = sp.Symbol('Rloc')  # local + flux part, independent of w
    Rphi = w * sp.Symbol('tau') * pt + R
    print('steady residual (phi_t = 0) depends on w:', sp.diff(Rphi.subs(pt, 0), w) != 0)
    # numeric: steady 1D profile with an interface parallel to the wall, both weights
    B, dB, xq, wq, Pc, g = BAS
    ct = math.cos(math.radians(120))
    p0 = Pc.copy()
    s_new, _ = be_step(p0, 1e8, ct, 'new')
    s_old, _ = be_step(p0, 1e8, ct, 'old')
    print('steady states from the same guess, max |phi_new - phi_old| controls:', f'{np.max(np.abs(s_new - s_old)):.1e}')


def check_s12():
    B, dB, xq, wq, Pc, g = BAS
    worst = []
    for a in ANG:
        ct = math.cos(math.radians(a))
        for p in [Pc.copy(), 1 - Pc]:
            for k in range(5):
                p, _ = be_step(p, 0.01, ct, 'new')
                qq = project_q(p)
                qh = B @ qq
                worst.append((p.min(), p.max() - 1, qh.min(), (qh - Sg_(B, Pc)).max()))
    w = np.array(worst)
    print('over angles, both states, 5 steps dt=0.01 tau: min phi_j', f'{w[:,0].min():.2e}', 'max phi_j - 1', f'{w[:,1].max():.2e}',
          'min q_h', f'{w[:,2].min():.2e}', 'max q_h - S_g', f'{w[:,3].max():.2e}')


def check_s13():
    Av = S - (1 - da) * q
    m = rho_i * q + rho_v * Av
    mout = rho_i * q + rho_v * (S - q)
    e_lat = L * rho_v * Av
    e_lat_out = L * rho_v * (S - q)
    print('m_t - m_out =', sp.factor(m - mout), '; latent e_t - e_out =', sp.factor(e_lat - e_lat_out),
          '; grain (S_g=0, q=0):', (m - mout).subs({S: 0, q: 0}))
    rvs = 4.85e-3  # rho_vs at 273.15 K from the S107 law (S177 S14 ratio 5.28e-6 * 919)
    print('max relative to ice: delta_a rho_vs/rho_i =', f'{1e-5 * 5.28e-6:.2e}')


# ------------------------------------------------------------- units (exponent vectors m, kg, s, K)
class D:
    def __init__(self, m=0, kg=0, s=0, K=0):
        self.v = (m, kg, s, K)

    def __mul__(self, o):
        return D(*[a + b for a, b in zip(self.v, o.v)])

    def __truediv__(self, o):
        return D(*[a - b for a, b in zip(self.v, o.v)])

    def __eq__(self, o):
        return self.v == o.v

    def __repr__(self):
        return 'm^%d kg^%d s^%d K^%d' % self.v


def check_s14():
    one = D(); m = D(1); kg = D(0, 1); s = D(0, 0, 1); K = D(0, 0, 0, 1)
    rho = kg / (m * m * m)
    J = kg * m * m / (s * s); Wt = J / s
    U = {
        'rho_i': rho, 'rho_v': rho, 'q': one, 'S_g': one, 'A_v': one, 'L_sub': J / kg, 'C_v': J / (m * m * m * K),
        'k_v': Wt / (m * K), 'T': K, 'tau': s, 'W': m, 'D_v': m * m / s, 'c_i': J / (kg * K), 'C_g': J / (m * m * m * K),
    }
    t_ = s
    # phi equation terms
    phi_terms = [U['tau'] / t_, one, U['W'] * U['W'] / (m * m)]
    # water: rho_i q_t, A_v rho_v_t, div(S_g J), J = D_v grad(rho_v T)/T
    Jw = U['D_v'] * U['rho_v'] * U['T'] / (m * U['T'])
    water = [U['rho_i'] / t_, U['rho_v'] / t_, Jw / m]
    energy = [U['C_v'] * U['T'] / t_, U['c_i'] * U['rho_i'] * U['T'] / t_, U['L_sub'] * U['rho_v'] / t_,
              U['k_v'] * U['T'] / (m * m), U['L_sub'] * Jw / m]
    print('phi terms:', set(map(repr, phi_terms)))
    print('water terms:', set(map(repr, water)), '; flux S_g J + J_c:', Jw)
    print('energy terms:', set(map(repr, energy)))
    print('q constraint terms: q, S_g phi:', one, one, '; K_phi components:', U['W'] * U['W'] / m)


def check_s15():
    eps_c, eps_q = 1e-4, 0.05
    for lg in [5e-6, 50e-6]:
        l = lg / 90e-6
        print(f'leak r_b for l_g={lg*1e6:.0f} um in 90 um:', f'{eps_c / (l + eps_c * (1 - l)):.3e}')
    print('vapor conductance floor min(delta_a, eps_c) x D_v-weight:', min(DA, eps_c))


def check_result():
    import json
    import re
    txt = open('scratch/result_expr.txt').read().strip()
    print('result_expr length:', len(txt))
    names = set(re.findall(r'[A-Za-z_][A-Za-z_0-9]*', txt))
    allowed = set(json.load(open('scratch/declared.json'))) | {'x', 'y', 'z', 't', 'Derivative', 'Max', 'Min', 'sqrt'}
    print('undeclared names:', sorted(names - allowed))
    called = set(re.findall(r'([A-Za-z_][A-Za-z_0-9]*)\(', txt))
    loc = {n: (sp.Function(n) if n in called else sp.Symbol(n)) for n in names
           if n not in ('x', 'y', 'z', 't', 'Derivative', 'Max', 'Min', 'sqrt')}
    loc.update({n: sp.Symbol(n) for n in ('x', 'y', 'z', 't')})
    expr = sp.sympify(txt, locals={**loc, 'Derivative': sp.Derivative, 'Max': sp.Max, 'Min': sp.Min, 'sqrt': sp.sqrt})
    print('parsed tuple entries:', len(expr))
    # no-grain reduction of the phi residual: S_g = 1, w_b = 1, Kphi = 0
    X = [sp.Symbol(n) for n in 'xyzt']
    A = lambda n: sp.Function(n)(*X)
    G = lambda n: sp.Function(n)(*X[:3])
    r0 = expr[0].subs({G('S_g'): 1, G('w_b'): 1, A('Kphi_x'): 0, A('Kphi_y'): 0, A('Kphi_z'): 0}).doit()
    s180 = (A('tau_phi') * (sp.Derivative(A('phi'), X[3]) + A('G_lim')) + A('f_dw') - A('lambda_c') * A('g_tl') * A('U_s')
            - A('F_wet') - sp.Symbol('W') ** 2 * sum(sp.Derivative(A('phi'), v, 2) for v in X[:3]))
    print('phi residual at S_g=1 minus S107/S180 form:', sp.simplify(r0 - s180))
    print('q constraint at S_g=1:', expr[1].subs(G('S_g'), 1))


if __name__ == '__main__':
    import sys
    fns = sys.argv[1:] or ['check_s1', 'check_s2', 'check_s3', 'check_s4', 'check_s5', 'check_s6', 'check_s7',
                           'check_s8', 'check_s9', 'check_s10', 'check_s11', 'check_s12', 'check_s13', 'check_s14',
                           'check_s15', 'check_s16']
    import os
    if os.path.exists('scratch/result_expr.txt'):
        fns.append('check_result')
    for f in fns:
        print('==', f)
        globals()[f]()
