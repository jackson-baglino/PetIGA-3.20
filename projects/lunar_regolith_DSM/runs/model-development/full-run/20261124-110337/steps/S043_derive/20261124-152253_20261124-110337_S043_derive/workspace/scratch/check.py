"""Checks for S043 (water equation of candidate C). Self-contained: stdlib, sympy, numpy only.
Run from the working folder: python scratch/check.py
"""
import json
import os
import numpy as np
import sympy as sp
from sympy.physics import units as u

HERE = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(HERE, '..', 'inputs', 'parameters.json')) as f:
    P = {k: v['value'] for k, v in json.load(f)['parameters'].items()}

x, y, z, t = sp.symbols('x y z t', real=True)
rho_i, delta_v, rho_vs0 = sp.symbols('rho_i delta_v rho_vs0', positive=True)
psi = sp.Function('psi')(x, y, z)
phi = sp.Function('phi')(x, y, z, t)
rv = sp.Function('rho_v')(x, y, z, t)
T = sp.Function('T')(x, y, z, t)
Dv = sp.Function('D_v')(T)
X = (x, y, z)


def div(F):
    return sum(sp.diff(F[i], X[i]) for i in range(3))


def grad(f):
    return [sp.diff(f, xi) for xi in X]


F1 = [psi * (1 - phi) * Dv * g for g in grad(rv)]          # solver flux (S013)
W = psi * (rho_i * phi + (1 - phi) * rv)                     # contract water (S013 S2)
mdot = psi * rho_i * sp.diff(phi, t)                         # ice production rate
R013 = psi * (rho_i - rv) * sp.diff(phi, t) + psi * (1 - phi) * sp.diff(rv, t) - div(F1)
R014 = psi * rho_i * sp.diff(phi, t) + sp.diff(rv, t) - div(F1)
R = psi * (rho_i - rv) * sp.diff(phi, t) + (psi * (1 - phi) + delta_v) * sp.diff(rv, t) - div(F1)


def coeff_dt_rv(expr):
    d = sp.Symbol('d')
    return sp.simplify(sp.diff(expr.subs(sp.diff(rv, t), d), d))


# ---------------- 1D finite-volume helpers (numpy) ----------------
EPS = P['eps']; D0 = P['D_v']; RVS = P['rho_vs']; RHOI = P['rho_i']


def sig(s):
    return 0.5 * (1 + np.tanh(s / 2))   # logistic 1/(1+exp(-s)), overflow-safe


def grid(Lp=40e-6, Lg=40e-6, h=None):
    h = EPS / 4 if h is None else h
    L = 2 * Lp + Lg
    N = int(round(L / h))
    xc = (np.arange(N) + 0.5) * L / N
    h = L / N
    xg0, xg1 = Lp, Lp + Lg
    # pore-side logistics (sum is exact in floating point inside the grain, no 1 - (1 - tiny))
    psic = sig((xg0 - xc) / EPS) + sig((xc - xg1) / EPS)
    xf = np.arange(N + 1) * h
    psif = sig((xg0 - xf) / EPS) + sig((xf - xg1) / EPS)
    return xc, xf, h, psic, psif, xg0, xg1, L


def stiffness(h, kf, dirichlet=False):
    """K rho = -d/dx(k d rho/dx) on cells; kf on faces (N+1). no-flux or Dirichlet ends (ghost at face)."""
    N = len(kf) - 1
    K = np.zeros((N, N))
    for i in range(N):
        for (j, kk) in ((i - 1, kf[i]), (i + 1, kf[i + 1])):
            if 0 <= j < N:
                K[i, i] += kk / h**2; K[i, j] -= kk / h**2
            elif dirichlet:
                K[i, i] += 2 * kk / h**2
    return K


def check_s1():
    R_vap = sp.diff(psi * (1 - phi) * rv, t) - div(F1) + mdot
    R_ice = sp.diff(psi * rho_i * phi, t) - mdot
    tot = sp.simplify(sp.expand(R_vap + R_ice - R013))
    cons = sp.simplify(sp.expand(sp.diff(W, t) - div(F1) - R013))
    store_w = coeff_dt_rv(sp.diff(psi * (1 - phi) * rv, t))
    gvec = sp.Symbol('g')
    flux_w = sp.simplify(sp.diff((psi * (1 - phi) * Dv * gvec), gvec) / Dv)
    print('S1: R_vap + R_ice - R_013 =', tot, '; d_t W - div F1 - R_013 =', cons)
    print('    vapor storage weight =', store_w, '; flux weight F1/(D_v grad rho_v) =', flux_w,
          '; equal:', sp.simplify(store_w - flux_w) == 0)
    print('    coefficient of d_t phi in R_013 =', sp.factor(sp.diff(R013.subs(sp.diff(phi, t), sp.Symbol('q')), sp.Symbol('q'))),
          '; exchange mdot cancels and is', mdot)


def check_s2():
    # periodic cell: integral of d/dx of a periodic flux is 0
    Lc = sp.Symbol('L', positive=True); xx = sp.Symbol('xx', real=True)
    a, b, c = sp.symbols('a b c', real=True)
    ps = (2 + sp.sin(2 * sp.pi * xx / Lc)) / 3
    ph = (1 + sp.cos(2 * sp.pi * xx / Lc + a)) / 2
    rho = c + sp.sin(4 * sp.pi * xx / Lc + b)
    F = ps * (1 - ph) * (1 + sp.cos(2 * sp.pi * xx / Lc)**2) * sp.diff(rho, xx)
    I = sp.simplify(sp.integrate(sp.diff(F, xx), (xx, 0, Lc)))
    print('S2: integral over periodic cell of d_x F1 =', I, '=> d/dt int W dV = 0 when R_013 = 0')


def check_s3():
    G = (1 - psi * (1 - phi)) * rv
    d = sp.simplify(sp.expand(R014 - R013 - sp.diff(G, t)))
    print('S3: R_014 - R_013 - d_t G =', d, '; S014 storage weight =', coeff_dt_rv(R014),
          ', flux weight = psi*(1 - phi)')
    # numerical: closed domain, no ice, grain layer, initial linear rho_v; contract water drift with weight 1
    xc, xf, h, psic, psif, xg0, xg1, L = grid()
    K = stiffness(h, psif * D0, dirichlet=False)
    rho0 = RVS * (0.9 + 0.2 * xc / L)
    dt = 1e-6
    out = []
    for name, c in (('S014 weight 1', np.ones_like(xc)), ('weight psi+delta_v', psic + RVS / RHOI)):
        A = np.diag(c / dt) + K
        rho = rho0.copy()
        for n in range(400):
            rho = np.linalg.solve(A, c / dt * rho)
        Wc0 = np.sum(psic * rho0) * h; Wc1 = np.sum(psic * rho) * h
        out.append('%s: rel. change of contract water int psi rho_v = %.3e' % (name, (Wc1 - Wc0) / Wc0))
    print('    1D closed cell, pore|grain 40um|pore, eps =', EPS, 'm, t = 4e-4 s:', '; '.join(out))


def check_s4():
    print('S4: F1 at psi = 0:', [sp.simplify(f.subs(psi, 0)) for f in F1])
    jx, ps1 = sp.symbols('j_x psi_1'); s = sp.Symbol('s')
    jf = sp.Function('j')(s); pf = sp.Function('p')(s)
    ident = sp.simplify(pf * sp.diff(jf, s) - (sp.diff(pf * jf, s) - jf * sp.diff(pf, s)))
    print('    psi div j - [div(psi j) - j.grad psi] =', ident)
    xc, xf, h, psic, psif, xg0, xg1, L = grid()
    ratio = (np.sum(h / D0 * np.ones_like(psif[1:-1]))) / np.sum(h / (psif[1:-1] * D0))
    mid = np.argmin(np.abs(xf - 0.5 * (xg0 + xg1)))
    print('    steady series flux / free-gas flux across 40 um grain = %.3e ; psi at grain centre = %.3e'
          % (ratio, psif[mid]))


def check_s5():
    d = sp.simplify(sp.expand(R - R013 - sp.diff(delta_v * rv, t)))
    Wr = W + delta_v * rv
    c2 = sp.simplify(sp.expand(sp.diff(Wr, t) - div(F1) - R))
    print('S5: R - R_013 - d_t(delta_v rho_v) =', d, '; d_t(W + delta_v rho_v) - div F1 - R =', c2,
          '; coefficient of d_t rho_v =', coeff_dt_rv(R))
    dT = sp.Function('delta')(T)
    extra = sp.simplify(sp.diff(dT * rv, t) - dT * sp.diff(rv, t))
    print('    if delta depended on T: d_t(delta rho_v) - delta d_t rho_v =', extra, '(not zero -> delta must be constant)')


def check_s6():
    dv = P['rho_vs'] / P['rho_i']
    print('S6: delta_v = rho_vs0/rho_i = %.6e ; beta/beta_sigma (parameters.json conversion) = %.6e ; machine eps = %.3e ; delta_v/machine eps = %.2e'
          % (dv, P['beta'] / P['beta_sigma'], np.finfo(float).eps, dv / np.finfo(float).eps))


def check_s7():
    xc, xf, h, psic, psif, xg0, xg1, L = grid()
    # ice in the left pore for x < 15 um
    phic = sig((15e-6 - xc) / EPS); phif = sig((15e-6 - xf) / EPS)
    K = stiffness(h, psif * (1 - phif) * D0)
    a_s = 1e3
    # variant with psi exactly 0 in the grain core and 1 - phi exactly 0 deep in the ice (as when the
    # logistic underflows, beyond about 37 eps in double precision)
    psi0 = np.where(np.abs(xc - 0.5 * (xg0 + xg1)) < 10e-6, 0.0, psic)
    psif0 = np.where(np.abs(xf - 0.5 * (xg0 + xg1)) < 10e-6, 0.0, psif)
    gas0 = np.where(xc < 5e-6, 0.0, 1 - phic); gasf0 = np.where(xf < 5e-6, 0.0, 1 - phif)
    K0 = stiffness(h, psif0 * gasf0 * D0)
    for name, dv in (('exact zeros, delta_v=0', 0.0), ('exact zeros, delta_v=rho_vs0/rho_i', RVS / RHOI)):
        J = a_s * np.diag(psi0 * gas0 + dv) + K0
        ev = np.linalg.eigvalsh(0.5 * (J + J.T))
        print('S7: %s: min storage = %.3e, min eig(J) = %.3e, number of zero rows = %d'
              % (name, (psi0 * gas0 + dv).min(), ev.min(), int(np.sum(np.all(J == 0, axis=1)))))
    for name, dv in (('delta_v=0 (S013)', 0.0), ('delta_v=rho_vs0/rho_i', RVS / RHOI), ('S014 weight 1', None)):
        c = np.ones_like(xc) if dv is None else psic * (1 - phic) + dv
        J = a_s * np.diag(c) + K
        ev = np.linalg.eigvalsh(0.5 * (J + J.T))
        Dm = np.diag(1 / np.sqrt(np.diag(J)))
        evs = np.linalg.eigvalsh(Dm @ (0.5 * (J + J.T)) @ Dm)
        print('S7: %s: min storage = %.3e, min eig(J) = %.3e, cond(J) = %.3e, cond(Jacobi-scaled J) = %.3e'
              % (name, c.min(), ev.min(), ev.max() / ev.min(), evs.max() / evs.min()))
    evK = np.linalg.eigvalsh(K)
    print('    min eig(K) = %.2e (PSD up to round-off, max %.2e)' % (evK.min(), evK.max()))


def run_closed_front(weight):
    """Closed 1D cell with grain, prescribed ice front moving slightly; conservative implicit Euler."""
    xc, xf, h, psic, psif, xg0, xg1, L = grid()
    dv = RVS / RHOI
    rho = RVS * (0.9 + 0.2 * xc / L)
    shift = 0.1 * RVS * L / RHOI        # ice growth ~10 % of the vapor content
    nst = 200; dt = 2e-6
    xfr = lambda n: 15e-6 + shift * n / nst
    ph = sig((xfr(0) - xc) / EPS)
    Wc = lambda ph, rho: np.sum(psic * (RHOI * ph + (1 - ph) * rho)) * h
    W0 = Wc(ph, rho); ice0 = np.sum(psic * RHOI * ph) * h; vap0 = np.sum(psic * (1 - ph) * rho) * h
    for n in range(1, nst + 1):
        phn = sig((xfr(n) - xc) / EPS); phfn = sig((xfr(n) - xf) / EPS)
        K = stiffness(h, psif * (1 - phfn) * D0)
        if weight == 'S014':
            Q = lambda p, r: psic * RHOI * p + r; cn = np.ones_like(xc)
        else:
            Q = lambda p, r: psic * (RHOI * p + (1 - p) * r) + dv * r; cn = psic * (1 - phn) + dv
        rhs = Q(ph, rho) - psic * RHOI * phn
        rho = np.linalg.solve(np.diag(cn) + dt * K, rhs)
        ph = phn
    W1 = Wc(ph, rho); ice1 = np.sum(psic * RHOI * ph) * h
    Wr0 = None
    return (W1 - W0), (ice1 - ice0), vap0, rho


def check_s8():
    for wname in ('S014', 'new'):
        dW, dI, vap0, rho = run_closed_front(wname)
        print('S8: %s: contract water change / ice change = %.3e ; / vapor content = %.3e'
              % (wname, dW / dI, dW / vap0))
    print('    bound delta_v = %.3e' % (RVS / RHOI))


def check_s9():
    phiKP = 2 * phi - 1
    uu = (rv - rho_vs0) / rho_i
    DKP = Dv * (1 - phiKP) / 2
    KP = sp.diff(uu, t) - div([DKP * g for g in grad(uu)]) + sp.Rational(1, 2) * sp.diff(phiKP, t)
    a = sp.simplify(sp.expand((R - R013).subs(psi, 1).doit()))
    b = sp.simplify(sp.expand((R - R014).subs(psi, 1).doit() - (-sp.diff(phi * rv, t) + delta_v * sp.diff(rv, t))))
    c = sp.simplify(sp.expand((R.subs(psi, 1).doit() - rho_i * KP) - (-sp.diff(phi * rv, t) + delta_v * sp.diff(rv, t))))
    print('S9: (R - R_013)|psi=1 =', a, '; (R - R_014)|psi=1 - [-d_t(phi rho_v) + delta_v d_t rho_v] =', b,
          '; (R - rho_i KP35)|psi=1 - [same] =', c)


def check_s10():
    kgm3 = u.kilogram / u.meter**3
    D = u.meter**2 / u.second
    terms = {
        'psi (rho_i - rho_v) d_t phi': kgm3 / u.second,
        '(psi(1-phi)+delta_v) d_t rho_v': kgm3 / u.second,
        'div(psi(1-phi) D_v grad rho_v)': D * kgm3 / u.meter / u.meter,
        'F1': D * kgm3 / u.meter,
    }
    target = u.kilogram / u.meter**3 / u.second
    for k, v in terms.items():
        tg = target * u.meter if k == 'F1' else target
        ok = sp.simplify(v / tg) == 1
        print('S10: %-32s -> %s  (expected %s: %s)' % (k, sp.simplify(v), sp.simplify(tg), ok))
    print('     delta_v = rho_vs0/rho_i ->', sp.simplify(kgm3 / kgm3), '(dimensionless)')


def check_s11():
    """D1-like series test: Dirichlet ends, initial free-gas linear profile, implicit Euler."""
    xc, xf, h, psic, psif, xg0, xg1, L = grid()
    rlo, rhi = 0.9 * RVS, 1.1 * RVS
    rho0 = rlo + (rhi - rlo) * xc / L
    Ff = D0 * (rhi - rlo) / L
    core_l = xc < xg0 - 6 * EPS; core_r = xc > xg1 + 6 * EPS
    for name, c in (('S014 weight 1', np.ones_like(xc)), ('new weight psi+delta_v', psic + RVS / RHOI)):
        K = stiffness(h, psif * D0, dirichlet=True)
        bc = np.zeros_like(xc); bc[0] = 2 * psif[0] * D0 / h**2 * rlo; bc[-1] = 2 * psif[-1] * D0 / h**2 * rhi
        dt = 2e-6; rho = rho0.copy(); A = np.diag(c / dt) + K
        res = []
        for n in range(1, 1001):
            rho = np.linalg.solve(A, c / dt * rho + bc)
            if n in (50, 200, 1000):
                Fmid = np.max(np.abs(psif[1:-1] * D0 * np.diff(rho) / h)[(xf[1:-1] > xg0) & (xf[1:-1] < xg1)])
                gl = np.max(np.abs(np.diff(rho[core_l]))) / h; gr = np.max(np.abs(np.diff(rho[core_r]))) / h
                g0 = (rhi - rlo) / L
                res.append('t=%.0e s: max|F1| in grain/F_free=%.2e, pore grad/initial: L %.2e R %.2e'
                           % (n * dt, Fmid / Ff, gl / g0, gr / g0))
        print('S11: %s: ' % name + ' | '.join(res))


if __name__ == '__main__':
    for fn in (check_s1, check_s2, check_s3, check_s4, check_s5, check_s6, check_s7, check_s8, check_s9,
               check_s10, check_s11):
        fn()
