"""Fast checks for S046 (wetting). Every function is self-contained and runs in well under a second or two:
small symbolic identities, numbers at sample points, fixed-grid quadrature. No open-ended simplify/solve/integrate."""
import math
import numpy as np
import sympy as sp

THETAS = [20.0, 90.0, 160.0]
SQ2 = math.sqrt(2.0)


def trap(yv, xv):
    return float(np.sum(0.5 * (yv[1:] + yv[:-1]) * np.diff(xv)))


def heav(y):
    """Heaviside step with H(0) = 1/2, so the trapezoid rule has no half-step error at the jump."""
    y = np.asarray(y, dtype=float)
    return np.where(y > 0, 1.0, np.where(y < 0, 0.0, 0.5))


def psi_flat(y, xi):
    """Helmholtz-smoothed indicator of a flat wall (S043 S1); y>0 is pore."""
    y = np.asarray(y, dtype=float)
    return np.where(y < 0, 0.5 * np.exp(np.minimum(y, 0) / xi), 1 - 0.5 * np.exp(-np.maximum(y, 0) / xi))


def kernel_moments():
    """Kernel K(s) ~ Phi'(s)^2, Phi = 1/(1+exp(sqrt2 s)); return int Phi'^2 ds and mu2 = <s^2>."""
    s = np.linspace(-20, 20, 40001)
    Phi = 1 / (1 + np.exp(SQ2 * s))
    dPhi = -SQ2 * Phi * (1 - Phi)
    K = dPhi ** 2
    I0 = trap(K, s)
    mu2 = trap(K * s ** 2, s) / I0
    return s, Phi, dPhi, K / I0, I0, mu2


def check_s1():
    # 1D equilibrium of the S039 well f = phi^2(1-phi)^2 with gradient energy W^2/2|grad phi|^2:
    # phi' = sqrt(2 f)/W; dimensionless surface energy sigma = int W^2 phi'^2 dx = W int sqrt(2f) dphi
    p = sp.symbols('p')
    sig = sp.integrate(sp.sqrt(2) * p * (1 - p), (p, 0, 1))  # tiny polynomial integral
    # S041 R5: lam_c = sqrt2 W/(6 d0) must equal the scale with sigma: check numerically at a sample W
    W, gam = 7e-7, 0.109
    H = gam / (float(sig) * W)
    print('S1: int sqrt(2f) dphi =', sig, '; H = gamma_iv/(sigma W) =', '%.4e' % H,
          '; 3 sqrt2 gamma_iv/W =', '%.4e' % (3 * SQ2 * gam / W))


def check_s2():
    p, Wc, c = sp.symbols('p W c')
    fw = -sp.sqrt(2) * Wc * c * (p ** 2 / 2 - p ** 3 / 3)
    dfw = sp.diff(fw, p)
    diffE = sp.expand(fw.subs(p, 1) - fw.subs(p, 0))
    H = 3 * sp.sqrt(2) / Wc  # times gamma_iv
    print('S2: f_w\'(phi) =', sp.factor(dfw), '; f_w(1)-f_w(0) =', diffE,
          '; H*(f_w(1)-f_w(0)) / gamma_iv =', sp.expand(H * diffE),
          '; f_w\' + W c sqrt(2f) =', sp.expand(dfw + Wc * c * sp.sqrt(2) * p * (1 - p)))


def check_s3():
    # Euler-Lagrange of int |grad psi| f_w(phi) dV in phi: no gradient of phi enters -> |grad psi| f_w'(phi)
    # check by a finite-difference functional derivative on a 1D grid at a sample point
    xi, W, th = 0.5, 0.7, math.radians(20)
    x = np.linspace(-5, 5, 2001)
    dx = x[1] - x[0]
    psi = psi_flat(x, xi)
    gpsi = np.abs(np.gradient(psi, dx))
    phi = 1 / (1 + np.exp(x))
    fw = lambda q: -SQ2 * W * math.cos(th) * (q ** 2 / 2 - q ** 3 / 3)
    E = lambda q: np.sum(gpsi * fw(q)) * dx
    i, eps = 1000, 1e-6
    dphi = np.zeros_like(phi); dphi[i] = eps
    fd = (E(phi + dphi) - E(phi - dphi)) / (2 * eps * dx)
    an = gpsi[i] * (-SQ2 * W * math.cos(th) * phi[i] * (1 - phi[i]))
    print('S3: functional derivative FD = %.10f, |grad psi| f_w\' = %.10f' % (fd, an))


def check_s4():
    import pint
    u = pint.UnitRegistry()
    W = 7e-7 * u.m
    psi = 1.0 * u.dimensionless
    gpsi = 1.0 / (5e-7 * u.m)
    phi = 0.5
    tau = 2e4 * u.s
    phit = 1e-5 / u.s
    terms = {
        'w tau (phi_t+G)': (tau * phit).to_base_units(),
        'div(psi W^2 grad phi)': (W ** 2 * psi / (1e-6 * u.m) ** 2).to_base_units(),
        'psi f\'': psi * 2 * phi * (1 - phi) * (1 - 2 * phi),
        'psi lam g\' U': psi * 124 * 30 * phi ** 2 * (1 - phi) ** 2 * 1e-3,
        'wetting sqrt2 W cos phi(1-phi)|grad psi|': (SQ2 * W * 0.5 * phi * (1 - phi) * gpsi).to_base_units(),
    }
    print('S4: units of R_2 terms:', {k: str(v.units) for k, v in terms.items()})
    print('S4: grain-free limit |grad psi| = 0 removes the wetting term: sqrt2*W*cos*phi(1-phi)*0 =', SQ2 * 7e-7 * 0.3 * 0.25 * 0)


def check_s5():
    # tilted planar profile with n_y = cos(theta): exact static solution of the wetted R_2 for any psi(y)
    X, Y = sp.symbols('X Y', real=True)
    Wv, xiv = 0.7, 0.5
    out = []
    for th_deg in THETAS:
        th = math.radians(th_deg)
        phi = 1 / (1 + sp.exp(sp.sqrt(2) * (X * math.sin(th) + Y * math.cos(th)) / Wv))
        for label, psi in [('pore', 1 - sp.exp(-Y / xiv) / 2), ('grain', sp.exp(Y / xiv) / 2),
                           ('arbitrary', sp.Rational(3, 10) + sp.tanh(Y) / 5)]:
            R = (-sp.diff(psi * Wv ** 2 * sp.diff(phi, X), X) - sp.diff(psi * Wv ** 2 * sp.diff(phi, Y), Y)
                 + psi * 2 * phi * (1 - phi) * (1 - 2 * phi)
                 - sp.sqrt(2) * Wv * math.cos(th) * phi * (1 - phi) * sp.Abs(sp.diff(psi, Y)))
            f = sp.lambdify((X, Y), R, 'math')
            pts = [(0.3, 0.4), (-0.5, 1.1), (0.1, 0.05)] if label == 'pore' else \
                  [(0.3, -0.4), (-0.5, -1.1), (0.1, -0.05)] if label == 'grain' else [(0.2, 0.3), (-0.4, -0.7)]
            out.append(max(abs(f(a, b)) for a, b in pts))
        # wrong angle (theta+10 deg) for contrast
        thw = th + math.radians(10)
        phiw = 1 / (1 + sp.exp(sp.sqrt(2) * (X * math.sin(thw) + Y * math.cos(thw)) / Wv))
        psi = 1 - sp.exp(-Y / xiv) / 2
        Rw = (-sp.diff(psi * Wv ** 2 * sp.diff(phiw, X), X) - sp.diff(psi * Wv ** 2 * sp.diff(phiw, Y), Y)
              + psi * 2 * phiw * (1 - phiw) * (1 - 2 * phiw)
              - sp.sqrt(2) * Wv * math.cos(th) * phiw * (1 - phiw) * sp.diff(psi, Y))
        fw = sp.lambdify((X, Y), Rw, 'math')
        out.append(('wrong angle', round(abs(fw(0.0, 0.2)), 4)))
    print('S5: max |R_2| of tilted profile at theta = 20, 90, 160 deg (pore, grain, arbitrary psi; then theta+10deg):',
          ['%.1e' % v if not isinstance(v, tuple) else v for v in out])


def check_s6():
    # pointwise algebra of the inner balance: with phi = Phi(rho/W), d_y phi = c Phi'/W, f_w' = W cos Phi'
    # p-terms: W^2 p c Phi'/W - p W cos Phi' = W p Phi' (c - cos)
    Wc, p, c, cth, dPhi = sp.symbols('W p c cth dPhi')
    lhs = Wc ** 2 * p * c * dPhi / Wc - p * (Wc * cth * dPhi)
    print('S6: p-terms minus W p Phi\'(c - cos theta):', sp.expand(lhs - Wc * p * dPhi * (c - cth)))
    s, Phi, dPhiv, Kn, I0, mu2 = kernel_moments()
    g = 30 * Phi ** 2 * (1 - Phi) ** 2
    print('S6: int Phi\'^2 ds = %.8f (sqrt2/6 = %.8f); int g\'(Phi) Phi\' ds = %.8f' % (I0, SQ2 / 6, trap(g * dPhiv, s)))
    # solvability: W chi I0 = lam U => chi = U/d0 when lam = sqrt2 W/(6 d0)
    W, d0, U = 7e-7, 1.3e-9, 1e-3
    lam = SQ2 * W / (6 * d0)
    print('S6: chi from solvability lam U/(W I0) = %.6e ; U/d0 = %.6e' % (lam * U / (W * I0), U / d0))


def check_s7():
    yy = sp.symbols('y')
    Xf = sp.Function('X')(yy)
    Xp = sp.diff(Xf, yy)
    ny = -Xp / sp.sqrt(1 + Xp ** 2)
    kappa = -sp.diff(Xf, yy, 2) / (1 + Xp ** 2) ** sp.Rational(3, 2)
    # evaluate numerically for a sample curve X = 2 + 0.3 y - 0.2 y^2 + 0.05 y^3 at sample y
    Xs = 2 + sp.Rational(3, 10) * yy - sp.Rational(1, 5) * yy ** 2 + sp.Rational(1, 20) * yy ** 3
    d = sp.diff(ny, yy) - kappa
    d = d.subs(Xf, Xs).doit()
    vals = [float(d.subs(yy, v)) for v in (-0.5, 0.2, 1.3)]
    R = 5.0
    out = []
    for th_deg in THETAS:
        th = math.radians(th_deg)
        yc = -R * math.cos(th)
        ys = np.array([0.0, 0.5, 1.0])
        n_y = (ys - yc) / R
        out.append((th_deg, n_y[0], np.diff(n_y) / np.diff(ys)))
    print('S7: d(n_y)/dy - kappa on a sample curve:', ['%.1e' % v for v in vals],
          '; circle R=5: (theta, n_y at wall, dn_y/dy)=', [(a, round(b, 6), [round(q, 6) for q in c]) for a, b, c in out])


def check_s8():
    xi, chi0 = 0.5, 0.2
    y = np.linspace(-15 * xi, 15 * xi, 30001)
    psi = psi_flat(y, xi)
    Psi = np.concatenate([[0.5 * xi * math.exp(y[0] / xi)], np.zeros(len(y) - 1)])
    Psi[1:] = Psi[0] + np.cumsum(0.5 * (psi[1:] + psi[:-1]) * np.diff(y))
    p = np.gradient(np.log(psi), y)
    res = []
    for th_deg in THETAS:
        ct = math.cos(math.radians(th_deg))
        c = ct + chi0 * Psi / psi
        r = np.gradient(c, y) + p * (c - ct) - chi0
        res.append(np.max(np.abs(r[100:-100])))
    print('S8: max |c\' + p (c - cos) - chi0| over y in (-15 xi, 15 xi) at theta=20,90,160:', ['%.1e' % v for v in res])


def check_s9():
    xi = 0.5
    y = np.linspace(-40 * xi, 40 * xi, 160001)
    psi = psi_flat(y, xi)
    H = heav(y)
    print('S9: int (psi - H) dy = %.2e (xi = %.2f); Psi(y)-y at y = 20 xi: %.2e' %
          (trap(psi - H, y), xi, trap(psi[y <= 10] - H[y <= 10], y[y <= 10])))
    chi0 = 0.2
    out = []
    for th_deg in THETAS:
        ct = math.cos(math.radians(th_deg))
        # c at y = 20 xi from exact ODE solution, extrapolated linearly back to the wall
        Y = 20 * xi
        m = y <= Y
        cY = ct + chi0 * (0.5 * xi * math.exp(y[0] / xi) + trap(psi[m], y[m])) / psi_flat(Y, xi)
        out.append(round(cY - chi0 * Y - ct, 12))
    print('S9: cos(theta_rec) - cos(theta) from far-field extrapolation at theta=20,90,160:', out)


def ell_ex_full(W, xi, ct, Kn, s):
    y = np.linspace(-40 * xi - 30 * W, 40 * xi + 30 * W, 6001)
    sub = s[::20]
    Ks = Kn[::20]
    ds = sub[1] - sub[0]
    arg = y[:, None] + sub[None, :] * W * ct
    lnpsi = np.log(psi_flat(arg, xi))
    lnpt = (lnpsi * Ks[None, :]).sum(axis=1) * ds
    pt = np.exp(lnpt)
    H = heav(y)
    return trap(pt - H, y)


def check_s10():
    xi = 1.0
    y = np.linspace(-40, 40, 400001)
    psi = psi_flat(y, xi)
    lp = np.log(psi)
    d2 = np.gradient(np.gradient(lp, y), y)
    I = trap(psi * d2, y)
    s, Phi, dPhi, Kn, I0, mu2 = kernel_moments()
    print('S10: int psi (ln psi)\'\' dy = %.6f ; -ln2/xi = %.6f ; mu2 = %.6f ; pi^2/6 - 1 = %.6f ; (ln2/2) mu2 = %.7f'
          % (I, -math.log(2), mu2, math.pi ** 2 / 6 - 1, 0.5 * math.log(2) * (math.pi ** 2 / 6 - 1)))
    rows = []
    for r in (0.05, 0.1, 0.2):
        for th_deg in THETAS:
            ct = math.cos(math.radians(th_deg))
            full = ell_ex_full(r * xi, xi, ct, Kn, s)
            asym = -0.5 * math.log(2) * mu2 * ct ** 2 * (r * xi) ** 2 / xi
            rows.append('W/xi=%.2f th=%d: full %.3e asym %.3e' % (r, th_deg, full, asym))
    print('S10:', '; '.join(rows))


def check_s11():
    xi = 0.5
    y = np.linspace(-40 * xi, 40 * xi, 160001)
    psi = psi_flat(y, xi)
    H = heav(y)
    m1 = trap((psi - H) * y, y)
    m2 = trap((psi - H) * y ** 2, y)
    # linear chi_m(y) = a + b y: c_far - c_sharp = int (psi-H) chi_m = -b xi^2
    a, b = 0.2, 0.03
    dc = trap((psi - H) * (a + b * y), y)
    print('S11: int (psi-H) y dy = %.6f (-xi^2 = %.6f); int (psi-H) y^2 dy = %.1e ; offset for chi_m = a + b y: %.6e (-b xi^2 = %.6e)'
          % (m1, -xi ** 2, m2, dc, -b * xi ** 2))


def check_s12():
    out = []
    for dw in (1e-6, 1e-5):
        xi = 0.5
        yf = xi * math.log(2 * dw)  # psi(yf) = delta_w
        out.append('delta_w=%g: psi=delta_w at y=%.2f xi; |K| <= 2 psi_f + chi0 xi psi_f = %.2e (chi0 xi = 0.1)' % (dw, yf / xi, 2 * dw + 0.1 * dw))
    print('S12:', '; '.join(out))


def check_s13():
    s, Phi, dPhi, Kn, I0, mu2 = kernel_moments()
    W, xi = 0.7e-6, 0.5e-6
    rows = []
    for R in (5e-6, 20e-6):
        chi = 1 / R
        for th_deg in THETAS:
            th = math.radians(th_deg)
            ct = math.cos(th)
            dcos_asym = -0.5 * math.log(2) * mu2 * ct ** 2 * W ** 2 * chi / xi
            dcos_full = chi * ell_ex_full(W, xi, ct, Kn, s)
            dth = -dcos_full / math.sin(th)
            rows.append('R=%gum th=%d: dcos asym %.3e, kernel-avg %.3e, dtheta %.2f deg' %
                        (R * 1e6, th_deg, dcos_asym, dcos_full, math.degrees(dth)))
    print('S13:', '; '.join(rows))


def check_result():
    import json
    names = ['x', 'y', 'z', 't', 'Derivative']
    ans = json.load(open('scratch/answer_draft.json'))
    allowed = set(names) | {s['name'] for s in ans['symbols']}
    expr = ans['result_expr']
    toks = set(__import__('re').findall(r'[A-Za-z_][A-Za-z_0-9]*', expr))
    bad = sorted(toks - allowed)
    reserved = sorted(toks & {'Lambda', 'lambda', 'beta', 'gamma', 'zeta', 'pi', 'E', 'I', 'N', 'S', 'O', 'Q'})
    loc = {n: sp.Function(n) for n in ['pore_mask', 'psi', 'phi', 'phi_t', 'rho_v', 'T', 'rho_vs', 'tau_phi', 'lam_c', 'G_lim']}
    for n in ['x', 'y', 'z', 't', 'W', 'xi_g', 'delta_w', 'cos_theta', 'cos_theta_rec', 'chi_c', 'dchim_dy', 'K_pin', 'mu_2']:
        loc[n] = sp.Symbol(n)
    loc['Derivative'] = sp.Derivative
    tup = sp.sympify(expr, locals=loc)
    # grain-free limit: psi = 1 everywhere -> wetting term zero; compare with S043 R_2
    s43 = json.load(open('inputs/S043_answer.json'))['result_expr']
    t43 = sp.sympify(s43, locals=loc)
    X, Y, Z, Tt = sp.symbols('x y z t')
    diff = sp.expand((tup[0] - t43[2]).subs(loc['psi'](X, Y, Z, Tt), 1).doit())
    print('RESULT: len', len(tup), '; unknown names', bad, '; reserved', reserved,
          '; R_2(new) - R_2(S043) at psi=1:', diff)
    d2 = (tup[0] - t43[2])
    print('RESULT: R_2(new) - R_2(S043) =', d2)


if __name__ == '__main__':
    import time
    for f in [check_s1, check_s2, check_s3, check_s4, check_s5, check_s6, check_s7, check_s8, check_s9,
              check_s10, check_s11, check_s12, check_s13]:
        t0 = time.time(); f(); print('   [%s %.2f s]' % (f.__name__, time.time() - t0))
    import os
    if os.path.exists('scratch/answer_draft.json'):
        t0 = time.time(); check_result(); print('   [check_result %.2f s]' % (time.time() - t0))
