"""Checks for the S198 derivation (grain-side phi without one-time initialization)."""
import numpy as np
import sympy as sp
from scipy.interpolate import BSpline
import sim1d as M
import sim1d_c as C

DA, DW, EPSD = 1e-5, 1e-6, 2.5e-4
MB = 1000


# ---------------------------------------------------------------- S2 identity
def check_s2():
    P, c, phip, gx, gy, gz, W, da = sp.symbols('P c phi_p g_x g_y g_z W delta_a', real=True)
    S = P  # S_g = P_m inside the band (0 <= P_m <= 1)
    g = sp.Matrix([gx, gy, gz])
    phi_h = phip * P + c * (1 - P)          # partition of unity, uniform controls per class
    grad_phi = (phip - c) * g               # gradient of phi_h
    Ng = (g.T * g)[0] + da ** 2 / W ** 2
    phi_w = phi_h + (1 - S) * (g.T * grad_phi)[0] / Ng
    p = (g.T * g)[0] / Ng
    target = phip + (c - phip) * (1 - S) * (1 - p)
    print('phi_w - [phi_p + (c - phi_p)(1 - S_g)(1 - p)] =', sp.simplify(phi_w - target))
    print('d phi_w / d c =', sp.factor(sp.simplify(sp.diff(phi_w, c))))


# ---------------------------------------------------------------- S3 away from grains
def check_s3():
    phi, gpx, gpy, gpz, mb, dw = sp.symbols('phi gp_x gp_y gp_z m_b delta_w')
    S = 1
    Ng = gpx ** 2 + gpy ** 2 + gpz ** 2 + sp.Symbol('a') ** 2
    phi_w = phi + (1 - S) * (gpx * gpx + gpy * gpy + gpz * gpz) / Ng
    w = dw + (1 - dw) * sp.Integer(S) ** mb
    print('pore (S_g = 1): phi_w - phi =', sp.simplify(phi_w - phi), '; w_wt - 1 =', sp.simplify(w - 1))


# ---------------------------------------------------------------- S4 storage derivative
def check_s4():
    t = sp.Symbol('t')
    S, rho_i, dA, eps_c, Ng, gx = sp.symbols('S_g rho_i delta_a epsilon_c N_g g_x', positive=True)
    phi = sp.Function('phi')(t); phix = sp.Function('phi_x')(t); rv = sp.Function('rho_v')(t)
    phi_w = phi + (1 - S) * gx * phix / Ng            # 1D component suffices
    a_s = dA + (1 - dA) * (1 - phi_w)                 # g_c = 1 - phi_w on [0, 1 + delta_a/4]
    A_v = S * a_s + eps_c * (1 - S)
    m_t = rho_i * S * phi_w + rv * A_v
    phi_w_t = sp.diff(phi, t) + (1 - S) * gx * sp.diff(phix, t) / Ng
    dm = (rho_i - (1 - dA) * rv) * S * phi_w_t + A_v * sp.diff(rv, t)
    print('d m_t/dt - [(rho_i - (1-delta_a) rho_v) S_g d_t phi_w + A_v d_t rho_v] =', sp.simplify(sp.diff(m_t, t) - dm))


# ---------------------------------------------------------------- S5 band error, oblique walls
def _bspl2d(n=24, alpha=0.0, d=0.0, ns=8):
    p = 2
    xs = np.arange(n + 1, dtype=float)
    tk = np.r_[[0.0] * p, xs, [float(n)] * p]
    nb = len(tk) - p - 1
    grev = np.array([tk[k + 1:k + p + 1].mean() for k in range(nb)])
    u = (np.arange(n * ns) + 0.5) / ns
    B = np.zeros((nb, len(u))); dB = np.zeros((nb, len(u)))
    for k in range(nb):
        cc = np.zeros(nb); cc[k] = 1
        s = BSpline(tk, cc, p); B[k] = s(u); dB[k] = s.derivative()(u)
    GX, GY = np.meshgrid(grev, grev, indexing='ij')
    ctr = n / 2
    ctrl = ((GX - ctr) * np.cos(alpha) + (GY - ctr) * np.sin(alpha) > d).astype(float)
    P = B.T @ ctrl @ B
    Px = dB.T @ ctrl @ B
    Py = B.T @ ctrl @ dB
    UX, UY = np.meshgrid(u, u, indexing='ij')
    return P, Px, Py, UX, UY, 1.0 / ns ** 2, ctr


def check_s5():
    W = 1.0
    out = []
    for deg in [0, 10, 22.5, 30, 45]:
        a = np.radians(deg)
        P, Px, Py, UX, UY, dA_, ctr = _bspl2d(alpha=a, d=0.37)
        S = np.clip(P, 0, 1)
        g2 = Px ** 2 + Py ** 2
        p = g2 / (g2 + DA ** 2 / W ** 2)
        # restrict to a central strip along the wall (away from the domain edges)
        tang = -(UX - ctr) * np.sin(a) + (UY - ctr) * np.cos(a)
        mask = np.abs(tang) < 6.0
        L = 12.0
        s180 = np.sum((S * (1 - S))[mask]) * dA_ / L                # S180 band change per unit wall length (c = 0 -> 1)
        new = np.sum((S * (1 - S) * (1 - p))[mask]) * dA_ / L       # new: change of S_g phi_w per unit length
        newmax = np.max((S * (1 - S) * (1 - p))[mask])
        out.append((deg, s180, new, newmax))
    for deg, s180, new, newmax in out:
        print('wall angle %5.1f deg: S180 band change int S(1-S) dA / L = %.4f h ; new int S(1-S)(1-p) dA / L = %.2e h ; max local %.2e' % (deg, s180, new, newmax))


# ---------------------------------------------------------------- S7 transient from from_contract (c = 0)
def check_s7():
    G = M.build()
    pore = G['pore']
    for th in [20, 90, 160]:
        cth = np.cos(np.radians(th))
        for m, lab in [(1, 'S180 w=S_g'), (MB, 'new w=S_g^1000')]:
            out, cmin, cmax, c = C.run(G, m, cth, pore.copy(), dt=0.02, T=10.0)
            key = False if m == 1 else True
            o = out[key]
            print('theta %3d %-15s counted with %-5s: max band gas %.2e, max over-fill %.2e, max |water change| %.2e h, final %.2e h; controls in [%.5f, %.5f]'
                  % (th, lab, 'phi_w' if key else 'phi', o['gas'], o['over'], o['dwat'], o['final'], cmin, cmax))


# ---------------------------------------------------------------- S8 m_b scaling (bound)
def check_s8():
    G = M.build()
    pore = G['pore']
    cth = np.cos(np.radians(160))
    for dt in [0.005, 0.02]:
        for m in [100, 300, 1000, 3000]:
            out, cmin, cmax, c = C.run(G, m, cth, pore.copy(), dt=dt, T=2.0)
            print('theta 160 dt %.3f m_b %5d: max band gas (phi_w) %.2e, controls max %.6f' % (dt, m, out[True]['gas'], cmax))


# ---------------------------------------------------------------- S9 stability of the no-gas state
def check_s9():
    G = M.build()
    N, dN, Wq = G['N'], G['dN'], G['Wq']
    S = np.clip(G['Pm'], 0, 1)
    res = {}
    for th in [20, 60, 90, 120, 140, 160]:
        cth = np.cos(np.radians(th))
        row = []
        for m in [1, MB]:
            M.residual = C.make_res(m)
            ones = np.ones(G['nb'])
            # steady operator Jacobian: residual with phi_t = 0 (cold = c, dt large)
            r0, A = M.jac(G, ones, ones, 1e30, 1.0, cth, False)
            w = DW + (1 - DW) * S ** m
            Mass = N @ (Wq[:, None] * w[:, None] * N.T)
            ev = np.linalg.eigvals(np.linalg.solve(Mass, A))
            row.append((np.min(ev.real), np.min(np.linalg.eigvalsh(0.5 * (A + A.T)))))
            # mirror state phi = 0
        res[th] = row
    for th, row in res.items():
        print('theta %3d: lowest decay rate (1/tau): w=S_g %.4f, w=S_g^1000 %.4f ; min eig of steady operator %.3e' % (th, row[0][0], row[1][0], row[1][1]))
    # gas-on-wall mirror state
    for th in [20, 160]:
        cth = np.cos(np.radians(th))
        M.residual = C.make_res(MB)
        z = np.zeros(G['nb'])
        r0, A = M.jac(G, z, z, 1e30, 1.0, cth, False)
        print('gas-on-wall theta %3d: min eig of steady operator %.3e, |residual| %.1e' % (th, np.min(np.linalg.eigvalsh(0.5 * (A + A.T))), np.max(np.abs(r0))))


# ---------------------------------------------------------------- S10 moving front: ice reaches the wall / leaves it
def _res_tilt(m, lu):
    def residual(G, c, cold, dt, kappa, cth, use_w=False):
        N, dN, Wq, g = G['N'], G['dN'], G['Wq'], G['g']
        S, phi, dphi, phiw, K = M.fields(G, c, kappa, False)
        phit = ((c - cold) @ N) / dt
        w = DW + (1 - DW) * S ** m
        fdw = 2 * phi * (1 - phi) * (1 - 2 * phi)
        gtl = 30 * phi ** 2 * (1 - phi) ** 2
        Fwet = np.sqrt(2) * cth * phi * (1 - phi) * np.sqrt(g ** 2 + S ** 2 * DA ** 2)
        return N @ (Wq * (w * phit + S * fdw - S * lu * gtl - Fwet)) + dN @ (Wq * K * dphi)
    return residual


def check_s10():
    G = M.build()
    grev = G['grev']; pore = G['pore']
    S = np.clip(G['Pm'], 0, 1)
    for th in [20, 90, 160]:
        cth = np.cos(np.radians(th))
        for case in ['advance', 'recede']:
            if case == 'advance':
                c = ((grev > 4.0)).astype(float); lu = 0.3     # gas in (0, 4), grain controls 0
            else:
                c = ((grev < 4.0)).astype(float); lu = -0.3    # ice layer on wall, grain controls 1 (extended)
            for m in [1, MB]:
                M.residual = _res_tilt(m, lu)
                cc = c.copy()
                for i in range(400):
                    cc = M.step(G, cc, 0.1, 1.0, cth, False)
                Sx, phi, dphi, phiw, K = M.fields(G, cc, 1.0, True)
                band = (S > 1e-9) & (S < 1 - 1e-9)
                if case == 'advance':
                    q = np.max((S * (1 - phiw))[band]); lab = 'gas left at wall'
                else:
                    q = np.max((S * phiw)[band]); lab = 'ice left on grain'
                print('theta %3d %-7s m_b %4d: %s (max S_g|.|) %.2e ; controls [%.4f, %.4f]' % (th, case, m, lab, q, cc.min(), cc.max()))


# ---------------------------------------------------------------- S11 phi_w at a contact line (normal slice estimate)
def check_s11():
    G = M.build()
    N, dN, Wq, g, grev, pore = G['N'], G['dN'], G['Wq'], G['g'], G['grev'], G['pore']
    S = np.clip(G['Pm'], 0, 1)
    pp = g ** 2 / (g ** 2 + DA ** 2)
    Kg = (1 - S) * (pp + EPSD * (1 - pp))
    A = dN @ (Wq[:, None] * Kg[:, None] * dN.T)
    gi = np.where(pore == 0)[0]; pi = np.where(pore == 1)[0]
    worst = 0.0; worst_rel = 0.0
    for th in range(20, 161, 10):
        sl = abs(np.cos(np.radians(th)))
        for t0 in np.linspace(-4, 4, 81):
            c = np.zeros(G['nb'])
            xi = grev * sl + t0
            c[pi] = 0.5 * (1 + np.tanh(xi[pi] / np.sqrt(2)))
            # grain controls: steady grain extension with pore controls held (S174 S13 operator)
            Agg = A[np.ix_(gi, gi)]; Agp = A[np.ix_(gi, pi)]
            c[gi] = np.linalg.solve(Agg, -Agp @ c[pi])
            phi = c @ N; dphi = c @ dN
            phiw = phi + (1 - S) * g * dphi / (g ** 2 + DA ** 2)
            over = S * np.maximum(np.maximum(phiw - 1, -phiw), 0)
            worst = max(worst, over.max())
            worst_rel = max(worst_rel, np.max(S * np.abs(phiw - phi)))
    print('contact-line normal slices, theta 20..160: max S_g * dist(phi_w, [0,1]) = %.3e ; max S_g |phi_w - phi| = %.3e' % (worst, worst_rel))


# ---------------------------------------------------------------- S15 output versus stored
def check_s15():
    S, pw, rv, rho_i, dA, eps_c, Ls, Cv, dT = sp.symbols('S_g phi_w rho_v rho_i delta_a epsilon_c L_sub C_v dT')
    a_s = dA + (1 - dA) * (1 - pw)
    A_v = S * a_s + eps_c * (1 - S)
    m_t = rho_i * S * pw + rv * A_v
    I_c = S * pw            # clip inactive for phi_w in [0, 1]
    G_c = S - I_c
    m_out = rho_i * I_c + rv * G_c
    e_t = Cv * dT + Ls * rv * A_v
    e_out = Cv * dT + Ls * rv * G_c
    print('m_t - m_out =', sp.factor(sp.expand(m_t - m_out)), '; e_t - e_out =', sp.factor(sp.expand(e_t - e_out)))


# ---------------------------------------------------------------- S12 units
def check_s12():
    import pint
    u = pint.UnitRegistry()
    W = 1.5e-7 * u.m; gP = 1 / (1.5e-7 * u.m); gphi = 1 / (1.5e-7 * u.m)
    Ng = gP ** 2 + (1e-5) ** 2 / W ** 2
    term = (1 - 0.5) * gP * gphi / Ng
    print('[(1-S_g) grad P_m . grad phi / N_g] =', term.to_base_units().units, '; [phi] = dimensionless')
    rho_i = 919 * u.kg / u.m ** 3; rv = 1e-3 * u.kg / u.m ** 3; s = u.s
    t1 = rho_i * 0.5 * (gP * (gphi / s) / Ng)
    t2 = rv * 0.5 / s
    print('[rho_i S_g d_t phi_w] =', t1.to_base_units().units, '; [A_v d_t rho_v] =', t2.to_base_units().units)
    L = 2.83e6 * u.J / u.kg
    print('[L_sub rho_i S_g d_t phi_w]', (L * t1).to('W/m**3').units, '; w_wt, S_g^m_b dimensionless')


if __name__ == '__main__':
    import sys
    for name in sys.argv[1:] or ['check_s2', 'check_s3', 'check_s4', 'check_s5', 'check_s12']:
        print('==', name); globals()[name]()
