"""Checks for S199. Self-contained: standard library, numpy, scipy, sympy only.
Every check_* function rebuilds what it needs and can be run on its own:
    python scratch/check.py            (all)
    python scratch/check.py check_s4   (one)
"""
import sys
import numpy as np
import sympy as sp
from scipy.interpolate import BSpline

DELTA_A = 1e-5
DELTA_W = 1e-6
EPS_D = 2.5e-4
EPS_C = 1e-4


# ---------------------------------------------------------------- helpers
def _sym_common():
    """Symbols shared by the symbolic checks."""
    t = sp.Symbol('t')
    S, da, ec = sp.symbols('S_g delta_a eps_c', positive=True)
    rho_i, c_i, C_g, c_r, rho_r, L, T0 = sp.symbols(
        'rho_i c_i C_g c_r rho_r L_sub T_0', positive=True)
    psi = sp.Function('psi')(t)
    rv = sp.Function('rho_v')(t)
    T = sp.Function('T_K')(t)
    return t, S, da, ec, rho_i, c_i, C_g, c_r, rho_r, L, T0, psi, rv, T


def _Gs_branch(psi, S, da, branch):
    """Gas share G_s(psi, S_g) on each branch of its C1 bend (v = psi - S_g - da/4)."""
    v = psi - S - da / 4
    if branch == 'linear':      # v <= 0
        return S - psi
    if branch == 'bend':        # 0 <= v <= da/2
        return S - psi + v**2 / da
    if branch == 'beyond':      # v >= da/2
        return S - psi + (da / 2)**2 / da + (v - da / 2)
    raise ValueError(branch)


def _dGs_branch(psi, S, da, branch):
    v = psi - S - da / 4
    return {'linear': -1, 'bend': -1 + v / (da / 2), 'beyond': 0}[branch]


def _Gs_num(psi, S, da=DELTA_A):
    v = psi - S - da / 4
    return S - psi + np.minimum(np.maximum(v, 0), da / 2)**2 / da + np.maximum(v - da / 2, 0)


def _basis1d(n_el, k=2):
    """Open uniform knot vector on [0, n_el] (h = 1); returns knots and control count."""
    t = np.concatenate([np.zeros(k), np.arange(n_el + 1.0), np.full(k, float(n_el))])
    return t, n_el + k


def _eval1d(t, n, x, k=2):
    """Values and first derivatives of all n B-spline basis functions at points x."""
    B = BSpline(t, np.eye(n), k, extrapolate=False)
    V = np.nan_to_num(B(x))
    D = np.nan_to_num(B.derivative()(x))
    return V, D


def _gauss_points(n_el, ng=3):
    g, w = np.polynomial.legendre.leggauss(ng)
    xs, ws = [], []
    for e in range(n_el):
        xs.append(e + 0.5 * (g + 1)); ws.append(0.5 * w)
    return np.concatenate(xs), np.concatenate(ws)


def _phi_w(phi, dphi, S, gx, W=1.0, da=DELTA_A):
    """Pore-side value phi_w = phi + (1 - S_g)(grad P . grad phi)/N_g (1D or arrays of dot products)."""
    Ng = gx**2 + da**2 / W**2
    return phi + (1 - S) * gx * dphi / Ng


def _sim1d(theta_deg, n_el=24, jw=12, dt=0.05, t_end=30.0, phi_grain=0.0, W=1.0):
    """1D Galerkin quadratic-IGA solution of the S180 phi equation across a flat wall,
    in units h = W = 1, tau_phi = 1, U_s = 0 (so G_lim = 0), backward Euler, Newton
    with a finite-difference Jacobian. Pore controls j < jw hold ice (phi = 1) and
    the grain controls start at phi_grain (0 = the local from_contract fill).
    Returns times, int S_g phi_w dx, int S_g phi dx, min/max phi_w over time, final controls."""
    t, n = _basis1d(n_el)
    xq, wq = _gauss_points(n_el)
    N, dN = _eval1d(t, n, xq)
    Pc = np.array([1.0 if j < jw else 0.0 for j in range(n)])
    P = N @ Pc; g = dN @ Pc
    S = np.clip(P, 0, 1)
    w = DELTA_W + (1 - DELTA_W) * S
    p = g**2 / (g**2 + DELTA_A**2 / W**2)
    K = W**2 * S + W**2 * (1 - S) * (p + EPS_D * (1 - p))
    ct = np.cos(np.radians(theta_deg))
    wetfac = np.sqrt(2) * W * ct * np.sqrt(g**2 + S**2 * DELTA_A**2 / W**2)

    def resid(c, c_old):
        ph = N @ c; dph = dN @ c; ph_o = N @ c_old
        loc = w * (ph - ph_o) / dt + S * 2 * ph * (1 - ph) * (1 - 2 * ph) - wetfac * ph * (1 - ph)
        return N.T @ (wq * loc) + dN.T @ (wq * K * dph)

    c = np.where(Pc > 0.5, 1.0, phi_grain)
    def integrals(c):
        ph = N @ c; dph = dN @ c
        pw = _phi_w(ph, dph, S, g, W)
        band = (S > 1e-12) & (S < 1 - 1e-12)
        return np.sum(wq * S * pw), np.sum(wq * S * ph), pw[band].min(), pw[band].max()
    times, Iw, Is, mn, mx = [0.0], [], [], [], []
    a, b, c1, d1 = integrals(c); Iw.append(a); Is.append(b); mn.append(c1); mx.append(d1)
    nsteps = int(round(t_end / dt))
    for k in range(nsteps):
        c_old = c.copy()
        for it in range(30):
            r = resid(c, c_old)
            J = np.empty((n, n)); eps = 1e-7
            for j in range(n):
                cp = c.copy(); cp[j] += eps
                J[:, j] = (resid(cp, c_old) - r) / eps
            dc = np.linalg.solve(J, -r)
            c = c + dc
            if np.max(np.abs(dc)) < 1e-12:
                break
        a, b, c1, d1 = integrals(c)
        times.append((k + 1) * dt); Iw.append(a); Is.append(b); mn.append(c1); mx.append(d1)
    return np.array(times), np.array(Iw), np.array(Is), np.array(mn), np.array(mx), c


def _basis2d(n_el):
    t, n = _basis1d(n_el)
    xq, wq = _gauss_points(n_el)
    N, dN = _eval1d(t, n, xq)
    return t, n, xq, wq, N, dN


def _grev(n_el):
    t, n = _basis1d(n_el)
    return np.array([(t[j + 1] + t[j + 2]) / 2 for j in range(n)])


def _field2d(N, dN, C):
    """Value and gradient at the tensor Gauss grid of the field with control array C (n x n)."""
    v = N @ C @ N.T
    vx = dN @ C @ N.T
    vy = N @ C @ dN.T
    return v, vx, vy


def _wall2d(n_el, alpha_deg, ice_tangent=None):
    """Pore-mask and ice control arrays for a straight wall through the centre at angle alpha
    (wall normal (cos a, sin a), pore where the Greville signed distance is < 0). With
    ice_tangent = s0 the pore holds ice only where the tangential coordinate is < s0
    (a contact line); otherwise the pore holds ice everywhere."""
    gv = _grev(n_el); X, Y = np.meshgrid(gv, gv, indexing='ij')
    a = np.radians(alpha_deg); c0 = n_el / 2
    d = (X - c0) * np.cos(a) + (Y - c0) * np.sin(a)
    s = -(X - c0) * np.sin(a) + (Y - c0) * np.cos(a)
    Pc = (d < 0).astype(float)
    if ice_tangent is None:
        Ic = Pc.copy()
    else:
        Ic = Pc * (s < ice_tangent)
    return Pc, Ic


def _init_solve2d(n_el, Pc, phi_pore, W=1.0):
    """S174 S13 initialization: pore controls held, grain controls solve
    sum_k int grad N_j . K_g grad N_k phi_k dA = 0 with K_g = W^2 (1-S)[P + eps_d (I - P)]."""
    t, n, xq, wq, N, dN = _basis2d(n_el)
    P, Px, Py = _field2d(N, dN, Pc)
    S = np.clip(P, 0, 1)
    Ng = Px**2 + Py**2 + DELTA_A**2 / W**2
    fac = W**2 * (1 - S)
    Kxx = fac * (Px * Px / Ng + EPS_D * (1 - Px * Px / Ng))
    Kxy = fac * (Px * Py / Ng * (1 - EPS_D))
    Kyy = fac * (Py * Py / Ng + EPS_D * (1 - Py * Py / Ng))
    W2 = np.outer(wq, wq)
    # global basis gradients as (nq, nq, n*n) is too big for large grids; assemble by Kronecker
    nb = n * n
    Gx = np.einsum('ai,bj->abij', dN, N).reshape(len(xq), len(xq), nb)
    Gy = np.einsum('ai,bj->abij', N, dN).reshape(len(xq), len(xq), nb)
    A = (np.einsum('ab,abi,abj->ij', W2 * Kxx, Gx, Gx) + np.einsum('ab,abi,abj->ij', W2 * Kxy, Gx, Gy)
         + np.einsum('ab,abi,abj->ij', W2 * Kxy, Gy, Gx) + np.einsum('ab,abi,abj->ij', W2 * Kyy, Gy, Gy))
    grain = (Pc.ravel() < 0.5); pore = ~grain
    phi = np.zeros(nb); phi[pore] = phi_pore.ravel()[pore]
    rhs = -A[np.ix_(grain, pore)] @ phi[pore]
    phi[grain] = np.linalg.solve(A[np.ix_(grain, grain)], rhs)
    return phi.reshape(n, n), A, grain


# ---------------------------------------------------------------- checks
def check_s1():
    """S1: the S180 water storage written with phi needs only phi_t and rho_v_t, but the
    S198 storage rho_i S_g phi_w needs grad(phi_t). Symbolic time derivative in 1D."""
    x, t = sp.symbols('x t')
    phi = sp.Function('phi')(x, t); P = sp.Function('P_m')(x)
    da, W = sp.symbols('delta_a W', positive=True)
    S = P
    Ng = sp.diff(P, x)**2 + da**2 / W**2
    phi_w = phi + (1 - S) * sp.diff(P, x) * sp.diff(phi, x) / Ng
    dt_store = sp.diff(S * phi_w, t)
    has_grad_phit = dt_store.has(sp.Derivative(phi, x, t)) or dt_store.has(sp.Derivative(phi, t, x))
    dt_s180 = sp.diff(S * phi, t)
    print('d/dt(S_g phi_w) contains d2 phi/dx dt:', has_grad_phit,
          '; d/dt(S_g phi) contains it:', dt_s180.has(sp.Derivative(phi, x, t)))


def check_s3():
    """S3: phi_w at the fill-0 state (phi_h = P_m), at uniform partial extension
    phi_h = 1 - d (1 - P_m), and at the extended state phi = 1."""
    x = sp.Symbol('x'); d, da, W = sp.symbols('d delta_a W', positive=True)
    P = sp.Function('P_m')(x)
    S = P; g = sp.diff(P, x); Ng = g**2 + da**2 / W**2
    for name, ph in [('fill-0', P), ('uniform d', 1 - d * (1 - P)), ('extended', sp.Integer(1))]:
        pw = ph + (1 - S) * g * sp.diff(ph, x) / Ng
        target = 1 - d * (1 - S) * (da**2 / W**2) / Ng if name == 'uniform d' else (
            1 - (1 - S) * (da**2 / W**2) / Ng if name == 'fill-0' else 1)
        print(name, ': phi_w - expected =', sp.simplify(pw - target))
    # size of the regularization deficit S(1-S)(da/W)^2/N_g across a 1D quadratic wall
    t, n = _basis1d(8); xq = np.linspace(0, 8, 160001)
    N, dN = _eval1d(t, n, xq)
    Pc = np.array([1.0 if j < 5 else 0.0 for j in range(n)])
    Pv = N @ Pc; gv = dN @ Pc
    defic = Pv * (1 - Pv) * DELTA_A**2 / (gv**2 + DELTA_A**2)
    print('1D wall, W = h: max S(1-S)(da/W)^2/N_g = %.3e ; integral = %.3e h' % (defic.max(), np.trapezoid(defic, xq)))


def check_s4():
    """S4: the gas share G_s(psi, S_g) is C1, equals S_g - psi for psi <= S_g + da/4, never
    falls below -da/2, and at S_g = 1 equals the S180 g_c(phi) with phi = psi."""
    da = DELTA_A
    S = np.linspace(0, 1, 101)[:, None]; psi = np.linspace(-0.5, 1.5, 4001)[None, :]
    G = _Gs_num(psi, S)
    lin = psi <= S + da / 4
    print('max |G_s - (S_g - psi)| on psi <= S_g + da/4: %.1e' % np.max(np.abs(np.where(lin, G - (S - psi), 0))))
    print('min G_s over S_g in [0,1], psi in [-0.5,1.5]: %.6e (-da/2 = %.1e)' % (G.min(), -da / 2))
    phi = np.linspace(-0.2, 1.2, 2001)
    vc = phi - 1 - da / 4
    gc180 = 1 - phi + np.minimum(np.maximum(vc, 0), da / 2)**2 / da + np.maximum(vc - da / 2, 0)
    print('max |G_s(psi=phi, S_g=1) - g_c^S180(phi)|: %.1e' % np.max(np.abs(_Gs_num(phi, 1.0) - gc180)))
    # C1: one-sided slopes at the two bend ends
    psb, Sb = 1.0, 1.0
    for v0 in (0.0, da / 2):
        p0 = Sb + da / 4 + v0; e = da * 1e-6
        l = (_Gs_num(p0, Sb) - _Gs_num(p0 - e, Sb)) / e; r = (_Gs_num(p0 + e, Sb) - _Gs_num(p0, Sb)) / e
        print('slope jump at v = %.1e: %.2e' % (v0, abs(r - l)))
    # A_v floor
    Av = S * da + (1 - da) * G + EPS_C * (1 - S)
    print('min A_v = S_g da + (1-da) G_s + eps_c (1-S_g): %.4e (linear floor at S_g=0: %.4e, at S_g=1: %.4e)'
          % (Av.min(), EPS_C - (1 - da) * da / 2, da - (1 - da) * da / 2))


def check_s5():
    """S5, S6: F0 of water and energy are the exact time derivatives of m_t and e_t on every
    branch of G_s, and contain only psi_t, rho_v_t, T_K_t (no gradient of a time derivative)."""
    t, S, da, ec, rho_i, c_i, C_g, c_r, rho_r, L, T0, psi, rv, T = _sym_common()
    out = {}
    for br in ('linear', 'bend', 'beyond'):
        G = _Gs_branch(psi, S, da, br); dG = _dGs_branch(psi, S, da, br)
        Av = S * da + (1 - da) * G + ec * (1 - S)
        m = rho_i * psi + rv * Av
        Cv = c_i * rho_i * psi + C_g * (S - psi) + c_r * rho_r * (1 - S)
        e = Cv * (T - T0) + L * rv * Av
        dm = (rho_i + (1 - da) * rv * dG) * sp.diff(psi, t) + Av * sp.diff(rv, t)
        de = (Cv * sp.diff(T, t) + (T - T0) * (c_i * rho_i - C_g) * sp.diff(psi, t)
              + L * (Av * sp.diff(rv, t) + (1 - da) * rv * dG * sp.diff(psi, t)))
        out[br] = (sp.simplify(sp.diff(m, t) - dm), sp.simplify(sp.diff(e, t) - de))
    print('d m_t/dt - dm_dt, d e_t/dt - de_dt per branch:', out)
    derivs = sorted({str(d) for d in (dm + de).atoms(sp.Derivative)})
    print('time derivatives appearing in dm_dt, de_dt:', derivs)


def check_s7():
    """S7: closed sample, conservation form: d/dt int m_t = -int div(flux) = -boundary flux = 0.
    Tested on a periodic 1D grid with an arbitrary smooth flux: the discrete divergence sums to 0,
    and symbolically the divergence theorem in 1D with zero end flux."""
    x, a, b = sp.symbols('x a b')
    Fx = sp.Function('F')(x)
    total = sp.integrate(sp.diff(Fx, x), (x, a, b))
    print('int_a^b dF/dx dx =', total, '-> 0 when F(a) = F(b) = 0')
    rng = np.random.default_rng(0)
    F = rng.normal(size=200); div = (np.roll(F, -1) - F)
    print('periodic sum of discrete divergence: %.1e' % div.sum())


def check_s8():
    """S8: away from grains (S_g = 1, grad P_m = 0) the psi equation gives psi = phi and every
    storage and property expression equals S180 term by term."""
    t, S, da, ec, rho_i, c_i, C_g, c_r, rho_r, L, T0, psi, rv, T = _sym_common()
    phi = sp.Function('phi')(t)
    k_i, k_a, k_r = sp.symbols('k_i k_a k_r', positive=True)
    gx, gy, gz, px, py, pz, W = sp.symbols('g_x g_y g_z p_x p_y p_z W', real=True)
    Ng = gx**2 + gy**2 + gz**2 + da**2 / W**2
    phi_w = phi + (1 - S) * (gx * px + gy * py + gz * pz) / Ng
    R_psi = psi - S * phi_w
    sub = {S: 1, gx: 0, gy: 0, gz: 0}
    print('R_psi at S_g=1, grad P_m=0:', sp.simplify(R_psi.subs(sub)), '(so psi = phi)')
    v = psi - S - da / 4
    Gs = S - psi + sp.Min(sp.Max(v, 0), da / 2)**2 / da + sp.Max(v - da / 2, 0)
    dGs = -1 + sp.Min(sp.Max(v, 0), da / 2) / (da / 2)
    Av = S * da + (1 - da) * Gs + ec * (1 - S)
    Cv = c_i * rho_i * psi + C_g * (S - psi) + c_r * rho_r * (1 - S)
    kv = k_i * psi + k_a * (S - psi) + k_r * (1 - S)
    dm = (rho_i + (1 - da) * rv * dGs) * sp.diff(psi, t) + Av * sp.diff(rv, t)
    de = (Cv * sp.diff(T, t) + (T - T0) * (c_i * rho_i - C_g) * sp.diff(psi, t)
          + L * (Av * sp.diff(rv, t) + (1 - da) * rv * dGs * sp.diff(psi, t)))
    # S180 forms with S_g symbol, then S_g = 1
    vc = phi - 1 - da / 4
    gc = 1 - phi + sp.Min(sp.Max(vc, 0), da / 2)**2 / da + sp.Max(vc - da / 2, 0)
    dgc = -1 + sp.Min(sp.Max(vc, 0), da / 2) / (da / 2)
    a_s = da + (1 - da) * gc
    Av180 = S * a_s + ec * (1 - S)
    Cv180 = c_i * rho_i * S * phi + C_g * S * (1 - phi) + c_r * rho_r * (1 - S)
    kv180 = k_i * S * phi + k_a * S * (1 - phi) + k_r * (1 - S)
    dm180 = (rho_i + (1 - da) * rv * dgc) * S * sp.diff(phi, t) + Av180 * sp.diff(rv, t)
    de180 = (Cv180 * sp.diff(T, t) + (T - T0) * (c_i * rho_i - C_g) * S * sp.diff(phi, t)
             + L * (Av180 * sp.diff(rv, t) + (1 - da) * rv * dgc * S * sp.diff(phi, t)))
    rep = {psi: phi}
    diffs = []
    for new, old in [(Av, Av180), (Cv, Cv180), (kv, kv180), (dm, dm180), (de, de180)]:
        nn = new.subs(sub).subs(sp.Derivative(psi, t), sp.Derivative(phi, t)).subs(rep)
        diffs.append(sp.simplify(sp.expand(nn - old.subs(sub))))
    print('new - S180 at S_g=1, psi=phi for A_v, C_v, k_v, dm_dt, de_dt:', diffs)
    # and in the wall band when phi is extended (grad phi . grad P_m = 0): psi = S_g phi, so same as S180
    sub2 = {px: 0, py: 0, pz: 0}
    print('R_psi with grad phi = 0 (extended):', sp.simplify(R_psi.subs(sub2)))


def check_s10():
    """S10: 1D wall, uniform ice cover. The S180 one-time initialization from fill 0 gives grain
    controls exactly 1, so psi = S_g phi_w = S_g = I_h with no change; S180's count S_g phi rose by 7h/30."""
    n_el, jw = 16, 8
    t, n = _basis1d(n_el); xq, wq = _gauss_points(n_el, 5)
    N, dN = _eval1d(t, n, xq)
    Pc = np.array([1.0 if j < jw else 0.0 for j in range(n)])
    P = N @ Pc; g = dN @ Pc; S = np.clip(P, 0, 1)
    p = g**2 / (g**2 + DELTA_A**2); Kg = (1 - S) * (p + EPS_D * (1 - p))
    A = dN.T @ (wq[:, None] * Kg[:, None] * dN)
    gr = Pc < 0.5
    c = Pc.copy()
    c[gr] = np.linalg.solve(A[np.ix_(gr, gr)], -A[np.ix_(gr, ~gr)] @ c[~gr])
    ph = N @ c; dph = dN @ c
    psi_after = S * _phi_w(ph, dph, S, g)
    I_h = N @ Pc  # contract ice controls = pore-mask controls under full ice
    ph0 = N @ Pc; psi_fill0 = S * _phi_w(ph0, dN @ Pc, S, g)
    print('init grain controls: max |phi_0 - 1| = %.1e' % np.max(np.abs(c[gr] - 1)))
    print('int (psi_after_init - I_h) dx = %.1e h ; int (S_g phi_w(fill0) - I_h) dx = %.2e h'
          % (np.sum(wq * (psi_after - I_h)), np.sum(wq * (psi_fill0 - I_h))))
    print('S180 count change int S_g (phi_0 - phi_fill0) dx = %.4f h (7/30 = %.4f)'
          % (np.sum(wq * S * (ph - ph0)), 7 / 30))


def check_s11():
    """S11: oblique walls (2D tensor quadratic splines, staircase pore-mask controls), uniform ice
    cover. The initialization solve returns phi_0 = 1 on every grain control (band change 0), the
    grain block is SPD, and the regularization deficit of phi_w at the fill-0 state stays tiny."""
    n_el = 14
    t, n, xq, wq, N, dN = _basis2d(n_el)
    W2 = np.outer(wq, wq)
    for alpha in (0.0, 10.0, 26.57, 45.0, 63.0):
        Pc, Ic = _wall2d(n_el, alpha)
        phi0, A, grain = _init_solve2d(n_el, Pc, Ic)
        ev = np.linalg.eigvalsh(A[np.ix_(grain, grain)])
        P, Px, Py = _field2d(N, dN, Pc); S = np.clip(P, 0, 1)
        Ng = Px**2 + Py**2 + DELTA_A**2
        ph, phx, phy = _field2d(N, dN, phi0)
        psi = S * (ph + (1 - S) * (Px * phx + Py * phy) / Ng)
        I_h = _field2d(N, dN, Ic)[0]
        f0, f0x, f0y = _field2d(N, dN, Pc)  # fill-0 phi = P_m under full ice
        psi_f0 = S * (f0 + (1 - S) * (Px * f0x + Py * f0y) / Ng)
        band = (S > 0.02) & (S < 0.98)
        print('alpha %5.2f deg: max|phi_0-1| on grain = %.1e ; min eig grain block = %.2e ; '
              'int (psi_after - I_h) = %.1e h^2 ; max (I_h - S_g phi_w(fill0)) = %.1e ; '
              'int = %.1e h^2 ; min |grad P_m| h in 0.02<S_g<0.98 = %.3f'
              % (alpha, np.max(np.abs(phi0.ravel()[grain] - 1)), ev.min(), np.sum(W2 * (psi - I_h)),
                 np.max(I_h - psi_f0), np.sum(W2 * (I_h - psi_f0)), np.sqrt(Px[band]**2 + Py[band]**2).min()))


def check_s12():
    """S12: contact line on the wall: the initialization extends a non-constant phi, so
    psi_0 = S_g phi_w(phi_0) differs from the converted I_h near the contact line. Measured per unit
    contact-line length, in units of h^2, for a flat and two oblique walls."""
    n_el = 14
    t, n, xq, wq, N, dN = _basis2d(n_el)
    W2 = np.outer(wq, wq)
    for alpha in (0.0, 26.57, 45.0):
        Pc, Ic = _wall2d(n_el, alpha, ice_tangent=0.0)
        phi_raw, A, grain = _init_solve2d(n_el, Pc, Ic)
        phi0 = np.clip(phi_raw, 0, 1)  # the S174 S13 clip
        P, Px, Py = _field2d(N, dN, Pc); S = np.clip(P, 0, 1)
        Ng = Px**2 + Py**2 + DELTA_A**2
        ph, phx, phy = _field2d(N, dN, phi0)
        psi = S * (ph + (1 - S) * (Px * phx + Py * phy) / Ng)
        psi_s = S * ph
        I_h = _field2d(N, dN, Ic)[0]
        print('alpha %5.2f: phi_0 before clip [%.3f, %.3f]; int (S_g phi_w - I_h) = %+.4f h^2 ; '
              'int |S_g phi_w - I_h| = %.4f h^2 ; max |S_g phi_w - I_h| = %.3f ; int (S_g phi - I_h) = %+.4f h^2 ; '
              'int |S_g phi - I_h| = %.4f h^2 ; min psi = %.4f ; max (psi - S_g) = %.4f'
              % (alpha, phi_raw.min(), phi_raw.max(), np.sum(W2 * (psi - I_h)), np.sum(W2 * np.abs(psi - I_h)),
                 np.max(np.abs(psi - I_h)), np.sum(W2 * (psi_s - I_h)), np.sum(W2 * np.abs(psi_s - I_h)),
                 psi.min(), (psi - S).max()))


def check_s13():
    """S13: without the initialization, the phi equation extends phi from the fill-0 state by
    itself; the counted ice int S_g phi_w then changes in time (1D, flat wall)."""
    for th in (20.0, 90.0, 160.0):
        times, Iw, Is, mn, mx, c = _sim1d(th, dt=0.05, t_end=20.0)
        print('theta %3.0f: max |int S phi_w - start| = %.3e h ; end change %.3e h ; '
              'S180 count end change %.4f h ; phi_w range in band [%.4f, %.4f] ; grain controls end [%.6f, %.6f]'
              % (th, np.max(np.abs(Iw - Iw[0])), Iw[-1] - Iw[0], Is[-1] - Is[0], mn.min(), mx.max(),
                 c[12:].min(), c[12:].max()))


def check_s14():
    """S14: vapor equivalent of a band change. Stored-ice change Delta (m of ice per m^2 of wall)
    must come from vapor: the vapor column of a pore of depth L_p at saturation is rho_vs L_p.
    Ratio for Delta = 1e-9 h at -80 C and 0 C."""
    kB, mw = 1.380649e-23, 2.9915e-26
    k = [-5865.0, 22.24, 0.01375, -3.403e-05, 2.697e-08, 0.6918]
    def rvs(T):
        P = np.exp(k[0] / T + k[1] + k[2] * T + k[3] * T**2 + k[4] * T**3 + k[5] * np.log(T))
        return mw * P / (kB * T)
    h, rho_i, Lp = 1.5e-7, 919.0, 48e-6
    for T in (193.15, 273.15):
        print('T = %.2f K: rho_vs = %.3e kg/m^3 ; ice column / vapor column for Delta = 1e-9 h: %.3e'
              % (T, rvs(T), rho_i * 1e-9 * h / (rvs(T) * Lp)))


def check_units():
    """Units of every term of the four equations, by exponent vectors over (m, kg, s, K)."""
    def u(m=0, kg=0, s=0, K=0):
        return np.array([m, kg, s, K], dtype=float)
    one = u(); m = u(1); kg = u(kg=1); s = u(s=1); K = u(K=1)
    q = dict(rho_i=kg - 3 * m, rho_v=kg - 3 * m, psi=one, phi=one, S_g=one, A_v=one, G_s=one,
             T_K=K, T_0=K, c_i=2 * m - 2 * s - K, C_g=kg - m - 2 * s - K, L_sub=2 * m - 2 * s,
             C_v=kg - m - 2 * s - K, k_v=kg + m - 3 * s - K, D_v=2 * m - s, W=m, tau=s,
             grad=-m, dt=-s, J=kg - 2 * m - s, N_g=-2 * m, eps=one, lam=one, U=one, f=one, Fw=one)
    def d(*names):
        return sum(q[nm] for nm in names)
    terms = {
        'psi eq': {'psi': d('psi'), 'S_g phi': d('S_g', 'phi'),
                   '(1-S_g) gradP.gradphi/N_g': d('grad', 'grad') - q['N_g']},
        'phi eq': {'w tau phi_t': d('tau', 'dt'), 'S_g f': d('f'), 'S_g lam g U': d('lam', 'U'),
                   'F_wet': d('Fw'), 'div(W^2 grad phi)': d('grad', 'W', 'W', 'grad')},
        'water': {'rho_i psi_t': d('rho_i', 'dt'), 'rho_v dG_s psi_t': d('rho_v', 'dt'),
                  'A_v rho_v_t': d('rho_v', 'dt'), 'div J': d('grad', 'J')},
        'energy': {'C_v T_t': d('C_v', 'T_K', 'dt'), '(T-T0)(c_i rho_i - C_g) psi_t': d('T_K', 'C_g', 'dt'),
                   'L rho_v_t': d('L_sub', 'rho_v', 'dt'), 'div(k grad T)': d('grad', 'k_v', 'grad', 'T_K'),
                   'div(L J)': d('grad', 'L_sub', 'J')},
    }
    for eq, tt in terms.items():
        vals = list(tt.values()); ok = all(np.allclose(v, vals[0]) for v in vals)
        print(eq, ': all terms', dict(zip(['m', 'kg', 's', 'K'], vals[0])), 'same:', ok)
    print('c_i rho_i vs C_g:', np.allclose(d('c_i', 'rho_i'), q['C_g']),
          '; J = D_v grad(rho_v T_K)/T_K has the units of J:', np.allclose(d('D_v', 'grad', 'rho_v'), q['J']),
          '; K_phi = W^2 grad phi in m:', np.allclose(d('W', 'W', 'grad'), m))


def check_result():
    """Parse the result tuple and list the names it uses."""
    import os
    build_result()
    path = os.path.join(os.path.dirname(__file__), 'result_expr.txt')
    txt = open(path).read().strip()
    expr = sp.Tuple(*sp.sympify(txt, locals={'gamma': sp.Symbol('gamma'), 'S': sp.Symbol('S')}))
    names = sorted({str(f.func) for f in expr.atoms(sp.Function) if not isinstance(f, sp.Derivative)
                    and f.func.__name__ not in ('Min', 'Max', 'sqrt', 'cos')} | {str(s) for s in expr.free_symbols})
    print('tuple length:', len(expr), '; names:', names)


def build_result():
    """Build the result tuple with SymPy and write it to scratch/result_expr.txt."""
    import os
    x, y, z, t = sp.symbols('x y z t')
    X = (x, y, z, t)
    phi = sp.Function('phi')(*X); psi = sp.Function('psi')(*X)
    rv = sp.Function('rho_v')(*X); T = sp.Function('T_K')(*X)
    Pm = sp.Function('pore_mask')(x, y, z)
    F = lambda nm, *a: sp.Function(nm)(*a)
    S = F('S_g', Pm)
    W, da, epsd, epsc, rho_i, L, k_i, k_a, k_r, c_i, C_g, c_r, rho_r, T0, cth = sp.symbols(
        'W delta_a epsilon_d eps_c rho_i L_sub k_i k_a k_r c_i C_g c_r rho_r T_0 cos_theta')
    co = (x, y, z)
    gP = [sp.Derivative(Pm, c) for c in co]; gphi = [sp.Derivative(phi, c) for c in co]
    Ng = sum(g**2 for g in gP) + da**2 / W**2
    gPgphi = sum(a * b for a, b in zip(gP, gphi))
    phi_w = phi + (1 - S) * gPgphi / Ng
    # phi equation (S180, unchanged)
    Kphi = [W**2 * (1 - S) * (gP[i] * gPgphi / Ng + epsd * (gphi[i] - gP[i] * gPgphi / Ng)) for i in range(3)]
    Fwet = sp.sqrt(2) * W * cth * phi * (1 - phi) * sp.sqrt(sum(g**2 for g in gP) + S**2 * da**2 / W**2)
    phit = sp.Derivative(phi, t)
    R_phi = (F('w_wt', Pm) * F('tau_phi', T, rv) * (phit + F('G_lim', T, rv, phit))
             + S * F('f_dw', phi) - S * F('lam_c', T) * F('g_tl', phi) * F('U_s', T, rv) - Fwet
             - sum(sp.Derivative(S * W**2 * gphi[i] + Kphi[i], co[i]) for i in range(3)))
    # psi equation (new, algebraic)
    R_psi = psi - S * phi_w
    # water
    Gs = F('G_s', psi, S); dGs = F('dG_s', psi, S)
    Av = S * da + (1 - da) * Gs + epsc * (1 - S)
    psit = sp.Derivative(psi, t); rvt = sp.Derivative(rv, t); Tt = sp.Derivative(T, t)
    grT = [T * sp.Derivative(rv, c) + rv * sp.Derivative(T, c) for c in co]
    Npr = sum(g**2 for g in gphi) + da**2 / W**2
    Gn = sum(a * b for a, b in zip(gphi, grT)) / Npr
    a_s = F('a_s', phi); Dv = F('D_v', T)
    J = [-Dv * (a_s * grT[i] + (1 - a_s) * gphi[i] * Gn) / T for i in range(3)]
    Jc = [-epsc * (1 - S) * Dv * grT[i] / T for i in range(3)]
    flux = [S * J[i] + Jc[i] for i in range(3)]
    R_m = (rho_i + (1 - da) * rv * dGs) * psit + Av * rvt + sum(sp.Derivative(flux[i], co[i]) for i in range(3))
    Cv = c_i * rho_i * psi + C_g * (S - psi) + c_r * rho_r * (1 - S)
    kv = k_i * psi + k_a * (S - psi) + k_r * (1 - S)
    R_e = (Cv * Tt + (T - T0) * (c_i * rho_i - C_g) * psit + L * (Av * rvt + (1 - da) * rv * dGs * psit)
           - sum(sp.Derivative(kv * sp.Derivative(T, co[i]) - L * flux[i], co[i]) for i in range(3)))
    res = (R_phi, R_psi, R_m, R_e)
    txt = str(res)
    open(os.path.join(os.path.dirname(__file__), 'result_expr.txt'), 'w').write(txt)
    print('written', len(txt), 'characters')


if __name__ == '__main__':
    names = sys.argv[1:] or ['check_s1', 'check_s3', 'check_s4', 'check_s5', 'check_s7', 'check_s8',
                             'check_s10', 'check_s11', 'check_s12', 'check_s13', 'check_s14', 'check_units',
                             'check_result']
    for nm in names:
        print('==', nm)
        globals()[nm]()
