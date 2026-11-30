"""Checks for S135: local grain indicator, capped ice content, no extension term.
Self-contained; runs in a few seconds."""
import numpy as np
import sympy as sp

# ---------------- parameters (S123 model / parameters.json) ----------------
rho_i, c_i, k_i = 919.0, 1960.0, 2.29
k_a, c_a, M_a, p_a = 0.02, 1044.0, 0.0289644, 101325.0
rho_r, k_r, c_r = 2900.0, 1.7, 840.0
L_sub, gamma_iv, m_w, k_B, N_A = 2.83e6, 0.109, 2.9915e-26, 1.380649e-23, 6.02214076e23
kp = [-5865.0, 22.24, 0.01375, -3.403e-05, 2.697e-08, 0.6918]
delta_w, delta_a = 1e-6, 1e-5
h = 1.5e-7
W = h
xi_g = h
ell_s = np.sqrt(h * 2.5e-6)
chi_c = 2e5


def rho_vs(T):
    P = np.exp(kp[0] / T + kp[1] + kp[2] * T + kp[3] * T**2 + kp[4] * T**3 + kp[5] * np.log(T))
    return m_w * P / (k_B * T)


# ---------------- B-spline tools (uniform knots, Cox-de Boor) ----------------
def bspline_basis(i, p, t, x):
    if p == 0:
        return np.where((t[i] <= x) & (x < t[i + 1]), 1.0, 0.0)
    out = np.zeros_like(x)
    d1 = t[i + p] - t[i]
    d2 = t[i + p + 1] - t[i + 1]
    if d1 > 0:
        out += (x - t[i]) / d1 * bspline_basis(i, p - 1, t, x)
    if d2 > 0:
        out += (t[i + p + 1] - x) / d2 * bspline_basis(i + 1, p - 1, t, x)
    return out


def step_profile(p, n=40, nx=20001):
    """S_g(x) = sum_i P_i N_i(x), P_i = 1 for Greville g_i > x_w; x_w midway between Greville points."""
    t = h * np.arange(-n, n + 1, dtype=float)
    nb = len(t) - p - 1
    g = np.array([t[i + 1:i + p + 1].mean() for i in range(nb)])
    k0 = np.searchsorted(g, 0.0)          # first Greville point >= 0
    x_w = 0.5 * (g[k0 - 1] + g[k0])       # wall midway between last grain and first pore point
    P = (g > x_w).astype(float)
    x = np.linspace(t[p] + 2 * h, t[-p - 1] - 2 * h, nx)
    S = sum(P[i] * bspline_basis(i, p, t, x) for i in range(nb))
    return x - x_w, S, (g - x_w), P, t, nb


def trap(y, x):
    return float(np.sum(0.5 * (y[1:] + y[:-1]) * np.diff(x)))


# ---------------- capped ice content ----------------
def R(xx, d=delta_w):
    m = np.minimum(np.maximum(xx, 0.0), d)
    return m**2 / (2 * d) + np.maximum(xx - d, 0.0)


def r(xx, d=delta_w):
    return np.minimum(np.maximum(xx, 0.0), d) / d


def phi_e(phi, S):
    return phi - R(phi - S + delta_w) + R(phi - 1 + delta_w * S) + R(delta_w - S)


def dphi_e(phi, S):
    return 1 - r(phi - S + delta_w) + r(phi - 1 + delta_w * S)


def wgt(S):
    return delta_w + (1 - delta_w) * S


def a_s(phi, S):
    return delta_a + (1 - delta_a) * np.minimum(np.maximum(1 - phi_e(phi, S) / wgt(S), 0.0), 1.0)


# ============================================================================
def check_s1():
    """Local indicator S_g = clamp(pore_mask): range, band width, zero net shift, int |S'| = 1."""
    for p in (1, 2, 3):
        s, S, g, P, t, nb = step_profile(p)
        H = (s > 0).astype(float)
        band = s[(S > 1e-12) & (S < 1 - 1e-12)]
        net = trap(S - H, s)
        dS = np.gradient(S, s)
        tv = trap(np.abs(dS), s)
        grain_side = trap(np.where(s < 0, S, 0.0), s)
        print(f"S1: p={p}: S range [{S.min():.3f},{S.max():.3f}] ; band (0<S<1) = [{band.min()/h:+.3f}h, {band.max()/h:+.3f}h] (half-width p h/2 = {p/2:.1f}h) ; "
              f"int(S-H) ds = {net/h:+.2e} h ; int|S'| ds = {tv:.6f} ; int_grain S ds = {grain_side/h:.4f} h")
    # no grain: all control values 1 -> S = 1 exactly (partition of unity)
    p = 2
    s, S, g, P, t, nb = step_profile(p)
    S1 = sum(bspline_basis(i, p, t, s + 0.0) for i in range(nb))
    x = np.linspace(t[p] + 2 * h, t[-p - 1] - 2 * h, 2001)
    pu = sum(bspline_basis(i, p, t, x) for i in range(nb))
    print(f"S1: no grain: max |sum_A N_A - 1| = {np.max(np.abs(pu - 1)):.1e} -> S_g = 1, grad S_g = 0")
    # 2D disk grain: total pore volume equals the voxel count of the input (interior)
    n = 60
    tt = h * np.arange(-n // 2 - 3, n // 2 + 4, dtype=float)
    nb2 = len(tt) - p - 1
    gg = np.array([tt[i + 1:i + p + 1].mean() for i in range(nb2)])
    Rg = 2.0e-6 / 0.15e-6 * h / 4  # disk radius 0.5 um... scaled into the small box
    Rg = 12 * h
    GX, GY = np.meshgrid(gg, gg, indexing="ij")
    P2 = ((GX**2 + GY**2) > Rg**2).astype(float)
    xq = np.linspace(-20 * h, 20 * h, 801)
    B = np.array([bspline_basis(i, p, tt, xq) for i in range(nb2)])  # nb2 x nq
    S2 = B.T @ P2 @ B
    grain_area_model = trap(np.array([trap(1 - S2[i], xq) for i in range(len(xq))]), xq)
    grain_area_vox = h * h * np.sum(1 - P2)
    print(f"S1: 2D disk (R = 12 h): grain area model int(1-S_g) = {grain_area_model/h**2:.4f} h^2 ; voxel count = {grain_area_vox/h**2:.4f} h^2 ; "
          f"pi R^2 = {np.pi*Rg**2/h**2:.4f} h^2 ; S2 range [{S2.min():.3f},{S2.max():.3f}]")
    # curvature shift of the smoothing kernel versus S123's psi_s (ell_s^2 kappa/2)
    kap = 1 / 2.5e-6
    print(f"S1: curved-wall shift: B-spline p h^2 kappa/24 = {2*h**2*kap/24:.2e} m ; S123 ell_s^2 kappa/2 = {ell_s**2*kap/2:.2e} m")


def check_s2():
    """phi_e: exact at S=1, zero in grain, 0 <= phi_e <= w, monotone, derivative formula."""
    ph = np.linspace(-0.2, 1.2, 14001)
    e1 = np.max(np.abs(phi_e(ph, 1.0) - ph))
    ph01 = np.linspace(0, 1, 10001)
    e0 = np.max(np.abs(phi_e(ph01, 0.0)))
    worst_hi, worst_lo, mono, dmax, dev = -1, 1, 0.0, 0.0, 0.0
    Ss = np.concatenate([np.linspace(0, 1, 401), [delta_w / 2, delta_w, 2 * delta_w, 1 - delta_w / 2, 1 - delta_w, 1 - 2 * delta_w]])
    for S in Ss:
        ph2 = np.unique(np.concatenate([ph01, np.linspace(max(S - 3 * delta_w, 0), min(S + 3 * delta_w, 1), 601),
                                        np.linspace(1 - 3 * delta_w, 1, 301), np.linspace(0, 3 * delta_w, 301)]))
        pe = phi_e(ph2, S)
        w = wgt(S)
        worst_hi = max(worst_hi, np.max(pe - w))
        worst_lo = min(worst_lo, np.min(pe))
        mono = min(mono, np.min(np.diff(pe)))
        # central difference at random points, step far below the ramp width delta_w
        pr = np.random.default_rng(int(S * 1e6) % 1000).uniform(0, 1, 200)
        pr = np.concatenate([pr, S - delta_w * np.random.default_rng(3).uniform(0, 1, 50)])
        eps = 1e-12
        fd = (phi_e(pr + eps, S) - phi_e(pr - eps, S)) / (2 * eps)
        dmax = max(dmax, np.max(np.abs(fd - dphi_e(pr, S))))
        sel = ph2 <= S
        if sel.any():
            dev = max(dev, np.max(np.abs(pe[sel] - ph2[sel])))
    print(f"S2: S=1: max|phi_e - phi| over phi in [-0.2,1.2] = {e1:.1e} ; S=0: max|phi_e| over phi in [0,1] = {e0:.1e}")
    print(f"S2: over S in [0,1], phi in [0,1]: max(phi_e - w) = {worst_hi:.2e} (<= 0), min phi_e = {worst_lo:.2e} (>= 0), min increment = {mono:.1e} (>= 0)")
    print(f"S2: max |phi_e' - central difference| at 250 random points per S = {dmax:.2e} ; max |phi_e - phi| for phi <= S = {dev:.3e} = {dev/delta_w:.3f} delta_w")
    # sympy: exactness at S = 1 and zero in grain, region by region
    ph_, d_ = sp.symbols("phi delta", positive=True)
    Rs = lambda x: sp.Min(sp.Max(x, 0), d_)**2 / (2 * d_) + sp.Max(x - d_, 0)
    pe1 = ph_ - Rs(ph_ - 1 + d_) + Rs(ph_ - 1 + d_) + Rs(d_ - 1)
    pe0 = ph_ - Rs(ph_ + d_) + Rs(ph_ - 1) + Rs(d_)
    vals = [sp.simplify(pe0.subs({d_: sp.Rational(1, 10**6), ph_: v})) for v in (sp.Rational(1, 3), sp.Rational(999999, 10**6), 1)]
    print(f"S2: sympy S=1: phi_e - phi = {sp.simplify(pe1 - ph_)} (for delta < 1) ; S=0 at phi = 1/3, 1-delta, 1: {vals}")


def check_s3():
    """No gas layer under ice touching a grain, for any grain-node value; S123-type dependence for comparison."""
    p = 2
    s, S, g, P, t, nb = step_profile(p)
    w = wgt(S)
    rng = np.random.default_rng(0)
    worst = 0.0
    for trial in range(200):
        phiA = np.where(P > 0, 1.0, rng.uniform(0, 1, nb))  # pore nodes in ice, grain nodes any value
        if trial == 0:
            phiA = np.where(P > 0, 1.0, 0.0)                    # the local fill 0
        ph = sum(phiA[i] * bspline_basis(i, p, t, s + 0.0) for i in range(nb))
        fg = w * a_s(ph, S)
        worst = max(worst, np.max(fg))
        if trial == 0:
            gas_fill0 = trap(fg, s)
            gas_old = trap(w * (delta_a + (1 - delta_a) * np.clip(1 - ph, 0, 1)), s)
            ice_fill0 = trap(phi_e(ph, S), s)
            ice_pore = trap(S, s)
    print(f"S3: fill 0 under ice: gas per wall area, new = {gas_fill0/h:.2e} h ; old f_gas = w a_g(phi) = {gas_old/h:.3f} h")
    print(f"S3: fill 0: stored ice int phi_e = {ice_fill0/h:.6f} h vs pore int S_g = {ice_pore/h:.6f} h (relative to the same window)")
    print(f"S3: 200 random grain-node values in [0,1]: max f_gas anywhere = {worst:.3e} ; bound delta_a + 1.5 delta_w = {delta_a+1.5*delta_w:.3e}")
    print(f"S3: S123 grain-side layer (S_m profile) int_grain S_m ds = xi_g/2 = {xi_g/2/h:.2f} h")


def check_s4():
    """Storage rates: dm_dt and de_dt equal the time derivative of m_t and e_t; equal S107 at S_g = 1."""
    t_ = sp.symbols("t")
    rv, Tk = sp.Function("rho_v")(t_), sp.Function("T_K")(t_)
    pe = sp.Function("phi_e")(t_)
    w, da, ri, ci, Cg, cr, rr, L, T0 = sp.symbols("w delta_a rho_i c_i C_g c_r rho_r L_sub T_0", positive=True)
    # unclamped forms (valid because 0 <= phi_e <= w, check_s2)
    fgas = w * (da + (1 - da) * (1 - pe / w))
    m = ri * pe + rv * fgas
    Cv = ci * ri * pe + Cg * (w - pe) + cr * rr * (1 - w)
    e = Cv * (Tk - T0) + L * rv * fgas
    pt, rt, Tt = sp.diff(pe, t_), sp.diff(rv, t_), sp.diff(Tk, t_)
    dm = (ri - (1 - da) * rv) * pt + fgas * rt
    de = Cv * Tt + (Tk - T0) * (ci * ri - Cg) * pt + L * (fgas * rt - (1 - da) * rv * pt)
    r1 = sp.simplify(sp.diff(m, t_) - dm)
    r2 = sp.simplify(sp.diff(e, t_) - de)
    print(f"S4: d m_t/dt - dm_dt = {r1} ; d e_t/dt - de_dt = {r2}")
    # S107 forms at w = 1, phi_e = phi (w_dt = 0, H_g = 1)
    phi, phit, rvs, rvt, T, Tt2 = sp.symbols("phi phi_t rho_v rho_v_t T_K T_K_t")
    ag = da + (1 - da) * (1 - phi)
    dm107 = 1 * (ri * phit - (1 - da) * rvs * phit + ag * rvt)
    Cv107 = ci * ri * phi + Cg * (1 - phi)
    dC107 = Cv107 * Tt2 + (T - T0) * ((ci * ri - Cg) * phit)
    de107 = dC107 + L * (-(1 - da) * rvs * phit + ag * rvt)
    sub = {w: 1}
    dm_new = ((ri - (1 - da) * rvs) * phit + (w * (da + (1 - da) * (1 - phi / w))) * rvt).subs(sub)
    Cv_new = (ci * ri * phi + Cg * (w - phi) + cr * rr * (1 - w)).subs(sub)
    de_new = (Cv_new * Tt2 + (T - T0) * (ci * ri - Cg) * phit + L * (w * (da + (1 - da) * (1 - phi / w)) * rvt - (1 - da) * rvs * phit)).subs(sub)
    print(f"S4: at S_g = 1: dm_dt - dm_dt(S107) = {sp.simplify(dm_new - dm107)} ; de_dt - de_dt(S107) = {sp.simplify(de_new - de107)}")


def check_s5():
    """Bounds: at phi = 0 and phi = 1 all local phi-equation terms vanish; rate sign kept by G_lim."""
    phi, W_, th, gn, lam, U, S = sp.symbols("phi W theta g_n lambda_c U S_g", real=True)
    fdw = 2 * phi * (1 - phi) * (1 - 2 * phi)
    gtl = 30 * phi**2 * (1 - phi)**2
    Fw = sp.sqrt(2) * W_ * sp.cos(th) * phi * (1 - phi) * gn
    loc = S * fdw - S * lam * gtl * U - Fw
    print(f"S5: local terms at phi=0: {sp.simplify(loc.subs(phi,0))}, at phi=1: {sp.simplify(loc.subs(phi,1))}")
    pts = np.linspace(-1, 1, 2001)
    for c in (0.0, 1.0, 1e3):
        v = pts + c * np.maximum(pts, 0)
        assert np.all(np.sign(v) == np.sign(pts))
    print("S5: sign(phi_t + G_lim) = sign(phi_t) for limiter factors 0, 1, 1e3: True")
    # deep grain with fill 0: delta_w tau phi_t = sqrt(2) delta_a cos(theta) phi (1 - phi) = 0 at phi = 0
    print(f"S5: deep-grain rate at phi = 0: {sp.simplify(Fw.subs(phi,0))} ; storage phi_e(phi, 0) for phi in [0,1] = {np.max(np.abs(phi_e(np.linspace(0,1,1001),0.0))):.1e}")


def check_s6():
    """No-grain reduction: every new function equals its S107 form at pore_mask = 1, grad = 0."""
    phi = np.linspace(-0.3, 1.3, 3201)
    S = 1.0
    w = wgt(S)
    ag107 = delta_a + (1 - delta_a) * np.minimum(np.maximum(1 - phi, 0), 1)
    rv, T, T0 = 1.2e-4, 233.15, 233.15
    Cg = p_a * M_a * c_a / (k_B * N_A * T0)
    pe = phi_e(phi, S)
    diffs = {
        "w": abs(w - 1.0),
        "phi_e": np.max(np.abs(pe - phi)),
        "a_s": np.max(np.abs(a_s(phi, S) - ag107)),
        "m_t": np.max(np.abs((rho_i * pe + rv * w * a_s(phi, S)) - 1 * (rho_i * phi + ag107 * rv))),
        "C_v": np.max(np.abs((c_i * rho_i * pe + Cg * (w - pe) + c_r * rho_r * (1 - w)) - (c_i * rho_i * w * phi + Cg * w * (1 - phi) + c_r * rho_r * (1 - w)))),
        "k_v": np.max(np.abs((k_i * pe + k_a * (w - pe) + k_r * (1 - w)) - (k_i * w * phi + k_a * w * (1 - phi) + k_r * (1 - w)))),
    }
    gS = np.sqrt(0.0**2 + delta_a**2 / W**2)
    # S107: dS_sh at psi_s = 1 times grad psi_s = 0
    print("S6: max |new - S107| at S_g = 1, phi in [-0.3,1.3]: " + ", ".join(f"{k} {v:.1e}" for k, v in diffs.items())
          + f" ; |grad S_g|_n = {gS:.4e} = delta_a/W = {delta_a/W:.4e} (S107 gpsi_n at psi_s = 1)")


def check_s7():
    """Contract: water identity, volume identity, energy identity, forward departure in the band."""
    rng = np.random.default_rng(1)
    S = rng.uniform(0, 1, 20000)
    S[:50] = 0.0
    S[50:100] = 1.0
    ph = rng.uniform(0, 1, 20000)
    w = wgt(S)
    fi = phi_e(ph, S)
    fg = w * a_s(ph, S)
    rv, T, T0 = 1.2e-4, 233.9, 233.15
    Cg = p_a * M_a * c_a / (k_B * N_A * T0)
    m = rv * w + (rho_i - (1 - delta_a) * rv) * fi
    e1 = np.max(np.abs(m - (rho_i * fi + rv * fg)) / m)
    e2 = np.max(np.abs((fg - delta_a * fi) - (w - fi)))
    et = (c_i * rho_i * fi + Cg * (w - fi) + c_r * rho_r * (1 - w)) * (T - T0) + L_sub * rv * fg
    Ec = (c_i * rho_i * fi + Cg * (fg - delta_a * fi) + c_r * rho_r * (1 - fi - fg + delta_a * fi)) * (T - T0) + L_sub * rv * fg
    Ec_naive = (c_i * rho_i * fi + Cg * fg + c_r * rho_r * (1 - fi - fg)) * (T - T0) + L_sub * rv * fg
    e3 = np.max(np.abs(Ec - et) / np.abs(et))
    e4 = np.max(np.abs(Ec_naive - et - delta_a * fi * (Cg - c_r * rho_r) * (T - T0)))
    print(f"S7: max rel |m_t - (rho_i f_ice + rho_v f_gas)| = {e1:.1e} ; max |f_gas - delta_a f_ice - (w - f_ice)| = {e2:.1e} ; "
          f"max rel |E_c - e_t| = {e3:.1e} ; naive-count gap minus delta_a f_ice (C_g - c_r rho_r)(T-T_0) = {e4:.1e}")
    print(f"S7: naive gap size per kelvin per unit ice fraction = {delta_a*abs(Cg-c_r*rho_r):.1f} J m^-3 K^-1")
    # forward departure in the band: harness nodes I in [0,1] at pore nodes, 0 at grain nodes -> phi_h = I_h <= S_h
    p = 2
    s, Sx, g, P, t, nb = step_profile(p)
    wx = wgt(Sx)
    di, dg = 0.0, 0.0
    for trial in range(100):
        IA = np.where(P > 0, rng.uniform(0, 1), 0.0) if trial else np.where(P > 0, 1.0, 0.0)
        GA = P - IA
        Ih = sum(IA[i] * bspline_basis(i, p, t, s + 0.0) for i in range(nb))
        Gh = sum(GA[i] * bspline_basis(i, p, t, s + 0.0) for i in range(nb))
        di = max(di, np.max(np.abs(phi_e(Ih, Sx) - Ih)))
        dg = max(dg, np.max(np.abs(wx * a_s(Ih, Sx) - Gh)))
    print(f"S7: forward departure in the band (100 harness states): max |f_ice - I_h| = {di:.2e} ({di/delta_w:.2f} delta_w) ; max |f_gas - G_h| = {dg:.2e} (delta_a + 2 delta_w = {delta_a+2*delta_w:.2e})")
    # back map at nodes: pore nodes (P=1) phi_b = I exact; grain nodes I = 0 -> phi_b = 0
    I = np.linspace(0, 1, 101)
    print(f"S7: back map at pore nodes: max |phi_b - phi| = {np.max(np.abs(phi_e(I,1.0)-I)):.1e} ; grain nodes: f_ice = {np.max(np.abs(phi_e(I,0.0))):.1e} for every phi")


def check_s8():
    """Residual at t = 0 and the water/energy the first grain-side relaxation can exchange."""
    p = 2
    s, S, g, P, t, nb = step_profile(p)
    phiA0 = np.where(P > 0, 1.0, 0.0)
    phiA1 = np.ones(nb)
    ph0 = sum(phiA0[i] * bspline_basis(i, p, t, s + 0.0) for i in range(nb))
    ph1 = sum(phiA1[i] * bspline_basis(i, p, t, s + 0.0) for i in range(nb))
    dM = rho_i * trap(phi_e(ph1, S) - phi_e(ph0, S), s)
    fdw = 2 * ph0 * (1 - ph0) * (1 - 2 * ph0)
    print(f"S8: fill 0 under ice: max |S_g f'(phi_h)| in band = {np.max(np.abs(S*fdw)):.3f} (nonzero residual) ; "
          f"water exchanged if every grain node rises 0 -> 1: {dM:.2e} kg m^-2 ; bound rho_i delta_w p h/2 = {rho_i*delta_w*p*h/2:.2e}")
    print(f"S8: S123 fill demand rho_i xi_g/2 = {rho_i*xi_g/2:.2e} kg m^-2 ; ratio = {rho_i*xi_g/2/dM:.1e}")
    for T in (193.15, 233.15, 273.15):
        print(f"S8: T={T}: latent energy of that exchange L dM = {L_sub*dM:.2e} J m^-2 ; band vapor stock (delta_a+delta_w) rho_vs p h = {(delta_a+delta_w)*rho_vs(T)*p*h:.2e} kg m^-2")
    # S133 S1 snap: bulk ice w jump delta_a -> now zero
    print(f"S8: bulk ice: w(P=1) = {wgt(1.0):.10f} at t = 0 and all t (no snap) ; S123 snap transferred rho_i delta_a = {rho_i*delta_a:.2e} kg m^-3")


def check_s9():
    """Wall-band numbers: excess thermal resistance and equivalent widths vs the S087 exponential profile at xi_g = h."""
    p = 2
    s, S, g, P, t, nb = step_profile(p)
    H = (s > 0).astype(float)
    xs = np.linspace(-40 * h, 40 * h, 80001)
    Se = np.where(xs < 0, 0.5 * np.exp(xs / xi_g), 1 - 0.5 * np.exp(-xs / xi_g))
    He = (xs > 0).astype(float)
    for (kp_, name) in ((k_a, "air"), (k_i, "ice")):
        rb = trap(1 / (kp_ * wgt(S) + k_r * (1 - wgt(S))) - 1 / (kp_ * H + k_r * (1 - H)), s)
        re = trap(1 / (kp_ * wgt(Se) + k_r * (1 - wgt(Se))) - 1 / (kp_ * He + k_r * (1 - He)), xs)
        print(f"S9: {name}-grain wall: excess resistance B-spline = {rb:.3e} m2K/W ; exponential (xi_g = h) = {re:.3e} ; ratio = {rb/re:.3f}")
    var_b = trap(s**2 * np.gradient(S, s), s)
    var_e = trap(xs**2 * np.gradient(Se, xs), xs)
    m1_b = trap(np.abs(s) * np.gradient(S, s), s)
    m1_e = trap(np.abs(xs) * np.gradient(Se, xs), xs)
    print(f"S9: second moment of dS/ds: B-spline {var_b/h**2:.4f} h^2 (p/12 = {p/12:.4f}) ; exponential {var_e/h**2:.4f} h^2 (2 xi^2)")
    print(f"S9: first moment |s|: B-spline {m1_b/h:.4f} h ; exponential {m1_e/h:.4f} h")
    xi_eq = np.sqrt(var_b / 2)
    for thd in (20, 30, 45, 90, 135, 150, 160):
        th = np.radians(thd)
        lb = (np.pi**2 - 6) * np.log(2) / 12 * np.cos(th)**2 * W**2 * chi_c / ((2 * np.pi / 180) * np.sin(th))
        print(f"S9: theta={thd:3d}: S087 contact-angle lower bound = {lb:.2e} m ; xi_eq(2nd moment) = {xi_eq:.2e} ; xi_eq(1st) = {m1_b:.2e} ; met: {xi_eq>=lb}/{m1_b>=lb}")


def check_units():
    import pint
    u = pint.UnitRegistry()
    one = u.dimensionless
    rho_i_ = 919 * u.kg / u.m**3
    rho_v_ = 1e-4 * u.kg / u.m**3
    phi_t = 1e-3 / u.s
    rv_t = 1e-9 * u.kg / u.m**3 / u.s
    T_ = 233 * u.K
    T_t = 1e-4 * u.K / u.s
    Cg = 1.5e3 * u.J / u.m**3 / u.K
    c_i_ = 1960 * u.J / u.kg / u.K
    L_ = 2.83e6 * u.J / u.kg
    D_v = 1.6e-5 * u.m**2 / u.s
    grad = 1 / u.m
    k_ = 1 * u.W / u.m / u.K
    tau = 1 * u.s
    W_ = 1.5e-7 * u.m
    pe, w, a = 0.5 * one, 0.7 * one, 0.3 * one
    water = [((rho_i_ - rho_v_) * phi_t).to("kg/m^3/s"), (w * a * rv_t).to("kg/m^3/s"),
             (grad * D_v * a * (rho_v_ * T_ * grad) / T_).to("kg/m^3/s")]
    energy = [(Cg * T_t).to("W/m^3"), (T_ * c_i_ * rho_i_ * phi_t).to("W/m^3"), (L_ * w * a * rv_t).to("W/m^3"),
              (grad * k_ * T_ * grad).to("W/m^3"), (grad * L_ * D_v * (rho_v_ * T_ * grad) / T_).to("W/m^3")]
    phieq = [(w * tau * phi_t).to(""), (pe * pe).to(""), (grad * W_**2 * grad).to(""), (W_ * pe * grad).to("")]
    Rfun = [(pe - 1e-6 * one).to(""), ((pe)**2 / (1e-6 * one)).to("")]
    print("UNITS: water", [str(x.units) for x in water], "; energy", [str(x.units) for x in energy],
          "; phi eq", [str(x.units) for x in phieq], "; R_delta", [str(x.units) for x in Rfun])


if __name__ == "__main__":
    import sys
    names = sys.argv[1:] or ["check_s1", "check_s2", "check_s3", "check_s4", "check_s5", "check_s6", "check_s7", "check_s8", "check_s9", "check_units"]
    for n in names:
        globals()[n]()
