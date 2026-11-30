"""Checks for S133: initial psi_s from its own equation, and the grain-side extension of phi at t = 0."""
import numpy as np
import sympy as sp
import pint

# ---- model constants (S123_model.json) ----
rho_i, delta_a, delta_w = 919.0, 1e-5, 1e-6
h_m, R_gmin = 1.5e-7, 2.5e-6
xi_g = h_m
ell_s = np.sqrt(h_m * R_gmin)
m_sh = ell_s / xi_g
m_w, k_B = 2.9915e-26, 1.380649e-23
kp = [-5865.0, 22.24, 0.01375, -3.403e-05, 2.697e-08, 0.6918]


def rho_vs(T):
    P = np.exp(kp[0] / T + kp[1] + kp[2] * T + kp[3] * T**2 + kp[4] * T**3 + kp[5] * np.log(T))
    return m_w * P / (k_B * T)


def S_m(psi, m=m_sh):
    psi = np.asarray(psi, float)
    a = (2 * np.minimum(np.maximum(psi, 0), 0.5)) ** m
    b = 1 - (2 - 2 * np.maximum(np.minimum(psi, 1), 0.5)) ** m / 2
    return a * b


def w_of(psi):
    return delta_w + (1 - delta_w) * S_m(psi)


def psi_b_S123(I, G):
    wb = min(max(I + G - delta_a * I, delta_w), 1)
    p = (wb - delta_w) / (1 - delta_w)
    return (2 * min(p, 0.5)) ** (1 / m_sh) / 2 + 0.5 - (2 - 2 * max(p, 0.5)) ** (1 / m_sh) / 2


def phi_b(I, G):
    wb = np.minimum(np.maximum(I + G - delta_a * I, delta_w), 1)
    return np.minimum(np.maximum(I / wb, 0), 1), wb


def check_s1():
    """S123 back map inside ice and the water the first-step snap must move."""
    p_ice = psi_b_S123(1.0, 0.0)
    p_gas = psi_b_S123(0.0, 1.0)
    w_ice = w_of(p_ice)
    dw = 1.0 - w_ice  # snap to the no-grain value psi_s = 1, w = 1
    dm = rho_i * dw  # water per volume that phi or rho_v must give up at fixed m_t
    out = []
    for T in (193.15, 273.15):
        out.append(f"T={T}: rho_i*dw/rho_vs = {dm / rho_vs(T):.3g}")
    print(f"S1: psi_b(ice) = {p_ice:.4f}, psi_b(gas) = {p_gas:.4f}, w(ice) = {w_ice:.8f}, dw = {dw:.3e}, rho_i dw = {dm:.3e} kg/m3 ; " + "; ".join(out))


def check_s2():
    """psi_s^0: residual of its own equation; no grain; flat wall."""
    s, l = sp.symbols("s ell_s", positive=True)
    one = sp.Integer(1)
    r_nograin = one - l**2 * sp.diff(one, s, 2) - 1
    pg = sp.exp(s / l) / 2  # grain side s<0, pore_mask 0
    pp = 1 - sp.exp(-s / l) / 2  # pore side s>0, pore_mask 1
    rg = sp.simplify(pg - l**2 * sp.diff(pg, s, 2) - 0)
    rp = sp.simplify(pp - l**2 * sp.diff(pp, s, 2) - 1)
    c0 = sp.simplify((pg - pp).subs(s, 0))
    c1 = sp.simplify((sp.diff(pg, s) - sp.diff(pp, s)).subs(s, 0))
    # ice independence: the data of the problem is pore_mask only
    print(f"S2: no-grain residual = {r_nograin} ; flat wall residual grain side = {rg}, pore side = {rp} ; jump of psi at wall = {c0}, jump of dpsi/ds = {c1}")


def check_s3():
    """w_dt with psi_s_t = 0."""
    dS, pst, dw = sp.symbols("dS_sh psi_s_t delta_w")
    w_dt = (1 - dw) * dS * pst
    print(f"S3: w_dt at psi_s_t = 0 -> {w_dt.subs(pst, 0)}")


# ---------- 2D numerical setup used by S4, S8, S13 ----------
def setup_2d(h=0.05e-6, L=8e-6, R=2e-6, cx=4e-6, cy=2.5e-6):
    import scipy.sparse as sps
    import scipy.sparse.linalg as spla
    n = int(round(L / h)) + 1
    x = np.arange(n) * h
    X, Y = np.meshgrid(x, x, indexing="ij")
    P = ((X - cx) ** 2 + (Y - cy) ** 2 > R**2).astype(float)
    # 1D Neumann second-difference (mirror)
    main = -2 * np.ones(n)
    off = np.ones(n - 1)
    D = sps.diags([off, main, off], [-1, 0, 1], format="lil")
    D[0, 1] = 2
    D[n - 1, n - 2] = 2
    D = D.tocsr() / h**2
    I1 = sps.identity(n, format="csr")
    Lap = sps.kron(D, I1) + sps.kron(I1, D)
    A = sps.identity(n * n, format="csr") - ell_s**2 * Lap
    psi = spla.spsolve(A.tocsc(), P.ravel()).reshape(n, n)
    res = (A @ psi.ravel() - P.ravel())
    lap = (Lap @ psi.ravel()).reshape(n, n)
    return dict(h=h, n=n, X=X, Y=Y, P=P, psi=psi, res=res, lap=lap, R=R, cx=cx, cy=cy)


def check_s4():
    d = setup_2d()
    psi, P, lap = d["psi"], d["P"], d["lap"]
    g = P == 0
    # interior grain nodes: all 4 neighbors grain
    gi = g.copy()
    gi[1:-1, 1:-1] = g[1:-1, 1:-1] & g[2:, 1:-1] & g[:-2, 1:-1] & g[1:-1, 2:] & g[1:-1, :-2]
    gi[0, :] = gi[-1, :] = gi[:, 0] = gi[:, -1] = False
    # local maxima among interior grain nodes
    c = psi[1:-1, 1:-1]
    ismax = (c >= psi[2:, 1:-1]) & (c >= psi[:-2, 1:-1]) & (c >= psi[1:-1, 2:]) & (c >= psi[1:-1, :-2])
    nmax = int((ismax & gi[1:-1, 1:-1]).sum())
    print(f"S4: max |discrete residual| = {np.abs(d['res']).max():.2e} ; psi range [{psi.min():.4f}, {psi.max():.4f}] ; min psi in grain = {psi[g].min():.3e} > 0 ; min lap psi on interior grain nodes = {lap[gi].min():.3e} 1/m2 (>0) ; local maxima of psi inside grain: {nmax}")


def check_s5():
    I, G, w0, wb, da = sp.symbols("I G w0 w_b delta_a", positive=True)
    phi = I / wb
    wb_e = I + G - da * I
    f_ice = w0 * phi
    a_g = da + (1 - da) * (1 - phi)  # valid when phi in [0,1], i.e. G >= delta_a I
    f_gas = w0 * a_g
    r1 = sp.simplify((f_ice - w0 / wb * I).subs(wb, wb_e))
    r2 = sp.simplify((f_gas - w0 / wb * G).subs(wb, wb_e))
    print(f"S5: f_ice - (w0/w_b) I = {r1} ; f_gas - (w0/w_b) G = {r2} (for G >= delta_a I)")


def check_s6():
    w, ph, da = sp.symbols("w phi delta_a", positive=True)
    f_ice = w * ph
    f_gas = w * (da + (1 - da) * (1 - ph))
    total = sp.simplify(f_ice + f_gas - da * f_ice)
    phib = sp.simplify(f_ice / total)
    print(f"S6: on model states I + G - delta_a I = {total} (>= delta_w, so never in Omega_g) ; back map phi = {phib}")


def trace_extension(d, phib):
    """phi at grain nodes = phi_b at the exit point of the ascent curve of psi (bilinear data from all-pore cells)."""
    from scipy.interpolate import RegularGridInterpolator
    h, n, psi, P = d["h"], d["n"], d["psi"], d["P"]
    x = np.arange(n) * h
    gx, gy = np.gradient(psi, h, h, edge_order=2)
    ix = RegularGridInterpolator((x, x), gx)
    iy = RegularGridInterpolator((x, x), gy)
    g = np.argwhere(P == 0)
    pts = g.astype(float) * h
    val = np.full(len(g), np.nan)
    active = np.ones(len(g), bool)
    for _ in range(4000):
        if not active.any():
            break
        p = pts[active]
        i = np.clip(np.floor(p[:, 0] / h).astype(int), 0, n - 2)
        j = np.clip(np.floor(p[:, 1] / h).astype(int), 0, n - 2)
        allpore = (P[i, j] == 1) & (P[i + 1, j] == 1) & (P[i, j + 1] == 1) & (P[i + 1, j + 1] == 1)
        if allpore.any():
            tx = p[allpore, 0] / h - i[allpore]
            ty = p[allpore, 1] / h - j[allpore]
            ia, ja = i[allpore], j[allpore]
            v = ((1 - tx) * (1 - ty) * phib[ia, ja] + tx * (1 - ty) * phib[ia + 1, ja]
                 + (1 - tx) * ty * phib[ia, ja + 1] + tx * ty * phib[ia + 1, ja + 1])
            idx = np.where(active)[0][allpore]
            val[idx] = v
            active[idx] = False
            p = pts[active]
        if not active.any():
            break
        vx, vy = ix(p), iy(p)
        nrm = np.sqrt(vx**2 + vy**2) + 1e-300
        p = p + 0.25 * h * np.stack([vx / nrm, vy / nrm], 1)
        p = np.clip(p, 0, (n - 1) * h)
        pts[active] = p
    phi0 = phib.copy()
    phi0[g[:, 0], g[:, 1]] = val
    return phi0, int(np.isnan(val).sum())


def build_ice(d):
    X, P = d["X"], d["P"]
    I = P * (X < d["cx"])  # ice on the left half of the pore, touching the grain
    G = P - I
    pb, wb = phi_b(I, G)
    return I, G, pb, wb


def check_s8():
    from scipy.ndimage import distance_transform_edt
    d = setup_2d()
    I, G, pb, wb = build_ice(d)
    phi0, nfail = trace_extension(d, pb)
    g = d["P"] == 0
    # closest-point extension for comparison (exact normal lines for a disk)
    _, inds = distance_transform_edt(g, return_indices=True)
    phicp = pb[inds[0], inds[1]]
    differ = np.abs(phi0 - phicp)[g]
    print(f"S8: grain nodes {int(g.sum())}, exits not found {nfail} ; phi0 range [{np.nanmin(phi0):.6f}, {np.nanmax(phi0):.6f}] ; ascent vs closest point: fraction |diff|>0.5 = {(differ > 0.5).mean():.4f}, median |diff| = {np.median(differ):.1e}")


def check_s9():
    ph, S, W, ct, gpn, lam, U, cg = sp.symbols("phi S_m W cos_theta gpsi_n lambda_c U c_g")
    f_dw = 2 * ph * (1 - ph) * (1 - 2 * ph)
    g_tl = cg * ph**2 * (1 - ph) ** 2
    F_wet = sp.sqrt(2) * W * ct * ph * (1 - ph) * gpn
    loc = S * f_dw - S * lam * g_tl * U - F_wet
    # extension flux with G_e = grad psi . grad phi / N_psi = 0
    gpx, gpy, gfx, gfy, N, tau, De, chi = sp.symbols("gpx gpy gfx gfy N_psi tau_phi D_e chi_e")
    Ge = (gpx * gfx + gpy * gfy) / N
    Fex = tau * De * chi * Ge * gpx
    Fex0 = sp.simplify(Fex.subs(gfx, -gpy * gfy / gpx))  # grad phi orthogonal to grad psi
    print(f"S9: F_ex_x with grad phi . grad psi = 0 -> {Fex0} ; local terms at phi=1: {sp.simplify(loc.subs(ph, 1))}, at phi=0: {sp.simplify(loc.subs(ph, 0))}")


def check_s10():
    s, l, xi = sp.symbols("s ell_s xi_g", positive=True)
    m = l / xi
    pg = sp.exp(s / l) / 2
    pp = 1 - sp.exp(-s / l) / 2
    Sg = (2 * pg) ** m * (1 - sp.Rational(1, 2))  # psi < 1/2 branch
    Sp = 1 - (2 - 2 * pp) ** m / 2  # psi > 1/2 branch
    Sg = sp.simplify(sp.powsimp(Sg, force=True))
    Sp = sp.simplify(sp.powsimp(Sp, force=True))
    grain_side = sp.simplify(sp.integrate(Sg, (s, -sp.oo, 0)))
    pore_def = sp.simplify(sp.integrate(Sp - 1, (s, 0, sp.oo)))
    net = sp.simplify(grain_side + pore_def)
    # derivative of m_t wrt phi
    w, ph, ri, rv, da = sp.symbols("w phi rho_i rho_v delta_a")
    m_t = w * (ri * ph + (da + (1 - da) * (1 - ph)) * rv)
    dm = sp.factor(sp.diff(m_t, ph))
    print(f"S10: S_m grain side = {Sg}, pore side = {Sp} ; int_(-oo,0) S ds = {grain_side} ; int_0^oo (S-1) ds = {pore_def} ; net = {net} ; dm_t/dphi = {dm}")


def check_s11():
    w, ph, ci, ri, Cg, cr, rr, T, T0, L, rv, da = sp.symbols("w phi c_i rho_i C_g c_r rho_r T_K T_0 L_sub rho_v delta_a")
    Cv = ci * ri * w * ph + Cg * w * (1 - ph) + cr * rr * (1 - w)
    a_g = da + (1 - da) * (1 - ph)
    e = Cv * (T - T0) + L * w * a_g * rv
    de_phi = sp.factor(sp.diff(e, ph))
    de_w = sp.expand(sp.diff(e, w))
    # sizes per unit phi at w = 1/2 (wall), |T-T0| = 1 K, rho_v = rho_vs(273.15)
    sens = 0.5 * (1960 * 919 - 1581) * 1.0
    lat = 0.5 * 2.83e6 * rho_vs(273.15)
    print(f"S11: de_t/dphi = {de_phi} ; de_t/dw = {de_w} ; sizes at w=1/2: sensible {sens:.3e} J/m3/K, latent {lat:.3e} J/m3")


def check_s12():
    # change 1: dw in bulk ice and S123's psi at walls vs psi^0
    p_ice = psi_b_S123(1.0, 0.0)
    dw_bulk = 1 - w_of(p_ice)
    dm_rel = dw_bulk  # (w0 - w_b)/w_b for phi = 1
    print(f"S12: bulk ice (w0 - w_b) = {dw_bulk:.3e} -> relative water change {dm_rel:.1e} ; latent part ratio rho_vs/rho_i at 273 K = {rho_vs(273.15) / rho_i:.2e}")


def check_s13():
    d = setup_2d()
    I, G, pb, wb = build_ice(d)
    phi0, _ = trace_extension(d, pb)
    w0 = w_of(d["psi"])
    g = d["P"] == 0
    h = d["h"]
    M_in = I.sum() * h * h
    M_new = (w0 * phi0).sum() * h * h
    phiz = pb.copy()
    phiz[g] = 0.0
    M_zero = (w0 * phiz).sum() * h * h
    arc = np.pi * d["R"]
    pred = ell_s**2 / (2 * d["R"]) * arc  # convex-wall shift ell_s^2 kappa/2 times contact arc
    print(f"S13: extended - input = {M_new - M_in:.3e} m2 ; predicted ell_s^2 kappa/2 * arc = {pred:.3e} m2")
    print(f"S13: ice volume per depth [m2]: input {M_in:.4e}, extended {M_new:.4e} (rel {M_new / M_in - 1:+.2e}), zero-fill {M_zero:.4e} (rel {M_zero / M_in - 1:+.2e}) ; zero-fill deficit / (xi_g/2 * contact arc) = {(M_new - M_zero) / (xi_g / 2 * arc):.3f}")


def check_units():
    u = pint.UnitRegistry()
    psi = 1 * u.dimensionless
    l = 6.1e-7 * u.m
    lap = 1 * u.m**-2
    e1 = [psi, (l**2 * psi * lap).to_base_units(), 1 * u.dimensionless]
    e2 = (1 / u.m) * (1 / u.m)
    rho_i_ = 919 * u.kg / u.m**3
    rho_v_ = 1e-6 * u.kg / u.m**3
    dm = rho_i_ - rho_v_
    Cg = 1581 * u.J / u.m**3 / u.K
    de = [(1960 * u.J / u.kg / u.K * rho_i_ - Cg) * u.K, 2.83e6 * u.J / u.kg * rho_v_]
    print(f"UNITS: R_psi terms {[str(q.units) for q in e1]} ; extension condition {e2.units} ; dm/dphi {dm.units} ; de/dphi terms {[str(q.to('J/m**3').units) for q in de]}")


if __name__ == "__main__":
    for f in [check_s1, check_s2, check_s3, check_s4, check_s5, check_s6, check_s8, check_s9, check_s10, check_s11, check_s12, check_s13, check_units]:
        f()
