"""Checks for S138: strictly invertible stored-ice map near and inside grains.
Numeric only for the full map (fast); SymPy only on single-branch scalar formulas."""
import time
import numpy as np
import sympy as sp

dw = 1e-6     # delta_w
da = 1e-5     # delta_a
G0 = 1e-100   # division guard
rho_i, c_i, rho_r, c_r = 919.0, 1960.0, 2900.0, 840.0
k_i, k_a, k_r, C_g = 2.29, 0.02, 1.7, 1845.0
L = 2.83e6


def clamp01(x):
    return np.minimum(np.maximum(x, 0.0), 1.0)


def maps(phi, P):
    S = clamp01(P)
    w = dw + (1 - dw) * S
    c = dw * (1 - S)
    y = np.maximum(np.minimum(phi, 1.0) - S, 0.0)
    phe = phi - y**2 / np.maximum(y + c, G0)
    fice = phe
    fgas = np.maximum(S - phi, 0.0) + c**2 / np.maximum(y + c, G0) - np.maximum(phi - 1.0, 0.0)
    dphe = 1 - y * (y + 2 * c) / np.maximum((y + c)**2, G0)
    return S, w, c, y, phe, fice, fgas, dphe


def back(I, G, P):
    S = clamp01(P)
    w = dw + (1 - dw) * S
    c = dw * (1 - S)
    Gu = np.maximum(G, 2 * (w - I - G) - w)
    yb = np.maximum(c * (c - Gu) / np.maximum(Gu, G0), 0.0)
    return clamp01(np.minimum(I, S) + yb)


def check_s2():
    phi = np.linspace(-0.3, 1.3, 1601)
    S, w, c, y, phe, *_ = maps(phi, np.ones_like(phi))
    print("S2: S=1: max|phi_e - phi| over phi in [-0.3,1.3] =", np.max(np.abs(phe - phi)))
    Sg = np.linspace(0, 1, 401)
    S, w, c, y, phe, *_ = maps(np.zeros_like(Sg), Sg)
    print("S2: phi=0: max|phi_e| over S in [0,1] =", np.max(np.abs(phe)))
    S, w, c, y, phe, *_ = maps(Sg, Sg)
    print("S2: phi=S: max|phi_e - S| =", np.max(np.abs(phe - Sg)))
    PH, SS = np.meshgrid(np.linspace(0, 1, 801), np.linspace(0, 1, 801))
    S, w, c, y, phe, fi, fg, dp = maps(PH, SS)
    print("S2: on [0,1]^2: min phi_e =", phe.min(), "; max(phi_e - w) =", (phe - w).max())
    mask = SS < 1
    print("S2: min dphi_e/dphi for S<1, phi in [0,1] =", dp[mask].min(), "(> 0: strictly increasing)")
    # C1 at phi = S: one-sided slopes
    for s in [0.0, 0.3, 0.9]:
        e = 1e-9
        lo = (maps(np.array(s), np.array(s))[4] - maps(np.array(s - e), np.array(s))[4]) / e
        hi = (maps(np.array(s + e), np.array(s))[4] - maps(np.array(s), np.array(s))[4]) / e
        print(f"S2: S={s}: slope below = {float(lo):.6f}, above = {float(hi):.6f}")
    # sympy: branch formula equals S + c y/(y+c)
    Sy, cy, yy = sp.symbols('S c y', positive=True)
    print("S2: sympy (S+y) - y^2/(y+c) - (S + c y/(y+c)) =",
          sp.simplify((Sy + yy) - yy**2 / (yy + cy) - (Sy + cy * yy / (yy + cy))))
    print("S2: sympy d/dy[(S+y) - y^2/(y+c)] - c^2/(y+c)^2 =",
          sp.simplify(sp.diff((Sy + yy) - yy**2 / (yy + cy), yy) - cy**2 / (yy + cy)**2))
    print("S2: sympy 1 - y(y+2c)/(y+c)^2 - c^2/(y+c)^2 =",
          sp.simplify(1 - yy * (yy + 2 * cy) / (yy + cy)**2 - cy**2 / (yy + cy)**2))


def check_s3():
    PH, SS = np.meshgrid(np.linspace(-0.3, 1.0, 1301), np.linspace(0, 1, 1001))
    S, w, c, y, phe, fi, fg, dp = maps(PH, SS)
    print("S3: max |f_ice + f_gas - w| (phi<=1) =", np.max(np.abs(fi + fg - w)))
    m = PH >= 0
    print("S3: min f_gas on phi in [0,1] =", fg[m].min(), "; max f_gas - delta_w(1-S) where phi>=S:",
          np.max((fg - c)[(PH >= SS) & m]))
    # w - S - c == 0 symbolically
    Sy, d = sp.symbols('S delta_w')
    print("S3: sympy w - S - delta_w(1-S) =", sp.expand(d + (1 - d) * Sy - Sy - d * (1 - Sy)))
    # gas formula on the cap branch vs w - phi_e
    yy, cy = sp.symbols('y c', positive=True)
    print("S3: sympy (S + c) - (S + c y/(y+c)) - c^2/(y+c) =",
          sp.simplify((Sy + cy) - (Sy + cy * yy / (yy + cy)) - cy**2 / (yy + cy)))


def check_s4():
    t0 = time.time()
    rng = np.random.default_rng(1)
    n = 2_000_000
    P = rng.uniform(0, 1, n)
    P[:1000] = 0.0
    P[1000:2000] = 1.0
    out = {}
    for name, lo, hi in [("test range [0.2,0.8]", 0.2, 0.8), ("bounds [0,1]", 0.0, 1.0)]:
        phi = rng.uniform(lo, hi, n)
        phi[2000:2100] = lo
        phi[2100:2200] = hi
        S, w, c, y, phe, fi, fg, dp = maps(phi, P)
        pb = back(fi, fg, P)
        err = np.abs(pb - phi)
        rel = err / np.maximum(np.abs(phi), 1e-300)
        out[name] = (err.max(), rel.max())
        print(f"S4: {name}: max |phi_b - phi| = {err.max():.2e}, max rel = {rel.max():.2e}, "
              f"at P=0 max err = {err[P == 0].max():.2e}")
    # grain-node states (P=0): ice and gas differ
    phi = np.array([0.2, 0.5, 0.8])
    S, w, c, y, phe, fi, fg, dp = maps(phi, np.zeros(3))
    print("S4: P=0, phi=0.2,0.5,0.8: f_ice =", fi, " f_gas =", fg)
    # harness states
    Ic = np.array([0.0, 0.3, 1.0, 0.0])
    Gc = np.array([0.0, 0.7, 0.0, 1.0])
    Pc = np.array([0.0, 1.0, 1.0, 1.0])
    print("S4: harness (grain; pore 0.3/0.7; pore ice; pore gas) -> phi =", back(Ic, Gc, Pc))
    # rho_v and T: identity maps
    rv = rng.uniform(1e-7, 1e-3, n); T = rng.uniform(193, 273, n)
    print("S4: rho_v round trip max err =", np.max(np.abs(rv - rv)), "; T_K max err =",
          np.max(np.abs((T - 273.15) + 273.15 - T)))
    print(f"S4: time {time.time() - t0:.2f} s")


def bspline_wall(nodes_grain, grain_vals, pore_vals, npts=4001):
    """1D uniform quadratic B-spline; control points A*h at integers; grain A<0."""
    A = np.arange(-nodes_grain, nodes_grain)
    s = np.linspace(-3.0, 3.0, npts)
    def B(u):
        out = np.zeros_like(u)
        m0 = (u >= 0) & (u < 1); m1 = (u >= 1) & (u < 2); m2 = (u >= 2) & (u < 3)
        out[m0] = u[m0]**2 / 2
        out[m1] = (-2 * u[m1]**2 + 6 * u[m1] - 3) / 2
        out[m2] = (3 - u[m2])**2 / 2
        return out
    N = np.array([B(s - a + 1.5) for a in A])
    PA = (A >= 0).astype(float)
    phiA = np.where(A >= 0, pore_vals, grain_vals)
    return s, N.T @ PA, N.T @ phiA


def check_s6():
    h = 1.5e-7
    s, P, ph = bspline_wall(6, 0.0, 1.0)
    S, w, c, y, phe, fi, fg, dp = maps(ph, P)
    ds = (s[1] - s[0])
    print("S6: ice touching grain, fill 0: max |f_ice - S_g| =", np.max(np.abs(fi - S)),
          "; max f_gas - delta_w(1-S) =", np.max(fg - c), "; gas per wall area =",
          np.sum(fg[(s > -1.5) & (s < 1.5)] - dw * 0) * ds, "h (floor incl.)")
    rng = np.random.default_rng(3)
    mx = 0.0
    for k in range(200):
        gv = rng.uniform(0, 1, 12)
        s, P, ph = bspline_wall(6, gv, 1.0)
        S, w, c, y, phe, fi, fg, dp = maps(ph, P)
        mx = max(mx, np.max(fg - c))
    print("S6: 200 random grain-node values in [0,1] under ice: max (f_gas - delta_w(1-S)) =", mx)
    s, P, ph = bspline_wall(6, 0.0, 0.0)
    S, w, c, y, phe, fi, fg, dp = maps(ph, P)
    print("S6: gas touching grain, fill 0: max f_ice =", fi.max(), "; max|f_gas - (w)| =", np.max(np.abs(fg - w)))
    # S135 comparison: phi_e(S135) - phi_h under ice
    print("S6: S135 departure under ice was 0.5 delta_w =", 0.5 * dw)


def check_s5():
    # no-grain identity with S107 at S = 1 for phi in [-0.3, 1.3]
    phi = np.linspace(-0.3, 1.3, 1601)
    S, w, c, y, phe, fi, fg, dp = maps(phi, np.ones_like(phi))
    ag = da + (1 - da) * clamp01(1 - phi)
    a_s = da + (1 - da) * clamp01(1 - phe / w)
    rv, T, T0 = 2e-6, 201.0, 200.0
    m_new = rho_i * phe + rv * w * a_s; m_old = w * (rho_i * phi + ag * rv)
    C_new = c_i * rho_i * phe + C_g * (w - phe) + c_r * rho_r * (1 - w)
    C_old = c_i * rho_i * w * phi + C_g * w * (1 - phi) + c_r * rho_r * (1 - w)
    k_new = k_i * phe + k_a * (w - phe) + k_r * (1 - w)
    k_old = k_i * w * phi + k_a * w * (1 - phi) + k_r * (1 - w)
    print("S5: S=1, phi in [-0.3,1.3]: max|w-1| =", np.max(np.abs(w - 1)), "; phi_e-phi", np.max(np.abs(phe - phi)),
          "; a_s-a_g", np.max(np.abs(a_s - ag)), "; m_t", np.max(np.abs(m_new - m_old)),
          "; C_v", np.max(np.abs(C_new - C_old)), "; k_v", np.max(np.abs(k_new - k_old)),
          "; dphi_e/dphi - 1", np.max(np.abs(dp - 1)))


def check_s7():
    # storage rate: d m_t/dt by chain rule vs central difference in time along a path
    import mpmath as mp
    mp.mp.dps = 60
    rng = np.random.default_rng(5)
    errs = []
    D = mp.mpf('1e-6'); A = mp.mpf('1e-5'); RI = mp.mpf(919)
    def m_mp(phi, P, rv):
        S = min(max(P, 0), 1); w = D + (1 - D) * S; c = D * (1 - S)
        y = max(min(phi, 1) - S, 0)
        pe = phi - y**2 / (y + c) if y + c > 0 else phi
        a_s = A + (1 - A) * min(max(1 - pe / w, 0), 1)
        return RI * pe + rv * w * a_s
    for k in range(2000):
        P = rng.uniform(0, 1); p0 = rng.uniform(0, 1); r0 = rng.uniform(1e-6, 1e-3)
        pt = rng.uniform(-1, 1); rt = rng.uniform(-1e-3, 1e-3)
        S, w, c, y, phe, fi, fg, dp = maps(np.array(p0), np.array(P))
        a_s = da + (1 - da) * clamp01(1 - phe / w)
        dm = (rho_i - (1 - da) * r0) * dp * pt + w * a_s * rt
        e = mp.mpf('1e-30')
        Pm, p0m, r0m = mp.mpf(P), mp.mpf(p0), mp.mpf(r0)
        fd = (m_mp(p0m + pt * e, Pm, r0m + rt * e) - m_mp(p0m - pt * e, Pm, r0m - rt * e)) / (2 * e)
        errs.append(float(abs(fd - dm)) / (rho_i * abs(pt) + abs(rt)))
    print("S7: chain-rule dm_t/dt vs 60-digit central difference, max err / (rho_i|phi_t|+|rho_v_t|) =", max(errs))
    # sympy on cap branch (a_s clamp inactive): m_t = rho_v w + (rho_i-(1-da)rho_v) phi_e
    t = sp.symbols('t'); Sy, d, dA, ri = sp.symbols('S delta_w delta_a rho_i', positive=True)
    ph = sp.Function('phi')(t); rv = sp.Function('rho_v')(t)
    w = d + (1 - d) * Sy; c = d * (1 - Sy); y = ph - Sy
    pe = ph - y**2 / (y + c)
    a_s = dA + (1 - dA) * (1 - pe / w)
    mt = ri * pe + rv * w * a_s
    dpe = 1 - y * (y + 2 * c) / (y + c)**2
    rhs = (ri - (1 - dA) * rv) * dpe * sp.diff(ph, t) + w * a_s * sp.diff(rv, t)
    print("S7: sympy cap branch d m_t/dt - chain-rule form =", sp.simplify(sp.diff(mt, t) - rhs))


def check_s8():
    h = 1.5e-7
    # ice touching grain, fill 0; then every grain node rises 0 -> 1
    s, P, ph0 = bspline_wall(6, 0.0, 1.0)
    pe0 = maps(ph0, P)[4]
    ds = (s[1] - s[0]) * h
    # only the two grain nodes next to the wall (A=-1,-2) rise 0 -> 1 (deep-grain fill 0 is a fixed point)
    gv = np.zeros(12); gv[[4, 5]] = 1.0   # A = -2, -1 are indices 4, 5 of arange(-6, 6)
    s, P, ph1 = bspline_wall(6, gv, 1.0)
    pe1 = maps(ph1, P)[4]
    dM = rho_i * np.sum(pe1 - pe0) * ds
    reach = np.sum(ph1 - ph0 > 0) * (s[1] - s[0])
    print(f"S8: water stored if the two wall grain nodes rise 0->1: {dM:.3e} kg m^-2 "
          f"= rho_i delta_w x {dM / (rho_i * dw * h):.3f} h ; grain-side reach of the raised phi = {reach:.3f} h ; "
          f"L dM = {L * dM:.3e} J m^-2")
    s, P, ph2 = bspline_wall(6, 1.0, 1.0)
    pe2 = maps(ph2, P)[4]
    S = clamp01(P)
    mk = S < 1 - 1e-6
    print("S8: all grain nodes 0->1, S<1-1e-6: max (phi_e1 - phi_e0)/(delta_w(1-S)) =",
          np.max(((pe2 - pe0) / (dw * (1 - S)))[mk]), "; per grain volume rho_i delta_w =", rho_i * dw, "kg m^-3")
    f = 2 * ph0 * (1 - ph0) * (1 - 2 * ph0)
    print("S8: max |S_g f'(phi_h)| in band at t=0 =", np.max(np.abs(P * f)))
    print("S8: harness fill 0: max |f_ice - I_h| =", np.max(np.abs(pe0 - ph0)))


def check_s9():
    rng = np.random.default_rng(9)
    n = 200000
    phi = rng.uniform(0, 1, n); P = rng.uniform(0, 1, n)
    rv = rng.uniform(1e-7, 4.85e-3, n); T = rng.uniform(193, 274, n); T0 = 233.0
    S, w, c, y, phe, fi, fg, dp = maps(phi, P)
    a_s = da + (1 - da) * clamp01(1 - phe / w)
    m_t = rho_i * phe + rv * w * a_s
    C = c_i * rho_i * phe + C_g * (w - phe) + c_r * rho_r * (1 - w)
    e_t = C * (T - T0) + L * rv * w * a_s
    m_c = rho_i * fi + rv * fg
    Cc = c_i * rho_i * fi + C_g * fg + c_r * rho_r * (1 - fi - fg)
    e_c = Cc * (T - T0) + L * rv * fg
    print("S9: max |m_t - m_c - delta_a rho_v f_ice| / m_scale =",
          np.max(np.abs(m_t - m_c - da * rv * fi)) / rho_i)
    print("S9: max |e_t - e_c - L delta_a rho_v f_ice| =", np.max(np.abs(e_t - e_c - L * da * rv * fi)), "J m^-3",
          "; max L delta_a rho_v f_ice =", np.max(L * da * rv * fi), "; max delta_a rho_v/rho_i =", np.max(da * rv / rho_i))


def check_units():
    import pint
    u = pint.UnitRegistry()
    one = u.dimensionless
    rho_v = 1 * u.kg / u.m**3; rhoi = 919 * u.kg / u.m**3; Tk = 200 * u.K
    phe = 0.5 * one; w = 1 * one; c = 1e-6 * one; y = 0.1 * one; Sg = 0.5 * one
    t = 1 * u.s; J = 1 * u.kg / u.m**2 / u.s; m = 1 * u.m
    print("UNITS: phi_e terms", [str((phe).units), str((y**2 / (y + c)).units)],
          "; f_gas terms", [str((Sg - phe).units), str((c**2 / (y + c)).units)],
          "; G_u", [str((2 * (w - phe - Sg) - w).units)], "; back", [str((c * (c - Sg) / Sg).units)])
    dm = (rhoi - rho_v) * 1 * one / t + w * rho_v / t
    print("UNITS: water", [str((rhoi * phe / t).to_base_units().units), str((J / m).to_base_units().units)],
          "; dm_dt", str(dm.to_base_units().units))


if __name__ == "__main__":
    t0 = time.time()
    for f in [check_s2, check_s3, check_s4, check_s5, check_s6, check_s7, check_s8, check_s9, check_units]:
        f()
    print(f"TOTAL time {time.time() - t0:.2f} s")
