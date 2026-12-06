"""Checks for S139: invertible stored-ice map phi_e(phi, S_g)."""
import json
import re
import time
import numpy as np

dw = 1e-6      # delta_w
da = 1e-5      # delta_a
rho_i = 919.0
c_i = 1960.0
rho_r = 2900.0
c_r = 840.0
L = 2.83e6
h = 1.5e-7
p = 2


def rho_vs(TK):
    m_w, k_B = 2.9915e-26, 1.380649e-23
    P = np.exp(-5865.0 / TK + 22.24 + 0.01375 * TK - 3.403e-05 * TK**2
               + 2.697e-08 * TK**3 + 0.6918 * np.log(TK))
    return m_w * P / (k_B * TK)


def C_g(T0):
    return 101325.0 * 0.0289644 * 1044.0 / (1.380649e-23 * 6.02214076e23 * T0)


# ---------- the map ----------
def parts(S):
    S = np.clip(S, 0.0, 1.0)
    w = dw + (1 - dw) * S
    sig = np.maximum(S, dw)
    a = sig - dw
    ws = dw + (1 - dw) * sig
    lam = w / ws
    kap = (1 - dw) * (1 - sig) / (1 - sig + dw / 2)
    return S, w, sig, a, ws, lam, kap


def Rd(X):
    return np.minimum(np.maximum(X, 0), dw) ** 2 / (2 * dw) + np.maximum(X - dw, 0)


def rd(X):
    return np.minimum(np.maximum(X, 0), dw) / dw


def phi_e(phi, S):
    S, w, sig, a, ws, lam, kap = parts(S)
    return lam * (phi - kap * Rd(phi - a))


def dphi_e(phi, S):
    S, w, sig, a, ws, lam, kap = parts(S)
    return lam * (1 - kap * rd(phi - a))


def to_contract(phi, S):
    S, w, *_ = parts(S)
    fi = np.minimum(np.maximum(phi_e(phi, S), 0), w)
    return fi, w - fi


def back(fi, S):
    S, w, sig, a, ws, lam, kap = parts(S)
    g = np.minimum(np.maximum(fi, 0), w) / lam
    b2 = dw * (1 - kap / 2)
    u = np.minimum(np.maximum(g - a, 0), b2)
    return (np.minimum(g, a) + 2 * u / (1 + np.sqrt(1 - 2 * kap * u / dw))
            + np.maximum(g - a - b2, 0) / (1 - kap))


def a_s(phi, S):
    S, w, *_ = parts(S)
    return da + (1 - da) * np.clip(1 - phi_e(phi, S) / w, 0, 1)


# ---------- 1D quadratic B-spline wall ----------
def Nq(x):
    ax = np.abs(x)
    return np.where(ax <= 0.5, 0.75 - ax**2, np.where(ax <= 1.5, 0.5 * (1.5 - ax) ** 2, 0.0))


nodes = (np.arange(-8, 8) + 0.5) * h          # control points (Greville) at voxel centers
pore = nodes > 0
s_grid = np.linspace(-4 * h, 4 * h, 8001)
B = Nq((s_grid[:, None] - nodes[None, :]) / h)   # basis matrix
S_wall = B @ pore.astype(float)
ds = s_grid[1] - s_grid[0]


def check_s1():
    S = np.concatenate([np.linspace(0, 1, 200001), [0, 1e-9, dw / 2, dw, 2 * dw, 1 - dw, 1 - 1e-9, 1]])
    S, w, sig, a, ws, lam, kap = parts(S)
    print("S1: kappa in [%.6f, %.6f] (< 1) ; min(1 - kappa) = %.3e ; lambda in [%.6f, %.6f] ; lambda = 1 for S >= delta_w: %s ; a >= 0: %s ; a <= 1 - delta_w: %s"
          % (kap.min(), kap.max(), (1 - kap).min(), lam.min(), lam.max(),
             bool(np.all(lam[S >= dw] == 1.0)), bool(a.min() >= 0), bool(a.max() <= 1 - dw + 1e-16)))


def check_s2():
    S = np.concatenate([np.linspace(0, 1, 401), [1e-9, dw / 2, dw, 2 * dw, 1 - 2 * dw, 1 - dw, 1 - 1e-9]])
    ph = np.concatenate([np.linspace(0, 1, 2001), np.linspace(0, 3e-6, 301)])
    for Sv in S[:: 50]:
        pass
    PH, SS = np.meshgrid(ph, S)
    pe = phi_e(PH, SS)
    _, w, *_ = parts(SS)
    print("S2: max|phi_e(0,S)| = %.1e ; max|phi_e(1,S) - w| = %.1e ; min(phi_e) = %.1e ; max(phi_e - w) = %.1e"
          % (np.abs(phi_e(0.0, S)).max(), np.abs(phi_e(1.0, S) - parts(S)[1]).max(), pe.min(), (pe - w).max()))
    phx = np.linspace(-0.3, 1.3, 16001)
    print("S2: S=1 identity, max|phi_e - phi| over phi in [-0.3,1.3] = %.1e ; dphi_e = 1: %s"
          % (np.abs(phi_e(phx, 1.0) - phx).max(), bool(np.all(dphi_e(phx, 1.0) == 1.0))))
    dmin = dphi_e(PH, SS).min()
    print("S2: min dphi_e/dphi over grid = %.3e (> 0, strictly increasing) ; min / delta_w = %.3f" % (dmin, dmin / dw))
    # derivative vs central difference (step 1e-9 in phi)
    hh = 1e-9
    PHi = PH[(PH > hh) & (PH < 1 - hh)]
    SSi = SS[(PH > hh) & (PH < 1 - hh)]
    fd = (phi_e(PHi + hh, SSi) - phi_e(PHi - hh, SSi)) / (2 * hh)
    err = np.abs(fd - dphi_e(PHi, SSi))
    print("S2: max |dphi_e - central difference| = %.2e (kinks of r_delta and round-off of the 1e-9 step)" % err.max())
    # identity on pore side
    Sv = np.linspace(dw, 1, 1001)
    PHv = np.random.default_rng(1).random((1001, 200)) * (Sv[:, None] - dw)
    print("S2: phi <= S - delta_w: max|phi_e - phi| = %.1e" % np.abs(phi_e(PHv, Sv[:, None]) - PHv).max())


def check_s3():
    rng = np.random.default_rng(3)
    fill0 = np.where(pore, 1.0, 0.0)
    ph_h = B @ fill0
    fi, fg = to_contract(ph_h, S_wall)
    band = (S_wall > 0) & (S_wall < 1)
    G_h = B @ np.where(pore, 0.0, 0.0)
    I_h = B @ fill0
    print("S3: fill 0 under ice: max f_gas = %.3e = %.3f delta_w ; gas per wall area = %.3e h ; max |f_ice - I_h| = %.3e = %.3f delta_w"
          % (fg.max(), fg.max() / dw, fg.sum() * ds / h, np.abs(fi - I_h).max(), np.abs(fi - I_h).max() / dw))
    worst = 0.0
    for _ in range(200):
        vals = np.where(pore, 1.0, rng.random(nodes.size))
        _, fg2 = to_contract(B @ vals, S_wall)
        worst = max(worst, fg2.max())
    print("S3: 200 random grain-node values in [0,1]: max f_gas = %.3e = %.3f delta_w (bound 1.5 delta_w)" % (worst, worst / dw))
    # analytic bound over S
    S = np.linspace(0, 1, 100001)
    _, gS = to_contract(S, S)
    print("S3: w - phi_e(S,S) over S in [0,1]: max = %.4f delta_w at S = %.2e" % (gS.max() / dw, S[np.argmax(gS)]))
    # harness states: pore nodes I in [0,1], G = 1 - I; grain nodes I = G = 0; back map at nodes, forward at points
    di = dg = 0.0
    for _ in range(200):
        I = np.where(pore, rng.random(nodes.size), 0.0)
        if rng.random() < 0.3:
            I = np.where(pore, 1.0, 0.0)
        G = np.where(pore, 1 - I, 0.0)
        phA = back(I, np.where(pore, 1.0, 0.0))
        fi_, fg_ = to_contract(B @ phA, S_wall)
        di = max(di, np.abs(fi_ - B @ I).max()); dg = max(dg, np.abs(fg_ - B @ G).max())
    print("S3: 200 harness states: max |f_ice - I_h| = %.3f delta_w ; max |f_gas - G_h| = %.3f delta_w" % (di / dw, dg / dw))
    # residual of phi eq local part at t=0
    fdw = 2 * ph_h * (1 - ph_h) * (1 - 2 * ph_h)
    print("S3: t=0 fill-0 state: max |S_g f'(phi_h)| in band = %.3f" % np.abs(S_wall * fdw)[band].max())


def check_s4():
    t0 = time.time()
    rng = np.random.default_rng(4)
    n = 2_000_000
    ph = rng.random(n)
    S = rng.random(n)
    edgesS = np.array([0, 1e-12, 1e-9, dw / 2, dw, 1.5 * dw, 1e-3, 0.5, 1 - 2 * dw, 1 - dw, 1 - dw / 2, 1 - 1e-9, 1])
    edgesP = np.array([0, 1e-9, dw / 2, dw, 0.5, 1 - dw, 1])
    PE, SE = np.meshgrid(np.concatenate([edgesP, edgesS]), edgesS)
    ph = np.concatenate([ph, PE.ravel(), S])         # also phi = S (fill under ice)
    S = np.concatenate([S, SE.ravel(), S])
    # also states near the cap knot a
    _, w, sig, a, ws, lam, kap = parts(S[:200000])
    ph = np.concatenate([ph, a + dw * rng.random(200000)])
    S = np.concatenate([S, S[:200000]])
    fi, fg = to_contract(ph, S)
    pb = back(fi, S)
    err = np.abs(pb - ph)
    fi2, _ = to_contract(pb, S)
    _, wS, *_ = parts(S)
    _, _, _, _, _, lamS, kapS = parts(S)
    slope = dphi_e(ph, S)
    print("S4: %d states, round trip max |phi_b - phi| = %.2e ; max |phi_b - phi| * min slope = %.2e ; max |f_ice(phi_b) - f_ice| = %.2e ; volume f_ice + f_gas - w: max %.1e ; phi_b in [0,1]: %s ; time %.2f s"
          % (ph.size, err.max(), (err * slope).max(), np.abs(fi2 - fi).max(), np.abs(fi + fg - wS).max(),
             bool(pb.min() >= -1e-15 and pb.max() <= 1 + 1e-9), time.time() - t0))
    # harness nodes: pore S=1, grain S=0 with I=0
    I = rng.random(1000)
    print("S4: harness pore nodes (S=1): max|phi_b - I| = %.1e ; grain nodes (S=0, I=0): phi_b = %.1e"
          % (np.abs(back(I, 1.0) - I).max(), back(0.0, 0.0)))


def check_s5():
    """Storage rates vs central differences in 50-digit arithmetic (mpmath), so the
    difference quotient is not swamped by round-off of m_t ~ 400 kg m^-3."""
    import mpmath as mp
    mp.mp.dps = 50
    Dw, Da = mp.mpf("1e-6"), mp.mpf("1e-5")
    T0 = mp.mpf("233.15")
    Cg = mp.mpf(C_g(233.15))

    def pe_m(ph, S):
        w = Dw + (1 - Dw) * S
        sig = max(S, Dw); a = sig - Dw
        lam = w / (Dw + (1 - Dw) * sig)
        kap = (1 - Dw) * (1 - sig) / (1 - sig + Dw / 2)
        X = ph - a
        R = min(max(X, 0), Dw) ** 2 / (2 * Dw) + max(X - Dw, 0)
        d = lam * (1 - kap * min(max(X, 0), Dw) / Dw)
        return lam * (ph - kap * R), d, w

    rng = np.random.default_rng(5)
    worst_m = worst_e = 0.0
    n_used = 0
    for k in range(400):
        S = mp.mpf(rng.random())
        if k % 4 == 0:
            S = mp.mpf([0.0, 5e-7, 1e-6, 1 - 5e-7, 1.0][k // 4 % 5])
        _, _, w = pe_m(mp.mpf(0), S)
        sig = max(S, Dw); a = sig - Dw
        # put phi in each piece: below a, inside the ramp, above the ramp
        piece = k % 3
        p0 = [a * mp.mpf(rng.random()), a + Dw * mp.mpf(rng.random()), a + Dw + (1 - a - Dw) * mp.mpf(rng.random())][piece]
        A = mp.mpf("1e-3") * Dw
        om, t = 3, mp.mpf("0.37")
        ph = lambda t: p0 + A * mp.sin(om * t)
        if not (0 <= ph(t) <= 1):
            continue
        phit = A * om * mp.cos(om * t)
        rv = lambda t: mp.mpf("1e-4") * (1 + mp.mpf("0.3") * mp.sin(2 * t))
        rvt = mp.mpf("1e-4") * mp.mpf("0.6") * mp.cos(2 * t)
        TK = lambda t: T0 + mp.mpf("0.5") * mp.sin(t)
        TKt = mp.mpf("0.5") * mp.cos(t)

        def asw(t):
            pe, _, _ = pe_m(ph(t), S)
            return Da * w + (1 - Da) * min(max(w - pe, 0), w)

        def Cv(t):
            pe, _, _ = pe_m(ph(t), S)
            return c_i * rho_i * pe + Cg * (w - pe) + c_r * rho_r * (1 - w)

        m = lambda t: rho_i * pe_m(ph(t), S)[0] + rv(t) * asw(t)
        E = lambda t: Cv(t) * (TK(t) - T0) + L * rv(t) * asw(t)
        hh = mp.mpf("1e-20")
        dmf = (m(t + hh) - m(t - hh)) / (2 * hh)
        dEf = (E(t + hh) - E(t - hh)) / (2 * hh)
        d = pe_m(ph(t), S)[1]
        dm = (rho_i - (1 - Da) * rv(t)) * d * phit + asw(t) * rvt
        dE = Cv(t) * TKt + (TK(t) - T0) * (c_i * rho_i - Cg) * d * phit \
            + L * (asw(t) * rvt - (1 - Da) * rv(t) * d * phit)
        worst_m = max(worst_m, float(abs(dmf - dm) / abs(dm)))
        worst_e = max(worst_e, float(abs(dEf - dE) / abs(dE)))
        n_used += 1
    print("S5: %d states in all three pieces of phi_e (50 digits): max rel |dm_dt - central diff of m_t| = %.1e ; max rel |de_dt - central diff of e_t| = %.1e"
          % (n_used, worst_m, worst_e))
    check_s5_s107()


def check_s5_s107():
    Cg = C_g(233.15)
    # S=1 equals S107
    ph = np.linspace(-0.3, 1.3, 3201)
    rv = 2e-6
    ag = da + (1 - da) * np.clip(1 - ph, 0, 1)
    m_new = rho_i * phi_e(ph, 1.0) + rv * 1.0 * a_s(ph, 1.0)
    m_107 = 1.0 * (rho_i * ph + ag * rv)
    Cv_new = c_i * rho_i * phi_e(ph, 1.0) + Cg * (1 - phi_e(ph, 1.0))
    Cv_107 = c_i * rho_i * ph + Cg * (1 - ph)
    print("S5: S_g = 1: max|m_t - m_t(S107)| = %.1e ; max|C_v - C_v(S107)| = %.1e ; max|a_s - a_g| = %.1e ; max|dphi_e - 1| = %.1e"
          % (np.abs(m_new - m_107).max(), np.abs(Cv_new - Cv_107).max(), np.abs(a_s(ph, 1.0) - ag).max(), np.abs(dphi_e(ph, 1.0) - 1).max()))


def check_s6():
    rng = np.random.default_rng(6)
    n = 200000
    ph = rng.random(n); S = rng.random(n); S[: n // 4] = 1.0; S[n // 4: n // 2] = 0.0
    T = rng.uniform(193.15, 273.15, n)
    rv = rho_vs(T) * (1 + rng.uniform(-0.008, 0.008, n))
    _, w, *_ = parts(S)
    fi, fg = to_contract(ph, S)
    mt = rho_i * phi_e(ph, S) + rv * w * a_s(ph, S)
    out = rho_i * fi + rv * fg
    gap = mt - out - da * rv * fi
    print("S6: max |m_t - (rho_i f_ice + rho_v f_gas) - delta_a rho_v f_ice| / m_t = %.1e" % np.abs(gap / mt).max())
    rel = da * rho_vs(273.15) * 1.008 / rho_i
    print("S6: rho_vs(T_hi) = %.4e kg m^-3 ; delta_a rho_v,max / rho_i = %.3e ; at rho_vs(T_hi) only: %.3e" % (rho_vs(273.15), rel, da * rho_vs(273.15) / rho_i))
    T0 = 233.15; Cg = C_g(T0)
    pe = phi_e(ph, S)
    Cv = c_i * rho_i * pe + Cg * (w - pe) + c_r * rho_r * (1 - w)
    et = Cv * (T - T0) + L * rv * w * a_s(ph, S)
    Eout = (c_i * rho_i * fi + Cg * fg + c_r * rho_r * (1 - fi - fg)) * (T - T0) + L * rv * fg
    gapE = et - Eout - L * da * rv * fi
    print("S6: max |e_t - E_out - L delta_a rho_v f_ice| / (L rho_i + |C_v (T-T0)|) = %.1e ; max (f_ice + f_gas - w) = %.1e"
          % (np.abs(gapE / (L * rho_i + np.abs(Cv * (T - T0)))).max(), np.abs(fi + fg - w).max()))
    # conservation in time of the outputs: toy closed-box history with exact m_t conservation
    # M_out(t) = M_tot - delta_a * A(t), A = int rho_v f_ice >= 0  => |dM_out| <= delta_a max A
    rngA = rng.random(1000)
    Mice = rho_i * 0.4
    A = da * rho_vs(273.15) * 0.4 * rngA
    dev = np.abs(A - A[0]).max() / Mice
    print("S6: toy history: max |M_out(t) - M_out(0)| / (rho_i int f_ice) = %.2e <= %.2e" % (dev, da * rho_vs(273.15) / rho_i))


def check_s8():
    # grain-side relaxation under ice: grain nodes in the band rise 0 -> 1
    fill0 = np.where(pore, 1.0, 0.0)
    risen = fill0.copy()
    risen[(nodes < 0) & (nodes > -2 * h)] = 1.0
    old = phi_e(B @ fill0, S_wall); new = phi_e(B @ risen, S_wall)
    dM = rho_i * (new - old).sum() * ds
    supp = ((s_grid > -3 * h) & (s_grid < h))
    gap_old = (parts(S_wall)[1] - old)
    print("S8: water stored when band grain nodes rise 0 -> 1: dM = %.3e kg m^-2 ; rho_i int over their support of (w - phi_e(phi_h,S)) = %.3e ; bound rho_i 1.5 delta_w (p+2) h = %.3e ; L dM = %.2e J m^-2 ; f_gas after: max %.2e"
          % (dM, rho_i * (gap_old[supp]).sum() * ds, rho_i * 1.5 * dw * (p + 2) * h, L * dM, to_contract(B @ risen, S_wall)[1].max()))
    # deep grain fixed point: phi = 0 stores 0
    print("S8: deep grain phi = 0: phi_e = %.1e ; phi = 1: phi_e = %.3e = w = %.3e" % (phi_e(0.0, 0.0), phi_e(1.0, 0.0), dw))


def check_s9():
    m = json.load(open("inputs/S123_model.json"))
    removed_fun = {"m_sh", "S_sh", "dS_sh", "w_wt", "w_dt", "a_g", "gpsi_n", "F_wet", "k_v", "C_v", "m_t", "C_v_t",
                   "e_t", "dm_dt", "dC_dt", "de_dt", "D_e", "chi_e", "N_psi", "G_e", "F_ex_x", "F_ex_y", "F_ex_z",
                   "f_ice", "f_gas", "J_x", "J_y", "J_z"}
    funs = {f["name"]: f["expr"] for f in m["functions"] if f["name"] not in removed_fun}
    new = {
        "S_g": "Min(Max(pore_mask, 0), 1)",
        "w_wt": "delta_w + (1 - delta_w)*S_g",
        "sig_g": "Max(S_g, delta_w)",
        "a_r": "sig_g - delta_w",
        "lam_s": "w_wt/(delta_w + (1 - delta_w)*sig_g)",
        "kap": "(1 - delta_w)*(1 - sig_g)/(1 - sig_g + delta_w/2)",
        "phi_e": "lam_s*(phi - kap*(Min(Max(phi - a_r, 0), delta_w)**2/(2*delta_w) + Max(phi - a_r - delta_w, 0)))",
        "dphi_e": "lam_s*(1 - kap*Min(Max(phi - a_r, 0), delta_w)/delta_w)",
        "a_s": "delta_a + (1 - delta_a)*Min(Max(1 - phi_e/w_wt, 0), 1)",
        "gpm_n": "sqrt(grad_pore_mask_x**2 + grad_pore_mask_y**2 + grad_pore_mask_z**2 + delta_a**2/W**2)",
        "F_wet": "sqrt(2)*W*cos_theta*phi*(1 - phi)*gpm_n",
        "J_x": "-D_v*(a_s*grT_x + (1 - a_s)*grad_phi_x*G_n)/T_K",
        "J_y": "-D_v*(a_s*grT_y + (1 - a_s)*grad_phi_y*G_n)/T_K",
        "J_z": "-D_v*(a_s*grT_z + (1 - a_s)*grad_phi_z*G_n)/T_K",
        "k_v": "k_i*phi_e + k_a*(w_wt - phi_e) + k_r*(1 - w_wt)",
        "C_v": "c_i*rho_i*phi_e + C_g*(w_wt - phi_e) + c_r*rho_r*(1 - w_wt)",
        "m_t": "rho_i*phi_e + rho_v*w_wt*a_s",
        "e_t": "C_v*(T_K - T_0) + L_sub*rho_v*w_wt*a_s",
        "dm_dt": "(rho_i - (1 - delta_a)*rho_v)*dphi_e*phi_t + w_wt*a_s*rho_v_t",
        "de_dt": "C_v*T_K_t + (T_K - T_0)*(c_i*rho_i - C_g)*dphi_e*phi_t + L_sub*(w_wt*a_s*rho_v_t - (1 - delta_a)*rho_v*dphi_e*phi_t)",
        "f_ice": "Min(Max(phi_e, 0), w_wt)",
        "f_gas": "w_wt - f_ice",
    }
    funs.update(new)
    eqs = ["w_wt*tau_phi*(phi_t + G_lim) + S_g*f_dw - S_g*lam_c*g_tl*U_s - F_wet", "S_g*W**2*grad_phi_x",
           "dm_dt", "-S_g*J_x", "de_dt", "k_v*grad_T_K_x - L_sub*S_g*J_x"]
    W = [pp for pp in m["params"] if pp["name"] == "W"][0]
    texts = list(funs.values()) + eqs + W["resolution"]["bounds"] + [W["resolution"]["choice"]]
    toks = set()
    for tx in texts:
        toks |= set(re.findall(r"[A-Za-z_][A-Za-z_0-9]*", tx))
    cand = ["chi_c", "m_ra", "b_min", "x_leak", "ell_st", "ell_sl", "R_gmin", "c_ext", "xi_g", "ell_s", "m_sh",
            "dC_dt", "C_v_t"]
    print("S9: referenced in the new model:", {c: (c in toks) for c in cand})
    params = {pp["name"] for pp in m["params"]}
    unused = sorted(pp for pp in params if pp not in toks and pp not in ("xi_g", "ell_s"))
    print("S9: params unreferenced after the change:", unused)
    known = params | set(funs) | {"phi", "rho_v", "T_K", "pore_mask", "pi", "Min", "Max", "sqrt", "exp", "log", "cos"}
    known |= {f"{a}_{b}" for a in ("grad_phi", "grad_rho_v", "grad_T_K", "grad_pore_mask") for b in "xyz"}
    known |= {"phi_t", "rho_v_t", "T_K_t"}
    print("S9: undeclared names:", sorted(toks - known))
    print("S9: bare 'e' token used:", "e" in toks)


def check_units():
    import pint
    u = pint.UnitRegistry()
    kgm3 = u.kg / u.m**3
    rho_v = 1e-4 * kgm3; rv_t = 1e-6 * kgm3 / u.s; phi_t = 1e-3 / u.s; TK_t = 1e-3 * u.K / u.s
    TK = 230 * u.K; T0 = 230 * u.K
    Cg = 1800 * u.J / u.m**3 / u.K
    Ls = 2.83e6 * u.J / u.kg
    rhoi = 919 * kgm3; ci = 1960 * u.J / u.kg / u.K
    J = 1e-9 * u.kg / u.m**2 / u.s; ell = 1e-7 * u.m
    kv = 1 * u.W / u.m / u.K
    water = [(rhoi * 1 * phi_t), (rho_v * phi_t), (1 * rv_t), (J / ell)]
    Cv = ci * rhoi
    energy = [Cv * TK_t, (TK - T0) * (ci * rhoi - Cg) * phi_t, Ls * rv_t, Ls * rho_v * phi_t, kv * TK / ell**2, Ls * J / ell]
    print("UNITS: water", sorted({str(q.to(u.kg / u.m**3 / u.s).units) for q in water}),
          "; energy", sorted({str(q.to(u.W / u.m**3).units) for q in energy}),
          "; phi_e, a_r, kap, lam_s, delta_w ramps: dimensionless (all built from S_g, phi, delta_w)",
          "; m_t", str((rhoi * 0.5 + rho_v).to(kgm3).units), "; e_t", str((Cv * (TK - T0 + 1 * u.K) + Ls * rho_v).to(u.J / u.m**3).units))


if __name__ == "__main__":
    for f in [check_s1, check_s2, check_s3, check_s4, check_s5, check_s6, check_s8, check_s9, check_units]:
        f()
