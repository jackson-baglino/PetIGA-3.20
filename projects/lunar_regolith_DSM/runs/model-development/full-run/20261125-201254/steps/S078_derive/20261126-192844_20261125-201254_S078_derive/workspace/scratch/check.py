"""Checks for S078. Each check is self-contained and fast. Run: python scratch/check.py"""
import numpy as np
import sympy as sp

S2 = np.sqrt(2.0)
DA = 1e-5          # delta_a (S071)
WV = 0.16518e-6    # W (S050)
EPSV = 1e-3        # eps_v (S039/S050)
RHOI = 919.0
MW = 2.9915e-26
KB = 1.380649e-23
GIV = 0.109
TLO, THI = 193.15, 273.15


def rho_vs(T):
    # Murphy and Koop 2005 Eq. (7) (claim murphy_2005_322a-c001, via S038/S071)
    p = np.exp(9.550426 - 5723.265 / T + 3.53068 * np.log(T) - 0.00728332 * T)
    return MW * p / (KB * T)


def D_v(T):
    # Massman 1998 at 1 atm (claims massman_1998_f7c2-c001, -c007, via S071)
    return 0.2178e-4 * (T / 273.15) ** 1.81


def ell_k(T, a):
    return np.sqrt(2 * np.pi * MW / (KB * T)) / a * D_v(T)


def eps_rho(T0):
    return 0.01 * GIV * MW / (RHOI * KB * T0 * 24e-6)


def inner_grid():
    eta = np.linspace(-60, 60, 1200001)
    om = 0.5 * (1 + np.tanh(eta / S2))      # 1 - phi0
    pq = 0.25 / np.cosh(eta / S2) ** 2      # phi0 (1 - phi0)
    return eta, 1 - om, om, pq


def thin_constants(q, eta, om, pq):
    from scipy.integrate import cumulative_trapezoid
    i0 = int(np.argmin(abs(eta)))
    integ = om / q
    G = cumulative_trapezoid(-integ, eta, initial=0.0)
    G -= G[i0]
    F = np.trapezoid((1 - integ)[i0:], eta[i0:])
    K = -np.trapezoid(30 * pq ** 2 * (-S2 * pq) * G, eta)
    Z = np.trapezoid(integ[:i0 + 1], eta[:i0 + 1])
    return F, K, F - K, Z


def check_s1():
    # mobility tensor M = a_g I + (1 - a_g) grad(phi) grad(phi)^T / N, N = |grad phi|^2 + (delta_a/W)^2
    rng = np.random.default_rng(1)
    worst_lo, worst_hi = 1.0, -1.0
    for _ in range(20000):
        ph = rng.uniform(-0.3, 1.3)
        ag = DA + (1 - DA) * min(max(1 - ph, 0), 1)
        g = rng.normal(size=3) * 10 ** rng.uniform(-3, 8)
        N = g @ g + (DA / WV) ** 2
        M = ag * np.eye(3) + (1 - ag) * np.outer(g, g) / N
        ev = np.linalg.eigvalsh(M)
        worst_lo = min(worst_lo, ev.min() - ag)
        worst_hi = max(worst_hi, ev.max() - 1)
    gz = np.zeros(3)
    Nz = gz @ gz + (DA / WV) ** 2
    print("S1: min(eig - a_g) = %.1e ; max(eig - 1) = %.1e ; N at grad phi = 0: %.3e m^-2 (finite)" % (worst_lo, worst_hi, Nz))


def check_s2():
    x, y, z = sp.symbols("x y z")
    ph = sp.Function("phi")(x, y, z)
    c = sp.Function("c")(x, y, z)  # c = rho_v T
    ag, dA, W, D, T = sp.symbols("a_g delta_a W D T", positive=True)
    gp = sp.Matrix([ph.diff(v) for v in (x, y, z)])
    gc = sp.Matrix([c.diff(v) for v in (x, y, z)])
    N = (gp.T * gp)[0] + dA ** 2 / W ** 2
    M = ag * sp.eye(3) + (1 - ag) * gp * gp.T / N
    Jt = -(D / T) * M * gc
    Gn = (gp.T * gc)[0] / N
    Jc = sp.Matrix([-(D / T) * (ag * gc[i] + (1 - ag) * gp[i] * Gn) for i in range(3)])
    print("S2: tensor flux - component flux =", sp.simplify(Jt - Jc).T)


def check_s3():
    eta, d = sp.symbols("eta delta", positive=True)
    W = sp.symbols("W", positive=True)
    p0 = (1 - sp.tanh(eta / sp.sqrt(2))) / 2
    dpr = sp.diff(p0, eta) / W  # d phi0 / dr
    proj = dpr ** 2 / (dpr ** 2 + d ** 2 / W ** 2)
    target = 2 * p0 ** 2 * (1 - p0) ** 2 / (2 * p0 ** 2 * (1 - p0) ** 2 + d ** 2)
    diff = sp.simplify((proj - target).rewrite(sp.exp))
    print("S3: projector factor on the tanh profile - 2 phi0^2(1-phi0)^2/(2 phi0^2(1-phi0)^2+delta^2) =", diff)


def check_s4():
    r = sp.symbols("r")
    v, D, u0 = sp.symbols("v D u_0", positive=True)
    p = sp.Function("phi0")(r)
    q = sp.Function("q_e")(r)
    u1p = -(1 + u0) * (v / D) * (1 - p) / q
    flux = D * q * u1p
    lhs = sp.diff(flux, r)
    rhs = (1 + u0) * v * sp.diff(p, r)
    print("S4: d/dr(D q_e u1') - (1+u0) v phi0' =", sp.simplify(lhs - rhs), "; flux at ice side (phi0=1):", sp.simplify(flux.subs(p, 1)))


def check_s5():
    eta, p, om, pq = inner_grid()
    ag = DA + (1 - DA) * om
    F1, K1, a1, Z1 = thin_constants(np.ones_like(p), eta, om, pq)
    proj = 2 * pq ** 2 / (2 * pq ** 2 + DA ** 2)
    qe = ag + (1 - ag) * proj
    Fe, Ke, ae, Ze = thin_constants(qe, eta, om, pq)
    F0, K0, a0, Z0 = thin_constants(ag, eta, om, pq)
    slopes = []
    for dn in (1e-4, 1e-5, 1e-6):
        pr = 2 * pq ** 2 / (2 * pq ** 2 + dn ** 2)
        agz = om  # delta_a = 0 in a_g to isolate the projector effect
        q = agz + (1 - agz) * pr
        slopes.append((a1 - thin_constants(q, eta, om, pq)[2]) / dn)
    print("S5: q=1 (S041): F=%.7f K=%.7f a=%.7f Z=%.4f" % (F1, K1, a1, Z1))
    print("    q_e (delta=delta_a): F=%.7f K=%.7f a_e=%.7f Z=%.4f ; a_k - a_e = %.3e ; pi/4 delta_a = %.3e" % (Fe, Ke, ae, Ze, a1 - ae, np.pi / 4 * DA))
    print("    (a_k - a(delta))/delta for delta=1e-4,1e-5,1e-6:", ["%.4f" % s for s in slopes], "pi/4 = %.4f" % (np.pi / 4))
    print("    no enhancement (q=a_g): a=%.2e Z=%.3f (ice-side vapor drop 16.6x larger than S041)" % (a0, Z0))


def check_s6():
    eta, p, om, pq = inner_grid()
    i0 = int(np.argmin(abs(eta)))
    ag = DA + (1 - DA) * om
    step_g = np.where(eta > 0, 1.0, DA)
    step_i = np.where(eta < 0, 1.0, 0.0)
    step_g[i0] = 0.5 * (1 + DA)   # step value at the jump point (trapezoid rule)
    step_i[i0] = 0.5
    Qx = np.trapezoid(ag - step_g, eta)
    Hx = np.trapezoid(p - step_i, eta)
    print("S6: tangential (surface-diffusion) excess int(a_g - step) = %.1e ; stretching excess int(phi - step) = %.1e" % (Qx, Hx))


def check_s7():
    x, t = sp.symbols("x t")
    ph = sp.Function("phi")(x, t)
    r = sp.Function("rho_v")(x, t)
    T = sp.Function("T")(x, t)
    w = sp.Function("w")(x)
    psi = sp.Function("psi")(x)
    ag = sp.Function("a_g")(x, t)
    C = sp.Function("C")(x, t)
    k = sp.Function("k")(x, t)
    Jx = sp.Function("J_x")(x, t)
    rhoi, L, T0 = sp.symbols("rho_i L_sub T_0")
    Rm = -sp.diff(w * (rhoi * ph + ag * r), t) - sp.diff(psi * Jx, x)
    Re = -sp.diff(C * (T - T0) + L * w * ag * r, t) - sp.diff(-k * sp.diff(T, x) + L * psi * Jx, x)
    comb = sp.simplify(Re - L * Rm - (-sp.diff(C * (T - T0), t) + L * rhoi * sp.diff(w * ph, t) + sp.diff(k * sp.diff(T, x), x)))
    # periodic 1D sample: integral of the flux divergence vanishes
    xs = np.linspace(0, 1, 4097)[:-1]
    ph_n = 0.5 + 0.4 * np.sin(2 * np.pi * xs)
    c_n = 1 + 0.1 * np.cos(4 * np.pi * xs)
    kx = 2 * np.pi * np.fft.fftfreq(xs.size, d=xs[1] - xs[0])
    dx = lambda f: np.real(np.fft.ifft(1j * kx * np.fft.fft(f)))
    agn = DA + (1 - DA) * (1 - ph_n)
    dph, dc = dx(ph_n), dx(c_n)
    N = dph ** 2 + 1e-6   # nondimensional test: regularization 1e-6
    Jn = -(agn * dc + (1 - agn) * dph * dph * dc / N)
    print("S7: (R_e - L R_m) - [conduction + ice latent source] =", comb, "; periodic int d_x J dx = %.1e (scale %.1e)" % (np.sum(dx(Jn)) / xs.size, np.max(abs(Jn))))


def check_s8():
    rng = np.random.default_rng(2)
    worst = np.inf
    for _ in range(20000):
        ph = rng.uniform(0, 1)
        ag = DA + (1 - DA) * (1 - ph)
        g = rng.normal(size=3) * 10 ** rng.uniform(-2, 7)
        M = ag * np.eye(3) + (1 - ag) * np.outer(g, g) / (g @ g + (DA / WV) ** 2)
        A = rng.normal(size=(3, 3))
        H = A @ A.T  # Hessian at an interior minimum: positive semidefinite
        worst = min(worst, np.sum(M * H) / np.trace(H))
    print("S8: min over samples of M:H / tr(H) at a minimum = %.2e (>= delta_a = %.0e)" % (worst, DA))


def check_s9():
    W = WV
    eta_ln = 1.5 * np.log(1 / DA) + 0.5 * np.log(2)
    ct = S2 * W * eta_ln
    out = []
    for lp in (10e-6, 5e-6):
        x = np.linspace(-lp / 2, lp / 2, 2000001)
        a1 = 0.5 * (1 - np.tanh((x - lp / 2) / W / S2))
        a2 = 0.5 * (1 - np.tanh((-x - lp / 2) / W / S2))
        ph = a1 * a2
        dph = np.gradient(ph, x)
        ag = DA + (1 - DA) * (1 - ph)
        g2 = (W * dph) ** 2
        q = ag + (1 - ag) * g2 / (g2 + DA ** 2)
        R = np.trapezoid(1 / q, x)
        out.append((lp, lp - R * DA))
    lkmax = ell_k(THI, 1e-4)
    bound = 0.01 * (10e-6 - ct) / (10e-6 + 2 * lkmax)
    leak = DA * (10e-6 + 2 * lkmax) / (10e-6 - ct)
    lpmin = lambda a: (2 * ell_k(THI, a) * DA + 0.01 * ct) / (0.01 - DA)
    print("S9: ln term = %.4f ; c_t = %.4e m ; numeric shortening: %s" % (eta_ln, ct, ", ".join("%.0f um: %.4e m" % (a * 1e6, b) for a, b in out)))
    print("    ell_kmax = %.4e m ; delta_a upper bound = %.3e ; leak ratio at delta_a=1e-5: %.3e ; thinnest ice with <=1%% leak: %.3e m (alpha=1e-4), %.3e m (alpha=1e-3)" % (lkmax, bound, leak, lpmin(1e-4), lpmin(1e-3)))


def check_s10():
    rv = sp.symbols("rho_v", nonnegative=True)
    ev, er, rs, pt = sp.symbols("epsilon_v epsilon_rho rho_vs phi_t", positive=True)
    G = sp.Max(0, ev * rs / sp.Max(rv, er * rs) - 1) * sp.Max(pt, 0)
    G0 = G.subs(rv, 0)
    print("S10: G_lim(rho_v=0) =", sp.simplify(G0))
    for T0 in (TLO, 233.15, THI):
        e = eps_rho(T0)
        print("     T_0=%.2f: eps_rho=%.3e ; growth fraction kept at rho_v<rho_fl: eps_rho/eps_v=%.3e ; max G_lim/phi_t=%.3e ; rho_fl=%.3e kg/m3 ; round-off level eps_mach rho_i/delta_a=%.2e" % (T0, e, e / EPSV, EPSV / e - 1, e * rho_vs(T0), 2.22e-16 * RHOI / DA))
    # equals unfloored limiter wherever rho_v >= rho_fl
    vals = [float(G.subs({ev: 1e-3, er: 5e-7, rs: 1.0, pt: 1.0, rv: r}) - sp.Max(0, 1e-3 / r - 1)) for r in (5e-7, 1e-6, 1e-4, 2e-3)]
    print("     floored - unfloored at rho_v/rho_vs = 5e-7,1e-6,1e-4,2e-3:", vals)


def check_s11():
    res = []
    for T in (TLO, 233.15, THI):
        d0 = GIV * MW / (RHOI * KB * T)
        e = eps_rho(T) / EPSV
        res.append((T, d0 / ell_k(T, 1.0), 1.266 * e * d0 / ell_k(T, 1.0)))
    print("S11: worst case alpha_c=1: " + " ; ".join("T=%.2f d0/ell_k=%.3e e_neg=%.2e" % r for r in res))


def check_s12():
    m, dw = 5.457, 1e-6
    Ssh = lambda s: (2 * np.minimum(np.maximum(s, 0), 0.5)) ** m * (1 - (2 - 2 * np.maximum(np.minimum(s, 1), 0.5)) ** m / 2)
    inv = lambda p: (2 * np.minimum(p, 0.5)) ** (1 / m) / 2 + 0.5 - (2 - 2 * np.maximum(p, 0.5)) ** (1 / m) / 2
    ps = np.linspace(0.05, 0.95, 181)
    ph = np.linspace(0, 1, 181)
    w = dw + (1 - dw) * Ssh(ps)
    fi, fg = w * ph, w * (1 - ph)
    pw = (fi + fg - dw) / (1 - dw)
    e_ps = np.max(abs(inv(pw) - ps))
    e_ph = np.max(abs(fi / (fi + fg) - ph))
    s = sp.symbols("s", positive=True)
    ms = sp.Rational(5457, 1000)
    lo = sp.simplify(((2 * (sp.Rational(1, 2) * (2 * s) ** ms)) ** (1 / ms) / 2) - s)
    print("S12: round trip on 0.05<=psi_s<=0.95: psi_s err %.1e, phi err %.1e ; exact inverse branch psi_s<=1/2:" % (e_ps, e_ph), lo, "; f_i+f_g+f_r-1 = %.1e" % np.max(abs(fi + fg + (1 - w) - 1)))


def check_s13():
    import pint
    u = pint.UnitRegistry()
    m, s, kg, K, J, W_ = u.m, u.s, u.kg, u.K, u.J, u.W
    rho = 1 * kg / m ** 3
    T = 200 * K
    D = 1e-5 * m ** 2 / s
    gphi = 1 / m
    N = gphi ** 2 + (1e-5 / (1e-7 * m)) ** 2
    Gn = gphi * (rho * T / m) / N
    Jx = (D / T) * (rho * T / m + gphi * Gn)
    phit = 1 / s
    Rm = [rho * phit, (Jx / m)]
    Re = [1e6 * J / m ** 3 / K * K / s, (1 * W_ / m / K * K / m) / m, 3e6 * J / kg * Jx / m]
    Glim = phit
    rfl = 5e-7 * rho
    ct = 1e-7 * m
    tau = 1 * s
    Rphi = [tau * phit, (1e-7 * m) ** 2 * gphi / m]
    print("S13: N:", N.to_base_units().units, "; G_n:", Gn.to_base_units().units, "; J:", Jx.to_base_units().units,
          "; R_m terms equal:", len({str(q.to_base_units().units) for q in Rm}) == 1, Rm[0].to_base_units().units,
          "; R_e terms equal:", len({str(q.to_base_units().units) for q in Re}) == 1,
          "; R_phi terms dimensionless:", all(q.to_base_units().dimensionless for q in Rphi),
          "; G_lim:", Glim.units, "; Max(rho_v, rho_fl) units match:", rho.dimensionality == rfl.dimensionality, "; c_t:", ct.units)


RESULT = None


def build_result():
    F = "(x, y, z, t)"
    ph, rv, T, ps = "phi" + F, "rho_v" + F, "T" + F, "psi_s" + F
    d = lambda f, v: "Derivative(%s, %s)" % (f, v)
    S = "S_sh(%s)" % ps
    w = "w_wt" + F
    ag = "a_g(%s)" % ph
    cT = "%s*%s" % (rv, T)
    Dv = "D_v(%s)" % T
    rvs = "rho_vs(%s)" % T
    X = ("x", "y", "z")
    E = []
    E.append("%s - (2*Min(Max(%s, 0), 1/2))**m_sh*(1 - (2 - 2*Max(Min(%s, 1), 1/2))**m_sh/2)" % (S, ps, ps))
    E.append("%s - (delta_w + (1 - delta_w)*%s)" % (w, S))
    E.append("%s - (delta_a + (1 - delta_a)*Min(Max(1 - %s, 0), 1))" % (ag, ph))
    E.append("N_pr%s - (%s + delta_a**2/W**2)" % (F, " + ".join(d(ph, v) + "**2" for v in X)))
    E.append("G_n%s - (%s)/N_pr%s" % (F, " + ".join("%s*%s" % (d(ph, v), d(cT, v)) for v in X), F))
    for v in X:
        E.append("J_%s%s + %s*(%s*%s + (1 - %s)*%s*G_n%s)/%s" % (v, F, Dv, ag, d(cT, v), ag, d(ph, v), F, T))
    E.append("k_v%s - (k_i*%s*%s + k_a*%s*(1 - %s) + k_r*(1 - %s))" % (F, w, ph, w, ph, w))
    E.append("C_v%s - (c_i*rho_i*%s*%s + C_g*%s*(1 - %s) + c_r*rho_r*(1 - %s))" % (F, w, ph, w, ph, w))
    E.append("U_s%s - (%s/%s - 1)" % (F, rv, rvs))
    E.append("rho_fl(%s) - eps_rho*%s" % (T, rvs))
    E.append("G_lim%s - Max(0, eps_v*%s/Max(%s, rho_fl(%s)) - 1)*Max(%s, 0)" % (F, rvs, rv, T, d(ph, "t")))
    E.append("s_bar%s - Min(Max(lam_c(%s)*U_s%s, -s_cap), s_cap)" % (F, T, F))
    sb = "s_bar" + F
    E.append("tau_phi%s - tau_S041(%s)/(1 + 1.9582*%s**2 - 7.5986*%s**4 + 24.7965*%s**6 - 34.8477*%s**8)" % (F, T, sb, sb, sb, sb))
    E.append("lam_c(%s) - 2**(1/2)*W*rho_i*k_B*%s/(6*gamma_iv*m_w)" % (T, T))
    E.append("tau_S041(%s) - W**2*rho_i*k_B*%s*(rho_i*(6.283185307179586*m_w/(k_B*%s))**(1/2)/alpha_c + a_e*(rho_i - %s)*W/%s)/(%s*gamma_iv*m_w)" % (T, T, T, rvs, Dv, rvs))
    E.append("a_e - (0.5539003 - 0.7853982*delta_a)")
    E.append("%s - pore_mask(x, y, z) - %s" % (ps, " - ".join("Derivative(ell_s**2*%s, %s)" % (d(ps, v), v) for v in X)))
    gpsi = "(%s)**(1/2)" % " + ".join(d(S, v) + "**2" for v in X)
    E.append("%s*tau_phi%s*(%s + G_lim%s) - %s + 2*%s*%s*(1 - %s)*(1 - 2*%s) - 30*%s*lam_c(%s)*%s**2*(1 - %s)**2*U_s%s - 2**(1/2)*W*cos_theta*%s*(1 - %s)*%s" % (
        w, F, d(ph, "t"), F, " - ".join("Derivative(W**2*%s*%s, %s)" % (S, d(ph, v), v) for v in X), S, ph, ph, ph, S, T, ph, ph, F, ph, ph, gpsi))
    E.append("-Derivative(%s*(rho_i*%s + %s*%s), t) - %s" % (w, ph, ag, rv, " - ".join("Derivative(%s*J_%s%s, %s)" % (S, v, F, v) for v in X)))
    E.append("-Derivative(C_v%s*(%s - T_0) + L_sub*%s*%s*%s, t) - %s" % (F, T, w, ag, rv, " - ".join("Derivative(-k_v%s*%s + L_sub*%s*J_%s%s, %s)" % (F, d(T, v), S, v, F, v) for v in X)))
    E.append("f_i%s - %s*%s" % (F, w, ph))
    E.append("f_g%s - %s*(1 - %s)" % (F, w, ph))
    E.append("f_r%s - (1 - %s)" % (F, w))
    E.append("p_w%s - (f_i%s + f_g%s - delta_w)/(1 - delta_w)" % (F, F, F))
    pw = "p_w" + F
    E.append("%s - ((2*Min(%s, 1/2))**(1/m_sh)/2 + 1/2 - (2 - 2*Max(%s, 1/2))**(1/m_sh)/2)" % (ps, pw, pw))
    E.append("%s - f_i%s/(f_i%s + f_g%s)" % (ph, F, F, F))
    E.append("T_out%s - %s" % (F, T))
    E.append("rho_out%s - %s" % (F, rv))
    E.append("phi_0(x, y, z) - Min(1, f_ice0(x, y, z)/%s)" % w)
    E.append("ln_t - (1.5*ln_ida + 0.34657359)")
    E.append("c_t - 2**(1/2)*W*ln_t")
    E.append("ell_kmax - 2.506628274631*(m_w/(k_B*T_hi))**(1/2)*D_v(T_hi)/alpha_cmin")
    E.append("delta_a - eps_leak*(ell_p - c_t)/(ell_p + 2*ell_kmax)")
    E.append("eps_mach*rho_i/rho_vs(T_lo) - delta_a")
    E.append("eps_rho - 0.01*gamma_iv*m_w/(rho_i*k_B*T_0*R_ref)")
    E.append("e_lim - eps_rho/eps_v")
    E.append("ell_kmin - 2.506628274631*(m_w/(k_B*T_lo))**(1/2)*D_v(T_lo)")
    E.append("e_neg - 1.266*e_lim*gamma_iv*m_w/(rho_i*k_B*T_lo*ell_kmin)")
    E.append("da_e - 0.7853982*delta_a")
    return "(" + ", ".join(E) + ")"


DECLARED_FUNCS = ["phi", "rho_v", "T", "psi_s", "S_sh", "w_wt", "a_g", "N_pr", "G_n", "J_x", "J_y", "J_z", "k_v", "C_v", "U_s",
                  "rho_fl", "G_lim", "s_bar", "tau_phi", "lam_c", "tau_S041", "D_v", "rho_vs", "pore_mask", "f_i", "f_g", "f_r", "p_w",
                  "T_out", "rho_out", "phi_0", "f_ice0"]
DECLARED_SYMS = ["x", "y", "z", "t", "m_sh", "delta_w", "delta_a", "W", "k_i", "k_a", "k_r", "c_i", "rho_i", "C_g", "c_r", "rho_r",
                 "eps_rho", "eps_v", "s_cap", "k_B", "gamma_iv", "m_w", "alpha_c", "a_e", "ell_s", "cos_theta", "T_0", "L_sub",
                 "ln_t", "ln_ida", "c_t", "ell_kmax", "T_hi", "alpha_cmin", "eps_leak", "ell_p", "eps_mach", "T_lo", "R_ref",
                 "e_lim", "ell_kmin", "e_neg", "da_e"]


def check_result():
    s = build_result()
    loc = {n: sp.Function(n) for n in DECLARED_FUNCS}
    loc.update({n: sp.Symbol(n) for n in DECLARED_SYMS})
    loc.update({"Derivative": sp.Derivative, "Max": sp.Max, "Min": sp.Min})
    expr = sp.Tuple(*sp.parse_expr(s, local_dict=loc, evaluate=False))
    syms = {str(a) for a in expr.free_symbols}
    funcs = {type(f).__name__ for f in expr.atoms(sp.core.function.AppliedUndef)}
    und = sorted((syms - set(DECLARED_SYMS)) | (funcs - set(DECLARED_FUNCS)))
    import re
    bad = re.findall(r"(?<![A-Za-z_])(e|E|pi|I|S|N|O|Q|ln|log|exp)(?![A-Za-z_0-9(])", s)
    print("RESULT: entries %d ; chars %d (< 6000: %s) ; undeclared: %s ; reserved bare names: %s" % (len(expr), len(s), len(s) < 6000, und, bad))
    with open("scratch/result_expr.txt", "w") as f:
        f.write(s)


if __name__ == "__main__":
    for fn in (check_s1, check_s2, check_s3, check_s4, check_s5, check_s6, check_s7, check_s8, check_s9, check_s10, check_s11, check_s12, check_s13, check_result):
        fn()
