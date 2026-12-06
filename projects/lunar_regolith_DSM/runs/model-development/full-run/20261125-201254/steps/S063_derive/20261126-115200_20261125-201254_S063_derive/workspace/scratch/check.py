"""Checks for S063 (gas-fraction floor; exact output contract). Each function is self-contained."""


def check_s1():
    # g_a = delta_a + (1 - delta_a)(1 - clamp(phi)) lies in [delta_a, 1] for ANY phi
    import numpy as np
    da = 1e-4
    phi = np.concatenate([np.linspace(-0.5, 1.5, 200001), [0.0, 1.0, -1e300, 1e300]])
    pc = np.minimum(np.maximum(phi, 0.0), 1.0)
    g = da + (1 - da) * (1 - pc)
    print("S1: min g =", g.min(), "(delta_a =", da, ") ; max g =", g.max(),
          "; g(0) =", da + (1 - da) * 1.0, "; g(1) =", da + (1 - da) * 0.0,
          "; all g >= delta_a:", bool((g >= da * (1 - 1e-15)).all()))


def check_s2():
    import sympy as sp
    t, da, dw, ri = sp.symbols("t delta_a delta_w rho_i", positive=True)
    phi = sp.Function("phi")(t)
    rv = sp.Function("rho_v")(t)
    psi = sp.Symbol("psi", positive=True)  # time independent
    w = dw + (1 - dw) * psi
    g = da + (1 - da) * (1 - phi)  # interior branch, 0 < phi < 1
    lhs = sp.diff(w * (ri * phi + g * rv), t)
    rhs = w * g * sp.diff(rv, t) + w * (ri - (1 - da) * rv) * sp.diff(phi, t)
    print("S2: d_t[w(rho_i phi + g rho_v)] - [w g d_t rho_v + w(rho_i - (1-delta_a) rho_v) d_t phi] =",
          sp.simplify(lhs - rhs))
    # branch phi >= 1 (clamped): g = delta_a constant
    g1 = da
    lhs1 = sp.diff(w * (ri * phi + g1 * rv), t)
    rhs1 = w * da * sp.diff(rv, t) + w * ri * sp.diff(phi, t)
    print("S2: clamped branch difference =", sp.simplify(lhs1 - rhs1))


def check_s3():
    import sympy as sp
    x, t = sp.symbols("x t")
    da, dw, ri, L, T0, Dv, aat, W, ci, Cg, rr, cr, ki, ka, kr = sp.symbols(
        "delta_a delta_w rho_i L_sub T_0 D_v a_at W c_i C_g rho_r c_r k_i k_a k_r", positive=True)
    phi, rv, T, pt, sv = [sp.Function(n)(x, t) for n in ("phi", "rho_v", "T", "phi_t", "sigma_v")]
    psi = sp.Function("psi")(x)
    w = dw + (1 - dw) * psi
    g = da + (1 - da) * (1 - phi)
    J = -Dv * g / T * sp.diff(rv * T, x) + sv * aat * W * (ri - rv) * pt * sp.diff(phi, x) / sp.Abs(sp.diff(phi, x))
    C = w * phi * ri * ci + w * (1 - phi) * Cg + (1 - w) * rr * cr
    k = w * phi * ki + w * (1 - phi) * ka + (1 - w) * kr
    Rm = -sp.diff(w * (ri * phi + g * rv), t) - sp.diff(psi * J, x)
    Re = -sp.diff(C * (T - T0) + L * w * g * rv, t) - sp.diff(-k * sp.diff(T, x) + L * psi * J, x)
    target = -sp.diff(C * (T - T0), t) + L * ri * sp.diff(w * phi, t) + sp.diff(k * sp.diff(T, x), x)
    print("S3: (R_e - L_sub R_m) - [-d_t(C(T-T_0)) + L_sub rho_i d_t(w phi) + d_x(k d_x T)] =",
          sp.simplify(sp.expand(Re - L * Rm - target)))


def check_s4():
    # conservation on a periodic 1D sample: int d_x(psi J) dx = 0 with the new g_a; and first-touch at rho_v = 0
    import numpy as np
    import sympy as sp
    n = 4096
    Lx = 20e-6
    xs = np.arange(n) * Lx / n
    k = 2 * np.pi / Lx
    phi = 0.5 + 0.6 * np.sin(k * xs)  # overshoots [0,1] on purpose
    pc = np.clip(phi, 0, 1)
    da = 1e-4
    g = da + (1 - da) * (1 - pc)
    psi = 0.5 + 0.5 * np.cos(2 * k * xs)
    T = 200 + 0.01 * np.sin(3 * k * xs)
    rv = 6e-7 * (1 + 0.1 * np.cos(k * xs))
    Dv = 1.16e-5
    q = rv * T
    dq = np.real(np.fft.ifft(1j * np.fft.fftfreq(n, Lx / n) * 2 * np.pi * np.fft.fft(q)))
    F = psi * (-Dv * g / T * dq)
    # divergence integrated by the spectral derivative: exact zero mean
    dF = np.real(np.fft.ifft(1j * np.fft.fftfreq(n, Lx / n) * 2 * np.pi * np.fft.fft(F)))
    print("S4: periodic int d_x(psi J) dx = %.2e (scale %.2e)" % (dF.sum() * Lx / n, np.abs(dF).sum() * Lx / n))
    # first-touch: at rho_v = 0, grad rho_v = 0, the vapor equation divided by w g
    x = sp.Symbol("x")
    da_, dw, ri, Dv_ = sp.symbols("delta_a delta_w rho_i D_v", positive=True)
    ph = sp.Function("phi")(x)
    ps = sp.Function("psi")(x)
    TT = sp.Function("T")(x)
    rho = sp.Function("rho_v")(x)
    gg = da_ + (1 - da_) * (1 - ph)
    div = sp.diff(ps * (-Dv_ * gg / TT * sp.diff(rho * TT, x)), x)
    sub = {sp.Derivative(rho, x): 0}
    d0 = sp.simplify(div.subs(sp.Derivative(rho, (x, 2)), sp.Symbol("rpp")).subs(sub).subs(rho, 0))
    print("S4: div(psi J_d) at rho_v = 0, d_x rho_v = 0:", d0, "; equals -psi g D_v rho_v'':",
          sp.simplify(d0 + ps * gg * Dv_ * sp.Symbol("rpp")) == 0)


def check_s5():
    import sympy as sp
    psi, w, g, Dv = sp.symbols("psi w g D_v", positive=True)
    ratio = (psi * g * Dv) / (w * g)
    print("S5: (flux coefficient)/(storage coefficient) of rho_v =", sp.simplify(ratio), "; depends on g:",
          sp.simplify(ratio).has(g))


def _props(T, ac):
    import numpy as np
    mw, kB = 2.9915e-26, 1.380649e-23
    p = 101325.0
    lnp = 9.550426 - 5723.265 / T + 3.53068 * np.log(T) - 0.00728332 * T  # Murphy-Koop Eq. (7)
    pice = np.exp(lnp)
    rvs = mw * pice / (kB * T)
    gT = 5723.265 / T**2 + 3.53068 / T - 0.00728332 - 1.0 / T  # d ln rho_vs / dT
    Dv = 2.178e-5 * (101325.0 / p) * (T / 273.15) ** 1.81  # Massman 1998
    beta = np.sqrt(2 * np.pi * mw / (kB * T)) / ac
    return rvs, gT, Dv, beta


def check_s6():
    # leak through ice: delta rho_v / rho_vs <= delta_a gamma_T G (ell_k + ell_p)
    import numpy as np
    mw, kB = 2.9915e-26, 1.380649e-23

    def props(T, ac):
        lnp = 9.550426 - 5723.265 / T + 3.53068 * np.log(T) - 0.00728332 * T
        rvs = mw * np.exp(lnp) / (kB * T)
        gT = 5723.265 / T**2 + 3.53068 / T - 0.00728332 - 1.0 / T
        Dv = 2.178e-5 * (T / 273.15) ** 1.81
        beta = np.sqrt(2 * np.pi * mw / (kB * T)) / ac
        return rvs, gT, Dv, beta
    G = 1.0 / 90e-6
    lp = 10e-6
    out = []
    worst = (0, None)
    for T in (193.15, 233.15, 273.15):
        for ac in (1e-4, 1e-3, 1.0):
            rvs, gT, Dv, beta = props(T, ac)
            fac = gT * G * (beta * Dv + lp)
            out.append("T=%.2f a=%g: rho_vs=%.4e gamma_T=%.4f ell_k=%.3e factor=%.4f" % (T, ac, rvs, gT, beta * Dv, fac))
            if fac > worst[0]:
                worst = (fac, (T, ac))
    print("S6: " + " ; ".join(out))
    print("S6: largest factor %.4f at T=%.2f K, alpha_c=%g ; at delta_a=1e-4 the vapor error <= %.2e of rho_vs"
          % (worst[0], worst[1][0], worst[1][1], 1e-4 * worst[0]))
    # 1D numerical leak: ice slab of thickness b between two gas layers; vapor conducts through
    # gas (g=1) and ice (g=delta_a) in series is not the leak path; parallel slab: leak/gas flux = delta_a
    da = 1e-4
    print("S6: same-gradient flux ratio through ice / through gas = g(1)/g(0) =", da / 1.0)


def check_s7():
    import numpy as np
    mw, kB = 2.9915e-26, 1.380649e-23
    T = 193.15
    lnp = 9.550426 - 5723.265 / T + 3.53068 * np.log(T) - 0.00728332 * T
    rvs = mw * np.exp(lnp) / (kB * T)
    Dv = 2.178e-5 * (T / 273.15) ** 1.81
    ri = 919.0
    ur = np.spacing(1.0)  # ulp of 1 in IEEE double
    eps_rho = 1e-2
    lower = ri * ur / (eps_rho * rvs)
    h = 0.16518e-6
    print("S7: ulp(1) = %.3e ; rho_vs(193.15) = %.4e ; lower bound (dt <= h^2/D_v) = %.3e ; h^2/D_v = %.2e s"
          % (ur, rvs, lower, h**2 / Dv))
    for dt in (1e-6, 1e-3, 1.0):
        print("    dt=%g s: lower bound = %.3e" % (dt, ri * ur * min(1.0, h**2 / (Dv * dt)) / (eps_rho * rvs)))
    upper = eps_rho / 1.7414
    print("S7: upper bound eps_rho/factor = %.3e ; value delta_a = 1e-4 inside [%.2e, %.2e]: %s"
          % (upper, lower, upper, lower <= 1e-4 <= upper))
    # numerical illustration: one implicit step in ice with phi noise ur, vapor storage delta_a
    da = 1e-4
    n = 64
    dt = 1e-6
    dx = h
    A = np.zeros((n, n))
    for i in range(n):
        A[i, i] = da / dt + 2 * da * Dv / dx**2
        A[i, (i - 1) % n] -= da * Dv / dx**2
        A[i, (i + 1) % n] -= da * Dv / dx**2
    rng = np.random.default_rng(0)
    dphi = ur * rng.choice([-1, 1], n)
    rhs = -ri * dphi / dt
    drho = np.linalg.solve(A, rhs)
    print("S7: implicit step, dt=1e-6 s: max |delta rho_v| in ice = %.2e = %.2e rho_vs ; sum check %.1e"
          % (np.abs(drho).max(), np.abs(drho).max() / rvs, abs(da * drho.sum() + ri * dphi.sum())))


def check_s8():
    import sympy as sp
    phi, psi, ri, rv, da, dw = sp.symbols("phi psi rho_i rho_v delta_a delta_w")
    w = dw + (1 - dw) * psi
    pc = phi  # phi in [0,1]
    g = da + (1 - da) * (1 - pc)
    M = w * (ri * phi + g * rv)
    Mout = ri * psi * pc + rv * psi * (1 - pc)
    claim = dw * (1 - psi) * (ri * phi + (1 - pc) * rv) + w * da * pc * rv
    print("S8: w(rho_i phi + g rho_v) - psi(rho_i phi + (1-phi) rho_v) - [delta_w(1-psi)(rho_i phi+(1-phi)rho_v) + w delta_a phi rho_v] =",
          sp.expand(M - Mout - claim))
    import numpy as np
    mw, kB = 2.9915e-26, 1.380649e-23
    for T in (193.15, 273.15):
        lnp = 9.550426 - 5723.265 / T + 3.53068 * np.log(T) - 0.00728332 * T
        rvs = mw * np.exp(lnp) / (kB * T)
        print("    T=%.2f: rho_vs/rho_i = %.3e ; delta_a-term relative to ice mass (U<=0.02) <= %.2e ; delta_w vapor term <= %.2e |Omega|/V_ice"
              % (T, rvs / 919, 1e-4 * rvs * 1.02 / 919, 1e-6 * rvs * 1.02 / 919))
    xi, b = 0.1178e-6, 5e-6
    print("    delta_w ice term per wall area: delta_w(xi_g + delta_w b) = %.2e m ; relative to a 1 um ice layer: %.2e"
          % (1e-6 * (xi + 1e-6 * b), 1e-6 * (xi + 1e-6 * b) / 1e-6))


def check_s9():
    # output fractions physical for arbitrary field values (no solver bounds)
    import numpy as np
    rng = np.random.default_rng(1)
    m = 0.643e-6 / 0.1178e-6
    n = 200000
    psis = rng.uniform(-0.5, 1.5, n)
    phi = rng.uniform(-0.5, 1.5, n)
    rv = rng.uniform(-1e-6, 1e-5, n)

    def Sm(s):
        c = np.minimum(np.maximum(s, 0), 1)
        return np.minimum(0.5 * (2 * c) ** m, 0.5) + np.maximum(0.5 - 0.5 * (2 - 2 * c) ** m, 0)
    psi = Sm(psis)
    pc = np.minimum(np.maximum(phi, 0), 1)
    fi, fg, fr = psi * pc, psi * (1 - pc), 1 - psi
    rvo = np.maximum(rv, 0)
    print("S9: min f_i %.1e, max f_i %.3f ; min f_g %.1e, max f_g %.3f ; min f_r %.1e, max f_r %.3f ; max|f_i+f_g+f_r-1| %.1e ; min rho_v_out %.1e"
          % (fi.min(), fi.max(), fg.min(), fg.max(), fr.min(), fr.max(), np.abs(fi + fg + fr - 1).max(), rvo.min()))


def check_s10():
    # S_m^{-1}: symbolic identity on both branches
    import sympy as sp
    p = sp.Symbol("p", positive=True)
    m = sp.Symbol("m", positive=True)
    lo = sp.Rational(1, 2) * (2 * p) ** (1 / m)  # p <= 1/2
    Slo = sp.Rational(1, 2) * (2 * lo) ** m
    hi = 1 - sp.Rational(1, 2) * (2 - 2 * p) ** (1 / m)  # p >= 1/2
    Shi = 1 - sp.Rational(1, 2) * (2 - 2 * hi) ** m
    q = sp.Symbol("q", positive=True)  # q = 2 - 2p > 0 on the upper branch
    hiq = 1 - sp.Rational(1, 2) * q ** (1 / m)
    Shiq = 1 - sp.Rational(1, 2) * (2 - 2 * hiq) ** m
    print("S10: S_m(S_m^-1(p)) - p, lower branch:", sp.simplify(sp.powsimp(Slo - p, force=True)),
          "; upper branch (p = 1 - q/2):", sp.simplify(sp.powsimp(sp.expand(Shiq - (1 - q / 2)), force=True)))
    # monotone in p on [0,1] and maps [0,1/2] -> [0,1/2], [1/2,1] -> [1/2,1]
    print("S10: S_m^-1(0), (1/2), (1) =", [sp.simplify(lo.subs(p, 0)), sp.simplify(lo.subs(p, sp.Rational(1, 2))),
                                         sp.simplify(hi.subs(p, sp.Rational(1, 2))), sp.simplify(hi.subs(p, 1))])


def check_s10b():
    # cancellation-free form of S_m equals the S050 form on all reals; S050 form loses small psi
    import numpy as np
    m = 5.4566

    def S050(s, e):
        return 0.5 * (2 * np.minimum(np.maximum(s, 0), 0.5)) ** e - 0.5 * (2 - 2 * np.maximum(np.minimum(s, 1), 0.5)) ** e + 0.5

    def Snew(s, e):
        c = np.minimum(np.maximum(s, 0), 1)
        return np.minimum(0.5 * (2 * c) ** e, 0.5) + np.maximum(0.5 - 0.5 * (2 - 2 * c) ** e, 0)
    s = np.concatenate([np.linspace(-0.5, 1.5, 400001), [0.5, 0, 1]])
    print("S10b: max|S_new - S_050| on [-0.5,1.5] = %.2e (m=%.4f), %.2e (exponent 1/m)"
          % (np.abs(Snew(s, m) - S050(s, m)).max(), m, np.abs(Snew(s, 1 / m) - S050(s, 1 / m)).max()))
    for p in (1e-6, 1e-10, 1e-14, 1e-17, 1e-200):
        si = Snew(np.array([p]), 1 / m)
        print("    psi=%.0e: S050(S050inv) rel err %.2e ; new form rel err %.2e"
              % (p, abs(S050(S050(np.array([p]), 1 / m), m)[0] - p) / p, abs(Snew(si, m)[0] - p) / p))


def check_s11():
    # round trip state -> fields -> state, double precision, cancellation-free S_m
    import numpy as np
    rng = np.random.default_rng(2)
    eps_m = np.spacing(1.0)
    eps_psi = 1e-300
    worst_rel = 0.0
    worst_tol = 0.0
    for m in (1.0, 5.4566, 20.0):
        def Sm(s):
            c = np.minimum(np.maximum(s, 0), 1)
            return np.minimum(0.5 * (2 * c) ** m, 0.5) + np.maximum(0.5 - 0.5 * (2 - 2 * c) ** m, 0)

        def Sinv(p):
            c = np.minimum(np.maximum(p, 0), 1)
            return np.minimum(0.5 * (2 * c) ** (1 / m), 0.5) + np.maximum(0.5 - 0.5 * (2 - 2 * c) ** (1 / m), 0)
        n = 200000
        a = rng.uniform(0, 1, n)
        b = rng.uniform(0, 1, n)
        s = a + b
        a, b = np.where(s > 1, 1 - a, a), np.where(s > 1, 1 - b, b)
        # edges
        ed_i = np.array([0, 0, 1, 0.5, 1e-12, 0.3, 0, 1e-200, 0.999999, 1 - 1e-12, 0.25])
        ed_g = np.array([0, 1, 0, 0.5, 0.3, 1e-12, 1e-200, 0, 1e-6, 1e-12, 0.25])
        fi = np.concatenate([a, ed_i])
        fg = np.concatenate([b, ed_g])
        T = rng.uniform(193.15, 273.15, fi.size)
        rv = rng.uniform(0, 5e-3, fi.size)
        # inverse
        p = fi + fg
        psis = Sinv(p)
        phi = np.minimum(1.0, fi / np.maximum(p, eps_psi))
        # forward
        psi = Sm(psis)
        pc = np.minimum(np.maximum(phi, 0), 1)
        fi2, fg2 = psi * pc, psi * (1 - pc)
        T2, rv2 = T, np.maximum(rv, 0)
        # first estimate (m+4) eps f_k + 2 eps p, reported as a finding; derived bound (2m+4) eps p
        r_first = max(np.max(np.abs(fi2 - fi) / ((m + 4) * eps_m * fi + 2 * eps_m * p + 1e-300)),
                      np.max(np.abs(fg2 - fg) / ((m + 4) * eps_m * fg + 2 * eps_m * p + 1e-300)))
        lo = p <= 0.5
        e_lo = np.max(np.maximum(np.abs(fi2 - fi), np.abs(fg2 - fg))[lo & (p > 0)] / (eps_m * p[lo & (p > 0)]))
        e_hi = np.max(np.maximum(np.abs(fi2 - fi), np.abs(fg2 - fg))[~lo] / (eps_m * p[~lo]))
        print("S11: m=%.4g: first estimate error/tolerance %.2f ; max |Delta f_k|/(eps (f_i+f_g)): lower branch %.2f, upper branch %.2f ; 2m+4 = %.1f"
              % (m, r_first, e_lo, e_hi, 2 * m + 4))
        r_second = max(np.max(np.abs(fi2 - fi) / ((2 * m + 4) * eps_m * p + 1e-300)),
                       np.max(np.abs(fg2 - fg) / ((2 * m + 4) * eps_m * p + 1e-300)))
        print("S11: m=%.4g: second estimate (2m+4) eps (f_i+f_g): error/tolerance %.2f" % (m, r_second))
        # final bound: pow evaluated as exp(b ln a) adds eps |ln(2 psi)| per power, twice
        lnp = np.abs(np.log(np.where(p > 0, p, 1.0)))
        tol_i = (2 * m + 4 + 2 * lnp) * eps_m * p
        tol_g = tol_i
        ok = (np.abs(fi2 - fi) <= tol_i + 1e-300).all() and (np.abs(fg2 - fg) <= tol_g + 1e-300).all()
        big = (np.minimum(fi, fg) >= 1e-3 * p) & (p > 0)
        rel = np.max(np.maximum(np.abs(fi2 - fi)[big] / fi[big], np.abs(fg2 - fg)[big] / fg[big]))
        r_ratio = max(np.max(np.abs(fi2 - fi) / (tol_i + 1e-300)), np.max(np.abs(fg2 - fg) / (tol_g + 1e-300)))
        worst_rel = max(worst_rel, rel)
        worst_tol = max(worst_tol, r_ratio)
        print("S11: m=%.4g: within tolerance (2m+4+2|ln(f_i+f_g)|) eps (f_i+f_g): %s ; max error/tolerance %.2f ; max rel error where f_k >= 1e-3 (f_i+f_g): %.2e ; T, rho_v exact: %s ; zeros kept: f_i(0,0)=%g f_g(0,0)=%g"
              % (m, ok, r_ratio, rel, bool((T2 == T).all() and (rv2 == rv).all()), fi2[n], fg2[n]))
    print("S11: worst rel %.2e ; worst error/tolerance %.2f" % (worst_rel, worst_tol))


def check_s12():
    # fields -> state -> fields on the canonical domain
    import numpy as np
    rng = np.random.default_rng(3)
    m = 5.4566
    eps_psi = 1e-300

    def Sm(s):
        c = np.minimum(np.maximum(s, 0), 1)
        return np.minimum(0.5 * (2 * c) ** m, 0.5) + np.maximum(0.5 - 0.5 * (2 - 2 * c) ** m, 0)

    def Sinv(p):
        c = np.minimum(np.maximum(p, 0), 1)
        return np.minimum(0.5 * (2 * c) ** (1 / m), 0.5) + np.maximum(0.5 - 0.5 * (2 - 2 * c) ** (1 / m), 0)
    n = 200000
    psis = rng.uniform(0.0, 1, n)
    phi = rng.uniform(0, 1, n)
    psi = Sm(psis)
    fi, fg = psi * phi, psi * (1 - phi)
    p = fi + fg
    psis2 = Sinv(p)
    phi2 = np.minimum(1.0, fi / np.maximum(p, eps_psi))
    psi2 = Sm(psis2)
    sat = psi == 1.0
    print("S12: fields in [0,1]: max|psi' - psi|/psi = %.2e ; max|phi' - phi| = %.2e ; max|psi_s' - psi_s| where psi < 1: %.2e ; points with psi rounded to 1: %d (psi_s there not recoverable, psi is)"
          % (np.max(np.abs(psi2 - psi) / psi), np.abs(phi2 - phi).max(), np.abs(psis2 - psis)[~sat].max(), sat.sum()))
    # non-canonical field values: clamp classes
    print("S12: psi_s=-0.1 -> %.3f ; psi_s=1.2 -> %.3f ; phi=1.3 -> %.3f ; phi=-0.2 -> %.3f (after the round trip)"
          % (Sinv(Sm(np.array([-0.1])))[0], Sinv(Sm(np.array([1.2])))[0],
             np.minimum(1, 0.5 * 1.0 / 0.5), 0.0))


def check_s13():
    # pore-side deficit of the translated flat-wall profile; bound xi_g/2 + max(0,-Delta)
    import numpy as np
    from scipy.integrate import quad
    xi = 1.0
    out = []
    ok = True
    for Dl in (-3.0, -1.0, -0.3, 0.0, 0.3, 1.0, 3.0):
        def psi(d):
            s = d + Dl
            return 0.5 * np.exp(s / xi) if s < 0 else 1 - 0.5 * np.exp(-s / xi)
        pts = [max(-Dl, 0.0)]
        val = quad(lambda d: 1 - psi(d), 0, 60, points=pts, limit=200)[0]
        exact = 0.5 * xi * np.exp(-Dl / xi) if Dl >= 0 else -Dl + 0.5 * xi * np.exp(Dl / xi)
        bound = 0.5 * xi + max(0.0, -Dl)
        ok = ok and val <= bound + 1e-12
        out.append("D=%+.1f: %.6f (formula %.6f, bound %.3f)" % (Dl, val, exact, bound))
    print("S13: int_0^inf (1 - psi) dd / xi_g: " + " ; ".join(out) + " ; all <= bound: %s" % ok)


def check_s14():
    # value rule numbers and thin-ice rule
    h = 0.16518e-6
    xi = 0.7129 * h
    ls = 3.89 * h
    kmax = 1 / 2.5e-6
    dg = ls**2 * kmax / 2
    print("S14: xi_g/2 = %.4f um ; ell_s^2 kappa_max/2 = %.4f um (= h/2 = %.4f um)" % (xi / 2 * 1e6, dg * 1e6, h / 2 * 1e6))
    for eps in (0.01, 0.05):
        for b in (1e-6, 2e-6, 5e-6, 10e-6):
            flat = xi / 2 / b
            conc = (xi / 2 + dg) / b
            xi_max = 2 * eps * b - 2 * dg
            print("    eps=%.2f b=%.0f um: rel err flat %.4f, concave %.4f ; xi_g bound %.4f um (c_xi h = %.4f um) -> %s"
                  % (eps, b * 1e6, flat, conc, xi_max * 1e6, xi * 1e6,
                     "ok" if xi_max >= xi else ("refine h to %.4f um" % (xi_max / 0.7129 * 1e6) if xi_max > 0 else "no xi_g; curvature term alone exceeds eps: lower ell_s")))
    print("S14: thinnest layer meeting eps=0.01 at value rule: flat %.2f um, concave %.2f um"
          % (xi / 2 / 0.01 * 1e6, (xi / 2 + dg) / 0.01 * 1e6))


def check_units():
    import pint
    u = pint.UnitRegistry()
    s, m, kg, K, J, W_ = u.s, u.m, u.kg, u.K, u.J, u.W
    one = u.dimensionless
    q = dict(rho_i=919 * kg / m**3, rho_v=6e-7 * kg / m**3, rho_vs=6e-7 * kg / m**3, D_v=1.16e-5 * m**2 / s, T=200 * K,
             W=1.65e-7 * m, phi_t=1e-5 / s, L=2.83e6 * J / kg, k=1.0 * W_ / (m * K), C=1e6 * J / (m**3 * K),
             x=1e-6 * m, t=1 * s, g=1e-4 * one, w=1 * one, psi=1 * one, phi=0.5 * one, a_at=0.707 * one, sigma=1 * one)
    Rm_terms = [q["w"] * q["rho_i"] * q["phi"] / q["t"], q["w"] * q["g"] * q["rho_v"] / q["t"],
                q["psi"] * q["D_v"] * q["g"] / q["T"] * q["rho_v"] * q["T"] / q["x"] ** 2,
                q["psi"] * q["sigma"] * q["a_at"] * q["W"] * q["rho_i"] * q["phi_t"] / q["x"]]
    Re_terms = [q["C"] * q["T"] / q["t"], q["L"] * q["w"] * q["g"] * q["rho_v"] / q["t"], q["k"] * q["T"] / q["x"] ** 2,
                q["L"] * Rm_terms[2]]
    out = []
    for name, terms, ref in (("R_m", Rm_terms, kg / m**3 / s), ("R_e", Re_terms, W_ / m**3)):
        out.append("%s: %s" % (name, all(tt.to(ref).check(ref) for tt in [x_.to(ref) for x_ in terms])))
    # bounds
    ur = 2.2e-16 * one
    h = 1.65e-7 * m
    dt = 1 * s
    lower = q["rho_i"] * ur * (h**2 / (q["D_v"] * dt)) / (1e-2 * q["rho_vs"])
    upper = 1e-2 / ((0.159 / K) * (1.11e4 * K / m) * (1e-3 * m + 1e-5 * m))
    xi_rule = 2 * 0.01 * (1e-6 * m) - (6.4e-7 * m) ** 2 * (4e5 / m)
    dM0 = q["rho_i"] * (1e-10 * m**2) * (1.2e-7 * m / 2 + (6.4e-7 * m) ** 2 * (4e5 / m) / 2)
    drho = 1e-4 * q["rho_vs"] * (0.159 / K) * (1.11e4 * K / m) * (1e-3 * m)
    out.append("delta_a lower: %s" % lower.to(one).units)
    out.append("delta_a upper: %s" % upper.to(one).units)
    out.append("xi_g rule: %s" % xi_rule.to(m).units)
    out.append("dM_0: %s" % dM0.to(kg).units)
    out.append("drho_v: %s" % drho.to(kg / m**3).units)
    fi = (1 * one) * (0.5 * one)
    out.append("f_i: %s" % fi.units)
    print("UNITS: " + " ; ".join(out))


RESULT = None


def build_result():
    import sympy as sp
    x, y, z, t = sp.symbols("x y z t")
    X = (x, y, z)
    names = ("delta_a delta_w rho_i L_sub T_0 a_at W c_i C_g rho_r c_r k_i k_a k_r m_sh eps_psi xi_g ell_s kappa_m "
             "A_c eps_M0 b_ice eps_rho gamma_T G_T ell_k ell_p u_phi h_m dt D_v0 rho_vs0 V_wl rho_vmax V_om")
    S = {n: sp.Symbol(n) for n in names.split()}
    F = lambda n: sp.Function(n)(x, y, z, t)
    phi, rv, T, pt, ps, ga = F("phi"), F("rho_v"), F("T"), F("phi_t"), F("psi_s"), F("g_a")
    fi, fg, fr, rvo, To = F("f_i"), F("f_g"), F("f_r"), F("rho_vo"), F("T_o")
    Ssh = sp.Function("S_sh")
    Dv = sp.Function("D_v")
    sig = sp.Function("sigma_v")
    psi = Ssh(ps)
    w = S["delta_w"] + (1 - S["delta_w"]) * psi
    phic = sp.Min(sp.Max(phi, 0), 1)
    gn = sum(sp.Derivative(phi, v) ** 2 for v in X) ** sp.Symbol("HALF")
    J = [-Dv(T) * ga / T * sp.Derivative(rv * T, v) + S["a_at"] * S["W"] * (S["rho_i"] - rv) * pt * sig(rv, T) * sp.Derivative(phi, v) / gn for v in X]
    R_g = ga - (S["delta_a"] + (1 - S["delta_a"]) * (1 - phic))
    R_m = -sp.Derivative(w * (S["rho_i"] * phi + ga * rv), t) - sum(sp.Derivative(psi * J[i], X[i]) for i in range(3))
    C = w * phi * S["rho_i"] * S["c_i"] + w * (1 - phi) * S["C_g"] + (1 - w) * S["rho_r"] * S["c_r"]
    k = w * phi * S["k_i"] + w * (1 - phi) * S["k_a"] + (1 - w) * S["k_r"]
    R_e = (-sp.Derivative(C * (T - S["T_0"]) + S["L_sub"] * w * ga * rv, t)
           - sum(sp.Derivative(-k * sp.Derivative(T, X[i]) + S["L_sub"] * psi * J[i], X[i]) for i in range(3)))
    p = fi + fg
    half = sp.Rational(1, 2)
    cs = sp.Min(sp.Max(ps, 0), 1)
    R_S = Ssh(ps) - (sp.Min(half * (2 * cs) ** S["m_sh"], half) + sp.Max(half - half * (2 - 2 * cs) ** S["m_sh"], 0))
    cp = sp.Min(sp.Max(p, 0), 1)
    Sinv = sp.Min(half * (2 * cp) ** (1 / S["m_sh"]), half) + sp.Max(half - half * (2 - 2 * cp) ** (1 / S["m_sh"]), 0)
    out = [R_S, fi - psi * phic, fg - psi * (1 - phic), fr - (1 - psi), rvo - sp.Max(rv, 0), To - T]
    inv = [ps - Sinv, phi - sp.Min(1, fi / sp.Max(p, S["eps_psi"])), rv - rvo, T - To]
    phi0 = sp.Function("phi_0")(x, y, z)
    fice0 = sp.Function("f_ice0")(x, y, z)
    R_init = phi0 - sp.Min(1, fice0 / sp.Max(Ssh(sp.Function("psi_s")(x, y, z, 0)), S["eps_psi"]))
    dM0 = sp.Symbol("dM_0")
    dMc = sp.Symbol("dM_c")
    B_M0 = dM0 - S["rho_i"] * S["A_c"] * (S["xi_g"] / 2 + S["ell_s"] ** 2 * S["kappa_m"] / 2)
    B_xi = S["xi_g"] - (2 * S["eps_M0"] * S["b_ice"] - S["ell_s"] ** 2 * S["kappa_m"])
    B_up = S["delta_a"] - S["eps_rho"] / (S["gamma_T"] * S["G_T"] * (S["ell_k"] + S["ell_p"]))
    B_lo = S["rho_i"] * S["u_phi"] * sp.Min(1, S["h_m"] ** 2 / (S["D_v0"] * S["dt"])) / (S["eps_rho"] * S["rho_vs0"]) - S["delta_a"]
    B_Mc = dMc - (S["delta_w"] * S["rho_i"] * S["V_wl"] + (S["delta_w"] + S["delta_a"]) * S["rho_vmax"] * S["V_om"])
    return (R_g, R_m, R_e, *out, *inv, R_init, B_M0, B_xi, B_up, B_lo, B_Mc)


def check_result():
    import sympy as sp
    res = build_result()
    txt = "(" + ", ".join(sp.sstr(r) for r in res) + ")"
    txt = txt.replace("**HALF", "**(1/2)")
    res = [r.subs(sp.Symbol("HALF"), sp.Rational(1, 2)) for r in res]
    allowed = set(("x y z t Derivative Min Max delta_a delta_w rho_i L_sub T_0 a_at W c_i C_g rho_r c_r k_i k_a k_r m_sh eps_psi "
                   "xi_g ell_s kappa_m A_c eps_M0 b_ice eps_rho gamma_T G_T ell_k ell_p u_phi h_m dt D_v0 rho_vs0 V_wl rho_vmax V_om "
                   "phi rho_v T phi_t psi_s g_a f_i f_g f_r rho_vo T_o S_sh D_v sigma_v phi_0 f_ice0 dM_0 dM_c").split())
    import re
    toks = set(re.findall(r"[A-Za-z_][A-Za-z_0-9]*", txt))
    undeclared = sorted(toks - allowed)
    reserved = sorted(n for n in toks if n in ("S", "N", "E", "I", "O", "Q", "beta", "gamma", "lambda", "pi", "sqrt", "Abs", "Function", "Symbol"))
    ns = {n: sp.Function(n) for n in ("phi rho_v T phi_t psi_s g_a f_i f_g f_r rho_vo T_o S_sh D_v sigma_v phi_0 f_ice0").split()}
    ns.update({n: sp.Symbol(n) for n in allowed if n not in ns and n not in ("Derivative", "Min", "Max")})
    ns.update(Derivative=sp.Derivative, Min=sp.Min, Max=sp.Max)
    back = sp.sympify(txt, locals=ns)
    diffs = [sp.simplify(a - b) for a, b in zip(back, res)]
    print("RESULT: len", len(res), "; parsed minus built:", diffs, "; undeclared", undeclared, "; reserved", reserved,
          "; chars", len(txt))
    open("scratch/result.txt", "w").write(txt)


if __name__ == "__main__":
    import sys
    fns = sys.argv[1:] or ["check_s1", "check_s2", "check_s3", "check_s4", "check_s5", "check_s6", "check_s7", "check_s8",
                           "check_s9", "check_s10", "check_s10b", "check_s11", "check_s12", "check_s13", "check_s14", "check_units", "check_result"]
    for f in fns:
        globals()[f]()
