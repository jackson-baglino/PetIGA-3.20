"""Checks for S221: bound on the grain vapor conductance eps_c (S202 model)."""
import numpy as np
import sympy as sp

# ---- parameters (S202 model / parameters.json) ----
h = 1.5e-7          # h_m, mesh spacing (S202)
L = 1.0e-4          # column length (work order)
r_max = 1.0e-3      # allowed leak ratio (work order)
delta_a = 1.0e-5    # S202 gas floor
D_wa0, T_wa0, n_wa = 2.178e-5, 273.15, 1.81


def bspl(u):
    """cardinal quadratic B-spline on [0,3]"""
    u = np.asarray(u, float)
    out = np.zeros_like(u)
    m = (u >= 0) & (u < 1); out[m] = u[m] ** 2 / 2
    m = (u >= 1) & (u < 2); out[m] = (-2 * u[m] ** 2 + 6 * u[m] - 3) / 2
    m = (u >= 2) & (u < 3); out[m] = (3 - u[m]) ** 2 / 2
    return out


def S_of_x(x, ctrl, j0):
    """S_g(x) = sum_j c_j N((x/h) - j), controls indexed j0 .. j0+len-1"""
    s = np.zeros_like(x)
    for k, c in enumerate(ctrl):
        if c != 0:
            s += c * bspl(x / h - (j0 + k))
    return s


def check_s1():
    import pint
    ureg = pint.UnitRegistry()
    Dv = 1e-5 * ureg.m ** 2 / ureg.s
    rho = 1e-6 * ureg.kg / ureg.m ** 3
    T = 200 * ureg.K
    grad_rhoT = (T * rho / ureg.m)
    Jc = 1e-4 * 1 * Dv * grad_rhoT / T
    SgJ = 1 * Dv * grad_rhoT / T
    print("J_c units:", Jc.to_base_units().units, "; S_g J units:", SgJ.to_base_units().units)


def check_s2():
    phi, Sg, eps, da, Dv, TK, drho = sp.symbols('phi S_g epsilon_c delta_a D_v T_K drho')
    # phi = 0: v_c = -1 - da/4 < 0 -> B_c = 0, g_c = 1 - phi
    g_c = 1 - phi
    a_s = da + (1 - da) * g_c
    a0 = sp.simplify(a_s.subs(phi, 0))
    # isothermal 1D: grad(rho T)/T = grad rho ; G_n term has factor (1-a_s) and grad phi = 0
    Jw = Sg * (-Dv * (a0 * drho + (1 - a0) * 0)) + (-eps * (1 - Sg) * Dv * drho)
    k = sp.simplify(-Jw / (Dv * drho))
    print("a_s at phi=0:", a0, "; J_w/(-D_v drho/dx) =", sp.factor(k))


def check_s3():
    x, Jc, Dv, L_ = sp.symbols('x J D_v L', positive=True)
    k = sp.Function('k')
    # steady 1D: d/dx(J)=0 -> J const; d rho/dx = -J/(D_v k) ; integrate
    drho = sp.Integral(-Jc / (Dv * k(x)), (x, 0, L_))
    J0 = Dv * sp.Symbol('Delta_rho') / L_
    Jsol = sp.solve(sp.Eq(-sp.Symbol('Delta_rho'), -Jc / Dv * sp.Integral(1 / k(x), (x, 0, L_))), Jc)[0]
    print("J =", Jsol, "; r = J/J_0 =", sp.simplify(Jsol / J0))


def check_s4():
    n = 33
    pad = 40
    ctrl = [1] * pad + [0] * n + [1] * pad
    j0 = -pad
    # elements fully covered: x/h in [j0+2, j0+len)
    xs = np.linspace((j0 + 2) * h, (j0 + len(ctrl)) * h, 400001)
    S = S_of_x(xs, ctrl, j0)
    dx = xs[1] - xs[0]
    lhalf = np.sum(S < 0.5) * dx
    lzero = np.sum(S < 1e-14) * dx
    # grain-side profile: core ends at x = (j0+pad+ n - 1 + 1)h? find last zero
    idx = np.where(S < 1e-14)[0]
    xe = xs[idx[-1]]
    s = (xs - xe) / h
    m1 = (s > 0) & (s <= 1)
    m2 = (s > 1) & (s <= 2)
    e1 = np.max(np.abs(S[m1] - s[m1] ** 2 / 2))
    e2 = np.max(np.abs(S[m2] - (1 - (2 - s[m2]) ** 2 / 2)))
    print("n = %d controls: length S_g<1/2 = %.4f h (n h = %d h); length S_g=0 = %.4f h ((n-2)h = %d h)"
          % (n, lhalf / h, n, lzero / h, n - 2))
    print("max |S_g - s^2/2| on 0<s<1: %.1e ; max |S_g - (1-(2-s)^2/2)| on 1<s<2: %.1e" % (e1, e2))


def check_s5():
    s, e, b = sp.symbols('s epsilon b', positive=True)
    Ig_closed = sp.atan(sp.sqrt(b / e)) / sp.sqrt(e * b)
    Ip_closed = sp.atanh(sp.sqrt(b)) / sp.sqrt(b)
    for ev in [1e-4, 1e-5]:
        bv = (1 - ev) / 2
        ig_num = sp.Integral(1 / (ev + (1 - ev) * s ** 2 / 2), (s, 0, 1)).evalf(30)
        ip_num = sp.Integral(1 / (ev + (1 - ev) * (1 - (2 - s) ** 2 / 2)), (s, 1, 2)).evalf(30)
        print("eps=%g: I_g num %.10g closed %.10g ; I_p num %.10g closed %.10g ; pi/sqrt(2 eps) = %.6g"
              % (ev, ig_num, float(Ig_closed.subs({b: bv, e: ev})), ip_num,
                 float(Ip_closed.subs({b: bv, e: ev})), np.pi / np.sqrt(2 * ev)))
    # symbolic derivative check of closed forms
    d1 = sp.simplify(sp.diff(sp.atan(s * sp.sqrt(b / e)) / sp.sqrt(e * b), s) - 1 / (e + b * s ** 2))
    d2 = sp.simplify(sp.diff(sp.atanh(s * sp.sqrt(b)) / sp.sqrt(b), s) - 1 / (1 - b * s ** 2))
    print("antiderivative checks:", d1, d2)


def Ig(e):
    b = (1 - e) / 2
    return np.arctan(np.sqrt(b / e)) / np.sqrt(e * b)


def Ip(e):
    b = (1 - e) / 2
    return np.arctanh(np.sqrt(b)) / np.sqrt(b)


def Rtot(e, lg, L_=L, h_=h):
    return (L_ - lg - 2 * h_) + (lg - 2 * h_) / e + 2 * h_ * (Ig(e) + Ip(e))


def Rnum(e, n, L_=L):
    """numerical int dx/k over a column of length L with an n-control grain in the middle"""
    nel = int(round(L_ / h))
    pad = (nel - n) // 2 + 3
    ctrl = [1] * pad + [0] * n + [1] * pad
    j0 = -pad
    # column covers elements whose S_g is complete; integrate element by element
    xg, wg = np.polynomial.legendre.leggauss(20)
    tot = 0.0
    start = j0 + 2
    for el in range(start, start + nel):
        a = el * h
        sub = 400
        edges = np.linspace(a, a + h, sub + 1)
        xm = 0.5 * (edges[:-1, None] + edges[1:, None]) + 0.5 * (edges[1] - edges[0]) * xg[None, :]
        S = S_of_x(xm.ravel(), ctrl, j0).reshape(xm.shape)
        k = S + e * (1 - S)
        tot += np.sum(0.5 * (edges[1] - edges[0]) * wg[None, :] / k)
    return tot


def check_s6():
    n = 33
    lg = n * h
    for e in [1e-4, 1e-5]:
        rn = Rnum(e, n)
        rf = Rtot(e, lg)
        print("eps=%g, l_g=%.2f um: R formula %.6e m, R quadrature %.6e m, rel diff %.1e ; r = L/R = %.4e"
              % (e, lg * 1e6, rf, rn, abs(rf - rn) / rn, L / rf))
    # sharp-step (S177) value for comparison
    e = 1e-4
    print("S177 sharp formula eps/(l+eps(1-l)) at l=5/90: %.4e, at l=5/100: %.4e"
          % (e / (5 / 90 + e * (1 - 5 / 90)), e / (0.05 + e * 0.95)))
    print("evidence: eps=1e-4, 40 um grain (n=267): r = %.3e" % (L / Rtot(1e-4, 267 * h)))
    # relative size of terms at eps = 1e-5
    e = 1e-5
    print("eps=1e-5 term shares: core %.4e, pore %.3e, grain-band %.3e, pore-band %.3e"
          % tuple(np.array([(lg - 2 * h) / e, L - lg - 2 * h, 2 * h * Ig(e), 2 * h * Ip(e)]) / Rtot(e, lg)))


def check_s7():
    for n in [33, 34]:
        lg = n * h
        e_suff = r_max * (lg - 2 * h) / L
        # exact: L/Rtot(e) = r_max, bisection in log
        lo, hi = 1e-9, 1e-2
        for _ in range(200):
            mid = np.sqrt(lo * hi)
            if L / Rtot(mid, lg) > r_max:
                hi = mid
            else:
                lo = mid
        print("n=%d (l_g=%.2f um): sufficient bound r_max(l_g-2h)/L = %.4e ; exact root = %.4e ; r at sufficient bound = %.4e"
              % (n, lg * 1e6, e_suff, lo, L / Rtot(e_suff, lg)))
    print("sufficient bound with l_g = 5 um exactly: %.4e" % (r_max * (5e-6 - 2 * h) / L))


def check_s8():
    e = delta_a
    for n in [33, 34]:
        lg = n * h
        print("eps_c = delta_a = %g, n=%d: r = %.4e ; margin eps_hi/eps_c = %.3f"
              % (e, n, L / Rtot(e, lg), r_max * (lg - 2 * h) / L / e))


def check_s9():
    # isothermal at T: J = -k D_v(T) drho/dx ; ratio independent of T
    n = 33; lg = n * h; e = delta_a
    rs = []
    for TC in np.linspace(-80, 0, 9):
        T = TC + 273.15
        Dv = D_wa0 * (T / T_wa0) ** n_wa
        J = Dv * 1.0 / Rtot(e, lg)
        J0 = Dv * 1.0 / L
        rs.append(J / J0)
    print("r over -80..0 C: min %.6e max %.6e" % (min(rs), max(rs)))
    # with a 1 K drop across the column, linear T: ratio of int T/D_v weighted
    T1, T2 = 193.15, 194.15
    xs = np.linspace(0, 1, 2001)
    T = T1 + (T2 - T1) * xs
    w = T / (D_wa0 * (T / T_wa0) ** n_wa)
    print("max relative variation of T/D_v across a 1 K drop at 193 K: %.3e" % ((w.max() - w.min()) / w.mean()))


def check_s10():
    rng = np.random.default_rng(0)
    worst_old, worst_new = 1e9, 1e9
    for _ in range(200000):
        Sg = rng.uniform(0, 1); phi = rng.uniform(0, 1)
        a_s = delta_a + (1 - delta_a) * (1 - phi)
        gp = rng.normal(size=3) * rng.uniform(0, 1e7)
        Npr = gp @ gp + delta_a ** 2 / h ** 2
        K = Sg * (a_s * np.eye(3) + (1 - a_s) * np.outer(gp, gp) / Npr)
        lam = np.linalg.eigvalsh(K).min()
        worst_old = min(worst_old, lam + 1e-4 * (1 - Sg))
        worst_new = min(worst_new, lam + delta_a * (1 - Sg))
    print("min eigenvalue of conductance/D_v: eps_c=1e-4: %.3e ; eps_c=delta_a: %.3e ; delta_a = %.1e"
          % (worst_old, worst_new, delta_a))
    Sg, a, e = sp.symbols('S_g a epsilon', nonnegative=True)
    expr = Sg * a + e * (1 - Sg)
    print("S_g a + eps(1-S_g) at S_g=0:", expr.subs(Sg, 0), "; at S_g=1:", expr.subs(Sg, 1),
          "; linear in S_g, so min over [0,1] = min(a, eps)")


def check_s11():
    x, eps, Sg, Dv, TK, rho0 = sp.symbols('x epsilon_c S_g D_v T_K rho0', positive=True)
    rho = rho0  # uniform vapor
    grT = sp.diff(rho * TK, x)
    Jc = -eps * (1 - Sg) * Dv * grT / TK
    print("J_c at uniform rho_v, T_K:", sp.simplify(Jc), "; d/d eps_c of phi residual: 0 (eps_c absent from F0, F1 of phi)")


def check_s12():
    x, Lc, eps = sp.symbols('x L epsilon_c', positive=True)
    f = sp.Function('f')
    J = -eps * f(x)
    tot = sp.integrate(sp.diff(J, x), (x, 0, Lc))
    print("int_0^L dJ_c/dx dx =", tot, "(boundary terms only; zero for closed boundary)")


def check_units():
    import pint
    u = pint.UnitRegistry()
    eps = 1e-5 * u.dimensionless
    r = 1e-3 * u.dimensionless
    lg = 5e-6 * u.m; hh = 1.5e-7 * u.m; Lc = 1e-4 * u.m
    bound = r * (lg - 2 * hh) / Lc
    print("eps_c - bound units:", (eps - bound).units, "; R_tot terms units:", (lg / eps).units, (Lc - lg).units, (hh * 700).units)


if __name__ == "__main__":
    for f in [check_s1, check_s2, check_s3, check_s4, check_s5, check_s6, check_s7, check_s8,
              check_s9, check_s10, check_s11, check_s12, check_units]:
        print("==", f.__name__)
        f()
