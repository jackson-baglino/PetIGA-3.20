"""S054 step checks, part 1: gradient floors, G_lim floor, ell_s >= 2 xi_g, dpsi_w, tilt constant."""
import math
import numpy as np
import sympy as sp
from scipy import integrate


def S_sh(p, m):
    lo = min(max(p, 0.0), 0.5)
    hi = max(min(p, 1.0), 0.5)
    return 0.5 * (2 * lo) ** m - 0.5 * (2 - 2 * hi) ** m + 0.5


def dS_sh(p, m):
    lo = min(max(p, 0.0), 0.5)
    hi = max(min(p, 1.0), 0.5)
    return m * (2 * lo) ** (m - 1) + m * (2 - 2 * hi) ** (m - 1) - m


def wet_deficit(m, e):
    """1 - int S_m'(psi_s) g^2/sqrt(g^2+eps^2) dd on a flat wall, e = eps*ell_s."""
    f = lambda u: m * math.exp((m - 1) * u) * (0.25 * math.exp(2 * u)) / math.sqrt(0.25 * math.exp(2 * u) + e**2)
    val, _ = integrate.quad(f, -60, 0, limit=400, points=[math.log(2 * e)])
    return 1 - 2 * val


def at_deficit(e):
    """1 - int Phi'^2/sqrt(Phi'^2+e^2) d eta, Phi' = (sqrt2/4) sech^2(eta/sqrt2), e = eps*W."""
    dp = lambda s: (math.sqrt(2) / 4) / math.cosh(s / math.sqrt(2)) ** 2
    f = lambda s: dp(s) ** 2 / math.sqrt(dp(s) ** 2 + e**2)
    val, _ = integrate.quad(f, -80, 80, limit=400)
    return 1 - val


def check_s3():
    m = 3.89
    out = []
    for e in (1e-2, 1e-3, 1e-4):
        d = wet_deficit(m, e)
        out.append(f"e={e:.0e}: deficit={d:.3e}, 2m e^2/(m-2)={2*m*e**2/(m-2):.3e}")
    g, eps = sp.symbols("g eps", positive=True)
    r = g**2 / sp.sqrt(g**2 + eps**2)
    dr = sp.simplify(sp.diff(r, g))
    mx = max(float(dr.subs({eps: 1, g: x})) for x in np.linspace(0, 20, 2001))
    print("S3:", " ; ".join(out), f"; d/dg[g^2/sqrt(g^2+eps^2)] = {dr}, max over g = {mx:.4f}, value at g=0: {dr.subs(g, 0)}")


def check_s4():
    out = []
    for e in (1e-2, 1e-3, 2.57e-4):
        d = at_deficit(e)
        out.append(f"e={e:.2e}: deficit={d:.3e}, deficit/e={d/e:.3f}")
    print("S4:", " ; ".join(out))


def check_s5():
    ev, efl = 1e-3, 1e-3
    out = []
    for rv in (0.0, 1e-7, 1e-6, 5e-4, 1e-3, 0.5):  # rho_v / rho_vs
        sig = min(1.0, rv / ev)
        G_fac = max(0.0, ev / max(rv, efl * ev) - 1)  # G_lim / Max(phi_t,0)
        sig_eff = 1 / (1 + G_fac)
        out.append(f"rv={rv:g}: sigma_v={sig:.2e} sigma_eff={sig_eff:.2e} max(sigma_v,eps_fl)={max(sig, efl):.2e}")
    print("S5:", " ; ".join(out), f"; largest phi_t coefficient ratio 1/eps_fl = {1/efl:.0e}")


def check_s7():
    p = sp.symbols("p", positive=True)
    out = []
    for m in (sp.Rational(3, 2), 2, sp.Rational(389, 100)):
        S = sp.Rational(1, 2) * (2 * p) ** m
        d2 = sp.diff(S, p, 2)
        lim = sp.limit(d2, p, 0, "+")
        out.append(f"m={m}: S''(0+) = {lim}")
    print("S7:", " ; ".join(out))


def check_s8():
    ps = sp.symbols("ps", real=True)
    m = 3.89
    errs = []
    for x in (-0.2, 0.0, 0.1, 0.3, 0.49, 0.51, 0.7, 0.95, 1.0, 1.3):
        hstep = 1e-7
        num = (S_sh(x + hstep, m) - S_sh(x - hstep, m)) / (2 * hstep)
        errs.append(abs(num - dS_sh(x, m)))
    print(f"S8: max |dpsi_w - central difference of S_sh| over 10 points incl. clamps = {max(errs):.1e}")


def check_s9():
    ph = sp.symbols("ph")
    I = sp.integrate(ph**2 * (1 - ph) ** 2, (ph, 0, 1))
    c_g = 1 / I
    g = sp.integrate(c_g * ph**2 * (1 - ph) ** 2, ph)
    print(f"S9: int_0^1 phi^2(1-phi)^2 = {I} ; c_g = {c_g} ; g(phi) = {sp.factor(g)} ; g(1)-g(0) = {g.subs(ph,1)-g.subs(ph,0)}")


if __name__ == "__main__":
    check_s3()
    check_s4()
    check_s5()
    check_s7()
    check_s8()
    check_s9()
