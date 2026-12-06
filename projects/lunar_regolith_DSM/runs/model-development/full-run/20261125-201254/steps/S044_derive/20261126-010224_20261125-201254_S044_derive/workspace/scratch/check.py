"""Checks for S044 (wetting at ice-grain contacts). Run: python scratch/check.py
Each check_* function tests one step. Self-contained apart from inputs/S043_answer.json (the S043 result)
and scratch/sims.py (the numerical experiments, in this folder)."""
import json, os, sys
import sympy as sp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
ROOT = os.path.dirname(HERE)

x, y, z, t = sp.symbols("x y z t", real=True)
W = sp.symbols("W", positive=True)
xi_g, cth = sp.symbols("xi_g cos_th", real=True)
th = sp.symbols("theta_c", real=True)
ph = sp.symbols("phi_s", real=True)  # scalar stand-in for phi


def f(p):
    return p**2 * (1 - p) ** 2


def fprime(p):
    return 2 * p * (1 - p) * (1 - 2 * p)


def gprime(p):
    return 30 * p**2 * (1 - p) ** 2


# --------------------------------------------------------------------------------------------
def check_s1():
    """Wall energy h_w, its derivative (the wetting term), and Young's law from the energy jump."""
    hw = -sp.sqrt(2) * W * cth * (ph**2 / 2 - ph**3 / 3)
    term = sp.diff(hw, ph)
    target = -sp.sqrt(2) * W * cth * ph * (1 - ph)
    d1 = sp.simplify(term - target)
    # sqrt(2 f) = sqrt2 phi (1-phi) on [0,1]
    d2 = sp.simplify(sp.sqrt(2 * f(ph)).subs(ph, sp.Rational(3, 10)) - (sp.sqrt(2) * ph * (1 - ph)).subs(ph, sp.Rational(3, 10)))
    # phase-field surface energy sigma_pf = int_0^1 W sqrt(2 f) dphi
    sig = sp.integrate(W * sp.sqrt(2) * ph * (1 - ph), (ph, 0, 1))
    # also the same as int (W^2 phi'^2/2 + f) dx over the 1D equilibrium profile
    s = sp.symbols("s", real=True)
    p0 = (1 + sp.tanh(s / (sp.sqrt(2) * W))) / 2
    integrand = sp.simplify(W**2 * sp.diff(p0, s) ** 2 / 2 + f(p0))
    Wn = 1.0
    sig_num = sp.Integral(integrand.subs(W, Wn), (s, -40, 40)).evalf(20)
    jump = sp.simplify(hw.subs(ph, 1) - hw.subs(ph, 0))
    ratio = sp.simplify(jump / sig)
    # variational derivative of F = int [psi (W^2 |grad phi|^2/2 + f) + G h_w(phi)] dx dy, G = |grad psi| given
    P = sp.Function("phi")(x, y)
    PS = sp.Function("psi")(x, y)
    G = sp.Function("G")(x, y)
    hwP = -sp.sqrt(2) * W * cth * (P**2 / 2 - P**3 / 3)
    L = PS * (W**2 * (sp.diff(P, x) ** 2 + sp.diff(P, y) ** 2) / 2 + f(P)) + G * hwP
    EL = sp.euler_equations(L, [P], [x, y])[0].lhs  # dL/dP - div(dL/dgradP)
    R2static = (-sp.diff(PS * W**2 * sp.diff(P, x), x) - sp.diff(PS * W**2 * sp.diff(P, y), y)
                + PS * fprime(P) - sp.sqrt(2) * W * G * P * (1 - P) * cth)
    d3 = sp.simplify(sp.expand(EL - R2static))
    print("S1: dh_w/dphi - (-sqrt2 W cos_th phi(1-phi)) =", d1, "; sqrt(2f) - sqrt2 phi(1-phi) at phi=0.3:", d2,
          "; sigma_pf =", sig, "(profile integral at W=1:", sp.N(sig_num, 8), ") ; [h_w]_0^1 =", jump,
          "; [h_w]/sigma_pf =", ratio, "; delta F/delta phi - R2_static =", d3)


# --------------------------------------------------------------------------------------------
def check_s2():
    """Yu eq. (22) multiplied by psi, with eps -> W, M -> 1/tau, equals the static S043 R2 plus the wetting term."""
    P = sp.Function("phi")(x, y)
    PS = sp.Function("psi")(x, y)
    G = sp.Function("G")(x, y)  # |grad psi|
    tau, Pt, lamU = sp.symbols("tau Pt lamU")
    divpsi = sp.diff(PS * sp.diff(P, x), x) + sp.diff(PS * sp.diff(P, y), y)
    sq2f = sp.sqrt(2) * P * (1 - P)  # sqrt(2 f), f = phi^2 (1-phi)^2, phi in [0,1]
    # Yu (22): phi_t = -M (f' - eps^2/psi div(psi grad phi) - eps G/psi sqrt(2f) cos)
    yu_rhs = -(1 / tau) * (fprime(P) - W**2 / PS * divpsi - W * G / PS * sq2f * cth)
    # multiply by psi tau and move to a residual: psi tau phi_t - psi tau rhs
    yu_res = sp.expand(PS * tau * Pt - PS * tau * yu_rhs)
    # S043 R2 at w = psi, G_lim = 0, U = 0 plus the wetting term
    mine = sp.expand(PS * tau * Pt - W**2 * divpsi + PS * fprime(P) - sp.sqrt(2) * W * G * P * (1 - P) * cth)
    d = sp.simplify(yu_res - mine)
    # divided form
    divided = sp.expand(mine / PS)
    target = sp.expand(tau * Pt - W**2 * (sp.diff(P, x, 2) + sp.diff(P, y, 2) + (sp.diff(PS, x) * sp.diff(P, x) + sp.diff(PS, y) * sp.diff(P, y)) / PS)
                       + fprime(P) - W * G / PS * sq2f * cth)
    d2 = sp.simplify(divided - target)
    print("S2: psi tau x Yu(22) residual - (S043 R2 + wetting term) =", d, "; R2/psi - divided form =", d2)


# --------------------------------------------------------------------------------------------
def planar(theta_expr, c=0):
    """phi = phi0(m.r - c), m = (sin th, cos th) = outward ice normal; returns phi expression in (x, y)."""
    eta = sp.sin(theta_expr) * x + sp.cos(theta_expr) * y - c
    return (1 - sp.tanh(eta / (sp.sqrt(2) * W))) / 2


def planar_parts(theta_expr):
    """For phi = phi0(eta), eta = sin(th) x + cos(th) y, phi0 = (1 - tanh(eta/(sqrt2 W)))/2:
    phi0' = -sqrt2 p (1-p)/W and phi0'' = -sqrt2 (1-2p) phi0'/W with p = phi0 (checked below).
    Returns p, phi_x, phi_y, phi_xx + phi_yy as polynomials in p."""
    p = sp.symbols("p", real=True)
    d1 = -sp.sqrt(2) * p * (1 - p) / W
    d2 = -sp.sqrt(2) * (1 - 2 * p) * d1 / W
    return p, sp.sin(theta_expr) * d1, sp.cos(theta_expr) * d1, d2


def profile_ode_ok():
    s = sp.symbols("s", real=True)
    p0 = (1 - sp.tanh(s / (sp.sqrt(2) * W))) / 2
    e1 = sp.simplify((sp.diff(p0, s) + sp.sqrt(2) * p0 * (1 - p0) / W).rewrite(sp.exp))
    e2 = sp.simplify((W**2 * sp.diff(p0, s, 2) - fprime(p0)).rewrite(sp.exp))
    return e1, e2


def check_s3():
    """Exact steady solution: a straight ice surface meeting a flat grain at angle theta, any psi(y)."""
    e1, e2 = profile_ode_ok()
    ps, dps = sp.symbols("psi_y dpsi_y", real=True)  # psi(y) and psi'(y) >= 0 (any profile)
    p, px, py, lap = planar_parts(th)
    # -div(psi W^2 grad phi) = -W^2 (psi lap phi + psi' phi_y)
    res = -W**2 * (ps * lap + dps * py) + ps * fprime(p) - sp.sqrt(2) * W * dps * p * (1 - p) * sp.cos(th)
    r = sp.simplify(sp.expand(res))
    res_nowet = -W**2 * (ps * lap + dps * py) + ps * fprime(p)
    r0 = sp.factor(sp.simplify(sp.expand(res_nowet)))
    # outward ice normal dotted with the wall normal (e_y): -phi_y/|grad phi|
    ndot = sp.simplify(-py / sp.sqrt(px**2 + py**2)).subs(p, sp.Rational(1, 3))
    ndot = sp.simplify(ndot)
    print("S3: profile ODEs phi0' + sqrt2 phi0(1-phi0)/W =", e1, ", W^2 phi0'' - f'(phi0) =", e2)
    # numerical, with the S043 exponential profile, over 20..160 deg
    xi = 0.7
    psi_num = lambda yy: np.where(yy < 0, 0.5 * np.exp(np.minimum(yy, 0) / xi), 1 - 0.5 * np.exp(-np.maximum(yy, 0) / xi))
    gps = lambda yy: 0.5 * np.exp(-np.abs(yy) / xi) / xi
    h = 0.02
    xs = np.arange(-6, 6, h)
    ys = np.arange(-6, 6, h)
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    worst = []
    for deg in range(20, 161, 10):
        a = np.radians(deg)
        eta = np.sin(a) * X + np.cos(a) * Y
        p = (1 - np.tanh(eta / np.sqrt(2))) / 2
        ps = psi_num(Y)
        yf = Y[:, :-1] + h / 2
        Fy = psi_num(yf) * (p[:, 1:] - p[:, :-1]) / h
        Fx = ps[:-1, :] * (p[1:, :] - p[:-1, :]) / h
        div = (Fx[1:, 1:-1] - Fx[:-1, 1:-1]) / h + (Fy[1:-1, 1:] - Fy[1:-1, :-1]) / h
        pc = p[1:-1, 1:-1]
        R = -div + ps[1:-1, 1:-1] * fprime(pc) - np.sqrt(2) * gps(Y[1:-1, 1:-1]) * pc * (1 - pc) * np.cos(a)
        R0 = R + np.sqrt(2) * gps(Y[1:-1, 1:-1]) * pc * (1 - pc) * np.cos(a)
        worst.append((deg, float(np.max(np.abs(R))), float(np.max(np.abs(R0)))))
    print("S3: symbolic residual of straight surface at angle theta on a flat grain, any psi(y):", r,
          "; n_i.n_w =", ndot, "; residual without wetting term:", r0)
    print("S3: FD residual max|R2| with / without wetting term (W=1, xi_g=0.7, h=0.02):",
          ", ".join(f"{d}deg {a:.1e}/{b:.1e}" for d, a, b in worst))


# --------------------------------------------------------------------------------------------
def check_s4():
    """Effective phantom curvature with wetting: grain terms of the divided form equal -W sqrt(2f) chi_ph_theta."""
    al = sp.symbols("alpha", real=True)  # direction of the local outward ice normal
    ps, dps = sp.symbols("psi_y dpsi_y", positive=True)
    p, px, py, lap = planar_parts(al)
    sq2f = sp.sqrt(2) * p * (1 - p)
    grain_terms = W**2 * dps / ps * py + W * dps / ps * sq2f * cth
    chi_ph_theta = dps / ps * (sp.cos(al) - cth)  # (|grad psi|/psi)(n_i.n_w - cos theta)
    d = sp.simplify(sp.expand(grain_terms + W * sq2f * chi_ph_theta))
    # sign cases
    gap = sp.simplify(chi_ph_theta.subs(al, sp.pi))  # n_i.n_w = -1 (gas gap between ice and grain)
    film = sp.simplify(chi_ph_theta.subs(al, 0))  # n_i.n_w = +1 (ice film on grain)
    vals = [(deg, 1 + np.cos(np.radians(deg)), 1 - np.cos(np.radians(deg))) for deg in (20, 90, 160)]
    print("S4: grain terms + W sqrt(2f) chi_ph_theta =", d, "; gap:", gap, "; film:", film,
          "; (1+cos, 1-cos) at 20/90/160 deg:", ", ".join(f"{a}: ({b:.4f}, {c:.4f})" for a, b, c in vals))


# --------------------------------------------------------------------------------------------
def check_s5():
    """Symmetry: phi -> 1 - phi, cos(theta) -> -cos(theta), U -> -U maps the static R2 to -R2."""
    P = sp.Function("phi")(x, y)
    PS = sp.Function("psi")(x, y)
    G = sp.Function("G")(x, y)
    lamU = sp.symbols("lamU")

    def R2s(p, c, lu):
        return (-sp.diff(PS * W**2 * sp.diff(p, x), x) - sp.diff(PS * W**2 * sp.diff(p, y), y)
                + PS * fprime(p) - PS * lu * gprime(p) - sp.sqrt(2) * W * G * p * (1 - p) * c)

    d = sp.simplify(sp.expand(R2s(1 - P, -cth, -lamU) + R2s(P, cth, lamU)))
    print("S5: R2s(1-phi, -cos, -U) + R2s(phi, cos, U) =", d)


# --------------------------------------------------------------------------------------------
def check_s6():
    """2D ice caps on a flat grain, volume kept by a uniform supersaturation: apparent angle vs theta."""
    from sims import cap
    rows = []
    for th_, xi_, R_ in [(90, 1.0, 15.0), (135, 1.0, 15.0), (160, 1.0, 15.0), (160, 1.0, 30.0)]:
        d = cap(th_, xi_, R=R_, h=0.25)
        b = d["rho"] * np.sin(np.radians(th_))
        Pi = b * abs(np.tan(np.radians(th_))) / max(xi_, 1.0)
        rows.append(f"theta={th_} xi/W={xi_} R/W={R_}: theta_app={d['theta_app']:.2f} (dcos={d['dcos']:+.4f}), "
                    f"b|tan th|/max(xi,W)={Pi:.1f}, gas under cap max w(1-phi)={d['gas_under']:.1e}")
    print("S6: " + " ; ".join(rows) + " ; by S5, theta and 180-theta (gas cap) have mirrored errors")


# --------------------------------------------------------------------------------------------
def check_s7():
    """1D: gas gap between a grain and ice (S043 sizes: W=0.7 um, xi_g=0.5 um, gap 1.5 um), U = 0 and U > 0."""
    from sims import gap1d
    xi = 0.5 / 0.7
    gap = 1.5 / 0.7
    rows = []
    for th_, lu in [(20, 0.0), (90, 0.0), (160, 0.0), (160, 0.124)]:
        d = gap1d(th_, xi, gap, lamU=lu, t_end=1500.0)
        rows.append(f"theta={th_} lamU={lu}: gas {d['gas0']*0.7:.3f} um -> {d['gas']*0.7:.2e} um, max gas frac (psi>0.01) {d['max_gas_frac']:.1e}, "
                    f"max(f_i - w) {d['max_fi_minus_w']:.1e}, ice in grain {d['ice_in_grain']*0.7:.4f} um <= int psi {d['psi_in_grain']*0.7:.4f} um, "
                    f"phi in [{d['phi_min']:.1e}, {d['phi_max']:.6f}]")
    print("S7: " + " ; ".join(rows))


# --------------------------------------------------------------------------------------------
def load_s043():
    d = json.load(open(os.path.join(ROOT, "inputs", "S043_answer.json")))
    return sp.sympify(d["result_expr"])


X_, Y_, Z_, T_ = sp.symbols("x y z t")  # plain symbols, as sympify creates them


def gradpsi_norm():
    PS = sp.Function("psi")(X_, Y_, Z_, T_)
    return sp.sqrt(sp.Derivative(PS, X_) ** 2 + sp.Derivative(PS, Y_) ** 2 + sp.Derivative(PS, Z_) ** 2)


def wet_term():
    P = sp.Function("phi")(X_, Y_, Z_, T_)
    cos_th = sp.Symbol("cos_th")
    Wd = sp.Symbol("W")
    return -sp.sqrt(2) * Wd * cos_th * gradpsi_norm() * P * (1 - P)


def build_result():
    old = load_s043()
    new = list(old)
    new[2] = old[2] + wet_term()
    return tuple(new), old


def check_s8():
    """Conservation and bounds: only R2 changes; the wetting term vanishes at phi = 0 and 1."""
    new, old = build_result()
    diffs = [sp.simplify(a - b) for a, b in zip(new, old)]
    P = sp.Function("phi")(X_, Y_, Z_, T_)
    wt = wet_term()
    at0 = sp.simplify(wt.subs(P, 0))
    at1 = sp.simplify(wt.subs(P, 1))
    print("S8: new minus S043, residual by residual:", ["0" if d == 0 else "wetting term" if sp.simplify(d - wt) == 0 else str(d) for d in diffs],
          "; wetting term at phi=0:", at0, "; at phi=1:", at1,
          "; R_m (index 3) and R_e (index 4) unchanged:", diffs[3] == 0 and diffs[4] == 0)


def check_s9():
    """Units of the wetting term against the other terms of R2 (pint)."""
    import pint
    u = pint.UnitRegistry()
    Wq = 7e-7 * u.m
    xiq = 5e-7 * u.m
    gradpsi = 1 / xiq  # |grad psi| ~ 1/xi_g, psi dimensionless
    term = (np.sqrt(2) * Wq * gradpsi * 0.25 * 0.5).to_base_units()
    lap = (Wq**2 * 1.0 / xiq**2).to_base_units()  # div(psi W^2 grad phi)
    reac = (1.0 * u.dimensionless)
    tau = 2e4 * u.s
    rel = (tau * (1e-5 / u.s)).to_base_units()
    print("S9: wetting term:", term.units, "; div(psi W^2 grad phi):", lap.units, "; psi f':", reac.units,
          "; w tau phi_t:", rel.units, "; all dimensionless:",
          all(q.dimensionless for q in (term, lap, reac, rel)))


from sympy.printing.str import StrPrinter


class NoSqrtPrinter(StrPrinter):
    def _print_Pow(self, expr, rational=False):
        b, e = expr.as_base_exp()
        if e == sp.Rational(1, 2):
            return "(%s)**(1/2)" % self._print(b)
        if e == -sp.Rational(1, 2):
            return "(%s)**(-1/2)" % self._print(b)
        return super()._print_Pow(expr, rational)


def check_result():
    new, old = build_result()
    txt = NoSqrtPrinter().doprint(new)
    allowed = {"x", "y", "z", "t", "Derivative", "pore_mask", "psi", "xi_g", "phi_t", "phi", "rho_v", "rho_vs", "T", "lam_c",
               "delta_w", "G_lim", "tau_phi", "W", "a_at", "rho_i", "sigma_v", "D_v", "L_sub", "k_a", "k_i", "k_r",
               "T_0", "C_g", "c_i", "c_r", "rho_r", "k_B", "gamma_iv", "m_w", "a_k", "alpha_c", "cos_th"}
    import re
    names = set(re.findall(r"[A-Za-z_][A-Za-z_0-9]*", txt))
    bad = sorted(names - allowed)
    reparsed = sp.sympify(txt)
    d = [sp.simplify(sp.expand(a - b)) for a, b in zip(reparsed, new)]
    for q in d:
        if q != 0:
            print("   nonzero difference:", str(q)[:400])
    open(os.path.join(HERE, "result_expr.txt"), "w").write(txt)
    print("RESULT: len", len(new), "; names outside the allowed set:", bad, "; reparsed minus built:",
          ["0" if q == 0 else "nonzero" for q in d], "; chars", len(txt))


if __name__ == "__main__":
    for fn in [check_s1, check_s2, check_s3, check_s4, check_s5, check_s8, check_s9, check_result, check_s7, check_s6]:
        fn()
        sys.stdout.flush()
