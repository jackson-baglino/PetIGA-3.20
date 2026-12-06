"""Self-contained checks for S043 (grains through pore_mask). Run: python scratch/check.py"""
import json
import numpy as np
import sympy as sp
from sympy import Derivative, Function, Symbol, Rational, Heaviside
from sympy.printing.str import StrPrinter
from sympy.printing.precedence import PRECEDENCE

x, y, z, t = sp.symbols('x y z t', real=True)
X = (x, y, z)
d = Symbol('d', real=True)
s = Symbol('s', real=True)

# ---------- names ----------
phi = Function('phi')(x, y, z, t)
phi_t = Function('phi_t')(x, y, z, t)
rho_v = Function('rho_v')(x, y, z, t)
T = Function('T')(x, y, z, t)
psi = Function('psi')(x, y, z, t)
pore_mask = Function('pore_mask')(x, y, z)
tau_phi = Function('tau_phi')
lam_c = Function('lam_c')
G_lim = Function('G_lim')
sigma_v = Function('sigma_v')
rho_vs = Function('rho_vs')
D_v = Function('D_v')
(W, xi_g, delta_w, rho_i, c_i, C_g, T_0, L_sub, k_i, k_a, k_r, rho_r, c_r, a_at, a_k,
 k_B, gamma_iv, m_w, alpha_c) = sp.symbols(
    'W xi_g delta_w rho_i c_i C_g T_0 L_sub k_i k_a k_r rho_r c_r a_at a_k k_B gamma_iv m_w alpha_c',
    positive=True)


def grad(f):
    return [Derivative(f, v) for v in X]


def div(F):
    return sum(Derivative(Fi, v) for Fi, v in zip(F, X))


def build(psi_f=psi, mask=pore_mask):
    w = delta_w + (1 - delta_w) * psi_f
    ng = (sum(Derivative(phi, v) ** 2 for v in X)) ** Rational(1, 2)
    Jd = [-D_v(T) * (1 - phi) / T * Derivative(rho_v * T, v) for v in X]
    Jat = [sigma_v(rho_v, T) * a_at * W * (rho_i - rho_v) * phi_t * Derivative(phi, v) / ng for v in X]
    J = [a + b for a, b in zip(Jd, Jat)]
    fi, fg, fr = w * phi, w * (1 - phi), 1 - w
    C = fi * rho_i * c_i + fg * C_g + fr * rho_r * c_r
    k = fi * k_i + fg * k_a + fr * k_r
    R_psi = psi_f - mask - div([xi_g ** 2 * Derivative(psi_f, v) for v in X])
    R_phit = phi_t - Derivative(phi, t)
    R_phi = (w * tau_phi(T) * (phi_t + G_lim(phi_t, rho_v, T))
             - div([psi_f * W ** 2 * Derivative(phi, v) for v in X])
             + psi_f * 2 * phi * (1 - phi) * (1 - 2 * phi)
             - psi_f * lam_c(T) * 30 * phi ** 2 * (1 - phi) ** 2 * (rho_v / rho_vs(T) - 1))
    R_m = Derivative(w * (rho_i * phi + (1 - phi) * rho_v), t) + div([psi_f * Ji for Ji in J])
    R_e = (Derivative(C * (T - T_0) + L_sub * w * (1 - phi) * rho_v, t)
           + div([-k * Derivative(T, v) + L_sub * psi_f * Ji for v, Ji in zip(X, J)]))
    R_lam = lam_c(T) - sp.sqrt(2) * W * rho_i * k_B * T / (6 * gamma_iv * m_w)
    R_tau = tau_phi(T) - W ** 2 * rho_i * k_B * T / (rho_vs(T) * gamma_iv * m_w) * (
        rho_i * (sp.Float('6.283185307179586') * m_w / (k_B * T)) ** Rational(1, 2) / alpha_c
        + a_k * (rho_i - rho_vs(T)) * W / D_v(T))
    R_at = a_at - 1 / sp.sqrt(2)
    R_ak = a_k - sp.Float('0.5539003')
    return dict(R_psi=R_psi, R_phit=R_phit, R_phi=R_phi, R_m=R_m, R_e=R_e, R_lam=R_lam,
                R_tau=R_tau, R_at=R_at, R_ak=R_ak, w=w, J=J, Jd=Jd, Jat=Jat, C=C, k=k)


# ---------- flat-wall Helmholtz profile (pore d>0, grain d<0) ----------
psi_g = Rational(1, 2) * sp.exp(d / xi_g)          # d<0
psi_p = 1 - Rational(1, 2) * sp.exp(-d / xi_g)     # d>0


def check_s1():
    r_g = sp.simplify(psi_g - xi_g ** 2 * sp.diff(psi_g, d, 2) - 0)
    r_p = sp.simplify(psi_p - xi_g ** 2 * sp.diff(psi_p, d, 2) - 1)
    jump = sp.simplify((psi_p - psi_g).subs(d, 0))
    djump = sp.simplify((sp.diff(psi_p, d) - sp.diff(psi_g, d)).subs(d, 0))
    print("S1: grain side psi - xi^2 psi'' - 0 =", r_g, "; pore side psi - xi^2 psi'' - 1 =", r_p,
          "; [psi] at wall =", jump, "; [psi'] at wall =", djump, "; psi(0) =", psi_p.subs(d, 0),
          "; pore_mask=1 => psi=1: R_psi =", sp.simplify(build(psi_f=sp.Integer(1), mask=1)['R_psi'].doit()))


def check_s2():
    # zero net excess (pore volume) and first moment on a flat wall
    ex0 = sp.integrate(psi_g, (d, -sp.oo, 0)) + sp.integrate(psi_p - 1, (d, 0, sp.oo))
    ex1 = sp.integrate(psi_g * d, (d, -sp.oo, 0)) + sp.integrate((psi_p - 1) * d, (d, 0, sp.oo))
    # discrete max principle and exact volume on a random 2D periodic voxel mask (FD M-matrix)
    import scipy.sparse as spr
    import scipy.sparse.linalg as spl
    rng = np.random.default_rng(1)
    n, h, xi = 96, 0.164, 0.5
    m = (rng.random((n, n)) < 0.5).astype(float)
    # make blobs: smooth random noise then threshold
    f = np.fft.ifft2(np.fft.fft2(rng.standard_normal((n, n))) * np.exp(-np.add.outer(np.fft.fftfreq(n) ** 2, np.fft.fftfreq(n) ** 2) * 400)).real
    m = (f > 0).astype(float)
    I = spr.identity(n)
    e = np.ones(n)
    D1 = spr.diags([-2 * e, e[:-1], e[:-1]], [0, 1, -1]).tolil()
    D1[0, -1] = 1
    D1[-1, 0] = 1
    L = (spr.kron(I, D1) + spr.kron(D1, I)) / h ** 2
    A = (spr.identity(n * n) - xi ** 2 * L).tocsc()
    ps = spl.spsolve(A, m.ravel())
    print("S2: flat-wall net excess int(psi - H) =", sp.simplify(ex0), "; first moment int(psi - H) d =",
          sp.simplify(ex1), "; 2D periodic FD solve (96^2, h=0.164 um, xi=0.5 um): min psi = %.3e, max psi = %.6f,"
          " sum(psi)-sum(mask) = %.2e (of %d)" % (ps.min(), ps.max(), ps.sum() - m.sum(), int(m.sum())))


def check_s3():
    P, F, dl = sp.symbols('P F dl')
    w = dl + (1 - dl) * P
    fi, fg, fr = w * F, w * (1 - F), 1 - w
    tot = sp.simplify(fi + fg + fr)
    vals = []
    for Pv in np.linspace(0, 1, 11):
        for Fv in np.linspace(0, 1, 11):
            for dv in (1e-6, 1e-3):
                a = [float(q.subs({P: Pv, F: Fv, dl: dv})) for q in (fi, fg, fr)]
                vals.append(min(a) >= -1e-15 and max(a) <= 1 + 1e-15)
    print("S3: f_i + f_g + f_r =", tot, "; all three in [0,1] on the grid psi,phi in [0,1], delta in {1e-6,1e-3}:",
          all(vals), "; w(psi=0) =", w.subs(P, 0), "; w(psi=1) =", w.subs(P, 1))


def check_s4():
    B = build()
    w = B['w']
    lhs = sp.diff(w * (rho_i * phi + (1 - phi) * rho_v), t)
    rhs = w * (1 - phi) * sp.diff(rho_v, t) + w * (rho_i - rho_v) * sp.diff(phi, t)
    lhs = lhs.subs(sp.diff(psi, t), 0)   # psi is time independent (S1)
    # 1D sharp limit: flux through a grain slab of thickness b (Helmholtz psi = e^{-b/2xi} cosh(y/xi))
    from scipy.integrate import quad
    out = []
    for b_over_xi in (10, 20, 40):
        b = b_over_xi
        integ = quad(lambda yy: 1.0 / (np.exp(-b / 2) * np.cosh(yy)), -b / 2, b / 2)[0]
        ratio = b / integ  # conductance of slab with weight psi relative to gas gap of same width
        out.append("b/xi=%d: G_slab/G_gap=%.2e (b/(pi xi) e^{-b/2xi}=%.2e)" % (b, ratio, b / np.pi * np.exp(-b / 2)))
    print("S4: d_t[w m] - [w(1-phi) d_t rho_v + w(rho_i-rho_v) d_t phi] =", sp.simplify(lhs - rhs), ";",
          "; ".join(out))


def check_s5():
    B = build()
    red = (sp.diff(B['C'] * (T - T_0), t) - L_sub * rho_i * sp.diff(B['w'] * phi, t)
           - sum(sp.diff(B['k'] * sp.diff(T, v), v) for v in X))
    diff = sp.simplify((B['R_e'] - L_sub * B['R_m']).doit() - red)
    Cb = B['C'].subs(delta_w, 0)
    print("S5: (R_e - L_sub R_m) - [d_t(C(T-T_0)) - L_sub rho_i d_t(w phi) - div(k grad T)] =", diff,
          "; C at psi=0:", sp.simplify(Cb.subs(psi, 0)), "; k at psi=0:", sp.simplify(B['k'].subs({delta_w: 0, psi: 0})),
          "; k at psi=1:", sp.expand(B['k'].subs(psi, 1)))


def check_s6():
    P = Function('P')(x, y, z)
    lhs = div([P * Derivative(phi, v) for v in X]).doit() / P
    rhs = sum(sp.diff(phi, v, 2) for v in X) + sum(sp.diff(sp.log(P), v) * sp.diff(phi, v) for v in X)
    print("S6: div(psi grad phi)/psi - [lap phi + grad(ln psi).grad phi] =", sp.simplify(lhs - rhs))


def check_s7():
    data = json.load(open('inputs/S039_answer.json'))
    names = ['phi_t', 'phi', 'tau_phi', 'G_lim', 'rho_v', 'T', 'lam_c', 'rho_vs', 'D_v', 'sigma_v']
    ld = {nm: Function(nm) for nm in names}
    for nm in ['W', 'rho_i', 'c_i', 'C_g', 'T_0', 'L_sub', 'k_i', 'k_a', 'a_at']:
        ld[nm] = {'W': W, 'rho_i': rho_i, 'c_i': c_i, 'C_g': C_g, 'T_0': T_0, 'L_sub': L_sub,
                  'k_i': k_i, 'k_a': k_a, 'a_at': a_at}[nm]
    ld.update({'x': x, 'y': y, 'z': z, 't': t, 'Derivative': Derivative})
    old = sp.parse_expr(data['result_expr'], local_dict=ld)
    B = build(psi_f=sp.Integer(1), mask=1)
    new = (B['R_phit'], B['R_phi'], B['R_m'], B['R_e'])
    diffs = [sp.simplify((a - b).doit()) for a, b in zip(new, old)]
    print("S7: psi=1 (no grains): my (R_phit, R_phi, R_m, R_e) minus S039 (R1..R4):", diffs,
          "; R_psi at psi=1, pore_mask=1:", sp.simplify(B['R_psi'].doit()))


def check_s8():
    # 1D: integral over (0,ell) of the conservation laws leaves only end fluxes
    ell = Symbol('ell', positive=True)
    xx = Symbol('xx')
    Fm = Function('Fm')(xx)
    integ = sp.integrate(sp.diff(Fm, xx), (xx, 0, ell))
    # numeric: arbitrary psi, phi, rho_v, T profiles with zero end flux
    xs = np.linspace(0, 1, 4001)
    ps = 0.5 * (1 + np.tanh((xs - 0.4) / 0.03))
    flux = ps * np.sin(np.pi * xs) ** 2 * np.exp(xs)   # psi*J vanishing at both ends
    tot = np.trapezoid(np.gradient(flux, xs), xs) if hasattr(np, 'trapezoid') else np.trapz(np.gradient(flux, xs), xs)
    print("S8: int_0^ell d_x(psi J) dx =", integ, "; closed ends example: int d_x(psi J) = %.2e" % tot)


def check_s9():
    B = build()
    # phi bound: at phi=1 with grad phi = 0
    r = Symbol('r')
    sub1 = {}
    Rp = B['R_phi'].doit()
    lap = Symbol('lap')
    repl = {sp.diff(phi, v, 2): lap / 3 for v in X}
    repl.update({sp.diff(phi, v): 0 for v in X})
    Rp1 = Rp.subs(repl).subs(phi, 1)
    Rp0 = Rp.subs(repl).subs(phi, 0)
    # rho_v touch point: rho_v = 0, grad rho_v = 0
    divJd = div([B['psi'] * Ji for Ji in B['Jd']]) if 'psi' in B else div([psi * Ji for Ji in B['Jd']])
    divJd = divJd.doit()
    rxx, ryy, rzz = sp.symbols('r_xx r_yy r_zz')
    rep = {sp.diff(rho_v, x, 2): rxx, sp.diff(rho_v, y, 2): ryy, sp.diff(rho_v, z, 2): rzz}
    divJd = divJd.subs(rep)
    rep2 = {sp.diff(rho_v, v): 0 for v in X}
    divJd = sp.simplify(divJd.subs(rep2).subs(rho_v, 0))
    target = -psi * D_v(T) * (1 - phi) * (rxx + ryy + rzz)
    print("S9: R_phi at phi=1, grad phi=0:", sp.simplify(Rp1), "; at phi=0:", sp.simplify(Rp0),
          "; div(psi J_d) at rho_v=0, grad rho_v=0 equals -psi D_v (1-phi) lap rho_v:", sp.simplify(divJd - target) == 0)


def check_s10():
    # inner operator with weights: (w/psi) tau phi_t = W^2 (phi_rr + (chi + n.grad ln psi) phi_r) - f' + ...
    rr = Symbol('r')
    chi, gl = sp.symbols('chi g_l')
    F = Function('F')(rr)
    P = sp.exp(gl * rr)  # local exponential weight: d_r ln psi = g_l
    # divergence in a frame with curvature chi: (1/A) d_r (A psi F'), A = 1 + chi r
    A = 1 + chi * rr
    op = sp.diff(A * P * sp.diff(F, rr), rr) / (A * P)
    target = sp.diff(F, rr, 2) + (chi / A + gl) * sp.diff(F, rr)
    print("S10: (1/(A psi)) d_r(A psi F') - [F'' + (chi/A + d_r ln psi) F'] =", sp.simplify(op - target),
          "; at r=0 the curvature term is chi + d_r ln psi")


def relax(case, W_=0.7, xi_=0.5, dl=1e-6, h=0.02, Tend=12.0):
    xs = np.arange(-8, 8 + h / 2, h)
    ps = np.where(xs < 0, 0.5 * np.exp(np.minimum(xs, 0) / xi_), 1 - 0.5 * np.exp(-np.maximum(xs, 0) / xi_))
    w = dl + (1 - dl) * ps
    if case == 'gap':     # grain | gas gap 1.5 um | ice
        ph = 0.5 * (1 - np.tanh((1.5 - xs) / (np.sqrt(2) * W_)))
        ph[xs < 0] = 0.0
    else:                 # grain | ice film 1.5 um | gas
        ph = 0.5 * (1 - np.tanh((xs - 1.5) / (np.sqrt(2) * W_)))
        ph[xs < 0] = 0.0
    pf = 0.5 * (ps[1:] + ps[:-1])
    dt = 0.2 * h * h / W_ ** 2
    nst = int(Tend / dt)
    for _ in range(nst):
        fl = pf * W_ ** 2 * np.diff(ph) / h
        dv = np.zeros_like(ph)
        dv[1:-1] = (fl[1:] - fl[:-1]) / h
        dv[0] = fl[0] / h
        dv[-1] = -fl[-1] / h
        fp = 2 * ph * (1 - ph) * (1 - 2 * ph)
        ph = ph + dt * (dv - ps * fp) / w
    gas = np.sum(w * (1 - ph)) * h
    ice = np.sum(w * ph) * h
    return xs, ps, w, ph, gas, ice


def check_s11():
    B = build()
    one = B['R_phi'].subs(phi, 1).subs(phi_t, 0).doit()
    one = sp.simplify(one.subs(G_lim(0, rho_v, T), 0))
    # phantom curvature on the pore side of a flat wall
    pc = sp.simplify(sp.diff(sp.log(psi_p), d))
    pc0 = pc.subs(d, 0)
    xs, ps, w, ph, gas, ice = relax('gap')
    gas0 = np.sum((w * (1 - 0.5 * (1 - np.tanh((1.5 - xs) / (np.sqrt(2) * 0.7))) * (xs >= 0)) * 1.0)[(xs > -8)]) * 0.02
    band = (ps > 0.01)
    print("S11: R_phi with phi=1 (ice next to a grain, any psi):", one,
          "; phantom curvature d_n ln psi on pore side =", pc, "(at wall:", pc0, ")",
          "; 1D relaxation grain|gas 1.5um|ice (W=0.7, xi=0.5 um, U=0): gas content int w(1-phi) from %.3f um to %.3e um;"
          " max gas fraction where psi>0.01: %.2e" % (gas0, gas, np.max((w * (1 - ph))[band])))


def check_s12():
    out = []
    for dl in (1e-6, 1e-3):
        for depth in (3, 7, 14, 20):
            P = 0.5 * np.exp(-depth)
            out.append("delta=%g, d=%dxi: psi/w=%.2e" % (dl, depth, P / (dl + (1 - dl) * P)))
    xs, ps, w, ph, gas, ice = relax('film')
    print("S12: rate factor psi/w inside a grain:", "; ".join(out),
          "; 1D relaxation grain|ice film 1.5um|gas (U=0): ice content int w phi from ~1.75 um to %.3e um" % ice)


def check_s13():
    from scipy.integrate import quad
    from scipy.special import i0e, i1e, k0e, k1e
    # (a) curved wall: tangential conductance excess int (psi - H)(1 + kappa d) dd = 0 + kappa*(-xi^2)
    kap = Symbol('kappa')
    ex = (sp.integrate(psi_g * (1 + kap * d), (d, -sp.oo, 0)) + sp.integrate((psi_p - 1) * (1 + kap * d), (d, 0, sp.oo)))
    # (b) grain-surface shift for a 2D disk grain of radius R (pore outside): psi(R) - 1/2
    shifts = []
    for Rx in (10.0, 20.0, 40.0):
        # inside A I0, outside 1 - B K0; continuity of psi and psi'
        I0, I1, K0, K1 = i0e(Rx), i1e(Rx), k0e(Rx), k1e(Rx)   # scaled: I*e^-R, K*e^R
        # A I0 e^R = 1 - B K0 e^-R ; A I1 e^R = B K1 e^-R  -> a = A e^R, b = B e^-R
        b = 1.0 / (K0 + K1 * I0 / I1)
        a = b * K1 / I1
        psiR = a * I0
        shifts.append((Rx, psiR - 0.5, (psiR - 0.5) * Rx))
    # (c) heat: interface resistance of the linear k(psi) across a grain-air and a grain-ice wall
    def M(k_p, k_g):
        f1 = quad(lambda u: 1 / (0.5 * np.exp(u) * k_p + (1 - 0.5 * np.exp(u)) * k_g) - 1 / k_g, -60, 0)[0]
        f2 = quad(lambda u: 1 / ((1 - 0.5 * np.exp(-u)) * k_p + 0.5 * np.exp(-u) * k_g) - 1 / k_p, 0, 60)[0]
        return f1 + f2
    Mra = M(0.02, 1.7)
    Mri = M(2.29, 1.7)
    xi = 0.5e-6
    dq = -xi * Mra / (10e-6 / 1.7 + 10e-6 / 0.02)
    # (d) phantom curvature relative to Gibbs-Thomson: d0/xi at the wall
    d0 = 1.331e-9
    # (e) voxel roughness transfer 1/(1 + (pi xi/h)^2)
    h = 0.164e-6
    tr = 1 / (1 + (np.pi * xi / h) ** 2)
    print("S13: (a) wall conductance excess =", sp.simplify(ex),
          "; (b) disk grain psi(R)-1/2 and R/xi*(psi(R)-1/2):", ["R/xi=%g: %.4e, %.4f" % s_ for s_ in shifts],
          "; (c) M_ra*k_a = %.4f, M_ri*k_i = %.4f (M in units 1/k times xi); series 10um grain + 10um air, xi=0.5um: dq/q = %.4f"
          % (Mra * 0.02, Mri * 2.29, dq),
          "; (d) d0/xi at 193 K, xi=0.5 um: %.2e" % (d0 / xi),
          "; (e) voxel-scale transfer at h=0.164 um, xi=0.5 um: %.3e" % tr)


def check_s14():
    import pint
    u = pint.UnitRegistry()
    Q = u.Quantity
    W_, xi_ = Q(0.7e-6, 'm'), Q(0.5e-6, 'm')
    rho_i_, rho_v_, T_ = Q(919, 'kg/m^3'), Q(6e-7, 'kg/m^3'), Q(200, 'K')
    D_ = Q(1.2e-5, 'm^2/s')
    phit_ = Q(1e-5, '1/s')
    L_ = Q(1e-6, 'm')     # generic length of a gradient
    tau_ = Q(1e4, 's')
    k_r_, rr_, cr_ = Q(1.7, 'W/m/K'), Q(2900, 'kg/m^3'), Q(840, 'J/kg/K')
    Lsub_ = Q(2.83e6, 'J/kg')
    terms = {
        'R_psi': [Q(1, ''), xi_ ** 2 / L_ ** 2],
        'R_phi': [tau_ * phit_, W_ ** 2 / L_ ** 2, Q(1, '')],
        'R_m': [rho_i_ * phit_, D_ / T_ / L_ * T_ * rho_v_ / L_, W_ * rho_i_ * phit_ / L_],
        'R_e': [rr_ * cr_ * T_ / Q(1, 's'), Lsub_ * rho_v_ / Q(1, 's'), k_r_ * T_ / L_ ** 2,
                Lsub_ * D_ * rho_v_ / L_ ** 2],
    }
    out = []
    for kname, ts in terms.items():
        dims = set(str(q.to_base_units().units) for q in ts)
        out.append("%s: %s" % (kname, " | ".join(sorted(dims))))
    print("S14:", "; ".join(out))


class NP(StrPrinter):
    def _print_Pow(self, expr, rational=False):
        b, e = expr.as_base_exp()
        bs = self.parenthesize(b, PRECEDENCE['Pow'], strict=False)
        if e.is_Rational and not e.is_Integer:
            es = '(%s)' % self._print(e)
        else:
            es = self.parenthesize(e, PRECEDENCE['Pow'], strict=False)
        return '%s**%s' % (bs, es)


def result_string():
    B = build()
    tup = (B['R_psi'], B['R_phit'], B['R_phi'], B['R_m'], B['R_e'], B['R_lam'], B['R_tau'], B['R_at'], B['R_ak'])
    return '(' + ', '.join(NP().doprint(r) for r in tup) + ')', tup


def check_result():
    sres, tup = result_string()
    open('scratch/result_expr.txt', 'w').write(sres)
    names_f = ['phi', 'phi_t', 'rho_v', 'T', 'psi', 'pore_mask', 'tau_phi', 'lam_c', 'G_lim', 'sigma_v', 'rho_vs', 'D_v']
    ld = {nm: Function(nm) for nm in names_f}
    for sym in (W, xi_g, delta_w, rho_i, c_i, C_g, T_0, L_sub, k_i, k_a, k_r, rho_r, c_r, a_at, a_k, k_B, gamma_iv, m_w, alpha_c):
        ld[str(sym)] = sym
    ld.update({'x': x, 'y': y, 'z': z, 't': t, 'Derivative': Derivative})
    parsed = sp.parse_expr(sres, local_dict=ld)
    diffs = [sp.simplify((a - b).doit()) for a, b in zip(parsed, tup)]
    bad = [tok for tok in ('sqrt', 'pi', 'exp', 'Abs', 'lambda', 'gamma(', 'beta', 'zeta') if tok in sres.replace('gamma_iv', '')]
    print("RESULT: len", len(parsed), "; parsed minus built:", diffs, "; forbidden tokens:", bad, "; chars", len(sres))


if __name__ == '__main__':
    for f in (check_s1, check_s2, check_s3, check_s4, check_s5, check_s6, check_s7, check_s8, check_s9,
              check_s10, check_s11, check_s12, check_s13, check_s14, check_result):
        f()
