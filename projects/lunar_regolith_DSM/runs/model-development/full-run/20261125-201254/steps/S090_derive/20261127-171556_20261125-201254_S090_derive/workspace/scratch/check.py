"""Checks for S090. Run: python scratch/check.py"""
import sys, os, math
import numpy as np
import sympy as sp
import mpmath as mp
from scipy.optimize import brentq
sys.path.insert(0, os.path.dirname(__file__))
from result import RESULT, EQ, N_EQ_ZERO
if not hasattr(np, 'trapz'):
    np.trapz = np.trapezoid

# ---------------- parameters.json values ----------------
k_B = 1.380649e-23; N_A = 6.02214076e23; m_w = 2.9915e-26
rho_i = 919.0; gamma_iv = 0.109; L_sub = 2.83e6
k_i, k_a, k_r = 2.29, 0.02, 1.7
c_i, c_a, c_r, rho_r = 1960.0, 1044.0, 840.0, 2900.0
M_a, p_a = 0.0289644, 101325.0
kp = [-5865.0, 22.24, 0.01375, -3.403e-05, 2.697e-08, 0.6918]
D_wa0, T_wa0, n_wa = 2.178e-05, 273.15, 1.81
T_lo, T_hi = 193.15, 273.15
# run / test lengths (S087 A2, A3)
L_x, L_y = 90e-6, 48e-6
h = L_x/600; W = h; xi_g = h; delta_g = h/2; R_gmin = 2.5e-6
eps_leak, eps_chi, eps_q = 0.01, 0.04, 0.05
ell_p, b_min, ell_T = 10e-6, 5e-6, 25e-6
alpha_cmin = 1e-4; eps_mach = 2.0**-52
delta_w, delta_a, eps_v, n_rho = 1e-6, 1e-5, 0.02, 100.0
q = [1.9582, -7.5986, 24.7965, -34.8477]; s_cap = 0.5


def P_vs(T):
    return math.exp(kp[0]/T + kp[1] + kp[2]*T + kp[3]*T**2 + kp[4]*T**3 + kp[5]*math.log(T))


def rho_vs(T):
    return m_w*P_vs(T)/(k_B*T)


def D_v(T):
    return D_wa0*(T/T_wa0)**n_wa


def d_0(T):
    return gamma_iv*m_w/(rho_i*k_B*T)


R_ref = L_y/2


def Qf(s):
    return 1 + q[0]*s**2 + q[1]*s**4 + q[2]*s**6 + q[3]*s**8


# ---------------- group A ----------------
t, x = sp.symbols('t x', real=True)
dw, da, ri, rr, ci, cr, Cg, Ls, T0 = sp.symbols('delta_w delta_a rho_i rho_r c_i c_r C_g L_sub T_0', positive=True)


def check_wdt():
    psi = sp.Function('psi_s')(x, t)
    S = sp.Function('S')
    w = dw + (1 - dw)*S(psi)
    lhs = sp.diff(w, t)
    rhs = (1 - dw)*sp.Subs(sp.Derivative(S(sp.Symbol('u')), sp.Symbol('u')), sp.Symbol('u'), psi).doit()*sp.diff(psi, t)
    r1 = sp.simplify(lhs - rhs)
    # time derivative of R_psi = psi - P_m(x) - ell^2 psi_xx: no source left
    ell = sp.Symbol('ell_s', positive=True)
    Pm = sp.Function('P_m')(x)
    Rpsi = psi - Pm - ell**2*sp.diff(psi, x, 2)
    dR = sp.diff(Rpsi, t)
    pt = sp.Function('v')(x, t)
    dR2 = sp.simplify(dR.subs(sp.diff(psi, t), pt).doit())
    # dS_sh formula vs finite difference at m = ell_s/xi_g
    m = math.sqrt(2*delta_g*R_gmin)/xi_g
    Ssh = lambda p: (2*min(max(p, 0), .5))**m*(1 - (2 - 2*max(min(p, 1), .5))**m/2)
    dSsh = lambda p: m*((2*min(max(p, 0), .5))**(m - 1) + (2 - 2*max(min(p, 1), .5))**(m - 1) - 1)
    ps = np.linspace(-0.2, 1.2, 1401)
    err = max(abs((Ssh(p + 1e-7) - Ssh(p - 1e-7))/2e-7 - dSsh(p)) for p in ps if abs(p - .5) > 1e-6)
    print(f"WDT: d_t w - (1-delta_w) S'(psi_s) d_t psi_s = {r1} ; d_t R_psi = {dR} (linear in d_t psi_s, no source) ;"
          f" max|FD - dS_sh| = {err:.1e} at m = {m:.4f} ; dS_sh(-0.1), dS_sh(1.1) = {dSsh(-.1)}, {dSsh(1.1)}")


def check_dag():
    ag = lambda p: delta_a + (1 - delta_a)*min(max(1 - p, 0), 1)
    ts = np.linspace(0.01, 6.2, 2000)
    ph = lambda tt: 0.5 + 0.7*math.sin(tt)        # crosses phi = 0 and phi = 1
    dph = lambda tt: 0.7*math.cos(tt)
    errs, n_act = [], 0
    for tt in ts:
        p = ph(tt)
        if min(abs(p), abs(p - 1)) < 1e-4:
            continue
        H = 1.0 if 0 < p < 1 else 0.0
        n_act += (H == 0)
        fd = (ag(ph(tt + 1e-7)) - ag(ph(tt - 1e-7)))/2e-7
        errs.append(abs(fd - (-(1 - delta_a)*H*dph(tt))))
    print(f"DAG: max |FD d_t a_g - (-(1-delta_a) H_g d_t phi)| = {max(errs):.1e} over {len(errs)} times, {n_act} with an active clamp")


def _fields():
    f = {n: sp.Function(n)(t) for n in ['phi', 'rho_v', 'T', 'w', 'a_g']}
    return f


def check_dm():
    f = _fields()
    m = f['w']*(ri*f['phi'] + f['a_g']*f['rho_v'])
    form = sp.diff(f['w'], t)*(ri*f['phi'] + f['a_g']*f['rho_v']) + f['w']*(ri*sp.diff(f['phi'], t) + f['a_g']*sp.diff(f['rho_v'], t) + f['rho_v']*sp.diff(f['a_g'], t))
    r = sp.simplify(sp.diff(m, t) - form)
    # inside the clamp-inactive range, a_g = delta_a + (1-delta_a)(1-phi)
    ag_in = da + (1 - da)*(1 - f['phi'])
    r2 = sp.simplify(sp.diff(ag_in, t) + (1 - da)*sp.diff(f['phi'], t))
    print(f"DM: d_t m_t - dm_dt formula = {r} ; d_t a_g + (1-delta_a) d_t phi (0<phi<1) = {r2}")
    return f


def check_dC():
    f = _fields()
    C = ci*ri*f['w']*f['phi'] + Cg*f['w']*(1 - f['phi']) + cr*rr*(1 - f['w'])
    Ct = C*(f['T'] - T0)
    form = C*sp.diff(f['T'], t) + (f['T'] - T0)*(sp.diff(f['w'], t)*(ci*ri*f['phi'] + Cg*(1 - f['phi']) - cr*rr) + f['w']*(ci*ri - Cg)*sp.diff(f['phi'], t))
    print(f"DC: d_t C_t - dC_dt formula = {sp.simplify(sp.diff(Ct, t) - form)}")


def check_de():
    f = _fields()
    C = ci*ri*f['w']*f['phi'] + Cg*f['w']*(1 - f['phi']) + cr*rr*(1 - f['w'])
    e = C*(f['T'] - T0) + Ls*f['w']*f['a_g']*f['rho_v']
    dC = sp.diff(C*(f['T'] - T0), t)
    form = dC + Ls*(sp.diff(f['w'], t)*f['a_g']*f['rho_v'] + f['w']*f['rho_v']*sp.diff(f['a_g'], t) + f['w']*f['a_g']*sp.diff(f['rho_v'], t))
    print(f"DE: d_t e_t - de_dt formula = {sp.simplify(sp.diff(e, t) - form)}")


def check_cons():
    f = _fields()
    C = ci*ri*f['w']*f['phi'] + Cg*f['w']*(1 - f['phi']) + cr*rr*(1 - f['w'])
    m = f['w']*(ri*f['phi'] + f['a_g']*f['rho_v'])
    e = C*(f['T'] - T0) + Ls*f['w']*f['a_g']*f['rho_v']
    ident = sp.diff(e, t) - Ls*sp.diff(m, t) - (sp.diff(C*(f['T'] - T0), t) - Ls*ri*(f['w']*sp.diff(f['phi'], t) + f['phi']*sp.diff(f['w'], t)))
    # 1D closed domain: flux F(x,t) vanishing at both ends; int d_x F dx = 0
    Lx = sp.Symbol('L', positive=True)
    Fx = x**2*(Lx - x)**2*(1 + x)*sp.exp(-t)
    tot = sp.simplify(sp.integrate(sp.diff(Fx, x), (x, 0, Lx)))
    # numeric: storage that is not the exact derivative breaks conservation (clamp active)
    # trajectory with phi > 1 for part of the time: int_0^tf of (exact - unclamped) a_g rate
    ph = lambda tt: 0.5 + 0.7*np.sin(tt)
    tt = np.linspace(0, math.pi/2, 200001)
    ag_ex = delta_a + (1 - delta_a)*np.clip(1 - ph(tt), 0, 1)
    rate_exact = np.where((ph(tt) > 1) | (ph(tt) < 0), 0.0, -(1 - delta_a)*0.7*np.cos(tt))
    rate_unclamped = -(1 - delta_a)*0.7*np.cos(tt)
    int_ex = np.trapz(rate_exact, tt)
    int_un = np.trapz(rate_unclamped, tt)
    print(f"CONS: (de - L dm) - (dC - L rho_i d_t(w phi)) = {sp.simplify(ident)} ; closed 1D int d_x F = {tot} ;"
          f" t in [0, pi/2], phi up to 1.2: a_g(end)-a_g(0) = {ag_ex[-1]-ag_ex[0]:.6f}, int exact rate = {int_ex:.6f}, int unclamped rate = {int_un:.6f} (mismatch {int_un-(ag_ex[-1]-ag_ex[0]):.4f})")


def check_cg():
    vals = {T0v: c_a*p_a*M_a/(N_A*k_B*T0v) for T0v in (193.15, 200.0, 273.15)}
    print("CG: C_g(T_0) = c_a p M_a/(N_A k_B T_0): " + ", ".join(f"{k} K: {v:.1f}" for k, v in vals.items()) + " J m^-3 K^-1 ; R = N_A k_B = %.6f" % (N_A*k_B))


def check_ak():
    mp.mp.dps = 25
    P0 = lambda e: (1 - mp.tanh(e/mp.sqrt(2)))/2
    Fh = mp.quad(lambda e: 1 - P0(e), [-mp.inf, 0])
    Gint = lambda e: e/2 + mp.log(mp.cosh(e/mp.sqrt(2)))/mp.sqrt(2)   # int_0^eta (1-Phi0)
    dP = lambda e: -(1/(2*mp.sqrt(2)))*mp.sech(e/mp.sqrt(2))**2
    gp = lambda p: 30*p**2*(1 - p)**2
    Kh = mp.quad(lambda e: gp(P0(e))*dP(e)*Gint(e), [-mp.inf, 0, mp.inf])
    Gchk = mp.quad(lambda e: 1 - P0(e), [0, 1.3]) - Gint(1.3)
    sech6 = mp.quad(lambda u: mp.sech(u)**6*mp.log(mp.cosh(u)), [-mp.inf, 0, mp.inf])
    print(f"AK: F_hat = {mp.nstr(Fh,10)} (ln2/sqrt2 = {mp.nstr(mp.log(2)/mp.sqrt(2),10)}) ; K_hat = {mp.nstr(Kh,10)} ((ln2-47/60)/sqrt2 = {mp.nstr((mp.log(2)-mp.mpf(47)/60)/mp.sqrt(2),10)}) ;"
          f" int sech^6 ln cosh = {mp.nstr(sech6,12)} vs 188/225-(16/15)ln2 = {mp.nstr(mp.mpf(188)/225-mp.mpf(16)/15*mp.log(2),12)} ;"
          f" a_k = {mp.nstr(Fh-Kh,10)} vs 47/(60 sqrt2) = {mp.nstr(mp.mpf(47)/(60*mp.sqrt(2)),10)} ; a_e = {mp.nstr(mp.mpf(47)/(60*mp.sqrt(2))-mp.pi/4*1e-5,8)} ; G-check {mp.nstr(Gchk,3)}")


def check_g30():
    p = sp.Symbol('p')
    I = sp.integrate(p**2*(1 - p)**2, (p, 0, 1))
    print(f"G30: int_0^1 p^2(1-p)^2 dp = {I} ; c_g = {1/I} ; int_0^1 c_g p^2(1-p)^2 = {sp.integrate(30*p**2*(1-p)**2,(p,0,1))} ; int_0^1 30p^2(1-p)^2 ln p = {sp.integrate(30*p**2*(1-p)**2*sp.log(p),(p,0,1))}")


def check_rref():
    eps_rho = lambda T0v: d_0(T0v)/(n_rho*R_ref)
    nmax = d_0(T_lo)*rho_vs(T_lo)/(R_ref*eps_mach*rho_i)
    print(f"RREF: R_ref = {R_ref*1e6:.1f} um ; eps_rho = {eps_rho(T_lo):.4e} (193.15 K), {eps_rho(T_hi):.4e} (273.15 K) ; n_rho in [100, {nmax:.1f}] ; rho_vs(T_lo) = {rho_vs(T_lo):.4e}, rho_vs(T_hi) = {rho_vs(T_hi):.4e} kg m^-3")


def kin():
    ell_kmax = math.sqrt(2*math.pi*m_w/(k_B*T_hi))*D_v(T_hi)/alpha_cmin
    ell_kmin = math.sqrt(2*math.pi*m_w/(k_B*T_lo))*D_v(T_lo)
    ln_t = math.log(math.sqrt(2)/delta_a**1.5)
    c_t = math.sqrt(2)*W*ln_t
    return ell_kmax, ell_kmin, ln_t, c_t


def check_dwda():
    ell_kmax, ell_kmin, ln_t, c_t = kin()
    up_leak = eps_leak*(ell_p - c_t)/(ell_p + 2*ell_kmax)
    up_wet = W/(n_rho*R_ref)
    lo = eps_mach*rho_i/rho_vs(T_lo)
    print(f"DWDA: delta_w in [{eps_mach/delta_a:.2e}, 1e-5], value 1e-6 ; ln_t = {ln_t:.4f} ; c_t = {c_t*1e6:.4f} um ; ell_kmax = {ell_kmax:.4e} m ;"
          f" delta_a in [{lo:.3e}, min({up_leak:.3e}, {up_wet:.3e})], value 1e-5")


def check_epsv():
    ell_kmax, ell_kmin, ln_t, c_t = kin()
    Qc = Qf(s_cap)
    lo = Qc*d_0(T_lo)/ell_kmin
    up = 1 - math.sqrt(eps_chi)*d_0(T_lo)/W
    eps_rho = d_0(T_lo)/(n_rho*R_ref)
    e_neg = Qc*eps_rho/eps_v*d_0(T_lo)/ell_kmin
    print(f"EPSV: Q(s_cap) = {Qc:.5f} ; ell_kmin = {ell_kmin:.4e} m ; eps_v in [{lo:.4f}, {up:.5f}] ; value 0.02 inside: {lo <= eps_v <= up} ;"
          f" e_neg(0.02) = {e_neg:.3e} vs eps_rho = {eps_rho:.3e} ; e_lim = eps_rho/eps_v = {eps_rho/eps_v:.3e}")


def B_m(m):
    return math.sqrt(math.pi)*math.gamma(m/2)/math.gamma((m + 1)/2)


def check_xleak():
    m = math.sqrt(2*delta_g*R_gmin)/xi_g
    B = B_m(m)
    fl = lambda xx, mm: xx/mm*2**(mm - 1)*math.exp(-xx/2)/B_m(mm) - eps_leak
    xl = brentq(lambda xx: fl(xx, m), 2*m, 200)
    c = eps_leak*m*B/2**m
    xw = float(-2*mp.lambertw(-c, -1).real)
    x1 = brentq(lambda xx: fl(xx, 1.0), 2, 200)
    # leak law is decreasing in x for x > 2m; root bracket [2m, 400]
    mmax = brentq(lambda mm: brentq(lambda xx: fl(xx, mm), mm, 400)*xi_g - b_min, 1.5, 20)
    print(f"XLEAK: m = {m:.4f} ; B_m = {B:.5f} ; x_leak = {xl:.4f} (Lambert W_-1 form {xw:.4f}) ; x_leak(m=1) = {x1:.4f} (S048 11.8687) ;"
          f" ell_leak = x_leak xi_g = {xl*xi_g*1e6:.4f} um ; ell_leak <= b_min requires m <= {mmax:.2f}")
    return xl, B


def check_thin():
    ell_s = math.sqrt(2*delta_g*R_gmin)
    f = lambda b: b/2 - ell_s*math.acosh(math.exp(b/(2*ell_s))/2) - delta_g
    lo = 2*ell_s*math.log(2) + 1e-12
    b_root = brentq(f, lo, 50*ell_s)
    b_cf = 2*delta_g - ell_s*math.log(math.exp(delta_g/ell_s) - 1)
    # symbolic: u - acosh(e^u/2) = c  with u = c - ln(e^c - 1)/2
    c = sp.Symbol('c', positive=True)
    u = c - sp.log(sp.exp(c) - 1)/2
    res = max(abs(float((sp.cosh(u - c) - sp.exp(u)/2).subs(c, cv))) for cv in (0.05, 0.1225, 0.5, 2.0))
    print(f"THIN: ell_s = {ell_s*1e6:.4f} um ; root of S049 S8 equation = {b_root*1e6:.5f} um ; closed form 2 delta_g - ell_s ln(e^(delta_g/ell_s)-1) = {b_cf*1e6:.5f} um ;"
          f" symbolic cosh(u-c) - e^u/2 = {res} ; approx ell_s ln(ell_s/delta_g) = {ell_s*math.log(ell_s/delta_g)*1e6:.4f} um")


def check_jk():
    mp.mp.dps = 25
    s = mp.mpf(k_i)/mp.mpf(k_a)
    kap = lambda p: 1 + (s - 1)*p
    # M_g k_a and M_i k_i by quadrature in p (S042 S8/S9)
    p0 = lambda e: (1 - mp.tanh(e/mp.sqrt(2)))/2
    # S042 S8: k_a M_g = int [(1-phi0)/kappa - Theta(eta)] d eta ; k_i M_i = int [s phi0/kappa - Theta(-eta)] d eta
    Mg = mp.quad(lambda e: (1 - p0(e))/kap(p0(e)) - (1 if e > 0 else 0), [-mp.inf, 0, mp.inf])
    Mi = mp.quad(lambda e: s*p0(e)/kap(p0(e)) - (1 if e < 0 else 0), [-mp.inf, 0, mp.inf])
    print(f"JK: J_k = ln(k_i/k_a)/sqrt2 = {mp.nstr(mp.log(s)/mp.sqrt(2),12)} ; eta-quadrature k_a M_g = {mp.nstr(Mg,12)}, k_i M_i = {mp.nstr(Mi,12)}")


def check_gg():
    mp.mp.dps = 30
    s = mp.mpf(k_i)/mp.mpf(k_a)
    kap = lambda p: 1 + (s - 1)*p
    gp = lambda p: 30*p**2*(1 - p)**2
    tg = lambda p: -mp.log((s + 1)*p/kap(p))/mp.sqrt(2)
    ti = lambda p: -mp.log(kap(p)/((1 - p)*(s + 1)))/mp.sqrt(2)
    gg, gi = -mp.log(s + 1)/mp.sqrt(2), mp.log(s + 1)/mp.sqrt(2)
    Gg, eg = mp.quad(lambda p: gp(p)*tg(p), [0, 0.5, 1], error=True)
    Gi, ei = mp.quad(lambda p: gp(p)*ti(p), [0, 0.5, 1], error=True)
    Gg, Gi = Gg - gg, Gi - gi
    Ik, ek = mp.quad(lambda p: gp(p)*mp.log(kap(p)), [0, 0.5, 1], error=True)
    # independent check of tau_g, tau_i: direct eta-quadrature of k_a int_0^eta (1-phi0)/k
    eta = mp.mpf('0.7')
    p0 = lambda e: (1 - mp.tanh(e/mp.sqrt(2)))/2
    tg_eta = mp.quad(lambda e: (1 - p0(e))/kap(p0(e)), [0, eta])
    ti_eta = s*mp.quad(lambda e: p0(e)/kap(p0(e)), [0, eta])
    # double precision trapezoid cross-check
    pp = np.linspace(0, 1, 200001)[1:-1]
    trap = np.trapz(30*pp**2*(1-pp)**2*np.log(1+(float(s)-1)*pp), pp)
    print(f"GG: G_g = {mp.nstr(Gg,12)} (quad error est {mp.nstr(eg,2)}) ; G_i = {mp.nstr(Gi,12)} ; G_g + G_i = {mp.nstr(Gg+Gi,3)} ; I_kap = {mp.nstr(Ik,12)} (err {mp.nstr(ek,2)}), trapz {trap:.8f} ;"
          f" (47/60 + I_kap)/sqrt2 = {mp.nstr((mp.mpf(47)/60+Ik)/mp.sqrt(2),12)} ; tau_g(eta=0.7): eta-quad {mp.nstr(tg_eta,10)} closed {mp.nstr(tg(p0(eta)),10)} ; tau_i: {mp.nstr(ti_eta,10)} closed {mp.nstr(ti(p0(eta)),10)} ; G_g - J_k = {mp.nstr(Gg-mp.log(s)/mp.sqrt(2),5)}")


def check_mra():
    mp.mp.dps = 25
    ka, kr = mp.mpf(k_a), mp.mpf(k_r)
    psi = lambda y: mp.exp(y)/2 if y < 0 else 1 - mp.exp(-y)/2
    k = lambda y: psi(y)*ka + (1 - psi(y))*kr
    integ = lambda y: 1/k(y) - (1/ka if y > 0 else 1/kr)
    M, err = mp.quad(integ, [-mp.inf, 0, mp.inf], error=True)
    cf = mp.log((ka + kr)/(2*ka)) + ka/kr*mp.log((ka + kr)/(2*kr))
    # with delta_w: k = w k_a + (1-w) k_r, w = delta_w + (1-delta_w) psi
    # same integral written in psi (grain side d y = d psi/psi, pore side d y = d psi/(1-psi)), with the delta_w floor
    def Mpsi(dwv):
        kw = lambda u: (dwv + (1 - dwv)*u)*ka + (1 - dwv)*(1 - u)*kr
        krw = dwv*ka + (1 - dwv)*kr
        g = mp.quad(lambda u: (1/kw(u) - 1/krw)/u, [0, mp.mpf(1)/2])
        pz = mp.quad(lambda u: (1/kw(u) - 1/ka)/(1 - u), [mp.mpf(1)/2, 1])
        return g + pz
    M0 = Mpsi(mp.mpf(0))
    Mw = Mpsi(mp.mpf('1e-6'))
    print(f"MRA: psi-form quadrature, delta_w = 0: {mp.nstr(-ka*M0,12)}")
    print(f"MRA: -k_a M_ra/xi_g by quadrature = {mp.nstr(-ka*M,12)} (err est {mp.nstr(err,2)}) ; closed form = {mp.nstr(cf,12)} ; with delta_w = 1e-6: {mp.nstr(-ka*Mw,12)}")


def check_cang():
    cf = (math.pi**2 - 6)*math.log(2)/12
    # kernel K(s) = Phi'^2/int Phi'^2, Phi = 1/(1+exp(sqrt2 s)); second moment
    ss = np.linspace(-25, 25, 20001)
    Ph = 1/(1 + np.exp(np.sqrt(2)*ss))
    K = (np.sqrt(2)*Ph*(1 - Ph))**2
    K /= np.trapz(K, ss)
    mom2 = np.trapz(ss**2*K, ss)
    lnpsi = lambda y: np.where(y < 0, y - np.log(2), np.log1p(-np.exp(-np.abs(y))/2))
    out = []
    for a in (0.02, 0.05, 0.2, 1.0):
        yy = np.linspace(-12, 12, 4801)
        sg = np.linspace(-14, 14, 2801)
        Ks = np.interp(sg, ss, K)
        lt = np.array([np.trapz(Ks*lnpsi(y + a*sg), sg) for y in yy])
        ex = np.trapz(np.exp(lt) - np.exp(lnpsi(yy)), yy)
        out.append(f"a={a}: ell_ex/(a^2 xi) = {ex/a**2:.5f}")
    print(f"CANG: c_ang = (pi^2-6) ln2/12 = {cf:.7f} ; <s^2>_K = {mom2:.6f} vs (pi^2-6)/6 = {(math.pi**2-6)/6:.6f} ; int_0^inf psi (ln psi)'' dy = -ln2 ; " + " ; ".join(out))


def check_ells():
    ell_s = math.sqrt(2*delta_g*R_gmin)
    print(f"ELLS: kappa_gmax = 1/R_gmin = {1/R_gmin:.1f} m^-1 ; ell_s = {ell_s*1e6:.4f} um ; m_sh = {ell_s/xi_g:.4f} ; e_sh = ell_s^2 kappa/2 = {ell_s**2/R_gmin/2*1e9:.2f} nm = delta_g {delta_g*1e9:.1f} nm")


# ---------------- units and parsing ----------------
UNITS = {
 'x': 'm', 'y': 'm', 'z': 'm', 't': 's',
 'phi': '1', 'rho_v': 'kg/m**3', 'T': 'K', 'psi_s': '1', 'S_sh': '1', 'dS_sh': '1', 'w_wt': '1', 'a_g': '1',
 'C_v': 'J/m**3/K', 'm_t': 'kg/m**3', 'C_v_t': 'J/m**3', 'e_t': 'J/m**3', 'w_dt': '1/s', 'da_g': '1/s', 'H_g': '1',
 'dm_dt': 'kg/m**3/s', 'dC_dt': 'W/m**3', 'de_dt': 'W/m**3', 'k_v': 'W/m/K', 'J_x': 'kg/m**2/s', 'J_y': 'kg/m**2/s', 'J_z': 'kg/m**2/s',
 'delta_w': '1', 'delta_a': '1', 'c_i': 'J/kg/K', 'rho_i': 'kg/m**3', 'C_g': 'J/m**3/K', 'c_r': 'J/kg/K', 'rho_r': 'kg/m**3',
 'T_0': 'K', 'L_sub': 'J/kg', 'c_a': 'J/kg/K', 'p_a': 'Pa', 'M_a': 'kg/mol', 'N_A': '1/mol', 'k_B': 'J/K',
 'R_ref': 'm', 'L_y': 'm', 'L_x': 'm', 'n_rho': '1', 'eps_rho': '1', 'gamma_iv': 'J/m**2', 'm_w': 'kg', 'c_g': '1',
 'F_hat': '1', 'K_hat': '1', 'a_k': '1', 'a_e': '1', 'eps_v': '1', 'q_2': '1', 'q_4': '1', 'q_6': '1', 'q_8': '1',
 's_cap': '1', 'Q_cap': '1', 'h_m': 'm', 'W': 'm', 'xi_g': 'm', 'kappa_gmax': '1/m', 'R_gmin': 'm', 'delta_g': 'm',
 'ell_s': 'm', 'm_sh': '1', 'B_m': '1', 'x_leak': '1', 'eps_leak': '1', 'ell_leak': 'm', 'ell_thin': 'm', 'J_k': '1',
 'k_i': 'W/m/K', 'k_a': 'W/m/K', 'k_r': 'W/m/K', 'G_g': '1', 'I_kap': '1', 'm_ra': '1', 'c_ang': '1', 'eps_mach': '1',
 'ln_t': '1', 'c_t': 'm', 'ell_kmax': 'm', 'ell_kmin': 'm', 'T_hi': 'K', 'T_lo': 'K', 'alpha_cmin': '1', 'D_v': 'm**2/s',
 'd_0': 'm', 'rho_vs': 'kg/m**3', 'ell_p': 'm', 'eps_chi': '1', 'b_min': 'm', 'eps_q': '1', 'ell_T': 'm',
 'cos_theta': '1', 'sin_theta': '1', 'chi_c': '1/m', 'eps_th': '1',
}
FUNCS = ['phi', 'rho_v', 'T', 'psi_s', 'S_sh', 'dS_sh', 'w_wt', 'a_g', 'C_v', 'm_t', 'C_v_t', 'e_t', 'w_dt', 'da_g', 'H_g',
         'dm_dt', 'dC_dt', 'de_dt', 'k_v', 'J_x', 'J_y', 'J_z', 'D_v', 'd_0', 'rho_vs']


def parse():
    loc = {n: sp.Function(n) for n in FUNCS}
    for n in UNITS:
        if n not in loc:
            loc[n] = sp.Symbol(n)
    loc.update({'Min': sp.Min, 'Max': sp.Max, 'Derivative': sp.Derivative, 'log': sp.log, 'exp': sp.exp, 'pi': sp.pi})
    return sp.parse_expr(RESULT, local_dict=loc, evaluate=False)


def check_units():
    import pint
    ur = pint.UnitRegistry()
    U = {k: ur.Quantity(1, v) for k, v in UNITS.items()}

    def un(e):
        if isinstance(e, sp.Symbol):
            return U[e.name]
        if e.is_Number or e == sp.pi:
            return ur.Quantity(1, '')
        if isinstance(e, sp.Derivative):
            q = un(e.expr)
            for v, c in e.variable_count:
                q = q/U[v.name]**int(c)
            return q
        if isinstance(e, (sp.Min, sp.Max)):
            qs = [un(a) for a in e.args]
            for qq in qs:
                assert qq.dimensionality == qs[0].dimensionality, ('MinMax', e)
            return qs[0]
        if isinstance(e, (sp.log, sp.exp)):
            assert un(e.args[0]).dimensionless, ('logexp', e)
            return ur.Quantity(1, '')
        if isinstance(e, sp.Pow):
            b = un(e.base)
            if b.dimensionless:
                return ur.Quantity(1, '')
            return ur.Quantity(1, b.units**float(e.exp))
        if isinstance(e, sp.Mul):
            q = ur.Quantity(1, '')
            for a in e.args:
                q = q*un(a)
            return q
        if isinstance(e, sp.Add):
            qs = [un(a) for a in e.args]
            for qq in qs:
                assert qq.dimensionality == qs[0].dimensionality, ('Add', e, [str(z.units) for z in qs])
            return qs[0]
        if isinstance(e, sp.core.function.AppliedUndef):
            return U[e.func.__name__]
        raise ValueError(type(e))
    tup = parse()
    rep = []
    for i, e in enumerate(tup):
        try:
            q = un(e)
            rep.append(f"{i+1}:{q.units:~}" if not q.dimensionless else f"{i+1}:1")
        except AssertionError as err:
            rep.append(f"{i+1}:FAIL {err}")
    print("UNITS: " + " ; ".join(rep))


def check_values():
    xl, B = check_xleak.__wrapped__() if hasattr(check_xleak, '__wrapped__') else (None, None)
    ell_kmax, ell_kmin, ln_t, c_t = kin()
    ell_s = math.sqrt(2*delta_g*R_gmin)
    m = ell_s/xi_g
    Bm = B_m(m)
    xl = brentq(lambda xx: xx/m*2**(m - 1)*math.exp(-xx/2)/Bm - eps_leak, 2*m, 200)
    ell_thin = 2*delta_g - ell_s*math.log(math.exp(delta_g/ell_s) - 1)
    Jk = math.log(k_i/k_a)/math.sqrt(2); Gg = 3.36120802; mra = math.log((k_a+k_r)/(2*k_a)) + k_a/k_r*math.log((k_a+k_r)/(2*k_r))
    cang = (math.pi**2 - 6)*math.log(2)/12
    Qc = Qf(s_cap)
    ineq = {
        'n_rho lo': 100 - n_rho,
        'n_rho hi': n_rho - d_0(T_lo)*rho_vs(T_lo)/(R_ref*eps_mach*rho_i),
        'dw hi': delta_w - 1e-5, 'dw lo': eps_mach/delta_a - delta_w,
        'da leak': delta_a - eps_leak*(ell_p - c_t)/(ell_p + 2*ell_kmax), 'da wet': delta_a - W/(n_rho*R_ref),
        'da round': eps_mach*rho_i/rho_vs(T_lo) - delta_a,
        'ev lo': Qc*d_0(T_lo)/ell_kmin - eps_v, 'ev hi': eps_v - (1 - math.sqrt(eps_chi)*d_0(T_lo)/W),
        'm>=1': xi_g - ell_s, 'leak': xl*xi_g - b_min, 'thin': ell_thin - b_min,
        'W heat': W - eps_q*ell_T/(2*Jk*(1 - k_a/k_i)), 'W GT': W - eps_q*ell_T/(2*Gg), 'xi heat': xi_g - eps_q*ell_T/(2*mra),
        'angle lo (20 deg)': cang*math.cos(math.radians(20))**2*W**2*2e5/(math.radians(2)*math.sin(math.radians(20))) - xi_g,
    }
    print("VALUES: B_m = %.5f, x_leak = %.4f ; " % (Bm, xl) + " ; ".join(f"{k} {v:.3g}" for k, v in ineq.items()) + " ; failing: " + str([k for k, v in ineq.items() if v > 0]))


def check_result():
    tup = parse()
    names = set()
    for e in tup:
        names |= {s.name for s in e.free_symbols}
        names |= {f.func.__name__ for f in e.atoms(sp.core.function.AppliedUndef)}
    undeclared = sorted(n for n in names if n not in UNITS)
    reserved = [n for n in names if n in ('E', 'I', 'S', 'N', 'O', 'Q', 'e', 'beta', 'gamma', 'lambda', 'zeta')]
    print(f"RESULT: entries {len(tup)} (= 0: 1-{N_EQ_ZERO}, <= 0: {N_EQ_ZERO+1}-{len(tup)}) ; chars {len(RESULT)} (< 6000: {len(RESULT) < 6000}) ; undeclared {undeclared} ; reserved {reserved} ; names used {len(names)}")


if __name__ == '__main__':
    for fn in [check_wdt, check_dag, check_dm, check_dC, check_de, check_cons, check_cg, check_ak, check_g30, check_rref,
               check_dwda, check_epsv, check_xleak, check_thin, check_jk, check_gg, check_mra, check_cang, check_ells,
               check_values, check_units, check_result]:
        try:
            fn()
        except Exception as ex:
            print(fn.__name__, 'ERROR', repr(ex))
