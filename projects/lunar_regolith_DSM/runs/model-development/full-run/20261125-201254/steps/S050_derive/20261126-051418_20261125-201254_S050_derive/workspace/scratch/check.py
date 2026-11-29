"""Checks for S050: consolidation of the model after S049.
Fast: sample points only, no open-ended simplify/solve/integrate/series."""
import math
import numpy as np
import sympy as sp

x, y, z, t = sp.symbols('x y z t', real=True)
X = (x, y, z, t)
psi_s = sp.Function('psi_s')(*X)
phi = sp.Function('phi')(*X)
phi_t = sp.Function('phi_t')(*X)
rho_v = sp.Function('rho_v')(*X)
T = sp.Function('T')(*X)
pore_mask = sp.Function('pore_mask')(x, y, z)

S_sh = sp.Function('S_sh')
tau_phi = sp.Function('tau_phi')
tau_S041 = sp.Function('tau_S041')
lam_c = sp.Function('lam_c')
s_bar = sp.Function('s_bar')
rho_vs = sp.Function('rho_vs')
D_v = sp.Function('D_v')
G_lim = sp.Function('G_lim')
sigma_v = sp.Function('sigma_v')

(ell_s, W, delta_w, rho_i, c_i, k_i, k_a, k_r, C_g, rho_r, c_r, L_sub, T_0, k_B,
 gamma_iv, m_w, alpha_c, a_at, a_k, cos_theta, xi_g, m_sh) = sp.symbols(
    'ell_s W delta_w rho_i c_i k_i k_a k_r C_g rho_r c_r L_sub T_0 k_B gamma_iv m_w '
    'alpha_c a_at a_k cos_theta xi_g m_sh', positive=True)
# cos_theta may be negative; declare separately
cos_theta = sp.Symbol('cos_theta', real=True)

COORDS = (x, y, z)


def grad(f):
    return [sp.Derivative(f, c) for c in COORDS]


def div(F):
    return sum(sp.Derivative(Fc, c) for Fc, c in zip(F, COORDS))


QC = (1.9582, -7.5986, 24.7965, -34.8477)


def Qpoly(s):
    return 1 + QC[0]*s**2 + QC[1]*s**4 + QC[2]*s**6 + QC[3]*s**8


def build():
    psi = S_sh(psi_s)
    w = delta_w + (1 - delta_w)*psi
    gpsi = grad(psi)
    gphi = grad(phi)
    ngphi = sp.sqrt(sum(g**2 for g in gphi))
    ngpsi = sp.sqrt(sum(g**2 for g in gpsi))
    U = rho_v/rho_vs(T) - 1
    fp = 2*phi*(1 - phi)*(1 - 2*phi)
    gp = 30*phi**2*(1 - phi)**2
    R_psis = psi_s - pore_mask - div([ell_s**2*g for g in grad(psi_s)])
    R_phit = phi_t - sp.Derivative(phi, t)
    R_phi = (w*tau_phi(T, rho_v)*(phi_t + G_lim(phi_t, rho_v, T))
             - div([psi*W**2*g for g in gphi]) + psi*fp - psi*lam_c(T)*gp*U
             - sp.sqrt(2)*W*cos_theta*phi*(1 - phi)*ngpsi)
    J = [-(1 - phi)*D_v(T)/T*sp.Derivative(rho_v*T, c)
         + sigma_v(rho_v, T)*a_at*W*(rho_i - rho_v)*phi_t*gc/ngphi
         for c, gc in zip(COORDS, gphi)]
    m = rho_i*phi + (1 - phi)*rho_v
    Fm = [psi*Jc for Jc in J]
    R_m = -sp.Derivative(w*m, t) - div(Fm)
    f_i, f_g, f_r = w*phi, w*(1 - phi), 1 - w
    C = f_i*rho_i*c_i + f_g*C_g + f_r*rho_r*c_r
    k = f_i*k_i + f_g*k_a + f_r*k_r
    e = C*(T - T_0) + L_sub*w*(1 - phi)*rho_v
    FE = [-k*sp.Derivative(T, c) + L_sub*Fmc for c, Fmc in zip(COORDS, Fm)]
    R_e = -sp.Derivative(e, t) - div(FE)
    R_lam = lam_c(T) - sp.sqrt(2)*W*rho_i*k_B*T/(6*gamma_iv*m_w)
    R_t41 = tau_S041(T) - W**2*rho_i*k_B*T/(rho_vs(T)*gamma_iv*m_w)*(
        rho_i*sp.Float('2.506628274631')*(m_w/(k_B*T))**sp.Rational(1, 2)/alpha_c
        + a_k*(rho_i - rho_vs(T))*W/D_v(T))
    R_tau = tau_phi(T, rho_v) - tau_S041(T)/Qpoly(s_bar(T, rho_v))
    R_aat = a_at - 1/sp.sqrt(2)
    R_ak = a_k - sp.Float('0.5539003')
    R_m_sh = m_sh - ell_s/xi_g
    return dict(R_psis=R_psis, R_phit=R_phit, R_phi=R_phi, R_m=R_m, R_e=R_e,
                R_lam=R_lam, R_t41=R_t41, R_tau=R_tau, R_aat=R_aat, R_ak=R_ak,
                R_msh=R_m_sh, J=J, Fm=Fm, FE=FE, e=e, m=m, w=w, psi=psi)


# --------------------------------------------------------------- numerics helpers
mw, kB, rhoi, gam = 2.9915e-26, 1.380649e-23, 919.0, 0.109
TS = (193.15, 233.15, 273.15)
ALPHAS = (1e-3, 1.0)
THETAS = (20.0, 90.0, 160.0)
h_m = 0.16518e-6
Wv = h_m
xiv = 0.7129*h_m
ellsv = 3.890*h_m
msh = ellsv/xiv


def rhovs_num(Tk):
    p = math.exp(9.550426 - 5723.265/Tk + 3.53068*math.log(Tk) - 0.00728332*Tk)
    return mw*p/(kB*Tk)


def Dv_num(Tk):
    return 2.178e-5*(Tk/273.15)**1.81


def d0_num(Tk):
    return gam*mw/(rhoi*kB*Tk)


def beta_num(Tk, a):
    return math.sqrt(2*math.pi*mw/(kB*Tk))/a


def Snum(ps, m):
    ps = min(max(ps, 0.0), 1.0)
    return 0.5*(2*min(ps, 0.5))**m - 0.5*(2 - 2*max(ps, 0.5))**m + 0.5


def Sinv(p, m):
    return 0.5*(2*p)**(1/m) if p <= 0.5 else 1 - 0.5*(2 - 2*p)**(1/m)


# ---------------------------------------------------------------- step checks
def check_s1():
    B = build()
    # flat wall: psi_s = 1/2 e^{d/ell} (d<0), 1 - 1/2 e^{-d/ell} (d>0); S_m(psi_s) vs xi_g profile
    errs = []
    for dd in (-5, -2, -0.5, -0.01, 0.01, 0.5, 2, 5):
        d = dd*xiv
        ps = 0.5*math.exp(d/ellsv) if d < 0 else 1 - 0.5*math.exp(-d/ellsv)
        ref = 0.5*math.exp(d/xiv) if d < 0 else 1 - 0.5*math.exp(-d/xiv)
        errs.append(abs(Snum(ps, msh) - ref))
    # Helmholtz ODE residual on each side, sample points
    d = sp.Symbol('d')
    lhs_g = 0.5*sp.exp(d/ellsv) - ellsv**2*sp.diff(0.5*sp.exp(d/ellsv), d, 2) - 0
    lhs_p = (1 - 0.5*sp.exp(-d/ellsv)) - ellsv**2*sp.diff(1 - 0.5*sp.exp(-d/ellsv), d, 2) - 1
    rg = max(abs(float(lhs_g.subs(d, v))) for v in (-3e-7, -1e-7))
    rp = max(abs(float(lhs_p.subs(d, v))) for v in (1e-7, 3e-7))
    # uniform pore: psi_s = 1 solves R_psis with pore_mask = 1
    Rp = B['R_psis'].subs(pore_mask, 1).subs(psi_s, 1).doit()
    print(f"S1: flat-wall S_m(psi_s) - xi_g profile max = {max(errs):.1e} ; Helmholtz residual grain {rg:.1e}, pore {rp:.1e} ;"
          f" R_psis(psi_s=1, P_m=1) = {Rp} ; m = ell_s/xi_g = {msh:.4f}")


def check_s2():
    sgrid = np.linspace(-0.5, 0.5, 2001)
    Q = Qpoly(sgrid)
    Qmin = Q.min()
    out = []
    for Tk in TS:
        lam = math.sqrt(2)*Wv/(6*d0_num(Tk))
        for a in ALPHAS:
            rv = rhovs_num(Tk)
            t41 = Wv**2/(rv*d0_num(Tk))*(rhoi*beta_num(Tk, a) + 0.5539003*(rhoi - rv)*Wv/Dv_num(Tk))
            # at U = 0, at U = -1 (rho_v = 0), at U = +1
            vals = []
            for U in (0.0, -1.0, 1.0):
                sb = min(max(lam*U, -0.5), 0.5)
                vals.append(t41/Qpoly(sb))
            out.append(f"T={Tk:.2f},a={a:g}: tau41={t41:.3e}s tau(U=0)/tau41={vals[0]/t41:.6f} tau(U=-1)={vals[1]:.3e}s")
    print(f"S2: min Q on [-0.5,0.5] = {Qmin:.6f} at s = {sgrid[Q.argmin()]:.3f} ; Q(0.5) = {Qpoly(0.5):.4f} ; "
          + " ; ".join(out))


def check_s3():
    B = build()
    R = B['R_phi']
    # grain-free limit: psi_s = 1 and S_sh(1) = 1 => R equals S039 R2 with tau(T, rho_v)
    R1 = R.subs(S_sh(psi_s), 1).doit()
    U = rho_v/rho_vs(T) - 1
    S039 = (tau_phi(T, rho_v)*(phi_t + G_lim(phi_t, rho_v, T)) - div([W**2*g for g in grad(phi)])
            + 2*phi*(1 - phi)*(1 - 2*phi) - lam_c(T)*30*phi**2*(1 - phi)**2*U).doit()
    diff = sp.expand(R1 - S039)
    # wetting term in R minus S046 R2^w structure with psi -> S_sh(psi_s)
    wet = sp.sqrt(2)*W*cos_theta*phi*(1 - phi)*sp.sqrt(sum(sp.Derivative(S_sh(psi_s), c)**2 for c in COORDS))
    has = sp.expand(R + wet).has(cos_theta)
    print(f"S3: R_phi(psi=1) - S039 R2 = {diff} ; cos_theta left after removing the wetting term: {has}")


def check_s4():
    # 1D product-rule identity: -d_t[w m] = -[w(1-phi) d_t rho_v + w(rho_i - rho_v) d_t phi] (d_t psi_s = 0)
    p = sp.Function('p')(x, t); r = sp.Function('r')(x, t); s = sp.Function('s')(x)
    w = delta_w + (1 - delta_w)*S_sh(s)
    lhs = sp.diff(w*(rho_i*p + (1 - p)*r), t)
    rhs = w*(1 - p)*sp.diff(r, t) + w*(rho_i - r)*sp.diff(p, t)
    print(f"S4: d_t[w m] - [w(1-phi) d_t rho_v + w(rho_i - rho_v) d_t phi] = {sp.expand(lhs - rhs)} ; "
          f"tau_phi in R_m: {build()['R_m'].has(tau_phi)} ; cos_theta in R_m: {build()['R_m'].has(cos_theta)}")


def check_s5():
    B = build()
    red = sp.expand((B['R_e'] - L_sub*B['R_m']).doit())
    w = B['w']
    C = w*phi*rho_i*c_i + w*(1 - phi)*C_g + (1 - w)*rho_r*c_r
    k = w*phi*k_i + w*(1 - phi)*k_a + (1 - w)*k_r
    target = (-sp.Derivative(C*(T - T_0), t) + L_sub*rho_i*sp.Derivative(w*phi, t)
              + div([k*sp.Derivative(T, c) for c in COORDS])).doit()
    print(f"S5: (R_e - L_sub R_m) - [-d_t(C(T-T_0)) + L_sub rho_i d_t(w phi) + div(k grad T)] = {sp.expand(red - target)} ;"
          f" tau_phi in R_e: {B['R_e'].has(tau_phi)}")


def check_s6():
    # Conservation: periodic 1D sample, random smooth periodic fields, water and energy fluxes
    rng = np.random.default_rng(0)
    N = 256; L = 20e-6
    xs = np.arange(N)*L/N
    def smooth(a0, amp):
        c = rng.normal(size=4)
        return a0 + amp*sum(c[j]*np.sin(2*np.pi*(j + 1)*xs/L + j) for j in range(4))/4
    ph = np.clip(smooth(0.5, 0.8), 0.01, 0.99)
    ps = np.clip(smooth(0.7, 0.8), 0.0, 1.0)
    psi = np.array([Snum(v, msh) for v in ps])
    rv = smooth(6e-7, 2e-8); Tk = smooth(193.15, 0.5); pht = smooth(0, 1e-5)
    k = 2*np.pi*np.fft.fftfreq(N, d=L/N)
    dx = lambda f: np.real(np.fft.ifft(1j*k*np.fft.fft(f)))
    Dv = np.array([Dv_num(v) for v in Tk])
    sig = np.minimum(1, rv/(1e-3*np.array([rhovs_num(v) for v in Tk])))
    gph = dx(ph)
    J = -(1 - ph)*Dv/Tk*dx(rv*Tk) + sig*(1/math.sqrt(2))*Wv*(rhoi - rv)*pht*np.sign(gph)
    Fm = psi*J
    kk = (0.01 + 0.99*psi)*ph*2.29 + (0.01 + 0.99*psi)*(1 - ph)*0.02 + (1 - (0.01 + 0.99*psi))*1.7
    FE = -kk*dx(Tk) + 2.83e6*Fm
    sm = np.sum(dx(Fm))*L/N; se = np.sum(dx(FE))*L/N
    print(f"S6: periodic sample: int d_x(psi J) dx = {sm:.2e} (scale {np.max(np.abs(Fm))*L:.1e}) ; "
          f"int d_x F_E dx = {se:.2e} (scale {np.max(np.abs(FE))*L:.1e})")


def check_s7():
    # psi and w bounds incl. out-of-range psi_s (clamped)
    pss = [-0.2, 0.0, 1e-9, 0.25, 0.5, 0.75, 1 - 1e-9, 1.0, 1.3]
    ms = (1.0, msh, 10.0)
    ok = all(0.0 <= Snum(v, m) <= 1.0 for v in pss for m in ms)
    mono = all(Snum(a, m) <= Snum(b, m) for m in ms for a, b in zip(pss[:-1], pss[1:]))
    dl = 1e-6
    fr_ok = True
    for v in pss:
        for ph in (0.0, 0.3, 1.0):
            w = dl + (1 - dl)*Snum(v, msh)
            fi, fg, fr = w*ph, w*(1 - ph), 1 - w
            fr_ok &= all(-1e-15 <= q <= 1 + 1e-15 for q in (fi, fg, fr)) and abs(fi + fg + fr - 1) < 1e-15
    # phi-bound terms vanish at phi in {0,1} with grad phi = 0 (incl. wetting term)
    B = build()
    R = B['R_phi'].doit()
    sub = {}
    for c in COORDS:
        sub[sp.Derivative(phi, c)] = 0
        sub[sp.Derivative(phi, c, 2)] = sp.Symbol('lap_' + str(c))
    wloc = B['w']
    keep = wloc*tau_phi(T, rho_v)*(phi_t + G_lim(phi_t, rho_v, T)) - S_sh(psi_s)*W**2*sum(
        sp.Symbol('lap_' + str(c)) for c in COORDS)
    r0 = sp.expand(R.subs(sub).subs(phi, 0).doit() - keep)
    r1 = sp.expand(R.subs(sub).subs(phi, 1).doit() - keep)
    # rho_v touch point (1D in x): div(psi J_d) at rho_v = 0, d rho_v = 0
    xx = sp.Symbol('xx'); P = sp.Function('P')(xx); Rv = sp.Function('Rv')(xx); TT = sp.Function('TT')(xx); Ps = sp.Function('Ps')(xx)
    Jd = -(1 - P)*D_v(TT)/TT*sp.diff(Rv*TT, xx)
    dJ = sp.diff(S_sh(Ps)*Jd, xx)
    a0, a1, a2 = sp.symbols('a0 a1 a2')
    dJ0 = dJ.subs(sp.Derivative(Rv, (xx, 2)), a2).subs(sp.Derivative(Rv, xx), 0).subs(Rv, 0)
    tgt = -S_sh(Ps)*D_v(TT)*(1 - P)*a2
    # tau positive at rho_v = 0 (U = -1)
    taupos = all(Qpoly(max(-0.5, -math.sqrt(2)*Wv/(6*d0_num(Tk)))) > 0 for Tk in TS)
    print(f"S7: psi in [0,1] (incl. psi_s=-0.2,1.3; m=1,{msh:.2f},10): {ok} ; monotone: {mono} ; fractions in [0,1], sum 1: {fr_ok} ;"
          f" R_phi - [w tau (phi_t+G) - psi W^2 lap phi] at phi=0, grad phi=0: {r0} ; at phi=1: {r1} ; div(psi J_d) at rho_v=0 minus -psi D_v(1-phi) rho_v'': {sp.expand(dJ0 - tgt)} ;"
          f" tau>0 at rho_v=0: {taupos}")


def check_s8():
    # 4.5: psi_y > 0 across the flat wall after sharpening; S047 first integral holds for any psi
    der = []
    for dd in (-15, -5, -1, -0.1, 0.1, 1, 5, 15):
        d = dd*xiv; e = 1e-4*xiv
        def pf(dv):
            ps = 0.5*math.exp(dv/ellsv) if dv < 0 else 1 - 0.5*math.exp(-dv/ellsv)
            return Snum(ps, msh)
        der.append((pf(d + e) - pf(d - e))/(2*e))
    yy = sp.Symbol('yy'); ps = sp.Function('ps')(yy); P = sp.Function('P')(yy)
    f = P**2*(1 - P)**2; fp = sp.diff(f, P)
    E1 = ps*(W**2/2*sp.diff(P, yy)**2 - f)
    stat = W**2*sp.diff(ps*sp.diff(P, yy), yy) - ps*fp + sp.sqrt(2)*W*cos_theta*P*(1 - P)*sp.diff(ps, yy)
    Bq = sp.Rational(1, 2)*(W*sp.diff(P, yy) + sp.sqrt(2)*cos_theta*P*(1 - P))**2 + (1 - cos_theta**2)*f
    ident = sp.expand(sp.diff(E1, yy) + sp.diff(ps, yy)*Bq - sp.diff(P, yy)*stat)
    t_ratio = [1/Qpoly(min(max(0.0, -0.5), 0.5))]
    print(f"S8: d psi/dy on flat wall at d/xi=-15..15: min {min(der):.3e} m^-1 (all > 0: {all(v > 0 for v in der)}) ;"
          f" S047 first integral d_y E1 + psi_y B - phi_y*(stationary eq) = {ident} ; tau(U=0)/tau41 = {t_ratio[0]}")


def check_s9():
    # 4.6: tilted profile with psi = S_m(psi_s(y)) is an exact equilibrium at theta = 20, 90, 160
    xs_, ys_ = sp.symbols('xs ys', real=True)
    Wn = sp.Float(Wv)
    res = {}
    for th in THETAS + (30.0,):
        thr = math.radians(th)
        ct = math.cos(math.radians(th if th != 30.0 else 20.0))  # 30 -> wrong-angle test vs 20
        arg = (xs_*sp.sin(thr) + ys_*sp.cos(thr))/Wn
        Ph = 1/(1 + sp.exp(sp.sqrt(2)*arg))
        mx = []
        for side, yv in (('grain', -0.6*xiv), ('pore', 0.9*xiv), ('pore2', 3*xiv)):
            if yv < 0:
                ps = sp.Rational(1, 2)*sp.exp(ys_/ellsv)
                psi = sp.Rational(1, 2)*(2*ps)**msh
            else:
                ps = 1 - sp.Rational(1, 2)*sp.exp(-ys_/ellsv)
                psi = 1 - sp.Rational(1, 2)*(2 - 2*ps)**msh
            fp = 2*Ph*(1 - Ph)*(1 - 2*Ph)
            R = (-(sp.diff(psi*Wn**2*sp.diff(Ph, xs_), xs_) + sp.diff(psi*Wn**2*sp.diff(Ph, ys_), ys_))
                 + psi*fp - sp.sqrt(2)*Wn*ct*Ph*(1 - Ph)*sp.Abs(sp.diff(psi, ys_)))
            vals = [abs(float(R.subs({xs_: xv*Wv, ys_: yv}).evalf(30))) for xv in (-1.0, 0.0, 0.7)]
            mx.append(max(vals))
        res[th] = mx
    # zero net excess of psi = S_m(psi_s) (trapezoid on a grid)
    dgrid = np.linspace(-40*xiv, 40*xiv, 400001)
    psv = np.where(dgrid < 0, 0.5*np.exp(dgrid/ellsv), 1 - 0.5*np.exp(-dgrid/ellsv))
    psiv = np.where(psv <= 0.5, 0.5*(2*psv)**msh, 1 - 0.5*(2 - 2*psv)**msh)
    neg = dgrid <= 0; pos = dgrid >= 0  # integrate each side separately (H jumps at 0)
    exc = np.trapezoid(psiv[neg], dgrid[neg]) + np.trapezoid(psiv[pos] - 1, dgrid[pos])
    s = " | ".join(f"{('wrong 30 vs 20' if th == 30.0 else th)}: " + ", ".join(f"{v:.1e}" for v in res[th]) for th in res)
    print(f"S9: max|R_phi| tilted profile (grain, pore, pore 3xi): {s} ; int(psi - H) dd / xi_g = {exc/xiv:.1e}")


def check_s10():
    ellp = 10e-6; dTp = 1.0*ellp/90e-6
    rows = []
    for Tk in TS:
        rv = rhovs_num(Tk); Dv = Dv_num(Tk); d0 = d0_num(Tk)
        gT = (math.log(rhovs_num(Tk + 0.01)) - math.log(rhovs_num(Tk - 0.01)))/0.02
        lam = math.sqrt(2)*Wv/(6*d0)
        Cg = 101325*0.0289644*1044/(6.02214076e23*kB*Tk)
        for a in ALPHAS:
            b = beta_num(Tk, a); lk = b*Dv
            Ui = gT*dTp/2*lk/(lk + ellp)
            s = lam*Ui
            t41 = Wv**2/(rv*d0)*(rhoi*b + 0.5539003*(rhoi - rv)*Wv/Dv)
            tau = t41/Qpoly(min(max(s, -0.5), 0.5))
            dbeta = rv/rhoi*Ui*0.5539003*Wv/lk
            rows.append((Tk, a, rv, Dv, d0, gT, lam, lk, Ui, s, t41, tau, dbeta, Cg))
    for r in rows:
        print("S10: T=%.2f a=%g rho_vs=%.4e D_v=%.4e d0=%.4e gamma_T=%.4f lam_c=%.2f ell_k=%.3e U_i=%.3e s=%.4f tau41=%.3e tau=%.3e dbeta/beta=%.1e C_g=%.1f"
              % r)
    # 1 K: relative change of rho_vs and of lam_c over 1 K, U at which s hits the cap
    for Tk in TS:
        lam = math.sqrt(2)*Wv/(6*d0_num(Tk))
        print("S10: T=%.2f: rho_vs(T+1)/rho_vs(T)-1=%.4f ; lam_c(T+1)/lam_c(T)-1=%.4f ; U_cap=s_cap/lam_c=%.4f ; d0/xi_g=%.2e ; x_v=%.2e"
              % (Tk, rhovs_num(Tk + 1)/rhovs_num(Tk) - 1, 1/Tk, 0.5/lam, d0_num(Tk)/xiv,
                 rhovs_num(Tk)*kB*Tk/mw/101325))
    smax = max(rows, key=lambda r: r[9])
    print(f"S10: largest tilt s = {smax[9]:.4f} at T = {smax[0]} K, alpha_c = {smax[1]}")


def check_s11():
    # Boundary: natural flux zero => boundary term of the weak form vanishes; Dirichlet held values.
    # Light check: 1D steady state between held rho_v ends with psi = 1, phi = 0, uniform T: flux uniform, linear profile.
    rv0, rv1, Tk = 6e-7, 5e-7, 193.15
    L = 10e-6
    N = 101; xs = np.linspace(0, L, N)
    prof = rv0 + (rv1 - rv0)*xs/L
    J = -Dv_num(Tk)*np.gradient(prof, xs)
    # Held-rho_v boundary inside a grain: flux factor psi at d = -5 xi_g
    ps = 0.5*math.exp(-5*xiv/ellsv)
    print(f"S11: held-rho_v 1D steady flux spread = {np.ptp(J):.1e} (J = {J[0]:.3e} kg m^-2 s^-1) ;"
          f" flux weight psi at a held boundary 5 xi_g inside a grain = {Snum(ps, msh):.1e}")


def check_s12():
    # Output contract round trip: (psi_s, phi) -> (f_i, f_g, f_r) -> (psi_s, phi)
    dl = 1e-6
    errs = []
    for ps in (0.05, 0.3, 0.5, 0.8, 0.97):
        for ph in (0.0, 0.25, 1.0):
            w = dl + (1 - dl)*Snum(ps, msh)
            fi, fg = w*ph, w*(1 - ph)
            w2 = fi + fg
            psi2 = (w2 - dl)/(1 - dl)
            ps2 = Sinv(psi2, msh)
            ph2 = fi/w2
            errs.append(max(abs(ps2 - ps), abs(ph2 - ph)))
    print(f"S12: round trip (psi_s, phi) -> (f_i, f_g) -> (psi_s, phi): max error {max(errs):.1e}")


def check_s13():
    import pint
    ureg = pint.UnitRegistry()
    m, s, kg, K, J_, Wt = (1*ureg.m, 1*ureg.s, 1*ureg.kg, 1*ureg.K, 1*ureg.J, 1*ureg.W)
    q = dict(psi=1, phi=1, w=1, phi_t=1/s, rho_v=kg/m**3, T=K, rho_i=kg/m**3, tau=s, W=m, ell=m,
             Dv=m**2/s, L=J_/kg, k=Wt/m/K, C=J_/m**3/K, cg=J_/kg/K, mw=kg, kB=J_/K, gam=J_/m**2)
    L_ = 1*m; t_ = 1*s
    terms = {
        'R_psis': [q['psi'], q['ell']**2*q['psi']/L_**2],
        'R_phit': [q['phi_t'], q['phi']/t_],
        'R_phi': [q['w']*q['tau']*q['phi_t'], q['W']**2*q['phi']/L_**2, q['phi'], q['W']*q['psi']/L_],
        'R_m': [q['rho_i']/t_, q['Dv']*q['rho_v']/L_**2, q['W']*q['rho_i']*q['phi_t']/L_],
        'R_e': [q['C']*q['T']/t_, q['L']*q['rho_v']/t_, q['k']*q['T']/L_**2, q['L']*q['Dv']*q['rho_v']/L_**2],
        'R_lam': [1, q['W']*q['rho_i']*q['kB']*q['T']/(q['gam']*q['mw'])],
        'R_t41': [q['tau'], q['W']**2*q['rho_i']*q['kB']*q['T']/(q['rho_v']*q['gam']*q['mw'])
                  * (q['rho_i']*(q['mw']/(q['kB']*q['T']))**0.5 + q['rho_i']*q['W']/q['Dv'])],
    }
    out = []
    for name, tl in terms.items():
        us = [(v*ureg.dimensionless).to_base_units().units for v in tl]
        out.append(f"{name}: {'ok' if all(u == us[0] for u in us) else 'MISMATCH'} [{us[0]}]")
    print("S13: " + " ; ".join(out))


RESULT = None


def check_result():
    import re
    B = build()
    names = ['R_psis', 'R_phit', 'R_phi', 'R_m', 'R_e', 'R_lam', 'R_t41', 'R_tau', 'R_aat', 'R_ak', 'R_msh']
    built = tuple(B[n] for n in names)
    from sympy.printing.str import StrPrinter

    class NoSqrt(StrPrinter):
        def _print_Pow(self, expr, rational=False):
            if expr.exp == sp.S.Half:
                return '(%s)**(1/2)' % self._print(expr.base)
            if expr.exp == -sp.S.Half:
                return '(%s)**(-1/2)' % self._print(expr.base)
            return StrPrinter._print_Pow(self, expr, rational)

    sres = NoSqrt().doprint(built)
    with open('scratch/result_expr.txt', 'w') as fh:
        fh.write(sres)
    ns = {}
    for fn in ['psi_s', 'phi', 'phi_t', 'rho_v', 'T', 'pore_mask', 'S_sh', 'tau_phi', 'tau_S041', 'lam_c', 's_bar',
               'rho_vs', 'D_v', 'G_lim', 'sigma_v']:
        ns[fn] = sp.Function(fn)
    for sname in ['x', 'y', 'z', 't']:
        ns[sname] = {'x': x, 'y': y, 'z': z, 't': t}[sname]
    for sym in [ell_s, W, delta_w, rho_i, c_i, k_i, k_a, k_r, C_g, rho_r, c_r, L_sub, T_0, k_B, gamma_iv, m_w,
                alpha_c, a_at, a_k, cos_theta, xi_g, m_sh]:
        ns[str(sym)] = sym
    ns['Derivative'] = sp.Derivative
    parsed = sp.sympify(sres, locals=ns)
    diffs = [sp.expand((a - b).doit()) for a, b in zip(parsed, built)]
    tokens = set(re.findall(r'[A-Za-z_][A-Za-z_0-9]*', sres))
    reserved = {'Lambda', 'lambda', 'beta', 'gamma', 'zeta', 'pi', 'E', 'I', 'N', 'S', 'O', 'Q'}
    allowed = set(ns.keys())
    print(f"RESULT: len {len(parsed)} ; parsed minus built: {[0 if d == 0 else 'nz' for d in diffs]} ;"
          f" reserved {sorted(tokens & reserved)} ; undeclared {sorted(tokens - allowed)} ; chars {len(sres)}")


if __name__ == '__main__':
    import sys
    fns = sys.argv[1:] or ['check_s1', 'check_s2', 'check_s3', 'check_s4', 'check_s5', 'check_s6', 'check_s7',
                           'check_s8', 'check_s9', 'check_s10', 'check_s11', 'check_s12', 'check_s13', 'check_result']
    for f in fns:
        globals()[f]()
