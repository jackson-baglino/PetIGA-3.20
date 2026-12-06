"""Checks for S049. Each function checks one step. Fast, self-contained, sample points only.
Run: python scratch/check.py"""
import numpy as np
import sympy as sp
from scipy.integrate import solve_bvp
from scipy.optimize import brentq
from scipy.special import i0, i1, k0, k1, gamma as Gam

# ---------- shared numbers (parameters.json; S048 S1 outputs; S048 S12 value rule) ----------
kB = 1.380649e-23; mw = 2.9915e-26; rhoi = 919.0; gam = 0.109
Ts = [193.15, 233.15, 273.15]
rvs = {193.15: 6.1480e-07, 233.15: 1.1787e-04, 273.15: 4.8476e-03}   # S048 S1
Dv = {193.15: 1.1633e-05, 233.15: 1.6352e-05, 273.15: 2.1777e-05}    # S048 S1
gT = {193.15: 0.1586, 233.15: 0.1089, 273.15: 0.0793}                # S048 S1
h = brentq(lambda hh: 5*(90e-6/hh + 2)*(48e-6/hh + 2) - 800000, 1e-7, 3e-7)   # S048 S12 budget, solved exactly
W = h; xi = 0.7129*h
ell_p = 10e-6; dTp = 1.0*ell_p/90e-6                                 # S048 A5
IW = np.sqrt(2)/6
d0 = lambda T: gam*mw/(rhoi*kB*T)
beta = lambda T, a: np.sqrt(2*np.pi*mw/(kB*T))/a
lam = lambda T: np.sqrt(2)*W/(6*d0(T))

fp = lambda p: 2*p*(1-p)*(1-2*p)
gp = lambda p: 30*p**2*(1-p)**2

def tw(s, L=40.0, pin=1e-9):
    """Planar travelling wave of phi'' + c phi' - f'(phi) + s g'(phi) = 0 (S2); returns c, I = int phi'^2."""
    eta = np.linspace(0, L, 2001)
    y0 = np.vstack([0.5*(1-np.tanh((eta-L/2)/np.sqrt(2))), -np.sqrt(2)*0.25/np.cosh((eta-L/2)/np.sqrt(2))**2])
    def f(e, y, p):
        return np.vstack([y[1], -p[0]*y[1] + fp(y[0]) - s*gp(y[0])])
    def bc(ya, yb, p):
        c = p[0]
        return np.array([ya[0]-(1-pin), ya[1]-(-c+np.sqrt(c*c+8))/2*(ya[0]-1), yb[1]-(-c-np.sqrt(c*c+8))/2*yb[0]])
    sol = solve_bvp(f, bc, eta, y0, p=[s/IW], tol=1e-9, max_nodes=100000)
    if sol.status != 0:
        return tw(s, L=L-4.0, pin=pin*10) if L > 24 else (_ for _ in ()).throw(RuntimeError(f"BVP failed at s={s}"))
    ee = np.linspace(0, L, 20001); y = sol.sol(ee)
    return sol.p[0], np.trapezoid(y[1]**2, ee)

def s_point(T, a):
    lk = beta(T, a)*Dv[T]
    Ui = gT[T]*dTp/2*lk/(lk+ell_p)
    return lam(T)*Ui, Ui, lk

def check_s1():
    out = []
    for T in Ts:
        for a in [1e-3, 1.0]:
            s, Ui, lk = s_point(T, a)
            out.append(f"T={T}, a={a:g}: ell_k={lk:.3e} m, U_i={Ui:.3e}, lam_c={lam(T):.2f}, s={s:.4f}")
    print("S1: " + " ; ".join(out))

def check_s2():
    x, t, v, tau, Wd, lc, U, eta, c, s = sp.symbols('x t v tau W_d lam_c U eta c s', real=True)
    Phi = sp.Function('Phi')
    phi = Phi((x - v*t)/Wd)
    f1 = lambda p: 2*p*(1-p)*(1-2*p); g1 = lambda p: 30*p**2*(1-p)**2
    R2 = tau*sp.diff(phi, t) - Wd**2*sp.diff(phi, x, 2) + f1(phi) - lc*g1(phi)*U
    z = sp.Symbol('z')
    Pz = Phi(z)
    target = -(sp.diff(Pz, z, 2) + (tau*v/Wd)*sp.diff(Pz, z) - f1(Pz) + lc*U*g1(Pz))
    red = sp.simplify(R2.subs((x - v*t)/Wd, z).doit().subs(x, z*Wd + v*t) - target)
    # first integral: d/deta [Phi'^2/2 - f + s g] = Phi'(Phi'' - f' + s g')
    p = sp.Symbol('p')
    fpot = p**2*(1-p)**2; gpot = p**3*(10-15*p+6*p**2)
    E = sp.diff(Phi(eta), eta)**2/2 - fpot.subs(p, Phi(eta)) + s*gpot.subs(p, Phi(eta))
    ident = sp.simplify(sp.diff(E, eta) - sp.diff(Phi(eta), eta)*(sp.diff(Phi(eta), eta, 2) - sp.diff(fpot, p).subs(p, Phi(eta)) + s*sp.diff(gpot, p).subs(p, Phi(eta))))
    jump = sp.simplify((-fpot + s*gpot).subs(p, 0) - (-fpot + s*gpot).subs(p, 1))
    # symmetry phi -> 1 - phi: f'(1-p) = -f'(p), g'(1-p) = g'(p)
    sym_f = sp.simplify(sp.diff(fpot, p).subs(p, 1-p) + sp.diff(fpot, p))
    sym_g = sp.simplify(sp.diff(gpot, p).subs(p, 1-p) - sp.diff(gpot, p))
    print(f"S2: reduction residual = {red} ; d/deta E - Phi'(ODE) = {ident} ; [-f+sg](0)-[-f+sg](1) = {jump} (=> c I = s) ; f'(1-p)+f'(p) = {sym_f}, g'(1-p)-g'(p) = {sym_g} (=> I(-s) = I(s))")

def check_s3():
    out = []
    for s in [0.05, 0.1, 0.171, 0.198, 0.234, 0.5]:
        c, I = tw(s)
        out.append(f"s={s}: cI-s={c*I-s:.1e}, I/I_W={I/IW:.5f}, dv/v={IW/I-1:+.4f}, (dv/v)/s^2={(IW/I-1)/s**2:.3f}")
    sl = brentq(lambda s: (IW/tw(s)[1]-1) + 0.05, 0.1, 0.3, xtol=1e-5)
    print("S3: " + " ; ".join(out) + f" ; s_lam(5%) = {sl:.4f}")

def check_s4():
    # route C (higher order only) and route B (U-dependent tau) at the sample points
    sg = np.linspace(0, 0.5, 11)
    Q = np.array([tw(s)[1]/IW if s > 0 else 1.0 for s in sg])
    A = np.vstack([sg**2, sg**4, sg**6, sg**8]).T
    coef = np.linalg.lstsq(A, Q-1, rcond=None)[0]
    Qf = lambda s: 1 + coef[0]*s**2 + coef[1]*s**4 + coef[2]*s**6 + coef[3]*s**8
    test = [0.033, 0.171, 0.198, 0.234, 0.37, 0.47]
    resid = max(abs(Qf(s)/(tw(s)[1]/IW) - 1) for s in test)
    out = []
    for T in Ts:
        for a in [1e-3, 1.0]:
            s = s_point(T, a)[0]
            c, I = tw(s) if s > 1e-3 else (s/IW, IW*(1+coef[0]*s*s))
            eC = IW/I - 1
            eB = (IW/I)*Qf(s) - 1
            out.append(f"{T:.0f}K a={a:g}: s={s:.4f} errC={eC:+.2e} errB={eB:+.1e}")
    print("S4: Q fit coef q2,q4,q6,q8 = " + ", ".join(f"{q:.4f}" for q in coef) + f" ; max fit resid (off-grid) = {resid:.1e} ; " + " ; ".join(out))

def check_s5():
    # anti-trapping / grand-potential: the planar inner problem depends on the tilt only through s at the interface.
    out = []
    for T in Ts:
        s, Ui, lk = s_point(T, 1e-3)
        sGP = lam(T)*np.log(1+Ui)   # grand-potential driving force ln(1+U) with the same lam_c
        e1 = IW/tw(s)[1]-1; e2 = IW/tw(sGP)[1]-1
        pe = W*rvs[T]*Ui/(rhoi*beta(T, 1e-3))/Dv[T]
        out.append(f"{T:.0f}K: err(U)={e1:+.4f} err(ln(1+U))={e2:+.4f} Wv/D={pe:.1e}")
    print("S5: " + " ; ".join(out))

def _field(m, ell, r):
    N1, N2 = m.shape
    mh = np.tile(np.fft.fft2(m), (r, r))
    k1 = 2*np.pi*np.fft.fftfreq(N1*r, d=1.0/r); k2 = 2*np.pi*np.fft.fftfreq(N2*r, d=1.0/r)
    kx, ky = np.meshgrid(k1, k2, indexing='ij')
    sinc = lambda zz: np.sinc(zz/np.pi)
    ph = mh*(sinc(kx/2)*sinc(ky/2))**3*r*r/(1 + ell**2*(kx**2+ky**2))
    return (np.real(np.fft.ifft2(ph)), np.real(np.fft.ifft2(1j*kx*ph)), np.real(np.fft.ifft2(1j*ky*ph)))

def _tilt_step(ell, Nx=256, Ny=128, r=4):
    j0 = Ny//4
    i = np.arange(Nx)[:, None]; j = np.arange(Ny)[None, :]
    m = ((j >= j0 + (i < Nx//2)) & (j < j0 + Ny//2)).astype(float)
    psi, gx, gy = _field(m, ell, r)
    best = 0.0
    for a_ in range(Nx*r):
        col = psi[a_, :(j0+Ny//4)*r]
        b = np.where((col[:-1] < 0.5) & (col[1:] >= 0.5))[0][0]
        t_ = (0.5-col[b])/(col[b+1]-col[b])
        best = max(best, abs(np.arctan2(gx[a_, b]*(1-t_)+gx[a_, b+1]*t_, gy[a_, b]*(1-t_)+gy[a_, b+1]*t_)))
    return best

def _tilt_stripes(p, q, ell, aa=False, N=240, r=4, sub=8):
    i, j = np.meshgrid(np.arange(N), np.arange(N), indexing='ij')
    if aa:
        off = (np.arange(sub)+0.5)/sub - 0.5
        m = sum(((q*(j+bb) - p*(i+aa_)) % N < N/2).astype(float) for aa_ in off for bb in off)/sub**2
    else:
        m = (((q*j - p*i) % N) < N//2).astype(float)
    psi, gx, gy = _field(m, ell, r)
    nx, ny = -p/np.hypot(p, q), q/np.hypot(p, q)
    best = 0.0
    for a_ in range(N*r):
        y0 = p*(a_/r)/q
        jj = np.arange(int(np.floor((y0-6)*r)), int(np.ceil((y0+6)*r)))
        col = psi[a_, jj % (N*r)]
        idx = np.where((col[:-1] < 0.5) & (col[1:] >= 0.5))[0]
        b = idx[np.argmin(np.abs(jj[idx]/r - y0))]
        t_ = (0.5-col[b])/(col[b+1]-col[b])
        j1, j2 = jj[b] % (N*r), jj[b+1] % (N*r)
        g1 = gx[a_, j1]*(1-t_)+gx[a_, j2]*t_; g2 = gy[a_, j1]*(1-t_)+gy[a_, j2]*t_
        best = max(best, abs(np.arctan2(g1*ny-g2*nx, g1*nx+g2*ny)))
    return best

def check_s6():
    ells = [0.7129, 1.0, 2.0, 3.0, 4.0, 6.0, 8.0, 12.0]
    st = [_tilt_step(e) for e in ells]
    stripes = max(_tilt_stripes(p, q, 0.7129) for p, q in [(1, 12), (1, 4), (1, 2), (1, 1)])
    bfit, afit = np.polyfit(np.log(ells[2:]), np.log(st[2:]), 1)
    A, b = np.exp(afit), -bfit
    need = (A/np.radians(2.0))**(1/b)
    aa = {e: max(_tilt_stripes(p, q, e, aa=True) for p, q in [(1, 12), (1, 6), (1, 4), (1, 2), (1, 1)]) for e in [0.7129, 3.89]}
    print("S6: area-fraction mask max tilt: " + ", ".join(f"l/h={e}:{np.degrees(v):.2f} deg" for e, v in aa.items())
          + f" ; 0/1 step at l=3.89h: {np.degrees(_tilt_step(3.89)):.2f} deg ; h = {h*1e6:.5f} um")
    print("S6: isolated-step tilt (deg) " + ", ".join(f"l/h={e:g}:{np.degrees(v):.2f}" for e, v in zip(ells, st))
          + f" ; stripes max at l=0.713h: {np.degrees(stripes):.2f} ; fit tilt = {A:.4f}(h/l)^{b:.4f} (l>=2h, max dev "
          + f"{max(abs(A*(1/e)**b/v-1) for e, v in zip(ells[2:], st[2:])):.3f}) ; l/h for 2 deg: {need:.1f} ; S048 linear h/(pi xi) at 0.713h: {np.degrees(1/(np.pi*0.7129)):.2f}")

def check_s7():
    ps, m, xg = sp.symbols('psi_s m xi_g', positive=True)
    d = sp.Symbol('d', real=True); l = sp.Symbol('ell_s', positive=True)
    S_lo = sp.Rational(1, 2)*(2*ps)**m; S_hi = 1 - sp.Rational(1, 2)*(2*(1-ps))**m
    grain = sp.simplify(S_lo.subs(ps, sp.exp(d/l)/2).subs(m, l/xg) - sp.exp(d/xg)/2)
    pore = sp.simplify(S_hi.subs(ps, 1-sp.exp(-d/l)/2).subs(m, l/xg) - (1-sp.exp(-d/xg)/2))
    c0 = sp.simplify(S_lo.subs(ps, sp.Rational(1, 2)) - S_hi.subs(ps, sp.Rational(1, 2)))
    c1 = sp.simplify(sp.diff(S_lo, ps).subs(ps, sp.Rational(1, 2)) - sp.diff(S_hi, ps).subs(ps, sp.Rational(1, 2)))
    # Min/Max form used in the model file
    def Sform(v, mm):
        return 0.5*(2*min(v, 0.5))**mm - 0.5*(2-2*max(v, 0.5))**mm + 0.5
    errs = max(abs(Sform(v, 5.457) - (0.5*(2*v)**5.457 if v <= 0.5 else 1-0.5*(2-2*v)**5.457)) for v in np.linspace(0, 1, 101))
    mono = all(np.diff([Sform(v, 5.457) for v in np.linspace(0, 1, 401)]) >= 0)
    print(f"S7: S(psi_s(d)) - xi_g profile: grain {grain}, pore {pore} ; jump at 1/2: {c0}, slope jump: {c1} ; Min/Max form max diff {errs:.1e} ; monotone {mono} ; S(0)={Sform(0, 5.457)}, S(1)={Sform(1, 5.457)}")

def check_s8():
    # contour shift of psi_s = 1/2 on curved grains (2D disc, 3D sphere) vs ell^2 kappa/2; thin slabs
    out = []
    for R in [4.0, 8.0, 16.0]:   # R/ell
        # 2D grain disc: psi = A I0(r) inside, 1 - B K0(r) outside (units of ell)
        A_ = k1(R)/(i0(R)*k1(R) + i1(R)*k0(R)); B_ = i1(R)/(i0(R)*k1(R) + i1(R)*k0(R))
        fin = lambda r: A_*i0(r) - 0.5 if r < R else 1 - B_*k0(r) - 0.5
        rc = brentq(fin, R-3, R+3)
        # 3D grain sphere: psi = a sinh(r)/r inside, 1 - b exp(-r)/r outside
        M = np.array([[np.sinh(R)/R, np.exp(-R)/R], [(R*np.cosh(R)-np.sinh(R))/R**2, -(R+1)*np.exp(-R)/R**2]])
        a3, b3 = np.linalg.solve(M, [1.0, 0.0])
        f3 = lambda r: a3*np.sinh(r)/r - 0.5 if r < R else 1 - b3*np.exp(-r)/r - 0.5
        rc3 = brentq(f3, R-3, R+3)
        out.append(f"R/l={R:g}: 2D shift {rc-R:+.4f} (k/2 = {0.5/R:.4f}), 3D {rc3-R:+.4f} (k/2 = {1/R:.4f})")
    sl = []
    for bl in [2.0, 3.0, 4.0]:
        yc = np.arccosh(0.5*np.exp(bl/2))
        sl.append(f"b/l={bl:g}: shift {bl/2-yc:.4f} vs e^-b/l {np.exp(-bl):.4f}")
    print("S8: " + " ; ".join(out) + " ; slab: " + " ; ".join(sl))

def b_th(ell, dg):
    return brentq(lambda b: (b/2 - ell*np.arccosh(0.5*np.exp(b/(2*ell)))) - dg, 2*np.log(2)*ell*1.0001, 60*ell)

def x_leak(m, eps):
    Bm = np.sqrt(np.pi)*Gam(m/2)/Gam((m+1)/2)
    return brentq(lambda x: (x/m)*2**(m-1)*np.exp(-x/2)/Bm - eps, 2*m+1, 400)

def check_s9():
    Rg = 2.5e-6; dg = h/2
    ls = np.sqrt(2*dg*Rg); m = ls/xi
    Bm = np.sqrt(np.pi)*Gam(m/2)/Gam((m+1)/2)
    xl = x_leak(m, 0.01); xl1 = x_leak(1.0, 0.01)
    print(f"S9: ell_s = {ls*1e6:.4f} um = {ls/h:.3f} h ; m = {m:.3f} ; B_1 = {np.sqrt(np.pi)*Gam(0.5)/Gam(1.0):.5f} (pi) ; B_m = {Bm:.4f} ; x_leak(m=1) = {xl1:.4f} (S048 11.8687) ; x_leak(m) = {xl:.4f} ; b_min >= {xl*xi*1e6:.3f} um ; b_th = {b_th(ls, dg)*1e6:.3f} um")

def check_s10():
    # every condition at the value rule against 4.10 (sample conditions of S048 A5; R_g,min = 2.5 um)
    Rg = 2.5e-6; dg = h/2; ls = np.sqrt(2*dg*Rg); m = ls/xi
    Thi = 273.15; Uimax = max(s_point(T, 1e-3)[1] for T in Ts)
    A_st, b_st = 0.5054, 0.6801
    th20 = np.radians(20); sn, cs = np.sin(th20), abs(np.cos(th20))
    rows = {
        'R1 curv (R_min>=)': W/np.sqrt(0.04),
        'R2 coupling C (U_imax<=)': 6*0.1725*d0(Thi)/(np.sqrt(2)*W),
        'R2 coupling B (U_imax<=)': 6*0.5*d0(Thi)/(np.sqrt(2)*W),
        'R3 heat W (ell_T>=)': W*2*3.352092604*(1-0.02/2.29)/0.05,
        'R4 GT W (ell_T>=)': W*2*3.361208/0.05,
        'R6 heat xi (ell_T>=)': xi*2*3.7532/0.05,
        'R7 leak (b_min>=)': x_leak(m, 0.01)*xi,
        'R8 foot 20deg (ell_c>=)': (xi*cs + 0.4901291*W)/(0.1*sn),
        'R10 Yu 20deg (ell_c>=)': 0.5848*xi/(np.radians(2)*sn),
        'R12 kappa_g (R_gmin>=)': xi/0.05,
        'R14 staircase 0/1 (deg at ell_s)': np.degrees(A_st*(h/ls)**b_st),
        'R16 thin feature (b_min>=)': b_th(ls, dg),
    }
    s = " ; ".join(f"{k}: {v*1e6:.3f} um" if 'deg' not in k and 'U_imax' not in k else f"{k}: {v:.4g}" for k, v in rows.items())
    print(f"S10: U_i,max(a=1e-3) = {Uimax:.4e} ; " + s)

def check_s11():
    import pint
    ureg = pint.UnitRegistry()
    m_ = ureg.meter
    q = dict(W=1*m_, R_min=1*m_, eps_chi=1, s_lam=1, gamma_iv=1*ureg.J/m_**2, m_w=1*ureg.kg, rho_i=1*ureg.kg/m_**3,
             k_B=1*ureg.J/ureg.K, T_hi=1*ureg.K, U_imax=1, eps_q=1, ell_T=1*m_, J_k=1, k_a=1*ureg.W/m_/ureg.K,
             k_i=2*ureg.W/m_/ureg.K, kappa_gmax=1/m_, G_g=1, c_W=1, h_m=1*m_, xi_g=1*m_, m_ra=1, b_min=1*m_, x_leak=1, eps_c=1,
             ell_c=1*m_, sin_theta=1, cos_theta=1, chi_c=1/m_, eps_th=1, C_Y=1, c_xi=1, eps_kg=1, R_gmin=1*m_,
             ell_s=1*m_, h_vox=1*m_, A_st=1, eps_s=1, b_st=1, delta_g=1*m_, delta_w=1, delta_max=1, N_f=1, L_x=1*m_,
             L_y=1*m_, N_u=1)
    terms = [
        ['W', 'eps_chi**0.5*R_min'], ['W', '6*s_lam*gamma_iv*m_w/(2**0.5*rho_i*k_B*T_hi*U_imax)'],
        ['W', 'eps_q*ell_T/(2*J_k*(1 - k_a/k_i))'], ['W', 'eps_q*ell_T/(2*G_g)'], ['c_W*h_m', 'W'],
        ['xi_g', 'eps_q*ell_T/(2*m_ra)'], ['xi_g', 'b_min/x_leak'], ['xi_g', '(eps_c*ell_c*sin_theta - 0.4901291*W)/(cos_theta**2)**0.5'],
        ['0.2235172*cos_theta**2*W**2*chi_c/(eps_th*sin_theta)', 'xi_g'], ['xi_g', 'eps_th*sin_theta*ell_c/C_Y'],
        ['c_xi*h_m', 'xi_g'], ['xi_g', 'eps_kg/kappa_gmax'], ['xi_g', 'ell_s'], ['h_vox*(A_st/eps_s)**(1/b_st)', 'ell_s'],
        ['ell_s', '(2*delta_g/kappa_gmax)**0.5'], ['ell_s', 'delta_g'], ['delta_w', 'delta_max'],
        ['N_f*(L_x/h_m + 2)*(L_y/h_m + 2)', 'N_u']]
    res = []
    for k, (a_, b_) in enumerate(terms, 1):
        ua = eval(a_, {}, q); ub = eval(b_, {}, q)
        ua = getattr(ua, 'units', ureg.dimensionless); ub = getattr(ub, 'units', ureg.dimensionless)
        res.append(f"R{k}:{'ok' if ua == ub else 'MISMATCH'}({ua:~})")
    print("S11: " + " ".join(res) + " (R16 checked as b_th[m] vs b_min[m] via ell_s, delta_g)")

RESULT = "(W - eps_chi**(1/2)*R_min, W - 6*s_lam*gamma_iv*m_w/(2**(1/2)*rho_i*k_B*T_hi*U_imax), W - eps_q*ell_T/(2*J_k*(1 - k_a/k_i)), W - eps_q*ell_T/(2*G_g), c_W*h_m - W, xi_g - eps_q*ell_T/(2*m_ra), xi_g - b_min/x_leak, xi_g - (eps_c*ell_c*sin_theta - 0.4901291*W)/(cos_theta**2)**(1/2), 0.2235172*cos_theta**2*W**2*chi_c/(eps_th*sin_theta) - xi_g, xi_g - eps_th*sin_theta*ell_c/C_Y, c_xi*h_m - xi_g, xi_g - eps_kg/kappa_gmax, xi_g - ell_s, h_vox*(A_st/eps_s)**(1/b_st) - ell_s, ell_s - (2*delta_g/kappa_gmax)**(1/2), b_th(ell_s, delta_g) - b_min, delta_w - delta_max, N_f*(L_x/h_m + 2)*(L_y/h_m + 2) - N_u)"
DECLARED = ['W', 'R_min', 'eps_chi', 's_lam', 'gamma_iv', 'm_w', 'rho_i', 'k_B', 'T_hi', 'U_imax', 'eps_q', 'ell_T', 'J_k', 'k_a', 'k_i',
            'G_g', 'c_W', 'h_m', 'xi_g', 'm_ra', 'b_min', 'x_leak', 'eps_c', 'ell_c', 'sin_theta', 'cos_theta', 'chi_c', 'eps_th', 'C_Y',
            'c_xi', 'eps_kg', 'kappa_gmax', 'ell_s', 'h_vox', 'A_st', 'eps_s', 'b_st', 'delta_g', 'b_th', 'delta_w', 'delta_max', 'N_f',
            'L_x', 'L_y', 'N_u']

def check_result():
    from sympy.parsing.sympy_parser import parse_expr
    names = {n: (sp.Function(n) if n == 'b_th' else sp.Symbol(n)) for n in DECLARED}
    ex = sp.Tuple(*parse_expr(RESULT, local_dict=names))
    used = set(str(s) for s in ex.free_symbols) | set(str(f.func) for f in ex.atoms(sp.Function))
    undeclared = sorted(u for u in used if u not in DECLARED)
    reserved = [n for n in DECLARED if n in ('S', 'N', 'E', 'I', 'O', 'Q', 'beta', 'gamma', 'lambda', 'pi')]
    Rg = 2.5e-6; dg = h/2; ls = np.sqrt(2*dg*Rg); m = ls/xi
    vals = dict(W=W, R_min=2.5e-6, eps_chi=0.04, s_lam=0.5, gamma_iv=gam, m_w=mw, rho_i=rhoi, k_B=kB, T_hi=273.15,
                U_imax=max(s_point(T, 1e-3)[1] for T in Ts), eps_q=0.05, ell_T=25e-6, J_k=3.352092604, k_a=0.02, k_i=2.29,
                G_g=3.361208, c_W=1.0, h_m=h, xi_g=xi, m_ra=3.7532, b_min=5e-6, x_leak=x_leak(m, 0.01), eps_c=0.1, ell_c=7e-6,
                sin_theta=np.sin(np.radians(20)), cos_theta=np.cos(np.radians(20)), chi_c=2e5, eps_th=np.radians(2), C_Y=0.5848,
                c_xi=0.7129, eps_kg=0.05, kappa_gmax=1/Rg, ell_s=ls, h_vox=0.0, A_st=0.5054, eps_s=np.radians(2), b_st=0.6801,
                delta_g=dg, delta_w=1e-6, delta_max=1e-5, N_f=5, L_x=90e-6, L_y=48e-6, N_u=800000)
    entries = []
    for e in ex:
        e2 = e.replace(lambda a: isinstance(a, sp.Function) and str(a.func) == 'b_th', lambda a: sp.Float(b_th(ls, dg)))
        entries.append(float(e2.subs({names[k]: v for k, v in vals.items()})))
    print(f"RESULT: len {len(ex)} ; undeclared {undeclared} ; reserved {reserved} ; values (AA mask h_vox=0, ell_T=25um, ell_c=7um, s_lam=0.5, 20 deg): "
          + ", ".join(f"{v:.3g}" for v in entries) + f" ; lengths all <= 1e-12 m: {all(v <= 1e-12 for v in entries[:16])} ; delta_w <= 0: {entries[16] <= 0} ; budget/N_u = {entries[17]/8e5:.1e} (root-solver roundoff)")

if __name__ == '__main__':
    import time
    for fn in [check_s1, check_s2, check_s3, check_s4, check_s5, check_s6, check_s7, check_s8, check_s9, check_s10, check_s11, check_result]:
        t0 = time.time(); fn(); print(f"   [{fn.__name__} {time.time()-t0:.1f} s]")
