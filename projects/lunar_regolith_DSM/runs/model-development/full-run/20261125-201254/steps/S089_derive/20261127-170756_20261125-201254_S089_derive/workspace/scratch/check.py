"""Checks for S089: storage time derivatives (part A) and provenance numbers (part B)."""
import math, random
import numpy as np
import sympy as sp
from scipy import integrate, optimize, special

x, y, z, t = sp.symbols('x y z t')
X = (x, y, z, t)
phi, psi, rv, T = [sp.Function(n)(*X) for n in ('phi', 'psi_s', 'rho_v', 'T')]
dw, da, ri, ci, Cg, cr, rr, T0, L, m = sp.symbols('delta_w delta_a rho_i c_i C_g c_r rho_r T_0 L_sub m_sh', positive=True)

# unclamped forms valid inside the bounds
Sh_lo = (2*psi)**m/2            # psi in [0,1/2]
Sh_hi = 1 - (2 - 2*psi)**m/2    # psi in [1/2,1]
dS_lo = m*((2*psi)**(m-1) + 1 - 1)
dS_hi = m*(1 + (2-2*psi)**(m-1) - 1)
ag = da + (1-da)*(1-phi)


def w_of(S):
    return dw + (1-dw)*S


def check_s1():
    # dS_sh is dS/dpsi on each branch, and S is C^1 at 0, 1/2, 1 (m > 1)
    p = sp.Symbol('p')
    r1 = sp.simplify(sp.diff(Sh_lo, psi) - dS_lo)
    r2 = sp.simplify(sp.diff(Sh_hi, psi) - dS_hi)
    mm = 4.0825
    vals = [(sp.diff(Sh_lo, psi)).subs(m, mm).subs(psi, 0), dS_lo.subs(m, mm).subs(psi, sp.Rational(1, 2)),
            dS_hi.subs(m, mm).subs(psi, sp.Rational(1, 2)), dS_hi.subs(m, mm).subs(psi, 1)]
    wdt = sp.diff(w_of(Sh_lo), t) - (1-dw)*dS_lo*sp.diff(psi, t)
    print('S1: branch residuals', r1, r2, '; dS at 0, 1/2-, 1/2+, 1:', [float(v) for v in vals],
          '; w_dt residual', _check_branch(wdt, 'lo'), _check_branch(sp.diff(w_of(Sh_hi), t) - (1-dw)*dS_hi*sp.diff(psi, t), 'hi'))


def check_s2():
    # a_g clamp: inside phi in [0,1] the clamped and unclamped forms agree; derivative
    ph = sp.Symbol('ph')
    agc = da + (1-da)*sp.Min(sp.Max(1-ph, 0), 1)
    diffs = [float((agc - (da + (1-da)*(1-ph))).subs({ph: v, da: 1e-5})) for v in np.linspace(0, 1, 11)]
    print('S2: max |a_g clamped - unclamped| on [0,1] =', max(map(abs, diffs)),
          '; d a_g/dt =', sp.simplify(sp.diff(ag, t)))


def mt(S):
    return w_of(S)*(ri*phi + ag*rv)


def dm_formula(S, dS):
    wdt = (1-dw)*dS*sp.diff(psi, t)
    return wdt*(ri*phi + ag*rv) + w_of(S)*((ri - (1-da)*rv)*sp.diff(phi, t) + ag*sp.diff(rv, t))


def Cv(S):
    w = w_of(S)
    return ci*ri*w*phi + Cg*w*(1-phi) + cr*rr*(1-w)


def dC_formula(S, dS):
    w = w_of(S)
    wdt = (1-dw)*dS*sp.diff(psi, t)
    return Cv(S)*sp.diff(T, t) + (T-T0)*(wdt*(ci*ri*phi + Cg*(1-phi) - cr*rr) + w*(ci*ri - Cg)*sp.diff(phi, t))


def de_formula(S, dS):
    w = w_of(S)
    wdt = (1-dw)*dS*sp.diff(psi, t)
    return dC_formula(S, dS) + L*(wdt*ag*rv + w*(ag*sp.diff(rv, t) - (1-da)*rv*sp.diff(phi, t)))


def _resid(expr):
    """Reduce a residual: replace fields and their t-derivatives by symbols, then
    evaluate symbolically with psi_s on its branch (simplify with a positive base)."""
    P, Pt, F, Ft, R, Rt, TT, TTt, q = sp.symbols('P P_t F F_t R R_t TT TT_t q', real=True)
    e = expr.subs({sp.diff(psi, t): Pt, sp.diff(phi, t): Ft, sp.diff(rv, t): Rt, sp.diff(T, t): TTt})
    e = e.subs({psi: P, phi: F, rv: R, T: TT})
    return e, P


def _check_branch(expr, lab):
    e, P = _resid(expr)
    # symbolic: substitute the branch base as a positive symbol
    q = sp.Symbol('q', positive=True)
    if lab == 'lo':
        es = e.subs(P, q/2)
    else:
        es = e.subs(P, 1 - q/2)
    es = sp.simplify(sp.powsimp(sp.expand(es), force=True))
    return es


def check_s3():
    for S, dS, lab in ((Sh_lo, dS_lo, 'lo'), (Sh_hi, dS_hi, 'hi')):
        r = _check_branch(sp.diff(mt(S), t) - dm_formula(S, dS), lab)
        print('S3: dm_dt - d(m_t)/dt, branch', lab, ':', r)


def check_s4():
    for S, dS, lab in ((Sh_lo, dS_lo, 'lo'), (Sh_hi, dS_hi, 'hi')):
        r = _check_branch(sp.diff(Cv(S)*(T-T0), t) - dC_formula(S, dS), lab)
        print('S4: dC_dt - d(C_t)/dt, branch', lab, ':', r)


def check_s5():
    for S, dS, lab in ((Sh_lo, dS_lo, 'lo'), (Sh_hi, dS_hi, 'hi')):
        et = Cv(S)*(T-T0) + L*w_of(S)*ag*rv
        r = _check_branch(sp.diff(et, t) - de_formula(S, dS), lab)
        print('S5: de_dt - d(e_t)/dt, branch', lab, ':', r)


def check_s6():
    # numeric check with the clamped Min/Max forms of S087, finite difference in time,
    # at random states inside the bounds; plus the clamp outside psi in [0,1]
    def Sfun(p, mm):
        c = min(max(p, 0), 0.5); d = max(min(p, 1), 0.5)
        return (2*c)**mm*(1 - (2-2*d)**mm/2)

    def dSfun(p, mm):
        c = min(max(p, 0), 0.5); d = max(min(p, 1), 0.5)
        return mm*((2*c)**(mm-1) + (2-2*d)**(mm-1) - 1)
    P = dict(dw=1e-6, da=1e-5, ri=919., ci=1960., Cg=1908., cr=840., rr=2900., T0=200., L=2.83e6, m=4.0825)

    def state(tt, a):
        return (a[0] + a[1]*math.sin(tt), a[2] + a[3]*math.cos(tt), a[4]*(1 + 0.3*math.sin(2*tt)), a[5] + 0.5*math.sin(tt))

    def mte(tt, a):
        ph, ps, r, TT = state(tt, a)
        w = P['dw'] + (1-P['dw'])*Sfun(ps, P['m'])
        agv = P['da'] + (1-P['da'])*min(max(1-ph, 0), 1)
        C = P['ci']*P['ri']*w*ph + P['Cg']*w*(1-ph) + P['cr']*P['rr']*(1-w)
        return w*(P['ri']*ph + agv*r), C*(TT-P['T0']) + P['L']*w*agv*r, C*(TT-P['T0'])

    def form(tt, a, h=1e-6):
        ph, ps, r, TT = state(tt, a)
        php = a[1]*math.cos(tt); psp = -a[3]*math.sin(tt); rp = a[4]*0.6*math.cos(2*tt); Tp = 0.5*math.cos(tt)
        w = P['dw'] + (1-P['dw'])*Sfun(ps, P['m'])
        wdt = (1-P['dw'])*dSfun(ps, P['m'])*psp
        agv = P['da'] + (1-P['da'])*(1-ph)
        C = P['ci']*P['ri']*w*ph + P['Cg']*w*(1-ph) + P['cr']*P['rr']*(1-w)
        dm = wdt*(P['ri']*ph + agv*r) + w*((P['ri'] - (1-P['da'])*r)*php + agv*rp)
        dC = C*Tp + (TT-P['T0'])*(wdt*(P['ci']*P['ri']*ph + P['Cg']*(1-ph) - P['cr']*P['rr']) + w*(P['ci']*P['ri'] - P['Cg'])*php)
        de = dC + P['L']*(wdt*agv*r + w*(agv*rp - (1-P['da'])*r*php))
        return dm, de, dC
    random.seed(1)
    worst = [0, 0, 0]
    for k in range(400):
        a = [random.uniform(0.3, 0.7), random.uniform(0, 0.29), random.uniform(-0.2, 1.2), random.uniform(0, 0.6),
             random.uniform(1e-7, 1e-6), random.uniform(195, 270)]
        tt = random.uniform(0, 6.28); h = 1e-5
        fp, fm = mte(tt+h, a), mte(tt-h, a)
        fd = [(fp[i]-fm[i])/(2*h) for i in range(3)]
        fo = form(tt, a)
        for i in range(3):
            worst[i] = max(worst[i], abs(fd[i]-fo[i])/(abs(fd[i]) + 1e-30 + abs(fo[i])))
    print('S6: max relative |FD - formula| over 400 random in-bound states (psi_s in [-0.2,1.8]): dm %.1e, de %.1e, dC %.1e' % tuple(worst))


def check_s7():
    # conservation: integral of the storage derivative over a periodic 1D cell equals
    # minus the integral of a flux divergence = 0, and equals d/dt of the integral of m_t
    s = sp.Symbol('s')
    L0 = 1
    # choose smooth periodic fields inside the bounds; psi_s fixed in t (its equation has no time derivative)
    ph_ = sp.Rational(1, 2) + sp.sin(2*sp.pi*x)*sp.cos(t)/4
    rv_ = (1 + sp.cos(2*sp.pi*x - t)/2)/10**6
    ps_ = sp.Rational(3, 4) + sp.sin(2*sp.pi*x)/5
    T_ = 200 + sp.cos(2*sp.pi*x + t)/2
    sub = {phi: ph_, rv: rv_, psi: ps_, T: T_}
    vals = {dw: sp.Rational(1, 10**6), da: sp.Rational(1, 10**5), ri: 919, ci: 1960, Cg: 1908, cr: 840, rr: 2900, T0: 200, L: 2830000, m: sp.Rational(4)}
    # psi_ in [0.55,0.95]: branch hi for >=1/2
    dm = dm_formula(Sh_hi, dS_hi).subs(sub).doit().subs(vals)
    mtt = mt(Sh_hi).subs(sub).subs(vals)
    tt = 0.7
    I1 = integrate.quad(sp.lambdify(x, dm.subs(t, tt)), 0, 1, limit=200)[0]
    f = sp.lambdify(t, sp.Integral(mtt, (x, 0, 1)))
    Im = lambda T_: integrate.quad(sp.lambdify(x, mtt.subs(t, T_)), 0, 1, limit=200)[0]
    h = 1e-4
    print('S7: int dm_dt dx = %.6e ; d/dt int m_t dx (FD) = %.6e' % (I1, (Im(tt+h)-Im(tt-h))/(2*h)))
    de = de_formula(Sh_hi, dS_hi).subs(sub).doit().subs(vals)
    et = (Cv(Sh_hi)*(T-T0) + L*w_of(Sh_hi)*ag*rv).subs(sub).subs(vals)
    Ie = integrate.quad(sp.lambdify(x, de.subs(t, tt)), 0, 1, limit=200)[0]
    IE = lambda T_: integrate.quad(sp.lambdify(x, et.subs(t, T_)), 0, 1, limit=200)[0]
    print('S7: int de_dt dx = %.6e ; d/dt int e_t dx (FD) = %.6e' % (Ie, (IE(tt+h)-IE(tt-h))/(2*h)))


def check_units():
    import pint
    u = pint.UnitRegistry()
    one = u.dimensionless
    q = dict(rho_i=919*u.kg/u.m**3, rho_v=6e-7*u.kg/u.m**3, phi=0.5*one, w=1*one, a_g=0.5*one, dS=1*one,
             c_i=1960*u.J/u.kg/u.K, C_g=1908*u.J/u.m**3/u.K, c_r=840*u.J/u.kg/u.K, rho_r=2900*u.kg/u.m**3,
             T=200*u.K, T_0=199*u.K, L=2.83e6*u.J/u.kg)
    s = 1*u.s
    pt, rt, Tt, pst = q['phi']/s, q['rho_v']/s, q['T']/s, 1*one/s
    wdt = q['dS']*pst
    dm_terms = [wdt*q['rho_i']*q['phi'], wdt*q['a_g']*q['rho_v'], q['w']*q['rho_i']*pt, q['w']*q['rho_v']*pt, q['w']*q['a_g']*rt]
    C = q['c_i']*q['rho_i']
    dC_terms = [C*Tt, (q['T']-q['T_0'])*wdt*q['c_i']*q['rho_i'], (q['T']-q['T_0'])*wdt*q['C_g'], (q['T']-q['T_0'])*wdt*q['c_r']*q['rho_r'],
                (q['T']-q['T_0'])*q['w']*q['C_g']*pt]
    de_terms = dC_terms + [q['L']*wdt*q['a_g']*q['rho_v'], q['L']*q['w']*q['a_g']*rt, q['L']*q['w']*q['rho_v']*pt]
    print('UNITS: w_dt', wdt.to_base_units().units, '; dm_dt', set(str(x.to_base_units().units) for x in dm_terms),
          '; dC_dt', set(str(x.to_base_units().units) for x in dC_terms), '; de_dt', set(str(x.to_base_units().units) for x in de_terms))
    # derived constants
    kB = 1.380649e-23*u.J/u.K; NA = 6.02214076e23/u.mol; p = 101325*u.Pa; Ma = 0.0289644*u.kg/u.mol; ca = 1044*u.J/u.kg/u.K
    Cgq = p*Ma*ca/(NA*kB*193.15*u.K)
    Dv = 2.178e-5*u.m**2/u.s; mw = 2.9915e-26*u.kg
    lk = Dv*(2*math.pi*mw/(kB*200*u.K))**0.5
    eps = 0.109*u.J/u.m**2*mw/(919*u.kg/u.m**3*kB*200*u.K)/(100*24e-6*u.m)
    print('UNITS: C_g', Cgq.to_base_units().units, '; ell_k', lk.to_base_units().units, '; eps_rho', eps.to_base_units().units)


# ---------------- part B -----------------
kB = 1.380649e-23; mw = 2.9915e-26; ri = 919.0; giv = 0.109; ki, ka, kr = 2.29, 0.02, 1.7
NA = 6.02214076e23; pA = 101325.0; Ma = 0.0289644; ca = 1044.0
Tlo, Thi = 193.15, 273.15
kp = [-5865.0, 22.24, 0.01375, -3.403e-05, 2.697e-08, 0.6918]


def Pvs(T):
    return math.exp(kp[0]/T + kp[1] + kp[2]*T + kp[3]*T**2 + kp[4]*T**3 + kp[5]*math.log(T))


def rvs(T):
    return mw*Pvs(T)/(kB*T)


def d0(T):
    return giv*mw/(ri*kB*T)


def Dv(T):
    return 2.178e-5*(T/273.15)**1.81


EPS = 2.0**-52
Lx, Ly = 90e-6, 48e-6
h = Lx/600; W = h; xi = h; dg = h/2; kg = 1/2.5e-6
ells = math.sqrt(2*dg/kg); msh = ells/xi


def check_b1():
    Rref = Ly/2
    nmax = d0(Tlo)*rvs(Tlo)/(Rref*EPS*ri)
    print('B1: R_ref = %.3f um ; eps_rho(T_lo) = %.4e, eps_rho(T_hi) = %.4e ; n_rho range [100, %.2f] ; rho_vs(T_lo) = %.4e' %
          (Rref*1e6, d0(Tlo)/(100*Rref), d0(Thi)/(100*Rref), nmax, rvs(Tlo)))


def check_b2():
    from fractions import Fraction
    p = sp.Symbol('p')
    I = sp.integrate(p**2*(1-p)**2, (p, 0, 1))
    eta = sp.Symbol('eta')
    Phi0 = lambda e: 0.5*(1 - np.tanh(e/np.sqrt(2)))
    F = integrate.quad(lambda e: 1 - Phi0(e), -np.inf, 0)[0]
    # K_hat = int g'(Phi0) Phi0' int_0^eta (1-Phi0) d eta' d eta
    inner = lambda e: integrate.quad(lambda s: 1 - Phi0(s), 0, e)[0]
    gp = lambda p_: 30*p_**2*(1-p_)**2
    dPhi = lambda e: -np.sqrt(2)*Phi0(e)*(1-Phi0(e))
    K = integrate.quad(lambda e: gp(Phi0(e))*dPhi(e)*inner(e), -40, 40, limit=400)[0]
    print('B2: c_g = 1/%s = %s ; F_hat = %.7f (ln2/sqrt2 = %.7f) ; K_hat = %.7f ; a_k = %.7f ; a_e = a_k - pi/4 delta_a = %.7f' %
          (I, 1/I, F, math.log(2)/math.sqrt(2), K, F-K, F-K-math.pi/4*1e-5))


def check_b3():
    Jk = math.log(ki/ka)/math.sqrt(2)
    # try to reproduce G_g - J_k = 0.009115 (S048 S4) from a g'-weighted temperature
    Phi0 = lambda e: 0.5*(1 - np.tanh(e/np.sqrt(2)))
    kk = lambda e: ki*Phi0(e) + ka*(1-Phi0(e))
    # excess resistance of the diffuse interface relative to a sharp one at eta = 0 (in units W/k)
    Rex = integrate.quad(lambda e: 1/kk(e) - 1/ki, -40, 0)[0] + integrate.quad(lambda e: 1/kk(e) - 1/ka, 0, 40)[0]
    print('B3: J_k = ln(k_i/k_a)/sqrt2 = %.6f ; diffuse excess resistance / (1/k_i - 1/k_a) = %.6f' % (Jk, Rex/(1/ki - 1/ka)))
    S = lambda e: ka*integrate.quad(lambda s: 1/kk(s), 0, e)[0]
    cgas = integrate.quad(lambda e: ka/kk(e) - 1, 0, 40)[0]
    wgt = lambda e: 30*Phi0(e)**2*(1-Phi0(e))**2*np.sqrt(2)*Phi0(e)*(1-Phi0(e))
    off = integrate.quad(lambda e: wgt(e)*S(e), -30, 30, limit=300)[0] - cgas
    print('B3: exploratory reconstruction of G_g - J_k (my guessed definition, not S042): %.6f vs S048 S4 0.009115 -> not reproduced' % off)


def B_m(mm):
    return math.sqrt(math.pi)*special.gamma(mm/2)/special.gamma((mm+1)/2)


def check_b4():
    f = lambda X_: (X_/msh)*2**(msh-1)*math.exp(-X_/2)/B_m(msh) - 0.01
    xl = optimize.brentq(f, 3, 60)
    # monotone decreasing beyond the maximum at x = 2
    print('B4: m_sh = %.4f ; B_m = %.5f ; x_leak = %.4f ; ell_leak = x_leak xi_g = %.4f um ; check m=5.457 -> %.4f' %
          (msh, B_m(msh), xl, xl*xi*1e6,
           optimize.brentq(lambda X_: (X_/5.457)*2**(4.457)*math.exp(-X_/2)/B_m(5.457) - 0.01, 3, 60)))
    E = math.e
    g = lambda b: E**((b/2-dg)/ells) + E**(-(b/2-dg)/ells) - E**(b/(2*ells))
    bth = optimize.brentq(g, 2*dg + 1e-12, 20e-6)
    g2 = lambda b: b/2 - ells*math.acosh(math.exp(b/(2*ells))/2) - dg
    print('B4: ell_thin = b_th = %.4f um (exp form) ; %.4f um (arccosh form)' % (bth*1e6, optimize.brentq(g2, 2*ells*math.log(2), 20e-6)*1e6))


def check_b5():
    lt = math.log(math.sqrt(2)*1e-5**-1.5)
    ct = math.sqrt(2)*W*lt
    lkmax = Dv(Thi)*math.sqrt(2*math.pi*mw/(kB*Thi))*1e4
    lkmin = Dv(Tlo)*math.sqrt(2*math.pi*mw/(kB*Tlo))
    up_leak = 0.01*(10e-6 - ct)/(10e-6 + 2*lkmax)
    up_wet = W/(100*Ly/2)
    lo = EPS*ri/rvs(Tlo)
    print('B5: ln_t = %.4f ; c_t = %.4f um ; ell_kmax = %.4e m ; ell_kmin = %.4e m ; delta_a in [%.3e, min(%.3e, %.3e)] ; delta_w in [%.2e, 1e-5]' %
          (lt, ct*1e6, lkmax, lkmin, lo, up_leak, up_wet, EPS/1e-5))


def check_b6():
    q = [1.9582, -7.5986, 24.7965, -34.8477]
    Qcap = 1 + sum(qq*0.5**(2*(i+1)) for i, qq in enumerate(q))
    lkmin = Dv(Tlo)*math.sqrt(2*math.pi*mw/(kB*Tlo))
    epsr = d0(Tlo)/(100*Ly/2)
    ev = 0.02
    print('B6: Q(s_cap) = %.4f ; eps_v lower (e_neg<=eps_rho) = Q(s_cap) d0(T_lo)/ell_kmin = %.5f ; upper = 1 - sqrt(eps_chi) d0(T_lo)/W = %.5f ; eps_rho = %.3e' %
          (Qcap, Qcap*d0(Tlo)/lkmin, 1 - 0.2*d0(Tlo)/W, epsr))
    print('B6: at eps_v = 0.02: e_lim = eps_rho/eps_v = %.3e ; e_neg = %.3e (eps_rho %.3e)' %
          (epsr/ev, Qcap*epsr*d0(Tlo)/(ev*lkmin), epsr))


def check_b7():
    for T0 in (193.15, 200.0, 273.15):
        print('B7: C_g(T_0=%.2f) = p M_a c_a/(N_A k_B T_0) = %.1f J m^-3 K^-1' % (T0, pA*Ma*ca/(NA*kB*T0)))
    print('B7: h = %.4f um ; ell_s = %.4f um ; m_sh = %.4f ; ell_AA = 0.7471 h = %.4f um ; E = %.15f' % (h*1e6, ells*1e6, msh, 0.7471*h*1e6, math.e))


if __name__ == '__main__':
    for f in (check_s1, check_s2, check_s3, check_s4, check_s5, check_s6, check_s7, check_units,
              check_b1, check_b2, check_b3, check_b4, check_b5, check_b6, check_b7):
        f()
