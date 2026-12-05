import math
import sympy as sp

phi, S, rho, T, T0, da, ec = sp.symbols('phi S_g rho_v T_K T_0 delta_a eps_c', real=True)
rho_i, L, ci, Cg, cr, rr, ki, ka, kr = sp.symbols('rho_i L_sub c_i C_g c_r rho_r k_i k_a k_r', positive=True)
dW = 1e-6
DA = 1e-5

def g_c(p, d=da):
    v = p - 1 - d/4
    return 1 - p + sp.Min(sp.Max(v, 0), d/2)**2/d + sp.Max(v - d/2, 0)

def dg_c(p, d=da):
    v = p - 1 - d/4
    return -1 + sp.Min(sp.Max(v, 0), d/2)/(d/2)

def a_new(p, d=da):
    return d + (1 - d)*g_c(p, d)

def a_old(p, d=da):  # S164 at S_g = 1 (phi_e = phi, w = 1)
    return d + (1 - d)*sp.Min(sp.Max(1 - p, 0), 1)

def check_s1():
    # new stored ice phi_e = S_g phi ; old S164 phi_e at S_g = 1 is phi
    phie = S*phi
    print("phi_e at S_g=0:", phie.subs(S, 0), "; d phi_e/d phi at S_g=0:", sp.diff(phie, phi).subs(S, 0),
          "; at S_g=1:", phie.subs(S, 1), "; d2/dphi2:", sp.diff(phie, phi, 2))
    # S164 phi_e at S_g=0, phi=1 for comparison
    sig = max(0.0, dW); lam = (dW)/(dW + (1-dW)*sig); kap = (1-dW)*(1-sig)/(1-sig+dW/2)
    ar = sig - dW
    ph = 1.0
    old = lam*(ph - kap*(min(max(ph-ar, 0), dW)**2/(2*dW) + max(ph-ar-dW, 0)))
    print("S164 phi_e(1, S_g=0) =", old, "-> new 0")

def check_s2():
    # g_c: equals 1-phi on phi <= 1+da/4, C1, floor
    d = DA
    pts = [-0.3, 0.0, 0.5, 1.0, 1 + d/8, 1 + d/4]
    err = max(abs(float(g_c(sp.Float(p), d) - (1 - p))) for p in pts)
    print("max |g_c - (1-phi)| on [−0.3, 1+da/4]:", err)
    # C1: derivative continuity at the two break points, and dg_c is derivative of g_c
    for b in [1 + d/4, 1 + 3*d/4]:
        l = float(dg_c(sp.Float(b - 1e-12), d)); r = float(dg_c(sp.Float(b + 1e-12), d))
        print("  dg_c left/right at", b, ":", round(l, 6), round(r, 6))
    # numerical derivative check
    worst = 0
    for p in [1 + d*k/20 for k in range(0, 25)]:
        h = 1e-11
        num = (float(g_c(sp.Float(p + h), d)) - float(g_c(sp.Float(p - h), d)))/(2*h)
        worst = max(worst, abs(num - float(dg_c(sp.Float(p), d))))
    print("max |FD - dg_c| near ramp:", worst)
    amin = min(float(a_new(sp.Float(1 + d*k/10), d)) for k in range(0, 40))
    print("min a_s over phi in [1, 1+4 da]:", amin, "; da(1+da)/2 =", d*(1+d)/2)
    # a_s(new) - a_s(S164) on [0,1]
    diff = max(abs(float(a_new(sp.Float(p), d) - a_old(sp.Float(p), d))) for p in [k/100 for k in range(101)])
    print("max |a_s new - a_s S164| on [0,1]:", diff)
    print("phi=-0.01: new", float(a_new(sp.Float(-0.01), d)), "old", float(a_old(sp.Float(-0.01), d)),
          "; phi=1.001: new", float(a_new(sp.Float(1.001), d)), "old", float(a_old(sp.Float(1.001), d)))

def check_s3():
    # storage and chain rule on the smooth branch (phi <= 1+da/4): exact derivative
    a = da + (1 - da)*(1 - phi)
    A = S*a + ec*(1 - S)
    m = rho_i*S*phi + rho*A
    phit, rhot, Tt = sp.symbols('phi_t rho_t T_t')
    dm = sp.diff(m, phi)*phit + sp.diff(m, rho)*rhot
    claim = (rho_i - (1 - da)*rho)*S*phit + A*rhot
    print("dm/dt - claimed F0:", sp.simplify(dm - claim))
    print("dm/dphi at S_g=0:", sp.diff(m, phi).subs(S, 0))
    Cv = ci*rho_i*S*phi + Cg*S*(1 - phi) + cr*rr*(1 - S)
    e = Cv*(T - T0) + L*rho*A
    de = sp.diff(e, phi)*phit + sp.diff(e, rho)*rhot + sp.diff(e, T)*Tt
    claim_e = Cv*Tt + (T - T0)*(ci*rho_i - Cg)*S*phit + L*(A*rhot - (1 - da)*rho*S*phit)
    print("de/dt - claimed F0:", sp.simplify(de - claim_e))
    print("de/dphi at S_g=0:", sp.diff(e, phi).subs(S, 0))
    # S_g = 1 reduction vs S164 (w=1, phi_e=phi, a_s inactive clamps)
    m164 = rho_i*phi + rho*(da + (1 - da)*(1 - phi))
    print("m_t(S_g=1) - S164 m_t:", sp.simplify(m.subs(S, 1) - m164))
    k = ki*S*phi + ka*S*(1 - phi) + kr*(1 - S)
    print("k_v(S_g=1) - S164:", sp.simplify(k.subs(S, 1) - (ki*phi + ka*(1 - phi))),
          "; C_v(S_g=1) - S164:", sp.simplify(Cv.subs(S, 1) - (ci*rho_i*phi + Cg*(1 - phi))))

def check_s4():
    # positivity of storage weight A and conductance floor
    worst = 1
    for s in [k/50 for k in range(51)]:
        for p in [k/50 for k in range(-5, 56)] + [1 + DA*k/4 for k in range(0, 12)]:
            a = float(a_new(sp.Float(p), DA))
            A = s*a + 1e-4*(1 - s)
            worst = min(worst, A/min(a, 1e-4))
    print("min A/min(a_s, eps_c) over grid (>=1 expected for convex comb.):", worst)
    print("global floor min(da(1+da)/2, eps_c) =", min(DA*(1+DA)/2, 1e-4))

def check_s5():
    # outputs vs stored; BE drift
    a = da + (1 - da)*(1 - phi)
    A = S*a + ec*(1 - S)
    m = rho_i*S*phi + rho*A
    fi = S*phi; fg = S*(1 - phi)
    mout = rho_i*fi + rho*fg
    print("m_t - m_out:", sp.factor(sp.expand(m - mout)))
    Cv = ci*rho_i*S*phi + Cg*S*(1 - phi) + cr*rr*(1 - S)
    e = Cv*(T - T0) + L*rho*A
    eout = (ci*rho_i*fi + Cg*fg + cr*rr*(1 - S))*(T - T0) + L*rho*fg
    print("e_t - e_out:", sp.factor(sp.expand(e - eout)))
    print("f_ice + f_gas + grain:", sp.simplify(fi + fg + (1 - S)), "; f_ice at S_g=0:", fi.subs(S, 0),
          "; f_gas at phi=1:", fg.subs(phi, 1))
    # backward Euler drift per step
    p0, p1, r0, r1 = sp.symbols('phi_n phi_n1 rho_n rho_n1')
    mf = lambda p, r: m.subs({phi: p, rho: r})
    F0dt = sp.diff(m, phi).subs({phi: p1, rho: r1})*(p1 - p0) + sp.diff(m, rho).subs({phi: p1, rho: r1})*(r1 - r0)
    drift = sp.simplify(mf(p1, r1) - mf(p0, r0) - F0dt)
    print("BE: [m(n+1)-m(n)] - dt*F0(n+1) =", sp.factor(drift))
    # size: relative to ice change rho_i S dphi
    rvs = lambda TK: 2.9915e-26*math.exp(-5865/TK + 22.24 + 0.01375*TK - 3.403e-5*TK**2 + 2.697e-8*TK**3 + 0.6918*math.log(TK))/(1.380649e-23*TK)
    print("rho_vs(273.15)/rho_i =", rvs(273.15)/919, "; rho_vs(193.15)/rho_i =", rvs(193.15)/919)
    # grain-vapor offset relative to pore vapor: eps_c * Vg/Vgas with porosity 0.4, Delta rho 0.1 rho_vs
    print("counted-water drift, no ice, porosity 0.4, Drho=0.1 rho_vs: eps_c*1.5*0.1 =", 1e-4*1.5*0.1)

def check_s6():
    # leak ratios for series grain
    ecs, l, Ls, eq, Dv, dr = sp.symbols('epsilon_c ell_g L_s epsilon_q D_v Delta_rho', positive=True)
    J = Dv*dr/((Ls - l) + l/ecs)
    rb = sp.simplify(J/(Dv*dr/Ls))       # whole sample without grain
    ra = sp.simplify(J/(Dv*dr/l))        # gas layer of grain thickness, full drop
    print("reading (b) r_b =", rb, "; reading (a) r_a =", ra)
    sb = sp.solve(sp.Eq(rb, eq), ecs); sa = sp.solve(sp.Eq(ra, eq), ecs)
    print("eps at r_b = eps_q:", [sp.simplify(x) for x in sb], "; at r_a = eps_q:", [sp.simplify(x) for x in sa])
    hb = eq*l/(Ls - eq*(Ls - l)); ha = eq*l/(l - eq*(Ls - l))
    print("hb - solution_b:", sp.simplify(hb - sb[0]), "; ha - solution_a:", sp.simplify(ha - sa[0]))
    # monotonicity of r in eps
    print("d r_b/d eps > 0:", sp.simplify(sp.diff(rb, ecs)))
    # hb <= ha whenever ha > 0 (ell > eps_q (1-ell))
    print("ha - hb =", sp.factor(sp.simplify(ha - hb)))
    f = lambda ell, q=0.05: q*ell/(1 - q*(1 - ell))
    for lg in [5e-6, 10e-6, 25e-6, 50e-6, 100e-6]:
        ell = min(lg/90e-6, 1.0)
        print("  l_g=%5.0f um ell=%.4f eps_hi=%.4e  leak(1e-4): r_b=%.3e r_a=%.3e" % (
            lg*1e6, ell, f(ell), 1e-4/(1e-4*(1-ell) + ell), 1e-4*ell/(1e-4*(1-ell) + ell)))
    lo = DA*(1 + DA)/2; hi = f(5/90)
    gm = math.sqrt(lo*hi)
    val = 10**math.floor(math.log10(gm))
    print("eps_lo=%.4e eps_hi(5/90)=%.4e geo mean=%.4e -> eps_c=%.0e ; margins hi/eps=%.1f eps/lo=%.1f" % (lo, hi, gm, val, hi/val, val/lo))
    # D_v cancels: ratios free of T
    print("D_v in r_b:", rb.has(Dv))

def check_s7():
    # RP_D: T = -20 C, U = +-0.1, no ice
    TK = 253.15
    d0 = 0.109*2.9915e-26/(919*1.380649e-23*TK)
    lam = math.sqrt(2)*1.5e-7/(6*d0)
    for U in [0.1, -0.1]:
        x = lam*U
        print("U=%+.1f lam_c=%.3f lam_c U=%.3f clip active: %s, distance to kink %.3f" % (U, lam, x, abs(x) > 0.5, abs(x) - 0.5))
    print("U at which lam_c U crosses s_cap:", 0.5/lam)
    q = [1.9582, -7.5986, 24.7965, -34.8477]
    s = 0.5
    Q = 1 + q[0]*s**2 + q[1]*s**4 + q[2]*s**6 + q[3]*s**8
    dQ = 2*q[0]*s + 4*q[1]*s**3 + 6*q[2]*s**5 + 8*q[3]*s**7
    print("Q(s_cap)=%.5f Q'(s_cap)=%.4f (jump of dQ/ds at clip)" % (Q, dQ))
    # phi-equation local terms and tau multiplier at phi=0, phi_t=0
    p, pt, U_, tau, lc = sp.symbols('phi phi_t U tau lambda_c')
    g = 30*p**2*(1 - p)**2; fdw = 2*p*(1 - p)*(1 - 2*p)
    print("at phi=0: g'(phi) =", g.subs(p, 0), ", f'(phi) =", fdw.subs(p, 0), ", d g'/dphi =", sp.diff(g, p).subs(p, 0),
          "; tau multiplier phi_t + G_lim = 0 at phi_t = 0")
    epsv = 1e-3
    print("G_lim first factor at rho_v=0.9 rho_vs:", max(0, epsv/0.9 - 1), "(identically 0 for rho_v > eps_v rho_vs)")
    # a_s S164 at phi=0: argument of Min equals 1 exactly
    print("S164 a_s Min argument at phi=0, S_g=1:", 1 - 0/1, "-> at the Min(.,1) kink; one-sided slopes d a_s/d phi:",
          "-(1-da) for phi>0, 0 for phi<0")
    print("new a_s slope at phi=0:", float(dg_c(sp.Float(0.0), DA))*(1-DA), "on both sides")

def check_units():
    import pint
    u = pint.UnitRegistry()
    rho_i_ = 919*u.kg/u.m**3; rho_ = 1e-6*u.kg/u.m**3; t_ = 1*u.s; Dv = 1e-5*u.m**2/u.s
    T_ = 250*u.K; L_ = 2.83e6*u.J/u.kg; k_ = 1*u.W/u.m/u.K; x_ = 1*u.m; C_ = 1e6*u.J/u.m**3/u.K
    ec_ = 1e-4
    terms_m = {"rho_i S phi_t": (rho_i_/t_).to_base_units().units,
               "A rho_t": (rho_/t_).to_base_units().units,
               "div J_c": (ec_*Dv*(rho_*T_/x_)/T_/x_).to_base_units().units}
    terms_e = {"C_v T_t": (C_*T_/t_).to_base_units().units,
               "L rho_t": (L_*rho_/t_).to_base_units().units,
               "div k grad T": (k_*T_/x_/x_).to_base_units().units,
               "div L J_c": (L_*ec_*Dv*rho_/x_/x_).to_base_units().units}
    print("water:", set(str(v) for v in terms_m.values()))
    print("energy:", set(str(v) for v in terms_e.values()))
    l_ = 5e-6*u.m; Ls_ = 9e-5*u.m
    print("eps_hi units:", (0.05*l_/(Ls_ - 0.05*(Ls_ - l_))).to_base_units().units == u.dimensionless)

if __name__ == "__main__":
    for f in [check_s1, check_s2, check_s3, check_s4, check_s5, check_s6, check_s7, check_units]:
        print("==", f.__name__); f()
