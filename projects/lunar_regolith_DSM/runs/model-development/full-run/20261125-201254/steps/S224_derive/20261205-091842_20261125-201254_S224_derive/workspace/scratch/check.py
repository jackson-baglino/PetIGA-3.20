import sympy as sp

n, W, chi, lam, cg, U, da, th, d0 = sp.symbols('n W chi lambda_c c_g U_s delta_a theta d_0', real=True)
Wp = sp.symbols('W', positive=True)
p = sp.symbols('p')  # phi as a variable

phi0 = (1 + sp.tanh(n/(sp.sqrt(2)*Wp)))/2
f = p**2*(1-p)**2
fp = sp.diff(f, p)
gp = cg*p**2*(1-p)**2


def check_s1():
    # pore residual pieces at S_g = 1: K_phi prefactor (1-chi_b) with chi_b = min(1, S_g/delta_w)
    Sg, dw = sp.symbols('S_g delta_w', positive=True)
    chib = (1 + Sg/dw - sp.sqrt((1 - Sg/dw)**2))/2
    val = sp.simplify((1 - chib).subs({Sg: 1, dw: sp.Rational(1, 10**6)}))
    # F_wet in pore: sqrt2 W cos th phi(1-phi) sqrt(|gradP|^2 + S_g^2 da^2/W^2), gradP=0, S_g=1
    Fw = sp.sqrt(2)*Wp*sp.cos(th)*p*(1-p)*sp.sqrt(0 + da**2/Wp**2)
    Fw = sp.simplify(Fw.subs(da, sp.Symbol('da', positive=True)))
    print("1 - chi_b at S_g=1:", val, "; F_wet in pore:", Fw, "; at theta=pi/2:", sp.simplify(Fw.subs(th, sp.pi/2)))


def check_s2():
    # 2D: Laplacian of phi(r) with n = R - r (n into ice for a disk of radius R)
    r, R = sp.symbols('r R', positive=True)
    F = sp.Function('F')
    ph = F(R - r)
    lap = sp.diff(ph, r, 2) + sp.diff(ph, r)/r
    nn = sp.Symbol('nn')
    Fn = sp.Function('F')(nn)
    target = (sp.diff(Fn, nn, 2) - (1/r)*sp.diff(Fn, nn)).subs(nn, R - r)
    print("2D: lap phi - (phi_nn - chi phi_n) with chi = 1/r:", sp.simplify(sp.simplify(lap.doit()) - target.doit()))
    # 3D sphere: chi = 2/r
    lap3 = sp.diff(ph, r, 2) + 2*sp.diff(ph, r)/r
    target3 = (sp.diff(Fn, nn, 2) - (2/r)*sp.diff(Fn, nn)).subs(nn, R - r)
    print("3D: lap phi - (phi_nn - chi phi_n) with chi = 2/r:", sp.simplify(sp.simplify(lap3.doit()) - target3.doit()))


def check_s3():
    import mpmath as mp
    d = sp.diff(phi0, n)
    # equilibrium profile: W phi' = sqrt(2 f(phi)), checked at sample points
    e = sp.lambdify(n, (Wp*d - sp.sqrt(2)*phi0*(1-phi0)).subs(Wp, 1), 'mpmath')
    print("max |W phi0' - sqrt2 phi0(1-phi0)| at 41 points:", max(abs(e(x)) for x in [i/4 - 5 for i in range(41)]))
    # integrals via substitution dphi = phi' dn
    I_f = sp.integrate(fp, (p, 0, 1))
    I_g = sp.integrate(gp, (p, 0, 1))
    I_w = sp.integrate(p*(1-p), (p, 0, 1))
    I_d2 = sp.integrate(sp.sqrt(2)*p*(1-p)/Wp, (p, 0, 1))  # int phi'^2 dn = int phi' dphi
    print("int f' phi' dn =", I_f, "; int g' phi' dn =", I_g, "; int phi(1-phi) phi' dn =", I_w,
          "; W^2 int phi'^2 dn =", sp.simplify(Wp**2*I_d2), "(sigma_m = sqrt2 W/6:", sp.simplify(Wp**2*I_d2 - sp.sqrt(2)*Wp/6), ")")
    # numerical check of W^2 int phi'^2 dn directly in n
    dd = sp.lambdify(n, (Wp*d).subs(Wp, 1), 'mpmath')
    num = mp.quad(lambda x: dd(x)**2, [-40, 0, 40])
    print("numeric int (W phi')^2 dn / W at W=1:", num, "vs sqrt2/6 =", (sp.sqrt(2)/6).evalf())


def check_s4():
    Iw, tau = sp.symbols('I_tau tau')
    sig = sp.sqrt(2)*Wp/6
    # multiply residual by phi' and integrate: I_tau + 0 - lam (c_g/30) U - sqrt2 da cos th /6 + chi sigma_m = 0
    bal = Iw + 0 - lam*cg/30*U - sp.sqrt(2)*da*sp.cos(th)/6 + chi*sig
    Usol = sp.solve(bal, U)[0]
    Usub = sp.simplify(Usol.subs(lam, sp.sqrt(2)*Wp/(6*d0)))
    R = sp.simplify(cg/30*Usub - (d0*chi - d0*da*sp.cos(th)/Wp + d0*Iw/sig))
    print("(c_g/30) U_s - [d0 chi - d0 da cos(th)/W + (d0/sigma_m) I_tau] =", R)
    print("lambda_c * d0 / sigma_m =", sp.simplify(sp.sqrt(2)*Wp/(6*d0)*d0/sig))


def check_s5():
    Us = -1.65e-4
    GT = 2.03e-4
    lamc = 27.0
    d0W = (2**0.5)/(6*lamc)
    Fp = 5.89e-4
    mismatch = Us - GT
    print("U_s - d0 chi = %.3e ; d0/W = %.3e ; grid pinning bound (d0/W) F_p = %.2e ; ratio mismatch/pin = %.0f"
          % (mismatch, d0W, d0W*Fp, abs(mismatch)/(d0W*Fp)))
    print("wall-floor term d0 da |cos th|/W <= %.2e (0 at 90 deg)" % (d0W*1e-5))
    print("required interface-average tau_phi G_lim = (I_tau sigma_m/d0... ) = lambda_c * mismatch = %.3e" % (lamc*mismatch))


def check_units():
    import pint
    u = pint.UnitRegistry()
    Us = 1*u.dimensionless
    d0 = 1e-9*u.m
    chi = 1e6/u.m
    W = 1.5e-7*u.m
    sig = 3.5e-8*u.m
    tau = 100*u.s
    G = 1e-3/u.s
    dphidn = 1/W
    dn = 1*u.m
    Itau = (tau*G*dphidn*dn).to_base_units()
    terms = [Us, d0*chi, d0*1e-5/W, d0/sig*Itau]
    print("units of terms:", [str(t.to_base_units().units) for t in terms])


if __name__ == "__main__":
    for fn in [check_s1, check_s2, check_s3, check_s4, check_s5, check_units]:
        print("==", fn.__name__)
        fn()
