"""Checks for S041: thin-interface analysis of the S039 ice/vapor phase-field model against S038.

Every check function is self-contained (its own imports and symbols) and can be run alone:
    python scratch/check.py            runs all of them in order.
"""


def check_s1():
    # Vapor equation of S039 rewritten in u = (rho_vs - rho_v)/Drho, Drho = rho_i - rho_vs (rho_vs constant here).
    import sympy as sp
    r, t = sp.symbols('r t', real=True)
    D, W, aat, rhoi, rhovs = sp.symbols('D W a_at rho_i rho_vs', positive=True)
    phi = sp.Function('phi')(r, t)
    u = sp.Function('u')(r, t)
    Drho = rhoi - rhovs
    rhov = rhovs - Drho * u
    n = sp.Symbol('n')  # sign of dphi/dr / |dphi/dr|, treated as constant (+1 or -1) in 1D
    Jat = aat * W * (rhoi - rhov) * sp.diff(phi, t) * n
    Jd = -D * (1 - phi) * sp.diff(rhov, r)
    R3 = sp.diff(rhoi * phi + (1 - phi) * rhov, t) + sp.diff(Jd + Jat, r)
    # claimed u-form, multiplied by -Drho to compare with the water balance
    uform = (1 - phi) * sp.diff(u, t) - sp.diff(D * (1 - phi) * sp.diff(u, r), r) - (1 + u) * sp.diff(phi, t) \
        - sp.diff(aat * W * (1 + u) * sp.diff(phi, t) * n, r)
    diff = sp.simplify(sp.expand(R3 - (-Drho) * uform))
    print("S1: R3 - (-Drho)*[u-form] =", diff, "; rho_i - rho_v == Drho(1+u):",
          sp.simplify((rhoi - rhov) - Drho * (1 + u)) == 0)


def check_s2():
    # Coupling term of the phase-field equation in u, and comparison with Karma's phi_E form.
    import sympy as sp
    p, lam, rhoi, rhovs, uu, lamE = sp.symbols('phi lambda_c rho_i rho_vs u lambda_E', positive=True)
    Drho = rhoi - rhovs
    U = -Drho * uu / rhovs
    term = lam * 30 * p**2 * (1 - p)**2 * U
    Lam = lam * Drho / rhovs
    ok1 = sp.simplify(term - (-Lam * 30 * p**2 * (1 - p)**2 * uu)) == 0
    # Karma/Echebarria: tau dphiE/dt = W^2 lap phiE + phiE - phiE^3 - lambda_E (1-phiE^2)^2 u, phiE = 2 phi - 1, halved
    pE = 2 * p - 1
    karma_half = sp.Rational(1, 2) * (pE - pE**3 - lamE * (1 - pE**2)**2 * uu)
    mine = -2 * p * (1 - p) * (1 - 2 * p) - Lam * 30 * p**2 * (1 - p)**2 * uu
    sol = sp.solve(sp.expand(karma_half - mine), lamE)
    print("S2: lam_c g' U == -Lam g' u:", ok1, "; Karma lambda_E =", sp.simplify(sol[0]),
          "(= 15/4 Lam)", sp.simplify(sol[0] - sp.Rational(15, 4) * Lam) == 0)


def check_s3():
    # Stationary profile of W^2 phi'' = f'(phi), f = phi^2 (1-phi)^2; eta = r/W; ice at eta -> -inf.
    import sympy as sp
    e = sp.symbols('eta', real=True)
    p0 = (1 - sp.tanh(e / sp.sqrt(2))) / 2
    fprime = lambda q: 2 * q * (1 - q) * (1 - 2 * q)
    res = sp.simplify((sp.diff(p0, e, 2) - fprime(p0)).rewrite(sp.exp))
    d1 = sp.simplify((sp.diff(p0, e) + sp.sqrt(2) * p0 * (1 - p0)).rewrite(sp.exp))
    print("S3: phi0'' - f'(phi0) =", res, "; phi0' + sqrt2 phi0(1-phi0) =", d1,
          "; limits", sp.limit(p0, e, -sp.oo), sp.limit(p0, e, sp.oo))


def check_s4():
    # Inner operators: phi(r - v t) gives d_t = -v d_r; Laplacian of a function of distance to a circle of radius R.
    import sympy as sp
    x, y, t, v, R = sp.symbols('x y t v R', positive=True)
    F = sp.Function('F')
    rr = sp.sqrt(x**2 + y**2) - R - v * t
    expr = F(rr)
    dt = sp.diff(expr, t)
    lap = sp.diff(expr, x, 2) + sp.diff(expr, y, 2)
    s = sp.Symbol('s')
    Fp = sp.Subs(sp.Derivative(F(s), s), s, rr).doit()
    chi = 1 / sp.sqrt(x**2 + y**2)
    ok_t = sp.simplify(dt + v * Fp) == 0
    target = sp.Subs(sp.Derivative(F(s), s, 2), s, rr).doit() + chi * Fp
    ok_lap = sp.simplify(lap - target) == 0
    print("S4: d_t F = -v F':", ok_t, "; lap F = F'' + chi F' (chi = 1/radius, disk):", ok_lap)


def check_s5():
    # First-order inner mass balance integrated from the ice side.
    import sympy as sp
    e = sp.symbols('eta', real=True)
    v, D, W, aat, u0 = sp.symbols('v D W a_at u_0', positive=True)
    p0 = (1 - sp.tanh(e / sp.sqrt(2))) / 2
    dp0dr = sp.diff(p0, e) / W
    u1r = -(1 + u0) * (v / D) * (1 - sp.sqrt(2) * aat * p0)   # claimed du1/dr
    flux = D * (1 - p0) * u1r + aat * W * (1 + u0) * v * dp0dr  # total u-flux (minus sign) bracket
    # ODE: d/dr[bracket] - (1+u0) v dphi0/dr = 0  <=>  bracket = (1+u0) v (phi0 - 1)
    res = sp.simplify((flux - (1 + u0) * v * (p0 - 1)).rewrite(sp.exp))
    ice = sp.limit(flux.subs({v: 1, D: 1, W: 1, aat: sp.Rational(1, 3), u0: 0}), e, -sp.oo)
    print("S5: bracket - (1+u0) v (phi0-1) =", res, "; bracket at ice side (eta->-inf) =", ice)


def check_s6():
    # Shape function: require du1/dr = -(1+u0)(v/D)(1-phi0) (p = h - 1), solve for a(phi) pointwise.
    import sympy as sp
    p = sp.symbols('phi', positive=True)
    a = sp.Symbol('a')
    # with phi0' = -sqrt2 phi0(1-phi0)/W:  (phi-1) - a W phi0'  over (1-phi) must equal (phi - 1)
    expr = ((p - 1) + a * sp.sqrt(2) * p * (1 - p)) / (1 - p) - (p - 1)
    sol = sp.solve(sp.simplify(expr), a)
    aE = 1 / (2 * sp.sqrt(2))
    print("S6: a(phi) =", sol, "; equals 2*(1/(2 sqrt2)) (Karma/Echebarria a in phi_E):",
          sp.simplify(sol[0] - 2 * aE) == 0, "; numeric", float(sol[0]))


def check_s7():
    # Extrapolation integrals F+ = int_0^inf phi0, F- = int_-inf^0 (1 - phi0)
    import sympy as sp
    e = sp.symbols('eta', real=True)
    p0 = (1 - sp.tanh(e / sp.sqrt(2))) / 2
    Fp = sp.integrate(p0.rewrite(sp.exp), (e, 0, sp.oo))
    Fm = sp.integrate((1 - p0).rewrite(sp.exp), (e, -sp.oo, 0))
    print("S7: F+ =", sp.nsimplify(sp.simplify(Fp)), "=", float(Fp), "; F- =", float(Fm),
          "; (sqrt2/2) ln2 =", float(sp.sqrt(2) / 2 * sp.log(2)), "; F+ - F- =", float(Fp - Fm))


def check_s8():
    # Solvability integrals I_W = int phi0'^2 deta, int g'(phi0) phi0' deta, K = -int g' phi0' G deta
    import mpmath as mp
    mp.mp.dps = 30
    s2 = mp.sqrt(2)
    p0 = lambda e: (1 - mp.tanh(e / s2)) / 2
    dp0 = lambda e: -s2 * p0(e) * (1 - p0(e))
    gp = lambda q: 30 * q**2 * (1 - q)**2
    G = lambda e: -e / 2 - (s2 / 2) * mp.log(mp.cosh(e / s2))
    # check closed form of G = -int_0^eta (1 - phi0)
    Gq = -mp.quad(lambda s: 1 - p0(s), [0, 3.7])
    IW = mp.quad(lambda e: dp0(e)**2, [-mp.inf, 0, mp.inf])
    Ig = mp.quad(lambda e: gp(p0(e)) * dp0(e), [-mp.inf, 0, mp.inf])
    K = -mp.quad(lambda e: gp(p0(e)) * dp0(e) * G(e), [-mp.inf, 0, mp.inf])
    print("S8: G(3.7) closed", mp.nstr(G(3.7), 12), "quad", mp.nstr(Gq, 12),
          "; I_W =", mp.nstr(IW, 12), "(sqrt2/6 =", mp.nstr(s2 / 6, 12), ")",
          "; int g' phi0' =", mp.nstr(Ig, 12), "; K =", mp.nstr(K, 12))


def check_s9():
    # Solvability condition solved for u_i and a_k = F - K compared with a1*a2 of the claims.
    import sympy as sp
    import mpmath as mp
    Lam, W, chi, tau, v, D, u0, ub1, Fh, Kh = sp.symbols('Lambda W chi tau v D u0 ub1 F K')
    IW = sp.sqrt(2) / (6 * W)  # int phi0_r^2 dr (dimensional)
    # solvability: -tau v IW - W^2 chi IW + Lam*(-(u0+ub1) + (1+u0)(v/D)*int g' phi0' G dr) = 0,
    # int g' phi0' G dr = -W*K  (G dimensional = W*G(eta), d eta absorbed)
    solv = -tau * v * IW - W**2 * chi * IW + Lam * (-(u0 + ub1) - (1 + u0) * (v / D) * W * Kh)
    ui = sp.Symbol('u_i')
    sub = {ub1: ui - u0 - (1 + u0) * (v / D) * W * Fh}
    ui_sol = sp.solve(solv.subs(sub), ui)[0]
    target = -sp.sqrt(2) / (6 * Lam) * (W * chi + tau * v / W) + (1 + u0) * (v / D) * W * (Fh - Kh)
    ok = sp.simplify(ui_sol - target) == 0
    # numbers
    mp.mp.dps = 30
    s2 = mp.sqrt(2)
    p0 = lambda e: (1 - mp.tanh(e / s2)) / 2
    dp0 = lambda e: -s2 * p0(e) * (1 - p0(e))
    gp = lambda q: 30 * q**2 * (1 - q)**2
    G = lambda e: -e / 2 - (s2 / 2) * mp.log(mp.cosh(e / s2))
    K = -mp.quad(lambda e: gp(p0(e)) * dp0(e) * G(e), [-mp.inf, 0, mp.inf])
    F = s2 / 2 * mp.log(2)
    ak = F - K
    a1 = 5 * s2 / 8
    a2 = mp.mpf('0.6267')
    print("S9: u_i formula:", ok, "; a_k = F - K =", mp.nstr(ak, 10),
          "; a1*a2 (claims, a2=0.6267) =", mp.nstr(a1 * a2, 10),
          "; implied a2 = a_k/a1 =", mp.nstr(ak / a1, 8),
          "; my a1 = (sqrt2/6)(15/4) =", mp.nstr(s2 / 6 * mp.mpf(15) / 4, 10), "vs 5sqrt2/8 =", mp.nstr(a1, 10))


def check_s10():
    # Back-substitution to rho_v: rho_v,i = rho_vs - Drho u_i with Lam = lam_c Drho/rho_vs
    import sympy as sp
    lam, W, chi, tau, v, D, ak, rhoi, rhovs, rvi = sp.symbols('lambda_c W chi tau v D a_k rho_i rho_vs rho_vi', positive=True)
    Drho = rhoi - rhovs
    Lam = lam * Drho / rhovs
    u0 = (rhovs - rvi) / Drho   # leading-order interface value of u (1 + u0 = (rho_i - rho_vi)/Drho)
    ui = -sp.sqrt(2) / (6 * Lam) * (W * chi + tau * v / W) + (1 + u0) * (v / D) * W * ak
    rho_vi = rhovs - Drho * ui
    target = rhovs + sp.sqrt(2) * rhovs / (6 * lam) * (W * chi + tau * v / W) - (rhoi - rvi) * ak * W * v / D
    print("S10: rho_v,i - target =", sp.simplify(rho_vi - target))


def check_s11():
    # Match curvature term to S038: rho_vs d0 chi
    import sympy as sp
    lam, W, d0, rhovs, chi = sp.symbols('lambda_c W d_0 rho_vs chi', positive=True)
    sol = sp.solve(sp.Eq(sp.sqrt(2) * rhovs / (6 * lam) * W * chi, rhovs * d0 * chi), lam)
    print("S11: lambda_c =", sol, "; equals 4/15 * a1 W/d0 with a1 = 5 sqrt2/8:",
          sp.simplify(sol[0] - sp.Rational(4, 15) * 5 * sp.sqrt(2) / 8 * W / d0) == 0)


def check_s12():
    # Match kinetic term to S038: rho_i beta_sub v, with lam_c from S11 and rho_v,i -> rho_vs in the bracket
    import sympy as sp
    W, d0, rhovs, rhoi, v, tau, ak, D, beta = sp.symbols('W d_0 rho_vs rho_i v tau a_k D beta_sub', positive=True)
    lam = sp.sqrt(2) * W / (6 * d0)
    kin = sp.sqrt(2) * rhovs / (6 * lam) * tau * v / W - (rhoi - rhovs) * ak * W * v / D
    sol = sp.solve(sp.Eq(kin, rhoi * beta * v), tau)[0]
    target = W**2 / (rhovs * d0) * (rhoi * beta + ak * (rhoi - rhovs) * W / D)
    print("S12: tau_phi =", sol, "; equals target:", sp.simplify(sol - target) == 0)


def check_s13():
    # Gap of the T-only tau: error in rho_v,i equals (rho_v,i - rho_vs) a_k W v / D; relative to rho_i beta v
    import sympy as sp
    W, d0, rhovs, rhoi, v, ak, D, beta, rvi = sp.symbols('W d_0 rho_vs rho_i v a_k D beta_sub rho_vi', positive=True)
    lam = sp.sqrt(2) * W / (6 * d0)
    tau = W**2 / (rhovs * d0) * (rhoi * beta + ak * (rhoi - rhovs) * W / D)
    kin_exact = sp.sqrt(2) * rhovs / (6 * lam) * tau * v / W - (rhoi - rvi) * ak * W * v / D
    err = sp.simplify(kin_exact - rhoi * beta * v)
    print("S13: kinetic term - rho_i beta v =", sp.factor(err))
    # bound: |rho_vi - rho_vs| = rho_vs |U_i|; relative error = (rho_vs/rho_i) |U_i| a_k W/(beta D)
    rel = lambda rvs, ri, U, akv, Wv, ellk: rvs / ri * U * akv * Wv / ellk
    print("     worst case (T=273.15 K, alpha_c=1, |U_i|=1, W=1e-6 m, ell_k=1.54e-7 m): rel err =",
          "%.2e" % rel(4.848e-3, 919.0, 1.0, 0.5539, 1e-6, 1.538e-7))


def check_s14():
    # Excess integrals: water-density excess (stretching, H) and tangential diffusivity excess (surface diffusion, Q)
    import sympy as sp
    e = sp.symbols('eta', real=True)
    p0 = ((1 - sp.tanh(e / sp.sqrt(2))) / 2).rewrite(sp.exp)
    Hp = sp.integrate(p0 - 0, (e, 0, sp.oo))            # h(phi0) - h(gas) on the gas side
    Hm = sp.integrate(1 - p0, (e, -sp.oo, 0))           # h(ice) - h(phi0) on the ice side
    Qp = sp.integrate((1 - p0) - 1, (e, 0, sp.oo))      # q(phi0) - q(gas)
    Qm = sp.integrate((1 - p0) - 0, (e, -sp.oo, 0))     # q(phi0) - q(ice)
    print("S14: H+ =", float(Hp), "H- =", float(Hm), "H+ - H- =", float(sp.simplify(Hp - Hm)),
          "; Q+ =", float(Qp), "Q- =", float(Qm), "Q+ + Q- (net excess) =", float(sp.simplify(Qp + Qm)))


def check_s15():
    # Symmetric weight: int g'(phi0) phi0' eta deta = 0, so a linear variation across the interface does not shift U.
    import mpmath as mp
    mp.mp.dps = 30
    s2 = mp.sqrt(2)
    p0 = lambda e: (1 - mp.tanh(e / s2)) / 2
    dp0 = lambda e: -s2 * p0(e) * (1 - p0(e))
    gp = lambda q: 30 * q**2 * (1 - q)**2
    m1 = mp.quad(lambda e: gp(p0(e)) * dp0(e) * e, [-mp.inf, 0, mp.inf])
    m2 = mp.quad(lambda e: gp(p0(e)) * dp0(e) * e**2, [-mp.inf, 0, mp.inf])
    print("S15: int g' phi0' eta =", mp.nstr(m1, 5), "; int g' phi0' eta^2 =", mp.nstr(m2, 8),
          "(second moment nonzero: O(W^2) error)")


def check_s16():
    # Numbers over the brief's ranges, with S038 laws (Murphy-Koop Eq. 7, Massman), W = 0.7 um illustrative.
    import math
    mw, kB, rhoi, gam = 2.9915e-26, 1.380649e-23, 919.0, 0.109
    b0, b1, b2, b3 = 9.550426, -5723.265, 3.53068, -0.00728332
    ak = 0.5539003
    W = 0.7e-6
    out = []
    for T in (193.15, 273.15):
        pice = math.exp(b0 + b1 / T + b2 * math.log(T) + b3 * T)
        rvs = mw * pice / (kB * T)
        Dv = 2.178e-5 * (T / 273.15)**1.81
        d0 = gam * mw / (rhoi * kB * T)
        lam = math.sqrt(2) * W / (6 * d0)
        for ac in (1e-4, 1.0):
            beta = math.sqrt(2 * math.pi * mw / (kB * T)) / ac
            tau = W**2 / (rvs * d0) * (rhoi * beta + ak * (rhoi - rvs) * W / Dv)
            corr = ak * (rhoi - rvs) * W / Dv / (rhoi * beta)
            out.append("T=%.2f a=%g: lam_c=%.1f tau=%.3e s corr/HK=%.3e" % (T, ac, lam, tau, corr))
    print("S16: " + " ; ".join(out))


def check_s17():
    # Units of every term of R1, R2, R3 with pint
    import pint
    ureg = pint.UnitRegistry()
    Q = ureg.Quantity
    W = Q(7e-7, 'm'); T = Q(200, 'K'); mw = Q(2.9915e-26, 'kg'); kB = Q(1.380649e-23, 'J/K')
    rhoi = Q(919, 'kg/m^3'); gam = Q(0.109, 'J/m^2'); rvs = Q(6e-7, 'kg/m^3'); Dv = Q(1.2e-5, 'm^2/s')
    ac = Q(0.01, ''); ak = Q(0.5539, '')
    d0 = gam * mw / (rhoi * kB * T)
    lam = 2**0.5 * W * rhoi * kB * T / (6 * gam * mw)
    beta = (6.283185307179586 * mw / (kB * T))**0.5 / ac
    tau = W**2 * rhoi * kB * T / (rvs * gam * mw) * (rhoi * beta + ak * (rhoi - rvs) * W / Dv)
    t1 = W**2 * rhoi * kB * T / (rvs * gam * mw) * rhoi * beta
    t2 = W**2 * rhoi * kB * T / (rvs * gam * mw) * ak * (rhoi - rvs) * W / Dv
    print("S17: d0 ->", d0.to_base_units().units, "; lam_c ->", lam.to_base_units().units,
          "; tau terms ->", t1.to_base_units().units, ",", t2.to_base_units().units,
          "; beta ->", beta.to_base_units().units)


def check_result():
    # Parse the result string and compare with a symbolic build of R1..R4
    import sympy as sp
    x, y, z, t = sp.symbols('x y z t')
    names = dict(x=x, y=y, z=z, t=t)
    for n in ['lam_c', 'tau_phi', 'rho_vs', 'D_v', 'T']:
        names[n] = sp.Function(n)
    for n in ['W', 'rho_i', 'k_B', 'gamma_iv', 'm_w', 'alpha_c', 'a_at', 'a_k']:
        names[n] = sp.Symbol(n)
    s = open('scratch/result_expr.txt').read().strip()
    R = sp.sympify(s, locals=names)
    T = names['T'](x, y, z, t)
    W, rhoi, kB, gam, mw, ac, aat, ak = [names[n] for n in ['W', 'rho_i', 'k_B', 'gamma_iv', 'm_w', 'alpha_c', 'a_at', 'a_k']]
    rvs = names['rho_vs'](T); Dv = names['D_v'](T)
    d0 = gam * mw / (rhoi * kB * T)
    beta = sp.sqrt(2 * sp.pi * mw / (kB * T)) / ac
    R1 = names['lam_c'](T) - sp.sqrt(2) * W / (6 * d0)
    R2 = names['tau_phi'](T) - W**2 / (rvs * d0) * (rhoi * beta + ak * (rhoi - rvs) * W / Dv)
    R3 = aat - 1 / sp.sqrt(2)
    R4 = ak - sp.Rational(5539003, 10000000)
    diffs = [sp.N(sp.simplify(R[i] - Ri), 6) for i, Ri in enumerate([R1, R2, R3, R4])]
    # numeric evaluation of R2 difference (pi is written as a float in the string)
    import random
    vals = {W: 7e-7, rhoi: 919, kB: 1.380649e-23, gam: 0.109, mw: 2.9915e-26, ac: 0.01, ak: 0.5539003}
    f = sp.lambdify([sp.Symbol('Tv'), sp.Symbol('rv'), sp.Symbol('Dv'), sp.Symbol('tp')],
                    (R[1] - R2).subs(vals).subs({rvs: sp.Symbol('rv'), Dv: sp.Symbol('Dv'),
                                                 names['tau_phi'](T): sp.Symbol('tp')}).subs(T, sp.Symbol('Tv')))
    rel = f(200.0, 6e-7, 1.2e-5, 0.0) / float(R2.subs(vals).subs({rvs: 6e-7, Dv: 1.2e-5, names['tau_phi'](T): 0}).subs(T, 200.0))
    print("RESULT: len", len(R), "; R1,R3,R4 diffs:", diffs[0], diffs[2], diffs[3], "; R2 relative diff at T=200:", "%.1e" % rel)


if __name__ == '__main__':
    for fn in [check_s1, check_s2, check_s3, check_s4, check_s5, check_s6, check_s7, check_s8, check_s9,
               check_s10, check_s11, check_s12, check_s13, check_s14, check_s15, check_s16, check_s17]:
        try:
            fn()
        except Exception as ex:
            print(fn.__name__, "FAILED:", repr(ex))
    import os
    if os.path.exists('scratch/result_expr.txt'):
        try:
            check_result()
        except Exception as ex:
            print("check_result FAILED:", repr(ex))
