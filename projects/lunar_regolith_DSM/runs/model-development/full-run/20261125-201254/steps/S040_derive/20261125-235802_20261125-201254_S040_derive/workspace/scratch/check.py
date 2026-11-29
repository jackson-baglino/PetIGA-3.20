"""Checks for S040: thin-interface analysis of the S039 ice/vapor phase-field model."""
import sympy as sp
import mpmath as mp

mp.mp.dps = 30

# ---------- common symbols ----------
eta, xi, r = sp.symbols('eta xi r', real=True)
W, tau, lam_c, lamE, rho_i, rho_s, D, a_at, aE = sp.symbols(
    'W tau lambda_c lambda_E rho_i rho_s D a_at a_E', positive=True)
ph = sp.symbols('phi', real=True)
s = sp.symbols('s', real=True)          # phi_E = 2 phi - 1

f = ph**2 * (1 - ph)**2
gp = 30 * ph**2 * (1 - ph)**2          # g'(phi)
fE = -s**2 / 2 + s**4 / 4               # Echebarria double well
gEp = (1 - s**2)**2                     # Echebarria g'(phi_E), Eq. (67)

phi0 = (1 - sp.tanh(eta / sp.sqrt(2))) / 2      # our profile, ice at eta<0
phiE0 = -sp.tanh(eta / sp.sqrt(2))              # Echebarria Eq. (85)


def check_s1():
    # profile solves phi'' = f'(phi) (eta = r/W) and equals (1+phi_E0)/2
    res = sp.simplify(sp.diff(phi0, eta, 2) - sp.diff(f, ph).subs(ph, phi0))
    same = sp.simplify(phi0 - (1 + phiE0) / 2)
    # f = f_E/4 + 1/16 and g'(phi) = (15/8) g_E'(phi_E) under phi = (1+s)/2
    rel_f = sp.expand(f.subs(ph, (1 + s) / 2) - (fE / 4 + sp.Rational(1, 16)))
    rel_g = sp.expand(gp.subs(ph, (1 + s) / 2) - sp.Rational(15, 8) * gEp)
    print('S1: profile residual', res, '; phi0-(1+phiE0)/2 =', same,
          '; f - (f_E/4+1/16) =', rel_f, '; g\' - (15/8) g_E\' =', rel_g)


def check_s2():
    # phase-field equation: 2*[tau phi_t - W^2 phi_xx + f' - lam_c g' U] in s, with U = -(Drho/rho_s) u
    u, U = sp.symbols('u U', real=True)
    Drho = rho_i - rho_s
    # treat phi as a function of x to test the operator identity
    x = sp.symbols('x', real=True)
    sF = sp.Function('s')(x)
    phiF = (1 + sF) / 2
    ours = tau * 0 - W**2 * sp.diff(phiF, x, 2) + sp.diff(f, ph).subs(ph, phiF) \
        - lam_c * gp.subs(ph, phiF) * (-(Drho / rho_s) * u)
    lamE_val = sp.Rational(15, 4) * lam_c * Drho / rho_s
    eche = -W**2 * sp.diff(sF, x, 2) + sp.diff(fE, s).subs(s, sF) + lamE_val * gEp.subs(s, sF) * u
    d = sp.simplify(sp.expand(2 * ours - eche))
    print('S2: 2*(ours) - (Echebarria Eq.68 form, lambda_E=(15/4) lam_c Drho/rho_s) =', d)


def check_s3():
    # 1D isothermal vapor equation of S039 R3 vs Echebarria Eq. (69) with k = 0, U_E = u
    x, t = sp.symbols('x t', real=True)
    phiF = sp.Function('phi')(x, t)
    uF = sp.Function('u')(x, t)
    Drho = rho_i - rho_s
    rho_v = rho_s - Drho * uF                     # u = -rho_s U / Drho
    nrm = sp.sign(sp.diff(phiF, x))               # grad(phi)/|grad(phi)| in 1D
    J = -D * (1 - phiF) * sp.diff(rho_v, x) + a_at * W * (rho_i - rho_v) * sp.diff(phiF, t) * nrm
    R3 = sp.diff(rho_i * phiF + (1 - phiF) * rho_v, t) + sp.diff(J, x)
    k = 0
    hE = 2 * phiF - 1
    qE = 1 - phiF                                # (1 - phi_E)/2
    E69 = ((1 + k) / sp.Integer(2) - (1 - k) * hE / 2) * sp.diff(uF, t) \
        - sp.diff(D * qE * sp.diff(uF, x) + aE * W * (1 + (1 - k) * uF) * sp.diff(hE, t) * nrm, x) \
        - (1 + (1 - k) * uF) * sp.diff(hE, t) / 2
    d = sp.simplify(sp.expand(R3 / Drho + E69.subs(aE, a_at / 2)))
    print('S3: R3/Drho + E69(k=0, a=a_at/2) =', d)


def check_s4():
    # Eq. (117) shape function for h=phi_E, q=(1-phi_E)/2 is constant; p = h - 1; F+=F-, H+=H-, Q+=Q-
    hE = s
    qE = (1 - s) / 2
    a117 = sp.simplify((hE - 1) * (1 - qE) / (sp.sqrt(2) * (s**2 - 1)))
    dphi = sp.diff(phiE0, eta)
    p = sp.simplify(((hE - 1 - 2 * a117 * (-(1 - s**2) / sp.sqrt(2))) / qE))
    dphi_check = sp.simplify(dphi + (1 - phiE0**2) / sp.sqrt(2))
    pe = p.subs(s, phiE0)
    Fp = sp.Integral(pe - p.subs(s, -1), (eta, 0, sp.oo))
    Fm = sp.Integral(pe - p.subs(s, 1), (eta, 0, -sp.oo))
    Hp = sp.Integral(phiE0 - (-1), (eta, 0, sp.oo)); Hm = sp.Integral(phiE0 - 1, (eta, 0, -sp.oo))
    Qp = sp.Integral(qE.subs(s, phiE0) - 1, (eta, 0, sp.oo)); Qm = sp.Integral(qE.subs(s, phiE0) - 0, (eta, 0, -sp.oo))
    cv = lambda b: mp.inf if b == sp.oo else (-mp.inf if b == -sp.oo else mp.mpf(float(b)))
    nv = lambda I: mp.quad(sp.lambdify(eta, I.function, 'mpmath'), [cv(I.limits[0][1]), cv(I.limits[0][2])])
    print('S4: a(phi) from Eq.117 =', a117, '=> a_at = 2a =', sp.nsimplify(2 * a117),
          '; p(phi_E) =', p, '; dphi0/deta + (1-phi0^2)/sqrt2 =', dphi_check)
    print('    F+ =', mp.nstr(nv(Fp), 10), 'F- =', mp.nstr(nv(Fm), 10), '; sqrt2 ln2 =', mp.nstr(mp.sqrt(2) * mp.log(2), 10))
    print('    H+ =', mp.nstr(nv(Hp), 10), 'H- =', mp.nstr(nv(Hm), 10), '; Q+ =', mp.nstr(nv(Qp), 10), 'Q- =', mp.nstr(nv(Qm), 10))


def check_s5():
    dphi = sp.lambdify(eta, sp.diff(phiE0, eta), 'mpmath')
    ph0 = sp.lambdify(eta, phiE0, 'mpmath')
    I = mp.quad(lambda e: dphi(e)**2, [-mp.inf, 0, mp.inf])
    J = -mp.quad(lambda e: dphi(e) * (1 - ph0(e)**2)**2, [-mp.inf, 0, mp.inf])
    pint = lambda e: mp.quad(lambda z: ph0(z) - 1, [0, e])
    # K exactly as printed in Eq. (99); J as the positive integral of g_E' over [-1, 1] (convention of Eq. 89)
    K = mp.quad(lambda e: dphi(e) * (1 - ph0(e)**2)**2 * pint(e), [-30, 0, 30])
    F = mp.quad(lambda e: 1 + ph0(e), [0, mp.inf])
    a1 = I / J
    a2 = (K + J * F) / (2 * I)
    a2_other = (-K + J * F) / (2 * I)
    print('S5: I =', mp.nstr(I, 8), '(2sqrt2/3 =', mp.nstr(2 * mp.sqrt(2) / 3, 8), ') J =', mp.nstr(J, 8),
          '(16/15) K(Eq.99) =', mp.nstr(K, 6), 'F =', mp.nstr(F, 8))
    print('    a1 = I/J =', mp.nstr(a1, 8), '(5sqrt2/8 =', mp.nstr(5 * mp.sqrt(2) / 8, 8), ') ; a2 = (K+JF)/(2I) =',
          mp.nstr(a2, 6), '; a1*a2 =', mp.nstr(a1 * a2, 6), '; (opposite sign of K would give', mp.nstr(a2_other, 6), ')')
    return a1, a2


def check_s9_sim():
    import sim1d
    import numpy as np
    a1 = 5 * np.sqrt(2) / 8
    for lam, Dd, dt, a in [(2.0, 2.0, 0.002, 1 / (2 * np.sqrt(2))), (2.0, 4.0, 0.001, 1 / (2 * np.sqrt(2))),
                           (2.0, 2.0, 0.002, 0.0)]:
        rec = sim1d.run(lam=lam, D=Dd, dt=dt, a=a)
        V, uG, slope = sim1d.measure(rec, Dd)
        print(f'S9-sim: a={a:.4f} lam={lam} D={Dd}: beta_meas={-uG / V:.4f}; pred(a2=0.6267)={a1 / lam - a1 * 0.6267 / Dd:.4f}; '
              f'pred(a2=0.4824)={a1 / lam - a1 * 0.482369 / Dd:.4f}; classic={a1 / lam:.4f}')


def phys(T, alpha):
    mw, kB, rho_i_, gam = 2.9915e-26, 1.380649e-23, 919.0, 0.109
    b0, b1, b2, b3 = 9.550426, -5723.265, 3.53068, -0.00728332
    p_ice = mp.e**(b0 + b1 / T + b2 * mp.log(T) + b3 * T)
    rho_vs = mw * p_ice / (kB * T)
    Dv = 2.178e-5 * (T / 273.15)**1.81
    d0 = gam * mw / (rho_i_ * kB * T)
    beta = mp.sqrt(2 * mp.pi * mw / (kB * T)) / alpha
    sT = -b1 / T**2 + b2 / T + b3
    return rho_vs, Dv, d0, beta, sT


def check_s15():
    a1, a2 = 5 * mp.sqrt(2) / 8, mp.mpf('0.6267')
    Xi = mp.mpf('0.00911542'); JT = mp.mpf('-3.35209')
    rho_i_, L, ki, ka = 919.0, 2.83e6, 2.29, 0.02
    mw, kB = 2.9915e-26, 1.380649e-23
    for W in (0.5e-6, 1e-6):
        for T in (193.15, 273.15):
            for alpha in (1e-4, 1.0):
                rho_vs, Dv, d0, beta, sT = phys(T, alpha)
                t1 = W**2 / (rho_vs * d0) * rho_i_ * beta
                t2 = W**2 / (rho_vs * d0) * a1 * a2 * W * (rho_i_ - rho_vs) / Dv
                t3 = W**2 / (rho_vs * d0) * sT * Xi * W * L * rho_i_ * rho_vs / ki
                lam = mp.sqrt(2) * W / (6 * d0)
                ellk = beta * Dv
                print(f'W={W:.1e} T={T} alpha={alpha:g}: lam_c={mp.nstr(lam, 4)} tau={mp.nstr(t1 + t2 + t3, 4)} s '
                      f'[t2/t1={mp.nstr(t2 / t1, 3)}, t3/t1={mp.nstr(t3 / t1, 3)}]; ell_k={mp.nstr(ellk, 3)} m; '
                      f's_T={mp.nstr(sT, 4)} (CC L m/(kT^2)={mp.nstr(L * mw / (kB * T**2), 4)})')
            # thermal error terms for G_a = 1e4 K/m, R = 10 um
            Ga, R = 1e4, 1e-5
            rho_vs, Dv, d0, beta, sT = phys(T, 1.0)
            EG = sT * W * Xi * Ga * (1 - ka / ki)
            jump = W * JT * Ga
            print(f'   thermal (W={W:.1e}, T={T}, G_a=1e4 K/m, R=10um): E_G={mp.nstr(EG, 3)} vs d0/R={mp.nstr(d0 / R, 3)} '
                  f'vs s_T G R={mp.nstr(sT * Ga * R, 3)}; jump={mp.nstr(jump, 3)} K; jump/T={mp.nstr(jump / T, 3)}; '
                  f'u0 factor rho_vs/rho_i={mp.nstr(rho_vs / rho_i_, 3)}')


def check_s8():
    # matching d0 and beta in u-variables
    d0, beta, uo = sp.symbols('d_0 beta_sub u_0', positive=True)
    a1, a2 = sp.symbols('a_1 a_2', positive=True)
    Drho = rho_i - rho_s
    lamE_sol = sp.solve(sp.Eq(a1 * W / lamE, rho_s * d0 / Drho), lamE)[0]
    lam_c_sol = sp.simplify(sp.Rational(4, 15) * rho_s / Drho * lamE_sol)
    print('S8: lambda_E =', lamE_sol, '; lambda_c =', lam_c_sol, '; with a1=5sqrt2/8 ->',
          sp.nsimplify(lam_c_sol.subs(a1, 5 * sp.sqrt(2) / 8)))
    betaE = a1 * tau / (lamE * W) * (1 - a2 * lamE * W**2 / (tau * D) * (1 + uo))   # Eq. (119), k=0
    tau_sol = sp.solve(sp.Eq(betaE.subs(lamE, lamE_sol), rho_i * beta / Drho), tau)[0]
    target = W**2 / (rho_s * d0) * (rho_i * beta + a1 * a2 * W * Drho * (1 + uo) / D)
    print('S9: tau =', sp.factor(tau_sol), '; minus target:', sp.simplify(tau_sol - target))


def check_s7():
    # sharp GT in u = -rho_s U/Drho, U = rho_v/rho_s - 1
    d0, beta, chi, vn = sp.symbols('d_0 beta_sub chi v_n', real=True)
    Drho = rho_i - rho_s
    rho_v = rho_s * (1 + d0 * chi) + rho_i * beta * vn
    U = rho_v / rho_s - 1
    u = -rho_s * U / Drho
    print('S7: u_Gamma - [-(rho_s/Drho) d0 chi - (rho_i/Drho) beta v_n] =',
          sp.simplify(u - (-(rho_s / Drho) * d0 * chi - (rho_i / Drho) * beta * vn)),
          '; rho_i - rho_v - Drho(1+u) =', sp.simplify(rho_i - rho_v - Drho * (1 + u)))


# ---------- thermal inner problem ----------
ka_v, ki_v = 0.02, 2.29


def thermal_integrals(kfun):
    p0 = lambda e: (1 - mp.tanh(e / mp.sqrt(2))) / 2
    dp0 = lambda e: -1 / (2 * mp.sqrt(2)) / mp.cosh(e / mp.sqrt(2))**2
    w = lambda e: -dp0(e) * 30 * p0(e)**2 * (1 - p0(e))**2
    norm = mp.quad(w, [-mp.inf, 0, mp.inf])
    A = lambda e: ka_v * (1 - p0(e)) / kfun(p0(e))           # T'-G_i = (G_a-G_i) A
    inner = lambda e: mp.quad(A, [-mp.inf, e])
    Xi_i = mp.quad(lambda e: w(e) * inner(e), [-25, 0, 25]) / norm
    JT = mp.quad(A, [-mp.inf, 0]) + mp.quad(lambda e: A(e) - 1, [0, mp.inf])
    return norm, Xi_i, JT


def check_s10():
    G_a, G_i, Lr, ka, ki = sp.symbols('G_a G_i q_L k_a k_i', real=True)
    p = sp.Function('phi0')(r)
    kf = ka * (1 - p) + ki * p
    # k_i G_i = k_a G_a + q_L (Stefan); inner flux k T' = k_a G_a + q_L phi0
    Tp = (ka * G_a + Lr * p) / kf
    ode = sp.simplify(sp.diff(kf * Tp, r) - Lr * sp.diff(p, r))
    Tp_i = Tp.subs(Lr, ki * G_i - ka * G_a)
    form = sp.simplify(Tp_i - G_i - ka * (1 - p) * (G_a - G_i) / kf)
    form2 = sp.simplify(Tp_i - G_a - ki * p * (G_i - G_a) / kf)
    print('S10: d/dr(k T\') - q_L phi0\' =', ode, "; T'-G_i - k_a(1-phi0)(G_a-G_i)/k =", form,
          "; T'-G_a - k_i phi0 (G_i-G_a)/k =", form2)


def check_s11():
    lin = lambda p: ka_v * (1 - p) + ki_v * p
    har = lambda p: 1 / (p / ki_v + (1 - p) / ka_v)
    n1, Xi_lin, JT_lin = thermal_integrals(lin)
    n2, Xi_har, JT_har = thermal_integrals(har)
    print('S11: weight norm =', mp.nstr(n1, 8), '; linear k: Xi_i =', mp.nstr(Xi_lin, 6), 'J_T =', mp.nstr(JT_lin, 6),
          '; harmonic k: Xi_i =', mp.nstr(Xi_har, 6), 'J_T =', mp.nstr(JT_har, 6))
    # GT offset relative to gas-side extrapolation, Xi_i - J_T
    print('     linear k: Xi_i - J_T =', mp.nstr(Xi_lin - JT_lin, 6), '; harmonic k: Xi_i - J_T =', mp.nstr(Xi_har - JT_har, 6))
    return Xi_lin, JT_lin


def check_s12():
    # absorb the latent part of the thermal offset into beta: (rho_i/rho_s) beta_m - s_T W Xi L rho_i / k_i = (rho_i/rho_s) beta_sub
    bm, bs, sT, Xi, L, ki = sp.symbols('beta_m beta_sub s_T Xi_i L_sub k_i', positive=True)
    sol = sp.solve(sp.Eq(rho_i / rho_s * bm - sT * W * Xi * L * rho_i / ki, rho_i / rho_s * bs), bm)[0]
    print('S12: beta_m =', sol)
    # G_a - G_i = G_a (1 - k_a/k_i) - q_L / k_i with k_i G_i = k_a G_a + q_L
    Ga, ka, qL = sp.symbols('G_a k_a q_L', real=True)
    Gi = (ka * Ga + qL) / ki
    print('     G_a - G_i =', sp.expand(Ga - Gi))


def check_units():
    import pint
    ur = pint.UnitRegistry()
    Q = ur.Quantity
    W_ = Q(1e-6, 'm'); rho_s_ = Q(6e-7, 'kg/m^3'); d0_ = Q(1.3e-9, 'm'); rho_i_ = Q(919, 'kg/m^3')
    beta_ = Q(0.0084, 's/m'); D_ = Q(1.2e-5, 'm^2/s'); sT_ = Q(0.16, '1/K'); L_ = Q(2.83e6, 'J/kg')
    ki_ = Q(2.29, 'W/m/K'); kB = Q(1.380649e-23, 'J/K'); mw = Q(2.9915e-26, 'kg'); T_ = Q(200, 'K'); g_iv = Q(0.109, 'J/m^2')
    t1 = (W_**2 / (rho_s_ * d0_) * rho_i_ * beta_).to_base_units()
    t2 = (W_**2 / (rho_s_ * d0_) * W_ * rho_i_ / D_).to_base_units()
    t3 = (W_**2 / (rho_s_ * d0_) * sT_ * W_ * L_ * rho_i_ * rho_s_ / ki_).to_base_units()
    lam = (W_ * rho_i_ * kB * T_ / (g_iv * mw)).to_base_units()
    d0u = (g_iv * mw / (rho_i_ * kB * T_)).to_base_units()
    bu = ((mw / (kB * T_))**0.5).to_base_units()
    print('units: tau terms ->', t1.units, '|', t2.units, '|', t3.units, '; lambda_c ->', lam.units,
          '; d_0 ->', d0u.units, '; beta_sub ->', bu.units)


if __name__ == '__main__':
    check_s1(); check_s2(); check_s3(); check_s4(); check_s5(); check_s7(); check_s8()
    check_s10(); check_s11(); check_s12(); check_units(); check_s15()
    import sys
    if 'sim' in sys.argv or True:
        sys.path.insert(0, 'scratch')
        check_s9_sim()
