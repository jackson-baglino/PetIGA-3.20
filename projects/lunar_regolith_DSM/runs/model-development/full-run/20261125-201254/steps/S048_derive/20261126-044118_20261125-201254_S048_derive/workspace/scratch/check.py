"""Checks for S048: bounds, value rules and mesh rules of W, xi_g (and h, delta_w).
Self-contained and fast. Run: python scratch/check.py"""
import json, glob, math
import numpy as np
import sympy as sp
_trap = getattr(np, 'trapezoid', None) or getattr(np, 'trapz')
np.trapz = _trap

# ---------------- constants (parameters.json) ----------------
m_w, k_B, rho_i, gam = 2.9915e-26, 1.380649e-23, 919.0, 0.109
k_i, k_a, k_r = 2.29, 0.02, 1.7
a_k = 0.5539003                      # S041 R4
J_k = math.log(k_i / k_a) / math.sqrt(2)   # S042 R3
G_g = 3.361208                       # S042 R6
m_ra = 3.7532                        # S043: -k_a M_ra / xi_g
TS = [193.15, 233.15, 273.15]
AS = [1e-3, 1.0]
THS = [20.0, 90.0, 160.0]
um = 1e-6

def d0(T):
    return gam * m_w / (rho_i * k_B * T)

def beta(T, a):
    return math.sqrt(2 * math.pi * m_w / (k_B * T)) / a

# ---- anchors of rho_vs and D_v backed out of S041 S16 printed values (W = 0.7 um) ----
W41 = 0.7e-6
S41 = {193.15: dict(corr=3.970e-4, tau1=2.297e4, tau4=4.623e7),
       273.15: dict(corr=2.522e-4, tau1=2.455, tau4=6.972e3)}

def backout(T):
    c = S41[T]
    rvs = 0.0
    for _ in range(5):
        D = a_k * (1 - rvs / rho_i) * W41 / (beta(T, 1e-4) * c['corr'])
        corr1 = a_k * (1 - rvs / rho_i) * W41 / (D * beta(T, 1.0))
        rvs = W41**2 * rho_i * beta(T, 1.0) * (1 + corr1) / (d0(T) * c['tau1'])
    return rvs, D

ANCH = {T: backout(T) for T in S41}
B_cc = (math.log(ANCH[273.15][0]) - math.log(ANCH[193.15][0])) / (1/273.15 - 1/193.15)
n_D = math.log(ANCH[273.15][1] / ANCH[193.15][1]) / math.log(273.15 / 193.15)

def rho_vs(T):
    return ANCH[193.15][0] * math.exp(B_cc * (1/T - 1/193.15))

def D_v(T):
    return ANCH[193.15][1] * (T / 193.15) ** n_D

def gamma_T(T):          # d ln rho_vs / dT from the log-linear fit
    return -B_cc / T**2

def tau_phi(T, a, W):
    return W**2 / (rho_vs(T) * d0(T)) * (rho_i * beta(T, a) + a_k * (rho_i - rho_vs(T)) * W / D_v(T))

# ---------------- claims ----------------
def claims_ok(ids):
    found = {}
    for f in glob.glob('inputs/*_claims.json'):
        for c in json.load(open(f)).get('claims', []):
            if c.get('id') in ids:
                found[c['id']] = bool(c.get('quote_check', {}).get('ok'))
    return {i: found.get(i, 'MISSING') for i in ids}

# ---------------- value rule at the 4.10 sample ----------------
Lx, Ly, Nf, Nu, p_deg = 90 * um, 48 * um, 5, 8 * 100000, 2

def h_budget():
    x = sp.symbols('x', positive=True)
    sol = sp.nsolve(Nf * (Lx * x + p_deg) * (Ly * x + p_deg) - Nu, x, 6e6)
    return 1 / float(sol)

H410 = h_budget()
C_XI = 5 / (-2 * math.log(0.03))   # 0.7129: 5 spacings across the 0.015-0.985 width of psi
W410 = H410                        # value rule: W = c_W h with c_W = 1
XI410 = C_XI * H410                # value rule: xi_g = c_xi h

# =====================================================================
def check_s1():
    for T in S41:
        rvs, D = ANCH[T]
        t4 = tau_phi(T, 1e-4, W41)
        print(f"S1: T={T}: rho_vs={rvs:.4e} kg/m3, D_v={D:.4e} m2/s; re-predicted tau(alpha=1e-4)={t4:.4e} s (S041 printed {S41[T]['tau4']:.4e})")
    print(f"S1: log-linear B = {B_cc:.1f} K, D exponent n = {n_D:.4f}; at 233.15 K: rho_vs={rho_vs(233.15):.4e}, D_v={D_v(233.15):.4e}")
    # interpolation-error proxy: compare with Clausius-Clapeyron curvature (T term) over the range
    print(f"S1: gamma_T = dln(rho_vs)/dT = {gamma_T(193.15):.4f}, {gamma_T(233.15):.4f}, {gamma_T(273.15):.4f} 1/K")

def check_s2():
    # 0.015-0.985 widths of the phi and psi profiles
    s = math.log(1/0.015 - 1) / math.sqrt(2)
    wphi = 2 * s
    wpsi = -2 * math.log(2 * 0.015)
    print(f"S2: phi width (0.015-0.985) = {wphi:.4f} W ; psi width = {wpsi:.4f} xi_g")
    print(f"S2: c_W = 5.92/{wphi:.4f}*... W >= {5.92/wphi:.4f} h for 5.92 spacings ; c_xi = 5/{wpsi:.4f} = {5/wpsi:.4f}")
    ids = ['yu_chen_thornton_2012-c063', 'yu_chen_thornton_2012-c139', 'yu_chen_thornton_2012-c119',
           'yu_chen_thornton_2012-c120', 'yu_chen_thornton_2012-c121', 'yang_2023_b568-c046', 'li_2009-c048']
    print("S2: quote_check ok:", claims_ok(ids))

def check_s3():
    # coupling bound W <= 6 eps d0/(sqrt2 U) ; curvature W <= sqrt(eps_chi) R
    eps_lam, eps_chi, Rmin = 0.05, 0.04, 2.5 * um
    print(f"S3: curvature bound sqrt(eps_chi) R_min = {math.sqrt(eps_chi)*Rmin/um:.3f} um")
    for T in TS:
        Umax = 6 * eps_lam * d0(T) / (math.sqrt(2) * W410)
        lam = math.sqrt(2) * W410 / (6 * d0(T))
        print(f"S3: T={T}: lam_c(W={W410/um:.4f}um)={lam:.2f}; U_i,max(eps=0.05)={Umax:.3e}; W bound at U_i=1e-3: {6*eps_lam*d0(T)/(math.sqrt(2)*1e-3)/um:.4f} um")
    # kinetic error of T-only tau (S041 S13) at W410, |U_i|=1
    for T in TS:
        for a in AS:
            lk = beta(T, a) * D_v(T)
            print(f"S3: T={T} a={a}: ell_k={lk:.3e} m ; dbeta/beta(|U_i|=1) = {rho_vs(T)/rho_i*a_k*W410/lk:.2e}")

def check_s4():
    # two interfaces bounding a gas layer: ice-held temperatures; S042 jump and GT offset
    Wt, G, lT, dT = sp.symbols('W G ell_T DeltaT', positive=True)
    Jk, Gg = sp.Rational(3352092604, 10**9), sp.Rational(3361208, 10**6)
    # surface A: n=+x, dTn_g = G ; surface B: n=-x, dTn_g = -G ; ice gradients ~ 0
    jumpA = Wt * Jk * (0 - G)
    jumpB = Wt * Jk * (0 + G)
    TgA = 0
    TgB = G * lT
    TiA = TgA - jumpA
    TiB = TgB - jumpB
    TGT_A = TgA + Wt * Gg * G
    TGT_B = TgB + Wt * Gg * (-G)
    print("S4: T_i,B - T_i,A =", sp.factor(TiB - TiA), "; T_GT,B - T_GT,A =", sp.factor(TGT_B - TGT_A))
    print("S4: (T_GT - T_i) at A per W*G:", sp.nsimplify(sp.simplify((TGT_A - TiA) / (Wt * G))), " = G_g - J_k =", float(Gg - Jk))
    # held in ice: imposed DeltaT = T_i,B - T_i,A ; driving T_GT diff relative error
    Gsol = sp.solve(sp.Eq(TiB - TiA, dT), G)[0]
    rel = sp.simplify((TGT_B - TGT_A).subs(G, Gsol) / dT - 1)
    print("S4: ice-held: relative error of T_GT difference =", sp.simplify(rel), "->", float(rel.subs({Wt: 1, lT: 1/0.05})), "at W/ell_T=0.05")
    # held in gas (worst case): imposed DeltaT = T_g,B - T_g,A
    Gs2 = sp.solve(sp.Eq(TgB - TgA, dT), G)[0]
    rel2 = sp.simplify((TGT_B - TGT_A).subs(G, Gs2) / dT - 1)
    print("S4: gas-held: relative error =", rel2, " i.e. -2 G_g W/ell_T")
    dq = 2 * J_k * (1 - k_a / k_i)
    print(f"S4: heat-flux coefficient per gas layer 2 J_k (1 - k_a/k_i) = {dq:.4f} ; 2 G_g = {2*G_g:.4f}")
    print(f"S4: at W={W410/um:.4f} um, ell_T=10 um: delta_q={dq*W410/(10*um):.4f}, delta_GT(worst)={2*G_g*W410/(10*um):.4f}; ell_T for 5%: {dq*W410/0.05/um:.2f}, {2*G_g*W410/0.05/um:.2f} um")

def check_s5():
    x = sp.symbols('x', positive=True)
    for eps in [0.01, 1e-3]:
        xs = float(sp.nsolve(x / sp.pi * sp.exp(-x / 2) - eps, x, 12))
        print(f"S5: x_leak(eps={eps}) = {xs:.4f} ; check (x/pi)e^(-x/2) = {xs/math.pi*math.exp(-xs/2):.3e}")
    xs = float(sp.nsolve(x / sp.pi * sp.exp(-x / 2) - 0.01, x, 12))
    print(f"S5: xi_g <= b_min/x_leak: b_min=5um -> {5/xs:.4f} um ; heat 2*m_ra = {2*m_ra:.4f}: ell_T=10um, xi={XI410/um:.4f}: dq={2*m_ra*XI410/(10*um):.4f}; ell_T for 5%: {2*m_ra*XI410/0.05/um:.2f} um")
    print(f"S5: leak at value rule b=5um: {(5*um/XI410)/math.pi*math.exp(-(5*um/XI410)/2):.2e}")

def check_s6():
    for th in THS:
        c, s = math.cos(math.radians(th)), math.sin(math.radians(th))
        foot = (XI410 * abs(c) + 0.4901291 * W410) / s
        print(f"S6: theta={th}: foot bound = {foot/um:.4f} um ; ell_c for eps_c=0.1: {foot/0.1/um:.2f} um ; foot at W=0.7,xi=0.5: {(0.5*abs(c)+0.4901291*0.7)/s:.4f} um")

def check_s7():
    y = sp.symbols('y', real=True)
    lg = sp.log(sp.Rational(1, 2) * sp.exp(y))        # grain side, xi = 1
    lp = sp.log(1 - sp.Rational(1, 2) * sp.exp(-y))   # pore side
    d2g = sp.simplify(sp.diff(lg, y, 2))
    d2p = sp.simplify(sp.diff(lp, y, 2))
    print("S7: (ln psi)'' grain side =", d2g, "; pore side =", d2p, "(<0 for y>0)")
    print("S7: slopes at 0:", sp.diff(lg, y).subs(y, 0), sp.simplify(sp.diff(lp, y).subs(y, 0)))
    # kernel average quadrature
    s = np.linspace(-14, 14, 1401)
    Ph = 1 / (1 + np.exp(np.sqrt(2) * s))
    K = (np.sqrt(2) * Ph * (1 - Ph))**2
    K /= np.trapz(K, s)
    yy = np.linspace(-40, 40, 4001)
    def lnpsi(z):
        return np.where(z < 0, z - np.log(2), np.log1p(-0.5 * np.exp(-np.abs(z))))
    out = []
    for a in [0.05, 0.1, 0.2, 0.5, 1.0, 1.4, 2.0, 3.0]:
        lt = np.trapz(K[None, :] * lnpsi(yy[:, None] + a * s[None, :]), s, axis=1)
        # int(psi - H) = 0 exactly (S043 S2), so ell_ex = int(psi_tilde - psi): smooth integrand
        lex = np.trapz(np.exp(lt) - np.exp(lnpsi(yy)), yy)
        out.append((a, lex, -0.2235172 * a * a))
    print("S7: a, ell_ex/xi (kernel), -0.2235 a^2, ratio:", ", ".join(f"{a}: {l:.4e} {q:.4e} {l/q:.3f}" for a, l, q in out))
    print("S7: all |kernel| <= asymptotic:", all(abs(l) <= abs(q) * (1 + 1e-3) for a, l, q in out), "; all <= 0:", all(l <= 0 for a, l, q in out))

def check_s8():
    xi0 = -2 * math.log(0.03)
    kY = 0.02 / (16.74 / 69.8)
    CY = kY * xi0
    print(f"S8: Yu c126: |dcos| = 2*0.01 at xi0/L = {16.74/69.8:.4f} -> k_Y = {kY:.4f}; C_Y = k_Y * {xi0:.4f} = {CY:.4f}")
    print("S8: quote_check ok:", claims_ok(['yu_chen_thornton_2012-c126', 'yu_chen_thornton_2012-c122', 'yu_chen_thornton_2012-c118',
                                           'yu_chen_thornton_2012-c071', 'yu_chen_thornton_2012-c034', 'yu_chen_thornton_2012-c062']))
    lc, eps = 5 * um, math.radians(2)
    for th in THS:
        c, sn = math.cos(math.radians(th)), math.sin(math.radians(th))
        mine = 0.2235172 * c * c * W410**2 * (1 / lc) / (XI410 * sn)
        yu = CY * XI410 / (lc * sn)
        lo = 0.2235172 * c * c * W410**2 * (1 / lc) / (eps * sn)
        hi = eps * sn * lc / CY
        print(f"S8: theta={th}: dtheta mine={math.degrees(mine):.3f} deg, Yu-trend={math.degrees(yu):.3f} deg ; window xi_g in [{lo/um:.4f}, {hi/um:.4f}] um (eps=2 deg, ell_c=5um)")
    # discriminating test: ratios when doubling xi_g or W
    print("S8: doubling xi_g: mine x0.5, Yu x2 ; doubling W: mine x4, Yu x1 ; theta=90: mine 0")

def check_s9():
    for T in TS:
        for a in AS:
            for th in [90.0, 160.0]:
                c = math.cos(math.radians(th))
                be = beta(T, a) + a_k * (1 - rho_vs(T) / rho_i) * W410 / D_v(T)
                tc = rho_i * be * XI410**2 / (rho_vs(T) * d0(T) * (1 + c))
                print(f"S9: T={T} a={a} th={th}: t_c={tc:.3e} s ({tc/86400:.3g} d)")
    be = beta(193.15, 1.0) + a_k * W41 / D_v(193.15)
    print(f"S9: reproduce S047 (193K, a=1, 160, xi=0.5um, W=0.7um): t_c={rho_i*be*(0.5*um)**2/(rho_vs(193.15)*d0(193.15)*(1+math.cos(math.radians(160)))):.3e} s (S047: 1.94e5)")

def check_s10():
    y, xi, k, eta = sp.symbols('y xi k eta', positive=True)
    q = sp.sqrt(1 + xi**2 * k**2) / xi
    G = sp.exp(-q * y) / (2 * xi**2 * q)      # y > 0 branch, even in y
    res = sp.simplify((1 + xi**2 * k**2) * G - xi**2 * sp.diff(G, y, 2))
    jump = sp.simplify(-xi**2 * (2 * sp.diff(G, y).subs(y, 0)))   # -xi^2 [G'] must equal 1
    shift = sp.simplify(eta * G.subs(y, 0) / (1 / (2 * xi)))
    print("S10: Helmholtz mode residual =", res, "; delta strength =", jump, "; contour shift =", shift)
    for r in [1.0, 2.0, 4.0]:
        ss = np.linspace(1e-3, 1, 2000)
        sl = 2 * ss / np.sqrt(1 + (2 * np.pi * ss * r)**2)
        print(f"S10: xi/h={r}: max slope error {sl.max():.4f} rad ({math.degrees(sl.max()):.2f} deg); h/(pi xi)={1/(math.pi*r):.4f}; S043 amplitude factor 1/(1+(pi xi/h)^2)={1/(1+(math.pi*r)**2):.4f} vs 1/sqrt(...)={1/math.sqrt(1+(math.pi*r)**2):.4f}")

def check_s11():
    for T in TS:
        for a in [1e-4, 1e-3, 1.0]:
            print(f"S11: T={T} a={a}: tau_phi(W={W410/um:.4f}um)={tau_phi(T, a, W410):.3e} s, lam_c={math.sqrt(2)*W410/(6*d0(T)):.2f}")
    print("S11: quote_check ok:", claims_ok(['yu_chen_thornton_2012-c033', 'yu_chen_thornton_2012-c140', 'yu_chen_thornton_2012-c104']))

def check_s12():
    nx, ny = Lx / H410 + p_deg, Ly / H410 + p_deg
    print(f"S12: h_budget = {H410/um:.5f} um ; nodes {nx:.1f} x {ny:.1f} = {nx*ny:.0f} ; unknowns {Nf*nx*ny:.0f} (limit {Nu})")
    print(f"S12: W = h, xi_g = c_xi h = {XI410/um:.4f} um -> phi width {5.9174*W410/H410:.2f} spacings, psi width {7.0131*XI410/H410:.2f} spacings")

def check_s13():
    lT, b, lc, Rmin = 10 * um, 5 * um, 5 * um, 2.5 * um
    rows = []
    rows.append(("R1 curvature W - 0.2 R_min [um]", (W410 - 0.2 * Rmin) / um))
    rows.append(("R3 heat W [rel err at ell_T=10um]", 2 * J_k * (1 - k_a / k_i) * W410 / lT))
    rows.append(("R4 GT-offset worst [rel err]", 2 * G_g * W410 / lT))
    rows.append(("R6 heat xi [rel err]", 2 * m_ra * XI410 / lT))
    rows.append(("R7 leak xi - b/11.87 [um]", (XI410 - b / 11.8687) / um))
    rows.append(("xi_eq/(c_xi h) at 20 deg, chi_c ell_c = 1", 0.618 * math.cos(math.radians(20)) * W410 / XI410))
    rows.append(("equal-error xi coefficient sqrt(0.2235/C_Y)", math.sqrt(0.2235172 / 0.5848)))
    for name, v in rows:
        print(f"S13: {name}: {v:.4f}")
    rows = []
    for th in THS:
        c, sn = math.cos(math.radians(th)), math.sin(math.radians(th))
        foot = (XI410 * abs(c) + 0.4901291 * W410) / sn
        print(f"S13: theta={th}: foot={foot/um:.4f} um (ell_c at eps_c=0.1: {foot/0.1/um:.2f} um); a=W|cos|/xi={W410*abs(c)/XI410:.3f}")
    for name, v in rows:
        print(f"S13: {name}: {v:.4f}")
    for T in TS:
        for a in AS:
            lk = beta(T, a) * D_v(T)
            lp = 10 * um
            dT = 1.0 * lp / Lx
            Ud = gamma_T(T) * dT / 2
            Ui = Ud * lk / (lk + lp)
            lam = math.sqrt(2) * W410 / (6 * d0(T))
            print(f"S13: T={T} a={a}: ell_k={lk/um:.3g} um, U_drive={Ud:.2e}, U_i~{Ui:.2e}, lam_c U_i={lam*Ui:.3f}")

def check_s14():
    for T in TS:
        dGT = gamma_T(T) * 2 * G_g * W410 * 1.0 / (100 * um)
        print(f"S14: T={T}: d0/xi_g = {d0(T)/XI410:.3e} ; d0 chi(R=5um) = {d0(T)/(5*um):.3e} ; (W chi)^2 at R=5um = {(W410/(5*um))**2:.2e} ; rho_vs offset from GT temp (1K/100um, gas-held) = {dGT:.2e}")
    print(f"S14: ice in grain per wall area <= xi/2 = {XI410/2/um:.4f} um ; foot gas volume 1/2 xi^2 |cot| (20 deg) = {0.5*(XI410/um)**2/math.tan(math.radians(20)):.4f} um^2")
    print(f"S14: K_pin <= 2.1 delta_w = {2.1e-6:.1e} (delta_w=1e-6)")

NAMES = ['W', 'xi_g', 'h_m', 'eps_chi', 'R_min', 'eps_lam', 'gamma_iv', 'm_w', 'rho_i', 'k_B', 'T_hi', 'U_imax',
         'eps_q', 'ell_T', 'J_k', 'k_a', 'k_i', 'G_g', 'c_W', 'm_ra', 'b_min', 'x_leak', 'eps_c', 'ell_c',
         'sin_theta', 'cos_theta', 'eps_th', 'chi_c', 'C_Y', 'c_xi', 'h_vox', 'eps_s', 'delta_w', 'delta_max',
         'N_f', 'L_x', 'L_y', 'N_u']

def load_result():
    txt = open('scratch/result_expr.txt').read().strip()
    return sp.Tuple(*sp.sympify(txt, locals={n: sp.Symbol(n) for n in NAMES}))

def check_s15():
    import pint
    u = pint.UnitRegistry()
    one = u.dimensionless
    q = dict(W=1e-7 * u.m, xi_g=1e-7 * u.m, h_m=1e-7 * u.m, eps_chi=0.04 * one, R_min=2e-6 * u.m, eps_lam=0.05 * one,
             gamma_iv=0.109 * u.J / u.m**2, m_w=2.99e-26 * u.kg, rho_i=919 * u.kg / u.m**3, k_B=1.38e-23 * u.J / u.K,
             T_hi=273.15 * u.K, U_imax=1e-3 * one, eps_q=0.05 * one, ell_T=1e-5 * u.m, J_k=3.35 * one,
             k_a=0.02 * u.W / u.m / u.K, k_i=2.29 * u.W / u.m / u.K, G_g=3.36 * one, c_W=1.0 * one, m_ra=3.75 * one,
             b_min=5e-6 * u.m, x_leak=11.87 * one, eps_c=0.1 * one, ell_c=5e-6 * u.m, sin_theta=0.34 * one,
             cos_theta=0.94 * one, eps_th=0.035 * one, chi_c=2e5 / u.m, C_Y=0.585 * one, c_xi=0.713 * one,
             h_vox=1e-7 * u.m, eps_s=0.035 * one, delta_w=1e-6 * one, delta_max=1e-5 * one, N_f=5 * one,
             L_x=9e-5 * u.m, L_y=4.8e-5 * u.m, N_u=8e5 * one)
    res = load_result()
    out = []
    for i, e in enumerate(res):
        terms = sp.Add.make_args(sp.expand(e)) if False else sp.Add.make_args(e)
        units = set()
        for t in terms:
            f = sp.lambdify([sp.Symbol(n) for n in NAMES], t, modules=[{'sqrt': lambda x: x**0.5}])
            val = f(*[q[n] for n in NAMES])
            val = val if hasattr(val, 'to_base_units') else val * one
            units.add(str(val.to_base_units().units))
        out.append(f"R{i+1}[{len(terms)} terms]:{'/'.join(sorted(units))}")
    print("S15:", " ; ".join(out))

def check_result():
    reserved = ['Lambda', 'lambda', 'beta', 'gamma', 'zeta', 'pi', 'E', 'I', 'N', 'S', 'O', 'Q']
    expr = load_result()
    names = sorted({str(s) for s in expr.free_symbols})
    print("RESULT: undeclared:", [n for n in names if n not in NAMES])
    print("RESULT: len", len(expr), "; names", names, "; reserved used", [r for r in reserved if r in names])
    vals = dict(W=W410, xi_g=XI410, h_m=H410, eps_chi=0.04, R_min=2.5 * um, eps_lam=0.05, gamma_iv=gam, m_w=m_w, rho_i=rho_i, k_B=k_B,
                T_hi=273.15, U_imax=1e-3, eps_q=0.05, ell_T=25 * um, J_k=J_k, k_a=k_a, k_i=k_i, G_g=G_g, c_W=1.0, m_ra=m_ra,
                b_min=5 * um, x_leak=11.8687, eps_c=0.1, ell_c=7 * um, sin_theta=math.sin(math.radians(20)),
                cos_theta=math.cos(math.radians(20)), eps_th=math.radians(2), chi_c=1 / (7 * um), C_Y=0.5848, c_xi=C_XI,
                h_vox=H410, eps_s=math.radians(2), delta_w=1e-6, delta_max=1e-5, N_f=5, L_x=Lx, L_y=Ly, N_u=Nu)
    ev = [float(e.subs({sp.Symbol(k): v for k, v in vals.items()})) for e in expr]
    print("RESULT: values at the value rule (ell_T=25um, ell_c=7um, U_imax=1e-3, theta=20, mask staircase h_vox=h):",
          ", ".join(f"{v:.3g}" for v in ev))

if __name__ == '__main__':
    for f in [check_s1, check_s2, check_s3, check_s4, check_s5, check_s6, check_s7, check_s8, check_s9,
              check_s10, check_s11, check_s12, check_s13, check_s14, check_s15]:
        f()
    try:
        check_result()
    except FileNotFoundError:
        print('RESULT: scratch/result_expr.txt not written yet')
