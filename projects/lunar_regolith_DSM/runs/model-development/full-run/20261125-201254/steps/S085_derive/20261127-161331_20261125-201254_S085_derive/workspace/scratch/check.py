"""Checks for S085: mesh budget h_b for 4 fields and the values that follow from it."""
import math
import sympy as sp
from scipy.optimize import brentq
from scipy.special import gamma as Gam

# ---- data (parameters.json, S048/S049/S071/S078) ----
L_x, L_y = 90e-6, 48e-6
N_u = 8 * 100000
p_deg = 2
c_W, c_xi = 1.0, 5 / 7.0131
gamma_iv, m_w, rho_i, k_B = 0.109, 2.9915e-26, 919.0, 1.380649e-23
k_a, k_i = 0.02, 2.29
J_k, G_g, m_ra = 3.352092604, 3.361208, 3.7532
eps_chi, eps_q, eps_c, eps_th, eps_kg, eps_leak = 0.04, 0.05, 0.1, 2 * math.pi / 180, 0.05, 0.01
eps_s = 2 * math.pi / 180
C_Y, A_st, b_st = 0.5848, 0.5054, 0.6801
kappa_gmax = 1 / 2.5e-6
chi_c = 2e5
s_cap = 0.5
T_lo, T_hi = 193.15, 273.15
h_old = 0.16518e-6
kp = [-5865.0, 22.24, 0.01375, -3.403e-05, 2.697e-08, 0.6918]
D_wa0, T_wa0, n_wa = 2.178e-05, 273.15, 1.81
delta_a = 1e-5
ell_p = 10e-6


def P_vs(T):
    return math.exp(kp[0] / T + kp[1] + kp[2] * T + kp[3] * T**2 + kp[4] * T**3 + kp[5] * math.log(T))


def rho_vs(T):
    return m_w * P_vs(T) / (k_B * T)


def gamma_T(T):  # d ln rho_vs / dT
    return -kp[0] / T**2 + kp[2] + 2 * kp[3] * T + 3 * kp[4] * T**2 + (kp[5] - 1) / T


def D_v(T):
    return D_wa0 * (T / T_wa0) ** n_wa


def d0(T):
    return gamma_iv * m_w / (rho_i * k_B * T)


def beta(T, a):
    return math.sqrt(2 * math.pi * m_w / (k_B * T)) / a


def budget(Nf, h):
    return Nf * (L_x / h + p_deg) * (L_y / h + p_deg)


def solve_hb(Nf):
    u = sp.symbols('u', positive=True)
    sol = sp.solve(sp.Eq(Nf * (L_x * u + 2) * (L_y * u + 2), N_u), u)
    return 1 / float(sol[0])


h_b = solve_hb(4)
W = c_W * h_b
xi_g = c_xi * h_b
delta_g = h_b / 2
ell_s = math.sqrt(2 * delta_g / kappa_gmax)
m_sh = ell_s / xi_g


def x_leak(m):
    Bm = math.sqrt(math.pi) * Gam(m / 2) / Gam((m + 1) / 2)
    f = lambda x: (x / m) * 2 ** (m - 1) * math.exp(-x / 2) / Bm - eps_leak
    return brentq(f, 5.0, 80.0)


def b_th(ls, dg):
    f = lambda b: b / 2 - ls * math.acosh(math.exp(b / (2 * ls)) / 2) - dg
    return brentq(f, 2 * ls * math.log(2) * 1.0000001, 50 * ls)


def check_s1():
    h5 = solve_hb(5)
    h4 = solve_hb(4)
    u = sp.symbols('u', positive=True)
    Nf, Lx, Ly, Nu = sp.symbols('N_f L_x L_y N_u', positive=True)
    quad = sp.expand(Nf * (Lx * u + 2) * (Ly * u + 2) - Nu)
    print(f"S1: quadratic in u=1/h: {quad} ; h_b(5 fields) = {h5*1e6:.5f} um (S048 0.16518) ; "
          f"h_b(4 fields) = {h4*1e6:.5f} um ; budget at h_b: {budget(4, h4):.1f} ; ratio h4/h5 = {h4/h5:.4f} (sqrt(4/5) = {math.sqrt(0.8):.4f})")


def check_s2():
    # largest k with uniform square elements: n_x = 15k, n_y = 8k (L_x/L_y = 15/8)
    best = None
    for k in range(1, 100):
        nx, ny = 15 * k, 8 * k
        n = 4 * (nx + 2) * (ny + 2)
        if n <= N_u:
            best = (k, nx, ny, n)
    k, nx, ny, n = best
    print(f"S2: continuous h_b: n_x = {L_x/h_b:.2f}, n_y = {L_y/h_b:.2f}, unknowns {budget(4,h_b):.0f}, margin 0 ; "
          f"square-element mesh k={k}: n_x={nx}, n_y={ny}, h = {L_x/nx*1e6:.4f} um, unknowns {n}, margin {N_u-n} ({(N_u-n)/N_u*100:.2f}%) ; "
          f"k={k+1}: unknowns {4*(15*(k+1)+2)*(8*(k+1)+2)}")
    # non-square option: integer n_x, n_y as close as possible to h_b
    nx2, ny2 = math.floor(L_x / h_b), math.floor(L_y / h_b)
    n2 = 4 * (nx2 + 2) * (ny2 + 2)
    print(f"    floor(L/h_b): n_x={nx2}, n_y={ny2}, h_x={L_x/nx2*1e6:.5f}, h_y={L_y/ny2*1e6:.5f} um, unknowns {n2}, margin {N_u-n2}")


def check_s3():
    print(f"S3: W = c_W h_b = {W*1e6:.5f} um ; xi_g = c_xi h_b = {xi_g*1e6:.5f} um ; c_xi = {c_xi:.4f}")


def check_s4():
    print(f"S4: delta_g = h_b/2 = {delta_g*1e6:.5f} um ; ell_s = sqrt(2 delta_g/kappa_gmax) = sqrt(h_b R_g) = {ell_s*1e6:.4f} um ; "
          f"check S049 at old h: {math.sqrt(h_old*2.5e-6)*1e6:.4f} um (S049 0.6426) ; m = ell_s/xi_g = {m_sh:.4f}")


def check_s5():
    s = sp.symbols('s', real=True)
    Phi = 1 / (1 + sp.exp(sp.sqrt(2) * s))
    s1 = float(sp.nsolve(Phi - 0.985, s, -2)); s2 = float(sp.nsolve(Phi - 0.015, s, 2))
    wphi = s2 - s1
    wexp = 2 * math.log(1 / (2 * 0.015))
    print(f"S5: phi width {wphi:.4f} W ; psi (and psi_s) width {wexp:.4f} length ; per-length ratios: W/h = {W/h_b:.4f}, xi_g/h = {xi_g/h_b:.4f}, ell_s/h = {ell_s/h_b:.4f} ; "
          f"spacings across 0.015-0.985: phi {wphi*W/h_b:.3f}, psi {wexp*xi_g/h_b:.3f}, psi_s {wexp*ell_s/h_b:.2f} (S049: {wexp*3.890:.2f})")


def check_s6():
    Rmin = W / math.sqrt(eps_chi)
    U_max = 6 * s_cap * d0(T_hi) / (math.sqrt(2) * W)
    U_noQ = 6 * 0.1730 * d0(T_hi) / (math.sqrt(2) * W)
    lT3 = 2 * J_k * (1 - k_a / k_i) * W / eps_q
    lT4 = 2 * G_g * W / eps_q
    print(f"S6: R1 R_min >= {Rmin*1e6:.4f} um ; R2 U_imax <= {U_max:.5f} (s_cap) [{U_noQ:.5f} without Q] ; "
          f"R3 ell_T >= {lT3*1e6:.3f} um ; R4 ell_T >= {lT4*1e6:.3f} um ; at ell_T = 10 um: heat {lT3/10e-6*eps_q:.4f}, GT {lT4/10e-6*eps_q:.4f}")


def check_s7():
    lT6 = 2 * m_ra * xi_g / eps_q
    xl_old = x_leak(5.457)
    xl = x_leak(m_sh)
    th = math.radians(20)
    lc8 = (xi_g * abs(math.cos(th)) + 0.4901291 * W) / (eps_c * math.sin(th))
    lo9 = 0.2235172 * math.cos(th) ** 2 * W**2 * chi_c / (eps_th * math.sin(th))
    lc10 = C_Y * xi_g / (eps_th * math.sin(th))
    Rg12 = xi_g / eps_kg
    print(f"S7: R6 ell_T >= {lT6*1e6:.3f} um ; x_leak(m=5.457) = {xl_old:.4f} (S049 17.486) ; x_leak(m={m_sh:.4f}) = {xl:.4f} ; "
          f"R7 b_min >= {xl*xi_g*1e6:.4f} um ; R8 ell_c >= {lc8*1e6:.4f} um (20 deg) ; R9 lower bound {lo9*1e6:.5f} um vs xi_g {xi_g*1e6:.5f} um (entry {(lo9-xi_g)*1e6:.5f} um) ; "
          f"R10 ell_c >= {lc10*1e6:.4f} um ; R12 1/kappa_gmax >= {Rg12*1e6:.4f} um (have 2.5 um; margin {(1-Rg12/2.5e-6)*100:.1f}%) ; R13 xi_g - ell_s = {(xi_g-ell_s)*1e6:.4f} um")


def check_s8():
    bt_old = b_th(math.sqrt(h_old * 2.5e-6), h_old / 2)
    bt = b_th(ell_s, delta_g)
    th_st = A_st * (h_b / ell_s) ** b_st
    th_old = A_st * (1 / 3.890) ** b_st
    need = h_b * (A_st / eps_s) ** (1 / b_st)
    print(f"S8: b_th(S049) = {bt_old*1e6:.4f} um (S049 1.442) ; R16 b_th = {bt*1e6:.4f} um ; approx ell_s ln(ell_s/delta_g) = {ell_s*math.log(ell_s/delta_g)*1e6:.4f} um ; "
          f"R14 0/1 mask: theta_st = {math.degrees(th_st):.2f} deg (S049 {math.degrees(th_old):.2f}) ; needs ell_s >= {need*1e6:.3f} um = {need/h_b:.1f} h ; entry R14 = {(need-ell_s)*1e6:.3f} um ; "
          f"R15 ell_s - sqrt(2 delta_g/kappa) = {ell_s-math.sqrt(2*delta_g/kappa_gmax):.1e}")


def check_s9():
    ln_t = 1.5 * math.log(1 / delta_a) + 0.34657359
    c_t = math.sqrt(2) * W * ln_t
    lkmax = beta(T_hi, 1e-4) * D_v(T_hi)
    ub = eps_leak * (ell_p - c_t) / (ell_p + 2 * lkmax)
    rleak = delta_a * (ell_p + 2 * lkmax) / (ell_p - c_t)
    lpmin = lambda a: (2 * beta(T_hi, a) * D_v(T_hi) * delta_a + eps_leak * c_t) / (eps_leak - delta_a)
    loss = xi_g / (2 * 5e-6)
    Nreg = (delta_a / W) ** 2
    print(f"S9: ln_t = {ln_t:.4f} ; c_t = {c_t*1e6:.4f} um (S078 4.115) ; ell_kmax = {lkmax*1e3:.4f} mm ; delta_a upper bound {ub:.4e} (S078 1.907e-05) ; "
          f"leak ratio at 1e-5: {rleak:.4e} (S078 5.243e-3) ; thinnest ice <=1%: {lpmin(1e-4)*1e6:.3f} um (a=1e-4), {lpmin(1e-3)*1e6:.3f} um (a=1e-3) (S078 7.198, 4.427) ; "
          f"S071 initial-ice loss for 5 um layer: {loss:.4e} (S071 1.178e-2) ; (delta_a/W)^2 = {Nreg:.4e} m^-2")


def check_s10():
    out = []
    for T in (193.15, 233.15, 273.15):
        for a in (1e-3, 1.0):
            lk = beta(T, a) * D_v(T)
            U = gamma_T(T) * (1.0 * ell_p / 90e-6) / 2 * lk / (lk + ell_p)
            lam = math.sqrt(2) * W / (6 * d0(T))
            out.append(f"T={T} a={a:g}: rho_vs={rho_vs(T):.4e} D_v={D_v(T):.4e} gT={gamma_T(T):.4f} U_i={U:.3e} lam_c={lam:.2f} s={lam*U:.4f}")
    dxi = [d0(T) / xi_g for T in (193.15, 233.15, 273.15)]
    print("S10: " + " ; ".join(out) + f" ; d0/xi_g = {dxi[0]:.3e}, {dxi[1]:.3e}, {dxi[2]:.3e}")


def check_units():
    import pint
    ur = pint.UnitRegistry()
    m = ur.m
    one = ur.dimensionless
    q = dict(W=1e-7 * m, xi_g=1e-7 * m, ell_s=1e-7 * m, h_b=1e-7 * m, delta_g=1e-7 * m, L_x=1e-5 * m, L_y=1e-5 * m,
             kappa_gmax=1e5 / m, R_min=1e-6 * m, ell_T=1e-5 * m, b_min=1e-6 * m, ell_c=1e-6 * m, chi_c=1e5 / m, h_vox=1e-7 * m,
             gamma_iv=0.1 * ur.J / m**2, m_w=1e-26 * ur.kg, rho_i=900 * ur.kg / m**3, k_B=1e-23 * ur.J / ur.K, T_hi=273 * ur.K,
             k_a=0.02 * ur.W / m / ur.K, k_i=2.3 * ur.W / m / ur.K)
    g = lambda k: q[k]
    entries = {
        'budget': [4 * (g('L_x') / g('h_b') + 2) * (g('L_y') / g('h_b') + 2), 800000 * one],
        'W rule': [g('W'), g('h_b')], 'xi rule': [g('xi_g'), g('h_b')], 'delta_g': [g('delta_g'), g('h_b') / 2],
        'ell_s rule': [g('ell_s'), (2 * g('delta_g') / g('kappa_gmax')) ** 0.5],
        'm': [g('ell_s') / g('xi_g'), 1 * one],
        'R2': [g('W'), 6 * g('gamma_iv') * g('m_w') / (g('rho_i') * g('k_B') * g('T_hi'))],
        'R3': [g('W'), g('ell_T') / (1 - g('k_a') / g('k_i'))],
        'R9': [g('W') ** 2 * g('chi_c'), g('xi_g')], 'R12': [g('xi_g'), 1 / g('kappa_gmax')],
    }
    res = []
    for k, (a, b) in entries.items():
        ok = a.to_base_units().units == b.to_base_units().units
        res.append(f"{k}:{'ok' if ok else 'FAIL'}({a.to_base_units().units})")
    print("UNITS: " + " ".join(res))


RESULT = ("(N_f*(L_x/h_b + 2)*(L_y/h_b + 2) - N_u, W - c_W*h_b, xi_g - c_xi*h_b, delta_g - h_b/2, "
          "ell_s - (2*delta_g/kappa_gmax)**(1/2), m_sh - ell_s/xi_g, N_f*(n_x + 2)*(n_y + 2) - N_u, "
          "W - eps_chi**(1/2)*R_min, W - 6*s_cap*gamma_iv*m_w/(2**(1/2)*rho_i*k_B*T_hi*U_imax), "
          "W - eps_q*ell_T/(2*J_k*(1 - k_a/k_i)), W - eps_q*ell_T/(2*G_g), xi_g - eps_q*ell_T/(2*m_ra), "
          "xi_g - b_min/x_leak, xi_g - (eps_c*ell_c*sin_theta - 0.4901291*W)/(cos_theta**2)**(1/2), "
          "0.2235172*cos_theta**2*W**2*chi_c/(eps_th*sin_theta) - xi_g, xi_g - eps_th*sin_theta*ell_c/C_Y, "
          "xi_g - eps_kg/kappa_gmax, xi_g - ell_s, h_vox*(A_st/eps_s)**(1/b_st) - ell_s, b_th(ell_s, delta_g) - b_min)")
DECLARED = set("""N_f L_x L_y h_b N_u W c_W xi_g c_xi delta_g ell_s kappa_gmax m_sh n_x n_y eps_chi R_min s_cap gamma_iv m_w
rho_i k_B T_hi U_imax eps_q ell_T J_k k_a k_i G_g m_ra b_min x_leak eps_c ell_c sin_theta cos_theta chi_c eps_th C_Y
eps_kg h_vox A_st eps_s b_st b_th""".split())


def check_result():
    b_thf = sp.Function('b_th')
    expr = sp.Tuple(*sp.sympify(RESULT, locals={'b_th': b_thf}))
    names = set(str(s) for s in expr.free_symbols) | {'b_th'}
    undeclared = sorted(names - DECLARED)
    th = math.radians(20)
    vals = dict(N_f=4, L_x=L_x, L_y=L_y, h_b=h_b, N_u=N_u, W=W, c_W=c_W, xi_g=xi_g, c_xi=c_xi, delta_g=delta_g, ell_s=ell_s,
                kappa_gmax=kappa_gmax, m_sh=m_sh, n_x=609, n_y=325, eps_chi=eps_chi, R_min=2.5e-6, s_cap=s_cap,
                gamma_iv=gamma_iv, m_w=m_w, rho_i=rho_i, k_B=k_B, T_hi=T_hi, U_imax=0.008, eps_q=eps_q, ell_T=25e-6,
                J_k=J_k, k_a=k_a, k_i=k_i, G_g=G_g, m_ra=m_ra, b_min=5e-6, x_leak=x_leak(m_sh), eps_c=eps_c, ell_c=7e-6,
                sin_theta=math.sin(th), cos_theta=math.cos(th), chi_c=chi_c, eps_th=eps_th, C_Y=C_Y, eps_kg=eps_kg,
                h_vox=0.0, A_st=A_st, eps_s=eps_s, b_st=b_st)
    subs = {sp.Symbol(k): v for k, v in vals.items()}
    out = []
    for e in expr:
        e2 = e.replace(b_thf, lambda a, b: b_th(float(a.subs(subs)), float(b.subs(subs))))
        out.append(float(e2.subs(subs)))
    print(f"RESULT: len {len(expr)} ; undeclared {undeclared} ; values (AA mask h_vox=0, ell_T=25um, ell_c=7um, U_imax=0.008, 20 deg, b_min=5um, R_min=2.5um): "
          + ", ".join(f"{v:.3e}" for v in out)
          + f" ; first 6 entries (value rule) |.| <= 1e-9 rel: {all(abs(v) < 1e-9 * (1 if i else N_u) for i, v in enumerate(out[:6]))} ; bounds 7-20 all <= 0: {all(v <= 0 for v in out[6:])}")


if __name__ == '__main__':
    for f in (check_s1, check_s2, check_s3, check_s4, check_s5, check_s6, check_s7, check_s8, check_s9, check_s10, check_units, check_result):
        f()
