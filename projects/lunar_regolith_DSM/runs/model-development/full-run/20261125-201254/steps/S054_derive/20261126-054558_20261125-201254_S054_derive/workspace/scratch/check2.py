"""S054 step checks, part 2: mesh budget and DOF counts, bounds at the 27 sample points,
initial-ice mass error. Uses scratch/claims.py for rho_vs, gamma_T, d0, D_v."""
import math
import sys
from scipy import integrate, optimize, special

sys.path.insert(0, "scratch")
import claims as C

# named parameters (sources in the answer)
R_min, ell_T, ell_c, b_min, ell_p = 2.5e-6, 25e-6, 7e-6, 5e-6, 10e-6
kappa_gmax = 1 / R_min
DT_p = 1.0 * ell_p / 90e-6
eps_chi, eps_q, eps_c, eps_kg, s_cap = 0.04, 0.05, 0.1, 0.05, 0.5
eps_th = eps_s = math.radians(2.0)
eps_leak = 0.01
J_k = math.log(C.k_i / C.k_a) / math.sqrt(2)
G_g, m_ra, C_Y, c_ang, a_ft = 3.361208, 3.7532, 0.5848, 0.2235172, 0.4901291
A_st, b_st = 0.5054, 0.6801
N_f, N_u, N_p, n_proc = 5, 800000, 100000, 8
L_x, L_y = 90e-6, 48e-6
TS, AS, THS = [193.15, 233.15, 273.15], [1e-4, 1e-3, 1.0], [20.0, 90.0, 160.0]


def U_i(T, a, dref=C.D_REF):
    lk = C.beta_sub(T, a) * C.D_v(T, dref)
    return C.gamma_T(T) * DT_p / 2 * lk / (lk + ell_p)


def Bm(m):
    return math.sqrt(math.pi) * special.gamma(m / 2) / special.gamma((m + 1) / 2)


def x_leak(m):
    f = lambda x: (x / m) * 2 ** (m - 1) * math.exp(-x / 2) / Bm(m) - eps_leak
    return optimize.brentq(f, 2 * m, 200)


def b_th(ls, dg):
    f = lambda b: b / 2 - ls * math.acosh(math.exp(b / (2 * ls)) / 2) - dg
    return optimize.brentq(f, 2 * ls * math.log(2) * 1.0000001, 60 * ls)


def mesh(Lx, Ly, nx, ny):
    tot = N_f * (nx + 2) * (ny + 2)
    own = min(N_f * math.ceil((nx + 2) / px) * math.ceil((ny + 2) / (n_proc // px)) for px in (1, 2, 4, 8))
    return tot, own


def budget_mesh(Lx, Ly):
    best = None
    r = Lx / Ly
    for ny in range(10, 2000):
        for nx in (math.floor(r * ny), math.ceil(r * ny)):
            tot, own = mesh(Lx, Ly, nx, ny)
            if tot <= N_u and own <= N_p:
                h = max(Lx / nx, Ly / ny)
                if best is None or h < best[0]:
                    best = (h, nx, ny, tot, own)
    return best


def check_s13():
    h, nx, ny, tot, own = budget_mesh(L_x, L_y)
    # unrounded total-only rule for comparison
    hb = optimize.brentq(lambda hh: N_f * (L_x / hh + 2) * (L_y / hh + 2) - N_u, 1e-8, 1e-6)
    # largest demonstration at alpha_c >= 1e-3: coarsest h allowed by the coupling bound
    hc = min(6 * s_cap * C.d0(T) / (math.sqrt(2) * U_i(T, a)) for T in TS for a in (1e-3, 1.0))
    side = 0
    n = int(math.sqrt(N_u / N_f)) - 2
    while True:
        tot2, own2 = mesh(0, 0, n + 1, n + 1)
        if tot2 > N_u or own2 > N_p:
            break
        n += 1
    while mesh(0, 0, n, n)[1] > N_p:
        n -= 1
    tot3, own3 = mesh(0, 0, n, n)
    print(f"S13: 90x48 um: n = {nx} x {ny}, h = {h*1e6:.5f} um, total {tot}, max owned {own} "
          f"(total-only rule h = {hb*1e6:.5f} um) ; largest demo at alpha_c>=1e-3: h_couple = {hc*1e6:.4f} um, "
          f"square {n} x {n} elements = {n*hc*1e6:.1f} um side, total {tot3}, max owned {own3}")
    return h


def bounds(h, T, a, th, dref=C.D_REF):
    W = xi = h
    ls = math.sqrt(2 * (h / 2) / kappa_gmax)
    m = ls / xi
    s, c = math.sin(math.radians(th)), abs(math.cos(math.radians(th)))
    return {
        "R_min >=": W / math.sqrt(eps_chi),
        "U_imax <=": 6 * s_cap * C.d0(T) / (math.sqrt(2) * W),
        "U_i(T,a)": U_i(T, a, dref),
        "ell_T >= (heat W)": 2 * J_k * (1 - C.k_a / C.k_i) * W / eps_q,
        "ell_T >= (GT W)": 2 * G_g * W / eps_q,
        "ell_T >= (heat xi)": 2 * m_ra * xi / eps_q,
        "b_min >= (leak)": x_leak(m) * xi,
        "ell_c >= (foot)": (xi * c + a_ft * W) / (eps_c * s),
        "ell_c >= (angle)": (C_Y * xi + 2 * c_ang * c**2 * s * W**2 / xi) / (eps_th * s),
        "R_g >= (kappa)": xi / eps_kg,
        "ell_s/xi_g": m,
        "b_min >= (thin)": b_th(ls, h / 2),
        "ell_s >= (staircase 0/1)": h * (A_st / eps_s) ** (1 / b_st),
        "eps_v <=": 1 - C.d0(T) / R_min,
        "tau_S041": W**2 / (C.rho_vs(T) * C.d0(T)) * (C.rho_i * C.beta_sub(T, a) + 0.5539003 * (C.rho_i - C.rho_vs(T)) * W / C.D_v(T, dref)),
    }


def check_s12(h):
    vals = {}
    allok = True
    for T in TS:
        for a in AS:
            for th in THS:
                for dref in (C.D_REF, 0.5 * C.D_REF, 2 * C.D_REF):
                    b = bounds(h, T, a, th, dref)
                    for k, v in b.items():
                        if not (math.isfinite(v) and v > 0):
                            allok = False
                        if dref == C.D_REF:
                            vals.setdefault(k, []).append(v)
    print(f"S12: 27 points x 3 D_ref values: every entry finite and > 0: {allok}")
    for k, v in vals.items():
        print(f"   {k}: min {min(v):.4g}, max {max(v):.4g}")
    # pass/fail against the declared feature sizes
    worst = {k: (max(v) if ">=" in k else min(v)) for k, v in vals.items()}
    print(f"   coupling: max U_i {max(vals['U_i(T,a)']):.4g} vs min U_imax {min(vals['U_imax <=']):.4g}; "
          f"ell_T 25 um vs {max(worst['ell_T >= (heat W)'], worst['ell_T >= (GT W)'], worst['ell_T >= (heat xi)'])*1e6:.2f} um; "
          f"ell_c 7 um vs foot {worst['ell_c >= (foot)']*1e6:.2f}, angle {worst['ell_c >= (angle)']*1e6:.2f} um; "
          f"b_min 5 um vs {max(worst['b_min >= (leak)'], worst['b_min >= (thin)'])*1e6:.2f} um; "
          f"R_min 2.5 um vs {max(worst['R_min >='], worst['R_g >= (kappa)'])*1e6:.2f} um; "
          f"ell_s {math.sqrt(h*R_min)*1e6:.3f} um vs staircase (0/1 mask) {worst['ell_s >= (staircase 0/1)']*1e6:.2f} um")


def check_s14(h):
    xi, dw = h, 1e-6
    # flat wall, ice filling the pore side: (H - w)^+ on d > 0
    f = lambda d: (1 - dw) * 0.5 * math.exp(-d / xi)
    val, _ = integrate.quad(f, 0, 60 * xi)
    print(f"S14: lost ice per unit contact area = {val*1e6:.5f} um ; (1-delta_w) xi_g/2 = {(1-dw)*xi/2*1e6:.5f} um ; "
          f"relative to a 5 um ice layer: {val/5e-6:.3%}")


if __name__ == "__main__":
    h = check_s13()
    check_s12(h)
    check_s14(h)
