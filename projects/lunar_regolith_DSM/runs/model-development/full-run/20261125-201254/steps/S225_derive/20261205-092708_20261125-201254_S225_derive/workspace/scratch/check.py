"""Checks for S225: the relaxation term w_b tau_phi (phi_t + G_lim) at the cap's free surface."""
import numpy as np
import sympy as sp

# S202 parameter values
rho_i = 919.0; m_w = 2.9915e-26; k_B = 1.380649e-23; gamma_iv = 0.109
W = 1.5e-7; eps_v = 1e-3; delta_a = 1e-5
D_wa0 = 2.178e-5; T_wa0 = 273.15; n_wa = 1.81; a_k = 0.5539003
q2, q4, q6, q8 = 1.9582, -7.5986, 24.7965, -34.8477
s_cap, delta_s = 0.5, 0.005
kp = [-5865.0, 22.24, 0.01375, -3.403e-05, 2.697e-08, 0.6918]


def P_vs(T):
    return np.exp(kp[0] / T + kp[1] + kp[2] * T + kp[3] * T**2 + kp[4] * T**3 + kp[5] * np.log(T))


def rho_vs(T):
    return m_w * P_vs(T) / (k_B * T)


def d0(T):
    return gamma_iv * m_w / (rho_i * k_B * T)


def D_v(T):
    return D_wa0 * (T / T_wa0) ** n_wa


def beta(T, ac):
    return np.sqrt(2 * np.pi * m_w / (k_B * T)) / ac


def G_lim(rho_v, rho_s, phi_t, eps_rho=1e-4):
    rho_fl = eps_rho * rho_s
    return max(0.0, eps_v * rho_s / max(rho_v, rho_fl) - 1) * max(phi_t, 0.0)


def Q(s):
    return 1 + q2 * s**2 + q4 * s**4 + q6 * s**6 + q8 * s**8


def s_bar(x):
    m = lambda v: max(v, 0.0)
    return x - (m(x - s_cap + delta_s)**2 - m(x - s_cap - delta_s)**2
                - m(-x - s_cap + delta_s)**2 + m(-x - s_cap - delta_s)**2) / (4 * delta_s)


def check_s1():
    # sign and zero set of G_lim over a broad random sample
    rng = np.random.default_rng(1)
    gmin = np.inf; nz_hi = 0
    for _ in range(200000):
        T = rng.uniform(193.15, 273.15); rs = rho_vs(T)
        rv = rs * 10 ** rng.uniform(-6, 0.5); pt = rng.normal() * 10 ** rng.uniform(-8, 0)
        g = G_lim(rv, rs, pt)
        gmin = min(gmin, g)
        if g != 0 and (rv >= eps_v * rs or pt <= 0):
            nz_hi += 1
    # the measured state
    T = 196.0; rs = rho_vs(T); U = -1.65e-4
    g_meas = [G_lim(rs * (1 + U), rs, pt) for pt in (-1e-3, 0.0, 1e-3)]
    print("min G_lim over 2e5 random states:", gmin,
          "; nonzero G_lim with rho_v >= eps_v rho_vs or phi_t <= 0:", nz_hi,
          "; first factor at U_s=-1.65e-4:", eps_v / (1 + U) - 1,
          "; G_lim at measured state for phi_t = -1e-3, 0, 1e-3:", g_meas)


def check_s2():
    # S224 S7 requirement versus the admissible sign of R_lim = w_b tau_phi G_lim
    d0m = 1.31e-9; lam = np.sqrt(2) * W / (6 * d0m)
    U = -1.65e-4; d0chi = 2.03e-4
    need = lam * (U - d0chi)
    print("lambda_c = %.2f ; required slope-weighted R_lim = %.3e ; admissible: R_lim >= 0 -> contradiction: %s"
          % (lam, need, need < 0))


def check_s3():
    # steady water equation d/dx(M dr/dx) = 0 with random positive conductance:
    # closed, held at one vapor density, periodic -> uniform solution
    rng = np.random.default_rng(2)
    N = 400
    M = 10 ** rng.uniform(-5, 0, N + 1)  # face conductances, floor 1e-5
    def lap(per):
        A = np.zeros((N, N))
        for i in range(N):
            for j, f in ((i - 1, i), (i + 1, i + 1)):
                if 0 <= j < N:
                    A[i, i] -= M[f]; A[i, j] += M[f]
                elif per:
                    A[i, i] -= M[f]; A[i, j % N] += M[f]
        return A
    out = []
    # closed: null space
    A = lap(False); w, v = np.linalg.eigh(-A)
    nv = v[:, 0]; out.append("closed: null dim %d spread %.1e" % (np.sum(np.abs(w) < 1e-9 * w.max()), np.ptp(nv) / abs(nv.mean())))
    M0 = M[N]; M[N] = M[0]  # periodic: the wrap face is one face
    A = lap(True); w, v = np.linalg.eigh(-A); M[N] = M0
    nv = v[:, 0]; out.append("periodic: null dim %d spread %.1e" % (np.sum(np.abs(w) < 1e-9 * w.max()), np.ptp(nv) / abs(nv.mean())))
    # held at rho_b on both ends (Dirichlet ghost at both ends, face conductances M[0], M[N])
    rb = 0.7
    A = lap(False); b = np.zeros(N)
    A[0, 0] -= M[0]; b[0] -= M[0] * rb
    A[-1, -1] -= M[N]; b[-1] -= M[N] * rb
    r = np.linalg.solve(A, b)
    out.append("held at rho_b: max|rho - rho_b| %.1e" % np.max(np.abs(r - rb)))
    # mixed: held at one end, closed at the other
    A = lap(False); b = np.zeros(N); A[0, 0] -= M[0]; b[0] -= M[0] * rb
    r = np.linalg.solve(A, b)
    out.append("held+closed: max|rho - rho_b| %.1e" % np.max(np.abs(r - rb)))
    # symbolic identity of the energy argument
    x = sp.symbols('x'); u = sp.Function('u')(x); Mx = sp.Function('M')(x)
    expr = u * sp.diff(Mx * sp.diff(u, x), x) - (sp.diff(u * Mx * sp.diff(u, x), x) - Mx * sp.diff(u, x)**2)
    out.append("u (M u')' - [(u M u')' - M u'^2] = %s" % sp.simplify(expr))
    print(" ; ".join(out))


def check_s4():
    # travelling profile phi = phi0(n + s(t)), phi_t = v_n phi0'; integral of tau phi_t phi_n
    n, Ws, v, tau = sp.symbols('n W v_n tau', positive=True)
    phi0 = (1 + sp.tanh(n / (sp.sqrt(2) * Ws))) / 2
    p = sp.diff(phi0, n)
    I = sp.integrate(sp.simplify(p**2).rewrite(sp.exp), (n, -sp.oo, sp.oo))
    I = sp.simplify(I)
    sigma = sp.sqrt(2) * Ws / 6
    print("int phi0'^2 dn =", I, "; W^2 int phi0'^2 - sigma_m =", sp.simplify(Ws**2 * I - sigma),
          "; I_tau(G_lim=0) =", sp.simplify(tau * v * I), "= tau v_n sigma_m / W^2:",
          sp.simplify(tau * v * I - tau * v * sigma / Ws**2) == 0)


def check_s5():
    # Gibbs-Thomson form: divide the solvability balance by sigma_m/d0
    U, chi, d, Ws, ca, dA, tau, v, Il, cg = sp.symbols('U_s chi d_0 W cos_theta delta_a tau_phi v_n I_lim c_g')
    sig = sp.sqrt(2) * Ws / 6; lam = sp.sqrt(2) * Ws / (6 * d)
    balance = lam * cg / 30 * U - (sig * chi - sp.sqrt(2) / 6 * dA * ca + tau * v * sig / Ws**2 + Il)
    R = cg / 30 * U - d * chi + d * dA * ca / Ws - d * tau * v / Ws**2 - d * Il / sig
    print("balance*(d0/sigma_m) - R_GT =", sp.simplify(balance * d / sig - R))
    # tau_S041 d0/W^2 identity
    ri, b, ae, rs, Dv = sp.symbols('rho_i beta_sub a_e rho_vs D_v', positive=True)
    tauS = Ws**2 * (ri * b + ae * (ri - rs) * Ws / Dv) / (rs * d)
    print("tau_S041 d0/W^2 - (rho_i beta + a_e (rho_i - rho_vs) W/D_v)/rho_vs =",
          sp.simplify(tauS * d / Ws**2 - (ri * b + ae * (ri - rs) * Ws / Dv) / rs))


def check_s6():
    xs = np.linspace(-3, 3, 600001)
    sb = np.array([s_bar(x) for x in xs[::50]])
    Qv = Q(sb)
    d0m = 1.31e-9; lam = np.sqrt(2) * W / (6 * d0m)
    x_meas = lam * -1.65e-4
    print("s_bar range [%.4f, %.4f] ; Q_s range [%.4f, %.4f] ; tau_phi/tau_S041 in [%.4f, %.4f] ; measured x_s = %.3e, Q_s - 1 = %.2e"
          % (sb.min(), sb.max(), Qv.min(), Qv.max(), 1 / Qv.max(), 1 / Qv.min(), x_meas, Q(s_bar(x_meas)) - 1))


def check_s7():
    out = []
    for TC in (-80.0, -40.0, 0.0):
        T = TC + 273.15
        for ac in (1e-3, 1.0):
            rs = rho_vs(T); a_e = a_k - np.pi * delta_a / 4
            kin = (rho_i * beta(T, ac) + a_e * (rho_i - rs) * W / D_v(T)) / rs
            vn = -3.68e-4 / kin
            out.append("T=%g C a=%g: v_n=%.2e m/s, 1 um in %.1e s" % (TC, ac, vn, 1e-6 / abs(vn)))
    print(" ; ".join(out))


def check_s10():
    # unknown count and S221 leak bound at the coarsest declared mesh
    nel = (600, 320); p = 2
    ctrl = (nel[0] + p) * (nel[1] + p)
    print("controls per field %d ; 4 fields: %d unknowns (cap 800000) ; per process on 8: %d" % (ctrl, 4 * ctrl, 4 * ctrl // 8))
    r_max, L_c = 1e-3, 1e-4
    for h in (1.5e-7, 1.8595e-7):
        n = int(np.floor(5e-6 / h + 1e-9)); lg = n * h
        bound = r_max * (lg - 2 * h) / L_c
        print("h=%.4e n=%d bound %.3e eps_c - bound = %.2e" % (h, n, bound, 1e-5 - bound))


def check_units():
    import pint
    u = pint.UnitRegistry()
    tau = 100 * u.s; phit = 1e-3 / u.s; G = 1e-4 / u.s
    d = 1e-9 * u.m; chi = 1e5 / u.m; Wq = 1.5e-7 * u.m; v = 1e-9 * u.m / u.s; sig = 3.5e-8 * u.m
    Il = (tau * G) * (1 / Wq) * Wq  # I_lim = int R_lim d_n phi dn
    terms = [(tau * (phit + G)).to_base_units(), (d * chi).to_base_units(), (d * 1e-5 / Wq).to_base_units(),
             (d * tau * v / Wq**2).to_base_units(), (d * Il / sig).to_base_units()]
    ri = 919 * u.kg / u.m**3; b = 7.7e-3 * u.s / u.m; rs = 1e-4 * u.kg / u.m**3; Dv = 1.2e-5 * u.m**2 / u.s
    kin = ((ri * b + 0.55 * ri * Wq / Dv) / rs * v).to_base_units()
    print("R_lim, d0 chi, d0 delta_a/W, d0 tau v_n/W^2, d0 I_lim/sigma_m:", [str(t.units) for t in terms],
          "; kinetic offset:", str(kin.units))


if __name__ == "__main__":
    for f in (check_s1, check_s2, check_s3, check_s4, check_s5, check_s6, check_s7, check_s10, check_units):
        print(f.__name__ + ":"); f()
