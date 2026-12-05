import json, math
import numpy as np
import sympy as sp

# ---------------- parameters (parameters.json and S164 model) ----------------
m_w = 2.9915e-26; k_B = 1.380649e-23; rho_i = 919.0; gamma_iv = 0.109
D_wa0 = 2.178e-5; T_wa0 = 273.15; n_wa = 1.81
kp = [-5865.0, 22.24, 0.01375, -3.403e-05, 2.697e-08, 0.6918]
delta_w = 1e-6; delta_a = 1e-5; a_k = 0.5539003; h_m = 1.5e-7
eps_d = 2.5e-4          # S174
Q_max = 1.266           # S152
U_imax = 0.008
r_lk = 1e-3             # test requirement (task statement)
l_g = 5e-6
a_e = a_k - math.pi * delta_a / 4


def P_vs(T):
    return math.exp(kp[0] / T + kp[1] + kp[2] * T + kp[3] * T**2 + kp[4] * T**3 + kp[5] * math.log(T))


def rho_vs(T):
    return m_w * P_vs(T) / (k_B * T)


def D_v(T):
    return D_wa0 * (T / T_wa0) ** n_wa


def beta(T, al):
    return math.sqrt(2 * math.pi * m_w / (k_B * T)) / al


def d0(T):
    return gamma_iv * m_w / (rho_i * k_B * T)


def tau41(T, al, W):
    return W**2 * (rho_i * beta(T, al) + a_e * (rho_i - rho_vs(T)) * W / D_v(T)) / (rho_vs(T) * d0(T))


def W_max():
    eps_chi = 0.04; R_min = 2.5e-6; eps_q = 0.05; ell_T = 2.5e-5; J_k = 3.352
    k_a = 0.02; k_i = 2.29; G_g = 3.361208; s_cap = 0.5; T_off = 273.15
    return min(math.sqrt(eps_chi) * R_min, eps_q * ell_T / (2 * J_k * (1 - k_a / k_i)),
               eps_q * ell_T / (2 * G_g),
               6 * s_cap * gamma_iv * m_w / (math.sqrt(2) * rho_i * k_B * T_off * U_imax))


# ---------------- S2: grain vapor tensor ----------------
def check_s2():
    rng = np.random.default_rng(0)
    eps_c = 7e-4
    worst = 1e9
    for _ in range(4000):
        S = rng.uniform(0, 1)
        g = rng.normal(size=3) * 10 ** rng.uniform(0, 8)
        if rng.uniform() < 0.2:
            g = np.zeros(3)
        Wd = h_m
        P = np.outer(g, g) / (g @ g + delta_a**2 / Wd**2)
        Kc = (1 - S) * (P + eps_c * (np.eye(3) - P))
        # pore (S107) part per unit D_v along grad rho_v: a_s I + (1-a_s) n n^T |grad phi|^2/N_pr
        a_s = rng.uniform(delta_a, 1)
        gp = rng.normal(size=3) * 10 ** rng.uniform(0, 8)
        Npr = gp @ gp + delta_a**2 / Wd**2
        Kp = S * (a_s * np.eye(3) + (1 - a_s) * np.outer(gp, gp) / Npr)
        ev = np.linalg.eigvalsh(Kp + Kc)
        lb = S * a_s + (1 - S) * eps_c
        worst = min(worst, ev.min() / lb)
    print("min over 4000 states of lambda_min(K_total)/(S_g a_s + (1-S_g) eps_c):", round(worst, 6))
    S, p, ec = sp.symbols('S p e_c', nonnegative=True)
    print("eigenvalues of (1-S)[P+eps_c(I-P)]: normal", sp.factor((1 - S) * (p + ec * (1 - p))), ", tangential", (1 - S) * ec)
    print("no-grain (S_g=1, g=0): K_c =", np.abs((1 - 1) * (0 * np.eye(3) + eps_c * np.eye(3))).max())


# ---------------- S5/S6: deep-grain harmonic reduction ----------------
def check_s5():
    x = sp.symbols('x')
    phi = sp.Function('phi')(x)
    rho = sp.Function('rho_v')(x)
    rho_i_, eps_d_, W_, dw, tau, ec, Dv, ce = sp.symbols('rho_i epsilon_d W delta_w tau_phi epsilon_c D_v c_e', positive=True)
    phi_t = eps_d_ * W_**2 * sp.diff(phi, x, 2) / (dw * tau)          # deep-grain phi equation (S174)
    phi_e = ce * phi                                                    # linear piece of phi_e (slope c_e = lambda(1-kappa))
    water = rho_i_ * sp.diff(phi_e, phi) * phi_t - ec * Dv * sp.diff(rho, x, 2)   # quasi-steady deep water eq.
    Cp = rho_i_ * eps_d_ * W_**2 / (ec * Dv * dw * tau)
    target = -ec * Dv * sp.diff(rho - Cp * phi_e, x, 2)
    print("water residual - (-eps_c D_v (rho_v - C' phi_e)''):", sp.simplify(water - target))
    print("C' delta_w =", sp.simplify(Cp * dw))


def phi_e_deep(phi):
    S = 0.0
    sig = max(S, delta_w); w = delta_w + (1 - delta_w) * S
    lam = w / (delta_w + (1 - delta_w) * sig)
    kap = (1 - delta_w) * (1 - sig) / (1 - sig + delta_w / 2)
    a_r = sig - delta_w
    return lam * (phi - kap * (np.minimum(np.maximum(phi - a_r, 0), delta_w) ** 2 / (2 * delta_w)
                               + np.maximum(phi - a_r - delta_w, 0)))


def check_s6():
    # 1D quasi-steady deep grain: eps_c D_v rho'' = rho_i d/dt phi_e, phi_t = eps_d W^2 phi''/(delta_w tau);
    # rho = 0 at both ends; compare max |rho| with C' delta_w. Units scaled so C' delta_w = 1.
    n = 4001
    xs = np.linspace(0, 1, n); dx = xs[1] - xs[0]
    out = []
    for case in ["linear piece", "ramp crossing", "steep ramp crossing", "front into gas"]:
        if case == "linear piece":
            phi = 0.5 + 0.4 * np.sin(3 * np.pi * xs)
        elif case == "ramp crossing":
            phi = 0.5 * (1 + np.tanh((xs - 0.5) / 0.05))
        elif case == "steep ramp crossing":
            phi = 0.5 * (1 + np.tanh((xs - 0.3) / 0.005))
        else:
            phi = np.clip(1 - 3 * xs, 0, 1) ** 2
        lap = np.zeros(n); lap[1:-1] = (phi[2:] - 2 * phi[1:-1] + phi[:-2]) / dx**2
        # d phi_e/dt = phi_e'(phi) phi_t ; with C' delta_w = 1: rho'' = (1/delta_w) phi_e'(phi) lap
        dphi = 1e-9
        phie_p = (phi_e_deep(phi + dphi) - phi_e_deep(phi - dphi)) / (2 * dphi)
        src = phie_p * lap / delta_w
        A = (np.diag(-2 * np.ones(n - 2)) + np.diag(np.ones(n - 3), 1) + np.diag(np.ones(n - 3), -1)) / dx**2
        rho = np.zeros(n); rho[1:-1] = np.linalg.solve(A, src[1:-1])
        out.append((case, round(rho.max(), 4), round(rho.min(), 4)))
    print("max/min of rho_v - rho_v^0 in units of C' delta_w:", out)


def check_s7():
    # Time-dependent deep-grain phi (S174): phi_t = kappa phi'' (scaled: x in l, t in l^2/kappa).
    # Wall at x=0 goes from 0 to 1 over t_b (linear ramp); x=1 held at 0 (gas-side band).
    # Quasi-steady vapor: rho'' = C' phi_e'(phi) phi_t ; rho = 0 at both ends; report min rho/(C' delta_w).
    n = 801
    xs = np.linspace(0, 1, n); dx = xs[1] - xs[0]
    A = (np.diag(-2 * np.ones(n - 2)) + np.diag(np.ones(n - 3), 1) + np.diag(np.ones(n - 3), -1)) / dx**2
    Ainv = np.linalg.inv(A)
    res = []
    for t_b in [0.225, 5.6e-4, 1e-6]:
        phi = np.zeros(n)
        dt = min(t_b / 200, 1e-5) if t_b > 0 else 1e-7
        t = 0.0; worst = 0.0; worst_lin = 0.0
        M = np.eye(n - 2) - dt * A
        Minv = np.linalg.inv(M)
        tend = max(3 * t_b, 0.05)
        while t < tend:
            t += dt
            b0 = min(t / t_b, 1.0)
            rhs = phi[1:-1].copy(); rhs[0] += dt * b0 / dx**2
            new = Minv @ rhs
            phit = np.zeros(n); phit[1:-1] = (new - phi[1:-1]) / dt
            phi[1:-1] = new; phi[0] = b0
            dphi = 1e-12
            pe = (phi_e_deep(phi + dphi) - phi_e_deep(phi - dphi)) / (2 * dphi)
            src = pe * phit / delta_w     # rho''/(C' delta_w) with phi_t in kappa units: rho'' = C' phi_e' phi_t
            rho = Ainv @ src[1:-1]
            worst = min(worst, rho.min())
            src_l = 0.75 * delta_w * phit / delta_w
            worst_lin = min(worst_lin, (Ainv @ src_l[1:-1]).min())
            if t > 0.002 and dt < 1e-5:
                dt = 1e-5; M = np.eye(n - 2) - dt * A; Minv = np.linalg.inv(M)
        res.append((t_b, round(worst, 3), round(worst_lin, 3)))
    print("(t_b, min rho_v depression with ramp, with constant slope 3 delta_w/4) in units C' delta_w:", res)


def depression_run(n_el, t_b, dt0):
    n = n_el + 1
    xs = np.linspace(0, 1, n); dx = xs[1] - xs[0]
    A = (np.diag(-2 * np.ones(n - 2)) + np.diag(np.ones(n - 3), 1) + np.diag(np.ones(n - 3), -1)) / dx**2
    Ainv = np.linalg.inv(A)
    phi = np.zeros(n); t = 0.0; worst = 0.0; worst_lin = 0.0
    dt = dt0; Minv = np.linalg.inv(np.eye(n - 2) - dt * A)
    steps = 0
    while t < 0.05:
        t += dt; steps += 1
        b0 = min(t / t_b, 1.0) if t_b > 0 else 1.0
        rhs = phi[1:-1].copy(); rhs[0] += dt * b0 / dx**2
        new = Minv @ rhs
        phit = np.zeros(n); phit[1:-1] = (new - phi[1:-1]) / dt
        phi[1:-1] = new; phi[0] = b0
        dphi = 1e-12
        pe = (phi_e_deep(phi + dphi) - phi_e_deep(phi - dphi)) / (2 * dphi)
        worst = min(worst, (Ainv @ (pe * phit / delta_w)[1:-1]).min())
        worst_lin = min(worst_lin, (Ainv @ (0.75 * phit)[1:-1]).min())
        if steps % 200 == 0 and t > 20 * max(t_b, dt0):
            dt *= 2; Minv = np.linalg.inv(np.eye(n - 2) - dt * A)
    return worst, worst_lin


def check_s7b():
    # forcing time t_b = tau_phi/c_phi (c_phi = 236, S152 S16), scaled by l^2 delta_w tau_phi/(eps_d W^2)
    out = []
    for l in [5e-6, 40e-6, 100e-6]:
        t_b = eps_d * h_m**2 / (delta_w * l**2) / 236.0
        n_el = int(round(l / h_m))
        w1, wl = depression_run(n_el, t_b, t_b / 50)
        w2, _ = depression_run(n_el, t_b, t_b / 200)
        w3, _ = depression_run(2 * n_el, t_b, t_b / 50)
        out.append((f"{l*1e6:.0f}um", f"t_b={t_b:.2e}", round(w1, 2), round(w2, 2), round(w3, 2), round(wl, 3)))
    print("(grain, scaled t_b, min depression [h, dt], [h, dt/4], [h/2, dt], constant-slope) in C' delta_w:", out)


def check_s7c():
    l = 5e-6
    t_b = eps_d * h_m**2 / (delta_w * l**2) / 236.0
    n_el = int(round(l / h_m))
    res = []
    for k in [50, 200, 800, 3200, 12800]:
        w, wl = depression_run(n_el, t_b, t_b / k)
        res.append((k, round(w, 2), round(wl, 3)))
    print("5 um, t_b =", f"{t_b:.3e}", "; (t_b/dt, min depression with ramp, constant slope) in C' delta_w:", res)


def check_s8ramp():
    x = sp.symbols('x')
    phi = sp.Function('phi')(x)
    lam, kap, dw, Cp = sp.symbols('lambda kappa delta_w Cp', positive=True)
    phi_e_ramp = lam * (phi - kap * phi**2 / (2 * dw))      # S139 map at S_g=0 for 0<=phi<=delta_w (a_r = 0)
    dphie = sp.diff(phi_e_ramp, phi)
    lhs = Cp * dphie * sp.diff(phi, x, 2)                    # rho_v'' from the quasi-steady water balance
    rhs = Cp * sp.diff(phi_e_ramp, x, 2) + Cp * lam * kap / dw * sp.diff(phi, x)**2
    print("C' phi_e' phi'' - [C' (phi_e)'' + C' lambda kappa/delta_w (phi')^2] =", sp.simplify(lhs - rhs))
    print("phi_e'(0) at S_g=0:", float(dphie.subs(phi, 0).subs(lam, 1 / (2 - delta_w))), "; slope on linear piece / delta_w:",
          (1 / (2 - delta_w)) * (1 - (1 - delta_w)**2 / (1 - delta_w / 2)) / delta_w)


# ---------------- S8: leak through a grain ----------------
def bspline_mask(l, h, L_pore):
    from scipy.interpolate import BSpline
    L = 2 * L_pore + l
    ne = int(round(L / h))
    knots = np.concatenate([[0, 0], np.linspace(0, L, ne + 1), [L, L]])
    nc = ne + 2
    # control points at Greville abscissae; 0 inside the grain [L_pore, L_pore+l]
    grev = np.array([(knots[i + 1] + knots[i + 2]) / 2 for i in range(nc)])
    c = np.where((grev > L_pore) & (grev < L_pore + l), 0.0, 1.0)
    return BSpline(knots, c, 2), L


def check_s8():
    eps_c = 7.1e-4
    h = h_m
    for l in [5e-6, 40e-6, 100e-6]:
        Lp = 2e-6
        sp_, L = bspline_mask(l, h, Lp)
        x = np.linspace(0, L, 400001)
        Pm = sp_(x); g = sp_.derivative()(x)
        S = np.clip(Pm, 0, 1)
        p = g**2 / (g**2 + delta_a**2 / h**2)
        c = S + (1 - S) * (p + eps_c * (1 - p))
        R = np.trapezoid(1 / c, x)
        # flux through grain relative to free gas over the grain thickness l, for the drop across the grain span
        mid = (x > Lp - 2 * h) & (x < Lp + l + 2 * h)
        Rg = np.trapezoid(1 / c[mid], x[mid])
        r_grain = l / Rg  # flux*l/(D_v drop) with drop = Rg*flux
        bound = eps_c * l / (l - 2 * h)
        zero_len = np.trapezoid((Pm < 1e-14).astype(float), x)
        print(f"l={l*1e6:.0f} um: deep (P_m=0) length/l = {zero_len/l:.4f} (1-2h/l = {1-2*h/l:.4f}); "
              f"ratio r = {r_grain:.4e} <= bound {bound:.4e}: {r_grain <= bound}; "
              f"whole-sample ratio (L={L*1e6:.0f} um) = {L/R:.4e}")


# ---------------- S10/S11: bounds and value ----------------
def check_s10():
    Ts = np.linspace(193.15, 273.15, 81)
    als = [1e-4, 1e-3, 1e-2, 1e-1, 1.0]

    def elo(T, al, W):
        return rho_i * eps_d * Q_max * d0(T) / (U_imax * (D_v(T) * rho_i * beta(T, al) + a_e * (rho_i - rho_vs(T)) * W))

    def elo_tau(T, al, W):  # same, from the tau form, as a cross-check
        return rho_i * eps_d * W**2 * Q_max / (D_v(T) * tau41(T, al, W) * U_imax * rho_vs(T))

    m_h = max(elo(T, a, h_m) for T in Ts for a in als)
    m_0 = max(elo(T, a, 0.0) for T in Ts for a in als)
    xdiff = max(abs(elo(T, a, h_m) / elo_tau(T, a, h_m) - 1) for T in Ts for a in als)
    argm = max(((elo(T, a, 0.0), T, a) for T in Ts for a in als))
    print(f"eps_lo at W=h_m: max {m_h:.4e}; W->0: max {m_0:.4e} at T={argm[1]:.2f} K, alpha_c={argm[2]}; "
          f"tau-form vs closed form max rel diff {xdiff:.1e}; eps_lo(273.15,1,h_m)={elo(273.15,1,h_m):.3e}")
    Wm = W_max()
    e_hi = r_lk * (1 - 2 * Wm / l_g)
    e_hi_hm = r_lk * (1 - 2 * h_m / l_g)
    gm = math.sqrt(m_0 * e_hi)
    print(f"W_max = {Wm:.4e} m; eps_hi = r_lk(1-2 W_max/l_g) = {e_hi:.4e} (at h_m: {e_hi_hm:.4e}); "
          f"geometric mean {gm:.4e}")
    eps_c = 7.1e-4
    print(f"eps_c = {eps_c}: within [{m_0:.3e}, {e_hi:.3e}]: {m_0 <= eps_c <= e_hi}; margins {eps_c/m_0:.3f}, {e_hi/eps_c:.3f}")
    # leak at chosen value for grain sizes, worst h = W_max
    for l in [5e-6, 40e-6, 100e-6]:
        print(f"  leak bound at l={l*1e6:.0f} um, h=W_max: {eps_c*l/(l-2*Wm):.3e}")
    # depression at chosen value, worst case
    print(f"  worst deep depression / rho_vs = U_imax*eps_lo/eps_c = {U_imax*m_0/eps_c:.3e}")
    # band requirement (S152 S17 with conductance coefficient 1 instead of eps_g)
    print(f"  band: S152 eps_lo(h->0)=1.018e-3 <= normal coefficient 1: margin {1/1.018e-3:.0f}")
    # vapor relaxation time in a 100 um grain
    tg = delta_w * 1.0 * (100e-6) ** 2 / (eps_c * D_v(193.15))
    tphi_min = min(tau41(T, 1.0, h_m) / Q_max for T in Ts)
    print(f"  grain vapor time delta_w l^2/(eps_c D_v) at 100 um, 193 K: {tg:.2e} s; min tau_phi {tphi_min:.2e} s; ratio {tg/tphi_min:.1e}")


# ---------------- S12: conservation ----------------
def check_s12():
    x, L = sp.symbols('x L', positive=True)
    q = sp.Function('q')(x)
    val = sp.integrate(sp.diff(q, x), (x, 0, L))
    print("int_0^L d/dx (flux) dx =", val, "-> 0 for zero normal flux at 0 and L")
    rho_v, fice, w, da, ri, L_ = sp.symbols('rho_v f_ice w delta_a rho_i L_sub')
    a_s_w = (w - fice) + da * fice   # w a_s = f_gas + delta_a f_ice (S174 S12)
    m_t = ri * fice + rho_v * a_s_w
    m_out = ri * fice + rho_v * (w - fice)
    print("m_t - m_out =", sp.simplify(m_t - m_out), "; e_t - e_out =", sp.simplify(L_ * rho_v * a_s_w - L_ * rho_v * (w - fice)))


# ---------------- S13: minimum principle ----------------
def check_s13():
    rng = np.random.default_rng(1)
    mn = 1e9
    for _ in range(5000):
        A = rng.normal(size=(3, 3)); K = A @ A.T
        B = rng.normal(size=(3, 3)); H = B @ B.T
        mn = min(mn, np.trace(K @ H))
    print("min tr(K H) over 5000 random psd pairs:", round(mn, 4), ">= 0:", mn >= 0)
    x = sp.symbols('x')
    k = sp.Function('k')(x); r = sp.Function('r')(x)
    expr = sp.diff(k * sp.diff(r, x), x)
    print("d/dx(k r') with r'=0:", expr.subs(sp.Derivative(r, x), 0))


# ---------------- units ----------------
def check_units():
    import pint
    u = pint.UnitRegistry()
    Dv = 1e-5 * u.m**2 / u.s; rho = 1e-6 * u.kg / u.m**3; Lx = 1e-6 * u.m
    gradr = rho / Lx; gradP = 1 / Lx
    Wq = 1.5e-7 * u.m; da = 1e-5
    Pn = gradP * (gradP * gradr) / (gradP**2 + da**2 / Wq**2)
    Jc = Dv * (Pn + 7e-4 * (gradr - Pn))
    dm = (rho / u.s)
    Lsub = 2.83e6 * u.J / u.kg; kv = 1 * u.W / u.m / u.K; gT = 1 * u.K / u.m
    res = {
        "J_c": str(Jc.to_base_units().units),
        "div J_c vs dm_dt": (Jc / Lx).dimensionality == dm.dimensionality,
        "L_sub J_c vs k_v grad T": (Lsub * Jc).dimensionality == (kv * gT).dimensionality,
    }
    elo = (rho_i * u.kg / u.m**3) * eps_d * Q_max * (1e-9 * u.m) / (U_imax * (Dv * (919 * u.kg / u.m**3) * (8e-3 * u.s / u.m) + a_e * (919 * u.kg / u.m**3) * Wq))
    res["eps_lo"] = str(elo.to_base_units().units) or "dimensionless"
    res["C' delta_w vs rho_v"] = ((rho_i * u.kg / u.m**3) * eps_d * Wq**2 / (7e-4 * Dv * 100 * u.s)).dimensionality == rho.dimensionality
    res["eps_hi"] = str((r_lk * (1 - 2 * Wq / (5e-6 * u.m))).to_base_units().units) or "dimensionless"
    print(res)


# ---------------- unused params ----------------
def check_unused():
    m = json.load(open("inputs/S164_model.json"))
    removed = {"J_gx", "J_gy", "J_gz"}
    texts = []
    for f in m["functions"]:
        if f["name"] not in removed:
            texts.append(f["expr"])
    for eq in m["equations"].values():
        texts.append(eq["F0"]); texts += eq["F1"]
    texts += list(m["to_contract"].values()) + list(m["from_contract"].values())
    for p in m["params"]:
        if "resolution" in p:
            texts += p["resolution"]["bounds"] + [p["resolution"]["choice"]]
    import re
    toks = set()
    for t in texts:
        toks |= set(re.findall(r"[A-Za-z_][A-Za-z_0-9]*", t))
    unused = [p["name"] for p in m["params"] if p["name"] not in toks]
    print("S164 params unused once J_g is removed (before adding J_c):", unused)


if __name__ == "__main__":
    import sys
    for name in sys.argv[1:] or ["check_s2", "check_s5", "check_s6", "check_s8", "check_s10", "check_s12", "check_s13", "check_units", "check_unused"]:
        print("==", name)
        globals()[name]()
