"""Checks for S037: sharp-interface free-boundary problem, its nondimensional form and its scales."""
import math
import sympy as sp
import pint

ureg = pint.UnitRegistry()
Q = ureg.Quantity

# ---------------- parameters.json ----------------
rho_i = 919.0; k_i = 2.29; c_i = 1960.0
M_a = 0.0289644; k_a = 0.02; c_a = 1044.0
rho_r = 2900.0; k_r = 1.7; c_r = 840.0
L_sub = 2.83e6; gamma_iv = 0.109; m_w = 2.9915e-26
k_B = 1.380649e-23; N_A = 6.02214076e23; p = 101325.0
# ---------------- literature ----------------
b0, b1, b2, b3 = 9.550426, -5723.265, 3.53068, -0.00728332   # murphy_2005_322a-c001/c025
D_M, T_M, p_M, alpha_D = 0.2178e-4, 273.15, 101325.0, 1.81    # massman_1998_f7c2-c001/c002/c003/c006


def p_ice(T):
    return math.exp(b0 + b1 / T + b2 * math.log(T) + b3 * T)


def rho_vs(T):
    return m_w * p_ice(T) / (k_B * T)


def D_v(T, pp=p):
    return D_M * (p_M / pp) * (T / T_M) ** alpha_D


def d_0(T):
    return gamma_iv * (m_w / rho_i) / (k_B * T)


def beta_sub(T, ac):
    return math.sqrt(2 * math.pi * m_w / (k_B * T)) / ac


def rho_a(T):
    return p * M_a / (N_A * k_B * T)


def check_s2_murphy():
    """S2: Murphy-Koop Eq. (7) reproduces the check values of Table C1 (claim c023)."""
    table = {210.0: 0.70202, 240.0: 27.272, 273.15: 611.154, 273.16: 611.657}
    for T, pv in table.items():
        rel = p_ice(T) / pv - 1
        print(f"p_ice({T}) = {p_ice(T):.6g} Pa, table {pv}, rel diff {rel:.2e}")
        assert abs(rel) < 1e-4
    # the power-law rewrite exp(b2 ln T) = T**b2 used in the result
    Ts = sp.symbols("T", positive=True)
    assert sp.simplify(sp.exp(b2 * sp.log(Ts)) - Ts ** b2) == 0
    print("exp(b2 ln T) == T**b2: ok")


def check_s3_rho_vs():
    """S3: ideal-gas conversion and values of rho_vs at both ends of the range."""
    for T in (193.15, 273.15):
        print(f"T = {T} K: p_ice = {p_ice(T):.4g} Pa, rho_vs = {rho_vs(T):.4g} kg/m^3, "
              f"x_v = p_ice/p = {p_ice(T)/p:.3g}")
    u = (Q(1, "kg") * Q(1, "Pa") / (Q(1, "J/K") * Q(1, "K"))).to_base_units()
    print("units of m_w p/(k_B T):", u.units)
    assert u.check("[mass]/[length]**3")


def check_s4_D():
    """S4: Massman diffusivity at both ends, and sensitivity to the exponent (1.5-2.0, 1.7768)."""
    for T in (193.15, 273.15):
        print(f"D_v({T}) = {D_v(T):.4g} m^2/s")
    r = 193.15 / 273.15
    for a in (1.5, 1.7768, 2.0):
        print(f"ratio D(alpha={a})/D(alpha=1.81) at 193.15 K = {r**a / r**1.81:.3f}")


def check_s5_flux():
    """S5: Fick's law in mole fraction at constant p equals -D (grad rho_v + rho_v grad T / T)."""
    x = sp.symbols("x")
    D, pp, mw, kB = sp.symbols("D p m_w k_B", positive=True)
    rv = sp.Function("rho_v")(x); T = sp.Function("T")(x)
    c = pp / (kB * T)                    # number density of the gas
    xv = rv * kB * T / (mw * pp)         # mole fraction of vapor = p_v/p
    j = -mw * c * D * sp.diff(xv, x)
    target = -D * (sp.diff(rv, x) + rv * sp.diff(T, x) / T)
    print("difference:", sp.simplify(j - target))
    assert sp.simplify(j - target) == 0


def check_s7_mass_1d():
    """S7: in 1D, with the jump condition, total water in a closed box is conserved."""
    x, t, Lb = sp.symbols("x t L_b", positive=True)
    ri = sp.symbols("rho_i", positive=True)
    s = sp.Function("s")(t)
    J = sp.Function("J")          # diffusive vapor flux j(x,t)
    rv = sp.Function("rho_v")
    # dM/dt for M = rho_i s + int_s^L rho_v dx, using d_t rho_v = -d_x J and J(L)=0 (closed end)
    dMdt = ri * sp.diff(s, t) - rv(s, t) * sp.diff(s, t) + (J(s, t) - 0)
    jump = sp.Eq((ri - rv(s, t)) * sp.diff(s, t), -J(s, t))   # (rho_i - rho_v) v_n = -j.n, n = +x
    sol = sp.solve(jump, J(s, t))[0]
    res = sp.simplify(dMdt.subs(J(s, t), sol))
    print("dM/dt after jump condition:", res)
    assert res == 0


def check_s8_energy_1d():
    """S8: in 1D, with the interface energy balance kept with its sensible term, E is conserved."""
    t = sp.symbols("t")
    ri, ci, cg, L, T0, ki, ka = sp.symbols("rho_i c_i c_g L T_0 k_i k_a", positive=True)
    s = sp.Function("s")(t); Ts = sp.Function("T_s")(t)
    gi, gg = sp.symbols("g_i g_g")   # one-sided gradients dT/dx at the interface
    # E = int_0^s (rho_i c_i (T-T0) - rho_i L) dx + int_s^Lb rho_g c_g (T-T0) dx, ends insulated
    # (cg stands for rho_a c_a, treated at the interface temperature)
    dEdt = (ri * ci * (Ts - T0) - ri * L) * sp.diff(s, t) - cg * (Ts - T0) * sp.diff(s, t) \
        + ki * gi - ka * gg
    vn = sp.diff(s, t)
    cond = (ri * L - (ri * ci - cg) * (Ts - T0)) * vn - ki * gi + ka * gg   # R7 = 0
    res = sp.simplify(dEdt + cond)
    print("dE/dt + R7:", res)
    assert res == 0
    # without the sensible term the defect is (rho_i c_i - rho_a c_a)(T-T0) v_n
    rel = c_i * 1.0 / L_sub
    print(f"relative size of sensible term for |T-T0| = 1 K: c_i dT/L_sub = {rel:.2e}")


def check_s10_curvature():
    """S10: chi = div n with n pointing from ice to gas gives +2/R for an ice sphere, +1/R for a disk."""
    x, y, z = sp.symbols("x y z", real=True)
    r3 = sp.sqrt(x**2 + y**2 + z**2)
    n3 = [x / r3, y / r3, z / r3]
    div3 = sp.simplify(sum(sp.diff(n3[i], v) for i, v in enumerate((x, y, z))))
    r2 = sp.sqrt(x**2 + y**2)
    n2 = [x / r2, y / r2]
    div2 = sp.simplify(sp.diff(n2[0], x) + sp.diff(n2[1], y))
    print("div n sphere:", div3, "| div n disk:", div2)
    assert sp.simplify(div3 - 2 / r3) == 0 and sp.simplify(div2 - 1 / r2) == 0


def check_s12_young():
    """S12: for an ice cap of radius R on a flat grain y=0 (m = +y), n.m at the contact line = cos(theta)."""
    R, h = sp.symbols("R h", real=True)
    # circle centred at (0, -h), cap above y=0; contact point (a, 0) with a = sqrt(R^2-h^2)
    a = sp.sqrt(R**2 - h**2)
    n = sp.Matrix([a, h]) / R          # outward normal of the ice at the contact point
    m = sp.Matrix([0, 1])
    # angle through the ice between the grain surface (direction -x) and the ice tangent
    tang = sp.Matrix([-h, a]) / R      # tangent going up along the ice surface (n rotated by +90 deg)
    cos_theta = (sp.Matrix([-1, 0]).dot(tang))
    print("n.m =", sp.simplify(n.dot(m)), " cos(theta) =", sp.simplify(cos_theta))
    assert sp.simplify(n.dot(m) - cos_theta) == 0
    # numeric: hemisphere h=0 -> 0; flat cap h->R -> 1; nearly full sphere h->-R -> -1
    for hv in (0, 0.999, -0.999):
        print(f"h/R = {hv}: n.m = {float(n.dot(m).subs({R: 1, h: hv})):.3f}")


def check_s14_nondim():
    """S14: substituting the scalings into each dimensional residual gives scale * nondimensional residual."""
    X, tau = sp.symbols("X tau")
    Lr, T0, dT, r0, D0, ri, aD, bk, ka, ki, Ls, ci, ca, ra0 = sp.symbols(
        "L T_0 DeltaT rho_0 D_0 rho_i alpha_D beta_0 k_a k_i L_sub c_i c_a rho_a0", positive=True)
    U = sp.Function("U")(X, tau); Th = sp.Function("Theta")(X, tau); Thi = sp.Function("Theta_i")(X, tau)
    V, K, fs, d00 = sp.symbols("V K f_s delta_00")
    tD = Lr**2 / D0; v0 = r0 * D0 / (ri * Lr)
    T = T0 + dT * Th; Ti = T0 + dT * Thi
    Dv = D0 * (T / T0) ** aD
    rv = r0 * U
    dx = lambda f: sp.diff(f, X) / Lr
    dt = lambda f: sp.diff(f, tau) / tD
    eT = dT / T0
    fD = (1 + eT * Th) ** aD
    # R1 (1D)
    R1 = dt(rv) - dx(Dv * (dx(rv) + rv * dx(T) / T))
    N1 = sp.diff(U, tau) - sp.diff(fD * (sp.diff(U, X) + U * eT * sp.diff(Th, X) / (1 + eT * Th)), X)
    ok1 = sp.simplify(R1 - (r0 * D0 / Lr**2) * N1)
    # R5 kinetic with d_0 ~ 1/T, beta ~ T^-1/2
    vn = v0 * V; chi = K / Lr
    d0T = d00 * Lr * T0 / T                     # d_0(T) = d_0(T0) T0/T, delta = d_0(T0)/L = d00
    betaT = bk * sp.sqrt(T0 / T)
    R5 = rv - r0 * fs * (1 + d0T * chi) - ri * betaT * vn
    kap = bk * D0 / Lr
    N5 = U - fs * (1 + d00 * K / (1 + eT * Th)) - kap * V / sp.sqrt(1 + eT * Th)
    # sympy cannot simplify sqrt(T0/T) vs 1/sqrt(1+eT Th) without a sign on Theta: substitute a
    # positive symbol th for Theta (T = T0 + dT th > 0) and simplify, then also test numerically
    th = sp.symbols("theta_s", positive=True)
    ok5 = sp.simplify(sp.powsimp((R5 - r0 * N5).subs({Th: th, U: sp.Symbol("u")}), force=True))
    import random
    for _ in range(5):
        vals = {T0: random.uniform(190, 275), dT: random.uniform(0.1, 1), th: random.uniform(-0.9, 0.9),
                r0: random.random(), ri: 919, bk: random.random(), D0: 2e-5, Lr: 1e-5, V: random.random(),
                K: random.random(), fs: random.random(), d00: random.random(), sp.Symbol("u"): random.random()}
        num = (R5 - r0 * N5).subs({Th: th, U: sp.Symbol("u")}).subs(vals)
        assert abs(float(num)) < 1e-9, num
    ok5 = 0 if ok5 == 0 else ok5
    print("R5 numerical test at random points: residual difference < 1e-9")
    # R6 mass balance (1D, n = +x)
    R6 = (ri - rv) * vn - Dv * (dx(rv) + rv * dx(T) / T)
    epr = r0 / ri
    N6 = (1 - epr * U) * V - fD * (sp.diff(U, X) + U * eT * sp.diff(Th, X) / (1 + eT * Th))
    ok6 = sp.simplify(R6 - (r0 * D0 / Lr) * N6)
    # R7 energy (1D)
    rhoa = ra0 * T0 / T
    R7 = (ri * Ls - (ri * ci - rhoa * ca) * (T - T0)) * vn - ki * dx(Ti) + ka * dx(T)
    Lam = Ls * r0 * D0 / (ka * dT)
    sI = ci * dT / Ls; sA = ra0 * ca * dT / (ri * Ls)
    N7 = Lam * V * (1 - Th * (sI - sA / (1 + eT * Th))) - (ki / ka) * sp.diff(Thi, X) + sp.diff(Th, X)
    ok7 = sp.simplify(R7 - (ka * dT / Lr) * N7)
    # R2 gas heat
    R2 = rhoa * ca * dt(T) - dx(ka * dx(T))
    rg = D0 * ra0 * ca / ka
    N2 = rg * sp.diff(Th, tau) / (1 + eT * Th) - sp.diff(Th, X, 2)
    ok2 = sp.simplify(R2 - (ka * dT / Lr**2) * N2)
    print("R1-scale*N1:", ok1, "| R2:", ok2, "| R5:", ok5, "| R6:", ok6, "| R7:", ok7)
    assert ok1 == 0 and ok2 == 0 and ok5 == 0 and ok6 == 0 and ok7 == 0


def check_units():
    """Units of every term of every residual R1-R20 (pint)."""
    m, s, K, kg = ureg.m, ureg.s, ureg.K, ureg.kg
    q = dict(rho_v=Q(1e-3, "kg/m^3"), T=Q(250, "K"), D=Q(2e-5, "m^2/s"), L=Q(1e-5, "m"),
             vn=Q(1e-8, "m/s"), chi=Q(1e5, "1/m"), rho_i=Q(rho_i, "kg/m^3"), d0=Q(1e-9, "m"),
             beta=Q(1e-2, "s/m"), Lsub=Q(L_sub, "J/kg"), ci=Q(c_i, "J/kg/K"), ca=Q(c_a, "J/kg/K"),
             rho_a=Q(1.3, "kg/m^3"), k=Q(1, "W/m/K"), gam=Q(0.1, "J/m^2"), mw=Q(m_w, "kg"),
             kB=Q(k_B, "J/K"), NA=Q(N_A, "1/mol"), Ma=Q(M_a, "kg/mol"), p=Q(p, "Pa"),
             pu=Q(1, "Pa"), Tu=Q(1, "K"), b1=Q(b1, "K"), b3=Q(b3, "1/K"), t=Q(1, "s"),
             cr=Q(c_r, "J/kg/K"), rr=Q(rho_r, "kg/m^3"), n=Q(1, ""))
    g = lambda f: f / q["L"]
    eqs = {
        "R1 vapor": [q["rho_v"] / q["t"], g(q["D"] * g(q["rho_v"])), g(q["D"] * q["rho_v"] * g(q["T"]) / q["T"])],
        "R2 gas heat": [q["rho_a"] * q["ca"] * q["T"] / q["t"], g(q["k"] * g(q["T"]))],
        "R3 ice heat": [q["rho_i"] * q["ci"] * q["T"] / q["t"], g(q["k"] * g(q["T"]))],
        "R4 grain heat": [q["rr"] * q["cr"] * q["T"] / q["t"], g(q["k"] * g(q["T"]))],
        "R5 HK-GT": [q["rho_v"], q["rho_v"] * q["d0"] * q["chi"], q["rho_i"] * q["beta"] * q["vn"]],
        "R6 mass": [q["rho_i"] * q["vn"], q["rho_v"] * q["vn"], q["D"] * g(q["rho_v"]), q["D"] * q["rho_v"] * g(q["T"]) / q["T"]],
        "R7 energy": [q["rho_i"] * q["Lsub"] * q["vn"], q["rho_i"] * q["ci"] * q["T"] * q["vn"],
                      q["rho_a"] * q["ca"] * q["T"] * q["vn"], q["k"] * g(q["T"])],
        "R8/R11/R13 T": [q["T"], q["T"]],
        "R9 curvature": [q["chi"], g(q["n"])],
        "R10 no-flux": [q["D"] * g(q["rho_v"]), q["D"] * q["rho_v"] * g(q["T"]) / q["T"]],
        "R12/R14 heat flux": [q["k"] * g(q["T"]), q["k"] * g(q["T"])],
        "R15 Young": [q["gam"], q["gam"] * q["n"]],
        "R16 rho_vs": [q["rho_v"], q["mw"] * q["pu"] / (q["kB"] * q["T"]) * (q["T"] / q["Tu"]) ** b2],
        "R17 D_v": [q["D"], q["D"] * (q["p"] / q["p"]) * (q["T"] / q["T"]) ** alpha_D],
        "R18 d_0": [q["d0"], q["gam"] * q["mw"] / (q["rho_i"] * q["kB"] * q["T"])],
        "R19 beta": [q["beta"], (q["mw"] / (q["kB"] * q["T"])) ** 0.5],
        "R20 rho_a": [q["rho_a"], q["p"] * q["Ma"] / (q["NA"] * q["kB"] * q["T"])],
    }
    # exponent arguments of R16 must be dimensionless
    for arg in (q["b1"] / q["T"], q["b3"] * q["T"]):
        assert arg.to_base_units().dimensionless
    for name, terms in eqs.items():
        u0 = terms[0].to_base_units().units
        for tm in terms[1:]:
            assert tm.to_base_units().units == u0, (name, tm.to_base_units().units, u0)
        print(f"{name}: all terms in {u0}")


def check_s15_scales():
    """S15: d_0, ell_k, time scales at -80 C and 0 C, alpha_c = 1e-4 and 1."""
    L = 100e-6
    for T in (193.15, 273.15):
        D = D_v(T)
        print(f"--- T = {T} K: d_0 = {d_0(T):.3e} m, D_v = {D:.3e} m^2/s, rho_vs = {rho_vs(T):.3e} kg/m^3,"
              f" rho_a = {rho_a(T):.4f} kg/m^3, a = {(m_w/rho_i)**(1/3):.3e} m")
        for ac in (1e-4, 1.0):
            b = beta_sub(T, ac)
            print(f"   alpha_c = {ac:g}: beta_sub = {b:.3e} s/m, ell_k = beta D = {b*D:.3e} m")
        kap_g = k_a / (rho_a(T) * c_a); kap_i = k_i / (rho_i * c_i); kap_r = k_r / (rho_r * c_r)
        print(f"   per L^2: 1/D = {1/D:.3e}, 1/kappa_g = {1/kap_g:.3e}, 1/kappa_i = {1/kap_i:.3e},"
              f" 1/kappa_r = {1/kap_r:.3e} s/m^2")
        print(f"   L = 100 um: tau_D = {L**2/D:.3e} s, tau_g = {L**2/kap_g:.3e} s, tau_i = {L**2/kap_i:.3e} s,"
              f" tau_r = {L**2/kap_r:.3e} s, tau_I = L/v_0 = {L**2*rho_i/(rho_vs(T)*D):.3e} s")
        print(f"   groups: eps_rho = {rho_vs(T)/rho_i:.3e}, Lambda(dT=1K) = {L_sub*rho_vs(T)*D/(k_a*1.0):.3e},"
              f" Gamma = d ln rho_vs/dT = {(math.log(rho_vs(T+1e-3))-math.log(rho_vs(T-1e-3)))/2e-3:.4f} 1/K,"
              f" k_BT/(m_w L_sub) = {k_B*T/(m_w*L_sub):.4f}")
        G = (math.log(rho_vs(T+1e-3))-math.log(rho_vs(T-1e-3)))/2e-3
        print(f"   thermal-flux term rho_v grad T/T vs grad rho_v in a gradient: 1/(T Gamma) = {1/(T*G):.4f}")
        Lm = 46782.5 + 35.8925*T - 0.07414*T**2 + 541.5*math.exp(-(T/123.75)**2)   # c013, J/mol
        print(f"   Murphy-Koop L_ice = {Lm/0.0180153:.4e} J/kg vs L_sub = {L_sub:.4e}: rel {Lm/0.0180153/L_sub-1:.2e};"
              f" dL/dT/L = {(35.8925-2*0.07414*T)/Lm:.2e} 1/K")
        print(f"   vapor-to-air density ratio rho_vs/rho_a = {rho_vs(T)/rho_a(T):.2e}")


if __name__ == "__main__":
    for f in (check_s2_murphy, check_s3_rho_vs, check_s4_D, check_s5_flux, check_s7_mass_1d,
              check_s8_energy_1d, check_s10_curvature, check_s12_young, check_s14_nondim,
              check_units, check_s15_scales):
        print(f"==== {f.__name__}")
        f()
