"""Checks for S016: energy equation of candidate C with the fixed grain field psi."""
import json
import sympy as sp
import pint

ureg = pint.UnitRegistry()
P = json.load(open("inputs/parameters.json"))["parameters"]
val = {k: v["value"] for k, v in P.items()}

x, y, z, t = sp.symbols("x y z t")
X = (x, y, z)
psi = sp.Function("psi")(x, y, z)
phi = sp.Function("phi")(x, y, z, t)
T = sp.Function("T")(x, y, z, t)
rho_v = sp.Function("rho_v")(x, y, z, t)
D_v = sp.Function("D_v")
C_i, C_a, C_g, k_i, k_a, k_g, L_sub, rho_i, rho_a, T_abs0, T0 = sp.symbols(
    "C_i C_a C_g k_i k_a k_g L_sub rho_i rho_a T_abs0 T0", positive=True)

f_ice = psi * phi
f_gas = psi * (1 - phi)
f_grain = 1 - psi
C = f_ice * C_i + f_gas * C_a + f_grain * C_g
k = f_ice * k_i + f_gas * k_a + f_grain * k_g
Theta = T + T_abs0 - T0          # T - T_ref in kelvin, T in degrees C, T_ref = T0
H = C * Theta - L_sub * rho_i * psi * phi

def div(v):
    return sum(sp.diff(v[j], X[j]) for j in range(3))

def grad(u):
    return [sp.diff(u, c) for c in X]

F1 = [k * g for g in grad(T)]
F0 = C * sp.diff(T, t) + psi * (C_i - C_a) * Theta * sp.diff(phi, t) - L_sub * rho_i * psi * sp.diff(phi, t)
R_E = F0 - div(F1)

Q = ureg.Quantity
U = {
    "C": ureg("J/m^3/K"), "k": ureg("W/m/K"), "L": ureg("J/kg"), "rho": ureg("kg/m^3"),
    "T": ureg("K"), "t": ureg("s"), "x": ureg("m"),
}


def check_s1():
    s = sp.simplify(f_ice + f_gas + f_grain)
    Cs = sp.expand(C)
    # compare with blended rho times blended c of the current model (psi = 1)
    c_i, c_a = C_i / rho_i, C_a / rho_a
    rho_bl = phi * rho_i + (1 - phi) * rho_a
    c_bl = phi * c_i + (1 - phi) * c_a
    diff = sp.factor(sp.simplify(C.subs(psi, 1) - rho_bl * c_bl))
    target = phi * (1 - phi) * (rho_i - rho_a) * (c_i - c_a)
    ok = sp.simplify(diff - target) == 0
    num = {C_i: val["C_i"], C_a: val["C_a"], C_g: val["C_g"], rho_i: val["rho_i"], rho_a: val["rho_a"]}
    Cmid = float(C.subs(psi, 1).subs(phi, sp.Rational(1, 2)).subs(num))
    RCmid = float((rho_bl * c_bl).subs(phi, sp.Rational(1, 2)).subs(num))
    u = (1 * U["C"]).to("J/m^3/K")
    print(f"S1: f_ice+f_gas+f_grain = {s}; C(psi=1) - rho(phi)c(phi) = phi(1-phi)(rho_i-rho_a)(c_i-c_a): {ok}; "
          f"at phi=1/2: C = {Cmid:.4e}, rho c = {RCmid:.4e}, ratio rho c / C = {RCmid/Cmid:.4f}; "
          f"c_i = {val['C_i']/val['rho_i']:.1f}, c_a = {val['C_a']/val['rho_a']:.1f} J/kg/K; units of C: {u.units}")


def check_s2():
    kk = sp.expand(k)
    lims = [kk.subs({psi: 1, phi: 1}), kk.subs({psi: 1, phi: 0}), kk.subs({psi: 0})]
    num = {k_i: val["k_i"], k_a: val["k_a"], k_g: val["k_g"]}
    # series (harmonic) vs parallel for a 50/50 ice-grain cut, for the neglected list
    par = 0.5 * val["k_i"] + 0.5 * val["k_g"]
    ser = 1 / (0.5 / val["k_i"] + 0.5 / val["k_g"])
    q = (1 * U["k"]) * (1 * U["T"]) / (1 * U["x"])
    print(f"S2: k limits (ice, gas, grain) = {lims}; flux units {q.to('W/m^2').units}; "
          f"ice-grain 50/50: parallel {par:.4f}, series {ser:.4f} W/m/K (rel diff {(par-ser)/ser:.3e}); "
          f"ice-air 50/50: parallel {0.5*val['k_i']+0.5*val['k_a']:.4f}, series {1/(0.5/val['k_i']+0.5/val['k_a']):.4f}")


def check_s3():
    # enthalpy density, units of its two parts
    u1 = (1 * U["C"] * 1 * U["T"]).to("J/m^3")
    u2 = (1 * U["L"] * 1 * U["rho"]).to("J/m^3")
    # ice production rate equals the S014 water equation's: d/dt of psi rho_i phi
    mdot_014 = psi * rho_i * sp.diff(phi, t)
    latent = sp.diff(-L_sub * rho_i * psi * phi, t)
    ok = sp.simplify(latent + L_sub * mdot_014) == 0
    print(f"S3: units C (T-T_ref) -> {u1.units}, L rho_i psi phi -> {u2.units}; d_t(-L rho_i psi phi) = -L mdot (mdot of S013/S014): {ok}")


def check_s4():
    lhs = sp.diff(H, t)
    ok = sp.simplify(lhs - F0) == 0
    terms = {
        "C d_tT": (1 * U["C"]) * (1 * U["T"]) / (1 * U["t"]),
        "psi(C_i-C_a)(T-T_ref) d_t phi": (1 * U["C"]) * (1 * U["T"]) / (1 * U["t"]),
        "L rho_i psi d_t phi": (1 * U["L"]) * (1 * U["rho"]) / (1 * U["t"]),
        "div(k grad T)": (1 * U["k"]) * (1 * U["T"]) / (1 * U["x"]) ** 2,
    }
    s = "; ".join(f"{n} -> {q.to('J/m^3/s').units}" for n, q in terms.items())
    print(f"S4: d_t H - F0(expanded) = 0: {ok}; {s}")


def check_s5():
    # exact global conservation: periodic 1D cell, arbitrary smooth fields
    xx = sp.symbols("xx")
    Lc = 2 * sp.pi
    ps = (1 + sp.cos(xx)) / 2
    ph = (1 + sp.sin(2 * xx) / 2) / 2
    TT = sp.cos(3 * xx) + sp.sin(xx)
    kk = ps * ph * k_i + ps * (1 - ph) * k_a + (1 - ps) * k_g
    flux = kk * sp.diff(TT, xx)
    I = sp.simplify(sp.integrate(sp.diff(flux, xx), (xx, 0, Lc)))
    print(f"S5: integral over periodic cell of d_x(k d_x T) = {I} => d/dt int H dx = 0")


def check_s6():
    # tie to the S014 water equation: R_E + L R_r = alternative form with latent heat carried by vapor
    F1w = [psi * (1 - phi) * D_v(T) * g for g in grad(rho_v)]
    R_r = psi * rho_i * sp.diff(phi, t) + sp.diff(rho_v, t) - div(F1w)
    H_alt = C * Theta + L_sub * rho_v
    F1_alt = [F1[j] + L_sub * F1w[j] for j in range(3)]
    R_alt = sp.diff(H_alt, t) - div(F1_alt)
    ok = sp.simplify(sp.expand(R_E + L_sub * R_r - R_alt)) == 0
    print(f"S6: R_E + L R_r - [d_t(C(T-T_ref) + L rho_v) - div(k grad T + L psi(1-phi) D_v grad rho_v)] = 0: {ok}")


def check_s7():
    # sharp-interface limit: moving flat front, integrate across the interface
    n, v, Lw = sp.symbols("n v L_w", real=True)
    Phi = sp.Function("Phi")
    s_ = n - v * t
    phit = sp.diff(Phi(s_), t)
    # latent integrand with psi = 1: -L rho_i d_t phi, for the logistic front (ice at n < 0, gas at n > 0)
    e = sp.symbols("e", positive=True)
    prof = 1 / (1 + sp.exp((n - v * t) / e))
    integrand = sp.simplify(-L_sub * rho_i * sp.diff(prof, t))
    integral_latent = sp.simplify(sp.integrate(integrand.subs(t, 0), (n, -sp.oo, sp.oo)))
    ok_form = sp.simplify(phit + v * sp.Subs(sp.Derivative(Phi(sp.Symbol('s')), sp.Symbol('s')), sp.Symbol('s'), s_).doit()) == 0
    # R_E integrated: int C d_tT (O(eps), -> 0) + latent - [k dT/dn]_{ice}^{gas} = 0
    qi, qa = sp.symbols("dTdn_i dTdn_a")
    eq = integral_latent - (k_a * qa - k_i * qi)
    sol = sp.solve(eq, k_i * qi)
    jump = sp.simplify(k_i * qi - (k_a * qa + L_sub * rho_i * v))
    print(f"S7: d_t Phi(n - v t) = -v Phi': {ok_form}; integrated latent term = {integral_latent}; "
          f"k_i dT/dn|_i - (k_a dT/dn|_a + L rho_i v) on the solution: {sp.simplify(jump.subs(k_i*qi, k_a*qa + L_sub*rho_i*v))} "
          f"(K&P Eq. 8 with L_sg = rho_i L)")


def check_s8():
    # T row determined: C >= min over vertices of (psi, phi) in [0,1]^2
    num = {C_i: val["C_i"], C_a: val["C_a"], C_g: val["C_g"], k_i: val["k_i"], k_a: val["k_a"], k_g: val["k_g"]}
    verts = [(0, 0), (0, 1), (1, 0), (1, 1)]
    Cv = [float(C.subs({psi: a, phi: b}).subs(num)) for a, b in verts]
    kv = [float(k.subs({psi: a, phi: b}).subs(num)) for a, b in verts]
    # C, k bilinear in (psi, phi): extremes at vertices. Overshoot of phi below 0 at psi = 1:
    d_C = val["C_a"] / (val["C_i"] - val["C_a"])
    d_k = val["k_a"] / (val["k_i"] - val["k_a"])
    # current model blended rho*c becomes zero when blended rho = 0:
    d_rho = val["rho_a"] / (val["rho_i"] - val["rho_a"])
    # 1D Jacobian sample: shift*C*M + K, grain-pore-ice
    import numpy as np
    N = 400
    xs = np.linspace(-60e-6, 60e-6, N)
    h = xs[1] - xs[0]
    eps = val["eps"]
    ps = 1 / (1 + np.exp((xs + 20e-6) / eps * -1.0))  # grain on the left (psi=0), pore on the right
    ph = 1 / (1 + np.exp((xs - 20e-6) / eps))           # ice in the middle-left, gas on the right
    Cn = ps * ph * val["C_i"] + ps * (1 - ph) * val["C_a"] + (1 - ps) * val["C_g"]
    kn = ps * ph * val["k_i"] + ps * (1 - ph) * val["k_a"] + (1 - ps) * val["k_g"]
    a_s = 1.0
    km = 0.5 * (kn[1:] + kn[:-1])
    K = np.zeros((N, N))
    for i in range(N - 1):
        K[i, i] += km[i] / h**2; K[i + 1, i + 1] += km[i] / h**2
        K[i, i + 1] -= km[i] / h**2; K[i + 1, i] -= km[i] / h**2
    J = a_s * np.diag(Cn) + K
    ev = np.linalg.eigvalsh(J)
    print(f"S8: C at (psi,phi) vertices = {Cv} J/m^3/K, k = {kv} W/m/K; min C = {min(Cv):.1f} > 0, min k = {min(kv):.3f} > 0; "
          f"phi undershoot at which C = 0: {d_C:.3e}, k = 0: {d_k:.3e}; current blended rho = 0 at {d_rho:.3e}; "
          f"1D Jacobian (a_s = 1/s): min eig = {ev[0]:.4e} J/m^3/K/s, min C in sample = {Cn.min():.1f}")


def check_s9():
    print("S9: the energy equation contains no eps-dependent parameter: free symbols of R_E =",
          sorted(str(s) for s in R_E.free_symbols if s not in (x, y, z, t)))


def check_s10():
    # reduction at psi = 1 vs K&P Eq. 34 (Phi = 2 phi - 1, L_sg = rho_i L, C and kappa linear)
    Phi = 2 * phi - 1
    C_KP = C_i * (1 + Phi) / 2 + C_a * (1 - Phi) / 2
    k_KP = k_i * (1 + Phi) / 2 + k_a * (1 - Phi) / 2
    L_sg = rho_i * L_sub
    R_KP = C_KP * sp.diff(T, t) - div([k_KP * g for g in grad(T)]) - L_sg / 2 * sp.diff(Phi, t)
    R1 = R_E.subs(psi, 1).doit()
    d_KP = sp.simplify(sp.expand(R1 - R_KP))
    # vs Moure & Fu Eq. 31 (xi_T = 1, phi_a = 1 - phi, blended rho, c_p, K, latent rho(phi) L)
    c_i, c_a = C_i / rho_i, C_a / rho_a
    rho_bl = phi * rho_i + (1 - phi) * rho_a
    c_bl = phi * c_i + (1 - phi) * c_a
    phi_a = 1 - phi
    R_MF = rho_bl * c_bl * sp.diff(T, t) - div([k_KP * g for g in grad(T)]) + rho_bl * L_sub * sp.diff(phi_a, t)
    d_MF = sp.simplify(sp.expand(R1 - R_MF))
    target = (phi * (1 - phi) * (rho_i - rho_a) * (c_i - c_a) * sp.diff(T, t)
              + (C_i - C_a) * Theta * sp.diff(phi, t) - (1 - phi) * (rho_i - rho_a) * L_sub * sp.diff(phi, t))
    ok_MF = sp.simplify(sp.expand(d_MF - target)) == 0
    # relative sizes
    r_ref = val["C_i"] / (val["rho_i"] * val["L_sub"])
    r_lat = (val["rho_i"] - val["rho_a"]) / val["rho_i"]
    print(f"S10: R(psi=1) - R_KP34 = {d_KP}; R(psi=1) - R_MF31 = phi(1-phi)(rho_i-rho_a)(c_i-c_a) d_tT + (C_i-C_a)(T-T_ref) d_t phi - (1-phi)(rho_i-rho_a) L d_t phi: {ok_MF}; "
          f"(C_i-C_a)/(rho_i L) = {(val['C_i']-val['C_a'])/(val['rho_i']*val['L_sub']):.3e} per K; (rho_i-rho_a)/rho_i = {r_lat:.4f}")


def check_values():
    th = val["T0"] - val["T_abs0"]
    print(f"values: T0 in degC = {th:.2f}; rho_i L = {val['rho_i']*val['L_sub']:.4e} J/m^3")


if __name__ == "__main__":
    for f in [check_s1, check_s2, check_s3, check_s4, check_s5, check_s6, check_s7, check_s8, check_s9, check_s10, check_values]:
        f()
