"""Arithmetic behind every expected value (units SI unless stated)."""
import json
import numpy as np

P = {k: v["value"] for k, v in json.load(open("inputs/parameters.json"))["parameters"].items()}
rho_i, rho_vs, D, d0, beta, eps = P["rho_i"], P["rho_vs"], P["D_v"], P["d0"], P["beta"], P["eps"]

# 1. saturation density formula (pplib / RhoVS_I) vs parameters.json
_K = (-0.5865e4, 0.2224e2, 0.1375e-1, -0.3403e-4, 0.2697e-7, 0.6918)
def rvs(T_C, rho_air=1.341):
    T = T_C + 273.15
    Pv = np.exp(_K[0] / T + _K[1] + _K[2] * T + _K[3] * T ** 2 + _K[4] * T ** 3 + _K[5] * np.log(T))
    return rho_air * 0.62 * Pv / (101325.0 - Pv)
print("rho_vs formula", rvs(-20.0), "param", rho_vs, "rel diff", rvs(-20.0) / rho_vs - 1)
h = 1e-4
print("dln rho_vs/dT [1/K]", (np.log(rvs(-20 + h)) - np.log(rvs(-20 - h))) / (2 * h))

# 2. Hertz-Knudsen: beta' = beta0 rho_vs/rho_i ; beta0 = 1/(alpha sqrt(kT/2pi m)) * rho_i/rho_vs
kB, m = 1.380649e-23, 18.01528 * 1.66053907e-27
vth = np.sqrt(kB * 253.15 / (2 * np.pi * m))
print("sqrt(kT/2pi m) [m/s]", vth, " 1/(alpha vth) =", 1 / (1e-3 * vth), " beta' param", beta)
print("beta0 = rho_i beta'/rho_vs", rho_i * beta / rho_vs, " (-beta_sub0 7.9408e6)")

# 3. F1: flat front, quasi-steady: v = (rho_inf - rho_vs)/(rho_i (beta' + l/D))
sig = 0.01
drho = sig * rho_vs
L, s0 = 140e-6, 20e-6
def v_of(l):
    return drho / (rho_i * (beta + l / D))
print("F1 drho", drho, "rho_inf", rho_vs * (1 + sig))
for l in (120e-6, 100e-6, 80e-6):
    print(f"  l={l*1e6:.0f} um R={beta + l/D:.4f} s/m v={v_of(l):.4e} m/s")
# integrate ds/dt = v(L - s)
t, s, dt = 0.0, s0, 10.0
while t < 6e4:
    s += dt * v_of(L - s); t += dt
print("  s(6e4 s) =", s * 1e6, "um; l =", (L - s) * 1e6)
print("  Peclet v l/D at l=120um", v_of(120e-6) * 120e-6 / D, "  vapor diffusion time l^2/D", (120e-6) ** 2 / D, "s")
print("  bugs: beta doubled ->", v_of(100e-6) / (drho / (rho_i * (2 * beta + 100e-6 / D))),
      " D doubled ->", (drho / (rho_i * (beta + 100e-6 / (2 * D)))) / v_of(100e-6),
      " no kinetics ->", (drho / (rho_i * (100e-6 / D))) / v_of(100e-6))
q_lat = 2.83e6 * rho_i * v_of(120e-6)
print("  latent heat flux", q_lat, "W/m2; dT across 20 um ice", q_lat * 20e-6 / 2.29, "K")

# 4. K1 series: linear-mixing diffuse error, three widths, k_g = 1.7
ka, kg = P["k_a"], P["k_g"]
def layer(s, a, b, w):
    return 0.5 * (np.tanh((s - a) / (2 * w)) - np.tanh((s - b) / (2 * w)))
x = np.linspace(0, 100e-6, 2000001)
sharp_s = 1 / (0.5 / ka + 0.5 / kg)
sharp_p = 0.5 * ka + 0.5 * kg
print("K1 sharp series", sharp_s, "parallel", sharp_p, " k_s/k_g", sharp_s / kg)
errs = {}
for w in (1e-6, 0.5e-6, 0.25e-6):
    psi = layer(x, 25e-6, 75e-6, w)
    for name, k in (("linear", psi * ka + (1 - psi) * kg),
                    ("harmonic", 1 / (psi / ka + (1 - psi) / kg)),
                    ("psi^1.5", psi ** 1.5 * ka + (1 - psi ** 1.5) * kg)):
        ks = 100e-6 / np.trapezoid(1 / k, x)
        kp = np.trapezoid(k, x) / 100e-6
        errs.setdefault(name, []).append(ks / sharp_s - 1)
        print(f"  w={w*1e6:.2f} {name:9s} series err {ks/sharp_s-1:+.5f}  parallel err {kp/sharp_p-1:+.5f}")
for name, e in errs.items():
    e1, e2, e4 = e
    p = np.log2((e1 - e2) / (e2 - e4)) if (e2 - e4) != 0 else np.nan
    ex = e4 + (e4 - e2) / (2 ** p - 1) if np.isfinite(p) else e4
    print(f"  {name}: observed order {p:.3f}, extrapolated err {ex:+.5f}")

# 5. D1: series leak for D ~ psi (linear), grain [30,70] um
for w in (1e-6, 0.5e-6):
    psi = layer(x, -1e-3, 30e-6, w) + layer(x, 70e-6, 1e-3, w)
    print(f"D1 series leak J/J_free (D ~ psi), w={w*1e6}: {100e-6/np.trapezoid(1/np.maximum(psi,1e-300), x):.3e}",
          " with floor 1e-3:", 100e-6 / np.trapezoid(1 / (psi + 1e-3), x))

# 6. GT1
for R in (5e-6, 10e-6):
    Req = np.sqrt(R ** 2 + np.pi ** 2 * eps ** 2 / 3)
    print(f"GT1 R={R*1e6} um: d0/R={d0/R:.4e}  drho={rho_vs*d0/R:.3e} kg/m3  R_area/R_half={Req/R:.4f}")

# 7. W1: box 20x20 um, grain disk (10,10) R 5, ice disk (5.5,10) R 3 times psi
n = 801
g = np.linspace(0, 20e-6, n)
X, Y = np.meshgrid(g, g, indexing="ij")
rg = np.hypot(X - 10e-6, Y - 10e-6)
psi = 0.5 * (1 + np.tanh((rg - 5e-6) / (2 * 0.5e-6)))
ri = np.hypot(X - 5.5e-6, Y - 10e-6)
ice = psi * 0.5 * (1 - np.tanh((ri - 3e-6) / (2 * eps)))
dA = (g[1] - g[0]) ** 2
A_ice, A_gas = ice.sum() * dA, (psi - ice).sum() * dA
dvap = 0.8 * rho_vs * A_gas
print("W1 A_ice um2", A_ice * 1e12, "A_gas um2", A_gas * 1e12, "dvap kg/m", dvap,
      "ice frac change", dvap / rho_i / A_ice)
print("   7-digit print resolution of int_ice relative to dvap:", rho_i * 5e-8 * A_ice / dvap)
C = ice * P["C_i"] + (psi - ice) * P["C_a"] + (1 - psi) * P["C_g"]
print("   cooling dT", 2.83e6 * dvap / (C.sum() * dA), "K")
print("   kinetic exchange time A_gas/P * beta'", A_gas / (np.pi * 3e-6) * beta, "s")
