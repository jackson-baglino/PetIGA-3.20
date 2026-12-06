import json, math
import numpy, sympy
try:
    import scipy, scipy.sparse
    print("scipy", scipy.__version__)
except Exception as e:
    print("no scipy", e)
try:
    import pint
    print("pint", pint.__version__)
except Exception as e:
    print("no pint", e)
P = {k: v["value"] for k, v in json.load(open("inputs/parameters.json"))["parameters"].items()}
T0 = P["T0"]
K0, K2, K3, K4, K5 = [P["ashrae_K%d" % i] for i in (0, 2, 3, 4, 5)]
dlnX = -K0 / T0**2 + K2 + 2 * K3 * T0 + 3 * K4 * T0**2 + K5 / T0
r0 = P["rho_vs"]; rab = P["rho_a"] * P["b_vs"]
drho = r0 * (rab + r0) / rab * dlnX
print("dlnp/dT", dlnX, "drho_vs/dT", drho, "CC L/(Rv T^2)", P["L_sub"] / (P["R_v"] * T0**2))
eps = P["eps"]; beta = P["beta"]; Dv = P["D_v"]
print("a1 a2 eps/(Dv beta)", 5 * 0.1581 * eps / (Dv * beta))
Dh = 0.5 * (P["k_i"] / P["C_i"] + P["k_a"] / P["C_a"])
print("a1 a2 eps/(Dh beta)", 5 * 0.1581 * eps / (Dh * beta))
print("rho_vs' L eps/(k_a beta)", drho * P["L_sub"] * eps / (P["k_a"] * beta))
print("rho_vs' L eps/(k_i beta)", drho * P["L_sub"] * eps / (P["k_i"] * beta))
