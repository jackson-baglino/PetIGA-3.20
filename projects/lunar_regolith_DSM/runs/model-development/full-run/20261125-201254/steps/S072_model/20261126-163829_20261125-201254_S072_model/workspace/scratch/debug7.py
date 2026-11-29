import sys, random, math
exec(open("scratch/check.py").read().split('if __name__ == "__main__":')[0])
ns = param_values(temp0=-40.0)
st = {"psi_s": 0.7, "phi": 0.4, "rho_v": 1e-4, "T": -40.3, "dphi": 0.0}
rates = {"phi_t": 0.0, "rho_v_t": 0.0, "T_t": 1.0}
def stor(dt):
    s2 = dict(st); s2["phi"] += dt * rates["phi_t"]; s2["rho_v"] += dt * rates["rho_v_t"]; s2["T"] += dt * rates["T_t"]
    n = state_ns(ns, s2)
    return n["C_vol"] * (s2["T"] - ns["temp0"]) + ns["L_sub"] * n["w"] * n["a_g"] * s2["rho_v"], n
for dt in [1e-2, 1e-4, 1e-6]:
    (e1, n1), (e0, n0) = stor(dt), stor(-dt)
    s3 = dict(st); s3.update(rates); n = state_ns(ns, s3)
    print(dt, -(e1 - e0) / (2 * dt), eval(M["equations"]["T"]["F0"], {}, n), n1["C_vol"] - n0["C_vol"], n1["w"] - n0["w"], n["C_g"], n1["C_g"])
