import json, math, itertools
P = {k: v["value"] for k, v in json.load(open("inputs/parameters.json"))["parameters"].items()}
eps, tau, M, alpha = P["eps"], P["tau_sub"], P["M_sub"], P["alpha_src"]
d0, beta, rvs, ri, D = P["d0"], P["beta"], P["rho_vs"], P["rho_i"], P["D_v"]
a1 = 5 * math.sqrt(2) / 8
print("eps/(3 tau) =", eps / (3 * tau), "M_sub =", M)
print("lambda_code = alpha*tau =", alpha * tau)
hk = math.sqrt(2 * math.pi * P["m_w"] / (P["k_B"] * P["T0"])) / P["alpha_c"]
print("HK sqrt(2 pi m/(kT))/alpha_c =", hk, "beta =", beta)
lam = alpha * tau
for cW in [1 / math.sqrt(2), 1, math.sqrt(2), 2, 2 * math.sqrt(2)]:
    W = cW * eps
    for name, dd in [("d0", d0), ("d0'", d0 * rvs / ri)]:
        for k in [1, 2, 4, 8, 16]:
            # lambda_KP = alpha*tau/k
            lk = lam / k
            dpred = a1 * W / lk
            print(f"cW={cW:.3f} k={k:2d} {name}: a1 W/lambda = {dpred:.4e} vs {dd:.4e} ratio {dpred/dd:.4f}")
# beta' check: tau/(W lambda) for candidates
for cW in [1 / math.sqrt(2), 1, math.sqrt(2), 2]:
    W = cW * eps
    for k in [1, 2, 4, 8]:
        lk = lam / k
        b0 = a1 * tau / (W * lk)
        print(f"cW={cW:.3f} k={k} a1 tau/(W lam) = {b0:.4e}; beta={beta:.4e}; beta rvs/ri={beta*rvs/ri:.4e}; W/D={W/D:.4e}")
