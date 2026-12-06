import sys
sys.path.insert(0, "scratch")
from tw import *

eb = P["eps"]
beta = P["beta"]
r = P["k_i"] / P["k_a"]
I = I_k(r)
print("I(r) =", I, " r =", r)
for heat in (False, True):
    for name, fn in (("S015", tau_S015), ("new", lambda e: tau_new(e, heat))):
        for fac in (1.0, 0.5):
            eps = eb * fac
            lam, tau = fn(eps)
            for h in (0.05, 0.025):
                o = solve(eps, tau, lam, heat=heat, h=h, eps_b=eb)
                m = o["m"]
                pred = P["a1"] * tau / (eps * lam) + m * eps * r * I * (o["G_i"] - o["G_a"]) / o["v"]
                print(f"heat={heat} tau={name} eps/eps_b={fac} h={h}: its={o['its']} lam*u={o['lamu']:.2e} "
                      f"beta_eff/beta-1={o['beta_eff']/beta-1:+.3e}  pred/beta-1={pred/beta-1:+.3e}  "
                      f"G_a={o['G_a']:.3e} G_i={o['G_i']:.3e} v={o['v']:.3e}")
