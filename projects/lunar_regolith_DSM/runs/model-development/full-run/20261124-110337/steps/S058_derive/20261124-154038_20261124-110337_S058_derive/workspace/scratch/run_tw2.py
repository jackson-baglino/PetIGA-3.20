import sys
sys.path.insert(0, "scratch")
from tw import *

eb = P["eps"]; beta = P["beta"]
print("resolution: fixed physical mesh spacing H, eps and eps/2 (new tau, heat on)")
for H_over_eb in (0.25, 0.5, 1.0):
    for fac in (1.0, 0.5):
        eps = eb * fac
        lam, tau = tau_new(eps)
        h = H_over_eb / fac
        o = solve(eps, tau, lam, heat=True, h=h, eps_b=eb, Sg=48.0 if fac == 1 else 96.0, Si=16.0)
        print(f"  H/eps_b={H_over_eb} eps/eps_b={fac} h/eps={h}: beta_eff/beta-1={o['beta_eff']/beta-1:+.3e}")
print("drive: lambda u_inf at base eps")
for lamu in (1e-3, 1e-1, 1.0):
    for fac in (1.0, 0.5):
        eps = eb * fac
        lam, tau = tau_new(eps)
        o = solve(eps, tau, lam, heat=True, h=0.025, eps_b=eb, lamu=lamu)
        print(f"  lam_b u_inf={lamu} eps/eps_b={fac}: lam*u={o['lamu']:.2e} beta_eff/beta-1={o['beta_eff']/beta-1:+.3e}")
