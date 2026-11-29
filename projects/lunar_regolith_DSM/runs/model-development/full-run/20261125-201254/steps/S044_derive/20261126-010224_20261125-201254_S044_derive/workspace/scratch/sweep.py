import sys, os
sys.path.insert(0, os.path.dirname(__file__))
from sims import cap
import numpy as np

out = open(os.path.join(os.path.dirname(__file__), "sweep_out.txt"), "w")

def show(d):
    s = (f"theta={d['theta']:5.1f} xi={d['xi']:.2f} R={d['R']:4.1f} h={d['h']:.3f} -> theta_app={d['theta_app']:8.3f} "
         f"dtheta={d['theta_app']-d['theta']:+.3f} dcos={d['dcos']:+.5f} rho={d['rho']:.3f} "
         f"phi_wall_center={d['phi_wall_center']:.4f} gas_under={d['gas_under']:.2e} fit_rms={d['fit_rms']:.2e} n={d['npts']}")
    print(s); out.write(s + "\n"); out.flush()

for th in [90, 135, 160]:
    for xi in [0.5, 1.0, 2.0]:
        show(cap(th, xi, h=0.25))
for R in [10.0, 20.0, 30.0]:
    show(cap(160, 1.0, R=R, h=0.25))
show(cap(160, 2.0, R=30.0, h=0.25))
show(cap(135, 1.0, h=0.125, R=15.0))
