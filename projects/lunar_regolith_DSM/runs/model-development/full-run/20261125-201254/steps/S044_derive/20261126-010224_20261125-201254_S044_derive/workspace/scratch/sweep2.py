import sys, os
sys.path.insert(0, os.path.dirname(__file__))
from sims import cap

out = open(os.path.join(os.path.dirname(__file__), "sweep2_out.txt"), "w")

def show(d):
    s = (f"theta={d['theta']:5.1f} xi={d['xi']:.2f} R={d['R']:4.1f} h={d['h']:.3f} -> theta_app={d['theta_app']:8.3f} "
         f"dtheta={d['theta_app']-d['theta']:+.3f} dcos={d['dcos']:+.5f} rho={d['rho']:.3f} "
         f"phi_wall_center={d['phi_wall_center']:.4f} gas_under={d['gas_under']:.2e} fit_rms={d['fit_rms']:.2e} n={d['npts']}")
    print(s); out.write(s + "\n"); out.flush()

# thin ice lens at 45 deg (theta0 = 60 so it spreads), fit above 3 xi + 2 W
show(cap(45, 0.5, R=30.0, h=0.25, theta0_deg=60, ycut=3.5, tfac=4.0))
show(cap(45, 1.0, R=30.0, h=0.25, theta0_deg=60, ycut=5.0, tfac=4.0))
