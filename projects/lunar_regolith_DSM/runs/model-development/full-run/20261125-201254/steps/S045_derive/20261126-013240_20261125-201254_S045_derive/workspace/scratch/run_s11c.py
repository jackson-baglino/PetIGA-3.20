import sys, os, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import check
t0 = time.time()
cases = [(135, 10.0, 1.0, 0.125), (135, 10.0, 0.5, 0.125), (135, 10.0, 0.0, 0.125),
         (45, 6.0, 0.0, 0.25), (45, 6.0, 0.5, 0.25), (45, 6.0, 1.0, 0.25),
         (45, 6.0, 1.0, 0.125), (45, 6.0, 0.5, 0.125), (45, 6.0, 0.0, 0.125)]
for deg, Hc, xi, h in cases:
    R = max(Hc/(1 - np.cos(np.deg2rad(deg))), 12.0)
    ang, half, R, dm = check.cap_angle(deg, xi, h=h, Hcap=Hc, tend=0.5*R**2 + 250)
    print('theta=%d R=%.1f xi=%.2f h=%.3f: %.3f (half %.3f) dcos %+.4f  [%.0f s]' %
          (deg, R, xi, h, ang, half, np.cos(np.deg2rad(ang)) - np.cos(np.deg2rad(deg)), time.time() - t0), flush=True)
