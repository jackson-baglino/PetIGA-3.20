import sys, os, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import check
t0 = time.time()
for deg in (45, 135):
    for xi in (0.0, 0.5, 1.0):
        for h in (0.5, 0.25):
            for tf in (1.0, 3.0):
                R = max(10/(1 - np.cos(np.deg2rad(deg))), 12.0)
                ang, half, R, dm = check.cap_angle(deg, xi, h=h, tend=tf*R**2 + 300)
                print('theta=%d xi=%.2f h=%.2f tend=%.0f: %.2f (half %.2f)' % (deg, xi, h, tf*R**2 + 300, ang, half),
                      flush=True)
print('elapsed', time.time() - t0)
