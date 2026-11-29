import numpy as np
import sys
sys.path.insert(0, 'scratch')
from check import g_a_num, DELTA_A
rng = np.random.default_rng(16)
n = 0
for _ in range(20000):
    p0, p1 = rng.uniform(-0.1, 1.1, 2)
    q0, q1 = rng.uniform(0, 5e-3, 2)
    G0, G1 = g_a_num(p0), g_a_num(p1)
    gp1 = -1.0 if (1 - p1 < 1) and (1 - p1 > DELTA_A) else 0.0
    P = (G1 - G0) * (q1 - q0) + q1 * (gp1 * (p1 - p0) - (G1 - G0))
    K = 1.0 if any(min(p0, p1) < kk < max(p0, p1) for kk in [0.0, 1 - DELTA_A]) else 0.0
    B = abs(p1 - p0) * (abs(q1 - q0) + q1 * K)
    if not abs(P) <= B * (1 + 1e-12) + 1e-30:
        n += 1
        if n < 6:
            print(p0, p1, q0, q1, G0, G1, gp1, P, B, K)
print('fails', n)
