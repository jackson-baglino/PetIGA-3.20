import sys
sys.path.insert(0, "scratch")
from check import *

rng = np.random.default_rng(5)
for _ in range(200):
    S = rng.random()
    if rng.random() < 0.3:
        S = rng.choice([0.0, dw / 2, dw, 1 - dw / 2, 1.0])
    p0 = rng.random(); A = rng.random() * 3 * dw + rng.random() * 0.1 * (rng.random() < 0.5)
    om = 3.0; t = 0.37
    phv = p0 + A * np.sin(om * t)
    if not (0 < phv < 1):
        continue
    phit = A * om * np.cos(om * t)
    _, w, sig, a, ws, lam, kap = parts(S)
    rv = 1e-4 * (1 + 0.3 * np.sin(2 * t)); rvt = 1e-4 * 0.6 * np.cos(2 * t)
    hh = 1e-7
    m = lambda t: rho_i * phi_e(np.clip(p0 + A*np.sin(om*t), 0, 1), S) + 1e-4*(1+0.3*np.sin(2*t)) * w * a_s(np.clip(p0 + A*np.sin(om*t), 0, 1), S)
    dmf = (m(t + hh) - m(t - hh)) / (2 * hh)
    d = dphi_e(phv, S)
    dm = (rho_i - (1 - da) * rv) * d * phit + w * a_s(phv, S) * rvt
    sc = abs(rho_i * d * phit) + abs(w * rvt)
    if abs(dmf - dm) / sc > 1e-3:
        print(S, phv, A, a, phv - a, d, dm, dmf, sc)
