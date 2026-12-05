import numpy as np
from explore3 import setup, phi_e, dw, da

def run(theta, eps_d, dt, T=50.0, nj=30, j0=8, ext=True):
    xs, ws, B, dB, m, S, g = setup(nj, j0)
    w = dw + (1-dw)*S
    p = g**2/(g**2 + da**2)
    K = S + ((1-S)*p + eps_d*(1-S)*(1-p) if ext else 0.0)   # 1D: I - P = 1 - p
    c = np.cos(np.radians(theta)); G = np.sqrt(g**2 + S**2*da**2)
    Kmat = (dB*ws*K) @ dB.T
    phi = m.copy()
    lo, hi = 0.0, 1.0
    for k in range(int(round(T/dt))):
        old = phi.copy()
        for it in range(30):
            ph = phi @ B; pho = old @ B
            f = 2*ph*(1-ph)*(1-2*ph); fp = 2*(1 - 6*ph + 6*ph**2)
            wet = np.sqrt(2)*c*ph*(1-ph)*G; wetp = np.sqrt(2)*c*(1-2*ph)*G
            R = B @ (ws*(w*(ph - pho)/dt + S*f - wet)) + Kmat @ phi
            J = (B*ws*(w/dt + S*fp - wetp)) @ B.T + Kmat
            d = np.linalg.solve(J, R); phi = phi - d
            if np.abs(d).max() < 1e-13: break
        lo = min(lo, phi.min()); hi = max(hi, phi.max())
    ph = phi @ B; fg = w - phi_e(ph, S); band = (S > 0) & (S < 1)
    return dict(min_ctrl=round(lo, 6), max_ctrl=round(hi, 6), gas_max=float(fg[band].max()), deep=phi[:j0].round(4).tolist())

if __name__ == "__main__":
    for th in [20, 160]:
        for dt in [0.05, 1.0]:
            print(th, dt, "band-only (eps_d=0):", run(th, 0.0, dt))
            for ed in [1e-2, 1e-3]:
                print(th, dt, "eps_d", ed, run(th, ed, dt))
