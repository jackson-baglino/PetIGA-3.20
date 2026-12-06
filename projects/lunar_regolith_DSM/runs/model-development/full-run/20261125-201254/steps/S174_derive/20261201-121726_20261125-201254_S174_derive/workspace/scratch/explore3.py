import numpy as np

dw, da = 1e-6, 1e-5
def N0(x):
    return np.where((x >= 0) & (x < 1), x**2/2, np.where((x >= 1) & (x < 2), (-2*x**2 + 6*x - 3)/2, np.where((x >= 2) & (x < 3), (3-x)**2/2, 0.0)))
def dN0(x):
    return np.where((x >= 0) & (x < 1), x, np.where((x >= 1) & (x < 2), -2*x + 3, np.where((x >= 2) & (x < 3), -(3-x), 0.0)))

def phi_e(phi, S):
    sig = np.maximum(S, dw); w = dw + (1-dw)*S
    lam = w/(dw + (1-dw)*sig); kap = (1-dw)*(1-sig)/(1-sig+dw/2); a = sig - dw
    r = np.minimum(np.maximum(phi - a, 0), dw)
    return lam*(phi - kap*(r**2/(2*dw) + np.maximum(phi - a - dw, 0)))

def setup(nj=30, j0=8):
    # controls j = 0..nj-1, basis N0(x - j + 2) so control j peaks near x=j-0.5 ; domain x in [0, nj-2]
    gp, gw = np.polynomial.legendre.leggauss(4)
    xs = []; ws = []
    for e in range(nj - 2):
        xs.append(e + (gp+1)/2); ws.append(gw/2)
    xs = np.concatenate(xs); ws = np.concatenate(ws)
    B = np.array([N0(xs - j + 2) for j in range(nj)])   # (nj, nq)
    dB = np.array([dN0(xs - j + 2) for j in range(nj)])
    m = (np.arange(nj) >= j0).astype(float)
    S = m @ B; g = m @ dB
    return xs, ws, B, dB, m, S, g

def run(theta, ext, ice=True, T=400.0, dt=0.05, le=1.0, nj=30, j0=8):
    xs, ws, B, dB, m, S, g = setup(nj, j0)
    w = dw + (1-dw)*S
    p = g**2/(g**2 + da**2)
    K = S + (le**2*(1-S)*p if ext else 0.0)
    c = np.cos(np.radians(theta)); G = np.sqrt(g**2 + S**2*da**2)
    Kmat = (dB*ws*K) @ dB.T
    phi = m.copy() if ice else np.zeros(nj)          # fill 0 at grain controls (S164 from_contract)
    for k in range(int(T/dt)):
        old = phi.copy()
        for it in range(10):
            ph = phi @ B; pho = old @ B
            f = 2*ph*(1-ph)*(1-2*ph); fp = 2*(1 - 6*ph + 6*ph**2)
            wet = np.sqrt(2)*c*ph*(1-ph)*G; wetp = np.sqrt(2)*c*(1-2*ph)*G
            R = B @ (ws*(w*(ph - pho)/dt + S*f - wet)) + Kmat @ phi
            J = (B*ws*(w/dt + S*fp - wetp)) @ B.T + Kmat
            d = np.linalg.solve(J, R)
            phi = phi - d
            if np.abs(d).max() < 1e-13: break
    ph = phi @ B
    fe = phi_e(ph, S); fg = w - fe
    band = (S > 0) & (S < 1)
    if ice:
        return dict(gas_max=fg[band].max(), gas_int=np.sum((ws*fg)[band]), grain_ctrl=phi[j0-3:j0].round(6).tolist())
    return dict(ice_max=fe[band].max(), ice_int=np.sum((ws*fe)[band]), grain_ctrl=phi[j0-3:j0].round(6).tolist())

if __name__ == "__main__":
    for th in [20, 90, 160]:
        print(th, "ICE noext", run(th, False))
        print(th, "ICE ext  ", run(th, True))
        print(th, "GAS ext  ", run(th, True, ice=False))
