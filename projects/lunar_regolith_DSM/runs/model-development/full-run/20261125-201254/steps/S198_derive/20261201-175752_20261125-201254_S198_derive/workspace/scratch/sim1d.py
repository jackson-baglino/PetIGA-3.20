"""1D Galerkin IGA (p=2) model of the phi equation across a flat wall, nondimensional
(W = h = 1, tau_phi = 1, U_s = 0). Grain at n < 0, pore at n > 0."""
import numpy as np
from scipy.interpolate import BSpline
import scipy.linalg as sla

p = 2
dA = 1e-5   # delta_a
dW = 1e-6   # delta_w
EPSD = 2.5e-4


def build(ne=16, n0=-8.0, shift=0.0):
    h = 1.0
    xs = n0 + h * np.arange(ne + 1)
    t = np.r_[[xs[0]] * p, xs, [xs[-1]] * p]
    nb = len(t) - p - 1
    gq, gw = np.polynomial.legendre.leggauss(6)
    X, Wq = [], []
    for e in range(ne):
        a, b = xs[e], xs[e + 1]
        X.append(0.5 * (b - a) * gq + 0.5 * (a + b))
        Wq.append(0.5 * (b - a) * gw)
    X = np.concatenate(X); Wq = np.concatenate(Wq)
    N = np.zeros((nb, len(X))); dN = np.zeros((nb, len(X)))
    for k in range(nb):
        c = np.zeros(nb); c[k] = 1.0
        s = BSpline(t, c, p, extrapolate=False)
        N[k] = np.nan_to_num(s(X)); dN[k] = np.nan_to_num(s.derivative()(X))
    grev = np.array([t[k + 1:k + p + 1].mean() for k in range(nb)])
    pore = (grev > shift).astype(float)
    Pm = pore @ N; g = pore @ dN
    return dict(N=N, dN=dN, X=X, Wq=Wq, grev=grev, pore=pore, Pm=Pm, g=g, nb=nb)


def fields(G, c, kappa, use_w=True):
    N, dN, Pm, g = G['N'], G['dN'], G['Pm'], G['g']
    S = np.clip(Pm, 0, 1)
    phi = c @ N; dphi = c @ dN
    Ng = g ** 2 + dA ** 2
    pp = g ** 2 / Ng
    phiw = phi + (1 - S) * g * dphi / Ng if use_w else phi
    K = S + (1 - S) * (kappa * pp + EPSD * (1 - pp))
    return S, phi, dphi, phiw, K


def residual(G, c, cold, dt, kappa, cth, use_w=True):
    N, dN, Wq, g = G['N'], G['dN'], G['Wq'], G['g']
    S, phi, dphi, phiw, K = fields(G, c, kappa, use_w)
    phit = ((c - cold) @ N) / dt
    w = dW + (1 - dW) * S
    fdw = 2 * phiw * (1 - phiw) * (1 - 2 * phiw)
    Fwet = np.sqrt(2) * cth * phiw * (1 - phiw) * np.sqrt(g ** 2 + S ** 2 * dA ** 2)
    F0 = w * phit + S * fdw - Fwet
    F1 = K * dphi
    return N @ (Wq * F0) + dN @ (Wq * F1)


def jac(G, c, cold, dt, kappa, cth, use_w=True, e=1e-7):
    r0 = residual(G, c, cold, dt, kappa, cth, use_w)
    J = np.zeros((len(c), len(c)))
    for k in range(len(c)):
        cc = c.copy(); cc[k] += e
        J[:, k] = (residual(G, cc, cold, dt, kappa, cth, use_w) - r0) / e
    return r0, J


def step(G, c, dt, kappa, cth, use_w=True):
    cn = c.copy()
    for it in range(30):
        r, J = jac(G, cn, c, dt, kappa, cth, use_w)
        d = np.linalg.solve(J, -r)
        cn += d
        if np.max(np.abs(d)) < 1e-12:
            break
    return cn


def run(kappa, cth, use_w, c0, dt=0.05, T=20.0, G=None):
    G = G or build()
    S = np.clip(G['Pm'], 0, 1)
    c = c0.copy()
    stats = dict(gasmax=0.0, icemax_err=0.0, cmin=c.min(), cmax=c.max(), dwater_max=0.0)
    def counted(c):
        S_, phi, dphi, phiw, K = fields(G, c, kappa, use_w)
        return S_ * phiw
    ice0 = np.sum(G['Wq'] * counted(c))
    nsteps = int(round(T / dt))
    for i in range(nsteps):
        c = step(G, c, dt, kappa, cth, use_w)
        ice = counted(c)
        stats['gasmax'] = max(stats['gasmax'], np.max(S - ice))
        stats['icemax_err'] = max(stats['icemax_err'], np.max(ice - S))
        stats['cmin'] = min(stats['cmin'], c.min()); stats['cmax'] = max(stats['cmax'], c.max())
        stats['dwater_max'] = max(stats['dwater_max'], abs(np.sum(G['Wq'] * ice) - ice0))
    stats['dwater_final'] = np.sum(G['Wq'] * counted(c)) - ice0
    stats['c_final_grain'] = c[G['pore'] == 0].min()
    return stats, c


if __name__ == '__main__':
    G = build()
    pore = G['pore']
    for th in [20, 90, 160]:
        cth = np.cos(np.radians(th))
        for label, kappa, use_w in [('S180', 1.0, False), ('new k=1', 1.0, True), ('new k=10', 10.0, True), ('new k=100', 100.0, True)]:
            st, c = run(kappa, cth, use_w, pore.copy(), G=G)
            print(th, label, {k: float('%.3e' % v) for k, v in st.items()})
