"""S180 phi dynamics (local terms in phi), counted/stored ice in phi_w (normal extrapolation)
versus phi (S180). Relaxation weight w = dW + (1 - dW) S^m."""
import numpy as np
import sim1d as M


def make_res(m):
    def residual(G, c, cold, dt, kappa, cth, use_w=False):
        N, dN, Wq, g = G['N'], G['dN'], G['Wq'], G['g']
        S, phi, dphi, phiw, K = M.fields(G, c, kappa, False)
        phit = ((c - cold) @ N) / dt
        w = M.dW + (1 - M.dW) * S ** m
        fdw = 2 * phi * (1 - phi) * (1 - 2 * phi)
        Fwet = np.sqrt(2) * cth * phi * (1 - phi) * np.sqrt(g ** 2 + S ** 2 * M.dA ** 2)
        return N @ (Wq * (w * phit + S * fdw - Fwet)) + dN @ (Wq * K * dphi)
    return residual


def run(G, m, cth, c0, dt=0.02, T=10.0):
    M.residual = make_res(m)
    S = np.clip(G['Pm'], 0, 1)
    c = c0.copy()
    def cnt(c, w):
        S_, phi, dphi, phiw, K = M.fields(G, c, 1.0, True)
        return S_ * (phiw if w else phi)
    out = {}
    for w in (False, True):
        out[w] = dict(gas=np.max(S - cnt(c, w)), over=np.max(cnt(c, w) - S), dwat=0.0)
    i0 = {w: np.sum(G['Wq'] * cnt(c, w)) for w in (False, True)}
    cmin, cmax = c.min(), c.max()
    for i in range(int(round(T / dt))):
        c = M.step(G, c, dt, 1.0, cth, False)
        cmin = min(cmin, c.min()); cmax = max(cmax, c.max())
        for w in (False, True):
            q = cnt(c, w)
            out[w]['gas'] = max(out[w]['gas'], np.max(S - q))
            out[w]['over'] = max(out[w]['over'], np.max(q - S))
            out[w]['dwat'] = max(out[w]['dwat'], abs(np.sum(G['Wq'] * q) - i0[w]))
    for w in (False, True):
        out[w]['final'] = np.sum(G['Wq'] * cnt(c, w)) - i0[w]
    return out, cmin, cmax, c


if __name__ == '__main__':
    G = M.build()
    pore = G['pore']
    for th in [20, 90, 160]:
        cth = np.cos(np.radians(th))
        for m in [1, 4, 12]:
            out, cmin, cmax, c = run(G, m, cth, pore.copy())
            f = lambda d: {k: float('%.2e' % v) for k, v in d.items()}
            print(th, 'm', m, 'controls [%.4f, %.4f]' % (cmin, cmax), 'count phi:', f(out[False]), '| count phi_w:', f(out[True]))
