import numpy as np
import sim1d as M

# variant: relaxation weight w = dW + (1 - dW) S^m
orig_res = M.residual

def make_res(m):
    def residual(G, c, cold, dt, kappa, cth, use_w=True):
        N, dN, Wq, g = G['N'], G['dN'], G['Wq'], G['g']
        S, phi, dphi, phiw, K = M.fields(G, c, kappa, use_w)
        phit = ((c - cold) @ N) / dt
        w = M.dW + (1 - M.dW) * S ** m
        fdw = 2 * phiw * (1 - phiw) * (1 - 2 * phiw)
        Fwet = np.sqrt(2) * cth * phiw * (1 - phiw) * np.sqrt(g ** 2 + S ** 2 * M.dA ** 2)
        return N @ (Wq * (w * phit + S * fdw - Fwet)) + dN @ (Wq * K * dphi)
    return residual

G = M.build()
pore = G['pore']
for th in [20, 160]:
    cth = np.cos(np.radians(th))
    for m in [1, 4, 12]:
        M.residual = make_res(m)
        for kappa, use_w in [(1.0, False), (1.0, True)]:
            st, c = M.run(kappa, cth, use_w, pore.copy(), dt=0.02, T=10.0, G=G)
            print(th, 'm', m, 'k', kappa, 'phiw' if use_w else 'phi', {k: float('%.3e' % v) for k, v in st.items()})
