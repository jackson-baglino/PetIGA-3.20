import numpy as np
import sim1d as M
import sim1d_c as C

G = M.build()
pore = G['pore']
for th in [20, 90, 160]:
    cth = np.cos(np.radians(th))
    for m in [50, 1000]:
        for dt in [0.02, 1.0]:
            out, cmin, cmax, c = C.run(G, m, cth, pore.copy(), dt=dt, T=10.0)
            f = lambda d: {k: float('%.2e' % v) for k, v in d.items()}
            print(th, 'm', m, 'dt', dt, 'controls [%.5f, %.5f]' % (cmin, cmax), 'phi:', f(out[False]), '| phi_w:', f(out[True]))
