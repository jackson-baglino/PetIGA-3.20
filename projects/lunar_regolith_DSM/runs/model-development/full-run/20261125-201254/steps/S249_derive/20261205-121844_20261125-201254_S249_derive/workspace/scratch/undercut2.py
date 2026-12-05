import sys, numpy as np
sys.path.insert(0, 'scratch')
from undercut import build, h_m
out = open('scratch/undercut2_out.txt', 'w')
def P(*a):
    print(*a, file=out); out.flush()
for alpha in [1.0, 1e-3]:
    for variant in ['S202', 'S230']:
        for wedge in [False, True]:
            m, U0 = build(variant, wedge=wedge, q_mode='nodal', alpha_c=alpha)
            n = m.nc
            P('==', variant, 'wedge' if wedge else 'no wedge', 'alpha', alpha, 'tau %.3e' % m.C['tauS'],
              'q-rel resid max %.2e' % np.abs(m.residual(U0, U0, 1.0, parts=True)['F0q']).max())
            for dt in [1e-2*m.C['tauS'], 1e-4*m.C['tauS'], 1e-6*m.C['tauS'], 1e-8*m.C['tauS']]:
                r = m.step(U0, dt, reject_out=False, maxit=30)
                b = m.bounds_ok(r['U'])
                last = r['hist'][-1]
                P('  dt/tau %.0e conv %s it %d %s | phi[%.3e, %.6f] q[%.3e, %.4f] rv/rvs[%.3e, %.3e] | last res %s' % (
                    dt/m.C['tauS'], r['conv'], r['it'], r.get('why', ''), b['phi'][0], b['phi'][1], b['q'][0], b['q'][1],
                    b['rv'][0]/m.C['rvs'], b['rv'][1]/m.C['rvs'], ['%.1e' % x for x in last]))
out.close()
