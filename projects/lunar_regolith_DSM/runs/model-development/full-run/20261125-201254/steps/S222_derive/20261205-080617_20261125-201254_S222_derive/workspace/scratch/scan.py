import sys
import numpy as np
sys.path.insert(0, 'scratch')
from check import profile, k_of, d_a


def run(theta_deg, gu, d0, T, h=0.05, Lp=30.0, report=()):
    s = np.arange(-4.0, Lp + h/2, h)
    P, dP = profile(s)
    sm = 0.5*(s[1:] + s[:-1])
    Pm, dPm = profile(sm)
    km = k_of(Pm, dPm)
    ct_ = np.cos(np.radians(theta_deg))
    wn = np.sqrt(dP**2 + P**2*d_a**2)
    ph = 0.5*(1 + np.tanh((s - 1 - d0)/np.sqrt(2)))
    dt = 0.2*h*h
    out = []
    t = 0.0
    marks = sorted(report)
    k = 0
    while t < T - 1e-12:
        fl = km*np.diff(ph)/h
        div = np.zeros_like(ph)
        div[1:-1] = (fl[1:] - fl[:-1])/h
        div[0] = fl[0]/h*2
        div[-1] = -fl[-1]/h*2
        loc = P*2*ph*(1-ph)*(1-2*ph) - P*gu*30*ph**2*(1-ph)**2 - np.sqrt(2)*ct_*ph*(1-ph)*wn
        rate = div - loc
        ph = ph + dt*rate
        t += dt
        if k < len(marks) and t >= marks[k] - 1e-9:
            gas = np.trapezoid(P*(1-ph), s)
            # interface position (phi = 1/2) in the pore
            idx = np.where((ph[:-1] < 0.5) & (ph[1:] >= 0.5) & (s[:-1] > 0))[0]
            pos = s[idx[-1]] - 1 if len(idx) else float('nan')
            pore = s > 2
            out.append((marks[k], gas, pos, np.abs(rate[pore]).max()))
            k += 1
    return out


if __name__ == '__main__':
    for th in [120, 140, 150, 160]:
        for gu in [0.0, 2.7e-3]:
            res = run(th, gu, 1.0, 400.0, report=(100, 200, 400))
            print('theta %d lambdaU %.1e:' % (th, gu), '; '.join('t=%d gas=%.4f W pos=%.3f W max|phi_t|=%.1e' % r for r in res))
    res = run(160, 0.0, 1.0, 200.0, h=0.025, report=(100, 200))
    print('h=W/40, theta 160, lambdaU 0:', '; '.join('t=%d gas=%.4f W pos=%.3f W max|phi_t|=%.1e' % r for r in res))
    res = run(90, 0.0, 3.0, 400.0, report=(100, 200, 400))
    print('theta 90 lambdaU 0 d0=3:', '; '.join('t=%d gas=%.4f W pos=%.3f W max|phi_t|=%.1e' % r for r in res))
