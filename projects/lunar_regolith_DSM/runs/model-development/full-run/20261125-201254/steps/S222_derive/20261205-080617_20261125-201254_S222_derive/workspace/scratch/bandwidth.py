import sys
import numpy as np
sys.path.insert(0, 'scratch')
from check import profile, k_of, d_a


def run(theta_deg, gu, d0, T, hb=1.0, h=0.025, Lp=30.0):
    """hb = mesh spacing of the pore_mask spline in units of W (band width 2 hb)."""
    s = np.arange(-4.0, Lp + h/2, h)
    P, dP = profile(s/hb)
    dP = dP/hb
    sm = 0.5*(s[1:] + s[:-1])
    Pm, dPm = profile(sm/hb)
    km = k_of(Pm, dPm/hb)
    ct_ = np.cos(np.radians(theta_deg))
    wn = np.sqrt(dP**2 + P**2*d_a**2)
    ph = 0.5*(1 + np.tanh((s - hb - d0)/np.sqrt(2)))
    dt = 0.2*h*h
    t = 0.0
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
    gas = np.trapezoid(P*(1-ph), s)
    pore = s > 2*hb
    return gas, np.abs(rate[pore]).max()


if __name__ == '__main__':
    for hb in [1.0, 0.5, 0.25]:
        for th in [150, 160]:
            g, r = run(th, 0.0, 1.0, 200.0, hb=hb)
            print('band 2h with h = %.2f W, theta %d, lambdaU 0: gas after 200 tau = %.4f W, max|phi_t| = %.1e' % (hb, th, g, r))
