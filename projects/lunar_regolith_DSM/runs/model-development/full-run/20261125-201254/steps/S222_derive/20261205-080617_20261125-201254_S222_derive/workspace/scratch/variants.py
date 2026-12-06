import sys
import numpy as np
sys.path.insert(0, 'scratch')
from check import profile, k_of, d_a


def run(theta_deg, gu, d0, T, variant='base', h=0.05, Lp=30.0):
    s = np.arange(-4.0, Lp + h/2, h)
    P, dP = profile(s)
    sm = 0.5*(s[1:] + s[:-1])
    Pm, dPm = profile(sm)
    km = k_of(Pm, dPm)
    ct_ = np.cos(np.radians(theta_deg))
    wn = np.sqrt(dP**2 + P**2*d_a**2)
    wl = P.copy()
    if variant == 'unit_well':     # double well and tilt weighted by 1, not S_g
        wl = np.ones_like(P)
    ph = 0.5*(1 + np.tanh((s - 1 - d0)/np.sqrt(2)))
    dt = 0.2*h*h
    t = 0.0
    while t < T - 1e-12:
        fl = km*np.diff(ph)/h
        div = np.zeros_like(ph)
        div[1:-1] = (fl[1:] - fl[:-1])/h
        div[0] = fl[0]/h*2
        div[-1] = -fl[-1]/h*2
        loc = wl*2*ph*(1-ph)*(1-2*ph) - wl*gu*30*ph**2*(1-ph)**2 - np.sqrt(2)*ct_*ph*(1-ph)*wn
        rate = div - loc
        ph = ph + dt*rate
        t += dt
    gas = np.trapezoid(P*(1-ph), s)
    pore = s > 2
    return gas, np.abs(rate[pore]).max()


if __name__ == '__main__':
    for th in [142, 145, 148]:
        g, r = run(th, 0.0, 1.0, 300.0)
        print('base theta %d lambdaU 0: gas after 300 tau = %.4f W, max|phi_t| = %.1e' % (th, g, r))
    for gu in [0.0, 2.7e-3]:
        g, r = run(160, gu, 1.0, 300.0, variant='unit_well')
        print('unit-weight well, theta 160 lambdaU %.1e: gas after 300 tau = %.4f W, max|phi_t| = %.1e' % (gu, g, r))
