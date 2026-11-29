import numpy as np
from scipy.special import expit
from scipy.integrate import cumulative_trapezoid
trap = np.trapezoid

s2 = np.sqrt(2.0)

def prof(eta):
    p = expit(-s2 * eta)   # ice phase field, 1 at eta -> -inf
    u = expit(s2 * eta)    # 1 - p, accurate in the ice tail
    return p, u

def svals(eta, c_n, delta_a, mode):
    p, u = prof(eta)
    ag = delta_a + (1 - delta_a) * u
    if mode == 'normal':
        g2 = 2 * p**2 * u**2
        r = g2 / (g2 + c_n**2)
        Mn = ag + (1 - ag) * r
        return u / Mn
    if mode == 'AT':
        return u * u / ag
    return u

def ints(c_n, delta_a, mode='normal'):
    eta = np.linspace(-80, 80, 1600001)
    p, u = prof(eta)
    s = svals(eta, c_n, delta_a, mode)
    dphi = -s2 * p * u
    gp = 30 * p**2 * u**2
    i0 = np.argmin(abs(eta))
    G = cumulative_trapezoid(s, eta, initial=0.0)
    G = G - G[i0]
    Fp = trap((1 - s)[eta >= 0], eta[eta >= 0])
    Fm = trap(s[eta <= 0], eta[eta <= 0])
    IG = trap(gp * dphi * G, eta)
    return Fp, Fm, IG, Fp - IG

print('target', ints(0, 0, 'target'))
print('AT 1e-5', ints(0, 1e-5, 'AT'))
for c in [1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-9]:
    Fp, Fm, IG, ak = ints(c, 1e-5)
    print('c_n=%.0e Fp=%.8f Fm=%.8f IG=%.8f ak=%.8f' % (c, Fp, Fm, IG, ak))

W = 1.6518e-7
def leak_len(c_n, delta_a, lp=1e-5, mode='normal'):
    L = lp / 2 + 40 * W
    x = np.linspace(-L, L, 2000001)
    eta = (np.abs(x) - lp / 2) / W
    p, u = prof(eta)
    ag = delta_a + (1 - delta_a) * u
    if mode == 'normal':
        g2 = 2 * p**2 * u**2
        r = g2 / (g2 + c_n**2)
        M = ag + (1 - ag) * r
    else:
        M = ag
    R = trap(1 / M, x)
    return delta_a * (R - (2 * L - lp))

for c in [0, 1e-2, 1e-3, 1e-5, 1e-7, 1e-9]:
    mode = 'ag' if c == 0 else 'normal'
    Le = leak_len(c, 1e-5, mode=mode)
    print('leak c_n=%.0e Leff=%.5e shortening=%.5e (S071: %.5e)' % (c, Le, 1e-5 - Le, s2 * W * np.log(1e5)))
