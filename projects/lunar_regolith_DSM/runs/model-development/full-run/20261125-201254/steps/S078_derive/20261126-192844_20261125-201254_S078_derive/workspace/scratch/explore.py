import numpy as np
from scipy.integrate import quad, cumulative_trapezoid
np.trapz = np.trapezoid

s2 = np.sqrt(2.0)
def phi0(eta):
    return 0.5 * (1 - np.tanh(eta / s2))

def gp(p):
    return 30 * p**2 * (1 - p)**2

def dphi0(eta):
    p = phi0(eta)
    return -s2 * p * (1 - p)

def ak_for(n, da):
    eta = np.linspace(-40, 40, 400001)
    p = phi0(eta)
    ag = da + (1 - da) * (1 - p)
    if n is None:
        qn = np.ones_like(p)
    else:
        qn = ag + (1 - ag) * (1 - p**n)
    integrand = (1 - p) / qn
    i0 = np.argmin(abs(eta))
    G = cumulative_trapezoid(-integrand, eta, initial=0.0)
    G = G - G[i0]
    F = np.trapz((1 - integrand)[i0:], eta[i0:])
    K = -np.trapz(gp(p) * dphi0(eta) * G, eta)
    return F, K, F - K

print("S041 check (q=1):", ak_for(None, 0.0))
for n in [1, 2, 3, 4, 8, 16, 64]:
    print(n, ak_for(n, 0.0), ak_for(n, 1e-5))
print("no enhancement (q=a_g):")
eta = np.linspace(-40, 40, 400001)
for da in [0.0, 1e-5]:
    p = phi0(eta); ag = da + (1 - da) * (1 - p)
    integrand = (1 - p) / ag
    i0 = np.argmin(abs(eta))
    G = cumulative_trapezoid(-integrand, eta, initial=0.0); G -= G[i0]
    F = np.trapz((1 - integrand)[i0:], eta[i0:])
    K = -np.trapz(gp(p) * dphi0(eta) * G, eta)
    print(da, F, K, F - K)
