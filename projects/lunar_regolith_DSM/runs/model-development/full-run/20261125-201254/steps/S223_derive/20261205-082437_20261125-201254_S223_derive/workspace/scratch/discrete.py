import numpy as np
from scipy.optimize import minimize
from scipy.interpolate import BSpline

# 1D p=2 Galerkin across a flat wall, h = W = 1 (S202 mesh rule), quasi-static band.
n_el = 30
p = 2
knots = np.concatenate([[0]*p, np.arange(n_el+1), [n_el]*p]).astype(float)
nb = n_el + p
gx, gw = np.polynomial.legendre.leggauss(10)
xs = np.concatenate([e + (gx+1)/2 for e in range(n_el)])
ws = np.concatenate([gw/2 for e in range(n_el)])
B = np.zeros((len(xs), nb)); D = np.zeros((len(xs), nb))
for j in range(nb):
    c = np.zeros(nb); c[j] = 1
    s = BSpline(knots, c, p)
    B[:, j] = s(xs); D[:, j] = s.derivative()(xs)
k0 = 8                       # first k0 pore_mask controls are 0 (grain)
P = np.where(np.arange(nb) < k0, 0.0, 1.0)
Sg = np.clip(B@P, 0, 1)
dP = np.abs(D@P)
delta_w = 1e-6
delta_a = 1e-5
chi = np.minimum(1.0, Sg/delta_w)
WF = {"S202": Sg, "new": Sg + (1-Sg)*chi}

def energy(theta, wf):
    c = np.sqrt(2)*np.cos(theta)
    rho = np.sqrt(dP**2 + Sg**2*delta_a**2)
    def E(cf):
        cc = np.concatenate([cf, [1.0]])
        ph = B@cc; dp = D@cc
        f = ph**2*(1-ph)**2; H = ph**2/2 - ph**3/3
        e = np.sum(ws*(0.5*dp**2 + wf*f - c*rho*H))
        g = B.T@(ws*(wf*2*ph*(1-ph)*(1-2*ph) - c*rho*ph*(1-ph))) + D.T@(ws*dp)
        return e, g[:-1]
    return E

def relax(theta, wf, e0):
    E = energy(theta, wf)
    gre = np.array([(knots[j+1]+knots[j+2])/2 for j in range(nb)])
    wall = (k0 - 1 + 0.5)  # approx position where S_g = 1/2
    c0 = 0.5*(1+np.tanh((gre - wall - e0)/np.sqrt(2)))
    c0[gre < wall + e0 - 3] = 0.0
    r = minimize(E, c0[:-1], jac=True, method="L-BFGS-B",
                 options=dict(maxiter=200000, ftol=1e-16, gtol=1e-13, maxcor=50))
    cc = np.concatenate([r.x, [1.0]])
    ph = B@cc
    gas = np.sum(ws*Sg*(1-ph))
    return r.fun, gas

if __name__ == "__main__":
    for name, wf in WF.items():
        for th in [20, 90, 120, 140, 150, 160]:
            t = np.radians(th)
            res = [relax(t, wf, e0) for e0 in [1, 2, 3, 4, 6]]
            print("%-5s theta=%3d  gas left (units h) for start e0=1,2,3,4,6:" % (name, th),
                  " ".join("%.3g" % g for _, g in res))
