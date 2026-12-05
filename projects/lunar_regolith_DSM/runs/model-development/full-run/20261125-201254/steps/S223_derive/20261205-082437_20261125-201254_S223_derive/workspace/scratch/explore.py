import numpy as np
from scipy.optimize import minimize

# 1D normal to a flat wall, units of W = h = 1. s=0 core edge (S_g=0 below), band 0<s<2.
def Sg(s):
    s = np.asarray(s, float)
    return np.where(s <= 0, 0.0, np.where(s <= 1, s**2/2, np.where(s <= 2, 1-(2-s)**2/2, 1.0)))
def dSg(s):
    s = np.asarray(s, float)
    return np.where(s <= 0, 0.0, np.where(s <= 1, s, np.where(s <= 2, 2-s, 0.0)))

L = 14.0
N = 1400
x = np.linspace(0, L, N+1)
dx = x[1]-x[0]
xm = 0.5*(x[1:]+x[:-1])

def make(theta, wf="Sg"):
    c = np.sqrt(2)*np.cos(theta)
    if wf == "Sg":
        wfx = Sg(xm)
    else:
        wfx = wf(xm)
    sp = dSg(xm)
    def E(p):
        pf = np.concatenate([p, [1.0]])  # phi(L)=1 ice far
        pm = 0.5*(pf[1:]+pf[:-1])
        g = np.diff(pf)/dx
        f = pm**2*(1-pm)**2
        H = pm**2/2 - pm**3/3
        e = np.sum((0.5*g**2 + wfx*f - c*sp*H)*dx)
        # gradient
        df = 2*pm*(1-pm)*(1-2*pm)
        dH = pm*(1-pm)
        loc = (wfx*df - c*sp*dH)*dx*0.5
        grad = np.zeros(N+1)
        grad[1:] += g + loc
        grad[:-1] += -g + loc
        return e, grad[:-1]
    return E

def relax(theta, e0, wf="Sg"):
    E = make(theta, wf)
    p0 = 0.5*(1+np.tanh((x[:-1]-e0)/np.sqrt(2)))
    r = minimize(E, p0, jac=True, method="L-BFGS-B", bounds=[(0, 1)]*N,
                 options=dict(maxiter=20000, ftol=1e-15, gtol=1e-11, maxcor=30))
    return r.fun, r.x

if __name__ == "__main__":
    for th in [20, 60, 90, 120, 140, 148, 155, 160]:
        t = np.radians(th)
        Ewet = -np.sqrt(2)*np.cos(t)/6
        out = []
        for e0 in [0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0]:
            Ef, p = relax(t, e0)
            gas = np.sum(Sg(x[:-1])*(1-p))*dx
            out.append("e0=%.1f dE=%.4f gas=%.3f phi0=%.3f" % (e0, Ef-Ewet, gas, p[0]))
        print(th, " | ".join(out))
