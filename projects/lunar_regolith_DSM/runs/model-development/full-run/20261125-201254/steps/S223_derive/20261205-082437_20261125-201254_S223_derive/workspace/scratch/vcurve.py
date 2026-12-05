import numpy as np
from scipy.optimize import minimize
import sys
sys.path.insert(0, "scratch")
from explore import Sg, dSg, x, dx, xm, N

def Efun(theta, wfx, sp, wwall=None):
    c = np.sqrt(2)*np.cos(theta)
    def E(pf):
        pm = 0.5*(pf[1:]+pf[:-1])
        g = np.diff(pf)/dx
        f = pm**2*(1-pm)**2
        H = pm**2/2 - pm**3/3
        e = np.sum((0.5*g**2 + wfx*f - c*sp*H)*dx)
        df = 2*pm*(1-pm)*(1-2*pm)
        dH = pm*(1-pm)
        loc = (wfx*df - c*sp*dH)*dx*0.5
        grad = np.zeros(len(pf))
        grad[1:] += g + loc
        grad[:-1] += -g + loc
        return e, grad
    return E

def V(theta, e, wfx=None, sp=None, prev=None):
    if wfx is None:
        wfx = Sg(xm)
    if sp is None:
        sp = dSg(xm)
    E = Efun(theta, wfx, sp)
    k = int(round(e/dx))
    free = np.ones(N+1, bool); free[k] = False; free[-1] = False
    base = np.zeros(N+1); base[k] = 0.5; base[-1] = 1.0
    def Er(pv):
        pf = base.copy(); pf[free] = pv
        en, gr = E(pf)
        return en, gr[free]
    p0 = 0.5*(1+np.tanh((x-e)/np.sqrt(2))) if prev is None else prev
    p0 = np.clip(p0, 0, 1)
    bnds = [(0, 0.5) if xi < e else (0.5, 1) for xi in x[free]]
    r = minimize(Er, p0[free], jac=True, method="L-BFGS-B", bounds=bnds,
                 options=dict(maxiter=50000, ftol=1e-16, gtol=1e-12, maxcor=50))
    pf = base.copy(); pf[free] = r.x
    return r.fun, pf

def curve(theta, es, **kw):
    Ewet = -np.sqrt(2)*np.cos(theta)/6
    out = []
    prev = None
    for e in es:
        v, p = V(theta, e, prev=None, **kw)
        out.append(v-Ewet)
    return np.array(out)

if __name__ == "__main__":
    es = np.arange(0.1, 7.01, 0.1)
    for th in [20, 60, 90, 120, 140, 148, 155, 160]:
        v = curve(np.radians(th), es)
        dv = np.diff(v)
        neg = es[1:][dv < -1e-7]
        print(th, "V(0.1)=%.4f V(1)=%.4f V(2)=%.4f V(3)=%.4f V(7)=%.4f  Vinf=%.4f" % (
            v[0], v[9], v[19], v[29], v[-1], np.sqrt(2)/6*(1+np.cos(np.radians(th)))),
            "decreasing at e=", np.round(neg, 1)[:12], "min idx e=", es[np.argmin(v)])
