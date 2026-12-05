import numpy as np
from scipy.optimize import minimize

# continuous 1D band problem, units W = 1, band 0<s<2b (b = band/(2W) factor), core s<0 (phi const there)
L = 10.0
N = 500
x = np.linspace(0, L, N+1)
dx = x[1]-x[0]
xm = 0.5*(x[1:]+x[:-1])
delta_w = 1e-6

def Sg(s, b=1.0):
    s = np.asarray(s, float)/b
    return np.where(s <= 0, 0.0, np.where(s <= 1, s**2/2, np.where(s <= 2, 1-(2-s)**2/2, 1.0)))
def dSg(s, b=1.0):
    s = np.asarray(s, float)/b
    return np.where(s <= 0, 0.0, np.where(s <= 1, s, np.where(s <= 2, 2-s, 0.0)))/b

def weights(design, b=1.0):
    S = Sg(xm, b); rho = dSg(xm, b)
    chi = np.minimum(1.0, S/delta_w)
    if design == "S202":
        a = S + (1-S); wf = S
    elif design == "SBM":
        a = S + (1-chi); wf = S
    elif design == "wf1":
        a = np.ones_like(S); wf = np.where(S > 0, 1.0, 0.0)
    return a, wf, rho

def Efun(theta, a, wf, rho):
    c = np.sqrt(2)*np.cos(theta)
    def E(pf):
        pm = 0.5*(pf[1:]+pf[:-1]); g = np.diff(pf)/dx
        f = pm**2*(1-pm)**2; H = pm**2/2 - pm**3/3
        e = np.sum((0.5*a*g**2 + wf*f - c*rho*H)*dx)
        loc = (wf*2*pm*(1-pm)*(1-2*pm) - c*rho*pm*(1-pm))*dx*0.5
        grad = np.zeros(len(pf))
        grad[1:] += a*g + loc; grad[:-1] += -a*g + loc
        return e, grad
    return E

def Vcurve(theta, design, es, b=1.0):
    a, wf, rho = weights(design, b)
    E = Efun(theta, a, wf, rho)
    out = []
    for e in es:
        k = int(round(e/dx))
        free = np.ones(N+1, bool); free[k] = False; free[-1] = False
        base = np.zeros(N+1); base[k] = 0.5; base[-1] = 1.0
        def Er(pv):
            pf = base.copy(); pf[free] = pv
            en, gr = E(pf); return en, gr[free]
        p0 = 0.5*(1+np.tanh((x-e)/np.sqrt(2)))
        bnds = [(0, 0.5) if xi < e else (0.5, 1) for xi in x[free]]
        r = minimize(Er, p0[free], jac=True, method="L-BFGS-B", bounds=bnds,
                     options=dict(maxiter=50000, ftol=1e-16, gtol=1e-12, maxcor=50))
        out.append(r.fun)
    return np.array(out) + np.sqrt(2)*np.cos(theta)/6   # V(e) = E - E_wet

if __name__ == "__main__":
    es = np.arange(0.1, 6.01, 0.1)
    for design in ["S202", "SBM"]:
        for th in [20, 60, 90, 120, 140, 150, 160]:
            v = Vcurve(np.radians(th), design, es)
            dv = np.diff(v)/0.1
            vinf = np.sqrt(2)/6*(1+np.cos(np.radians(th)))
            print("%-5s th=%3d min dV/de=%+.3e  max(V)-Vinf=%+.2e V(6)-Vinf=%+.1e" % (
                design, th, dv.min(), v.max()-vinf, v[-1]-vinf))
