import numpy as np
from scipy.optimize import minimize
from scipy.interpolate import BSpline
from scipy.linalg import eigh

# 1D p=2 Galerkin across a flat wall at the S202 mesh rule h = W = 1.
n_el = 24
p = 2
knots = np.concatenate([[0]*p, np.arange(n_el+1), [n_el]*p]).astype(float)
nb = n_el + p
gx, gw = np.polynomial.legendre.leggauss(12)
xs = np.concatenate([e + (gx+1)/2 for e in range(n_el)])
ws = np.concatenate([gw/2 for e in range(n_el)])
B = np.zeros((len(xs), nb)); D = np.zeros((len(xs), nb))
bs = []
for j in range(nb):
    c = np.zeros(nb); c[j] = 1
    s = BSpline(knots, c, p); bs.append(s)
    B[:, j] = s(xs); D[:, j] = s.derivative()(xs)
k0 = 6
P = np.where(np.arange(nb) < k0, 0.0, 1.0)
Sg = np.clip(B@P, 0, 1)
dP = np.abs(D@P)
delta_w, delta_a, eps_d = 1e-6, 1e-5, 2.5e-4
chi = np.minimum(1.0, Sg/delta_w)
wb = delta_w + (1-delta_w)*np.maximum(0, 1-(1-Sg)/delta_w)
rho = np.sqrt(dP**2 + Sg**2*delta_a**2)
DES = {"S202": Sg + (1-Sg), "SBM": Sg + (1-chi)}   # normal stiffness a(n)/W^2
s_half = xs[np.argmin(np.abs(Sg-0.5))]

def Efun(theta, a):
    c = np.sqrt(2)*np.cos(theta)
    def E(cf):
        cc = np.concatenate([cf, [1.0]])
        ph = B@cc; dp = D@cc
        f = ph**2*(1-ph)**2; H = ph**2/2 - ph**3/3
        e = np.sum(ws*(0.5*a*dp**2 + Sg*f - c*rho*H))
        g = B.T@(ws*(Sg*2*ph*(1-ph)*(1-2*ph) - c*rho*ph*(1-ph))) + D.T@(ws*a*dp)
        return e, g[:-1]
    return E

def Vdisc(theta, a, e):
    E = Efun(theta, a)
    x0 = s_half + e
    row = np.array([b(x0) for b in bs])[:-1]
    rlast = bs[-1](x0)
    gre = np.array([(knots[j+1]+knots[j+2])/2 for j in range(nb)])
    c0 = np.clip(0.5*(1+np.tanh((gre-x0)/np.sqrt(2))), 0, 1)[:-1]
    cons = [{"type": "eq", "fun": lambda c: row@c + rlast - 0.5, "jac": lambda c: row}]
    r = minimize(E, c0, jac=True, constraints=cons, method="SLSQP",
                 options=dict(maxiter=3000, ftol=1e-15))
    return r.fun + np.sqrt(2)*np.cos(theta)/6 + 0.0

def decay(theta, a, state):
    # linearized operator about phi = 1 (ice on wall) or phi = 0 (gas on wall), U_s = 0
    c = np.sqrt(2)*np.cos(theta)
    if state == "ice":
        V = 2*Sg + c*rho
    else:
        V = 2*Sg - c*rho
    K = D.T@(ws[:, None]*a[:, None]*D) + B.T@(ws[:, None]*V[:, None]*B)
    M = B.T@(ws[:, None]*wb[:, None]*B)
    K = K[:-1, :-1]; M = M[:-1, :-1]   # far end held at the bulk value
    mu = eigh(K, M, eigvals_only=True)
    return mu.min()

if __name__ == "__main__":
    es = np.arange(-1.0, 6.01, 0.25)
    for name, a in DES.items():
        for th in [20, 90, 120, 140, 150, 160]:
            t = np.radians(th)
            v = np.array([Vdisc(t, a, e) for e in es])
            vinf = np.sqrt(2)/6*(1+np.cos(t))
            dv = np.diff(v)
            imax = np.argmax(v)
            print("%-5s th=%3d max(V)-V(6)=%+.2e at e=%.2f  min dV=%+.2e  mu_min*tau ice %.4f gas %.4f" % (
                name, th, v.max()-v[-1], es[imax], dv.min(), decay(t, a, "ice"), decay(t, a, "gas")))
