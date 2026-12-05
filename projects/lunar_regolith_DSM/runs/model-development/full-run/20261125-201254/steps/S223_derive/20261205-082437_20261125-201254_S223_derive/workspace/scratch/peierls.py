import numpy as np
from scipy.optimize import minimize
from scipy.interpolate import BSpline

# 1D p=2 uniform B-spline Galerkin energy of a flat interface, h = 1, W = r*h.
def setup(n_el=40):
    p = 2
    knots = np.concatenate([[0]*p, np.arange(n_el+1), [n_el]*p]).astype(float)
    nb = n_el + p
    gx, gw = np.polynomial.legendre.leggauss(8)
    xs = []; ws = []
    for e in range(n_el):
        xs.append(e + (gx+1)/2); ws.append(gw/2)
    xs = np.concatenate(xs); ws = np.concatenate(ws)
    B = np.zeros((len(xs), nb)); D = np.zeros((len(xs), nb))
    for j in range(nb):
        c = np.zeros(nb); c[j] = 1
        s = BSpline(knots, c, p)
        B[:, j] = s(xs); D[:, j] = s.derivative()(xs)
    return knots, nb, xs, ws, B, D

def E_of_x0(x0, r, S):
    knots, nb, xs, ws, B, D = S
    # value of basis at x0
    row = np.array([BSpline(knots, np.eye(nb)[j], 2)(x0) for j in range(nb)])
    def E(c):
        ph = B@c; dp = D@c
        f = ph**2*(1-ph)**2
        e = np.sum(ws*(0.5*r**2*dp**2 + f))
        g = B.T@(ws*2*ph*(1-ph)*(1-2*ph)) + D.T@(ws*r**2*dp)
        return e, g
    n_el = nb-2
    xc = np.arange(nb) - 0.5  # Greville abscissae approx
    c0 = 0.5*(1+np.tanh((xc - x0)/(np.sqrt(2)*r)))
    cons = [{"type": "eq", "fun": lambda c: row@c - 0.5, "jac": lambda c: row}]
    bnds = [(0, 0)] + [(None, None)]*(nb-2) + [(1, 1)]
    res = minimize(E, c0, jac=True, constraints=cons, bounds=bnds, method="SLSQP",
                   options=dict(maxiter=2000, ftol=1e-15))
    return res.fun

if __name__ == "__main__":
    S = setup(40)
    for r in [1.0, 1.24, 2.0]:
        x0s = 20 + np.linspace(0, 1, 21)
        Es = np.array([E_of_x0(x0, r, S) for x0 in x0s])
        sig = np.sqrt(2)/6*r
        dE = np.gradient(Es, x0s)
        print("W/h=%.2f: sigma_exact=%.6f  E range [%.6f, %.6f]  dE/sigma=%.2e  max|dE/dx0|*W/sigma=%.2e" % (
            r, sig, Es.min(), Es.max(), (Es.max()-Es.min())/sig, np.abs(dE).max()*r/sig))
