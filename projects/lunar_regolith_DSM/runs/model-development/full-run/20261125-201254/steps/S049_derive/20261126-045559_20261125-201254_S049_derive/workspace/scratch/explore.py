import numpy as np, time
from scipy.integrate import solve_bvp

fp = lambda p: 2*p*(1-p)*(1-2*p)
gp = lambda p: 30*p**2*(1-p)**2
IW = np.sqrt(2)/6

def tw(s, L=40.0, d0=1e-9):
    # phi'' + c phi' - f' + s g' = 0, phi(0)=1-d0 (ice side), linear tails
    eta = np.linspace(0, L, 4001)
    c0 = s/IW
    y0 = np.vstack([0.5*(1-np.tanh((eta-L/2)/np.sqrt(2))), -np.sqrt(2)*0.25/np.cosh((eta-L/2)/np.sqrt(2))**2])
    y0[0] = np.clip(y0[0], 1e-12, 1-1e-12)
    def f(e, y, p):
        c = p[0]
        return np.vstack([y[1], -c*y[1] + fp(y[0]) - s*gp(y[0])])
    def bc(ya, yb, p):
        c = p[0]
        mup = (-c + np.sqrt(c*c+8))/2
        mum = (-c - np.sqrt(c*c+8))/2
        return np.array([ya[0]-(1-d0), ya[1]-mup*(ya[0]-1), yb[1]-mum*yb[0]])
    sol = solve_bvp(f, bc, eta, y0, p=[c0], tol=1e-9, max_nodes=200000)
    e = sol.x; y = sol.sol(np.linspace(0, L, 40001))
    ee = np.linspace(0, L, 40001)
    I = np.trapezoid(y[1]**2, ee)
    return sol.status, sol.p[0], I

t0 = time.time()
for s in [0.0, 0.05, 0.1, 0.171, 0.198, 0.234, 0.3, 0.5, 1.0, -0.234]:
    st, c, I = tw(s)
    lin = s/IW
    print(f"s={s:6.3f} status={st} c={c:.6f} cI-s={c*I-s:.2e} I/IW={I/IW:.6f} v/vlin-1={(c/lin-1) if s else 0:.5f}")
print('time', time.time()-t0)
