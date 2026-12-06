"""1D finite-volume sketch of the D1_series geometry: pore | 40 um grain | pore.
Implicit Euler. storage weight c(x), face conductance psi_f(1-phi) D.
Not the locked test; an exploration of mechanisms."""
import numpy as np
try:
    import scipy.sparse as sp, scipy.sparse.linalg as spl
    HAVE_SP = True
except Exception:
    HAVE_SP = False
print("scipy:", HAVE_SP)

D = 1.89795430011201e-05
rvs = 0.0008486852771236627
rho_i = 919.0

def run(storage, w, Lp=40e-6, Lg=40e-6, h=0.05e-6, tmult=20.0, init="uniform", psi_floor=0.0):
    L = 2*Lp + Lg
    N = int(round(L/h)); x = (np.arange(N)+0.5)*h
    xf = np.arange(N+1)*h
    def psi_of(xx):
        d = np.minimum(xx-Lp, Lp+Lg-xx)  # distance into grain (>0 inside)
        return np.maximum(1.0/(1.0+np.exp(np.clip(d/w, -700, 700))), psi_floor)
    psi = psi_of(x); psif = psi_of(xf)
    fg = psi  # phi = 0 (no ice)
    if storage == "S014":
        c = np.ones(N)
    elif storage == "consistent":
        c = fg + rvs/rho_i
    elif storage == "consistent0":
        c = fg + 1e-300
    k = psif*D
    r0, r1 = rvs, 1.01*rvs
    if init == "uniform":
        r = np.full(N, r0)
    else:
        r = r0 + (r1-r0)*x/L
    tD = Lp**2/D
    tend = tmult*tD
    nsteps = 400
    ts = np.geomspace(1e-3*tD, tend, nsteps)
    # assemble conductance matrix with Dirichlet at faces 0 and N (half cell)
    kin = k[1:N]/h**2
    main = np.zeros(N); main[:-1] += kin; main[1:] += kin
    main[0] += 2*k[0]/h**2; main[-1] += 2*k[N]/h**2
    bvec = np.zeros(N); bvec[0] = 2*k[0]/h**2*r0; bvec[-1] = 2*k[N]/h**2*r1
    A = sp.diags([-kin, main, -kin], [-1, 0, 1], format="csc")
    t = 0.0
    W0 = np.sum(fg*r)*h
    Wr0 = np.sum(c*r)*h
    inflow = 0.0
    for tn in ts:
        dt = tn - t
        M = sp.diags(c/dt)
        rn = spl.spsolve((M + A).tocsc(), c/dt*r + bvec)
        Jin = 2*k[0]/h*(r0 - rn[0])
        Jout = 2*k[N]/h*(rn[-1] - r1)
        inflow += (Jin - Jout)*dt
        r = rn; t = tn
    # flux at pore midpoints (physical, + to the right): -k dr/dx at faces
    Jf = np.zeros(N+1); Jf[1:N] = -k[1:N]*(r[1:]-r[:-1])/h
    iL = int(round(Lp/2/h)); iR = int(round((Lp+Lg+Lp/2)/h))
    Jfree = D*(r1-r0)/L
    gradL = (r[iL+5]-r[iL-5])/(10*h); gradR = (r[iR+5]-r[iR-5])/(10*h)
    W1 = np.sum(fg*r)*h; Wr1 = np.sum(c*r)*h
    return dict(JL=abs(Jf[iL])/Jfree, JR=abs(Jf[iR])/Jfree,
                gL=abs(gradL)/((r1-r0)/L), gR=abs(gradR)/((r1-r0)/L),
                drift_contract=(W1-W0-inflow), drift_reg=(Wr1-Wr0-inflow),
                minc=c.min(), tend_over_tD=tmult)

if __name__ == "__main__":
    for w in (1e-6, 1e-6/5.9):
        for st in ("S014", "consistent"):
            for init in ("uniform", "linear"):
                for tm in (2.0, 20.0, 200.0):
                    res = run(st, w, init=init, tmult=tm)
                    print(f"w={w:.2e} {st:10s} init={init:7s} t/tD={tm:6.0f}: J/Jfree L={res['JL']:.3e} R={res['JR']:.3e}; "
                          f"grad/free L={res['gL']:.3e} R={res['gR']:.3e}; contract drift={res['drift_contract']:.3e} reg drift={res['drift_reg']:.3e}")
    for fl in (1e-3, 1e-2):
        res = run("S014", 1e-6, psi_floor=fl, tmult=200.0)
        print(f"psi floor {fl}: J/Jfree L={res['JL']:.3e}")
