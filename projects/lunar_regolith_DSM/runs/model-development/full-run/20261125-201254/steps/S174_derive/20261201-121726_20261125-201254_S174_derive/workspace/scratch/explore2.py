import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import spsolve

dw, da = 1e-6, 1e-5
def S_of(s):
    return np.where(s < 0, 0.0, np.where(s < 1, s**2/2, np.where(s < 2, 1 - (2-s)**2/2, 1.0)))
def g_of(s):
    return np.where(s < 0, 0.0, np.where(s < 1, s, np.where(s < 2, 2 - s, 0.0)))

def phi_e(phi, S):
    sig = np.maximum(S, dw); w = dw + (1-dw)*S
    lam = w/(dw + (1-dw)*sig); kap = (1-dw)*(1-sig)/(1-sig+dw/2); a = sig - dw
    r = np.minimum(np.maximum(phi - a, 0), dw)
    return lam*(phi - kap*(r**2/(2*dw) + np.maximum(phi - a - dw, 0)))

def run(theta, ext, s0=-1.0, L=10.0, n=1100, T=200.0, dt=0.05):
    s = np.linspace(s0, L, n+1); ds = s[1]-s[0]
    sm = 0.5*(s[1:]+s[:-1])
    S = S_of(sm); g = g_of(sm); p = g**2/(g**2 + da**2)
    K = S + ((1-S)*p if ext else 0.0)
    Sn = S_of(s); gn = g_of(s)
    w = dw + (1-dw)*Sn
    c = np.cos(np.radians(theta))
    G = np.sqrt(gn**2 + Sn**2*da**2)
    lump = np.full(n+1, ds); lump[0] *= .5; lump[-1] *= .5
    main = np.zeros(n+1); off = -K/ds
    main[:-1] += K/ds; main[1:] += K/ds
    A = diags([main, off, off], [0, 1, -1]).tocsc()
    phi = Sn.copy()  # fill 0 in grain: phi_h = S_g
    for k in range(int(T/dt)):
        phi_old = phi.copy()
        for it in range(8):
            f = 2*phi*(1-phi)*(1-2*phi); fp = 2*(1 - 6*phi + 6*phi**2)
            wet = np.sqrt(2)*c*phi*(1-phi)*G; wetp = np.sqrt(2)*c*(1-2*phi)*G
            R = w*(phi - phi_old)/dt*lump + (Sn*f - wet)*lump + A@phi
            J = A + diags((w/dt + Sn*fp - wetp)*lump)
            phi = phi - spsolve(J.tocsc(), R)
    fe = phi_e(phi, Sn); fg = w - fe
    band = (s >= 0) & (s <= 2)
    return phi.min(), phi.max(), fg[band].max(), np.trapezoid(fg[band], s[band])

for th in [20, 90, 160]:
    print(th, "noext", run(th, False), " ext", run(th, True))
