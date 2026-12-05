import numpy as np
from scipy.linalg import eigh

def S_of(s):
    return np.where(s < 0, 0.0, np.where(s < 1, s**2/2, np.where(s < 2, 1 - (2-s)**2/2, 1.0)))
def g_of(s):
    return np.where(s < 0, 0.0, np.where(s < 1, s, np.where(s < 2, 2 - s, 0.0)))

def lowest(theta_deg, ext, le=1.0, W=1.0, h=1.0, L=12.0, n=2400, da=1e-5):
    # s in units of h, from grain end (0) to pore (L)
    s = np.linspace(0, L, n+1)
    ds = s[1]-s[0]
    sm = 0.5*(s[1:]+s[:-1])
    S = S_of(sm/h*1.0); g = g_of(sm)/h
    p = g**2/(g**2 + da**2/W**2)
    K = W**2*S + (le**2*(1-S)*p if ext else 0.0)
    Sn = S_of(s); gn = g_of(s)/h
    V = 2*Sn + np.sqrt(2)*W*np.cos(np.radians(theta_deg))*np.sqrt(gn**2 + Sn**2*da**2/W**2)
    wn = 1e-6 + (1-1e-6)*Sn
    N = n+1
    A = np.zeros((N, N)); M = np.diag(wn*ds); M[0,0]*=0.5; M[-1,-1]*=0.5
    for i in range(n):
        k = K[i]/ds
        A[i,i]+=k; A[i+1,i+1]+=k; A[i,i+1]-=k; A[i+1,i]-=k
    lump = np.full(N, ds); lump[0]*=0.5; lump[-1]*=0.5
    A += np.diag(V*lump)
    ev = eigh(A, M, eigvals_only=True, subset_by_index=[0,0])
    ev2 = eigh(A, eigvals_only=True, subset_by_index=[0,0])
    return ev[0], ev2[0]

for th in [20, 60, 90, 120, 140, 160]:
    print(th, "noext", lowest(th, False), "ext le=W", lowest(th, True), "ext le=2W", lowest(th, True, le=2.0))
