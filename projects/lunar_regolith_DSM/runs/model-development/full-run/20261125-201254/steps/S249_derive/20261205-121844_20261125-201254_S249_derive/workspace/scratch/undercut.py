"""Reduced 2D p=2 B-spline Galerkin model of the S202 / S230 phi, q_c, rho_v rows
(isothermal), used to locate the first-step failure of RP_CA_90_undercut.
Run: python scratch/undercut.py  (writes scratch/undercut_out.txt)"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla
from scipy.interpolate import BSpline
import sys

# ---------- parameters (S230 model file values) ----------
rho_i = 919.0; m_w = 2.9915e-26; k_B = 1.380649e-23; gamma_iv = 0.109
k_p = [-5865.0, 22.24, 0.01375, -3.403e-05, 2.697e-08, 0.6918]
D_wa0 = 2.178e-05; T_wa0 = 273.15; n_wa = 1.81; T_off = 273.15
delta_w = 1e-6; delta_a = 1e-5; a_k = 0.5539003; eps_v = 1e-3; c_g = 30.0
q2, q4, q6, q8 = 1.9582, -7.5986, 24.7965, -34.8477; s_cap = 0.5; delta_s = 0.005
n_rho = 100.0; R_ref = 2.4e-05; h_m = 1.5e-07; epsilon_d = 2.5e-4; W = h_m

def consts(T, alpha_c):
    P = np.exp(k_p[0]/T + k_p[1] + k_p[2]*T + k_p[3]*T**2 + k_p[4]*T**3 + k_p[5]*np.log(T))
    rvs = m_w*P/(k_B*T)
    Dv = D_wa0*(T/T_wa0)**n_wa
    beta = np.sqrt(2*np.pi*m_w/(k_B*T))/alpha_c
    d0 = gamma_iv*m_w/(rho_i*k_B*T)
    a_e = a_k - np.pi*delta_a/4
    tauS = W**2*(rho_i*beta + a_e*(rho_i - rvs)*W/Dv)/(rvs*d0)
    lam = np.sqrt(2)*W/(6*d0)
    eps_rho = gamma_iv*m_w/(n_rho*rho_i*k_B*T*R_ref)
    return dict(rvs=rvs, Dv=Dv, d0=d0, tauS=tauS, lam=lam, rfl=eps_rho*rvs, T=T)

def sbar(x):
    P = lambda z: np.maximum(z, 0)**2
    return x - (P(x - s_cap + delta_s) - P(x - s_cap - delta_s) - P(-x - s_cap + delta_s) + P(-x - s_cap - delta_s))/(4*delta_s)

# ---------- B-spline space ----------
def space1d(ne, h):
    p = 2
    kn = np.r_[[0]*p, np.arange(ne+1), [ne]*p]*h
    nc = ne + p
    g, wg = np.polynomial.legendre.leggauss(3)
    xq = (np.arange(ne)[:, None] + (g[None, :]+1)/2).ravel()*h
    wq = np.tile(wg/2*h, ne)
    xq = np.minimum(xq, ne*h*(1-1e-14))
    B = BSpline.design_matrix(xq, kn, p).tocsr()
    dB = sp.lil_matrix((len(xq), nc))
    for j in range(nc):
        c = np.zeros(nc); c[j] = 1
        dB[:, j] = BSpline(kn, c, p).derivative()(xq)[:, None]
    grev = np.array([(kn[i+1]+kn[i+2])/2 for i in range(nc)])
    return B, dB.tocsr(), wq, grev, xq

class Model:
    def __init__(s, nex, ney, variant, T=253.15, alpha_c=1.0, eps_c=None, chi_floor=None, theta=np.pi/2):
        s.variant = variant; s.C = consts(T, alpha_c); s.theta = theta
        s.eps_c = eps_c if eps_c is not None else (1e-5 if variant == 'S230' else 1e-4)
        s.chi_floor = chi_floor
        Bx, dBx, wx, gx, xq = space1d(nex, h_m); By, dBy, wy, gy, yq = space1d(ney, h_m)
        s.ncx, s.ncy = len(gx), len(gy); s.nc = s.ncx*s.ncy
        s.B = sp.kron(By, Bx).tocsr(); s.Dx = sp.kron(By, dBx).tocsr(); s.Dy = sp.kron(dBy, Bx).tocsr()
        s.w = np.kron(wy, wx); s.gx, s.gy = np.meshgrid(gx, gy); s.gx = s.gx.ravel(); s.gy = s.gy.ravel()
        s.xq, s.yq = np.meshgrid(xq, yq); s.xq = s.xq.ravel(); s.yq = s.yq.ravel()
        s.nex, s.ney = nex, ney

    def setP(s, Pc):
        s.Pc = Pc; s.P = s.B @ Pc; s.Px = s.Dx @ Pc; s.Py = s.Dy @ Pc
        s.Sg = np.clip(s.P, 0, 1)

    def residual(s, U, Uold, dt, parts=False):
        C = s.C; n = s.nc
        ph, q, rv = U[:n], U[n:2*n], U[2*n:]
        pho, qo, rvo = Uold[:n], Uold[n:2*n], Uold[2*n:]
        B, Dx, Dy, w = s.B, s.Dx, s.Dy, s.w
        p = B @ ph; px = Dx @ ph; py = Dy @ ph; qq = B @ q; r = B @ rv; rx = Dx @ rv; ry = Dy @ rv
        pt = (p - B @ pho)/dt; qt = (qq - B @ qo)/dt; rt = (r - B @ rvo)/dt
        Sg = s.Sg; T = C['T']; rvs = C['rvs']
        # phi equation pieces
        w_b = delta_w + (1-delta_w)*np.maximum(0, 1 - (1-Sg)/delta_w)
        Us = r/rvs - 1
        xs = C['lam']*Us; sb = sbar(xs)
        Qs = 1 + q2*sb**2 + q4*sb**4 + q6*sb**6 + q8*sb**8
        tau = C['tauS']/Qs
        Glim = np.maximum(0, eps_v*rvs/np.maximum(r, C['rfl']) - 1)*np.maximum(pt, 0)
        fdw = 2*p*(1-p)*(1-2*p); gtl = c_g*p**2*(1-p)**2
        Fwet = np.sqrt(2)*W*np.cos(s.theta)*p*(1-p)*np.sqrt(s.Px**2 + s.Py**2 + Sg**2*delta_a**2/W**2)
        Ng = s.Px**2 + s.Py**2 + delta_a**2/W**2
        Pn = (s.Px*px + s.Py*py)/Ng
        if s.variant == 'S202':
            pref = 1 - Sg
        else:
            dthr = delta_w if s.chi_floor is None else s.chi_floor
            pref = 1 - np.minimum(1, Sg/dthr)
        Kx = W**2*pref*((1-epsilon_d)*s.Px*Pn + epsilon_d*px)
        Ky = W**2*pref*((1-epsilon_d)*s.Py*Pn + epsilon_d*py)
        F0p = w_b*tau*(pt + Glim) + Sg*fdw - Sg*C['lam']*gtl*Us - Fwet
        F1px = Sg*W**2*px + Kx; F1py = Sg*W**2*py + Ky
        # q relation
        F0q = qq - Sg*np.minimum(np.maximum(p, 0), 1)
        # water
        vc = p - 1 - delta_a/4
        Bc = np.minimum(np.maximum(vc, 0), delta_a/2)**2/delta_a + np.maximum(vc - delta_a/2, 0)
        dBc = np.minimum(np.maximum(vc, 0), delta_a/2)/(delta_a/2)
        gc = 1 - p + Bc; a_s = delta_a + (1-delta_a)*gc
        Av = Sg - (1-delta_a)*(qq - Sg*Bc)
        Npr = px**2 + py**2 + delta_a**2/W**2
        gTx = T*rx; gTy = T*ry
        Gn = (px*gTx + py*gTy)/Npr
        Jx = -C['Dv']*(a_s*gTx + (1-a_s)*px*Gn)/T; Jy = -C['Dv']*(a_s*gTy + (1-a_s)*py*Gn)/T
        Jcx = -s.eps_c*(1-Sg)*C['Dv']*gTx/T; Jcy = -s.eps_c*(1-Sg)*C['Dv']*gTy/T
        Jwx = Sg*Jx + Jcx; Jwy = Sg*Jy + Jcy
        dm = rho_i*qt + Av*rt - (1-delta_a)*r*(qt - Sg*dBc*pt)
        Rp = B.T @ (w*F0p) + Dx.T @ (w*F1px) + Dy.T @ (w*F1py)
        Rq = B.T @ (w*F0q)
        Rr = B.T @ (w*dm) - Dx.T @ (w*Jwx) - Dy.T @ (w*Jwy)
        # Dirichlet rho_v at top row
        top = np.where(np.isclose(s.gy, s.gy.max()))[0]
        Rr = Rr.copy(); Rr[top] = (rv[top] - rvs)*s.rscale_dir
        if parts:
            return dict(Av=Av, F0q=F0q, p=p, Sg=Sg, tau=tau, w_b=w_b)
        return np.r_[Rp, Rq, Rr]

    def colors(s):
        ix = np.arange(s.nc) % s.ncx; iy = np.arange(s.nc)//s.ncx
        return (ix % 5) + 5*(iy % 5)

    def jac(s, U, Uold, dt, R0):
        col = s.colors(); n = s.nc
        scale = np.r_[np.ones(n), np.ones(n), np.full(n, s.C['rvs'])]
        ix = np.arange(s.nc) % s.ncx; iy = np.arange(s.nc)//s.ncx
        rows, cols, vals = [], [], []
        for f in range(3):
            for c in range(25):
                idx = np.where(col == c)[0]
                hstep = 1e-7*scale[f*n + idx]
                dU = np.zeros_like(U); dU[f*n + idx] = hstep
                dR = (s.residual(U + dU, Uold, dt) - R0)
                # assign each row to the perturbed control within distance 2
                for g in range(3):
                    rr = np.arange(n)
                    # owner: control in idx with |ix-ix_r|<=2,|iy-iy_r|<=2
                    ox = ix[rr]; oy = iy[rr]
                    # candidate owner indices: unique by coloring
                    for dx in range(-2, 3):
                        for dy in range(-2, 3):
                            cx = ox + dx; cy = oy + dy
                            ok = (cx >= 0) & (cx < s.ncx) & (cy >= 0) & (cy < s.ncy)
                            cidx = np.where(ok, cy*s.ncx + cx, 0)
                            ok &= (col[cidx] == c)
                            sel = np.where(ok)[0]
                            hs = 1e-7*scale[f*n + cidx[sel]]
                            v = dR[g*n + sel]/hs
                            nz = v != 0
                            rows.append(g*n + sel[nz]); cols.append(f*n + cidx[sel][nz]); vals.append(v[nz])
        return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(3*n, 3*n))

    def bounds_ok(s, U):
        n = s.nc
        ph, q, rv = U[:n], U[n:2*n], U[2*n:]
        return dict(phi=(ph.min(), ph.max()), q=(q.min(), q.max()), rv=(rv.min(), rv.max()),
                    ok=bool(ph.min() >= 0 and ph.max() <= 1 and q.min() >= 0 and q.max() <= 1 and rv.min() >= 0 and rv.max() <= rho_i))

    def step(s, Uold, dt, maxit=25, tol=1e-9, reject_out=True):
        U = Uold.copy(); n = s.nc
        R = s.residual(U, Uold, dt); R0n = None
        rs = np.r_[np.full(n, 1.0), np.full(n, 1.0), np.full(n, 1.0)]
        hist = []
        for it in range(maxit):
            # per-field norms
            nr = [np.linalg.norm(R[k*n:(k+1)*n]) for k in range(3)]
            if R0n is None: R0n = [max(x, 1e-300) for x in nr]
            hist.append(nr)
            if all(nr[k] <= tol*R0n[k] or nr[k] < s.atol[k] for k in range(3)):
                b = s.bounds_ok(U)
                return dict(conv=True, it=it, U=U, bounds=b, hist=hist)
            J = s.jac(U, Uold, dt, R)
            try:
                dU = spla.spsolve(J.tocsc(), -R)
            except Exception as e:
                return dict(conv=False, it=it, why='linear solve: %s' % e, hist=hist, U=U)
            if not np.all(np.isfinite(dU)):
                return dict(conv=False, it=it, why='nonfinite update', hist=hist, U=U)
            lam = 1.0; f0 = np.linalg.norm(R/ s.rnorm)
            for ls in range(12):
                Ut = U + lam*dU
                if reject_out and not s.bounds_ok(Ut)['ok']:
                    lam *= 0.5; continue
                Rt = s.residual(Ut, Uold, dt)
                if np.linalg.norm(Rt/s.rnorm) < f0 or ls == 11:
                    break
                lam *= 0.5
            else:
                return dict(conv=False, it=it, why='every trial out of bounds', hist=hist, U=U, Ut=U+dU, bounds=s.bounds_ok(U+dU))
            if reject_out and not s.bounds_ok(Ut)['ok']:
                return dict(conv=False, it=it, why='trial out of bounds', hist=hist, U=U, Ut=U+dU, bounds=s.bounds_ok(U+dU))
            U = Ut; R = Rt
        return dict(conv=False, it=maxit, why='maxit', hist=hist, U=U, bounds=s.bounds_ok(U))


def build(variant, wedge=True, q_mode='nodal', nex=40, ney=22, jw=4, icew=24, iceh=10, wl=12, wrows=2,
          grain_under_wedge=0.0, **kw):
    m = Model(nex, ney, variant, **kw)
    yw = jw*h_m
    Pc = (m.gy >= yw - 1e-15).astype(float)
    m.setP(Pc)
    # signed distance to ice rectangle (pore side) [x<icew h, yw<=y<yw+iceh h], wedge removes
    def ice_ind(x, y):
        inside = (x < icew*h_m) & (y < yw + iceh*h_m)
        if wedge:
            inside &= ~((x >= (icew - wl)*h_m) & (y < yw + wrows*h_m))
        return inside
    # smooth: tanh of distance computed on fine grid
    X = np.linspace(0, nex*h_m, 4*nex+1); Y = np.linspace(yw, ney*h_m, 4*(ney-jw)+1)
    XX, YY = np.meshgrid(X, Y)
    ind = ice_ind(XX, YY)
    from scipy.ndimage import distance_transform_edt
    d_in = distance_transform_edt(ind)*(h_m/4); d_out = distance_transform_edt(~ind)*(h_m/4)
    sd = d_in - d_out
    from scipy.interpolate import RegularGridInterpolator
    I = RegularGridInterpolator((Y, X), sd, bounds_error=False, fill_value=None)
    ph = np.zeros(m.nc)
    for k in range(m.nc):
        yk = max(m.gy[k], yw)   # grain controls take the pore-side edge value along the normal
        ph[k] = 0.5*(1 + np.tanh(I([[yk, m.gx[k]]])[0]/(np.sqrt(2)*W)))
    if wedge and grain_under_wedge is not None:
        sel = (m.gy < yw) & (m.gx >= (icew - wl)*h_m) & (m.gx < icew*h_m)
        ph[sel] = np.minimum(ph[sel], grain_under_wedge) if grain_under_wedge == 0.0 else ph[sel]
    if q_mode == 'nodal':
        q = Pc*ph
    else:  # L2 projection of S_g clamp(phi)
        M = (m.B.T @ sp.diags(m.w) @ m.B).tocsc()
        q = spla.spsolve(M, m.B.T @ (m.w*m.Sg*np.clip(m.B @ ph, 0, 1)))
    rv = np.full(m.nc, m.C['rvs'])
    m.rscale_dir = 1.0
    U0 = np.r_[ph, q, rv]
    m.rnorm = np.r_[np.ones(m.nc), np.ones(m.nc)*1.0, np.ones(m.nc)]
    m.atol = [1e-12, 1e-16, 1e-30]
    return m, U0

if __name__ == '__main__':
    out = open('scratch/undercut_out.txt', 'w')
    def P(*a):
        print(*a, file=out); out.flush()
    for alpha in [1.0]:
        for variant in ['S202', 'S230']:
            for wedge in [False, True]:
                for q_mode in ['nodal', 'proj']:
                    m, U0 = build(variant, wedge=wedge, q_mode=q_mode, alpha_c=alpha)
                    P('==', variant, 'wedge' if wedge else 'no wedge', 'q', q_mode, 'alpha', alpha,
                      'tau_phi %.3e' % m.C['tauS'], 'q-relation resid max %.2e' % np.abs(m.residual(U0, U0, 1.0, parts=True)['F0q']).max())
                    for dt in [1e-2, 1e-5, 1e-8, 1e-11, 1e-14]:
                        r = m.step(U0, dt)
                        b = r.get('bounds', m.bounds_ok(r['U']))
                        P('  dt %.0e conv %s it %d %s phi[%.3e, %.6f] q[%.3e, %.4f] rv[%.3e, %.3e]' % (
                            dt, r['conv'], r['it'], r.get('why', ''), b['phi'][0], b['phi'][1], b['q'][0], b['q'][1], b['rv'][0], b['rv'][1]))
    out.close()
