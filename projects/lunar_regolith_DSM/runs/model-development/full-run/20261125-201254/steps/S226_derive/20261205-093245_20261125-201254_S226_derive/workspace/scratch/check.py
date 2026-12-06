"""Checks for S226: positive definiteness of the S202 water conductance and the
consequences for a stationary state with a vapor gradient."""
import json
import numpy as np
import sympy as sp

rng = np.random.default_rng(1)
da = 1e-5          # delta_a
ec = 1e-5          # eps_c (S221)
dw = 1e-6          # delta_w
W = 1.5e-7         # W = h_m

# model constants (S202 values)
m_w = 2.9915e-26; k_B = 1.380649e-23; rho_i = 919.0; gam = 0.109
kp = [-5865.0, 22.24, 0.01375, -3.403e-05, 2.697e-08, 0.6918]
D_wa0, T_wa0, n_wa = 2.178e-05, 273.15, 1.81


def P_vs(T):
    return np.exp(kp[0]/T + kp[1] + kp[2]*T + kp[3]*T**2 + kp[4]*T**3 + kp[5]*np.log(T))


def rho_vs(T):
    return m_w*P_vs(T)/(k_B*T)


def D_v(T):
    return D_wa0*(T/T_wa0)**n_wa


def a_s_num(phi):
    v = phi - 1 - da/4
    B = np.minimum(np.maximum(v, 0), da/2)**2/da + np.maximum(v - da/2, 0)
    g = 1 - phi + B
    return da + (1 - da)*g


def M_w(phi, gphi, Sg):
    """conductance / D_v (isothermal, T cancels): S_g [a I + (1-a) gphi gphi^T/N_pr] + eps_c (1-S_g) I"""
    a = a_s_num(phi)
    N = gphi @ gphi + da**2/W**2
    d = len(gphi)
    return Sg*(a*np.eye(d) + (1 - a)*np.outer(gphi, gphi)/N) + ec*(1 - Sg)*np.eye(d)


def check_s1():
    a, r, gx, gy, gz, N = sp.symbols('a r g_x g_y g_z N', real=True)
    g = sp.Matrix([gx, gy, gz])
    M = a*sp.eye(3) + (1 - a)*g*g.T/N
    # eigenvector g: M g = (a + (1-a)|g|^2/N) g
    lam_n = sp.simplify(((M*g)[0]/gx))
    t1 = sp.Matrix([gy, -gx, 0])
    lam_t = sp.simplify((M*t1)[0]/gy)
    print('M g / g_x =', lam_n, '; M t / t =', lam_t,
          '; lam_n - [a(1-r)+r] at r=|g|^2/N:',
          sp.simplify(lam_n - (a*(1 - r) + r)).subs(r, (gx**2+gy**2+gz**2)/N).simplify())


def check_s2():
    phis = np.linspace(-0.5, 1.5, 2000001)
    a = a_s_num(phis)
    i = np.argmin(a)
    print('min a_s over phi in [-0.5,1.5]: %.6e at phi-1 = %.3e ; delta_a(1+delta_a)/2 = %.6e ; max a_s: %.4f'
          % (a[i], phis[i] - 1, da*(1 + da)/2, a.max()))
    print('a_s on [0,1]: min %.3e (phi=1) max %.3f (phi=0)' % (a_s_num(1.0), a_s_num(0.0)))


def check_s3():
    worst = np.inf
    worst_ratio = np.inf
    for _ in range(200000):
        phi = rng.uniform(-0.2, 1.2)
        Sg = rng.choice([rng.uniform(0, 1), 0.0, 1.0, rng.uniform(0, 1e-5)])
        mag = 10**rng.uniform(-3, 9)
        gphi = rng.normal(size=3); gphi *= mag/np.linalg.norm(gphi)
        lam = np.linalg.eigvalsh(M_w(phi, gphi, Sg))
        floor = Sg*min(a_s_num(phi), 1.0) + ec*(1 - Sg)
        worst = min(worst, lam.min())
        worst_ratio = min(worst_ratio, lam.min()/floor)
    print('min eigenvalue of M_w over 2e5 random states: %.3e ; min lam_min/[S_g min(a_s,1)+eps_c(1-S_g)]: %.6f'
          % (worst, worst_ratio))
    print('global floor min(delta_a(1+delta_a)/2, eps_c) = %.3e' % min(da*(1 + da)/2, ec))


def bspline2_basis(n_el, L):
    """open-knot quadratic B-splines on [0,L]; return function giving (N, dN) at x"""
    kn = np.concatenate([[0, 0], np.linspace(0, L, n_el + 1), [L, L]])
    nb = n_el + 2

    def basis(x):
        # Cox-de Boor
        p = 2
        N0 = np.array([1.0 if (kn[i] <= x < kn[i+1]) or (x == L and kn[i] < kn[i+1] == L) else 0.0
                       for i in range(len(kn) - 1)])
        N = N0
        for k in range(1, p + 1):
            Nn = np.zeros(len(kn) - 1 - k)
            for i in range(len(Nn)):
                t1 = 0.0 if kn[i+k] == kn[i] else (x - kn[i])/(kn[i+k] - kn[i])*N[i]
                t2 = 0.0 if kn[i+k+1] == kn[i+1] else (kn[i+k+1] - x)/(kn[i+k+1] - kn[i+1])*N[i+1]
                Nn[i] = t1 + t2
            if k == p - 1:
                Nm = Nn.copy()
            N = Nn
        dN = np.zeros(nb)
        for i in range(nb):
            a1 = 0.0 if kn[i+2] == kn[i] else 2/(kn[i+2] - kn[i])*Nm[i]
            a2 = 0.0 if kn[i+3] == kn[i+1] else 2/(kn[i+3] - kn[i+1])*Nm[i+1]
            dN[i] = a1 - a2
        return N, dN
    return basis, nb, kn


def gauss_pts(n_el, L):
    g, w = np.polynomial.legendre.leggauss(3)
    h = L/n_el
    xs, ws = [], []
    for e in range(n_el):
        xs += list(e*h + h*(g + 1)/2); ws += list(w*h/2)
    return np.array(xs), np.array(ws)


def check_s4():
    # 2D tensor p=2 Galerkin stiffness with the S202 anisotropic M_w at Gauss points
    n_el, L = 12, 12*W
    basis, nb, kn = bspline2_basis(n_el, L)
    xs, ws = gauss_pts(n_el, L)
    B = [basis(min(x, L*(1 - 1e-14))) for x in xs]
    ndof = nb*nb
    for case in ['wedge', 'thin_gap']:
        K = np.zeros((ndof, ndof))
        for i, (xi, wi) in enumerate(zip(xs, ws)):
            Nx, dNx = B[i]
            for j, (yj, wj) in enumerate(zip(xs, ws)):
                Ny, dNy = B[j]
                # geometry: grain wall at y < 2W (S_g ramp), ice above a wedge surface
                Sg = np.clip((yj - 1.0*W)/(2*W), 0, 1)
                if case == 'wedge':
                    surf = 3*W + 0.4*(xi - 6*W)
                else:
                    surf = 2.3*W  # ice pressed onto the band: gap thinner than W
                s = (yj - surf)/(np.sqrt(2)*W)
                phi = 0.5*(1 + np.tanh(s))
                dphi = 0.5/np.cosh(s)**2/(np.sqrt(2)*W)
                nrm = np.array([-0.4, 1.0]) if case == 'wedge' else np.array([0.0, 1.0])
                gphi = dphi*nrm
                M = M_w(phi, gphi, Sg)
                G = np.stack([np.kron(dNx, Ny), np.kron(Nx, dNy)])  # 2 x ndof
                K += wi*wj*G.T @ M @ G
        ev, evec = np.linalg.eigh(K)
        v0 = evec[:, 0]
        print('%s: two smallest eigenvalues %.3e %.3e (largest %.3e) ; null vector spread %.1e ; K symmetric: %s'
              % (case, ev[0], ev[1], ev[-1], np.ptp(v0)/abs(v0.mean()), np.allclose(K, K.T)))


def check_s5():
    T = sp.symbols('T', positive=True)
    k0, k1, k2, k3, k4, k5, C, kB, mw = sp.symbols('k0 k1 k2 k3 k4 k5 C k_B m_w', real=True)
    P = sp.exp(k0/T + k1 + k2*T + k3*T**2 + k4*T**3 + k5*sp.log(T))
    rvs = mw*P/(kB*T)
    rho = C/T  # rho T uniform
    U1 = sp.simplify(rho/rvs)
    print('(1+U_s) at uniform rho_v T_K =', U1)
    dlnP = sp.diff(sp.log(P), T)
    T0 = 253.15
    val = float(dlnP.subs({k0: kp[0], k2: kp[2], k3: kp[3], k4: kp[4], k5: kp[5], T: T0}))
    dU = 2e-4 - 1.65e-4
    print('d ln P_vs/dT at 253.15 K = %.5f 1/K ; Delta T needed for Delta U_s = %.2e : %.2e K' % (val, dU, dU/val))


def check_s6():
    T = 253.15
    rvs = rho_vs(T); D = D_v(T)
    dU = 3.5e-5; drho = dU*rvs; t = 1.4e5
    print('rho_vs(253.15 K) = %.4e kg/m^3 ; D_v = %.4e m^2/s ; Delta rho = %.3e' % (rvs, D, drho))
    for name, kap, ell in [('gas path, 5 um', 1.0, 5e-6), ('ice seal delta_a, 1 um', da, 1e-6),
                           ('grain eps_c, 5 um', ec, 5e-6)]:
        flux = D*kap*drho/ell
        dx = flux*t/rho_i
        print('%s: flux %.2e kg m^-2 s^-1, ice moved in 1.4e5 s: %.2e m = %.2e W ; relaxation time of Delta rho over ell: %.1e s'
              % (name, flux, dx, dx/W, ell**2/(D*kap)))


def check_s7():
    m = json.load(open('inputs/S202_model.json'))
    funcs = {f['name']: f['expr'] for f in m['functions']}
    import re
    def deps(name, seen=None):
        seen = set() if seen is None else seen
        toks = set(re.findall(r'[A-Za-z_][A-Za-z_0-9]*', funcs[name]))
        for tkn in toks:
            if tkn not in seen:
                seen.add(tkn)
                if tkn in funcs:
                    deps(tkn, seen)
        return seen
    for nm in ['Jw_x', 'J_x', 'Jc_x']:
        d = deps(nm)
        print(nm, ': depends on delta_w:', 'delta_w' in d, '; w_b:', 'w_b' in d, '; chi_b/Kphi:', any(s in d for s in ['Kphi_x', 'chi_b']),
              '; W:', 'W' in d, '; via:', sorted(s for s in d if s in ['N_pr', 'G_n', 'a_s', 'g_c', 'B_c']))


def check_units():
    import pint
    u = pint.UnitRegistry()
    D = 1e-5*u.m**2/u.s; T = 253*u.K; rho = 1e-3*u.kg/u.m**3; L = 1e-6*u.m
    grT = rho*T/L; gphi = 1/L; Npr = gphi**2
    Gn = gphi*grT/Npr
    t1 = D*grT/T; t2 = D*gphi*Gn/T
    print('a_s term:', t1.to_base_units().units, '; projected term:', t2.to_base_units().units,
          '; r = |grad phi|^2/N_pr:', (gphi**2/Npr).to_base_units().units)
    flux = D*rho/L; dx = flux*(1*u.s)/(919*u.kg/u.m**3)
    print('ice displacement flux t/rho_i:', dx.to_base_units().units,
          '; dlnP/dT * DeltaT:', ((1/u.K)*(1*u.K)).to_base_units().units)


if __name__ == '__main__':
    for f in [check_s1, check_s2, check_s3, check_s4, check_s5, check_s6, check_s7, check_units]:
        print('---', f.__name__); f()
