"""Checks for S222: why a gas wedge under an ice cap edge is stationary (S202 model)."""
import numpy as np
import sympy as sp

d_a = 1e-5      # delta_a (S202)
eps_d = 2.5e-4  # epsilon_d (S202)

phi, U, lam, ct, Sg, Pp, W, n = sp.symbols('phi U lambda_c cos_theta S_g Pprime W n', real=True)
f = phi**2*(1-phi)**2
g = 6*phi**5 - 15*phi**4 + 10*phi**3
fdw = 2*phi*(1-phi)*(1-2*phi)
gtl = 30*phi**2*(1-phi)**2


def check_s1():
    # S202 f_dw, g_tl are derivatives of f, g; V = f - lam U g
    print('f_dw - df/dphi:', sp.simplify(fdw - sp.diff(f, phi)),
          '; g_tl - dg/dphi:', sp.simplify(gtl - sp.diff(g, phi)),
          '; g(0), g(1):', g.subs(phi, 0), g.subs(phi, 1))


def check_s2():
    Fwet = sp.sqrt(2)*W*sp.cos(sp.Symbol('theta'))*phi*(1-phi)*sp.sqrt(Pp**2 + Sg**2*d_a**2/W**2)
    print('F_wet at theta = pi/2:', sp.simplify(Fwet.subs(sp.Symbol('theta'), sp.pi/2)))


def check_s3():
    a, c = sp.symbols('a c', nonnegative=True)
    nx, ny = sp.symbols('n_x n_y', real=True)
    # tensor a I + (1-a) c n n^T with |n| = 1, c = |grad phi|^2/N_pr in [0,1)
    M = a*sp.eye(2) + (1-a)*c*sp.Matrix([[nx*nx, nx*ny], [ny*nx, ny*ny]])
    ev = [sp.simplify(e.subs(ny**2, 1-nx**2)) for e in M.subs(ny, sp.sqrt(1-nx**2)).eigenvals()]
    print('eigenvalues of a I + (1-a) c n n^T:', ev)
    s = sp.Symbol('s', nonnegative=True)
    lo = s*d_a + 1e-5*(1-s)
    print('floor S_g delta_a + eps_c (1-S_g) at S_g=0,1:', lo.subs(s, 0), lo.subs(s, 1))


def k_of(S, P):
    r = P**2/(P**2 + d_a**2)          # W = 1
    return S + (1-S)*((1-eps_d)*r + eps_d)


def check_s4():
    # 1D: grad pore_mask = P' e_n, grad phi = phi' e_n; F1 = S_g W^2 phi' + Kphi
    php = sp.Symbol('phiprime', real=True)
    Ng = Pp**2 + d_a**2/W**2
    Pn = Pp*php/Ng
    F1 = Sg*W**2*php + W**2*(1-Sg)*((1-eps_d)*Pp*Pn + eps_d*php)
    k = Sg + (1-Sg)*((1-eps_d)*Pp**2/Ng + eps_d)
    print('F1 - W^2 k phi\':', sp.simplify(F1 - W**2*k*php))


def check_s5():
    ph = sp.Function('phi')(n)
    k = sp.Function('k')(n)
    S = sp.Function('S')(n)
    Fw = sp.Function('F')(n)
    V = (f - lam*U*g).subs(phi, ph)
    Vp = sp.diff(f - lam*U*g, phi).subs(phi, ph)
    # stationary equation: W^2 (k phi')' = S V'(phi) - F_wet
    E = W**2*(k*ph.diff(n))**2/2 - k*S*V
    lhs = sp.diff(E, n)
    rhs = -sp.diff(k*S, n)*V - k*Fw*ph.diff(n)
    # substitute (k phi')' from the equation
    kpp = (S*Vp - Fw)/W**2
    lhs_sub = lhs.subs(sp.diff(k*ph.diff(n), n), kpp)
    lhs_sub = sp.expand(lhs.subs(sp.Derivative(ph, (n, 2)), (kpp - k.diff(n)*ph.diff(n))/k))
    print('dE/dn - [-(kS)\'V - k F_wet phi\']:', sp.simplify(lhs_sub - rhs))


def profile(s):
    s = np.asarray(s, float)
    P = np.where(s < 0, 0.0, np.where(s < 1, s**2/2, np.where(s < 2, 1 - (2-s)**2/2, 1.0)))
    dP = np.where(s < 0, 0.0, np.where(s < 1, s, np.where(s < 2, 2 - s, 0.0)))
    return P, dP


def check_s6():
    # (k S_g)' >= 0 across the band, including the sub-delta_a end regions
    s = np.concatenate([np.linspace(-1, 3, 400001), 2 - np.logspace(-9, -1, 20001), np.logspace(-9, -1, 20001)])
    s = np.sort(s)
    P, dP = profile(s)
    m = k_of(P, dP)*P
    dm = np.diff(m)
    print('min increment of k S_g along n:', dm.min(), '; k S_g at ends:', m[0], m[-1])


def check_s7():
    gU = sp.Symbol('gU', nonnegative=True)  # gU = lambda U >= 0
    Vs = f - gU*g + gU
    print('V + lambda U =', sp.factor(sp.expand(f + gU*(1-g))),
          '; 1 - g factor:', sp.factor(1-g))
    xs = np.linspace(0, 1, 100001)
    for gu in [0.0, 1e-4, 2.7e-3, 0.1, 1.0]:
        vals = xs**2*(1-xs)**2 + gu*(1 - (6*xs**5 - 15*xs**4 + 10*xs**3))
        zeros = xs[vals < 1e-14]
        print(' lambda U = %g: min V + lambda U = %.3e, zeros at phi in %s' % (gu, vals.min(), np.unique(np.round(zeros, 3))))


def check_s8():
    # U < 0: sharp-wall natural BC, phi' = 0 at the wall requires V(phi_w) = V(1)
    from scipy.optimize import brentq
    for gu in [-1e-2, -1e-3, -1e-4, -1e-6]:
        F = lambda x: x**2*(1-x)**2 - gu*(6*x**5 - 15*x**4 + 10*x**3) + gu   # V(x) - V(1)
        x0 = brentq(F, 1e-12, 0.5)
        # half-film width: n from phi_w to 1/2 along W phi' = sqrt(2 (V - V(phi_w)))
        xs = np.linspace(x0, 0.5, 200001)[1:]
        Vx = xs**2*(1-xs)**2 - gu*(6*xs**5 - 15*xs**4 + 10*xs**3)
        integ = 1/np.sqrt(2*np.maximum(Vx - (x0**2*(1-x0)**2 - gu*(6*x0**5-15*x0**4+10*x0**3)), 1e-300))
        w = np.trapezoid(integ, xs)
        print(' lambda U = %g: wall value phi_w = %.3e, wall-to-midpoint distance = %.2f W' % (gu, x0, w))


def relax(theta_deg, gu, d0, T=400.0, h=0.05, Lp=30.0):
    """1D gradient flow tau phi_t = -(stationary residual), tau = W = 1, w = 1."""
    s = np.arange(-4.0, Lp + h/2, h)
    P, dP = profile(s)
    sm = 0.5*(s[1:] + s[:-1])
    Pm, dPm = profile(sm)
    km = k_of(Pm, dPm)
    ct_ = np.cos(np.radians(theta_deg))
    wn = np.sqrt(dP**2 + P**2*d_a**2)
    ph = 0.5*(1 + np.tanh((s - 1 - d0)/np.sqrt(2)))
    dt = 0.2*h*h
    nst = int(T/dt)
    for _ in range(nst):
        fl = km*np.diff(ph)/h
        div = np.zeros_like(ph)
        div[1:-1] = (fl[1:] - fl[:-1])/h
        div[0] = fl[0]/h*2
        div[-1] = -fl[-1]/h*2
        loc = P*2*ph*(1-ph)*(1-2*ph) - P*gu*30*ph**2*(1-ph)**2 - np.sqrt(2)*ct_*ph*(1-ph)*wn
        ph = ph + dt*(div - loc)
    i1 = np.argmin(abs(s - 1.0))
    gas = np.trapezoid(P*(1-ph), s)   # gas per unit wall area in units of W
    return ph[i1], gas


def check_s9():
    for th in [20, 90, 160]:
        for d0 in [1.0, 3.0]:
            pw, gas = relax(th, 0.0, d0, T=100.0)
            print(' theta %3d, lambda U = 0, start film %.0f W: after 100 tau phi(wall) = %.4f, gas = %.3e W' % (th, d0, pw, gas))


def check_s10():
    sys_path_add()
    import scan
    for th, gu in [(150, 0.0), (150, 2.7e-3), (160, 0.0), (160, 2.7e-3)]:
        res = scan.run(th, gu, 1.0, 400.0, report=(400,))
        print(' theta %d lambdaU %.1e: t=%d gas=%.4f W pos=%.3f W max|phi_t|=%.1e' % ((th, gu) + res[0]))
    import variants
    for th in [142, 145, 148]:
        gg, r = variants.run(th, 0.0, 1.0, 300.0)
        print(' theta %d lambdaU 0: gas after 300 tau = %.4f W' % (th, gg))


def check_s11():
    sys_path_add()
    import bandwidth
    for hb in [1.0, 0.5, 0.25]:
        for th in [150, 160]:
            gg, r = bandwidth.run(th, 0.0, 1.0, 200.0, hb=hb)
            print(' h_m = %.2f W, theta %d: gas after 200 tau = %.4f W' % (hb, th, gg))


def check_s12():
    # W bounds of S202 (upper) at the S202 parameter values
    eps_chi, R_min, eps_q, ell_T, J_k, k_a, k_i, G_g = 0.04, 2.5e-6, 0.05, 2.5e-5, 3.352, 0.02, 2.29, 3.36120802
    s_cap, gam, m_w, rho_i, k_B, T_off, U_imax = 0.5, 0.109, 2.9915e-26, 919.0, 1.380649e-23, 273.15, 0.008
    b = [np.sqrt(eps_chi)*R_min, eps_q*ell_T/(2*J_k*(1-k_a/k_i)), eps_q*ell_T/(2*G_g),
         6*s_cap*gam*m_w/(np.sqrt(2)*rho_i*k_B*T_off*U_imax)]
    Wmax = min(b)
    h = 1.5e-7
    print('W upper bounds (m):', ['%.3e' % x for x in b], '; W_max = %.3e' % Wmax)
    for m in [2, 4]:
        hm = Wmax/m
        nel = (90e-6/hm)*(48e-6/hm)
        print(' h_m = W_max/%d = %.3e m: elements %.3e, unknowns (4 fields) %.3e vs limit 8e5' % (m, hm, nel, 4*nel))
    print(' S202 mesh: elements %.3e, unknowns %.3e' % (600*320, 4*600*320))


def check_units():
    import pint
    u = pint.UnitRegistry()
    Wq = 1.5e-7*u.m
    php = 1/(1e-7*u.m)
    terms = {'W^2 (k phi\')^2/2': (Wq**2*php**2/2), 'k S_g V': 0.1*u.dimensionless,
             'lambda_c U_s': 27*1e-4*u.dimensionless,
             'k F_wet phi\' dn': (np.sqrt(2)*Wq*1*(1/Wq)*0.25*php*(1e-7*u.m))}
    for k_, v in terms.items():
        print(' %s: %s' % (k_, v.to_base_units().units))


def sys_path_add():
    import sys
    if 'scratch' not in sys.path:
        sys.path.insert(0, 'scratch')


if __name__ == '__main__':
    import sys
    which = sys.argv[1:] or ['check_s1', 'check_s2', 'check_s3', 'check_s4', 'check_s5', 'check_s6', 'check_s7', 'check_s8']
    for w in which:
        print('==', w)
        globals()[w]()
