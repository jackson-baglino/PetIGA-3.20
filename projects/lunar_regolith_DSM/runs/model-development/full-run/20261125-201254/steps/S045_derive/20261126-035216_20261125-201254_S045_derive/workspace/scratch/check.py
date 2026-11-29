"""Self-contained checks for S045 (wetting term). Run: python scratch/check.py [name ...]"""
import sys, json, re
import numpy as np
import sympy as sp

# ---------- common symbols ----------
Wd, xi = sp.symbols('W xi_g', positive=True)
cth, K, yy, ss, xx = sp.symbols('cth K y s x', real=True)
ph = sp.symbols('phi', real=True)
th = sp.symbols('theta', real=True)
f = ph**2*(1-ph)**2                       # S039 double well, f' = 2 phi(1-phi)(1-2phi)
fp = sp.diff(f, ph)
g = 6*ph**5 - 15*ph**4 + 10*ph**3          # tilt, g' = 30 phi^2 (1-phi)^2
gp = sp.diff(g, ph)
sig = sp.sqrt(2)*Wd/6                      # nondimensional ice-gas energy (S041: lam_c = sqrt2 W/(6 d0))
fw = -sig*cth*(3*ph**2 - 2*ph**3)          # wall energy density per unit |grad psi|
fwp = sp.diff(fw, ph)


def check_s1():
    # 1D equilibrium profile and its energy
    X = sp.symbols('X', real=True)
    prof = 1/(1+sp.exp(sp.sqrt(2)*X/Wd))
    res = sp.simplify(Wd**2*sp.diff(prof, X, 2) - fp.subs(ph, prof))
    grad = sp.simplify(sp.diff(prof, X) + sp.sqrt(2)*prof*(1-prof)/Wd)
    sig_int = sp.integrate(sp.sqrt(2)*Wd*ph*(1-ph), (ph, 0, 1))
    jump = sp.simplify(fw.subs(ph, 1) - fw.subs(ph, 0))
    print('S1: W^2 phi0\'\' - f\'(phi0) =', res, '; phi0\' + sqrt2 phi0(1-phi0)/W =', grad,
          '; sigma = int W^2 phi0\'^2 =', sig_int, '; f_w(1)-f_w(0) =', jump,
          '; f_w\'(phi) =', sp.factor(fwp))


def check_s2():
    # variational derivative of the weighted functional with wall energy, 1D-in-y wall psi(y) and phi(x,y)
    x, y = sp.symbols('x y', real=True)
    P = sp.Function('phi')(x, y); Ps = sp.Function('psi')(y); U, lam = sp.symbols('U lam_c')
    Lag = Ps*(Wd**2*(sp.diff(P, x)**2+sp.diff(P, y)**2)/2 + f.subs(ph, P) - lam*U*g.subs(ph, P)) \
        + sp.diff(Ps, y)*fw.subs(ph, P)       # |grad psi| = psi' (psi increasing into pore)
    EL = sp.euler_equations(Lag, [P], [x, y])[0].lhs   # dL/dphi - div dL/dgrad phi
    # model residual (static part), sign convention of S043 R2: -div(psi W^2 grad phi) + psi f' - psi lam g' U + wet
    wet = -sp.sqrt(2)*Wd*cth*P*(1-P)*sp.diff(Ps, y)
    R2s = -sp.diff(Ps*Wd**2*sp.diff(P, x), x) - sp.diff(Ps*Wd**2*sp.diff(P, y), y) + Ps*fp.subs(ph, P) \
        - Ps*lam*gp.subs(ph, P)*U + wet
    print('S2: (dF/dphi) - (static R2 with wetting term) =', sp.simplify(sp.expand(EL - R2s)),
          '; wetting term = -sqrt2 W cth phi(1-phi)|grad psi|; at phi=0 and 1:',
          wet.subs(P, 0), wet.subs(P, 1), '; with |grad psi|=0 (no grains) it vanishes:', wet.subs(Ps, 1).doit())


def check_s3():
    # straight interface at angle a meeting a flat diffuse wall, any psi(y), U=0
    x, y, a = sp.symbols('x y a', real=True)
    Ps = sp.Function('psi')(y)
    sarg = sp.sin(a)*x - sp.cos(a)*y        # coordinate along m = (sin a, -cos a), the normal into ice
    P = 1/(1+sp.exp(-sp.sqrt(2)*sarg/Wd))
    wet = -sp.sqrt(2)*Wd*cth*P*(1-P)*sp.diff(Ps, y)
    R2s = -sp.diff(Ps*Wd**2*sp.diff(P, x), x) - sp.diff(Ps*Wd**2*sp.diff(P, y), y) + Ps*fp.subs(ph, P) + wet
    red = sp.simplify(R2s / (sp.diff(Ps, y)*sp.sqrt(2)*Wd*P*(1-P)))
    print('S3: R2(straight profile at angle a)/(sqrt2 W phi(1-phi) psi\') =', red,
          '; zero iff cos a = cth, for any psi(y) and any W/xi_g')
    # numeric spot check with the Helmholtz profile psi of S043, over the full range
    worst = 0.0
    for deg in [20, 45, 70, 90, 110, 135, 160]:
        aa = np.deg2rad(deg)
        sub = {a: aa, cth: np.cos(aa), Wd: 0.7}
        psiH = sp.Piecewise((sp.exp(y/0.5)/2, y < 0), (1 - sp.exp(-y/0.5)/2, True))
        expr = R2s.subs(Ps, psiH).doit().subs(sub)
        fn = sp.lambdify((x, y), expr, 'numpy')
        X, Y = np.meshgrid(np.linspace(-3, 3, 13), np.linspace(-2.9, 2.9, 12))
        worst = max(worst, float(np.max(np.abs(fn(X, Y)))))
    print('     Helmholtz psi (xi_g=0.5), W=0.7, angles 20..160 deg: max |R2| on a 13x12 grid =', '%.1e' % worst)


def check_s4():
    # layer integral of the SBM equation -> boundary condition; geometric meaning of the angle
    a = sp.symbols('a', real=True)
    m = sp.Matrix([sp.sin(a), -sp.cos(a)])      # unit normal into ice for an ice wedge between wall ray +x and ray at angle a
    e = sp.Matrix([sp.cos(a), sp.sin(a)])       # interface ray from contact point
    nw = sp.Matrix([0, 1])                      # wall normal into pore = grad psi/|grad psi|
    print('S4: m.e =', sp.simplify(m.dot(e)), '; |m| =', sp.simplify(m.norm()), '; n_w.m =', sp.simplify(nw.dot(m)),
          '; BC W^2 d_n phi = -f_w\'(phi) with f_w\' =', sp.factor(fwp),
          'and |grad phi| = sqrt2 phi(1-phi)/W gives d_n phi = -cth |grad phi| = |grad phi| n_w.m  =>  cos a = cth')
    # check the ice is inside the wedge: point at bisector angle a/2 has m.(p) > 0 relative to the interface line
    for deg in [20, 90, 160]:
        aa = np.deg2rad(deg); p = np.array([np.cos(aa/2), np.sin(aa/2)])
        mm = np.array([np.sin(aa), -np.cos(aa)])
        print('     a=%d deg: bisector point on the ice side (m.p>0):' % deg, bool(mm @ p > 0))


def check_s5():
    # inner expansion: coefficient of W^2 phi0' after dividing R2 by psi
    r, chi = sp.symbols('r chi', real=True)
    G, nsnw = sp.symbols('G nsnw', real=True)    # G = |grad ln psi|, nsnw = n_s . n_w
    P0 = sp.Function('phi0')(r)
    # divided static operator: W^2(phi'' + chi phi' + n_s.grad ln psi phi') - f' + lam g' U + G sqrt2 W cth phi(1-phi)
    # with phi0' = -sqrt2 phi0(1-phi0)/W (n_s from ice to gas):
    wet_div = G*sp.sqrt(2)*Wd*cth*P0*(1-P0)
    wet_as_grad = -G*cth*Wd**2*(-sp.sqrt(2)*P0*(1-P0)/Wd)
    curv = Wd**2*(chi + G*nsnw)*(-sp.sqrt(2)*P0*(1-P0)/Wd)
    total = sp.simplify((curv + wet_div)/(Wd**2*(-sp.sqrt(2)*P0*(1-P0)/Wd)))
    print('S5: wet term as W^2 phi0\' coefficient check:', sp.simplify(wet_div - wet_as_grad),
          '; total curvature coefficient =', sp.expand(total), '=> chi_ph = |grad ln psi| (n_s.n_w - cth)')
    print('     gas gap (n_s.n_w=-1): chi_ph/|grad ln psi| =', -1 - cth, '; ice film (n_s.n_w=+1):', 1 - cth,
          '; at 20 deg:', round(-1-np.cos(np.deg2rad(20)), 4), round(1-np.cos(np.deg2rad(20)), 4),
          '; at 160 deg:', round(-1-np.cos(np.deg2rad(160)), 4), round(1-np.cos(np.deg2rad(160)), 4))


def check_s6():
    # Noether (x-translation) identity for L(phi, phi_x, phi_y, y)
    x, y = sp.symbols('x y', real=True)
    P = sp.Function('phi')(x, y); Ps = sp.Function('psi')(y); U, lam = sp.symbols('U lam_c')
    Lag = Ps*(Wd**2*(sp.diff(P, x)**2+sp.diff(P, y)**2)/2 + f.subs(ph, P) - lam*U*g.subs(ph, P)) \
        + sp.diff(Ps, y)*fw.subs(ph, P)
    EL = sp.euler_equations(Lag, [P], [x, y])[0].lhs
    px, py = sp.diff(P, x), sp.diff(P, y)
    Txx = Lag - px*Ps*Wd**2*px
    Txy = -px*Ps*Wd**2*py
    ident = sp.simplify(sp.expand(sp.diff(Txx, x) + sp.diff(Txy, y) - px*EL))
    print('S6: d_x(L - phi_x dL/dphi_x) + d_y(-phi_x dL/dphi_y) - phi_x*(dF/dphi) =', ident)
    # sharp cap: identity -sigma cth + sigma - sigma K h = 0 with circle of radius R=1/K and angle theta
    R = sp.symbols('R', positive=True)
    h = R*(1-sp.cos(th))
    print('     sharp 2D cap of radius R, angle theta: -cos(theta) + 1 - h/R =', sp.simplify(-sp.cos(th) + 1 - h/R))
    # 3D spherical cap, symmetry plane: -cth*2a + arc - K*A_sec with K = 2/R
    a3 = R*sp.sin(th); arc = 2*R*th; Asec = R**2*(th - sp.sin(th)*sp.cos(th))
    print('     sharp 3D spherical cap, symmetry-plane balance -2a cos + arc - (2/R) A_sec =',
          sp.simplify(-2*a3*sp.cos(th) + arc - 2/R*Asec))
    # flat-wall moments of the Helmholtz profile
    d = sp.symbols('d', real=True)
    m0 = sp.integrate(sp.exp(d/xi)/2, (d, -sp.oo, 0)) + sp.integrate(-sp.exp(-d/xi)/2, (d, 0, sp.oo))
    m1 = sp.integrate(d*sp.exp(d/xi)/2, (d, -sp.oo, 0)) + sp.integrate(-d*sp.exp(-d/xi)/2, (d, 0, sp.oo))
    print('     Helmholtz wall: int(psi - H) =', sp.simplify(m0), '; int(psi - H) d =', sp.simplify(m1))


def check_s7():
    # sharp-ice limit (W << xi_g): L = psi sqrt(1+X'^2) - cth psi' X - K psi X ; ice x < X(y)
    y = sp.symbols('y', real=True)
    X = sp.Function('X')(y); Ps = sp.Function('psi')(y); Psi = sp.Function('Psi')(y)
    Lag = Ps*sp.sqrt(1+sp.diff(X, y)**2) - cth*sp.diff(Ps, y)*X - K*Ps*X
    EL = sp.euler_equations(Lag, [X], [y])[0].lhs
    q = sp.diff(X, y)/sp.sqrt(1+sp.diff(X, y)**2)
    # first integral: d/dy(psi q) = -cth psi' - K psi
    fi = sp.simplify(EL - (-(sp.diff(Ps*q, y)) - cth*sp.diff(Ps, y) - K*Ps))
    print('S7: EL - [-(psi q)\' - cth psi\' - K psi] =', fi)
    qsol = -cth - K*Psi/Ps
    chk = sp.simplify(sp.diff(Ps*qsol, y).subs(sp.Derivative(Psi, y), Ps) + cth*sp.diff(Ps, y) + K*Ps)
    print('     q = -cth - K Psi/psi with Psi\' = psi solves it:', chk)
    psiP = 1 - sp.exp(-y/xi)/2
    PsiP = y + xi/2*sp.exp(-y/xi)        # int_{-inf}^y psi for y>0 (Helmholtz profile)
    print('     Psi\' - psi (pore side) =', sp.simplify(sp.diff(PsiP, y) - psiP), '; Psi(0) =', PsiP.subs(y, 0))
    qP = -cth - K*PsiP/psiP
    print('     q(y) - (-cth - K y) as y->oo:', sp.limit(qP - (-cth - K*y), y, sp.oo),
          '; local q at wall y=0:', sp.simplify(qP.subs(y, 0)), '; q deep in grain:', -cth - K*xi)
    # apparent angle over the full range: integrate the shape X(y) from q and fit the outer circle
    out = []
    for deg in [20, 45, 70, 90, 110, 135, 160]:
        c = np.cos(np.deg2rad(deg)); xg = 1.0; Kv = 0.004
        ytop = 0.9*(1-c)/Kv if deg <= 90 else 40.0
        yv = np.linspace(0.0, ytop, 2000)
        qv = -c - Kv*(yv + xg/2*np.exp(-yv/xg))/(1 - np.exp(-yv/xg)/2)
        qg = -c - Kv*xg                                    # grain side value
        ok = bool(np.all(np.abs(qv) < 1) and abs(qg) < 1)
        # outer region y > 6 xi: q linear => fit q = q0 + q1 y
        sel = yv > 6*xg
        q1, q0 = np.polyfit(yv[sel], qv[sel], 1)
        out.append('%d: cos_app-cos=%.1e, K_fit/K=%.6f, q valid=%s' % (deg, -q0 - c, -q1/Kv, ok))
    print('     K xi_g = 0.004, apparent angle from a linear fit of q over y > 6 xi_g:', '; '.join(out))


def check_s8():
    # validity: q deep in grain must lie in [-1,1]: |cth + K xi_g| <= 1 ; film energy
    psi = sp.symbols('psi', positive=True)
    Ef = psi*(1 - cth) - K*xi*psi               # film edge energy/sigma in the grain tail (Psi = xi psi there)
    print('S8: d/dpsi[film energy/sigma] in grain tail =', sp.diff(Ef, psi), '(>0: no spurious film)')
    for deg in [20, 45, 90, 135, 160]:
        c = np.cos(np.deg2rad(deg))
        print('     theta=%3d: max xi_g|K| with K cth>0: 1-|cos| = %.4f' % (deg, 1 - abs(c)))
    print('     2D: K xi_g < 1-cos(theta) <=> cap height R(1-cos theta) > xi_g; 3D (K=2/R): height > 2 xi_g')


def _cap_area(deg, hmin=10.0, amin=10.0):
    # half-area of a 2D cap whose height >= hmin and base half-width >= amin (units of W)
    t = np.deg2rad(deg)
    R = max(hmin/(1-np.cos(t)), amin/np.sin(t) if deg > 90 else amin)
    return 0.5*R*R*(t - np.sin(t)*np.cos(t))


def _cap_sim(deg, xi_g=1.0, W=1.0, h=0.4, A_half=None, theta_init_off=10., T_end=900., dw=1e-3, verbose=False):
    if A_half is None:
        A_half = _cap_area(deg)
    c = np.cos(np.deg2rad(deg))
    th0 = np.deg2rad(min(max(deg + (theta_init_off if deg < 135 else -theta_init_off), 10), 170))
    R0 = np.sqrt(2*A_half/(th0 - np.sin(th0)*np.cos(th0)))
    Rt = np.sqrt(2*A_half/(np.deg2rad(deg) - np.sin(np.deg2rad(deg))*c))
    a_max = max(R0*np.sin(th0) if th0 < np.pi/2 else R0, Rt*np.sin(np.deg2rad(deg)) if deg < 90 else Rt) + 8 \
        + (8*xi_g/np.tan(min(th0, np.deg2rad(deg))) if deg < 90 else 0.0)   # foot of the interface in the grain layer
    ytop = max(R0*(1-np.cos(th0)), Rt*(1-c)) + 8
    ybot = -8*xi_g
    Nx = int(np.ceil(a_max/h)); Ny = int(np.ceil((ytop - ybot)/h))
    xc = (np.arange(Nx)+0.5)*h; yc = ybot + (np.arange(Ny)+0.5)*h
    Xg, Yg = np.meshgrid(xc, yc, indexing='ij')
    def psi_f(y): return np.where(y < 0, 0.5*np.exp(np.minimum(y, 0)/xi_g), 1 - 0.5*np.exp(-np.maximum(y, 0)/xi_g))
    def dpsi_f(y): return np.where(y < 0, 0.5*np.exp(np.minimum(y, 0)/xi_g), 0.5*np.exp(-np.maximum(y, 0)/xi_g))/xi_g
    ps = psi_f(Yg); dps = dpsi_f(Yg); w = dw + (1-dw)*ps
    yf = ybot + np.arange(Ny+1)*h
    psy = psi_f(yf)[None, :]                         # psi on y faces
    yc0 = -R0*np.cos(th0)
    Ye = np.maximum(Yg, 0.0)
    dist = np.sqrt(Xg**2 + (Ye - yc0)**2) - R0
    ph = 1/(1+np.exp(np.clip(np.sqrt(2)*dist/W, -50, 50)))
    ph = np.where((Yg < 0) & (th0 < np.pi/2), ph[:, [np.searchsorted(yc, 0.0)]], ph)
    sig = np.sqrt(2)*W/6
    dt = 0.2*h*h/W**2
    nst = int(T_end/dt)
    mu = 0.0
    for it in range(nst):
        P = np.pad(ph, 1, mode='edge')
        fx = (P[2:, 1:-1] - P[1:-1, 1:-1]); bx = (P[1:-1, 1:-1] - P[:-2, 1:-1])
        fy = (P[1:-1, 2:] - P[1:-1, 1:-1]); by = (P[1:-1, 1:-1] - P[1:-1, :-2])
        div = (ps*(fx - bx) + psy[:, 1:]*fy - psy[:, :-1]*by)/h**2
        fp = 2*ph*(1-ph)*(1-2*ph); gp = 30*ph**2*(1-ph)**2
        rest = W**2*div - ps*fp + np.sqrt(2)*W*c*ph*(1-ph)*dps
        num = np.sum(ps*gp*rest/w); den = np.sum((ps*gp)**2/w) + 1e-300
        mu = -num/den
        ph = ph + dt*(rest + mu*ps*gp)/w
    # measurements
    K = mu/sig
    j0 = np.argmin(np.abs(xc)); col = ph[0, :]
    idx = np.where((col[:-1] >= 0.5) & (col[1:] < 0.5) & (yc[:-1] > 0))[0]
    jj = idx[-1]; ytop_c = yc[jj] + (col[jj]-0.5)/(col[jj]-col[jj+1])*h
    cos_id = 1 - K*ytop_c
    # identity terms along x = 0 (axis column, half-cell from the symmetry plane)
    pyc = np.gradient(col, h)
    s_top = np.sum((ps[0]*(W**2*pyc**2/2 + col**2*(1-col)**2))[yc > 0.5*ytop_c])*h
    gcol = 6*col**5 - 15*col**4 + 10*col**3
    Heff = np.sum(ps[0]*gcol)*h
    fwc = -sig*c*(3*col**2 - 2*col**3)
    wall = np.sum(dps[0]*fwc)*h
    ident = wall - (-sig*c*0.0) + s_top - mu*Heff     # f_w(0)=0
    # contour points (rows and columns) with y > 4 xi_g
    pts = []
    for j in range(Ny):
        if yc[j] < 4*xi_g: continue
        r = ph[:, j]; k = np.where((r[:-1] >= 0.5) & (r[1:] < 0.5))[0]
        for kk in k:
            pts.append((xc[kk] + (r[kk]-0.5)/(r[kk]-r[kk+1])*h, yc[j]))
    for i in range(Nx):
        r = ph[i, :]; k = np.where((r[:-1] >= 0.5) & (r[1:] < 0.5) & (yc[:-1] > 4*xi_g))[0]
        for kk in k:
            pts.append((xc[i], yc[kk] + (r[kk]-0.5)/(r[kk]-r[kk+1])*h))
    pts = np.array(pts); px_, py_ = pts[:, 0], pts[:, 1]
    # circle centred on the axis x=0: x^2 + y^2 = 2 yc y + (R^2 - yc^2)
    Am = np.column_stack([2*py_, np.ones_like(py_)]); bm = px_**2 + py_**2
    (ycf, cc), *_ = np.linalg.lstsq(Am, bm, rcond=None)
    Rf = np.sqrt(cc + ycf**2)
    cos_fit = -ycf/Rf
    return dict(deg=deg, cos=c, cos_fit=cos_fit, cos_id=cos_id, K=K, Kfit=1/Rf, ytop=ytop_c,
                ident=ident/sig, theta_fit=np.rad2deg(np.arccos(np.clip(cos_fit, -1, 1))), N=Nx*Ny, nst=nst,
                ph=ph, xc=xc, yc=yc, A_half=A_half)


def _row(tag, r):
    return ('%s: theta_fit=%.2f, (cos_fit-cos)/2=%+.1e, (cos_id-cos)/2=%+.1e, K xi_g=%.4f, K_mu/K_fit=%.3f, identity/sigma=%+.1e'
            % (tag, r['theta_fit'], (r['cos_fit']-r['cos'])/2, (r['cos_id']-r['cos'])/2, r['K'], r['K']/r['Kfit'], r['ident']))


def check_s9():
    print('S9: 2D diffuse cap (volume-constrained relaxation of R2 with the wetting term) on a flat Helmholtz wall,')
    print('    W = xi_g = 1, h = 0.4 W, start 10 deg from the target, T_end = 6000 (20 deg) or 3000:')
    for deg in [20, 45, 70, 90, 110, 135, 160]:
        r = _cap_sim(deg, T_end=6000. if deg <= 30 else 3000.)
        print('     ' + _row('%3d deg' % deg, r))


def check_s9b():
    print('S9b: dependence on xi_g/W (h = 0.4 W) and on the mesh:')
    for xg in [0.5, 2.0]:
        for deg in [20, 160]:
            r = _cap_sim(deg, xi_g=xg, T_end=6000. if deg <= 30 else 3000.)
            t = np.deg2rad(deg); Rt = np.sqrt(2*r['A_half']/(t - np.sin(t)*np.cos(t))); a = Rt*np.sin(t)
            print('     ' + _row('xi_g/W=%.1f %3d deg' % (xg, deg), r)
                  + ' ; feet-merge weight exp(-a|tan theta|/xi_g) = %.3f (a = %.1f W)' % (np.exp(-a*abs(np.tan(t))/xg), a))
    for hh in [0.4, 0.25]:
        r = _cap_sim(90, h=hh, T_end=2000.)
        print('     ' + _row('xi_g/W=1.0 h/W=%.2f  90 deg' % hh, r))
    for hh in [0.4, 0.2]:
        r = _cap_sim(45, xi_g=0.5, h=hh, T_end=3000.)
        print('     ' + _row('xi_g/W=0.5 h/W=%.2f  45 deg' % hh, r))


def check_s10():
    import pint
    u = pint.UnitRegistry()
    W_ = 7e-7*u.m; xi_ = 5e-7*u.m; psi_ = 1*u.dimensionless
    tau = 2e4*u.s; phit = 1e-5/u.s
    terms = {
        'w tau phi_t': (1*tau*phit).to_base_units(),
        'div(psi W^2 grad phi)': (W_**2/(xi_*W_)).to_base_units(),
        'psi f\'': (1*u.dimensionless),
        'sqrt2 W cth phi(1-phi)|grad psi|': (np.sqrt(2)*W_*0.3*(psi_/xi_)).to_base_units(),
    }
    print('S10: units of R2 terms:', {k: str(v.units) for k, v in terms.items()})
    kB = 1.380649e-23*u.J/u.K; gam = 0.109*u.J/u.m**2; mw = 2.9915e-26*u.kg; rhoi = 919*u.kg/u.m**3; T = 200*u.K
    d0 = (gam*mw/(rhoi*kB*T)).to(u.m)
    chi_ph = (1/xi_)*(0.5 - 0.3)
    print('     d0 =', '%.3e' % d0.magnitude, str(d0.units), '; d0*chi_ph units:', str((d0*chi_ph).to_base_units().units),
          '; xi_g K units:', str((xi_*(1/(10e-6*u.m))).to_base_units().units))


def _split_top(s):
    out, depth, cur = [], 0, ''
    for ch in s:
        if ch == '(':
            depth += 1
        elif ch == ')':
            depth -= 1
        if ch == ',' and depth == 1:
            out.append(cur); cur = ''
        else:
            cur += ch
    out.append(cur)
    out[0] = out[0][1:]; out[-1] = out[-1][:-1]
    return [o.strip() for o in out]


WET = ('2**(1/2)*W*cth*(1 - phi(x, y, z, t))*phi(x, y, z, t)*(Derivative(psi(x, y, z, t), x)**2'
       ' + Derivative(psi(x, y, z, t), y)**2 + Derivative(psi(x, y, z, t), z)**2)**(1/2)')


def build_result():
    s43 = json.load(open('inputs/S043_answer.json'))['result_expr']
    parts = _split_top(s43)
    assert len(parts) == 9
    parts[2] = parts[2] + ' - ' + WET
    parts.append('cth_app - cth')
    return '(' + ', '.join(parts) + ')', s43


def check_result():
    res, s43 = build_result()
    fnames = ['pore_mask', 'psi', 'phi_t', 'phi', 'rho_v', 'rho_vs', 'T', 'lam_c', 'G_lim', 'tau_phi', 'sigma_v', 'D_v']
    loc = {n: sp.Function(n) for n in fnames}
    for n in ['xi_g', 'delta_w', 'W', 'a_at', 'rho_i', 'L_sub', 'k_a', 'k_i', 'k_r', 'T_0', 'C_g', 'c_i', 'c_r', 'rho_r',
              'k_B', 'gamma_iv', 'm_w', 'a_k', 'alpha_c', 'cth', 'cth_app', 'x', 'y', 'z', 't']:
        loc[n] = sp.Symbol(n)
    loc['Derivative'] = sp.Derivative
    new = sp.parse_expr(res, local_dict=loc, evaluate=False)
    old = sp.parse_expr(s43, local_dict=loc, evaluate=False)
    x, y, z, t = [loc[n] for n in 'xyzt']
    P = loc['phi'](x, y, z, t); Ps = loc['psi'](x, y, z, t)
    gpsi = sp.sqrt(sum(sp.Derivative(Ps, v)**2 for v in (x, y, z)))
    wet = sp.sqrt(2)*loc['W']*loc['cth']*P*(1-P)*gpsi
    diffs = [sp.simplify(sp.sympify(new[i]) - sp.sympify(old[i])) for i in range(9)]
    d2 = sp.simplify(diffs[2] + wet)
    toks = set(re.findall(r'[A-Za-z_][A-Za-z_0-9]*', res))
    allowed = set(loc) | {'Derivative'}
    reserved = {'Lambda', 'lambda', 'beta', 'gamma', 'zeta', 'pi', 'E', 'I', 'N', 'S', 'O', 'Q', 'sqrt', 'cos'}
    print('RESULT: len', len(new), '; new minus S043 per residual (R2 entry plus wet term):',
          [d if i != 2 else d2 for i, d in enumerate(diffs)], '; last =', new[9],
          '; tokens not allowed:', sorted(toks - allowed), '; reserved used:', sorted(toks & reserved), '; chars', len(res))
    nog = sp.simplify(sp.sympify(new[2]).subs(Ps, 1).doit() - sp.sympify(old[2]).subs(Ps, 1).doit())
    print('        no grains (psi = 1): new R2 - S043 R2 =', nog)
    open('scratch/result_expr.txt', 'w').write(res)


if __name__ == '__main__':
    names = sys.argv[1:] or ['check_s1', 'check_s2', 'check_s3', 'check_s4', 'check_s5', 'check_s6', 'check_s7',
                             'check_s8', 'check_s10', 'check_result']
    for n in names:
        globals()[n]()
