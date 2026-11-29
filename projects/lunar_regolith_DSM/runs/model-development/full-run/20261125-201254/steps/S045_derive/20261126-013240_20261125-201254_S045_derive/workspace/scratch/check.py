"""Self-contained checks for S045 (wetting at ice-grain contacts). Run: python scratch/check.py [name ...]"""
import sys, json
import numpy as np
import sympy as sp

# ---------------------------------------------------------------- shared symbols
xs, ys = sp.symbols('x y', real=True)
Wsym, ct = sp.symbols('W cos_theta', positive=True)
th = sp.symbols('theta', positive=True)
p = sp.symbols('p', real=True)          # phase-field value as a plain variable


def fprime(q):
    return 2*q*(1 - q)*(1 - 2*q)


def fw_prime(q, W, c):
    """derivative of the wall energy density, S1"""
    return -sp.sqrt(2)*W*c*q*(1 - q)


def tanh_profile(s, W):
    return (1 + sp.tanh(s/(sp.sqrt(2)*W)))/2


# ---------------------------------------------------------------- S1: variational derivative
def check_s1():
    phi = sp.Function('phi')(xs, ys)
    psi = sp.Function('psi')(xs, ys)
    fw = sp.Function('f_w')
    # energy density of the weighted functional plus wall energy
    e = psi*(Wsym**2/2*(sp.diff(phi, xs)**2 + sp.diff(phi, ys)**2) + phi**2*(1 - phi)**2) \
        + sp.sqrt(sp.diff(psi, xs)**2 + sp.diff(psi, ys)**2)*fw(phi)
    from sympy.calculus.euler import euler_equations
    eq = euler_equations(e, [phi], [xs, ys])[0].lhs   # dL/dphi - div dL/dgrad phi
    target = -sp.diff(psi*Wsym**2*sp.diff(phi, xs), xs) - sp.diff(psi*Wsym**2*sp.diff(phi, ys), ys) \
        + psi*fprime(phi) + sp.sqrt(sp.diff(psi, xs)**2 + sp.diff(psi, ys)**2)*sp.diff(fw(phi), phi)
    print('S1: deltaF/dphi - [-div(psi W^2 grad phi) + psi f\' + |grad psi| f_w\'] =', sp.simplify(eq - target))


# ---------------------------------------------------------------- S2: Young calibration
def check_s2():
    s = sp.symbols('s', real=True)
    prof = tanh_profile(s, Wsym)
    dprof = sp.diff(prof, s)
    # first integral: W^2 phi'^2 /2 = f(phi)  =>  phi' = sqrt2 phi(1-phi)/W
    fi = sp.simplify((dprof - sp.sqrt(2)*prof*(1 - prof)/Wsym).rewrite(sp.exp))
    sig = sp.integrate(Wsym*sp.sqrt(2)*p*(1 - p), (p, 0, 1))  # = int W^2 phi'^2 ds = int W^2 phi' dphi
    dfw = sp.integrate(fw_prime(p, Wsym, ct), (p, 0, 1))
    gri_minus_grv = sp.simplify(dfw/sig)      # (gamma_ri - gamma_rv)/gamma_iv with H = gamma_iv/sigma_phi
    print('S2: phi\' - sqrt2 phi(1-phi)/W =', fi, '; sigma_phi =', sig,
          '; f_w(1)-f_w(0) =', sp.simplify(dfw), '; (gamma_ri-gamma_rv)/gamma_iv =', gri_minus_grv,
          '; Young residual (gamma_rv-gamma_ri) - gamma_iv cos(theta) =', sp.simplify(-gri_minus_grv - ct))
    # lam_c of S041 equals sigma_phi/d_0
    rho_i, kB, T, giv, mw = sp.symbols('rho_i k_B T gamma_iv m_w', positive=True)
    d0 = giv*mw/(rho_i*kB*T)
    lam = sp.sqrt(2)*Wsym*rho_i*kB*T/(6*giv*mw)
    print('    lam_c - sigma_phi/d_0 =', sp.simplify(lam - sig/d0))


# ---------------------------------------------------------------- S4: sharp-wall limit
def check_s4():
    # flat wall profile of S043: psi = exp(d/xi)/2 (d<0), 1 - exp(-d/xi)/2 (d>0)
    d, xi = sp.symbols('d xi_g', positive=True)
    q0, q1 = sp.symbols('q0 q1', real=True)   # phi(wall), phi'(wall) treated as constants across the layer
    psi_m = sp.exp(-d/xi)/2       # grain side at depth d
    psi_p = 1 - sp.exp(-d/xi)/2   # pore side at height d
    int_dpsi = sp.integrate(sp.diff(psi_m, d), (d, 0, sp.oo))*(-1) + sp.integrate(sp.diff(psi_p, d), (d, 0, sp.oo))
    # integral of div(psi W^2 grad phi) across the layer = W^2 phi'(outer) - 0
    flux_jump = Wsym**2*q1*1 - Wsym**2*q1*0
    bc = sp.solve(sp.Eq(-flux_jump + fw_prime(q0, Wsym, ct)*int_dpsi, 0), q1)[0]
    print('S4: int |grad psi| dd across wall =', sp.simplify(int_dpsi), '; boundary condition phi_d =', sp.factor(bc))
    # size of the dropped terms: int psi (f' terms) dd over the layer relative: grain side int psi dd = xi/2
    print('    int_grain psi dd =', sp.integrate(psi_m, (d, 0, sp.oo)), '; int_pore (1-psi) dd =',
          sp.integrate(1 - psi_p, (d, 0, sp.oo)), '(dropped terms are O(xi_g/W) of the kept ones)')


# ---------------------------------------------------------------- S5: straight interface, sharp wall
def check_s5():
    tm = sp.symbols('theta_m', positive=True)
    s = -xs*sp.sin(tm) - ys*sp.cos(tm)     # increasing into the ice; m = (-sin, -cos)
    phi = tanh_profile(s, Wsym)
    bulk = sp.simplify((Wsym**2*(sp.diff(phi, xs, 2) + sp.diff(phi, ys, 2)) - fprime(phi)).rewrite(sp.exp))
    bc = Wsym**2*sp.diff(phi, ys) - fw_prime(phi, Wsym, sp.cos(th))
    # write with u = tanh(s/(sqrt2 W)): phi = (1+u)/2, phi(1-phi) = (1-u^2)/4
    u = sp.symbols('u', real=True)
    targ = sp.tanh(s/(sp.sqrt(2)*Wsym))
    bcu = bc.subs(targ, u)
    assert not bcu.has(sp.tanh), bcu
    ratio = sp.simplify(sp.factor(bcu/((1 - u**2)/4)))
    print('S5: bulk W^2 lap phi - f\' =', bulk, '; BC residual / (phi(1-phi)) =', ratio)
    sol = sp.solve(sp.Eq(ratio, 0), sp.cos(tm))
    print('    => cos(theta_m) =', sol)
    # numeric over the full range with the exact form, residual at many wall points
    worst = 0.0
    for deg in [20, 30, 45, 60, 75, 90, 105, 120, 135, 150, 160]:
        t = np.deg2rad(deg)
        f = sp.lambdify((xs, ys, Wsym, tm, th), bc, 'numpy')
        xx = np.linspace(-5, 5, 41)
        r = np.max(np.abs(f(xx, 0*xx, 1.0, t, t)))
        worst = max(worst, r)
    print('    max |BC residual| at y=0, x in [-5W,5W], theta_m = theta in 20..160 deg: %.2e' % worst)


# ---------------------------------------------------------------- S6: finite xi_g, exact with any psi(y)
def check_s6():
    psi = sp.Function('psi')(ys)
    s = -xs*sp.sin(th) - ys*sp.cos(th)
    phi = tanh_profile(s, Wsym)
    R2 = -sp.diff(psi*Wsym**2*sp.diff(phi, xs), xs) - sp.diff(psi*Wsym**2*sp.diff(phi, ys), ys) \
        + psi*fprime(phi) + sp.diff(psi, ys)*fw_prime(phi, Wsym, sp.cos(th))
    print('S6: static R2 (U=0) for straight interface at theta, arbitrary psi(y):', sp.simplify(R2.rewrite(sp.exp)))
    # same without wetting (S043): residual left
    R2n = R2 - sp.diff(psi, ys)*fw_prime(phi, Wsym, sp.cos(th))
    print('    without the wetting term, residual / (psi\' W^2 phi_s) =',
          sp.simplify((R2n/(sp.diff(psi, ys)*Wsym*sp.sqrt(2)*phi*(1 - phi))).rewrite(sp.exp)))


# ---------------------------------------------------------------- S7: phantom curvature with wetting
def check_s7():
    # decompose -R2/psi = W^2 [phi'' - (chi + chi_ph) phi'] - f' in the local frame
    # take a general 2D interface given by s(x,y): use a circle of radius Rc centred at (x0,y0) to have chi != 0
    Rc, x0, y0 = sp.symbols('R_c x_0 y_0', positive=True)
    psi = sp.Function('psi')(ys)
    r = sp.sqrt((xs - x0)**2 + (ys - y0)**2)
    s = Rc - r                     # into the ice (disk of ice): m = -grad r, n = grad r
    Fv, Fs, Fss = sp.symbols('F F_s F_ss', real=True)   # phi, phi'(s), phi''(s) at the point
    sx, sy = sp.diff(s, xs), sp.diff(s, ys)
    # chain rule: phi_x = F_s s_x ; div(psi grad phi) = psi (F_ss |grad s|^2 + F_s lap s) + psi_y F_s s_y
    divpsi = psi*(Fss*(sx**2 + sy**2) + Fs*(sp.diff(s, xs, 2) + sp.diff(s, ys, 2))) + sp.diff(psi, ys)*Fs*sy
    # wetting term with phi(1-phi) replaced by W phi'/sqrt2 (equilibrium-profile relation, inner region)
    wet = -sp.sqrt(2)*Wsym*sp.cos(th)*(Wsym*Fs/sp.sqrt(2))*sp.diff(psi, ys)
    expr = Wsym**2*divpsi/psi - wet/psi
    chi = 1/r                        # curvature of the disk (convex ice)
    n_dot_nw = (ys - y0)/r
    chi_ph = sp.diff(psi, ys)/psi*(n_dot_nw - sp.cos(th))
    target = Wsym**2*(Fss - (chi + chi_ph)*Fs)
    dif = sp.simplify(expr - target)
    print('S7: W^2 div(psi grad phi)/psi - |grad psi| f_w\'/psi - W^2[phi\'\' - (chi + chi_ph) phi\'] =', dif)
    # numbers: gas gap (n = -n_w) and ice film (n = +n_w) factors
    for deg in [20, 60, 90, 120, 160]:
        c = np.cos(np.deg2rad(deg))
        print('    theta=%3d deg: gas-gap factor (n.n_w - cos) = %+.4f ; ice-film factor = %+.4f' % (deg, -1 - c, 1 - c))


# ---------------------------------------------------------------- S8: Young energies of a gas layer / ice film
def check_s8():
    giv, grv, gri = sp.symbols('gamma_iv gamma_rv gamma_ri', positive=True)
    young = {grv: gri + giv*ct}
    gas = sp.simplify((giv + grv - gri).subs(young))
    film = sp.simplify((giv + gri - grv).subs(young))
    print('S8: excess energy of a gas layer gamma_iv + gamma_rv - gamma_ri =', gas,
          '; of an ice film gamma_iv + gamma_ri - gamma_rv =', film)
    # integral of the phantom chemical potential across the wall layer (pore side) in units of W^2 phi':
    d, xi = sp.symbols('d xi_g', positive=True)
    psi_p = 1 - sp.exp(-d/xi)/2
    lnint = sp.integrate(sp.diff(sp.log(psi_p), d), (d, 0, sp.oo))
    print('    int_0^inf d_d ln psi dd (pore side) =', sp.simplify(lnint), '=', float(lnint))
    for deg in [20, 160]:
        c = np.cos(np.deg2rad(deg))
        print('    theta=%d: 1+cos = %.4f, 1-cos = %.4f' % (deg, 1 + c, 1 - c))


# ---------------------------------------------------------------- numerics helpers
def psi_flat(y, xi):
    """S043 flat-wall psi, wall at y=0, pore y>0"""
    if xi == 0:
        return (y > 0).astype(float), np.zeros_like(y)
    ps = np.where(y < 0, 0.5*np.exp(np.minimum(y, 0)/xi), 1 - 0.5*np.exp(-np.maximum(y, 0)/xi))
    dps = np.where(y < 0, 0.5*np.exp(np.minimum(y, 0)/xi)/xi, 0.5*np.exp(-np.maximum(y, 0)/xi)/xi)
    return ps, dps


def relax_1d(xi, cdeg, phi0, y, U=0.0, lam=0.0, tend=400.0, dw=1e-6, W=1.0):
    h = y[1] - y[0]
    ps, dps = psi_flat(y, xi)
    w = dw + (1 - dw)*ps
    c = np.cos(np.deg2rad(cdeg))
    phi = phi0.copy()
    psf = 0.5*(ps[1:] + ps[:-1])
    dt = 0.2*h*h/W**2
    nst = int(tend/dt)
    for _ in range(nst):
        fl = psf*W**2*(phi[1:] - phi[:-1])/h
        div = np.zeros_like(phi)
        div[:-1] += fl
        div[1:] -= fl
        div /= h
        rhs = div - ps*2*phi*(1 - phi)*(1 - 2*phi) + np.sqrt(2)*W*c*phi*(1 - phi)*dps \
            + ps*lam*30*phi**2*(1 - phi)**2*U
        phi += dt*rhs/w
    return phi, ps, w


# ---------------------------------------------------------------- S9: gas gap closes, full theta range
def check_s9():
    W = 1.0
    xi = 0.5/0.7    # xi_g = 0.5 um with W = 0.7 um
    y = np.arange(-8*xi, 12.0, 0.1)
    gap = 1.5/0.7
    out = []
    for deg in [20, 60, 90, 120, 160]:
        phi0 = 0.5*(1 + np.tanh((y - gap)/(np.sqrt(2)*W)))
        phi0[y < 0] = 0.0
        ps, _ = psi_flat(y, xi)
        w0 = 1e-6 + (1 - 1e-6)*ps
        g0 = np.sum(w0*(1 - phi0))*0.1
        phi, ps, w = relax_1d(xi, deg, phi0, y, tend=300.0)
        g1 = np.sum(w*(1 - phi))*0.1
        gmax = np.max((1 - phi)[ps > 0.01])
        out.append('theta=%d: gas content %.3f W -> %.2e W, max(1-phi) where psi>0.01: %.2e' % (deg, g0, g1, gmax))
    print('S9 (U=0, xi_g/W=0.714, gap 2.14 W): ' + ' ; '.join(out))
    # growing ice (U>0) against the grain
    out = []
    for deg in [20, 90, 160]:
        phi0 = 0.5*(1 + np.tanh((y - 6.0)/(np.sqrt(2)*W)))
        phi0[y < 0] = 0.0
        phi, ps, w = relax_1d(xi, deg, phi0, y, U=0.01, lam=1.0, tend=600.0)
        g1 = np.sum(w*(1 - phi))*0.1
        out.append('theta=%d: final gas content %.2e W' % (deg, g1))
    print('    growing ice (lam U = 0.01), front from 6 W: ' + ' ; '.join(out))


# ---------------------------------------------------------------- S10: ice kept out of grains
def check_s10():
    q = sp.symbols('q', real=True)
    term = fw_prime(q, Wsym, ct)
    print('S10: wetting term at phi=0:', term.subs(q, 0), '; at phi=1:', term.subs(q, 1))
    xi = 1.0
    for dw in [1e-6, 1e-3]:
        rows = []
        for dd in [1, 3, 7, 14, 20]:
            ps = 0.5*np.exp(-dd/xi)
            w = dw + (1 - dw)*ps
            rows.append('d=%dxi: |grad psi| xi/w=%.2e, max f_i = w = %.2e' % (dd, ps/w, w))
        print('    delta_w=%g: ' % dw + '; '.join(rows))
    print('    int over grain side of w dd (upper bound of ice per wall area, delta_w->0) = xi_g/2')


# ---------------------------------------------------------------- 2D cap
def cap_angle(deg, xi, W=1.0, h=0.5, Hcap=10.0, tend=None, dw=1e-6, verbose=False):
    t = np.deg2rad(deg)
    c = np.cos(t)
    R = max(Hcap/(1 - c), 12.0)
    yc = -R*c
    b = R*np.sin(t) if deg < 90 else R
    Lx = b + 8*W
    Ly = yc + R + 8*W
    yb = -(6*xi + 2*h) if xi > 0 else 0.0
    x = np.arange(0.5*h, Lx, h)
    if xi > 0:
        y = np.arange(yb, Ly, h)
    else:
        y = np.arange(0.5*h, Ly, h)     # sharp wall at y=0 (cell faces)
    X, Y = np.meshgrid(x, y, indexing='ij')
    ps1, dps1 = psi_flat(y, xi) if xi > 0 else (np.ones_like(y), np.zeros_like(y))
    ps = np.broadcast_to(ps1, X.shape).copy()
    dps = np.broadcast_to(dps1, X.shape).copy()
    w = dw + (1 - dw)*ps
    r = np.sqrt(X**2 + (Y - yc)**2)
    phi = 0.5*(1 + np.tanh((R - r)/(np.sqrt(2)*W)))
    psx = 0.5*(ps[1:, :] + ps[:-1, :])
    psy = 0.5*(ps[:, 1:] + ps[:, :-1])
    dt = 0.2*h*h/W**2
    if tend is None:
        tend = 0.3*R**2/W**2 + 300
    nst = int(tend/dt)
    mass0 = np.sum(w*phi)
    half = None
    for it in range(nst):
        if it == nst//2:
            half = measure(phi, x, y, h, xi, W)
        fx = psx*W**2*(phi[1:, :] - phi[:-1, :])/h
        fy = psy*W**2*(phi[:, 1:] - phi[:, :-1])/h
        div = np.zeros_like(phi)
        div[:-1, :] += fx
        div[1:, :] -= fx
        div[:, :-1] += fy
        div[:, 1:] -= fy
        if xi == 0:
            # sharp wall at y=0: flux W^2 phi_y = -sqrt2 W cos phi(1-phi) enters the first cell
            p0 = phi[:, 0]
            div[:, 0] -= -np.sqrt(2)*W*c*p0*(1 - p0)
        div /= h
        base = div - ps*2*phi*(1 - phi)*(1 - 2*phi) + np.sqrt(2)*W*c*phi*(1 - phi)*dps
        gp = ps*30*phi**2*(1 - phi)**2
        mu = -np.sum(base)/np.sum(gp)
        phi += dt*(base + mu*gp)/w
    return measure(phi, x, y, h, xi, W), half, R, (np.sum(w*phi) - mass0)/mass0


def measure(phi, x, y, h, xi, W):
    # contour phi = 1/2 along vertical lines and horizontal lines
    pts = []
    for i in range(len(x)):
        col = phi[i, :]
        for j in range(len(y) - 1):
            if (col[j] - 0.5)*(col[j + 1] - 0.5) < 0:
                yy = y[j] + (0.5 - col[j])/(col[j + 1] - col[j])*h
                pts.append((x[i], yy))
    for j in range(len(y)):
        row = phi[:, j]
        for i in range(len(x) - 1):
            if (row[i] - 0.5)*(row[i + 1] - 0.5) < 0:
                xx = x[i] + (0.5 - row[i])/(row[i + 1] - row[i])*h
                pts.append((xx, y[j]))
    pts = np.array(pts)
    sel = pts[:, 1] > 4*W + 2*max(xi, 0)
    P = np.vstack([pts[sel], pts[sel]*[-1, 1]])   # mirror for the fit
    A = np.c_[2*P[:, 0], 2*P[:, 1], np.ones(len(P))]
    bb = (P**2).sum(1)
    sol = np.linalg.lstsq(A, bb, rcond=None)[0]
    xc, ycf = sol[0], sol[1]
    Rf = np.sqrt(sol[2] + xc**2 + ycf**2)
    cm = -ycf/Rf
    cm = min(1, max(-1, cm))
    return np.rad2deg(np.arccos(cm))


def check_s11(xis=(0.0, 1.0), degs=(20, 45, 90, 135, 160), h=0.25):
    """full theta range, W = 1, h = W/4, cap height >= 6 W, R >= 12 W"""
    for xi in xis:
        for deg in degs:
            Rg = max(6.0/(1 - np.cos(np.deg2rad(deg))), 12.0)
            ang, half, R, dm = cap_angle(deg, xi, h=h, Hcap=6.0, tend=0.1*Rg**2 + 300)
            print('S11: xi_g/W=%.2f theta=%3d R/W=%6.1f measured %.2f deg (at half time %.2f), error %+.2f deg, '
                  'dcos %+.4f, mass drift %.1e' % (xi, deg, R, ang, half, ang - deg,
                                                   np.cos(np.deg2rad(ang)) - np.cos(np.deg2rad(deg)), dm), flush=True)


def check_s11b():
    # scaling with R at fixed xi/W, and with xi at fixed R, theta = 45 and 135
    for deg in [45, 135]:
        for Hc in [6.0, 12.0]:
            for xi in [0.0, 0.5, 1.0]:
                ang, R, dm = cap_angle(deg, xi, Hcap=Hc if deg < 90 else Hc, h=0.5)
                print('S11b: theta=%d xi/W=%.2f R/W=%.1f measured %.2f, dcos %+.4f' %
                      (deg, xi, R, ang, np.cos(np.deg2rad(ang)) - np.cos(np.deg2rad(deg))), flush=True)


# ---------------------------------------------------------------- units
def check_units():
    import pint
    u = pint.UnitRegistry()
    W = 7e-7*u.m
    xi = 5e-7*u.m
    grad_psi = 1/xi            # |grad psi| ~ 1/xi_g
    term = np.sqrt(2)*W*0.5*0.25*grad_psi
    lap = (W**2*(1/xi)*(1/W))  # div(psi W^2 grad phi)
    print('UNITS: wetting term:', term.to_base_units().units or 'dimensionless',
          '; div(psi W^2 grad phi):', lap.to_base_units().units or 'dimensionless',
          '; psi f\':', 'dimensionless', '; same:', term.dimensionality == lap.dimensionality)
    d0 = 1.3e-9*u.m
    print('       d_0 chi_ph ~ d_0/xi_g:', (d0/xi).to_base_units())


# ---------------------------------------------------------------- result
def check_result():
    ans = json.load(open('scratch/answer_result.json'))
    s043 = json.load(open('inputs/S043_answer.json'))['result_expr']
    names = ['x', 'y', 'z', 't']
    loc = {n: sp.Symbol(n) for n in names}
    for f in ['psi', 'phi', 'phi_t', 'rho_v', 'T', 'pore_mask', 'rho_vs', 'lam_c', 'tau_phi', 'G_lim', 'sigma_v', 'D_v']:
        loc[f] = sp.Function(f)
    for s_ in ['W', 'xi_g', 'delta_w', 'cos_theta', 'rho_i', 'a_at', 'a_k', 'L_sub', 'k_a', 'k_i', 'k_r', 'T_0',
               'C_g', 'c_i', 'c_r', 'rho_r', 'k_B', 'gamma_iv', 'm_w', 'alpha_c']:
        loc[s_] = sp.Symbol(s_)
    loc['Derivative'] = sp.Derivative
    new = sp.sympify(ans['result_expr'], locals=loc)
    old = sp.sympify(s043, locals=loc)
    X, Y, Z, Tt = [loc[n] for n in names]
    phi = loc['phi'](X, Y, Z, Tt)
    psi = loc['psi'](X, Y, Z, Tt)
    gpsi = sp.sqrt(sum(sp.Derivative(psi, v)**2 for v in (X, Y, Z)))
    wet = -sp.sqrt(2)*loc['W']*loc['cos_theta']*phi*(1 - phi)*gpsi
    diffs = [sp.simplify(new[i] - old[i] - (wet if i == 2 else 0)) for i in range(len(old))]
    print('RESULT: len', len(new), '(S043:', len(old), ') ; new - S043 - wetting term:', diffs)
    allowed = set(loc.keys())
    used = {str(a) for a in new.free_symbols} | {type(f).__name__ for f in sp.preorder_traversal(new)
                                                 if isinstance(f, sp.core.function.AppliedUndef)}
    print('        names outside the allowed set:', sorted(used - allowed))
    reserved = {'Lambda', 'lambda', 'beta', 'gamma', 'zeta', 'pi', 'E', 'I', 'N', 'S', 'O', 'Q'}
    print('        reserved bare names used:', sorted(used & reserved))


if __name__ == '__main__':
    names = sys.argv[1:] or [n for n in list(globals()) if n.startswith('check_')]
    for n in names:
        globals()[n if n.startswith('check_') else 'check_' + n]()
