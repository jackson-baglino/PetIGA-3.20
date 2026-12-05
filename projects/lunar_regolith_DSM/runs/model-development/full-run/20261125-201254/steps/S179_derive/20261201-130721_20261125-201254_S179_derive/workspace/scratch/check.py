import sympy as sp
import numpy as np

x, sc, d = sp.symbols('x s_cap delta_s', positive=True)
xr = sp.Symbol('x', real=True)

def pos(u):
    return sp.Max(u, 0)

def sbar_smooth(X, s_cap, ds):
    return X - (pos(X - s_cap + ds)**2 - pos(X - s_cap - ds)**2
                - pos(-X - s_cap + ds)**2 + pos(-X - s_cap - ds)**2)/(4*ds)

def clip(X, s_cap):
    return sp.Min(sp.Max(X, -s_cap), s_cap)

# piecewise pieces on x >= 0 (with delta_s <= s_cap, the mirror terms vanish for x >= 0)
def check_s1():
    s, D = sp.symbols('s D', positive=True)
    X = sp.Symbol('X', real=True)
    inner = X                                   # X <= s - D
    band = X - (X - s + D)**2/(4*D)             # s - D <= X <= s + D
    outer = X - ((X - s + D)**2 - (X - s - D)**2)/(4*D)  # X >= s + D
    print('outer simplifies to:', sp.simplify(outer))
    print('value jump at s-D:', sp.simplify(inner.subs(X, s-D) - band.subs(X, s-D)))
    print('slope jump at s-D:', sp.simplify(sp.diff(inner, X).subs(X, s-D) - sp.diff(band, X).subs(X, s-D)))
    print('value jump at s+D:', sp.simplify(band.subs(X, s+D) - outer.subs(X, s+D)))
    print('slope jump at s+D:', sp.simplify(sp.diff(band, X).subs(X, s+D) - sp.diff(outer, X).subs(X, s+D)))
    dl = sp.simplify(X - band)          # clip - smooth for X in [s-D, s]
    dr = sp.simplify(s - band)          # clip - smooth for X in [s, s+D]
    print('clip - smooth on [s-D,s]:', sp.factor(dl), '; on [s,s+D]:', sp.factor(dr))
    print('at corner X=s:', sp.simplify(dl.subs(X, s)))
    print('second derivative in band:', sp.diff(band, X, 2))
    # numeric: full Max form vs clip, odd symmetry
    f = sp.lambdify(xr, sbar_smooth(xr, 0.5, 0.005), 'numpy')
    g = sp.lambdify(xr, clip(xr, 0.5), 'numpy')
    xs = np.linspace(-4, 4, 800001)
    diff = np.abs(f(xs) - g(xs))
    print('numeric max |smooth - clip| (s_cap=0.5, delta_s=0.005):', diff.max(), 'at x =', xs[diff.argmax()])
    print('max |diff| outside |x| in (0.495, 0.505):', diff[(np.abs(xs) <= 0.495) | (np.abs(xs) >= 0.505)].max())
    print('odd symmetry max |f(x)+f(-x)|:', np.abs(f(xs) + f(-xs)).max())

def check_s2():
    gamma, m_w, rho_i, kB = 0.109, 2.9915e-26, 919.0, 1.380649e-23
    W = 1.5e-7
    U_imax, s_cap, ds = 0.008, 0.5, 0.005
    for T in (193.15, 253.15, 273.15):
        d0 = gamma*m_w/(rho_i*kB*T)
        lam = np.sqrt(2)*W/(6*d0)
        print(f'T={T}: d_0={d0:.4e} m, lambda_c={lam:.4f}, lambda_c*U_imax={lam*U_imax:.4f}')
    d0h = gamma*m_w/(rho_i*kB*273.15)
    xmax = np.sqrt(2)*W/(6*d0h)*U_imax
    print('upper bound on delta_s: s_cap - x_max =', s_cap - xmax, '; delta_s =', ds, 'ok:', ds <= s_cap - xmax)
    # W bound check: lambda_c(T_hi) U_imax <= s_cap  <=> W <= 6 s_cap d0(T_hi)/(sqrt2 U_imax)
    Wmax = 6*s_cap*d0h/(np.sqrt(2)*U_imax)
    print('W coupling bound at T_hi:', Wmax, ' W =', W)
    print('largest change delta_s/4 =', ds/4, '; relative to s_cap =', ds/4/s_cap)
    q = [1.9582, -7.5986, 24.7965, -34.8477]
    Q = lambda s: 1 + q[0]*s**2 + q[1]*s**4 + q[2]*s**6 + q[3]*s**8
    f = sp.lambdify(xr, sbar_smooth(xr, s_cap, ds), 'numpy')
    g = sp.lambdify(xr, clip(xr, s_cap), 'numpy')
    xs = np.linspace(0, 1, 200001)
    dQ = np.abs(Q(f(xs)) - Q(g(xs)))
    print('Q(s_cap)=', Q(0.5), ' Q(s_cap - delta_s/4)=', Q(0.5 - ds/4), ' max |dQ|/Q =', dQ.max()/Q(0.5))
    print('max |dQ| for x <= x_max:', dQ[xs <= xmax].max())

def check_s3():
    gx, gy, gz, px, py, pz, W, S, da, ed = sp.symbols('g_x g_y g_z p_x p_y p_z W S_g delta_a epsilon_d', real=True)
    g = sp.Matrix([gx, gy, gz]); p = sp.Matrix([px, py, pz])
    Ng = (g.T*g)[0] + da**2/W**2
    P = g*g.T/Ng
    Kg = W**2*(1 - S)*(P + ed*(sp.eye(3) - P))
    flux = Kg*p
    G = (g.T*p)[0]
    comp = [W**2*(1-S)*(gi*G/Ng + ed*(pi_ - gi*G/Ng)) for gi, pi_ in zip(g, p)]
    print('K_g grad phi - (Kphi_x, Kphi_y, Kphi_z):', [sp.simplify(flux[i] - comp[i]) for i in range(3)])
    print('Kphi at S_g=1:', [sp.simplify(c.subs(S, 1)) for c in comp])
    print('Kphi at g=0:', [sp.simplify(c.subs({gx: 0, gy: 0, gz: 0})) for c in comp])
    print('N_g at g=0:', Ng.subs({gx: 0, gy: 0, gz: 0}))
    # total F1 at S_g = 1 equals S164 pore flux
    tot = [S*W**2*pi_ + c for pi_, c in zip(p, comp)]
    print('S_g W^2 grad phi + Kphi at S_g=1 minus W^2 grad phi:', [sp.simplify(t.subs(S, 1) - W**2*pi_) for t, pi_ in zip(tot, p)])

def check_units():
    import pint
    u = pint.UnitRegistry()
    W = 1.5e-7*u.m
    g = 6.7e6/u.m
    gradphi = 1e6/u.m
    da = 1e-5*u.dimensionless
    Ng = g**2 + da**2/W**2
    Kphi = W**2*(g*(g*gradphi)/Ng + 2.5e-4*gradphi)
    divK = Kphi/W
    gamma, m_w, rho_i, kB = 0.109*u.J/u.m**2, 2.9915e-26*u.kg, 919*u.kg/u.m**3, 1.380649e-23*u.J/u.K
    d0 = gamma*m_w/(rho_i*kB*273.15*u.K)
    lam = 2**0.5*W/(6*d0)
    print({'N_g': str(Ng.to_base_units().units), 'Kphi': str(Kphi.to_base_units().units),
           'div Kphi': str(divK.to_base_units().units), 'd_0': str(d0.to_base_units().units),
           'x_s = lambda_c U_s': str((lam*0.008).to_base_units().units),
           'delta_s, s_cap': 'dimensionless'})

if __name__ == '__main__':
    for fn in (check_s1, check_s2, check_s3, check_units):
        print('==', fn.__name__); fn()
