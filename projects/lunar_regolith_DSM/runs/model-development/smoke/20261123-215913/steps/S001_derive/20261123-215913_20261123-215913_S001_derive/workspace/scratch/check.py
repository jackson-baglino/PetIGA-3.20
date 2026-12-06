import sympy as sp
import pint

ureg = pint.UnitRegistry()
x, y, z, t, a, b, s = sp.symbols('x y z t a b s', real=True)
k, C = sp.symbols('k C', positive=True)
T = sp.Function('T')(x, y, z, t)
e = sp.Function('e')
q = sp.Function('q')

# units (one quantity per symbol)
U = dict(
    T=1 * ureg.K, t=1 * ureg.s, x=1 * ureg.m,
    k=1 * ureg.W / ureg.m / ureg.K, C=1 * ureg.J / ureg.m**3 / ureg.K,
)
target = ureg.J / ureg.m**3 / ureg.s


def check_s1():
    # integral balance: d/dt int_a^b e dx = q(a) - q(b); units of each term per unit area: W m^-2
    lhs = (1 * ureg.J / ureg.m**3) * U['x'] / U['t']
    rhs = 1 * ureg.W / ureg.m**2
    print('S1 units lhs', lhs.to_base_units().units, '| rhs', rhs.to_base_units().units,
          '| equal:', lhs.dimensionality == rhs.dimensionality)


def check_s2():
    # Fourier's law units: -k dT/dx in W m^-2
    qv = U['k'] * U['T'] / U['x']
    print('S2 q units', qv.to(ureg.W / ureg.m**2))


def check_s3():
    # e = C T + e0: de/dt = C dT/dt
    e0 = sp.Symbol('e0')
    expr = sp.diff(C * T + e0, t) - C * sp.diff(T, t)
    print('S3 d/dt(C T + e0) - C dT/dt =', sp.simplify(expr))
    print('S3 units C T:', (U['C'] * U['T']).to(ureg.J / ureg.m**3))


def check_s4():
    # q(a)-q(b) = -int_a^b dq/dx dx (fundamental theorem), with a test flux
    qf = sp.sin(3 * x) * sp.exp(t) + x**3
    lhs = qf.subs(x, a) - qf.subs(x, b)
    rhs = -sp.integrate(sp.diff(qf, x), (x, a, b))
    print('S4 q(a)-q(b) + int dq/dx =', sp.simplify(lhs - rhs))
    # localization: if int_a^b g dx = 0 for all a<b then g=0: d/db of the integral is g(b)
    g = sp.Function('g')
    print('S4 d/db int_a^b g =', sp.diff(sp.Integral(g(x), (x, a, b)), b).doit())


def check_s5():
    # substitute e = C T and q = -k dT/dx into de/dt + dq/dx
    kf = sp.Function('kf')(x)  # general before step 6
    R = sp.diff(C * T, t) + sp.diff(-kf * sp.diff(T, x), x)
    R_expected = C * sp.diff(T, t) - sp.diff(kf * sp.diff(T, x), x)
    print('S5 difference =', sp.simplify(R - R_expected))


def check_s6():
    R5 = C * sp.diff(T, t) - sp.diff(k * sp.diff(T, x), x)
    R6 = C * sp.Derivative(T, t) - k * sp.Derivative(T, x, 2)
    print('S6 difference =', sp.simplify(R5.doit() - R6.doit()))
    t1 = U['C'] * U['T'] / U['t']
    t2 = U['k'] * U['T'] / U['x']**2
    print('S6 term units:', t1.to(target), '|', t2.to(target))
    # sanity: a decaying Fourier mode solves R6 = 0
    w = sp.Symbol('w', positive=True)
    Ts = sp.exp(-k * w**2 * t / C) * sp.sin(w * x)
    print('S6 mode residual =', sp.simplify(C * sp.diff(Ts, t) - k * sp.diff(Ts, x, 2)))
    # typical sizes (ice): diffusivity
    print('S6 kappa_ice =', 2.29 / 1801240.0, 'm^2/s')


if __name__ == '__main__':
    for f in [check_s1, check_s2, check_s3, check_s4, check_s5, check_s6]:
        f()
