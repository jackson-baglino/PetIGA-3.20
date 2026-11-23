import sympy as sp

n, k, lam, D = sp.symbols('n k lam D', positive=True)
s = sp.symbols('s', nonnegative=True)
alpha = sp.symbols('alpha', positive=True)
Dm, ri, Th, Se, Si = sp.symbols('Dm r_i Theta S_e S_i')

def check_s1():
    r_i = (1 - sp.sqrt(alpha/(alpha + s)))/(1 + sp.sqrt(alpha/(alpha + s)))
    print('s1 r_i(s=0) =', sp.simplify(r_i.subs(s, 0)))

def check_s2():
    Theta = (ri + sp.exp(-sp.sqrt(alpha*(alpha + s))*Dm))/(1 + ri*sp.exp(-sp.sqrt(alpha*(alpha + s))*Dm))
    T0 = sp.simplify(Theta.subs({s: 0, ri: 0}))
    print('s2 Theta =', T0, '; matches exp(-alpha*Dm):', sp.simplify(T0 - sp.exp(-alpha*Dm)) == 0)

def check_s3():
    a = 4*sp.pi*k/lam
    dm = sp.Rational(2, 3)*(n**2 - (n**2 - 1)**sp.Rational(3, 2)/n)*D
    print('s3 alpha*Dm =', sp.simplify(a*dm))

def result():
    Sei = sp.Rational(1, 20) + ((n - 1)**2 + k**2)/((n + 1)**2 + k**2)
    Sii = sp.Rational(507, 500) - 4/(n*(n + 1)**2)
    T = sp.exp(-sp.Rational(8, 3)*sp.pi*k*D/lam*(n**2 - (n**2 - 1)**sp.Rational(3, 2)/n))
    return Sei + (1 - Sei)*(1 - Sii)*T/(1 - Sii*T)

def check_s4():
    # full chain from the given system, numerically, with s small -> 0 vs closed form
    a = 4*sp.pi*k/lam
    dm = sp.Rational(2, 3)*(n**2 - (n**2 - 1)**sp.Rational(3, 2)/n)*D
    r_i = (1 - sp.sqrt(a/(a + s)))/(1 + sp.sqrt(a/(a + s)))
    E = sp.exp(-sp.sqrt(a*(a + s))*dm)
    Theta = (r_i + E)/(1 + r_i*E)
    Sei = sp.Rational(1, 20) + ((n - 1)**2 + k**2)/((n + 1)**2 + k**2)
    Sii = sp.Rational(507, 500) - 4/(n*(n + 1)**2)
    om = Sei + (1 - Sei)*(1 - Sii)*Theta/(1 - Sii*Theta)
    vals = {n: 1.31, k: 1e-5, lam: 1.5e-6, D: 1e-4}
    print('s4 given chain at s=0:', sp.N(om.subs(s, 0).subs(vals)), ' closed form:', sp.N(result().subs(vals)))
    print('s4 symbolic difference:', sp.simplify(om.subs(s, 0) - result()))

def check_units():
    import pint
    u = pint.UnitRegistry()
    a = 4*3.14159*1.0*u.dimensionless/(1.5e-6*u.m)
    dm = 1e-4*u.m
    print('units alpha*Dm:', (a*dm).to_base_units().units)

for f in [check_s1, check_s2, check_s3, check_s4, check_units]:
    f()
print(result())
