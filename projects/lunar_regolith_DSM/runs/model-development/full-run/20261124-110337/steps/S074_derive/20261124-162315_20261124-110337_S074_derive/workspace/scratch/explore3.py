import sympy as sp
p, g = sp.symbols('p gamma')
q = (1-p)**2*(6*p**2+3*p+1)/p
hs = {'p': p, 'smooth3': 3*p**2-2*p**3, 'P5': 10*p**3-15*p**4+6*p**5, 'p2': p**2}
bs = {'p(1-p)': p*(1-p), 'p^2(1-p)': p**2*(1-p), 'p(1-p)^2': p*(1-p)**2, 'p^2(1-p)^2': p**2*(1-p)**2}
for hn, h in hs.items():
    for bn, b in bs.items():
        G = sp.integrate(sp.expand(q*h), (p, 0, 1))/sp.integrate(sp.expand(q*b), (p, 0, 1))
        s = h - G*b
        import numpy as np
        f = sp.lambdify(p, s); xs = np.linspace(0, 1, 2001); v = f(xs)
        print(hn, bn, 'gamma =', G, 'min s = %.4f max s = %.4f' % (v.min(), v.max()))
