import sympy as sp, numpy as np
p = sp.symbols('p')
q = (1-p)**2*(6*p**2+3*p+1)/p
half = sp.Rational(1, 2)
def conds(s):
    c1 = sp.integrate(sp.expand(q*s), (p, 0, 1))
    c2 = sp.integrate(sp.cancel(s/p), (p, 0, 1))
    c3 = sp.integrate(sp.apart(sp.cancel(-s/(p*(1-p))), p), (p, 0, half)) + \
        sp.integrate(sp.apart(sp.cancel((1-s)/(p*(1-p))), p), (p, half, 1))
    return sp.Matrix([sp.nsimplify(sp.simplify(c)) for c in (c1, c2, c3)])
base = conds(p)
basis = [p*(1-p), p**2*(1-p), p**3*(1-p), p**4*(1-p)]
cols = []
for b in basis:
    # linear part: conds(p + b) - conds(p)
    cols.append(conds(p + b) - base)
Mx = sp.Matrix.hstack(*cols)
print('base', base.T); print(Mx)
for idx in [(0, 1, 2), (0, 1, 3), (1, 2, 3), (0, 2, 3)]:
    Ms = Mx[:, list(idx)]
    print(idx, 'det', Ms.det())
    if Ms.det() != 0:
        a = Ms.solve(-base)
        s = sp.expand(p + sum(ai*basis[i] for ai, i in zip(a, idx)))
        print('  s =', s, '| factor', sp.factor(s), '| check', conds(s).T)
        f = sp.lambdify(p, s); xs = np.linspace(0, 1, 100001); v = f(xs)
        KI, KA = 2.29, 0.02
        rho = 1/KA - (1/KA-1/KI)*v
        print('  min s %.4f at %.3f, max s %.4f at %.3f; min rho %.4g; k/k_a min %.4f, k/k_i max %.4f' % (
            v.min(), xs[v.argmin()], v.max(), xs[v.argmax()], rho.min(), (1/rho).min()/KA, (1/rho).max()/KI))
