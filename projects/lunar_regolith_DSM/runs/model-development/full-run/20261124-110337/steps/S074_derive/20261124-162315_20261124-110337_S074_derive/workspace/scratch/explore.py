import sympy as sp, itertools
p = sp.symbols('p')
Q = (1-p)**2*(6*p**2+3*p+1)  # q*phi
M = [sp.integrate(Q*p**(n-1), (p, 0, 1)) for n in range(1, 6)]
print('moments int q p^n, n=1..5:', M)
res = []
rng = range(-8, 9)
for c in itertools.product(rng, repeat=4):
    c1, c2, c3, c4 = c
    if c1+c2+c3+c4 != 1:
        continue
    if sum(ci*Mi for ci, Mi in zip(c, M[:4])) != 0:
        continue
    s = c1*p+c2*p**2+c3*p**3+c4*p**4
    f = sp.lambdify(p, s)
    import numpy as np
    xs = np.linspace(0, 1, 2001)
    v = f(xs)
    if v.max() > 1+1e-12:
        continue
    slope0 = c1; slope1 = sum((i+1)*ci for i, ci in enumerate(c))
    res.append((v.min(), c, slope0, slope1))
res.sort(key=lambda r: -r[0])
for r in res[:20]:
    print(r)
