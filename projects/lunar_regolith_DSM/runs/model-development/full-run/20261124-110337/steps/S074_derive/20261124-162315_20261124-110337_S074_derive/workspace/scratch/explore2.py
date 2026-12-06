import itertools, numpy as np
from fractions import Fraction as F
M = [F(658,840), F(238,840), F(118,840), F(68,840), F(43,840)]
# fifth moment int Q p^5
import sympy as sp
p = sp.symbols('p')
Q = (1-p)**2*(6*p**2+3*p+1)
M5 = sp.integrate(Q*p**5, (p, 0, 1)); print('M6', M5)
Mi = [int(m*840*12) for m in M] + [int(M5*840*12)]
print(Mi)
xs = np.linspace(0, 1, 1001)
P = np.vstack([xs**n for n in range(1, 7)])
res = []
R = range(-12, 13)
for c in itertools.product(R, repeat=5):
    c6 = 1 - sum(c)
    cc = list(c) + [c6]
    if abs(c6) > 12: continue
    if sum(a*b for a, b in zip(cc, Mi)) != 0: continue
    v = np.dot(cc, P)
    if v.max() > 1+1e-12: continue
    res.append((round(v.min(), 4), cc, int(np.max(np.abs(cc)))))
res.sort(key=lambda r: (-r[0]))
print(len(res))
for r in res[:15]: print(r)
res.sort(key=lambda r: (r[2], -r[0]))
for r in res[:15]: print(r)
