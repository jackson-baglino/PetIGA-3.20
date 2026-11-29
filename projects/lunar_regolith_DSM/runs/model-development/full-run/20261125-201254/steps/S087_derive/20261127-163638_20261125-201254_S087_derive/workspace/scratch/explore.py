import numpy as np
from scipy.integrate import quad
s2 = np.sqrt(2)
phi0 = lambda e: 0.5 * (1 - np.tanh(e / s2))
dphi0 = lambda e: -1 / (2 * s2) / np.cosh(e / s2) ** 2
gp = lambda p: 30 * p**2 * (1 - p)**2
G = lambda e: -quad(lambda x: 1 - phi0(x), 0, e)[0]
F = np.log(2) / s2
print('F', F, quad(lambda e: 1 - phi0(e), -40, 0)[0])
# candidate K definitions
I = s2 / 6
c1 = quad(lambda e: dphi0(e) * gp(phi0(e)) * G(e), -30, 30, limit=200)[0]
print('c1 int phi0p gp G', c1)
c2 = quad(lambda e: dphi0(e)**2 * G(e), -30, 30, limit=200)[0]
print('c2', c2, c2 / I)
# Karma-style: K = int phi0' * gp(phi0)... with G shifted by gas-side linear part
G2 = lambda e: G(e) + (e if e > 0 else 0)
c3 = quad(lambda e: dphi0(e) * gp(phi0(e)) * G2(e), -30, 30, limit=200)[0]
print('c3', c3)
G3 = lambda e: -quad(lambda x: (1 - phi0(x)) - (1.0 if x > 0 else 0.0), 0, e)[0]
c4 = quad(lambda e: dphi0(e) * gp(phi0(e)) * G3(e), -30, 30, limit=200)[0]
print('c4', c4, 'F - c4', F - c4, 'F + c4', F + c4)
