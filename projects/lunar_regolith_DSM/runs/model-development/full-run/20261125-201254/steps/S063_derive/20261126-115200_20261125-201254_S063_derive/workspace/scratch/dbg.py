import numpy as np
m = 5.4566
eps_m = np.spacing(1.0)


def Sm(s):
    return 0.5 * (2 * np.minimum(np.maximum(s, 0), 0.5)) ** m - 0.5 * (2 - 2 * np.maximum(np.minimum(s, 1), 0.5)) ** m + 0.5


def Sinv(p):
    return 0.5 * (2 * np.minimum(np.maximum(p, 0), 0.5)) ** (1 / m) - 0.5 * (2 - 2 * np.maximum(np.minimum(p, 1), 0.5)) ** (1 / m) + 0.5


a = np.array([0, 0, 1, 0.5, 1e-12, 0.3, 0, 1e-200, 0.999999, 1 - 1e-12, 0.25])
b = np.array([0, 1, 0, 0.5, 0.3, 1e-12, 1e-200, 0, 1e-6, 1e-12, 0.25])
p = a + b
psis = Sinv(p)
phi = np.minimum(1.0, a / np.maximum(p, 1e-300))
psi = Sm(psis)
fi2, fg2 = psi * phi, psi * (1 - phi)
tol_i = (m + 4) * eps_m * a + 2 * eps_m * p
tol_g = (m + 4) * eps_m * b + 2 * eps_m * p
for k in range(a.size):
    print(a[k], b[k], "fi2-fi", fi2[k] - a[k], "fg2-fg", fg2[k] - b[k], tol_i[k], tol_g[k])
