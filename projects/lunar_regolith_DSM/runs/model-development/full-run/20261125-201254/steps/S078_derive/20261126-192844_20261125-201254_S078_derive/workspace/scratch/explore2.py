import numpy as np
from scipy.integrate import cumulative_trapezoid
tz = np.trapezoid
s2 = np.sqrt(2.0)
da = 1e-5
eta = np.linspace(-60, 60, 1200001)
p = 0.5 * (1 - np.tanh(eta / s2))
om = 0.5 * (1 + np.tanh(eta / s2))  # 1 - p, accurate
pq = 0.25 / np.cosh(eta / s2)**2      # p(1-p), accurate
ag = da + (1 - da) * om
gp = 30 * pq**2
dp = -s2 * pq
i0 = np.argmin(abs(eta))
def consts(q):
    integ = om / q
    G = cumulative_trapezoid(-integ, eta, initial=0.0); G -= G[i0]
    F = tz((1 - integ)[i0:], eta[i0:])
    K = -tz(gp * dp * G, eta)
    Z = tz(integ[:i0+1], eta[:i0+1])
    return F, K, F - K, Z
print("AT/S041 (q=1):", consts(np.ones_like(p)))
print("no enhancement (q=a_g):", consts(ag))
for dn in [1e-3, 1e-4, 1e-5, 1e-6]:
    proj = 2 * pq**2 / (2 * pq**2 + dn**2)
    q = ag + (1 - ag) * proj
    print("proj reg", dn, consts(q))

# leak: slab of ice thickness ell_p between two gas gaps, 1D, profile product of tails
W = 0.16518e-6
for lp in [10e-6, 5e-6, 3e-6]:
    x = np.linspace(-lp/2 - 20*W, lp/2 + 20*W, 2000001)
    # ice fraction: phi = phi0((x - lp/2)/W) * phi0((-x - lp/2)/W) approx (two tanh walls)
    a1 = 0.5 * (1 - np.tanh((x - lp/2) / W / s2))
    a2 = 0.5 * (1 - np.tanh((-x - lp/2) / W / s2))
    ph = a1 * a2
    dph = np.gradient(ph, x)
    agx = da + (1 - da) * (1 - ph)
    omx = 1 - ph
    for dn in [None, 1e-5]:
        if dn is None:
            q = agx
        else:
            g2 = (W * dph)**2
            q = agx + (1 - agx) * g2 / (g2 + dn**2)
        mask = abs(x) <= lp / 2
        R = tz(1 / q[mask], x[mask])
        # effective ice thickness: R * da
        print("lp", lp, "dn", dn, "R*da/lp", R * da / lp, "shortening (um)", (lp - R * da) * 1e6,
              "sqrt2 W ln(1/da) um", s2 * W * np.log(1 / da) * 1e6)
