"""Single-scattering albedo of ice grains, Eqs (17)-(23) (PDF p. 8)."""
import numpy as np


def interp_nk(wl_target, wl, n, k):
    """Linear interpolation of n and k onto wl_target (all in um).

    Raises if wl_target leaves the tabulated range (no extrapolation).
    """
    wl_target = np.asarray(wl_target, float)
    if wl_target.min() < wl.min() or wl_target.max() > wl.max():
        raise ValueError("target wavelengths outside the optical-constant range "
                         f"[{wl.min()}, {wl.max()}] um")
    return np.interp(wl_target, wl, n), np.interp(wl_target, wl, k)


def single_scattering_albedo(n, k, wl_um, D_um, s=0.0):
    """Equivalent-slab single-scattering albedo omega of a grain.

    Eq 18: Se = 0.05 + ((n-1)^2 + k^2) / ((n+1)^2 + k^2)
    Eq 19: Si = 1.014 - 4 / (n (n+1)^2)
    Eq 21: alpha = 4 pi k / lambda
    Eq 22: <D> = (2/3) (n^2 - (1/n)(n^2 - 1)^1.5) D
    Eq 23: ri = (1 - sqrt(alpha/(alpha+s))) / (1 + sqrt(alpha/(alpha+s)))
    Eq 20: Theta = (ri + E) / (1 + ri E), E = exp(-sqrt(alpha(alpha+s)) <D>)
    Eq 17: omega = Se + (1 - Se) (1 - Si) Theta / (1 - Si Theta)
    wl_um and D_um must be in the same unit (um). s = 0 per the paper.
    """
    n = np.asarray(n, float)
    k = np.asarray(k, float)
    wl_um = np.asarray(wl_um, float)
    Se = 0.05 + ((n - 1.0) ** 2 + k ** 2) / ((n + 1.0) ** 2 + k ** 2)
    Si = 1.014 - 4.0 / (n * (n + 1.0) ** 2)
    alpha = 4.0 * np.pi * k / wl_um
    # (n^2 - 1)^1.5 needs n >= 1; ice has n > 1.2 in 1.1-2.6 um.
    if np.any(n < 1.0):
        raise ValueError("Eq 22 needs n >= 1")
    Dmean = (2.0 / 3.0) * (n ** 2 - (1.0 / n) * (n ** 2 - 1.0) ** 1.5) * D_um
    if s == 0.0:
        ri = np.zeros_like(alpha)          # Eq 23 with s = 0
        E = np.exp(-alpha * Dmean)          # sqrt(alpha^2) = alpha (alpha >= 0)
    else:
        q = np.sqrt(alpha / (alpha + s))
        ri = (1.0 - q) / (1.0 + q)
        E = np.exp(-np.sqrt(alpha * (alpha + s)) * Dmean)
    Theta = (ri + E) / (1.0 + ri * E)
    return Se + (1.0 - Se) * (1.0 - Si) * Theta / (1.0 - Si * Theta)
