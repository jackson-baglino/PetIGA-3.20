"""Hapke radiative transfer pieces, Eqs (1)-(5) and (9)-(16) (PDF pp. 3-7).

Angles are in degrees at the public interface. Phase functions are passed as
(b, c) tuples for the double Henyey-Greenstein function of Eq 5, or None for
isotropic scattering (p = 1).
"""
import numpy as np


# ---------------------------------------------------------------- Eqs 2, 3
def porosity_K(P):
    """Porosity coefficient K, Eq 3, with filling factor phi = 1 - P."""
    phi = 1.0 - P
    x = 1.209 * phi ** (2.0 / 3.0)
    if not 0.0 < x < 1.0:
        raise ValueError("Eq 3 needs 0 < 1.209 phi^(2/3) < 1, i.e. P > 0.248")
    return -np.log(1.0 - x) / x


def H(x, omega, K):
    """Approximate Chandrasekhar H function with porosity, Eq 2."""
    gamma = np.sqrt(1.0 - np.asarray(omega, float))
    return (1.0 + 2.0 * x / K) / (1.0 + 2.0 * gamma * x / K)


# ------------------------------------------------------------------- Eq 5
def phase_dhg(cos_g, b, c):
    """Double Henyey-Greenstein phase function, Eq 5 (paper's sign convention).

    First term (weight (1+c)/2, denominator 1 - 2b cos g + b^2) is the
    back-scattered lobe, peaking at g = 0; c > 0 means back-scattering.
    """
    cos_g = np.asarray(cos_g, float)
    back = (1.0 - b ** 2) / (1.0 - 2.0 * b * cos_g + b ** 2) ** 1.5
    fwd = (1.0 - b ** 2) / (1.0 + 2.0 * b * cos_g + b ** 2) ** 1.5
    return 0.5 * (1.0 + c) * back + 0.5 * (1.0 - c) * fwd


def phase_value(phase, cos_g):
    """p(g) for phase = None (isotropic, p = 1) or (b, c)."""
    if phase is None:
        return np.ones_like(np.asarray(cos_g, float))
    return phase_dhg(cos_g, *phase)


def cos_phase_angle(i_deg, e_deg, azimuth_deg=0.0):
    """cos g for incidence i, emission e and azimuth between the planes.

    Same form as Eqs 12 and 16: cos g = cos i cos e + sin i sin e cos(azimuth).
    azimuth = 0 puts source and detector on the same side (g = |i - e|).
    """
    i, e, a = np.radians([i_deg, e_deg, azimuth_deg])
    return np.cos(i) * np.cos(e) + np.sin(i) * np.sin(e) * np.cos(a)


# --------------------------------------------------------------- Eqs 1, 4
def r_bidirectional(omega, mu0, mu, K, p=1.0):
    """Bidirectional reflectance factor, Eq 1; p = 1 gives Eq 4."""
    omega = np.asarray(omega, float)
    return (K * omega / (4.0 * (mu0 + mu))
            * (H(mu0, omega, K) * H(mu, omega, K) + p - 1.0))


# ------------------------------------------------------ Eqs 11-16 helpers
_QUAD_CACHE = {}


def _gauss(nmu, nphi):
    key = (nmu, nphi)
    if key not in _QUAD_CACHE:
        xm, wm = np.polynomial.legendre.leggauss(nmu)
        mu = 0.5 * (xm + 1.0)          # [0, 1]
        wmu = 0.5 * wm
        xp, wp = np.polynomial.legendre.leggauss(nphi)
        phi = np.pi * (xp + 1.0)       # [0, 2 pi]
        wphi = np.pi * wp
        _QUAD_CACHE[key] = (mu, wmu, phi, wphi)
    return _QUAD_CACHE[key]


def aniso_integral(phase, mu_fixed, nmu=400, nphi=400):
    """J = int_0^{2pi} int_0^{pi/2} [p(g') - 1] cos t' sin t' / (4 pi (mu_fixed + cos t')) dt' dPhi'.

    With this J the anisotropic terms of Eq 11 and Eq 15 are K * omega * J.
    For Eq 11, mu_fixed = mu0 and t' = e', cos g' from Eq 12; for Eq 15,
    mu_fixed = mu and t' = i', cos g' from Eq 16. Eqs 12 and 16 have the same
    form, so one function serves both. The integral is independent of omega,
    hence of wavelength. Integration variable mu' = cos t' (sin t' dt' = dmu'),
    tensor Gauss-Legendre quadrature in mu' and Phi'.
    """
    if phase is None:
        return 0.0
    mu, wmu, phi, wphi = _gauss(nmu, nphi)
    MU, PHI = np.meshgrid(mu, phi, indexing="ij")
    W = np.outer(wmu, wphi)
    cosg = (mu_fixed * MU + np.sqrt(1.0 - mu_fixed ** 2)
            * np.sqrt(1.0 - MU ** 2) * np.cos(PHI))
    integrand = (phase_dhg(cosg, *phase) - 1.0) * MU / (4.0 * np.pi * (mu_fixed + MU))
    return float(np.sum(W * integrand))


def iso_integral_numeric(omega, mu_fixed, K, nmu=400):
    """Numerical integral of the isotropic (H H) term of Eq 11 / Eq 15.

    Used only as a check of Eqs 13 and 15 (iso part) against direct
    integration with the approximate H of Eq 2.
    """
    mu, wmu, _, _ = _gauss(nmu, 2)
    omega = np.atleast_1d(np.asarray(omega, float))[:, None]
    val = (K * omega / (4.0 * np.pi * (mu_fixed + mu))
           * H(mu_fixed, omega, K) * H(mu, omega, K) * mu)
    return 2.0 * np.pi * np.sum(wmu * val, axis=1)


# ------------------------------------------------------------ Eqs 11-16
def r_dh(omega, mu0, K, J=0.0):
    """Directional-hemispherical reflectance r_{d-h}(mu0), Eqs 11 and 13.

    Isotropic part: Eq 13, 1 - gamma H(mu0). Anisotropic part: K omega J with
    J = aniso_integral(phase, mu0) (or an omega-weighted J for an intimate
    mixture, see mixing.intimate_J). J = 0 is the isotropic model.
    """
    omega = np.asarray(omega, float)
    gamma = np.sqrt(1.0 - omega)
    return 1.0 - gamma * H(mu0, omega, K) + K * omega * J


def r_hd(omega, mu, K, J=0.0):
    """Hemispherical-directional reflectance factor r_{h-d}(mu), Eq 15.

    Isotropic part 1 - gamma H(mu); anisotropic part K omega J with
    J = aniso_integral(phase, mu).
    """
    omega = np.asarray(omega, float)
    gamma = np.sqrt(1.0 - omega)
    return 1.0 - gamma * H(mu, omega, K) + K * omega * J


def r_dbd(r_dh_reg, r_hd_ice_mix, delta=0.5):
    """Double-bounce-diffuse reflectance, Eq 10: delta r_dh,reg(mu0) r_hd,mix(mu)."""
    return delta * r_dh_reg * r_hd_ice_mix


# --------------------------------------------- Section 2.4.3 inversion
def invert_albedo_lut(r_obs, mu0, mu, K, p=1.0, n_lut=200001):
    """Single-scattering albedo from a bidirectional reflectance factor.

    Lookup table for Eq 1 (Eq 4 if p = 1): r is tabulated on a uniform grid of
    n_lut omega values in [0, 1] and inverted by linear interpolation. r(omega)
    is monotonic increasing for the isotropic case; this is checked.
    Values above r(omega = 1) are clipped to omega = 1 (reported via a warning).
    """
    w = np.linspace(0.0, 1.0, n_lut)
    r = r_bidirectional(w, mu0, mu, K, p)
    if np.any(np.diff(r) <= 0):
        raise ValueError("r(omega) not strictly increasing; LUT inversion invalid")
    r_obs = np.asarray(r_obs, float)
    if np.any(r_obs > r[-1]) or np.any(r_obs < r[0]):
        import warnings
        warnings.warn("reflectance outside LUT range; clipped")
    return np.interp(r_obs, r, w)
