"""Areal and intimate mixing (Eqs 6-8, PDF p. 5) and abundance conversions
(Eqs 24-28, PDF pp. 9-10).

Fractions are dimensionless in [0, 1]. Grain sizes in any common unit.
"""
import numpy as np


# ---------------------------------------------------------------- Eqs 6-8
def areal_mix(a_ice, r_ice, r_reg):
    """Eq 6: r_mix = a r_ice + (1 - a) r_reg."""
    return a_ice * r_ice + (1.0 - a_ice) * r_reg


def intimate_omega(a_ice, w_ice, w_reg):
    """Eq 7: omega_mix = a omega_ice + (1 - a) omega_reg."""
    return a_ice * w_ice + (1.0 - a_ice) * w_reg


def intimate_phase(a_ice, w_ice, w_reg, p_ice, p_reg):
    """Eq 8: omega-weighted phase function of an intimate mixture."""
    num = a_ice * w_ice * p_ice + (1.0 - a_ice) * w_reg * p_reg
    return num / intimate_omega(a_ice, w_ice, w_reg)


def intimate_J(a_ice, w_ice, w_reg, J_ice, J_reg):
    """Hemispherical integral J (rt.aniso_integral) of the Eq 8 phase function.

    Because Eq 8 is linear in p_ice and p_reg with g-independent weights,
    integral of [p_mix - 1] = (a w_i J_i + (1 - a) w_r J_r) / omega_mix exactly.
    """
    num = a_ice * w_ice * J_ice + (1.0 - a_ice) * w_reg * J_reg
    return num / intimate_omega(a_ice, w_ice, w_reg)


# -------------------------------------------------- Eqs 24-28 (forward)
def area_to_volume_prime(a_ice, mixture, D_ice=None, D_reg=None):
    """Eq 25: porosity-free ice volume fraction v'_ice from area fraction.

    Intimate: v' = a D_ice / (a D_ice + (1 - a) D_reg).
    Areal: v' = a H_ice / (a H_ice + (1 - a) H_reg) = a, with H_ice = H_reg
    (assumed on PDF p. 10).
    """
    a = np.asarray(a_ice, float)
    if mixture == "areal":
        return a.copy()
    if mixture == "intimate":
        return a * D_ice / (a * D_ice + (1.0 - a) * D_reg)
    raise ValueError(mixture)


def volume_prime_to_volume(v_prime, P):
    """Eq 27: v_ice = v'_ice (1 - P); Eq 24 equals this."""
    return np.asarray(v_prime, float) * (1.0 - P)


def volume_prime_to_mass(v_prime, rho_ice, rho_reg):
    """Eq 28: m = v' rho_ice / (v' rho_ice + (1 - v') rho_reg)."""
    v = np.asarray(v_prime, float)
    return v * rho_ice / (v * rho_ice + (1.0 - v) * rho_reg)


# -------------------------------------------------- inverses (derived)
def mass_to_volume_prime(m_ice, rho_ice, rho_reg):
    """Inverse of Eq 28 (solved for v'): v' = m rho_reg / (m rho_reg + (1 - m) rho_ice)."""
    m = np.asarray(m_ice, float)
    return m * rho_reg / (m * rho_reg + (1.0 - m) * rho_ice)


def volume_prime_to_area(v_prime, mixture, D_ice=None, D_reg=None):
    """Inverse of Eq 25: intimate a = v' D_reg / (v' D_reg + (1 - v') D_ice); areal a = v'."""
    v = np.asarray(v_prime, float)
    if mixture == "areal":
        return v.copy()
    if mixture == "intimate":
        return v * D_reg / (v * D_reg + (1.0 - v) * D_ice)
    raise ValueError(mixture)


def to_area_fraction(f, abundance_type, mixture, D_ice, D_reg,
                     rho_ice, rho_reg):
    """Convert an ice fraction on the 'area', 'volume' (v') or 'mass' basis to a_ice."""
    if abundance_type == "area":
        return np.asarray(f, float).copy()
    if abundance_type == "volume":
        v = np.asarray(f, float)
    elif abundance_type == "mass":
        v = mass_to_volume_prime(f, rho_ice, rho_reg)
    else:
        raise ValueError(abundance_type)
    return volume_prime_to_area(v, mixture, D_ice, D_reg)
