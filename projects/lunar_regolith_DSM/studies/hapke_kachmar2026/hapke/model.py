"""High-level forward model: spectra and metrics for one configuration."""
from dataclasses import dataclass, field

import numpy as np

from . import data, metrics, mixing, optics, rt

# Table 1 (PDF p. 12), bold values used in the paper's sensitivity tests
PHASE_FROST = (0.82, -1.0)          # Domingue et al. 1997
PHASE_HIGHLANDS = (0.167, 1.12)     # Barker et al. 2016, 1.064 um
PHASE_MARIA = (0.266, 0.05)         # Barker et al. 2016, 1.064 um


@dataclass
class Config:
    mixture: str = "intimate"              # "intimate" or "areal"
    D_ice_um: float = 100.0
    fractions_pct: np.ndarray = field(
        default_factory=lambda: np.arange(0, 101, 1, dtype=float))
    abundance_type: str = "mass"           # "mass", "volume" (v'), "area"
    dataset: str = "mastrapa"              # "mastrapa" or "iy"
    phase: str = "crystalline"
    temperature: float = 100
    regolith_source: str = "epoxi"         # "epoxi" or "m3"
    regolith_terrain: str = "highlands"    # "highlands" or "maria" (epoxi)
    porosity: float = 0.70
    D_reg_um: float = 70.0
    rho_reg: float = 2900.0                # kg m^-3
    rho_ice: float = 920.0                 # kg m^-3
    i_deg: float = 30.0                    # model geometry
    e_deg: float = 0.0
    azimuth_deg: float = 0.0
    phase_angle_deg: float = None          # overrides i/e/azimuth for p(g) if set
    reg_obs_i_deg: float = 30.0            # geometry of the regolith spectrum
    reg_obs_e_deg: float = 0.0
    reg_obs_azimuth_deg: float = 0.0
    illumination: str = "sun"              # "sun" (Eq 1/4) or "shadow" (Eq 10)
    delta: float = 0.5                     # Eq 9-10 geometry factor
    anisotropic: bool = False
    phase_ice: tuple = PHASE_FROST
    phase_reg: tuple = PHASE_HIGHLANDS
    wl_range: tuple = (1.2, 2.5)           # um, see notes (choice 1)


def wavelength_grid(cfg, wl_reg, wl_ice):
    """Regolith endmember wavelengths inside wl_range and the ice data range."""
    lo = max(cfg.wl_range[0], wl_ice.min())
    hi = min(cfg.wl_range[1], wl_ice.max())
    return (wl_reg >= lo) & (wl_reg <= hi)


def run(cfg):
    """Return dict with wavelength, fractions, area fractions, spectra (nwl x nf),
    single-scattering albedos and per-spectrum metrics."""
    wl_ice, n_raw, k_raw = data.load_ice_nk(cfg.dataset, cfg.phase, cfg.temperature)
    wl_reg_all, r_reg_obs_all = data.load_regolith(cfg.regolith_source,
                                                   cfg.regolith_terrain)
    sel = wavelength_grid(cfg, wl_reg_all, wl_ice)
    wl = wl_reg_all[sel]
    r_reg_obs = r_reg_obs_all[sel]

    K = rt.porosity_K(cfg.porosity)

    # ice single-scattering albedo, Eqs 17-23
    n, k = optics.interp_nk(wl, wl_ice, n_raw, k_raw)
    w_ice = optics.single_scattering_albedo(n, k, wl, cfg.D_ice_um, s=0.0)

    # regolith single-scattering albedo by LUT inversion of Eq 1 / Eq 4
    mu0_obs = np.cos(np.radians(cfg.reg_obs_i_deg))
    mu_obs = np.cos(np.radians(cfg.reg_obs_e_deg))
    if cfg.anisotropic:
        cg_obs = rt.cos_phase_angle(cfg.reg_obs_i_deg, cfg.reg_obs_e_deg,
                                    cfg.reg_obs_azimuth_deg)
        p_obs = rt.phase_dhg(cg_obs, *cfg.phase_reg)
    else:
        p_obs = 1.0
    w_reg = rt.invert_albedo_lut(r_reg_obs, mu0_obs, mu_obs, K, p_obs)

    # model geometry
    mu0 = np.cos(np.radians(cfg.i_deg))
    mu = np.cos(np.radians(cfg.e_deg))
    if cfg.phase_angle_deg is not None:
        cg = np.cos(np.radians(cfg.phase_angle_deg))
    else:
        cg = rt.cos_phase_angle(cfg.i_deg, cfg.e_deg, cfg.azimuth_deg)
    ph_ice = cfg.phase_ice if cfg.anisotropic else None
    ph_reg = cfg.phase_reg if cfg.anisotropic else None
    p_ice = float(rt.phase_value(ph_ice, cg))
    p_reg = float(rt.phase_value(ph_reg, cg))

    f = np.asarray(cfg.fractions_pct, float) / 100.0
    a = mixing.to_area_fraction(f, cfg.abundance_type, cfg.mixture,
                                cfg.D_ice_um, cfg.D_reg_um,
                                cfg.rho_ice, cfg.rho_reg)
    A = a[None, :]
    Wi = w_ice[:, None]
    Wr = w_reg[:, None]

    if cfg.illumination == "sun":
        if cfg.mixture == "areal":
            r_ice = rt.r_bidirectional(Wi, mu0, mu, K, p_ice)
            r_reg = rt.r_bidirectional(Wr, mu0, mu, K, p_reg)
            spec = mixing.areal_mix(A, r_ice, r_reg)
        elif cfg.mixture == "intimate":
            wm = mixing.intimate_omega(A, Wi, Wr)
            pm = mixing.intimate_phase(A, Wi, Wr, p_ice, p_reg)
            spec = rt.r_bidirectional(wm, mu0, mu, K, pm)
        else:
            raise ValueError(cfg.mixture)
    elif cfg.illumination == "shadow":
        J_reg_dh = rt.aniso_integral(ph_reg, mu0)
        J_ice_hd = rt.aniso_integral(ph_ice, mu)
        J_reg_hd = rt.aniso_integral(ph_reg, mu)
        rdh_reg = rt.r_dh(Wr, mu0, K, J_reg_dh)
        if cfg.mixture == "areal":
            rhd = mixing.areal_mix(A, rt.r_hd(Wi, mu, K, J_ice_hd),
                                   rt.r_hd(Wr, mu, K, J_reg_hd))
        elif cfg.mixture == "intimate":
            wm = mixing.intimate_omega(A, Wi, Wr)
            Jm = mixing.intimate_J(A, Wi, Wr, J_ice_hd, J_reg_hd)
            rhd = rt.r_hd(wm, mu, K, Jm)
        else:
            raise ValueError(cfg.mixture)
        spec = rt.r_dbd(rdh_reg, rhd, cfg.delta)
    else:
        raise ValueError(cfg.illumination)

    met = [metrics.all_metrics(wl, spec[:, j]) for j in range(spec.shape[1])]
    return dict(wavelength_um=wl, fractions_pct=np.asarray(cfg.fractions_pct, float),
                area_fraction=a, spectra=spec, omega_ice=w_ice, omega_reg=w_reg,
                r_reg_obs=r_reg_obs, K=K, metrics=met)
