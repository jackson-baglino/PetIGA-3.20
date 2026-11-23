# Implementation notes: `hapke/` (Kachmar and Ehlmann 2026, JGR Planets 131, e2025JE009415)

This code was written from the paper's equations and the input data files only.
The authors' code and example outputs (`data/reference_hidden/`) were not opened.
Page numbers are PDF pages.

## Equation map

| Function | Implements | PDF page |
|---|---|---|
| `rt.r_bidirectional(omega, mu0, mu, K, p)` | Eq 1; with p = 1, Eq 4 | 3, 5 |
| `rt.H(x, omega, K)` | Eq 2, gamma = sqrt(1 - omega) | 4 |
| `rt.porosity_K(P)` | Eq 3, phi = 1 - P | 4 |
| `rt.phase_dhg(cos_g, b, c)` | Eq 5 (the c-can-be-negative form; first term = back lobe) | 5 |
| `rt.cos_phase_angle(i, e, azimuth)` | phase angle from geometry, same form as Eqs 12 and 16 | 7 |
| `mixing.areal_mix` | Eq 6 | 5 |
| `mixing.intimate_omega` | Eq 7 | 5 |
| `mixing.intimate_phase` | Eq 8 | 5 |
| `mixing.intimate_J` | Eq 8 integrated over the hemisphere (exact, by linearity) | 5, 7 |
| `rt.r_dbd(r_dh_reg, r_hd_mix, delta)` | Eq 10 (delta = 0.5, p. 6) | 6 |
| `rt.r_dh(omega, mu0, K, J)` | Eq 11 = Eq 13 (isotropic part) + K omega J | 7 |
| `rt.aniso_integral(phase, mu_fixed)` | anisotropic [p(g') - 1] integrals of Eqs 11 and 15, with Eqs 12 / 16 | 7 |
| `rt.r_hd(omega, mu, K, J)` | Eq 15 (isotropic part 1 - gamma H(mu) + K omega J) | 7 |
| `rt.iso_integral_numeric` | numerical integral of the H H term of Eqs 11 / 15 (check only) | 7 |
| `rt.invert_albedo_lut` | regolith omega by lookup table of Eq 1 / Eq 4 (Section 2.4.3) | 12 |
| `optics.single_scattering_albedo` | Eqs 17-23, s = 0 | 8 |
| `mixing.area_to_volume_prime` | Eq 25 (areal with H_ice = H_reg, p. 10) | 9-10 |
| `mixing.volume_prime_to_volume` | Eq 27 (equals Eq 24) | 10 |
| `mixing.volume_prime_to_mass` | Eq 28 | 10 |
| `mixing.mass_to_volume_prime`, `volume_prime_to_area`, `to_area_fraction` | inverses of Eqs 28 and 25 (algebra, own derivation) | 9-10 |
| `metrics.upper_hull`, `continuum_removed` | convex-hull continuum, 1.3-1.87 and 1.82-2.24 um | 13 |
| `metrics.band_metrics` | band minimum (1.49-1.6, 1.99-2.056 um), shoulders, Eq 29, Eq 30 | 13-14 |
| `metrics.slope` | Eqs 31-33 with a fitted line | 14 |
| `metrics.noisy_spectrum`, `moving_mean`, `noise_metrics` | Eq 34, noisy r = 1.15 (r + noise), 7-band moving mean, 1000 copies, median and std | 14-15 |
| `data.*` | loaders for the CaltechDATA files | n/a |
| `model.Config`, `model.run` | full forward model and five metrics | 5-7, 15-19 |
| `run_default.py` | default configuration of Sections 2.6.1 and 3.1 | 15-19 |

Inverses (derived): Eq 28 solved for v' gives v' = m rho_reg / (m rho_reg + (1 - m) rho_ice).
For intimate mixtures, Eq 25 solved for a gives a = v' D_reg / (v' D_reg + (1 - v') D_ice).
For areal mixtures, a = v'.

## Choices the paper does not fix

1. **Wavelength grid.** The regolith endmember's own wavelengths inside
   1.2-2.5 um (EPOXI: 237 points, 1.2006-2.4887 um), not 1.1-2.6. Reason: p. 11
   says the Mastrapa constants were restricted to >= 1.2 um, and the Fig. 5 caption
   (p. 17) says "Only the 1.2-2.5 um range was used for ice-regolith modeling".
   Figs 3-4 do plot 1.1-1.2 um, shown semi-transparent. `Config.wl_range` changes
   the range. The metrics use only 1.3-2.35 um, so the range matters only for the
   noise sigma (max - min of the spectrum).
2. **n, k onto the grid.** Linear interpolation in wavelength of n and k
   separately, with no extrapolation. Effect checked: averaging n and k (or
   omega) over each band width instead changes the default metrics by at most
   0.0015 in IBD15 (1000 um ice), 0.05 %/um in NIR slope, and less elsewhere.
3. **No interpolation in temperature.** Only tabulated temperatures are accepted.
4. **Regolith lookup table.** 200,001 uniform omega values in [0, 1], r from
   Eq 4 (isotropic) or Eq 1 with p_reg(g) at the regolith spectrum's geometry
   (anisotropic), inverted by linear interpolation. Monotonicity is checked.
   Reflectances outside the table are clipped, with a warning.
5. **Regolith spectrum geometry** (i = 30 deg, e = 0 deg, azimuth 0, from the
   file headers) is a separate setting from the model geometry. The regolith term
   in areal mixtures is recomputed from the inverted omega_reg, so at 0 % it equals
   the input spectrum to 3e-11 (relative).
6. **Same K for ice, regolith and mixture**, from the single porosity P.
7. **Anisotropic hemispherical integrals.** Gauss-Legendre in mu' = cos e'
   (or cos i') and Phi', 400 x 400 points. Converged to 1e-15 from 100 x 100
   points for the Table 1 (b, c). The isotropic part uses the closed forms
   (Eq 13; first term of Eq 15) as the paper writes them, not numerical
   integration (see inconsistency 1).
8. **Phase geometry.** cos g = cos i cos e + sin i sin e cos(azimuth), with
   azimuth 0 by default (g = 30 deg for i = 30, e = 0). `phase_angle_deg`
   overrides g for p(g) alone. The user must keep it consistent with i and e,
   because the paper does not give i and e for its g = 15/90/150 deg tests.
9. **Anisotropic defaults** (used only if `anisotropic=True`): ice frost
   (b, c) = (0.82, -1); highlands (0.167, 1.12); maria (0.266, 0.05) (Table 1 bold
   values, p. 12; text p. 26).
10. **Shadow model.** r = delta r_dh,reg(mu0) r_hd,mix(mu), delta = 0.5. Areal:
    Eq 6 applied to r_hd of ice and regolith. Intimate: Eq 7 omega and the Eq 8 phase
    function inside Eq 15.
11. **"volume" abundance basis** means v' (porosity-free, Eq 25), following
    p. 9 ("we choose to omit it in our reporting of volume fractions"). Mass uses
    v' (Eq 28).
12. **Convex hull.** Upper hull (Andrew's monotone chain) of the grid samples
    within the closed interval. Collinear points are dropped. The continuum is
    linear between hull vertices.
13. **Band minimum** = smallest continuum-removed r_N in the window (the paper
    says "reflectance minimum"). Using raw r instead changes BD by at most 0.0011
    (1.5 um) and 0.0048 (2 um) in the default runs.
14. **Shoulders** = the nearest sample left and right of the minimum with
    r_N >= 1 - 1e-10 (a hull vertex). They always exist because the interval
    ends are hull vertices.
15. **IBD** = left Riemann sum from the left shoulder to the sample before the
    right shoulder. The right-shoulder term is 0 because r_N = 1 there. Units: um.
16. **Slope line fits (largest open choice).** Least-squares line through the
    samples in the slope range, with ice-band windows left out: NIR leaves out
    1.40-1.80 um, the 2-um slope leaves out 1.88-2.20 um, SWIR leaves out
    nothing. Reflectances at the two range ends come from the line. The window
    limits are mine; the paper only says "omitting any ice bands in the region"
    (p. 14). This matters: fitting all samples changes the NIR slope by up to
    59 %/um, and using raw endpoint values changes it by up to 4.3 %/um.
17. **0 % and 100 %** use the same formulas with no special case. At a = 1
    the intimate and areal spectra are identical (difference 0.0).
18. **Noise.** sigma comes from the max and min of the whole modeled spectrum
    on the grid. The moving mean is centered, and its window shrinks at the ends.
    The standard deviation uses N - 1. The seed is fixed (0). `run_default.py`
    writes clean metrics only. The noise tool is separate (`metrics.noise_metrics`).
19. **Wavelength units.** The code works in um throughout: alpha and <D> are in
    um^-1 and um, and only their product enters.
20. **Output format.** Space-separated text with a one-line header. Column 1 is
    wavelength in um, then 101 spectra (0-100 % mass). Metrics are in
    `ModelMetrics_mass.txt`.

## Suspected typos and inconsistencies

1. **Eq 13 (and the isotropic part of Eq 15) is not the integral of the
   isotropic term of Eq 11 when the H of Eq 2 is used.** Hapke's 1 - gamma H
   holds for the exact H, without porosity. Numerical integration (2000-point
   Gauss, mu0 = cos 30 deg) compared with Eq 13 gives these results.
   K = 1: omega 0.1 gives 0.0178 vs 0.0194; omega 0.5 gives 0.1220 vs 0.1317;
   omega 0.9 gives 0.4239 vs 0.4418; omega 1 gives 1.0308 vs 1.
   K = 1.4405 (P = 0.7): omega 0.5 gives 0.1654 vs 0.1583; omega 1 gives 0.9936
   vs 1.
   So the two agree only to a few percent (up to about 9 % relative at low omega).
   We follow the paper and use Eq 13.
2. Eq 17 writes Theta, and the text (p. 8) says "theta". The sentence before
   Eq 22 is missing its subject: "<D> is the photon mean free path".
3. Sensing depth: p. 5 says "sub-mm"; p. 9 says "top mm-cm".
4. Table 1 lunar highlands c = 1.12 > 1 gives a negative forward-lobe weight
   (1 - c)/2 = -0.06. p(g) still stays positive (minimum 0.547) and integrates to 1.
5. Wavelength range: "Only the 1.2-2.5 um range was used" (Fig. 5) versus model
   spectra drawn from 1.1 um in Figs 3-4.
6. Data, not paper: `Mastrapa_amorph.txt` also contains 15 and 25 K, which README
   does not list, and the 15/25/100 K blocks have 8858 rows against 8861 for the
   others. As Fig. 2 says, the 140 and 150 K crystalline blocks are identical in
   the file.


## Changes after verification (2026-11-22)

- NIR slope exclusion window changed from (1.40, 1.80) um, ends excluded, to [1.42, 1.77] um, ends included, to
  match the authors' code (MainRoutine.m:350). The paper does not fix the window (p. 14). Found by the verifier
  (checks/diagnose_metrics.py): this one change removes every NIR-slope disagreement with the authors' outputs.
- IBD is still the left Riemann sum of Eq 30 (p. 14). The authors' code uses the trapezoid rule
  (MainRoutine.m:396, 440), which makes their IBD about 0.4 % lower than Eq 30. Kept as the paper writes it.
- Known residual: the authors interpolate omega onto the grid; this code interpolates n and k, then computes omega.
  Spectra differ by at most 4.3e-5 relative (checks/check_spectra_vs_reference.py).
