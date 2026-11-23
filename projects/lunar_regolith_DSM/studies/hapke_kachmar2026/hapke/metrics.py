"""Spectral metrics, Section 2.5 (PDF pp. 13-15): continuum removal by convex
hull, band depth (Eq 29), integrated band depth (Eq 30), spectral slopes
(Eqs 31-33), and the noise simulation of Section 2.5.3 (Eq 34).

Wavelengths in um. IBD is in um (sum of dimensionless depth x um spacing).
"""
import numpy as np

# Section 2.5.1, PDF p. 13
HULL_15 = (1.30, 1.87)
HULL_2 = (1.82, 2.24)
MIN_15 = (1.49, 1.60)
MIN_2 = (1.99, 2.056)
# Section 2.5.2, PDF p. 14
NIR = (1.35, 1.84)
SLOPE_2UM = (1.84, 2.25)
SWIR = (2.28, 2.35)
# Ice-band windows omitted from the slope line fits. The paper says only
# "omitting any ice bands in the region" (p. 14). NIR: the authors' window, ends
# included (MainRoutine.m:350, CaltechDATA 10.22002/a9brj-t5d68), adopted
# 2026-11-22 after the verifier found the modeler's (1.40, 1.80) moved the NIR
# slope by up to 1.8 %/um. 2 um and SWIR: our choice (the authors' code has none).
EXCLUDE_NIR = ((1.42, 1.77),)
EXCLUDE_2UM = ((1.88, 2.20),)
EXCLUDE_SWIR = ()

_TOL = 1e-10


def _in(wl, lo, hi):
    return (wl >= lo) & (wl <= hi)


def upper_hull(x, y):
    """Indices of the upper convex hull of points (x sorted ascending).

    Andrew's monotone chain; collinear points are dropped (they lie on the
    continuum anyway, so r_N = 1 there to rounding).
    """
    hull = []
    for j in range(len(x)):
        while len(hull) >= 2:
            i0, i1 = hull[-2], hull[-1]
            cross = ((x[i1] - x[i0]) * (y[j] - y[i0])
                     - (y[i1] - y[i0]) * (x[j] - x[i0]))
            if cross >= 0:      # i1 lies on or below the chord i0-j
                hull.pop()
            else:
                break
        hull.append(j)
    return np.array(hull)


def continuum_removed(wl, r, lo, hi):
    """(wl_sub, rN_sub, hull_idx) over [lo, hi] using the upper convex hull."""
    m = _in(wl, lo, hi)
    x, y = wl[m], r[m]
    h = upper_hull(x, y)
    cont = np.interp(x, x[h], y[h])
    return x, y / cont, h


def band_metrics(wl, r, hull_range, min_window):
    """Return (BD, IBD, info) for one band.

    BD  = 1 - r_N(band min), Eq 29, with the band minimum the smallest r_N in
          min_window.
    IBD = sum_{i = left shoulder}^{right shoulder - 1} [1 - r_N(l_i)](l_{i+1} - l_i),
          Eq 30 (the right-shoulder term is zero since r_N = 1 there).
    Shoulders: first wavelength left / right of the minimum where r_N = 1
    (within 1e-10), i.e. a hull vertex.
    """
    x, rn, _ = continuum_removed(wl, r, *hull_range)
    w = _in(x, *min_window)
    if not w.any():
        raise ValueError("no samples in the band-minimum window")
    idx = np.nonzero(w)[0]
    imin = idx[np.argmin(rn[idx])]
    on = rn >= 1.0 - _TOL
    left = imin
    while left > 0 and not on[left]:
        left -= 1
    right = imin
    while right < len(x) - 1 and not on[right]:
        right += 1
    bd = 1.0 - rn[imin]
    ibd = float(np.sum((1.0 - rn[left:right]) * np.diff(x[left:right + 1])))
    return bd, ibd, dict(lambda_min=x[imin], left=x[left], right=x[right])


def slope(wl, r, rng, exclude=()):
    """Relative slope [% / um], Eqs 31-33, from a least-squares line.

    The line is fitted to the samples in rng outside the exclude windows;
    reflectances at the two ends of rng are taken from the fit.
    """
    lo, hi = rng
    m = _in(wl, lo, hi)
    for a, b in exclude:
        m &= ~((wl >= a) & (wl <= b))
    if m.sum() < 2:
        raise ValueError(f"fewer than 2 samples for slope fit in {rng}")
    c1, c0 = np.polyfit(wl[m], r[m], 1)
    r_lo, r_hi = c0 + c1 * lo, c0 + c1 * hi
    return (r_hi - r_lo) / r_lo * 100.0 / (hi - lo)


def all_metrics(wl, r):
    """NIR slope, 1.5BD, 1.5IBD, 2BD, 2IBD, 2-um slope, SWIR slope for one spectrum."""
    bd15, ibd15, _ = band_metrics(wl, r, HULL_15, MIN_15)
    bd2, ibd2, _ = band_metrics(wl, r, HULL_2, MIN_2)
    return dict(NIR_slope=slope(wl, r, NIR, EXCLUDE_NIR),
                BD15=bd15, IBD15=ibd15, BD2=bd2, IBD2=ibd2,
                slope_2um=slope(wl, r, SLOPE_2UM, EXCLUDE_2UM),
                SWIR_slope=slope(wl, r, SWIR, EXCLUDE_SWIR))


# ------------------------------------------------ Section 2.5.3, Eq 34
def moving_mean(y, n=7):
    """Centered n-band moving mean; windows shrink at the ends (no padding)."""
    y = np.asarray(y, float)
    h = n // 2
    c = np.concatenate(([0.0], np.cumsum(y)))
    i = np.arange(len(y))
    lo = np.maximum(i - h, 0)
    hi = np.minimum(i + h + 1, len(y))
    return (c[hi] - c[lo]) / (hi - lo)


def noisy_spectrum(r, rng, snr=30.0, scale=1.15):
    """noisy r = scale (r + N(0, sigma)), sigma = ((max r - min r)/2)/SNR, Eq 34."""
    sigma = 0.5 * (np.max(r) - np.min(r)) / snr
    return scale * (r + rng.normal(0.0, sigma, size=r.shape))


def noise_metrics(wl, r, n_real=1000, snr=30.0, scale=1.15, window=7, seed=0):
    """Median and standard deviation of metrics over n_real noisy, smoothed copies."""
    rng = np.random.default_rng(seed)
    vals = {}
    for _ in range(n_real):
        y = moving_mean(noisy_spectrum(r, rng, snr, scale), window)
        for kk, v in all_metrics(wl, y).items():
            vals.setdefault(kk, []).append(v)
    return {kk: (float(np.median(v)), float(np.std(v, ddof=1)))
            for kk, v in vals.items()}
