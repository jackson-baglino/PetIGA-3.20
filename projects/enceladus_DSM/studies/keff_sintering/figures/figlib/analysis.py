"""figlib.analysis -- the only place a figure's numbers are computed.

Normalization, the state-law fits, the local exponent and the temperature
collapse statistics. Each function documents exactly which samples it uses,
and tests/test_analysis.py checks them on synthetic runs with known answers.

Conventions
-----------
theta_r = 0 means "the opening frame" (rules: content.reference). Any other
theta_r is a reference AGE: the run's values there are interpolated between
the two measured samples around it.

legacy=True reproduces the figure scripts as they were up to 2026-12-03
(sample_figures.fig_porosity, fig_keff_collapse.load_seed): first sample with
t >= 1 s, a run kept only if it reaches 1.5 theta_r, and a fit over the raw
samples. It exists for the batch 1 baseline only.
"""
from __future__ import annotations

import numpy as np

from .style import FIT


# ---------------------------------------------------------------------------
# Normalization
# ---------------------------------------------------------------------------
def first_index(r: dict, legacy: bool = False) -> int:
    return r["i_legacy"] if legacy else r["i_open"]


def reaches(r: dict, theta_r: float, legacy: bool = False) -> bool:
    """Whether the run is long enough to be normalized at theta_r."""
    need = 1.5 * theta_r if legacy else theta_r
    return bool(r["th"][-1] >= need)


def reference(r: dict, theta_r: float, legacy: bool = False):
    """(k_r, SSA_r): the opening sample at theta_r = 0, else values
    interpolated at theta = theta_r."""
    if theta_r == 0:
        i = first_index(r, legacy)
        return float(r["kiso"][i]), float(r["ssa"][i])
    return (float(np.interp(theta_r, r["th"], r["kiso"])),
            float(np.interp(theta_r, r["th"], r["ssa"])))


def normalized(r: dict, theta_r: float, legacy: bool = False) -> dict:
    """The run from its first plotted sample on, with k and SSA divided by
    their reference values. Keys t, td, th, k, s, kn, sn, k_r, s_r."""
    i = first_index(r, legacy)
    k_r, s_r = reference(r, theta_r, legacy)
    return {"t": r["t"][i:], "td": r["td"][i:], "th": r["th"][i:],
            "k": r["kiso"][i:], "s": r["ssa"][i:],
            "kn": r["kiso"][i:] / k_r, "sn": r["ssa"][i:] / s_r, "k_r": k_r, "s_r": s_r}


# ---------------------------------------------------------------------------
# State law k / k_r = (SSA / SSA_r)^p
# ---------------------------------------------------------------------------
def law_samples(r: dict, theta_r: float, legacy: bool = False):
    """(log10 SSA/SSA_r, log10 k/k_r) over the fitting window theta >= theta_r.

    legacy: every sample of the series with theta >= theta_r (as the old
    script, whose arrays started at t = 0). Otherwise samples from the opening
    frame on with theta >= theta_r."""
    k_r, s_r = reference(r, theta_r, legacy)
    if legacy:
        th, s, k = r["th"], r["ssa"], r["kiso"]
    else:
        i = r["i_open"]
        th, s, k = r["th"][i:], r["ssa"][i:], r["kiso"][i:]
    w = th >= theta_r
    return np.log10(s[w] / s_r), np.log10(k[w] / k_r)


def resample_log_ssa(X, Y, n: int | None = None):
    """(X, Y) on a grid uniform in X = log10 SSA/SSA_r, from the first sample
    (the reference end) to the last, so the output cadence of the solver does
    not weight a fit. Interpolation only; never beyond the measured range."""
    n = int(n or FIT["grid_points"])
    order = np.argsort(X)
    Xs, Ys = X[order], Y[order]
    keep = np.concatenate([[True], np.diff(Xs) > 0])
    Xs, Ys = Xs[keep], Ys[keep]
    if len(Xs) < 2:
        return Xs, Ys
    g = np.linspace(Xs[0], Xs[-1], n)
    return g, np.interp(g, Xs, Ys)


def fit_through_ref(X, Y) -> float:
    """Least-squares slope of Y = p X with no constant term: the line passes
    through the reference point (log 1, log 1)."""
    X, Y = np.asarray(X), np.asarray(Y)
    return float(np.sum(X * Y) / np.sum(X * X))


def fit_free(X, Y):
    """Least-squares (slope, intercept) of Y = p X + c."""
    A = np.column_stack([X, np.ones_like(X)])
    (p, c), *_ = np.linalg.lstsq(A, Y, rcond=None)
    return float(p), float(c)


def rms(X, Y, p, c=0.0) -> float:
    return float(np.sqrt(np.mean((Y - (p * X + c)) ** 2)))


def state_law(runs, theta_r: float, legacy: bool = False, method: str | None = None,
              theta_fit: float | None = None) -> dict:
    """Per packing (phi, seed): the state-law fit pooled over its temperatures.

    method "resampled" (rules default) fits each run on a uniform log-SSA
    grid; "raw" fits the measured samples as they come (the old scripts).
    legacy forces "raw". Returns {(phi, seed): {...}} with p_ref (through the
    reference point), p_free and c_free (free intercept), rms of each, the
    level k_r (mean over the packing's temperatures), the samples used, and
    the temperatures included.

    theta_fit: fit only the samples with theta >= theta_fit, still normalized
    at theta_r, while X and Y keep every sample from theta_r on (for
    plotting the whole record). A fitting window that starts after the
    reference cannot pass through the reference point, so p_ref is then the
    free-intercept slope p_free. X_fit and Y_fit hold the windowed samples."""
    method = "raw" if legacy else (method or FIT["default_method"])
    window = theta_fit is not None and theta_fit > theta_r
    per: dict = {}
    for r in runs:
        if not reaches(r, theta_fit if window else theta_r, legacy):
            continue
        X, Y = law_samples(r, theta_r, legacy)
        if window:
            th = r["th"] if legacy else r["th"][r["i_open"]:]
            w = th[th >= theta_r] >= theta_fit
            Xw, Yw = X[w], Y[w]
        else:
            Xw, Yw = X, Y
        Xf, Yf = (Xw, Yw) if method == "raw" else resample_log_ssa(Xw, Yw)
        k_r, _ = reference(r, theta_r, legacy)
        d = per.setdefault((r["phi"], r["seed"]), {"X": [], "Y": [], "Xw": [], "Yw": [], "Xf": [], "Yf": [],
                                                   "k_r": [], "T": []})
        d["X"].append(X); d["Y"].append(Y); d["Xw"].append(Xw); d["Yw"].append(Yw)
        d["Xf"].append(Xf); d["Yf"].append(Yf)
        d["k_r"].append(k_r); d["T"].append(r["T"])
    out = {}
    for key, d in per.items():
        Xf, Yf = np.concatenate(d["Xf"]), np.concatenate(d["Yf"])
        p_free, c_free = fit_free(Xf, Yf)
        p_ref = p_free if window else fit_through_ref(Xf, Yf)
        out[key] = {"p_ref": p_ref, "p_free": p_free, "c_free": c_free,
                    "rms_ref": rms(Xf, Yf, p_free, c_free) if window else rms(Xf, Yf, p_ref),
                    "rms_free": rms(Xf, Yf, p_free, c_free),
                    "k_r": float(np.mean(d["k_r"])), "T": sorted(d["T"]),
                    "X": d["X"], "Y": d["Y"], "X_fit": d["Xw"], "Y_fit": d["Yw"],
                    "theta_fit": theta_fit if window else theta_r, "method": method}
    return out


def local_exponent(r: dict, n: int = 80):
    """(theta, d ln k / d ln SSA) from the opening frame on, on a grid uniform
    in log theta. ln k and ln SSA are interpolated against ln theta (exact
    for power laws, so the estimate is not bent by sparse late samples), then
    differentiated by central differences."""
    i = r["i_open"]
    th, k, s = r["th"][i:], r["kiso"][i:], r["ssa"][i:]
    g = np.geomspace(th[0], th[-1], n)
    lg = np.log(g)
    lk = np.interp(lg, np.log(th), np.log(k))
    ls = np.interp(lg, np.log(th), np.log(s))
    return g, np.gradient(lk, ls)


# ---------------------------------------------------------------------------
# Temperature collapse
# ---------------------------------------------------------------------------
def collapse(ref: dict, r: dict, theta_min: float | None, n: int = 300, interp: str = "log"):
    """Is temperature only a time rescaling? For one packing at the reference
    temperature (ref) and another (r), over the SSA range both cover:

      dk_max_pct     max |k(T)/k(ref) - 1| at matched SSA [%]
      dk_median_pct  median of the same
      dev_pct        median time ratio t_ref(SSA)/t_T(SSA) against the tau_sub
                     ratio, minus 1 [%]

    theta_min: only samples after theta_min tau_sub (collapse_check.py used
    11.05); None = from the opening frame on.

    interp "log" interpolates ln k and ln t against ln SSA (exact for power
    laws, so the two runs' different sample cadences in theta do not show up
    as a mismatch); "linear" is collapse_check.py's linear interpolation in
    SSA, kept to reproduce its numbers."""
    def window(q):
        if theta_min is None:
            return np.arange(len(q["t"])) >= q["i_open"]
        return q["t"] >= theta_min * q["tau"]
    la, lb = window(ref), window(r)
    lo = max(ref["ssa"][la].min(), r["ssa"][lb].min())
    hi = min(ref["ssa"][la].max(), r["ssa"][lb].max())
    if hi <= lo:
        return None
    S = np.linspace(lo, hi, n)

    def f(q, m, key):
        x, y = q["ssa"][m][::-1], q[key][m][::-1]
        if interp == "linear":
            return np.interp(S, x, y)
        return np.exp(np.interp(np.log(S), np.log(x), np.log(y)))
    dk = (f(r, lb, "kiso") / f(ref, la, "kiso") - 1) * 100
    ratio = f(ref, la, "t") / f(r, lb, "t")
    tau_ratio = ref["tau"] / r["tau"]
    return {"dk_max_pct": float(np.abs(dk).max()), "dk_median_pct": float(np.median(np.abs(dk))),
            "dev_pct": float((np.median(ratio) / tau_ratio - 1) * 100), "tau_ratio": tau_ratio,
            "ssa_lo": float(lo), "ssa_hi": float(hi)}


# ---------------------------------------------------------------------------
# Helpers for plotted series
# ---------------------------------------------------------------------------
def seed_mean(runs, xkey: str, ykey: str, n: int = 300, legacy: bool = False):
    """Seed mean of y on a common x grid, over the span EVERY run covers
    (no run is extended past its last sample). Returns x, mean, min, max."""
    i0 = [first_index(r, legacy) for r in runs]
    lo = max(r[xkey][i] for r, i in zip(runs, i0))
    hi = min(r[xkey][-1] for r in runs)
    xs = np.linspace(lo, hi, n)
    Y = np.array([np.interp(xs, r[xkey][i:], r[ykey][i:]) for r, i in zip(runs, i0)])
    return xs, Y.mean(0), Y.min(0), Y.max(0)


def thin_even(x, n: int = 15):
    """Indices of at most n MEASURED samples, the nearest to an even spacing
    in x (for drawing samples as dots; none interpolated)."""
    x = np.asarray(x)
    if len(x) == 0:
        return np.array([], dtype=int)
    return np.unique([int(np.argmin(np.abs(x - g))) for g in np.linspace(x.min(), x.max(), n)])
