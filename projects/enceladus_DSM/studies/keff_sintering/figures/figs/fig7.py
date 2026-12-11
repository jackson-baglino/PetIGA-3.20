"""Figure 7: SSA as a state variable for k_eff across porosity (and temperature).

Variants (figure_registry.json):
  baseline     the v6 figure as it was: theta_r = 30, old cutoff (runs reaching
               1.5 theta_r, so every -40 C run dropped), raw-sample fit, dots
  7A_t*        advisor's: (a) k_eff(t) by porosity, (b) k/k_r vs t at five
               temperatures (the old Fig 6(b)), (c) the state law, (d) exponent
  7B_t*        user's: (a) k_eff(t) by porosity, (b) the state law, (c) the
               level vs porosity, (d) exponent
  7B_t0_fit30  7B normalized at the opening frame, every sample shown, the
               law fitted only where theta >= 30 (where the neck curvature
               is resolved by the mesh); free intercept
  diagnostic   local exponent d ln k / d ln SSA against theta, every run
The suffix is theta_r: t0 (opening frame), t2.8, t30.
"""
from __future__ import annotations

import numpy as np

from figlib import analysis, data, layouts, style

K_ICE = style.CONTENT["k_ice"]
PHI_MAX = style.FIT["phi_max_fitted"]


def _by_group(runs):
    g = {}
    for r in runs:
        g.setdefault((r["phi"], r["T"]), []).append(r)
    return g


def _ticks(lo, hi, step):
    """Round ticks inside [lo, hi] (data coordinates)."""
    return [t for t in np.round(np.arange(np.floor(lo / step) * step, hi + step / 2, step), 6)
            if lo - 1e-9 <= t <= hi + 1e-9]


def _set_log_ticks(axis_obj, lo, hi, step):
    t = _ticks(lo, hi, step)
    axis_obj.set_ticks(t)
    axis_obj.set_ticklabels([f"{x:.1f}" for x in t])
    axis_obj.set_minor_formatter(style.null_formatter())


def _panel_k_time(a, groups, phis, col, T, legacy, snap_days, number_instants=True):
    """(a) k_eff(t) by porosity at T: seed mean with the seed min-max band,
    labelled at the right end; the snapshot instants as dotted guides."""
    for p in phis:
        x, y, lo, hi = analysis.seed_mean(groups[(p, T)], "td", "kiso", legacy=legacy)
        style.band(a, x, lo, hi, col[p])
        style.curve(a, x, y, col[p])
        style.text(a, x[-1] + 0.7, y[-1], rf"${p:g}$", va="center")
    for j, d in enumerate(snap_days):
        style.guide_v(a, d)
        if snap_days is not BASELINE_MARKS and number_instants:
            style.circled(a, d, 1.0, j + 1, transform=a.get_xaxis_transform(), clip_on=False)
    if snap_days is BASELINE_MARKS:
        style.text(a, 30.7, 1.0, style.label("porosity"), va="center")
    else:
        style.text(a, 33.5, 1.0, style.label("porosity"), transform=a.get_xaxis_transform(), va="bottom")
    a.set(xlabel=style.label("time_days"), ylabel=style.label("k_abs"), xlim=(-1, 36))
    a.set_xticks([0, 10, 20, 30])


BASELINE_MARKS = (0.0, 10.0, 19.0, 30.0)


def _state_law(runs, theta_r, legacy, method, theta_fit=None):
    law = analysis.state_law(runs, theta_r, legacy=legacy, method=method, theta_fit=theta_fit)
    phis = sorted({k[0] for k in law})
    good = [p for p in phis if p <= PHI_MAX]
    p0 = float(np.mean([v["p_ref"] for k, v in law.items() if k[0] in good]))
    p0_free = float(np.mean([v["p_free"] for k, v in law.items() if k[0] in good]))
    return law, phis, good, p0, p0_free


def _panel_law(a, law, good, p0, col, theta_r, dots=True, theta_fit=None):
    """The state law: each run's measured samples (dots) in the fitting
    window, packings farthest from the common exponent drawn first; the
    common power law over the measured range only; a time arrow.

    theta_fit: the dots cover the whole record from theta_r on, and the
    common law (mean slope and intercept of the packings) is drawn only over
    the SSA range of the samples with theta >= theta_fit."""
    sub = style.ref_sub(theta_r)
    shown = [k for k in law if k[0] in good]
    xmin = min(float(np.min(X)) for k in shown for X in law[k]["X"])
    for z, k in enumerate(sorted(shown, key=lambda k: -abs(law[k]["p_ref"] - p0))):
        for X, Y in zip(law[k]["X"], law[k]["Y"]):
            j = analysis.thin_even(X) if dots else np.arange(len(X))
            style.dots(a, 10 ** X[j], 10 ** Y[j], col[k[0]], z=2 + 0.01 * z)
    if theta_fit is None:
        xx = 10 ** np.linspace(xmin, 0.0, 40)
        style.reference_line(a, xx, xx ** p0, zorder=5,
                             label=rf"$(\mathrm{{SSA}}/\mathrm{{SSA}}_{{{sub}}})^{{{p0:.2f}}}$")
    else:
        c0 = float(np.mean([law[k]["c_free"] for k in shown]))
        xf = [X for k in shown for X in law[k]["X_fit"] if len(X)]
        xx = 10 ** np.linspace(min(float(np.min(X)) for X in xf), max(float(np.max(X)) for X in xf), 40)
        style.reference_line(a, xx, 10 ** c0 * xx ** p0, zorder=5,
                             label=rf"$\propto(\mathrm{{SSA}}/\mathrm{{SSA}}_{{{sub}}})^{{{p0:.2f}}}$, "
                                   rf"$\theta \geq {theta_fit:g}$")
    style.legend(a, loc="upper right", handlelength=2.2, borderaxespad=0.6)
    a.set(xscale="log", yscale="log", xlabel=style.label("ssa_rel", sub), ylabel=style.label("k_rel", sub))
    lo = 10 ** xmin
    xa = np.array([1 - 0.533 * (1 - lo), 1 - 0.867 * (1 - lo)])
    ya = 0.88 * xa ** p0
    style.arrow(a, (xa[0], ya[0]), (xa[1], ya[1]))
    xm = np.sqrt(xa[0] * xa[1])
    style.muted_text(a, xm, 0.965 * 0.88 * xm ** p0, "time", ha="right", va="top")
    _set_log_ticks(a.xaxis, lo, 1.0, 0.1)
    ymax = max(float(np.max(Y)) for k in shown for Y in law[k]["Y"])
    _set_log_ticks(a.yaxis, 1.0, 10 ** ymax, 0.1 if ymax < np.log10(1.6) else 0.2)


def _panel_per_phi(a, law, phis, col, key, ylabel, line=None):
    for p in phis:
        v = [law[k][key] for k in sorted(law) if k[0] == p]
        style.scatter(a, [p] * len(v), np.array(v), col[p])
    if line is not None:
        pp, yy = line
        style.reference_line(a, pp, yy)
    style.shade_x(a, PHI_MAX + 0.025, max(phis) + 0.025)
    a.set_xticks(phis); a.set_xticklabels([f"{p:g}" for p in phis])
    a.set_xlim(min(phis) - 0.025, max(phis) + 0.025)
    a.set(xlabel=style.label("porosity"), ylabel=ylabel)


def _panel_exponent(a, law, phis, col, p0):
    _panel_per_phi(a, law, phis, col, "p_ref", style.label("exponent"))
    style.guide_h(a, p0)


def _panel_level(a, law, phis, good, col, theta_r):
    lv = {k: v["k_r"] / K_ICE for k, v in law.items()}
    pts = [(k[0], lv[k]) for k in lv if k[0] in good]
    pf, cf = analysis.fit_free(np.array([p for p, _ in pts]), np.log([v for _, v in pts]))
    pp = np.linspace(min(good), max(good), 40)        # the fitted porosities only
    for k in law:
        law[k]["level"] = lv[k]
    _panel_per_phi(a, law, phis, col, "level", style.label("level", style.ref_sub(theta_r)),
                   line=(pp, np.exp(pf * pp + cf)))
    a.set_yscale("log")
    ys = [lv[k] for k in lv]
    _set_log_ticks(a.yaxis, min(ys) * 0.95, max(ys) * 1.05, 0.1)
    return pf, cf


def _panel_temperature(a, snap_run, temperatures, theta_r):
    """The old Figure 6(b): one packing, k/k_r against t at each temperature."""
    base, seed = snap_run.rsplit("_T", 1)[0], snap_run.rsplit("_s", 1)[1]
    runs = {T: data.load_run(f"{base}_T{T}_s{seed}") for T in temperatures}
    col = style.colors_temperature(runs)
    sub = style.ref_sub(theta_r)
    for T, r in sorted(runs.items()):
        n = analysis.normalized(r, theta_r)
        style.curve(a, n["td"], n["kn"], col[T], label=style.label("temperature", T))
    a.set(xlabel=style.label("time_days"), ylabel=style.label("k_rel", sub))
    style.legend(a, loc="lower right")


def _values(law, phis, good, p0, p0_free, theta_r, method, runs, level_fit=None, theta_fit=None):
    per_phi = {}
    for p in phis:
        ks = sorted(k for k in law if k[0] == p)
        per_phi[f"{p:g}"] = {
            "p_ref": [round(law[k]["p_ref"], 3) for k in ks],
            "p_free": [round(law[k]["p_free"], 3) for k in ks],
            "rms_ref": [round(law[k]["rms_ref"], 4) for k in ks],
            "rms_free": [round(law[k]["rms_free"], 4) for k in ks],
            "level_over_kice": [round(law[k]["k_r"] / K_ICE, 4) for k in ks],
            "temperatures_per_seed": [law[k]["T"] for k in ks],
        }
    n_runs = sum(len(law[k]["X"]) for k in law)
    v = {"theta_r": theta_r, "method": method, "p_common": round(p0, 3), "p_common_free": round(p0_free, 3),
         "phi_max_fitted": PHI_MAX, "runs_in_fits": n_runs, "runs_available": len(runs),
         "minus40_runs_in_fits": sum(1 for k in law for T in law[k]["T"] if T == -40),
         "runs_in_common_fit": sum(len(law[k]["X"]) for k in law if k[0] in good),
         "minus40_runs_in_common_fit": sum(1 for k in law if k[0] in good for T in law[k]["T"] if T == -40),
         "per_phi": per_phi}
    if level_fit:
        v["level_fit_slope_per_unit_phi"] = round(level_fit[0], 3)
    if theta_fit is not None:
        v["theta_fit"] = theta_fit
        good_keys = [k for k in law if k[0] in good]
        v["c_common"] = round(float(np.mean([law[k]["c_free"] for k in good_keys])), 4)
        ssa_lo = [float(10 ** np.min(X)) for k in good_keys for X in law[k]["X_fit"] if len(X)]
        ssa_hi = [float(10 ** np.max(X)) for k in good_keys for X in law[k]["X_fit"] if len(X)]
        v["fit_ssa_range"] = [round(min(ssa_lo), 3), round(max(ssa_hi), 3)]
        v["fit_samples_per_run_min"] = int(min(len(X) for k in law for X in law[k]["X_fit"]))
    return v


# ---------------------------------------------------------------------------
def baseline(campaign, theta_r=30.0, T=-20):
    """v6 Figure 7 (_v2): (a) k(t), (b) state law as dots, (c) level, (d) exponent;
    theta_r = 30, old cutoff, raw-sample fit."""
    runs = data.load_runs(campaign)
    groups = _by_group(runs)
    fig, ax = layouts.grid2x2()
    a, b, c, d = ax["panels"]
    law, phis, good, p0, p0f = _state_law(runs, theta_r, legacy=True, method="raw")
    col = style.colors_porosity(sorted({r["phi"] for r in runs}))
    _panel_k_time(a, groups, sorted(col), col, T, True, BASELINE_MARKS)
    _panel_law(b, law, good, p0, col, theta_r)
    lf = _panel_level(c, law, phis, good, col, theta_r)
    _panel_exponent(d, law, phis, col, p0)
    for x, s in zip(ax["panels"], "abcd"):
        style.panel_label(x, s, ax["panel_dx"], ax["panel_dy"])
    return fig, _values(law, phis, good, p0, p0f, theta_r, "raw", runs, lf)


def v7A(campaign, snap_run, temperatures, theta_r, T=-20):
    """Advisor's: (a) k(t) by porosity, (b) k/k_r vs t at five temperatures,
    (c) the state law over every temperature and porosity, (d) exponent."""
    runs = data.load_runs(campaign)
    groups = _by_group(runs)
    fig, ax = layouts.grid2x2()
    a, b, c, d = ax["panels"]
    method = style.FIT["default_method"]
    law, phis, good, p0, p0f = _state_law(runs, theta_r, legacy=False, method=method)
    col = style.colors_porosity(sorted({r["phi"] for r in runs}))
    snap_days = [t / style.DAY for t in data.snapshot_times(snap_run)]
    _panel_k_time(a, groups, sorted(col), col, T, False, snap_days)
    _panel_temperature(b, snap_run, temperatures, theta_r)
    _panel_law(c, law, good, p0, col, theta_r)
    _panel_exponent(d, law, phis, col, p0)
    for x, s in zip(ax["panels"], "abcd"):
        style.panel_label(x, s, ax["panel_dx"], ax["panel_dy"])
    return fig, _values(law, phis, good, p0, p0f, theta_r, method, runs)


def v7B(campaign, snap_run, theta_r, T=-20, number_instants=True, theta_fit=None):
    """User's: (a) k(t) by porosity, (b) the state law, (c) level, (d) exponent.
    theta_fit: fit the law only where theta >= theta_fit (see _panel_law)."""
    runs = data.load_runs(campaign)
    groups = _by_group(runs)
    fig, ax = layouts.grid2x2()
    a, b, c, d = ax["panels"]
    method = style.FIT["default_method"]
    law, phis, good, p0, p0f = _state_law(runs, theta_r, legacy=False, method=method, theta_fit=theta_fit)
    col = style.colors_porosity(sorted({r["phi"] for r in runs}))
    snap_days = [t / style.DAY for t in data.snapshot_times(snap_run)]
    _panel_k_time(a, groups, sorted(col), col, T, False, snap_days, number_instants)
    _panel_law(b, law, good, p0, col, theta_r, theta_fit=theta_fit)
    lf = _panel_level(c, law, phis, good, col, theta_r)
    _panel_exponent(d, law, phis, col, p0)
    for x, s in zip(ax["panels"], "abcd"):
        style.panel_label(x, s, ax["panel_dx"], ax["panel_dy"])
    return fig, _values(law, phis, good, p0, p0f, theta_r, method, runs, lf, theta_fit)


def diagnostic(campaign):
    """Local exponent d ln k / d ln SSA against theta for every run: where
    the early transient ends, and whether the late exponent is common."""
    runs = data.load_runs(campaign)
    fig, ax = layouts.single()
    a = ax["panels"][0]
    col = style.colors_porosity(sorted({r["phi"] for r in runs}))
    bins = [(0.1, 1), (1, 3), (3, 10), (10, 30), (30, 100), (100, 1000)]
    stats = {}
    for r in sorted(runs, key=lambda r: -r["phi"]):
        g, le = analysis.local_exponent(r)
        style.curve(a, g, le, col[r["phi"]], thin=True)
        for lo, hi in bins:
            m = (g >= lo) & (g < hi)
            if m.any():
                stats.setdefault(f"{r['phi']:g}", {}).setdefault(f"{lo}-{hi}", []).append(float(np.median(le[m])))
    for p in sorted(col):
        style.curve(a, [], [], col[p], label=rf"$\varphi={p:g}$")
    a.set_xscale("log")
    a.set(xlabel=style.label("theta"), ylabel=r"$d\ln k_\mathrm{eff}/d\ln \mathrm{SSA}$", ylim=(-2.5, 0.5))
    a.set_xlim(1e-2, None)
    style.legend(a, loc="upper left", ncol=5)
    v = {"median_local_exponent": {p: {b: round(float(np.median(x)), 3) for b, x in d.items()}
                                   for p, d in stats.items()}}
    return fig, v
