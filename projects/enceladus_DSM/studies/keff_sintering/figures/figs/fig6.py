"""Figure 6: one packing at five temperatures.

Variants (figure_registry.json):
  baseline  the v6 figure as it was (normalized at theta_r = 30, old first
            sample), the reference the port is checked against
  6A        advisor's: (b) SSA/SSA_0 vs t, (c) SSA/SSA_0 vs theta, (d) k/k_0 vs SSA/SSA_0
  6B        user's: (b) k/k_0 vs t, (c) k/k_0 vs SSA/SSA_0, (d) SSA/SSA_0 vs theta
  6D        the original design (theta_r = 30) with SSA/SSA_r vs t added:
            (b) k vs t, (c) SSA vs t, (d) k vs SSA, (e) SSA vs theta
  6D_swapped  6D with the last two panels swapped and normalized at the
            opening frame (theta_r = 0):
            (b) k vs t, (c) SSA vs t, (d) SSA vs theta, (e) k vs SSA
  6C        merged: (b) SSA/SSA_0 vs t, (c) SSA/SSA_0 and k/k_0 vs theta,
            (d) k/k_0 vs SSA/SSA_0
Panel (a) is the same in every variant: the four stored snapshots of the
-20 C run, numbered 1-4.
"""
from __future__ import annotations

import numpy as np

from figlib import analysis, data, layouts, style

DAY = style.DAY


def _packing(snap_run: str, temperatures):
    """The runs of the snapshot packing at each temperature, {T: run}."""
    base = snap_run.rsplit("_T", 1)[0]
    seed = snap_run.rsplit("_s", 1)[1]
    return {T: data.load_run(f"{base}_T{T}_s{seed}") for T in temperatures}


def _strip(fig, ax, snap_run: str):
    frames = data.snapshots(snap_run)
    norm, ext = style.sigma_norm(data.pore_sigma(frames))
    vap, ice = style.sigma_cmap(norm), style.ice_cmap()
    style.ice_swatch(fig, ax["ice_key"])
    style.sigma_colorbar(fig, ax["sigma_bar"], norm, vap, ext)
    fig.canvas.draw()
    for j, (a, f) in enumerate(zip(ax["snaps"], frames)):
        XX, YY = style.field(a, f["sigma"], f["phi"], f["X"], f["Y"], norm, vap, ice)
        if j == 0:
            style.scalebar(a, XX, YY)
        style.snap_title(a, j + 1, "0 d" if j == 0 else f"{f['t'] / DAY:.1f} d")
    style.panel_label_fig(fig, "a", *ax["label_a"])
    return frames


def _campaign_collapse(campaign, ref_T=-20):
    """The temperature collapse over every production packing: each run
    against the same packing at ref_T, from the opening frame on (log
    interpolation), and as collapse_check.py did it (after 11.05 tau_sub,
    linear interpolation) for comparison with the 0.27% quoted before."""
    by = {(r["phi"], r["seed"], r["T"]): r for r in campaign}
    full, old, dev = [], [], {}
    for (phi, seed, T), r in sorted(by.items()):
        if T == ref_T or (phi, seed, ref_T) not in by:
            continue
        ref = by[(phi, seed, ref_T)]
        c = analysis.collapse(ref, r, None, interp="log")
        o = analysis.collapse(ref, r, 11.05, interp="linear")
        if c:
            full.append(c["dk_max_pct"]); dev.setdefault(T, []).append(c["dev_pct"])
        if o:
            old.append(o["dk_max_pct"])
    return {"n_pairs": len(full),
            "dk_max_pct_full_range": round(max(full), 3),
            "dk_median_of_max_pct_full_range": round(float(np.median(full)), 3),
            "dk_max_pct_after_11tau_linear": round(max(old), 3),
            "rate_offset_pct_by_T": {str(T): round(float(np.mean(v)), 2) for T, v in sorted(dev.items())}}


def _values(runs, theta_r, frames, campaign, legacy=False):
    v = {"theta_r": theta_r, "temperatures": sorted(runs),
         "tau_sub_s": {str(T): round(r["tau"], 1) for T, r in sorted(runs.items())},
         "snapshot_days": [round(f["t"] / DAY, 2) for f in frames]}
    end = {}
    for T, r in sorted(runs.items()):
        n = analysis.normalized(r, theta_r, legacy)
        end[str(T)] = {"k_end_over_ref": round(float(n["kn"][-1]), 3),
                       "ssa_end_over_ref": round(float(n["sn"][-1]), 3),
                       "theta_end": round(float(n["th"][-1]), 1)}
    v["end"] = end
    v["collapse"] = _campaign_collapse(campaign)
    v["ssa_rel_min"] = round(min(e["ssa_end_over_ref"] for e in end.values()), 2)
    v["k_rel_max"] = round(max(e["k_end_over_ref"] for e in end.values()), 2)
    return v


def _setup(snap_run, temperatures, n_curves=3):
    fig, ax = layouts.snap4_curves3(n_curves=n_curves)
    frames = _strip(fig, ax, snap_run)
    runs = _packing(snap_run, temperatures)
    col = style.colors_temperature(runs)
    return fig, ax, frames, runs, col


def _finish(ax, legend_ax, legend_loc):
    for a, s in zip(ax["curves"], "bcdefg"):
        style.panel_label(a, s, ax["panel_dx"], ax["panel_dy"])
    style.legend(legend_ax, loc=legend_loc)


def _marks(axis, frames, run, y_key_fn):
    for j, f in enumerate(frames):
        style.circled(axis, f["t"] / DAY, y_key_fn(f["t"]), j + 1, clip_on=False)


def _theta_axis(a, lo):
    a.set_xscale("log")
    a.set_xlim(lo, None)
    a.set_xlabel(style.label("theta"))


# ---------------------------------------------------------------------------
def baseline(snap_run, temperatures, campaign, theta_r=30.0):
    """The v6 figure: normalized at theta_r with the old first sample; (b) k
    vs t, (c) k vs SSA, (d) SSA vs theta; dotted theta_r guides."""
    fig, ax, frames, runs, col = _setup(snap_run, temperatures)
    b, c, d = ax["curves"]
    sub = style.ref_sub(theta_r)
    for T, r in sorted(runs.items()):
        n = analysis.normalized(r, theta_r, legacy=True)
        style.curve(b, n["td"], n["kn"], col[T], label=style.label("temperature", T))
        style.curve(c, n["sn"], n["kn"], col[T])
        style.curve(d, n["th"], n["sn"], col[T])
    S = analysis.normalized(runs[-20], theta_r, legacy=True)
    _marks(b, frames, S, lambda t: float(np.interp(t, S["t"], S["kn"])))
    b.set(xlabel=style.label("time_days"), ylabel=style.label("k_rel", sub))
    c.set(xlabel=style.label("ssa_rel", sub), ylabel=style.label("k_rel", sub))
    d.set(ylabel=style.label("ssa_rel", sub))
    _theta_axis(d, 1)
    for a, x in ((c, 1.0), (d, theta_r)):
        style.guide_v(a, x)
        style.text(a, x, 1.0, r"$\theta_\mathrm{r}$", transform=a.get_xaxis_transform(), ha="center", va="bottom")
    _finish(ax, b, "lower right")
    campaign_runs = data.load_runs(campaign)
    return fig, _values(runs, theta_r, frames, campaign_runs, legacy=True)


def v6A(snap_run, temperatures, campaign, theta_lo=1e-2):
    """Advisor's: temperature sets the rate of SSA loss."""
    fig, ax, frames, runs, col = _setup(snap_run, temperatures)
    b, c, d = ax["curves"]
    for T, r in sorted(runs.items()):
        n = analysis.normalized(r, 0)
        style.curve(b, n["td"], n["sn"], col[T], label=style.label("temperature", T))
        style.curve(c, n["th"], n["sn"], col[T])
        style.curve(d, n["sn"], n["kn"], col[T])
    S = analysis.normalized(runs[-20], 0)
    _marks(b, frames, S, lambda t: float(np.interp(t, S["t"], S["sn"])))
    b.set(xlabel=style.label("time_days"), ylabel=style.label("ssa_rel", "0"))
    c.set(ylabel=style.label("ssa_rel", "0"))
    _theta_axis(c, theta_lo)
    d.set(xlabel=style.label("ssa_rel", "0"), ylabel=style.label("k_rel", "0"))
    _finish(ax, b, "upper right")
    return fig, _values(runs, 0, frames, data.load_runs(campaign))


def v6B(snap_run, temperatures, campaign, theta_lo=1e-2):
    """User's: SSA is a state variable for k_eff across temperature."""
    fig, ax, frames, runs, col = _setup(snap_run, temperatures)
    b, c, d = ax["curves"]
    for T, r in sorted(runs.items()):
        n = analysis.normalized(r, 0)
        style.curve(b, n["td"], n["kn"], col[T], label=style.label("temperature", T))
        style.curve(c, n["sn"], n["kn"], col[T])
        style.curve(d, n["th"], n["sn"], col[T])
    S = analysis.normalized(runs[-20], 0)
    _marks(b, frames, S, lambda t: float(np.interp(t, S["t"], S["kn"])))
    b.set(xlabel=style.label("time_days"), ylabel=style.label("k_rel", "0"))
    c.set(xlabel=style.label("ssa_rel", "0"), ylabel=style.label("k_rel", "0"))
    d.set(ylabel=style.label("ssa_rel", "0"))
    _theta_axis(d, theta_lo)
    _finish(ax, b, "lower right")
    return fig, _values(runs, 0, frames, data.load_runs(campaign))


def v6C(snap_run, temperatures, campaign, theta_lo=1e-2):
    """Merged: the same path whatever the speed. (b) the clocks differ,
    (c) one clock (theta) for SSA and k, (d) k as a function of SSA."""
    fig, ax, frames, runs, col = _setup(snap_run, temperatures)
    b, c, d = ax["curves"]
    for T, r in sorted(runs.items()):
        n = analysis.normalized(r, 0)
        style.curve(b, n["td"], n["sn"], col[T], label=style.label("temperature", T))
        style.curve(c, n["th"], n["kn"], col[T])
        style.curve(c, n["th"], n["sn"], col[T], ls="--")
        style.curve(d, n["sn"], n["kn"], col[T])
    S = analysis.normalized(runs[-20], 0)
    _marks(b, frames, S, lambda t: float(np.interp(t, S["t"], S["sn"])))
    b.set(xlabel=style.label("time_days"), ylabel=style.label("ssa_rel", "0"))
    _theta_axis(c, theta_lo)
    c.set_ylabel("normalized value")
    style.text(c, 0.04, 0.93, style.label("k_rel", "0"), transform=c.transAxes, ha="left", va="top")
    style.text(c, 0.04, 0.07, style.label("ssa_rel", "0") + "  (dashed)", transform=c.transAxes,
               ha="left", va="bottom")
    d.set(xlabel=style.label("ssa_rel", "0"), ylabel=style.label("k_rel", "0"))
    _finish(ax, b, "upper right")
    return fig, _values(runs, 0, frames, data.load_runs(campaign))


def v6D(snap_run, temperatures, campaign, theta_r=30.0, theta_lo=1.0, swap_last=False):
    """The original design, normalized at theta_r, with a panel of SSA/SSA_r
    against time added after (b). swap_last: SSA vs theta before k vs SSA.
    theta_r = 0 normalizes at the opening frame (the manuscript choice)."""
    fig, ax, frames, runs, col = _setup(snap_run, temperatures, n_curves=4)
    b, c, d, e = ax["curves"]
    if swap_last:
        d, e = e, d
    sub = style.ref_sub(theta_r)
    for T, r in sorted(runs.items()):
        n = analysis.normalized(r, theta_r)
        style.curve(b, n["td"], n["kn"], col[T], label=style.label("temperature", T))
        style.curve(c, n["td"], n["sn"], col[T])
        style.curve(d, n["sn"], n["kn"], col[T])
        style.curve(e, n["th"], n["sn"], col[T])
    S = analysis.normalized(runs[-20], theta_r)
    _marks(b, frames, S, lambda t: float(np.interp(t, S["t"], S["kn"])))
    _marks(c, frames, S, lambda t: float(np.interp(t, S["t"], S["sn"])))
    b.set(xlabel=style.label("time_days"), ylabel=style.label("k_rel", sub))
    c.set(xlabel=style.label("time_days"), ylabel=style.label("ssa_rel", sub))
    d.set(xlabel=style.label("ssa_rel", sub), ylabel=style.label("k_rel", sub))
    e.set(ylabel=style.label("ssa_rel", sub))
    _theta_axis(e, theta_lo)
    if theta_r > 0:                    # theta_r = 0: the opening frame, no guide to draw
        for a, x in ((d, 1.0), (e, theta_r)):
            style.guide_v(a, x)
            style.text(a, x, 1.0, r"$\theta_\mathrm{r}$", transform=a.get_xaxis_transform(), ha="center",
                       va="bottom")
    _finish(ax, b, "lower right")
    return fig, _values(runs, theta_r, frames, data.load_runs(campaign))
