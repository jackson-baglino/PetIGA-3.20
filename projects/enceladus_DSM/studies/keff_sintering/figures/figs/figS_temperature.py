"""Supplementary figure: temperature speeds up sintering.

Five packings of one porosity (columns) in their initial state and after
30 d at a warm and a cold temperature (rows), colored as Figure 5: ice in
solid color, the pore by vapor supersaturation on the asinh scale with its
pale middle at sigma = 0. The initial microstructure is the same at every
temperature (same packing), so one row shows it; that row is drawn from the
warm run's opening frame.

Variants (figure_registry.json):
  shared_bar   one supersaturation scale for every panel
  per_T_bars   one scale per temperature: the warm scale for the initial row
               and the warm 30 d row, the cold scale for the cold 30 d row
Requested by the advisor (sketch of 2026-12-01); may replace Figure 5.
"""
from __future__ import annotations

import numpy as np

from figlib import data, layouts, style


def _frames(base: str, seeds, temps):
    """{(T, seed): (opening frame, last frame)} for runs <base>_T<T>_s<seed>."""
    out = {}
    for T in temps:
        for s in seeds:
            fr = data.snapshots(f"{base}_T{T}_s{s}")
            out[(T, s)] = (fr[0], fr[-1])
    return out


def _grid(phi, seeds, warm, cold, per_T):
    base = f"keff_phi{phi:g}"
    fr = _frames(base, seeds, (warm, cold))
    rows = [("0 d", [fr[(warm, s)][0] for s in seeds], warm),
            (f"30 d\n{style.label('temperature', warm)}", [fr[(warm, s)][1] for s in seeds], warm),
            (f"30 d\n{style.label('temperature', cold)}", [fr[(cold, s)][1] for s in seeds], cold)]
    if per_T:
        groups = {T: data.pore_sigma([f for _, fs, t in rows if t == T for f in fs]) for T in (warm, cold)}
        norms = {T: style.sigma_norm(v) for T, v in groups.items()}
    else:
        allv = data.pore_sigma([f for _, fs, _ in rows for f in fs])
        norms = {T: style.sigma_norm(allv) for T in (warm, cold)}
    fig, ax = layouts.temperature_grid(len(seeds), len(rows), 2 if per_T else 1)
    ice = style.ice_cmap()
    cmaps = {T: style.sigma_cmap(norms[T][0]) for T in norms}
    for i, (lab, fs, T) in enumerate(rows):
        for j, f in enumerate(fs):
            a = ax["cells"][i][j]
            XX, YY = style.field(a, f["sigma"], f["phi"], f["X"], f["Y"], norms[T][0], cmaps[T], ice)
            if i == len(rows) - 1 and j == 0:
                style.scalebar(a, XX, YY)
            if i == 0:
                style.text(a, 0.5, 1.03, f"microstructure {j + 1}", transform=a.transAxes,
                           ha="center", va="bottom")
        y_mid = np.mean([ax["cells"][i][0].get_position().y0, ax["cells"][i][0].get_position().y1])
        style.text(fig, ax["row_label_x"], y_mid, lab, transform=fig.transFigure, ha="center", va="center")
    top, bot = ax["cells"][0][0].get_position().y1, ax["cells"][-1][0].get_position().y0
    style.text(fig, ax["group_label_x"], 0.5 * (top + bot), rf"$\varphi={phi:g}$", transform=fig.transFigure,
               ha="center", va="center", rotation=90)
    style.ice_swatch(fig, ax["ice_key"])
    if per_T:
        for rect, T in zip(ax["bar_rects"], (warm, cold)):
            cax = fig.add_axes(rect)
            style.sigma_colorbar(fig, cax, norms[T][0], cmaps[T], norms[T][1],
                                 label=style.LABEL["sigma"] + ", " + style.label("temperature", T))
    else:
        cax = fig.add_axes(ax["bar_rects"][0])
        style.sigma_colorbar(fig, cax, norms[warm][0], cmaps[warm], norms[warm][1])
    runs = {T: [data.load_run(f"{base}_T{T}_s{s}") for s in seeds] for T in (warm, cold)}
    values = {
        "porosity": phi, "seeds": list(seeds), "warm_C": warm, "cold_C": cold,
        "last_frame_days": {str(T): [round(fr[(T, s)][1]["t"] / style.DAY, 2) for s in seeds] for T in (warm, cold)},
        "theta_30d": {str(T): int(round(float(np.mean([r["th"][-1] for r in runs[T]])))) for T in (warm, cold)},
        "ssa_30d_over_0": {str(T): round(float(np.mean([r["ssa"][-1] / r["ssa"][r["i_open"]] for r in runs[T]])), 2)
                           for T in (warm, cold)},
        "tau_sub_ratio_cold_over_warm": round(float(np.mean([r["tau"] for r in runs[cold]])
                                                    / np.mean([r["tau"] for r in runs[warm]])), 1),
        "sigma_limit_e4": {str(T): round(float(norms[T][0].vmax), 3) for T in (warm, cold)},
    }
    return fig, values


def shared_bar(phi=0.275, seeds=(1601, 1602, 1603, 1604, 1605), warm=-5, cold=-40):
    return _grid(phi, seeds, warm, cold, per_T=False)


def per_T_bars(phi=0.275, seeds=(1601, 1602, 1603, 1604, 1605), warm=-5, cold=-40):
    return _grid(phi, seeds, warm, cold, per_T=True)
