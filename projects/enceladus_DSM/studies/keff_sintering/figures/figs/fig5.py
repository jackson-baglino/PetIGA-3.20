"""Figure 5: what happens to the aggregates -- one packing of each porosity
(columns) at the four stored instants (rows, numbered 1-4), at -20 C.

The supersaturation bar is read in words (a picture for the reader); the ice
phase has its swatch.
"""
from __future__ import annotations

import numpy as np
from matplotlib.colors import AsinhNorm

from figlib import data, layouts, style


def gallery(runs_by_phi):
    """runs_by_phi: {"0.275": run id, ...} in column order."""
    phis = sorted(runs_by_phi, key=float)
    frames = {p: data.snapshots(runs_by_phi[p]) for p in phis}
    pore = np.concatenate([data.pore_sigma(frames[p]) for p in phis])
    v = min(abs(pore.min()), abs(pore.max()))
    norm = AsinhNorm(linear_width=max(v / style.COLOR["sigma_linear_fraction"], 1e-12), vmin=-v, vmax=v)
    vap, ice = style.sigma_cmap(norm), style.ice_cmap()
    n_rows = len(frames[phis[0]])
    fig, ax = layouts.gallery(len(phis), n_rows)
    times = [f["t"] / style.DAY for f in frames[phis[0]]]
    for j, p in enumerate(phis):
        for i in range(n_rows):
            a = ax["cells"][i][j]
            f = frames[p][i]
            XX, YY = style.field(a, f["sigma"], f["phi"], f["X"], f["Y"], norm, vap, ice)
            if i == n_rows - 1 and j == 0:
                style.scalebar(a, XX, YY)
            if i == 0:
                style.text(a, 0.5, 1.03, rf"$\varphi={float(p):g}$", transform=a.transAxes,
                           ha="center", va="bottom")
            if j == 0:
                style.circled(a, -0.11, 0.62, i + 1, transform=a.transAxes, clip_on=False)
                style.text(a, -0.11, 0.42, "0 d" if i == 0 else f"{times[i]:.0f} d", transform=a.transAxes,
                           ha="center", va="center", rotation=90)
    style.ice_swatch(fig, ax["ice_key"])
    cax = fig.add_axes(ax["sigma_bar_rect"])
    style.qualitative_bar(fig, cax, vap, norm, [-v, 0, v],
                          ["undersaturated\n(ice sublimates)", "equilibrium", "supersaturated\n(vapor desublimates)"],
                          left_label="vapor")
    values = {"columns": [float(p) for p in phis],
              "row_days": [round(t, 2) for t in times],
              "row_days_by_phi": {p: [round(f["t"] / style.DAY, 2) for f in frames[p]] for p in phis},
              "sigma_limit_e4": round(float(v), 4)}
    return fig, values
