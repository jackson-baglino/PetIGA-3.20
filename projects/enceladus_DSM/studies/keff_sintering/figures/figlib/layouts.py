"""figlib.layouts -- the named layouts of figure_rules.toml [layout.*].

A figure module picks a layout by name and gets back the figure and its
axes; it never places axes itself. All dimensions come from the rules.
"""
from __future__ import annotations

from .style import LAYOUT, PAGE, figure


def snap4_curves3(n_snaps: int = 4, n_curves: int = 3):
    """A strip of snapshots under a key strip (ice swatch, supersaturation
    bar), over a row of curve panels.

    Returns (fig, ax) with ax["snaps"], ax["curves"], ax["ice_key"] (figure
    fraction rect for style.ice_swatch), ax["sigma_bar"] (an axes), and
    ax["label_a"] (figure-fraction position of the strip's panel label)."""
    L = LAYOUT["snap4_curves3"]
    W = PAGE["width_mm"]
    snap_w = (W - L["left"] - L["right"] - (n_snaps - 1) * L["gap"]) / n_snaps
    H = (L["colorbar_top"] + L["colorbar_height"] + L["colorbar_to_title"] + L["title_height"]
         + snap_w + L["curve_gap"] + L["curve_height"] + L["bottom"])
    fig = figure(H)
    fx, fy = (lambda x: x / W), (lambda y: y / H)
    y_snap = L["bottom"] + L["curve_height"] + L["curve_gap"]
    y_cb = y_snap + snap_w + L["title_height"] + L["colorbar_to_title"]
    ax = {
        "ice_key": [fx(L["left"] + 8), fy(y_cb), fx(38), fy(L["colorbar_height"])],
        "sigma_bar": fig.add_axes([fx(L["left"] + 80), fy(y_cb),
                                   fx(W - L["left"] - 80 - L["right"] - 4), fy(L["colorbar_height"])]),
        "snaps": [fig.add_axes([fx(L["left"] + j * (snap_w + L["gap"])), fy(y_snap), fx(snap_w), fy(snap_w)])
                  for j in range(n_snaps)],
        "label_a": (fx(1.5), fy(y_snap + snap_w + L["title_height"] - 1)),
    }
    cw = (W - L["left"] - L["right"] - (n_curves - 1) * L["curve_hgap"]) / n_curves
    ax["curves"] = [fig.add_axes([fx(L["left"] + j * (cw + L["curve_hgap"])), fy(L["bottom"]),
                                  fx(cw), fy(L["curve_height"])]) for j in range(n_curves)]
    ax["panel_dx"], ax["panel_dy"] = L["panel_label_dx"], L["panel_label_dy"]
    return fig, ax


def grid2x2():
    """Four curve panels, (a)-(d) in reading order."""
    L = LAYOUT["grid2x2"]
    fig = figure(L["height"])
    fig.subplots_adjust(left=L["left"], right=L["right"], bottom=L["bottom"], top=L["top"],
                        wspace=L["wspace"], hspace=L["hspace"])
    gs = fig.add_gridspec(2, 2)
    axs = [fig.add_subplot(gs[i, j]) for i in range(2) for j in range(2)]
    return fig, {"panels": axs, "panel_dx": L["panel_label_dx"], "panel_dy": L["panel_label_dy"]}


def gallery(n_cols: int, n_rows: int):
    """Snapshots in a grid: columns (porosities) by rows (instants), with a
    key strip along the bottom. Returns (fig, ax) with ax["cells"][row][col],
    ax["ice_key"] and ax["sigma_bar_rect"] (figure-fraction rects)."""
    L = LAYOUT["gallery"]
    W = PAGE["width_mm"]
    cell = (W - L["left"] - L["right"] - (n_cols - 1) * L["gap"]) / n_cols
    H = L["top"] + n_rows * cell + (n_rows - 1) * L["gap"] + L["bottom"]
    fig = figure(H)
    cells = [[fig.add_axes([(L["left"] + j * (cell + L["gap"])) / W,
                            (L["bottom"] + (n_rows - 1 - i) * (cell + L["gap"])) / H, cell / W, cell / H])
              for j in range(n_cols)] for i in range(n_rows)]
    y = L["colorbar_y"] / H
    h = L["colorbar_height"] / H
    return fig, {"cells": cells, "ice_key": [(L["left"] + 8) / W, y, 30 / W, h],
                 "sigma_bar_rect": [(L["left"] + 70) / W, y, 70 / W, h]}


def temperature_grid(n_cols: int, n_rows: int, n_bars: int):
    """Snapshots in a grid (columns by rows) with room on the left for row
    labels and a rotated group label, and n_bars supersaturation bars side by
    side along the bottom. Returns (fig, ax) with ax["cells"][row][col],
    ax["ice_key"], ax["bar_rects"] (figure-fraction rects) and
    ax["row_label_x"], ax["group_label_x"] (figure fractions)."""
    L = LAYOUT["temperature_grid"]
    W = PAGE["width_mm"]
    cell = (W - L["left"] - L["right"] - (n_cols - 1) * L["gap"]) / n_cols
    H = L["top"] + n_rows * cell + (n_rows - 1) * L["gap"] + L["bottom"]
    fig = figure(H)
    cells = [[fig.add_axes([(L["left"] + j * (cell + L["gap"])) / W,
                            (L["bottom"] + (n_rows - 1 - i) * (cell + L["gap"])) / H, cell / W, cell / H])
              for j in range(n_cols)] for i in range(n_rows)]
    y, h = L["colorbar_y"] / H, L["colorbar_height"] / H
    x0 = L["left"] + 40.0                       # after the ice swatch and its label
    span = W - x0 - L["right"] - 4.0
    gap = 30.0 if n_bars > 1 else 0.0           # room for the second bar's left label
    bw = (span - (n_bars - 1) * gap) / n_bars
    bars = [[(x0 + k * (bw + gap)) / W, y, bw / W, h] for k in range(n_bars)]
    return fig, {"cells": cells, "ice_key": [(L["left"] + 2) / W, y, 30 / W, h], "bar_rects": bars,
                 "row_label_x": L["row_label_x"] / W, "group_label_x": L["group_label_x"] / W}


def single():
    """One curve panel."""
    L = LAYOUT["single"]
    fig = figure(L["height"])
    fig.subplots_adjust(left=L["left"], right=L["right"], bottom=L["bottom"], top=L["top"])
    return fig, {"panels": [fig.add_subplot(1, 1, 1)]}
