"""domain_flux -- the domain movie with a panel under it: vapor flux out through the collector (x = 0).

The panel draws J_c(t), the time-weighted 1-day running mean of J_vap_x0 (bflux.dat; slidelib.collector_flux),
up to the current frame, and states the harvested share of the initial ice. The mean is weighted by time,
not by sample: the solver takes hundreds of tiny steps in the first day, and a sample mean counts the
start-up transient once per step (it gave a peak of 21558 instead of 7186 ug/m/day for the realistic pore,
configuration C1; the two agree to 0.1 % after day 2).
"""
from __future__ import annotations

import numpy as np

import slidelib as sl
from domain import Movie as DomainMovie
from domain import prepare  # noqa: F401  (build_media calls <kind>.prepare)

UNIT = 1e9 * sl.DAY                     # kg/s per m -> ug per m per day


class Movie(DomainMovie):
    def __init__(self, spec, run, prep, sigma):
        P = {**sl.LAYOUT["flux_panel"], **spec.get("flux_panel", {})}
        super().__init__(spec, run, prep, sigma, panel_height=P["height"])
        g = self.geom
        W, H = g["W"], g["H"]
        t, Jm, harv = sl.collector_flux(run, P["window_days"])
        self.t, self.J, self.harv = t, Jm * UNIT, harv
        ax_h = P["height"] - P["axes_bottom"] - P["axes_top_gap"] + sl.LAYOUT["domain"]["bottom_margin"]
        fax = self.fig.add_axes((g["axl"] / W, P["axes_bottom"] / H, g["pw"] / W, ax_h / H))
        fax.set_facecolor(sl.COLOR["background"])
        for side in ("top", "right"):
            fax.spines[side].set_visible(False)
        t_end = self.snaps[-1][0]
        shown = t <= t_end
        fax.set_xlim(0, t_end / sl.DAY)
        jmax, jmin = float(self.J[shown].max()), float(self.J[shown].min())
        fax.set_ylim(min(0.0, 1.1 * jmin), 1.15 * jmax)
        fax.tick_params(labelsize=sl.FONT["tick"])
        fax.set_xlabel(sl.LABEL["time_axis"], fontsize=sl.FONT["label"])
        fax.set_ylabel(sl.LABEL["flux_y"], fontsize=sl.FONT["label"])
        fax.yaxis.set_major_formatter(sl.plt.FuncFormatter(lambda v, _p: f"{v:,.0f}"))
        (self.fl_line,) = fax.plot([], [], color=sl.COLOR["accent"], lw=P["curve"])
        (self.fl_dot,) = fax.plot([], [], "o", ms=P["dot"], mfc=sl.COLOR["accent"], mec="white", mew=1.4)
        # the harvested share sits inside the axes, upper right: the flux has fallen there by then
        self.fl_txt = fax.text(0.99, 0.94, "", transform=fax.transAxes, ha="right", va="top",
                               fontsize=sl.FONT["label"])
        if P.get("side_label"):              # in the column left of the panel, as the domain's own label
            sl.text(self.fig, self.side_x / W, (P["axes_bottom"] + 0.5 * ax_h) / H, sl.LABEL["flux_side"],
                    ha="right", va="center", multialignment="right")
        else:
            fax.set_title(sl.LABEL["flux_title"], loc="left", fontsize=sl.FONT["label"], color=sl.COLOR["muted"],
                          pad=4)
        self.fax = fax
        self.flux_note = (f"flux panel: peak 1-day time-weighted mean {jmax:.4g} ug/m/day; harvested "
                          f"{100 * harv[np.searchsorted(t, t_end, side='right') - 1]:.2f} % by "
                          f"{t_end / sl.DAY:.1f} d")

    def draw(self, t, k):
        super().draw(t, k)
        i = max(1, int(np.searchsorted(self.t, t, side="right")))
        self.fl_line.set_data(self.t[:i] / sl.DAY, self.J[:i])
        self.fl_dot.set_data([self.t[i - 1] / sl.DAY], [self.J[i - 1]])
        self.fl_txt.set_text(sl.LABEL["harvested"] % (100 * self.harv[i - 1]))
