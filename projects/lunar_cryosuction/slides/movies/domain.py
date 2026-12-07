"""domain -- a slide movie of one 2D run: ice over the vapor supersaturation in the whole domain.

Frame, top to bottom (sizes from [layout.domain] of slide_rules.toml):
  * ice swatch, sigma bar, time stamp;
  * the temperature header ('T_0 = -20 C, G = 0.8 K/m' or 'T_0 = -20 C, isothermal') and, when no face
    fixes the vapor, 'sealed: no vapor in or out';
  * end-face roles above the panel: 'warm side' / 'cold side' for a gradient, or the registry's names
    ('collector', 'reservoir'), with the vapor condition of a face that fixes it; the top face's own
    condition when it is not a wall;
  * the domain, regolith beyond the wall faces with the wall label written on the band;
  * dimension arrows.
No temperature is printed per face (user, 2026-12-03): weak gradients need many digits to differ.
"""
from __future__ import annotations

import numpy as np

import slidelib as sl
from pplib import RHO_AIR_DEFAULT, opt_float, read_opts, read_vts, supersaturation


def prepare(spec, run):
    """(snaps, frame times, frame snapshot index, rho_air): what the sigma limit and the movie need."""
    snaps = sl.opening_snapshots(run, spec.get("t_end_days"))
    tf, idx = sl.frame_plan(snaps, spec.get("max_seconds", sl.VIDEO["max_seconds"]))
    opts = read_opts(run)
    rho_air = float(opt_float(opts, "-rho_air", RHO_AIR_DEFAULT) or RHO_AIR_DEFAULT)
    return snaps, tf, idx, rho_air


class Movie:
    def __init__(self, spec, run, prep, sigma, panel_height=0.0, fig=None, region=None, keys=True,
                 compact=False, own_clock=False):
        """panel_height [in]: room kept under the domain for a curve panel (domain_flux).
        fig, region: draw into a shared frame, inside the horizontal strip region = (left, width) [in]
        (domain_pair); keys: draw the ice swatch, sigma bar and clock (once per frame; the registry's
        "keys": false leaves them to the other movie of a slide that shares the sigma scale); compact: 'closed
        box' leads the header instead of the sealed line at its right (narrow panels); own_clock: this
        panel's time stamp at the right of its header (side-by-side runs on different time bases)."""
        self.snaps, self.tf, self.idx, self.rho_air = prep
        norm, e, clipped = sigma
        self.norm, self.e = norm, e
        L = {**sl.LAYOUT["domain"], **spec.get("layout", {})}      # a movie may tighten the layout (registry)
        walls = list(spec.get("walls", []))
        names = spec.get("names", {})

        f0, X, Y = read_vts(self.snaps[0][1], want=("IcePhase",))
        X, Y = X * 1e6, Y * 1e6                                   # um
        x0, x1, y0, y1 = X.min(), X.max(), Y.min(), Y.max()
        Lx, Ly = x1 - x0, y1 - y0
        cond = sl.conditions(run, Lx * 1e-6, walls)
        self.cond = cond

        # ---- layout [in] ---------------------------------------------------------------------------
        fig = fig or sl.new_frame(placed_width_in=spec.get("placed_width_in"), px=spec.get("frame_px"))
        compact = compact or spec.get("compact", False)
        own_clock = own_clock or spec.get("own_clock", False)
        keys = keys and spec.get("keys", True)     # false: the slide shows the keys once, on its other movie
        Wf, H = fig.get_size_inches()
        xl, W = region if region else (0.0, Wf)
        dpi = fig.dpi
        band_in = L["regolith_band"]
        nw = len(walls)
        fixed_h = L["top_strip"] + L["header"] + L["face_labels"] + L["below"] + L["bottom_margin"] + panel_height
        lc = L.get("label_col", 0.0)          # a column left of the domain for side labels (registry "side_labels")
        pw = W - lc - L["margin_left"] - L["margin_right"]
        ph = pw * Ly / Lx + band_in * nw
        if ph > H - fixed_h:                                      # too tall: shrink to the height
            ph = H - fixed_h
            pw = (ph - band_in * nw) * Lx / Ly
        band = band_in * Lx / pw                                  # band thickness in um
        vy0 = y0 - (band if "bottom" in walls else 0.0)
        vy1 = y1 + (band if "top" in walls else 0.0)
        # the header, face labels, domain and dimension arrow move as one block, centered in the space
        # under the top strip (and above a panel), so the header stays next to the domain it describes
        spare = H - fixed_h - ph
        axl = xl + lc + L["margin_left"] + 0.5 * (W - lc - L["margin_left"] - L["margin_right"] - pw)
        axb = L["bottom_margin"] + panel_height + L["below"] + 0.5 * spare
        self.geom = dict(W=W, H=H, axl=axl, axb=axb, pw=pw, ph=ph)
        ax = fig.add_axes((axl / Wf, axb / H, pw / Wf, ph / H))
        ax.set_xlim(x0, x1)
        ax.set_ylim(vy0, vy1)
        ax.set_aspect("equal")
        ax.axis("off")
        ax.set_xticks([])
        ax.set_yticks([])
        self.fig, self.ax = fig, ax

        # ---- pixels --------------------------------------------------------------------------------
        self.pm = sl.PixelMap(X, Y, (x0, x1, vy0, vy1), int(round(pw * dpi)), int(round(ph * dpi)))
        self.im = ax.imshow(np.zeros(self.pm.shape + (3,)), origin="lower", extent=(x0, x1, vy0, vy1),
                            interpolation="none", zorder=1)
        self.cont = None

        # ---- faces ---------------------------------------------------------------------------------
        sl.face_lines(ax, X, Y, cond, walls)

        def wall_label(f):
            s = sl.LABEL["regolith"] % round(cond["wall_theta"][f])
            if cond["G"] != 0.0 and f in cond["insulated"]:
                s += ", " + sl.LABEL["insulated"]
            return s
        sl.regolith_bands(ax, X, Y, walls, band, wall_label)

        # narrow side-by-side panels: a vapor condition shared by both ends is written once, on the top band
        shared = cond["vapor"].get("left")
        shared = shared if (compact and shared and shared == cond["vapor"].get("right") and "top" in walls) else None
        if shared:
            t = ax.text(0.5 * (x0 + x1), y1 + 0.5 * band, sl.LABEL["both_ends"] % shared, ha="center",
                        va="center", fontsize=sl.FONT["label"], color=sl.COLOR["ink"], zorder=5)
            t.set_gid("overlap_ok")                  # written on its own band on purpose

        def own_label(f, own):
            """A movie's own wording; {role} and {vapor} filled from the run."""
            role = "" if cond["G"] == 0.0 else (sl.LABEL["warm"] if f == cond["warm"] else sl.LABEL["cold"])
            return own.format(role=role, vapor=cond["vapor"].get(f, ""))

        side = spec.get("side_labels", {})
        self.side_x = xl + lc                # right edge of the side-label column [in]

        def end_label(f):
            if f in side:                    # written beside the domain instead (user, 2026-12-07)
                return ""
            own = spec.get("end_labels", {}).get(f)
            if own:
                return own_label(f, own)
            parts = []
            if names.get(f):
                parts.append(names[f])
            if cond["G"] != 0.0:
                parts.append(sl.LABEL["warm"] if f == cond["warm"] else sl.LABEL["cold"])
            if f in cond["vapor"] and not shared:
                parts.append(cond["vapor"][f])
            return ", ".join(parts)
        yl = (axb + ph + 0.10) / H
        if "left" in side:                   # the left end's label in the column left of the domain
            sl.text(fig, self.side_x / Wf, (axb + 0.5 * ph) / H, own_label("left", side["left"]), ha="right",
                    va="center", multialignment="right")
        sl.text(fig, axl / Wf, yl, end_label("left"), ha="left", va="bottom")
        sl.text(fig, (axl + pw) / Wf, yl, end_label("right"), ha="right", va="bottom")
        # "sealed_on_top": a closed box says so on its open top face, not in the header (narrow movies with their
        # own clock in the header row)
        sealed_top = spec.get("sealed_on_top", False) and cond["sealed_all"] and "top" not in walls
        if "top" not in walls:
            top = []
            if cond["G"] != 0.0 and "top" in cond["insulated"]:
                top.append(sl.LABEL["insulated"])
            if "top" in cond["vapor"]:
                top.append(cond["vapor"]["top"])
            if sealed_top:
                top.append(sl.LABEL["sealed_short"] if top else sl.LABEL["sealed"])
            sl.text(fig, (axl + pw / 2) / Wf, yl, ", ".join(top), ha="center", va="bottom")

        # ---- header, keys, clock -------------------------------------------------------------------
        yh = (axb + ph + L["face_labels"] + 0.5 * L["header"]) / H
        header = cond["header"]
        if compact and cond["sealed_all"] and not sealed_top:
            header = sl.LABEL["closed_box"] + ",  " + header
        hx = xl + L["header_x"] if "header_x" in L else axl     # a movie may start its header left of the domain
        sl.text(fig, hx / Wf, yh, header, ha="left", va="center")
        if cond["sealed_all"] and not compact:
            sl.text(fig, (axl + pw) / Wf, yh, sl.LABEL["sealed"], ha="right", va="center")
        self.clock = None
        if own_clock:
            self.clock = sl.text(fig, (axl + pw) / Wf, yh, "", ha="right", va="center")
        if keys:
            clk = sl.top_strip(fig, H - 0.5 * L["top_strip"], norm, e, clipped, with_clock=not own_clock)
            if not own_clock:
                self.clock = clk
        elif not own_clock:                          # no keys on this movie, but its clock where the keys' is
            self.clock = sl.clock(fig, (Wf - sl.LAYOUT["domain"]["margin_right"]) / Wf,
                                  (H - 0.5 * L["top_strip"]) / H)

        # ---- dimensions ----------------------------------------------------------------------------
        yb0 = (axb + (y0 - vy0) / (vy1 - vy0) * ph) / H
        yb1 = (axb + (y1 - vy0) / (vy1 - vy0) * ph) / H
        sl.dimensions(fig, axl, axb, pw, ph, Wf, H, Lx, Ly, yb0, yb1)
        self._cache = (None, None)

    def frames(self):
        """[(t_frame, snapshot index)] in order."""
        return list(zip(self.tf, self.idx))

    def draw(self, t, k):
        if self._cache[0] != k:
            f, _, _ = read_vts(self.snaps[k][1], want=("IcePhase", "VaporDensity", "Temperature"))
            p = np.nan_to_num(self.pm(np.clip(f["IcePhase"], 0, 1)))
            s = np.nan_to_num(self.pm(supersaturation(f["VaporDensity"], f["Temperature"], self.rho_air)))
            self.im.set_data(sl.compose(p, s, self.norm, self.e, self.pm.mask))
            if self.cont is not None:
                self.cont.remove()
            self.cont = self.ax.contour(self.pm.px, self.pm.py, np.where(self.pm.mask, p, 0.0), levels=[0.5],
                                        colors=sl.COLOR["ink"], linewidths=sl.LINE["interface"], zorder=3)
            self._cache = (k, None)
        if self.clock is not None:
            self.clock.set_text(sl.stamp(t))
