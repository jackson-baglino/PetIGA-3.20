"""grain_pair -- the grain-pair sintering movie (Demmenie validation, an enceladus_DSM run).

Left: the mirrored cross-section of the pair, rotated so the pair axis runs up the frame, ice over the
supersaturation, a w(t) bar across the neck and a scale bar. Right: the neck width against time, drawn up
to the current frame, with the one-third law of Demmenie et al. (2025); after the last snapshot the free fit
C (t + t0)^a fades in. The data come from grain_pair_export.py, run in the Enceladus venv (its analysis code
cannot share a process with the lunar pplib).
"""
from __future__ import annotations

import subprocess
import tempfile
from pathlib import Path

import numpy as np

import slidelib as sl

ENC_PY = Path("/Users/jacksonbaglino/PetIGA-3.20/projects/enceladus_DSM/venv_enceladus/bin/python")
EXPORT = Path(__file__).resolve().parent / "grain_pair_export.py"
G = sl.LAYOUT["grain_pair"]
LB = sl.LABEL["grain_pair"]


def full_rotated(Q):
    """Quarter Q[r, z] (r >= 0, z >= 0) -> full section, rotated: rows z, columns r (movie_demmenie_slide)."""
    top = np.hstack([Q[:, :0:-1], Q])
    full = np.vstack([top[:0:-1, :], top])
    return full.T


def prepare(spec, run):
    """Export the run (Enceladus venv) and plan the frames: every snapshot from the opening frame, evenly in
    time as the other movies, then fade_seconds holding the last snapshot while the fit fades in."""
    vdir = Path(run, "vtkOut")
    if not vdir.exists():
        raise SystemExit(f"grain_pair: {vdir} is not reachable (external drive not mounted?)")
    tmp = Path(tempfile.mkdtemp(prefix="grain_pair_"))
    out = tmp / "export.npz"
    subprocess.run([str(ENC_PY), str(EXPORT), str(run), str(out), "--h", str(G["export_h_um"]),
                    "--zwin", str(G["zwin_um"]), "--rwin", str(G["rwin_um"]),
                    "--open-t-min", str(sl.TIME["open_t_min_s"])], check=True)
    d = dict(np.load(out))
    out.unlink()
    tmp.rmdir()
    snaps = [(float(t), k) for k, t in enumerate(d["t"])]
    tf, idx = sl.frame_plan(snaps, spec.get("max_seconds", sl.VIDEO["max_seconds"]))
    return d, tf, idx


def sigma_samples(prep):
    """|sigma| in the shown air (phi_i < 0.5) of every snapshot the movie shows."""
    d, _, idx = prep
    rng = np.random.default_rng(0)
    out = []
    for k in np.unique(idx):
        s = np.abs(d["sigma"][k].astype(np.float64))[d["phi"][k] < 0.5]
        out.append(rng.choice(s, min(s.size, 40000), replace=False) if s.size else s)
    return np.concatenate(out)


class Movie:
    def __init__(self, spec, run, prep, sigma):
        d, self.tf, self.idx = prep
        self.d = d
        norm, e, clipped = sigma
        self.norm, self.e = norm, e
        Ts = np.unique(d["T_faces"])
        if len(Ts) != 1:
            raise SystemExit(f"grain_pair: outer faces at {Ts} C; the header handles one temperature")
        if abs(float(d["h_wall"]) - 1.0) > 1e-4:
            raise SystemExit(f"grain_pair: wall humidity {float(d['h_wall'])}, not saturated; relabel")
        self.cond = {"T0": float(Ts[0]), "G": 0.0}
        L = sl.LAYOUT["domain"]

        fig = sl.new_frame(placed_width_in=spec.get("placed_width_in"), px=spec.get("frame_px"))
        W, H = fig.get_size_inches()
        self.fig = fig
        # ---- top strip and header, as the domain movies --------------------------------------------
        self.clock = sl.top_strip(fig, H - 0.5 * L["top_strip"], norm, e, clipped)
        yh = H - L["top_strip"] - 0.5 * L["header"]
        sl.text(fig, G["margin_left"] / W, yh / H, sl.LABEL["header_isothermal"] % sl._num(round(Ts[0], 3)),
                ha="left", va="center")
        sl.text(fig, (W - L["margin_right"]) / W, yh / H, LB["outer"], ha="right", va="center")

        # ---- section --------------------------------------------------------------------------------
        top = H - L["top_strip"] - L["header"] - G["panel_top_gap"]
        gh = top - G["panel_bottom"]
        gw = gh * G["rwin_um"] / G["zwin_um"]
        axg = fig.add_axes((G["margin_left"] / W, G["panel_bottom"] / H, gw / W, gh / H))
        ext = (-G["rwin_um"], G["rwin_um"], -G["zwin_um"], G["zwin_um"])
        self.im = axg.imshow(np.zeros((2, 2, 3)), origin="lower", extent=ext, interpolation="antialiased",
                             interpolation_stage="rgba")
        axg.set_xlim(ext[0], ext[1])
        axg.set_ylim(ext[2], ext[3])
        axg.set_aspect("equal")
        axg.set_xticks([])
        axg.set_yticks([])
        for sp in axg.spines.values():
            sp.set_linewidth(sl.LINE["bar_outline"])
            sp.set_color(sl.COLOR["muted"])
        x0, y0 = ext[0] + 7, ext[2] + 9
        L_sb = G["scalebar_um"]
        for lw, c in ((5.0, "white"), (2.8, sl.COLOR["ink"])):
            axg.plot([x0, x0 + L_sb], [y0, y0], color=c, lw=lw, solid_capstyle="butt", zorder=5)
        sb = axg.text(x0 + L_sb / 2, y0 + 4, LB["scalebar"] % L_sb, ha="center", va="bottom",
                      fontsize=sl.FONT["tick"], zorder=5)
        sb.set_bbox(dict(facecolor="white", alpha=0.75, lw=0, pad=1.0))
        sb.set_gid("overlap_ok")                     # over the image on purpose: that corner is air
        self.bar = axg.annotate("", xy=(0, 0), xytext=(0, 0), xycoords="data",
                                arrowprops=dict(arrowstyle="|-|, widthA=0.35, widthB=0.35", color=sl.COLOR["ink"],
                                                lw=1.6, shrinkA=0, shrinkB=0), zorder=6)
        self.bar.set_gid("overlap_ok")
        # the label sits just outside the neck, on a light box, so it reads from the first frame (user,
        # 2026-12-04: label w(t) on the first frame), when the neck is only a few um wide
        self.blab = axg.annotate(LB["neck_bar"], xy=(0, 0), xytext=(6, 0), textcoords="offset points",
                                 ha="left", va="center", fontsize=sl.FONT["label"], zorder=6)
        self.blab.set_bbox(dict(facecolor="white", alpha=0.8, lw=0, pad=1.5))
        self.blab.set_gid("overlap_ok")              # over the image on purpose, beside the neck

        # ---- neck width curve -----------------------------------------------------------------------
        cx0 = G["margin_left"] + gw + G["gap"]
        cw = W - cx0 - G["curve_right"]
        ch = top - G["curve_top_gap"] - G["curve_bottom"]
        axc = fig.add_axes((cx0 / W, G["curve_bottom"] / H, cw / W, ch / H))
        axc.patch.set_alpha(0.0)
        for side in ("top", "right"):
            axc.spines[side].set_visible(False)
        axc.tick_params(labelsize=sl.FONT["tick"])
        day = sl.DAY
        tc, wc = d["tc"], d["wc"]
        axc.set_xlim(0, tc[-1] / day * 1.03)
        axc.set_ylim(0, G["curve_headroom"] * max(float(wc.max()), float(d["w_fit"].max())))
        axc.set_xlabel(sl.LABEL["time_axis"], fontsize=sl.FONT["label"])
        axc.set_ylabel(LB["neck_y"], fontsize=sl.FONT["label"])
        tt = d["tt"] / day
        (th,) = axc.plot(tt, d["w_third"], color=sl.COLOR["muted"], lw=G["curve_theory"], ls=(0, (5, 3)),
                         dash_capstyle="round", zorder=2, label=LB["theory"])
        (self.sim,) = axc.plot([], [], "-", color=sl.COLOR["accent"], lw=G["curve_sim"], zorder=3,
                               solid_capstyle="round", label=LB["sim"])
        (self.dot,) = axc.plot([], [], "o", ms=G["dot"], mfc=sl.COLOR["accent"], mec="white", mew=1.8, zorder=5)
        (self.fit,) = axc.plot(tt, d["w_fit"], color=sl.COLOR["ink"], lw=G["curve_fit"], ls=(0, (1.5, 2.5)),
                               dash_capstyle="round", zorder=4, alpha=0.0, label=LB["fit"] % float(d["fit_a"]))
        self.leg = axc.legend(handles=[self.sim, th, self.fit], fontsize=sl.FONT["tick"], frameon=False,
                              loc="lower right", handlelength=2.6, labelspacing=0.3, borderaxespad=0.2)
        self.leg.legend_handles[2].set_alpha(0.0)
        self.leg.get_texts()[2].set_alpha(0.0)
        self.axc, self.axg = axc, axg

        # ---- frames: snapshots, then the fade -------------------------------------------------------
        nfade = int(round(G["fade_seconds"] * sl.VIDEO["fps"]))
        last = len(d["t"]) - 1
        self._frames = [(t, int(k), 0.0) for t, k in zip(self.tf, self.idx)]
        self._frames += [(float(d["t"][last]), last, (q + 1) / nfade) for q in range(nfade)]
        self._k = None

    def frames(self):
        return self._frames

    def draw(self, t, k, fade=0.0):
        d = self.d
        if self._k != k:
            phi = full_rotated(d["phi"][k].astype(np.float32))
            sig = full_rotated(d["sigma"][k].astype(np.float32))
            self.im.set_data(sl.compose(phi, sig, self.norm, self.e, np.ones(phi.shape, bool)))
            j = int(d["kf"][k])
            w, zc = float(d["wc"][j]), float(d["zc"][j])
            show = w > G["neck_bar_min_um"]
            if show:
                self.bar.xy, self.bar.xyann = (w / 2, zc), (-w / 2, zc)
                self.blab.xy = (w / 2, zc)
            self.bar.set_visible(show)
            self.blab.set_visible(show)
            i0 = G["start_sample"]
            if j >= i0:
                self.sim.set_data(d["tc"][i0: j + 1] / sl.DAY, d["wc"][i0: j + 1])
                self.dot.set_data([d["tc"][j] / sl.DAY], [d["wc"][j]])
            else:
                self.sim.set_data([], [])
                self.dot.set_data([], [])
            self._k = k
        self.fit.set_alpha(fade)
        self.leg.legend_handles[2].set_alpha(fade)
        self.leg.get_texts()[2].set_alpha(fade)
        self.clock.set_text(sl.stamp(t))
