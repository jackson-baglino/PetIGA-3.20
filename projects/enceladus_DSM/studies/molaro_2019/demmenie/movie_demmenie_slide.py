#!/usr/bin/env python3
"""movie_demmenie_slide.py -- slide movie: two ice grains sintering at saturation.

    venv_enceladus/bin/python studies/molaro_2019/demmenie/movie_demmenie_slide.py <run dir>
        --out <file.mp4> [--fps 12] [--fade 1.0] [--crf 18] [--frame N ...] [--check FIGCHECK_DIR]

One frame per snapshot, 1920 x 1080, drawn with the manuscript Figure 4 tactics
(fig_demmenie.py --v4 --sig-gamma 3; plot_keff_snapshots._field / _colorbars):

  left   the grain pair, ROTATED 90 deg (the axis of the pair runs up the
         frame) so the curve gets the frame's width. The run is axisymmetric
         and covers one grain with a mirror plane at the contact, so the quarter
         is reflected about the axis and about the contact plane. Ice is
         cmocean 'ice' over the phase field itself (ice_alpha_cmap: phi mapped
         directly, transparent below 0.5); the air is the supersaturation over
         flat ice, sigma = rho_v / rho_vs(T) - 1, on cmocean 'balance' from
         sigma = 0 (white, saturation over flat ice) to the largest sigma in the
         shown air (red), PowerNorm gamma 3 as the manuscript so the depletion
         halo round the neck shows; below 0 (early frames, in the crevice) the
         bar extends in balance's blue. The neck width is drawn on the frame as
         an I-bar labelled w(t), from neck_width.csv (as pmv.neck_bar).
  right  neck width against time. Every frame shows the whole theory curve,
         the evaporation-condensation law w = C (t + t0)^(1/3) that Demmenie et
         al. (2025) test against (C, t0 fitted to this run, as Figure 4); the
         simulation is drawn up to the current frame. After the last snapshot
         the free fit C (t + t0)^a fades in with its exponent (Demmenie's
         measured range is a bullet on the slide, not in the movie), and the
         movie ENDS on that frame: PowerPoint holds a
         video's last frame until the slide advances (leave "Rewind after
         playing" off).

Fits come from analyze_demmenie.analyse (the code behind fits.txt and Figure 4),
the curve from neck_width.csv. Fields are the control-point .vts in
<run>/vtkOut, resampled linearly onto a uniform grid (their spacing is
0.21-0.29 um; the panel shows about 0.4 um per pixel). The colour scale is
fixed over the movie: the largest sigma in the shown air over all frames.

Frames are PNG, encoded with ffmpeg as H.264 yuv420p with +faststart, which
PowerPoint plays on Windows and macOS.
"""
from __future__ import annotations

import argparse
import glob
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import cmocean
import matplotlib.pyplot as plt
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize, PowerNorm

HERE = Path(__file__).resolve().parent
PP = HERE.parents[2] / "postprocess"
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(PP))
import plot_molaro_validation as pmv
import pplib
from analyze_demmenie import HOUR, _p3, _pl, analyse
from pplib import drop_ic, read_vts, step_of, step_times

# AGU deck background (BaglinoJackson_AGU2026_draft_v3.pptx, theme bg2); the
# manuscript's ink and line colours (plot_keff_snapshots, plot_molaro_validation).
BG, INK, MUTED = "#EEF2F5", "#1a1a1a", "#5c5c5c"
C_SIM, C_FIT, C_THEORY = pmv.C_T20, INK, pmv.C_T5
WANT = ("IcePhase", "VaporDensity", "Temperature")
SIG = pmv.SIGMA_SCALE                                   # sigma shown x 1e4, as the manuscript


def resample(F, x, y, xu, yu):
    """Bilinear resample of F[y, x] from the (nearly uniform) .vts grid onto xu, yu."""
    G = np.empty((len(y), len(xu)))
    for i in range(len(y)):
        G[i] = np.interp(xu, x, F[i])
    H = np.empty((len(yu), len(xu)))
    for j in range(len(xu)):
        H[:, j] = np.interp(yu, y, G[:, j])
    return H


def full_rotated(Q):
    """Quarter Q[r, z] (r >= 0, z >= 0) -> full section, rotated: rows z, columns r."""
    top = np.hstack([Q[:, :0:-1], Q])              # reflect across the contact plane z = 0
    full = np.vstack([top[:0:-1, :], top])         # reflect across the axis r = 0
    return full.T                                  # rows now run along z (up the frame)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run", type=Path)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--fps", type=float, default=12.0)
    ap.add_argument("--fade", type=float, default=1.0, help="seconds over which the fit fades in at the end")
    ap.add_argument("--crf", type=int, default=18, help="x264 quality (lower = larger, sharper)")
    ap.add_argument("--h", type=float, default=0.25, help="resampling grid spacing [um]")
    ap.add_argument("--zwin", type=float, default=178.0, help="half-length of the view along the pair axis [um]")
    ap.add_argument("--rwin", type=float, default=98.0, help="half-width of the view across the pair [um]")
    ap.add_argument("--sig-gamma", type=float, default=3.0, help="PowerNorm exponent (manuscript: 3)")
    ap.add_argument("--start-sample", type=int, default=2,
                    help="first neck_width.csv sample on the curve (Figure 4: 2, i.e. 1.04 h; samples 0-1 "
                         "span a gap the output does not resolve)")
    ap.add_argument("--relax-tau", type=float, default=11.0)
    ap.add_argument("--frame", type=int, nargs="+", default=None,
                    help="render only these frame indices to <out>_<k>.png (-1: the final, fitted frame)")
    ap.add_argument("--check", type=Path, default=None, metavar="FIGCHECK_DIR",
                    help="folder holding figcheck.py (lunar_cryosuction/postprocess): check the final frame "
                         "for overlaps and fonts below 7 pt at the width of a 16:9 slide (13.33 in), and stop")
    a = ap.parse_args()

    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
                         "mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic",
                         "mathtext.bf": "Arial:bold", "text.color": INK, "axes.labelcolor": INK,
                         "xtick.color": INK, "ytick.color": INK, "axes.edgecolor": INK})

    tmap = step_times(a.run)
    files = drop_ic(sorted(glob.glob(str(a.run / "vtkOut" / "solV_*.vts")), key=step_of), step_of, False, tmap)
    if not files:
        sys.exit(f"no solV_*.vts under {a.run}/vtkOut")
    A = analyse(a.run, a.relax_tau)
    fit, third = A["free"], A["third"]
    tc, wc = A["t"] / HOUR, A["w"]                       # neck_width.csv: h, um
    nk = np.genfromtxt(a.run / "neck_width.csv", delimiter=",", names=True)
    zc = nk["x_neck_m"] * 1e6                            # neck plane along the pair axis, um
    tf = np.array([tmap[step_of(f)] for f in files]) / HOUR
    kf = np.array([int(np.argmin(np.abs(tc - t))) for t in tf])
    if np.max(np.abs(tc[kf] - tf)) > 1e-3:              # 3.6 s
        sys.exit("a snapshot time is missing from neck_width.csv; re-run neck_width.py")
    print(f"fit a = {fit['a']:.3f} (C {fit['C']:.4g}, t0 {fit['t0'] / HOUR:.2f} h); "
          f"one-third: C {third['C']:.4g}, t0 {third['t0'] / HOUR:.2f} h, rms {third['rms']:.2f} %")

    # ---- read every frame once: uniform quarter grid, cached ---------------
    zu = np.arange(0.0, a.zwin + 1e-9, a.h)
    ru = np.arange(0.0, a.rwin + 1e-9, a.h)
    PHI, SGM, smax, smin = [], [], -np.inf, np.inf
    print(f"reading {len(files)} snapshots ({len(zu)} x {len(ru)} quarter grid, h = {a.h} um)")
    for k in range(len(files)):
        f, X, Y = read_vts(files[k], want=WANT)
        z, r = X[0, :] * 1e6, Y[:, 0] * 1e6
        phi = resample(f["IcePhase"], z, r, zu, ru)
        sig = resample(SIG * pplib.supersaturation(f["VaporDensity"], f["Temperature"]), z, r, zu, ru)
        PHI.append(full_rotated(phi).astype(np.float32))
        SGM.append(full_rotated(sig).astype(np.float32))
        air = sig[phi < 0.5]
        smax, smin = max(smax, float(air.max())), min(smin, float(air.min()))
        if k % 50 == 0:
            print(f"  {k}/{len(files)}  sigma x1e4 in the shown air: {air.min():+.4g} .. {air.max():+.4g}", flush=True)
    # Figure 4 (--v4 --sig-gamma 3), on balance: 0 (white) .. max (red), blue below 0.
    norm = PowerNorm(gamma=a.sig_gamma, vmin=0.0, vmax=smax) if a.sig_gamma != 1 else Normalize(0.0, smax)
    vapcm = pmv.centered_cmap(cmocean.cm.balance, norm).copy()
    vapcm.set_under(cmocean.cm.balance(0.1))
    icecm = pmv.ice_alpha_cmap()
    print(f"sigma x1e4 bar: 0 .. {smax:.4g} (gamma {a.sig_gamma:g}); all-frame min {smin:+.4g} drawn in the under colour")

    # ---- figure: 1920 x 1080 -------------------------------------------------
    DPI = 160
    W_in, H_in = 1920 / DPI, 1080 / DPI
    fig = plt.figure(figsize=(W_in, H_in), dpi=DPI, facecolor=BG)
    # grain panel: height sets width through the aspect (2 rwin : 2 zwin)
    gy0, gh = 0.045, 0.80
    gw = gh * H_in * (a.rwin / a.zwin) / W_in
    axg = fig.add_axes((0.03, gy0, gw, gh))
    cx0 = 0.03 + gw + 0.085
    axc = fig.add_axes((cx0, 0.12, 0.985 - cx0, 0.70))
    ext = (-a.rwin, a.rwin, -a.zwin, a.zwin)
    kw = dict(origin="lower", extent=ext, interpolation="antialiased", interpolation_stage="rgba")
    im_v = axg.imshow(SGM[0], cmap=vapcm, norm=norm, **kw)
    im_i = axg.imshow(PHI[0], cmap=icecm, vmin=0.0, vmax=1.0, **kw)
    axg.set_xlim(ext[0], ext[1]); axg.set_ylim(ext[2], ext[3]); axg.set_aspect("equal")
    axg.set_xticks([]); axg.set_yticks([])
    for sp in axg.spines.values():
        sp.set_linewidth(0.8); sp.set_color(MUTED)
    # scale bar, 50 um, bottom-left corner (air in every frame), as plot_keff_snapshots._scalebar
    x0, y0 = ext[0] + 7, ext[2] + 9
    for lw, c in ((5.0, "white"), (2.8, INK)):
        axg.plot([x0, x0 + 50], [y0, y0], color=c, lw=lw, solid_capstyle="butt", zorder=5)
    sb = axg.text(x0 + 25, y0 + 4, r"50 $\mu$m", ha="center", va="bottom", fontsize=13, color=INK, zorder=5)
    sb.set_bbox(dict(facecolor="white", alpha=0.75, lw=0, pad=1.0))
    sb.set_gid("overlap_ok")                                   # over the image on purpose: corner is air
    # w(t): an I-bar across the neck (horizontal here, the pair axis runs up), as pmv.neck_bar
    bar = axg.annotate("", xy=(0, 0), xytext=(0, 0), xycoords="data",
                       arrowprops=dict(arrowstyle="|-|, widthA=0.35, widthB=0.35", color=INK, lw=1.6,
                                       shrinkA=0, shrinkB=0), zorder=6)
    bar.set_gid("overlap_ok")
    blab = axg.annotate(r"$w(t)$", xy=(0, 0), xytext=(0, 5), textcoords="offset points",
                        ha="center", va="bottom", fontsize=17, color=INK, zorder=6)
    blab.set_gid("overlap_ok")                                 # inside the ice bridge, on purpose
    clock = fig.text(0.03 + gw / 2, gy0 + gh + 0.008, "", fontsize=18, color=INK, ha="center", va="bottom")

    # colour bars: one strip across the top, each labelled on its left (plot_keff_snapshots._colorbars)
    yb, hb = 0.94, 0.028
    cax_i = fig.add_axes((0.075, yb, 0.20, hb))
    cax_s = fig.add_axes((0.43, yb, 0.53, hb))
    cb = fig.colorbar(ScalarMappable(cmap=cmocean.cm.ice, norm=Normalize(0.0, 1.0)), cax=cax_i,
                      orientation="horizontal", ticks=[0.0, 0.5, 1.0], format="%g")
    cax_i.text(-0.05, 0.5, r"$\phi_i$", transform=cax_i.transAxes, ha="right", va="center", fontsize=17)
    cb = [cb, fig.colorbar(ScalarMappable(cmap=vapcm, norm=norm), cax=cax_s, orientation="horizontal",
                           extend="min", extendfrac=0.03)]
    sig_ticks = [v for v in (0.0, 0.1, 0.15, 0.2) if v < 0.93 * smax] + [smax]
    cb[1].set_ticks(sig_ticks)
    cb[1].set_ticklabels([f"{v:.2g}" for v in sig_ticks])
    cax_s.text(-0.04, 0.5, r"$\sigma$ [$\times10^{-4}$]", transform=cax_s.transAxes, ha="right",
               va="center", fontsize=17)
    for c in cb:
        c.ax.tick_params(labelsize=14, width=0.8, length=4, pad=2)
        c.outline.set_linewidth(0.8)

    # ---- right: neck width ---------------------------------------------------
    axc.patch.set_alpha(0.0)
    for sp in ("top", "right"):
        axc.spines[sp].set_visible(False)
    axc.tick_params(labelsize=16, width=0.8, length=5)
    axc.set_xlim(0, tc[-1] * 1.03); axc.set_ylim(0, 70)
    axc.set_xlabel("Time [h]", fontsize=18); axc.set_ylabel(r"$w$  [$\mu$m]", fontsize=18)
    tt = np.linspace(A["tk"][0], A["tk"][-1], 400)
    (th_ln,) = axc.plot(tt / HOUR, _p3(tt, third["C"], third["t0"]), color=C_THEORY, lw=2.6, ls=pmv.ALT_LS,
                        dash_capstyle="round", zorder=2,
                        label=r"theory,  $C\,(t+t_0)^{1/3}$  (Demmenie et al. 2025)")
    (sim_ln,) = axc.plot([], [], "-", lw=3.4, color=C_SIM, zorder=3, solid_capstyle="round", label="simulation")
    (dot,) = axc.plot([], [], "o", ms=10, mfc=C_SIM, mec="white", mew=1.8, zorder=5)
    (fit_ln,) = axc.plot(tt / HOUR, _pl(tt, fit["C"], fit["t0"], fit["a"]), color=C_FIT, lw=2.0, ls=pmv.FIT_LS,
                         dash_capstyle="round", zorder=4, alpha=0.0,
                         label=rf"fit,  $C\,(t+t_0)^{{a}}$,  $a = {fit['a']:.2f}$")
    leg_kw = dict(fontsize=16, frameon=False, handlelength=2.6, handletextpad=0.6, loc="lower right")
    leg = [axc.legend(handles=[sim_ln, th_ln], **leg_kw)]

    i0 = a.start_sample

    def draw(k, fade=0.0):
        im_v.set_data(SGM[k]); im_i.set_data(PHI[k])
        j = kf[k]
        w = wc[j]
        if w > 8.0:                                     # a readable neck only (Figure 4 draws visible ones)
            bar.xy, bar.xyann = (w / 2, zc[j]), (-w / 2, zc[j])
            blab.xy = (0.0, zc[j])
            bar.set_visible(True); blab.set_visible(True)
        else:
            bar.set_visible(False); blab.set_visible(False)
        if j >= i0:
            sim_ln.set_data(tc[i0: j + 1], wc[i0: j + 1])
            dot.set_data([tc[j]], [wc[j]])
        else:
            sim_ln.set_data([], []); dot.set_data([], [])
        clock.set_text(f"t = {tf[k]:.0f} h" if tf[k] >= 1 else "t = 0 h")
        fit_ln.set_alpha(fade)
        if fade > 0 and len(leg[0].get_texts()) == 2:
            leg[0].remove()
            leg[0] = axc.legend(handles=[sim_ln, th_ln, fit_ln], **leg_kw)
        if len(leg[0].get_texts()) == 3:
            leg[0].legend_handles[2].set_alpha(fade)
            leg[0].get_texts()[2].set_alpha(fade)

    last = len(files) - 1
    if a.check is not None:
        sys.path.insert(0, str(a.check))
        from figcheck import check_figure
        draw(last, 1.0)
        fig.canvas.draw()
        probs = check_figure(fig, min_pt=7.0, placed_width_in=13.333)
        print("figcheck (final frame, placed 13.33 in wide):", "PASS" if not probs else "")
        for q in probs:
            print("  ", q)
        sys.exit(1 if probs else 0)

    if a.frame is not None:
        for k in a.frame:
            kk = last if k < 0 else k
            draw(kk, 1.0 if k < 0 else 0.0)
            out = a.out.with_name(f"{a.out.stem}_{'final' if k < 0 else f'{k:03d}'}.png")
            fig.savefig(out, dpi=DPI, facecolor=BG)
            print(f"preview -> {out}")
        return

    tmp = Path(tempfile.mkdtemp(prefix="demmenie_movie_"))
    try:
        n = 0
        for k in range(len(files)):
            draw(k)
            fig.savefig(tmp / f"f{n:04d}.png", dpi=DPI, facecolor=BG); n += 1
        nf = max(1, int(round(a.fade * a.fps)))
        for q in range(1, nf + 1):                      # the fit fades in on the last snapshot
            draw(last, q / nf)
            fig.savefig(tmp / f"f{n:04d}.png", dpi=DPI, facecolor=BG); n += 1
        print(f"encoding {n} frames at {a.fps:g} fps ({len(files)} snapshots + {nf} fade-in)")
        a.out.parent.mkdir(parents=True, exist_ok=True)
        cmd = ["ffmpeg", "-y", "-loglevel", "error", "-framerate", f"{a.fps:g}", "-i", str(tmp / "f%04d.png"),
               # RGB -> BT.709 limited range, tagged, so players decode the deck's background colour
               # back to within a level or two instead of guessing the matrix (untagged: BT.601 shift)
               "-vf", "scale=out_color_matrix=bt709:out_range=tv,format=yuv420p",
               "-colorspace", "bt709", "-color_primaries", "bt709", "-color_trc", "bt709", "-color_range", "tv",
               "-c:v", "libx264", "-x264-params", "colorprim=bt709:transfer=bt709:colormatrix=bt709",
               "-preset", "slow", "-crf", str(a.crf),
               "-profile:v", "high", "-tune", "animation", "-r", "30", "-movflags", "+faststart", str(a.out)]
        subprocess.run(cmd, check=True)
        shutil.copy(tmp / f"f{n - 1:04d}.png", a.out.with_name(a.out.stem + "_lastframe.png"))
        # poster for PowerPoint: the first frame as a correct BT.709 decoder returns it (zscale; the
        # default swscale decode is 2-3 levels dark and would show as a box on the slide background)
        subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-i", str(a.out), "-frames:v", "1", "-vf",
                        "zscale=matrixin=709:rangein=limited:range=full,format=rgb24",
                        str(a.out.with_name(a.out.stem + "_poster.png"))], check=True)
    finally:
        shutil.rmtree(tmp)
    print(f"movie -> {a.out}  ({a.out.stat().st_size / 1e6:.1f} MB)")


if __name__ == "__main__":
    main()
