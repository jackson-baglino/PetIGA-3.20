#!/usr/bin/env python3
"""movie_demmenie_slide.py -- slide movie: two ice grains sintering at saturation.

    venv_enceladus/bin/python studies/molaro_2019/demmenie/movie_demmenie_slide.py <run dir>
        --out <file.mp4> [--fps 12] [--hold 2.5] [--crf 18] [--frame N] [--relax-tau 11]

One frame per snapshot, 1920 x 1080, two panels:

  left   the 2D cross-section of the grain pair. The run is axisymmetric (r-z)
         and covers one grain with a mirror plane at the contact (x = 0), so the
         quarter domain is reflected about the axis (r = 0) AND about the
         contact plane to show both grains whole. Ice is cmocean 'ice'; the air
         is coloured with cmocean 'balance' by the vapour saturation relative
         to the grains, rho_v / rho_v,eq - 1, where rho_v,eq = h rho_vs(T) and
         h = -humidity = 1 + 2 d0/R is the run's imposed vapour, saturated over
         the grains' own curvature. Pale is that imposed saturation, blue the
         vapour drawn down around the neck, red above it. Relative to flat ice
         (sigma = rho_v/rho_vs - 1) the whole air sits at +2 d0/R = 2.4e-5 and
         the frame reads as one flat red; the reference is a choice of colour
         scale only.
  right  neck width against time, drawn up to the current frame. The fitted
         exponent and Demmenie et al. (2025)'s measured range are printed on
         it. They come from analyze_demmenie.analyse, the same code as
         fits.txt and manuscript Figure 4, so the movie cannot disagree with them.

The curve is neck_width.csv (postprocess/neck_width.py), the series the fits use.

Fields are the control-point .vts in <run>/vtkOut, resampled (linearly) onto a
uniform grid so the frame can be drawn as an image; the grid of the .vts is
nearly uniform already (0.21-0.29 um spacing). The colour scale is fixed over
the whole movie (percentiles of sigma in the air of the window, all frames).

Frames are written as PNG and encoded with ffmpeg (H.264, yuv420p, +faststart),
which PowerPoint plays on Windows and macOS.
"""
from __future__ import annotations

import argparse
import glob
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
import cmocean

HERE = Path(__file__).resolve().parent
PP = HERE.parents[2] / "postprocess"
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(PP))
import pplib  # noqa: E402
from pplib import read_vts, step_of, step_times, drop_ic  # noqa: E402
from make_neck_movie import centered_cmap  # noqa: E402
from analyze_demmenie import analyse, DEMMENIE, HOUR  # noqa: E402

# AGU deck theme (BaglinoJackson_AGU2026_draft_v3.pptx, theme1.xml): background
# bg2, text dk1, accent maroon.
BG, INK, MUTED, ACCENT, TRACE = "#EEF2F5", "#1C2229", "#66707C", "#8A1F2E", "#3F5F7A"
WANT = ("IcePhase", "VaporDensity", "Temperature")
SIG = 1e5                       # saturation is shown in units of 1e-5


def resample(F, x, y, xu, yu):
    """Bilinear resample of F[y, x] from the (nearly uniform) .vts grid onto xu, yu."""
    G = np.empty((len(y), len(xu)))
    for i in range(len(y)):
        G[i] = np.interp(xu, x, F[i])
    H = np.empty((len(yu), len(xu)))
    for j in range(len(xu)):
        H[:, j] = np.interp(yu, y, G[:, j])
    return H


def mirror4(Q):
    """Quarter (r >= 0, x >= 0) -> full cross-section, reflected about both axes."""
    top = np.hstack([Q[:, :0:-1], Q])
    return np.vstack([top[:0:-1, :], top])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run", type=Path)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--fps", type=float, default=12.0)
    ap.add_argument("--hold", type=float, default=2.5, help="seconds the last frame is held")
    ap.add_argument("--crf", type=int, default=18, help="x264 quality (lower = larger, sharper)")
    ap.add_argument("--h", type=float, default=0.25, help="resampling grid spacing [um]")
    ap.add_argument("--xwin", type=float, default=184.0, help="half-width of the view along x [um]")
    ap.add_argument("--rwin", type=float, default=100.0, help="half-height of the view along r [um]")
    ap.add_argument("--clip", type=float, default=0.5, help="percentile trimmed off each end of sigma")
    ap.add_argument("--relax-tau", type=float, default=11.0)
    ap.add_argument("--check", type=Path, default=None, metavar="FIGCHECK_DIR",
                    help="folder holding figcheck.py (lunar_cryosuction/postprocess): check the last frame for "
                         "overlaps and fonts below 7 pt, at the width of a 16:9 slide (13.33 in), and stop")
    ap.add_argument("--frame", type=int, nargs="+", default=None,
                    help="render only these frame indices to <out>_<k>.png (all frames are still read for the scale)")
    a = ap.parse_args()

    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
                         "mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic",
                         "mathtext.bf": "Arial:bold", "text.color": INK, "axes.labelcolor": INK,
                         "xtick.color": INK, "ytick.color": INK, "axes.edgecolor": INK})

    h_run = float(pplib.read_opts(str(a.run))["-humidity"])
    print(f"-humidity = {h_run:.7f}: colour = rho_v / ({h_run:.7f} rho_vs) - 1")
    tmap = step_times(a.run)
    files = drop_ic(sorted(glob.glob(str(a.run / "vtkOut" / "solV_*.vts")), key=step_of), step_of, False, tmap)
    if not files:
        sys.exit(f"no solV_*.vts under {a.run}/vtkOut")
    A = analyse(a.run, a.relax_tau)
    fit = A["free"]
    tc, wc = A["t"] / HOUR, A["w"]                       # neck_width.csv: h, um
    tf = np.array([tmap[step_of(f)] for f in files]) / HOUR
    # each frame's neck width, from neck_width.csv at the frame's own time
    kf = np.array([int(np.argmin(np.abs(tc - t))) for t in tf])
    if np.max(np.abs(tc[kf] - tf)) > 1e-3:              # 3.6 s
        sys.exit("a snapshot time is missing from neck_width.csv; re-run neck_width.py")

    # ---- read every frame once: uniform quarter grid, cached -----------------
    xu = np.arange(0.0, a.xwin + 1e-9, a.h)
    yu = np.arange(0.0, a.rwin + 1e-9, a.h)
    PHI, SGM = [], []
    lo, hi = [], []
    print(f"reading {len(files)} snapshots ({len(xu)} x {len(yu)} quarter grid, h = {a.h} um)")
    for k in range(len(files)):
        f, X, Y = read_vts(files[k], want=WANT)
        x, y = X[0, :] * 1e6, Y[:, 0] * 1e6
        phi = resample(f["IcePhase"], x, y, xu, yu)
        sflat = pplib.supersaturation(f["VaporDensity"], f["Temperature"])    # over flat ice
        sig = resample(SIG * ((1.0 + sflat) / h_run - 1.0), x, y, xu, yu)
        PHI.append(phi.astype(np.float32)); SGM.append(sig.astype(np.float32))
        air = sig[phi < 0.05]
        p0, p1 = np.percentile(air, [a.clip, 100 - a.clip])
        lo.append(p0); hi.append(p1)
        if k % 25 == 0:
            print(f"  {k}/{len(files)}  saturation x1e5 in air: {air.min():+.4g} .. {air.max():+.4g}", flush=True)
    v = max(abs(min(lo)), abs(max(hi)))
    norm = Normalize(vmin=-v, vmax=v)
    vapcm = centered_cmap(cmocean.cm.balance, norm)
    print(f"saturation scale: +-{v:.4g} x 1e-5 (p{a.clip:g}-p{100 - a.clip:g} over all frames; "
          f"all-frame range {min(lo):+.4g} .. {max(hi):+.4g})")

    # ---- figure: 1920 x 1080 --------------------------------------------------
    DPI = 160
    fig = plt.figure(figsize=(1920 / DPI, 1080 / DPI), dpi=DPI, facecolor=BG)
    axf = fig.add_axes((0.02, 0.25, 0.60, 0.60))
    axc = fig.add_axes((0.715, 0.25, 0.265, 0.60))
    cax = fig.add_axes((0.12, 0.125, 0.40, 0.03))
    ext = [-a.xwin, a.xwin, -a.rwin, a.rwin]
    XU, YU = np.meshgrid(np.concatenate([-xu[:0:-1], xu]), np.concatenate([-yu[:0:-1], yu]))
    ice_lo, ice_hi = 0.45, 0.80          # the part of cmocean 'ice' used for phi 0.5 .. 1

    def composite(phi, sig):
        P, S = mirror4(phi), mirror4(sig)
        rgb = vapcm(norm(S))[..., :3]
        ice = cmocean.cm.ice(ice_lo + (ice_hi - ice_lo) * np.clip((P - 0.5) / 0.5, 0, 1))[..., :3]
        al = np.clip((P - 0.4) / 0.2, 0.0, 1.0)[..., None]     # anti-aliased edge around phi = 0.5
        return (1 - al) * rgb + al * ice, P

    img0, P0 = composite(PHI[0], SGM[0])
    im = axf.imshow(img0, origin="lower", extent=ext, interpolation="antialiased")
    axf.set_xlim(ext[0], ext[1]); axf.set_ylim(ext[2], ext[3]); axf.set_aspect("equal")
    axf.set_xticks([]); axf.set_yticks([])
    for s in axf.spines.values():
        s.set_color(INK); s.set_linewidth(0.8)
    cont = [axf.contour(XU, YU, P0, levels=[0.5], colors=INK, linewidths=0.9)]
    # scale bar, 50 um, in the corner the grains leave empty
    x0, y0 = ext[1] - 6 - 50, ext[2] + 6
    axf.plot([x0, x0 + 50], [y0, y0], color=INK, lw=3, solid_capstyle="butt")
    # drawn over the image on purpose: the corner is air in every frame (checked by eye)
    axf.text(x0 + 25, y0 + 2.5, r"50 $\mu$m", ha="center", va="bottom", fontsize=13, color=INK
             ).set_gid("overlap_ok")
    fig.text(0.02, 0.87, "Two ice grains sintering", fontsize=19, color=INK, ha="left", va="bottom",
             fontweight="bold")
    fig.text(0.29, 0.872, "R = 84 µm,  −20 °C", fontsize=14, color=MUTED, ha="left", va="bottom")
    clock = fig.text(0.62, 0.87, "", fontsize=19, color=INK, ha="right", va="bottom")

    sm = plt.cm.ScalarMappable(norm=norm, cmap=vapcm)
    cb = fig.colorbar(sm, cax=cax, orientation="horizontal")
    cb.ax.tick_params(labelsize=13, colors=INK)
    cb.outline.set_edgecolor(INK)
    cb.set_label(r"vapor saturation relative to the grains,  $\rho_v/\rho_{v,\mathrm{eq}} - 1$  "
                 r"[$\times10^{-5}$]", fontsize=14)
    fig.text(0.12, 0.165, "undersaturated", fontsize=12, color=MUTED, ha="left")
    fig.text(0.52, 0.165, "supersaturated", fontsize=12, color=MUTED, ha="right")

    # ---- right: neck width -----------------------------------------------------
    axc.set_facecolor(BG)
    axc.set_xlim(0, tc[-1] * 1.02); axc.set_ylim(0, wc.max() * 1.32)
    axc.set_xlabel("time  [h]", fontsize=16); axc.set_ylabel(r"neck width  [$\mu$m]", fontsize=16)
    axc.tick_params(labelsize=14)
    for s_ in ("top", "right"):
        axc.spines[s_].set_visible(False)
    axc.grid(alpha=0.25, lw=0.6, color=MUTED)
    (trace,) = axc.plot([], [], lw=3.0, color=TRACE, solid_capstyle="round")
    (dot,) = axc.plot([], [], "o", ms=9, mfc=ACCENT, mec="white", mew=1.5, zorder=3)
    axc.text(0.05, 0.97,
             rf"fit  $w = C\,(t+t_0)^{{a}}$:  $a$ = {fit['a']:.2f}" "\n"
             rf"Demmenie et al. (2025):  $a$ = {DEMMENIE[0]:.2f}–{DEMMENIE[1]:.2f}",
             transform=axc.transAxes, ha="left", va="top", fontsize=13, color=INK, linespacing=1.5)
    fig.text(0.665, 0.87, "Neck growth", fontsize=19, color=INK, ha="left", va="bottom", fontweight="bold")

    def draw(i, k):
        img, P = composite(PHI[i], SGM[i])
        im.set_data(img)
        cont[0].remove()
        cont[0] = axf.contour(XU, YU, P, levels=[0.5], colors=INK, linewidths=0.9)
        j = kf[k]
        trace.set_data(tc[: j + 1], wc[: j + 1])
        dot.set_data([tc[j]], [wc[j]])
        clock.set_text(f"t = {tf[k]:.1f} h")

    if a.check is not None:
        sys.path.insert(0, str(a.check))
        from figcheck import check_figure
        draw(len(files) - 1, len(files) - 1)
        fig.canvas.draw()
        probs = check_figure(fig, min_pt=7.0, placed_width_in=13.333)
        print("figcheck (last frame, placed 13.33 in wide):", "PASS" if not probs else "")
        for q in probs:
            print("  ", q)
        sys.exit(1 if probs else 0)

    if a.frame is not None:
        for k in a.frame:
            draw(k, k)
            out = a.out.with_name(f"{a.out.stem}_{k:03d}.png")
            fig.savefig(out, dpi=DPI, facecolor=BG)
            print(f"preview -> {out}")
        return

    tmp = Path(tempfile.mkdtemp(prefix="demmenie_movie_"))
    try:
        for k in range(len(files)):
            draw(k, k)
            fig.savefig(tmp / f"f{k:04d}.png", dpi=DPI, facecolor=BG)
        n = len(files)
        print(f"encoding {n} frames at {a.fps:g} fps, last held {a.hold:g} s")
        a.out.parent.mkdir(parents=True, exist_ok=True)
        cmd = ["ffmpeg", "-y", "-loglevel", "error", "-framerate", f"{a.fps:g}", "-i", str(tmp / "f%04d.png"),
               "-vf", f"tpad=stop_mode=clone:stop_duration={a.hold:g},format=yuv420p",
               "-c:v", "libx264", "-preset", "slow", "-crf", str(a.crf), "-profile:v", "high",
               "-tune", "animation", "-r", "30", "-movflags", "+faststart", str(a.out)]
        subprocess.run(cmd, check=True)
        shutil.copy(tmp / f"f{n - 1:04d}.png", a.out.with_name(a.out.stem + "_lastframe.png"))
    finally:
        shutil.rmtree(tmp)
    print(f"movie -> {a.out}  ({a.out.stat().st_size / 1e6:.1f} MB)")


if __name__ == "__main__":
    main()
