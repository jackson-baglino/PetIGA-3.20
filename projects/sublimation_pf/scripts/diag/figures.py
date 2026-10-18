#!/usr/bin/env python3
"""Slide figures for the air-film diagnostics. Run with a Python that has matplotlib (venv_lunar).
  python figures.py OUT_DIR
Figure 1: sintering retreat of a grain surface at three time-step caps. Figure 2: negative air at a sediment core, unbounded vs bounded.
Figure 3: the original initial condition (a disc across the bottom wall) vs the clipped one."""
import sys, glob, re
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
sys.path.insert(0, str(Path(__file__).resolve().parent)); import film, to_vtk

RUNS = Path(__file__).resolve().parents[2] / "diag_out"
CMAP = matplotlib.colormaps["RdBu_r"].copy(); CMAP.set_over("0.82")   # grey = exterior air (phi_a = 1), off the scale
plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "figure.dpi": 150})

def load(run, target_t, outp):
    nx, ny, lx, ly = to_vtk.banner(RUNS / run / "log.txt"); tm = to_vtk.times(RUNS / run / "log.txt", outp)
    fs = sorted(glob.glob(str(RUNS / run / "sol_*.dat")))
    i = min(range(len(fs)), key=lambda k: abs((tm(k) if k else 0.0) - target_t))
    v = film.load(fs[i]).reshape(ny + 2, nx + 2, 4)
    return v, to_vtk.coords(nx, lx) * 1e6, to_vtk.coords(ny, ly) * 1e6, (tm(i) if i else 0.0)

def contour_overlay(ax, x, y, pi0, pi1):
    ax.contour(x, y, pi0, levels=[0.5], colors="white", linestyles="--", linewidths=1.0)
    ax.contour(x, y, pi1, levels=[0.5], colors="k", linestyles="-", linewidths=1.0)

def fig1(out):
    fig, axs = plt.subplots(1, 3, figsize=(10.5, 3.4), constrained_layout=True)
    for ax, (run, outp, lab) in zip(axs, [("T45_nocore_dtmax4.6", 40, "dtmax = 4.6 s (2 tau_sub)"), ("T44_nocore_dtmax20", 12, "dtmax = 20 s (9 tau_sub)"), ("T39_nocore_bound_4h", 3, "dtmax = 200 s (87 tau_sub)")]):
        v0, x, y, _ = load(run, 0.0, outp); v1, _, _, t = load(run, 5000.0, outp)
        im = ax.pcolormesh(x, y, v1[..., 0], cmap="Blues", vmin=0, vmax=1, shading="auto")
        contour_overlay(ax, x, y, v0[..., 0], v1[..., 0])
        ax.set_xlim(5, 55); ax.set_ylim(8, 55); ax.set_aspect("equal"); ax.set_title(f"{lab}\nt = {t:.0f} s")
        ax.annotate("far side retreats", xy=(14.5, 31.2), xytext=(6, 46), arrowprops=dict(arrowstyle="->"), fontsize=8)
        ax.annotate("contact side advances", xy=(43, 40), xytext=(24, 52), arrowprops=dict(arrowstyle="->"), fontsize=8)
        ax.set_xlabel("x (um)"); ax.set_ylabel("y (um)")
    fig.colorbar(im, ax=axs, shrink=0.8, label="phi_i (ice fraction)")
    fig.suptitle("Two tangent ice grains, saturated, -20 C: the surface is sintering (white dashed: t = 0 surface; black: phi_i = 0.5 now). The small light spot at each centre is a one-node sediment speck left by the zero-size core.", fontsize=8)
    fig.savefig(out / "fig1_sintering_vs_dt.png"); plt.close(fig)

def fig2(out):
    fig, axs = plt.subplots(1, 2, figsize=(10.5, 3.6), constrained_layout=True)
    for ax, (run, outp, lab) in zip(axs, [("T30_core_L1_nobound", 4, "unbounded (guard +-0.05)"), ("T38_core_bound_4h", 3, "with the sediment-aware bound")]):
        v, x, y, t = load(run, 30.0, outp); pa = 1 - v[..., 0] - v[..., 3]
        norm = TwoSlopeNorm(vmin=-0.01, vcenter=0.0, vmax=0.01)
        im = ax.pcolormesh(x, y, pa, cmap=CMAP, norm=norm, shading="auto")
        ax.contour(x, y, v[..., 3], levels=[0.5], colors="k", linewidths=0.8)
        ax.set_xlim(8, 55); ax.set_ylim(8, 55); ax.set_aspect("equal"); ax.set_title(f"{lab}, t = {t:.0f} s\nmin phi_a = {pa.min():+.4f}")
        ax.set_xlabel("x (um)")
    cb = fig.colorbar(im, ax=axs, shrink=0.8, label="phi_a = 1 - phi_i - phi_s (grey: exterior air)", extend="max", ticks=[-0.01, -0.005, 0, 0.005, 0.01])
    fig.suptitle("Sediment core (black: phi_s = 0.5) inside an ice grain: unbounded, the derived air goes negative around the core (ice and sediment overlap)", fontsize=9)
    fig.savefig(out / "fig2_negative_air_at_core.png"); plt.close(fig)

def fig3(out):
    fig, axs = plt.subplots(1, 3, figsize=(10.5, 3.4), constrained_layout=True)
    v0, x, y, _ = load("T12_2D_L1_wideguard", 0.0, 2); v1, _, _, t1 = load("T12_2D_L1_wideguard", 1e9, 2)
    c0, xc, yc, _ = load("T16_clip_nobound", 0.0, 2)
    panels = [(axs[0], v0[..., 0], v0[..., 3], "original initial condition\nice (blue) and sediment (grey)", x, y),
              (axs[2], c0[..., 0], c0[..., 3], "clipped initial condition\n(ice only above the slab)", xc, yc)]
    for ax, pi, ps, title, xx, yy in panels:
        ax.pcolormesh(xx, yy, ps, cmap="Greys", vmin=0, vmax=1.6, shading="auto")
        ax.pcolormesh(xx, yy, np.ma.masked_less(pi, 0.05), cmap="Blues", vmin=0, vmax=1, shading="auto", alpha=0.85)
        ax.set_aspect("equal"); ax.set_title(title); ax.set_xlabel("x (um)"); ax.set_ylabel("y (um)")
    axs[0].annotate("ice disc crosses\nthe bottom wall", xy=(31, 1.0), xytext=(34, 40), arrowprops=dict(arrowstyle="->"), fontsize=8, color="darkred")
    pa = 1 - v1[..., 0] - v1[..., 3]
    im = axs[1].pcolormesh(x, y, pa, cmap=CMAP, norm=TwoSlopeNorm(vmin=-0.12, vcenter=0.0, vmax=0.12), shading="auto")
    k = np.unravel_index(pa.argmin(), pa.shape)
    axs[1].plot(x[k[1]], y[k[0]], "k*", ms=9); axs[1].set_aspect("equal"); axs[1].set_title(f"original IC, t = {t1:.0f} s: phi_a\nmin {pa.min():+.3f} at the wall contact (star)"); axs[1].set_xlabel("x (um)")
    fig.colorbar(im, ax=axs[1], shrink=0.8, ticks=[-0.1, -0.05, 0, 0.05, 0.1], label="phi_a (grey: exterior air)", extend="max")
    fig.savefig(out / "fig3_initial_condition_vs_wall.png"); plt.close(fig)

if __name__ == "__main__":
    out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
    fig1(out); fig2(out); fig3(out); print("figures ->", out)
