#!/usr/bin/env python3
"""Figures and a movie of a full-run demonstration (two grains with an ice bridge) from its contract snapshots.

    venv_lunar/bin/python studies/full_run/diagnostics/plot_demo.py --run <demo run folder> --out <folder>

Reads the snapshots with the locked tests' own reader (studies/full_run/tests/common.py). Writes:
  demo_snapshots.png  ice volume fraction at the first, middle and last snapshot, grain outline (psi = 0.5, gray)
                      and ice outline (ice fraction / psi = 0.5, cyan)
  demo_change.png     last minus first ice volume fraction, with both outlines of the last snapshot
  demo_movie.gif      every snapshot, same color scale
  gas_in_ice.png/json gas fraction (relative to pore space) inside the initial ice, away from grains (bubbles) and at
                      grain edges (films), over time
Prints the files written and the snapshot times.
"""
import argparse
import os
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib import animation  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tests"))
import common as C  # noqa: E402

plt.rcParams.update({"font.size": 9})


def frame(ax, mesh, c, psi, title):
    um = 1e6
    im = ax.pcolormesh(mesh.X * um, mesh.Y * um, c["ice_fraction"], cmap="Blues", vmin=0, vmax=1, shading="gouraud")
    ax.contour(mesh.X * um, mesh.Y * um, psi, levels=[0.5], colors="0.45", linewidths=1.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        rel = np.where(psi > 0.05, c["ice_fraction"] / psi, 0.0)
    ax.contour(mesh.X * um, mesh.Y * um, rel, levels=[0.5], colors="cyan", linewidths=0.8)
    ax.set_aspect("equal")
    ax.set_title(title, fontsize=9)
    ax.set_xlabel("x (µm)")
    ax.set_ylabel("y (µm)")
    return im


def main(argv=None):
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    ap.add_argument("--run", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    run, out = a.run, Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    mesh = C.Mesh(C.run_opts(run))
    psi = C.load_psi(run, mesh)
    snaps = C.snapshots(run)
    ev = C.Evo(run)
    t = ev.data[:, ev.time_col()]
    # snapshot k was written at output step k; map to time through the evolution file's step column when present
    times = [None] * len(snaps)
    try:
        steps = ev.data[:, 0].astype(int)
        for i, s in enumerate(snaps):
            k = int(os.path.basename(s)[9:14])
            j = np.where(steps == k)[0]
            times[i] = float(t[j[0]]) if len(j) else None
    except (ValueError, IndexError):
        pass
    pick = [0, len(snaps) // 2, len(snaps) - 1]
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.2), constrained_layout=True)
    for ax, i in zip(axes, pick):
        lab = f"t = {times[i] / 3600:.1f} h" if times[i] is not None else os.path.basename(snaps[i])
        im = frame(ax, mesh, C.load_contract(snaps[i], mesh), psi, lab)
    fig.colorbar(im, ax=axes, shrink=0.85, label="ice volume fraction")
    fig.savefig(out / "demo_snapshots.png", dpi=200)
    plt.close(fig)
    c0, c1 = C.load_contract(snaps[0], mesh), C.load_contract(snaps[-1], mesh)
    d = c1["ice_fraction"] - c0["ice_fraction"]
    lim = max(float(np.max(np.abs(d))), 1e-12)
    fig, ax = plt.subplots(figsize=(5.2, 3.2), constrained_layout=True)
    im = ax.pcolormesh(mesh.X * 1e6, mesh.Y * 1e6, d, cmap="RdBu_r", vmin=-lim, vmax=lim, shading="gouraud")
    ax.contour(mesh.X * 1e6, mesh.Y * 1e6, psi, levels=[0.5], colors="k", linewidths=1.0)
    ax.set_aspect("equal")
    ax.set_xlabel("x (µm)")
    ax.set_ylabel("y (µm)")
    ax.set_title("ice fraction, last minus first", fontsize=9)
    fig.colorbar(im, ax=ax, shrink=0.85, label="change")
    fig.savefig(out / "demo_change.png", dpi=200)
    plt.close(fig)
    fig, ax = plt.subplots(figsize=(5.2, 3.2), constrained_layout=True)

    def draw(i):
        ax.clear()
        lab = f"t = {times[i] / 3600:.1f} h" if times[i] is not None else os.path.basename(snaps[i])
        frame(ax, mesh, C.load_contract(snaps[i], mesh), psi, lab)
    anim = animation.FuncAnimation(fig, draw, frames=len(snaps))
    anim.save(out / "demo_movie.gif", writer=animation.PillowWriter(fps=6), dpi=110)
    plt.close(fig)
    # Gas where there should be none (the three-phase model's failure, diag cdc2dabe): relative to the pore space,
    # at points that were solid ice at t = 0. 'bubble': away from the grain field (psi > 0.95, ice/psi > 0.98 at
    # t = 0); 'film': on the grain edge (0.05 < psi < 0.95) where the point was in ice at t = 0 (ice/psi > 0.9).
    # A bubble or a film would read near 1; a clean contact near 0.
    with np.errstate(divide="ignore", invalid="ignore"):
        rel0 = np.where(psi > 1e-6, c0["ice_fraction"] / psi, 0.0)
    deep = (psi > 0.95) & (rel0 > 0.98)
    edge = (psi > 0.05) & (psi < 0.95) & (rel0 > 0.9)
    series = []
    for i, f in enumerate(snaps):
        c = C.load_contract(f, mesh)
        with np.errstate(divide="ignore", invalid="ignore"):
            g = np.where(psi > 1e-6, c["gas_fraction"] / psi, 0.0)
        series.append({"t_h": None if times[i] is None else times[i] / 3600,
                       "bubble_max": float(g[deep].max()) if deep.any() else None,
                       "film_max": float(g[edge].max()) if edge.any() else None,
                       "film_mean": float(g[edge].mean()) if edge.any() else None,
                       "ice_area_um2": mesh.integral(c["ice_fraction"]) * 1e12})
    (out / "gas_in_ice.json").write_text(__import__("json").dumps(
        {"deep_ice_nodes": int(deep.sum()), "edge_ice_nodes": int(edge.sum()), "series": series}, indent=1) + "\n")
    fig, ax = plt.subplots(figsize=(5.2, 3.0), constrained_layout=True)
    th = [x["t_h"] for x in series]
    ax.plot(th, [x["bubble_max"] for x in series], label="bubble: max gas/psi in ice away from grains")
    ax.plot(th, [x["film_max"] for x in series], label="film: max gas/psi at grain edges in ice")
    ax.plot(th, [x["film_mean"] for x in series], "--", label="film: mean gas/psi at grain edges in ice")
    ax.set_ylim(0, 1)
    ax.set_xlabel("t (h)")
    ax.set_ylabel("gas fraction / psi")
    ax.legend(fontsize=7, loc="upper right")
    fig.savefig(out / "gas_in_ice.png", dpi=200)
    plt.close(fig)
    print(f"wrote {out}/demo_snapshots.png, demo_change.png, demo_movie.gif ({len(snaps)} frames), gas_in_ice.png/.json")
    print("gas in ice, last snapshot:", {k: v for k, v in series[-1].items()})
    print("times (h):", [round(x / 3600, 2) if x is not None else None for x in times[:3]], "...",
          [round(x / 3600, 2) if x is not None else None for x in times[-2:]])
    return 0


if __name__ == "__main__":
    sys.exit(main())
