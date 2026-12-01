#!/usr/bin/env python3
"""Whole-domain images of a run-3 ice-grain contact run (setup_CA.py), from the output contract only.

    venv_lunar/bin/python studies/run3_tests/plot_contact.py --run-folder RUN --out DIR [--snapshots 0 -1]
                                                             [--wall-y 4e-6] [--gas-floor 1e-4]

Two images, each with one panel per chosen snapshot (default: the first and the last):
1. phases.png: the grain (pore share = ice_fraction + gas_fraction < 1/2) in gray, ice (ice share of the pore >= 1/2)
   in light blue, and the air colored by its vapor saturation rho_v / rho_vs(T), rho_vs the run-3 ideal-gas law
   (common3.rho_vs, the same law as the model).
2. air.png: the gas fraction alone on a log color scale from --gas-floor to 1, so a thin film or a small bubble at
   the grain surface shows against the ice (gas fraction 0) and the open air (1).
The time of each snapshot is read from the run's outp.txt (GEN step lines). 2026-12-01: written for the user, who
asked for whole-domain views of the gas pockets in RP_FILM_90.
"""
import argparse
import os
import re
import sys

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import ListedColormap, LogNorm, TwoSlopeNorm  # noqa: E402
from matplotlib.ticker import ScalarFormatter  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common3 import C, rho_vs  # noqa: E402


def step_times(run):
    t = {}
    with open(os.path.join(run, "outp.txt")) as f:
        for line in f:
            m = re.match(r"GEN step\s+(\d+)\s+t\s+(\S+)", line)
            if m:
                t[int(m.group(1))] = float(m.group(2))
    return t


def main(argv=None):
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    ap.add_argument("--run-folder", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--snapshots", type=int, nargs="+", default=[0, -1], help="indices into the snapshot list")
    ap.add_argument("--wall-y", type=float, default=4e-6)
    ap.add_argument("--gas-floor", type=float, default=1e-4)
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    mesh = C.Mesh(C.run_opts(a.run_folder))
    snaps = C.snapshots(a.run_folder)
    chosen = [snaps[i] for i in a.snapshots]
    times = step_times(a.run_folder)
    X, Y = (np.squeeze(v) * 1e6 for v in (mesh.X, mesh.Y))
    label = os.path.basename(os.path.dirname(os.path.dirname(os.path.dirname(a.run_folder.rstrip("/")))))
    n = len(chosen)
    data = []
    for f in chosen:
        c = C.load_contract(f, mesh)
        ice, gas = np.squeeze(c["ice_fraction"]), np.squeeze(c["gas_fraction"])
        pore = ice + gas
        s = np.where(pore > 1e-6, ice / np.maximum(pore, 1e-12), 0.0)
        sat = np.squeeze(c["rho_v"]) / np.asarray(rho_vs(np.squeeze(c["T"])), dtype=float)
        m = re.search(r"(\d+)", os.path.basename(f))
        step = int(m.group(1)) if m else -1
        data.append(dict(f=f, ice=ice, gas=gas, pore=pore, s=s, sat=sat, t=times.get(step, float("nan")), step=step))

    # 1. phases
    fig, axs = plt.subplots(n, 1, figsize=(6.5, 2.9 * n), constrained_layout=True, squeeze=False)
    air_sat = np.concatenate([d["sat"][(d["pore"] >= 0.5) & (d["s"] < 0.5)] for d in data])
    dev = max(float(np.max(np.abs(air_sat - 1.0))), 1e-6) if air_sat.size else 1e-3
    norm = TwoSlopeNorm(vcenter=1.0, vmin=1.0 - dev, vmax=1.0 + dev)
    for ax, d in zip(axs[:, 0], data):
        grain = d["pore"] < 0.5
        icem = (~grain) & (d["s"] >= 0.5)
        air = (~grain) & (~icem)
        m = ax.pcolormesh(X, Y, np.ma.masked_where(~air, d["sat"]), cmap="RdBu_r", norm=norm, shading="auto")
        ax.pcolormesh(X, Y, np.ma.masked_where(~icem, np.ones_like(X)), cmap=ListedColormap(["#a6d8f0"]),
                      shading="auto")
        ax.pcolormesh(X, Y, np.ma.masked_where(~grain, np.ones_like(X)), cmap=ListedColormap(["#8c8c8c"]),
                      shading="auto")
        ax.set_aspect("equal")
        ax.set_title(f"{label}: step {d['step']}, t = {d['t']:.3g} s.  Gray: grain; light blue: ice "
                     f"(ice share >= 0.5); colors: air", fontsize=8)
        ax.set_xlabel("x (um)", fontsize=8)
        ax.set_ylabel("y (um)", fontsize=8)
        ax.tick_params(labelsize=7)
        cb = fig.colorbar(m, ax=ax, shrink=0.9)
        cb.set_label("vapor saturation rho_v / rho_vs in the air", fontsize=7)
        cb.ax.tick_params(labelsize=7)
        cb.ax.yaxis.set_major_formatter(ScalarFormatter(useOffset=False))
    p1 = os.path.join(a.out, f"{label}_phases.png")
    fig.savefig(p1, dpi=200)
    plt.close(fig)

    # 2. air only, log scale
    fig, axs = plt.subplots(n, 1, figsize=(6.5, 2.9 * n), constrained_layout=True, squeeze=False)
    for ax, d in zip(axs[:, 0], data):
        g = np.clip(d["gas"], a.gas_floor, 1.0)
        m = ax.pcolormesh(X, Y, g, cmap="magma", norm=LogNorm(vmin=a.gas_floor, vmax=1.0), shading="auto")
        ax.axhline(a.wall_y * 1e6, color="c", lw=0.7, ls="--")
        ax.set_aspect("equal")
        ax.set_title(f"{label}: step {d['step']}, t = {d['t']:.3g} s.  Gas fraction (log scale); dashed: grain "
                     f"surface", fontsize=8)
        ax.set_xlabel("x (um)", fontsize=8)
        ax.set_ylabel("y (um)", fontsize=8)
        ax.tick_params(labelsize=7)
        cb = fig.colorbar(m, ax=ax, shrink=0.9)
        cb.set_label(f"gas fraction (values below {a.gas_floor:g} shown as {a.gas_floor:g})", fontsize=7)
        cb.ax.tick_params(labelsize=7)
    p2 = os.path.join(a.out, f"{label}_air.png")
    fig.savefig(p2, dpi=200)
    plt.close(fig)
    print(p1)
    print(p2)
    return 0


if __name__ == "__main__":
    sys.exit(main())
