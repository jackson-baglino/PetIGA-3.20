#!/usr/bin/env python3
"""Figures of the spring rerun (two touching ice grains around sediment cores), from the output contract.

    venv_lunar/bin/python studies/spring_rerun/plot_spring.py --run-folder RUN --out DIR
        [--hours 0 6 12 24] [--check CHECK.json] [--gas-floor 1e-6]

Writes into DIR:
1. spring_phases.png: one panel per time. Sediment (pore share ice_fraction + gas_fraction < 1/2) gray; ice (ice
   share of the pore >= 1/2, i.e. phi > 0.5 in the pore) light blue; the gas colored by its supersaturation
   sigma = rho_v / rho_vs(T) - 1, rho_vs the model's ideal-gas law (common3.rho_vs), on a symmetric scale.
2. spring_gas.png: the gas fraction alone, log scale from --gas-floor to 1, so a film or bubble at a core or in the
   ice shows against the ice (0) and the open gas (1).
3. spring_zoom.png: at the last time, the gas fraction (log, down to 1e-16) around the lower core's top edge and around the neck
   between the grains, and the change of ice fraction from the first snapshot over the whole domain.
4. spring_check.png (with --check, the JSON of check_spring.py): the film measures against time: largest gas share
   at the core contact (nodes and Gauss points), the deepest ice's largest gas share, and the ice cover over the
   cores.
Times come from the run's outp.txt (GEN step lines); each panel uses the snapshot nearest the asked hour.
"""
import argparse
import json
import os
import re
import sys

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import ListedColormap, LogNorm, TwoSlopeNorm  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "run3_tests"))
from common3 import C, rho_vs  # noqa: E402

plt.rcParams.update({"font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8, "xtick.labelsize": 7,
                     "ytick.labelsize": 7, "legend.fontsize": 7})
CORE = (31.25, 43.75)          # um, lower core center (setup_spring.py --spring)
R_CORE, R_ICE = 9.375, 18.75   # um
NECK = (31.25, 62.5)           # um, the grains' contact point


def step_times(run):
    t = {}
    for line in open(os.path.join(run, "outp.txt")):
        m = re.match(r"GEN step\s+(\d+)\s+t\s+(\S+)", line)
        if m:
            t[int(m.group(1))] = float(m.group(2))
    t.setdefault(0, 0.0)
    return t


def load(run, f, mesh):
    c = C.load_contract(f, mesh)
    ice, gas = np.squeeze(c["ice_fraction"]), np.squeeze(c["gas_fraction"])
    T, rv = np.squeeze(c["T"]), np.squeeze(c["rho_v"])
    pore = ice + gas
    share = np.where(pore > 1e-6, ice / np.maximum(pore, 1e-12), 0.0)
    grain = pore < 0.5
    sigma = rv / rho_vs(T) - 1.0
    return {"ice": ice, "gas": gas, "grain": grain, "icem": (~grain) & (share >= 0.5),
            "air": (~grain) & (share < 0.5), "sigma": sigma}


def main(argv=None):
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    ap.add_argument("--run-folder", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--hours", type=float, nargs="+", default=[0, 6, 12, 24])
    ap.add_argument("--check", default=None)
    ap.add_argument("--gas-floor", type=float, default=1e-6)
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    run = a.run_folder
    mesh = C.Mesh(C.run_opts(run))
    X, Y = np.squeeze(mesh.X) * 1e6, np.squeeze(mesh.Y) * 1e6
    snaps = C.snapshots(run)
    tmap = step_times(run)
    st = [(int(re.search(r"(\d+)\.dat$", f).group(1)), f) for f in snaps]
    picks = []
    for h in a.hours:
        k = min(range(len(st)), key=lambda i: abs(tmap.get(st[i][0], 0.0) / 3600 - h))
        picks.append(st[k])
    data = [(s, tmap.get(s, 0.0), load(run, f, mesh)) for s, f in picks]
    smax = max(np.abs(d["sigma"][d["air"]]).max() for _, _, d in data if d["air"].any())
    n = len(data)

    # 1. phases with the gas colored by supersaturation
    fig, axs = plt.subplots(1, n, figsize=(1.75 * n + 0.9, 4.2), constrained_layout=True, squeeze=False)
    for ax, (s, t, d) in zip(axs[0], data):
        m = ax.pcolormesh(X, Y, np.ma.masked_where(~d["air"], d["sigma"]), cmap="RdBu_r",
                          norm=TwoSlopeNorm(0.0, -smax, smax), shading="auto", rasterized=True)
        ax.pcolormesh(X, Y, np.ma.masked_where(~d["icem"], np.ones_like(X)), cmap=ListedColormap(["#a6d8f0"]),
                      shading="auto", rasterized=True)
        ax.pcolormesh(X, Y, np.ma.masked_where(~d["grain"], np.ones_like(X)), cmap=ListedColormap(["#8c8c8c"]),
                      shading="auto", rasterized=True)
        ax.set_aspect("equal")
        ax.set_title(f"t = {t / 3600:.1f} h\n(step {s})")
        ax.set_xlabel("x [um]")
    axs[0][0].set_ylabel("y [um]")
    cb = fig.colorbar(m, ax=axs[0].tolist(), shrink=0.8)
    cb.set_label("gas supersaturation rho_v/rho_vs - 1")
    cb.formatter.set_powerlimits((-2, 2))
    fig.suptitle("Ice (phi > 0.5, blue), sediment (gray), gas colored by vapor saturation")
    fig.savefig(os.path.join(a.out, "spring_phases.png"), dpi=220)
    plt.close(fig)

    # 2. gas fraction, log scale
    fig, axs = plt.subplots(1, n, figsize=(1.75 * n + 0.9, 4.2), constrained_layout=True, squeeze=False)
    for ax, (s, t, d) in zip(axs[0], data):
        g = np.clip(d["gas"], a.gas_floor, 1.0)
        m = ax.pcolormesh(X, Y, g, cmap="magma", norm=LogNorm(a.gas_floor, 1.0), shading="auto", rasterized=True)
        ax.set_aspect("equal")
        ax.set_title(f"t = {t / 3600:.1f} h\n(step {s})")
        ax.set_xlabel("x [um]")
    axs[0][0].set_ylabel("y [um]")
    cb = fig.colorbar(m, ax=axs[0].tolist(), shrink=0.8)
    cb.set_label("gas fraction (log)")
    fig.suptitle("Gas fraction: a film or bubble at a core would show as a bright ring or spot")
    fig.savefig(os.path.join(a.out, "spring_gas.png"), dpi=220)
    plt.close(fig)

    # 3. zooms at the last time (gas fraction down to 1e-16, so the actual level shows), and the change of ice
    s, t, d = data[-1]
    d0 = data[0][2]
    zf = 1e-16
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 3.3), constrained_layout=True,
                            gridspec_kw={"width_ratios": [1.0, 1.25, 0.75]})
    g = np.clip(d["gas"], zf, 1.0)
    boxes = [("lower core, top edge", (CORE[0] - 7, CORE[0] + 7), (CORE[1] + R_CORE - 3, CORE[1] + R_ICE + 3)),
             ("neck between the grains", (NECK[0] - 16, NECK[0] + 16), (NECK[1] - 8, NECK[1] + 8))]
    for ax, (title, xr, yr) in zip(axs[:2], boxes):
        sel = (X[:, 0] >= xr[0]) & (X[:, 0] <= xr[1])
        sely = (Y[0, :] >= yr[0]) & (Y[0, :] <= yr[1])
        m = ax.pcolormesh(X[np.ix_(sel, sely)], Y[np.ix_(sel, sely)], g[np.ix_(sel, sely)], cmap="magma",
                          norm=LogNorm(zf, 1.0), shading="auto", rasterized=True)
        ax.contour(X[np.ix_(sel, sely)], Y[np.ix_(sel, sely)], d["grain"][np.ix_(sel, sely)].astype(float), [0.5],
                   colors="c", linewidths=0.8)
        ax.set_aspect("equal")
        ax.set_title(title)
        ax.set_xlabel("x [um]")
    axs[0].set_ylabel("y [um]")
    fig.colorbar(m, ax=axs[:2].tolist(), location="bottom", shrink=0.7, aspect=40,
                 label="gas fraction (log); cyan line: sediment edge")
    dice = d["ice"] - d0["ice"]
    lim = max(np.abs(dice).max(), 1e-12)
    m3 = axs[2].pcolormesh(X, Y, dice, cmap="PuOr", norm=TwoSlopeNorm(0.0, -lim, lim), shading="auto",
                           rasterized=True)
    axs[2].set_aspect("equal")
    axs[2].set_title("ice fraction change")
    axs[2].set_xlabel("x [um]")
    fig.colorbar(m3, ax=axs[2], location="bottom", aspect=20, label="gained (+), lost (-)")
    fig.suptitle(f"At t = {t / 3600:.1f} h (step {s}); ice change from t = 0")
    fig.savefig(os.path.join(a.out, "spring_zoom.png"), dpi=220)
    plt.close(fig)

    # 4. film measures against time
    if a.check:
        ck = json.load(open(a.check))
        rows = ck["snapshots"]
        th = np.array([tmap.get(int(re.search(r"(\d+)\.dat$", r["snapshot"]).group(1)), 0.0) for r in rows]) / 3600
        fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.6), constrained_layout=True)
        floor = 1e-18
        for key, lab in (("core_gas_share_max", "core contact, nodes"),
                         ("core_gas_share_max_qp", "core contact, Gauss points"),
                         ("interior_gas_share_max", "deepest ice (>= 10 W from gas)")):
            v = np.array([r[key] if r[key] is not None else np.nan for r in rows], dtype=float)
            axs[0].semilogy(th, np.maximum(np.abs(v), floor), label=lab, lw=1.0)
        axs[0].axhline(ck["film_tol"], color="k", ls="--", lw=0.8, label=f"pass limit {ck['film_tol']}")
        axs[0].set_xlabel("t [h]")
        axs[0].set_ylabel("largest gas share")
        axs[0].legend(loc="center right")
        cov = np.array([r.get("ice_cover_min_m", np.nan) for r in rows], dtype=float) * 1e6
        axs[1].plot(th, cov, lw=1.0)
        axs[1].set_xlabel("t [h]")
        axs[1].set_ylabel("ice cover over the cores [um]")
        fig.savefig(os.path.join(a.out, "spring_check.png"), dpi=220)
        plt.close(fig)
    print("wrote", sorted(f for f in os.listdir(a.out) if f.startswith("spring_")))
    return 0


if __name__ == "__main__":
    sys.exit(main())
