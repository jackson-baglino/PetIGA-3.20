#!/usr/bin/env python3
"""Single-column 2 x 2 figure of the spring rerun for the methods note (docs/methods_note).

    venv_lunar/bin/python studies/spring_rerun/fig_methods_note.py --run-folder RUN --checkout CHECKOUT
        --budget BUDGET.json --out FIG.pdf

(a) t = 0 and (b) t = 24 h: sediment (gray-brown), ice (ice share of the pore >= 1/2, light blue), and the gas colored
    by its supersaturation rho_v/rho_vs(T) - 1 (the model's ideal-gas rho_vs; cmocean balance, symmetric).
(c) the gas fraction along y = 43.75 um (through the lower core's center), t = 0 and 24 h, log scale, from the
    B-spline fields evaluated every 0.01 um and mapped by the run's own contract module (to_contract); the core and
    the ice are shaded from the t = 24 h line.
(d) water and energy budgets from budget_spring.py: water lost from storage, water that left through the walls, and
    heat conducted in through the walls divided by L_sub (equal to the water sublimated if energy is conserved).
The contract module is taken from --checkout after its model file is matched to the run's sha256 (gen_info.txt).
"""
import argparse
import hashlib
import importlib.util
import json
import os
import re
import sys

import cmocean
import matplotlib
import numpy as np
from scipy.interpolate import BSpline

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import ListedColormap, TwoSlopeNorm  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "run3_tests"))
from common3 import C, rho_vs  # noqa: E402

plt.rcParams.update({"font.size": 7.5, "axes.titlesize": 7.5, "axes.labelsize": 7.5, "xtick.labelsize": 7,
                     "ytick.labelsize": 7, "legend.fontsize": 7, "font.family": "serif"})
SED_RGB, ICE_RGB = "#8a7a63", "#cfe8f5"
Y_LINE = 43.75e-6
FIG_H, HS_OUTER, HS_TOP, TOP, RIGHT = 3.65, 0.42, 0.15, 0.955, 0.84  # figure size and spacing; check_layout() judges them


def contract_module(run, checkout):
    info = dict(line.split(None, 1) for line in open(os.path.join(run, "gen_info.txt")) if len(line.split()) >= 2)
    model, sha = info["model"].strip(), info["sha256"].strip()
    mj = os.path.join(checkout, "scripts", "model_development", "codegen", "models", f"{model}.json")
    if hashlib.sha256(open(mj, "rb").read()).hexdigest() != sha:
        raise SystemExit(f"{mj} is not the run's model {sha[:12]}")
    spec = importlib.util.spec_from_file_location("contract", os.path.join(checkout, "src", "generated",
                                                                           f"gen_{model}_contract.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    par = dict(mod.PARAM_DEFAULT)
    for line in open(os.path.join(run, "gen_info.txt")):
        p = line.split()
        if len(p) >= 3 and p[0] == "param":
            try:
                par[p[1]] = float(p[2])
            except ValueError:
                pass
    return mod, par


def basis(L, N, x, p=2):
    t = np.concatenate([np.zeros(p), np.linspace(0, L, N + 1), np.full(p, L)])
    return BSpline.design_matrix(np.clip(x, 0, L * (1 - 1e-15)), t, p).toarray()


def phases(f, mesh):
    c = C.load_contract(f, mesh)
    ice, gas = np.squeeze(c["ice_fraction"]), np.squeeze(c["gas_fraction"])
    pore = ice + gas
    share = np.where(pore > 1e-6, ice / np.maximum(pore, 1e-12), 0.0)
    sigma = np.squeeze(c["rho_v"]) / rho_vs(np.squeeze(c["T"])) - 1.0
    grain = pore < 0.5
    return grain, (~grain) & (share >= 0.5), (~grain) & (share < 0.5), sigma


def check_layout(fig, min_pt=7.0):
    """Fail if any text is below min_pt, leaves the figure, overlaps another text or another panel, or a legend
    covers a plotted line (the user's figure rule)."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    W, H = fig.bbox.width, fig.bbox.height
    texts = [t for t in fig.findobj(matplotlib.text.Text) if t.get_visible() and t.get_text().strip()]
    boxes = []
    for t in texts:
        if t.get_fontsize() < min_pt - 1e-9:
            raise SystemExit(f"font {t.get_fontsize()} pt < {min_pt}: {t.get_text()!r}")
        if re.search(r"\$[^$]*[\^_][^$]*\$", t.get_text()):   # mathtext sets sub/superscripts at 0.7x the size
            raise SystemExit(f"math sub- or superscript prints below {min_pt} pt: {t.get_text()!r}")
        b = t.get_window_extent(r)
        if not np.all(np.isfinite([b.x0, b.y0, b.x1, b.y1])):
            continue                       # not drawn (an unused offset or tick text)
        if b.x0 < -0.5 or b.y0 < -0.5 or b.x1 > W + 0.5 or b.y1 > H + 0.5:
            raise SystemExit(f"text leaves the figure: {t.get_text()!r} {b}")
        boxes.append((t.get_text(), b))
        for ax in fig.axes:                # text drawn over another panel (or the colorbar)
            if ax is not t.axes and ax.get_visible() and b.overlaps(ax.get_window_extent(r)):
                raise SystemExit(f"text {t.get_text()!r} overlaps another axes at {ax.get_window_extent(r)}")
    for i in range(len(boxes)):
        for j in range(i + 1, len(boxes)):
            if boxes[i][1].overlaps(boxes[j][1]):
                raise SystemExit(f"overlap: {boxes[i][0]!r} and {boxes[j][0]!r}")
    for ax in fig.axes:                    # a legend must not cover the data it explains
        leg = ax.get_legend()
        if leg is None:
            continue
        lb = leg.get_window_extent(r)
        for ln in ax.get_lines():
            xy = ax.transData.transform(np.column_stack(ln.get_data()))
            inside = (xy[:, 0] > lb.x0) & (xy[:, 0] < lb.x1) & (xy[:, 1] > lb.y0) & (xy[:, 1] < lb.y1)
            if inside.any():
                raise SystemExit(f"legend covers the line {ln.get_label()!r}")
    print(f"layout check: {len(boxes)} texts, all >= {min_pt} pt, inside the figure, no overlaps with text, "
          "other panels or legends")


def main(argv=None):
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    ap.add_argument("--run-folder", required=True)
    ap.add_argument("--checkout", required=True)
    ap.add_argument("--budget", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    run = a.run_folder
    opts = C.run_opts(run)
    Lx, Ly, Nx, Ny = float(opts["-Lx"]), float(opts["-Ly"]), int(opts["-Nx"]), int(opts["-Ny"])
    mesh = C.Mesh(opts)
    X, Y = np.squeeze(mesh.X) * 1e6, np.squeeze(mesh.Y) * 1e6
    snaps = C.snapshots(run)
    first, last = snaps[0], snaps[-1]
    mod, par = contract_module(run, a.checkout)
    B = json.load(open(a.budget))
    tend_h = B["summary"]["t_end_s"] / 3600

    fig = plt.figure(figsize=(3.4, FIG_H))
    outer = fig.add_gridspec(2, 1, height_ratios=[1.0, 0.5], hspace=HS_OUTER,
                             left=0.185, right=RIGHT, top=TOP, bottom=0.115)
    # maps side by side with a vertical colorbar on the right (saves the height of a horizontal colorbar row)
    gt = outer[0].subgridspec(1, 3, width_ratios=[1.0, 1.0, 0.07], wspace=HS_TOP)
    gb = outer[1].subgridspec(1, 2, wspace=0.62)
    top = [fig.add_subplot(gt[0, 0]), fig.add_subplot(gt[0, 1])]
    cax = fig.add_subplot(gt[0, 2])
    axc, axd = fig.add_subplot(gb[0, 0]), fig.add_subplot(gb[0, 1])

    data = [phases(f, mesh) for f in (first, last)]
    data = [(g, i, a_, s * 1e6) for g, i, a_, s in data]          # supersaturation in parts per million
    smax = max(np.abs(s[a_]).max() for _, _, a_, s in data)
    norm = TwoSlopeNorm(0.0, -smax, smax)
    for ax, (grain, icem, air, sigma), lab, t in zip(top, data, ("(a)", "(b)"), (0.0, tend_h)):
        m = ax.pcolormesh(X, Y, np.ma.masked_where(~air, sigma), cmap=cmocean.cm.balance, norm=norm,
                          shading="auto", rasterized=True)
        ax.pcolormesh(X, Y, np.ma.masked_where(~icem, np.ones_like(X)), cmap=ListedColormap([ICE_RGB]),
                      shading="auto", rasterized=True)
        ax.pcolormesh(X, Y, np.ma.masked_where(~grain, np.ones_like(X)), cmap=ListedColormap([SED_RGB]),
                      shading="auto", rasterized=True)
        ax.axhline(Y_LINE * 1e6, color="k", lw=0.5, ls=":")
        ax.set_aspect("equal")
        ax.set_xticks([0, 30, 60])
        ax.set_yticks([0, 40, 80, 120])
        ax.set_xlabel(r"$x$ ($\mu$m)")
        ax.set_title(f"{lab} $t$ = {t:.0f} h", loc="left")
    top[0].set_ylabel(r"$y$ ($\mu$m)")
    top[1].tick_params(labelleft=False)
    cb = fig.colorbar(m, cax=cax, orientation="vertical")
    cb.set_label("supersaturation (ppm)")

    # (c) gas fraction along the line, from the B-spline fields and the run's contract map
    xs = np.linspace(0, Lx, 6251)
    Bx = basis(Lx, Nx, xs)
    By = basis(Ly, Ny, np.array([Y_LINE]))[0]
    pm = np.squeeze(C.read_nodes(os.path.join(run, "aux.dat"), mesh.shape, 1))
    floor = 1e-16
    for f, ls, lab in ((first, "--", r"$t=0$"), (last, "-", f"$t={tend_h:.0f}$ h")):
        sol = f.replace("contract_", "sol_")
        u = C.read_nodes(sol, mesh.shape, len(mod.FIELDS))
        q = {n: Bx @ u[..., k] @ By for k, n in enumerate(mod.FIELDS)}
        cl = mod.to_contract(q, {"pore_mask": Bx @ pm @ By}, par)
        gas = np.clip(cl["gas_fraction"], floor, 1.0)
        axc.semilogy(xs * 1e6, gas, ls, color="k", lw=0.8, label=lab)
        if f == last:
            sed = 1.0 - (cl["ice_fraction"] + cl["gas_fraction"])
            ice = cl["ice_fraction"]
    axc.fill_between(xs * 1e6, floor, 10, where=sed > 0.5, color=SED_RGB, alpha=0.45, lw=0)
    axc.fill_between(xs * 1e6, floor, 10, where=(ice > 0.5), color=ICE_RGB, alpha=0.9, lw=0)
    axc.set_ylim(floor, 3)
    axc.set_xlim(0, Lx * 1e6)
    axc.set_xticks([0, 20, 40, 60])
    axc.set_yticks([1e-16, 1e-11, 1e-6, 1])
    axc.set_yticklabels(["1e-16", "1e-11", "1e-6", "1"])     # plain text: mathtext exponents print at 0.7x
    axc.set_xlabel(r"$x$ ($\mu$m)")
    axc.set_ylabel("gas fraction")
    axc.set_title("(c)", loc="left")

    # (d) budgets
    rows = B["rows"]
    th = np.array([r["t"] for r in rows]) / 3600
    L = 2.83e6
    lost = -np.array([r["dM"] for r in rows]) * 1e9
    out = np.array([r["out_M"] for r in rows]) * 1e9
    heat_in = (-np.array([r["out_E"] for r in rows]) + L * np.array([r["out_M"] for r in rows])) / L * 1e9
    axd.plot(th, lost, "-", color="#1f77b4", lw=1.8, label=r"$-\Delta M$")
    axd.plot(th, out, "--", color="k", lw=0.9, label=r"out, walls")
    axd.plot(th, heat_in, ":", color="#d62728", lw=1.3, label=r"heat in$/L$")
    axd.set_xlabel(r"$t$ (h)")
    axd.set_ylabel("water (\u00b5g/m)")
    axd.set_xlim(0, tend_h)
    ytop = max(lost.max(), out.max()) * 2.2
    axd.set_ylim(0, ytop)
    axd.set_yticks(np.arange(0, ytop, 40))
    axd.set_xticks([0, 12, 24])
    axd.set_title("(d)", loc="left")
    axd.legend(loc="upper left", frameon=False, handlelength=1.2, handletextpad=0.4, labelspacing=0.15, fontsize=7, borderaxespad=0.15)
    check_layout(fig)
    fig.savefig(a.out, dpi=400)
    fig.savefig(re.sub(r"\.pdf$", ".png", a.out), dpi=300)
    print("wrote", a.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
