#!/usr/bin/env python3
"""slide_movie.py -- conference movie of a 2D run: ice over the vapor saturation, with the domain's dimensions,
its boundary conditions and the time on every frame.

    venv_cryosuction/bin/python postprocess/slide_movie.py --dir <run> --out <file.mp4>
        [--t-end DAYS] [--max-seconds 8] [--walls bottom,top] [--name-left TEXT] [--name-right TEXT]
        [--width-px 1920] [--max-height-px 1080] [--sigma-lim S] [--check]

WHAT EACH FRAME SHOWS (the style of the AGU deck and of the manuscript figures)
  * Air: supersaturation sigma = rho_v / rho_vs^I(T) - 1 (pplib.supersaturation, the solver's RhoVS_I with the
    staged -rho_air) on cmocean 'balance', symmetric about 0: white is saturated over flat ice, blue under, red
    over. The limit is the 99.5th percentile of |sigma| in the air over the frames used (values beyond it take the
    end colours; the bar shows arrows then).
  * Ice: cmocean 'ice' over the phase field itself, transparent below phi = 0.5 (as the manuscript), with a thin
    line at phi = 0.5 so ice stays visible against saturated (white) air.
  * Regolith: everything inside the frame but outside the mesh, in tan, plus a tan band beyond each face listed in
    --walls.
  * Boundary conditions: read from the run's own outp.txt ("BOUNDARY CONDITIONS" table), one label per face (faces
    with the same conditions share a label): Dirichlet T as its value, Dirichlet rho_v as the sigma it imposes at
    that face's temperature, Neumann as "insulated" / "no vapor flux", the wall contact angle. End faces that fix a
    value are drawn as a solid line in the deck's accent colour; sealed and insulated end faces as a dashed line.
  * Dimensions: arrows for the domain's length and height (mesh bounding box), labelled in um.
  * Time since the start, in days, top right.

FRAME CHOICE
  Snapshots from pf.pvd up to --t-end, thinned evenly so the movie lasts at most --max-seconds at up to 30 fps; the
  last snapshot used is always the last frame (PowerPoint holds it when the movie ends). With few snapshots the
  frame rate drops (never below 3 fps) rather than repeating frames.

RENDERING
  The mesh nodes (B-spline control points, as every vtkOut .vts; see README) are triangulated once and every
  output pixel of the domain panel gets its barycentric weights once; each frame is then a weighted sum, so a
  frame is drawn at exactly one data sample per pixel, with no resampling by matplotlib. Pixels outside the mesh
  are regolith.

OUTPUT
  <out>.mp4 (H.264, yuv420p, BT.709 tagged, +faststart: plays in PowerPoint on Windows and macOS), <out>_poster.png
  (first frame, decoded as PowerPoint does, for the poster image) and <out>_lastframe.png. --check runs figcheck on
  the last frame (overlaps; fonts at least 7 pt at the 13.33 in slide width) and stops.
"""
from __future__ import annotations

import argparse
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile

import matplotlib
import numpy as np

matplotlib.use("Agg")
import cmocean  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib import font_manager  # noqa: E402
from matplotlib.colors import Normalize  # noqa: E402
from scipy.spatial import Delaunay  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pplib import RHO_AIR_DEFAULT, opt_float, read_opts, read_vts, rho_vs, supersaturation  # noqa: E402

# AGU deck theme (BaglinoJackson_AGU2026_draft_v4.pptx theme1.xml) and the slide figures' fonts
BG, INK, MUTED, ACCENT = "#EEF2F5", "#1C2229", "#66707C", "#8A1F2E"
REGOLITH = "#b8ab95"
DPI = 160
FRANKLIN = "/Applications/Microsoft PowerPoint.app/Contents/Resources/DFonts"
for _n in ("Franklin Gothic Book.ttf", "Franklin Gothic Demi.ttf"):
    if os.path.exists(os.path.join(FRANKLIN, _n)):
        font_manager.fontManager.addfont(os.path.join(FRANKLIN, _n))
plt.rcParams.update({"font.family": ["Franklin Gothic Book", "DejaVu Sans"], "mathtext.fontset": "cm",
                     "text.color": INK, "axes.edgecolor": INK, "xtick.color": INK, "ytick.color": INK})
FS = 15            # label size [pt] on a 12 in (1920 px) wide frame


def snapshots(run):
    txt = open(os.path.join(run, "pf.pvd")).read()
    return [(float(t), os.path.join(run, f)) for t, f in re.findall(r'timestep="([^"]+)"[^>]*file="([^"]+)"', txt)]


def bc_table(run):
    """{face: (phi, T, rho)} from the BOUNDARY CONDITIONS table of outp.txt; face in left/right/bottom/top."""
    txt = open(os.path.join(run, "outp.txt"), errors="replace").read()
    rows = {}
    for face, rest in re.findall(r"^\s*[xy] = \S+\s+\((left|right|bottom|top)\)\s+(.*)$", txt, re.M):
        if face in rows:
            continue
        cols = re.split(r"\s+(?=(?:Neumann|Dirichlet)\s)", rest.strip())
        if len(cols) >= 3:
            rows[face] = tuple(c.strip() for c in cols[:3])
    if len(rows) != 4:
        sys.exit(f"slide_movie: could not read the boundary table of {run}/outp.txt (got {rows})")
    return rows


def tfmt(T, ref):
    """T with enough decimals that the faces' temperatures differ in print."""
    d = max((abs(T - r) for r in ref if abs(T - r) > 0), default=1.0)
    nd = max(1, min(4, math.ceil(-math.log10(d)) + 1)) if d < 1 else 1
    return f"{T:.{nd}f}".replace("-", "-")


def sigfmt(s, tol=5e-7):
    """sigma for a label; values within the precision of the printed rho_v (tol) read as 0."""
    if abs(s) < tol:
        return r"$\sigma = 0$"
    m, e = f"{s:.1e}".split("e")
    return rf"$\sigma = {m}\times10^{{{int(e)}}}$"


def face_text(face, row, temps, rho_air, wall, name):
    """Label lines for one face."""
    phi, T, rho = row
    lines = [name] if name else []
    mT = re.match(r"Dirichlet\s+(-?[\d.]+)", T)
    Tv = float(mT.group(1)) if mT else None
    mth = re.search(r"theta=([\d.]+)", phi)
    if wall:
        th = float(mth.group(1)) if mth else 90.0
        lines.append(rf"regolith, $\theta = {th:.0f}^\circ$")
    lines.append(rf"$T = {tfmt(Tv, temps)}$ °C" if Tv is not None else "insulated")
    mr = re.match(r"Dirichlet\s+([\d.eE+-]+)", rho)
    if mr:
        Tref = Tv if Tv is not None else temps[0]
        rv = float(mr.group(1))
        s = rv / float(rho_vs(Tref, rho_air)) - 1.0
        # outp.txt prints rho_v with 5 significant figures: sigma below twice its half-ulp is not resolved
        mant = mr.group(1).split("e")[0].split("E")[0]
        nd = len(mant.split(".")[1]) if "." in mant else 0
        tol = 2 * 0.5 * 10 ** (-nd) * 10 ** math.floor(math.log10(rv)) / rv
        lines.append(sigfmt(s, tol))
    else:
        lines.append("no vapor flux")
    return lines


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--t-end", type=float, default=None, help="last time shown [days] (default: the whole run)")
    ap.add_argument("--max-seconds", type=float, default=8.0)
    ap.add_argument("--walls", default="", help="faces that are regolith walls, comma list of bottom,top,left,right")
    ap.add_argument("--name-left", default="", help="first line of the left face's label (e.g. 'collector')")
    ap.add_argument("--name-right", default="")
    ap.add_argument("--width-px", type=int, default=1920)
    ap.add_argument("--max-height-px", type=int, default=1080)
    ap.add_argument("--sigma-lim", type=float, default=None)
    ap.add_argument("--crf", type=int, default=16)
    ap.add_argument("--check", action="store_true", help="figcheck the last frame and stop")
    ap.add_argument("--flux-panel", action="store_true",
                    help="add a panel under the domain: vapor flux out through the x = 0 face (bflux.dat J_vap_x0, "
                         "1-day running mean) drawn up to the current time, and the harvested share of the initial "
                         "ice (time integral of J over rho_ice * initial ice area, water_budget.csv), as "
                         "studies/cryosuction/scripts/plot_collector_flux.py")
    a = ap.parse_args()

    run = os.path.abspath(a.dir)
    opts = read_opts(run)
    rho_air = float(opt_float(opts, "-rho_air", RHO_AIR_DEFAULT) or RHO_AIR_DEFAULT)
    steps = snapshots(run)
    if a.t_end is not None:
        steps = [s for s in steps if s[0] <= a.t_end * 86400 + 1]
    nmax = int(a.max_seconds * 30)
    idx = np.unique(np.round(np.linspace(0, len(steps) - 1, min(len(steps), nmax))).astype(int))
    steps = [steps[i] for i in idx]
    fps = min(30.0, max(3.0, len(steps) / (a.max_seconds - 0.05)))
    print(f"slide_movie: {len(steps)} frames ({steps[0][0] / 86400:.2f}-{steps[-1][0] / 86400:.2f} d) at "
          f"{fps:.3g} fps = {len(steps) / fps:.2f} s")

    f0, X, Y = read_vts(steps[0][1], want=("IcePhase",))
    X, Y = X * 1e6, Y * 1e6
    x0, x1, y0, y1 = X.min(), X.max(), Y.min(), Y.max()
    Lx, Ly = x1 - x0, y1 - y0
    bcs = bc_table(run)
    walls = [w for w in a.walls.split(",") if w]
    temps = [float(m) for r in bcs.values() for m in re.findall(r"Dirichlet\s+(-?[\d.]+)\s+C", r[1])] or \
        [float(opts.get("-temp", -20))]

    # ---- layout (inches) --------------------------------------------------------------------------------
    W = a.width_px / DPI
    band = 0.06 * min(Lx, Ly) if walls else 0.0                    # regolith band beyond wall faces [um]
    vy0 = y0 - (band if "bottom" in walls else 0.0)
    vy1 = y1 + (band if "top" in walls else 0.0)
    ml, mr = 0.95, 0.35                                            # left: Ly arrow; right margin
    top_strip, lab_above = 0.95, 0.80                              # colour bars + time; end-face labels
    below = 0.95
    fluxh = 2.2 if a.flux_panel else 0.0
    below += fluxh
    pw = W - ml - mr
    ph = pw * (vy1 - vy0) / Lx
    Hmax = a.max_height_px / DPI
    if top_strip + lab_above + ph + below + 0.15 > Hmax:           # too tall: shrink the panel to fit
        ph = Hmax - (top_strip + lab_above + below + 0.15)
        pw = ph * Lx / (vy1 - vy0)
    H = top_strip + lab_above + ph + below + 0.15
    Hpx = min(int(math.ceil(H * DPI / 2) * 2), a.max_height_px - a.max_height_px % 2)
    H = Hpx / DPI
    axl = ml + (W - ml - mr - pw) / 2
    axb = below + 0.15
    fig = plt.figure(figsize=(W, H), dpi=DPI, facecolor=BG)
    ax = fig.add_axes((axl / W, axb / H, pw / W, ph / H))
    ax.set_xlim(x0, x1); ax.set_ylim(vy0, vy1)
    ax.set_aspect("equal"); ax.axis("off"); ax.set_xticks([]); ax.set_yticks([])

    # ---- pixel grid and barycentric weights ------------------------------------------------------------
    nx, ny = int(round(pw * DPI)), int(round(ph * DPI))
    px = x0 + (np.arange(nx) + 0.5) * Lx / nx
    py = vy0 + (np.arange(ny) + 0.5) * (vy1 - vy0) / ny
    PX, PY = np.meshgrid(px, py)
    pts = np.c_[X.ravel(), Y.ravel()]
    tri = Delaunay(pts)
    q = np.c_[PX.ravel(), PY.ravel()]
    simp = tri.find_simplex(q)
    inside = simp >= 0
    # the Delaunay hull of a non-convex mesh (dogbone, wedge, rough pore) covers regolith: keep only pixels whose
    # triangle is small (a real mesh cell), measured against the local node spacing
    T_ = tri.transform[simp[inside]]
    bary = np.einsum("ijk,ik->ij", T_[:, :2], q[inside] - T_[:, 2])
    w3 = np.c_[bary, 1 - bary.sum(1)]
    verts = tri.simplices[simp[inside]]
    h_node = max(float(np.percentile(np.hypot(np.diff(X, axis=1), np.diff(Y, axis=1)), 99.9)),
                 float(np.percentile(np.hypot(np.diff(X, axis=0), np.diff(Y, axis=0)), 99.9)))
    ext = np.ptp(pts[verts], axis=1).max(axis=1)
    ok = ext < 4.0 * h_node
    keep = np.flatnonzero(inside)[ok]
    verts, w3 = verts[ok], w3[ok]
    mask = np.zeros(q.shape[0], bool); mask[keep] = True
    mask = mask.reshape(ny, nx)
    print(f"  panel {nx} x {ny} px, {mask.mean() * 100:.1f} % mesh, node spacing {h_node:.3g} um")

    def img(field):
        out = np.full(q.shape[0], np.nan, np.float32)
        out[keep] = (field.ravel()[verts] * w3).sum(1)
        return out.reshape(ny, nx)

    # ---- pass 1: sigma limit ---------------------------------------------------------------------------
    if a.sigma_lim is None:
        samp = []
        rng = np.random.default_rng(0)
        for _, fn in steps:
            f, _, _ = read_vts(fn, want=("IcePhase", "VaporDensity", "Temperature"))
            s = np.abs(supersaturation(f["VaporDensity"], f["Temperature"], rho_air))[f["IcePhase"] < 0.5]
            samp.append(rng.choice(s, min(s.size, 40000), replace=False) if s.size else s)
        allv = np.concatenate(samp)
        lim = float(np.percentile(allv, 99.5)) or 1e-12
        clipped = float(np.mean(allv > lim))
    else:
        lim, clipped = a.sigma_lim, 0.0
    e = int(math.floor(math.log10(lim)))
    scale = 10.0 ** e
    vlim = lim / scale
    print(f"  sigma limit +-{lim:.4g} (bar in units of 1e{e})")
    norm = Normalize(-vlim, vlim)
    bal, icecm = cmocean.cm.balance, cmocean.cm.ice
    reg_rgb = np.array(matplotlib.colors.to_rgb(REGOLITH))

    def compose(phi_i, sig_i):
        rgb = bal(norm(np.clip(sig_i / scale, -vlim, vlim)))[..., :3]
        a_ = np.clip((phi_i - 0.45) / 0.1, 0, 1)[..., None]            # anti-aliased edge around phi = 0.5
        ice = icecm(np.clip(phi_i, 0, 1))[..., :3]
        out = (1 - a_) * rgb + a_ * ice
        out[~mask] = reg_rgb
        return out

    im = ax.imshow(np.zeros((ny, nx, 3)), origin="lower", extent=(x0, x1, vy0, vy1), interpolation="none",
                   zorder=1)
    cont = [None]

    # ---- faces, labels, dimensions -----------------------------------------------------------------------
    def edge(face):
        return {"left": (X[:, 0], Y[:, 0]), "right": (X[:, -1], Y[:, -1]),
                "bottom": (X[0, :], Y[0, :]), "top": (X[-1, :], Y[-1, :])}[face]

    for face in ("left", "right", "bottom", "top"):
        if face in walls:
            continue
        ex, ey = edge(face)
        fixed = bcs[face][1].startswith("Dirichlet") or bcs[face][2].startswith("Dirichlet")
        ax.plot(ex, ey, color=ACCENT if fixed else MUTED, lw=3.0 if fixed else 1.8,
                ls="-" if fixed else (0, (4, 2.5)), zorder=4, clip_on=False, solid_capstyle="butt")
    names = {"left": a.name_left, "right": a.name_right}
    labels = {f: face_text(f, bcs[f], temps, rho_air, f in walls, names.get(f, "")) for f in bcs}
    yA = (axb + ph + 0.12) / H                                       # above the panel
    fig.text(axl / W, yA, "\n".join(labels["left"]), ha="left", va="bottom", fontsize=FS, linespacing=1.3)
    fig.text((axl + pw) / W, yA, "\n".join(labels["right"]), ha="right", va="bottom", fontsize=FS,
             linespacing=1.3)
    if labels["top"] == labels["bottom"]:
        tb = [("bottom", ", ".join(labels["bottom"]))]
    else:
        tb = [("top", ", ".join(labels["top"])), ("bottom", ", ".join(labels["bottom"]))]
    for face, txt in tb:
        name = "walls" if (len(tb) == 1 and face in walls) else face
        txt = f"{name}: {txt}" if len(tb) == 1 or face not in walls else txt
        if face == "top":
            fig.text((axl + pw / 2) / W, yA, txt, ha="center", va="bottom", fontsize=FS)
        else:
            fig.text((axl + pw / 2) / W, (axb - 0.62) / H, txt, ha="center", va="top", fontsize=FS)
    # dimension arrows
    ydim = (axb - 0.30) / H
    fig.add_artist(matplotlib.patches.FancyArrowPatch((axl / W, ydim), ((axl + pw) / W, ydim),
                   arrowstyle="<->", mutation_scale=12, color=INK, lw=1.1, transform=fig.transFigure))
    fig.text((axl + pw / 2) / W, ydim + 0.04 / H, f"{Lx:.0f} µm", ha="center", va="bottom", fontsize=FS,
             bbox=dict(fc=BG, ec="none", pad=1.5))
    yb0, yb1 = (axb + (y0 - vy0) / (vy1 - vy0) * ph) / H, (axb + (y1 - vy0) / (vy1 - vy0) * ph) / H
    xdim = (axl - 0.28) / W
    fig.add_artist(matplotlib.patches.FancyArrowPatch((xdim, yb0), (xdim, yb1), arrowstyle="<->",
                   mutation_scale=12, color=INK, lw=1.1, transform=fig.transFigure))
    fig.text(xdim - 0.05 / W, (yb0 + yb1) / 2, f"{Ly:.0f} µm", ha="right", va="center", fontsize=FS,
             rotation=90)

    # ---- colour bars and time, top strip --------------------------------------------------------------
    yc = (H - 0.42) / H
    # proportional to the frame width, so a narrower frame (two movies per slide) keeps the same arrangement
    cax_i = fig.add_axes((0.09, yc, 0.17, 0.17 / H))
    cax_s = fig.add_axes((0.42, yc, 0.28, 0.17 / H))
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=Normalize(0, 1), cmap=icecm), cax=cax_i, orientation="horizontal",
                      ticks=[0, 0.5, 1])
    cax_i.text(-0.04, 0.5, r"$\phi_i$", transform=cax_i.transAxes, ha="right", va="center", fontsize=FS + 2)
    cb2 = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=bal), cax=cax_s, orientation="horizontal",
                       extend="both" if clipped > 0 else "neither", extendfrac=0.03)
    cb2.set_ticks([-vlim, -vlim / 2, 0, vlim / 2, vlim])
    cb2.set_ticklabels([f"{v:.2g}" for v in (-vlim, -vlim / 2, 0, vlim / 2, vlim)])
    cax_s.text(-0.06, 0.5, rf"$\sigma$ [$\times10^{{{e}}}$]", transform=cax_s.transAxes, ha="right", va="center",
               fontsize=FS + 2)
    for c in (cb, cb2):
        c.ax.tick_params(labelsize=FS - 2, width=0.8, length=3, pad=2)
        c.outline.set_linewidth(0.8)
    clock = fig.text((W - 0.35) / W, yc + 0.085 / H, "", ha="right", va="center", fontsize=FS + 5)

    flux = None
    if a.flux_panel:
        import csv
        b = np.loadtxt(os.path.join(run, "bflux.dat"), comments="#")
        tb, J = b[:, 0], b[:, 2]
        with open(os.path.join(run, "water_budget.csv")) as fh:
            M0 = float(next(csv.DictReader(fh))["ice_kg_per_m"])
        # 1-day running mean on the (uneven) step series, by time
        cJ = np.concatenate([[0.0], np.cumsum(0.5 * (J[1:] + J[:-1]) * np.diff(tb))])
        half = 0.5 * 86400
        lo, hi = np.clip(tb - half, tb[0], tb[-1]), np.clip(tb + half, tb[0], tb[-1])
        Jm = (np.interp(hi, tb, cJ) - np.interp(lo, tb, cJ)) / np.maximum(hi - lo, 1.0)
        harv = cJ / M0
        unit = 1e9 * 86400                                          # kg/s/m -> ug/m/day
        fax = fig.add_axes((axl / W, 0.55 / H, pw / W, (fluxh - 0.85) / H))
        fax.set_facecolor(BG)
        for sp in ("top", "right"):
            fax.spines[sp].set_visible(False)
        tmax = steps[-1][0]
        fax.set_xlim(0, tmax / 86400); fax.set_ylim(min(0.0, 1.1 * (Jm * unit).min()), 1.12 * (Jm * unit).max())
        fax.tick_params(labelsize=FS - 2)
        fax.set_xlabel("time [days]", fontsize=FS)
        fax.set_ylabel(r"$J_c$ [µg m$^{-1}$ day$^{-1}$]", fontsize=FS)
        fax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _p: f"{v:,.0f}"))
        (fl_line,) = fax.plot([], [], color=ACCENT, lw=2.4)
        (fl_dot,) = fax.plot([], [], "o", ms=7, mfc=ACCENT, mec="white", mew=1.4)
        fl_txt = fax.text(1.0, 1.02, "", transform=fax.transAxes, ha="right", va="bottom", fontsize=FS)
        fax.set_title("vapor flux out through the collector (1-day mean, per meter of depth)", loc="left",
                      fontsize=FS, color=MUTED, pad=4)
        flux = (tb, Jm * unit, harv, fl_line, fl_dot, fl_txt)
        print(f"  flux panel: M0 {M0:.4e} kg/m, harvested {100 * harv[-1]:.1f} % by {tb[-1] / 86400:.1f} d, "
              f"peak 1-day mean {(Jm * unit).max():.4g} ug/m/day")

    def draw(fn, t):
        f, _, _ = read_vts(fn, want=("IcePhase", "VaporDensity", "Temperature"))
        p = img(np.clip(f["IcePhase"], 0, 1))
        s = img(supersaturation(f["VaporDensity"], f["Temperature"], rho_air))
        im.set_data(compose(np.nan_to_num(p), np.nan_to_num(s)))
        if cont[0] is not None:
            cont[0].remove()
        cont[0] = ax.contour(px, py, np.where(mask, np.nan_to_num(p), 0.0), levels=[0.5], colors=INK,
                             linewidths=0.9, zorder=3)
        if flux is not None:
            tb, Jp, harv, ln, dot, txt = flux
            k = np.searchsorted(tb, t, side="right")
            ln.set_data(tb[:k] / 86400, Jp[:k]); dot.set_data([tb[k - 1] / 86400], [Jp[k - 1]])
            txt.set_text(f"harvested: {100 * harv[k - 1]:.1f} % of the initial ice")
        d = t / 86400
        clock.set_text(f"t = {d:.1f} days" if d < 99.95 else f"t = {d:.0f} days")

    if a.check:
        draw(steps[-1][1], steps[-1][0])
        sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
        from figcheck import check_figure
        probs = check_figure(fig, min_pt=7.0, placed_width_in=13.333 * 0.95)
        fig.savefig(os.path.splitext(a.out)[0] + "_check.png", dpi=DPI, facecolor=BG)
        print("figcheck:", "PASS" if not probs else "")
        for pr in probs:
            print("  ", pr)
        sys.exit(1 if probs else 0)

    tmp = tempfile.mkdtemp(prefix="slide_movie_")
    try:
        for k, (t, fn) in enumerate(steps):
            draw(fn, t)
            fig.savefig(os.path.join(tmp, f"f{k:05d}.png"), dpi=DPI, facecolor=BG)
            if k % 40 == 0:
                print(f"  frame {k}/{len(steps)}", flush=True)
        os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
        subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-framerate", f"{fps:.6g}", "-i",
                        os.path.join(tmp, "f%05d.png"),
                        "-vf", "scale=out_color_matrix=bt709:out_range=tv,format=yuv420p",
                        "-colorspace", "bt709", "-color_primaries", "bt709", "-color_trc", "bt709",
                        "-color_range", "tv", "-c:v", "libx264",
                        "-x264-params", "colorprim=bt709:transfer=bt709:colormatrix=bt709",
                        "-preset", "slow", "-crf", str(a.crf), "-profile:v", "high", "-tune", "animation",
                        "-r", "30", "-movflags", "+faststart", a.out], check=True)
        stem = os.path.splitext(a.out)[0]
        shutil.copy(os.path.join(tmp, f"f{len(steps) - 1:05d}.png"), stem + "_lastframe.png")
        subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-i", a.out, "-frames:v", "1", "-vf",
                        "zscale=matrixin=709:rangein=limited:range=full,format=rgb24", stem + "_poster.png"],
                       check=True)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    print(f"  wrote {a.out} ({os.path.getsize(a.out) / 1e6:.1f} MB, {a.width_px} x {Hpx} px, "
          f"{len(steps) / fps:.2f} s)")


if __name__ == "__main__":
    main()
