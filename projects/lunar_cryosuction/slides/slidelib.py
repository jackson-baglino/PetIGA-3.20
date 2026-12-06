"""slidelib -- slide_rules.toml applied, and the shared pieces of every slide movie.

Every style value a movie uses comes from slide_rules.toml through this module; movie modules in
slides/movies/ call these helpers and do not set fonts, colors, widths or sizes themselves. The
structure follows the Enceladus manuscript figures (enceladus_DSM/studies/keff_sintering/figures/
figlib/style.py); the pixel renderer, boundary-table reader and encoder settings come from
postprocess/slide_movie.py, which made the movies in deck v4.

What is here:
  * rules, apply(), new_frame()            the 16:9 frame at its placed size, fonts, colors
  * bc_table(), conditions()               face conditions read from the run's own outp.txt; T_0 and G
                                           cross-checked against -temp and -grad_temp0
  * opening_snapshots(), frame_plan()      opening frame at t >= open_t_min_s; frames evenly in time
  * sigma_limit()                          one limit over every frame of every movie in a group
  * PixelMap, compose()                    one data sample per output pixel; ice over supersaturation
  * ice_swatch(), sigma_bar(), clock(), header(), face_lines(), regolith_bands(), dimensions()
  * Encoder                                frames piped to ffmpeg, H.264 with BT.709 tags, poster, last frame
"""
from __future__ import annotations

import math
import os
import re
import subprocess
import sys
import tomllib
from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import cmocean  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib import font_manager  # noqa: E402
from matplotlib.cm import ScalarMappable  # noqa: E402
from matplotlib.colors import Normalize, to_rgb  # noqa: E402
from matplotlib.patches import FancyArrowPatch, Rectangle  # noqa: E402
from scipy.spatial import Delaunay  # noqa: E402

SLIDES_DIR = Path(__file__).resolve().parent
PROJECT = SLIDES_DIR.parent
sys.path.insert(0, str(PROJECT / "postprocess"))
from pplib import RHO_AIR_DEFAULT, opt_float, read_opts, read_pvd, read_vts, rho_vs, supersaturation  # noqa: E402

RULES_PATH = Path(os.environ.get("SLIDE_RULES", SLIDES_DIR / "slide_rules.toml"))
with open(RULES_PATH, "rb") as _fh:
    RULES = tomllib.load(_fh)
FRAME, VIDEO, TIME, FONT, COLOR, LINE, LABEL, LAYOUT = (
    RULES[k] for k in ("frame", "video", "time", "font", "color", "line", "label", "layout"))
DAY = 86400.0


# ---------------------------------------------------------------------------------------------------------
# Frame and global style
# ---------------------------------------------------------------------------------------------------------
def apply():
    """Reset matplotlib, then apply the rules (fonts, colors). Called once per build."""
    matplotlib.rcdefaults()
    for name in FONT["files"]:
        p = os.path.join(FONT["files_dir"], name)
        if os.path.exists(p):
            font_manager.fontManager.addfont(p)
    plt.rcParams.update({
        "font.family": FONT["family"], "mathtext.fontset": FONT["mathtext"],
        "text.color": COLOR["ink"], "axes.edgecolor": COLOR["ink"],
        "xtick.color": COLOR["ink"], "ytick.color": COLOR["ink"],
    })


def frame_size(kind="full", placed_width_in=None, px=None):
    """(width_in, height_in, dpi) AT THE PLACED SIZE: 'full' is the 16:9 frame, 'pair' the wide frame of two runs
    side by side. placed_width_in: the width the movie has on its slide (registry 'placed_width_in'); every
    point size in the rules is then the size the audience sees. px: (width, height) in pixels, else the
    kind's own."""
    if kind == "pair":
        w, wpx, hpx = FRAME["pair_placed_width_in"], FRAME["width_px"], FRAME["pair_height_px"]
    else:
        w, wpx, hpx = FRAME["placed_width_in"], FRAME["width_px"], FRAME["height_px"]
    if px:
        wpx, hpx = px
    if placed_width_in:
        w = float(placed_width_in)
    dpi = wpx / w
    return w, hpx / dpi, dpi


def new_frame(kind="full", placed_width_in=None, px=None):
    w, h, dpi = frame_size(kind, placed_width_in, px)
    return plt.figure(figsize=(w, h), dpi=dpi, facecolor=COLOR["background"])


# ---------------------------------------------------------------------------------------------------------
# Boundary conditions, from the run's own outp.txt
# ---------------------------------------------------------------------------------------------------------
FACES = ("left", "right", "bottom", "top")


def bc_table(run):
    """{face: (phi, T, rho_v)} from the BOUNDARY CONDITIONS table of outp.txt."""
    txt = Path(run, "outp.txt").read_text(errors="replace")
    rows = {}
    for face, rest in re.findall(r"^\s*[xy] = \S+\s+\((left|right|bottom|top)\)\s+(.*)$", txt, re.M):
        if face in rows:
            continue
        cols = re.split(r"\s+(?=(?:Neumann|Dirichlet)\s)", rest.strip())
        if len(cols) >= 3:
            rows[face] = tuple(c.strip() for c in cols[:3])
    if len(rows) != 4:
        raise SystemExit(f"slidelib: could not read the boundary table of {run}/outp.txt (got {rows})")
    return rows


def _dirichlet(col):
    m = re.match(r"Dirichlet\s+([-\d.eE+]+)", col)
    return float(m.group(1)) if m else None


def _num(x):
    """A number for a label: no trailing zeros, mathtext minus."""
    return f"{x:.6g}"


def conditions(run, Lx_m, walls):
    """What the frame says about the run's boundaries, all from outp.txt.

    Returns a dict:
      header       '$T_0 = ...$, $G = ...$ K/m' or '..., isothermal'
      warm, cold   the end faces ('left'/'right') when there is a gradient, else None
      T0, G        center-line temperature [C] and applied gradient [K/m] (G = 0 when isothermal)
      vapor        {face: label} for faces that fix rho_v ('saturated', 'vapor at 99 % of saturation')
      sealed_all   True when no face fixes rho_v
      fixed        {face: True if the face fixes T or rho_v}
      insulated    faces with no heat flux
      wall_theta   {wall face: contact angle [deg]}

    T_0 is the mean of the two end-face temperatures and G their difference over the domain length;
    both are checked against the run's -temp and -grad_temp0 and a mismatch stops the build.
    """
    bcs = bc_table(run)
    opts = read_opts(run)
    rho_air = float(opt_float(opts, "-rho_air", RHO_AIR_DEFAULT) or RHO_AIR_DEFAULT)
    T = {f: _dirichlet(bcs[f][1]) for f in FACES}
    Tl, Tr = T["left"], T["right"]
    temp = float(opt_float(opts, "-temp", float("nan")))
    g0 = str(opts.get("-grad_temp0", "0,0,0")).split(",")
    gx_opt = abs(float(g0[0]))
    gy_opt = abs(float(g0[1])) if len(g0) > 1 else 0.0
    if gy_opt != 0.0:
        raise SystemExit(f"slidelib: {run} has a y gradient ({g0}); the header handles x gradients only")
    if Tl is None or Tr is None:
        raise SystemExit(f"slidelib: {run}: an end face has no fixed temperature; T_0 is not defined")
    T0 = 0.5 * (Tl + Tr)
    G = abs(Tl - Tr) / Lx_m
    # outp.txt prints T with 4 decimals: G is known to about 1e-4 K / Lx
    tol_G = max(0.02 * gx_opt, 2e-4 / Lx_m)
    if abs(T0 - temp) > 1e-3 or abs(G - gx_opt) > tol_G:
        raise SystemExit(f"slidelib: {run}: outp.txt gives T_0 {T0:.4f} C, G {G:.4g} K/m; the options give "
                         f"-temp {temp}, -grad_temp0 {g0}")
    if gx_opt == 0.0:
        G = 0.0
        header, warm, cold = LABEL["header_isothermal"] % _num(round(T0, 3)), None, None
    else:
        G = gx_opt                       # the applied value; outp.txt agrees within tol_G (checked above)
        header = LABEL["header_gradient"] % (_num(round(T0, 3)), _num(G))
        warm, cold = ("left", "right") if Tl > Tr else ("right", "left")
    vapor = {}
    for f in FACES:
        rv = _dirichlet(bcs[f][2])
        if rv is None:
            continue
        Tf = T[f] if T[f] is not None else T0
        h = rv / float(rho_vs(Tf, rho_air))
        # outp.txt prints rho_v with 5 significant figures: h within 1e-4 of 1 is saturated in print
        vapor[f] = LABEL["saturated"] if abs(h - 1.0) < 1e-4 else LABEL["held_humidity"] % round(100 * h)
    wall_theta = {}
    for f in walls:
        m = re.search(r"theta=([\d.]+)", bcs[f][0])
        wall_theta[f] = float(m.group(1)) if m else 90.0
    return {
        "header": header, "warm": warm, "cold": cold, "T0": T0, "G": G, "vapor": vapor,
        "sealed_all": not vapor,
        "fixed": {f: (T[f] is not None) or (f in vapor) for f in FACES},
        "insulated": [f for f in FACES if T[f] is None],
        "wall_theta": wall_theta,
    }


def hpc_dir(run):
    """The run's folder on the HPC, from its slurm.out ('Output folder (batch mode): ...'), or ''."""
    p = os.path.join(run, "slurm.out")
    if os.path.exists(p):
        m = re.search(r"Output folder \(batch mode\):\s*(\S+)", Path(p).read_text(errors="replace"))
        if m:
            return m.group(1)
    return ""


# ---------------------------------------------------------------------------------------------------------
# Snapshots and frame times
# ---------------------------------------------------------------------------------------------------------
def opening_snapshots(run, t_end_days=None):
    """[(t, vts)] from the first snapshot at t >= open_t_min_s up to t_end_days. Stops with a clear message
    when the snapshots are not reachable (vtkOut links to an external drive)."""
    vdir = os.path.join(run, "vtkOut")
    if os.path.islink(vdir) and not os.path.exists(vdir):
        raise SystemExit(f"slidelib: {vdir} links to {os.readlink(vdir)}, which is not mounted")
    snaps = [s for s in read_pvd(run) if s[0] >= TIME["open_t_min_s"]]
    if t_end_days is not None:
        snaps = [s for s in snaps if s[0] <= t_end_days * DAY + 1.0]
    if len(snaps) < 2:
        raise SystemExit(f"slidelib: {run}: fewer than two snapshots after t = {TIME['open_t_min_s']} s")
    return snaps


def frame_plan(snaps, max_seconds):
    """Snapshot index for each frame. Frames are evenly spaced in time from the opening snapshot to the
    last one, each showing the nearest earlier snapshot; there are at most len(snaps) frames, so the movie
    is at most len(snaps)/fps long. The last frame is the last snapshot."""
    fps = VIDEO["fps"]
    n = int(min(round(max_seconds * fps), len(snaps)))
    t = np.array([s[0] for s in snaps])
    tf = np.linspace(t[0], t[-1], n)
    idx = np.searchsorted(t, tf * (1 + 1e-12) + 1e-9, side="right") - 1
    idx[-1] = len(snaps) - 1
    return tf, np.clip(idx, 0, len(snaps) - 1)


def sigma_limit(runs_and_snaps, rho_airs):
    """One sigma limit for a group of movies: the rules' percentile of |sigma| in the air (phi_i < 0.5)
    over every snapshot each movie shows. Returns (limit, fraction of air samples beyond it)."""
    return limit_from_samples(sigma_samples(runs_and_snaps, rho_airs))


def sigma_samples(runs_and_snaps, rho_airs):
    """|sigma| samples in the air (phi_i < 0.5) of every snapshot shown, up to 40 000 per snapshot."""
    rng = np.random.default_rng(0)
    samp = []
    for (snaps, idx), rho_air in zip(runs_and_snaps, rho_airs):
        for k in np.unique(idx):
            f, _, _ = read_vts(snaps[k][1], want=("IcePhase", "VaporDensity", "Temperature"))
            s = np.abs(supersaturation(f["VaporDensity"], f["Temperature"], rho_air))[f["IcePhase"] < 0.5]
            samp.append(rng.choice(s, min(s.size, 40000), replace=False) if s.size else s)
    return np.concatenate(samp)


def limit_from_samples(allv):
    """(the rules' percentile of |sigma| samples, fraction beyond it)."""
    lim = float(np.percentile(allv, COLOR["sigma_percentile"])) or 1e-12
    return lim, float(np.mean(allv > lim))


def running_mean_time(t, J, window_s):
    """Time-weighted running mean of J over [t - w/2, t + w/2] (clipped to the record): the integral of J
    (trapezoids) over the window divided by its length, so short solver steps do not weigh more than long
    ones. Returns (mean at each t, cumulative integral of J from t[0])."""
    cJ = np.concatenate([[0.0], np.cumsum(0.5 * (J[1:] + J[:-1]) * np.diff(t))])
    lo = np.clip(t - 0.5 * window_s, t[0], t[-1])
    hi = np.clip(t + 0.5 * window_s, t[0], t[-1])
    return (np.interp(hi, t, cJ) - np.interp(lo, t, cJ)) / np.maximum(hi - lo, 1e-300), cJ


def collector_flux(run, window_days):
    """(t [s], 1-day time-weighted mean of the vapor flux out through x = 0 [kg/s per m], harvested share of
    the initial ice). J is J_vap_x0 of bflux.dat; the initial ice is ice_kg_per_m in the first row of
    water_budget.csv (postprocess/water_budget.py)."""
    import csv
    b = np.loadtxt(Path(run, "bflux.dat"), comments="#")
    t, J = b[:, 0], b[:, 2]
    with open(Path(run, "water_budget.csv")) as fh:
        M0 = float(next(csv.DictReader(fh))["ice_kg_per_m"])
    Jm, cJ = running_mean_time(t, J, window_days * DAY)
    return t, Jm, cJ / M0


# ---------------------------------------------------------------------------------------------------------
# Pixels
# ---------------------------------------------------------------------------------------------------------
class PixelMap:
    """Barycentric weights from the mesh nodes (B-spline control points, as every vtkOut .vts) to every
    output pixel of a panel, computed once; a field is then drawn at exactly one data sample per pixel.
    Pixels whose triangle is not a real mesh cell (the Delaunay hull of a non-convex mesh covers regolith)
    are outside the mesh."""

    def __init__(self, X, Y, extent, nx, ny):
        x0, x1, y0, y1 = extent
        self.px = x0 + (np.arange(nx) + 0.5) * (x1 - x0) / nx
        self.py = y0 + (np.arange(ny) + 0.5) * (y1 - y0) / ny
        PX, PY = np.meshgrid(self.px, self.py)
        pts = np.c_[X.ravel(), Y.ravel()]
        tri = Delaunay(pts)
        q = np.c_[PX.ravel(), PY.ravel()]
        simp = tri.find_simplex(q)
        inside = simp >= 0
        T_ = tri.transform[simp[inside]]
        bary = np.einsum("ijk,ik->ij", T_[:, :2], q[inside] - T_[:, 2])
        w3 = np.c_[bary, 1 - bary.sum(1)]
        verts = tri.simplices[simp[inside]]
        h_node = max(float(np.percentile(np.hypot(np.diff(X, axis=1), np.diff(Y, axis=1)), 99.9)),
                     float(np.percentile(np.hypot(np.diff(X, axis=0), np.diff(Y, axis=0)), 99.9)))
        ok = np.ptp(pts[verts], axis=1).max(axis=1) < 4.0 * h_node
        self.keep = np.flatnonzero(inside)[ok]
        self.verts, self.w3 = verts[ok], w3[ok]
        mask = np.zeros(q.shape[0], bool)
        mask[self.keep] = True
        self.mask = mask.reshape(ny, nx)
        self.shape = (ny, nx)
        self.h_node = h_node

    def __call__(self, field):
        out = np.full(self.shape[0] * self.shape[1], np.nan, np.float32)
        out[self.keep] = (field.ravel()[self.verts] * self.w3).sum(1)
        return out.reshape(self.shape)


def sigma_scale(lim):
    """(norm, exponent): the bar is in units of 10^exponent, symmetric about 0."""
    e = int(math.floor(math.log10(lim)))
    v = lim / 10.0 ** e
    return Normalize(-v, v), e


def cmap(name):
    """A cmocean map interpolated to the rules' number of levels, so a narrow sigma range shows no steps."""
    from matplotlib.colors import LinearSegmentedColormap
    base = getattr(cmocean.cm, name)
    return LinearSegmentedColormap.from_list(name + "_fine", base(np.linspace(0, 1, base.N)),
                                             N=int(COLOR["cmap_levels"]))


def compose(phi, sig, norm, e, mask):
    """RGB: supersaturation (balance, 0 white) under ice (cmocean ice over phi_i, opaque above 0.5 with an
    anti-aliased edge), regolith outside the mesh."""
    bal = cmap(COLOR["sigma_cmap"])
    ice = cmap(COLOR["ice_cmap"])
    v = norm.vmax
    rgb = bal(norm(np.clip(sig / 10.0 ** e, -v, v)))[..., :3]
    a = np.clip((phi - 0.45) / 0.1, 0, 1)[..., None]
    out = (1 - a) * rgb + a * ice(np.clip(phi, 0, 1))[..., :3]
    out[~mask] = to_rgb(COLOR["regolith"])
    return out


def ice_rgb():
    """The phi_i = 1 color: what the ice swatch shows."""
    return getattr(cmocean.cm, COLOR["ice_cmap"])(1.0)[:3]


# ---------------------------------------------------------------------------------------------------------
# Drawing helpers (figure-fraction rectangles; sizes from the rules)
# ---------------------------------------------------------------------------------------------------------
def _left_label(cax, s):
    cax.text(-0.05, 0.5, s, transform=cax.transAxes, ha="right", va="center", fontsize=FONT["label"])


def ice_swatch(fig, x, y, h):
    """The ice key: a square swatch of the phi_i = 1 color, its label on the right."""
    W, H = fig.get_size_inches()
    ax = fig.add_axes((x, y, h * H / W, h))
    ax.set_axis_off()
    ax.set_xticks([])
    ax.set_yticks([])
    ax.add_patch(Rectangle((0, 0), 1, 1, transform=ax.transAxes, facecolor=ice_rgb(),
                           edgecolor=COLOR["ink"], lw=LINE["bar_outline"]))
    lab = fig.text(x + h * H / W + 0.008, y + h / 2, LABEL["ice"], ha="left", va="center", fontsize=FONT["label"])
    return ax, lab


def sigma_bar(fig, x, y, w, h, norm, e, clipped):
    cax = fig.add_axes((x, y, w, h))
    cb = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap(COLOR["sigma_cmap"])), cax=cax,
                      orientation="horizontal", extend="both" if clipped > 0 else "neither", extendfrac=0.03)
    v = norm.vmax
    W = fig.get_size_inches()[0]
    # five ticks need about 3 in at the tick size; a shorter bar keeps -v, 0, +v
    ticks = [-v, -v / 2, 0, v / 2, v] if w * W >= 3.0 else [-v, 0, v]
    cb.set_ticks(ticks)
    cb.set_ticklabels([f"{t:.2g}".replace("-", "−") for t in ticks])
    cb.ax.tick_params(labelsize=FONT["tick"], width=LINE["bar_outline"], length=3, pad=2)
    cb.outline.set_linewidth(LINE["bar_outline"])
    _left_label(cax, LABEL["sigma"] % e)
    return cb


def _width_in(fig, s, size):
    """Width [in] of a text as drawn."""
    t = fig.text(0, 0, s, fontsize=size)
    w = t.get_window_extent(fig.canvas.get_renderer()).width / fig.dpi
    t.remove()
    return w


def top_strip(fig, yc_in, norm, e, clipped, with_clock=True):
    """The key strip, laid out in inches so it fits any frame width: the ice swatch at the left margin, the
    clock at the right margin, and the sigma bar (with its label) centered in the room between them, at most
    layout.domain.sigma_bar_in wide. Returns the clock text (or None). Stops when the bar would be too short."""
    L = LAYOUT["domain"]
    W, H = fig.get_size_inches()
    bh = L["bar_height"]
    _, lab = ice_swatch(fig, L["strip_margin"] / W, (yc_in - bh) / H, 2 * bh / H)
    ice_right = lab.get_window_extent(fig.canvas.get_renderer()).x1 / fig.dpi
    right = W - L["margin_right"]
    clk = None
    if with_clock:
        clk = clock(fig, right / W, yc_in / H)
        right -= _width_in(fig, stamp(999.9 * DAY), FONT["clock"])
    a = ice_right + L["strip_gap"] + _width_in(fig, LABEL["sigma"] % e, FONT["label"]) + 0.05
    b = right - L["strip_gap"] - 0.15                                   # 0.15: the bar's end triangles
    bw = min(L["sigma_bar_in"], b - a)
    if bw < 1.2:
        raise SystemExit(f"slidelib: no room for the sigma bar in a {W:.2f} in frame ({b - a:.2f} in)")
    x0 = a + 0.5 * (b - a - bw)
    sigma_bar(fig, x0 / W, (yc_in - 0.2 * bh) / H, bw / W, bh / H, norm, e, clipped)
    return clk


def clock(fig, x, y):
    return fig.text(x, y, "", ha="right", va="center", fontsize=FONT["clock"])


def stamp(t_s):
    return TIME["stamp"].format(days=t_s / DAY)


def text(fig, x, y, s, **kw):
    kw.setdefault("fontsize", FONT["label"])
    return fig.text(x, y, s, **kw)


def face_lines(ax, X, Y, cond, walls):
    """Non-wall faces: a solid accent line where the face drives the run (it fixes rho_v, or it sets the
    temperature of a gradient), a dashed muted line elsewhere. In an isothermal run a face held at T_0
    drives nothing, so it is dashed: the header already says the run is isothermal."""
    edges = {"left": (X[:, 0], Y[:, 0]), "right": (X[:, -1], Y[:, -1]),
             "bottom": (X[0, :], Y[0, :]), "top": (X[-1, :], Y[-1, :])}
    for f in FACES:
        if f in walls:
            continue
        ex, ey = edges[f]
        if f in cond["vapor"] or (cond["G"] != 0.0 and f in (cond["warm"], cond["cold"])):
            ax.plot(ex, ey, color=COLOR["accent"], lw=LINE["fixed_face"], zorder=4, clip_on=False,
                    solid_capstyle="butt")
        else:
            ax.plot(ex, ey, color=COLOR["muted"], lw=LINE["free_face"], ls=(0, LINE["free_face_dash"]),
                    zorder=4, clip_on=False)


def regolith_bands(ax, X, Y, walls, band, label_of):
    """A regolith band of thickness `band` (data units) beyond each wall face, and the wall's label written
    on the band (one label when every wall says the same). `label_of(face)` gives the text."""
    texts = {f: label_of(f) for f in walls}
    shown = walls[:1] if len(set(texts.values())) == 1 else walls
    x0, x1 = float(X.min()), float(X.max())
    out = []
    for f in walls:
        yb = float(Y.min()) - band if f == "bottom" else float(Y.max())
        ax.add_patch(Rectangle((x0, yb), x1 - x0, band, facecolor=COLOR["regolith"], lw=0, zorder=2))
        if f in shown:
            t = ax.text(0.5 * (x0 + x1), yb + 0.5 * band, texts[f], ha="center", va="center",
                        fontsize=FONT["label"], color=COLOR["ink"], zorder=5)
            t.set_gid("overlap_ok")             # written on its own band on purpose
            out.append(t)
    return out


def dimensions(fig, axl, axb, pw, ph, W, H, Lx_um, Ly_um, yb0, yb1):
    """Arrows for the domain's length (below the panel) and height (left of it), labelled in um."""
    ydim = axb - 0.32
    fig.add_artist(FancyArrowPatch((axl / W, ydim / H), ((axl + pw) / W, ydim / H), arrowstyle="<->",
                                   mutation_scale=12, color=COLOR["ink"], lw=LINE["dimension"],
                                   transform=fig.transFigure))
    fig.text((axl + pw / 2) / W, (ydim + 0.04) / H, LABEL["length"] % round(Lx_um), ha="center", va="bottom",
             fontsize=FONT["label"], bbox=dict(fc=COLOR["background"], ec="none", pad=1.5))
    xdim = axl - 0.30
    fig.add_artist(FancyArrowPatch((xdim / W, yb0), (xdim / W, yb1), arrowstyle="<->", mutation_scale=12,
                                   color=COLOR["ink"], lw=LINE["dimension"], transform=fig.transFigure))
    fig.text((xdim - 0.06) / W, 0.5 * (yb0 + yb1), LABEL["length"] % round(Ly_um), ha="right", va="center",
             fontsize=FONT["label"], rotation=90)


# ---------------------------------------------------------------------------------------------------------
# Checks and encoding
# ---------------------------------------------------------------------------------------------------------
def check(fig):
    """The hard checks (slides/check.py): fonts, overlaps, nothing off the frame. [] when clean."""
    from check import check_frame
    return check_frame(fig)


def rgb_of(fig):
    fig.canvas.draw()
    return np.asarray(fig.canvas.buffer_rgba())[..., :3].copy()


class Encoder:
    """Frames piped to ffmpeg as raw RGB; H.264 with the rules' codec settings and BT.709 tags."""

    def __init__(self, out, width_px, height_px, crf=None):
        self.out, self.w, self.h = str(out), width_px, height_px
        crf = VIDEO["crf"] if crf is None else crf
        c = VIDEO["color"]
        os.makedirs(os.path.dirname(os.path.abspath(self.out)), exist_ok=True)
        self.first = self.last = None
        self.n = 0
        self.proc = None
        self.args = lambda w, h: [
            "ffmpeg", "-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "rgb24", "-s", f"{w}x{h}",
            "-r", str(VIDEO["fps"]), "-i", "-",
            "-vf", f"scale={self.w}:{self.h}:out_color_matrix={c}:out_range=tv,format={VIDEO['pix_fmt']}",
            "-colorspace", c, "-color_primaries", c, "-color_trc", c, "-color_range", "tv",
            "-c:v", VIDEO["codec"], "-x264-params", f"colorprim={c}:transfer={c}:colormatrix={c}",
            "-preset", VIDEO["preset"], "-crf", str(crf), "-profile:v", "high", "-tune", VIDEO["tune"],
            "-r", str(VIDEO["fps"]), "-movflags", "+faststart", self.out]

    def add(self, rgb):
        if self.proc is None:
            h, w = rgb.shape[:2]
            self.proc = subprocess.Popen(self.args(w, h), stdin=subprocess.PIPE)
            self.first = rgb
        self.proc.stdin.write(np.ascontiguousarray(rgb, np.uint8).tobytes())
        self.last = rgb
        self.n += 1

    def close(self):
        self.proc.stdin.close()
        if self.proc.wait() != 0:
            raise SystemExit(f"slidelib: ffmpeg failed for {self.out}")
        stem = os.path.splitext(self.out)[0]
        plt.imsave(stem + "_lastframe.png", self.last)
        # the poster is the first frame decoded from the movie, as PowerPoint shows it
        subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-i", self.out, "-frames:v", "1", "-vf",
                        "zscale=matrixin=709:rangein=limited:range=full,format=rgb24", stem + "_poster.png"],
                       check=True)
