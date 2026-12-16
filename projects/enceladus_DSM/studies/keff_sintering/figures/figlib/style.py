"""figlib.style -- figure_rules.toml applied, and the shared drawing helpers.

Every style value a figure uses comes from figure_rules.toml through this
module. Figure modules call these helpers; they do not set fonts, colours,
widths or sizes themselves (tests/lint_figs.py enforces it).

The snapshot helpers here (field, scalebar, sigma colour bar, circled marks)
were taken from postprocess/plot_keff_snapshots.py and make_neck_movie.py.
They are copies, not imports, on purpose: postprocess/ is staged into every
run folder so a downloaded run can be re-plotted on its own, and must not
depend on this tree; the manuscript figures, in turn, must take every style
value from the rules file, which those scripts do not read.
"""
from __future__ import annotations

import os
import tomllib
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.transforms as mtransforms
from matplotlib.cm import ScalarMappable
from matplotlib.colors import AsinhNorm, ListedColormap, to_rgba
from matplotlib.patches import Rectangle
from matplotlib.ticker import FuncFormatter
import cmocean

FIG_DIR = Path(__file__).resolve().parents[1]
RULES_PATH = Path(os.environ.get("FIG_RULES", FIG_DIR / "figure_rules.toml"))
MM = 1.0 / 25.4
DAY = 86400.0


def _load():
    with open(RULES_PATH, "rb") as fh:
        return tomllib.load(fh)


RULES = _load()
PAGE, FONT, COLOR, LINE, LABEL = (RULES[k] for k in ("page", "font", "color", "line", "label"))
CONTENT, FIT, LAYOUT = RULES["content"], RULES["fit"], RULES["layout"]


# ---------------------------------------------------------------------------
# Global state
# ---------------------------------------------------------------------------
def apply():
    """Reset matplotlib to its defaults, then apply the rules. Called once per
    build, before any figure is made, so nothing from a user matplotlibrc or a
    previous figure leaks in."""
    matplotlib.rcdefaults()
    rc = dict(FONT["rc"])
    rc.update({
        "font.size": FONT["tick_label"],
        "axes.labelsize": FONT["axis_label"],
        "xtick.labelsize": FONT["tick_label"],
        "ytick.labelsize": FONT["tick_label"],
        "legend.fontsize": FONT["annotation"],
        "axes.linewidth": LINE["axis"],
        "xtick.major.width": LINE["axis"],
        "ytick.major.width": LINE["axis"],
        "xtick.major.size": LINE["tick_length"],
        "ytick.major.size": LINE["tick_length"],
        "xtick.minor.width": 0.75 * LINE["axis"],
        "ytick.minor.width": 0.75 * LINE["axis"],
        "axes.spines.top": False,
        "axes.spines.right": False,
        "text.color": COLOR["ink"],
        "axes.labelcolor": COLOR["ink"],
        "axes.edgecolor": COLOR["ink"],
        "xtick.color": COLOR["ink"],
        "ytick.color": COLOR["ink"],
        "legend.frameon": False,
        "savefig.transparent": PAGE["transparent"],
        "savefig.dpi": PAGE["dpi"],
        "pdf.compression": 6,
        "path.simplify": True,
        "svg.hashsalt": "enceladus",
    })
    matplotlib.rcParams.update(rc)


def figure(height_mm: float):
    """A figure at the page width and the given height [mm]."""
    if height_mm > PAGE["max_height_mm"]:
        raise ValueError(f"figure height {height_mm:.1f} mm exceeds {PAGE['max_height_mm']} mm")
    return plt.figure(figsize=(PAGE["width_mm"] * MM, height_mm * MM))


# ---------------------------------------------------------------------------
# Colours and labels
# ---------------------------------------------------------------------------
def colors_temperature(Ts):
    """{T: colour}, evenly spaced over the rules' span of the temperature map,
    in ascending T."""
    cm = getattr(cmocean.cm, COLOR["temperature_cmap"])
    c0, c1 = COLOR["temperature_span"]
    Ts = sorted(Ts)
    return {T: cm(c0 + (c1 - c0) * i / max(1, len(Ts) - 1)) for i, T in enumerate(Ts)}


def colors_porosity(phis):
    """{phi: colour}: the rules' distinct hues, in ascending porosity."""
    phis = sorted(phis)
    pal = COLOR["porosity"]
    if len(phis) > len(pal):
        raise ValueError(f"{len(phis)} porosities, only {len(pal)} colours in the rules")
    return {p: pal[i] for i, p in enumerate(phis)}


def label(key: str, *args) -> str:
    """A symbol label from the rules, with %-arguments filled in."""
    s = LABEL[key]
    return s % args if args else s


def ref_sub(theta_r: float) -> str:
    """Subscript of a normalized quantity: '0' at the opening frame, 'r' at a
    later reference age."""
    return "0" if theta_r == 0 else r"\mathrm{r}"


def bold(s: str) -> str:
    """Bold text in cmr10 (which has no bold face): mathtext cmb10."""
    return r"$\mathbf{" + s.replace(" ", r"\ ") + "}$"


# ---------------------------------------------------------------------------
# Axes
# ---------------------------------------------------------------------------
def panel_label(ax, letter: str, dx: float, dy: float):
    """'(a)' at axes-fraction offset (dx, dy) from the axes origin."""
    ax.text(dx, dy, bold(f"({letter})"), transform=ax.transAxes,
            fontsize=FONT["panel_label"], va="bottom", ha="left", color=COLOR["ink"])


def panel_label_fig(fig, letter: str, x: float, y: float):
    """'(a)' at figure-fraction (x, y), for panels without one axes."""
    fig.text(x, y, bold(f"({letter})"), fontsize=FONT["panel_label"], va="center",
             ha="left", color=COLOR["ink"])


def curve(ax, x, y, color, thin=False, **kw):
    """A data curve (measured samples joined)."""
    return ax.plot(x, y, color=color, lw=LINE["curve_thin"] if thin else LINE["curve"], **kw)


def band(ax, x, lo, hi, color):
    ax.fill_between(x, lo, hi, color=color, alpha=COLOR["band_alpha"], lw=0)


def reference_line(ax, x, y, **kw):
    """A fitted or theory line: ink, dashed."""
    return ax.plot(x, y, color=COLOR["reference_line"], lw=LINE["reference"], ls="--", **kw)


def guide_v(ax, x):
    ax.axvline(x, color=COLOR["guide"], lw=LINE["guide"], ls=":", zorder=0)


def guide_h(ax, y):
    ax.axhline(y, color=COLOR["reference_line"], lw=LINE["reference"], ls="--", zorder=1)


def shade_x(ax, x0, x1):
    ax.axvspan(x0, x1, color=COLOR["shade"], lw=0, zorder=0)


def dots(ax, x, y, color, z=2.0):
    """Measured samples as dots (a scatter of real samples, none interpolated)."""
    ax.plot(x, y, ls="none", marker="o", ms=LINE["dot_size"], mew=0.3, mec="white",
            color=color, alpha=0.9, zorder=z)


def scatter(ax, x, y, color):
    ax.scatter(x, y, s=LINE["scatter_size"], color=color, edgecolor="white",
               linewidth=LINE["scatter_edge"], zorder=3)


def text(ax, x, y, s, **kw):
    """Annotation text at the rules' annotation size."""
    kw.setdefault("color", COLOR["ink"])
    return ax.text(x, y, s, fontsize=FONT["annotation"], **kw)


def muted_text(ax, x, y, s, **kw):
    return ax.text(x, y, s, fontsize=FONT["annotation"], color=COLOR["muted"], **kw)


def arrow(ax, xy_from, xy_to, rad=-0.12):
    ax.annotate("", xy=xy_to, xytext=xy_from, xycoords="data",
                arrowprops=dict(arrowstyle="-|>", color=COLOR["muted"], lw=LINE["guide"] * 1.5,
                                shrinkA=0, shrinkB=0, connectionstyle=f"arc3,rad={rad}"))


def legend(ax, **kw):
    kw.setdefault("handlelength", 1.3)
    kw.setdefault("labelspacing", 0.2)
    kw.setdefault("borderaxespad", 0.2)
    return ax.legend(frameon=False, fontsize=FONT["annotation"], **kw)


# ---------------------------------------------------------------------------
# Circled instant numbers
# ---------------------------------------------------------------------------
def circled(ax, x, y, num, transform=None, clip_on=True):
    """The circled instant number: white disc, ink ring, bold numeral. The one
    way an instant is marked, on curves and over snapshots alike."""
    kw = {} if transform is None else {"transform": transform}
    ax.plot([x], [y], "o", ms=RULES["marker"]["circled_diameter_pt"], mfc="white",
            mec=COLOR["ink"], mew=RULES["marker"]["circled_edge"], zorder=6, clip_on=clip_on, **kw)
    ax.text(x, y, bold(str(num)), ha="center", va="center", fontsize=FONT["mark"],
            color=COLOR["ink"], zorder=7, clip_on=clip_on, **kw)


def snap_title(ax, num, text_, gap_pt=3.0, lift_pt=2.0):
    """A snapshot's title: its circled number, then the text, centred as a
    group over the panel."""
    fig = ax.figure
    d = RULES["marker"]["circled_diameter_pt"]
    txt = ax.annotate(text_, (0.5, 1.0), xycoords="axes fraction", xytext=(0.0, 0.0),
                      textcoords="offset points", ha="left", va="center",
                      fontsize=FONT["annotation"], color=COLOR["ink"], annotation_clip=False)
    w_pt = txt.get_window_extent(fig.canvas.get_renderer()).width * 72.0 / fig.dpi
    x0 = -0.5 * (d + gap_pt + w_pt)
    y = lift_pt + 0.5 * d
    txt.xyann = (x0 + d + gap_pt, y)
    circled(ax, 0.5, 1.0, num, clip_on=False,
            transform=mtransforms.offset_copy(ax.transAxes, fig=fig, x=x0 + 0.5 * d, y=y,
                                              units="points"))


# ---------------------------------------------------------------------------
# Snapshot fields
# ---------------------------------------------------------------------------
def ice_cmap():
    """cmocean ice over phi_i, transparent below phi_i = 0.5 (painted over the
    vapour field, so no pixel is left unowned at the interface)."""
    phi = np.linspace(0.0, 1.0, 256)
    lut = getattr(cmocean.cm, COLOR["ice_cmap"])(phi)
    lut[:, 3] = np.where(phi < 0.5, 0.0, 1.0)
    return ListedColormap(lut)


def ice_color():
    """The phi_i = 1 colour: what the ice swatch shows."""
    return getattr(cmocean.cm, COLOR["ice_cmap"])(1.0)


def sigma_norm(pore_values):
    """(norm, extend) for supersaturation [x 1e-4] over the pore values given:
    symmetric limits at the smaller magnitude, asinh, and an extend arrow on
    any side the data passes."""
    smin, smax = float(np.min(pore_values)), float(np.max(pore_values))
    v = min(abs(smin), abs(smax)) or max(abs(smin), abs(smax))
    norm = AsinhNorm(linear_width=max(v / COLOR["sigma_linear_fraction"], 1e-12), vmin=-v, vmax=v)
    extend = {(True, True): "both", (True, False): "min", (False, True): "max",
              (False, False): "neither"}[(smin < -v, smax > v)]
    return norm, extend


def sigma_cmap(norm, n=512):
    """The rules' diverging map re-sampled so its pale middle sits on sigma = 0."""
    base = getattr(cmocean.cm, COLOR["sigma_cmap"])
    if norm.vmin < 0.0 < norm.vmax:
        p0 = float(np.clip(norm(0.0), 0.0, 1.0))
    else:
        p0 = 1.0 if norm.vmax <= 0.0 else 0.0
    p = np.linspace(0.0, 1.0, n)
    if p0 <= 0.0:
        q = 0.5 + 0.5 * p
    elif p0 >= 1.0:
        q = 0.5 * p
    else:
        q = np.where(p <= p0, 0.5 * p / p0, 0.5 + 0.5 * (p - p0) / (1.0 - p0))
    return ListedColormap(base(q))


def sigma_ticks(norm, min_gap=0.16):
    """Decade ticks for the asinh bar, thinned by bar position; 0 always kept."""
    vmin, vmax = float(norm.vmin), float(norm.vmax)
    pos = lambda v: float(norm(v))
    kept = [vmin, vmax] + ([0.0] if vmin < 0.0 < vmax else [])
    for scale in (1.0, 3.0):
        for d in [10.0 ** k for k in range(-2, 3)]:
            for v in (-scale * d, scale * d):
                if vmin < v < vmax and all(abs(pos(v) - pos(u)) >= min_gap for u in kept):
                    kept.append(v)
    return sorted(kept)


def field(ax, sigma, phi, X, Y, norm, vapcm, icecm):
    """Supersaturation under the ice phase, axes in mm, no ticks."""
    XX, YY = X * 1e3, Y * 1e3
    h = 0.5 * (XX[0, 1] - XX[0, 0])
    kw = dict(origin="lower", extent=(XX.min() - h, XX.max() + h, YY.min() - h, YY.max() + h),
              interpolation="antialiased", interpolation_stage="rgba")
    ax.imshow(sigma, cmap=vapcm, norm=norm, **kw)
    ax.imshow(phi, cmap=icecm, vmin=0.0, vmax=1.0, **kw)
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(True)
        sp.set_linewidth(LINE["frame"]); sp.set_color(COLOR["muted"])
    return XX, YY


def scalebar(ax, XX, YY):
    """A bar ~1/4 of the domain, rounded to 1/2/5 x 10^k mm, bottom left."""
    Lx = XX.max() - XX.min()
    raw = Lx / 4
    e = 10 ** np.floor(np.log10(raw))
    L = max(m * e for m in (1, 2, 5) if m * e <= raw)
    x0 = XX.min() + 0.06 * Lx
    y0 = YY.min() + 0.07 * (YY.max() - YY.min())
    for lw, c in ((3.4, "white"), (1.8, COLOR["ink"])):
        ax.plot([x0, x0 + L], [y0, y0], color=c, lw=lw, solid_capstyle="butt", zorder=5)
    s = rf"{L * 1e3:g} $\mu$m" if L < 1 else f"{L:g} mm"
    t = ax.text(x0 + L / 2, y0 + 0.025 * Lx, s, ha="center", va="bottom",
                fontsize=FONT["annotation"], color=COLOR["ink"], zorder=5)
    t.set_bbox(dict(facecolor="white", alpha=0.75, lw=0, pad=0.8))


def _bar_label(cax, s):
    cax.text(-0.06, 0.5, s, transform=cax.transAxes, ha="right", va="center",
             fontsize=FONT["annotation"], color=COLOR["ink"])


def ice_swatch(fig, rect):
    """The ice-phase key: a solid swatch of the phi_i = 1 colour, labelled on
    its left. `rect` is [x, y, w, h] in figure fractions; the swatch is drawn
    square at the rect's height."""
    cax = fig.add_axes(rect)
    cax.set_axis_off()
    w_fig, h_fig = fig.get_size_inches()
    side = rect[3] * h_fig / (rect[2] * w_fig)          # a square, in axes-fraction x
    cax.add_patch(Rectangle((0.0, 0.0), side, 1.0, transform=cax.transAxes,
                            facecolor=ice_color(), edgecolor=COLOR["ink"], lw=LINE["frame"]))
    _bar_label(cax, CONTENT["ice_swatch_text"])
    return cax


def sigma_colorbar(fig, cax, norm, vapcm, extend, label=None):
    """Horizontal supersaturation bar, labelled on its left (default: the
    rules' sigma label), 0 always a tick."""
    cb = fig.colorbar(ScalarMappable(cmap=vapcm, norm=norm), cax=cax, orientation="horizontal",
                      extend=extend, extendfrac=0.04, ticks=sigma_ticks(norm))
    _bar_label(cax, LABEL["sigma"] if label is None else label)
    cb.ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _pos: f"${v:.2g}$"))
    cb.ax.tick_params(labelsize=FONT["tick_label"], width=0.5, length=2, pad=1.5)
    cb.outline.set_linewidth(0.5)
    cb.minorticks_off()
    return cb


def qualitative_bar(fig, cax, cmap, norm, ticks, ticklabels, left_label=None):
    """A colour bar read in words (the gallery), labelled on its left."""
    cb = fig.colorbar(ScalarMappable(cmap=cmap, norm=norm), cax=cax, orientation="horizontal",
                      ticks=ticks)
    cb.ax.set_xticklabels(ticklabels, fontsize=FONT["tick_label"])
    cb.minorticks_off()
    cb.outline.set_linewidth(0.5)
    cb.ax.tick_params(length=0, pad=2)
    if left_label:
        _bar_label(cax, left_label)
    return cb


def rgba(c):
    return to_rgba(c)


def null_formatter():
    """No labels (minor ticks of a log axis that has explicit major labels)."""
    from matplotlib.ticker import NullFormatter
    return NullFormatter()
