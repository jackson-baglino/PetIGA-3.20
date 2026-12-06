"""figlib.check -- hard checks every figure must pass before it is saved.

  * every visible text at least the rules' minimum size (page.min_font_pt);
  * no two visible texts overlap (bounding boxes, rendered);
  * no visible text runs off the figure;
  * the figure no larger than the page (width, max height).

check(fig) returns a list of problems; the runner refuses to save a figure
with any. `exempt` names texts (by their string) a figure may declare exempt,
and every exemption is written into the build record, so none is silent.
"""
from __future__ import annotations

import matplotlib.text as mtext

from .style import PAGE, MM


def _undrawn_ticklabels(fig) -> set:
    """Tick labels matplotlib keeps for ticks outside the view interval; they
    are never drawn, so they are not checked."""
    skip = set()
    for ax in fig.axes:
        for axis in (ax.xaxis, ax.yaxis):
            lo, hi = sorted(axis.get_view_interval())
            tol = 1e-9 * max(1.0, abs(hi - lo))
            for minor in (False, True):
                ticks = axis.get_minor_ticks() if minor else axis.get_major_ticks()
                locs = axis.get_minorticklocs() if minor else axis.get_majorticklocs()
                for tick, loc in zip(ticks, locs):
                    if not (lo - tol <= loc <= hi + tol):
                        skip.update({id(tick.label1), id(tick.label2)})
                for tick in ticks[len(locs):]:
                    skip.update({id(tick.label1), id(tick.label2)})
    return skip


def _texts(fig):
    out = []
    skip = _undrawn_ticklabels(fig)
    for t in fig.findobj(mtext.Text):
        if id(t) in skip:
            continue
        if not t.get_visible() or not t.get_text().strip():
            continue
        ax = t.axes
        if ax is not None and not ax.get_visible():
            continue
        out.append(t)
    return out


def check(fig, exempt=()) -> list[str]:
    problems = []
    w_in, h_in = fig.get_size_inches()
    if w_in / MM > PAGE["width_mm"] + 0.05:
        problems.append(f"figure width {w_in / MM:.1f} mm > {PAGE['width_mm']} mm")
    if h_in / MM > PAGE["max_height_mm"] + 0.05:
        problems.append(f"figure height {h_in / MM:.1f} mm > {PAGE['max_height_mm']} mm")
    fig.canvas.draw()
    rnd = fig.canvas.get_renderer()
    fb = fig.bbox
    boxes = []
    for t in _texts(fig):
        s = t.get_text()
        if s in exempt:
            continue
        if t.get_fontsize() < PAGE["min_font_pt"] - 1e-6:
            problems.append(f"font {t.get_fontsize():.1f} pt < {PAGE['min_font_pt']} pt: {s!r}")
        bb = t.get_window_extent(rnd)
        if bb.width <= 0 or bb.height <= 0:
            continue
        if bb.x0 < fb.x0 - 1 or bb.y0 < fb.y0 - 1 or bb.x1 > fb.x1 + 1 or bb.y1 > fb.y1 + 1:
            problems.append(f"text off the figure: {s!r}")
        boxes.append((s, bb))
    for i in range(len(boxes)):
        si, bi = boxes[i]
        for j in range(i + 1, len(boxes)):
            sj, bj = boxes[j]
            ix = min(bi.x1, bj.x1) - max(bi.x0, bj.x0)
            iy = min(bi.y1, bj.y1) - max(bi.y0, bj.y0)
            if ix > 0.5 and iy > 0.5:          # more than half a pixel each way
                problems.append(f"texts overlap: {si!r} and {sj!r}")
    return problems
