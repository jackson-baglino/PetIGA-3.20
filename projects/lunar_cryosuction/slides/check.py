"""check -- the hard checks every slide frame must pass (first, middle and last frame of every movie).

  * every visible text at least frame.min_font_pt at the placed size (the frame is built at its placed
    size, so a point is a point on the slide);
  * no two texts overlap, no axes overlap, no free text over data (postprocess/figcheck.py, the project's
    layout check; mark an intentional overlap with set_gid("overlap_ok"));
  * no visible text runs off the frame (from the Enceladus figure system, figlib/check.py).

check_frame(fig) returns a list of problems, [] when clean.
"""
from __future__ import annotations

import matplotlib.text as mtext

from slidelib import FRAME
from figcheck import check_figure


def _undrawn_ticklabels(fig) -> set:
    """Tick labels matplotlib keeps for ticks outside the view interval; they are never drawn
    (from the Enceladus figlib/check.py)."""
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


def _off_frame(fig):
    fig.canvas.draw()
    rnd = fig.canvas.get_renderer()
    fb = fig.bbox
    out = []
    skip = _undrawn_ticklabels(fig)
    for t in fig.findobj(mtext.Text):
        if id(t) in skip or not t.get_visible() or not t.get_text().strip():
            continue
        if t.axes is not None and not t.axes.get_visible():
            continue
        bb = t.get_window_extent(rnd)
        if bb.width <= 0 or bb.height <= 0:
            continue
        if bb.x0 < fb.x0 - 1 or bb.y0 < fb.y0 - 1 or bb.x1 > fb.x1 + 1 or bb.y1 > fb.y1 + 1:
            out.append(f"text off the frame: {t.get_text()!r}")
    return out


def check_frame(fig):
    w_in = fig.get_size_inches()[0]
    problems = check_figure(fig, min_pt=FRAME["min_font_pt"], placed_width_in=w_in)
    return problems + _off_frame(fig)
