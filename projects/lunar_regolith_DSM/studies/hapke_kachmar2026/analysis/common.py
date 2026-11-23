"""Shared settings for the analysis figures, and a deterministic figure check.

Colors: slots 1-3 of the dataviz reference palette in fixed order (blue = areal, orange = intimate, aqua = a
third series). Grain size is carried by marker shape and line style, so no series depends on color alone.
check_figure(): every text item >= 7 pt at the printed size and no two text items overlap (rendered boxes).
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.text  # noqa: E402,F401
import numpy as np  # noqa: E402

STUDY = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(STUDY))
FIG = STUDY / "figures"
OUT = STUDY / "results"
REF = STUDY / "data" / "reference_hidden"
FIG.mkdir(exist_ok=True)
OUT.mkdir(exist_ok=True)

BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
INK, INK2, GRID = "#0b0b0b", "#52514e", "#d9d8d4"
MIX_COLOR = {"areal": BLUE, "intimate": ORANGE}
SIZE_MARK = {10: "o", 100: "s", 1000: "^"}
SIZE_LS = {10: ":", 100: "--", 1000: "-"}

plt.rcParams.update({
    "font.size": 8, "axes.titlesize": 8.5, "axes.labelsize": 8, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
    "legend.fontsize": 7.5, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
    "ytick.color": INK2, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.5, "lines.linewidth": 1.4,
    "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 200, "figure.dpi": 100,
})


def read_table(path):
    """Tab-separated table with a header line -> dict of column -> array (numeric where possible)."""
    lines = [ln.split() for ln in open(path) if ln.strip()]
    head, rows = lines[0], lines[1:]
    out = {}
    for j, h in enumerate(head):
        col = [r[j] for r in rows]
        try:
            out[h] = np.array([float(c) for c in col])
        except ValueError:
            out[h] = np.array(col)
    return out


FIGCHECK = Path("/Users/jacksonbaglino/PetIGA-3.20/projects/lunar_cryosuction/postprocess")


def check_figure(fig, path, min_pt=7.0):
    """Save fig, then fail loudly if any text is < min_pt at the saved size or two texts overlap.
    Also runs the project's figcheck.py (lunar_cryosuction/postprocess), which adds legend/text-vs-data checks."""
    sys.path.insert(0, str(FIGCHECK))
    from figcheck import check_figure as project_check
    probs = project_check(fig, min_pt=min_pt)
    print(f"figcheck.py {Path(path).name}: {'OK' if not probs else probs}")
    fig.savefig(path, bbox_inches="tight")
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    hidden = set()          # tick labels of ticks outside the view interval are created but never drawn
    for ax in fig.axes:
        for axis in (ax.xaxis, ax.yaxis):
            lo, hi = sorted(axis.get_view_interval())
            for tk in axis.get_major_ticks():
                if not (lo - 1e-9 * (hi - lo) <= tk.get_loc() <= hi + 1e-9 * (hi - lo)):
                    hidden.update({id(tk.label1), id(tk.label2)})
    texts = [t for t in fig.findobj(matplotlib.text.Text)
             if t.get_visible() and t.get_text().strip() and id(t) not in hidden]
    small = [(t.get_text(), t.get_fontsize()) for t in texts if t.get_fontsize() < min_pt]
    boxes = [(t.get_text(), t.get_window_extent(r)) for t in texts]
    overl = []
    for i in range(len(boxes)):
        for j in range(i + 1, len(boxes)):
            a, b = boxes[i][1], boxes[j][1]
            if a.overlaps(b) and a.width > 0 and b.width > 0:
                ix = min(a.x1, b.x1) - max(a.x0, b.x0)
                iy = min(a.y1, b.y1) - max(a.y0, b.y0)
                if ix > 1 and iy > 1:
                    overl.append((boxes[i][0][:30], boxes[j][0][:30]))
    status = "OK" if not small and not overl else "FAIL"
    print(f"figure {Path(path).name}: {status}; texts {len(texts)}, below {min_pt} pt {small}, overlaps {overl}")
    plt.close(fig)
    return status == "OK"
