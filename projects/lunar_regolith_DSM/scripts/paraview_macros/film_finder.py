"""
film_finder.py -- ParaView macro: find gas films and bubbles over a whole run, and name the snapshots that have them.

Select the run's .pvd (or .vts series) reader and click. For every snapshot it measures, from the phase fractions
(IcePhase, AirPhase or 1 - ice - sediment, SedPhase when present):

  film      largest gas share of the pore, air/(ice + air), at pore points next to sediment that lie at least
            EXCLUDE_WIDTHS interface widths from the open gas (gas connected to the domain edge): a gas film or
            pocket between ice and sediment. Runs without sediment: not measured.
  interior  largest gas share at ice-dominated points at least EXCLUDE_WIDTHS widths from the open gas: gas
            forming inside the ice.
  bubbles   gas-dominated points not connected to the domain edge (gas enclosed by ice or sediment): their
            number and their largest gas share.

The interface width is W (a generated model's gen_info.txt) or -eps (the staged .opts); lib/pv_dsm.py
interface_length. A snapshot is flagged when film or interior exceeds LIMIT or any bubble point exists.

Output:
  - <run>/film_finder.csv, one row per snapshot (step, time, VTK file, the measures, the flag);
  - a line chart of the measures against time (log scale), opened beside the render view;
  - the flagged snapshots and their VTK files, printed in the Python Shell (View -> Python Shell).

This is check_spring.py (studies/spring_rerun) inside ParaView, for any run. 2026-12-07.
"""
import csv
import importlib
import os
import re
import sys


def _lib():
    try:
        here = os.path.dirname(os.path.realpath(__file__))
    except NameError:
        here = None
    root = os.environ.get("PV_DSM_ROOT", "/Users/jacksonbaglino/PetIGA-3.20/projects/lunar_regolith_DSM")
    for d in (here and os.path.join(here, "lib"), os.path.join(root, "scripts", "paraview_macros", "lib")):
        if d and os.path.isfile(os.path.join(d, "pv_dsm.py")):
            return d
    raise RuntimeError("cannot find lib/pv_dsm.py: link this macro from scripts/paraview_macros (README.md) "
                       "or set PV_DSM_ROOT to the project folder")


sys.path.insert(0, _lib())
import pv_dsm  # noqa: E402

importlib.reload(pv_dsm)
import numpy as np  # noqa: E402
from paraview import servermanager  # noqa: E402
from paraview.simple import CreateView, GetActiveSource, Render, Show, CSVReader, AssignViewToLayout, GetLayout  # noqa: E402
from scipy import ndimage  # noqa: E402
from vtk.numpy_interface import dataset_adapter as dsa  # noqa: E402

# --- settings ---------------------------------------------------------------
LIMIT = float(os.environ.get("PV_FILM_LIMIT", 0.05))     # gas share that counts as a film
EXCLUDE_WIDTHS = 10.0                                    # interface widths from the open gas
EVERY = int(os.environ.get("PV_FILM_EVERY", 1))          # check every k-th snapshot (the last always)


def _grid(data):
    """(ny, nx) shape and (dy, dx) spacing of a structured 2D dataset (x fastest in VTK point order)."""
    ext = data.GetExtent()
    nx, ny = ext[1] - ext[0] + 1, ext[3] - ext[2] + 1
    b = data.GetBounds()
    return (ny, nx), ((b[3] - b[2]) / max(ny - 1, 1), (b[1] - b[0]) / max(nx - 1, 1))


def _field(d, name, shape):
    return np.asarray(d.PointData[name], dtype=np.float64).reshape(shape)


def measure(ice, air, sed, spacing, excl):
    """The film, interior and bubble measures of one 2D snapshot (arrays shaped (ny, nx))."""
    pore = ice + air
    share = np.where(pore > 1e-6, air / np.maximum(pore, 1e-12), 0.0)
    gas = (air >= ice) & (air >= sed)
    lab, n = ndimage.label(gas)
    edge = set(np.unique(np.concatenate([lab[0], lab[-1], lab[:, 0], lab[:, -1]]))) - {0}
    outer = np.isin(lab, list(edge))
    inner = gas & ~outer
    d_out = ndimage.distance_transform_edt(~outer, sampling=spacing) if outer.any() else np.full(ice.shape, np.inf)
    far = d_out >= excl
    out = {"bubble_points": int(inner.sum()), "bubble_share": float(share[inner].max()) if inner.any() else 0.0}
    sed_dom = (sed > ice) & (sed > air)
    if sed_dom.any():
        next_to = ndimage.binary_dilation(sed_dom) & ~sed_dom & (pore > 1e-6)
        pts = next_to & far
        out["film"] = float(share[pts].max()) if pts.any() else float("nan")
        not_wall = ~ndimage.binary_dilation(sed_dom, iterations=2)
    else:
        out["film"] = float("nan")
        not_wall = np.ones(ice.shape, bool)
    ice_dom = (ice >= air) & (ice >= sed)
    deep = ice_dom & far & not_wall
    out["interior"] = float(share[deep].max()) if deep.any() else float("nan")
    return out


def main():
    src = GetActiveSource()
    if src is None:
        raise RuntimeError("film_finder: select the run's .pvd (or .vts series) reader first.")
    names = pv_dsm.phase_names(src)
    length, where = pv_dsm.interface_length(src)
    if length is None:
        raise RuntimeError("film_finder: no interface width (%s); set it with PV_DSM_ROOT/the run's files" % where)
    excl = EXCLUDE_WIDTHS * length
    times = list(getattr(src, "TimestepValues", []) or [0.0])
    picks = times[::max(EVERY, 1)]
    if picks[-1] != times[-1]:
        picks.append(times[-1])
    files = pv_dsm.time_files(src)
    print("film_finder: %d snapshots; width %.4g m (%s), exclusion %.4g m; limit %g; sediment %s"
          % (len(picks), length, where, excl, LIMIT, "'%s'" % names["sed"] if names["sed"] else "none"))
    rows = []
    for k, t in enumerate(picks):
        src.UpdatePipeline(t)
        obj = servermanager.Fetch(src)
        if obj.IsA("vtkMultiBlockDataSet"):
            obj = obj.GetBlock(0)
        d = dsa.WrapDataObject(obj)
        shape, spacing = _grid(obj)
        ice = _field(d, names["ice"], shape)
        sed = _field(d, names["sed"], shape) if names["sed"] else np.zeros(shape)
        air = _field(d, names["air"], shape) if names["air"] else 1.0 - ice - sed
        m = measure(ice, air, sed, spacing, excl)
        f = files.get(t, "")
        step = re.search(r"(\d+)\.vts$", f)
        flag = (m["film"] > LIMIT) or (m["interior"] > LIMIT) or m["bubble_points"] > 0
        rows.append({"step": int(step.group(1)) if step else k, "time_s": t, "time_h": t / 3600.0,
                     "vtk_file": os.path.basename(f), **m, "flag": int(bool(flag))})
        if k % 10 == 0:
            print("  %d/%d  t = %.4g s" % (k + 1, len(picks), t))
    rd = pv_dsm.run_dir(src) or os.path.dirname(os.path.abspath(pv_dsm.source_files(src)[0]))
    path = os.path.join(rd, "film_finder.csv")
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    flagged = [r for r in rows if r["flag"]]
    worst = {k: max((r[k] for r in rows if r[k] == r[k]), default=float("nan")) for k in ("film", "interior")}
    print("film_finder: wrote %s" % path)
    print("  largest film %.3g, largest interior %.3g, snapshots with bubbles %d"
          % (worst["film"], worst["interior"], sum(r["bubble_points"] > 0 for r in rows)))
    if flagged:
        print("  FLAGGED (%d): step  time [h]  film  interior  bubble points  file" % len(flagged))
        for r in flagged:
            print("    %5d  %8.3f  %.3g  %.3g  %d  %s" % (r["step"], r["time_h"], r["film"], r["interior"],
                                                       r["bubble_points"], r["vtk_file"]))
    else:
        print("  no snapshot above the limit %g and no bubbles" % LIMIT)

    # the chart: measures against time, log scale
    table = CSVReader(FileName=[path], registrationName="film_finder.csv")
    chart = CreateView("XYChartView")
    layout = GetLayout()
    if layout is not None:
        AssignViewToLayout(view=chart, layout=layout, hint=0)
    disp = Show(table, chart)
    disp.UseIndexForXAxis = 0
    disp.XArrayName = "time_h"
    disp.SeriesVisibility = ["film", "interior", "bubble_share"]
    chart.LeftAxisLogScale = 1
    chart.LeftAxisTitle = "largest gas share"
    chart.BottomAxisTitle = "t [h]"
    Render(chart)
    return rows


main()
