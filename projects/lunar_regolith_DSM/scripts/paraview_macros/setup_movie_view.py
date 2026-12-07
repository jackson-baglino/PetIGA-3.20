"""
setup_movie_view.py — ParaView macro: build the make_movie.py scene in the GUI,
framed tight to the data so File -> Save Animation writes frames with no
background border.

Why this exists
---------------
postprocess/make_movie.py renders every frame itself, and in streaming mode it
regenerates each frame's dense .vts by shelling out to igakit first -- which is
what makes it slow. ParaView's own Save Animation is far faster because the data
is already loaded and it renders in-process. What you lose going through the GUI
is make_movie.py's explicit camera: ResetCamera pads around the data, and if the
saved image's aspect ratio differs from the domain's you get background bars.

This macro reproduces the script's scene setup on whatever source is selected:

  - ice IsoVolume where ice has the largest volume fraction, coloured by
    IcePhase (cmocean ice, range 0..1)
  - air IsoVolume where air has the largest fraction, coloured by VaporDensity
    (cmocean dense) or, with AIR_COLOR_BY = "Supersaturation", by rho_v/rho_vs - 1
    (cmocean balance, symmetric about 0); fixed range -- see VAPOR_RANGE below
  - sediment IsoVolume where sediment has the largest fraction, coloured by
    SedPhase (cmocean turbid) -- only when the run has a SedPhase array (2026-12-07: the
    generated models' runs). In a run without sediment air = 1 - ice and the
    split is exactly IcePhase = 0.5, as before.
  - scalar bars and orientation axes off, 2D interaction
  - parallel-projection camera locked to the data bounding box with ZERO margin
  - the layout resized to the domain's exact aspect ratio

The two IsoVolumes tile the whole domain between them, so once the camera and
the aspect ratio both match the data, every pixel of the frame is data and the
background never shows.

Install
-------
ParaView -> Macros -> Add new macro... -> pick this file.

Use
---
1. Open the run's pf_highres.pvd (or a solV_*.vts series) and select it in the
   Pipeline Browser.
2. Click the macro. It prints the frame resolution it locked in.
3. File -> Save Animation..., keep the pre-filled resolution (or any resolution
   with the SAME aspect ratio), set the frame rate, save.

   Save Animation stretches the rendered view into whatever resolution it is
   given rather than re-rendering at it, so the crop stays tight either way --
   but a different aspect ratio comes out geometrically distorted.

Colormaps
---------
The cmocean presets (ice, dense, balance, turbid) live in
<project>/postprocess/colormaps/*.json; lib/pv_dsm.py imports them on first
use, finding the project through this macro's link (README.md, Install) or
PV_DSM_ROOT. Once imported, ParaView remembers them. Without them the macro
falls back to built-in presets and says so.

Tunables are the constants directly below.
"""

import importlib
import os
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
from paraview.simple import (  # noqa: E402
    GetActiveSource,
    GetAnimationScene,
    GetLayout,
    Hide,
    IsoVolume,
    RenameSource,
    Render,
    Show,
    TemporalInterpolator,
)
from vtk.numpy_interface import dataset_adapter as dsa  # noqa: E402

# --- scene ------------------------------------------------------------------
# Color the air by "VaporDensity" (cmocean dense) or "Supersaturation" (cmocean balance, symmetric about 0,
# with the run's own saturation law: lib/pv_dsm.py). Ice: IcePhase, cmocean ice; sediment: SedPhase, turbid.
AIR_COLOR_BY = os.environ.get("PV_AIR_COLOR_BY", "VaporDensity")

# Fixed [min, max] for the air colormap. None => auto-detect from
# VAPOR_PERCENTILE over VAPOR_RANGE_SAMPLES timesteps, which costs one data
# fetch per sample; set it explicitly (e.g. (1e-4, 5e-4)) to skip that entirely.
VAPOR_RANGE = None
VAPOR_PERCENTILE = (2.0, 98.0)
VAPOR_RANGE_SAMPLES = 5      # make_movie.py uses 40; fewer keeps the GUI snappy

# --- animation --------------------------------------------------------------
# Sequence mode samples N_FRAMES times evenly in SIMULATED time, so playback is
# linear even though PetIGA's adaptive dt makes snapshots dense early and sparse
# late. INTERPOLATE blends between sparse late snapshots instead of holding them.
N_FRAMES = 600
INTERPOLATE = True

# --- frame size -------------------------------------------------------------
# Native = the data's own point grid. The aspect ratio is what makes the crop
# tight; MIN_HEIGHT/MAX_WIDTH only scale it.
SUPERSAMPLE = 1.0
MIN_HEIGHT = 1080            # 0 disables the HD floor
MAX_WIDTH = 4096

# Shows only where the domain excludes geometry (e.g. a sediment bump in a run
# without a SedPhase array); the IsoVolumes cover everything else. make_movie.py composites a regolith texture
# there, which the GUI's Save Animation cannot do per frame.
BACKGROUND_RGB = (0.0, 0.0, 0.0)

def _auto_vapor_range(air_volume, timesteps, array="VaporDensity"):
    """Percentile range of VaporDensity pooled over sampled timesteps.

    Sampled from the AIR IsoVolume, not the raw source: inside the ice the
    vapor density sits near the much higher saturation value, and pooling that
    in would swamp the percentiles and wash out the air-region variation that
    is the only place this colormap is ever drawn.
    """
    if timesteps:
        n = min(VAPOR_RANGE_SAMPLES, len(timesteps))
        sample_times = [timesteps[round(i * (len(timesteps) - 1) / max(1, n - 1))]
                        for i in range(n)]
    else:
        sample_times = [None]

    pooled = []
    for t in sorted(set(sample_times)):
        if t is None:
            air_volume.UpdatePipeline()
        else:
            air_volume.UpdatePipeline(t)
        data = dsa.WrapDataObject(servermanager.Fetch(air_volume))
        arr = data.PointData.GetArray(array)
        if arr is not None and len(arr):
            pooled.append(np.asarray(arr).ravel())
    if not pooled:
        raise RuntimeError(
            "setup_movie_view: no %s values in the air region -- " % array +
            "set VAPOR_RANGE explicitly at the top of the macro.")
    pooled = np.concatenate(pooled)
    lo, hi = np.percentile(pooled, list(VAPOR_PERCENTILE))
    return float(lo), float(hi)


def _frame_size(src, bounds):
    """Frame resolution: native point grid, scaled to honour MIN_HEIGHT/MAX_WIDTH.

    Width is always derived from the DATA's aspect ratio, never from the point
    counts directly: a uniform nx-by-ny grid spans (nx-1) by (ny-1) cells, so
    nx/ny is not the domain's aspect (120/40 = 3.000 where the data is 3.051).
    Sizing off the point counts leaves a sliver of background down one edge.
    Point counts still set the SCALE, so frames stay at native resolution.
    """
    aspect = (bounds[1] - bounds[0]) / max(bounds[3] - bounds[2], 1e-30)

    ext = src.GetDataInformation().GetExtent()
    ny = ext[3] - ext[2] + 1
    if ny > 1:
        h = int(round(ny * SUPERSAMPLE))
    else:
        # Unstructured input has no point grid to inherit.
        h = int(MIN_HEIGHT or 1080)

    if MIN_HEIGHT and h < MIN_HEIGHT:
        h = MIN_HEIGHT
    if int(round(h * aspect)) > MAX_WIDTH:
        h = max(2, int(MAX_WIDTH / aspect))
    h += h % 2
    w = int(round(h * aspect))
    return w + (w % 2), h


def main():
    src = GetActiveSource()
    if src is None:
        raise RuntimeError(
            "setup_movie_view: no active source. Open the run's pf_highres.pvd "
            "(or a solV_*.vts series) and select it in the Pipeline Browser.")

    src.UpdatePipeline()
    timesteps = list(getattr(src, "TimestepValues", []) or [])

    view = pv_dsm.render_view()
    view.InteractionMode = "2D"
    view.OrientationAxesVisibility = 0
    view.UseColorPaletteForBackground = 0
    view.BackgroundColorMode = "Single Color"
    view.Background = list(BACKGROUND_RGB)

    # TemporalInterpolator blends frames that fall between two snapshots; with
    # Sequence play mode below, that is what makes late, sparse snapshots ease
    # into each other instead of visibly holding.
    pipeline_src = src
    if INTERPOLATE and len(timesteps) > 1:
        pipeline_src = TemporalInterpolator(Input=src)

    dom, names, _ = pv_dsm.dominance_filter(pipeline_src, probe=src)
    ice_volume = IsoVolume(Input=dom, InputScalars=["POINTS", "IceDominance"], ThresholdRange=[0.0, 2.0])
    air_volume = IsoVolume(Input=dom, InputScalars=["POINTS", "AirDominance"], ThresholdRange=[0.0, 2.0])
    RenameSource("ice volume", ice_volume)
    RenameSource("air volume", air_volume)
    sed_volume = None
    if names["sed"]:
        sed_volume = IsoVolume(Input=dom, InputScalars=["POINTS", "SedDominance"], ThresholdRange=[0.0, 2.0])
        RenameSource("sediment volume", sed_volume)

    air_array = AIR_COLOR_BY
    if air_array == "Supersaturation" and not (names["temp"] and names["rhov"]):
        print("setup_movie_view: no temperature/vapor arrays for Supersaturation; coloring air by vapor density")
        air_array = "VaporDensity"
    if air_array != "Supersaturation":
        air_array = names["rhov"] or "VaporDensity"
    if VAPOR_RANGE is not None:
        vmin, vmax = VAPOR_RANGE
    else:
        vmin, vmax = _auto_vapor_range(air_volume, timesteps, air_array)
        print("Auto %s range (%.0f-%.0f%%, air region, %d samples): [%.4g, %.4g]"
              % (air_array, VAPOR_PERCENTILE[0], VAPOR_PERCENTILE[1], VAPOR_RANGE_SAMPLES, vmin, vmax))

    # In-frame legends would eat into the tight crop and don't scale well baked into video; make_movie.py exports
    # standalone SVG colorbars instead. So bar=False throughout.
    Hide(src, view)
    ice_display = Show(ice_volume, view)
    pv_dsm.color(ice_display, view, names["ice"], pv_dsm.CMAP["ice"], rng=(0.0, 1.0), bar=False)
    air_display = Show(air_volume, view)
    if air_array == "Supersaturation":
        pv_dsm.color(air_display, view, air_array, pv_dsm.CMAP["supersaturation"], rng=(vmin, vmax),
                     symmetric=True, bar=False)
    else:
        pv_dsm.color(air_display, view, air_array, pv_dsm.CMAP["vapor"], rng=(vmin, vmax), bar=False)
    if sed_volume is not None:
        sed_display = Show(sed_volume, view)
        pv_dsm.color(sed_display, view, names["sed"], pv_dsm.CMAP["sediment"], rng=(0.0, 1.0), bar=False)

    bounds = src.GetDataInformation().GetBounds()
    w, h = _frame_size(src, bounds)
    layout = GetLayout(view)
    if layout is not None:
        layout.SetSize(w, h)     # locks the GUI view to the data's aspect ratio
    else:
        view.ViewSize = [w, h]

    # ParaView auto-resets the camera on the FIRST render after new
    # representations appear, which re-adds its padding -- so render once to
    # absorb that reset, THEN override the camera. Doing it in the other order
    # is silently undone.
    Render(view)

    # Read the size BACK rather than trusting the request: a layout can refuse
    # to grow past the ParaView window. What the camera must match is the size
    # the view actually has, or the framing is wrong by exactly that error.
    actual = list(view.ViewSize)
    w = max(2, int(actual[0]))
    h = max(2, int(actual[1]))

    xmid = 0.5 * (bounds[0] + bounds[1])
    ymid = 0.5 * (bounds[2] + bounds[3])
    cam = view.GetActiveCamera()
    cam.SetParallelProjection(1)
    cam.SetFocalPoint(xmid, ymid, 0.0)
    cam.SetPosition(xmid, ymid, 1.0)
    cam.SetViewUp(0.0, 1.0, 0.0)
    # ParallelScale is the visible HALF-HEIGHT; the visible half-width follows
    # as scale*(w/h). Take whichever of the two constraints is tighter so the
    # data always over-fills the view: rounding to integer pixels leaves a
    # sub-pixel aspect error, and this makes that error crop a sliver of data
    # rather than expose a line of background.
    cam.SetParallelScale(min(0.5 * (bounds[3] - bounds[2]),
                             0.5 * (bounds[1] - bounds[0]) * h / w))
    Render(view)

    scene = GetAnimationScene()
    scene.UpdateAnimationUsingDataTimeSteps()
    if len(timesteps) > 1:
        scene.PlayMode = "Sequence"
        scene.StartTime = timesteps[0]
        scene.EndTime = timesteps[-1]
        scene.NumberOfFrames = N_FRAMES

    print("Frame size locked to %dx%d (data aspect %.4f)"
          % (w, h, (bounds[1] - bounds[0]) / max(bounds[3] - bounds[2], 1e-30)))
    if len(timesteps) > 1:
        print("Animation: %d frames, linear in simulated time over [%.6g, %.6g]%s"
              % (N_FRAMES, timesteps[0], timesteps[-1],
                 ", temporally interpolated" if INTERPOLATE else ""))
    # Save Animation STRETCHES the rendered view to whatever resolution it is
    # given (verified in ParaView 6.1: a sphere saved at 2:1 comes out an
    # ellipse) -- it does not re-render at that aspect. So the framing is
    # already tight whatever is typed there; what a mismatched aspect ratio
    # costs is distorted geometry, not a border.
    print("Now: File -> Save Animation... -- keep the pre-filled %dx%d, or any "
          "resolution with the SAME aspect ratio (%.4f). ParaView stretches the "
          "view into whatever size it is given, so a different aspect ratio "
          "comes out squashed or stretched." % (w, h, w / h))

    return view


main()
