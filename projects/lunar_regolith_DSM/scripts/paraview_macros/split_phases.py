"""
split_phases.py -- ParaView macro: one IsoVolume per phase (ice, air and, when the run has one, sediment), each
colored by its own field with a cmocean colormap.

Each point belongs to the phase with the largest volume fraction there (the "phase dominance" filter of
lib/pv_dsm.py: XDominance = X - max(other phases) >= 0). The volumes share their boundaries and tile the domain.
In a run without sediment, air = 1 - ice and the split is exactly IcePhase = 0.5.

Colors (2026-12-07; presets in postprocess/colormaps, imported on first use):
  ice       IcePhase          cmocean ice,      0 to 1
  air       AIR_COLOR_BY:     "VaporDensity"     cmocean dense, over the air region's range (default)
                              "Supersaturation"  cmocean balance, symmetric about 0 (rho_v/rho_vs - 1 with the
                                                 run's own saturation law: a generated model's from its
                                                 gen_info.txt, else the hand-written solver's)
  sediment  SedPhase          cmocean turbid,   0 to 1
Each gets its color bar. Arrays are found by name (lib/pv_dsm.py ICE, AIR, SED, ...).

Install and use
---------------
Linked from scripts/paraview_macros (README.md, Install). Select a source in the Pipeline Browser (the .pvd/.vts
reader or anything downstream) and click the macro. In 3D the air encloses everything else, so it is created but
hidden unless SHOW_AIR_IN_3D.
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
from paraview.simple import GetActiveSource, Hide, IsoVolume, RenameSource, Render, SetActiveSource, Show  # noqa: E402

# --- settings ---------------------------------------------------------------
AIR_COLOR_BY = os.environ.get("PV_AIR_COLOR_BY", "VaporDensity")   # or "Supersaturation"
SHOW_AIR_IN_3D = False


def _volume(source, dominance, name, view, visible=True):
    vol = IsoVolume(Input=source, registrationName=name)
    vol.InputScalars = ["POINTS", dominance]
    vol.ThresholdRange = [0.0, 2.0]             # dominance lies in [-1, 1]
    RenameSource(name, vol)
    disp = Show(vol, view)
    if not visible:
        Hide(vol, view)
    return vol, disp


def _is_3d(source):
    b = source.GetDataInformation().GetBounds()
    return all(b[2 * i + 1] > b[2 * i] for i in range(3))


def main():
    source = GetActiveSource()
    if source is None:
        raise RuntimeError("split_phases: nothing selected -- pick a source in the Pipeline Browser first.")
    view = pv_dsm.render_view()
    dom, names, gen = pv_dsm.dominance_filter(source)
    dom.UpdatePipeline()

    ice, ice_d = _volume(dom, "IceDominance", "IcePhaseVolume", view)
    pv_dsm.color(ice_d, view, names["ice"], pv_dsm.CMAP["ice"], rng=(0.0, 1.0))

    air_vis = (not _is_3d(source)) or SHOW_AIR_IN_3D
    air, air_d = _volume(dom, "AirDominance", "AirPhaseVolume", view, air_vis)
    by = AIR_COLOR_BY
    if by == "Supersaturation" and "Supersaturation" not in pv_dsm.point_arrays(dom):
        print("split_phases: no Temperature/VaporDensity for Supersaturation; coloring air by vapor density")
        by = "VaporDensity"
    if by == "Supersaturation":
        air.UpdatePipeline()
        lo, hi = air.PointData["Supersaturation"].GetRange()
        pv_dsm.color(air_d, view, "Supersaturation", pv_dsm.CMAP["supersaturation"], rng=(lo, hi), symmetric=True)
    elif names["rhov"]:
        air.UpdatePipeline()
        pv_dsm.color(air_d, view, names["rhov"], pv_dsm.CMAP["vapor"],
                     rng=air.PointData[names["rhov"]].GetRange())
    if not air_vis:
        Hide(air, view)

    if names["sed"]:
        sed, sed_d = _volume(dom, "SedDominance", "SedPhaseVolume", view)
        pv_dsm.color(sed_d, view, names["sed"], pv_dsm.CMAP["sediment"], rng=(0.0, 1.0))

    Hide(source, view)
    SetActiveSource(ice)
    Render(view)
    print("split_phases: IcePhaseVolume (%s, ice), AirPhaseVolume (%s, %s)%s"
          % (names["ice"], by, "balance" if by == "Supersaturation" else "dense",
             ", SedPhaseVolume (%s, turbid)" % names["sed"] if names["sed"] else ""))


main()
