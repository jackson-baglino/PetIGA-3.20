"""
split_phases.py -- ParaView macro: split the active source into one IsoVolume per
phase: ice, air and, when the run has one, sediment.

Each point belongs to the phase with the largest volume fraction there. The macro
adds a Programmable Filter ("phase dominance") that computes, for each phase X,

    XDominance = X - max(the other phases)          (>= 0 where X dominates)

plus PhaseID (0 air, 1 ice, 2 sediment), then cuts one IsoVolume per phase on
XDominance >= 0. The volumes share their boundaries and tile the domain.

Which arrays it reads (the first name present wins; add yours to the lists):
  ice       ICE_CANDIDATES   IcePhase (the ice volume fraction)
  sediment  SED_CANDIDATES   SedPhase (absent in runs without sediment)
  air       AIR_CANDIDATES   AirPhase; if absent, 1 - ice - sediment

So one macro serves both kinds of run (2026-12-07):
  * runs without sediment (IcePhase, Temperature, VaporDensity): air = 1 - ice,
    and the split is exactly ice >= 0.5 as before;
  * runs with sediment (the generated models' VTK, postprocess/plot_fields.py
    since 2026-12-06: IcePhase, AirPhase, SedPhase, ...): three volumes, so the
    sediment is no longer drawn as air.

Install
-------
ParaView -> Macros -> Add new macro... -> pick this file. ParaView COPIES it into
~/.config/ParaView/Macros, so re-add after editing (or link that copy to this
file; see scripts/paraview_macros/README.md).

Use
---
Select a source in the Pipeline Browser (the .pvd/.vts reader or anything
downstream) and click the macro.

In 2D the volumes tile the plane side by side and all are shown. In 3D the air
encloses everything else and would hide it, so air is created but left hidden --
toggle its eye icon, or set SHOW_AIR_IN_3D below.
"""

from paraview.simple import (
    ColorBy,
    GetActiveSource,
    GetActiveViewOrCreate,
    Hide,
    IsoVolume,
    ProgrammableFilter,
    RenameSource,
    Render,
    SetActiveSource,
    Show,
)

# --- tunables ---------------------------------------------------------------
ICE_CANDIDATES = ["IcePhase", "phaseice", "phi", "Phase"]
SED_CANDIDATES = ["SedPhase", "phasesed"]
AIR_CANDIDATES = ["AirPhase", "phaseair"]

ICE_COLOR = [0.75, 0.87, 0.95]   # pale ice blue
AIR_COLOR = [0.25, 0.25, 0.28]   # dark neutral, reads as "not ice"
SED_COLOR = [0.62, 0.55, 0.45]   # warm gray-tan, regolith
AIR_OPACITY = 1.0
SHOW_AIR_IN_3D = False           # air encloses the rest and hides it

# The dominance filter. Self-contained: it runs inside ParaView's Programmable
# Filter and sees only the names prepended to it.
DOMINANCE_BODY = r'''
import numpy as np
inp = inputs[0]
output.ShallowCopy(inp.VTKObject)
have = list(inp.PointData.keys())
ice = np.asarray(inp.PointData[ICE], dtype=np.float64)
sed = np.asarray(inp.PointData[SED], dtype=np.float64) if SED else np.zeros_like(ice)
air = np.asarray(inp.PointData[AIR], dtype=np.float64) if AIR else 1.0 - ice - sed
output.PointData.append(ice - np.maximum(air, sed), "IceDominance")
output.PointData.append(air - np.maximum(ice, sed), "AirDominance")
if SED:
    output.PointData.append(sed - np.maximum(ice, air), "SedDominance")
pid = np.where((ice >= air) & (ice >= sed), 1, np.where(sed > air, 2, 0)).astype(np.float64)
output.PointData.append(pid, "PhaseID")
'''


def point_arrays(source):
    info = source.GetPointDataInformation()
    return [info.GetArray(i).GetName() for i in range(info.GetNumberOfArrays())]


def first_present(candidates, present):
    for name in candidates:
        if name in present:
            return name
    return None


def phase_dominance(source):
    """A Programmable Filter adding XDominance and PhaseID; returns (filter, has_sediment)."""
    present = point_arrays(source)
    ice = first_present(ICE_CANDIDATES, present)
    if ice is None:
        raise RuntimeError(
            "split_phases: no ice array on the selected source. Looked for %s, found %s. "
            "Add the right name to ICE_CANDIDATES." % (ICE_CANDIDATES, present or "no point arrays"))
    sed = first_present(SED_CANDIDATES, present)
    air = first_present(AIR_CANDIDATES, present)
    pf = ProgrammableFilter(Input=source)
    pf.OutputDataSetType = "Same as Input"
    pf.Script = "ICE = %r\nSED = %r\nAIR = %r\n" % (ice, sed, air) + DOMINANCE_BODY
    RenameSource("phase dominance", pf)
    print("split_phases: ice = '%s', sediment = %s, air = %s"
          % (ice, "'%s'" % sed if sed else "none (a run without sediment)",
             "'%s'" % air if air else "1 - ice%s" % (" - sediment" if sed else "")))
    return pf, sed is not None


def _is_3d(source):
    bounds = source.GetDataInformation().GetBounds()
    return all(bounds[2 * i + 1] > bounds[2 * i] for i in range(3))


def _isovolume(source, array, name, color, opacity, visible, view):
    volume = IsoVolume(Input=source, registrationName=name)
    volume.InputScalars = ["POINTS", array]
    volume.ThresholdRange = [0.0, 2.0]          # dominance lies in [-1, 1]
    RenameSource(name, volume)
    display = Show(volume, view)
    ColorBy(display, None)                      # solid color, no scalar mapping
    display.AmbientColor = color
    display.DiffuseColor = color
    display.Opacity = opacity
    if not visible:
        Hide(volume, view)
    return volume


def main():
    source = GetActiveSource()
    if source is None:
        raise RuntimeError("split_phases: nothing selected -- pick a source in the Pipeline Browser first.")
    view = GetActiveViewOrCreate("RenderView")
    three_d = _is_3d(source)
    dom, has_sed = phase_dominance(source)
    ice = _isovolume(dom, "IceDominance", "IcePhaseVolume", ICE_COLOR, 1.0, True, view)
    _isovolume(dom, "AirDominance", "AirPhaseVolume", AIR_COLOR, AIR_OPACITY,
               (not three_d) or SHOW_AIR_IN_3D, view)
    if has_sed:
        _isovolume(dom, "SedDominance", "SedPhaseVolume", SED_COLOR, 1.0, True, view)
    Hide(source, view)
    SetActiveSource(ice)
    Render()
    print("  IcePhaseVolume, AirPhaseVolume%s: where that phase has the largest fraction%s"
          % (", SedPhaseVolume" if has_sed else "",
             "  (air hidden -- 3D input, it would enclose the rest)" if three_d and not SHOW_AIR_IN_3D else ""))


main()
