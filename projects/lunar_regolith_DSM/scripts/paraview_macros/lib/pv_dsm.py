"""pv_dsm.py -- helpers shared by the project's ParaView macros (imported by them; not a macro itself).

The macros in scripts/paraview_macros/ are linked into ~/.config/ParaView/Macros/ (README.md, Install), and each
finds this file through its link: <real path of the macro>/lib/pv_dsm.py. One copy of each piece (2026-12-07):

- run_dir / gen_info: the run folder behind the data, and a generated model's parameters from its gen_info.txt;
- phase arrays and the "phase dominance" filter (which phase has the largest fraction at each point), so a run with
  sediment splits into ice, air and sediment and a run without into ice and air exactly as before;
- the saturation law, as code for Programmable Filters: a generated model's own (ideal gas, constants from
  gen_info.txt) or the hand-written solver's, and a filter that adds Supersaturation;
- cmocean color presets from postprocess/colormaps (ice, dense, balance, turbid, thermal) and a coloring helper;
- print_once, for Programmable Filter scripts that ParaView executes on every pipeline update.
"""
import os

from paraview import servermanager
from paraview.simple import (
    ColorBy,
    CreateRenderView,
    GetActiveView,
    GetColorTransferFunction,
    GetViews,
    ProgrammableFilter,
    RenameSource,
    SetActiveView,
)

LIB = os.path.dirname(os.path.realpath(__file__))
PROJECT = os.path.dirname(os.path.dirname(os.path.dirname(LIB)))
COLORMAP_DIR = os.path.join(PROJECT, "postprocess", "colormaps")

ICE = ["IcePhase", "phaseice", "phi", "Phase"]
SED = ["SedPhase", "phasesed"]
AIR = ["AirPhase", "phaseair"]
TEMP = ["Temperature", "temp", "T"]          # degrees C
RHOV = ["VaporDensity", "rho_v", "rhov"]

# Field -> cmocean map (the presets in postprocess/colormaps): ice fraction, vapor density, signed
# supersaturation (diverging, centered on 0), sediment, temperature.
CMAP = {"ice": "cmocean_ice", "vapor": "cmocean_dense", "supersaturation": "cmocean_balance",
        "sediment": "cmocean_turbid", "temperature": "cmocean_thermal"}

# The hand-written solver's constants (src/material_properties.c RhoVS_I; comp_eps.py gamma V_m / R).
RHO_AIR = float(os.environ.get("PV_RHO_AIR", 1.341))
GAMMA_VM_OVER_R = float(os.environ.get("PV_GAMMA_VM_OVER_R", 2.574e-7))
GEN_KEYS = ("W", "gamma_iv", "m_w", "k_B", "rho_i", "P_1", "T_1",
            "k_p0", "k_p1", "k_p2", "k_p3", "k_p4", "k_p5")


# ---------------------------------------------------------------------------------------------------- the run
def source_files(src):
    """File names behind src, following Input links upstream to the reader."""
    seen, stack = set(), [src]
    while stack:
        node = stack.pop(0)
        if node is None or id(node) in seen:
            continue
        seen.add(id(node))
        for prop in ("FileName", "FileNames"):
            try:
                value = getattr(node, prop)
            except AttributeError:
                continue
            if value:
                return [value] if isinstance(value, str) else [str(v) for v in value]
        try:
            up = node.Input
        except AttributeError:
            continue
        if up is not None:
            try:
                stack.extend(list(up))
            except TypeError:
                stack.append(up)
    return []


def run_dir(src, marker=("gen_info.txt", "outp.txt")):
    """The run folder: the first folder at or above the data file holding one of `marker`, or None."""
    files = source_files(src)
    if not files:
        return None
    d = os.path.dirname(os.path.abspath(files[0]))
    for _ in range(4):
        if any(os.path.isfile(os.path.join(d, m)) for m in marker):
            return d
        parent = os.path.dirname(d)
        if parent == d:
            break
        d = parent
    return None


def gen_info(src):
    """A generated model's parameters ({name: float}, every 'param' line of gen_info.txt), or None when the data is
    not from a generated model or lacks a key the saturation law needs."""
    d = run_dir(src, ("gen_info.txt",))
    if d is None:
        return None
    vals = {}
    with open(os.path.join(d, "gen_info.txt")) as handle:
        for line in handle:
            parts = line.split()
            if len(parts) >= 3 and parts[0] == "param":
                try:
                    vals[parts[1]] = float(parts[2])
                except ValueError:
                    pass
    missing = [k for k in GEN_KEYS if k not in vals]
    if missing:
        print("pv_dsm: %s lacks %s; using the hand-written solver's law" % (d, missing))
        return None
    return vals


def interface_length(src):
    """(length, where from): the run's interface length scale -- W of a generated model (gen_info.txt), else -eps
    from the .opts the run script staged beside the data -- or (None, why)."""
    gen = gen_info(src)
    if gen is not None:
        return gen["W"], "W in gen_info.txt"
    d = run_dir(src, ("outp.txt",)) or run_dir(src, ("gen_info.txt",))
    if d:
        import re
        for name in sorted(os.listdir(d)):
            if name.endswith(".opts"):
                for line in open(os.path.join(d, name), errors="replace"):
                    m = re.match(r"^\s*-eps\s+([0-9eE.+-]+)", line)
                    if m:
                        return float(m.group(1)), "-eps in %s" % name
    return None, "no gen_info.txt or -eps found"


def time_files(src):
    """{time: data file} from a .pvd reader (its DataSet entries), else {}."""
    files = source_files(src)
    if not files or not files[0].endswith(".pvd"):
        return {}
    import xml.etree.ElementTree as ET
    root = os.path.dirname(os.path.abspath(files[0]))
    out = {}
    for ds in ET.parse(files[0]).getroot().iter("DataSet"):
        out[float(ds.get("timestep"))] = os.path.join(root, ds.get("file"))
    return out


# ------------------------------------------------------------------------------------------------- the phases
def point_arrays(src):
    info = src.GetPointDataInformation()
    return [info.GetArray(i).GetName() for i in range(info.GetNumberOfArrays())]


def first_present(candidates, present):
    return next((n for n in candidates if n in present), None)


def phase_names(src):
    """{'ice', 'sed', 'air', 'temp', 'rhov'}: the array name of each on src, None where absent."""
    present = point_arrays(src)
    names = {"ice": first_present(ICE, present), "sed": first_present(SED, present),
             "air": first_present(AIR, present), "temp": first_present(TEMP, present),
             "rhov": first_present(RHOV, present)}
    if names["ice"] is None:
        raise RuntimeError("no ice array on the selected source (looked for %s); found %s" % (ICE, present))
    return names


# Programmable Filter code: the saturation law (needs LAW, GEN, RHO_AIR, GAMMA_VM_OVER_R in its header).
SATURATION_CODE = r'''
def rho_vs_of(temK):
    """Saturation vapor density over flat ice [kg/m^3] and d0 [m] at temK [K]."""
    if LAW == "ideal":          # a generated model's own law (gen_info.txt)
        Pvs = GEN["P_1"] * np.exp(GEN["k_p0"] / temK + GEN["k_p1"] + GEN["k_p2"] * temK + GEN["k_p3"] * temK ** 2
                                  + GEN["k_p4"] * temK ** 3 + GEN["k_p5"] * np.log(temK / GEN["T_1"]))
        return GEN["m_w"] * Pvs / (GEN["k_B"] * temK), GEN["gamma_iv"] * GEN["m_w"] / (GEN["rho_i"] * GEN["k_B"] * temK)
    Pvs = np.exp(-0.5865e4 / temK + 0.2224e2 + 0.1375e-1 * temK - 0.3403e-4 * temK ** 2 + 0.2697e-7 * temK ** 3
                 + 0.6918 * np.log(temK))
    return RHO_AIR * 0.62 * Pvs / np.maximum(101325.0 - Pvs, 1.0e-12), GAMMA_VM_OVER_R / temK
'''

# Programmable Filter code: print each message once per data time (ParaView runs the script on every update).
PRINT_ONCE_CODE = r'''
import builtins as _bi
from vtkmodules.vtkCommonDataModel import vtkDataObject as _VDO
_PRINTED = _bi.__dict__.setdefault("_pv_dsm_printed", set())
try:
    _T_NOW = float(inputs[0].VTKObject.GetInformation().Get(_VDO.DATA_TIME_STEP()))
except Exception:
    _T_NOW = None
def say(*args):
    key = (TAG, _T_NOW, " ".join(str(a) for a in args))
    if key not in _PRINTED:
        _PRINTED.add(key)
        print(*args)
'''


def law_header(gen):
    """Header lines defining LAW, GEN, RHO_AIR, GAMMA_VM_OVER_R for SATURATION_CODE."""
    return ("LAW = %r\nGEN = %r\nRHO_AIR = %r\nGAMMA_VM_OVER_R = %r\n"
            % ("ideal" if gen else "solver", dict(gen or {}), RHO_AIR, GAMMA_VM_OVER_R))


DOMINANCE_BODY = r'''
import numpy as np
inp = inputs[0]
output.ShallowCopy(inp.VTKObject)
ice = np.asarray(inp.PointData[ICE], dtype=np.float64)
sed = np.asarray(inp.PointData[SED], dtype=np.float64) if SED else np.zeros_like(ice)
air = np.asarray(inp.PointData[AIR], dtype=np.float64) if AIR else 1.0 - ice - sed
output.PointData.append(ice - np.maximum(air, sed), "IceDominance")
output.PointData.append(air - np.maximum(ice, sed), "AirDominance")
if SED:
    output.PointData.append(sed - np.maximum(ice, air), "SedDominance")
output.PointData.append(np.where((ice >= air) & (ice >= sed), 1.0, np.where(sed > air, 2.0, 0.0)), "PhaseID")
if TEMPN and RHOVN:
    rvs, _ = rho_vs_of(np.asarray(inp.PointData[TEMPN], dtype=np.float64) + 273.15)
    output.PointData.append(np.asarray(inp.PointData[RHOVN], dtype=np.float64) / rvs - 1.0, "Supersaturation")
'''


def dominance_filter(src, name="phase dominance", probe=None):
    """Programmable Filter on src adding IceDominance, AirDominance, SedDominance (with sediment), PhaseID and, when
    the data has temperature and vapor, Supersaturation (the run's own law). Array names and gen_info come from probe
    (default src): pass the reader when src is a filter that has no data until a time is asked (a
    TemporalInterpolator). Returns (filter, names, gen)."""
    names = phase_names(probe or src)
    gen = gen_info(probe or src)
    pf = ProgrammableFilter(Input=src)
    pf.OutputDataSetType = "Same as Input"
    pf.Script = ("import numpy as np\nICE = %r\nSED = %r\nAIR = %r\nTEMPN = %r\nRHOVN = %r\n"
                 % (names["ice"], names["sed"], names["air"], names["temp"], names["rhov"])
                 + law_header(gen) + SATURATION_CODE + DOMINANCE_BODY)
    RenameSource(name, pf)
    print("pv_dsm: ice '%s', air %s, sediment %s; saturation law: %s"
          % (names["ice"], "'%s'" % names["air"] if names["air"] else "1 - ice%s" % (" - sediment" if names["sed"] else ""),
             "'%s'" % names["sed"] if names["sed"] else "none (a run without sediment)",
             "the generated model's (gen_info.txt)" if gen else "the hand-written solver's"))
    return pf, names, gen


# ---------------------------------------------------------------------------------------------- colors, views
def apply_cmocean(lut, preset, fallbacks=("Viridis", "Cool to Warm")):
    """Apply a cmocean preset, importing its JSON from postprocess/colormaps the first time."""
    presets = servermanager.vtkSMTransferFunctionPresets.GetInstance()
    if not presets.HasPreset(preset):
        path = os.path.join(COLORMAP_DIR, preset + ".json")
        if os.path.isfile(path):
            presets.ImportPresets(path)
    if presets.HasPreset(preset):
        lut.ApplyPreset(preset, True)
        return preset
    for name in fallbacks:
        try:
            lut.ApplyPreset(name, True)
            print("pv_dsm: preset %s not found in %s; using '%s'" % (preset, COLORMAP_DIR, name))
            return name
        except RuntimeError:
            continue
    return None


def color(display, view, array, preset, rng=None, symmetric=False, bar=True):
    """Color display by a point array with a cmocean preset; rng fixes the range, symmetric centers it on 0."""
    ColorBy(display, ("POINTS", array))
    lut = GetColorTransferFunction(array)
    apply_cmocean(lut, preset)
    if rng is None:
        display.RescaleTransferFunctionToDataRange(True, False)
        rng = lut.RGBPoints[0], lut.RGBPoints[-4]
    lo, hi = rng
    if symmetric:
        half = max(abs(lo), abs(hi)) or 1.0
        lo, hi = -half, half
    lut.RescaleTransferFunction(lo, hi)
    lut.AutomaticRescaleRangeMode = "Never"
    display.SetScalarBarVisibility(view, bar)
    return lut


def render_view():
    """The active render view, or any render view, or a new one (never a chart or spreadsheet view)."""
    view = GetActiveView()
    if view is not None and view.GetXMLName() == "RenderView":
        return view
    for candidate in GetViews():
        if candidate.GetXMLName() == "RenderView":
            SetActiveView(candidate)
            return candidate
    view = CreateRenderView()
    SetActiveView(view)
    return view
