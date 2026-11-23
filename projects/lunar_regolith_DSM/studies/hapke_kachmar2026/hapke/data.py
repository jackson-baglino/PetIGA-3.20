"""Loaders for the CaltechDATA input files (10.22002/a9brj-t5d68).

All wavelengths are returned in micrometers.
"""
from pathlib import Path

import numpy as np

DATA_DIR = Path(__file__).resolve().parent.parent / "data" / "inputs"

# Iwabuchi & Yang file: column 0 = wavelength [um], columns 1-12 = n at
# 160:10:270 K, columns 13-24 = k at the same temperatures. Layout checked from
# the numbers (n ~ 1.29 and k ~ 5e-4 at 1.49 um; n < 1 and k ~ 0.4 at 3 um).
IY_TEMPS = np.arange(160, 271, 10)


def _numeric_rows(path):
    """Read whitespace-separated numeric rows, skipping comments and headers."""
    rows = []
    with open(path) as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            try:
                rows.append([float(x) for x in s.split()])
            except ValueError:
                continue  # a header line such as "Lambda [um] ..."
    return np.array(rows)


def load_ice_nk(dataset="mastrapa", phase="crystalline", temperature=100,
                data_dir=DATA_DIR):
    """Return (wavelength_um, n, k) for one dataset/phase/temperature.

    dataset: "mastrapa" (phase "crystalline" or "amorphous") or "iy"
    (Iwabuchi & Yang, crystalline only). Temperature must be one of the
    tabulated values; no interpolation in temperature is done.
    """
    data_dir = Path(data_dir)
    ds = dataset.lower()
    if ds in ("mastrapa", "m"):
        fname = {"crystalline": "Mastrapa_cryst.txt",
                 "amorphous": "Mastrapa_amorph.txt"}[phase.lower()]
        tab = np.loadtxt(data_dir / fname, usecols=(1, 2, 3, 4))
        sel = tab[:, 0] == float(temperature)
        if not sel.any():
            raise ValueError(f"T = {temperature} K not in {fname}; available: "
                             f"{np.unique(tab[:, 0]).tolist()}")
        t = tab[sel]
        order = np.argsort(t[:, 1])
        return t[order, 1], t[order, 2], t[order, 3]
    if ds in ("iy", "i&y", "iwabuchi", "iwabuchi_yang"):
        if phase.lower() != "crystalline":
            raise ValueError("Iwabuchi & Yang data are crystalline only")
        idx = np.nonzero(IY_TEMPS == int(temperature))[0]
        if idx.size == 0:
            raise ValueError(f"T = {temperature} K not in I&Y; available: "
                             f"{IY_TEMPS.tolist()}")
        j = int(idx[0])
        tab = np.loadtxt(data_dir / "I&Y_cryst.txt")
        return tab[:, 0], tab[:, 1 + j], tab[:, 13 + j]
    raise ValueError(f"unknown dataset {dataset!r}")


def load_regolith(source="epoxi", terrain="highlands", data_dir=DATA_DIR):
    """Return (wavelength_um, reflectance_factor) of a regolith endmember.

    source "epoxi": terrain "highlands" or "maria" (i = 30 deg, e = 0 deg).
    source "m3": average polar sunlit terrains (i = 30 deg, e = 0 deg).
    The file headers state both are reflectance factors at i = 30, e = 0.
    """
    data_dir = Path(data_dir)
    if source.lower() == "epoxi":
        tab = _numeric_rows(data_dir / "ENDMEMBERS_EPOXI.txt")
        col = {"highlands": 1, "maria": 2}[terrain.lower()]
        return tab[:, 0], tab[:, col]
    if source.lower() == "m3":
        tab = _numeric_rows(data_dir / "ENDMEMBERS_M3.txt")
        return tab[:, 0], tab[:, 1]
    raise ValueError(f"unknown regolith source {source!r}")


def load_li2018(data_dir=DATA_DIR):
    """Return (wavelength_um, dict of crater -> reflectance) from ICE_Li2018."""
    path = Path(data_dir) / "ICE_Li2018.txt"
    names = None
    with open(path) as fh:
        for line in fh:
            if line.startswith("Lambda"):
                # header: "Lambda [um] Rozhdestvenskiy de Gerlache   Faustini"
                rest = line.split("]", 1)[1]
                names = ["Rozhdestvenskiy", "de Gerlache", "Faustini"]
                assert all(nm.split()[-1] in rest for nm in names), rest
                break
    tab = _numeric_rows(path)
    return tab[:, 0], {nm: tab[:, i + 1] for i, nm in enumerate(names)}
