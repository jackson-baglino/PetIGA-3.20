"""figlib.registry -- figure_registry.json: which simulations feed which figure.

The registry is the one record of the runs each figure uses, with the local
directory and the HPC directory of every run. figlib.data loads runs ONLY by
their registry id; nothing globs a campaign folder, so a newly fetched run can
neither change a figure nor enter a fit until it is registered here.

Overrides (used by the build-system self-test): FIG_REGISTRY points at another
registry file.
"""
from __future__ import annotations

import json
import os
from pathlib import Path

FIG_DIR = Path(__file__).resolve().parents[1]


def path() -> Path:
    return Path(os.environ.get("FIG_REGISTRY", FIG_DIR / "figure_registry.json"))


def load() -> dict:
    with open(path()) as fh:
        return json.load(fh)


def run_entry(reg: dict, run_id: str) -> dict:
    try:
        return reg["runs"][run_id]
    except KeyError:
        raise KeyError(f"run '{run_id}' is not in the registry ({path()})") from None


def run_dir(reg: dict, run_id: str) -> Path:
    return Path(run_entry(reg, run_id)["local"])


def run_ids(reg: dict, spec) -> list[str]:
    """A variant's runs: a list of ids and/or run-set names, expanded in order."""
    out = []
    for item in spec:
        if item in reg.get("run_sets", {}):
            out.extend(reg["run_sets"][item])
        else:
            run_entry(reg, item)
            out.append(item)
    return out


def input_path(reg: dict, name: str) -> Path:
    try:
        return Path(reg["inputs"][name]["local"])
    except KeyError:
        raise KeyError(f"input '{name}' is not in the registry ({path()})") from None


def targets(reg: dict):
    """[(figure, variant, entry)] for every variant of every figure, in
    registry order."""
    out = []
    for fig, fentry in reg["figures"].items():
        for var, ventry in fentry["variants"].items():
            out.append((fig, var, ventry))
    return out


def target_folder(reg: dict, fig: str, var: str) -> str:
    """Where a target goes inside a batch: the figure's manuscript variant in
    <Figure>/, every other variant in candidates/<Figure>_<variant>/."""
    if reg["figures"][fig].get("manuscript") == var:
        return fig
    return f"candidates/{fig}_{var}"
