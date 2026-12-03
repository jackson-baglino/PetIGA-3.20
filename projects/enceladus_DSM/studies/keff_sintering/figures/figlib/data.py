"""figlib.data -- the only readers the manuscript figures use.

Runs are loaded by registry id. The k_eff + SSA pairing, the opening frame and
tau_sub come from the existing, tested postprocess readers (plot_keff.load,
plot_keff.opening_index, plot_keff.read_tau_sub, pplib.step_times); this
module adds the per-run quantities every figure needs and nothing else.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

from . import registry
from .style import CONTENT, COLOR, DAY

PROJ = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(PROJ / "postprocess"))
import pplib  # noqa: E402
from plot_keff import load as _load_keff, opening_index, read_tau_sub  # noqa: E402

_REG = None


def reg() -> dict:
    global _REG
    if _REG is None:
        _REG = registry.load()
    return _REG


def load_run(run_id: str) -> dict:
    """One run's k_eff and SSA series, by registry id.

    Keys: t [s], td [d], th (= t / tau_sub), kiso, ssa [1/m], step, tau,
    i_open (the opening frame, rules: pplib.opening_step), i_legacy (the old
    figure scripts' first sample with t >= 1 s), and the registry metadata
    phi, T, seed, id, dir."""
    e = registry.run_entry(reg(), run_id)
    d = Path(e["local"])
    r = _load_keff(d)
    if r is None:
        raise RuntimeError(f"no k_eff / SSA series in {d}")
    tau = read_tau_sub(d)
    if not tau:
        raise RuntimeError(f"no tau_sub in {d}/outp.txt")
    t = np.asarray(r["t"], dtype=float)
    out = {"t": t, "td": t / DAY, "th": t / tau, "kiso": np.asarray(r["kiso"], float),
           "ssa": np.asarray(r["ssa"], float), "step": np.asarray(r["step"], int), "tau": tau,
           "i_open": opening_index(r), "i_legacy": int(np.argmax(t >= 1.0)),
           "id": run_id, "dir": d}
    for k in ("phi", "T", "seed"):
        out[k] = e[k]
    if not (CONTENT["opening_t_min_s"] <= t[out["i_open"]] <= CONTENT["opening_t_max_s"]):
        raise RuntimeError(f"{run_id}: no opening sample between {CONTENT['opening_t_min_s']} s "
                           f"and {CONTENT['opening_t_max_s']} s")
    return out


def load_runs(spec) -> list[dict]:
    return [load_run(i) for i in registry.run_ids(reg(), spec)]


def snapshots(run_id: str) -> list[dict]:
    """The stored snapshot frames of a run from its opening frame on, in time
    order (rules: content.snapshot_frames = "stored4", so exactly four).

    Each frame: sigma [x 1e-4], phi (ice phase), X, Y [m], t [s], step."""
    from plot_keff_snapshots import make_reader, snap_step, WANT  # noqa: E402
    d = registry.run_dir(reg(), run_id)
    files, reader = make_reader(d, "sol")
    tmap = pplib.step_times(str(d))
    steps = [snap_step(f) for f in files]
    times = [tmap.get(s, np.nan) for s in steps]
    op = pplib.opening_step(steps, times)
    if op is None:
        raise RuntimeError(f"{run_id}: no snapshot at the opening frame")
    i0 = steps.index(op)
    frames = []
    for f, s, t in zip(files[i0:], steps[i0:], times[i0:]):
        fl, X, Y = reader(f, want=WANT)
        sig = COLOR["sigma_scale"] * pplib.supersaturation(fl["VaporDensity"], fl["Temperature"])
        frames.append({"sigma": sig, "phi": fl["IcePhase"], "X": X, "Y": Y, "t": float(t), "step": s})
    if CONTENT["snapshot_frames"] == "stored4" and len(frames) != 4:
        raise RuntimeError(f"{run_id}: {len(frames)} stored frames from the opening one, rules want 4")
    return frames


def pore_sigma(frames) -> np.ndarray:
    """Supersaturation values in the pore (phi_i < 0.5) of the given frames."""
    return np.concatenate([f["sigma"][f["phi"] < 0.5] for f in frames])
