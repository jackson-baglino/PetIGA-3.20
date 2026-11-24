#!/usr/bin/env python3
"""DEMO_bridge check (not a physics test): the run finished and wrote enough clean snapshots for a movie.

    check_DEMO_bridge.py --run-folder RUN [--min-snapshots 20]

PASS when the last gen_evo.dat time is >= 0.999 * t_final (staged -t_final), at least min-snapshots
contract_*.dat files exist, and none holds a NaN or Inf. Reported: ice area at the first and last snapshot
and the largest change of ice_fraction at any node (how visibly the bridge evolved).
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import load_psi, Evo, Mesh, check_parser, emit, has_nan, load_contract, run_check, run_opts, snapshots  # noqa: E402


def main(argv=None):
    ap = check_parser(__doc__)
    ap.add_argument("--min-snapshots", type=int, default=20)
    a = ap.parse_args(argv)
    run = a.run_folder
    o = run_opts(run)
    t_final = float(o["-t_final"])
    ev = Evo(run)
    t_end = float(ev.data[-1, ev.time_col()])
    snaps = snapshots(run)
    bad = has_nan(run)
    out = {"run_folder": run, "t_final": t_final, "t_end": t_end, "n_snapshots": len(snaps), "nan_files": bad,
           "min_snapshots": a.min_snapshots}
    if snaps and not bad:
        mesh = Mesh(o)
        c0, c1 = load_contract(snaps[0], mesh), load_contract(snaps[-1], mesh)
        out["ice_area_first_um2"] = mesh.integral(c0["ice_fraction"]) * 1e12
        out["ice_area_last_um2"] = mesh.integral(c1["ice_fraction"]) * 1e12
        out["max_node_change_ice_fraction"] = float(np.max(np.abs(c1["ice_fraction"] - c0["ice_fraction"])))
        # Reported, not gated (main session, 2026-11-23, after two blind reviews): the physics the new model exists
        # for. A gas film where ice meets a grain, and ice inside a grain, are the failures of the abandoned
        # three-phase attempt; no locked test checks them yet. The film is measured where it would sit: at grain-
        # edge nodes (0.05 < psi < 0.95) whose pore-side neighbor, 2 um along grad psi, is ice (ice/psi > 0.9).
        # There a good contact has gas/psi near 0 and a film has gas/psi near 1.
        try:
            from scipy.interpolate import RegularGridInterpolator
            psi = load_psi(run, mesh)
            if mesh.dim != 2:
                raise ValueError("film measure needs 2D")
            gx, gy = np.gradient(psi, mesh.axes[0], mesh.axes[1])
            gn = np.hypot(gx, gy) + 1e-30
            step = 2e-6
            for tag, c in (("first", c0), ("last", c1)):
                ratio = np.where(psi > 1e-6, c["ice_fraction"] / np.maximum(psi, 1e-6), 0.0)
                interp = RegularGridInterpolator((mesh.axes[0], mesh.axes[1]), ratio, bounds_error=False,
                                                 fill_value=0.0)
                edge = (psi > 0.05) & (psi < 0.95)
                px = mesh.X[edge] + step * gx[edge] / gn[edge]
                py = mesh.Y[edge] + step * gy[edge] / gn[edge]
                pore_ice = interp(np.column_stack([px, py]))
                touch = pore_ice > 0.9
                gas_over_psi = c["gas_fraction"][edge] / np.maximum(psi[edge], 1e-6)
                out[f"contact_edge_nodes_{tag}"] = int(np.count_nonzero(touch))
                out[f"film_gas_over_psi_max_{tag}"] = float(np.max(gas_over_psi[touch])) if np.any(touch) else None
                out[f"film_gas_over_psi_mean_{tag}"] = float(np.mean(gas_over_psi[touch])) if np.any(touch) else None
                inside = psi < 0.05
                out[f"ice_inside_grain_max_{tag}"] = float(np.max(c["ice_fraction"][inside])) if np.any(inside) else 0.0
                out[f"ice_plus_gas_minus_psi_max_{tag}"] = float(np.max(np.abs(c["ice_fraction"] + c["gas_fraction"]
                                                                                - psi)))
        except Exception as e:                      # noqa: BLE001
            out["contact_report_error"] = f"{type(e).__name__}: {e}"
    out["pass"] = bool(t_end >= 0.999 * t_final and len(snaps) >= a.min_snapshots and not bad)
    return emit(out)


if __name__ == "__main__":
    sys.exit(run_check(main))
