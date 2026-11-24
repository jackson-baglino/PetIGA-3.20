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
from common import Evo, Mesh, check_parser, emit, has_nan, load_contract, run_check, run_opts, snapshots  # noqa: E402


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
    out["pass"] = bool(t_end >= 0.999 * t_final and len(snaps) >= a.min_snapshots and not bad)
    return emit(out)


if __name__ == "__main__":
    sys.exit(run_check(main))
