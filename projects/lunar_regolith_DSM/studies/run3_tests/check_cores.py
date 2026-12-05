#!/usr/bin/env python3
"""Check of the spring-configuration test (setup_cores.py): no air at the ice-sediment interface.

    check_cores.py --run-folder RUN [--film-tol 0.05]

Output contract only. The contact nodes are the pore nodes with a grain node among their four neighbors (the
cores' surface; the cores lie inside the ice, so every contact is an ice-sediment contact). For every snapshot:
the largest and mean gas share of the pore, gas_fraction / (ice_fraction + gas_fraction), at the contact nodes,
and the smallest ice share there (the ice must still enclose the cores). PASS when at every snapshot the largest
gas share <= film_tol. 2026-12-04: the spring 2026 runs of the first model grew air pockets at this interface.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common3 import C  # noqa: E402


def main(argv=None):
    ap = C.check_parser(__doc__)
    ap.add_argument("--film-tol", type=float, default=0.05)
    ap.add_argument("--model", default=None, help="also gate the model's stored water (stored_water.series)")
    ap.add_argument("--moved-tol", type=float, default=1e-5,
                    help="or relative to the ice mass that moved, rho_i int|ice_end - ice_start| (2026-12-05: the "
                         "re-wetting undercut moves 1e-8 kg/m of ice and conserved stored water to 3e-7 of it)")
    ap.add_argument("--water-tol", type=float, default=1e-7,
                    help="relative to the stored water; 1e-7 is 10 times the worst drift of a correct run at the "
                         "default tolerances over 2e5 s (7.5e-9, R3_CA_90_undercut, 2026-12-04)")
    ap.add_argument("--min-cover", type=float, default=1e-6)
    a = ap.parse_args(argv)
    mesh = C.Mesh(C.run_opts(a.run_folder))
    rows, why = [], []
    for f in C.snapshots(a.run_folder):
        c = C.load_contract(f, mesh)
        ice, gas = np.squeeze(c["ice_fraction"]), np.squeeze(c["gas_fraction"])
        pore = ice + gas
        g = np.pad(pore < 0.05, 1, constant_values=False)
        nb = g[:-2, 1:-1] | g[2:, 1:-1] | g[1:-1, :-2] | g[1:-1, 2:]
        contact = (pore >= 0.95) & nb
        share = gas[contact] / np.maximum(pore[contact], 1e-12)
        r = {"snapshot": os.path.basename(f), "contact_nodes": int(contact.sum()),
             "gas_share_max": float(share.max()) if share.size else None,
             "gas_share_mean": float(share.mean()) if share.size else None,
             "ice_share_min": float((1 - share).min()) if share.size else None}
        rows.append(r)
        if not share.size:
            why.append(f"{r['snapshot']}: no contact nodes")
        elif r["gas_share_max"] > a.film_tol:
            why.append(f"{r['snapshot']}: gas share {r['gas_share_max']:.3g} at the ice-sediment interface")
        # validity: the ice must still cover the cores; a receded ice front exposes the core to the gas, which the film
        # measure cannot tell from a film (2026-12-04 critic review). Cover = the distance from each contact node to
        # the nearest pore node that is mostly gas; the run is invalid (not a model failure) below a.min_cover.
        X, Y = np.squeeze(mesh.X), np.squeeze(mesh.Y)
        sh = np.where(pore > 1e-6, ice / np.maximum(pore, 1e-12), 0.0)
        gasn = (pore >= 0.95) & (sh < 0.5)
        if contact.any() and gasn.any():
            from scipy.spatial import cKDTree
            dist, _ = cKDTree(np.column_stack([X[gasn], Y[gasn]])).query(np.column_stack([X[contact], Y[contact]]))
            r["ice_cover_min_m"] = float(dist.min())
            if dist.min() < a.min_cover:
                why.append(f"{r['snapshot']}: INVALID, the ice cover over a core fell to {dist.min():.3g} m")
    out = {"run_folder": a.run_folder, "film_tol": a.film_tol, "snapshots": rows}
    if a.model:
        from common3 import stored_series
        srows = stored_series(a.run_folder, a.model)
        dM = srows[-1]["stored"] - srows[0]["stored"]
        from common3 import PAR3
        _m = C.Mesh(C.run_opts(a.run_folder))
        _sn = C.snapshots(a.run_folder)
        moved = PAR3["rho_i"] * _m.integral(np.abs(C.load_contract(_sn[-1], _m)["ice_fraction"]
                                                   - C.load_contract(_sn[0], _m)["ice_fraction"]))
        out["stored_water_change_rel"] = dM / srows[0]["stored"]
        if abs(dM) > max(a.water_tol * abs(srows[0]["stored"]), a.moved_tol * moved):
            why.append(f"stored water changed by {dM / srows[0]['stored']:.3g} of itself, "
                       f"{dM / moved if moved else float('inf'):.3g} of the ice that moved")
    from separation import check_start
    sep_ok, sep_msg = check_start(a.run_folder)
    out["separation_at_start"] = sep_msg
    if not sep_ok:
        why.append("INVALID START (the test, not the model): " + sep_msg)
    out.update(failures=why, **{"pass": not why})
    return C.emit(out)


if __name__ == "__main__":
    sys.exit(C.run_check(main))
