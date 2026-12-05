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
    return C.emit({"run_folder": a.run_folder, "film_tol": a.film_tol, "snapshots": rows, "failures": why,
                   "pass": not why})


if __name__ == "__main__":
    sys.exit(C.run_check(main))
