#!/usr/bin/env python3
"""GT1 check: vapor in equilibrium with an ice disk of radius R satisfies rho_v/rho_vs - 1 = d0/R.

    check_GT1.py --run-folder RUN --radius R [--tol 0.15] [--settle-tol 0.1] [--d0 1.01517e-9]

Measured (last contract snapshot): u = <rho_v>/rho_vs(<T>) - 1 over the pure-gas nodes (gas_fraction > 0.99),
rho_vs from the solver's formula at the measured gas temperature.
Disk radius R_half: the 0.5 level of ice_fraction, from a straight-line fit of atanh(1 - 2 ice_fraction)
against the distance r from the ice centroid over nodes with 0.05 < ice_fraction < 0.95.
Expected: u = d0 / R_half (Gibbs-Thomson, Kaempfer & Plapp 2009; the brief, section 5, criterion 3).
PASS when
  1. |u / (d0/R_half) - 1| <= tol;
  2. equilibrated: |u(last snapshot) - u(previous snapshot)| <= settle_tol * d0/R_half;
  3. the disk survived: |R_half / R_setup - 1| <= 0.1.
Reported: u against d0/R_area (R_area = sqrt(int ice / pi)), the spread of rho_v over gas nodes, u(t) from
gen_evo.dat (int(gas rho_v)/int(gas)).
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import (PAR, Evo, Mesh, check_parser, emit, linfit, load_contract, rho_vs, run_check,  # noqa: E402
                    run_opts, snapshots)


def measure(mesh, c):
    gas = c["gas_fraction"] > 0.99
    rho, T = float(np.mean(c["rho_v"][gas])), float(np.mean(c["T"][gas]))
    u = rho / float(rho_vs(T)) - 1.0
    spread = float((c["rho_v"][gas].max() - c["rho_v"][gas].min()) / rho_vs(T))
    ice = c["ice_fraction"]
    tot = mesh.integral(ice)
    xc, yc = mesh.integral(ice * mesh.X) / tot, mesh.integral(ice * mesh.Y) / tot
    r = np.hypot(mesh.X - xc, mesh.Y - yc)
    band = (ice > 0.05) & (ice < 0.95)
    z = np.arctanh(1.0 - 2.0 * ice[band])
    m, b = linfit(r[band], z)
    R_half = -b / m
    return {"u": u, "T_gas": T, "rho_gas": rho, "rho_spread_over_rhovs": spread, "R_half": R_half,
            "R_area": float(np.sqrt(tot / np.pi)), "centre": [xc, yc], "n_gas_nodes": int(gas.sum()),
            "n_band_nodes": int(band.sum())}


def main(argv=None):
    ap = check_parser(__doc__)
    ap.add_argument("--radius", type=float, required=True, help="disk radius of the setup [m]")
    ap.add_argument("--tol", type=float, default=0.15)
    ap.add_argument("--settle-tol", type=float, default=0.1)
    ap.add_argument("--d0", type=float, default=PAR["d0"])
    a = ap.parse_args(argv)
    run = a.run_folder
    mesh = Mesh(run_opts(run))
    snaps = snapshots(run)
    last = measure(mesh, load_contract(snaps[-1], mesh))
    prev = measure(mesh, load_contract(snaps[-2], mesh))
    first = measure(mesh, load_contract(snaps[0], mesh))
    u_exp = a.d0 / last["R_half"]
    err = last["u"] / u_exp - 1.0
    settle = abs(last["u"] - prev["u"]) / u_exp
    survived = abs(last["R_half"] / a.radius - 1.0) <= 0.1
    out = {"run_folder": run, "radius_setup": a.radius, "u_measured": last["u"], "u_expected": u_exp,
           "err": err, "tol": a.tol, "err_vs_R_area": last["u"] / (a.d0 / last["R_area"]) - 1.0,
           "u_first_snapshot": first["u"], "u_prev_snapshot": prev["u"], "settle": settle,
           "settle_tol": a.settle_tol, "R_half_first": first["R_half"], "last": last}
    try:
        ev = Evo(run)
        d = ev.data
        G, V = d[:, ev.col(["gas_fraction"], ["rho_v", "F1"])], d[:, ev.gasrho_col()]
        out["u_evo_t"] = d[:, ev.time_col()][-8:]
        out["u_evo"] = (V / G / PAR["rho_vs"] - 1.0)[-8:]
    except Exception as e:                          # noqa: BLE001
        out["evo_error"] = f"{type(e).__name__}: {e}"
    out["pass"] = bool(abs(err) <= a.tol and settle <= a.settle_tol and survived)
    return emit(out)


if __name__ == "__main__":
    sys.exit(run_check(main))
