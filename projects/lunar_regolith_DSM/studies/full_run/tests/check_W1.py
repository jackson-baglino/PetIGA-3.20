#!/usr/bin/env python3
"""W1 check: total water is conserved in a closed box while ice sublimates into undersaturated gas.

    check_W1.py --run-folder RUN [--tol 0.02] [--sat-tol 0.05] [--rho-i 919]

Water per unit depth W = rho_i * int(ice_fraction) + int(gas_fraction * rho_v)   [kg m^-1]
(contract quantities only). The amount that changed phase is dV = change of int(gas_fraction * rho_v).
PASS when
  1. |W_end - W_start| <= tol * |dV|              (conservation, judged against the phase change);
  2. the gas reached saturation: |u_end| <= sat_tol, u = <rho_v>_gas / rho_vs(T_gas) - 1, so dV is the
     whole 0.8 rho_vs * gas area and not a partial transient;
  3. dV > 0 (ice sublimated, as the undersaturated start requires).
Source of the integrals: gen_evo.dat (quadrature of the contract quantities), first and last rows, when its
printed digits resolve W to better than tol/10 of dV; otherwise the first and last contract snapshots
integrated exactly over the B-spline basis (nodal products for gas_fraction * rho_v). Both are reported.
Reported, not gated: energy balance (change of sensible heat + L * dV) / (L * dV) from the snapshots with
C = C_i ice + C_a gas + C_g (1 - psi); it should be near 0 if energy is conserved.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import (PAR, Evo, Mesh, check_parser, emit, load_contract, load_psi, rho_vs, run_check,  # noqa: E402
                    run_opts, snapshots)


def snap_integrals(mesh, c):
    return mesh.integral(c["ice_fraction"]), mesh.integral(c["gas_fraction"] * c["rho_v"])


def main(argv=None):
    ap = check_parser(__doc__)
    ap.add_argument("--tol", type=float, default=0.02)
    ap.add_argument("--sat-tol", type=float, default=0.05)
    ap.add_argument("--energy-tol", type=float, default=None,
                    help="gate |energy_balance| <= this (test E1; added 2026-11-23 by the main session)")
    ap.add_argument("--rho-i", type=float, default=PAR["rho_i"])
    a = ap.parse_args(argv)
    run = a.run_folder
    mesh = Mesh(run_opts(run))
    ri = a.rho_i
    out = {"run_folder": run}

    # snapshots
    snaps = snapshots(run)
    c0, c1 = load_contract(snaps[0], mesh), load_contract(snaps[-1], mesh)
    I0s, V0s = snap_integrals(mesh, c0)
    I1s, V1s = snap_integrals(mesh, c1)
    dVs = V1s - V0s
    dWs = ri * (I1s - I0s) + dVs
    out.update(snap_first=os.path.basename(snaps[0]), snap_last=os.path.basename(snaps[-1]),
               dV_snap=dVs, dW_snap=dWs, ratio_snap=dWs / dVs if dVs else np.inf)

    # gen_evo
    ratio_evo, usable = None, False
    try:
        ev = Evo(run)
        ci, cv = ev.ice_col(), ev.gasrho_col()
        d = ev.data
        dVe = d[-1, cv] - d[0, cv]
        dWe = ri * (d[-1, ci] - d[0, ci]) + dVe
        res = ri * (ev.resolution(ci, 0) + ev.resolution(ci, -1)) + ev.resolution(cv, 0) + ev.resolution(cv, -1)
        ratio_evo = dWe / dVe if dVe else np.inf
        usable = res <= 0.1 * a.tol * abs(dVe)
        out.update(dV_evo=dVe, dW_evo=dWe, ratio_evo=ratio_evo, evo_print_resolution_W=res,
                   evo_t_first=d[0, ev.time_col()], evo_t_last=d[-1, ev.time_col()])
    except Exception as e:                          # noqa: BLE001
        out["evo_error"] = f"{type(e).__name__}: {e}"
    if usable:
        ratio, dV, src = ratio_evo, out["dV_evo"], "gen_evo"
    else:
        ratio, dV, src = out["ratio_snap"], dVs, "snapshots"

    # saturation at the end: pure-gas nodes of the last snapshot
    gas = c1["gas_fraction"] > 0.99
    rho_g, T_g = float(np.mean(c1["rho_v"][gas])), float(np.mean(c1["T"][gas]))
    u_end = rho_g / float(rho_vs(T_g)) - 1.0
    gas0 = c0["gas_fraction"] > 0.99
    u_start = float(np.mean(c0["rho_v"][gas0])) / float(rho_vs(np.mean(c0["T"][gas0]))) - 1.0
    G1 = mesh.integral(c1["gas_fraction"])
    dV_expected = (rho_g - float(np.mean(c0["rho_v"][gas0]))) * G1

    # energy (reported only)
    try:
        psi = load_psi(run, mesh)
        def E(c):
            C = PAR["C_i"] * c["ice_fraction"] + PAR["C_a"] * c["gas_fraction"] + PAR["C_g"] * (1 - psi)
            return mesh.integral(C * c["T"])
        dE_sens = E(c1) - E(c0)
        out["energy_balance"] = (dE_sens + PAR["L_sub"] * dVs) / (PAR["L_sub"] * dVs)
        out["dT_mean_K"] = float(np.mean(c1["T"] - c0["T"]))
    except Exception as e:                          # noqa: BLE001
        out["energy_error"] = f"{type(e).__name__}: {e}"

    ok = abs(ratio) <= a.tol and abs(u_end) <= a.sat_tol and dV > 0
    if a.energy_tol is not None:
        eb = out.get("energy_balance")
        out["energy_tol"] = a.energy_tol
        ok = ok and eb is not None and abs(eb) <= a.energy_tol
    out.update(source=src, dW_over_dV=ratio, tol=a.tol, u_start=u_start, u_end=u_end, sat_tol=a.sat_tol,
               dV_expected_from_saturation=dV_expected, dV_over_expected=dV / dV_expected if dV_expected else None,
               **{"pass": ok})
    return emit(out)


if __name__ == "__main__":
    sys.exit(run_check(main))
