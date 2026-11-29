#!/usr/bin/env python3
"""Run-3 tests W and E: total water (and, for E, energy) is conserved in a closed box while ice sublimates into
undersaturated gas.

    check_W.py --run-folder RUN [--tol 0.02] [--sat-tol 0.05] [--energy-tol 0.05]

Contract quantities only (ice_fraction, gas_fraction, T [C], rho_v), so the check does not depend on the model.
Water per unit depth  W = rho_i int(ice_fraction) + int(gas_fraction rho_v); dV = change of int(gas_fraction rho_v).
PASS when |W_end - W_start| <= tol |dV|, the gas reached saturation (|u_end| <= sat_tol with u = rho_v /
rho_vs(T) - 1 over pure-gas nodes, rho_vs the model's ideal-gas law), and dV > 0. With --energy-tol, also
|dE_sensible + L_sub dV| <= energy_tol L_sub |dV|, with heat capacities per volume C_i ice + C_a gas + C_r grain,
the grain fraction 1 - ice - gas; C_a is the ideal-gas value at the run temperature (as the model uses).
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common3 import C, PAR3, rho_vs  # noqa: E402


def main(argv=None):
    ap = C.check_parser(__doc__)
    ap.add_argument("--tol", type=float, default=0.02)
    ap.add_argument("--sat-tol", type=float, default=0.05)
    ap.add_argument("--energy-tol", type=float, default=None)
    a = ap.parse_args(argv)
    run = a.run_folder
    mesh = C.Mesh(C.run_opts(run))
    snaps = C.snapshots(run)
    c0, c1 = C.load_contract(snaps[0], mesh), C.load_contract(snaps[-1], mesh)
    ri = PAR3["rho_i"]
    I0, V0 = mesh.integral(c0["ice_fraction"]), mesh.integral(c0["gas_fraction"] * c0["rho_v"])
    I1, V1 = mesh.integral(c1["ice_fraction"]), mesh.integral(c1["gas_fraction"] * c1["rho_v"])
    dV = V1 - V0
    dW = ri * (I1 - I0) + dV
    ratio = dW / dV if dV else np.inf
    gas1, gas0 = c1["gas_fraction"] > 0.99, c0["gas_fraction"] > 0.99
    u_end = float(np.mean(c1["rho_v"][gas1])) / float(rho_vs(np.mean(c1["T"][gas1]))) - 1.0
    u_start = float(np.mean(c0["rho_v"][gas0])) / float(rho_vs(np.mean(c0["T"][gas0]))) - 1.0
    T0 = float(np.mean(c0["T"])) + 273.15

    def energy(c):
        grain = np.clip(1.0 - c["ice_fraction"] - c["gas_fraction"], 0.0, 1.0)
        Cv = PAR3["C_i"] * c["ice_fraction"] + PAR3["C_a_at"](T0) * c["gas_fraction"] + PAR3["C_r"] * grain
        return mesh.integral(Cv * c["T"])
    dE = energy(c1) - energy(c0)
    eb = (dE + PAR3["L_sub"] * dV) / (PAR3["L_sub"] * dV) if dV else np.inf
    ok = abs(ratio) <= a.tol and abs(u_end) <= a.sat_tol and dV > 0
    out = {"run_folder": run, "snap_first": os.path.basename(snaps[0]), "snap_last": os.path.basename(snaps[-1]),
           "dV": dV, "dW": dW, "dW_over_dV": ratio, "tol": a.tol, "u_start": u_start, "u_end": u_end,
           "sat_tol": a.sat_tol, "energy_balance": eb, "dT_mean_K": float(np.mean(c1["T"] - c0["T"]))}
    if a.energy_tol is not None:
        out["energy_tol"] = a.energy_tol
        ok = ok and abs(eb) <= a.energy_tol
    out["pass"] = bool(ok)
    return C.emit(out)


if __name__ == "__main__":
    sys.exit(C.run_check(main))
