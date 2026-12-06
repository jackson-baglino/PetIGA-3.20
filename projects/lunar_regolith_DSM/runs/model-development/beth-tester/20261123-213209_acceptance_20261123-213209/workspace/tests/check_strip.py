#!/usr/bin/env python3
"""K1/D1 parallel check: steady transport along x through a 2D strip whose layers vary in y.

    check_strip.py --run-folder RUN --quantity heat|vapor --width W [--tol-a 0.02 --tol-b 0.2]
                   [--flux-col NAME] [--steady-tol 1e-6] [--f 0.6]

Geometry (setup_layers.py strip_heat / strip_vapor): Lx = 10 um, Ly = 100 um, pore layer y in [20, 80] um
(pore fraction f = 0.6), tanh edges of width W; Dirichlet at x = 0 and x = Lx, insulated y faces.
Physics: with uniform Dirichlet faces the exact steady field is linear in x in every layer, whatever k(y),
so the total flux is the arithmetic (parallel) mean:
  heat   int F1_x dA = k_eff dT Ly,   sharp k_eff = f k_a + (1 - f) k_g = 0.012 + 0.68 = 0.692 W m^-1 K^-1
  vapor  int F1_x dA = f_eff D dRho Ly, grains impermeable: sharp f_eff = f = 0.6 (the pore fraction times
         the free-gas flux D dRho/Lx)
with dT = T(x1) - T(x0) = +1 K and dRho = rho(x1) - rho(x0) = -0.2 rho_vs (F1 = +k grad T, + D grad rho, the
sign of F0 - div F1 = 0 as in example_check_layered.py). The flux comes from the last row of gen_evo.dat.
PASS when |measured/sharp - 1| <= tol_a + tol_b * (W / 1 um) and the flux column is steady (last two rows
agree to steady_tol, relative). tol_b covers the interface-width error of a non-linear mixing law
(harmonic k: -0.174 per um of W, scratch/calc.py); a linear law in psi gives 0 at every W.
Reported: the straightness of contract T or rho_v along x (max deviation from the linear profile).
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import PAR, Evo, Mesh, check_parser, emit, load_contract, run_check, run_opts, snapshots  # noqa: E402


def main(argv=None):
    ap = check_parser(__doc__)
    ap.add_argument("--quantity", choices=["heat", "vapor"], required=True)
    ap.add_argument("--width", type=float, required=True, help="psi edge width [m]")
    ap.add_argument("--tol-a", type=float, default=0.02)
    ap.add_argument("--tol-b", type=float, default=0.2)
    ap.add_argument("--flux-col", default=None)
    ap.add_argument("--steady-tol", type=float, default=1e-6)
    ap.add_argument("--f", type=float, default=0.6)
    ap.add_argument("--dT", type=float, default=1.0, help="T(x1) - T(x0) [K]")
    ap.add_argument("--drho", type=float, default=-0.2 * PAR["rho_vs"], help="rho_v(x1) - rho_v(x0) [kg m^-3]")
    ap.add_argument("--k-a", type=float, default=PAR["k_a"])
    ap.add_argument("--k-g", type=float, default=PAR["k_g"])
    ap.add_argument("--D", type=float, default=PAR["D_v"])
    a = ap.parse_args(argv)
    run = a.run_folder
    mesh = Mesh(run_opts(run))
    Ly = mesh.L[1]
    col = a.flux_col or ("int_F1_T_x" if a.quantity == "heat" else "int_F1_rho_v_x")
    ev = Evo(run)
    c = ev.named(col)
    flux, prev = ev.data[-1, c], ev.data[-2, c]
    steady = abs(flux - prev) <= a.steady_tol * abs(flux)
    if a.quantity == "heat":
        measured = flux / (a.dT * Ly)
        sharp = a.f * a.k_a + (1 - a.f) * a.k_g
        q = "T"
    else:
        measured = flux / (a.D * a.drho * Ly)
        sharp = a.f
        q = "rho_v"
    err = measured / sharp - 1
    tol = a.tol_a + a.tol_b * a.width / 1e-6
    out = {"run_folder": run, "quantity": a.quantity, "flux_col": col, "flux": flux, "measured": measured,
           "sharp": sharp, "err": err, "tol": tol, "steady": bool(steady), "width_um": a.width * 1e6}
    try:
        v = load_contract(snapshots(run)[-1], mesh)[q]
        lin = v[:1, :] + (v[-1:, :] - v[:1, :]) * (mesh.X - mesh.X[:1, :]) / (mesh.X[-1:, :] - mesh.X[:1, :])
        out["max_dev_from_linear_over_drop"] = float(np.max(np.abs(v - lin)) / abs(v[-1, :].mean() - v[0, :].mean()))
    except Exception as e:                          # noqa: BLE001
        out["contract_error"] = f"{type(e).__name__}: {e}"
    out["pass"] = bool(abs(err) <= tol and steady)
    return emit(out)


if __name__ == "__main__":
    sys.exit(run_check(main))
