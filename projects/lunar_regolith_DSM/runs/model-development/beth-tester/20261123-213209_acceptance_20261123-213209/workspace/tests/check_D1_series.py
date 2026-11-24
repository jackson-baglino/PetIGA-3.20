#!/usr/bin/env python3
"""D1 series check: no vapor flux across an impermeable grain layer.

    check_D1_series.py --run-folder RUN [--tol 0.01] [--steady-tol 1e-3] [--flux-col int_F1_rho_v_x]

Geometry (setup_layers.py d1_series): 1D, pore [0,30] | grain [30,70] | pore [70,100] um; Dirichlet
rho_v = 1.1 rho_vs at x = 0 and 0.9 rho_vs at x = 100 um; isothermal -20 C, no ice. The run starts from the
free-gas steady profile (linear, flux J_free = D (rho0 - rho1)/L).
Physics: an impermeable grain carries no vapor flux (brief, section 4); with no ice there is no source, so at
steady state the flux is zero everywhere and rho_v is flat in each pore. Measured from contract rho_v (last
snapshot): the slope of rho_v in the pore interiors [3,20] and [70+10, 97] um, as a fraction of the free-gas
slope (rho1 - rho0)/L. Free gas gives 1; an exactly impermeable grain gives 0.
PASS when leak = max |pore slope| / |free slope| <= tol, and the last two snapshots differ by <= steady_tol
* |rho1 - rho0|. Reported: the flux column int F1 dx / (D (rho1 - rho0)) (the same leak, from the solver).
Independent quadrature (scratch/calc.py): D ~ psi gives leak 1.3e-7 at w = 1 um; a floor D (psi + 1e-3)
gives 3.8e-3.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import PAR, Evo, Mesh, check_parser, emit, linfit, load_contract, run_check, run_opts, snapshots  # noqa: E402

UM = 1e-6


def main(argv=None):
    ap = check_parser(__doc__)
    ap.add_argument("--tol", type=float, default=0.01)
    ap.add_argument("--steady-tol", type=float, default=1e-3)
    ap.add_argument("--flux-col", default="int_F1_rho_v_x")
    ap.add_argument("--D", type=float, default=PAR["D_v"])
    a = ap.parse_args(argv)
    run = a.run_folder
    mesh = Mesh(run_opts(run))
    x, L = mesh.X, mesh.L[0]
    snaps = snapshots(run)
    r = load_contract(snaps[-1], mesh)["rho_v"]
    rp = load_contract(snaps[-2], mesh)["rho_v"]
    drho = r[-1] - r[0]
    free = drho / L
    sl = []
    for lo, hi in ((3, 20), (80, 97)):
        m = (x >= lo * UM) & (x <= hi * UM)
        sl.append(linfit(x[m], r[m])[0])
    leak = max(abs(s) for s in sl) / abs(free)
    change = float(np.max(np.abs(r - rp))) / abs(drho)
    out = {"run_folder": run, "rho0": r[0], "rho1": r[-1], "free_slope": free, "pore_slopes": sl, "leak": leak,
           "tol": a.tol, "last_change_over_drho": change, "steady_tol": a.steady_tol,
           "rho_left_pore_mean": float(np.mean(r[x < 25 * UM])), "rho_right_pore_mean": float(np.mean(r[x > 75 * UM]))}
    try:
        ev = Evo(run)
        out["leak_from_flux_col"] = ev.data[-1, ev.named(a.flux_col)] / (a.D * drho)
    except Exception as e:                          # noqa: BLE001
        out["flux_error"] = f"{type(e).__name__}: {e}"
    out["pass"] = bool(leak <= a.tol and change <= a.steady_tol)
    return emit(out)


if __name__ == "__main__":
    sys.exit(run_check(main))
