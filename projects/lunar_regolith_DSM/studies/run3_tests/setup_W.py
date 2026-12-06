#!/usr/bin/env python3
"""Setup of run-3 tests W (water) and E (energy): a closed 20 x 20 um box, gas at 90 % of saturation by default (the repair tests pass 99 %), -20 C.

W: one grain disk, centre (10, 10) um, radius 5 um, given as a sharp pore_mask (0 inside, 1 outside, at the
   nodes); an ice lens on its left side, ice_fraction = pore_mask * phi_0 with phi_0 the model's flat profile
   (common3.interface_profile) around a circle of radius 3 um centred at (5.5, 10) um, width W = h: two
   ice-grain-gas contact lines, as in run 2's W1.
E (--no-grain): the same ice and gas with pore_mask = 1 everywhere.
rho_v = 0.9 rho_vs(-20 C) (near equilibrium: user, 2026-11-29; was 0.2), rho_vs the model's ideal-gas law (common3.rho_vs); T = -20 C everywhere.
Writes studies/full_run/data/<id>/pore_mask.dat and state.dat in the build checkout.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common3 import C, R_GMIN, Setup3, interface_profile, rho_vs, write_consistent_psi_s  # noqa: E402



def main(argv=None):
    ap = Setup3.parser(__doc__)
    ap.add_argument("--rho-v-frac", type=float, default=0.9)
    ap.add_argument("--no-grain", action="store_true")
    ap.add_argument("--id", default="R3W")
    ap.add_argument("--geometry", default="r3_box20um_N134")
    ap.add_argument("--W", type=float, default=None, help="interface width [m]; default the mesh spacing h (2026-12-06: "
                    "0.15 um on h = 0.1 um meets the 5-10 element rule; W = h gives 4.2 elements)")
    a = ap.parse_args(argv)
    s = Setup3(a.id, a.geometry, a)
    opts = C.read_opts_files(s.opts_paths)
    N = int(opts["-Nx"])
    H = float(opts["-Lx"]) / N
    W = a.W if a.W is not None else H
    um = 1e-6
    rg = np.hypot(s.X - 10 * um, s.Y - 10 * um)
    mask = np.ones_like(rg) if a.no_grain else (rg > 5 * um).astype(float)
    ri = np.hypot(s.X - 5.5 * um, s.Y - 10 * um)
    ice = mask * interface_profile(ri, 3 * um, W)
    s.write_mask(mask)
    # the model's from_contract uses its resolution lengths (no value in the model file): the test's values
    par = {"temp0": -20.0, "h_m": H, "W": W, "xi_g": W, "ell_s": (H * R_GMIN) ** 0.5, "alpha_c": 1e-3,
           "theta": np.pi / 2}
    path = s.write_state(mask, ice, -20.0, a.rho_v_frac * float(rho_vs(-20.0)), par=par)
    # psi_s at the solution of its own equation (no time derivative), not the sharp mask (common3.consistent_psi_s)
    write_consistent_psi_s(s, path, mask[..., 0], 2.0e-5, N, 2.0e-5, N, par["ell_s"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
