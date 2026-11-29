#!/usr/bin/env python3
"""Setup of run-3 tests W (water) and E (energy): a closed 20 x 20 um box, gas at 90 % of saturation, -20 C.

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
from common3 import C, R_GMIN, Setup3, consistent_psi_s, interface_profile, rho_vs  # noqa: E402

H = 2.0e-5 / 134      # m, mesh spacing of r3_box20um_N134 (= W)


def main(argv=None):
    ap = Setup3.parser(__doc__)
    ap.add_argument("--rho-v-frac", type=float, default=0.9)
    ap.add_argument("--no-grain", action="store_true")
    ap.add_argument("--id", default="R3W")
    a = ap.parse_args(argv)
    s = Setup3(a.id, "r3_box20um_N134", a)
    um = 1e-6
    rg = np.hypot(s.X - 10 * um, s.Y - 10 * um)
    mask = np.ones_like(rg) if a.no_grain else (rg > 5 * um).astype(float)
    ri = np.hypot(s.X - 5.5 * um, s.Y - 10 * um)
    ice = mask * interface_profile(ri, 3 * um, H)
    s.write_mask(mask)
    # the model's from_contract uses its resolution lengths (no value in the model file): the test's values
    par = {"temp0": -20.0, "h_m": H, "W": H, "xi_g": H, "ell_s": (H * R_GMIN) ** 0.5, "alpha_c": 1e-3,
           "theta": np.pi / 2}
    path = s.write_state(mask, ice, -20.0, a.rho_v_frac * float(rho_vs(-20.0)), par=par)
    # psi_s at the solution of its own equation (no time derivative), not the sharp mask (common3.consistent_psi_s)
    nx, ny = s.shape3[0], s.shape3[1]
    nf = len(s.mod.FIELDS)
    arr = C.read_nodes(path, (nx, ny), nf)                  # (nx, ny, nf), the layout write_vec wrote
    k = list(s.mod.FIELDS).index("psi_s")
    psi = consistent_psi_s(mask[..., 0], 2.0e-5, 134, 2.0e-5, 134, par["ell_s"])
    arr[..., k] = psi
    s.ws.write_vec(path, arr[:, :, None, :])
    print(f"psi_s replaced by its smoothed solution: range [{psi.min():.4g}, {psi.max():.4g}]")
    return 0


if __name__ == "__main__":
    sys.exit(main())
