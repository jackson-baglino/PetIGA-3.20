#!/usr/bin/env python3
"""W1 setup: closed 20 x 20 um box, one grain disk, an ice cap on the grain, gas at 20 % of saturation.

Grain: disk centre (10, 10) um, radius 5 um, psi = 0.5 (1 + tanh((r - 5 um)/(2 w_g))), w_g = 0.5 um.
Ice:   ice_fraction = psi * 0.5 (1 - tanh((r_i - 3 um)/(2 eps))), r_i from (5.5, 10) um, eps = 0.8584 um:
       a lens on the grain's left side with two ice-grain-gas contact lines.
Gas:   gas_fraction = psi - ice_fraction, rho_v = 0.2 rho_vs(-20 C) = 1.6974e-4 kg m^-3. T = -20 C.
Expected (scratch/calc.py): gas area 302 um^2, ice area 18.1 um^2; reaching saturation moves
0.8 rho_vs * 302 um^2 = 2.05e-13 kg per m of depth from ice to vapor (1.2e-5 of the ice).
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import PAR, Setup, rho_vs, tanh_step  # noqa: E402


def main(argv=None):
    ap = Setup.parser(__doc__)
    ap.add_argument("--rho-v-frac", type=float, default=0.2, help="initial rho_v / rho_vs")
    ap.add_argument("--no-grain", action="store_true", help="psi = 1 everywhere (the energy test E1)")
    ap.add_argument("--id", default="W1", help="test id: the data folder (added 2026-11-23 by the main session)")
    a = ap.parse_args(argv)
    s = Setup(a.id, "fr_W1_box20um_N80", a)
    um = 1e-6
    rg = np.hypot(s.X - 10 * um, s.Y - 10 * um)
    psi = np.ones_like(rg) if a.no_grain else 1.0 - tanh_step(rg, 5 * um, 0.5 * um)
    ri = np.hypot(s.X - 5.5 * um, s.Y - 10 * um)
    ice = psi * tanh_step(ri, 3 * um, PAR["eps"])
    s.write_psi(psi)
    s.write_state(psi, ice, PAR["T0_C"], a.rho_v_frac * rho_vs(PAR["T0_C"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
