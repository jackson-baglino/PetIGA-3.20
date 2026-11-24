#!/usr/bin/env python3
"""DEMO_bridge setup: two fixed circular grains, nearly touching, with an ice bridge partly filling the gap.

Box 90 x 48 um (fr_demo_2D_90x48um_N300x160, h = 0.3 um). Grains: radius 20 um, centres (23.5, 24) and
(66.5, 24) um, gap 3 um; psi = (1 - g1)(1 - g2), g = 0.5 (1 - tanh((r - 20 um)/(2 w_g))), w_g = 0.4 um.
Ice bridge: ice_fraction = psi * B, B = 1 in |x - 45| < 6 um and |y - 24| < 8 um with tanh edges of
eps = 0.8584 um: it fills the neck between the grains over 16 um of height, with flat top and bottom faces
that must round off. Gas: gas_fraction = psi - ice_fraction, rho_v = rho_vs(-20 C) (flat-ice equilibrium).
Isothermal -20 C, alpha_c = 1e-3 (experiment file).
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import PAR, Setup, rho_vs, tanh_step  # noqa: E402


def main(argv=None):
    ap = Setup.parser(__doc__)
    a = ap.parse_args(argv)
    s = Setup("DEMO_bridge", "fr_demo_2D_90x48um_N300x160", a)
    um = 1e-6
    wg, R, yc = 0.4 * um, 20 * um, 24 * um
    psi = np.ones(s.shape3)
    for xc in (23.5 * um, 66.5 * um):
        psi = psi * (1.0 - tanh_step(np.hypot(s.X - xc, s.Y - yc), R, wg))
    B = tanh_step(np.abs(s.X - 45 * um), 6 * um, PAR["eps"]) * tanh_step(np.abs(s.Y - yc), 8 * um, PAR["eps"])
    ice = psi * B
    s.write_psi(psi)
    s.write_state(psi, ice, PAR["T0_C"], rho_vs(PAR["T0_C"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
