#!/usr/bin/env python3
"""K1 and D1 setup: grain and pore layers, no ice (ice_fraction = 0, gas_fraction = psi).

    setup_layers.py --project P --case CASE --id ID [--width W]

CASE
  k1_series    1D, L = 300 um (fr_K1_series_1D_L300um_N6000). Three grain|pore|grain sections of 100 um,
               pore layers [25,75], [125,175], [225,275] um with tanh edge widths 1.0, 0.5, 0.25 um.
               T linear from -20.5 to -19.5 C (the Dirichlet values), rho_v = rho_vs(-20 C).
  strip_heat   2D strip 10 x 100 um (fr_strip_2D_10x100um_N4x4000), pore layer y in [20, 80] um (pore fraction
               0.6), edge width --width. T linear in x from -20.5 to -19.5 C, rho_v = rho_vs(-20 C).
  d1_series    1D, L = 100 um (fr_D1_series_1D_L100um_N2000): pore [0,30], grain [30,70], pore [70,100] um,
               edge width --width. T = -20 C; rho_v linear from 1.1 rho_vs to 0.9 rho_vs (the Dirichlet
               values): the free-gas steady profile, which an impermeable grain must flatten.
  strip_vapor  as strip_heat, isothermal -20 C, rho_v linear in x from 1.1 rho_vs to 0.9 rho_vs.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import PAR, Setup, layer, rho_vs  # noqa: E402

GEOM = {"k1_series": "fr_K1_series_1D_L300um_N6000", "strip_heat": "fr_strip_2D_10x100um_N4x4000",
        "d1_series": "fr_D1_series_1D_L100um_N2000", "strip_vapor": "fr_strip_2D_10x100um_N4x4000"}


def lin(s, v0, v1):
    return v0 + (v1 - v0) * (s - s.min()) / (s.max() - s.min())


def main(argv=None):
    ap = Setup.parser(__doc__)
    ap.add_argument("--case", choices=sorted(GEOM), required=True)
    ap.add_argument("--id", required=True)
    ap.add_argument("--width", type=float, default=1e-6, help="tanh edge width w of psi [m]")
    a = ap.parse_args(argv)
    s = Setup(a.id, GEOM[a.case], a)
    um = 1e-6
    rvs = float(rho_vs(PAR["T0_C"]))
    T, rho = PAR["T0_C"], rvs
    if a.case == "k1_series":
        x = s.X
        psi = (layer(x, 25 * um, 75 * um, 1.0 * um) + layer(x, 125 * um, 175 * um, 0.5 * um)
               + layer(x, 225 * um, 275 * um, 0.25 * um))
        T = lin(x, -20.5, -19.5)
    elif a.case == "d1_series":
        x = s.X
        psi = layer(x, -1e-3, 30 * um, a.width) + layer(x, 70 * um, 1e-3, a.width)
        rho = lin(x, 1.1 * rvs, 0.9 * rvs)
    else:
        psi = layer(s.Y, 20 * um, 80 * um, a.width)
        if a.case == "strip_heat":
            T = lin(s.X, -20.5, -19.5)
        else:
            rho = lin(s.X, 1.1 * rvs, 0.9 * rvs)
    s.write_psi(psi)
    s.write_state(psi, np.zeros(s.shape3), T, rho)
    return 0


if __name__ == "__main__":
    sys.exit(main())
