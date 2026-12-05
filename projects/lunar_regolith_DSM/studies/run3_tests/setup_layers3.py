#!/usr/bin/env python3
"""Setup of the run-3 vapor-through-grain test (D series): 1D, pore [0, 30] | grain [30, 70] | pore [70, 100] um.

    setup_layers3.py --project P --model candidate --id RP_D_series

The grain is a sharp pore_mask (0 for 30 < x < 70 um, 1 elsewhere, at the nodes). No ice; T = -20 C; rho_v starts
on the free-gas steady profile, linear from 1.005 rho_vs at x = 0 to 0.995 rho_vs at x = 100 um
(near equilibrium, user 2026-12-01; was 1.1 and 0.9, which put the model's supersaturation clip in its active range), rho_vs the model's
ideal-gas law at -20 C (common3.rho_vs); the run holds those two values at the ends (-gen_dirichlet in tests).
Run 2's check (check_D1_series.py, through check_D_series.py) measures the vapor slope left in the pores: free gas
gives 1, an impermeable grain 0. 2026-12-01: added for the user's decision that grains admit no vapor leak.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common3 import Setup3, rho_vs  # noqa: E402

GEOM = "fr_D1_series_1D_L100um_N2000"


def main(argv=None):
    ap = Setup3.parser(__doc__)
    ap.add_argument("--id", required=True)
    ap.add_argument("--grain", type=float, nargs=2, default=(30.0, 70.0), metavar=("X0_UM", "X1_UM"),
                    help="the grain's extent in um (2026-12-04: a 5 um grain, 47.5-52.5, after the critic noted "
                         "that the 40 um grain dilutes the model's documented leak)")
    a = ap.parse_args(argv)
    s = Setup3(a.id, GEOM, a)
    um = 1e-6
    x = s.X
    mask = ((x < a.grain[0] * um) | (x > a.grain[1] * um)).astype(float)
    rvs = float(rho_vs(-20.0))
    rho = 1.005 * rvs + (0.995 - 1.005) * rvs * (x - x.min()) / (x.max() - x.min())
    s.write_mask(mask)
    par = {"temp0": -20.0, "h_m": 5e-8, "W": 1.5e-7, "alpha_c": 1e-3, "theta": np.pi / 2}
    s.write_state(mask, np.zeros(s.shape3), -20.0, rho, par=par)
    print(f"Dirichlet values for the test flags: rho_v(x=0) = {1.005 * rvs:.9e}, rho_v(x=L) = {0.995 * rvs:.9e}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
