#!/usr/bin/env python3
"""GT1 setup: one ice disk of radius R in the centre of a closed square box, no grains (psi = 1).

    setup_GT1.py --project P --id GT1_R5 --geometry fr_GT_box22um_N88 --radius 5e-6

ice_fraction = 0.5 (1 - tanh((r - R)/(2 eps))), eps = 0.8584 um; gas_fraction = 1 - ice_fraction;
T = -20 C; rho_v = rho_vs(-20 C) = 8.48685e-4 kg m^-3 everywhere (flat-ice saturation, u = 0).
The gas must then rise to u = d0/R (2.03e-4 at R = 5 um, 1.02e-4 at R = 10 um).
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import PAR, Setup, rho_vs, tanh_step  # noqa: E402


def main(argv=None):
    ap = Setup.parser(__doc__)
    ap.add_argument("--id", required=True)
    ap.add_argument("--geometry", required=True)
    ap.add_argument("--radius", type=float, required=True, help="m")
    a = ap.parse_args(argv)
    s = Setup(a.id, a.geometry, a)
    xc, yc = 0.5 * (s.X.min() + s.X.max()), 0.5 * (s.Y.min() + s.Y.max())
    ice = tanh_step(np.hypot(s.X - xc, s.Y - yc), a.radius, PAR["eps"])
    psi = np.ones(s.shape3)
    s.write_psi(psi)
    s.write_state(psi, ice, PAR["T0_C"], rho_vs(PAR["T0_C"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
