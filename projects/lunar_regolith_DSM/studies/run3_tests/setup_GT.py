#!/usr/bin/env python3
"""Setup of run-3 Gibbs-Thomson tests: one ice disk of radius R in the centre of a closed square box, no grain.

    setup_GT.py --project P --model run3 --id R3GT_R5 --geometry r3_GT_box22um_N147 --radius 5e-6

pore_mask = 1 (psi_s = 1 is then its exact solution); ice_fraction = phi_0, the model's flat profile around the
circle r = R with width W = h (common3.interface_profile); T = --temp (default -20 C); rho_v = rho_vs(T), the model's
ideal-gas law, everywhere (flat-ice saturation, u = 0, near the expected equilibrium u = d0/R ~ 2e-4).
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common3 import C, R_GMIN, Setup3, interface_profile, rho_vs  # noqa: E402


def main(argv=None):
    ap = Setup3.parser(__doc__)
    ap.add_argument("--id", required=True)
    ap.add_argument("--geometry", required=True)
    ap.add_argument("--radius", type=float, required=True)
    ap.add_argument("--temp", type=float, default=-20.0, help="run temperature [C] (2026-11-29: -60 C test)")
    ap.add_argument("--W", type=float, default=None, help="interface width [m]; default the mesh spacing h (2026-12-06: "
                    "0.15 um on h = 0.1 um meets the 5-10 element rule; W = h gives 4.2 elements)")
    a = ap.parse_args(argv)
    s = Setup3(a.id, a.geometry, a)
    opts = C.read_opts_files(s.opts_paths)
    h = float(opts["-Lx"]) / int(opts["-Nx"])
    xc, yc = 0.5 * (s.X.min() + s.X.max()), 0.5 * (s.Y.min() + s.Y.max())
    W = a.W if a.W is not None else h
    ice = interface_profile(np.hypot(s.X - xc, s.Y - yc), a.radius, W)
    mask = np.ones(s.shape3)
    s.write_mask(mask)
    par = {"temp0": a.temp, "h_m": h, "W": W, "xi_g": W, "ell_s": (h * R_GMIN) ** 0.5, "alpha_c": 1e-3,
           "theta": np.pi / 2}
    s.write_state(mask, ice, a.temp, float(rho_vs(a.temp)), par=par)
    return 0


if __name__ == "__main__":
    sys.exit(main())
