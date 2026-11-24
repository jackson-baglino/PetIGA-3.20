#!/usr/bin/env python3
"""F1 setup: 1D, L = 140 um, ice slab [0, 20 um] against the x0 wall, gas beyond, psi = 1.

ice_fraction = 0.5 (1 - tanh((x - s0)/(2 eps))), s0 = 20 um, eps = 0.8584 um; T = -20 C.
rho_v: the quasi-steady profile of the sharp problem, rho_int at the front rising linearly to
rho_inf = 1.01 rho_vs = 8.57172e-4 kg m^-3 at x = L (held there by -gen_dirichlet), rho_int in the ice:
  rho_int = rho_vs + (rho_inf - rho_vs) beta' / (beta' + l0/D),  l0 = L - s0 = 120 um.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import PAR, Setup, rho_vs, tanh_step  # noqa: E402


def main(argv=None):
    ap = Setup.parser(__doc__)
    ap.add_argument("--s0", type=float, default=20e-6)
    ap.add_argument("--sigma", type=float, default=0.01, help="rho_inf/rho_vs - 1")
    ap.add_argument("--test-id", default="F1", help="names the data folder (F1, F1_half)")
    ap.add_argument("--geometry", default="fr_F1_1D_L140um_N700")
    ap.add_argument("--eps", type=float, default=PAR["eps"], help="interface parameter of the initial profile")
    a = ap.parse_args(argv)
    s = Setup(a.test_id, a.geometry, a)
    x = s.X
    L = float(x.max())
    rvs = float(rho_vs(PAR["T0_C"]))
    rinf = (1.0 + a.sigma) * rvs
    l0 = L - a.s0
    rint = rvs + (rinf - rvs) * PAR["beta"] / (PAR["beta"] + l0 / PAR["D_v"])
    rho = rint + (rinf - rint) * np.clip((x - a.s0) / l0, 0.0, 1.0)
    ice = tanh_step(x, a.s0, a.eps)
    psi = np.ones(s.shape3)
    s.write_psi(psi)
    s.write_state(psi, ice, PAR["T0_C"], rho)
    return 0


if __name__ == "__main__":
    sys.exit(main())
