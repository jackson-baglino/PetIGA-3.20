#!/usr/bin/env python3
"""studies/spring_rerun/setup_spring.py: studies/run3_tests/setup_cores.py plus --spring and --rho-v-frac (2026-12-06),
kept apart so the user's lock on studies/run3_tests stays valid. Below, setup_cores.py's description.

Setup of the run-3 spring-configuration test: two touching ice grains with sediment cores, isothermal, closed.

    setup_cores.py --project P --model candidate --id RP_CORES --geometry r3_cores_box21x42um_N210x420

The configuration of the spring 2026 runs of the first model (weekly update 2026-05-20, slide 27: two touching
ice grains with sediment cores, -20 C), where spurious air formed at the ice-sediment interface; here at a third
of their size so that the user's resolution rule (W = 0.15 um on h = 0.1 um, 6.2 elements across the ice band)
fits the run caps: ice grains of radius 6.25 um centered at (10.5, 14.75) and (10.5, 27.25) um (touching), sediment
cores of radius 3 um at the same centers (pore_mask 0 inside, 1 outside, at the nodes), gas at
rho_vs (1 + d0/R_ice). The cores lie entirely inside the ice, so the ice field inside them is set to 1 (the filled
start of the contact tests: every core node takes the value of the ice around it). 2026-12-04.
"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "run3_tests"))
from common3 import C, Setup3, d0_at, interface_profile, rho_vs  # noqa: E402

W_TEST = 1.5e-7
R_ICE, R_CORE = 6.25e-6, 3.0e-6
CENTERS = [(10.5e-6, 14.75e-6), (10.5e-6, 27.25e-6)]


def main(argv=None):
    ap = Setup3.parser(__doc__)
    ap.add_argument("--id", required=True)
    ap.add_argument("--geometry", required=True)
    ap.add_argument("--temp", type=float, default=-20.0)
    ap.add_argument("--alpha-c", type=float, default=1e-3)
    ap.add_argument("--single", action="store_true",
                    help="one ice grain around one core, centered in the box (2026-12-04 critic review: the touching "
                         "pair adds a sintering neck the check does not need)")
    ap.add_argument("--theta-deg", type=float, default=90.0)
    ap.add_argument("--spring", action="store_true",
                    help="the spring 2026 case at its real size (user, 2026-12-06): ice grains of radius 18.75 um around "
                         "sediment cores of radius 9.375 um, touching, centered at (31.25, 43.75) and (31.25, 81.25) um "
                         "in a 62.5 x 125 um box (weekly update 2026-05-20, slide 27; cores as in diag commit cdc2dabe)")
    ap.add_argument("--rho-v-frac", type=float, default=None,
                    help="uniform start rho_v = frac * rho_vs (flat-ice saturation); default rho_vs (1 + d0/R_ice), the "
                         "grains' equilibrium. 1.0 matches walls held at saturation")
    a = ap.parse_args(argv)
    global R_ICE, R_CORE
    if a.spring:
        R_ICE, R_CORE = 18.75e-6, 9.375e-6
    s = Setup3(a.id, a.geometry, a)
    opts = C.read_opts_files(s.opts_paths)
    h = float(opts["-Lx"]) / int(opts["-Nx"])
    centers = CENTERS
    if a.spring:
        centers = [(31.25e-6, 43.75e-6), (31.25e-6, 81.25e-6)]
    if a.single:
        centers = [(0.5 * float(opts["-Lx"]), 0.5 * float(opts["-Ly"]))]
    d_core = np.min([np.hypot(s.X - cx, s.Y - cy) for cx, cy in centers], axis=0)
    mask = (d_core > R_CORE).astype(float)
    ice_all = np.max([interface_profile(np.hypot(s.X - cx, s.Y - cy), R_ICE, W_TEST) for cx, cy in centers], axis=0)
    ice = mask * ice_all
    rho = float(rho_vs(a.temp)) * (1.0 + d0_at(a.temp) / R_ICE)
    if a.rho_v_frac is not None:
        rho = float(rho_vs(a.temp)) * a.rho_v_frac
    s.write_mask(mask)
    par = {"temp0": a.temp, "h_m": h, "W": W_TEST, "alpha_c": a.alpha_c, "theta": math.radians(a.theta_deg)}
    path = s.write_state(mask, ice, a.temp, rho, par=par)
    nx, ny = s.shape3[0], s.shape3[1]
    arr = C.read_nodes(path, (nx, ny), len(s.mod.FIELDS))
    k = list(s.mod.FIELDS).index("phi")
    grain = mask[..., 0] < 0.5
    arr[..., k][grain] = 1.0
    s.ws.write_vec(path, arr[:, :, None, :])
    print(f"cores: {int(grain.sum())} grain nodes, phi set to 1 inside them; rho_v = {rho:.9e}; h = {h:.3g} m")
    return 0


if __name__ == "__main__":
    sys.exit(main())
