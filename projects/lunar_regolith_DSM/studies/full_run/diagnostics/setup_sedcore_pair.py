#!/usr/bin/env python3
"""Initial state of the sediment-core sintering pair for the full run's model (user's request, 2026-11-24).

    venv_lunar/bin/python studies/full_run/diagnostics/setup_sedcore_pair.py --project <build checkout>

The geometry of the three-phase diagnostic case sed_core_pair (commit cdc2dabe): two ice grains of radius
18.75 um centred on the mid-line of a 100 x 62.5 um box, tangent at x = 50 um, each with a centred sediment core of
radius 9.375 um. Here the cores are the fixed grain field psi = (1 - s1)(1 - s2), s = tanh profile of width
w_g = 0.4 um (as the demonstration). Ice: the union of the two ice disks with the eps profile, B = min(1, b1 + b2)
(as sed_core_pair), and ice_fraction = psi * B, so there is no gas inside the ice or at an ice-sediment contact at
t = 0. Gas: psi - ice_fraction; T = -20 C; rho_v = rho_vs(-20 C). Writes psi.dat and state.dat under
<checkout>/studies/full_run/data/SEDCORE_pair/ through the locked tests' own writer.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tests"))
from common import PAR, Setup, rho_vs, tanh_step  # noqa: E402


def main(argv=None):
    a = Setup.parser(__doc__).parse_args(argv)
    s = Setup("SEDCORE_pair", "fr_sedcore_pair_2D_100x62.5um_N334x208", a)
    um = 1e-6
    R, Rs, wg, cy = 18.75 * um, 9.375 * um, 0.4 * um, 31.25 * um
    centres = (50 * um - R, 50 * um + R)
    psi = np.ones(s.shape3)
    ice_union = np.zeros(s.shape3)
    for xc in centres:
        r = np.hypot(s.X - xc, s.Y - cy)
        psi = psi * (1.0 - tanh_step(r, Rs, wg))
        ice_union = ice_union + tanh_step(r, R, PAR["eps"])
    ice = psi * np.minimum(1.0, ice_union)
    s.write_psi(psi)
    s.write_state(psi, ice, PAR["T0_C"], rho_vs(PAR["T0_C"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
