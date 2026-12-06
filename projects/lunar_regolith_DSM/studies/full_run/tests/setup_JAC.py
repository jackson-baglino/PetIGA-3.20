#!/usr/bin/env python3
"""JAC setup (main session, 2026-11-23): a grain field for the Jacobian self-test, so that every term in psi
and grad psi is differentiated. Two grain disks of radius 20 um with tanh edges (width 1 um) on the sintering
mesh; psi = 1 elsewhere. The self-test draws its own random state; only psi comes from here.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import Setup, tanh_step  # noqa: E402


def main(argv=None):
    ap = Setup.parser(__doc__)
    a = ap.parse_args(argv)
    s = Setup("JAC", "fr_JAC_sinterpair", a)
    um = 1e-6
    psi = np.ones_like(s.X)
    for cx in (30 * um, 90 * um):
        r = np.hypot(s.X - cx, s.Y - 45 * um)
        psi = psi * (1.0 - tanh_step(r, 20 * um, 1 * um))
    s.write_psi(psi)
    return 0


if __name__ == "__main__":
    sys.exit(main())
