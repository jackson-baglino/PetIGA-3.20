#!/usr/bin/env python3
"""Run-3 vapor-through-grain check: run 2's check_D1_series.py on the run-3 setup (setup_layers3.py).

    check_D_series.py --run-folder RUN [--tol 1e-3] [--steady-tol 1e-3]

It reads only the output contract (rho_v), so it is the same check for any model. The tolerance is tighter than
run 2's 1 %: the user ruled on 2026-12-01 that grains admit no vapor leak, and a leak like run 3's eps_g = 1.7e-3
gives about 2.5e-3 here (resistance of a 40 um grain at 1.7e-3 of the gas diffusivity against 60 um of pore), which
a 1 % gate would pass. A numerical grain conductance of 1e-6 gives about 1.5e-6.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "full_run", "tests"))
import check_D1_series  # noqa: E402

if __name__ == "__main__":
    sys.exit(check_D1_series.run_check(check_D1_series.main))
