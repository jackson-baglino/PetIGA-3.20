#!/usr/bin/env python3
"""Run 2's Gibbs-Thomson check (studies/full_run/tests/check_GT1.py) with run 3's saturation law.

The check measures u = <rho_v>/rho_vs(<T>) - 1 over pure-gas nodes and compares it with d0/R_half; run 3's
model uses rho_vs = m_w P_vs/(k_B T) (common3.rho_vs), so the check uses it too. Arguments as check_GT1.py;
pass --d0 explicitly (d0 = gamma_iv m_w/(rho_i k_B T), the brief's capillary length, at -20 C).
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "full_run", "tests"))
import common3  # noqa: E402
import check_GT1  # noqa: E402

check_GT1.rho_vs = common3.rho_vs
# the reported u(t) from gen_evo.dat divides by PAR["rho_vs"], run 2's constant (the old law at -20 C, 4 % low
# against run 3's); give it run 3's value so the report matches the gated measurement
T_run = -20.0
if "--run-folder" in sys.argv:
    T_run = float(common3.C.run_opts(sys.argv[sys.argv.index("--run-folder") + 1]).get("-temp", T_run))
check_GT1.PAR = dict(check_GT1.PAR, rho_vs=float(common3.rho_vs(T_run)))   # at the run's temperature

if __name__ == "__main__":
    sys.exit(check_GT1.run_check(check_GT1.main))
