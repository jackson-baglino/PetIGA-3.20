#!/usr/bin/env python3
"""F1 check: speed of a flat ice front growing into supersaturated vapor held at rho_inf at distance l.

    check_F1.py --run-folder RUN [--rho-inf 8.5717213e-4] [--tol 0.05] [--slope-tol 0.3] [--t-skip 1.2e4]
                [--windows 6]

Sharp-interface problem (1D, flat, isothermal at -20 C, vapor diffusion in gas, Hertz-Knudsen at the front):
  kinetics   rho_int - rho_vs = rho_i beta' v      (beta' = 1/(alpha_c sqrt(kT/2 pi m)) = 7.3333 s/m;
             equivalently u_int = beta0 v with beta0 = rho_i beta'/rho_vs = 7.9408e6 s/m, K&P 2009 Eq. 1-3)
  diffusion  D (rho_inf - rho_int)/l = (rho_i - rho_int) v ~ rho_i v   (quasi-steady linear profile)
  =>         v = (rho_inf - rho_vs) / (rho_i (beta' + l/D))            [m/s]
Valid when the vapor profile is quasi-steady (v l / D ~ 4e-9 here, profile time l^2/D ~ 1e-3 s << run) and
the front is flat and isothermal (latent heat raises the ice by ~2e-5 K: 2e-4 of the driving force).
Measured from contract quantities only: front position s(t) = int ice_fraction dx (gen_evo.dat), l = L - s.
After t_skip (2 tau: the phase-field profile settles), the run is cut into equal time windows; in each,
v = ds/dt and l is taken at the window midpoint.
PASS when
  1. every window has |v / v_pred(l) - 1| <= tol;
  2. the slope of R(l) = (rho_inf - rho_vs)/(rho_i v) against l, which is 1/D, gives |slope D - 1| <= slope_tol
     (diffusion resistance measured separately from the kinetic one; intercept/beta' is reported);
  3. the ice grew;
  4. (when --kin-tol is given) the kinetic resistance, measured in each window as R - l/D with the physical D,
     is within kin-tol of beta' in every window: |(R - l/D)/beta' - 1| <= kin-tol. This isolates the interface
     kinetics from the diffusion resistance that dilutes them in the speed (added 2026-11-24, after the first
     full run's model had half the kinetic resistance; run at two interface widths, F1 and F1_half, it fails a
     model whose phase-field parameters do not follow its equations as the width changes).
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import PAR, Evo, check_parser, emit, linfit, rho_vs, run_check, run_opts  # noqa: E402


def main(argv=None):
    ap = check_parser(__doc__)
    ap.add_argument("--rho-inf", type=float, default=1.01 * PAR["rho_vs"])
    ap.add_argument("--T", type=float, default=PAR["T0_C"])
    ap.add_argument("--tol", type=float, default=0.05)
    ap.add_argument("--slope-tol", type=float, default=0.3)
    ap.add_argument("--t-skip", type=float, default=1.2e4)
    ap.add_argument("--windows", type=int, default=6)
    ap.add_argument("--beta", type=float, default=PAR["beta"])
    ap.add_argument("--D", type=float, default=PAR["D_v"])
    ap.add_argument("--rho-i", type=float, default=PAR["rho_i"])
    ap.add_argument("--kin-tol", type=float, default=None, help="gate on the kinetic resistance (see 4.)")
    a = ap.parse_args(argv)
    run = a.run_folder
    L = float(run_opts(run)["-Lx"])
    ev = Evo(run)
    t = ev.data[:, ev.time_col()]
    s = ev.data[:, ev.ice_col()]
    drho = a.rho_inf - float(rho_vs(a.T))
    keep = t >= a.t_skip
    if keep.sum() < a.windows + 1:
        return emit({"pass": False, "error": f"only {keep.sum()} rows after t_skip={a.t_skip}", "t_end": t[-1]})
    tb = np.linspace(t[keep][0], t[-1], a.windows + 1)
    sb = np.interp(tb, t, s)
    v = np.diff(sb) / np.diff(tb)
    l_mid = L - 0.5 * (sb[1:] + sb[:-1])
    v_pred = drho / (a.rho_i * (a.beta + l_mid / a.D))
    ratio = v / v_pred
    R = drho / (a.rho_i * v)
    slope, icpt = linfit(l_mid, R)
    kin = (R - l_mid / a.D) / a.beta
    kin_ok = a.kin_tol is None or bool(np.all(np.abs(kin - 1) <= a.kin_tol))
    ok = bool(np.all(np.abs(ratio - 1) <= a.tol) and abs(slope * a.D - 1) <= a.slope_tol and s[-1] > s[0]
              and kin_ok)
    return emit({"run_folder": run, "L": L, "drho": drho, "s_start": s[0], "s_end": s[-1], "t_end": t[-1],
                 "window_t": tb, "l_mid_um": l_mid * 1e6, "v_measured": v, "v_predicted": v_pred,
                 "v_ratio": ratio, "max_abs_ratio_err": float(np.max(np.abs(ratio - 1))), "tol": a.tol,
                 "slope_times_D": slope * a.D, "slope_tol": a.slope_tol, "intercept_over_beta": icpt / a.beta,
                 "kinetic_over_beta": kin, "max_abs_kinetic_err": float(np.max(np.abs(kin - 1))),
                 "kin_tol": a.kin_tol, "pass": ok})


if __name__ == "__main__":
    sys.exit(run_check(main))
