#!/usr/bin/env python3
"""K1 series check: steady conduction across grain|pore|grain layers at three edge widths, one 1D run.

    check_K1_series.py --run-folder RUN [--ratio-tol 0.01] [--fine-tol 0.08] [--extrap-tol 0.02]
                       [--floor 0.005] [--steady-tol 1e-6] [--flux-col int_F1_T_x] [--flux-tol none]

Geometry (setup_layers.py k1_series): sections [0,100], [100,200], [200,300] um, each grain 25 | pore 50 |
grain 25 um, pore edges w = 1.0, 0.5, 0.25 um. Dirichlet T = -20.5 C at x = 0 and -19.5 C at x = 300 um.
Physics (steady 1D conduction, Fourier's law; Carslaw & Jaeger, composite wall): the flux q is the same at
every x, so in the uniform interior of each layer dT/dx = q/k. Hence
  pore slope / grain slope = k_g / k_a = 1.7/0.02 = 85                               (gate 1)
and the effective conductivity of a section, in units of k_g (only the ratio k_g/k_a enters):
  k_eff/k_g = g_grain * 100 um / dT_section,   sharp: 1/(f k_g/k_a + 1 - f) = 1/43 (f = 0.5)
dT_section from straight-line fits of T in the grain interiors ([2,15], [90,110], [190,210], [285,298] um),
where T is exactly linear and node values equal T at the Greville points. All from contract T only.
Width convergence (gates 2-4): err(w) = k_eff(w)/k_sharp - 1 for w = 1, 0.5, 0.25 um must
  2. shrink with w: |err(w/2)| <= |err(w)| + floor;
  3. be small at the finest width: |err(0.25)| <= fine_tol;
  4. extrapolate to w -> 0 within extrap_tol of the sharp result (Richardson, with the observed order when it
     lies in [0.5, 3], else first order).
  5. steady: the last two snapshots differ by <= steady_tol * |dT_total| everywhere;
     the grain slopes of the four grain regions agree to 1e-3 (one flux).
Reported: q from the flux column int_F1_<T>_x / L against k_g * g_grain (gated only when --flux-tol given).
Independent quadrature (scratch/calc.py) for k(psi) = psi k_a + (1 - psi) k_g: err = 0.210, 0.095, 0.045,
extrapolated 0.008; a harmonic law gives 0 at every width.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import PAR, Evo, Mesh, check_parser, emit, linfit, load_contract, run_check, run_opts, snapshots  # noqa: E402

UM = 1e-6
GRAIN = [(2, 15), (90, 110), (190, 210), (285, 298)]
PORE = [(40, 60), (140, 160), (240, 260)]
XB = [0.0, 100.0, 200.0, 300.0]
WIDTHS = [1.0, 0.5, 0.25]


def fit(x, T, lo, hi):
    m = (x >= lo * UM) & (x <= hi * UM)
    return linfit(x[m], T[m])


def main(argv=None):
    ap = check_parser(__doc__)
    ap.add_argument("--ratio-tol", type=float, default=0.01)
    ap.add_argument("--fine-tol", type=float, default=0.08)
    ap.add_argument("--extrap-tol", type=float, default=0.02)
    ap.add_argument("--floor", type=float, default=0.005)
    ap.add_argument("--steady-tol", type=float, default=1e-6)
    ap.add_argument("--flux-col", default="int_F1_T_x")
    ap.add_argument("--flux-tol", type=float, default=None)
    ap.add_argument("--k-a", type=float, default=PAR["k_a"])
    ap.add_argument("--k-g", type=float, default=PAR["k_g"])
    a = ap.parse_args(argv)
    run = a.run_folder
    mesh = Mesh(run_opts(run))
    snaps = snapshots(run)
    x = mesh.X
    T = load_contract(snaps[-1], mesh)["T"]
    Tp = load_contract(snaps[-2], mesh)["T"]
    dT_tot = T[-1] - T[0]
    steady = float(np.max(np.abs(T - Tp))) <= a.steady_tol * abs(dT_tot)
    gfits = [fit(x, T, *r) for r in GRAIN]
    gs = np.array([m for m, _ in gfits])
    g_grain = float(gs.mean())
    one_flux = float(np.max(np.abs(gs / g_grain - 1)))
    pslopes = np.array([fit(x, T, *r)[0] for r in PORE])
    ratio = pslopes / g_grain
    contrast = a.k_g / a.k_a
    ratio_err = ratio / contrast - 1
    Tb = [m * xb * UM + b for (m, b), xb in zip(gfits, XB)]
    dTs = np.diff(Tb)
    keff_over_kg = g_grain * 100 * UM / dTs
    sharp = 1.0 / (0.5 * contrast + 0.5)
    err = keff_over_kg / sharp - 1
    e1, e2, e4 = err
    shrink = abs(e2) <= abs(e1) + a.floor and abs(e4) <= abs(e2) + a.floor
    p = np.nan
    if (e2 - e4) != 0 and (e1 - e2) / (e2 - e4) > 0:
        p = float(np.log2((e1 - e2) / (e2 - e4)))
    pe = p if np.isfinite(p) and 0.5 <= p <= 3 else 1.0
    extrap = e4 + (e4 - e2) / (2 ** pe - 1)
    out = {"run_folder": run, "grain_slopes_K_per_m": gs, "pore_slopes_K_per_m": pslopes,
           "pore_over_grain_slope": ratio, "expected_ratio_kg_over_ka": contrast, "ratio_err": ratio_err,
           "ratio_tol": a.ratio_tol, "one_flux_dev": one_flux, "T_at_section_bounds": Tb,
           "widths_um": WIDTHS, "keff_over_kg": keff_over_kg, "keff_W_per_mK": keff_over_kg * a.k_g,
           "sharp_over_kg": sharp, "err_vs_sharp": err, "observed_order": p, "extrapolated_err": extrap,
           "fine_tol": a.fine_tol, "extrap_tol": a.extrap_tol, "floor": a.floor, "shrinks": shrink,
           "steady": steady, "max_change_last_snapshots_K": float(np.max(np.abs(T - Tp)))}
    flux_ok = True
    try:
        ev = Evo(run)
        q_flux = ev.data[-1, ev.named(a.flux_col)] / mesh.L[0]
        out["q_flux_col_W_per_m2"] = q_flux
        out["q_flux_over_kg_ggrain"] = q_flux / (a.k_g * g_grain)
        if a.flux_tol is not None:
            flux_ok = abs(out["q_flux_over_kg_ggrain"] - 1) <= a.flux_tol
    except Exception as e:                          # noqa: BLE001
        out["flux_error"] = f"{type(e).__name__}: {e}"
        flux_ok = a.flux_tol is None
    out["pass"] = bool(np.all(np.abs(ratio_err) <= a.ratio_tol) and one_flux <= 1e-3 and shrink
                       and abs(e4) <= a.fine_tol and abs(extrap) <= a.extrap_tol and steady and flux_ok)
    return emit(out)


if __name__ == "__main__":
    sys.exit(run_check(main))
