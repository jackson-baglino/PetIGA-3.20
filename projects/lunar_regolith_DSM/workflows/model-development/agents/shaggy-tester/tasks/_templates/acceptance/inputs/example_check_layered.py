#!/usr/bin/env python3
"""Effective conductivity of a layered heat_psi run against the series and parallel results.

    check_layered.py --run-folder <run> --case series|parallel [--k-pore 0.02 --k-grain 2.0 --f 0.5]
                     [--ref-tol 1e-3] [--max-sharp-error E] [--expect-fail]

k_eff from the computed flux: at steady state with insulated side faces, integral of F1_x over the domain
= k_eff * dT * A (A = cross-section: 1 in 1D, Ly in 2D), so k_eff = int_F1_T_x / (dT A), from the last row
of gen_evo.dat; dT from the Dirichlet lines of outp.txt. Steady state: the last two rows of int_F1_T_x must
agree to 1e-9 (relative).
References:
  sharp     series 1/(f/k_p + (1-f)/k_g), parallel f k_p + (1-f) k_g (f: pore fraction);
  diffuse   the same averages of k(psi) = psi k_p + (1-psi) k_g over the psi field the solver used (the
            B-spline field of aux.dat on igasol.dat, evaluated with igakit on 400001 points), with the k_p, k_g
            the run used (gen_info.txt): what an exact solve of this model would give. The solver must match
            it to --ref-tol. k_diffuse_nominal uses the nominal --k-pore/--k-grain instead.
The sharp error is reported; it measures the interface-width error of the model itself and is checked
against --max-sharp-error when given. --expect-fail (the no-psi control) passes only when the run misses
the sharp and the nominal diffuse result by more than 10 %.
Prints one JSON object with "pass"; exits 0 on pass.
"""
import argparse
import glob
import json
import os
import re
import sys

import numpy as np


def opts_of(run):
    out = {}
    for p in sorted(glob.glob(os.path.join(run, "*.opts"))):
        for line in open(p):
            line = line.split("#", 1)[0].split()
            if len(line) >= 2 and line[0].startswith("-"):
                out[line[0]] = line[1]
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-folder", required=True)
    ap.add_argument("--case", choices=["series", "parallel"], required=True)
    ap.add_argument("--k-pore", type=float, default=0.02)
    ap.add_argument("--k-grain", type=float, default=2.0)
    ap.add_argument("--f", type=float, default=0.5, help="pore fraction of the sharp composite")
    ap.add_argument("--ref-tol", type=float, default=1e-3)
    ap.add_argument("--max-sharp-error", type=float)
    ap.add_argument("--expect-fail", action="store_true")
    a = ap.parse_args(argv)
    run = a.run_folder
    text = open(os.path.join(run, "outp.txt"), errors="replace").read()
    bc = {side: float(v) for v, side in re.findall(r"Dirichlet T = (\S+) on (x[01])", text)}
    dT = bc["x1"] - bc["x0"]
    head = open(os.path.join(run, "gen_evo.dat")).readline().split()[1:]
    evo = np.loadtxt(os.path.join(run, "gen_evo.dat"), ndmin=2)
    col = head.index("int_F1_T_x")
    flux, prev = evo[-1, col], evo[-2, col]
    steady = abs(flux - prev) <= 1e-9 * abs(flux)
    o = opts_of(run)
    dim = int(o["-dim"])
    area = 1.0 if dim == 1 else float(o["-Ly"])
    k_eff = flux / (dT * area)

    # psi field the solver used.
    from igakit.io import PetIGA
    io = PetIGA()
    nrb = io.read(os.path.join(run, "igasol.dat"))
    psi_c = io.read_vec(os.path.join(run, "aux.dat"), nrb)
    n = 400001
    if dim == 1:
        u = np.linspace(nrb.knots[0][0], nrb.knots[0][-1], n)
        C, F = nrb(u, fields=psi_c)
        s, psi = C[:, 0], np.ravel(F)
        Ls = float(o["-Lx"])
    else:
        u = np.array([0.5 * (nrb.knots[0][0] + nrb.knots[0][-1])])
        v = np.linspace(nrb.knots[1][0], nrb.knots[1][-1], n)
        C, F = nrb(u, v, fields=psi_c)
        s, psi = C[0, :, 1], np.ravel(F[0])
        Ls = float(o["-Ly"])
    kp, kg = a.k_pore, a.k_grain
    gen = {}
    for line in open(os.path.join(run, "gen_info.txt")):
        m = re.match(r"param (\S+) (\S+)", line)
        if m:
            gen[m.group(1)] = float(m.group(2))
    kp_run, kg_run = gen["k_pore"], gen["k_grain"]          # what the run used (the control overrides k_grain)
    k_run = psi * kp_run + (1 - psi) * kg_run
    k_nom = psi * kp + (1 - psi) * kg                       # the psi-weighted law with the nominal values
    if a.case == "series":
        sharp = 1.0 / (a.f / kp + (1 - a.f) / kg)
        diffuse = Ls / np.trapezoid(1.0 / k_run, s)
        nominal = Ls / np.trapezoid(1.0 / k_nom, s)
    else:
        sharp = a.f * kp + (1 - a.f) * kg
        diffuse = np.trapezoid(k_run, s) / Ls
        nominal = np.trapezoid(k_nom, s) / Ls
    err_sharp = (k_eff - sharp) / sharp
    err_diffuse = (k_eff - diffuse) / diffuse
    out = {"run_folder": run, "case": a.case, "k_pore_run": kp_run, "k_grain_run": kg_run, "dT": dT,
           "k_eff": k_eff, "k_sharp": sharp, "k_diffuse": diffuse, "err_vs_sharp": err_sharp,
           "err_vs_diffuse": err_diffuse, "steady": bool(steady), "t_final": float(evo[-1, 1]),
           "psi_mean": float(np.trapezoid(psi, s) / Ls)}
    out["k_diffuse_nominal"] = nominal
    out["err_vs_diffuse_nominal"] = (k_eff - nominal) / nominal
    if a.expect_fail:
        out["expect_fail"] = True
        out["pass"] = bool(steady and abs(err_sharp) > 0.1 and abs(out["err_vs_diffuse_nominal"]) > 0.1)
    else:
        ok = steady and abs(err_diffuse) <= a.ref_tol
        if a.max_sharp_error is not None:
            ok = ok and abs(err_sharp) <= a.max_sharp_error
        out.update(ref_tol=a.ref_tol, max_sharp_error=a.max_sharp_error, **{"pass": bool(ok)})
    print(json.dumps(out))
    return 0 if out["pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
