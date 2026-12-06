#!/usr/bin/env python3
"""Interface resolution and phi bounds of a run of run 3's model on the water-test geometry (setup_W.py).

    venv_workflows/bin/python studies/run3_tests/profile_diagnostics.py --run RUN [--out RUN/profile_diagnostics.json]

For the first and last raw solutions sol_*.dat:
- the 0.05-0.95 band widths, in mesh spacings h, of phi across the ice-gas front on the left of the ice lens
  (line y = 10 um, x from 0.5 to 4.5 um) and of the wall indicator S = S_sh(psi_s) across the grain surface on the
  right of the grain (y = 10 um, x from 13 to 19 um), from the B-spline fields evaluated on a fine line; with the
  flat-profile values 2 ln 19 W / sqrt 2 = 4.16 W and 2 ln 10 xi_g = 4.61 xi_g;
- phi's range at the nodes (control values) and at the 3 x 3 Gauss points per element, overall and where the mask is
  1 (pore);
- where phi > 1.001 and phi < -0.001 at the nodes: the count, the node distance to the mask edge (+ pore, - grain)
  and psi_s there.
S_sh is the model's (run3_S107.json): S = (2 min(max(psi_s, 0), 1/2))^m (1 - (2 - 2 max(min(psi_s, 1), 1/2))^m / 2),
m = ell_s / xi_g. W, xi_g, ell_s and h_m are read from the run's gen_info.txt. 2026-11-29: written to save the
measurements behind the methods draft's resolution and phi-range statements.
"""
import argparse
import glob
import json
import os
import sys

import numpy as np
from scipy.interpolate import BSpline
from scipy.ndimage import distance_transform_edt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from common3 import C  # noqa: E402
from exact_integrals import gauss_matrices  # noqa: E402


def gen_params(run):
    out = {}
    for line in open(os.path.join(run, "gen_info.txt")):
        p = line.split()
        if len(p) == 3 and p[0] == "param":
            out[p[1]] = float(p[2])
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    ap.add_argument("--run", required=True)
    ap.add_argument("--out", default="")
    a = ap.parse_args(argv)
    run = a.run
    o = C.run_opts(run)
    L, N = float(o["-Lx"]), int(float(o["-Nx"]))
    assert L == float(o["-Ly"]) and N == int(float(o["-Ny"])), "square water-test box expected"
    h, nb = L / N, N + 2
    gp = gen_params(run)
    m = gp["ell_s"] / gp["xi_g"]
    U = C.knots(L, N, 2, 1)
    Bg, _ = gauss_matrices(L, N)
    um = 1e-6

    def S_sh(p):
        return (2 * np.clip(p, 0, 0.5)) ** m * (1 - (2 - 2 * np.clip(p, 0.5, 1)) ** m / 2)

    def on_line(cp, y, xs):
        by = BSpline.design_matrix(np.array([y]), U, 2).toarray()[0]
        return BSpline(U, cp @ by, 2)(xs)

    def band(xs, f):
        inside = (f > 0.05) & (f < 0.95)
        return float((xs[inside].max() - xs[inside].min()) / h) if inside.any() else 0.0

    mask = C.read_nodes(os.path.join(run, "aux.dat"), (nb, nb), 1)[..., 0]
    mask_g = Bg @ mask @ Bg.T
    dist = np.where(mask > 0.5, distance_transform_edt(mask > 0.5), -distance_transform_edt(mask < 0.5))
    sols = sorted(glob.glob(os.path.join(run, "sol_*.dat")))
    res = {"run": run, "h": h, "W": gp["W"], "xi_g": gp["xi_g"], "ell_s": gp["ell_s"],
           "theory_band_phi_over_h": 2 * np.log(19) / np.sqrt(2) * gp["W"] / h,
           "theory_band_S_over_h": 2 * np.log(10) * gp["xi_g"] / h, "snapshots": {}}
    for f in (sols[0], sols[-1]):
        u = C.read_nodes(f, (nb, nb), 4)
        psi, phi = u[..., 0], u[..., 1]
        xs1 = np.linspace(0.5 * um, 4.5 * um, 4001)
        xs2 = np.linspace(13 * um, 19 * um, 6001)
        phig = Bg @ phi @ Bg.T
        r = {"band_phi_over_h": band(xs1, on_line(phi, 10 * um, xs1)),
             "band_S_over_h": band(xs2, S_sh(on_line(psi, 10 * um, xs2))),
             "phi_nodes": [float(phi.min()), float(phi.max())],
             "phi_nodes_pore": [float(phi[mask > 0.5].min()), float(phi[mask > 0.5].max())],
             "phi_gauss": [float(phig.min()), float(phig.max())],
             "phi_gauss_pore": [float(phig[mask_g > 0.5].min()), float(phig[mask_g > 0.5].max())]}
        for lab, sel in (("above_1.001", phi > 1.001), ("below_-0.001", phi < -0.001)):
            r[lab] = {"nodes": int(sel.sum())}
            if sel.any():
                r[lab].update(node_distance_to_mask_edge=[float(dist[sel].min()), float(dist[sel].max())],
                              psi_s=[float(psi[sel].min()), float(psi[sel].max())])
        res["snapshots"][os.path.basename(f)] = r
    out = a.out or os.path.join(run, "profile_diagnostics.json")
    json.dump(res, open(out, "w"), indent=1)
    print(json.dumps(res, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
