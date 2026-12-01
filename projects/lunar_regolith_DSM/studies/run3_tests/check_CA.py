#!/usr/bin/env python3
"""Check of run-3 ice-grain contact tests (setup_CA.py): contact angle, no gas film, no ice in the grain.

    check_CA.py --run-folder RUN --wall-y 4e-6 [--theta-deg 60] [--angle-tol 5] [--settle-tol 1]
                [--film-tol 0.05] [--grain-ice-tol 0.01]

Uses only the output contract (ice_fraction, gas_fraction, T, rho_v); the pore share of a point is
pore = ice_fraction + gas_fraction (1 in the pore space, 0 in a grain), and the ice share of the pore is
s = ice_fraction / pore. For every snapshot:
- contact angle (with --theta-deg; the cap tests): the ice surface is the level s = 1/2. A circle, centre (xc, yc)
  and radius R, is fitted to the nodes of the band 0.05 < s < 0.95 at heights y > y_w + 1 um (clear of the wall
  band), by least squares on atanh(1 - 2 s) = (|x - c| - R) / l (l, the profile scale, fitted too). The angle
  through the ice, from Young's construction on a flat wall at y = y_w: cos(theta) = (y_w - yc) / R;
- gas film: at the wall-band nodes (0.05 < pore < 0.95) whose pore-side neighbor 1 um up (the wall normal) is ice
  (s > 0.9), the gas share of the pore gas_fraction / pore. Good contact: near 0; a gas film: near 1. A model with a
  sharp wall (pore 0 or 1 at every node, no band nodes) is checked at its first pore nodes instead: those with a
  grain node among their four neighbors (added 2026-12-01 for the S180 candidate);
- ice in the grain: the largest ice_fraction more than 1 um inside the grain (y < y_w - 1 um), beyond the
  diffuse wall band (a wall band of decay length 0.15 um holds a pore share below 1e-3 there).
PASS when, at the last snapshot, |theta - theta_set| <= angle_tol and |theta(last) - theta(previous)| <= settle_tol
(cap tests), and at every snapshot the film share <= film_tol and the grain ice <= grain_ice_tol, and the ice
still touches the wall (at least one contact node).
"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common3 import C  # noqa: E402


def contact_angle(mesh, s, y_w):
    from scipy.optimize import least_squares
    band = (s > 0.05) & (s < 0.95) & (mesh.Y > y_w + 1e-6)
    if band.sum() < 10:
        return None
    x, y = mesh.X[band], mesh.Y[band]
    z = np.arctanh(np.clip(1.0 - 2.0 * s[band], -0.999999, 0.999999))
    w = mesh.integral(np.where(s > 0.5, 1.0, 0.0))
    ice = s > 0.5
    x0, y0 = float(mesh.X[ice].mean()), y_w
    r0 = math.sqrt(2 * w / math.pi)

    def res(p):
        return (np.hypot(x - p[0], y - p[1]) - p[2]) / p[3] - z

    fit = least_squares(res, [x0, y0, r0, 1e-7], x_scale=[1e-6, 1e-6, 1e-6, 1e-7])
    xc, yc, R, ell = fit.x
    c = float(np.clip((y_w - yc) / R, -1.0, 1.0))
    return {"theta_deg": math.degrees(math.acos(c)), "xc": xc, "yc": yc, "R": R, "profile_scale": ell,
            "band_nodes": int(band.sum()), "rms_residual": float(np.sqrt(np.mean(fit.fun ** 2)))}


def film(mesh, ice, gas, pore, s, y_w):
    from scipy.interpolate import RegularGridInterpolator
    interp = RegularGridInterpolator((mesh.axes[0], mesh.axes[1]), s, bounds_error=False, fill_value=0.0)
    edge = (pore > 0.05) & (pore < 0.95)
    if not edge.any():
        # A sharp wall (2026-12-01: the S180 candidate's pore_mask is 0 or 1 at the nodes, so there is no wall band):
        # the contact nodes are the pore nodes with a grain node among their four neighbors.
        g = np.pad(pore < 0.05, 1, constant_values=False)
        nb = g[:-2, 1:-1] | g[2:, 1:-1] | g[1:-1, :-2] | g[1:-1, 2:]
        edge = (pore >= 0.95) & nb
    up = interp(np.column_stack([mesh.X[edge], mesh.Y[edge] + 1e-6]))
    touch = up > 0.9
    share = gas[edge] / np.maximum(pore[edge], 1e-12)
    grain = mesh.Y < y_w - 1e-6
    return {"contact_nodes": int(touch.sum()),
            "film_gas_share_max": float(share[touch].max()) if touch.any() else None,
            "film_gas_share_mean": float(share[touch].mean()) if touch.any() else None,
            "grain_ice_max": float(ice[grain].max()) if grain.any() else 0.0}


def main(argv=None):
    ap = C.check_parser(__doc__)
    ap.add_argument("--wall-y", type=float, required=True)
    ap.add_argument("--theta-deg", type=float, default=None)
    ap.add_argument("--angle-tol", type=float, default=5.0)
    ap.add_argument("--settle-tol", type=float, default=1.0)
    ap.add_argument("--film-tol", type=float, default=0.05)
    ap.add_argument("--grain-ice-tol", type=float, default=0.01)
    a = ap.parse_args(argv)
    mesh = C.Mesh(C.run_opts(a.run_folder))
    snaps = C.snapshots(a.run_folder)
    rows, why = [], []
    for f in snaps:
        c = C.load_contract(f, mesh)
        ice, gas = c["ice_fraction"], c["gas_fraction"]
        pore = ice + gas
        s = np.where(pore > 1e-6, ice / np.maximum(pore, 1e-12), 0.0)
        row = {"snapshot": os.path.basename(f), **film(mesh, ice, gas, pore, s, a.wall_y)}
        if a.theta_deg is not None:
            row["angle"] = contact_angle(mesh, s, a.wall_y)
        rows.append(row)
    for r in rows:
        if r["contact_nodes"] == 0:
            why.append(f"{r['snapshot']}: the ice does not touch the wall")
        elif r["film_gas_share_max"] > a.film_tol:
            why.append(f"{r['snapshot']}: gas share {r['film_gas_share_max']:.3g} at the ice-grain contact")
        if r["grain_ice_max"] > a.grain_ice_tol:
            why.append(f"{r['snapshot']}: ice fraction {r['grain_ice_max']:.3g} inside the grain")
    out = {"run_folder": a.run_folder, "n_snapshots": len(rows), "snapshots": rows,
           "film_tol": a.film_tol, "grain_ice_tol": a.grain_ice_tol}
    if a.theta_deg is not None:
        last, prev = rows[-1].get("angle"), rows[-2].get("angle") if len(rows) > 1 else None
        if last is None:
            why.append("no ice surface found clear of the wall at the last snapshot")
        else:
            err = last["theta_deg"] - a.theta_deg
            settle = abs(last["theta_deg"] - prev["theta_deg"]) if prev else float("inf")
            out.update(theta_set=a.theta_deg, theta_last=last["theta_deg"], theta_err_deg=err,
                       theta_change_last_deg=settle, angle_tol=a.angle_tol, settle_tol=a.settle_tol,
                       theta_series=[(r["angle"] or {}).get("theta_deg") for r in rows])
            if abs(err) > a.angle_tol:
                why.append(f"contact angle {last['theta_deg']:.2f} deg, set {a.theta_deg} deg")
            if settle > a.settle_tol:
                why.append(f"angle still changing: {settle:.2f} deg between the last two snapshots")
    out["failures"] = why
    out["pass"] = not why
    return C.emit(out)


if __name__ == "__main__":
    sys.exit(C.run_check(main))
