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
  (s > 0.9) and that lie more than 1 um from every wall node that is mostly gas with gas 1 um above it (the dry side
  of a contact line; 2026-12-01 critic review; "with gas above" since 2026-12-04, so a pocket under ice still counts), the gas share of the pore gas_fraction / pore. Good contact: near 0; a gas
  film: near 1. A model with a
  sharp wall (pore 0 or 1 at every node, no band nodes) is checked at its first pore nodes instead: those with a
  grain node among their four neighbors (added 2026-12-01 for the S180 candidate);
- ice in the grain: the largest ice_fraction more than 1 um inside the grain (y < y_w - 1 um), beyond the
  diffuse wall band (a wall band of decay length 0.15 um holds a pore share below 1e-3 there).
- ice left on the grain (with --residue-tol): at the contact nodes whose pore-side neighbor 1 um up is gas
  (s < 0.01) and that lie more than 1 um from every contact node with s >= 0.5 and ice above it (s >= 0.5 1 um up:
  the cap's contact, so the diffuse edge of the ice surface at the contact line is excluded but a film is not), the
  ice share s. A receding contact line must not leave ice on the grain
  behind it;
- the angle (cap tests): with --angle-all at every snapshot after the first, and with --r-min only while the fitted
  radius is at least r_min (the model's declared smallest represented radius; 2026-12-01 critic review: RP_CL_shrink
  ends at R ~ 1.5 um, below the model's 2.5 um, where the angle drifted to 96.5 deg); --settle-tol < 0 turns the
  settle gate off (a moving cap never settles);
- motion (with --sigma-far; the moving contact line tests, a 90 deg cap growing or shrinking at a held vapor
  supersaturation sigma_far = rho_v/rho_vs - 1): the fitted cap radius R(t) against the kinetic law with
  Gibbs-Thomson, rho_i dR/dt = rho_vs (sigma_far - d0/R) / (beta + L/D_v) with beta = sqrt(2 pi m_w/(k_B T))/alpha_c
  (the brief's Hertz-Knudsen law), d0 = gamma_iv m_w/(rho_i k_B T) and L the gas gap between the cap top and the top
  boundary (a one-dimensional series diffusion resistance; it overstates the 2D resistance, so the prediction is
  bracketed by the runs with L/D_v and with 0). PASS needs |R_end - R_0| >= --min-move in the direction of sigma_far
  (the contact line moved) and R_end within that bracket widened by --motion-tol (relative to the predicted change).
  Snapshot times from gen_evo.dat (step, t).
PASS when, at the last snapshot, |theta - theta_set| <= angle_tol and |theta(last) - theta(previous)| <= settle_tol
(cap tests), and at every snapshot the film share <= film_tol and the grain ice <= grain_ice_tol, and the ice
still touches the wall (at least one contact node).
"""
import math
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common3 import C, K_B, M_W, d0_at, pval, rho_vs  # noqa: E402


def predicted_radius(R0, t_end, sigma, alpha_c, temp_c, wall_y, box_top, with_diffusion):
    """R(t_end) of a 90 deg cap from rho_i dR/dt = rho_vs (sigma - d0/R) / (beta + L/D_v), L = box_top - wall_y - R
    (with_diffusion) or 0; classical RK4 in 2000 steps."""
    T = temp_c + 273.15
    beta = math.sqrt(2 * math.pi * M_W / (K_B * T)) / alpha_c
    dv = pval("D_wa0") * (T / pval("T_wa0")) ** pval("n_wa")
    ri, rvs, d0 = pval("rho_i"), float(rho_vs(temp_c)), d0_at(temp_c)

    def f(R):
        L = max(box_top - wall_y - R, 0.0) if with_diffusion else 0.0
        return rvs * (sigma - d0 / R) / (ri * (beta + L / dv))
    R, n = R0, 2000
    dt = t_end / n
    for _ in range(n):
        k1 = f(R)
        k2 = f(R + 0.5 * dt * k1)
        k3 = f(R + 0.5 * dt * k2)
        k4 = f(R + dt * k3)
        R += dt * (k1 + 2 * k2 + 2 * k3 + k4) / 6
    return R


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
    gas_up = up < 0.01
    # behind the contact line: more than 1 um from every contact node that is mostly ice (s >= 0.5); nearer nodes lie
    # in the diffuse edge of the ice surface itself (2026-12-01, RP_CL_shrink: 0.05-0.07 at 0.3-0.4 um from the line,
    # at most 2.5e-4 beyond 1 um)
    xe, ye, se = mesh.X[edge], mesh.Y[edge], s[edge]
    # the cap's footprint: the longest run of neighboring wall nodes with ice share >= 0.5 (2026-12-05: at 60 deg the
    # wall nodes near the contact line have gas 1 um above them, so "ice above" no longer marks the footprint); a film
    # separated from the cap is outside it and counts
    wet = np.zeros(se.size, bool)
    order = np.argsort(xe)
    run, best = [], []
    for i in order:
        if se[i] >= 0.5 and (not run or abs(xe[i] - xe[run[-1]]) < 1.5 * float(np.median(np.diff(mesh.axes[0])))):
            run.append(i)
        else:
            run = [i] if se[i] >= 0.5 else []
        if len(run) > len(best):
            best = list(run)
    wet[best] = True
    if wet.any():
        d = np.min(np.hypot(xe[:, None] - xe[wet][None, :], ye[:, None] - ye[wet][None, :]), axis=1)
        gas_up = gas_up & (d > 1e-6)
    # the film is measured likewise more than 1 um inside the contact line: from every wall node that is mostly gas
    # (s < 0.5); nearer nodes lie in the diffuse edge of the cap's own surface (2026-12-01 critic review: at 96.5 deg
    # and R ~ 3 um that edge alone gives a gas share of 0.056 at the outermost counted node)
    dry = (se < 0.5) & (up < 0.5)              # the outside of a contact line: gas on the wall with gas above it; a
    if dry.any():                              # pocket under ice (ice above) is never dry (2026-12-04 critic review)
        dd = np.min(np.hypot(xe[:, None] - xe[dry][None, :], ye[:, None] - ye[dry][None, :]), axis=1)
        touch = touch & (dd > 1e-6)
    res = se[gas_up] if gas_up.any() else np.zeros(0)
    footprint = (float(xe[best].max() - xe[best].min()) + float(np.median(np.diff(mesh.axes[0])))) if best else 0.0
    return {"contact_nodes": int(touch.sum()), "bare_wall_nodes": int(gas_up.sum()), "footprint_m": footprint,
            "residue_ice_max": float(res.max()) if res.size else None,
            "film_gas_share_max": float(share[touch].max()) if touch.any() else None,
            "film_gas_share_mean": float(share[touch].mean()) if touch.any() else None,
            "grain_ice_max": float(ice[grain].max()) if grain.any() else 0.0}


def main(argv=None):
    ap = C.check_parser(__doc__)
    ap.add_argument("--wall-y", type=float, required=True)
    ap.add_argument("--theta-deg", type=float, default=None)
    ap.add_argument("--angle-tol", type=float, default=5.0)
    ap.add_argument("--settle-tol", type=float, default=1.0, help="negative: not gated (moving contact lines)")
    ap.add_argument("--angle-all", action="store_true", help="angle tolerance at every snapshot after the first")
    ap.add_argument("--r-min", type=float, default=0.0,
                    help="gate the angle only while the fitted cap radius is at least this (the model's declared "
                         "smallest represented radius); smaller caps are reported, not gated")
    ap.add_argument("--film-tol", type=float, default=0.05)
    ap.add_argument("--grain-ice-tol", type=float, default=0.01)
    ap.add_argument("--residue-tol", type=float, default=None)
    ap.add_argument("--model", default=None,
                    help="closed tests: also gate the model's stored water, |dM| <= water-tol M (stored_water.series)")
    ap.add_argument("--moved-tol", type=float, default=1e-5,
                    help="or relative to the ice mass that moved, rho_i int|ice_end - ice_start| (2026-12-05: the "
                         "re-wetting undercut moves 1e-8 kg/m of ice and conserved stored water to 3e-7 of it)")
    ap.add_argument("--water-tol", type=float, default=1e-7,
                    help="relative to the stored water; 1e-7 is 10 times the worst drift of a correct run at the "
                         "default tolerances over 2e5 s (7.5e-9, R3_CA_90_undercut, 2026-12-04)")
    ap.add_argument("--footprint-min", type=float, default=None,
                    help="the cap's continuous wall footprint at the last snapshot must be at least this (m): a "
                         "lifted contact line must come back down onto the grain (2026-12-05)")
    ap.add_argument("--film-last-only", action="store_true",
                    help="gate the film share only at the last snapshot (a seeded film must have closed)")
    ap.add_argument("--sigma-far", type=float, default=None)
    ap.add_argument("--alpha-c", type=float, default=1e-3)
    ap.add_argument("--temp", type=float, default=-20.0)
    ap.add_argument("--box-top", type=float, default=14e-6)
    ap.add_argument("--min-move", type=float, default=1e-6)
    ap.add_argument("--motion-tol", type=float, default=0.1)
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
        elif r["film_gas_share_max"] > a.film_tol and (not a.film_last_only or r is rows[-1]):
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
            out.update(r_min=a.r_min, angle_gated_snapshots=sum(1 for r in rows[1:]
                                                                if (r.get("angle") or {}).get("R", 0.0) >= a.r_min),
                       theta_set=a.theta_deg, theta_last=last["theta_deg"], theta_err_deg=err,
                       theta_change_last_deg=settle, angle_tol=a.angle_tol, settle_tol=a.settle_tol,
                       theta_series=[(r["angle"] or {}).get("theta_deg") for r in rows])
            if abs(err) > a.angle_tol and last["R"] >= a.r_min:
                why.append(f"contact angle {last['theta_deg']:.2f} deg, set {a.theta_deg} deg")
            if a.angle_all:
                for r in rows[1:-1]:
                    ang = r.get("angle") or {}
                    th = ang.get("theta_deg")
                    if th is not None and ang.get("R", 0.0) < a.r_min:
                        continue
                    if th is None or abs(th - a.theta_deg) > a.angle_tol:
                        why.append(f"{r['snapshot']}: contact angle {th} deg, set {a.theta_deg} deg")
            if a.settle_tol >= 0 and settle > a.settle_tol:
                why.append(f"angle still changing: {settle:.2f} deg between the last two snapshots")
    if a.residue_tol is not None:
        for r in rows:
            if r["residue_ice_max"] is not None and r["residue_ice_max"] > a.residue_tol:
                why.append(f"{r['snapshot']}: ice share {r['residue_ice_max']:.3g} on the grain under gas")
        out["residue_tol"] = a.residue_tol
    if a.sigma_far is not None:
        first, last = rows[0].get("angle"), rows[-1].get("angle")
        ev = C.Evo(a.run_folder)
        steps = {int(round(v)): t for v, t in zip(ev.data[:, 0], ev.data[:, ev.time_col()])}
        mk = re.search(r"(\d+)", rows[-1]["snapshot"])
        t_end = steps.get(int(mk.group(1))) if mk else None
        if first is None or last is None or t_end is None:
            why.append("motion: no cap radius or no time at the first or last snapshot")
        else:
            R0, R1 = first["R"], last["R"]
            p_d = predicted_radius(R0, t_end, a.sigma_far, a.alpha_c, a.temp, a.wall_y, a.box_top, True)
            p_k = predicted_radius(R0, t_end, a.sigma_far, a.alpha_c, a.temp, a.wall_y, a.box_top, False)
            lo, hi = sorted((p_d - R0, p_k - R0))
            slack = a.motion_tol * max(abs(lo), abs(hi))
            moved = R1 - R0
            out.update(motion={"R0": R0, "R_end": R1, "t_end": t_end, "moved": moved, "predicted_with_diffusion": p_d - R0,
                               "predicted_kinetics_only": p_k - R0, "bracket": [lo - slack, hi + slack],
                               "R_series": [(r["angle"] or {}).get("R") for r in rows]})
            if abs(moved) < a.min_move or moved * a.sigma_far < 0:
                why.append(f"motion: the cap radius changed by {moved:.3g} m, expected at least {a.min_move:g} m "
                           f"{'growth' if a.sigma_far > 0 else 'shrinkage'}")
            elif not lo - slack <= moved <= hi + slack:
                why.append(f"motion: radius change {moved:.4g} m outside the predicted [{lo:.4g}, {hi:.4g}] m "
                           f"widened by {a.motion_tol:g}")
    if a.model:
        from common3 import stored_series
        srows = stored_series(a.run_folder, a.model)
        dM = srows[-1]["stored"] - srows[0]["stored"]
        from common3 import PAR3
        _m = C.Mesh(C.run_opts(a.run_folder))
        _sn = C.snapshots(a.run_folder)
        moved = PAR3["rho_i"] * _m.integral(np.abs(C.load_contract(_sn[-1], _m)["ice_fraction"]
                                                   - C.load_contract(_sn[0], _m)["ice_fraction"]))
        out.update(stored_water_change_rel=dM / srows[0]["stored"], water_tol=a.water_tol)
        if abs(dM) > max(a.water_tol * abs(srows[0]["stored"]), a.moved_tol * moved):
            why.append(f"stored water changed by {dM / srows[0]['stored']:.3g} of itself, "
                       f"{dM / moved if moved else float('inf'):.3g} of the ice that moved")
    if a.footprint_min is not None:
        fp = rows[-1].get("footprint_m", 0.0)
        out.update(footprint_last_m=fp, footprint_first_m=rows[0].get("footprint_m"), footprint_min=a.footprint_min)
        if fp < a.footprint_min:
            why.append(f"the cap's footprint on the grain is {fp * 1e6:.2f} um at the end, at least "
                       f"{a.footprint_min * 1e6:.2f} um required (the lifted edges did not come back down)")
    from separation import check_start
    sep_ok, sep_msg = check_start(a.run_folder)
    out["separation_at_start"] = sep_msg
    if not sep_ok:
        why.append("INVALID START (the test, not the model): " + sep_msg)
    out["failures"] = why
    out["pass"] = not why
    return C.emit(out)


if __name__ == "__main__":
    sys.exit(C.run_check(main))
