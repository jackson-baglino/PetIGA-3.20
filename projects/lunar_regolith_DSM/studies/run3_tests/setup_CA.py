#!/usr/bin/env python3
"""Setup of run-3 ice-grain contact tests: ice on a flat grain wall in a closed box, isothermal.

    setup_CA.py --project P --model run3 --id R3CA_60 --geometry r3_CA_box24x14um_N240 --shape cap --theta-deg 60
    setup_CA.py ... --id R3FILM_150 --shape layer --theta-deg 150

The grain fills y < y_w = 4 um (pore_mask 0 there, 1 above, at the nodes; psi_s at the solution of the model's
smoothing equation, common3.write_consistent_psi_s).
--shape cap:   a half-disk of ice, centre (12, 4) um, radius 5 um: contact angle 90 deg at the start. At the
               prescribed angle theta the area-preserving equilibrium cap has radius R_eq (common3.cap_radius);
               the gas starts at rho_vs (1 + d0/R_eq), its equilibrium level.
--shape layer: a flat ice layer on the wall over the whole width, 4 um < y < 9 um; gas at rho_vs (flat ice).
ice_fraction = pore_mask * phi_0, phi_0 the model's flat profile (common3.interface_profile) with width W. T = -20 C.
--extend-phi (model-specific: writes run 3's field phi directly): inside the grain mask, phi is set to its value at
the wall above (extension along the wall normal), instead of the 0 that the model's from_contract gives there.
2026-11-29, user: separates the gas layer made by the initial mapping from one made by the equations. 2026-12-01:
used by every locked contact test; with phi = 0 in the grain RP_FILM_90 grew gas bubbles at the wall, and the user
accepted "no gas at an ice-grain contact is an exact, stable solution" as a requirement of the model.
--rho-v-frac F (cap only; the moving contact line tests): uniform initial rho_v = F rho_vs; the test holds the same
value on the top boundary, so the cap grows (F > 1) or shrinks (F < 1).
Resolution (user, 2026-11-29: 5 to 10 elements across the 0.05-0.95 band of an interface): W = xi_g = 0.15 um on
a mesh h = 0.1 um, i.e. 2 ln 19 W / sqrt 2 / h = 6.2 elements across the ice band and 2 ln 10 xi_g / h = 6.9
across the wall band; h_m = h and ell_s = sqrt(h_m R_gmin) (run3_S107.json rules).
"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common3 import (C, R_GMIN, Setup3, cap_radius, d0_at, interface_profile, rho_vs,  # noqa: E402
                     write_consistent_psi_s)

Y_WALL = 4.0e-6
W_TEST = 1.5e-7          # m, ice-gas width and grain-wall width of these tests


def main(argv=None):
    ap = Setup3.parser(__doc__)
    ap.add_argument("--id", required=True)
    ap.add_argument("--geometry", required=True)
    ap.add_argument("--shape", choices=("cap", "layer"), required=True)
    ap.add_argument("--theta-deg", type=float, required=True)
    ap.add_argument("--temp", type=float, default=-20.0)
    ap.add_argument("--extend-phi", action="store_true")
    ap.add_argument("--rho-v-frac", type=float, default=None,
                    help="cap only: uniform initial rho_v = frac * rho_vs (the moving contact line tests, which hold the "
                         "same value on the top boundary); default the cap's equilibrium value rho_vs (1 + d0/R_eq)")
    ap.add_argument("--equilibrium-start", action="store_true",
                    help="cap only: start at the equilibrium cap of the prescribed angle (radius R_eq, center "
                         "y_w - R_eq cos(theta)) instead of the 90 deg half-disk; same ice area")
    ap.add_argument("--undercut", type=float, default=None, metavar="L_UM",
                    help="cap only: gas pushed under each edge of the cap, in the pore rows within 0.3 um of the wall, "
                         "L um inward from each contact line and open to the gas outside (a lifted contact line "
                         "that must re-wet)")
    ap.add_argument("--undercut-thick", type=float, default=0.3, metavar="T_UM",
                    help="thickness of the undercut gas layer (2026-12-05: 1.5 um = 10 W, the user's separation rule)")
    ap.add_argument("--seed-patch", type=float, nargs=3, default=None, metavar=("X0_UM", "X1_UM", "GAS"),
                    help="layer only: a seeded gas patch on the wall, ice share 1 - GAS in the pore rows within "
                         "0.3 um of the wall for X0 < x < X1 (um); with --extend-phi the grain below takes it too")
    ap.add_argument("--alpha-c", type=float, default=1e-3, help="condensation coefficient in the state header "
                    "(2026-12-01: 1e-3; was 1.0)")
    a = ap.parse_args(argv)
    s = Setup3(a.id, a.geometry, a)
    opts = C.read_opts_files(s.opts_paths)
    Lx, Ly, Nx, Ny = float(opts["-Lx"]), float(opts["-Ly"]), int(opts["-Nx"]), int(opts["-Ny"])
    h = Lx / Nx
    um = 1e-6
    mask = (s.Y > Y_WALL).astype(float)
    if a.shape == "cap":
        R0 = 5 * um
        ice = mask * interface_profile(np.hypot(s.X - 12 * um, s.Y - Y_WALL), R0, W_TEST)
        R_eq = cap_radius(0.5 * math.pi * R0 ** 2, math.radians(a.theta_deg))
        if a.equilibrium_start:
            yc = Y_WALL - R_eq * math.cos(math.radians(a.theta_deg))
            ice = mask * interface_profile(np.hypot(s.X - 12 * um, s.Y - yc), R_eq, W_TEST)
            print(f"equilibrium start: cap radius {R_eq:.4g} m centered {yc:.4g} m (wall {Y_WALL:.4g} m)")
        rho = float(rho_vs(a.temp)) * (1.0 + d0_at(a.temp) / R_eq)
        if a.undercut is not None:
            # the gas region {|x - 12| > x_in, y < y_c} drawn with the model's own smooth profile (2026-12-05: an abrupt
            # cut set phi from 1 to 0 across one element at the gap's ceiling and inner end, and the first steps failed)
            rb = R_eq if a.equilibrium_start else R0
            x_in, y_c = rb - a.undercut * um, Y_WALL + a.undercut_thick * um
            ax = np.abs(s.X - 12 * um)
            inside = (ax > x_in) & (s.Y < y_c)
            e_in = -np.minimum(ax - x_in, y_c - s.Y)                       # negative inside the gas region
            e_out = np.where((ax <= x_in) & (s.Y >= y_c), np.hypot(x_in - ax, s.Y - y_c),
                             np.where(ax <= x_in, x_in - ax, s.Y - y_c))
            e = np.where(inside, e_in, e_out)
            ice = ice * (1.0 - interface_profile(e, 0.0, W_TEST))
            print(f"undercut: smooth gas region {a.undercut} um under each edge, {a.undercut_thick} um thick")
            # 2026-12-06 (preflight start_drive): the cut removes ice, so the equilibrium cap the test relaxes to is
            # the one with the remaining area; the gas starts at that cap's level, not the uncut cap's
            area = C.Mesh(opts).integral(np.squeeze(ice))
            R_eq = cap_radius(area, math.radians(a.theta_deg))
            rho = float(rho_vs(a.temp)) * (1.0 + d0_at(a.temp) / R_eq)
            print(f"undercut: ice area {area:.4g} m^2 left, equilibrium cap radius {R_eq:.4g} m")
        if a.rho_v_frac is not None:
            rho = float(rho_vs(a.temp)) * a.rho_v_frac
            print(f"rho_v = {a.rho_v_frac} rho_vs = {rho:.9e} kg/m^3 (the value for -gen_dirichlet rho_v:y1=...)")
        print(f"cap: R0 = {R0:.3g} m at 90 deg; equilibrium at {a.theta_deg} deg: R_eq = {R_eq:.4g} m, "
              f"base {2 * R_eq * math.sin(math.radians(a.theta_deg)):.4g} m")
    else:
        ice = mask * interface_profile(s.Y, 9 * um, W_TEST)
        rho = float(rho_vs(a.temp))
        if a.seed_patch is not None:
            x0, x1, gas = a.seed_patch
            patch = (s.X > x0 * um) & (s.X < x1 * um) & (s.Y > Y_WALL) & (s.Y < Y_WALL + 0.3 * um)
            ice = np.where(patch, mask * (1.0 - gas), ice)
            print(f"seeded gas patch: share {gas} on {int(patch.sum())} nodes, {x0}-{x1} um, within 0.3 um of the wall")
    s.write_mask(mask)
    ell = math.sqrt(h * R_GMIN)
    par = {"temp0": a.temp, "h_m": h, "W": W_TEST, "xi_g": W_TEST, "ell_s": ell, "alpha_c": a.alpha_c,
           "theta": math.radians(a.theta_deg)}
    path = s.write_state(mask, ice, a.temp, rho, par=par)
    write_consistent_psi_s(s, path, mask[..., 0], Lx, Nx, Ly, Ny, ell)
    if a.extend_phi:
        nx, ny = s.shape3[0], s.shape3[1]
        arr = C.read_nodes(path, (nx, ny), len(s.mod.FIELDS))
        k = list(s.mod.FIELDS).index("phi")
        j_wall = int(np.argmax(mask[0, :, 0] > 0.5))          # first pore node row above the flat wall
        for j in range(j_wall):
            arr[:, j, k] = arr[:, j_wall, k]
        s.ws.write_vec(path, arr[:, :, None, :])
        print(f"phi extended into the grain from node row {j_wall} (y = {s.Y[0, j_wall, 0]:.4g} m): "
              f"phi in the grain now [{arr[:, :j_wall, k].min():.4g}, {arr[:, :j_wall, k].max():.4g}]")
    return 0


if __name__ == "__main__":
    sys.exit(main())
