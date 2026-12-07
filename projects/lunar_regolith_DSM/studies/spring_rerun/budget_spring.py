#!/usr/bin/env python3
"""Water and energy budgets of the spring rerun: stored change against what crossed the walls.

    venv_workflows/bin/python studies/spring_rerun/budget_spring.py --run-folder RUN --model MODEL.json [--out B.json]

The box is open: T and rho_v are held on all four walls, so water and energy cross them. Conservation then means
    M(t) - M(0) = - int_0^t F_w dt,    E(t) - E(0) = - int_0^t F_e dt,
with, per unit depth of the 2D run,
    M = int (rho_i q_c + rho_v A_v) dA          the model's stored water (m_t of its water equation),
    E = int (C_v (T_K - T_0) + L_sub rho_v A_v) dA   the model's stored energy (e_t),
    F_w = oint J_w . n ds,  F_e = oint (-k_v grad T_K + L_sub J_w) . n ds   (outward).
Every expression is the model file's own (its functions substituted, SymPy), evaluated from the saved B-spline
fields (quadratic, C1, open uniform knots) at 3 x 3 Gauss points per element (areas) and 3 Gauss points per edge
(walls). At the walls the run is pure gas (phi ~ 0, pore_mask = 1), where the model's flux reduces to
J_w = -(D_v/T_K) grad(rho_v T_K) and k_v = k_a; the script checks that phi and pore_mask are so there and evaluates
the wall-normal derivatives from the B-spline basis derivatives at the boundary. The wall fluxes are integrated in
time by the trapezoid rule over the saved snapshots.
"""
import argparse
import glob
import json
import os
import re
import sys

import numpy as np
import sympy as sp
from scipy.interpolate import BSpline

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "run3_tests"))
from common3 import C  # noqa: E402
from stored_water import design, resolve  # noqa: E402


def knots(L, N, p=2):
    return np.concatenate([np.zeros(p), np.linspace(0, L, N + 1), np.full(p, L)])


def edge_derivative_weights(L, N, p=2):
    """Derivative of every basis function at x = 0 and x = L (only the first/last p are nonzero)."""
    t = knots(L, N, p)
    n = len(t) - p - 1
    d0, dL = np.zeros(n), np.zeros(n)
    for i in list(range(p + 1)) + list(range(n - p - 1, n)):
        c = np.zeros(n)
        c[i] = 1.0
        b = BSpline(t, c, p).derivative()
        d0[i], dL[i] = b(0.0), b(L * (1 - 1e-14))
    return d0, dL


def main(argv=None):
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    ap.add_argument("--run-folder", required=True)
    ap.add_argument("--model", required=True)
    ap.add_argument("--temp", type=float, default=-20.0)
    ap.add_argument("--out", default=None)
    a = ap.parse_args(argv)
    run = a.run_folder
    m = json.load(open(a.model))
    F = m["functions"] if isinstance(m["functions"], dict) else {f["name"]: f for f in m["functions"]}
    P = {p["name"]: p.get("value") for p in m["params"]}
    P["temp0"] = a.temp
    fields = [f["name"] for f in m["fields"]]
    opts = C.run_opts(run)
    Lx, Ly, Nx, Ny = float(opts["-Lx"]), float(opts["-Ly"]), int(opts["-Nx"]), int(opts["-Ny"])
    mesh = C.Mesh(opts)
    Bx, wx, _ = design(Lx, Nx)
    By, wy, _ = design(Ly, Ny)
    W2 = np.outer(wx, wy)
    dx0, dxL = edge_derivative_weights(Lx, Nx)
    dy0, dyL = edge_derivative_weights(Ly, Ny)
    pm = np.squeeze(C.read_nodes(os.path.join(run, "aux.dat"), mesh.shape, 1))

    def lam(expr):
        e = resolve(expr, F)
        sub = {s: float(P[str(s)]) for s in e.free_symbols if str(s) in P and P[str(s)] is not None}
        e = e.subs(sub)
        args = sorted(e.free_symbols, key=str)
        return sp.lambdify(args, e, "numpy"), [str(s) for s in args]

    stored_m, args_m = lam("rho_i*q_c + rho_v*A_v")
    stored_e, args_e = lam("C_v*(T_K - T_0) + L_sub*rho_v*A_v")
    D_v, args_d = lam("D_v")
    k_a, L_sub = float(P["k_a"]), float(P["L_sub"])
    print(f"stored water  = {resolve('rho_i*q_c + rho_v*A_v', F)}")
    print(f"stored energy uses {args_e}; wall flux with D_v({args_d}), k_a = {k_a}, L_sub = {L_sub}")

    ev = C.Evo(run)
    tmap = {int(round(s)): t for s, t in zip(ev.data[:, 0], ev.data[:, ev.time_col()])}
    sols = sorted(glob.glob(os.path.join(run, "sol_*.dat")), key=lambda p: int(re.search(r"(\d+)\.dat$", p).group(1)))
    rows = []
    for f in sols:
        step = int(re.search(r"(\d+)\.dat$", f).group(1))
        u = C.read_nodes(f, mesh.shape, len(fields))
        c = {n: u[..., k] for k, n in enumerate(fields)}
        q = {n: Bx @ v @ By.T for n, v in c.items()}
        q["pore_mask"] = Bx @ pm @ By.T
        M = float(np.sum(stored_m(*[q[n] for n in args_m]) * W2))
        E = float(np.sum(stored_e(*[q[n] for n in args_e]) * W2))
        # walls: (values along the wall at its Gauss points, outward normal derivative there, Gauss weights)
        walls = []
        for side in ("x0", "xL", "y0", "yL"):
            if side[0] == "x":
                i = 0 if side == "x0" else -1
                dw = dx0 if side == "x0" else dxL
                val = {n: By @ v[i, :] for n, v in c.items()}
                dn = {n: (1 if side == "xL" else -1) * (By @ (dw @ v)) for n, v in c.items()}
                walls.append((val, dn, wy, pm[i, :]))
            else:
                j = 0 if side == "y0" else -1
                dw = dy0 if side == "y0" else dyL
                val = {n: Bx @ v[:, j] for n, v in c.items()}
                dn = {n: (1 if side == "yL" else -1) * (Bx @ (v @ dw)) for n, v in c.items()}
                walls.append((val, dn, wx, pm[:, j]))
        Fw = Fe = 0.0
        for val, dn, w, pmw in walls:
            assert np.max(np.abs(val["phi"])) < 1e-6 and np.min(pmw) == 1.0, "a wall is not pure gas"
            T, rv = val["T_K"], val["rho_v"]
            Dv = D_v(*[val[n] for n in args_d])
            jw = -(Dv / T) * (T * dn["rho_v"] + rv * dn["T_K"])
            je = -k_a * dn["T_K"] + L_sub * jw
            Fw += float(np.sum(jw * w))
            Fe += float(np.sum(je * w))
        rows.append({"step": step, "t": tmap.get(step, 0.0), "M": M, "E": E, "Fw": Fw, "Fe": Fe})
    t = np.array([r["t"] for r in rows])
    for key, flux in (("M", "Fw"), ("E", "Fe")):
        fl = np.array([r[flux] for r in rows])
        out = np.concatenate([[0.0], np.cumsum(0.5 * (fl[1:] + fl[:-1]) * np.diff(t))])
        for r, o in zip(rows, out):
            r["out_" + key] = float(o)
    for r in rows:
        r["dM"] = r["M"] - rows[0]["M"]
        r["dE"] = r["E"] - rows[0]["E"]
    last = rows[-1]
    heat_in = abs(L_sub * last["out_M"])
    summary = {"t_end_s": last["t"], "water_stored_change": last["dM"], "water_out_through_walls": last["out_M"],
               "water_residual_rel": (last["dM"] + last["out_M"]) / abs(last["out_M"]),
               "energy_stored_change": last["dE"], "energy_out_through_walls": last["out_E"],
               "latent_heat_carried_out": L_sub * last["out_M"],
               "energy_residual_rel_to_latent": (last["dE"] + last["out_E"]) / heat_in}
    print(json.dumps(summary, indent=1))
    if a.out:
        json.dump({"summary": summary, "rows": rows}, open(a.out, "w"), indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
