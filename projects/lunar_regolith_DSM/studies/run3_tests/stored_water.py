#!/usr/bin/env python3
"""The water a generated model stores, against the water the tests count from its output fields.

    venv_workflows/bin/python studies/run3_tests/stored_water.py --run-folder RUN --model MODEL.json [--rows]

For every saved solution sol_*.dat of a 2D run:
- stored: the integral of the model's own storage, rho_i q_c + rho_v A_v with every helper function of the model file
  substituted (for run 3's candidate it depends on phi, q_c, rho_v, pore_mask, rho_i, delta_a), evaluated from the
  B-spline fields (quadratic, C1, open uniform knots; control values in sol_*.dat, pore_mask in aux.dat) at 3 x 3
  Gauss points per element: the quantity the model's water equation conserves;
- counted: the water the test check counts, rho_i int(ice_fraction) + int(gas_fraction rho_v), from the output
  contract at the nodes with the exact basis weights (check_W.py's way);
- counted_qp: the same contract expressions evaluated at the Gauss points from the B-spline fields.
With --rows, also the change from the first to the last snapshot of stored and counted water by element row (y),
to show where they differ. 2026-12-04: written to tell whether RP_W's water error is the model or the counting.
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

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common3 import C  # noqa: E402


def resolve(expr, F):
    e = sp.sympify(expr)
    for _ in range(30):
        sub = {sp.Symbol(n): sp.sympify(F[n]["expr"]) for n in map(str, e.free_symbols) if n in F}
        if not sub:
            return e
        e = e.xreplace(sub)
    raise RuntimeError("function substitution did not terminate")


def design(L, N, p=2, ng=3):
    """Basis values (n_points x (N + p)) at ng Gauss points per element, and the point weights."""
    t = np.concatenate([np.zeros(p), np.linspace(0, L, N + 1), np.full(p, L)])
    g, w = np.polynomial.legendre.leggauss(ng)
    h = L / N
    xs = np.concatenate([(k + 0.5) * h + 0.5 * h * g for k in range(N)])
    ws = np.tile(0.5 * h * w, N)
    xs = np.clip(xs, 0, L * (1 - 1e-15))
    return BSpline.design_matrix(xs, t, p).toarray(), ws, xs


def series(run_folder, model_path, verbose=False):
    """[{step, t, stored, counted, counted_qp, vapor_qp, phi/q_c ranges}] for every sol_*.dat, and the per-snapshot
    quadrature-weighted stored and counted maps (for --rows)."""
    class A:
        pass
    a = A()
    a.run_folder, a.model = run_folder, model_path
    m = json.load(open(a.model))
    F = m["functions"] if isinstance(m["functions"], dict) else {f["name"]: f for f in m["functions"]}
    P = {p["name"]: p.get("value") for p in m["params"]}
    fields = [f["name"] for f in m["fields"]]
    opts = C.run_opts(a.run_folder)
    Lx, Ly, Nx, Ny = (float(opts["-Lx"]), float(opts["-Ly"]), int(opts["-Nx"]), int(opts["-Ny"]))
    mesh = C.Mesh(opts)
    Bx, wx, _ = design(Lx, Nx)
    By, wy, yq = design(Ly, Ny)
    W2 = np.outer(wx, wy)

    def at_qp(ctrl):
        return Bx @ ctrl @ By.T

    pm = np.squeeze(C.read_nodes(os.path.join(a.run_folder, "aux.dat"), mesh.shape, 1))
    stored = resolve("rho_i*q_c + rho_v*A_v", F)
    syms = sorted(stored.free_symbols, key=str)
    params = {s: float(P[str(s)]) for s in syms if str(s) in P and P[str(s)] is not None}
    stored_f = sp.lambdify([s for s in syms if s not in params], stored.subs(params), "numpy")
    args = [str(s) for s in syms if s not in params]
    tc = m["to_contract"]
    ice_e = resolve(tc["ice_fraction"], F)
    gas_e = resolve(tc["gas_fraction"], F)
    cp = {s: float(P[str(s)]) for s in (ice_e.free_symbols | gas_e.free_symbols) if str(s) in P}
    cargs = sorted({str(s) for s in (ice_e.free_symbols | gas_e.free_symbols)} - {str(s) for s in cp})
    ice_f = sp.lambdify(cargs, ice_e.subs(cp), "numpy")
    gas_f = sp.lambdify(cargs, gas_e.subs(cp), "numpy")
    if verbose:
        print(f"stored water = {stored}  (arguments {args}, parameters {params})")
    ev = C.Evo(a.run_folder)
    tmap = {int(round(s)): t for s, t in zip(ev.data[:, 0], ev.data[:, ev.time_col()])}
    sols = sorted(glob.glob(os.path.join(a.run_folder, "sol_*.dat")),
                  key=lambda p: int(re.search(r"(\d+)\.dat$", p).group(1)))
    ri = float(P["rho_i"])
    rows, maps = [], []
    for f in sols:
        step = int(re.search(r"(\d+)\.dat$", f).group(1))
        u = C.read_nodes(f, mesh.shape, len(fields))
        q = {n: at_qp(u[..., k]) for k, n in enumerate(fields)}
        q["pore_mask"] = at_qp(pm)
        st = stored_f(*[q[n] for n in args])
        ice_q, gas_q = ice_f(*[q[n] for n in cargs]), gas_f(*[q[n] for n in cargs])
        cnt_q = ri * ice_q + gas_q * q["rho_v"]
        c = C.load_contract(f.replace("sol_", "contract_"), mesh)
        cnt_n = ri * mesh.integral(c["ice_fraction"]) + mesh.integral(c["gas_fraction"] * c["rho_v"])
        rows.append({"step": step, "t": tmap.get(step), "stored": float(np.sum(st * W2)),
                     "counted": float(cnt_n), "counted_qp": float(np.sum(cnt_q * W2)),
                     "vapor_qp": float(np.sum(gas_q * q["rho_v"] * W2)),
                     "phi_min": float(u[..., fields.index("phi")].min()),
                     "phi_max": float(u[..., fields.index("phi")].max()),
                     "qc_min": float(u[..., fields.index("q_c")].min()),
                     "qc_max": float(u[..., fields.index("q_c")].max())})
        maps.append((st * W2, cnt_q * W2))
    return rows, maps, (Nx, Ny, Ly)


def main(argv=None):
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    ap.add_argument("--run-folder", required=True)
    ap.add_argument("--model", required=True)
    ap.add_argument("--rows", action="store_true")
    a = ap.parse_args(argv)
    rows, maps, (Nx, Ny, Ly) = series(a.run_folder, a.model, verbose=True)
    s0, c0, cq0 = rows[0]["stored"], rows[0]["counted"], rows[0]["counted_qp"]
    print(f"{'step':>5} {'t [s]':>10} {'stored - stored0':>17} {'counted - c0':>15} {'counted_qp - c0':>16} "
          f"{'phi range':>24} {'q_c range':>24}")
    for r in rows:
        print(f"{r['step']:5d} {r['t'] if r['t'] is not None else float('nan'):10.3e} {r['stored'] - s0:+17.4e} "
              f"{r['counted'] - c0:+15.4e} {r['counted_qp'] - cq0:+16.4e} "
              f"[{r['phi_min']:+.2e}, {r['phi_max']:.8f}] [{r['qc_min']:+.2e}, {r['qc_max']:.8f}]")
    print(f"stored water {s0:.10e} kg/m at the start; all values in kg per m of depth")
    if a.rows:
        ds = (maps[-1][0] - maps[0][0]).reshape(Nx, 3, Ny, 3).sum(axis=(0, 1, 3))
        dc = (maps[-1][1] - maps[0][1]).reshape(Nx, 3, Ny, 3).sum(axis=(0, 1, 3))
        yc = (np.arange(Ny) + 0.5) * Ly / Ny * 1e6
        print("element rows with the largest change, first to last snapshot (y in um: stored, counted_qp):")
        for k in np.argsort(-np.abs(ds - dc))[:8]:
            print(f"  y {yc[k]:6.2f}: {ds[k]:+.3e}  {dc[k]:+.3e}")
        for lo, hi in ((0, 3.9), (3.9, 4.1), (4.1, 5.0), (5.0, 14.0)):
            mk = (yc > lo) & (yc < hi)
            print(f"  y {lo}-{hi} um: stored {ds[mk].sum():+.3e}, counted_qp {dc[mk].sum():+.3e}")
    print(json.dumps({"rows": rows}))
    return 0


if __name__ == "__main__":
    sys.exit(main())
