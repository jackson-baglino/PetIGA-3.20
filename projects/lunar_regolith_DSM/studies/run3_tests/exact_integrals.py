#!/usr/bin/env python3
"""Exact integrals of a generated model's own functions over a finished run, by the solver's quadrature.

    venv_workflows/bin/python studies/run3_tests/exact_integrals.py --run RUN --model MODEL.json \\
        --functions m_t,e_t [--set name=value ...] [--steps 0,1,20,59]

For each raw solution sol_NNNNN.dat of the run, the fields (quadratic B-splines on the run's uniform patch) are
evaluated at (p+1) x (p+1) Gauss points per element, the same rule as PetIGA's default, and the named model
functions are integrated over the domain (per unit depth). The contract quantities ice_fraction, gas_fraction and
gas_fraction * rho_v are integrated the same way and compared with the solver's gen_evo.dat at the same step: if
they agree to round-off, the quadrature is the solver's and the function integrals are exact for the model.
Functions may not use time derivatives or gradients (none of m_t, e_t, ice, gas does). Parameters without a value
come from --set (the run's -gen_ options). 2026-11-29: written to tell whether run 3's model conserves its own
water and energy, or only the clipped output quantities drift.
"""
import argparse
import glob
import json
import os
import re
import sys

import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from common3 import C  # noqa: E402

CODEGEN = "/Users/jacksonbaglino/PetIGA-3.20/.claude/worktrees/fullrun-code/projects/lunar_regolith_DSM/scripts/model_development/codegen"


def gauss_matrices(L, N, p=2, Cont=1):
    from scipy.interpolate import BSpline
    U = C.knots(L, N, p, Cont)
    xg, wg = np.polynomial.legendre.leggauss(p + 1)
    edges = np.linspace(0.0, L, N + 1)
    xs = np.concatenate([0.5 * (b - a) * xg + 0.5 * (a + b) for a, b in zip(edges[:-1], edges[1:])])
    ws = np.concatenate([0.5 * (b - a) * wg for a, b in zip(edges[:-1], edges[1:])])
    B = BSpline.design_matrix(np.clip(xs, 0.0, L * (1 - 1e-15)), U, p).toarray()
    return B, ws


def main(argv=None):
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    ap.add_argument("--run", required=True)
    ap.add_argument("--model", required=True)
    ap.add_argument("--functions", default="m_t,e_t")
    ap.add_argument("--set", action="append", default=[])
    ap.add_argument("--steps", default="")
    a = ap.parse_args(argv)
    sys.path.insert(0, CODEGEN)
    import codegen as CG
    M = CG.Model(json.loads(open(a.model).read()))
    given = {k: float(v) for k, v in (x.split("=", 1) for x in a.set)}
    pvals = {}
    for k, p in enumerate(M.data["params"]):
        v = given.get(p["name"], p.get("value"))
        if v is None:
            raise SystemExit(f"param {p['name']} has no value: --set {p['name']}=...")
        pvals[M.p[k]] = float(v)
    funcs = M.functions                                   # inlined expressions
    wanted = [f for f in a.functions.split(",") if f]
    exprs = {f: sp.sympify(funcs[f]).xreplace(pvals) for f in wanted}
    exprs["ice_fraction"] = sp.sympify(M.to_c[0]).xreplace(pvals)
    exprs["gas_fraction"] = sp.sympify(M.to_c[1]).xreplace(pvals)
    exprs["gas_rho_v"] = exprs["gas_fraction"] * sp.sympify(M.to_c[3]).xreplace(pvals)
    args = M.u + M.a
    for n, e in exprs.items():
        bad = e.free_symbols - set(args)
        if bad:
            raise SystemExit(f"{n} uses symbols the fields alone do not give: {sorted(map(str, bad))}")
    fns = {n: sp.lambdify(args, e, modules=[{"Heaviside": lambda x, *r: np.heaviside(x, 0.5)}, "numpy"])
           for n, e in exprs.items()}

    opts = C.run_opts(a.run)
    Lx, Ly, Nx, Ny = float(opts["-Lx"]), float(opts["-Ly"]), int(float(opts["-Nx"])), int(float(opts["-Ny"]))
    Bx, wx = gauss_matrices(Lx, Nx)
    By, wy = gauss_matrices(Ly, Ny)
    W = np.outer(wx, wy)
    nx, ny, nf = Bx.shape[1], By.shape[1], len(M.fields)
    aux = C.read_nodes(os.path.join(a.run, "aux.dat"), (nx, ny), len(M.aux))
    auxg = [Bx @ aux[..., k] @ By.T for k in range(len(M.aux))]
    evo = np.loadtxt(os.path.join(a.run, "gen_evo.dat"))
    head = open(os.path.join(a.run, "gen_evo.dat")).readline().lstrip("#").split()
    col = {n: head.index(n) for n in head}
    sols = sorted(glob.glob(os.path.join(a.run, "sol_*.dat")))
    keep = {int(s) for s in a.steps.split(",") if s} if a.steps else None
    rows = []
    for f in sols:
        step = int(re.search(r"sol_(\d+)", f).group(1))
        if keep is not None and step not in keep:
            continue
        u = C.read_nodes(f, (nx, ny), nf)
        ug = [Bx @ u[..., i] @ By.T for i in range(nf)]
        vals = {n: float(np.sum(W * fn(*ug, *auxg))) for n, fn in fns.items()}
        r = evo[evo[:, 0] == step]  # noqa: F841 (used below)
        ref = {"ice_fraction": r[0, col["int_ice_fraction"]], "gas_rho_v": r[0, col["int_gas_fraction_rho_v"]]} \
            if len(r) else {}
        rows.append({"step": step, "t": float(r[0, 1]) if len(r) else None, **vals,
                     "evo_ice": ref.get("ice_fraction"), "evo_gas_rho_v": ref.get("gas_rho_v")})
    print(json.dumps(rows, indent=0))
    return 0


if __name__ == "__main__":
    sys.exit(main())
