#!/usr/bin/env python3
"""Check of the spring rerun (two touching ice grains around sediment cores): no gas at or near the cores.

    venv_workflows/bin/python studies/spring_rerun/check_spring.py --run-folder RUN [--film-tol 0.05]
        [--min-cover 1e-6] [--separation-exempt REASON]

Written 2026-12-06 after the critic review of the spring setup, which found three gaps in check_cores.py for this
case: it ignored the test's separation exemption (two touching grains have no finite gas gap at their contact), it
did not look inside the ice shell (the October diagnostic of the spring case saw bubbles form inside the ice and
move to the cores), and it measured gas only at nodes, where the contract's gas is zero in the grain by
construction. For every snapshot (contract_*.dat, and sol_*.dat with the run's own contract module):
- core contact (nodes): the largest gas share of the pore at pore nodes next to a core (as check_cores.py);
- enclosed gas (nodes): pore nodes that are mostly gas (ice share < 1/2) in a connected region that does not reach
  the box edge, i.e. a bubble; reported as the number of such nodes and the largest gas share among them;
- interior ice (nodes): the largest gas share at ice nodes at least 10 W from any mostly-gas node;
- core contact (Gauss points): the largest gas share of the pore at the solver's 3 x 3 Gauss points within 1.5 h of a
  core node and of an ice node and at least 10 W from any mostly-gas node (preflight.py's no_gas_at_contact);
- validity: the ice cover over the cores (distance from a core contact node to the nearest mostly-gas node
  connected to the box edge; enclosed gas is a bubble, a model failure, not an exposed core).
PASS when every gas share above is <= film_tol at every snapshot, no bubble node exists, and the cover stays
above min_cover (below it the run is INVALID: the core is exposed, not a model failure). The start's separation is
reported, and judged only without --separation-exempt.
"""
import argparse
import glob
import importlib.util
import json
import os
import re
import sys

import numpy as np
from scipy import ndimage

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "run3_tests"))
from common3 import C  # noqa: E402
from separation import check_start, run_W  # noqa: E402
from stored_water import design  # noqa: E402


def contract_module(run_folder, checkout=None):
    """The run's generated contract module: from <run>/src/generated, or (the HPC run script does not stage
    src/generated) from --checkout, accepted only when that checkout's model file has the sha256 in gen_info.txt."""
    model = sha = None
    for line in open(os.path.join(run_folder, "gen_info.txt")):
        if line.startswith("model "):
            model = line.split()[1]
        if line.startswith("sha256 "):
            sha = line.split()[1]
    path = os.path.join(run_folder, "src", "generated", f"gen_{model}_contract.py")
    if not os.path.isfile(path) and checkout:
        import hashlib
        mj = os.path.join(checkout, "scripts", "model_development", "codegen", "models", f"{model}.json")
        got = hashlib.sha256(open(mj, "rb").read()).hexdigest()
        if got != sha:
            raise SystemExit(f"{mj}: sha256 {got[:12]} is not the run's model {sha[:12]}")
        path = os.path.join(checkout, "src", "generated", f"gen_{model}_contract.py")
    if not os.path.isfile(path):
        raise SystemExit(f"no contract module for model {model!r} (give --checkout)")
    spec = importlib.util.spec_from_file_location("contract", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def run_params(run_folder, mod):
    par = dict(mod.PARAM_DEFAULT)
    for line in open(os.path.join(run_folder, "gen_info.txt")):
        p = line.split()
        if len(p) >= 3 and p[0] == "param":
            try:
                par[p[1]] = float(p[2])
            except ValueError:
                pass
    return par


def main(argv=None):
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    ap.add_argument("--run-folder", required=True)
    ap.add_argument("--film-tol", type=float, default=0.05)
    ap.add_argument("--min-cover", type=float, default=1e-6)
    ap.add_argument("--separation-exempt", default=None, metavar="REASON")
    ap.add_argument("--checkout", default=None, help="checkout whose model file matches the run's sha256 (gen_info.txt)")
    ap.add_argument("--every", type=int, default=1, help="check every k-th snapshot (the last is always checked)")
    a = ap.parse_args(argv)
    run = a.run_folder
    opts = C.run_opts(run)
    mesh = C.Mesh(opts)
    W = run_W(run)
    Lx, Ly, Nx, Ny = float(opts["-Lx"]), float(opts["-Ly"]), int(opts["-Nx"]), int(opts["-Ny"])
    h = Lx / Nx
    mod = contract_module(run, a.checkout)
    par = run_params(run, mod)
    Bx, _, xq = design(Lx, Nx)
    By, _, yq = design(Ly, Ny)
    aux_names = list(getattr(mod, "AUX", ())) or ["pore_mask"]
    aux = C.read_nodes(os.path.join(run, "aux.dat"), mesh.shape, len(aux_names))
    A = {n: np.squeeze(aux[..., k]) for k, n in enumerate(aux_names)}
    Aq = {n: Bx @ v @ By.T for n, v in A.items()}
    dx = float(np.median(np.diff(mesh.axes[0])))
    dy = float(np.median(np.diff(mesh.axes[1])))
    X, Y = np.squeeze(mesh.X), np.squeeze(mesh.Y)
    ix = np.clip(np.searchsorted(mesh.axes[0], xq), 0, len(mesh.axes[0]) - 1)
    iy = np.clip(np.searchsorted(mesh.axes[1], yq), 0, len(mesh.axes[1]) - 1)

    sols = sorted(glob.glob(os.path.join(run, "sol_*.dat")), key=lambda p: int(re.search(r"(\d+)\.dat$", p).group(1)))
    picks = sols[::max(a.every, 1)]
    if sols and picks[-1] != sols[-1]:
        picks.append(sols[-1])
    rows, why = [], []
    for f in picks:
        u = C.read_nodes(f, mesh.shape, len(mod.FIELDS))
        U = {n: np.squeeze(u[..., k]) for k, n in enumerate(mod.FIELDS)}
        c = C.load_contract(f.replace("sol_", "contract_"), mesh)
        ice, gas = np.squeeze(c["ice_fraction"]), np.squeeze(c["gas_fraction"])
        pore = ice + gas
        grain = pore < 0.5
        share = np.where(pore > 1e-6, ice / np.maximum(pore, 1e-12), 0.0)
        gas_n = (~grain) & (share < 0.5)
        ice_n = (~grain) & (share >= 0.5)
        r = {"snapshot": os.path.basename(f)}
        # core contact, nodes (check_cores.py's measure)
        g = np.pad(pore < 0.05, 1, constant_values=False)
        nb = g[:-2, 1:-1] | g[2:, 1:-1] | g[1:-1, :-2] | g[1:-1, 2:]
        contact = (pore >= 0.95) & nb
        sh = gas[contact] / np.maximum(pore[contact], 1e-12)
        r["core_gas_share_max"] = float(sh.max()) if sh.size else None
        # enclosed gas: mostly-gas regions not reaching the box edge
        lab, n = ndimage.label(gas_n)
        edge = set(np.unique(np.concatenate([lab[0, :], lab[-1, :], lab[:, 0], lab[:, -1]]))) - {0}
        inner = np.isin(lab, [k for k in range(1, n + 1) if k not in edge])
        r["bubble_nodes"] = int(inner.sum())
        r["bubble_gas_share_max"] = float((1 - share[inner]).max()) if inner.any() else 0.0
        # interior ice: ice nodes >= 10 W from any mostly-gas node
        dgas = ndimage.distance_transform_edt(~gas_n, sampling=(dx, dy)) if gas_n.any() else np.full(ice.shape, np.inf)
        deep = ice_n & (dgas >= 10 * W)
        r["interior_gas_share_max"] = float((1 - share[deep]).max()) if deep.any() else None
        # core contact at the Gauss points
        q = {n: Bx @ v @ By.T for n, v in U.items()}
        cq = mod.to_contract(q, Aq, par)
        poreq = cq["ice_fraction"] + cq["gas_fraction"]
        dist = {k: ndimage.distance_transform_edt(~m, sampling=(dx, dy)) for k, m in
                (("grain", grain), ("ice", ice_n))}
        qi = np.ix_(ix, iy)
        at = (dist["grain"][qi] <= 1.5 * h) & (dist["ice"][qi] <= 1.5 * h) & (dgas[qi] >= 10 * W) & (poreq > 1e-3)
        r["core_gas_share_max_qp"] = float((cq["gas_fraction"][at] / poreq[at]).max()) if at.any() else None
        # validity: ice cover over the cores
        outer = gas_n & ~inner     # only gas connected to the box edge exposes a core; enclosed gas is a bubble
        if contact.any() and outer.any():
            from scipy.spatial import cKDTree
            d, _ = cKDTree(np.column_stack([X[outer], Y[outer]])).query(np.column_stack([X[contact], Y[contact]]))
            r["ice_cover_min_m"] = float(d.min())
            if d.min() < a.min_cover:
                why.append(f"{r['snapshot']}: INVALID, the ice cover over a core fell to {d.min():.3g} m")
        for k in ("core_gas_share_max", "interior_gas_share_max", "core_gas_share_max_qp"):
            if r[k] is not None and r[k] > a.film_tol:
                why.append(f"{r['snapshot']}: {k} = {r[k]:.3g} > {a.film_tol}")
        if r["bubble_nodes"]:
            why.append(f"{r['snapshot']}: {r['bubble_nodes']} gas nodes enclosed by ice (a bubble)")
        rows.append(r)
    out = {"run_folder": run, "W": W, "film_tol": a.film_tol, "snapshots_checked": len(rows), "snapshots": rows}
    sep_ok, sep_msg = check_start(run)
    out["separation_at_start"] = sep_msg
    if a.separation_exempt:
        out["separation_exempt"] = a.separation_exempt
    elif not sep_ok:
        why.append("INVALID START (the test, not the model): " + sep_msg)
    ev = C.Evo(run)
    out["t_last_s"] = float(ev.data[-1, ev.time_col()])
    out.update(failures=why, **{"pass": not why})
    print(json.dumps(out))
    return 0 if not why else 1


if __name__ == "__main__":
    sys.exit(main())
