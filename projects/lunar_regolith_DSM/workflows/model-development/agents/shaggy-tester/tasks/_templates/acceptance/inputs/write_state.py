#!/usr/bin/env python3
"""Write aux (psi) files and initial states for -residual_model generated (numpy only; venv_lunar).

    venv_lunar/bin/python scripts/model_development/codegen/write_state.py aux \
        --opts inputs/solver.opts inputs/geometry/codegen/<geom>.opts \
        --layer y:25e-6:75e-6:1e-6 --out psi.dat
    venv_lunar/bin/python scripts/model_development/codegen/write_state.py state \
        --opts inputs/solver.opts inputs/geometry/codegen/<geom>.opts \
        --contract-py src/generated/gen_<model>_contract.py [--aux psi.dat] \
        --set ice_fraction=0 --set T=-20 --linear T:x:-20.5:-19.5 --par temp0=-20 --out state.dat

File format (what IGAReadVec reads and IGAWriteVec writes): PETSc binary vector, big-endian: int32 1211214,
int32 n, then n float64. Values sit at the control points (nodes) in natural order: x fastest, then y, then z,
with the dofs of one node together. For a B-spline field the node value is not the field value at a point;
setting nodes to f(Greville abscissae) reproduces f to O(h^2), and exactly when f is linear.

The mesh comes from the solver's options (-dim, -Lx/-Ly/-Lz, -Nx/-Ny/-Nz, -p, -C; later files win, as for
the solver) for a uniform non-periodic patch, or from --geom-file (an igakit/PetIGA geometry file, needs
igakit) for any patch. A state is written by evaluating the model's from_contract (the generated
gen_<model>_contract.py) at every node; `-initial_cond <state>` then starts the solver from it (t = 0 and
dt = -delt_t unless -t_start/-dt_start are given: there is no SSA_evo.dat beside a written state).
"""
import argparse
import importlib.util
import re
import sys
from pathlib import Path

import numpy as np

VEC_ID = 1211214


def read_opts(paths):
    """{option: value string} from .opts files, later files winning (comments stripped)."""
    out = {}
    for p in paths:
        for line in Path(p).read_text().splitlines():
            line = line.split("#", 1)[0].strip()
            if not line.startswith("-"):
                continue
            parts = line.split(None, 1)
            out[parts[0]] = parts[1].strip() if len(parts) > 1 else "1"
    return out


def greville(L, N, p, C):
    """Greville abscissae of a uniform open knot vector on [0, L]: N elements, degree p, continuity C."""
    inner = np.repeat(np.linspace(0.0, L, N + 1)[1:-1], p - C)
    U = np.concatenate([np.zeros(p + 1), inner, np.full(p + 1, L)])
    n = len(U) - p - 1
    if p == 0:
        return 0.5 * (U[:-1] + U[1:])
    return np.array([U[A + 1:A + p + 1].mean() for A in range(n)])


def mesh_from_opts(opts):
    """Node coordinates [x, y, z] as arrays of shape (nx, ny, nz) for a uniform patch."""
    if opts.get("-geom_file"):
        raise SystemExit("this mesh uses -geom_file: pass --geom-file instead of --opts")
    if int(float(opts.get("-periodic", "0"))) == 1:
        raise SystemExit("periodic axes are not supported here (node positions differ); use -periodic 0")
    dim = int(opts.get("-dim", "2"))
    p, C = int(opts.get("-p", "2")), int(opts.get("-C", "1"))
    axes = []
    for d, c in enumerate("xyz"):
        if d < dim:
            axes.append(greville(float(opts[f"-L{c}"]), int(opts[f"-N{c}"]), p, C))
        else:
            axes.append(np.zeros(1))
    X, Y, Z = np.meshgrid(*axes, indexing="ij")
    return dim, [X, Y, Z]


def mesh_from_geom(path):
    from igakit.io import PetIGA
    nrb = PetIGA().read(path)
    pts = nrb.points                      # (nx[, ny[, nz]], 3)
    dim = nrb.dim
    shape = pts.shape[:-1] + (1,) * (3 - dim)
    return dim, [pts[..., m].reshape(shape) for m in range(3)]


def write_vec(path, arr):
    """arr: (nx, ny, nz, dof) node values -> PETSc binary vector in natural order."""
    a = np.asarray(arr, dtype=float)
    flat = np.moveaxis(a, -1, 0).ravel(order="F")
    with open(path, "wb") as f:
        np.asarray([VEC_ID, flat.size], dtype=">i4").tofile(f)
        flat.astype(">f8").tofile(f)


def read_vec(path, shape3, dof):
    """Inverse of write_vec for a known node grid shape (nx, ny, nz)."""
    with open(path, "rb") as f:
        head = np.fromfile(f, dtype=">i4", count=2)
        if head[0] != VEC_ID:
            raise ValueError(f"{path}: not a PETSc vector")
        data = np.fromfile(f, dtype=">f8", count=int(head[1]))
    n = int(np.prod(shape3)) * dof
    if data.size != n:
        raise ValueError(f"{path}: {data.size} values, expected {n} for grid {shape3} x {dof}")
    return np.moveaxis(data.reshape((dof,) + tuple(shape3), order="F"), 0, -1)


def layer(s, a, b, w):
    """1 inside [a, b], 0 outside, with tanh edges: 0.5 (tanh((s - a)/(2w)) - tanh((s - b)/(2w)))."""
    return 0.5 * (np.tanh((s - a) / (2.0 * w)) - np.tanh((s - b) / (2.0 * w)))


def load_contract(path):
    spec = importlib.util.spec_from_file_location("gen_contract", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _kv(items, what):
    out = {}
    for it in items or []:
        if "=" not in it:
            raise SystemExit(f"{what} {it!r}: expected name=value")
        k, v = it.split("=", 1)
        out[k.strip()] = float(v)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    ap.add_argument("kind", choices=["aux", "state"])
    ap.add_argument("--opts", nargs="+", help="solver.opts and geometry .opts (later wins)")
    ap.add_argument("--geom-file", help="igakit/PetIGA geometry file instead of --opts")
    ap.add_argument("--out", required=True)
    ap.add_argument("--layer", action="append", help="aux: axis:a:b:w adds a pore layer [a, b] (psi), width w")
    ap.add_argument("--base", type=float, default=0.0, help="aux: psi outside every layer (default 0)")
    ap.add_argument("--contract-py", help="state: the generated gen_<model>_contract.py")
    ap.add_argument("--aux", help="state: aux file (default: the model's aux defaults)")
    ap.add_argument("--set", action="append", help="state: contract value, e.g. T=-20 (gas_fraction defaults "
                                                    "to psi, ice_fraction to 0, rho_v to 0)")
    ap.add_argument("--linear", action="append", help="state: q:axis:v0:v1, contract q linear from v0 at the "
                                                       "low face to v1 at the high face")
    ap.add_argument("--par", action="append", help="state: model param, e.g. temp0=-20")
    a = ap.parse_args(argv)

    if a.geom_file:
        dim, X = mesh_from_geom(a.geom_file)
    elif a.opts:
        dim, X = mesh_from_opts(read_opts(a.opts))
    else:
        raise SystemExit("give --opts or --geom-file")
    shape3 = X[0].shape

    if a.kind == "aux":
        psi = np.full(shape3, a.base)
        for spec in a.layer or []:
            m = re.fullmatch(r"([xyz]):([^:]+):([^:]+):([^:]+)", spec)
            if not m:
                raise SystemExit(f"--layer {spec!r}: expected axis:a:b:w")
            ax = "xyz".index(m.group(1))
            psi = psi + (1.0 - a.base) * layer(X[ax], float(m.group(2)), float(m.group(3)), float(m.group(4)))
        write_vec(a.out, psi[..., None])
        print(f"wrote {a.out}: psi on {shape3} nodes, range [{psi.min():.6g}, {psi.max():.6g}], "
              f"mean {psi.mean():.6g}")
        return 0

    mod = load_contract(a.contract_py)
    aux = {}
    if a.aux:
        arr = read_vec(a.aux, shape3, len(mod.AUX))
        aux = {n: arr[..., k] for k, n in enumerate(mod.AUX)}
    else:
        aux = {n: np.full(shape3, v) for n, v in mod.AUX_DEFAULT.items()}
    c = {"ice_fraction": np.zeros(shape3), "gas_fraction": aux.get("psi", np.ones(shape3)) * 1.0,
         "T": np.zeros(shape3), "rho_v": np.zeros(shape3)}
    for k, v in _kv(a.set, "--set").items():
        if k not in c:
            raise SystemExit(f"--set {k}: not a contract quantity {tuple(c)}")
        c[k] = np.full(shape3, v)
    for spec in a.linear or []:
        q, ax, v0, v1 = spec.split(":")
        i = "xyz".index(ax)
        s = X[i]
        c[q] = float(v0) + (float(v1) - float(v0)) * (s - s.min()) / (s.max() - s.min())
    u = mod.from_contract(c, aux, _kv(a.par, "--par"), x=X[0], y=X[1], z=X[2])
    state = np.stack([np.broadcast_to(np.asarray(u[f], dtype=float), shape3) for f in mod.FIELDS], axis=-1)
    write_vec(a.out, state)
    print(f"wrote {a.out}: model {mod.NAME} (sha256 {mod.SHA256[:12]}), fields {mod.FIELDS} on {shape3} nodes")
    return 0


if __name__ == "__main__":
    sys.exit(main())
