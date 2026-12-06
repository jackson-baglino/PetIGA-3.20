"""Shared helpers for the full-run acceptance tests (numpy only).

Setup side: build the mesh, the grain field psi and an initial state from CONTRACT quantities only, through
the provided write_state.py (its mesh, write_vec and load_contract functions and the model's own
from_contract).

Check side: read a finished run folder through the output contract only:
  contract_NNNNN.dat  4 dofs per node, natural order: ice_fraction, gas_fraction, T [C], rho_v [kg m^-3]
  aux.dat             psi at step 0
  gen_evo.dat         header row '# name name ...', one row per step: domain integrals
  *.opts              the staged options (mesh size, t_final)
Units: SI (m, s, kg), temperature in degrees C as in the contract.

Parameter values below are copied from inputs/parameters.json (made by params_snapshot.py at -20 C,
alpha_c = 1e-3); each check also accepts them as arguments.
"""
import argparse
import glob
import importlib.util
import json
import os
import sys
import re

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))

PAR = {
    "rho_i": 919.0,                     # kg m^-3
    "k_i": 2.29, "k_a": 0.02, "k_g": 1.7,  # W m^-1 K^-1
    "C_i": 1801240.0, "C_a": 1400.004, "C_g": 2436000.0,  # J m^-3 K^-1
    "L_sub": 2.83e6,                    # J kg^-1
    "rho_vs": 0.0008486852771236627,    # kg m^-3 at -20 C
    "D_v": 1.89795430011201e-05,        # m^2 s^-1 at -20 C
    "d0": 1.0151700098076288e-09,       # m
    "beta": 7.333258921749189,          # s m^-1 (beta' = 1/(alpha_c sqrt(kT/2 pi m)))
    "eps": 8.584e-07,                   # m
    "T0_C": -20.0,
}
CONTRACT = ("ice_fraction", "gas_fraction", "T", "rho_v")

# ---------------------------------------------------------------------------------------------- physics
_K = (-0.5865e4, 0.2224e2, 0.1375e-1, -0.3403e-4, 0.2697e-7, 0.6918)


def rho_vs(T_C, rho_air=1.341):
    """Saturation vapor density over flat ice [kg m^-3] at T_C [C]: the solver's RhoVS_I form (pplib.rho_vs).
    At -20 C it returns parameters.json rho_vs exactly (scratch/calc.py)."""
    T = np.asarray(T_C, dtype=float) + 273.15
    Pv = np.exp(_K[0] / T + _K[1] + _K[2] * T + _K[3] * T ** 2 + _K[4] * T ** 3 + _K[5] * np.log(T))
    return rho_air * 0.62 * Pv / (101325.0 - Pv)


def tanh_step(s, s0, w):
    """1 for s << s0, 0 for s >> s0: 0.5 (1 - tanh((s - s0)/(2 w))) (phase-field profile, decay length w)."""
    return 0.5 * (1.0 - np.tanh((np.asarray(s) - s0) / (2.0 * w)))


def layer(s, a, b, w):
    """write_state.py layer(): 1 inside [a, b], 0 outside, tanh edges of width w."""
    return 0.5 * (np.tanh((s - a) / (2.0 * w)) - np.tanh((s - b) / (2.0 * w)))


# ---------------------------------------------------------------------------------------------- mesh / IO
def read_opts_files(paths):
    out = {}
    for p in paths:
        for line in open(p, errors="replace"):
            line = line.split("#", 1)[0].strip()
            if not line.startswith("-"):
                continue
            parts = line.split(None, 1)
            out[parts[0]] = parts[1].strip() if len(parts) > 1 else "1"
    return out


def run_opts(run):
    return read_opts_files(sorted(glob.glob(os.path.join(run, "*.opts"))))


def knots(L, N, p, C):
    inner = np.repeat(np.linspace(0.0, L, N + 1)[1:-1], p - C)
    return np.concatenate([np.zeros(p + 1), inner, np.full(p + 1, L)])


def greville(L, N, p, C):
    U = knots(L, N, p, C)
    n = len(U) - p - 1
    return np.array([U[A + 1:A + p + 1].mean() for A in range(n)])


def basis_integrals(L, N, p, C):
    """Exact integral of each B-spline basis function: (U[A+p+1] - U[A])/(p+1). They sum to L."""
    U = knots(L, N, p, C)
    n = len(U) - p - 1
    return np.array([(U[A + p + 1] - U[A]) / (p + 1) for A in range(n)])


class Mesh:
    """Uniform open-knot patch from the solver options: node (Greville) coordinates and exact basis weights."""

    def __init__(self, opts):
        self.dim = int(float(opts.get("-dim", "2")))
        p, C = int(opts.get("-p", "2")), int(opts.get("-C", "1"))
        self.axes, self.w, self.L = [], [], []
        for c in "xy"[:self.dim]:
            L, N = float(opts[f"-L{c}"]), int(float(opts[f"-N{c}"]))
            self.axes.append(greville(L, N, p, C))
            self.w.append(basis_integrals(L, N, p, C))
            self.L.append(L)
        self.shape = tuple(len(a) for a in self.axes)
        if self.dim == 1:
            self.W = self.w[0]
            self.X = self.axes[0]
        else:
            self.W = np.outer(self.w[0], self.w[1])
            self.X, self.Y = np.meshgrid(self.axes[0], self.axes[1], indexing="ij")

    def integral(self, f):
        """Exact integral of the B-spline field whose control values are f (shape self.shape)."""
        return float(np.sum(self.W * f))


def read_petsc_vec(path):
    with open(path, "rb") as f:
        head = np.fromfile(f, dtype=">i4", count=2)
        if head.size < 2 or head[0] != 1211214:
            raise ValueError(f"{path}: not a PETSc vector")
        return np.fromfile(f, dtype=">f8", count=int(head[1]))


def read_nodes(path, shape, dof):
    """PETSc vector -> array (*shape, dof); natural order, x fastest, the dofs of one node together."""
    data = read_petsc_vec(path)
    n = int(np.prod(shape)) * dof
    if data.size != n:
        raise ValueError(f"{path}: {data.size} values, expected {n} for nodes {shape} x {dof} dofs")
    return np.moveaxis(data.reshape((dof,) + tuple(shape), order="F"), 0, -1)


def snapshots(run):
    files = glob.glob(os.path.join(run, "contract_*.dat"))
    return sorted(files, key=lambda p: int(re.search(r"contract_(\d+)\.dat$", p).group(1)))


def load_contract(path, mesh):
    a = read_nodes(path, mesh.shape, 4)
    return {q: a[..., k] for k, q in enumerate(CONTRACT)}


def load_psi(run, mesh):
    """psi node values from aux.dat (first dof when the aux vector has several)."""
    path = os.path.join(run, "aux.dat")
    data = read_petsc_vec(path)
    dof = data.size // int(np.prod(mesh.shape))
    return read_nodes(path, mesh.shape, dof)[..., 0]


class Evo:
    """gen_evo.dat: header names, the numeric table, and the printed resolution of each entry."""

    def __init__(self, run):
        lines = open(os.path.join(run, "gen_evo.dat"), errors="replace").read().splitlines()
        self.head = lines[0].lstrip("#").split()
        rows, toks = [], []
        for ln in lines[1:]:
            ln = ln.strip()
            if not ln or ln.startswith("#"):
                continue
            t = ln.split()
            try:
                rows.append([float(v) for v in t])
                toks.append(t)
            except ValueError:
                continue
        self.data = np.array(rows, ndmin=2)
        self.toks = toks
        if self.data.shape[1] != len(self.head):
            raise ValueError(f"gen_evo.dat: {self.data.shape[1]} columns, header {self.head}")

    def col(self, include, exclude=()):
        """Index of the unique column whose name contains every string of include and none of exclude."""
        hits = [i for i, h in enumerate(self.head)
                if all(s in h for s in include) and not any(s in h for s in exclude)]
        if len(hits) != 1:
            raise KeyError(f"gen_evo.dat: {len(hits)} columns match {include} (not {exclude}); header {self.head}")
        return hits[0]

    def named(self, name):
        if name not in self.head:
            raise KeyError(f"gen_evo.dat: no column {name!r}; header {self.head}")
        return self.head.index(name)

    def time_col(self):
        for n in ("t", "time", "t_s"):
            if n in self.head:
                return self.head.index(n)
        return 1                                    # as example_check_layered.py: column 1 is the time

    def ice_col(self):
        return self.col(["ice_fraction"], ["rho_v", "F1"])

    def gasrho_col(self):
        return self.col(["gas_fraction", "rho_v"], ["F1"])

    def resolution(self, c, row):
        """Half a unit in the last printed digit of entry (row, c)."""
        m = re.fullmatch(r"[+-]?(\d*)\.?(\d*)(?:[eE]([+-]?\d+))?", self.toks[row][c])
        if not m:
            return 0.0
        return 0.5 * 10.0 ** (int(m.group(3) or 0) - len(m.group(2)))


def has_nan(run):
    return [os.path.basename(p) for p in snapshots(run) if not np.all(np.isfinite(read_petsc_vec(p)))]


def linfit(x, y):
    A = np.column_stack([np.asarray(x, float), np.ones(len(x))])
    (m, b), *_ = np.linalg.lstsq(A, np.asarray(y, float), rcond=None)
    return float(m), float(b)


def check_parser(doc):
    ap = argparse.ArgumentParser(description=doc)
    ap.add_argument("--run-folder", required=True)
    return ap


def _conv(v):
    if isinstance(v, np.bool_):
        return bool(v)
    if isinstance(v, np.integer):
        return int(v)
    if isinstance(v, np.floating):
        return float(v)
    if isinstance(v, np.ndarray):
        return [_conv(x) for x in v.tolist()]
    if isinstance(v, (list, tuple)):
        return [_conv(x) for x in v]
    if isinstance(v, dict):
        return {k: _conv(x) for k, x in v.items()}
    return v


def emit(out):
    """Print one JSON object and return the exit code (0 only on pass)."""
    out = _conv(out)
    out["pass"] = bool(out.get("pass", False))
    print(json.dumps(out))
    return 0 if out["pass"] else 1


def incomplete(run):
    """A reason when the run stopped before its -t_final (a truncated run is not graded), else None.
    Added 2026-11-23 by the main session after the blind review of the tests."""
    try:
        t_final = float(run_opts(run).get("-t_final"))
        ev = Evo(run)
        t_end = float(ev.data[-1, ev.time_col()])
    except Exception as e:                          # noqa: BLE001
        return f"cannot tell whether the run finished: {type(e).__name__}: {e}"
    return None if t_end >= 0.999 * t_final else f"run stopped at t = {t_end:.6g} s before t_final = {t_final:.6g} s"


def run_check(fn, argv=None):
    """Run a check main; any exception (missing file, missing column) is a FAIL that carries its message.
    A run that stopped before its t_final is a FAIL too."""
    args = list(argv if argv is not None else sys.argv[1:])
    if "--run-folder" in args:
        why = incomplete(args[args.index("--run-folder") + 1])
        if why:
            return emit({"pass": False, "error": why})
    try:
        return fn(argv)
    except Exception as e:                          # noqa: BLE001
        return emit({"pass": False, "error": f"{type(e).__name__}: {e}"})


# ---------------------------------------------------------------------------------------------- setup side
class Setup:
    """Mesh, psi and initial-state writer for one test, through the checkout's write_state.py."""

    @staticmethod
    def parser(doc=None):
        ap = argparse.ArgumentParser(description=doc)
        ap.add_argument("--project", required=True, help="the build checkout")
        ap.add_argument("--model", default="candidate")
        return ap

    def __init__(self, test_id, geometry, a):
        self.project = os.path.abspath(a.project)
        self.out = os.path.join(self.project, "studies", "full_run", "data", test_id)
        os.makedirs(self.out, exist_ok=True)
        ws_path = os.path.join(self.project, "scripts", "model_development", "codegen", "write_state.py")
        spec = importlib.util.spec_from_file_location("write_state", ws_path)
        self.ws = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(self.ws)
        geo = os.path.join(self.project, "inputs", "geometry", "full_run", geometry + ".opts")
        if not os.path.isfile(geo):                 # not installed yet: the copy beside this file
            geo = os.path.join(HERE, "opts", "geometry", geometry + ".opts")
        self.opts_paths = [p for p in (os.path.join(self.project, "inputs", "solver.opts"), geo)
                           if os.path.isfile(p)]
        self.dim, X = self.ws.mesh_from_opts(self.ws.read_opts(self.opts_paths))
        self.X, self.Y, self.Z = X
        self.shape3 = self.X.shape
        self.mod = self.ws.load_contract(os.path.join(self.project, "src", "generated",
                                                      f"gen_{a.model}_contract.py"))

    def aux_dict(self, psi):
        aux = {n: np.full(self.shape3, float(v)) for n, v in getattr(self.mod, "AUX_DEFAULT", {}).items()}
        # the grain geometry field: 'psi' (run 2's models) or 'pore_mask' (run 3's, codegen GEOMETRY_NAMES); before
        # 2026-12-01 only 'psi' was filled, so a run-3 model read pore_mask = 1 (no grain) in every run-2 setup,
        # including the codegen step's Jacobian test
        for g in ("psi", "pore_mask"):
            if g in getattr(self.mod, "AUX", ()):
                aux[g] = np.broadcast_to(psi, self.shape3).astype(float)
        return aux

    def write_psi(self, psi, name="psi.dat"):
        """Write the aux vector: psi, plus the model's default for any other aux name (in mod.AUX order)."""
        psi = np.broadcast_to(np.asarray(psi, dtype=float), self.shape3)
        names = list(getattr(self.mod, "AUX", ())) or ["psi"]
        aux = self.aux_dict(psi)
        arr = np.stack([psi if n in ("psi", "pore_mask") else np.broadcast_to(aux[n], self.shape3) for n in names],
                       axis=-1)
        path = os.path.join(self.out, name)
        self.ws.write_vec(path, arr)
        print(f"wrote {path}: psi range [{psi.min():.4g}, {psi.max():.4g}], aux names {names}")
        return path

    def write_state(self, psi, ice, T, rho_v, name="state.dat", par=None):
        """Initial state from contract quantities; gas_fraction = psi - ice_fraction."""
        psi = np.broadcast_to(np.asarray(psi, dtype=float), self.shape3)
        ice = np.broadcast_to(np.asarray(ice, dtype=float), self.shape3)
        c = {"ice_fraction": ice * 1.0, "gas_fraction": psi - ice,
             "T": np.broadcast_to(np.asarray(T, dtype=float), self.shape3) * 1.0,
             "rho_v": np.broadcast_to(np.asarray(rho_v, dtype=float), self.shape3) * 1.0}
        u = self.mod.from_contract(c, self.aux_dict(psi), par or {"temp0": PAR["T0_C"]},
                                   x=self.X, y=self.Y, z=self.Z)
        st = np.stack([np.broadcast_to(np.asarray(u[f], dtype=float), self.shape3) for f in self.mod.FIELDS],
                      axis=-1)
        if not np.all(np.isfinite(st)):
            raise SystemExit("from_contract returned non-finite values")
        path = os.path.join(self.out, name)
        self.ws.write_vec(path, st)
        print(f"wrote {path}: model {self.mod.NAME}, fields {self.mod.FIELDS}, nodes {self.shape3}")
        return path
