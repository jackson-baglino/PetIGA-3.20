"""Helpers for the acceptance tests of run 3's model (studies/run3_tests), on top of studies/full_run/tests/common.py.

What differs from run 2's tests, and why:
- the grain geometry is the aux field pore_mask: the gridded data, 1 in the pore space and 0 in a grain (run 3's
  model smooths it itself); setups write it sharp, sampled at the nodes;
- the saturation vapor density is the ideal-gas law of the model's inputs, rho_vs = m_w P_vs(T)/(k_B T), with
  P_vs from the fit in parameters.json (user_selected_laws: Moure & Fu 2024 Eq. 8 and SI Table S2), not the old
  solver's fixed-air-density form, which is 4 % high at -20 C against it;
- run 3's model has no value for the run conditions and resolution lengths: each test sets alpha_c, theta and
  the mesh spacing h_m, and the model's rules give W = xi_g = h_m and ell_s = sqrt(h_m R_gmin) (run3_S107.json).
Every number here is read from workflows/model-development/goal/parameters.json or the model file, or stated
with its source.
"""
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "studies", "full_run", "tests"))
import common as C  # noqa: E402  (run 2's helpers: Mesh, Evo, contract loaders, Setup, emit, run_check)

PARAMS = json.load(open(os.path.join(ROOT, "workflows", "model-development", "goal", "parameters.json")))


def pval(key):
    for group in PARAMS.values():
        if isinstance(group, dict) and key in group and isinstance(group[key], dict):
            return group[key]["value"]
    raise KeyError(key)


M_W, K_B = pval("m_w"), pval("k_B")
KP = [pval(f"k_p{i}") for i in range(6)]
R_GMIN = 2.5e-6         # m, run3_S107.json param R_gmin (smallest grain radius the model's bounds assume, S091)

PAR3 = {
    "rho_i": pval("rho_i"),
    "C_i": pval("rho_i") * pval("c_i"),
    "C_r": pval("rho_r") * pval("c_r"),
    # pore air: ideal gas at 1 atm, as the model computes it (C_g = p M_a c_a / (N_A k_B T0), S038)
    "C_a_at": lambda T_K: pval("pressure") * pval("M_a") * pval("c_a") / (pval("N_A") * K_B * T_K),
    "L_sub": pval("L_sub"),
}


def p_vs(T_C):
    """Vapor pressure over flat ice [Pa], parameters.json user_selected_laws (T in K inside)."""
    T = np.asarray(T_C, dtype=float) + 273.15
    return np.exp(KP[0] / T + KP[1] + KP[2] * T + KP[3] * T ** 2 + KP[4] * T ** 3 + KP[5] * np.log(T))


def rho_vs(T_C):
    """Saturation vapor density over flat ice [kg m^-3]: ideal gas, rho_vs = m_w P_vs / (k_B T)."""
    T = np.asarray(T_C, dtype=float) + 273.15
    return M_W * p_vs(T_C) / (K_B * T)


def resolution_flags(h, alpha_c=1e-3, theta_deg=90.0):
    """The -gen_ options run 3's model needs: run conditions and its resolution lengths for mesh spacing h."""
    return ["-gen_alpha_c", repr(alpha_c), "-gen_theta", repr(math.radians(theta_deg)), "-gen_h_m", repr(h),
            "-gen_W", repr(h), "-gen_xi_g", repr(h), "-gen_ell_s", repr(math.sqrt(h * R_GMIN))]


def interface_profile(s, s0, W):
    """Ice fraction across a flat interface of run 3's model: phi_0 = (1 - tanh(eta / sqrt 2)) / 2, eta = (s - s0)/W
    (S041 step S3), as the setups' initial ice."""
    return 0.5 * (1.0 - np.tanh((np.asarray(s) - s0) / (math.sqrt(2.0) * W)))


def bspline_mass_stiffness(L, N, p=2, Cont=1):
    """Exact 1D Galerkin mass and stiffness matrices of the solver's B-spline basis (open uniform knots, degree p,
    continuity Cont), by Gauss quadrature with p + 1 points per element (exact for these products)."""
    from scipy.interpolate import BSpline
    import scipy.sparse as sps
    U = C.knots(L, N, p, Cont)
    n = len(U) - p - 1
    xg, wg = np.polynomial.legendre.leggauss(p + 1)
    edges = np.linspace(0.0, L, N + 1)
    xs = np.concatenate([0.5 * (b - a) * xg + 0.5 * (a + b) for a, b in zip(edges[:-1], edges[1:])])
    ws = np.concatenate([0.5 * (b - a) * wg for a, b in zip(edges[:-1], edges[1:])])
    xs = np.clip(xs, 0.0, L * (1 - 1e-15))
    B = BSpline.design_matrix(xs, U, p).tocsr()
    dB = sps.csr_matrix(np.column_stack([BSpline(U, np.eye(n)[k], p).derivative()(xs) for k in range(n)]))
    Wd = sps.diags(ws)
    return (B.T @ Wd @ B).tocsr(), (dB.T @ Wd @ dB).tocsr()


def consistent_psi_s(mask, Lx, Nx, Ly, Ny, ell):
    """The smoothed geometry run 3's model computes at every step, psi_s - div(ell^2 grad psi_s) = pore_mask with no
    flux at the walls, solved in the solver's own discretization (quadratic B-splines, Galerkin), so an initial
    state starts with psi_s already at its solution (2026-11-29: starting from the sharp mask made psi_s jump at the
    first step, its time derivative fed the water and energy storage terms, and Newton failed at every dt)."""
    import scipy.sparse as sps
    import scipy.sparse.linalg as spla
    Mx, Kx = bspline_mass_stiffness(Lx, Nx)
    My, Ky = bspline_mass_stiffness(Ly, Ny)
    M = sps.kron(Mx, My).tocsc()
    A = (M + ell ** 2 * (sps.kron(Kx, My) + sps.kron(Mx, Ky))).tocsc()
    m = np.asarray(mask, dtype=float).reshape(Mx.shape[0], My.shape[0])
    psi = spla.spsolve(A, M @ m.ravel())
    return psi.reshape(m.shape)


class Setup3(C.Setup):
    """Run 2's Setup with the geometry written as pore_mask."""

    def aux_dict(self, mask):
        aux = {n: np.full(self.shape3, float(v)) for n, v in getattr(self.mod, "AUX_DEFAULT", {}).items()}
        aux["pore_mask"] = np.broadcast_to(mask, self.shape3).astype(float)
        return aux

    def write_mask(self, mask, name="pore_mask.dat"):
        mask = np.broadcast_to(np.asarray(mask, dtype=float), self.shape3)
        names = list(getattr(self.mod, "AUX", ())) or ["pore_mask"]
        aux = self.aux_dict(mask)
        arr = np.stack([np.broadcast_to(aux[n], self.shape3) for n in names], axis=-1)
        path = os.path.join(self.out, name)
        self.ws.write_vec(path, arr)
        print(f"wrote {path}: pore_mask range [{mask.min():.4g}, {mask.max():.4g}], aux names {names}")
        return path


def write_consistent_psi_s(s, path, mask2d, Lx, Nx, Ly, Ny, ell):
    """Replace psi_s in the state file `path` (written by Setup3.write_state) by its smoothed solution
    (consistent_psi_s), as setup_W.py does; returns the psi_s array."""
    if "psi_s" not in s.mod.FIELDS:          # a model without this smoothing field (the agents may change it)
        print(f"model {s.mod.NAME} has no field psi_s; initial state left as its from_contract wrote it")
        return None
    nx, ny = s.shape3[0], s.shape3[1]
    arr = C.read_nodes(path, (nx, ny), len(s.mod.FIELDS))
    psi = consistent_psi_s(mask2d, Lx, Nx, Ly, Ny, ell)
    arr[..., list(s.mod.FIELDS).index("psi_s")] = psi
    s.ws.write_vec(path, arr[:, :, None, :])
    print(f"psi_s replaced by its smoothed solution: range [{psi.min():.4g}, {psi.max():.4g}]")
    return psi


def d0_at(T_C):
    """Capillary length d0 = gamma_iv m_w / (rho_i k_B T) [m] (the brief's definition), parameters.json values."""
    return pval("gamma_iv") * M_W / (pval("rho_i") * K_B * (float(T_C) + 273.15))


def cap_radius(area, theta):
    """Radius of a circular ice cap of the given area (per unit depth) on a flat wall at contact angle theta
    (radians, measured through the ice): area = R^2 (theta - sin theta cos theta)."""
    return math.sqrt(area / (theta - math.sin(theta) * math.cos(theta)))


def stored_series(run_folder, model_path):
    """stored_water.series run in venv_workflows (it needs SymPy, which venv_lunar, the checks' environment, does not
    have and must not gain: requirements.txt is pinned). Returns its rows. 2026-12-05."""
    import subprocess
    py = os.path.join(ROOT, "venv_workflows", "bin", "python")
    out = subprocess.run([py, os.path.join(os.path.dirname(os.path.abspath(__file__)), "stored_water.py"),
                          "--run-folder", run_folder, "--model", model_path], capture_output=True, text=True, check=True)
    return json.loads(out.stdout.strip().splitlines()[-1])["rows"]
