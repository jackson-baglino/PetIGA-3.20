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
