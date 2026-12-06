import re
import sympy as sp
from sympy.parsing.sympy_parser import parse_expr

txt = open("scratch/result.txt").read().strip()
funcs = ["S_g", "pore_mask", "w_wt", "sig_g", "a_r", "lam_s", "kap", "phi_e", "phi", "dphi_e", "a_s", "f_ice", "f_gas",
         "m_t", "rho_v", "C_v", "e_t", "T_K", "k_v", "G_n", "J_x", "J_y", "J_z", "D_v", "dm_dt", "de_dt", "F_wet",
         "tau_phi", "G_lim", "f_dw", "lam_c", "g_tl", "U_s", "g_b", "I_c", "u_c", "phi_b", "rho_vc", "T_c"]
syms = ["x", "y", "z", "t", "delta_w", "delta_a", "rho_i", "c_i", "C_g", "c_r", "rho_r", "T_0", "L_sub", "k_i", "k_a",
        "k_r", "W", "theta", "T_off"]
ns = {f: sp.Function(f) for f in funcs}
ns.update({s: sp.Symbol(s) for s in syms})
ns.update({"Min": sp.Min, "Max": sp.Max, "sqrt": sp.sqrt, "cos": sp.cos, "Derivative": sp.Derivative})
e = parse_expr(txt, local_dict=ns, evaluate=False)
print("parsed tuple of", len(e), "equations")
toks = set(re.findall(r"[A-Za-z_][A-Za-z_0-9]*", txt))
print("unknown names:", sorted(toks - set(ns)))
