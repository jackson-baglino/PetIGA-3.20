import sys, os
sys.path.insert(0, os.path.dirname(__file__))
import check
check.check_result()
E, Bd, nE = check.build_result()
s = '(' + ', '.join(E + Bd) + ')'
print(len(s))
print(s)
for i, e in enumerate(E + Bd, 1):
    if i > 5:
        print(i, e)
# numeric evaluation of bound entries at the value rule, theta = 20 deg
import math
H = check.H
vals = dict(W=H, h_m=H, xi_g=0.7129 * H, ell_s=check.ELL_S, eps_chi=0.04, R_min=2.5e-6, s_cap=0.5, gamma_iv=0.109, m_w=2.9915e-26,
            rho_i=919.0, k_B=1.380649e-23, T_hi=273.15, U_imax=8.758e-3, eps_q=0.05, ell_T=25e-6, J_k=3.352092604, k_a=0.02, k_i=2.29,
            G_g=3.361208, c_W=1.0, m_ra=3.7532, b_min=5e-6, x_leak=17.486, cos_theta=math.cos(math.radians(20)),
            sin_theta=math.sin(math.radians(20)), eps_c=0.1, ell_c=7e-6, chi_c=2e5, eps_th=math.radians(2), C_Y=0.5848, c_xi=0.7129,
            ell_psi=2 * math.log(100 / 3) * 0.7129 * H, eps_kg=0.05, kappa_gmax=4e5, h_vox=0.0, A_st=0.5054, b_st=0.6801,
            eps_s=math.radians(2), delta_g=H / 2, b_th=1.4419e-6, delta_w=1e-6, delta_max=1e-5, eps_grad=3e-5,
            eps_thg=math.radians(0.1), c_phi=1.566, eps_at=0.05, delta_M=0.0283, b_ice=5e-6, N_f=5, L_x=90e-6, L_y=48e-6, N_u=800000)
import sympy as sp
from sympy.parsing.sympy_parser import parse_expr
for i, b in enumerate(Bd, nE + 1):
    v = parse_expr(b, local_dict={'log': sp.log}).subs(vals)
    print('entry', i, float(v))
