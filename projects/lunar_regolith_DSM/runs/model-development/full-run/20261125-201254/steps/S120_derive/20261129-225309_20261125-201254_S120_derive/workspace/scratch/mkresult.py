import json

X = '(x, y, z, t)'
def f(n):
    return n + X

ps, ph, rv, TK = f('psi_s'), f('phi'), f('rho_v'), f('T_K')
pm = 'pore_mask(x, y, z)'
def D(u, v):
    return f'Derivative({u}, {v})'

e = []
e.append(f"{f('D_e')} - D_v({TK})*rho_vs({TK})/(c_v*rho_i)")
e.append(f"{f('tau_e')} - xi_g**2/{f('D_e')}")
e.append(f"{f('chi_e')} - {f('w_wt')}*{f('S_sh')}*Min(Max(1 - {pm}, 0), 1)")
e.append(f"{f('N_psi')} - ({D(ps,'x')}**2 + {D(ps,'y')}**2 + {D(ps,'z')}**2 + delta_a**2/ell_s**2)")
e.append(f"{f('G_e')} - ({D(ps,'x')}*{D(ph,'x')} + {D(ps,'y')}*{D(ph,'y')} + {D(ps,'z')}*{D(ph,'z')})/{f('N_psi')}")
for c in 'xyz':
    e.append(f"{f('F_ex_'+c)} - {f('tau_phi')}*{f('D_e')}*{f('chi_e')}*{f('G_e')}*{D(ps,c)}")
Rphi = (f"{f('w_wt')}*{f('tau_phi')}*({D(ph,'t')} + {f('G_lim')}) + {f('S_sh')}*{f('f_dw')}"
        f" - {f('S_sh')}*lam_c({TK})*{f('g_tl')}*{f('U_s')} - {f('F_wet')}")
for c in 'xyz':
    Rphi += f" - Derivative({f('S_sh')}*W**2*{D(ph,c)} + {f('F_ex_'+c)}, {c})"
e.append(Rphi)
e.append(f"{f('f_ice')} - {f('w_wt')}*{ph}")
e.append(f"{f('f_gas')} - {f('w_wt')}*{f('a_g')}")
e.append(f"{f('m_t')} - (rho_i*{f('f_ice')} + {rv}*{f('f_gas')})")
e.append(f"{f('f_ice')} + {f('f_gas')} - {f('w_wt')}*(1 + delta_a*{ph})")
e.append(f"{f('w_b')} - Min(Max({f('f_ice')} + {f('f_gas')} - delta_a*{f('f_ice')}, delta_w), 1)")
pw = f"({f('w_b')} - delta_w)/(1 - delta_w)"
e.append(f"{f('psi_b')} - ((2*Min({pw}, 1/2))**(1/m_sh)/2 + 1/2 - (2 - 2*Max({pw}, 1/2))**(1/m_sh)/2)")
e.append(f"{f('phi_b')} - Min(Max({f('f_ice')}/{f('w_b')}, 0), 1)")
e.append("k_n/eps_n - c_v")
e.append("c_v - eps_e*a_e*(1 - rho_vs(T_hi)/rho_i)*W**3/(Q_max*xi_g**2*d_0(T_lo))")
e.append("c_v - 2")
expr = '(' + ', '.join(e) + ')'

functions = ['psi_s', 'phi', 'rho_v', 'T_K', 'pore_mask', 'S_sh', 'w_wt', 'a_g', 'tau_phi', 'G_lim', 'f_dw',
             'g_tl', 'U_s', 'lam_c', 'F_wet', 'D_v', 'rho_vs', 'd_0', 'D_e', 'tau_e', 'chi_e', 'N_psi', 'G_e',
             'F_ex_x', 'F_ex_y', 'F_ex_z', 'f_ice', 'f_gas', 'm_t', 'w_b', 'psi_b', 'phi_b']
symbols = ['W', 'xi_g', 'ell_s', 'delta_a', 'delta_w', 'rho_i', 'c_v', 'k_n', 'eps_n', 'eps_e', 'a_e', 'Q_max',
           'T_lo', 'T_hi', 'm_sh']
json.dump({'result_expr': expr, 'names': functions + symbols, 'functions': functions},
          open('scratch/result.json', 'w'), indent=1)
print(expr)
print(len(expr), 'chars,', len(e), 'entries')
