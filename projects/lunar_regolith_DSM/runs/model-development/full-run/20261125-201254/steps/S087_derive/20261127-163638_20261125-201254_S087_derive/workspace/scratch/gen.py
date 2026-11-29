import json
X = '(x, y, z, t)'
def F(n):
    return n + X
def D(e, v):
    return 'Derivative(%s, %s)' % (e, v)
ph, ps, rv, T = F('phi'), F('psi_s'), F('rho_v'), F('T')
w, ag, Ssh = F('w_wt'), F('a_g'), F('S_sh')
rT = rv + '*' + T
c = 'Min(Max(%s, 0), 1/2)' % ps
d = 'Max(Min(%s, 1), 1/2)' % ps
E = []
# ---- (A) numbers
E += ['n_rho - 100',
      'R_ref - L_y/2',
      'eps_rho - gamma_iv*m_w/(n_rho*rho_i*k_B*T_0*R_ref)',
      'c_g - 30',
      'delta_w - 1/10**6',
      'delta_a - 1/10**5',
      'a_k - (0.4901291 + 0.0637712)',
      'eps_v - 1/1000',
      'q_2 - 1.9582', 'q_4 + 7.5986', 'q_6 - 24.7965', 'q_8 + 34.8477']
# ---- (C) mesh and value rules
E += ['h_m - L_x/600',
      'W - h_m', 'xi_g - h_m', 'delta_g - h_m/2',
      'ell_s - (2*delta_g/kappa_gmax)**(1/2)', 'm_sh - ell_s/xi_g', 'x_leak - 15.614']
# ---- (B) functions
E += [Ssh + ' - (2*%s)**m_sh*(1 - (2 - 2*%s)**m_sh/2)' % (c, d),
      F('dS_sh') + ' - m_sh*((2*%s)**(m_sh - 1) + (2 - 2*%s)**(m_sh - 1) - 1)' % (c, d),
      F('gpsi_n') + ' - (%s**2*(%s**2 + %s**2 + %s**2) + delta_a**2/W**2)**(1/2)' % (F('dS_sh'), D(ps, 'x'), D(ps, 'y'), D(ps, 'z')),
      F('F_wet') + ' - 2**(1/2)*W*cos_theta*%s*(1 - %s)*%s' % (ph, ph, F('gpsi_n')),
      w + ' - (delta_w + (1 - delta_w)*%s)' % Ssh,
      ag + ' - (delta_a + (1 - delta_a)*Min(Max(1 - %s, 0), 1))' % ph,
      F('N_pr') + ' - (%s**2 + %s**2 + %s**2 + delta_a**2/W**2)' % (D(ph, 'x'), D(ph, 'y'), D(ph, 'z')),
      F('G_n') + ' - (%s)/%s' % (' + '.join('%s*%s' % (D(ph, v), D(rT, v)) for v in 'xyz'), F('N_pr'))]
for v in 'xyz':
    E.append(F('J_' + v) + ' + D_v(%s)*(%s*%s + (1 - %s)*%s*%s)/%s' % (T, ag, D(rT, v), ag, D(ph, v), F('G_n'), T))
E += [F('k_v') + ' - (k_i*%s*%s + k_a*%s*(1 - %s) + k_r*(1 - %s))' % (w, ph, w, ph, w),
      F('C_v') + ' - (c_i*rho_i*%s*%s + C_g*%s*(1 - %s) + c_r*rho_r*(1 - %s))' % (w, ph, w, ph, w),
      F('lam_c') + ' - 2**(1/2)*W*rho_i*k_B*%s/(6*gamma_iv*m_w)' % T,
      F('tau_S041') + ' - W**2*rho_i*k_B*%s*(rho_i*beta_sub(%s) + a_e*(rho_i - rho_vs(%s))*W/D_v(%s))/(rho_vs(%s)*gamma_iv*m_w)' % (T, T, T, T, T),
      F('s_bar') + ' - Min(Max(%s*(%s/rho_vs(%s) - 1), -s_cap), s_cap)' % (F('lam_c'), rv, T),
      F('Q_s') + ' - (1 + q_2*%s**2 + q_4*%s**4 + q_6*%s**6 + q_8*%s**8)' % ((F('s_bar'),) * 4),
      F('tau_phi') + ' - %s/%s' % (F('tau_S041'), F('Q_s')),
      'a_e - (a_k - 0.7853982*delta_a)',
      F('m_t') + ' - %s*(rho_i*%s + %s*%s)' % (w, ph, ag, rv),
      F('C_v_t') + ' - %s*(%s - T_0)' % (F('C_v'), T),
      F('e_t') + ' - (%s + L_sub*%s*%s*%s)' % (F('C_v_t'), w, ag, rv),
      F('f_i') + ' - %s*%s' % (w, ph), F('f_g') + ' - %s*(1 - %s)' % (w, ph), F('f_r') + ' - (1 - %s)' % w,
      F('p_w') + ' - (%s + %s - delta_w)/(1 - delta_w)' % (F('f_i'), F('f_g')),
      'phi_0(x, y, z) - Min(1, f_ice0(x, y, z)/%s)' % w,
      'ln_t - 17.6160', 'c_t - 2**(1/2)*W*ln_t']
# ---- error bounds (equalities defining the error figures)
E += ['e_sh - ell_s**2*kappa_gmax/2',
      'e_wet - delta_a*n_rho*R_ref/W',
      'e_pin - (2 + xi_g*chi_c)*delta_w',
      'r_leak - delta_a*(ell_p + 2*ell_kmax)/(ell_p - c_t)',
      'da_e - 0.7853982*delta_a',
      'e_kW - 2*J_k*(1 - k_a/k_i)*W/ell_T', 'e_kxi - 2*m_ra*xi_g/ell_T',
      'e_chi - W**2/R_min**2', 'e_Q - 0.00038',
      'e_loss - xi_g/(2*b_i)', 'e_wall - d_0(T_lo)/xi_g',
      'e_neg - 1.266*eps_rho*d_0(T_lo)/(eps_v*ell_kmin)']
n_eq = len(E)
# ---- bounds (<= 0)
E += ['N_f*(L_x/h_m + 2)*(L_y/h_m + 2) - N_u',
      '100 - n_rho', 'n_rho - d_0(T_lo)*rho_vs(T_lo)/(R_ref*eps_mach*rho_i)',
      'delta_w - 1/10**5', 'eps_mach/delta_a - delta_w',
      'delta_a - eps_leak*(ell_p - c_t)/(ell_p + 2*ell_kmax)', 'eps_mach*rho_i/rho_vs(T_lo) - delta_a', 'delta_a - W/(n_rho*R_ref)',
      'eps_rho - eps_v', 'eps_v - 1 + eps_chi**(1/2)*d_0(T_lo)/W',
      'W - eps_chi**(1/2)*R_min', 'W - 6*s_cap*d_0(T_hi)/(2**(1/2)*U_imax)',
      'W - eps_q*ell_T/(2*J_k*(1 - k_a/k_i))', 'W - eps_q*ell_T/(2*G_g)',
      'h_m - xi_g', 'xi_g - eps_q*ell_T/(2*m_ra)', 'xi_g - b_min/x_leak',
      'xi_g - (eps_c*ell_c*sin_theta - 0.4901291*W)/(cos_theta**2)**(1/2)',
      '0.2235172*cos_theta**2*W**2*chi_c/(eps_th*sin_theta) - xi_g',
      'xi_g - eps_th*sin_theta*ell_c/C_Y', 'xi_g - eps_kg/kappa_gmax',
      'h_m - ell_s', 'xi_g - ell_s', '0.7471*h_m - ell_s',
      'ell_s - (2*delta_g/kappa_gmax)**(1/2)', 'b_th(ell_s, delta_g) - b_min']
s = '(' + ', '.join(E) + ')'
open('scratch/result.txt', 'w').write(s)
print('entries', len(E), 'equalities', n_eq, 'bounds', len(E) - n_eq, 'chars', len(s))
for i, e in enumerate(E):
    if i in (0, 12, 18, n_eq):
        print('index', i + 1, ':', e[:60])
