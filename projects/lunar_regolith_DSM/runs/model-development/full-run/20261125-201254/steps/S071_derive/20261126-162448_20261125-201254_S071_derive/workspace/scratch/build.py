import json
F = "(x, y, z, t)"
phi = "phi" + F; rv = "rho_v" + F; T = "T" + F; pt = "phi_t" + F; ps = "psi_s" + F
S = "S_sh(%s)" % ps
w = "(delta_w + (1 - delta_w)*%s)" % S
ag = "a_g(%s)" % phi
gn = "(Derivative(%s, x)**2 + Derivative(%s, y)**2 + Derivative(%s, z)**2)**(1/2)" % (phi, phi, phi)
C = "(c_i*rho_i*%s*%s + C_g*%s*(1 - %s) + c_r*rho_r*(1 - %s))" % (w, phi, w, phi, w)
k = "(k_i*%s*%s + k_a*%s*(1 - %s) + k_r*(1 - %s))" % (w, phi, w, phi, w)


def J(c):
    return "(W*a_at*(rho_i - %s)*%s*sigma_v(%s, %s)*Derivative(%s, %s)/%s - %s*D_v(%s)*Derivative(%s*%s, %s)/%s)" % (
        rv, pt, rv, T, phi, c, gn, ag, T, T, rv, c, T)


R_ag = "%s - (delta_a + (1 - delta_a)*Min(Max(1 - %s, 0), 1))" % (ag, phi)
R_m = "-Derivative(%s*(rho_i*%s + %s*%s), t)" % (w, phi, ag, rv) + "".join(
    " - Derivative(%s*%s, %s)" % (S, J(c), c) for c in "xyz")
R_e = "-Derivative(%s*(%s - T_0) + L_sub*%s*%s*%s, t)" % (C, T, w, ag, rv) + "".join(
    " - Derivative(-%s*Derivative(%s, %s) + L_sub*%s*%s, %s)" % (k, T, c, S, J(c), c) for c in "xyz")
fi = "f_i" + F; fg = "f_g" + F; fr = "f_r" + F
psw = "((%s + %s - delta_w)/(1 - delta_w))" % (fi, fg)
rels = [
    R_ag, R_m, R_e,
    "ell_kmax - 2.506628274631*(m_w/(k_B*T_hi))**(1/2)*D_v(T_hi)/alpha_cmin",
    "delta_a - eps_leak*(ell_p - 2**(1/2)*W*ln_ida)/(ell_p + 2*ell_kmax)",
    "eps_mach*rho_i/rho_vs(T_lo) - delta_a",
    "eps_rho - 0.01*gamma_iv*m_w/(rho_i*k_B*T_0*R_ref)",
    "f_th - (eps_chi/15)**(1/3)",
    "err_rho(%s) - eps_rho*Min(1, f_th/%s)" % (phi, ag),
    "dm_def - %s*(1 - delta_a)*dphi_n*drho_n" % w,
    "tau_acc - eps_m*rho_i*f_s/((1 - delta_a)*t_r*r_v*P_def)",
    "tau_ro - eps_mach*t_r/eps_m",
    "tau_m - Max(tau_acc, tau_ro)",
    "E_past - eps_m*tau_ro/tau_acc",
    "eta_ceil - rho_vmax/rho_i",
    "f_s - M_0/(rho_i*V_p)",
    "%s - (2*Min(Max(%s, 0), 1/2))**m_sh*(1 - (2 - 2*Max(Min(%s, 1), 1/2))**m_sh/2)" % (S, ps, ps),
    "%s - %s*%s" % (fi, w, phi),
    "%s - %s*(1 - %s)" % (fg, w, phi),
    "%s - (1 - %s)" % (fr, w),
    "%s - ((2*Min(%s, 1/2))**(1/m_sh)/2 + 1/2 - (2 - 2*Max(%s, 1/2))**(1/m_sh)/2)" % (ps, psw, psw),
    "%s - %s/(%s + %s)" % (phi, fi, fi, fg),
    "phi_0(x, y, z) - Min(1, f_ice0(x, y, z)/%s)" % w,
    "V_loss - (1 - delta_w)*xi_g*A_c/2",
]
expr = "(" + ", ".join(rels) + ")"
functions = ["phi", "rho_v", "T", "phi_t", "psi_s", "S_sh", "a_g", "sigma_v", "D_v", "rho_vs", "err_rho",
             "f_i", "f_g", "f_r", "phi_0", "f_ice0"]
consts = ["delta_w", "delta_a", "rho_i", "W", "a_at", "T_0", "L_sub", "c_i", "C_g", "c_r", "rho_r", "k_i", "k_a", "k_r",
          "ell_kmax", "m_w", "k_B", "T_hi", "alpha_cmin", "eps_leak", "ell_p", "eps_mach", "T_lo", "eps_rho", "gamma_iv",
          "R_ref", "f_th", "eps_chi", "dm_def", "dphi_n", "drho_n", "tau_acc", "eps_m", "f_s", "t_r", "r_v", "P_def",
          "tau_ro", "tau_m", "E_past", "eta_ceil", "rho_vmax", "M_0", "V_p", "m_sh", "V_loss", "xi_g", "A_c", "ln_ida"]
json.dump({"expr": expr, "functions": functions, "declared": functions + consts}, open("scratch/answer_expr.json", "w"), indent=1)
print(expr)
