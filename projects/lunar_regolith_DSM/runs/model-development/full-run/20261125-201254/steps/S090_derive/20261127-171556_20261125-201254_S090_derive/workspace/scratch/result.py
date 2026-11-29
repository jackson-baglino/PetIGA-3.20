"""Builds the result tuple string of this step (S090)."""
X = "(x, y, z, t)"
F = lambda n: n + X
phi, rho, T, psi = F("phi"), F("rho_v"), F("T"), F("psi_s")
w, ag, S, dS = F("w_wt"), F("a_g"), F("S_sh"), F("dS_sh")
Cv, mt, Ct, et = F("C_v"), F("m_t"), F("C_v_t"), F("e_t")
wdt, dag, Hg = F("w_dt"), F("da_g"), F("H_g")
dm, dC, de = F("dm_dt"), F("dC_dt"), F("de_dt")
kv = F("k_v")
Jx, Jy, Jz = F("J_x"), F("J_y"), F("J_z")
D = lambda f, v="t": f"Derivative({f}, {v})"

EQ = [
    # ---- group A: storage arguments (S087, unchanged) ----
    f"{w} - (delta_w + (1 - delta_w)*{S})",
    f"{ag} - (delta_a + (1 - delta_a)*Min(Max(1 - {phi}, 0), 1))",
    f"{Cv} - (c_i*rho_i*{w}*{phi} + C_g*{w}*(1 - {phi}) + c_r*rho_r*(1 - {w}))",
    f"{mt} - {w}*(rho_i*{phi} + {ag}*{rho})",
    f"{Ct} - {Cv}*({T} - T_0)",
    f"{et} - ({Ct} + L_sub*{w}*{ag}*{rho})",
    # ---- group A: exact time derivatives ----
    f"{D(psi)}",
    f"{wdt} - (1 - delta_w)*{dS}*{D(psi)}",
    f"{Hg}*{D(phi)} + Derivative(Min(Max(1 - {phi}, 0), 1), t)",
    f"{dag} + (1 - delta_a)*{Hg}*{D(phi)}",
    f"{dm} - ({wdt}*(rho_i*{phi} + {ag}*{rho}) + {w}*(rho_i*{D(phi)} + {ag}*{D(rho)} + {rho}*{dag}))",
    f"{dC} - ({Cv}*{D(T)} + ({T} - T_0)*({wdt}*(c_i*rho_i*{phi} + C_g*(1 - {phi}) - c_r*rho_r) + {w}*(c_i*rho_i - C_g)*{D(phi)}))",
    f"{de} - ({dC} + L_sub*({wdt}*{ag}*{rho} + {w}*{rho}*{dag} + {w}*{ag}*{D(rho)}))",
    f"{dm} - {D(mt)}",
    f"{dC} - {D(Ct)}",
    f"{de} - {D(et)}",
    # ---- group A: balances with the exact derivatives, latent-heat identity ----
    f"{dm} + {D(S+'*'+Jx, 'x')} + {D(S+'*'+Jy, 'y')} + {D(S+'*'+Jz, 'z')}",
    f"{de} + {D('L_sub*'+S+'*'+Jx+' - '+kv+'*'+D(T,'x'), 'x')} + {D('L_sub*'+S+'*'+Jy+' - '+kv+'*'+D(T,'y'), 'y')} + {D('L_sub*'+S+'*'+Jz+' - '+kv+'*'+D(T,'z'), 'z')}",
    f"{de} - L_sub*{dm} - ({dC} - L_sub*rho_i*({w}*{D(phi)} + {phi}*{wdt}))",
    # ---- group B: derived numbers, closed forms ----
    "C_g - c_a*p_a*M_a/(N_A*k_B*T_0)",
    "R_ref - L_y/2",
    "n_rho - 100",
    "eps_rho - gamma_iv*m_w/(rho_i*k_B*T_0*n_rho*R_ref)",
    "c_g - 30",
    "F_hat - log(2)/2**(1/2)",
    "K_hat - (log(2) - 47/60)/2**(1/2)",
    "a_k - (F_hat - K_hat)",
    "a_e - (a_k - pi*delta_a/4)",
    "delta_w - 1/10**6",
    "delta_a - 1/10**5",
    "eps_v - 1/50",
    "q_2 - 1.9582",
    "q_4 + 7.5986",
    "q_6 - 24.7965",
    "q_8 + 34.8477",
    "s_cap - 1/2",
    "Q_cap - (1 + q_2*s_cap**2 + q_4*s_cap**4 + q_6*s_cap**6 + q_8*s_cap**8)",
    "h_m - L_x/600",
    "W - h_m",
    "xi_g - h_m",
    "kappa_gmax - 1/R_gmin",
    "delta_g - h_m/2",
    "ell_s - (2*delta_g/kappa_gmax)**(1/2)",
    "m_sh - ell_s/xi_g",
    "B_m - 1.31818",
    "x_leak*2**(m_sh - 1)*exp(-x_leak/2)/(m_sh*B_m) - eps_leak",
    "ell_leak - x_leak*xi_g",
    "ell_thin - (2*delta_g - ell_s*log(exp(delta_g/ell_s) - 1))",
    "J_k - log(k_i/k_a)/2**(1/2)",
    "G_g - (47/60 + I_kap)/2**(1/2)",
    "I_kap - 3.97013264",
    "m_ra - (log((k_a + k_r)/(2*k_a)) + k_a*log((k_a + k_r)/(2*k_r))/k_r)",
    "c_ang - (pi**2 - 6)*log(2)/12",
    "eps_mach - 2**(-52)",
    "ln_t - log(2**(1/2)/delta_a**(3/2))",
    "c_t - 2**(1/2)*W*ln_t",
    "ell_kmax - (2*pi*m_w/(k_B*T_hi))**(1/2)*D_v(T_hi)/alpha_cmin",
    "ell_kmin - (2*pi*m_w/(k_B*T_lo))**(1/2)*D_v(T_lo)",
    # ---- group B: ranges (each entry <= 0) ----
    "100 - n_rho",
    "n_rho - d_0(T_lo)*rho_vs(T_lo)/(R_ref*eps_mach*rho_i)",
    "delta_w - 1/10**5",
    "eps_mach/delta_a - delta_w",
    "delta_a - eps_leak*(ell_p - c_t)/(ell_p + 2*ell_kmax)",
    "delta_a - W/(n_rho*R_ref)",
    "eps_mach*rho_i/rho_vs(T_lo) - delta_a",
    "Q_cap*d_0(T_lo)/ell_kmin - eps_v",
    "eps_v - (1 - eps_chi**(1/2)*d_0(T_lo)/W)",
    "xi_g - ell_s",
    "ell_leak - b_min",
    "ell_thin - b_min",
    "W - eps_q*ell_T/(2*J_k*(1 - k_a/k_i))",
    "W - eps_q*ell_T/(2*G_g)",
    "xi_g - eps_q*ell_T/(2*m_ra)",
    "c_ang*cos_theta**2*W**2*chi_c/(eps_th*sin_theta) - xi_g",
]
N_EQ_ZERO = len(EQ) - 16
RESULT = "(" + ", ".join(EQ) + ")"

if __name__ == "__main__":
    print(len(EQ), N_EQ_ZERO, len(RESULT))
