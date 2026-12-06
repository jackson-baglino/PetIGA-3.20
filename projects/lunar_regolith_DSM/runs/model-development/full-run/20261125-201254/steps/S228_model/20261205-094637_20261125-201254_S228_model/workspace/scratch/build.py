"""Build model.json = S202 model + S221, S223 edits + S226 floor correction (descriptions) + diagnostics."""
import json, copy

m = json.load(open('inputs/S202_model.json'))
new = copy.deepcopy(m)

def P(name):
    for p in new['params']:
        if p['name'] == name:
            return p
    raise KeyError(name)

def F(name):
    for f in new['functions']:
        if f['name'] == name:
            return f
    raise KeyError(name)

# ---------------- E1 (S221 S10): eps_c = delta_a = 1e-5 ----------------
p = P('eps_c')
p['value'] = 1e-05
p['source'] = 'S221'
p['description'] = (
    "numerical grain vapor conductance weight of J_c = -eps_c (1 - S_g) D_v grad(rho_v T_K)/T_K (S177 S4); "
    "grain vapor storage is 0 (A_v = 0 in grains, S200 S4). Not a length; sets no mesh spacing. "
    "Value 1e-5 = delta_a (S221 S10). Bound (S221 S9): eps_c <= r_max (l_g - 2h)/L_c with r_max = 1e-3, "
    "l_g = 5 um grain, L_c = 100 um column: 4.65e-5 at h = h_m, 4.46e-5 at the coarsest mesh h = 1.8595e-7 m "
    "allowed by W = h (S223 S19); margin 4.65. Leak ratio r_b = L_c/R_t = 2.15e-4 for a 5 um grain "
    "(l_g = 4.95 um) at every temperature (S221 S7, S8). Rule: eps_c = delta_a, so the smallest vapor "
    "conductance of the model is not lowered (S221 S11). Conductance floor of the water rows (S226 S3, S4, "
    "S226.Q4 correction of S221 S11): lambda_min(M_w) >= S_g Min(a_s, 1) + eps_c (1 - S_g) >= "
    "Min(delta_a (1 + delta_a)/2, eps_c) = 5.0e-6, the value delta_a (1 + delta_a)/2 holding where "
    "phi > 1 + 3 delta_a/4. Source: derivation step S221 (the number appears there)."
)

# ---------------- E2 (S223 S10): extension only in the grain core ----------------
chi_b = {
    "name": "chi_b",
    "units": "1",
    "expr": "Min(1, S_g/delta_w)",
    "description": "core-indicator complement of S223 S10: chi_b = min(1, S_g/delta_w); 1 in band and pore (S_g >= delta_w), 0 in the grain core (S_g = 0). Weights the grain-side extension flux by (1 - chi_b)."
}
idx = [f['name'] for f in new['functions']].index('Kphi_x')
new['functions'].insert(idx, chi_b)
for c in 'xyz':
    f = F('Kphi_' + c)
    f['expr'] = f"W**2*(1 - chi_b)*((1 - epsilon_d)*grad_pore_mask_{c}*P_n + epsilon_d*grad_phi_{c})"
    f['description'] = (f"{c} component of the grain-side phi flux K_phi = W^2 (1 - chi_b)[(1 - epsilon_d) grad P_m P_n + "
                        f"epsilon_d grad phi] (S223 S10): the S202 prefactor 1 - S_g replaced by 1 - chi_b, so K_phi = 0 "
                        f"in band and pore (S_g >= delta_w) and equals the S202 extension in the grain core")

P('delta_w')['description'] = (
    "floor of the phi relaxation weight w_b (S200 S6), of the pore-indicator denominator Max(S_g, delta_w) in the "
    "gas_fraction and phi contract maps (S202), and threshold of chi_b = Min(1, S_g/delta_w) (S223 S10). "
    "Bounds eps_mach/delta_a = 2.2e-11 <= delta_w <= 1e-5 (S087 S6). Source: derivation step S087 (the number appears there).")
P('epsilon_d')['description'] = (
    "isotropic grain-side stiffness relative to the normal extension stiffness in K_phi (S174 S5); since S223 S10 "
    "it acts only where S_g < delta_w. Bounds 100 delta_w = 1e-4 to 0.1 degree sin(20 degrees) = 5.97e-4; value "
    "2.5e-4; angle shift at most 0.042 degrees (S174 S15). Source: derivation step S174 (the number appears there).")

# ---------------- E3 (S226 S3, S4; S226.Q4): conductance floor in descriptions ----------------
F('a_s')['description'] = (
    "gas share of the pore volume in the pore flux J, delta_a + (1 - delta_a) g_c (S177 S3). Range (S226 S3): "
    "a_s in [delta_a, 1] on phi in [0, 1]; its floor is delta_a (1 + delta_a)/2, reached for phi >= 1 + 3 delta_a/4 "
    "(the B_c bend), not delta_a as stated in S221 S11 (S226.Q4)")
F('N_pr')['description'] = "regularized |grad phi|^2 + delta_a^2/W^2 (S087 symbol N_pr); also the denominator of the normal weight r_n of lambda_n (S226 S1)"

# ---------------- lam_c: cite the input step that defines it ----------------
F('lam_c')['description'] = (
    "coupling constant lam_c = I W/d_0 = sqrt(2) W/(6 d_0), with I = int_0^1 sqrt(2) p(1-p) dp = sqrt(2)/6 and "
    "c_g = 30 (defined and derived in S087 S2); depends on the resolution length W and on T_K through d_0. "
    "Largest at T_hi: 37.58 (S179 S3)")

# ---------------- W: derived only in input steps ----------------
w = P('W')
w['resolution']['derived_in'] = ['S087']
w['description'] = (
    "ice-gas interface width, the only resolution length. Upper bounds (S087 S13, result of S087): curvature "
    "sqrt(eps_chi) R_min, heat jump eps_q ell_T/(2 J_k (1 - k_a/k_i)), Gibbs-Thomson gas gradient eps_q ell_T/(2 G_g), "
    "coupling 6 s_cap d_0(T_hi)/(sqrt(2) U_imax) with T_hi = T_off; lower bound and mesh rule W = h (S087 S8). "
    "Value rule W = h_m = 0.15 um, one element per W (600 x 320 elements on 90 x 48 um, 775,376 unknowns, S087). "
    "Upper bound value 1.8595e-7 m (S223 S7). Bounds, value rule and mesh rule unchanged from S202.")

# ---------------- E4: diagnostic-only derived outputs ----------------
D = "DIAGNOSTIC ONLY: derived output, enters no equation and no contract map. "
diag = [
    {"name": "rgm_w", "units": "1/m", "expr": "sqrt(N_g)",
     "description": D + "regularized grain-surface gradient magnitude sqrt(|grad P_m|^2 + delta_a^2/W^2), the square root of the existing N_g (S179 S6); >= delta_a/W > 0, so finite and differentiable everywhere (S227.Q5)"},
    {"name": "g_w", "units": "1/m", "expr": "(1 - phi)*rgm_w",
     "description": D + "gas-covered wall density (1 - phi)|grad P_m| (S223 S22, S224 S8) with the regularized magnitude rgm_w; int g_w dV is the gas-covered grain-wall area plus an offset delta_a/W per unit volume of (1 - phi)"},
    {"name": "g_w_t", "units": "1/(m*s)", "expr": "-phi_t*rgm_w",
     "description": D + "time derivative of g_w, d/dt[(1 - phi) rgm_w] = -phi_t rgm_w (rgm_w is fixed in time); its volume integral is d/dt int g_w dV (S223.Q1, S225.Q3)"},
    {"name": "phi_w", "units": "1/m", "expr": "phi*rgm_w",
     "description": D + "wall phi profile: ice-covered wall density phi |grad P_m| with the regularized magnitude rgm_w (S226.Q1, phi along the wall); phi_w + g_w = rgm_w"},
    {"name": "R_lim", "units": "1", "expr": "w_b*tau_phi*G_lim",
     "description": D + "limiter share of the phi residual, w_b tau_phi G_lim (S224 S8, S225 S11); >= 0, and 0 wherever rho_v >= eps_v rho_vs or phi_t <= 0 (S225 S1)"},
    {"name": "tau_phi_out", "units": "s", "expr": "tau_phi",
     "description": D + "phase-field relaxation time tau_phi = tau_S041/Q_s as an output (S225 S11)"},
    {"name": "lambda_t", "units": "1", "expr": "S_g*a_s + eps_c*(1 - S_g)",
     "description": D + "eigenvalue of the water conductance tensor M_w (J_w = -(D_v/T_K) M_w grad(rho_v T_K)) for directions tangential to the phi isolines (S226 S2, S10)"},
    {"name": "lambda_n", "units": "1",
     "expr": "S_g*(a_s + (1 - a_s)*(grad_phi_x**2 + grad_phi_y**2 + grad_phi_z**2)/N_pr) + eps_c*(1 - S_g)",
     "description": D + "eigenvalue of M_w along grad phi, S_g [a_s + (1 - a_s) r_n] + eps_c (1 - S_g), r_n = |grad phi|^2/N_pr (S226 S2, S10)"},
    {"name": "Theta_w", "units": "K*kg/m**3", "expr": "rho_v*T_K",
     "description": D + "water transport potential rho_v T_K, uniform at every stationary state (S226 S5, S10)"},
    {"name": "T_K_out", "units": "K", "expr": "T_K",
     "description": D + "temperature in kelvin as an output, to locate temperature differences between wall points (S226 S8, S226.Q1)"},
]
new['functions'].extend(diag)

# ---------------- model description ----------------
new['description'] = (
    "Phase-field model of water ice in the pores of a granular regolith: the S202 model with exactly the S221 and "
    "S223 equation changes, the S226 correction of the stated conductance floor, and diagnostic-only derived outputs. "
    "S224, S225 and S226 change no equation (S227.Q1). EDITS AGAINST S202. "
    "(M1, S221 S10) eps_c = delta_a = 1e-5 (was 1e-4): grain vapor leak r_b = 2.15e-4 for a 5 um grain in a 100 um "
    "column at every temperature, below r_max = 1e-3 with margin 4.65 at h_m and still below at the coarsest mesh "
    "h = 1.8595e-7 m (S221 S7-S10, S223 S19). (M2, S223 S10) wall change: the grain-side extension flux K_phi is "
    "weighted by 1 - chi_b, chi_b = Min(1, S_g/delta_w), instead of 1 - S_g: in band and pore the phi operator is a pure "
    "smoothed-boundary operator with normal stiffness S_g W^2, in the grain core K_phi is the S202 extension. This "
    "removes the 140 to 160 degree wall film barrier (S223 S6, S15); no stationary film exists for any band width "
    "(S223 S12); the wet (dry) wall is the unique minimum (S223 S13), linearly stable with mu_min tau_phi >= 2.022 "
    "from 20 to 160 degrees (S223 S14); no gas at an ice-grain contact stays exact (S223 S16); Young's tensions stay "
    "exact (S223 S20); the phi stiffness floor is delta_w W^2 in the sliver 0 < S_g < delta_w (S223 S17). "
    "(M3, S226 S3, S4, S226.Q4) the water conductance floor is Min(delta_a (1 + delta_a)/2, eps_c) = 5.0e-6, with "
    "delta_a (1 + delta_a)/2 for phi > 1 + 3 delta_a/4, not delta_a as S221 S11 stated; no equation changes. "
    "(M4, S223 S22, S224 S8, S225 S11, S226 S10, S227.Q2, Q5) diagnostic-only functions: rgm_w = sqrt(N_g), g_w, g_w_t, "
    "phi_w, R_lim, tau_phi_out, lambda_t, lambda_n, Theta_w, T_K_out; they enter no equation and no contract map. "
    "(M5) lam_c cites its defining input step S087 S2; W derived_in lists only input steps (S087). "
    "KEPT FROM S202: fields phi, q_c, rho_v, T_K; the index-1 relation q_c = S_g Min(Max(phi, 0), 1); w_b of S200 S6; "
    "storage m_t = rho_i q_c + rho_v A_v and energy e_t = C_v (T_K - T_0) + L_sub rho_v A_v with F0 their exact time "
    "derivatives; water flux J_w = S_g J + J_c and energy flux J_e = -k_v grad T_K + L_sub J_w in conservation form, so "
    "int m_t dV and int e_t dV are conserved exactly in a closed sample (S200 S5, S223 S18); the S202 contract maps "
    "both ways (phi read back from gas_fraction, q_c from ice_fraction; grain_value 0 for phi), whose conversion of "
    "gridded data takes q_c from the data and gives no gas at an ice-grain contact (S200 S3), with phi in grain "
    "and band set by the quasi-static band equation along the wall normal (S200 S3, S6; S227.Q3). "
    "KNOWN LIMITS. (L1) water and energy counted through the outputs differ from the stored totals by delta_a rho_v "
    "q_c (times L_sub), at most 5.3e-11 of the ice, 0 in grains (S200 S13). (L2) grain vapor leak through J_c, a "
    "numerical departure from brief 3.4: r_b = 2.15e-4 for a 5 um grain spanning a 100 um column (S221 S7, S10). "
    "(L3) contact-angle error of about 3 degrees from the mesh-fixed wall band was derived for the S202 band stiffness "
    "(S164 L3, S200 S11); the Young tensions stay exact under M2 (S223 S20), the discrete angle in 2D may shift "
    "(S223.Q2). (L4) pore_mask and the gridded ice fraction are used as control values of the p = 2 B-spline basis "
    "(S202 L4). (L5) the continuous relation keeps q_c in [0, S_g] and phi in [0, 1] (S223 S17); discrete phi controls "
    "may leave [0, 1] by about 2e-5 (S200 S12). (L6) backward Euler conserves int m_t up to (1 - delta_a) Delta q_c "
    "Delta rho_v per step, O(Delta t). (L7) a gas pocket sealed from the outer gas by ice touching the wall band "
    "exchanges water only at the delta_a floor (S226 S9). Resolution: W = h_m with one element per W; W is the only "
    "resolution length. eps_c, epsilon_d, delta_s, delta_w and delta_a are dimensionless coefficients declared as "
    "plain value params; they set no mesh spacing."
)

new['equations']['phi']['description'] = (
    "phase-field equation of S223 S10: the S202 equation (S200 S6) with K_phi weighted by 1 - chi_b; phi itself in "
    "f_dw, g_tl and F_wet")
new['equations']['rho_v']['description'] += "; unchanged except eps_c = 1e-5 in J_c (S221 S10)"

json.dump(new, open('model.json', 'w'), indent=1)
print('written model.json with', len(new['functions']), 'functions and', len(new['params']), 'params')
