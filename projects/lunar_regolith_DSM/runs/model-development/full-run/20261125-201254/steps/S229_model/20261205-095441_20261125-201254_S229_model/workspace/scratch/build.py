"""Build model.json from inputs/S202_model.json with exactly the S221 and S223 changes,
the S226.Q4 description correction, and the diagnostics named in S223, S225, S226."""
import json, copy

m = json.load(open('inputs/S202_model.json'))
new = copy.deepcopy(m)

MODEL_DESC = (
    "Phase-field model of water ice in the pores of a granular regolith (S229). It is the S202 model with exactly "
    "the S221 and S223 changes; S224, S225 and S226 change no equation and add only diagnostic functions. "
    "EDITS AGAINST S202, each with its source step. "
    "(E1, source S221 S10) the value of eps_c is set equal to delta_a; the form of the grain vapor flux J_c is kept "
    "(S221 A4); the leak bound eps_c <= r_max (l_g - 2 h_m)/L_c is derived in S221 S9 and checked at the coarsest "
    "declared mesh in S223 S19. "
    "(E2, source S223 S10) new function chi_b = Min(1, S_g/delta_w), and the prefactor of the grain-side extension "
    "flux Kphi changes from (1 - S_g) to (1 - chi_b): Kphi vanishes wherever S_g >= delta_w (band and pore), so the "
    "band is a pure smoothed-boundary operator, and in the grain core it is the S202 extension. This removes the "
    "stationary large-angle gas film (S223 S12, S13, S15); no-gas contacts stay exact (S223 S16) and stable "
    "(S223 S14); the Young tensions are exact (S223 S20). "
    "(E3, source S226 S3, S4 and S226.Q4) description correction only: the smallest eigenvalue of the water "
    "conductance divided by D_v is at least Min(delta_a (1 + delta_a)/2, eps_c), because of the B_c bend above "
    "phi = 1 + 3 delta_a/4, not delta_a as S221 S11 stated; no equation changes. "
    "(E4, sources S223 S22, S225 S11, S226 S10) diagnostic functions, which no residual uses: g_w (S223), R_lim and "
    "tau_phi (S225; tau_phi is the existing S202 function under its S202 name), lam_t, lam_n and Theta_w (S226); "
    "lam_n is written with the S202 function N_pr, so no new regularized gradient is defined. "
    "OMITTED DIAGNOSTICS: the time derivative of g_w and phi_w, because no input derivation names or defines them "
    "as functions. "
    "UNCHANGED FROM S202: fields, bounds, test ranges, every other param and function, the four equations except "
    "through Kphi, to_contract and from_contract (the S202 conversion of gridded data). "
    "CONSERVATION: F0 of the water and energy equations is the exact time derivative of the stored water m_t and "
    "energy e_t, and F1 is minus the physical flux J_w and J_e (S200 S5, S223 S18), so both totals are conserved "
    "exactly in a closed sample. "
    "KNOWN LIMITS (S202, unchanged): output-counted water differs from the stored water by delta_a rho_v q_c; the "
    "grain vapor leak through J_c (now bounded by S221 S9, ratio r_b of S221 S10); the contact-angle error set by the "
    "mesh-fixed wall band; pore_mask and the gridded ice fraction used as control values of the p-two spline basis; "
    "discrete overshoot of q_c and phi controls of the order of the S200 S12 runs; backward Euler conserves m_t up "
    "to a term of first order in the time step. "
    "RESOLUTION: W is the only resolution length, W = h_m with one element per W; eps_c, epsilon_d, delta_s, delta_w "
    "and delta_a are dimensionless coefficients and set no mesh spacing."
)
new['description'] = MODEL_DESC

FIELD_DESC = {
    'phi': "ice phase field: one in ice, zero in gas (S107). In the band and in grains it is set by the quasi-static "
           "band equation (S200 S6) and stores nothing (stored ice is q_c). Contract: read back from gas_fraction as "
           "one minus gas_fraction/Max(S_g, delta_w), clamped to the field bounds (S202). grain_value zero (S200 S9).",
    'q_c': "counted ice: ice volume per total volume (S200 S2), fixed by the index-one relation q_c = S_g "
           "Min(Max(phi, 0), 1) with no flux, so q_c lies between zero and S_g (S202). It carries the stored ice, the "
           "heat capacity and the conductivity, and is the output ice fraction. Its test_range lies below that of "
           "phi, the side on which the contract round trip is exact (S202 S7).",
    'rho_v': "vapor density per unit gas volume (S078). In grains it carries no storage (A_v vanishes, S200 S4) and is "
             "fixed by the elliptic grain row with conductance eps_c (1 - S_g) D_v, eps_c from S221. The smallest "
             "eigenvalue of the water conductance divided by D_v is at least Min(delta_a (1 + delta_a)/2, eps_c) "
             "(S226 S4, S226.Q4), positive everywhere. Contract: identity both ways.",
    'T_K': "temperature in kelvin; the contract T is T_K - T_off in degrees C and back T_K = T + T_off.",
}
for f in new['fields']:
    f['description'] = FIELD_DESC[f['name']]

new['aux'][0]['description'] = "grain geometry: one in the pore space, zero in a grain, sampled at the mesh nodes"

PJ = "Source: parameters.json, {}; value equal to it."
SD = "Source: derivation step {} (the number appears there)."
PARAM_DESC = {
    'temp0': "run temperature in degrees C (solver convention); T_0 = temp0 + T_off in kelvin (S107, S135). Source: the solver run temperature (from temp0).",
    'alpha_c': "condensation coefficient, a run condition over the range of parameters.json conditions.condensation_coefficient; enters beta_sub (S087, S135). No value in the file.",
    'theta': "Young contact angle of ice on the grain, in radians, a run condition over the range of parameters.json conditions.contact_angle; enters F_wet (S135, S139). No value in the file.",
    'rho_i': "density of ice. " + PJ.format('ice.rho_i'),
    'k_i': "thermal conductivity of ice. " + PJ.format('ice.k_i'),
    'c_i': "specific heat of ice. " + PJ.format('ice.c_i'),
    'M_a': "molar mass of dry air. " + PJ.format('pore_gas_air.M_a'),
    'k_a': "thermal conductivity of pore air. " + PJ.format('pore_gas_air.k_a'),
    'c_a': "specific heat of air at constant pressure. " + PJ.format('pore_gas_air.c_a'),
    'p_a': "pore gas pressure, one standard atmosphere. " + PJ.format('conditions.pressure'),
    'rho_r': "grain density (basalt). " + PJ.format('regolith.rho_r'),
    'k_r': "grain conductivity (basalt). " + PJ.format('regolith.k_r'),
    'c_r': "grain specific heat (basalt). " + PJ.format('regolith.c_r'),
    'L_sub': "latent heat of sublimation. " + PJ.format('water_vapor_and_phase_change.L_sub'),
    'gamma_iv': "ice-vapor surface energy. " + PJ.format('water_vapor_and_phase_change.gamma_iv'),
    'm_w': "mass of a water molecule. " + PJ.format('water_vapor_and_phase_change.m_w'),
    'k_B': "Boltzmann constant. " + PJ.format('constants.k_B'),
    'N_A': "Avogadro constant. " + PJ.format('constants.N_A'),
    'P_1': "the unit-pressure prefactor of the P_vs law. " + PJ.format('user_selected_laws.vapor_pressure_ice'),
    'T_1': "the unit temperature inside the logarithm of the P_vs law. " + PJ.format('user_selected_laws.vapor_pressure_ice'),
    'k_p0': "P_vs fit coefficient. " + PJ.format('user_selected_laws.k_p0'),
    'k_p1': "P_vs fit coefficient. " + PJ.format('user_selected_laws.k_p1'),
    'k_p2': "P_vs fit coefficient. " + PJ.format('user_selected_laws.k_p2'),
    'k_p3': "P_vs fit coefficient. " + PJ.format('user_selected_laws.k_p3'),
    'k_p4': "P_vs fit coefficient. " + PJ.format('user_selected_laws.k_p4'),
    'k_p5': "P_vs fit coefficient of the logarithm term. " + PJ.format('user_selected_laws.k_p5'),
    'D_wa0': "vapor diffusivity in air at T_wa0 and one atmosphere. " + PJ.format('user_selected_laws.D_wa0'),
    'T_wa0': "reference temperature of the diffusivity law. " + PJ.format('user_selected_laws.T_wa0'),
    'n_wa': "temperature exponent of the diffusivity law. " + PJ.format('user_selected_laws.n_wa'),
    'T_off': "Celsius offset, equal to the T_hi of S087 (S107, S139). " + SD.format('S087'),
    'delta_w': "floor of the phi relaxation weight w_b (S200 S6), of the pore-indicator denominator Max(S_g, delta_w) in the contract maps (S202), and threshold of chi_b (S223 S10). " + SD.format('S087'),
    'delta_a': "gas-factor floor and projector regularization (S087); sets the g_c bend (S177 S3), the N_g and N_pr floors delta_a**2/W**2 (S179 S6), and the eps_c value (S221 S10). " + SD.format('S087'),
    'a_k': "S041 kinetic constant F_hat - K_hat (S087 S1). " + SD.format('S087'),
    'eps_v': "growth-limiter threshold. " + SD.format('S087'),
    'c_g': "prefactor of the tilt derivative g_tl = c_g phi**2 (1 - phi)**2 (S087 S2). " + SD.format('S087'),
    'q_2': "second-power coefficient of the Q fit. " + SD.format('S087'),
    'q_4': "fourth-power coefficient of the Q fit. " + SD.format('S087'),
    'q_6': "sixth-power coefficient of the Q fit. " + SD.format('S087'),
    'q_8': "eighth-power coefficient of the Q fit. " + SD.format('S087'),
    's_cap': "tilt clip and range of the Q fit (S087 S13, W bounds). " + SD.format('S087'),
    'delta_s': "half-width of the C1 smoothing band of the tilt clip in s_bar (S179 S1, S5). Bound: delta_s at most s_cap - lam_c(T_hi) U_imax (S179 S4), so s_bar equals the clip exactly in the W design range; rule delta_s = s_cap/n_rho (S179 S5); s_bar differs from the clip by at most delta_s/4, only near |x_s| = s_cap (S179 S2). " + SD.format('S179'),
    'n_rho': "the divisor in eps_rho (S087 S4). " + SD.format('S087'),
    'R_ref': "largest ice radius whose Gibbs-Thomson shift is resolved, half the sample height. " + SD.format('S087'),
    'h_m': "mesh spacing of the design mesh on the brief's two-dimensional sample (S087 S8, S13); W = h_m with one element per W. " + SD.format('S087'),
    'eps_chi': "allowed (W chi)**2 (S087 S13, W bounds). " + SD.format('S087'),
    'R_min': "smallest ice radius of curvature to be represented (S087 S13, W bounds). " + SD.format('S087'),
    'eps_q': "allowed relative flux error across a gas layer (S087 S13, W bounds). " + SD.format('S087'),
    'ell_T': "thinnest gas layer carrying a heat or vapor flux in a test (S087 S13, W bounds). " + SD.format('S087'),
    'J_k': "ice-air jump coefficient (S042; S087 S13, W bounds). " + SD.format('S087'),
    'G_g': "gas-gradient coefficient of the Gibbs-Thomson temperature offset (S091 S12); enters only the W bound. " + SD.format('S091'),
    'U_imax': "largest interface supersaturation in a simulation (S087 S13, W bounds). " + SD.format('S087'),
    'epsilon_d': "isotropic grain-side stiffness relative to the normal extension stiffness in Kphi (S174 S5); bounds and value derived in S174 S15; since S223 it acts only in the grain core, where chi_b is below one. " + SD.format('S174'),
    'eps_c': "numerical grain vapor conductance weight of J_c = -eps_c (1 - S_g) D_v grad(rho_v T_K)/T_K (S177 S4); not a length, sets no mesh spacing. Value equal to delta_a (S221 S10, edit E1), below the sufficient leak bound r_max (l_g - 2 h_m)/L_c of S221 S9, which holds also at the coarsest declared mesh (S223 S19). With it the water conductance floor is Min(delta_a (1 + delta_a)/2, eps_c) (S226 S4, S226.Q4). " + SD.format('S221'),
    'W': "ice-gas interface width, the only resolution length. Upper bounds: curvature, heat jump, Gibbs-Thomson gas gradient and coupling at T_hi (S087 S13, from S048, S085); lower bound: the mesh rule W >= h. Bounds, value rule and mesh rule unchanged from S202.",
}
for p in new['params']:
    p['description'] = PARAM_DESC[p['name']]

FUNC_DESC = {
    'T_0': "run temperature in kelvin and energy reference (S135, S139)",
    'P_vs': "saturation vapor pressure over flat ice (parameters.json law; S107)",
    'rho_vs': "saturation vapor density over flat ice (S107)",
    'D_v': "vapor diffusivity in air at one atmosphere (parameters.json law; S135)",
    'beta_sub': "Hertz-Knudsen coefficient (brief, surface kinetics; S087)",
    'd_0': "capillary length at the local temperature (brief, Gibbs-Thomson; S087)",
    'C_g': "volumetric heat capacity of pore air at T_0 (S107)",
    'eps_rho': "vapor accuracy target and G_lim floor factor (S087 S4)",
    'a_e': "kinetic constant with the projector shift (S087; S078 S6)",
    'cos_theta': "cosine of the contact angle (S087)",
    'S_g': "local pore indicator, the clamped geometry input (S135 S1, S164)",
    'w_b': "phi relaxation weight of S200 S6: one at S_g = 1, delta_w wherever S_g <= 1 - delta_w, so band and grain phi are quasi-static",
    'v_c': "argument of the g_c bend (S177 S3)",
    'B_c': "C1 bend of S177 S3, B_c = g_c - (1 - phi) (S200 S4); zero on the phi bounds",
    'dB_c': "derivative of B_c with respect to phi (S200 S5)",
    'g_c': "C1 gas-share profile of S177 S3, written with B_c",
    'a_s': "gas share of the pore volume in the pore flux J (S177 S3); its floor is delta_a (1 + delta_a)/2 above phi = 1 + 3 delta_a/4 (S226 S3)",
    'A_v': "vapor storage weight of S200 S4; equals S_g a_s when q_c = S_g phi on the phi bounds; zero in grains",
    'F_wet': "wetting term of the phi equation, in phi itself, unchanged from S202 (S152 S9, S174 S6, S200)",
    'N_g': "regularized squared norm of grad pore_mask, the denominator of the projector of S174 (S179 S6)",
    'P_n': "normal projection coefficient (grad pore_mask . grad phi)/N_g (S200)",
    'chi_b': "core indicator complement of S223 S10 (edit E2): Min(1, S_g/delta_w); one in the band and the pore (S_g >= delta_w), zero in the grain core",
    'Kphi_x': "x component of the grain-side phi flux, prefactor (1 - chi_b) of S223 S10 (edit E2) in place of the S202 (1 - S_g)",
    'Kphi_y': "y component of the grain-side phi flux, prefactor (1 - chi_b) of S223 S10 (edit E2)",
    'Kphi_z': "z component of the grain-side phi flux, prefactor (1 - chi_b) of S223 S10 (edit E2)",
    'N_pr': "regularized squared norm of grad phi (S087 N_pr); also the denominator of r_n in lam_n (S226 S1)",
    'grT_x': "x component of grad(rho_v T_K) (S107)",
    'grT_y': "y component of grad(rho_v T_K) (S107)",
    'grT_z': "z component of grad(rho_v T_K) (S107)",
    'G_n': "projected gradient (S135, S139)",
    'J_x': "x component of the water flux per gas-weighted area; physical pore flux S_g J (S135 S6, S177 S6)",
    'J_y': "y component of J (S135 S6, S177 S6)",
    'J_z': "z component of J (S135 S6, S177 S6)",
    'Jc_x': "x component of the grain vapor flux J_c (S177 S4), weight eps_c of S221; zero where S_g = 1",
    'Jc_y': "y component of the grain vapor flux J_c (S177 S4), weight eps_c of S221",
    'Jc_z': "z component of the grain vapor flux J_c (S177 S4), weight eps_c of S221",
    'Jw_x': "x component of the physical water flux J_w = S_g J + J_c (S200)",
    'Jw_y': "y component of the physical water flux (S200)",
    'Jw_z': "z component of the physical water flux (S200)",
    'k_v': "thermal conductivity from the volume fractions q_c, S_g - q_c and the grain fraction (S200 S4)",
    'C_v': "volumetric heat capacity from the same volume fractions (S200 S4)",
    'lam_c': "coupling constant (S087, S135)",
    'tau_S041': "relaxation time of S041 with a_e (S087, S107)",
    'U_s': "supersaturation (S135)",
    'rho_fl': "floor of the limiter denominator (S087, S135)",
    'G_lim': "growth limiter (S087, S135); non-negative, zero at rest (S225 S1, S3)",
    'x_s': "argument of the smooth tilt form, lam_c U_s (S179 S8)",
    's_bar': "C1 smoothed clipped tilt (S179 S1, S2)",
    'Q_s': "fitted travelling-wave ratio (S087 S3)",
    'tau_phi': "phase-field relaxation time tau_S041/Q_s (S087, S179); also a derived model output, under this S202 name (S225 S11)",
    'f_dw': "double-well derivative (S135)",
    'g_tl': "tilt derivative (S135)",
    'dm_dt': "exact time derivative of the stored water m_t = rho_i q_c + rho_v A_v (S200 S5)",
    'de_dt': "exact time derivative of the stored energy e_t = C_v (T_K - T_0) + L_sub rho_v A_v (S200 S5)",
}

funcs = []
for f in new['functions']:
    name = f['name']
    if name == 'N_g':
        funcs.append(f)
        funcs.append({'name': 'chi_b', 'units': '1', 'expr': 'Min(1, S_g/delta_w)', 'description': ''})
        continue
    if name in ('Kphi_x', 'Kphi_y', 'Kphi_z'):
        c = name[-1]
        f['expr'] = ("W**2*(1 - chi_b)*((1 - epsilon_d)*grad_pore_mask_%s*P_n + epsilon_d*grad_phi_%s)" % (c, c))
    funcs.append(f)

# diagnostics (no residual uses them)
funcs += [
    {'name': 'g_w', 'units': '1/m',
     'expr': '(1 - phi)*sqrt(grad_pore_mask_x**2 + grad_pore_mask_y**2 + grad_pore_mask_z**2)',
     'description': "diagnostic only (S223 S22, edit E4): gas-covered wall density (1 - phi)|grad pore_mask|; its volume integral is the grain-wall area covered by gas, zero for every no-gas contact. No residual uses it."},
    {'name': 'R_lim', 'units': '1', 'expr': 'w_b*tau_phi*G_lim',
     'description': "diagnostic only (S225 S11, edit E4): limiter share of the phi residual; non-negative and zero at rest (S225 S1, S3). No residual uses it."},
    {'name': 'lam_t', 'units': '1', 'expr': 'S_g*a_s + eps_c*(1 - S_g)',
     'description': "diagnostic only (S226 S10, edit E4): eigenvalue of the water conductance divided by D_v for directions tangential to the phi isolines (S226 S2). No residual uses it."},
    {'name': 'lam_n', 'units': '1',
     'expr': 'S_g*(a_s + (1 - a_s)*(grad_phi_x**2 + grad_phi_y**2 + grad_phi_z**2)/N_pr) + eps_c*(1 - S_g)',
     'description': "diagnostic only (S226 S10, edit E4): eigenvalue of the water conductance divided by D_v along grad phi (S226 S2), written with the S202 function N_pr. No residual uses it."},
    {'name': 'Theta_w', 'units': 'K*kg/m**3', 'expr': 'rho_v*T_K',
     'description': "diagnostic only (S226 S10, edit E4): water transport potential rho_v T_K, uniform at every stationary state (S226 S5). No residual uses it."},
]
for f in funcs:
    if f['name'] in FUNC_DESC:
        f['description'] = FUNC_DESC[f['name']]
new['functions'] = funcs

EQ_DESC = {
    'phi': "phase-field equation of S200 S6 with the grain-side extension flux Kphi weighted by (1 - chi_b) (S223 S10, edit E2); phi itself in f_dw, g_tl and F_wet.",
    'q_c': "algebraic index-one relation of S200 S2, with phi clamped to its bounds so that q_c stays between zero and S_g (S202); no flux.",
    'rho_v': "water mass per unit volume: d_t m_t + div J_w = 0, m_t = rho_i q_c + rho_v A_v, J_w = S_g J + J_c; F1 is minus the physical water flux (S200 S5). The conductance floor is Min(delta_a (1 + delta_a)/2, eps_c) with the params delta_a (S087) and eps_c (S221) (S226 S4, S226.Q4), so the rows are uniformly elliptic.",
    'T_K': "energy per unit volume: d_t e_t + div J_e = 0, e_t = C_v (T_K - T_0) + L_sub rho_v A_v, J_e = -k_v grad T_K + L_sub J_w; F1 is minus J_e (S200 S5).",
}
for k, e in new['equations'].items():
    e['description'] = EQ_DESC[k]

for p in new['params']:
    if p['name'] == 'eps_c':
        p['value'] = 1e-05
        p['source'] = 'S221'

json.dump(new, open('model.json', 'w'), indent=1)
print('written; functions:', len(new['functions']), 'params:', len(new['params']))
