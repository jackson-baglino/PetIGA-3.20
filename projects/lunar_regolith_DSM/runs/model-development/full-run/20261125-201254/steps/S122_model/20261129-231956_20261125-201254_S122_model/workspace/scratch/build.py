"""Build model.json from inputs/S107_model.json with only the S120 changes and corrected provenance."""
import json, copy

m = json.load(open('inputs/S107_model.json'))
m = copy.deepcopy(m)

# ---------------------------------------------------------------- provenance
SRC = {
    'T_off': ('S103', 'Celsius offset 273.15 K, equal to T_hi (S103 symbol T_off)'),
    'delta_w': ('S087', 'storage-weight floor 1e-6 (S087 S6)'),
    'delta_a': ('S087', 'gas-factor floor and projector regularization 1e-5 (S087 S7)'),
    'a_k': ('S087', 'kinetic constant F_hat - K_hat = 0.5539003 (S087 S1)'),
    'eps_v': ('S087', 'growth-limiter threshold 1e-3 (S087 S5)'),
    'c_g': ('S087', 'the 30 of g_tl = c_g phi^2 (1-phi)^2 (S087 S2)'),
    'q_2': ('S087', 's^2 coefficient of the Q fit (S087 S3)'),
    'q_4': ('S087', 's^4 coefficient of the Q fit (S087 S3)'),
    'q_6': ('S087', 's^6 coefficient of the Q fit (S087 S3)'),
    'q_8': ('S087', 's^8 coefficient of the Q fit (S087 S3)'),
    's_cap': ('S049', 'tilt clip and range of the Q fit, 0.5 (S049 S5)'),
    'n_rho': ('S087', 'the 100 in eps_rho (S087 S4)'),
    'R_ref': ('S087', 'largest ice radius whose Gibbs-Thomson shift is resolved, L_y/2 = 24 um (S087 S4)'),
    'h_m': ('S087', 'mesh spacing L_x/600 = 0.15 um, 600 x 320 square elements on 90 x 48 um; the minimum over the resolution lengths (S087 S8)'),
    'R_gmin': ('S091', 'smallest grain radius 2.5 um; kappa_gmax = 1/R_gmin (S091)'),
    'eps_chi': ('S048', 'allowed (W chi)^2 thin-interface error of Gibbs-Thomson, 0.04 (S048)'),
    'R_min': ('S048', 'smallest ice radius of curvature to be represented, 2.5 um (S048)'),
    'eps_q': ('S048', 'allowed relative heat or vapor flux error across a gas layer, 0.05 (S048)'),
    'ell_T': ('S085', 'thinnest gas layer carrying a heat or vapor flux in a test, 25 um (S085)'),
    'J_k': ('S048', 'ice-air jump coefficient ln(k_i/k_a)/sqrt(2) = 3.352 (S048, from S042)'),
    'G_g': ('S091', 'gas-gradient coefficient 3.36120802 (S091)'),
    'U_imax': ('S049', 'largest interface supersaturation in a simulation, 0.008 (S049)'),
    'm_ra': ('S091', 'grain-air interface-resistance coefficient 3.75318304 (S091)'),
    'b_min': ('S048', 'thinnest grain, neck or pore throat, 5 um (S048)'),
    'x_leak': ('S087', 'root of the S049 S9 leak law at m = 4.0825: 15.614 (S087 S14)'),
    'chi_c': ('S048', 'ice-surface curvature at a contact line, 2e5 1/m (S048)'),
    'ell_st': ('S091', 'thin-feature upper bound on ell_s, 1.598 um (S091)'),
    'ell_sl': ('S091', 'leak upper bound on ell_s, 2.508 um (S091)'),
    'p_fl': ('S103', 'denominator floor of a back map, 1e-30 (S103)'),
}
for p in m['params']:
    if p['name'] in SRC:
        p['source'], p['description'] = SRC[p['name']]

# new param: the declared rate factor of the extension (S120 S10-S12)
m['params'].append({
    'name': 'c_v',
    'units': '1',
    'description': ('declared rate factor of the normal-extension flux (S120 S4, S10-S12): tau_e = c_v rho_i xi_g^2/(D_v rho_vs). '
                    'Derived bounds k_n/eps_n <= c_v <= eps_e a_e (1 - rho_vs(T_hi)/rho_i) W^3/(Q_max xi_g^2 d_0(T_lo)), '
                    'i.e. 1.264 <= c_v <= 4.933 at W = xi_g, with k_n = 0.3161, eps_n = 1/4, eps_e = 0.1, Q_max = 1.26596, '
                    'T_lo = 193.15 K, T_hi = 273.15 K; both bounds are free of T and alpha_c. Value rule: c_v = 2 for every condition. '
                    'Mesh rule: none of its own; the extension length is xi_g (already a resolution length, 1 element), and xi_g cancels in D_e = xi_g^2/tau_e (S120 S12).'),
    'value': 2.0,
    'source': 'S120',
})

# ---------------------------------------------------------------- functions
F = m['functions']
names = [f['name'] for f in F]
def idx(n):
    return names.index(n)

# remove phi_c (unused once f_ice takes the unclamped phi, S120 S13)
F = [f for f in F if f['name'] != 'phi_c']
names = [f['name'] for f in F]

for f in F:
    if f['name'] == 'f_ice':
        f['expr'] = 'w_wt*phi'
        f['description'] = 'contract ice fraction w phi, unclamped phi (S120 S13)'
    if f['name'] == 'f_gas':
        f['expr'] = 'w_wt*a_g'
        f['description'] = ('contract gas fraction w a_g with the a_g floor (S120 S13). Volume excess f_ice + f_gas - w = delta_a w phi <= delta_a = 1e-5; '
                            'water excess: the floored gas under ice carries delta_a rho_v, at most delta_a rho_vs(T_hi)/rho_i = 5.3e-11 of the ice water')
    if f['name'] == 'dm_c':
        f['description'] = 'stored minus contract water mass; identically 0 with f_ice = w phi and f_gas = w a_g (S120 S13)'

new_after_tau = [
    {'name': 'D_e', 'units': 'm**2/s', 'expr': 'D_v*rho_vs/(c_v*rho_i)',
     'description': 'extension diffusivity, the vapor-limited deposition diffusivity (S120 S4)'},
    {'name': 'tau_e', 'units': 's', 'expr': 'xi_g**2/D_e',
     'description': 'extension time over one wall width xi_g (S120 S4, S12); declares the rate, not used in a residual'},
    {'name': 'chi_e', 'units': '1', 'expr': 'w_wt*S_sh*Min(Max(1 - pore_mask, 0), 1)',
     'description': 'grain weight of the extension; 0 wherever pore_mask = 1 (S120 S3)'},
    {'name': 'N_psi', 'units': '1/m**2', 'expr': 'grad_psi_s_x**2 + grad_psi_s_y**2 + grad_psi_s_z**2 + delta_a**2/ell_s**2',
     'description': 'regularized |grad psi_s|^2 (S120 S2)'},
    {'name': 'G_e', 'units': '1', 'expr': '(grad_psi_s_x*grad_phi_x + grad_psi_s_y*grad_phi_y + grad_psi_s_z*grad_phi_z)/N_psi',
     'description': 'normal projection grad psi_s . grad phi / N_psi (S120 S2)'},
    {'name': 'F_ex_x', 'units': 'm', 'expr': 'tau_phi*D_e*chi_e*G_e*grad_psi_s_x',
     'description': 'x component of the normal-extension flux in F1 of phi (S120 S4)'},
    {'name': 'F_ex_y', 'units': 'm', 'expr': 'tau_phi*D_e*chi_e*G_e*grad_psi_s_y',
     'description': 'y component of the normal-extension flux in F1 of phi (S120 S4)'},
    {'name': 'F_ex_z', 'units': 'm', 'expr': 'tau_phi*D_e*chi_e*G_e*grad_psi_s_z',
     'description': 'z component of the normal-extension flux in F1 of phi (S120 S4)'},
]
i = names.index('tau_phi') + 1
F = F[:i] + new_after_tau + F[i:]
m['functions'] = F

# ---------------------------------------------------------------- equations
m['equations']['phi'] = {
    'F0': 'w_wt*tau_phi*(phi_t + G_lim) + S_sh*f_dw - S_sh*lam_c*g_tl*U_s - F_wet',
    'F1': ['S_sh*W**2*grad_phi_x + F_ex_x',
           'S_sh*W**2*grad_phi_y + F_ex_y',
           'S_sh*W**2*grad_phi_z + F_ex_z'],
    'description': ('phase-field equation R_phi with the divergence-form normal extension F_ex in F1 (S120 S4); '
                    'no relaxation or signed-distance term. F_ex = 0 wherever pore_mask = 1, so the pore equation is that of S107 (S120 S7).'),
}

# ---------------------------------------------------------------- contract
SM = '((2*Min(Max(psi_s, 0), 1/2))**(ell_s/xi_g)*(1 - (2 - 2*Max(Min(psi_s, 1), 1/2))**(ell_s/xi_g)/2))'
WW = f'(delta_w + (1 - delta_w)*{SM})'
AG = '(delta_a + (1 - delta_a)*Min(Max(1 - phi, 0), 1))'
m['to_contract'] = {
    'ice_fraction': f'{WW}*phi',
    'gas_fraction': f'{WW}*{AG}',
    'T': 'T_K - T_off',
    'rho_v': 'rho_v',
}
WB = 'Min(Max(ice_fraction + gas_fraction - delta_a*ice_fraction, delta_w), 1)'
PB = f'(({WB}) - delta_w)/(1 - delta_w)'
m['from_contract'] = {
    'psi_s': f'(2*Min({PB}, 1/2))**(xi_g/ell_s)/2 + 1/2 - (2 - 2*Max({PB}, 1/2))**(xi_g/ell_s)/2',
    'phi': f'Min(Max(ice_fraction/({WB}), 0), 1)',
    'rho_v': 'rho_v',
    'T_K': 'T + T_off',
}
gv = {'psi_s': 0, 'phi': 0, 'rho_v': 'rho_v', 'T_K': 'T + T_off'}
for f in m['fields']:
    f['grain_value'] = gv[f['name']]
    if f['name'] == 'phi':
        f['description'] = ('ice phase field: 1 in ice, 0 in gas; in the grain-side wall layer the pore-edge value carried along the grain normal by F_ex; '
                            'deep in a grain it keeps its mapped value 0 (S120)')
    if f['name'] == 'rho_v':
        f['description'] = 'vapor density per unit gas volume (S078); in a grain it keeps its contract value (S120 S8)'
    if f['name'] == 'T_K':
        f['description'] = 'temperature in kelvin (the contract T is T_K - T_off, in degrees C); defined in grains too'

# ---------------------------------------------------------------- description
S120Q2 = json.load(open('inputs/S120_answer.json'))['questions'][1]['text']
S120Q3 = json.load(open('inputs/S120_answer.json'))['questions'][2]['text']
m['description'] = (
    'Phase-field model of water ice in the pores of a granular regolith: the S107 model (S078 equations, S087 values, S091 time derivatives, S103 contract) '
    'with the S120 changes. Notes: '
    '(1) Normal extension (S120): F1 of phi adds F_ex = tau_phi D_e chi_e G_e grad psi_s, a divergence-form normal diffusion acting only where pore_mask < 1; '
    'D_e = D_v rho_vs/(c_v rho_i), rate factor c_v = 2 within its derived bounds [1.264, 4.933] (param c_v); its length is xi_g (resolution length, 1 element per xi_g); '
    'no relaxation or signed-distance terms; rho_v, T_K and psi_s equations unchanged, so water and energy are conserved exactly (S120 S8). '
    '(2) Contract (S120 S13/S14): f_ice = w phi (unclamped), f_gas = w a_g; the contract water rho_i f_ice + rho_v f_gas equals the stored water m_t identically. '
    'Stated excesses: volume f_ice + f_gas - w = delta_a w phi <= delta_a = 1e-5 from the a_g floor; water carried by the floored gas under ice <= delta_a rho_vs(T_hi)/rho_i = 5.3e-11 of the ice water. '
    'Back maps: w_b = min(max(f_ice + f_gas - delta_a f_ice, delta_w), 1), psi_s = S_m^-1((w_b - delta_w)/(1 - delta_w)), phi = min(max(f_ice/w_b, 0), 1); grain values psi_s = 0, phi = 0, rho_v = contract rho_v, T_K = T + T_off. '
    '(3) Kept from S107: the a_g floor, G_lim, F_wet, the energy storage e_t and flux, and every Gibbs-Thomson term. '
    '(4) psi_s snap at t = 0 (S103 S13) and the left-out xi_g bounds of S087.Q1 (test-geometry minimums), as in S107. H_g = 1 in dm_dt and de_dt per S091.Q2. '
    '(5) Known numerical property: the stiffness ratio tau_phi D_e/W^2 = tau_phi/tau_e at W = xi_g is about 1e5 to 1e6 at alpha_c = 1e-4 '
    '(3.7e5 at -80 C, 5.7e5 at -40 C, 8.2e5 at 0 C with Q = 1; worst at 0 C), 10 times lower per decade of alpha_c, about 1e2 at alpha_c = 1;the grain-side rows of R_phi are stiff, fine for implicit stepping; '
    'F_ex depends on rho_v and T_K through tau_phi and D_e. '
    '(6) Hypotheses, all unconfirmed: '
    'H1 (S120.Q2): ' + S120Q2 + ' '
    'H2 (S120.Q3): ' + S120Q3 + ' '
    'H3 (S121.Q1 answer): TEXT NOT AVAILABLE IN THE INPUTS OF THIS STEP (S122); to be inserted in full.'
)

json.dump(m, open('model.json', 'w'), indent=1)
print('written; params', len(m['params']), 'functions', len(m['functions']))
