"""Build model.json from S180_model.json with the S200 edits and the S202 contract repair."""
import json

old = json.load(open('inputs/S180_model.json'))
oldf = {f['name']: f for f in old['functions']}
oldp = {p['name']: p for p in old['params']}

SG = 'Min(Max(pore_mask, 0), 1)'
ICE = f'Min(Max(q_c, 0), {SG})'

PJ = {  # parameters.json locations
    'rho_i': 'ice.rho_i', 'k_i': 'ice.k_i', 'c_i': 'ice.c_i', 'M_a': 'pore_gas_air.M_a',
    'k_a': 'pore_gas_air.k_a', 'c_a': 'pore_gas_air.c_a', 'p_a': 'conditions.pressure',
    'rho_r': 'regolith.rho_r', 'k_r': 'regolith.k_r', 'c_r': 'regolith.c_r',
    'L_sub': 'water_vapor_and_phase_change.L_sub', 'gamma_iv': 'water_vapor_and_phase_change.gamma_iv',
    'm_w': 'water_vapor_and_phase_change.m_w', 'k_B': 'constants.k_B', 'N_A': 'constants.N_A',
    'P_1': 'user_selected_laws.vapor_pressure_ice (the 1 Pa prefactor)',
    'T_1': 'user_selected_laws.vapor_pressure_ice (the 1 K in ln(T/1 K))',
    'k_p0': 'user_selected_laws.k_p0', 'k_p1': 'user_selected_laws.k_p1', 'k_p2': 'user_selected_laws.k_p2',
    'k_p3': 'user_selected_laws.k_p3', 'k_p4': 'user_selected_laws.k_p4', 'k_p5': 'user_selected_laws.k_p5',
    'D_wa0': 'user_selected_laws.D_wa0', 'T_wa0': 'user_selected_laws.T_wa0', 'n_wa': 'user_selected_laws.n_wa',
}

params = []
for p in old['params']:
    q = dict(p)
    n = q['name']
    d = q.get('description', '')
    if n in PJ:
        base = d.split(' (parameters.json')[0]
        q['description'] = f"{base}. Source: parameters.json, {PJ[n]}; value equal to it."
    elif 'source' in q:
        q['description'] = d.rstrip('.') + f". Source: derivation step {q['source']} (the number appears there)."
    elif 'from' in q:
        q['description'] = d + '. Source: the solver run temperature (from temp0).'
    elif 'condition' in q:
        q['description'] = d + '. Source: run condition set per simulation; no value in the file.'
    if n == 'delta_w':
        q['description'] = ("floor of the phi relaxation weight w_b (S200 S6) and of the pore-indicator denominator "
                            "Max(S_g, delta_w) in the gas_fraction and phi contract maps (S202). Source: derivation step S087 (the number appears there).")
    if n == 'eps_c':
        q['description'] = ("numerical grain vapor conductance weight of J_c = -eps_c (1 - S_g) D_v grad(rho_v T_K)/T_K "
                            "(S177 S4); since S200 S4 it no longer weights any grain vapor storage (A_v = 0 in grains), "
                            "so the grain rho_v rows are elliptic with conductance eps_c (1 - S_g) D_v > 0 (S200 S13). "
                            "Not a length; sets no mesh spacing. Upper bound eps_hi(l) = eps_q l/(1 - eps_q (1 - l)) "
                            "= 2.92e-3 at l = 5/90 (S177 S11); rule: 1e-4 (S177 S13), kept by S200 S15. Leak r_b = "
                            "eps_c/(l + eps_c (1 - l)) = 1.8e-3 for a 5 um grain in series in 90 um, 1.8e-4 for 50 um. "
                            "Source: derivation step S177 (the number appears there).")
    params.append(q)

F = []
def fn(name, units, expr, desc):
    F.append({'name': name, 'units': units, 'expr': expr, 'description': desc})
def keep(name, desc=None):
    f = dict(oldf[name])
    if desc:
        f['description'] = desc
    F.append(f)

for n in ['T_0', 'P_vs', 'rho_vs', 'D_v', 'beta_sub', 'd_0', 'C_g', 'eps_rho', 'a_e', 'cos_theta', 'S_g']:
    keep(n)
fn('w_b', '1', 'delta_w + (1 - delta_w)*Max(0, 1 - (1 - S_g)/delta_w)',
   'phi relaxation weight of S200 S6, replacing the S180 w_wt: 1 at S_g = 1, delta_w wherever S_g <= 1 - delta_w, '
   'so band and grain phi are quasi-static; w_b <= delta_w + (1 - delta_w) S_g pointwise')
keep('v_c')
fn('B_c', '1', 'Min(Max(v_c, 0), delta_a/2)**2/delta_a + Max(v_c - delta_a/2, 0)',
   'C1 bend of S177 S3, B_c = g_c - (1 - phi) (S200 S4); 0 for phi <= 1 + delta_a/4, so 0 on the phi bounds [0, 1]')
fn('dB_c', '1', 'Min(Max(v_c, 0), delta_a/2)/(delta_a/2)',
   'B_c\' = d B_c/d phi (S200 S5); 0 for phi <= 1 + delta_a/4, 1 for phi >= 1 + 3 delta_a/4')
fn('g_c', '1', '1 - phi + B_c', 'C1 gas-share profile of S177 S3, written with B_c (identical to the S180 g_c)')
keep('a_s', 'gas share of the pore volume in the pore flux J, delta_a + (1 - delta_a) g_c (S177 S3; S180 unchanged)')
fn('A_v', '1', 'S_g - (1 - delta_a)*(q_c - S_g*B_c)',
   'vapor storage weight of S200 S4: S_g - (1 - delta_a)(q_c - S_g B_c); equals S_g a_s when q_c = S_g phi on [0, 1]; '
   '0 in grains (grain vapor storage removed, S200 S4)')
keep('F_wet', 'wetting term of the phi equation, in phi itself, unchanged from S164 and S180 (S152 S9, S174 S6, S200 A4)')
keep('N_g')
fn('P_n', '1', '(grad_pore_mask_x*grad_phi_x + grad_pore_mask_y*grad_phi_y + grad_pore_mask_z*grad_phi_z)/N_g',
   'normal projection coefficient (grad pore_mask . grad phi)/N_g, so that P grad phi = grad pore_mask P_n (S200 symbol P_n)')
for c in 'xyz':
    fn(f'Kphi_{c}', 'm', f'W**2*(1 - S_g)*((1 - epsilon_d)*grad_pore_mask_{c}*P_n + epsilon_d*grad_phi_{c})',
       f'{c} component of the grain-side phi flux K_g grad phi (S174 S5, S179 S7), written with P_n (S200); identical to the S180 Kphi_{c}')
keep('N_pr')
for c in 'xyz':
    keep(f'grT_{c}')
keep('G_n')
for c in 'xyz':
    keep(f'J_{c}')
for c in 'xyz':
    keep(f'Jc_{c}', f'{c} component of the grain vapor flux J_c = -eps_c (1 - S_g) D_v grad(rho_v T_K)/T_K (S177 S4, kept by S200 S4); 0 where S_g = 1')
for c in 'xyz':
    fn(f'Jw_{c}', 'kg/(m**2*s)', f'S_g*J_{c} + Jc_{c}',
       f'{c} component of the physical water flux J_w = S_g J + J_c (S200)')
fn('k_v', 'W/(m*K)', 'k_i*q_c + k_a*(S_g - q_c) + k_r*(1 - S_g)',
   'thermal conductivity from the volume fractions q_c, S_g - q_c, 1 - S_g (S200 S4); no time derivative')
fn('C_v', 'J/(m**3*K)', 'c_i*rho_i*q_c + C_g*(S_g - q_c) + c_r*rho_r*(1 - S_g)',
   'volumetric heat capacity from the same volume fractions (S200 S4)')
for n in ['lam_c', 'tau_S041', 'U_s', 'rho_fl', 'G_lim', 'x_s', 's_bar', 'Q_s', 'tau_phi', 'f_dw', 'g_tl']:
    keep(n)
fn('dm_dt', 'kg/(m**3*s)', 'rho_i*q_c_t + A_v*rho_v_t - (1 - delta_a)*rho_v*(q_c_t - S_g*dB_c*phi_t)',
   'exact time derivative of the stored water m_t = rho_i q_c + rho_v A_v (S200 S5)')
fn('de_dt', 'W/m**3', 'C_v*T_K_t + (T_K - T_0)*(c_i*rho_i - C_g)*q_c_t + L_sub*(A_v*rho_v_t - (1 - delta_a)*rho_v*(q_c_t - S_g*dB_c*phi_t))',
   'exact time derivative of the stored energy e_t = C_v (T_K - T_0) + L_sub rho_v A_v (S200 S5)')

desc = open('scratch/description.txt').read().strip()

fields = [
    {'name': 'phi', 'units': '1',
     'description': ('ice phase field: 1 in ice, 0 in gas (S107). In the band and in grains it is set by the quasi-static '
                     'band equation (S200 S6), not by data, and stores nothing (stored ice is q_c). Contract: read back from '
                     'gas_fraction as phi = 1 - gas_fraction/Max(S_g, delta_w), clamped to [0, 1], so that to_contract then '
                     'from_contract returns phi exactly where pore_mask = 1 (S202). grain_value 0 (the S180 and S200 S9 start '
                     'of the grain controls); the map itself is finite there too.'),
     'test_range': ['1/5', '4/5'], 'bounds': [0, 1], 'grain_value': 0},
    {'name': 'q_c', 'units': '1',
     'description': ('counted ice: ice volume per total volume (S200 S2), fixed by the index-1 relation '
                     'q_c = S_g Min(Max(phi, 0), 1) with no flux, so 0 <= q_c <= S_g (S202). It carries the stored ice, '
                     'the heat capacity and the conductivity, and is the output ice fraction. test_range [1/10, 1/5] lies '
                     'below the phi test_range, so every sampled state has q_c <= S_g phi, the side on which the contract '
                     'round trip is exact (the relation itself gives q_c = S_g phi).'),
     'test_range': ['1/10', '1/5'], 'bounds': [0, 1]},
    dict(old['fields'][1]),
    dict(old['fields'][2]),
]
fields[2]['description'] = ('vapor density per unit gas volume (S078). In grains it carries no storage (A_v = 0, S200 S4) '
                            'and is fixed by the elliptic grain row with conductance eps_c (1 - S_g) D_v (S200 S13). '
                            'Contract: identity both ways.')
fields[3]['description'] = 'temperature in kelvin; the contract T is T_K - T_off in degrees C and back T_K = T + T_off.'

model = {
    'name': 'ice_regolith_pf',
    'description': desc,
    'fields': fields,
    'aux': old['aux'],
    'params': params,
    'functions': F,
    'equations': {
        'phi': {
            'F0': 'w_b*tau_phi*(phi_t + G_lim) + S_g*f_dw - S_g*lam_c*g_tl*U_s - F_wet',
            'F1': [f'S_g*W**2*grad_phi_{c} + Kphi_{c}' for c in 'xyz'],
            'description': 'phase-field equation of S200 S6: the S180 equation with w_wt replaced by w_b; phi itself in f_dw, g_tl and F_wet'},
        'q_c': {
            'F0': 'q_c - S_g*Min(Max(phi, 0), 1)',
            'description': ('algebraic index-1 relation of S200 S2, with phi clamped to [0, 1] so that q_c stays in [0, S_g] '
                            '(S202); no flux (F1 = 0). On the phi bounds [0, 1] it is the S200 relation q_c = S_g phi.')},
        'rho_v': {
            'F0': 'dm_dt',
            'F1': [f'-Jw_{c}' for c in 'xyz'],
            'description': 'water mass per unit volume: d_t m_t + div J_w = 0, m_t = rho_i q_c + rho_v A_v, J_w = S_g J + J_c; F1 is minus the physical water flux (S200 S5)'},
        'T_K': {
            'F0': 'de_dt',
            'F1': [f'k_v*grad_T_K_{c} - L_sub*Jw_{c}' for c in 'xyz'],
            'description': 'energy per unit volume: d_t e_t + div J_e = 0, e_t = C_v (T_K - T_0) + L_sub rho_v A_v, J_e = -k_v grad T_K + L_sub J_w; F1 = -J_e (S200 S5)'},
    },
    'to_contract': {
        'ice_fraction': ICE,
        'gas_fraction': f'Min(Max({SG}, delta_w)*(1 - Min(Max(phi, 0), 1)), {SG} - {ICE})',
        'T': 'T_K - T_off',
        'rho_v': 'rho_v',
    },
    'from_contract': {
        'phi': f'Min(Max(1 - gas_fraction/Max({SG}, delta_w), 0), 1)',
        'q_c': f'Min(Max(ice_fraction, 0), {SG})',
        'rho_v': 'rho_v',
        'T_K': 'T + T_off',
    },
}
json.dump(model, open('model.json', 'w'), indent=1)
print('written; functions', len(F), 'params', len(params))
