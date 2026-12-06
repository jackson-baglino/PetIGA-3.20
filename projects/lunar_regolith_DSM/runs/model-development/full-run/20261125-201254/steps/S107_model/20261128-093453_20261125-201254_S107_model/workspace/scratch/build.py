"""Build model.json from the S078/S087/S091/S103 derivation results."""
import json, os

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, '..', 'model.json')

P = []  # params


def par(name, units, value=None, source=None, desc='', **kw):
    d = {'name': name, 'units': units}
    if desc:
        d['description'] = desc
    if value is not None:
        d['value'] = value
    if source:
        d['source'] = source
    d.update(kw)
    P.append(d)


# run temperature and conditions
par('temp0', 'K', desc='run temperature in degrees C (solver convention); T_0 = temp0 + T_off in kelvin', **{'from': 'temp0'})
par('alpha_c', '1', desc='condensation coefficient, 1e-4 to 1 (run condition)', condition='alpha_c')
par('theta', '1', desc='Young contact angle of ice on the grain, in radians, 20 to 160 degrees (run condition)', condition='theta')

# parameters.json
pj = [
    ('rho_i', 'kg/m**3', 919.0, 'density of ice'),
    ('k_i', 'W/(m*K)', 2.29, 'thermal conductivity of ice'),
    ('c_i', 'J/(kg*K)', 1960.0, 'specific heat of ice'),
    ('M_a', 'kg/mol', 0.0289644, 'molar mass of dry air'),
    ('k_a', 'W/(m*K)', 0.02, 'thermal conductivity of pore air'),
    ('c_a', 'J/(kg*K)', 1044.0, 'specific heat of air at constant pressure'),
    ('p_a', 'Pa', 101325.0, 'pore gas pressure, 1 atm (conditions.pressure)'),
    ('rho_r', 'kg/m**3', 2900.0, 'grain density (basalt)'),
    ('k_r', 'W/(m*K)', 1.7, 'grain conductivity (basalt)'),
    ('c_r', 'J/(kg*K)', 840.0, 'grain specific heat (basalt)'),
    ('L_sub', 'J/kg', 2830000.0, 'latent heat of sublimation'),
    ('gamma_iv', 'J/m**2', 0.109, 'ice-vapor surface energy'),
    ('m_w', 'kg', 2.9915e-26, 'mass of a water molecule'),
    ('k_B', 'J/K', 1.380649e-23, 'Boltzmann constant'),
    ('N_A', '1/mol', 6.02214076e+23, 'Avogadro constant'),
    ('P_1', 'Pa', 1.0, 'the 1 Pa prefactor of the P_vs law (user_selected_laws.vapor_pressure_ice)'),
    ('T_1', 'K', 1.0, 'the 1 K inside the logarithm of the P_vs law (user_selected_laws.vapor_pressure_ice)'),
    ('k_p0', 'K', -5865.0, 'P_vs fit coefficient'),
    ('k_p1', '1', 22.24, 'P_vs fit coefficient'),
    ('k_p2', '1/K', 0.01375, 'P_vs fit coefficient'),
    ('k_p3', '1/K**2', -3.403e-05, 'P_vs fit coefficient'),
    ('k_p4', '1/K**3', 2.697e-08, 'P_vs fit coefficient'),
    ('k_p5', '1', 0.6918, 'P_vs fit coefficient of ln(T/1 K)'),
    ('D_wa0', 'm**2/s', 2.178e-05, 'vapor diffusivity in air at T_wa0 and 1 atm'),
    ('T_wa0', 'K', 273.15, 'reference temperature of the diffusivity law'),
    ('n_wa', '1', 1.81, 'temperature exponent of the diffusivity law'),
]
for n, u, v, d in pj:
    par(n, u, v, None, d + ' (parameters.json)')

# numbers fixed by derivation steps
dv = [
    ('T_off', 'K', 273.15, 'S087', 'Celsius offset, equal to T_hi = 273.15 K of S087 (S103 S1)'),
    ('delta_w', '1', 1e-06, 'S087', 'storage-weight floor'),
    ('delta_a', '1', 1e-05, 'S087', 'gas-factor floor and projector regularization'),
    ('a_k', '1', 0.5539003, 'S087', 'S041 kinetic constant F_hat - K_hat (S087 S1)'),
    ('eps_v', '1', 0.001, 'S087', 'growth-limiter threshold'),
    ('c_g', '1', 30.0, 'S087', 'the 30 of g_tl = c_g phi^2 (1-phi)^2 (S087 S2)'),
    ('q_2', '1', 1.9582, 'S087', 's^2 coefficient of the Q fit'),
    ('q_4', '1', -7.5986, 'S087', 's^4 coefficient of the Q fit'),
    ('q_6', '1', 24.7965, 'S087', 's^6 coefficient of the Q fit'),
    ('q_8', '1', -34.8477, 'S087', 's^8 coefficient of the Q fit'),
    ('s_cap', '1', 0.5, 'S087', 'tilt clip and range of the Q fit'),
    ('n_rho', '1', 100.0, 'S087', 'the 100 in eps_rho (S087 S4)'),
    ('R_ref', 'm', 2.4e-05, 'S087', 'largest ice radius whose Gibbs-Thomson shift is resolved, L_y/2'),
    ('h_m', 'm', 1.5e-07, 'S087', 'mesh spacing, 600 x 320 square elements on 90 x 48 um; the minimum over the resolution lengths'),
    ('R_gmin', 'm', 2.5e-06, 'S091', 'smallest grain radius; kappa_gmax = 1/R_gmin (S091 S10)'),
    ('eps_chi', '1', 0.04, 'S087', 'allowed (W chi)^2'),
    ('R_min', 'm', 2.5e-06, 'S087', 'smallest ice radius of curvature to be represented'),
    ('eps_q', '1', 0.05, 'S087', 'allowed relative flux error across a gas layer'),
    ('ell_T', 'm', 2.5e-05, 'S087', 'thinnest gas layer carrying a heat or vapor flux in a test'),
    ('J_k', '1', 3.352, 'S087', 'ice-air jump coefficient (S042)'),
    ('G_g', '1', 3.36120802, 'S091', 'gas-gradient coefficient (S091 S12)'),
    ('U_imax', '1', 0.008, 'S087', 'largest interface supersaturation in a simulation'),
    ('m_ra', '1', 3.75318304, 'S091', 'grain-air interface-resistance coefficient (S091 S13)'),
    ('b_min', 'm', 5e-06, 'S091', 'thinnest grain, neck or pore throat'),
    ('x_leak', '1', 15.614, 'S087', 'root of the S049 S9 leak law at m = 4.0825'),
    ('chi_c', '1/m', 200000.0, 'S087', 'ice-surface curvature at a contact line'),
    ('ell_st', 'm', 1.598e-06, 'S091', 'thin-feature upper bound on ell_s (S091 S16)'),
    ('ell_sl', 'm', 2.508e-06, 'S091', 'leak upper bound on ell_s (S091 S15)'),
    ('p_fl', '1', 1e-30, 'S103', 'denominator floor of the phi back map (S103 S7)'),
]
for n, u, v, s, d in dv:
    par(n, u, v, s, d)

# resolution lengths (elements_per_length = 1; h = min over the lengths = h_m)
W_up = ('Min(sqrt(eps_chi)*R_min, eps_q*ell_T/(2*J_k*(1 - k_a/k_i)), eps_q*ell_T/(2*G_g), '
        '6*s_cap*gamma_iv*m_w/(sqrt(2)*rho_i*k_B*T_off*U_imax))')
par('W', 'm', desc='ice-gas interface width (numerical length). Upper bounds: curvature, heat jump, Gibbs-Thomson gas gradient, coupling at T_hi (S087 S13); lower bound: mesh rule W >= h.',
    resolution={'bounds': ['h_m', W_up], 'choice': 'h_m', 'elements_per_length': 1, 'derived_in': ['S085', 'S087']})
xi_lo = 'Max(h_m, (pi**2 - 6)*log(2)/12*cos(theta)**2*W**2*chi_c/((2*pi/180)*sin(theta)))'
xi_up = 'Min(eps_q*ell_T/(2*m_ra), b_min/x_leak)'
par('xi_g', 'm', desc='width of the sharpened wall indicator (numerical length). Lower: mesh rule xi_g >= h and the contact-angle bound c_ex cos^2(theta) W^2 chi_c/(eps_th sin(theta)) with eps_th = 2 degrees; upper: heat through grain walls and leak through grains (S087 S12/S14, S091 S15). Left out per S087.Q1 as test-geometry minimums: the Yu angle trend (contact length >= 7.35 um), grain curvature (grain radius >= 3.0 um) and the contact foot (contact length >= 6.27 um at 20 degrees).',
    resolution={'bounds': [xi_lo, xi_up], 'choice': 'h_m', 'elements_per_length': 1, 'derived_in': ['S085', 'S087', 'S091']})
par('ell_s', 'm', desc='smoothing length of psi_s (numerical length). Lower: mesh rule and m_sh >= 1 (ell_s >= xi_g); upper: curved-wall shift sqrt(2 delta_g/kappa_gmax) with delta_g = h/2, thin features ell_st, leak ell_sl (S087 S15, S091 S15/S16).',
    resolution={'bounds': ['Max(h_m, xi_g)', 'Min(sqrt(h_m*R_gmin), ell_st, ell_sl)'], 'choice': 'sqrt(h_m*R_gmin)',
                'elements_per_length': 1, 'derived_in': ['S087', 'S091']})

F = []


def fn(name, units, expr, desc=''):
    d = {'name': name, 'units': units, 'expr': expr}
    if desc:
        d['description'] = desc
    F.append(d)


fn('T_0', 'K', 'temp0 + T_off', 'run temperature in kelvin and energy reference')
fn('m_sh', '1', 'ell_s/xi_g', 'sharpening exponent (S087)')
fn('P_vs', 'Pa', 'P_1*exp(k_p0/T_K + k_p1 + k_p2*T_K + k_p3*T_K**2 + k_p4*T_K**3 + k_p5*log(T_K/T_1))', 'saturation vapor pressure over flat ice (parameters.json law)')
fn('rho_vs', 'kg/m**3', 'm_w*P_vs/(k_B*T_K)', 'saturation vapor density over flat ice')
fn('D_v', 'm**2/s', 'D_wa0*(T_K/T_wa0)**n_wa', 'vapor diffusivity in air at 1 atm (parameters.json law)')
fn('beta_sub', 's/m', 'sqrt(2*pi*m_w/(k_B*T_K))/alpha_c', 'Hertz-Knudsen coefficient')
fn('d_0', 'm', 'gamma_iv*m_w/(rho_i*k_B*T_K)', 'capillary length at the local temperature')
fn('C_g', 'J/(m**3*K)', 'p_a*M_a*c_a/(k_B*N_A*T_0)', 'volumetric heat capacity of pore air at T_0 (S091 S11)')
fn('eps_rho', '1', 'gamma_iv*m_w/(n_rho*rho_i*k_B*T_0*R_ref)', 'vapor accuracy target and G_lim floor factor (S087 S4)')
fn('a_e', '1', 'a_k - pi*delta_a/4', 'kinetic constant with the projector shift (S078 S6)')
fn('cos_theta', '1', 'cos(theta)', 'cosine of the contact angle')
fn('S_sh', '1', '(2*Min(Max(psi_s, 0), 1/2))**m_sh*(1 - (2 - 2*Max(Min(psi_s, 1), 1/2))**m_sh/2)', 'sharpened wall indicator S_m(psi_s), product form (S087)')
fn('dS_sh', '1', 'm_sh*((2*Min(Max(psi_s, 0), 1/2))**(m_sh - 1) + (2 - 2*Max(Min(psi_s, 1), 1/2))**(m_sh - 1) - 1)', 'dS_m/dpsi_s (S087 S9)')
fn('w_wt', '1', 'delta_w + (1 - delta_w)*S_sh', 'storage weight')
fn('w_dt', '1/s', '(1 - delta_w)*dS_sh*psi_s_t', 'time derivative of w_wt, chain rule (S091 S2; zero for the elliptic psi_s)')
fn('a_g', '1', 'delta_a + (1 - delta_a)*Min(Max(1 - phi, 0), 1)', 'floored, clamped gas factor')
fn('gpsi_n', '1/m', 'sqrt(dS_sh**2*(grad_psi_s_x**2 + grad_psi_s_y**2 + grad_psi_s_z**2) + delta_a**2/W**2)', 'floored norm of grad S_m (S087 S10)')
fn('F_wet', '1', 'sqrt(2)*W*cos_theta*phi*(1 - phi)*gpsi_n', 'wetting term of the phi equation')
fn('N_pr', '1/m**2', 'grad_phi_x**2 + grad_phi_y**2 + grad_phi_z**2 + delta_a**2/W**2', 'regularized |grad phi|^2 (S078 S1)')
for c in 'xyz':
    fn('grT_' + c, 'K*kg/m**4', 'T_K*grad_rho_v_%s + rho_v*grad_T_K_%s' % (c, c), '%s component of grad(rho_v T_K)' % c)
fn('G_n', 'K*kg/m**3', '(grad_phi_x*grT_x + grad_phi_y*grT_y + grad_phi_z*grT_z)/N_pr', 'projected gradient (S078 S2)')
for c in 'xyz':
    fn('J_' + c, 'kg/(m**2*s)', '-D_v*(a_g*grT_%s + (1 - a_g)*grad_phi_%s*G_n)/T_K' % (c, c), '%s component of the water flux per gas-weighted area (S078 S2); physical flux S_sh J' % c)
fn('k_v', 'W/(m*K)', 'k_i*w_wt*phi + k_a*w_wt*(1 - phi) + k_r*(1 - w_wt)', 'conductivity')
fn('C_v', 'J/(m**3*K)', 'c_i*rho_i*w_wt*phi + C_g*w_wt*(1 - phi) + c_r*rho_r*(1 - w_wt)', 'volumetric heat capacity')
fn('lam_c', '1', 'sqrt(2)*W/(6*d_0)', 'coupling constant (S041)')
fn('tau_S041', 's', 'W**2*(rho_i*beta_sub + a_e*(rho_i - rho_vs)*W/D_v)/(rho_vs*d_0)', 'relaxation time of S041 with a_e')
fn('U_s', '1', 'rho_v/rho_vs - 1', 'supersaturation')
fn('rho_fl', 'kg/m**3', 'eps_rho*rho_vs', 'floor of the limiter denominator (S078 S10)')
fn('G_lim', '1/s', 'Max(0, eps_v*rho_vs/Max(rho_v, rho_fl) - 1)*Max(phi_t, 0)', 'growth limiter')
fn('s_bar', '1', 'Min(Max(lam_c*U_s, -s_cap), s_cap)', 'clipped tilt')
fn('Q_s', '1', '1 + q_2*s_bar**2 + q_4*s_bar**4 + q_6*s_bar**6 + q_8*s_bar**8', 'fitted travelling-wave ratio (S087 S3)')
fn('tau_phi', 's', 'tau_S041/Q_s', 'phase-field relaxation time')
fn('f_dw', '1', '2*phi*(1 - phi)*(1 - 2*phi)', "double-well derivative f'(phi)")
fn('g_tl', '1', 'c_g*phi**2*(1 - phi)**2', "tilt derivative g'(phi)")
fn('m_t', 'kg/m**3', 'w_wt*(rho_i*phi + a_g*rho_v)', 'stored water mass per unit volume')
fn('C_v_t', 'J/m**3', 'C_v*(T_K - T_0)', 'sensible heat per unit volume')
fn('e_t', 'J/m**3', 'C_v_t + L_sub*w_wt*a_g*rho_v', 'stored energy per unit volume')
fn('dm_dt', 'kg/(m**3*s)', 'w_dt*(rho_i*phi + a_g*rho_v) + w_wt*(rho_i*phi_t - (1 - delta_a)*rho_v*phi_t + a_g*rho_v_t)',
   'time derivative of m_t (S091 S4) with H_g = 1 per S091.Q2')
fn('dC_dt', 'W/m**3', 'C_v*T_K_t + (T_K - T_0)*(w_wt*(c_i*rho_i - C_g)*phi_t + (c_i*rho_i*phi + C_g*(1 - phi) - c_r*rho_r)*w_dt)', 'time derivative of C_v_t (S091 S5)')
fn('de_dt', 'W/m**3', 'dC_dt + L_sub*(w_dt*a_g*rho_v - w_wt*(1 - delta_a)*rho_v*phi_t + w_wt*a_g*rho_v_t)',
   'time derivative of e_t (S091 S6) with H_g = 1 per S091.Q2')
fn('phi_c', '1', 'Min(Max(phi, 0), 1)', 'phi clamped to [0,1] (S103)')
fn('f_ice', '1', 'S_sh*phi_c', 'contract ice fraction (S103 S3)')
fn('f_gas', '1', 'S_sh*(1 - phi_c)', 'contract gas fraction (S103 S3)')
fn('dm_c', 'kg/m**3', 'm_t - (rho_i*f_ice + rho_v*f_gas)', 'stored minus contract water mass, <= delta_w rho_i + delta_a rho_v (S103 S12)')

SSH = '(2*Min(Max(psi_s, 0), 1/2))**(ell_s/xi_g)*(1 - (2 - 2*Max(Min(psi_s, 1), 1/2))**(ell_s/xi_g)/2)'
PHC = 'Min(Max(phi, 0), 1)'
PC = 'Min(Max(ice_fraction + gas_fraction, 0), 1)'
RHO_VS0 = ('m_w*P_1*exp(k_p0/(temp0 + T_off) + k_p1 + k_p2*(temp0 + T_off) + k_p3*(temp0 + T_off)**2 + '
           'k_p4*(temp0 + T_off)**3 + k_p5*log((temp0 + T_off)/T_1))/(k_B*(temp0 + T_off))')

fields = [
    {'name': 'psi_s', 'units': '1', 'description': 'smoothed pore indicator, solution of psi_s - div(ell_s^2 grad psi_s) = pore_mask (S078, S091 S1)',
     'test_range': ['3/5', '9/10'], 'bounds': [0, 1], 'grain_value': 0},
    {'name': 'phi', 'units': '1', 'description': 'ice phase field: 1 in ice, 0 in gas, 0 in grains (S078)',
     'test_range': ['1/5', '4/5'], 'bounds': [0, 1], 'grain_value': 0},
    {'name': 'rho_v', 'units': 'kg/m**3', 'description': 'vapor density per unit gas volume (S078)',
     'test_range': ['(%s)*(1 - 1/1000)' % RHO_VS0, '(%s)*(1 + 1/1000)' % RHO_VS0], 'bounds': [0, 'rho_i']},
    {'name': 'T_K', 'units': 'K', 'description': 'temperature in kelvin (the contract T is T_K - T_off, in degrees C)',
     'test_range': ['temp0 + T_off - T_off/5000', 'temp0 + T_off + T_off/5000']},
]

eqs = {
    'psi_s': {'F0': 'psi_s - pore_mask', 'F1': 'ell_s**2*grad_psi_s_i',
              'description': 'screened Poisson smoothing of the grain geometry (S078, S091 S1)'},
    'phi': {'F0': 'w_wt*tau_phi*(phi_t + G_lim) + S_sh*f_dw - S_sh*lam_c*g_tl*U_s - F_wet',
            'F1': 'S_sh*W**2*grad_phi_i', 'description': 'phase-field equation R_phi (S078 S12, S087)'},
    'rho_v': {'F0': 'dm_dt', 'F1': ['-S_sh*J_x', '-S_sh*J_y', '-S_sh*J_z'],
              'description': 'water mass per unit volume: d_t m_t + div(S_sh J) = 0; F1 is minus the physical water flux, as k grad T is in the format example'},
    'T_K': {'F0': 'de_dt', 'F1': ['k_v*grad_T_K_x - L_sub*S_sh*J_x', 'k_v*grad_T_K_y - L_sub*S_sh*J_y', 'k_v*grad_T_K_z - L_sub*S_sh*J_z'],
            'description': 'energy per unit volume: d_t e_t + div(-k grad T + L_sub S_sh J) = 0; F1 is minus the physical energy flux'},
}

model = {
    'name': 'ice_regolith_pf',
    'description': ('Phase-field model of water ice in the pores of a granular regolith (S078 equations, S087 values, S091 time derivatives, S103 contract). '
                    'Notes: (1) contract-total gap: the stored water m_t exceeds the contract total rho_i f_ice + rho_v f_gas by dm_c <= delta_w rho_i + delta_a rho_v per unit volume (S103 S12). '
                    '(2) psi_s snap at t = 0: from_contract gives psi_s = S_m^-1(pore fraction), 0 or 1 for a binary mask; psi_s has no time derivative, so the first solve replaces it by the elliptic solution, moving pore space within xi_g of walls with zero net volume at flat walls (S103 S13). '
                    '(3) The Yu-angle, grain-curvature and contact-foot bounds on xi_g are left out of its resolution bounds per S087.Q1 (test-geometry minimums). '
                    '(4) H_g = 1 in dm_dt and de_dt per S091.Q2 (exact for phi in [0,1]). '
                    '(5) The mesh spacing h is the minimum over the resolution lengths of choice/elements_per_length: h = 0.15 um, 600 x 320 elements on 90 x 48 um.'),
    'fields': fields,
    'aux': [{'name': 'pore_mask', 'units': '1', 'default': 1, 'description': 'grain geometry: 1 in pore space, 0 in grain'}],
    'params': P,
    'functions': F,
    'equations': eqs,
    'to_contract': {
        'ice_fraction': '(%s)*%s' % (SSH, PHC),
        'gas_fraction': '(%s)*(1 - %s)' % (SSH, PHC),
        'T': 'T_K - T_off',
        'rho_v': 'rho_v',
    },
    'from_contract': {
        'psi_s': '(2*Min(%s, 1/2))**(xi_g/ell_s)/2 + 1/2 - (2 - 2*Max(%s, 1/2))**(xi_g/ell_s)/2' % (PC, PC),
        'phi': 'Min(Max(ice_fraction/Max(ice_fraction + gas_fraction, p_fl), 0), 1)',
        'rho_v': 'rho_v',
        'T_K': 'T + T_off',
    },
}

with open(OUT, 'w') as f:
    json.dump(model, f, indent=1)
print('wrote', os.path.normpath(OUT), 'params', len(P), 'functions', len(F))
