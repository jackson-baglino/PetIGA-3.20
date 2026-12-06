"""Writes model.json (S086) from the S078 equation set. Run: python scratch/build_model.py"""
import json

P = json.load(open('inputs/parameters.json'))


def pj(group, key):
    return P[group][key]['value']


TK0 = '(temp0 + T_C0)'
RHO_VS0 = ('m_w*P_u*exp(k_p0/{t} + k_p1 + k_p2*{t} + k_p3*{t}**2 + k_p4*{t}**3 + k_p5*log({t}/T_u))'
           '/(k_B*{t})').format(t=TK0)

params = [
    # run conditions and solver-supplied temperature
    dict(name='temp0', units='K', **{'from': 'temp0'},
         description='run temperature in degrees C (solver convention); also the energy reference T_0 of S078'),
    dict(name='alpha_c', units='1', condition='alpha_c',
         description='condensation coefficient, 1e-4 to 1 (run condition)'),
    dict(name='theta', units='1', condition='theta',
         description='Young contact angle of ice on the grain, in radians, 20 to 160 degrees (run condition)'),
    # resolution lengths (S048 S2/S12, S049 S8-S9, S085 S2-S4)
    dict(name='W', units='m', description=(
        'ice-gas interface width (numerical length, S039/S048). Value rule W = c_W h_vox = h (S048 S12, S085 S3): '
        '0.15 um on the 600 x 320 square-element mesh of the 90 x 48 um sample (S085 S2, 775,376 unknowns). '
        'Upper bounds of S048 S3-S4 at the test lengths R_min, U_imax, ell_T; lower bound is the mesh rule.'),
        resolution=dict(
            bounds=['c_W*h_vox',
                    'Min(Min(eps_chi**(1/2)*R_min, 6*s_cap*gamma_iv*m_w/(sqrt(2)*rho_i*k_B*(T_m + T_C0)*U_imax)), '
                    'Min(eps_q*ell_T/(2*J_k*(1 - k_a/k_i)), eps_q*ell_T/(2*G_g)))'],
            choice='c_W*h_vox', elements_per_length=1.0,
            derived_in=['S048:S2', 'S048:S3', 'S048:S4', 'S048:S12', 'S049:S5', 'S085:S2', 'S085:S3', 'S085:S6'])),
    dict(name='xi_g', units='m', description=(
        'width of the sharpened wall indicator psi = S_sh(psi_s) (numerical length, S043/S048). Value rule '
        'xi_g = c_xi h_vox = 0.1069 um at h = 0.15 um (S085 S3). Lower bounds: mesh rule (S048 S2) and the '
        'contact-angle bound of S048 S7; upper bounds: heat (S048 S5), grain leak with the m_sh-dependent root '
        'x_leak (S049 S9), contact foot (S048 S6), Yu angle trend (S048 S8), wall curvature (S049 S10), xi_g <= ell_s.'),
        resolution=dict(
            bounds=['Max(c_xi*h_vox, c_ang*cos(theta)**2*W**2*chi_c/((pi/90)*sin(theta)))',
                    'Min(Min(Min(eps_q*ell_T/(2*m_ra), b_min/x_leak), '
                    'Min((eps_c*ell_c*sin(theta) - c_foot*W)/Abs(cos(theta)), (pi/90)*sin(theta)*ell_c/C_Y)), '
                    'Min(eps_kg/kappa_gmax, ell_s))'],
            choice='c_xi*h_vox', elements_per_length=0.712952,
            derived_in=['S048:S2', 'S048:S5', 'S048:S6', 'S048:S7', 'S048:S8', 'S048:S12', 'S049:S9', 'S049:S10',
                        'S085:S3', 'S085:S7'])),
    dict(name='ell_s', units='m', description=(
        'smoothing length of psi_s (numerical length, S049 S7). Value rule ell_s = sqrt(2 delta_g/kappa_gmax) with '
        'delta_g = h_vox/2 (S049 S9, S085 S4): 0.6124 um at h = 0.15 um, so m_sh = ell_s/xi_g = 5.726. Lower '
        'bounds: xi_g (S049 entry 13) and the staircase bound h_vox (A_st/eps_s)^(1/b_st) of S049 S6 with eps_s = 2 deg, '
        'which FAILS for a 0/1 nodal mask (h_vox = h): the wall tilts by 11.1 deg (S085 S8); it holds for an '
        'area-fraction mask (h_vox -> 0). Also needed, not expressible here: b_th(ell_s, h_vox/2) <= b_min '
        '(S049 S8, 1.39 um <= 5 um).'),
        resolution=dict(
            bounds=['Max(xi_g, h_vox*(A_st/(pi/90))**(1/b_st))', 'sqrt(2*(h_vox/2)/kappa_gmax)'],
            choice='sqrt(2*(h_vox/2)/kappa_gmax)', elements_per_length=4.082483,
            derived_in=['S049:S6', 'S049:S8', 'S049:S9', 'S049:S10', 'S085:S4', 'S085:S8'])),
    # parameters.json values
    dict(name='rho_i', units='kg/m^3', value=pj('ice', 'rho_i'), description='ice density (parameters.json)'),
    dict(name='k_i', units='W/(m*K)', value=pj('ice', 'k_i'), description='ice conductivity (parameters.json)'),
    dict(name='c_i', units='J/(kg*K)', value=pj('ice', 'c_i'), description='ice specific heat (parameters.json)'),
    dict(name='T_m', units='K', value=pj('ice', 'T_m'), description='melting temperature, degrees C (parameters.json); T_m + T_C0 is T_hi of S071/S085'),
    dict(name='M_a', units='kg/mol', value=pj('pore_gas_air', 'M_a'), description='molar mass of dry air (parameters.json)'),
    dict(name='k_a', units='W/(m*K)', value=pj('pore_gas_air', 'k_a'), description='air conductivity (parameters.json)'),
    dict(name='c_a', units='J/(kg*K)', value=pj('pore_gas_air', 'c_a'), description='air specific heat at constant pressure (parameters.json)'),
    dict(name='p_atm', units='Pa', value=pj('conditions', 'pressure'), description='pore gas pressure, 1 atm (parameters.json)'),
    dict(name='rho_r', units='kg/m^3', value=pj('regolith', 'rho_r'), description='grain density (parameters.json)'),
    dict(name='k_r', units='W/(m*K)', value=pj('regolith', 'k_r'), description='grain conductivity (parameters.json)'),
    dict(name='c_r', units='J/(kg*K)', value=pj('regolith', 'c_r'), description='grain specific heat (parameters.json)'),
    dict(name='L_sub', units='J/kg', value=pj('water_vapor_and_phase_change', 'L_sub'), description='latent heat of sublimation (parameters.json)'),
    dict(name='gamma_iv', units='J/m^2', value=pj('water_vapor_and_phase_change', 'gamma_iv'), description='ice-vapor surface energy (parameters.json)'),
    dict(name='m_w', units='kg', value=pj('water_vapor_and_phase_change', 'm_w'), description='mass of a water molecule (parameters.json)'),
    dict(name='k_B', units='J/K', value=pj('constants', 'k_B'), description='Boltzmann constant (parameters.json)'),
    dict(name='N_A', units='1/mol', value=pj('constants', 'N_A'), description='Avogadro constant (parameters.json)'),
    dict(name='k_p0', units='K', value=pj('user_selected_laws', 'k_p0'), description='vapor-pressure law coefficient (parameters.json, user_selected_laws)'),
    dict(name='k_p1', units='1', value=pj('user_selected_laws', 'k_p1'), description='vapor-pressure law coefficient (parameters.json, user_selected_laws)'),
    dict(name='k_p2', units='1/K', value=pj('user_selected_laws', 'k_p2'), description='vapor-pressure law coefficient (parameters.json, user_selected_laws)'),
    dict(name='k_p3', units='1/K^2', value=pj('user_selected_laws', 'k_p3'), description='vapor-pressure law coefficient (parameters.json, user_selected_laws)'),
    dict(name='k_p4', units='1/K^3', value=pj('user_selected_laws', 'k_p4'), description='vapor-pressure law coefficient (parameters.json, user_selected_laws)'),
    dict(name='k_p5', units='1', value=pj('user_selected_laws', 'k_p5'), description='vapor-pressure law coefficient of ln T, T in K (parameters.json, user_selected_laws)'),
    dict(name='D_wa0', units='m^2/s', value=pj('user_selected_laws', 'D_wa0'), description='vapor diffusivity in air at T_wa0 and 1 atm (parameters.json, user_selected_laws)'),
    dict(name='T_wa0', units='K', value=pj('user_selected_laws', 'T_wa0'), description='reference temperature of the diffusivity law (parameters.json, user_selected_laws)'),
    dict(name='n_wa', units='1', value=pj('user_selected_laws', 'n_wa'), description='temperature exponent of the diffusivity law (parameters.json, user_selected_laws)'),
    dict(name='T_C0', units='K', value=273.15, description='Celsius offset: T in K = T in degrees C + T_C0'),
    dict(name='P_u', units='Pa', value=1.0, description='unit of the vapor-pressure law (parameters.json: P_vs in Pa)'),
    dict(name='T_u', units='K', value=1.0, description='unit of T inside ln T of the vapor-pressure law (parameters.json: T in K)'),
    # derived model constants (derivation steps)
    dict(name='delta_w', units='1', value=1e-6, description='storage-weight floor, w >= delta_w (S043/S048 S11/S050)'),
    dict(name='delta_a', units='1', value=1e-5, description=(
        'gas-factor floor (S071 S1) and projector regularization (S078 S1). Bounds at h = 0.15 um: '
        'eps_mach rho_i/rho_vs(T_lo) = 3.3e-7 <= delta_a <= eps_leak (ell_p - c_t)/(ell_p + 2 ell_kmax) = 2.03e-5 '
        '(c_t = sqrt2 W ln(sqrt2 delta_a^-3/2) = 3.74 um, ell_kmax = 1.538 mm); met, leak ratio 4.93e-3 (S078 S9, S071 S8)')),
    dict(name='a_k', units='1', value=0.5539003, description='thin-interface kinetic constant of S041 (S050); a_e = a_k - pi delta_a/4 (S078 S6)'),
    dict(name='eps_v', units='1', value=1e-3, description='growth-limiter threshold (S039/S050)'),
    dict(name='R_ref', units='m', value=2.4e-5, description='largest ice radius whose Gibbs-Thomson shift is resolved (S071 S9)'),
    dict(name='s_cap', units='1', value=0.5, description='clip of the tilt lam_c U in tau_phi (S049 S5)'),
    dict(name='q_2', units='1', value=1.9582, description='coefficient of s^2 in Q(s) (S049 S5 fit)'),
    dict(name='q_4', units='1', value=-7.5986, description='coefficient of s^4 in Q(s) (S049 S5 fit)'),
    dict(name='q_6', units='1', value=24.7965, description='coefficient of s^6 in Q(s) (S049 S5 fit)'),
    dict(name='q_8', units='1', value=-34.8477, description='coefficient of s^8 in Q(s) (S049 S5 fit)'),
    # numbers used only in the resolution bounds and value rules
    dict(name='h_vox', units='m', value=1.5e-7, description=(
        'spacing of the nodal pore_mask, equal to the mesh spacing h for a 0/1 mask sampled at the nodes '
        '(S049 A4/A5, S085 A4); 0.15 um square elements for the 90 x 48 um sample (S085 S2). Set it to the mesh '
        'spacing of each run; it fixes the value rules of W, xi_g and ell_s')),
    dict(name='c_W', units='1', value=1.0, description='mesh-rule factor W >= c_W h (S048 S2)'),
    dict(name='c_xi', units='1', value=0.712952, description='mesh-rule factor xi_g >= c_xi h, 5/7.0131 (S048 S2)'),
    dict(name='kappa_gmax', units='1/m', value=4e5, description='largest grain-surface curvature, 1/(2.5 um) (S049 A5)'),
    dict(name='eps_chi', units='1', value=0.04, description='allowed (W chi)^2 thin-interface error (S048 A5)'),
    dict(name='R_min', units='m', value=2.5e-6, description='smallest ice radius of curvature a test represents (S085 S12 test length)'),
    dict(name='U_imax', units='1', value=0.008025, description='largest interface supersaturation expected in the 90 x 48 um sample (S085 S9, 193 K, alpha_c = 1e-3)'),
    dict(name='eps_q', units='1', value=0.05, description='allowed relative heat or vapor-flux error across a gas layer (S048 A5)'),
    dict(name='ell_T', units='m', value=2.5e-5, description='thinnest gas layer carrying the heat or vapor flux of a test (S085 S12 test length)'),
    dict(name='J_k', units='1', value=3.352, description='ice-air heat-jump coefficient (S042)'),
    dict(name='G_g', units='1', value=3.3612, description='gas-gradient coefficient of the Gibbs-Thomson temperature offset (S042)'),
    dict(name='m_ra', units='1', value=3.7532, description='grain-air interface-resistance coefficient (S043)'),
    dict(name='b_min', units='m', value=5e-6, description='thinnest grain, neck or pore throat (S085 S12 test length)'),
    dict(name='x_leak', units='1', value=17.8572, description='root of (x/m) 2^(m-1) exp(-x/2)/B_m = 0.01 at m_sh = 5.726 (S049 S9 law, h = 0.15 um)'),
    dict(name='eps_c', units='1', value=0.1, description='allowed relative error of an ice-grain contact length (S048 A5)'),
    dict(name='ell_c', units='m', value=7e-6, description='smallest ice-grain contact length a test represents (S085 S12 test length)'),
    dict(name='c_foot', units='1', value=0.4901291, description='contact-foot coefficient of W (S047 K1, S048 S6)'),
    dict(name='c_ang', units='1', value=0.2235172, description='contact-angle error coefficient (S048 S7)'),
    dict(name='chi_c', units='1/m', value=2e5, description='ice-surface curvature at the contact line (S085 typical)'),
    dict(name='C_Y', units='1', value=0.5848, description='Yu-trend angle-error coefficient (S048 S8)'),
    dict(name='eps_kg', units='1', value=0.05, description='allowed wall-curvature correction xi_g kappa_g (S049)'),
    dict(name='A_st', units='1', value=0.5054, description='staircase-tilt fit coefficient in rad (S049 S6)'),
    dict(name='b_st', units='1', value=0.6801, description='staircase-tilt fit exponent (S049 S6)'),
]

functions = [
    ('TK', 'K', 'T + T_C0', 'local temperature in kelvin'),
    ('T0K', 'K', 'temp0 + T_C0', 'run temperature T_0 in kelvin'),
    ('P_vs', 'Pa', 'P_u*exp(k_p0/TK + k_p1 + k_p2*TK + k_p3*TK**2 + k_p4*TK**3 + k_p5*log(TK/T_u))',
     'saturation vapor pressure over flat ice (parameters.json user_selected_laws), local T'),
    ('rho_vs', 'kg/m^3', 'm_w*P_vs/(k_B*TK)', 'saturation vapor density over flat ice, ideal gas'),
    ('D_v', 'm^2/s', 'D_wa0*(TK/T_wa0)**n_wa', 'vapor diffusivity in air at 1 atm (parameters.json user_selected_laws)'),
    ('m_sh', '1', 'ell_s/xi_g', 'sharpening exponent (S049 S7)'),
    ('p_s', '1', 'Min(Max(psi_s, 0), 1)', 'psi_s clamped to [0, 1]'),
    ('S_sh', '1', '(2*Min(p_s, 1/2))**m_sh*(1 - (2 - 2*Max(p_s, 1/2))**m_sh/2)',
     'sharpened wall indicator psi = S_m(psi_s), product form (S071 S14, S078)'),
    ('dS_sh', '1', 'm_sh*Min((2*p_s)**(m_sh - 1), (2 - 2*p_s)**(m_sh - 1))',
     'dS_m/dpsi_s (0 outside [0, 1], where the clamp holds S_m constant)'),
    ('w_wt', '1', 'delta_w + (1 - delta_w)*S_sh', 'pore weight w (S050)'),
    ('a_g', '1', 'delta_a + (1 - delta_a)*Min(Max(1 - phi, 0), 1)', 'floored, clamped gas factor (S071 S1)'),
    ('a_g_t', '1/s', '-(1 - delta_a)*phi_t', 'time derivative of a_g for phi in [0, 1] (the bounds of phi), chain rule'),
    ('gpsi_s2', '1/m^2', 'grad_psi_s_x**2 + grad_psi_s_y**2 + grad_psi_s_z**2', 'squared gradient of psi_s'),
    ('gpsi_n', '1/m', 'dS_sh*sqrt(Max(gpsi_s2, delta_a**2/W**2))',
     '|grad psi| = S_m\'(psi_s)|grad psi_s|, with |grad psi_s| floored at delta_a/W so that its Jacobian is finite where grad psi_s = 0'),
    ('N_pr', '1/m^2', 'grad_phi_x**2 + grad_phi_y**2 + grad_phi_z**2 + delta_a**2/W**2', 'regularized |grad phi|^2 (S078 S1)'),
    ('gr_x', 'K*kg/m^4', 'TK*grad_rho_v_x + rho_v*grad_T_x', 'x component of grad(rho_v T), T in K'),
    ('gr_y', 'K*kg/m^4', 'TK*grad_rho_v_y + rho_v*grad_T_y', 'y component of grad(rho_v T)'),
    ('gr_z', 'K*kg/m^4', 'TK*grad_rho_v_z + rho_v*grad_T_z', 'z component of grad(rho_v T)'),
    ('G_n', 'K*kg/m^3', '(grad_phi_x*gr_x + grad_phi_y*gr_y + grad_phi_z*gr_z)/N_pr', 'projected gradient (S078 S2)'),
    ('J_x', 'kg/(m^2*s)', '-D_v/TK*(a_g*gr_x + (1 - a_g)*grad_phi_x*G_n)', 'water flux per gas-weighted area, x (S078 S2)'),
    ('J_y', 'kg/(m^2*s)', '-D_v/TK*(a_g*gr_y + (1 - a_g)*grad_phi_y*G_n)', 'water flux, y'),
    ('J_z', 'kg/(m^2*s)', '-D_v/TK*(a_g*gr_z + (1 - a_g)*grad_phi_z*G_n)', 'water flux, z'),
    ('C_g', 'J/(m^3*K)', 'p_atm*M_a*c_a/(N_A*k_B*T0K)', 'volumetric heat capacity of pore air at T_0 (ideal gas, S038/S050)'),
    ('k_v', 'W/(m*K)', 'k_i*w_wt*phi + k_a*w_wt*(1 - phi) + k_r*(1 - w_wt)', 'conductivity (S050)'),
    ('C_v', 'J/(m^3*K)', 'c_i*rho_i*w_wt*phi + C_g*w_wt*(1 - phi) + c_r*rho_r*(1 - w_wt)', 'volumetric heat capacity (S050)'),
    ('C_v_t', 'J/(m^3*K*s)', 'w_wt*phi_t*(c_i*rho_i - C_g)', 'time derivative of C_v at fixed psi_s'),
    ('U_s', '1', 'rho_v/rho_vs - 1', 'supersaturation'),
    ('eps_rho', '1', '(1/100)*gamma_iv*m_w/(rho_i*k_B*T0K*R_ref)', 'relative vapor-density accuracy target (S071 S9)'),
    ('rho_fl', 'kg/m^3', 'eps_rho*rho_vs', 'floor of the limiter denominator (S078 S10)'),
    ('G_lim', '1/s', 'Max(0, eps_v*rho_vs/Max(rho_v, rho_fl) - 1)*(phi_t + Abs(phi_t))/2',
     'floored growth limiter (S078 S10); (phi_t + Abs(phi_t))/2 = Max(phi_t, 0) written without a unit mismatch'),
    ('lam_c', '1', 'sqrt(2)*W*rho_i*k_B*TK/(6*gamma_iv*m_w)', 'coupling constant sqrt2 W/(6 d_0) (S041)'),
    ('a_e', '1', 'a_k - pi*delta_a/4', 'kinetic constant with the normal enhancement, 0.5538925 (S078 S6)'),
    ('tau_S041', 's', 'W**2*rho_i*k_B*TK*(rho_i*sqrt(2*pi*m_w/(k_B*TK))/alpha_c + a_e*(rho_i - rho_vs)*W/D_v)/(rho_vs*gamma_iv*m_w)',
     'relaxation time (S041 R2 with a_e, S078 S6)'),
    ('s_bar', '1', 'Min(Max(lam_c*U_s, -s_cap), s_cap)', 'clipped tilt (S049 S5)'),
    ('Q_s', '1', '1 + q_2*s_bar**2 + q_4*s_bar**4 + q_6*s_bar**6 + q_8*s_bar**8', 'tilt factor Q (S049 S5)'),
    ('tau_phi', 's', 'tau_S041/Q_s', 'U-dependent relaxation time (S050 S2)'),
    ('m_t', 'kg/(m^3*s)', 'w_wt*(rho_i*phi_t + a_g_t*rho_v + a_g*rho_v_t)', 'd_t[w(rho_i phi + a_g rho_v)] at fixed psi_s'),
    ('e_t', 'W/m^3', 'C_v_t*(T - temp0) + C_v*T_t + L_sub*w_wt*(a_g_t*rho_v + a_g*rho_v_t)',
     'd_t[C(T - T_0) + L_sub w a_g rho_v] at fixed psi_s'),
]

equations = {
    'psi_s': dict(F0='psi_s - pore_mask',
                  F1=['ell_s**2*grad_psi_s_x', 'ell_s**2*grad_psi_s_y', 'ell_s**2*grad_psi_s_z'],
                  description='smoothing of the pore mask (S050 S1); natural or periodic boundary condition only'),
    'phi': dict(F0=('w_wt*tau_phi*(phi_t + G_lim) + 2*S_sh*phi*(1 - phi)*(1 - 2*phi) '
                    '- 30*S_sh*lam_c*phi**2*(1 - phi)**2*U_s - sqrt(2)*W*cos(theta)*phi*(1 - phi)*gpsi_n'),
                F1=['S_sh*W**2*grad_phi_x', 'S_sh*W**2*grad_phi_y', 'S_sh*W**2*grad_phi_z'],
                description='phase field with wetting (S078 S12); dimensionless, not a conservation law'),
    'rho_v': dict(F0='-m_t', F1=['S_sh*J_x', 'S_sh*J_y', 'S_sh*J_z'],
                  description='water mass (ice + vapor) per unit volume, kg m^-3 s^-1; F1 = psi J is the physical water flux (S078 S3)'),
    'T': dict(F0='-e_t', F1=['-k_v*grad_T_x + L_sub*S_sh*J_x', '-k_v*grad_T_y + L_sub*S_sh*J_y',
                             '-k_v*grad_T_z + L_sub*S_sh*J_z'],
              description='thermal energy per unit volume, W m^-3; F1 = -k grad T + L_sub psi J is the physical energy flux (S078 S3)'),
}

W_MAP = ('(delta_w + (1 - delta_w)*(2*Min(Max(psi_s, 0), 1/2))**(ell_s/xi_g)'
         '*(1 - (2 - 2*Max(Min(psi_s, 1), 1/2))**(ell_s/xi_g)/2))')
P_W = 'Min(Max((ice_fraction + gas_fraction - delta_w)/(1 - delta_w), 0), 1)'
PSI_BACK = ('(2*Min({p}, 1/2))**(xi_g/ell_s)/2 + 1/2 - (2 - 2*Max({p}, 1/2))**(xi_g/ell_s)/2').format(p=P_W)
PHI_BACK = 'Min(Max(ice_fraction/Max(ice_fraction + gas_fraction, delta_w), 0), 1)'

fields = [
    dict(name='psi_s', units='1', test_range=[0.55, 0.95], grain_value=PSI_BACK, description=(
        'smoothed pore indicator (S049 S7, S050 S1), in [0, 1] by the maximum principle; no bounds, because a '
        'discrete overshoot of the spline solution is allowed and cut off by the clamp in S_sh (S050 S7). Time '
        'independent: recomputed from pore_mask at the first solve of every run and restart. Physical everywhere; '
        'its grain_value is its back map.')),
    dict(name='phi', units='1', test_range=[0.1, 0.9], bounds=[0, 1], grain_value=0, description=(
        'ice phase field, 1 in ice, 0 in gas (S050); value 0 inside grains (S078 S13)')),
    dict(name='rho_v', units='kg/m^3', test_range=[RHO_VS0 + '*(199/200)', RHO_VS0 + '*(201/200)'],
         bounds=[0, 'rho_i'], grain_value='rho_v', description=(
             'water vapor density per unit gas volume; inside grains frozen at its given value, no meaning there (S078 S13)')),
    dict(name='T', units='K', test_range=['temp0 - 1/100', 'temp0 + 1/100'], grain_value='T', description=(
        'temperature in degrees C (solver convention), continuous through ice, gas and grain; physical everywhere')),
]

notes = (
    'S086 model file: the S078 equation set (normal-enhanced vapor mobility, a_e = a_k - pi delta_a/4 = 0.5538925, '
    'floored G_lim) with rho_vs and D_v from parameters.json (user_selected_laws), and the value rule for the '
    '90 x 48 um sample: square elements h = 0.15 um (600 x 320, 775,376 unknowns), W = 0.15 um, xi_g = 0.1069 um, '
    'ell_s = 0.6124 um, m_sh = 5.726, delta_g = h/2. '
    'NOTES. (1) Restart: psi_s has no time derivative and is recomputed from pore_mask at the first solve; the water '
    'and energy storages use w d_t(.) because d_t psi_s = 0 (S050 S4), so a restart guess of psi_s moves no water or '
    'energy. Restart from the saved fields; from_contract is exact for consistent fractions (round trip). '
    '(2) phi Newton tolerance: in ice a_g = delta_a + (1 - delta_a)(1 - phi); a Newton error eps in phi adds eps to '
    'a_g, so the absolute Newton tolerance on phi must be well below delta_a = 1e-5 (for example 1e-7) for the leak '
    'bound to hold. (3) Floor: G_lim uses Max(rho_v, rho_fl), rho_fl = eps_rho rho_vs; below rho_fl growth continues '
    'at up to eps_rho/eps_v <= 5.5e-4 of the unlimited rate, estimated undershoot <= 9.6e-6 rho_vs (S078 S11). '
    '(4) rho_v in [0, rho_i]: a trial state outside is a domain error and the line search backs off. phi in [0, 1] '
    'likewise; within these bounds the clamp in a_g is inactive and a_g_t is its exact chain rule. '
    '(5) Max/Min/Abs terms (S_sh, dS_sh, a_g, gpsi_n, G_lim incl. Max(phi_t, 0) and Max(rho_v, rho_fl), s_bar) need '
    'piecewise Jacobians; test ranges are away from their kinks. '
    'KNOWN LIMITS at h = 0.15 um (S078/S071 formulas): c_t = 3.737 um; delta_a bound 2.03e-5, met by 1e-5 (leak ratio '
    '4.93e-3); thinnest ice with <= 1% leak 6.82 um (alpha_c = 1e-4) and 4.05 um (alpha_c = 1e-3); initial-ice loss '
    '1.07% for a 5 um layer; largest tilt 0.213 at 193 K, alpha_c = 1e-3 (< s_cap = 0.5). Staircase: a 0/1 mask tilts '
    'the wall by 11.1 deg (ell_s lower bound fails; area-fraction masks pass). Test-geometry minimums (S085): '
    'ell_T >= 19.9/15.8 um, ell_c >= 5.16 um, wall error d_0/xi_g = 0.89-1.26%; at h = 0.15 um these are '
    '20.2/16.1 um, 5.24 um and 0.88-1.24%. Boundary conditions: psi_s natural or periodic only.')

model = dict(
    name='regolith_ice_S086',
    description=notes,
    fields=fields,
    aux=[dict(name='pore_mask', units='1', default=1,
              description='grain geometry: 1 in the pore space, 0 in a grain, at the mesh nodes; enters only R_psi_s')],
    params=params,
    functions=[dict(name=n, units=u, expr=e, description=d) for (n, u, e, d) in functions],
    equations=equations,
    to_contract=dict(ice_fraction=W_MAP + '*phi', gas_fraction=W_MAP + '*(1 - phi)', T='T', rho_v='rho_v'),
    from_contract=dict(psi_s=PSI_BACK, phi=PHI_BACK, rho_v='rho_v', T='T'),
)

json.dump(model, open('model.json', 'w'), indent=1)
print('wrote model.json:', len(params), 'params,', len(functions), 'functions')
