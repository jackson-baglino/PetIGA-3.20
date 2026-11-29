"""Build model.json from S078 as consolidated by S087 (task S088)."""
import json

P = json.load(open('inputs/parameters.json'))


def pj(group, key):
    return P[group][key]['value']


params = []


def par(name, units, desc, **kw):
    d = {'name': name, 'units': units, 'description': desc}
    d.update(kw)
    params.append(d)


# ---- run conditions -------------------------------------------------------
par('temp0', 'K', 'run temperature in degrees C (solver convention); also the energy reference T_0 of S050/S087', **{'from': 'temp0'})
par('alpha_c', '1', 'condensation coefficient, run condition, range [1e-4, 1] (parameters.json)', condition='alpha_c')
par('theta', 'radian', 'Young contact angle of ice on the grain, run condition in radians, range [20, 160] degrees (parameters.json)', condition='theta')

# ---- parameters.json -------------------------------------------------------
par('rho_i', 'kg/m^3', 'ice density (parameters.json ice.rho_i)', value=pj('ice', 'rho_i'))
par('k_i', 'W/(m*K)', 'ice conductivity (parameters.json ice.k_i)', value=pj('ice', 'k_i'))
par('c_i', 'J/(kg*K)', 'ice specific heat (parameters.json ice.c_i)', value=pj('ice', 'c_i'))
par('T_m', 'K', 'melting temperature of ice in degrees C, upper end of the temperature range (parameters.json ice.T_m)', value=pj('ice', 'T_m'))
par('T_lo_C', 'K', 'lowest temperature of the brief in degrees C (parameters.json conditions.temperature)', value=P['conditions']['temperature']['value'][0])
par('p_gas', 'Pa', 'pore gas pressure, 1 atm (parameters.json conditions.pressure)', value=P['conditions']['pressure']['value'])
par('M_a', 'kg/mol', 'molar mass of dry air (parameters.json pore_gas_air.M_a)', value=pj('pore_gas_air', 'M_a'))
par('k_a', 'W/(m*K)', 'air conductivity (parameters.json pore_gas_air.k_a)', value=pj('pore_gas_air', 'k_a'))
par('c_a', 'J/(kg*K)', 'air specific heat at constant pressure (parameters.json pore_gas_air.c_a; flagged there for the user)', value=pj('pore_gas_air', 'c_a'))
par('rho_r', 'kg/m^3', 'grain density (parameters.json regolith.rho_r)', value=pj('regolith', 'rho_r'))
par('k_r', 'W/(m*K)', 'grain conductivity (parameters.json regolith.k_r)', value=pj('regolith', 'k_r'))
par('c_r', 'J/(kg*K)', 'grain specific heat (parameters.json regolith.c_r)', value=pj('regolith', 'c_r'))
par('L_sub', 'J/kg', 'latent heat of sublimation (parameters.json)', value=pj('water_vapor_and_phase_change', 'L_sub'))
par('gamma_iv', 'J/m^2', 'ice-vapor surface energy (parameters.json)', value=pj('water_vapor_and_phase_change', 'gamma_iv'))
par('m_w', 'kg', 'mass of a water molecule (parameters.json)', value=pj('water_vapor_and_phase_change', 'm_w'))
par('k_B', 'J/K', 'Boltzmann constant (parameters.json constants.k_B)', value=pj('constants', 'k_B'))
par('N_A', '1/mol', 'Avogadro constant (parameters.json constants.N_A)', value=pj('constants', 'N_A'))
U = P['user_selected_laws']
for k, u in [('k_p0', 'K'), ('k_p1', '1'), ('k_p2', '1/K'), ('k_p3', '1/K^2'), ('k_p4', '1/K^3'), ('k_p5', '1')]:
    par(k, u, 'coefficient of the saturation vapor pressure law P_vs(T) (parameters.json user_selected_laws.%s)' % k, value=U[k]['value'])
par('P_u', 'Pa', 'unit of the vapor-pressure law: P_vs is in Pa (parameters.json user_selected_laws.vapor_pressure_ice)', value=1)
par('T_u', 'K', 'unit of temperature in the vapor-pressure law: ln T with T in K (parameters.json user_selected_laws.vapor_pressure_ice)', value=1)
par('D_wa0', 'm^2/s', 'vapor diffusivity in air at T_wa0 and 1 atm (parameters.json user_selected_laws.D_wa0)', value=U['D_wa0']['value'])
par('T_wa0', 'K', 'reference temperature of the diffusivity law (parameters.json user_selected_laws.T_wa0)', value=U['T_wa0']['value'])
par('n_wa', '1', 'temperature exponent of the diffusivity law (parameters.json user_selected_laws.n_wa)', value=U['n_wa']['value'])
par('T_abs', 'K', 'offset from degrees C to kelvin', value=273.15)

# ---- derived numbers (S087 part A and the steps it cites) -----------------
par('n_rho', '1', 'inverse fraction of the Gibbs-Thomson shift in the vapor accuracy target eps_rho; derived in S087 S4 (S071 S9), admissible range [100, 167.2]', value=100)
par('R_ref', 'm', 'largest ice radius whose Gibbs-Thomson shift is resolved, L_y/2 of the 90 x 48 um sample (requirement 4.10); S087 S4', value=2.4e-05)
par('c_g', '1', "coefficient of g'(phi) = c_g phi^2 (1-phi)^2, the inverse of int_0^1 p^2(1-p)^2 dp; derived in S087 S2, exact (no range)", value=30)
par('a_k', '1', 'S041 thin-interface kinetic constant F_hat - K_hat = 0.4901291 + 0.0637712; recomputed in S087 S1, exact to 7 digits (no free range)', value=0.5539003)
par('delta_w', '1', 'storage-weight floor of w; S087 S6 (S043, S048 S11), admissible range [eps_mach/delta_a, 1e-5] = [2.2e-11, 1e-5]', value=1e-06)
par('delta_a', '1', 'gas-factor floor and projector regularization; S087 S7 (S071, S078 S9), admissible range [3.3e-7, 2.03e-5] at W = 0.15 um', value=1e-05)
par('eps_v', '1', 'growth-limiter threshold of G_lim (S039, S078 S10); value 0.02 from the answer to S087.Q2; admissible range (eps_rho, 0.99823) (S087 S5). The undershoot it bounds is an estimate, not a proof; its rate effect is at most eps_rho/eps_v (<= 2.8e-5)', value=0.02)
par('q_2', '1', 's^2 coefficient of the Q(s) fit, S049 S5, recomputed in S087 S3 (fit residual <= 3.8e-4 on |s| <= s_cap)', value=1.9582)
par('q_4', '1', 's^4 coefficient of the Q(s) fit, S049 S5, recomputed in S087 S3', value=-7.5986)
par('q_6', '1', 's^6 coefficient of the Q(s) fit, S049 S5, recomputed in S087 S3', value=24.7965)
par('q_8', '1', 's^8 coefficient of the Q(s) fit, S049 S5, recomputed in S087 S3', value=-34.8477)
par('s_cap', '1', 'tilt clip of s_bar and range of the Q fit, 1/2 (S049; S087)', value=0.5)
# lengths and tolerances used in the resolution bounds (S087 A3, from S048/S049)
par('L_x', 'm', 'sample length in x, 90 um (requirement 4.10); mesh spacing h = L_x/600 = 0.15 um, 600 x 320 elements (S087 S8)', value=9e-05)
par('kappa_gmax', '1/m', 'largest grain-surface curvature 1/(2.5 um) (S049 A5, S087 A3). Known limit (not a bound): xi_g kappa_gmax = 0.060 > 0.05 at xi_g = h, so the 5% target holds only for grain radii >= 3.0 um (S087 S14)', value=400000.0)
par('eps_chi', '1', 'allowed (W chi)^2, 0.04 (S048; S087 A3)', value=0.04)
par('R_min', 'm', 'smallest ice radius of curvature to be represented, 2.5 um (S087 A3); at h = 0.15 um it must be >= W/sqrt(eps_chi) = 0.75 um (S087 S13)', value=2.5e-06)
par('U_imax', '1', 'largest interface supersaturation in a simulation, 0.008 (S087 A3); at h = 0.15 um it must be <= 0.0133 (S087 S13)', value=0.008)
par('eps_q', '1', 'allowed relative flux error across a gas layer, 0.05 (S048; S087 A3)', value=0.05)
par('ell_T', 'm', 'thinnest gas layer carrying a heat or vapor flux in a test, 25 um (S087 A3); at h = 0.15 um it must be >= 22.5 um (S087 S14)', value=2.5e-05)
par('J_k', '1', 'ice-air jump coefficient ln(k_i/k_a)/sqrt2 = 3.352 (S042)', value=3.352)
par('G_g', '1', 'gas-gradient coefficient 3.3612 (S042)', value=3.3612)
par('m_ra', '1', 'grain-air interface-resistance coefficient 3.7532 (S043)', value=3.7532)
par('b_min', 'm', 'thinnest grain, neck or pore throat, 5 um (S087 A3); at h = 0.15 um it must be >= 2.34 um (S087 S14)', value=5e-06)
par('x_leak', '1', 'leak-law root at m = 4.0825 (S049 S9 law), 15.614 (S087 S12)', value=15.614)
par('eps_c', '1', 'allowed relative contact-length error, 0.1 (S047/S048; S087 A3)', value=0.1)
par('ell_c', 'm', 'smallest ice-grain contact length to be represented, 7 um (S087 A3). Known limit (not a bound): the Yu angle trend needs ell_c >= 7.35 um at xi_g = h (S087 S14); the foot bound needs >= 6.27 um', value=7e-06)
par('eps_th', '1', 'allowed contact-angle error, 2 degrees in radians, 0.0349 (S048; S087 A3)', value=0.0349)
par('chi_c', '1/m', 'ice-surface curvature at a contact line, 2e5 1/m (S048)', value=200000.0)
par('c_ang', '1', 'coefficient of the contact-angle lower bound on xi_g, 0.2235172 (S048, S049; S087 entry 79)', value=0.2235172)
par('ell_thin', 'm', 'upper bound on ell_s from the thin-feature threshold b_th(ell_s) <= b_min, 1.5978 um (S087 S15)', value=1.5978e-06)
par('ell_leak', 'm', 'upper bound on ell_s from the leak law x_leak(m) xi_g <= b_min (m <= 16.72), 2.5082 um (S087 S15)', value=2.5082e-06)

# ---- resolution lengths (S087 part C) --------------------------------------
d0lo = 'gamma_iv*m_w/(rho_i*k_B*(T_abs + T_lo_C))'
d0hi = 'gamma_iv*m_w/(rho_i*k_B*(T_abs + T_m))'
W_lo = 'Max(delta_a*n_rho*R_ref, eps_chi**(1/2)*%s/(1 - eps_v))' % d0lo
W_hi = ('Min(eps_chi**(1/2)*R_min, Min(6*s_cap*%s/(2**(1/2)*U_imax), '
        'Min(eps_q*ell_T/(2*J_k*(1 - k_a/k_i)), eps_q*ell_T/(2*G_g))))' % d0hi)
par('W', 'm', 'ice-gas interface width (numerical length). Value h = L_x/600 = 0.15 um (S087 S8). Bounds: lower from delta_a <= W/(n_rho R_ref) (S087 S7) and eps_v < 1 - sqrt(eps_chi) d_0(T_lo)/W (S087 S5); upper from (W chi)^2 <= eps_chi at R_min, the tilt cap at U_imax, and the heat and Gibbs-Thomson flux errors across ell_T (S049, S087 S13)',
    resolution={'bounds': [W_lo, W_hi], 'choice': 'L_x/600', 'elements_per_length': 1,
                'derived_in': ['S041', 'S048', 'S049', 'S078', 'S087']})
xi_lo = 'c_ang*cos(theta)**2*W**2*chi_c/(eps_th*sin(theta))'
xi_hi = ('Min(eps_q*ell_T/(2*m_ra), Min(b_min/x_leak, '
         '(eps_c*ell_c*sin(theta) - log(2)/2**(1/2)*W)/Abs(cos(theta))))')
par('xi_g', 'm', 'width of the sharpened wall indicator S_sh (numerical length). Value h = L_x/600 = 0.15 um; mesh rule at least 1 element (S087 S8). Bounds: lower from the contact-angle error; upper from the heat flux across ell_T, the leak through b_min and the contact foot (S049, S087 S14). Known limits, not bounds: grain curvature xi_g kappa_gmax = 0.060 at radius 2.5 um (5% target not met) and contact length >= 7.35 um (test value 7 um below it) (S087 S14)',
    resolution={'bounds': [xi_lo, xi_hi], 'choice': 'L_x/600', 'elements_per_length': 1,
                'derived_in': ['S048', 'S049', 'S087']})
ell_hi = 'Min((L_x/(600*kappa_gmax))**(1/2), Min(ell_thin, ell_leak))'
par('ell_s', 'm', 'smoothing length of psi_s (numerical length). Value sqrt(2 delta_g/kappa_gmax) with delta_g = h/2, = 0.6124 um = 4.08 h (S087 S8). Bounds for a resolved (area-fraction) mask: lower max(h, xi_g, 0.747 h) = xi_g (mesh rule ell_s >= h and m_sh >= 1); upper min(sqrt(2 delta_g/kappa_gmax), thin-feature 1.598 um, leak 2.508 um) (S087 S15). The 0/1 staircase tilt (11 deg at ell_s = 4.08 h) is a known limit, not a bound',
    resolution={'bounds': ['xi_g', ell_hi], 'choice': '(L_x/(600*kappa_gmax))**(1/2)',
                'elements_per_length': 4.08248, 'derived_in': ['S049', 'S087']})

# ---- functions ---------------------------------------------------------------
F = []


def fn(name, units, expr, desc):
    F.append({'name': name, 'units': units, 'expr': expr, 'description': desc})


fn('T_K', 'K', 'T + T_abs', 'absolute temperature from the solver temperature in degrees C')
fn('T0_K', 'K', 'temp0 + T_abs', 'absolute run temperature T_0')
fn('P_vs', 'Pa', 'P_u*exp(k_p0/T_K + k_p1 + k_p2*T_K + k_p3*T_K**2 + k_p4*T_K**3 + k_p5*log(T_K/T_u))', 'saturation vapor pressure over flat ice (parameters.json user_selected_laws; T in K)')
fn('rho_vs', 'kg/m^3', 'm_w*P_vs/(k_B*T_K)', 'saturation vapor density over flat ice')
fn('D_v', 'm^2/s', 'D_wa0*(T_K/T_wa0)**n_wa', 'vapor diffusivity in air at 1 atm (parameters.json user_selected_laws)')
fn('beta_sub', 's/m', '(2*pi*m_w/(k_B*T_K))**(1/2)/alpha_c', 'Hertz-Knudsen coefficient (parameters.json interface_relations)')
fn('d_0', 'm', 'gamma_iv*m_w/(rho_i*k_B*T_K)', 'capillary length at the local temperature')
fn('C_g', 'J/(m^3*K)', 'p_gas*M_a*c_a/(N_A*k_B*T0_K)', 'volumetric heat capacity of the pore air at T_0 (S038/S050)')
fn('eps_rho', '1', 'gamma_iv*m_w/(n_rho*rho_i*k_B*T0_K*R_ref)', 'vapor accuracy target d_0(T_0)/(n_rho R_ref) (S087 S4)')
fn('cos_theta', '1', 'cos(theta)', 'cosine of the contact angle')
fn('m_sh', '1', 'ell_s/xi_g', 'sharpening exponent (S087 S8), 4.0825 at the chosen lengths')
fn('S_sh', '1', '(2*Min(Max(psi_s, 0), 1/2))**m_sh*(1 - (2 - 2*Max(Min(psi_s, 1), 1/2))**m_sh/2)', 'sharpened wall indicator psi = S_m(psi_s) (S071 product form; S087)')
fn('dS_sh', '1', 'm_sh*((2*Min(Max(psi_s, 0), 1/2))**(m_sh - 1) + (2 - 2*Max(Min(psi_s, 1), 1/2))**(m_sh - 1) - 1)', 'derivative dS_sh/dpsi_s, in [0, m_sh], 0 outside [0, 1] (S087 S9)')
fn('gpsi_n', '1/m', '(dS_sh**2*(grad_psi_s_x**2 + grad_psi_s_y**2 + grad_psi_s_z**2) + delta_a**2/W**2)**(1/2)', 'floored norm of grad S_sh(psi_s) (S087 S10)')
fn('F_wet', '1', '2**(1/2)*W*cos_theta*phi*(1 - phi)*gpsi_n', 'wetting term of the phase-field equation (S087 S11)')
fn('w_wt', '1', 'delta_w + (1 - delta_w)*S_sh', 'pore weight (S050, S087)')
fn('a_g', '1', 'delta_a + (1 - delta_a)*Min(Max(1 - phi, 0), 1)', 'floored, clamped gas factor (S071, S087)')
fn('da_g', '1', '-(1 - delta_a)', 'derivative of a_g with respect to phi on the admissible range 0 <= phi <= 1 (phi bounds), where the clamp of a_g is inactive')
fn('N_pr', '1/m^2', 'grad_phi_x**2 + grad_phi_y**2 + grad_phi_z**2 + delta_a**2/W**2', 'regularized |grad phi|^2 (S078 S1)')
fn('gRT_x', 'K*kg/m^4', 'T_K*grad_rho_v_x + rho_v*grad_T_x', 'x component of grad(rho_v T), T in K')
fn('gRT_y', 'K*kg/m^4', 'T_K*grad_rho_v_y + rho_v*grad_T_y', 'y component of grad(rho_v T)')
fn('gRT_z', 'K*kg/m^4', 'T_K*grad_rho_v_z + rho_v*grad_T_z', 'z component of grad(rho_v T)')
fn('G_n', 'K*kg/m^3', '(grad_phi_x*gRT_x + grad_phi_y*gRT_y + grad_phi_z*gRT_z)/N_pr', 'projected gradient (S078 S2)')
fn('J_x', 'kg/(m^2*s)', '-D_v*(a_g*gRT_x + (1 - a_g)*grad_phi_x*G_n)/T_K', 'x component of the vapor flux per gas-weighted area (S078 S2)')
fn('J_y', 'kg/(m^2*s)', '-D_v*(a_g*gRT_y + (1 - a_g)*grad_phi_y*G_n)/T_K', 'y component of the vapor flux (S078 S2)')
fn('J_z', 'kg/(m^2*s)', '-D_v*(a_g*gRT_z + (1 - a_g)*grad_phi_z*G_n)/T_K', 'z component of the vapor flux (S078 S2)')
fn('k_v', 'W/(m*K)', 'k_i*w_wt*phi + k_a*w_wt*(1 - phi) + k_r*(1 - w_wt)', 'conductivity (S050)')
fn('C_v', 'J/(m^3*K)', 'c_i*rho_i*w_wt*phi + C_g*w_wt*(1 - phi) + c_r*rho_r*(1 - w_wt)', 'volumetric heat capacity (S050)')
fn('U_s', '1', 'rho_v/rho_vs - 1', 'supersaturation relative to flat ice')
fn('rho_fl', 'kg/m^3', 'eps_rho*rho_vs', 'floor of the limiter denominator (S078 S10)')
fn('G_lim', '1/s', 'Max(0, eps_v*rho_vs/Max(rho_v, rho_fl) - 1)*Max(phi_t, 0)', 'growth limiter (S039, S078 S10)')
fn('lam_c', '1', '2**(1/2)*W/(6*d_0)', 'coupling constant sqrt2 W/(6 d_0(T)) (S041, S087 S2)')
fn('a_e', '1', 'a_k - pi/4*delta_a', 'kinetic constant with the projector shift (S078 S6)')
fn('tau_S041', 's', 'W**2*(rho_i*beta_sub + a_e*(rho_i - rho_vs)*W/D_v)/(rho_vs*d_0)', 'relaxation time of S041 with a_e (S078 S6)')
fn('s_bar', '1', 'Min(Max(lam_c*U_s, -s_cap), s_cap)', 'clipped tilt (S049)')
fn('Q_s', '1', '1 + q_2*s_bar**2 + q_4*s_bar**4 + q_6*s_bar**6 + q_8*s_bar**8', 'fitted travelling-wave ratio Q(s_bar) (S049 S5, S087 S3)')
fn('tau_phi', 's', 'tau_S041/Q_s', 'relaxation time (S049, S087)')
fn('m_t', 'kg/m^3', 'w_wt*(rho_i*phi + a_g*rho_v)', 'stored water mass per unit volume (S087 S11)')
fn('C_v_t', 'J/m^3', 'C_v*(T - temp0)', 'sensible heat per unit volume C (T - T_0) (S087 S11; T - T_0 is the same in degrees C and K)')
fn('e_t', 'J/m^3', 'C_v_t + L_sub*w_wt*a_g*rho_v', 'stored energy per unit volume (S087 S11)')
fn('w_dt', '1/s', '(1 - delta_w)*dS_sh*psi_s_t', 'time derivative of w_wt by the chain rule')
fn('dm_dt', 'kg/(m^3*s)', 'w_dt*(rho_i*phi + a_g*rho_v) + w_wt*(rho_i*phi_t + da_g*phi_t*rho_v + a_g*rho_v_t)', 'time derivative of m_t by the chain rule (exact for 0 <= phi <= 1)')
fn('dC_dt', 'J/(m^3*K*s)', 'w_dt*(c_i*rho_i*phi + C_g*(1 - phi) - c_r*rho_r) + w_wt*(c_i*rho_i - C_g)*phi_t', 'time derivative of C_v by the chain rule')
fn('de_dt', 'W/m^3', 'dC_dt*(T - temp0) + C_v*T_t + L_sub*(w_dt*a_g*rho_v + w_wt*da_g*phi_t*rho_v + w_wt*a_g*rho_v_t)', 'time derivative of e_t by the chain rule (exact for 0 <= phi <= 1)')

# ---- equations -------------------------------------------------------------
eqs = {
    'psi_s': {'F0': 'psi_s - pore_mask', 'F1': 'ell_s**2*grad_psi_s_i',
              'description': 'R_psi_s = psi_s - pore_mask - div(ell_s^2 grad psi_s) = 0 (S043/S049; S078)'},
    'phi': {'F0': 'w_wt*tau_phi*(phi_t + G_lim) + 2*S_sh*phi*(1 - phi)*(1 - 2*phi) - c_g*S_sh*lam_c*phi**2*(1 - phi)**2*U_s - F_wet',
            'F1': 'W**2*S_sh*grad_phi_i',
            'description': "R_phi = w tau_phi (phi_t + G_lim) - div(S W^2 grad phi) + S f'(phi) - S lam_c g'(phi) U - F_wet = 0 (S078 S12, S087)"},
    'rho_v': {'F0': '-dm_dt', 'F1': ['S_sh*J_x', 'S_sh*J_y', 'S_sh*J_z'],
              'description': 'water mass: -d_t m_t - div(S_sh J) = 0; F1 = S_sh J is the physical water flux (S078 S3)'},
    'T': {'F0': '-de_dt', 'F1': ['-k_v*grad_T_x + L_sub*S_sh*J_x', '-k_v*grad_T_y + L_sub*S_sh*J_y', '-k_v*grad_T_z + L_sub*S_sh*J_z'],
          'description': 'energy: -d_t e_t - div(-k grad T + L_sub S_sh J) = 0; F1 is the physical energy flux (S078 S3)'},
}

# ---- contract ----------------------------------------------------------------
S_in = '(2*Min(Max(psi_s, 0), 1/2))**(ell_s/xi_g)*(1 - (2 - 2*Max(Min(psi_s, 1), 1/2))**(ell_s/xi_g)/2)'
w_in = '(delta_w + (1 - delta_w)*%s)' % S_in
to_c = {'ice_fraction': '%s*phi' % w_in, 'gas_fraction': '%s*(1 - phi)' % w_in, 'T': 'T', 'rho_v': 'rho_v'}
pc = 'Min(Max((ice_fraction + gas_fraction - delta_w)/(1 - delta_w), 0), 1)'
psi_back = '(2*Min(%s, 1/2))**(xi_g/ell_s)/2 + 1/2 - (2 - 2*Max(%s, 1/2))**(xi_g/ell_s)/2' % (pc, pc)
phi_back = 'Min(Max(ice_fraction/Max(ice_fraction + gas_fraction, delta_w), 0), 1)'
from_c = {'psi_s': psi_back, 'phi': phi_back, 'rho_v': 'rho_v', 'T': 'T'}

rvs0 = ('m_w*P_u*exp(k_p0/(temp0 + T_abs) + k_p1 + k_p2*(temp0 + T_abs) + k_p3*(temp0 + T_abs)**2 + '
        'k_p4*(temp0 + T_abs)**3 + k_p5*log((temp0 + T_abs)/T_u))/(k_B*(temp0 + T_abs))')
fields = [
    {'name': 'psi_s', 'units': '1',
     'description': 'smoothed pore indicator (S043/S049), time independent, in [0, 1] by the maximum principle; no bounds are set because it is fixed by the mask. Inside grains: its physical value (small, smooth); grain_value equals the back map, so the round trip is exact there',
     'test_range': ['3/5', '19/20'],'grain_value': psi_back},
    {'name': 'phi', 'units': '1',
     'description': 'ice phase field, 1 in ice, 0 in gas; bounded by [0, 1] (requirement 4.8: ice_fraction = w phi >= 0 and gas_fraction = w (1 - phi) >= 0). Inside grains: stays at its initial value (0 when no ice is given there); grain_value equals the back map ice_fraction/(ice_fraction + gas_fraction), finite where both are 0',
     'test_range': ['1/10', '9/10'], 'bounds': [0, 1], 'grain_value': phi_back},
    {'name': 'rho_v', 'units': 'kg/m^3',
     'description': 'vapor density per unit gas volume; never negative (requirement 4.8). Inside grains: no physical meaning, nearly frozen (storage weight delta_w delta_a-scale); grain_value is the contract rho_v itself',
     'test_range': ['(1 - 1/200)*' + rvs0, '(1 + 1/200)*' + rvs0], 'bounds': [0, 'rho_i'], 'grain_value': 'rho_v'},
    {'name': 'T', 'units': 'K',
     'description': 'temperature in degrees C (solver convention), continuous through ice, gas and grain; lower bound absolute zero (T + T_abs > 0, where the laws are defined), upper bound loose. Inside grains: physical; grain_value is the contract T itself',
     'test_range': ['temp0 - 1/100', 'temp0 + 1/100'], 'bounds': ['-T_abs', 'T_abs'], 'grain_value': 'T'},
]

model = {
    'name': 'ice_regolith_pf',
    'description': ('Pore-scale phase-field model of water ice in regolith pores: S078 as consolidated by S087 (task S088). '
                    'Fields psi_s (smoothed pore indicator from pore_mask), phi (ice phase field), rho_v (vapor density per gas volume), T (degrees C). '
                    'Mass and energy equations are per unit volume with F1 the physical flux. Mesh h = L_x/600 = 0.15 um (600 x 320). '
                    'Test-geometry minimums at h = 0.15 um (S087 S13, S14): R_min >= 0.75 um, U_imax <= 0.0133, ell_T >= 22.5 um, b_min >= 2.34 um, ell_c >= 6.27 um (foot). '
                    'Known limits, not bounds: 0/1 staircase tilt of the wall (11 deg at ell_s = 4.08 h; < 2 deg with an area-fraction mask), '
                    'grain curvature xi_g kappa_gmax = 0.060 at radius 2.5 um (5% target needs radius >= 3.0 um), contact length >= 7.35 um for the Yu angle trend (test value 7 um is below it).'),
    'fields': fields,
    'aux': [{'name': 'pore_mask', 'units': '1', 'default': 1, 'description': 'grain geometry: 1 in the pore space, 0 in a grain (area-fraction values allowed); enters only R_psi_s'}],
    'params': params,
    'functions': F,
    'equations': eqs,
    'to_contract': to_c,
    'from_contract': from_c,
}
json.dump(model, open('model.json', 'w'), indent=1)
print('wrote model.json: %d params, %d functions' % (len(params), len(F)))
