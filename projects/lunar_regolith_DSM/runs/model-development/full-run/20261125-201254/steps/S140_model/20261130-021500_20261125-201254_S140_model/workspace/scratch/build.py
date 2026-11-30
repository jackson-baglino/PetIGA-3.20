"""Build model.json from inputs/S123_model.json with exactly the S135 and S139 changes."""
import json

old = json.load(open('inputs/S123_model.json'))

# ---------------------------------------------------------------- params
REMOVE_PARAMS = {'R_gmin', 'b_min', 'm_ra', 'x_leak', 'chi_c', 'ell_st', 'ell_sl', 'c_ext', 'xi_g', 'ell_s'}
PJ = {'rho_i', 'k_i', 'c_i', 'M_a', 'k_a', 'c_a', 'p_a', 'rho_r', 'k_r', 'c_r', 'L_sub', 'gamma_iv', 'm_w', 'k_B',
      'N_A', 'P_1', 'T_1', 'k_p0', 'k_p1', 'k_p2', 'k_p3', 'k_p4', 'k_p5', 'D_wa0', 'T_wa0', 'n_wa'}
params = []
for p in old['params']:
    if p['name'] in REMOVE_PARAMS:
        continue
    q = dict(p)
    n = q['name']
    if n in PJ:
        q['description'] = q['description'].replace('(parameters.json)', '(parameters.json; named in S107 and S139)') \
            if '(parameters.json)' in q['description'] else q['description'] + ' (parameters.json; named in S107)'
    if n == 'temp0':
        q['description'] = 'run temperature in degrees C (solver convention), -80 to 0 C; T_0 = temp0 + T_off in kelvin (S107, S139 T_0)'
    if n == 'alpha_c':
        q['description'] = 'condensation coefficient, 1e-4 to 1 (run condition; beta_sub of S107, S041)'
    if n == 'theta':
        q['description'] = ('Young contact angle of ice on the grain, in radians (run condition; F_wet of S135 S9). '
                            'Guaranteed for 30 to 150 degrees with the mesh-fixed wall band of S_g; about 3 degrees of '
                            'error at 20 and 160 degrees (S135 S15, conditional on A2)')
    if n == 'h_m':
        q['description'] = ('mesh spacing, 600 x 320 square elements on 90 x 48 um; equals W/elements_per_length, '
                            'W being the only resolution length left (S087, S135 S2 band half-width p h/2)')
    if n == 'delta_w':
        q['description'] = 'storage-weight floor and ramp width of phi_e (S087; S135 S4, S139 S3)'
    if n == 'delta_a':
        q['description'] = 'gas-factor floor of a_s and projector regularization (S087; S135 S5)'
    if n == 'T_off':
        q['description'] = 'Celsius offset, equal to T_hi = 273.15 K of S087 (S103 S1, S139 T_off)'
    if n == 'R_ref':
        q['description'] = 'largest ice radius whose Gibbs-Thomson shift is resolved, L_y/2 (S087 S4, eps_rho)'
    if n == 'W':
        q['description'] = ('ice-gas interface width (numerical length), the only resolution length of the model. '
                            'Upper bounds: curvature, heat jump, Gibbs-Thomson gas gradient, coupling at T_hi (S087 S13); '
                            'lower bound: mesh rule W >= h (S085, S087).')
    params.append(q)

# ---------------------------------------------------------------- functions
keep_old = {f['name']: f for f in old['functions']}
def F(name, units, expr, desc):
    return {'name': name, 'units': units, 'expr': expr, 'description': desc}
def K(name, desc=None):
    f = dict(keep_old[name])
    if desc:
        f['description'] = desc
    return f

functions = [
    K('T_0', 'run temperature in kelvin and energy reference (S107, S139 T_0)'),
    K('P_vs', 'saturation vapor pressure over flat ice (parameters.json law; S107)'),
    K('rho_vs', 'saturation vapor density over flat ice (S107, S139 rho_vs)'),
    K('D_v', 'vapor diffusivity in air at 1 atm (parameters.json law; S107, S139 D_v)'),
    K('beta_sub', 'Hertz-Knudsen coefficient (parameters.json relation; S041, S107)'),
    K('d_0', 'capillary length at the local temperature (parameters.json relation; S041, S107)'),
    K('C_g', 'volumetric heat capacity of pore air at T_0 (S091 S11, S139 C_g)'),
    K('eps_rho', 'vapor accuracy target and G_lim floor factor (S087 S4)'),
    K('a_e', 'kinetic constant with the projector shift (S078 S6, S087)'),
    K('cos_theta', 'cosine of the contact angle (S107, S135 S9)'),
    F('S_g', '1', 'Min(Max(pore_mask, 0), 1)',
      'local pore indicator, the clamped geometry input; replaces S_m(psi_s) (S135 S1, S139 S1)'),
    F('w_wt', '1', 'delta_w + (1 - delta_w)*S_g',
      'pore weight, fixed in time (S135 S3, S139 S1)'),
    F('sig_g', '1', 'Max(S_g, delta_w)', 'floored indicator that places the ice-cap ramp (S139 S3)'),
    F('a_r', '1', 'sig_g - delta_w', 'start of the ice-cap ramp, >= 0 (S139 S3)'),
    F('lam_s', '1', 'w_wt/(delta_w + (1 - delta_w)*sig_g)',
      'scale; 1 for S_g >= delta_w, in [1/2, 1] below (S139 S3)'),
    F('kap', '1', '(1 - delta_w)*(1 - sig_g)/(1 - sig_g + delta_w/2)',
      'ramp strength in [0, 1); 0 in the pore (S139 S3)'),
    F('R_ph', '1', 'Min(Max(phi - a_r, 0), delta_w)**2/(2*delta_w) + Max(phi - a_r - delta_w, 0)',
      'C^1 ramp R_delta(phi - a_r) (S135 S4, S139 S4)'),
    F('r_ph', '1', 'Min(Max(phi - a_r, 0), delta_w)/delta_w',
      'ramp slope r_delta(phi - a_r) (S135 S8, S139 S4)'),
    F('phi_e', '1', 'lam_s*(phi - kap*R_ph)',
      'stored ice content; strictly increasing in phi, 0 at phi = 0, w_wt at phi = 1, phi itself where S_g = 1 (S139 S4)'),
    F('dphi_e', '1', 'lam_s*(1 - kap*r_ph)', 'd phi_e/d phi, at least 0.75 delta_w (S139 S4)'),
    F('a_s', '1', 'delta_a + (1 - delta_a)*Min(Max(1 - phi_e/w_wt, 0), 1)',
      'gas share of the pore weight with the delta_a floor; replaces a_g (S135 S5, S139 a_s)'),
    F('gP_n', '1/m', 'sqrt(grad_pore_mask_x**2 + grad_pore_mask_y**2 + grad_pore_mask_z**2 + delta_a**2/W**2)',
      'floored norm of grad pore_mask in the wetting term; replaces gpsi_n (S135 S9, F_wet with |grad P_m|)'),
    F('F_wet', '1', 'sqrt(2)*W*cos_theta*phi*(1 - phi)*gP_n', 'wetting term of the phi equation (S135 S9, S139 F_wet)'),
    K('N_pr', 'regularized |grad phi|^2 (S078 S1, S087, S107)'),
    K('grT_x', 'x component of grad(rho_v T_K) (S078 S2, S107)'),
    K('grT_y', 'y component of grad(rho_v T_K) (S078 S2, S107)'),
    K('grT_z', 'z component of grad(rho_v T_K) (S078 S2, S107)'),
    K('G_n', 'projected gradient (S078 S2, S087, S135 G_n)'),
    F('J_x', 'kg/(m**2*s)', '-D_v*(a_s*grT_x + (1 - a_s)*grad_phi_x*G_n)/T_K',
      'x component of the water flux per gas-weighted area, with a_s (S078 S2, S135 S6); physical flux S_g J'),
    F('J_y', 'kg/(m**2*s)', '-D_v*(a_s*grT_y + (1 - a_s)*grad_phi_y*G_n)/T_K',
      'y component of J (S078 S2, S135 S6); physical flux S_g J'),
    F('J_z', 'kg/(m**2*s)', '-D_v*(a_s*grT_z + (1 - a_s)*grad_phi_z*G_n)/T_K',
      'z component of J (S078 S2, S135 S6); physical flux S_g J'),
    F('k_v', 'W/(m*K)', 'k_i*phi_e + k_a*(w_wt - phi_e) + k_r*(1 - w_wt)', 'conductivity (S135 S6, S139 S1)'),
    F('C_v', 'J/(m**3*K)', 'c_i*rho_i*phi_e + C_g*(w_wt - phi_e) + c_r*rho_r*(1 - w_wt)',
      'volumetric heat capacity (S135 S6, S139 S1)'),
    K('lam_c', 'coupling constant (S041, S087)'),
    K('tau_S041', 'relaxation time of S041 with a_e (S041, S078 S6, S087)'),
    K('U_s', 'supersaturation (S107, S139 U_s)'),
    K('rho_fl', 'floor of the limiter denominator (S078 S10, S087)'),
    K('G_lim', 'growth limiter (S078, S087, S139 G_lim)'),
    K('s_bar', 'clipped tilt (S087 S3, S050)'),
    K('Q_s', 'fitted travelling-wave ratio (S087 S3)'),
    K('tau_phi', 'phase-field relaxation time (S087, S139 tau_phi)'),
    K('f_dw', 'double-well derivative f\'(phi) (S087, S139 f_dw)'),
    K('g_tl', 'tilt derivative g\'(phi) (S087 S2, S139 g_tl)'),
    F('m_t', 'kg/m**3', 'rho_i*phi_e + rho_v*w_wt*a_s',
      'stored water mass per unit volume (diagnostic; S135 S6, S139 S1)'),
    F('e_t', 'J/m**3', 'C_v*(T_K - T_0) + L_sub*rho_v*w_wt*a_s',
      'stored energy per unit volume relative to T_0 (diagnostic; S135 S6, S139 S1)'),
    F('dm_dt', 'kg/(m**3*s)', '(rho_i - (1 - delta_a)*rho_v)*dphi_e*phi_t + w_wt*a_s*rho_v_t',
      'time derivative of m_t by the chain rule, d_t w = 0, clamp of a_s inactive (S139 S8)'),
    F('de_dt', 'W/m**3',
      'C_v*T_K_t + (T_K - T_0)*(c_i*rho_i - C_g)*dphi_e*phi_t + L_sub*(w_wt*a_s*rho_v_t - (1 - delta_a)*rho_v*dphi_e*phi_t)',
      'time derivative of e_t by the chain rule, the former dC_dt folded in (S139 S8)'),
    F('f_ice', '1', 'Min(Max(phi_e, 0), w_wt)', 'contract ice fraction; the clamp is a round-off guard only (S139 S5)'),
    F('f_gas', '1', 'w_wt - f_ice', 'contract gas fraction, the air volume w - phi_e (S139 S5)'),
]

# ---------------------------------------------------------------- equations
equations = {
    'phi': {
        'F0': 'w_wt*tau_phi*(phi_t + G_lim) + S_g*f_dw - S_g*lam_c*g_tl*U_s - F_wet',
        'F1': ['S_g*W**2*grad_phi_x', 'S_g*W**2*grad_phi_y', 'S_g*W**2*grad_phi_z'],
        'description': 'phase-field equation R_phi with S_g in place of S_m(psi_s) and no extension flux (S135 S9, S139 S1)',
    },
    'rho_v': {
        'F0': 'dm_dt',
        'F1': ['-S_g*J_x', '-S_g*J_y', '-S_g*J_z'],
        'description': 'water mass per unit volume: d_t m_t + div(S_g J) = 0; F1 is minus the physical water flux, as k grad T is in the format example (S139 S8, S14)',
    },
    'T_K': {
        'F0': 'de_dt',
        'F1': ['k_v*grad_T_K_x - L_sub*S_g*J_x', 'k_v*grad_T_K_y - L_sub*S_g*J_y', 'k_v*grad_T_K_z - L_sub*S_g*J_z'],
        'description': 'energy per unit volume: d_t e_t + div(-k_v grad T_K + L_sub S_g J) = 0; F1 is minus the physical energy flux (S139 S8, S14)',
    },
}

# ---------------------------------------------------------------- contract (inlined: no functions allowed)
Sg = 'Min(Max(pore_mask, 0), 1)'
w = f'(delta_w + (1 - delta_w)*{Sg})'
sig = f'Max({Sg}, delta_w)'
a = f'({sig} - delta_w)'
lam = f'({w}/(delta_w + (1 - delta_w)*{sig}))'
kap = f'((1 - delta_w)*(1 - {sig})/(1 - {sig} + delta_w/2))'
R = f'(Min(Max(phi - {a}, 0), delta_w)**2/(2*delta_w) + Max(phi - {a} - delta_w, 0))'
phie = f'({lam}*(phi - {kap}*{R}))'
ice = f'Min(Max({phie}, 0), {w})'
gas = f'{w} - {ice}'
gb = f'(Min(Max(ice_fraction, 0), {w})/{lam})'
uc = f'Min(Max({gb} - {a}, 0), delta_w*(1 - {kap}/2))'
phib = (f'Min({gb}, {a}) + 2*{uc}/(1 + sqrt(1 - 2*{kap}*{uc}/delta_w)) '
        f'+ Max({gb} - {a} - delta_w*(1 - {kap}/2), 0)/(1 - {kap})')
phib = f'Min(Max({phib}, 0), 1)'  # round-off guard only: S139's phi_b exceeds 1 by up to 7.5e-11 in double precision

to_contract = {'ice_fraction': ice, 'gas_fraction': gas, 'T': 'T_K - T_off', 'rho_v': 'rho_v'}
from_contract = {'phi': phib, 'rho_v': 'rho_v', 'T_K': 'T + T_off'}

# ---------------------------------------------------------------- fields
fields = []
for f in old['fields']:
    if f['name'] == 'psi_s':
        continue
    g = dict(f)
    if g['name'] == 'phi':
        g['description'] = ('ice phase field: 1 in ice, 0 in gas. Near and inside grains its stored ice is '
                            'phi_e(phi, S_g), strictly increasing in phi, so any value in [0, 1] is recovered exactly '
                            'by from_contract; in a grain (pore_mask = 0) it takes the grain value 0, a fixed point of '
                            'its equation where grad pore_mask = 0, so ice_fraction stays 0 there (S139 S4, S7; S135 S10)')
    if g['name'] == 'rho_v':
        g['description'] = 'vapor density per unit gas volume (S078, S139)'
    fields.append(g)

aux = old['aux']

description = (
    "Phase-field model of water ice in the pores of a granular regolith: the S123 model (S078 equations, S087 values, "
    "S091 time derivatives) with exactly the S135 and S139 changes. "
    "S135: the unknown psi_s, its equation and S_m(psi_s) are replaced by the local indicator S_g = clamp(pore_mask, 0, 1), "
    "and |grad S_m| in the wetting term by |grad pore_mask| (gP_n); the pore weight w_wt = delta_w + (1 - delta_w) S_g is "
    "fixed in time, so there is no psi_s snap at t = 0. S139: stored ice phi_e(phi, S_g) = lam_s (phi - kap R_delta(phi - a_r)), "
    "strictly increasing in phi, 0 at phi = 0, w_wt at phi = 1 and equal to phi where S_g = 1; water m_t = rho_i phi_e + "
    "rho_v w_wt a_s, energy e_t = C_v (T_K - T_0) + L_sub rho_v w_wt a_s, conductivity and heat capacity in phi_e; contract "
    "ice_fraction = phi_e (clamped to [0, w_wt] against round-off) and gas_fraction = w_wt - ice_fraction, the air volume; "
    "local to_contract and from_contract (exact piecewise inverse of phi_e), no initialize entry. The S120 extension flux F_ex, "
    "the resolution lengths xi_g and ell_s, and the unreferenced names chi_c, m_ra, b_min, x_leak, ell_st, ell_sl, R_gmin, "
    "c_ext, m_sh, dC_dt, C_v_t, S_sh, dS_sh, gpsi_n, w_dt, chi_e, N_psi, G_e, F_ex_x/y/z, D_e and a_g are removed. "
    "W is the only resolution length; h = W = 0.15 um, 600 x 320 elements on 90 x 48 um. With no grains (pore_mask = 1) "
    "every equation equals S107. "
    "KNOWN LIMITS. (L1) Contract states outside the image of to_contract (ice_fraction + gas_fraction != w_wt) get no "
    "guarantee from from_contract, which reads ice_fraction and pore_mask only (S139 A3). "
    "(L2) Contact angle: guaranteed from 30 to 150 degrees; about 3 degrees of error at 20 and 160 degrees, because the "
    "mesh-fixed wall band of S_g (equivalent width 4.3e-8 to 5.0e-8 m) is narrower than the contact-angle bound 7.4e-8 m "
    "there (S135 S15); conditional on A2. "
    "(A2) pore_mask reaches the quadrature points as sum_A N_A P_A with the nonnegative field B-spline basis (p = 2) and "
    "P_A in {0, 1}; CONDITIONAL on A2: the wall band |s| < p h/2, zero net shift at flat walls and the voxel-volume "
    "identity (S135 S2), the no-gas-layer bound gas_fraction <= 3/2 delta_w under ice at a grain (S139 S6), the forward "
    "departures and the grain-side bound below, and the contact-angle range L2. "
    "(A3) to_contract and from_contract evaluate pore_mask at the same points, so the round trip is taken at one S_g; "
    "CONDITIONAL on A3: the exact round trip of phi (S139 S7). "
    "DEPARTURES (bounded, kept): (D1) contract water rho_i f_ice + rho_v f_gas falls short of the stored water m_t by "
    "delta_a rho_v f_ice, at most 5.3e-11 of the ice mass, and the contract energy short of e_t by L_sub delta_a rho_v f_ice "
    "(S139 S10, S11); stored water and energy are conserved exactly. (D2) floor gas: gas_fraction <= 3/2 delta_w under ice "
    "touching a grain, and grain-side phi stores at most 3/2 delta_w of ice (S139 S6). (D3) forward departure on harness "
    "states: |f_ice - I_h| <= delta_w/2, |f_gas - G_h| <= 3/2 delta_w in the wall band (S139 S12). (D4) grain-node values "
    "at contact lines add at most 1 - S_g to f_ice within p h/2 of the wall and W of the line, O(p h W) per unit line length "
    "(S135, S139). (D5) round-off: the smallest slope of phi_e is 0.75 delta_w, so round-off of ice_fraction becomes up to "
    "about 1e-10 in recovered grain-side phi (S139). "
    "GRAIN-SIDE RELAXATION BOUND (S139 S12, Q3): R_phi at t = 0 is nonzero in the wall band (|S_g f'| <= 0.155); the "
    "relaxation of grain-side phi it drives stores at most Delta M = 4.5e-10 kg m^-2 per wall area (L_sub Delta M = "
    "1.3e-3 J m^-2), bound 3/2 rho_i delta_w (p + 2) h, with total water and energy conserved exactly; conditional on A2. "
    "Numerics (S139): phi_e'' jumps by up to 1/delta_w at the ramp ends; Newton behavior there is untested. "
    "Notes kept from S107/S123: H_g = 1 in the storage rates (S091.Q2; exact for phi in [0, 1], which the phi equation keeps "
    "invariant, S135 S10)."
)

model = {
    'name': old['name'],
    'description': description,
    'fields': fields,
    'aux': aux,
    'params': params,
    'functions': functions,
    'equations': equations,
    'to_contract': to_contract,
    'from_contract': from_contract,
}
json.dump(model, open('model.json', 'w'), indent=1)
print('wrote model.json:', len(fields), 'fields,', len(params), 'params,', len(functions), 'functions')
print('max expr length:', max(len(s) for s in list(to_contract.values()) + list(from_contract.values())))
