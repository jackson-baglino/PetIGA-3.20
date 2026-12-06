"""Build model.json = S123_model.json + exactly the S135 changes (work order S136)."""
import json, copy

src = json.load(open('inputs/S123_model.json'))
m = copy.deepcopy(src)

DESC = (
    "Phase-field model of water ice in the pores of a granular regolith (S078 equations, S087 values, S091 time "
    "derivatives, S103/S120 contract), with the S135 changes. "
    "S135 changes: (1) the unknown psi_s, its equation and the S087 sharpened indicator S_m(psi_s) are replaced by the "
    "local closed-form grain indicator S_g = Min(Max(pore_mask, 0), 1), with grad pore_mask in the wetting term "
    "(S135 S1, S9); the storage weight w = delta_w + (1 - delta_w) S_g is fixed in time (S135 S3). "
    "(2) Ice is stored through phi_e, phi capped at the pore indicator by C1 ramps of width delta_w (S135 S4), so "
    "phi at grain points stores nothing; gas share a_s, stored water m_t = rho_i phi_e + rho_v w a_s, heat capacity, "
    "conductivity, energy and the flux J are S135's forms (S135 S5, S6, S8). The S120 grain-side extension term F_ex "
    "is removed (S135 S9). from_contract is local, phi = Min(Max(ice_fraction, 0), 1), with no initialize entry "
    "(S135 S12). (3) Output contract (S135.Q4): ice_fraction = phi_e and gas_fraction = w - phi_e, the physical air "
    "volume, so 1 - ice_fraction - gas_fraction = 1 - w is the grain. Forward departure bound (conditional on A2): on "
    "harness states (ice and gas fractions summing to 1 at pore points, 0 at grain points) the forward map of the "
    "back-mapped state departs from the interpolated input by at most delta_w/2 = 5e-7 in ice and 3 delta_w/2 = 1.5e-6 "
    "in gas, inside the 1e-5 forward departure bound of S134.Q3; at pore points with S_g = 1 the round trip is exact. "
    "Conservation through the output fractions: the stored water and energy m_t and e_t are conserved exactly by the "
    "equations (closed sample). Water counted as rho_i ice_fraction + rho_v gas_fraction equals m_t - delta_a rho_v "
    "ice_fraction, and energy counted as (c_i rho_i f_ice + C_g f_gas + c_r rho_r (1 - f_ice - f_gas))(T_K - T_0) + "
    "L_sub rho_v f_gas equals e_t - L_sub delta_a rho_v f_ice: the sensible part is exact, and both counts depart from "
    "conserved totals only by the vapor floor under ice, at most delta_a rho_vs(T_hi)/rho_i = 5.3e-11 of the ice water "
    "and L_sub delta_a rho_vs(T_hi) = 0.14 J/m3 per unit ice fraction of energy (8e-8 of the sensible heat of 1 K "
    "of ice), a bounded offset that does not accumulate in time. Volume: ice_fraction + gas_fraction = w <= 1, "
    "exactly. ice_fraction is phi_e clamped to [0, w] only against round-off (phi_e lies in [0, w] for phi in "
    "[0, 1], S135 S4; the clamp acts on values of order 1e-16), so both fractions are never negative. "
    "Known limits: (L1) the wall band, where S_g differs from the voxel indicator, is set by the mesh: half-width p h/2 "
    "(= h_m = 0.15 um for quadratic splines), with zero net shift at flat walls, the voxel grain volume reproduced "
    "exactly, and a curved-wall shift p h^2 kappa_g/24 <= 7.5e-10 m (S135 S2; conditional on A2). (L2) Contact angle: "
    "with the moment equivalence of the B-spline wall profile to the S087 exponential profile assumed, not derived "
    "(S135.Q1), the band's equivalent width 4.3e-8 to 5.0e-8 m meets the S087 contact-angle bound (2 degrees) for "
    "theta from 30 to 150 degrees; at 20 and 160 degrees the bound asks 7.4e-8 m and the estimated angle error is about "
    "3 degrees (S135 S15; conditional on A2). (L3) Restart from the contract (S135.Q2): T and rho_v map back exactly "
    "everywhere and phi exactly at pore points, but where the ice cap is active (grain-side phi above S_g) the back map "
    "resets grain-point phi to the fill 0; under ice this changes stored water by at most rho_i delta_w/2 per band "
    "volume, and at contact lines it can change band ice by up to the grain-point share (O(p h W) per unit contact-line "
    "length). (L4) Assumption A2 (S135.Q3, unconfirmed): pore_mask reaches the quadrature points as sum_A N_A P_A with "
    "the same nonnegative B-spline basis as the fields and P_A in {0, 1} at the control points; the clamp keeps "
    "0 <= S_g <= 1 in any case. CONDITIONAL ON A2: the band width of L1, the zero net shift and voxel-volume identity, "
    "the contact-angle estimate of L2, the forward departure bounds above, the no-gas-layer bound f_gas <= delta_a + "
    "3 delta_w/2 under ice touching a grain (S135 S7) and the grain-side exchange bound rho_i delta_w p h/2 (S135 S14); "
    "if the generated code evaluates the aux field another way they must be rechecked. "
    "Notes: (a) H_g = 1 in dm_dt and de_dt per S091.Q2, and the clamps in a_s written inactive (exact for phi in "
    "[0, 1], which the continuum maximum principle keeps, S135 S10). (b) The mesh spacing h is the minimum over the "
    "resolution lengths of choice/elements_per_length: h = 0.15 um, 600 x 320 elements on 90 x 48 um. (c) The slope "
    "1/delta_w of the ramps in phi_e may stiffen Newton within delta_w of the cap; untested. (d) With no grain "
    "(pore_mask = 1) every equation is identical to S107. "
    "H1 (S123) is withdrawn: grain-side phi no longer stores water (S135 S4, S14), so no fill is needed. "
    "H2 (hypothesis, unconfirmed): brief item 12.3 came from the conversion gas layer and the psi_s snap; both are "
    "removed by construction (S135 S3, S7), and phi's range is to be retested. "
    "H3 (hypothesis, unconfirmed): the 90-degree contact-line overshoot came from the jump left by phi = 0 at grain "
    "points; with phi_e it stores nothing and the continuum maximum principle holds (S135 S10). The cause stays "
    "unconfirmed until RP_CA_90 is rerun on code generated from this model."
)
m['description'] = DESC

# --- fields: remove psi_s
m['fields'] = [f for f in m['fields'] if f['name'] != 'psi_s']
for f in m['fields']:
    if f['name'] == 'phi':
        f['description'] = ("ice phase field: 1 in ice, 0 in gas; the stored ice is phi_e, phi capped at the pore "
                            "indicator S_g, so values at grain points store nothing; the local fill there is 0 "
                            "(S078, S135 S4)")

# --- params: remove c_ext, xi_g, ell_s
REMOVE_P = {'c_ext', 'xi_g', 'ell_s'}
m['params'] = [p for p in m['params'] if p['name'] not in REMOVE_P]
for p in m['params']:
    if p['name'] == 'chi_c':
        p['description'] = ("ice-surface curvature at a contact line; enters the S087 contact-angle bound quoted in "
                            "the description (limit L2)")
    if p['name'] == 'h_m':
        p['description'] = ("mesh spacing, 600 x 320 square elements on 90 x 48 um; the minimum over the resolution "
                            "lengths; sets the wall-band half-width p h/2 (S135 S2)")
    if p['name'] == 'R_gmin':
        p['description'] = "smallest grain radius; kappa_gmax = 1/R_gmin (S091 S10); sets the curved-wall shift of L1"
    if p['name'] == 'ell_st':
        p['description'] = "thin-feature length of S091 S16 (was the upper bound on the removed ell_s)"
    if p['name'] == 'ell_sl':
        p['description'] = "leak length of S091 S15 (was the upper bound on the removed ell_s)"
    if p['name'] == 'W':
        p['description'] = ("ice-gas interface width (numerical length). Upper bounds: curvature, heat jump, "
                            "Gibbs-Thomson gas gradient, coupling at T_hi (S087 S13); lower bound: mesh rule W >= h.")

# --- functions
REMOVE_F = {'m_sh', 'S_sh', 'dS_sh', 'w_dt', 'gpsi_n', 'D_e', 'chi_e', 'N_psi', 'G_e',
            'F_ex_x', 'F_ex_y', 'F_ex_z', 'w_wt', 'a_g', 'F_wet', 'k_v', 'C_v', 'm_t', 'e_t',
            'dm_dt', 'dC_dt', 'de_dt', 'f_ice', 'f_gas', 'J_x', 'J_y', 'J_z'}
old = {f['name']: f for f in m['functions']}
order = [f['name'] for f in m['functions']]

new_f = {}
new_f['S_g'] = dict(units='1', expr='Min(Max(pore_mask, 0), 1)',
                    description='local closed-form pore indicator, clamped to [0, 1]; replaces S_m(psi_s) (S135 S1)')
new_f['w_wt'] = dict(units='1', expr='delta_w + (1 - delta_w)*S_g',
                     description='storage (pore) weight, fixed in time (S135 S3)')
new_f['X_1'] = dict(units='1', expr='phi - S_g + delta_w', description='argument of the upper-cap ramp (S135 S4)')
new_f['X_2'] = dict(units='1', expr='phi - 1 + delta_w*S_g', description='argument of the bulk ramp (S135 S4)')
new_f['X_3'] = dict(units='1', expr='delta_w - S_g', description='argument of the deep-grain ramp (S135 S4)')
for k in (1, 2, 3):
    new_f[f'R_{k}'] = dict(units='1',
                           expr=f'Min(Max(X_{k}, 0), delta_w)**2/(2*delta_w) + Max(X_{k} - delta_w, 0)',
                           description=f'C1 ramp R_delta(X_{k}) (S135 S4)')
new_f['phi_e'] = dict(units='1', expr='phi - R_1 + R_2 + R_3',
                      description='stored ice content: phi capped at S_g by C1 ramps of width delta_w; equals phi '
                                  'where S_g = 1 and 0 where S_g = 0 (S135 S4)')
new_f['dphi_e'] = dict(units='1',
                       expr='1 - Min(Max(X_1, 0), delta_w)/delta_w + Min(Max(X_2, 0), delta_w)/delta_w',
                       description='d phi_e/d phi = 1 - r_delta(X_1) + r_delta(X_2) (S135 S8)')
new_f['a_s'] = dict(units='1', expr='delta_a + (1 - delta_a)*Min(Max(1 - phi_e/w_wt, 0), 1)',
                    description='gas share of the pore weight; replaces a_g (S135 S5)')
new_f['gP_n'] = dict(units='1/m',
                     expr='sqrt(grad_pore_mask_x**2 + grad_pore_mask_y**2 + grad_pore_mask_z**2 + delta_a**2/W**2)',
                     description='floored norm of grad pore_mask; replaces gpsi_n (S135 S9)')
new_f['F_wet'] = dict(units='1', expr='sqrt(2)*W*cos_theta*phi*(1 - phi)*gP_n',
                      description='wetting term of the phi equation (S135 S9)')
for c in 'xyz':
    new_f[f'J_{c}'] = dict(units='kg/(m**2*s)',
                           expr=f'-D_v*(a_s*grT_{c} + (1 - a_s)*grad_phi_{c}*G_n)/T_K',
                           description=f'{c} component of the water flux per gas-weighted area with a_s (S135 S6); '
                                       f'physical flux S_g J')
new_f['k_v'] = dict(units='W/(m*K)', expr='k_i*phi_e + k_a*(w_wt - phi_e) + k_r*(1 - w_wt)',
                    description='conductivity (S135 S6)')
new_f['C_v'] = dict(units='J/(m**3*K)', expr='c_i*rho_i*phi_e + C_g*(w_wt - phi_e) + c_r*rho_r*(1 - w_wt)',
                    description='volumetric heat capacity (S135 S6)')
new_f['m_t'] = dict(units='kg/m**3', expr='rho_i*phi_e + rho_v*w_wt*a_s',
                    description='stored water mass per unit volume (S135 S6)')
new_f['e_t'] = dict(units='J/m**3', expr='C_v_t + L_sub*rho_v*w_wt*a_s',
                    description='stored energy per unit volume (S135 S6)')
new_f['dm_dt'] = dict(units='kg/(m**3*s)',
                      expr='(rho_i - (1 - delta_a)*rho_v)*dphi_e*phi_t + w_wt*a_s*rho_v_t',
                      description='time derivative of m_t, chain rule with dw/dt = 0 and the a_s clamp inactive '
                                  '(S135 S8)')
new_f['de_dt'] = dict(units='W/m**3',
                      expr='C_v*T_K_t + (T_K - T_0)*(c_i*rho_i - C_g)*dphi_e*phi_t + '
                           'L_sub*(w_wt*a_s*rho_v_t - (1 - delta_a)*rho_v*dphi_e*phi_t)',
                      description='time derivative of e_t (S135 S8)')

# order: keep S123 order of surviving functions, insert new ones where needed
seq = []
def add(name, d):
    seq.append(dict(name=name, units=d['units'], expr=d['expr'], description=d['description']))
def keep(name):
    seq.append(copy.deepcopy(old[name]))

for n in ['T_0', 'P_vs', 'rho_vs', 'D_v', 'beta_sub', 'd_0', 'C_g', 'eps_rho', 'a_e', 'cos_theta']:
    keep(n)
for n in ['S_g', 'w_wt', 'X_1', 'X_2', 'X_3', 'R_1', 'R_2', 'R_3', 'phi_e', 'dphi_e', 'a_s', 'gP_n', 'F_wet']:
    add(n, new_f[n])
for n in ['N_pr', 'grT_x', 'grT_y', 'grT_z', 'G_n']:
    keep(n)
for n in ['J_x', 'J_y', 'J_z', 'k_v', 'C_v']:
    add(n, new_f[n])
for n in ['lam_c', 'tau_S041', 'U_s', 'rho_fl', 'G_lim', 's_bar', 'Q_s', 'tau_phi', 'f_dw', 'g_tl']:
    keep(n)
add('m_t', new_f['m_t'])
keep('C_v_t')
add('e_t', new_f['e_t'])
add('dm_dt', new_f['dm_dt'])
add('de_dt', new_f['de_dt'])
# every S123 function is either kept or in REMOVE_F
kept = {s['name'] for s in seq}
missing = [n for n in order if n not in kept and n not in REMOVE_F]
assert not missing, missing
m['functions'] = seq

# --- equations
m['equations'] = {
    'phi': {
        'F0': 'w_wt*tau_phi*(phi_t + G_lim) + S_g*f_dw - S_g*lam_c*g_tl*U_s - F_wet',
        'F1': ['S_g*W**2*grad_phi_x', 'S_g*W**2*grad_phi_y', 'S_g*W**2*grad_phi_z'],
        'description': 'phase-field equation R_phi (S078 S12, S087) with S_m -> S_g and no extension flux (S135 S9)',
    },
    'rho_v': {
        'F0': 'dm_dt',
        'F1': ['-S_g*J_x', '-S_g*J_y', '-S_g*J_z'],
        'description': 'water mass per unit volume: d_t m_t + div(S_g J) = 0; F1 is minus the physical water flux, '
                       'as k grad T is in the format example (S135 S16)',
    },
    'T_K': {
        'F0': 'de_dt',
        'F1': ['k_v*grad_T_K_x - L_sub*S_g*J_x', 'k_v*grad_T_K_y - L_sub*S_g*J_y',
               'k_v*grad_T_K_z - L_sub*S_g*J_z'],
        'description': 'energy per unit volume: d_t e_t + div(-k_v grad T + L_sub S_g J) = 0; F1 is minus the '
                       'physical energy flux (S135 S16)',
    },
}

# --- contract (inlined: to_contract may use fields, aux, params only)
Sg = '(Min(Max(pore_mask, 0), 1))'
w = f'(delta_w + (1 - delta_w)*{Sg})'
def R(X):
    return f'(Min(Max({X}, 0), delta_w)**2/(2*delta_w) + Max({X} - delta_w, 0))'
X1 = f'(phi - {Sg} + delta_w)'
X2 = f'(phi - 1 + delta_w*{Sg})'
X3 = f'(delta_w - {Sg})'
phie = f'(phi - {R(X1)} + {R(X2)} + {R(X3)})'
fice = f'Min(Max({phie}, 0), {w})'
m['to_contract'] = {
    'ice_fraction': fice,
    'gas_fraction': f'{w} - {fice}',
    'T': 'T_K - T_off',
    'rho_v': 'rho_v',
}
m['from_contract'] = {
    'phi': 'Min(Max(ice_fraction, 0), 1)',
    'rho_v': 'rho_v',
    'T_K': 'T + T_off',
}

json.dump(m, open('model.json', 'w'), indent=1)
print('written model.json; fields', [f['name'] for f in m['fields']], '; params', len(m['params']),
      '; functions', len(m['functions']))
print('removed functions', sorted(REMOVE_F - {s['name'] for s in seq}))
print('removed params', sorted(REMOVE_P))
