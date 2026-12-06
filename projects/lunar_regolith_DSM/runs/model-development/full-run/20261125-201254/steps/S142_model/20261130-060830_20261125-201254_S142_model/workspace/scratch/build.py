"""Build model.json from S123_model.json plus the S135 and S139 changes (S142 work order)."""
import json, copy

S123 = json.load(open('inputs/S123_model.json'))

# ---------------------------------------------------------------- removals
# S135.Q5 list, S139.Q2 (= S139 S13) list; removed only if unreferenced (checked in check.py)
REMOVED_PARAMS = ['xi_g', 'ell_s', 'c_ext', 'chi_c', 'm_ra', 'b_min', 'x_leak', 'ell_st', 'ell_sl', 'R_gmin']
REMOVED_FUNCS = ['m_sh', 'S_sh', 'dS_sh', 'w_dt', 'gpsi_n', 'chi_e', 'N_psi', 'G_e', 'F_ex_x', 'F_ex_y',
                 'F_ex_z', 'D_e', 'C_v_t', 'dC_dt',
                 # replaced by S135/S139 definitions (not removals of listed names):
                 'a_g', 'w_wt', 'k_v', 'C_v', 'm_t', 'e_t', 'dm_dt', 'de_dt', 'f_ice', 'f_gas', 'J_x', 'J_y',
                 'J_z', 'F_wet', 'G_n']

# ---------------------------------------------------------------- inline strings for the contract maps
Sg = "Min(Max(pore_mask, 0), 1)"
w = f"(delta_w + (1 - delta_w)*{Sg})"
sig = f"Max({Sg}, delta_w)"
a = f"({sig} - delta_w)"
lam = f"({w}/(delta_w + (1 - delta_w)*{sig}))"
kap = f"((1 - delta_w)*(1 - {sig})/(1 - {sig} + delta_w/2))"
phi_e = f"({lam}*(phi - {kap}*(Min(Max(phi - {a}, 0), delta_w)**2/(2*delta_w) + Max(phi - {a} - delta_w, 0))))"
ice = f"Min(Max({phi_e}, 0), {w})"
gas = f"{w} - {ice}"
gb = f"(Min(Max(ice_fraction, 0), {w})/{lam})"
uc = f"Min(Max({gb} - {a}, 0), delta_w*(1 - {kap}/2))"
phib = (f"Min({gb}, {a}) + 2*{uc}/(1 + sqrt(1 - 2*{kap}*{uc}/delta_w))"
        f" + Max({gb} - {a} - delta_w*(1 - {kap}/2), 0)/(1 - {kap})")
phi_back = f"Min(Max({phib}, 0), 1)"

# ---------------------------------------------------------------- params
params = []
for p in S123['params']:
    if p['name'] in REMOVED_PARAMS:
        continue
    q = copy.deepcopy(p)
    params.append(q)
P = {p['name']: p for p in params}
P['temp0']['description'] = "run temperature in degrees C (solver convention); T_0 = temp0 + T_off in kelvin (S107, S135)"
P['alpha_c']['description'] = "condensation coefficient, 1e-4 to 1 (run condition; brief 3.1); enters beta_sub (S087, S135)"
P['theta']['description'] = "Young contact angle of ice on the grain, in radians, 20 to 160 degrees (run condition; brief 3.7); enters F_wet (S135 S9, S139)"
P['c_a']['description'] = P['c_a']['description'].replace('(parameters.json)', '(parameters.json; named in S050)')
for n in ['rho_i', 'k_i', 'c_i', 'k_a', 'rho_r', 'k_r', 'c_r', 'L_sub', 'gamma_iv', 'm_w', 'k_B']:
    P[n]['description'] = P[n]['description'].replace('(parameters.json)', '(parameters.json; named in S087)')
for n in ['M_a', 'N_A', 'p_a']:
    P[n]['description'] += '; enters C_g (S107 model, S135)'
for n in ['P_1', 'T_1', 'k_p0', 'k_p1', 'k_p2', 'k_p3', 'k_p4', 'k_p5']:
    P[n]['description'] += '; enters P_vs (S107)'
for n in ['D_wa0', 'T_wa0', 'n_wa']:
    P[n]['description'] += '; enters D_v (S087, S139)'
P['T_off']['description'] = "Celsius offset, equal to T_hi = 273.15 K of S087 (S107, S139)"
P['delta_w']['description'] = "storage-weight floor and ice-cap ramp width (S087; used as the ramp width in S135 S4 and S139 S3)"
P['delta_a']['description'] = "gas-factor floor and projector regularization (S087; S139 a_s)"
P['G_g']['value'] = 3.361208
P['G_g']['source'] = 'S048'
P['G_g']['description'] = "gas-gradient coefficient 3.361208 (S048 symbol G_g; 3.3612 in S087); enters only the W bound"
for n in ['eps_q', 'ell_T', 'J_k', 'eps_chi', 'R_min', 'U_imax', 's_cap']:
    P[n]['description'] += ' (S087 S13 W bounds)'
P['h_m']['description'] = ("mesh spacing, 600 x 320 square elements on 90 x 48 um (S087 S8, S13); W = h_m with one element "
                           "per W is now the only resolution length, so h = h_m")
P['W']['description'] = ("ice-gas interface width, the only resolution length left (S139 S13). Upper bounds: curvature, heat jump, "
                         "Gibbs-Thomson gas gradient, coupling at T_hi (S087 S13, from S048); lower bound: mesh rule W >= h. "
                         "Bounds, value rule and mesh rule unchanged from S123.")
P['W']['resolution']['derived_in'] = ['S048', 'S087']

# ---------------------------------------------------------------- functions
old = {f['name']: f for f in S123['functions']}
def keep(name, desc=None):
    f = copy.deepcopy(old[name])
    if desc is not None:
        f['description'] = desc
    return f
def fn(name, units, expr, desc):
    return {'name': name, 'units': units, 'expr': expr, 'description': desc}

functions = [
    keep('T_0', 'run temperature in kelvin and energy reference (S135, S139 symbol T_0)'),
    keep('P_vs', 'saturation vapor pressure over flat ice (parameters.json law; S107)'),
    keep('rho_vs', 'saturation vapor density over flat ice (S107; S139 symbol rho_vs)'),
    keep('D_v', 'vapor diffusivity in air at 1 atm (parameters.json law; S135, S139 symbol D_v)'),
    keep('beta_sub', 'Hertz-Knudsen coefficient (brief 3.1; S087)'),
    keep('d_0', 'capillary length at the local temperature (brief 3.3; S087)'),
    keep('C_g', 'volumetric heat capacity of pore air at T_0 (S107; S135, S139 symbol C_g)'),
    keep('eps_rho', 'vapor accuracy target and G_lim floor factor (S087 S4)'),
    keep('a_e', 'kinetic constant with the projector shift (S087; S078 S6)'),
    keep('cos_theta', 'cosine of the contact angle (S087)'),
    fn('S_g', '1', 'Min(Max(pore_mask, 0), 1)', 'local pore indicator, clamped geometry input; replaces S_m(psi_s) (S135 S1, S139 S1)'),
    fn('w_wt', '1', 'delta_w + (1 - delta_w)*S_g', 'pore (storage) weight, fixed in time (S135 S3, S139 S1)'),
    fn('sig_g', '1', 'Max(S_g, delta_w)', 'floored indicator that places the ice-cap ramp (S139 S3)'),
    fn('a_r', '1', 'sig_g - delta_w', 'start of the ice-cap ramp (S139 S3)'),
    fn('lam_s', '1', 'w_wt/(delta_w + (1 - delta_w)*sig_g)', 'scale of the stored-ice map; 1 for S_g >= delta_w (S139 S3)'),
    fn('kap', '1', '(1 - delta_w)*(1 - sig_g)/(1 - sig_g + delta_w/2)', 'ramp strength in [0, 1); 0 in the pore (S139 S3)'),
    fn('phi_e', '1', 'lam_s*(phi - kap*(Min(Max(phi - a_r, 0), delta_w)**2/(2*delta_w) + Max(phi - a_r - delta_w, 0)))',
       'stored ice content, strictly increasing in phi, 0 at phi = 0 and w_wt at phi = 1; equals phi where S_g = 1 (S139 S4)'),
    fn('dphi_e', '1', 'lam_s*(1 - kap*Min(Max(phi - a_r, 0), delta_w)/delta_w)', 'd phi_e/d phi, at least 0.75 delta_w (S139 S4)'),
    fn('a_s', '1', 'delta_a + (1 - delta_a)*Min(Max(1 - phi_e/w_wt, 0), 1)', 'gas share of the pore weight with the delta_a floor; replaces a_g (S135 S5, S139)'),
    fn('F_wet', '1', 'sqrt(2)*W*cos_theta*phi*(1 - phi)*sqrt(grad_pore_mask_x**2 + grad_pore_mask_y**2 + grad_pore_mask_z**2 + delta_a**2/W**2)',
       'wetting term of the phi equation, |grad pore_mask| floored by delta_a/W written inline (S135 S9, S139 F_wet)'),
    keep('N_pr', 'regularized |grad phi|^2 (S087; S107 model)'),
    keep('grT_x', 'x component of grad(rho_v T_K) (S107)'),
    keep('grT_y', 'y component of grad(rho_v T_K) (S107)'),
    keep('grT_z', 'z component of grad(rho_v T_K) (S107)'),
    keep('G_n', 'projected gradient (S135, S139 symbol G_n)'),
    fn('J_x', 'kg/(m**2*s)', '-D_v*(a_s*grT_x + (1 - a_s)*grad_phi_x*G_n)/T_K', 'x component of the water flux per gas-weighted area; physical flux S_g J (S135 S6, S139 J_x)'),
    fn('J_y', 'kg/(m**2*s)', '-D_v*(a_s*grT_y + (1 - a_s)*grad_phi_y*G_n)/T_K', 'y component of J (S135 S6, S139 J_y)'),
    fn('J_z', 'kg/(m**2*s)', '-D_v*(a_s*grT_z + (1 - a_s)*grad_phi_z*G_n)/T_K', 'z component of J (S135 S6, S139 J_z)'),
    fn('k_v', 'W/(m*K)', 'k_i*phi_e + k_a*(w_wt - phi_e) + k_r*(1 - w_wt)', 'thermal conductivity (S135 S6, S139)'),
    fn('C_v', 'J/(m**3*K)', 'c_i*rho_i*phi_e + C_g*(w_wt - phi_e) + c_r*rho_r*(1 - w_wt)', 'volumetric heat capacity (S135 S6, S139)'),
    keep('lam_c', 'coupling constant (S087; S135, S139 symbol lam_c)'),
    keep('tau_S041', 'relaxation time of S041 with a_e (S087; S107 model)'),
    keep('U_s', 'supersaturation (S135, S139 symbol U_s)'),
    keep('rho_fl', 'floor of the limiter denominator (S087; S135)'),
    keep('G_lim', 'growth limiter (S087; S135, S139 symbol G_lim)'),
    keep('s_bar', 'clipped tilt (S087)'),
    keep('Q_s', 'fitted travelling-wave ratio (S087 S3)'),
    keep('tau_phi', 'phase-field relaxation time (S087; S135, S139 symbol tau_phi)'),
    keep('f_dw', "double-well derivative f'(phi) (S135, S139 symbol f_dw)"),
    keep('g_tl', "tilt derivative g'(phi) (S135, S139 symbol g_tl)"),
    fn('m_t', 'kg/m**3', 'rho_i*phi_e + rho_v*w_wt*a_s', 'stored water per unit volume (S139)'),
    fn('e_t', 'J/m**3', 'C_v*(T_K - T_0) + L_sub*rho_v*w_wt*a_s', 'stored energy per unit volume relative to T_0 (S139)'),
    fn('dm_dt', 'kg/(m**3*s)', '(rho_i - (1 - delta_a)*rho_v)*dphi_e*phi_t + w_wt*a_s*rho_v_t',
       'time derivative of m_t by the chain rule, clamps inactive for phi in [0,1] (S139 S8)'),
    fn('de_dt', 'W/m**3', 'C_v*T_K_t + (T_K - T_0)*(c_i*rho_i - C_g)*dphi_e*phi_t + L_sub*(w_wt*a_s*rho_v_t - (1 - delta_a)*rho_v*dphi_e*phi_t)',
       'time derivative of e_t by the chain rule, former dC_dt folded in (S139 S8)'),
    fn('f_ice', '1', 'Min(Max(phi_e, 0), w_wt)', 'contract ice fraction; the clamp acts on round-off only (S139 S5)'),
    fn('f_gas', '1', 'w_wt - f_ice', 'contract gas fraction, the air volume; f_ice + f_gas = w_wt (S139 S5)'),
]
for f in functions:
    if f['name'] in old and f['name'] not in REMOVED_FUNCS:
        assert f['expr'] == old[f['name']]['expr']

equations = {
    'phi': {
        'F0': 'w_wt*tau_phi*(phi_t + G_lim) + S_g*f_dw - S_g*lam_c*g_tl*U_s - F_wet',
        'F1': ['S_g*W**2*grad_phi_x', 'S_g*W**2*grad_phi_y', 'S_g*W**2*grad_phi_z'],
        'description': 'phase-field equation R_phi of S135 S9 (unchanged in S139); no S120 extension term',
    },
    'rho_v': {
        'F0': 'dm_dt',
        'F1': ['-S_g*J_x', '-S_g*J_y', '-S_g*J_z'],
        'description': 'water mass per unit volume: d_t m_t + div(S_g J) = 0; F1 is minus the physical water flux S_g J (S139 S8, S14)',
    },
    'T_K': {
        'F0': 'de_dt',
        'F1': ['k_v*grad_T_K_x - L_sub*S_g*J_x', 'k_v*grad_T_K_y - L_sub*S_g*J_y', 'k_v*grad_T_K_z - L_sub*S_g*J_z'],
        'description': 'energy per unit volume: d_t e_t + div(-k_v grad T_K + L_sub S_g J) = 0; F1 is minus the physical energy flux (S139 S8, S14)',
    },
}

fields = [copy.deepcopy(f) for f in S123['fields'] if f['name'] != 'psi_s']
for f in fields:
    if f['name'] == 'phi':
        f['description'] = ('ice phase field: 1 in ice, 0 in gas. Near and in grains (S139) any value in [0,1] is allowed; it is '
                            'stored through phi_e, which is strictly increasing in phi, so the back map recovers it; no grain_value '
                            'is needed because every map is finite at pore_mask = 0')
        f.pop('grain_value', None)

description = (
    "Phase-field model of water ice in the pores of a granular regolith: S123 (S107 equations, S087 values) with exactly the S135 "
    "and S139 changes. S135: the smoothed indicator psi_s, its field and equation are replaced by the local clamped grain indicator "
    "S_g = Min(Max(pore_mask,0),1), so the storage weight w_wt is fixed in time; the S120 extension flux is left out. S139: stored ice "
    "phi_e(phi, S_g), strictly increasing in phi, with f_ice = phi_e (clamped to [0, w_wt] for round-off only) and f_gas = w_wt - f_ice; "
    "stored water m_t = rho_i phi_e + rho_v w_wt a_s and energy e_t written in phi_e; exact local back map of phi (S139 S7) guarded by "
    "Min(Max(...,0),1). With pore_mask = 1 every equation is the S107 one (S135 S11, S139 S9). The only resolution length is W "
    "(mesh h = h_m = W, one element per W, 600 x 320 elements on 90 x 48 um). "
    "Conservation: the continuous equations conserve total water int m_t dV and total energy int e_t dV exactly in a closed sample "
    "(water flux S_g J and energy flux -k_v grad T_K + L_sub S_g J in conservation form); none of the limits below changes that. "
    "Known limits, each with its derived size: "
    "(L1, S139.Q1 item 1, S139 A3) contract states with ice_fraction + gas_fraction != w_wt lie outside the image of the forward map and "
    "get no guarantee from the back map, which reads ice_fraction and pore_mask only; for states in the image the round trip is exact "
    "up to round-off amplified by 1/(0.75 delta_w): at most 1.1e-10 in recovered phi where the ramp is active, f_ice recovered to "
    "1.1e-16 (S139 S7). "
    "(L2, S139.Q1 item 2, S135 S15 and Q1) contact angle: the wall band of S_g is fixed by the mesh (equivalent width xi_eq = "
    "sqrt(p/24) h = 4.3e-8 m to 5.0e-8 m for p = 2, h = 0.15 um); the S087 contact-angle bound (7.4e-8 m at 20 and 160 degrees) "
    "is met for 30 to 150 degrees only; at 20 and 160 degrees the estimated angle error is about 3 degrees instead of 2. "
    "(L3, S139.Q1 item 3, S135 A2 and Q3, S139 A3) the band and round-trip results assume pore_mask is evaluated with the field "
    "B-spline basis (p = 2) from control values in {0,1}, and at the same points in to_contract and from_contract; the band then "
    "has half-width p h/2 = 0.15 um, zero net shift at flat walls and a curved-wall shift p h^2 kappa_g/24 <= 7.5e-10 m (S135 S2). "
    "(L4, S139.Q3, S139 S12) deep-grain phi may store up to delta_w of ice (w_wt = delta_w there); the grain-side relaxation driven "
    "by the nonzero R_phi at t = 0 (|S_g f'| <= 0.155 in the wall band) stores at most Delta M = 4.5e-10 kg m^-2 per wall area "
    "(L_sub Delta M = 1.3e-3 J m^-2), against 5.3e-11 kg m^-2 in S135; it is redistributed with total water and energy exactly "
    "conserved. "
    "(L5, S139 S6) floor gas: under ice touching a grain f_gas <= 1.5 delta_w = 1.5e-6 (no gas layer), and grain-side phi above S_g "
    "adds at most 1.5 delta_w of ice. "
    "(L6, S139 S10, S11) outputs versus stored totals: m_t - (rho_i f_ice + rho_v f_gas) = delta_a rho_v f_ice and "
    "e_t - E_out = L_sub delta_a rho_v f_ice, with E_out counting the grain as 1 - f_ice - f_gas; so the water and energy counted "
    "through the outputs may drift by at most delta_a rho_vs(T_off)/rho_i = 5.3e-11 of the largest ice mass (times L_sub for "
    "energy), while the stored totals stay exactly conserved. "
    "(L7, S139 S12) at t = 0 from harness states: |f_ice - I_h| <= 0.5 delta_w and |f_gas - G_h| <= 1.5 delta_w between nodes. "
    "(L8, S139 neglected) at contact lines grain-node phi adds up to 1 - S_g to f_ice within p h/2 of the wall and W of the line: "
    "O(p h W) per unit line length, the order of the diffuse-interface error. "
    "(L9, S139 S4, S135 neglected) phi_e'' jumps by up to 1/delta_w = 1e6 at the ramp ends (the minimum slope of phi_e is "
    "0.75 delta_w); its effect on Newton convergence is untested. "
    "Storage rates are written with the clamps inactive (S139 A4), exact for phi in [0,1], which the phi equation keeps invariant "
    "(S135 S10). G_g = 3.361208 (S048) replaces S123's 3.36120802 (relative change 6e-9; G_g enters only the W bound)."
)

model = {
    'name': S123['name'],
    'description': description,
    'fields': fields,
    'aux': S123['aux'],
    'params': params,
    'functions': functions,
    'equations': equations,
    'to_contract': {'ice_fraction': ice, 'gas_fraction': gas, 'T': 'T_K - T_off', 'rho_v': 'rho_v'},
    'from_contract': {'phi': phi_back, 'rho_v': 'rho_v', 'T_K': 'T + T_off'},
}
json.dump(model, open('model.json', 'w'), indent=1)
print('wrote model.json; lengths: ice', len(ice), 'gas', len(gas), 'phi back', len(phi_back), 'description', len(description))
