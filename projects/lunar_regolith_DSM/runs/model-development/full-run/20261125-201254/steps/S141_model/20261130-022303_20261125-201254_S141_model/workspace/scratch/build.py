"""Build model.json: S123 model + S135 changes + S139 changes; gP_n inlined into F_wet (S135 S9, S139)."""
import json, copy

old = json.load(open('inputs/S123_model.json'))
oldf = {f['name']: f for f in old['functions']}
oldp = {p['name']: p for p in old['params']}

# ---------- params: drop those S139 S13 found unreferenced plus the two removed resolution lengths
drop_params = {'chi_c', 'm_ra', 'b_min', 'x_leak', 'ell_st', 'ell_sl', 'R_gmin', 'c_ext', 'xi_g', 'ell_s'}
params = [copy.deepcopy(p) for p in old['params'] if p['name'] not in drop_params]
for p in params:
    if p['name'] == 'delta_w':
        p['description'] = 'storage-weight floor and ice-cap ramp width (S087; S135 S4, S139 S3)'
    if p['name'] == 'delta_a':
        p['description'] = 'gas-share floor and projector regularization (S087; S135 S5)'
    if p['name'] == 'h_m':
        p['description'] = ('mesh spacing, 600 x 320 square elements on 90 x 48 um; W = h_m with one element '
                            'per W (S087); it also fixes the width p h/2 of the wall band of S_g (S135 S2)')
    if p['name'] == 'W':
        p['description'] = ('ice-gas interface width, the only resolution length of the model (S139 S13). '
                            'Upper bounds: curvature, heat jump, Gibbs-Thomson gas gradient, coupling at T_hi '
                            '(S087 S13); lower bound: mesh rule W >= h.')

# ---------- fields
fields = []
for f in old['fields']:
    if f['name'] == 'psi_s':
        continue
    g = copy.deepcopy(f)
    g.pop('grain_value', None)
    if g['name'] == 'phi':
        g['description'] = ('ice phase field: 1 in ice, 0 in gas. In a grain any value in [0,1] is allowed; '
                            'it stores at most 3/2 delta_w of ice there and is recovered exactly by the back map (S139 S6, S7)')
    fields.append(g)

# ---------- functions
F = []
def add(name, units, expr, desc):
    F.append({'name': name, 'units': units, 'expr': expr, 'description': desc})
def keep(name, desc=None):
    f = copy.deepcopy(oldf[name])
    if desc:
        f['description'] = desc
    F.append(f)

for n in ['T_0', 'P_vs', 'rho_vs', 'D_v', 'beta_sub', 'd_0', 'C_g', 'eps_rho', 'a_e', 'cos_theta']:
    keep(n)
add('S_g', '1', 'Min(Max(pore_mask, 0), 1)', 'local pore indicator from the geometry input; replaces S_m(psi_s) (S135 S1)')
add('w_wt', '1', 'delta_w + (1 - delta_w)*S_g', 'pore (storage) weight, fixed in time (S135 S3)')
add('sig_g', '1', 'Max(S_g, delta_w)', 'floored indicator that places the ice-cap ramp (S139 S3)')
add('a_r', '1', 'sig_g - delta_w', 'start of the ice-cap ramp (S139 S3)')
add('lam_s', '1', 'w_wt/(delta_w + (1 - delta_w)*sig_g)', 'scale of the stored ice content (S139 S3)')
add('kap', '1', '(1 - delta_w)*(1 - sig_g)/(1 - sig_g + delta_w/2)', 'ramp strength, in [0,1) (S139 S3)')
add('phi_e', '1',
    'lam_s*(phi - kap*(Min(Max(phi - a_r, 0), delta_w)**2/(2*delta_w) + Max(phi - a_r - delta_w, 0)))',
    'stored ice content, strictly increasing in phi, 0 at phi = 0 and w_wt at phi = 1 (S139 S4)')
add('dphi_e', '1', 'lam_s*(1 - kap*Min(Max(phi - a_r, 0), delta_w)/delta_w)', 'd phi_e/d phi (S139 S4)')
add('a_s', '1', 'delta_a + (1 - delta_a)*Min(Max(1 - phi_e/w_wt, 0), 1)', 'gas share of the pore weight with the delta_a floor (S135 S5)')
add('F_wet', '1',
    'sqrt(2)*W*cos_theta*phi*(1 - phi)*sqrt(grad_pore_mask_x**2 + grad_pore_mask_y**2 + grad_pore_mask_z**2 + delta_a**2/W**2)',
    'wetting term of the phi equation, written as in S135 S9 and the S139 result (the floored norm of grad pore_mask is inlined)')
keep('N_pr', 'regularized |grad phi|^2 (S087, S078 S1)')
for c in 'xyz':
    keep('grT_' + c)
keep('G_n', 'projected gradient (S087; S135 S6, S139)')
for c in 'xyz':
    add('J_' + c, 'kg/(m**2*s)',
        '-D_v*(a_s*grT_%s + (1 - a_s)*grad_phi_%s*G_n)/T_K' % (c, c),
        '%s component of the water flux per gas-weighted area with a_s; physical flux S_g J (S135 S6, S139)' % c)
add('k_v', 'W/(m*K)', 'k_i*phi_e + k_a*(w_wt - phi_e) + k_r*(1 - w_wt)', 'conductivity (S135 S6)')
add('C_v', 'J/(m**3*K)', 'c_i*rho_i*phi_e + C_g*(w_wt - phi_e) + c_r*rho_r*(1 - w_wt)', 'volumetric heat capacity (S135 S6)')
for n in ['lam_c', 'tau_S041', 'U_s', 'rho_fl', 'G_lim', 's_bar', 'Q_s', 'tau_phi', 'f_dw', 'g_tl']:
    keep(n)
add('m_t', 'kg/m**3', 'rho_i*phi_e + rho_v*w_wt*a_s', 'stored water per unit volume (S135 S6, S139)')
add('e_t', 'J/m**3', 'C_v*(T_K - T_0) + L_sub*rho_v*w_wt*a_s', 'stored energy per unit volume relative to T_0 (S135 S6, S139)')
add('dm_dt', 'kg/(m**3*s)', '(rho_i - (1 - delta_a)*rho_v)*dphi_e*phi_t + w_wt*a_s*rho_v_t',
    'time derivative of m_t by the chain rule (S139 S8)')
add('de_dt', 'W/m**3',
    'C_v*T_K_t + (T_K - T_0)*(c_i*rho_i - C_g)*dphi_e*phi_t + L_sub*(w_wt*a_s*rho_v_t - (1 - delta_a)*rho_v*dphi_e*phi_t)',
    'time derivative of e_t by the chain rule, dC_dt folded in (S139 S8)')
add('f_ice', '1', 'Min(Max(phi_e, 0), w_wt)', 'contract ice fraction; the clamp acts on round-off only (S139 S5)')
add('f_gas', '1', 'w_wt - f_ice', 'contract gas fraction, the air volume; f_ice + f_gas = w_wt (S139 S5)')

eqs = {
    'phi': {
        'F0': 'w_wt*tau_phi*(phi_t + G_lim) + S_g*f_dw - S_g*lam_c*g_tl*U_s - F_wet',
        'F1': ['S_g*W**2*grad_phi_x', 'S_g*W**2*grad_phi_y', 'S_g*W**2*grad_phi_z'],
        'description': 'phase-field equation R_phi of S135 S9 (unchanged by S139)'},
    'rho_v': {
        'F0': 'dm_dt',
        'F1': ['-S_g*J_x', '-S_g*J_y', '-S_g*J_z'],
        'description': 'water mass per unit volume: d_t m_t + div(S_g J) = 0; F1 is minus the physical water flux (S139 S8, S14)'},
    'T_K': {
        'F0': 'de_dt',
        'F1': ['k_v*grad_T_K_x - L_sub*S_g*J_x', 'k_v*grad_T_K_y - L_sub*S_g*J_y', 'k_v*grad_T_K_z - L_sub*S_g*J_z'],
        'description': 'energy per unit volume: d_t e_t + div(-k_v grad T_K + L_sub S_g J) = 0; F1 is minus the physical energy flux (S139 S8, S14)'},
}

# ---------- contract maps, written in fields, aux and params only
Sg = 'Min(Max(pore_mask, 0), 1)'
w = '(delta_w + (1 - delta_w)*%s)' % Sg
sig = 'Max(%s, delta_w)' % Sg
a = '(%s - delta_w)' % sig
lam = '(%s/(delta_w + (1 - delta_w)*%s))' % (w, sig)
kap = '((1 - delta_w)*(1 - %s)/(1 - %s + delta_w/2))' % (sig, sig)
phie = '%s*(phi - %s*(Min(Max(phi - %s, 0), delta_w)**2/(2*delta_w) + Max(phi - %s - delta_w, 0)))' % (lam, kap, a, a)
fice = 'Min(Max(%s, 0), %s)' % (phie, w)
to_contract = {
    'ice_fraction': fice,
    'gas_fraction': '%s - %s' % (w, fice),
    'T': 'T_K - T_off',
    'rho_v': 'rho_v',
}
gb = '(Min(Max(ice_fraction, 0), %s)/%s)' % (w, lam)
uc = 'Min(Max(%s - %s, 0), delta_w*(1 - %s/2))' % (gb, a, kap)
phib = ('Min(%s, %s) + 2*%s/(1 + sqrt(1 - 2*%s*%s/delta_w)) + Max(%s - %s - delta_w*(1 - %s/2), 0)/(1 - %s)'
        % (gb, a, uc, kap, uc, gb, a, kap, kap))
from_contract = {
    'phi': 'Min(Max(%s, 0), 1)' % phib,
    'rho_v': 'rho_v',
    'T_K': 'T + T_off',
}

desc = (
    "Phase-field model of water ice in the pores of a granular regolith: the S123 model with the S135 and S139 changes. "
    "Equations S078/S087/S091; S135: the smoothed indicator psi_s, its equation and its resolution lengths xi_g and ell_s are removed, "
    "and S_m(psi_s) is replaced by the local indicator S_g = clamp(pore_mask) with w = delta_w + (1 - delta_w) S_g fixed in time; "
    "the S120 extension flux F_ex is removed; the wetting term uses |grad pore_mask| (S135 S9). "
    "S139: stored ice content phi_e = lam_s (phi - kap R_delta(phi - a_r)), strictly increasing in phi, with storage, conductivity, heat capacity "
    "and gas share a_s written in phi_e; contract f_ice = clamp(phi_e, 0, w), f_gas = w - f_ice; exact piecewise back map (S139 S7) "
    "with a Min/Max round-off guard to [0,1]. The only resolution length is W (S139 S13). "
    "Every function that depends on W is named in an input derivation: F_wet (S135 S9, S139; the former helper for the floored norm of "
    "grad pore_mask is inlined into it term for term), N_pr and G_n (S087), J_x/J_y/J_z (S135 S6, S139), lam_c (S041), tau_S041 (S049, S087), "
    "s_bar and Q_s (S087), tau_phi (S041, S087). "
    "Known bounded departures: (1) contract water rho_i f_ice + rho_v f_gas falls short of the stored m_t by delta_a rho_v f_ice, "
    "at most 5.3e-11 of the ice mass; energy likewise with L_sub (S139 S10, S11). (2) Under ice touching a grain f_gas <= 3/2 delta_w (no gas layer, "
    "S139 S6); grain-side phi stores at most 3/2 delta_w. (3) The back map amplifies round-off by up to 1/(0.75 delta_w): about 1e-10 in recovered "
    "grain-side phi, while the recovered f_ice matches to 1e-16 (S139). "
    "Known limits: contact angle guaranteed for 30 to 150 degrees with the mesh-fixed wall band (S135 S15, S135.Q1); contract states with "
    "ice_fraction + gas_fraction != w get no guarantee from the back map, which reads ice_fraction and pore_mask only (S139 A3); the band results assume "
    "pore_mask is evaluated with the field basis at the same points in both maps (S135 A2). "
    "Notes kept: H_g = 1 in dm_dt and de_dt per S091.Q2 (exact for phi in [0,1]); the mesh spacing is h = W = 0.15 um, 600 x 320 elements on 90 x 48 um; "
    "the stiffness of the phi equation scales as 1/alpha_c."
)

model = {
    'name': old['name'],
    'description': desc,
    'fields': fields,
    'aux': [{'name': 'pore_mask', 'units': '1', 'default': 1,
             'description': 'grain geometry: 1 in pore space, 0 in grain; used locally as S_g = clamp(pore_mask) (S135 S1)'}],
    'params': params,
    'functions': F,
    'equations': eqs,
    'to_contract': to_contract,
    'from_contract': from_contract,
}
json.dump(model, open('model.json', 'w'), indent=1)
print('wrote model.json: %d fields, %d params, %d functions' % (len(fields), len(params), len(F)))
