"""Build model.json from inputs/S202_model.json with exactly the S221, S223 edits,
the S226 floor correction (descriptions), and the declared diagnostics."""
import json, copy

S202 = json.load(open('inputs/S202_model.json'))
m = copy.deepcopy(S202)
m['name'] = 'ice_regolith_pf'

m['description'] = (
    "Phase-field model of water ice in the pores of a granular regolith: the S202 model with exactly the S221 and "
    "S223 changes, the S226 correction of the stated conductance floor (S226.Q4), and the diagnostics settled in "
    "S229.Q1-Q2. S224 and S225 change no equation. EDITS AGAINST S202, each with its source step. "
    "(E1, S221 S9-S10) param eps_c: value lowered from the S177 rule to delta_a, which keeps the grain leak ratio "
    "of the smallest grain of the brief (5 um across, in a 100 um column) below r_max at every temperature and on "
    "the coarsest declared mesh (S221 S10, S223 S19); the form of J_c is unchanged. "
    "(E2, S223 S10) the prefactor of the grain-side extension flux Kphi changes from (1 - S_g) to (1 - chi_b), with "
    "the new helper chi_b = Min(1, S_g/delta_w): Kphi = 0 in the wall band and the pore (S_g >= delta_w), and the "
    "S202 extension in the grain core (S_g = 0). This removes the large-angle wall film (S223 S6, S15), keeps the "
    "no-gas contact exact and stable from 20 to 160 degrees (S223 S12-S16), keeps the Young tensions exact (S223 "
    "S20), and leaves every grain-free state unchanged term by term (S223 S21). "
    "(E3, S226 S3-S4, S226.Q4) the stated floor of the water conductance is Min(delta_a (1 + delta_a)/2, eps_c), "
    "not delta_a; descriptions only, no expression changes. "
    "(E4, S223 S22, S224 S8, S229.Q1) diagnostic function g_w = (1 - phi) sqrt(N_g), the gas-covered wall density "
    "with the regularized normal norm N_g. "
    "(E5, S224 S8, S225 S11) diagnostic function R_lim = w_b tau_phi G_lim; the S202 function tau_phi is declared a "
    "diagnostic as it stands. "
    "(E6, S226 S10, S229.Q2) diagnostic functions lam_t, lam_n (the eigenvalues of the water conductance over D_v, "
    "lam_n with N_pr) and Theta_w = rho_v T_K. Diagnostics are helper functions used by no equation; they add no "
    "unknown. "
    "(E7, S229) descriptions rewritten without decimal literals; every value and every other expression is as in "
    "S202. "
    "OMITTED (S229.Q2): the time derivatives of the wall diagnostics g_w and phi_w are not declared as functions; "
    "they are formed from snapshots. "
    "KEPT FROM S202 (S200, S202): q_c, the counted ice per total volume, from the index-1 relation "
    "q_c = S_g Min(Max(phi, 0), 1); phi relaxation weight w_b; storage, capacity and conductivity in q_c; grain "
    "vapor storage removed (A_v = 0 in grains) with the grain vapor flux J_c kept; phi itself in f_dw, g_tl and "
    "F_wet; no one-time initialization; the S202 contract maps and the S202 conversion of gridded data in both "
    "directions (phi read back from gas_fraction, q_c from ice_fraction, grain_value of phi 0). "
    "CONSERVATION: water flux J_w = S_g J + J_c and energy flux J_e = -k_v grad T_K + L_sub J_w in conservation "
    "form with F0 the exact time derivative of m_t and e_t, so int m_t dV and int e_t dV are conserved exactly in a "
    "closed sample (S200 S5, S223 S18). The water conductance tensor over D_v has eigenvalues lam_t and lam_n, both "
    "at least Min(delta_a (1 + delta_a)/2, eps_c) > 0 (S226 S4), so the rho_v rows are uniformly elliptic, also in "
    "grains where A_v = 0. The phi stiffness floor is delta_w W**2 (S223 S17). "
    "KNOWN LIMITS. (L1) water counted through the outputs differs from the stored water by delta_a rho_v q_c "
    "(S202 S9). (L2) grain vapor leak through J_c, a departure from brief 3.4, bounded by S221 S9. (L3) the "
    "contact-angle error from the mesh-fixed wall band was derived for the S202 band stiffness (S164, S200 S11); "
    "with E2 the Young tensions are exact (S223 S20). (L4) pore_mask and the gridded ice fraction are used as "
    "control values of the p = 2 field basis (S202 L4). (L5) the discrete L2 projection of q_c and the phi controls "
    "may leave their continuous ranges slightly (S200 S12). (L6) backward Euler conserves int m_t up to "
    "(1 - delta_a) Delta q_c Delta rho_v per step. Resolution: W = h_m with one element per W (600 x 320 elements "
    "on 90 x 48 um); W is the only resolution length. eps_c, epsilon_d, delta_s, delta_w and delta_a are "
    "dimensionless coefficients declared as plain value params; they set no mesh spacing."
)

# ---------- fields: descriptions without decimal literals ----------
fd = {f['name']: f for f in m['fields']}
fd['rho_v']['description'] = (
    "vapor density per unit gas volume (S078). In grains it carries no storage (A_v = 0, S200 S4) and is fixed by "
    "the elliptic grain row with conductance eps_c (1 - S_g) D_v, eps_c = delta_a (S221). Contract: identity both "
    "ways.")

# ---------- params ----------
pd = {p['name']: p for p in m['params']}
pd['alpha_c']['description'] = (
    "condensation coefficient, from 1/10000 to 1 (run condition; brief 3.1); enters beta_sub (S087, S135). "
    "Source: run condition set per simulation; no value in the file.")
pd['theta']['description'] = (
    "Young contact angle of ice on the grain, in radians, 20 to 160 degrees (run condition; brief 3.7); enters "
    "F_wet (S135 S9, S139). Source: run condition set per simulation; no value in the file.")
pd['T_off']['description'] = (
    "Celsius offset, equal to T_hi of S087 (S107, S139). Source: derivation step S087 (the number appears there).")
pd['delta_w']['description'] = (
    "floor of the phi relaxation weight w_b (S200 S6), of the pore-indicator denominator Max(S_g, delta_w) in the "
    "gas_fraction and phi contract maps (S202), and threshold of the core indicator chi_b (S223 S10). Source: "
    "derivation step S087 (the number appears there).")
pd['G_g']['description'] = (
    "gas-gradient coefficient of the Gibbs-Thomson temperature offset (S091 S12); enters only the W bound. "
    "Source: derivation step S091 (the number appears there).")
pd['delta_s']['description'] = (
    "half-width of the C1 smoothing band of the tilt clip in s_bar (S179 S1, S5). Bound: 0 < delta_s <= "
    "s_cap - lam_c(T_hi) U_imax (S179 S4), so s_bar equals the clip exactly in the W design range. Rule: "
    "delta_s = s_cap/100, far below the bound (S179 S5). Error: s_bar differs from the clip by at most delta_s/4, "
    "and only for |x_s| within delta_s of s_cap (S179 S2). Source: derivation step S179 (the number appears there).")
pd['epsilon_d']['description'] = (
    "isotropic grain-side stiffness relative to the normal extension stiffness in K_g (S174 S5); since S223 S10 it "
    "acts only in the grain core (1 - chi_b > 0). Bounds and value from S174 S15 (deep-grain mass coupling and "
    "contact-angle shift). Source: derivation step S174 (the number appears there).")
pd['eps_c']['value'] = 1e-05
pd['eps_c']['source'] = 'S221'
pd['eps_c']['description'] = (
    "numerical grain vapor conductance weight of J_c = -eps_c (1 - S_g) D_v grad(rho_v T_K)/T_K (S177 S4, form "
    "kept). Value delta_a (S221 S10): below the sufficient bound eps_c <= r_max (l_g - 2 h_m)/L_c for the smallest "
    "grain of the brief (S221 S9), at every temperature (S221 S8) and on the coarsest declared mesh (S223 S19). "
    "With eps_c = delta_a no new conductance contrast is added: the water conductance floor is "
    "Min(delta_a (1 + delta_a)/2, eps_c) (S226 S4, S226.Q4). Not a length; sets no mesh spacing. Source: "
    "derivation step S221 (the number appears there).")
pd['W']['description'] = (
    "ice-gas interface width, the only resolution length. Upper bounds: curvature, heat jump, Gibbs-Thomson gas "
    "gradient, coupling at T_hi (S087 S13, from S048, S085); lower bound: mesh rule W >= h. Bounds, value rule and "
    "mesh rule unchanged from S107 and S164; the S221 leak bound holds at the coarsest W the rule allows "
    "(S223 S19).")

# ---------- functions ----------
funcs = m['functions']
names = [f['name'] for f in funcs]
fn = {f['name']: f for f in funcs}

fn['tau_phi']['description'] = (
    "phase-field relaxation time (S087; S135, S139 symbol tau_phi); equal to the S107 value except where |x_s| is "
    "within delta_s of s_cap (S179 S5). Also a declared diagnostic output (S225 S11).")
fn['A_v']['description'] = (
    "vapor storage weight of S200 S4: S_g - (1 - delta_a)(q_c - S_g B_c); equals S_g a_s when q_c = S_g phi on "
    "[0, 1]; 0 in grains (grain vapor storage removed, S200 S4)")

chi_b = {
    "name": "chi_b",
    "units": "1",
    "expr": "Min(1, S_g/delta_w)",
    "description": "core indicator complement of S223 S10: 1 in the wall band and the pore (S_g >= delta_w), 0 in "
                   "the grain core (S_g = 0), linear in the sliver 0 < S_g < delta_w",
}
i = names.index('Kphi_x')
funcs.insert(i, chi_b)
for c in 'xyz':
    f = fn['Kphi_' + c]
    old = "W**2*(1 - S_g)*((1 - epsilon_d)*grad_pore_mask_%s*P_n + epsilon_d*grad_phi_%s)" % (c, c)
    assert f['expr'] == old, f['expr']
    f['expr'] = "W**2*(1 - chi_b)*((1 - epsilon_d)*grad_pore_mask_%s*P_n + epsilon_d*grad_phi_%s)" % (c, c)
    f['description'] = ("%s component of the grain-side phi flux K_g grad phi (S174 S5, S179 S7), with the "
                        "prefactor 1 - chi_b of S223 S10 in place of the S202 1 - S_g: zero in the band and pore, "
                        "the S202 flux in the grain core" % c)

for c in 'xyz':
    fn['Jc_' + c]['description'] = (
        "%s component of the grain vapor flux J_c = -eps_c (1 - S_g) D_v grad(rho_v T_K)/T_K (S177 S4, kept by "
        "S200 S4; eps_c = delta_a, S221); 0 where S_g = 1" % c)

diag = [
    {"name": "g_w", "units": "1/m", "expr": "(1 - phi)*sqrt(N_g)",
     "description": "diagnostic output (S223 S22, S224 S8; S229.Q1: with N_g): gas-covered wall density "
                    "(1 - phi)|grad pore_mask|, regularized by N_g; its volume integral is the grain-wall area "
                    "covered by gas plus the floor (1 - phi) delta_a/W. Used by no equation."},
    {"name": "R_lim", "units": "1", "expr": "w_b*tau_phi*G_lim",
     "description": "diagnostic output (S224 S8, S225 S11): limiter share of the phi residual; 0 wherever "
                    "rho_v >= eps_v rho_vs or phi_t <= 0 (S225 S1). Used by no equation."},
    {"name": "lam_t", "units": "1", "expr": "S_g*a_s + eps_c*(1 - S_g)",
     "description": "diagnostic output (S226 S2, S10): eigenvalue of the water conductance tensor over D_v for "
                    "directions tangential to the phi isolines; at least Min(delta_a (1 + delta_a)/2, eps_c) "
                    "(S226 S4). Used by no equation."},
    {"name": "lam_n", "units": "1",
     "expr": "S_g*(a_s + (1 - a_s)*(grad_phi_x**2 + grad_phi_y**2 + grad_phi_z**2)/N_pr) + eps_c*(1 - S_g)",
     "description": "diagnostic output (S226 S2, S10; S229.Q2: with N_pr): eigenvalue of the water conductance "
                    "tensor over D_v along grad phi. Used by no equation."},
    {"name": "Theta_w", "units": "K*kg/m**3", "expr": "rho_v*T_K",
     "description": "diagnostic output (S226 S5, S10): water transport potential rho_v T_K, uniform at every "
                    "stationary state. Used by no equation."},
]
funcs.extend(diag)

# section references of the brief written without a decimal point
import re
_ref = re.compile(r'brief (\d)\.(\d+)')
def _fix(d):
    if isinstance(d, dict) and isinstance(d.get('description'), str):
        d['description'] = _ref.sub(r'brief section \1 item \2', d['description'])
m['description'] = _ref.sub(r'brief section \1 item \2', m['description'])
for group in (m['fields'], m['aux'], m['params'], m['functions'], list(m['equations'].values())):
    for d in group:
        _fix(d)

json.dump(m, open('model.json', 'w'), indent=1)
print('written model.json with', len(m['functions']), 'functions')
