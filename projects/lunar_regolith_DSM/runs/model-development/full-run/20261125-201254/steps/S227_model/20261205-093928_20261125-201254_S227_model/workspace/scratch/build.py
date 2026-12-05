"""Build model.json = S202 model + edits of S221, S223, S224 (+ outputs of S224, S225, S226)."""
import json, copy

src = json.load(open('inputs/S202_model.json'))
m = copy.deepcopy(src)
edits = []

def fidx(lst, name):
    for i, e in enumerate(lst):
        if e['name'] == name:
            return i
    raise KeyError(name)

# ---------- E1 (S221 S10; S223 S19; S226 S3, S4, Q4): eps_c value and its bound ----------
p = m['params'][fidx(m['params'], 'eps_c')]
p['value'] = 1e-05
p['source'] = 'S221'
p['description'] = (
    "numerical grain vapor conductance weight of J_c = -eps_c (1 - S_g) D_v grad(rho_v T_K)/T_K (S177 S4, form kept by S200 S4 and S221 A4); "
    "the grain rho_v rows carry no storage (A_v = 0) and are elliptic with conductance eps_c (1 - S_g) D_v > 0. Not a length; sets no mesh spacing. "
    "Value eps_c = delta_a = 1e-05 (S221 S10). Bound (S221 S9): eps_c <= r_max (l_g - 2 h)/L_c with r_max = 1e-3, l_g the 5 um grain on the S_g = 1/2 level set and L_c = 100 um; "
    "held at the coarsest declared mesh, h = W upper bound = 1.8595e-7 m (26 controls across 5 um): bound 4.46e-5, eps_c - bound = -3.46e-5, leak r_b = 2.24e-4 (S223 S19); "
    "at h = h_m: bound 4.65e-5, r_b = 2.15e-4 at every temperature (S221 S8, S10). "
    "Conductance floor of the water flux (corrected, S226 S3, S4, accepted S226.Q4): the B_c bend makes a_s = delta_a (1 + delta_a)/2 for phi > 1 + 3 delta_a/4, "
    "so the smallest eigenvalue of the water conductance over D_v is at least min(delta_a (1 + delta_a)/2, eps_c) = 5.0e-6 > 0 (not delta_a as stated in S221 S11). "
    "Source: derivation step S221 (the number appears there).")
edits.append(('E1', 'params.eps_c', 'value 1e-4 -> 1e-5 (= delta_a), source S177 -> S221; bound held at the coarsest declared mesh; corrected conductance floor', ['S221 S9', 'S221 S10', 'S223 S19', 'S226 S3', 'S226 S4', 'S226.Q4']))

# ---------- E2 (S223 S10): core indicator chi_b and the K_phi prefactor ----------
i_wb = fidx(m['functions'], 'w_b')
m['functions'].insert(i_wb + 1, {
    "name": "chi_b",
    "units": "1",
    "expr": "Min(1, S_g/delta_w)",
    "description": "core indicator complement of S223 S10: 1 in the band and pore (S_g >= delta_w), 0 in the grain core (S_g = 0), linear in the sliver 0 < S_g < delta_w (width sqrt(2 delta_w) h_m = 1.4e-3 h_m); equal to (1 + S_g/delta_w - sqrt((1 - S_g/delta_w)**2))/2 of the S223 result"})
for c in 'xyz':
    f = m['functions'][fidx(m['functions'], 'Kphi_' + c)]
    old = f['expr']
    assert old.startswith('W**2*(1 - S_g)*('), old
    f['expr'] = old.replace('W**2*(1 - S_g)*(', 'W**2*(1 - chi_b)*(', 1)
    f['description'] = (f"{c} component of the grain-side phi extension flux K_phi = W^2 (1 - chi_b)[(1 - epsilon_d) grad pore_mask P_n + epsilon_d grad phi] (S223 S10): "
                        "the S202 prefactor 1 - S_g is replaced by 1 - chi_b, so K_phi = 0 in the band and pore (pure smoothed-boundary band, normal stiffness S_g W^2) "
                        "and equals the S202 extension in the grain core, where phi stays defined and quasi-static")
edits.append(('E2', 'functions.chi_b (new), functions.Kphi_x/y/z', 'prefactor (1 - S_g) -> (1 - chi_b), chi_b = Min(1, S_g/delta_w)', ['S223 S10']))

# ---------- E3 (S224, S225 S11): no equation change for the lifted contact line ----------
edits.append(('E3', 'none (equations)', 'S224 derived no equation change (its result is the free-surface balance R_GT and two diagnostics); S225 S11 confirms Delta F0 = 0', ['S224 S8', 'S225 S11']))

# ---------- E4: derived model outputs (diagnostics), as functions not used in any residual ----------
diag = [
    {"name": "R_lim", "units": "1", "expr": "w_b*tau_phi*G_lim",
     "description": "derived model output (diagnostic): the limiter share of the phi residual, R_lim = w_b tau_phi G_lim (S224 S8, S225 S11); >= 0, and 0 wherever rho_v >= eps_v rho_vs or phi_t <= 0 (S225 S1). Not used in any equation."},
    {"name": "g_w", "units": "1/m", "expr": "(1 - phi)*sqrt(grad_pore_mask_x**2 + grad_pore_mask_y**2 + grad_pore_mask_z**2)",
     "description": "derived model output (diagnostic): gas-covered wall density g_w = (1 - phi)|grad pore_mask| (S223 S22, kept in S224 S8); int g_w dV is the grain-wall area (length in 2D) covered by gas, 0 for every no-gas contact. Not used in any equation."},
    {"name": "g_w_t", "units": "1/(m*s)", "expr": "-phi_t*sqrt(grad_pore_mask_x**2 + grad_pore_mask_y**2 + grad_pore_mask_z**2)",
     "description": "derived model output (diagnostic): time derivative of g_w, d g_w/dt = -phi_t |grad pore_mask| (pore_mask is fixed); its volume integral is d/dt int g_w dV, the rate of change of the gas-covered wall area asked for in S223.Q1 and S226.Q1. Not used in any equation."},
    {"name": "phi_w", "units": "1/m", "expr": "phi*sqrt(grad_pore_mask_x**2 + grad_pore_mask_y**2 + grad_pore_mask_z**2)",
     "description": "derived model output (diagnostic): wall phi profile, phi weighted by the wall measure |grad pore_mask| (S226.Q1: phi along the wall); its integral across the band along the wall normal is the band-averaged wall value of phi, since |grad pore_mask| integrates to 1 across a flat band (S223 A4); phi_w + g_w = |grad pore_mask|. Not used in any equation."},
    {"name": "lam_t", "units": "1", "expr": "S_g*a_s + eps_c*(1 - S_g)",
     "description": "derived model output (diagnostic): eigenvalue lambda_t of the water conductance tensor over D_v for directions tangential to the phi isolines (S226 S2, S10); >= min(delta_a (1 + delta_a)/2, eps_c) = 5.0e-6 (S226 S4). Not used in any equation."},
    {"name": "Theta_w", "units": "K*kg/m**3", "expr": "rho_v*T_K",
     "description": "derived model output (diagnostic): water transport potential Theta_w = rho_v T_K, uniform at every stationary state (S226 S5, S10). Not used in any equation."},
    {"name": "T_K_out", "units": "K", "expr": "T_K",
     "description": "derived model output (diagnostic): the temperature field T_K in kelvin along the wall (S226.Q1, S226 S8: a stationary U_s difference needs a temperature difference). Not used in any equation."},
]
i_tau = fidx(m['functions'], 'tau_phi')
m['functions'][i_tau]['description'] += "; also a derived model output (diagnostic) declared in S225 S11"
m['functions'].extend(diag)
edits.append(('E4', 'functions.R_lim, g_w, g_w_t, phi_w, lam_t, Theta_w, T_K_out (new); tau_phi description',
              'derived model outputs (diagnostics), not used in any residual', ['S223 S22', 'S224 S8', 'S225 S11', 'S226 S10', 'S226.Q1']))

# ---------- E5: descriptions ----------
eq = m['equations']['phi']
eq['description'] = "phase-field equation of S200 S6 with the S223 S10 extension flux: K_phi weighted by 1 - chi_b instead of 1 - S_g; phi itself in f_dw, g_tl and F_wet"
d = src['description']
d = d.replace("Phase-field model of water ice in the pores of a granular regolith: the S180 model with the S200 edits, plus the S202 repair of the output contract.",
              "Phase-field model of water ice in the pores of a granular regolith: the S202 model (S180 with the S200 edits and the S202 output contract) plus the S221 grain conductance and the S223 wall treatment (S227). "
              "CHANGES IN S227 FROM S202. (M1, S221 S10) eps_c = delta_a = 1e-5 instead of 1e-4; leak bound eps_c <= r_max (l_g - 2h)/L_c held at the coarsest declared mesh h = 1.8595e-7 m (bound 4.46e-5, r_b = 2.24e-4; S223 S19); conductance floor min(delta_a (1 + delta_a)/2, eps_c) = 5e-6 (S226 S3, S4). "
              "(M2, S223 S10) grain-side phi extension K_phi weighted by 1 - chi_b, chi_b = Min(1, S_g/delta_w), instead of 1 - S_g: the band is a pure smoothed-boundary operator, so no gas film at any angle from 20 to 160 degrees (S223 S12, S13, S15), no-gas contacts phi in {0, 1} exact (S223 S16) and stable (decay rate >= 2.022/tau_phi, S223 S14), Young tensions exact (S223 S20), conservation unchanged (S223 S18), phi stiffness floor delta_w W^2 > 0 (S223 S17). "
              "(M3, S224, S225 S11) no equation change for the lifted contact line: an open wedge is no stationary state and closes at the kinetic Gibbs-Thomson rate (S225 S10). "
              "(M4) derived outputs (functions used in no residual): R_lim, tau_phi, g_w, g_w_t (int g_w_t dV = d/dt int g_w dV), phi_w (wall phi profile), lam_t, Theta_w, T_K_out. "
              "Unknowns 4 (600 + 2)(320 + 2) = 775376 < 8e5. Everything else is S202 unchanged; the S202 text follows, with M1 and M2 superseding its eps_c and K_phi statements. S202:")
d = d.replace("(L2, S177) grain vapor leak through J_c, a departure from brief 3.4: r_b = 1.8e-3 for a 5 um grain in series in 90 um, 1.8e-4 for 50 um.",
              "(L2, S221, S223 S19) grain vapor leak through J_c, a departure from brief 3.4: with eps_c = 1e-5, r_b = 2.15e-4 for a 5 um grain in a 100 um column at h_m and 2.24e-4 at the coarsest declared mesh, below r_max = 1e-3.")
m['description'] = d

json.dump(m, open('model.json', 'w'), indent=1)
for e in edits:
    print(e)
print('functions', len(m['functions']), 'params', len(m['params']))
