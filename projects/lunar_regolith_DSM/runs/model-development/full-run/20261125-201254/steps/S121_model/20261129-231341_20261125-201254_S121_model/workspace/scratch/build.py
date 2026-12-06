"""Build model.json from inputs/S107_model.json plus the S120 changes only."""
import json, copy

m = json.load(open('inputs/S107_model.json'))
new = copy.deepcopy(m)

new['description'] = (
    "Phase-field model of water ice in the pores of a granular regolith (S078 equations, S087 values, S091 time "
    "derivatives), S107 file with the S120 changes: a divergence-form normal-extension flux F_ex in F_1 of the phi "
    "equation and the S120 output contract. "
    "Notes: (1) Output contract (S120 S13, confirmed in S120.Q1): f_ice = w_wt phi (unclamped), f_gas = w_wt a_g. "
    "The contract water rho_i f_ice + rho_v f_gas equals the stored water m_t identically (dm_c = 0). "
    "KNOWN DEPARTURE: because of the a_g floor delta_a, f_ice + f_gas = w_wt (1 + delta_a phi), so ice_fraction + "
    "gas_fraction can exceed 1 by at most delta_a = 1e-5 (where w_wt = 1, phi = 1). The water held by this excess "
    "volume, delta_a w_wt phi rho_v, is at most delta_a rho_vs(T_hi)(1 + U_imax) = 4.9e-8 kg m^-3, which is "
    "5.3e-11 of the ice density rho_i (in ice-volume terms an excess of at most 5.3e-11): it uses rho_v <= "
    "rho_vs(T_hi)(1 + U_imax) at an ice surface (S087) and phi, w_wt <= 1 (S121 S5). "
    "(2) psi_s snap at t = 0: from_contract gives psi_s = S_m^-1((w_b - delta_w)/(1 - delta_w)), 0 or about 1 for a "
    "binary mask; psi_s has no time derivative, so the first solve replaces it by the elliptic solution (S103 S13). "
    "(3) The Yu-angle, grain-curvature and contact-foot bounds on xi_g are left out of its resolution bounds per "
    "S087.Q1 (test-geometry minimums). (4) H_g = 1 in dm_dt and de_dt per S091.Q2 (exact for phi in [0,1]). "
    "(5) The mesh spacing h is the minimum over the resolution lengths of choice/elements_per_length: h = 0.15 um, "
    "600 x 320 elements on 90 x 48 um. The extension adds no length: its rate D_e = D_v rho_vs/(c_v rho_i) acts "
    "over the wall layer xi_g, which the xi_g mesh rule already resolves (S120 S12). "
    "(6) Extension rate factor c_v = 2 (S120 S12), inside its derived bounds c_v_lo = k_n/eps_n = 1.264 (S120 S10, "
    "vapor stays >= 3/4 rho_vs during a grain-side fill) and c_v_hi = eps_e a_e (1 - rho_vs(T_hi)/rho_i) W^3/"
    "(Q_max xi_g^2 d_0(T_lo)) = 4.933 at W = xi_g = h (S120 S11, grain side lags the pore edge by at most "
    "eps_e tau_phi); both bounds are independent of T and alpha_c, so one value serves every condition. If W or "
    "xi_g are changed, c_v must stay in [c_v_lo, c_v_hi] (functions of the same names). "
    "(7) KNOWN NUMERICAL PROPERTY (S120.Q4): on the grain side the ratio of the extension to the pore diffusion, "
    "tau_phi D_e/W^2 = (tau_phi/tau_e)(xi_g/W)^2, is of order 1e5 to 1e6 at alpha_c = 1e-4 (S120.Q4 gives "
    "about 3e5 at -80 C; the S121 check gives 3.7e5 at -80 C and 8.2e5 at 0 C, at saturation), so the "
    "grain-side rows of the phi equation are stiff. Implicit stepping handles this, but Newton and linear "
    "tolerances for phi near walls may need checking; F_ex depends on rho_v and T_K through tau_phi and D_e, "
    "and the Jacobian must include these terms. "
    "HYPOTHESES (not shown, to be tested): (H1, S120.Q2) starved grain-side fill: when ice already touches a "
    "grain at t = 0, phi = 0 at grain nodes, and filling the grain-side layer needs about rho_i xi_g/2 of water "
    "per wall area; under ice in contact this water can only arrive through ice (a_g = delta_a) or from the psi_s "
    "snap release, so the fill may be starved and slowed by G_lim, leaving a thin gas layer longer than 60 tau_e; "
    "to be tested with the no-gas-layer and ice-bridge tests. (H2, S120.Q3) the cause of brief item 12.3 (phi "
    "leaving its range by about 1% next to grains) is the conversion gas layer plus the psi_s snap at the first "
    "step; the water half of 12.3 is fixed by construction (contract water = m_t), the range half is to be "
    "retested. (H3, S119.Q3) the cause of the 90-degree contact-line behavior as stated in S119.Q3; the S119 text "
    "was not among this step's inputs, so it is recorded by reference only."
)

# ---- params: add the S120 extension constants ----
add_params = [
    {"name": "c_v", "units": "1",
     "description": "rate factor of the normal extension, D_e = D_v rho_vs/(c_v rho_i), tau_e = xi_g^2/D_e "
                    "(S120 S12). Derived bounds [c_v_lo, c_v_hi] = [1.264, 4.933] (S120 S10, S11); value rule: "
                    "c_v = 2, inside both bounds for every T and alpha_c; mesh rule: none of its own, the "
                    "extension acts over xi_g, resolved by the xi_g mesh rule (S120 S12)",
     "value": 2.0, "source": "S120"},
    {"name": "k_n", "units": "1",
     "description": "vapor-drop constant of a grain-side fill (S120 S9)", "value": 0.3161, "source": "S120"},
    {"name": "eps_n", "units": "1",
     "description": "allowed vapor drop across the grain-side layer, relative to rho_vs (S120 S10)",
     "value": 0.25, "source": "S120"},
    {"name": "eps_e", "units": "1",
     "description": "allowed lag tau_e/tau_phi of the grain-side layer (S120 S11)",
     "value": 0.1, "source": "S120"},
    {"name": "Q_max", "units": "1",
     "description": "largest value of the S087 Q fit on |s| <= s_cap (S120 S11)",
     "value": 1.26596, "source": "S120"},
    {"name": "T_lo", "units": "K",
     "description": "lowest temperature of the brief, 193.15 K (S120 S11)",
     "value": 193.15, "source": "S120"},
]
names = [p['name'] for p in new['params']]
for p in add_params:
    assert p['name'] not in names
# insert before the resolution lengths (after p_fl)
idx = names.index('p_fl') + 1
new['params'][idx:idx] = add_params

# ---- functions ----
funcs = new['functions']
fnames = [f['name'] for f in funcs]

def insert_after(name, items):
    i = [f['name'] for f in funcs].index(name) + 1
    funcs[i:i] = items

# extension functions after tau_phi (they use tau_phi, D_v, rho_vs, S_sh, w_wt)
ext = [
    {"name": "D_e", "units": "m**2/s", "expr": "D_v*rho_vs/(c_v*rho_i)",
     "description": "extension diffusivity, vapor-limited deposition diffusivity (S120 S4)"},
    {"name": "tau_e", "units": "s", "expr": "xi_g**2/D_e",
     "description": "extension time over one wall width (S120 S4, S12); not used in the equations"},
    {"name": "chi_e", "units": "1", "expr": "w_wt*S_sh*Min(Max(1 - pore_mask, 0), 1)",
     "description": "grain weight of the extension; 0 wherever pore_mask = 1 (S120 S3)"},
    {"name": "N_psi", "units": "1/m**2",
     "expr": "grad_psi_s_x**2 + grad_psi_s_y**2 + grad_psi_s_z**2 + delta_a**2/ell_s**2",
     "description": "regularized |grad psi_s|^2 (S120 S2)"},
    {"name": "G_e", "units": "1",
     "expr": "(grad_psi_s_x*grad_phi_x + grad_psi_s_y*grad_phi_y + grad_psi_s_z*grad_phi_z)/N_psi",
     "description": "normal projection grad psi_s . grad phi / N_psi (S120 S2)"},
    {"name": "F_ex_x", "units": "m", "expr": "tau_phi*D_e*chi_e*G_e*grad_psi_s_x",
     "description": "x component of the extension flux in F_1 of the phi equation (S120 S4)"},
    {"name": "F_ex_y", "units": "m", "expr": "tau_phi*D_e*chi_e*G_e*grad_psi_s_y",
     "description": "y component of the extension flux (S120 S4)"},
    {"name": "F_ex_z", "units": "m", "expr": "tau_phi*D_e*chi_e*G_e*grad_psi_s_z",
     "description": "z component of the extension flux (S120 S4)"},
    {"name": "rho_vs_hi", "units": "kg/m**3",
     "expr": "m_w*P_1*exp(k_p0/T_off + k_p1 + k_p2*T_off + k_p3*T_off**2 + k_p4*T_off**3 + k_p5*log(T_off/T_1))/(k_B*T_off)",
     "description": "rho_vs at T_hi = T_off = 273.15 K, for the c_v upper bound (S120 S11)"},
    {"name": "c_v_lo", "units": "1", "expr": "k_n/eps_n",
     "description": "lower bound on c_v: vapor drop of a grain-side fill <= eps_n rho_vs (S120 S10)"},
    {"name": "c_v_hi", "units": "1",
     "expr": "eps_e*a_e*(1 - rho_vs_hi/rho_i)*W**3*rho_i*k_B*T_lo/(Q_max*xi_g**2*gamma_iv*m_w)",
     "description": "upper bound on c_v: tau_e <= eps_e tau_phi, with d_0(T_lo) = gamma_iv m_w/(rho_i k_B T_lo) (S120 S11)"},
]
insert_after('tau_phi', ext)

# contract functions: replace f_ice, f_gas, dm_c
for f in funcs:
    if f['name'] == 'f_ice':
        f['expr'] = 'w_wt*phi'
        f['description'] = 'contract ice fraction, unclamped phi (S120 S13, S120.Q1)'
    if f['name'] == 'f_gas':
        f['expr'] = 'w_wt*a_g'
        f['description'] = 'contract gas fraction with the a_g floor (S120 S13, S120.Q1)'
    if f['name'] == 'dm_c':
        f['description'] = 'stored minus contract water mass; identically 0 with the S120 contract (S120 S13)'
# phi_c no longer used by the contract; remove it (only S103 contract used it)
funcs[:] = [f for f in funcs if f['name'] != 'phi_c']
funcs.append({"name": "f_exc", "units": "1", "expr": "f_ice + f_gas - w_wt",
              "description": "contract excess over the pore weight, = delta_a w_wt phi <= delta_a (S120 S13); known departure"})
funcs.append({"name": "m_exc", "units": "kg/m**3", "expr": "rho_v*f_exc",
              "description": "water held by the excess volume, <= delta_a rho_vs(T_hi)(1 + U_imax) = 5.3e-11 rho_i (S121 S5)"})

# ---- phi equation ----
new['equations']['phi'] = {
    "F0": m['equations']['phi']['F0'],
    "F1": ["S_sh*W**2*grad_phi_x + F_ex_x",
           "S_sh*W**2*grad_phi_y + F_ex_y",
           "S_sh*W**2*grad_phi_z + F_ex_z"],
    "description": "phase-field equation R_phi with the normal-extension flux F_ex in F_1 (S078 S12, S087, S120 S4)",
}

# ---- fields: grain values and descriptions ----
for fld in new['fields']:
    if fld['name'] == 'phi':
        fld['description'] = ("ice phase field: 1 in ice, 0 in gas; on the grain side of a wall it is the pore-edge "
                              "value carried along the grain normal by F_ex; deep in a grain it keeps its mapped value 0 (S120 S5, S14)")
        fld['grain_value'] = 0
    if fld['name'] == 'psi_s':
        fld['grain_value'] = 0

# ---- contract ----
S = "((2*Min(Max(psi_s, 0), 1/2))**(ell_s/xi_g)*(1 - (2 - 2*Max(Min(psi_s, 1), 1/2))**(ell_s/xi_g)/2))"
w = f"(delta_w + (1 - delta_w)*{S})"
ag = "(delta_a + (1 - delta_a)*Min(Max(1 - phi, 0), 1))"
new['to_contract'] = {
    "ice_fraction": f"{w}*phi",
    "gas_fraction": f"{w}*{ag}",
    "T": "T_K - T_off",
    "rho_v": "rho_v",
}
wb = "Min(Max(ice_fraction + gas_fraction - delta_a*ice_fraction, delta_w), 1)"
u = f"(({wb} - delta_w)/(1 - delta_w))"
new['from_contract'] = {
    "psi_s": f"(2*Min({u}, 1/2))**(xi_g/ell_s)/2 + 1/2 - (2 - 2*Max({u}, 1/2))**(xi_g/ell_s)/2",
    "phi": f"Min(Max(ice_fraction/{wb}, 0), 1)",
    "rho_v": "rho_v",
    "T_K": "T + T_off",
}

json.dump(new, open('model.json', 'w'), indent=1)
print('written; params', len(new['params']), 'functions', len(new['functions']))
