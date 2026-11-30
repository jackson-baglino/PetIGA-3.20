"""Build model.json: S107 model + S120 changes (S122 as described in the work order) + S123 changes."""
import json, copy

src = json.load(open("inputs/S107_model.json"))
m = copy.deepcopy(src)

H1 = ("H1 (hypothesis, unconfirmed; S120 question 2): when ice already touches a grain at t = 0, the local maps give "
      "phi = 0 at grain nodes, and filling the grain-side layer needs about rho_i xi_g/2 of water per wall area. The "
      "c_ext bounds assume this vapor arrives through gas; under ice in contact it may come only from the psi_s snap "
      "release, so the fill may be starved and slowed by G_lim, leaving a thin gas layer for longer than 60 tau_e. To be "
      "tested with the 'no gas layer' and 'ice bridge' tests.")
H2 = ("H2 (hypothesis, unconfirmed; S120 question 3): the cause of brief item 12.3 (phi leaving its range by about 1% "
      "next to grains) is the conversion gas layer plus the psi_s snap at the first step. With f_ice = w phi and "
      "f_gas = w a_g the output water equals the stored water identically (S120 S13), so the second half of 12.3 is "
      "fixed by construction; the out-of-range phi is to be retested.")
H3 = ("H3 (hypothesis, unconfirmed): The 90-degree contact-line overshoot was traced to the jump left by phi = 0 at "
      "grain points inside the degenerate band. At 90 degrees the S107 equations have no deep-grain drift (S6), and the "
      "continuum maximum principle holds. The 2D case was not run. The cause stays unconfirmed until RP_CA_90 is rerun "
      "on code generated from the revised model.")

m["description"] = (
    "Phase-field model of water ice in the pores of a granular regolith (S078 equations, S087 values, S091 time "
    "derivatives, S103 contract as revised by S120). S120 changes: a grain-side normal extension flux F_ex in F1 of the "
    "phi equation (S120 S4), and contract fractions f_ice = w phi (unclamped phi) and f_gas = w a_g with the a_g floor "
    "unchanged (S120 S13), with the S120 S14 back maps; phi_c is removed. "
    "Rate factor c_ext (S120's c_v, declared in S120 S4): bounds 1.264 = k_n/eps_n <= c_ext <= "
    "eps_e a_e (1 - rho_vs(T_hi)/rho_i) W^3/(Q_max xi_g^2 d_0(T_lo)) = 4.933 (S120 S10, S11; the upper bound evaluated at "
    "the choices W = xi_g = h_m); value rule (S120 S12): c_ext = 2 for every temperature and alpha_c, because both bounds "
    "are free of the conditions; then tau_e = xi_g^2/D_e = c_ext rho_i xi_g^2/(D_v rho_vs) lies in [3.9e-4, 5.8] s and "
    "tau_e/tau_phi <= 0.0186. "
    "Known bounded departures: (1) water excess: under ice the floored gas factor a_g = delta_a counts vapor in "
    "f_gas = w delta_a, so the stored and contract water exceed the ice water by at most delta_a rho_vs(T_hi)/rho_i, "
    "about 5.3e-11 of the ice mass; the contract water rho_i f_ice + rho_v f_gas equals the stored water m_t exactly. "
    "(2) volume excess: f_ice + f_gas = w (1 + delta_a phi), at most delta_a = 1e-5 above the pore weight w, from the "
    "a_g floor. "
    "Known numerical property: the stiffness ratio tau_phi D_e/W^2 of the grain-side rows of the phi equation is about "
    "1e5 to 1e6 at alpha_c = 1e-4 (3.7e5 at -80 C to 8.2e5 at 0 C), worst 8.2e5 at 0 C with alpha_c = 1e-4; it "
    "scales as 1/alpha_c (about 4e4 to 8e4 at alpha_c = 1e-3, about 70 to 130 at alpha_c = 1); implicit stepping handles it, but "
    "the Newton and linear tolerances for phi near walls may need checking. F_ex depends on rho_v and T_K through "
    "tau_phi and D_e. "
    "Notes kept from S107: (a) psi_s snap at t = 0: from_contract gives psi_s from the contract pore weight, 0 or 1 for "
    "a binary mask; psi_s has no time derivative, so the first solve replaces it by the elliptic solution, moving pore "
    "space within xi_g of walls with zero net volume at flat walls (S103 S13). (b) The Yu-angle, grain-curvature and "
    "contact-foot bounds on xi_g are left out of its resolution bounds per S087.Q1 (test-geometry minimums). (c) H_g = 1 "
    "in dm_dt and de_dt per S091.Q2 (exact for phi in [0,1]). (d) The mesh spacing h is the minimum over the resolution "
    "lengths of choice/elements_per_length: h = 0.15 um, 600 x 320 elements on 90 x 48 um. "
    + H1 + " " + H2 + " " + H3
)

# fields: update phi description
for f in m["fields"]:
    if f["name"] == "phi":
        f["description"] = ("ice phase field: 1 in ice, 0 in gas; in the grain-side wall layer the pore-edge value "
                            "carried along the grain normal by F_ex; deep in a grain it keeps its mapped value 0 "
                            "(S078, S120)")

# params: add c_ext after p_fl
params = m["params"]
idx = [p["name"] for p in params].index("p_fl")
params.insert(idx + 1, {
    "name": "c_ext",
    "units": "1",
    "description": ("dimensionless rate factor of the grain-side extension, S120's c_v: D_e = D_v rho_vs/(c_ext rho_i). "
                    "Bounds [1.264, 4.933] (S120 S10, S11); value rule c_ext = 2, one value for every condition "
                    "(S120 S12)"),
    "value": 2.0,
    "source": "S120",
})
# p_fl is no longer used by the S120 back maps: drop it
params[:] = [p for p in params if p["name"] != "p_fl"]

# functions: remove phi_c, f_ice, f_gas, dm_c; add S120 functions
funcs = [f for f in m["functions"] if f["name"] not in ("phi_c", "f_ice", "f_gas", "dm_c")]
new = [
    {"name": "D_e", "units": "m**2/s", "expr": "D_v*rho_vs/(c_ext*rho_i)",
     "description": "extension diffusivity, the vapor-limited deposition diffusivity (S120 S4)"},
    {"name": "chi_e", "units": "1", "expr": "w_wt*S_sh*Min(Max(1 - pore_mask, 0), 1)",
     "description": "grain weight of the extension; zero wherever pore_mask = 1 (S120 S3)"},
    {"name": "N_psi", "units": "1/m**2",
     "expr": "grad_psi_s_x**2 + grad_psi_s_y**2 + grad_psi_s_z**2 + delta_a**2/ell_s**2",
     "description": "regularized |grad psi_s|^2 (S120 S2)"},
    {"name": "G_e", "units": "1",
     "expr": "(grad_psi_s_x*grad_phi_x + grad_psi_s_y*grad_phi_y + grad_psi_s_z*grad_phi_z)/N_psi",
     "description": "normal projection of grad phi on grad psi_s (S120 S2)"},
    {"name": "F_ex_x", "units": "m", "expr": "tau_phi*D_e*chi_e*G_e*grad_psi_s_x",
     "description": "x component of the extension flux in F1 of the phi equation (S120 S4)"},
    {"name": "F_ex_y", "units": "m", "expr": "tau_phi*D_e*chi_e*G_e*grad_psi_s_y",
     "description": "y component of the extension flux (S120 S4)"},
    {"name": "F_ex_z", "units": "m", "expr": "tau_phi*D_e*chi_e*G_e*grad_psi_s_z",
     "description": "z component of the extension flux (S120 S4)"},
    {"name": "f_ice", "units": "1", "expr": "w_wt*phi",
     "description": "contract ice fraction, unclamped phi (S120 S13)"},
    {"name": "f_gas", "units": "1", "expr": "w_wt*a_g",
     "description": "contract gas fraction with the a_g floor (S120 S13); f_ice + f_gas = w_wt (1 + delta_a phi)"},
]
funcs.extend(new)
m["functions"] = funcs

# phi equation
m["equations"]["phi"] = {
    "F0": "w_wt*tau_phi*(phi_t + G_lim) + S_sh*f_dw - S_sh*lam_c*g_tl*U_s - F_wet",
    "F1": ["S_sh*W**2*grad_phi_x + F_ex_x", "S_sh*W**2*grad_phi_y + F_ex_y", "S_sh*W**2*grad_phi_z + F_ex_z"],
    "description": "phase-field equation R_phi with the grain-side extension flux F_ex (S078 S12, S087, S120 S4)",
}

S = "((2*Min(Max(psi_s, 0), 1/2))**(ell_s/xi_g)*(1 - (2 - 2*Max(Min(psi_s, 1), 1/2))**(ell_s/xi_g)/2))"
w = f"(delta_w + (1 - delta_w)*{S})"
ag = "(delta_a + (1 - delta_a)*Min(Max(1 - phi, 0), 1))"
m["to_contract"] = {
    "ice_fraction": f"{w}*phi",
    "gas_fraction": f"{w}*{ag}",
    "T": "T_K - T_off",
    "rho_v": "rho_v",
}
wb = "Min(Max(ice_fraction + gas_fraction - delta_a*ice_fraction, delta_w), 1)"
q = f"(({wb} - delta_w)/(1 - delta_w))"
m["from_contract"] = {
    "psi_s": f"(2*Min({q}, 1/2))**(xi_g/ell_s)/2 + 1/2 - (2 - 2*Max({q}, 1/2))**(xi_g/ell_s)/2",
    "phi": f"Min(Max(ice_fraction/{wb}, 0), 1)",
    "rho_v": "rho_v",
    "T_K": "T + T_off",
}

json.dump(m, open("model.json", "w"), indent=1)
print("written; params", len(m["params"]), "functions", len(m["functions"]))
