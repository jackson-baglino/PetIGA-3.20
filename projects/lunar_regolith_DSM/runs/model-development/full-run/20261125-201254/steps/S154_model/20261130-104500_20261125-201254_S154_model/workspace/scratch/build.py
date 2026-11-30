import json, copy

m = copy.deepcopy(json.load(open('inputs/S142_model.json')))

m['description'] = (
    "Phase-field model of water ice in the pores of a granular regolith: the S142 model (S123 with the S135 and S139 changes) "
    "plus exactly the two S152 changes. C1 (S152 S9): the regularizing floor of |grad pore_mask| in F_wet is weighted by S_g, "
    "so F_wet = 0 deep in a grain and deep-grain phi is frozen (S152 S10). C2 (S152 S11): a grain-side vapor flux "
    "J_g = -eps_g (1 - S_g) D_v grad rho_v is added to the water flux, and L_sub J_g to the energy flux, so rho_v stays determined "
    "inside grains. With pore_mask = 1 every F0 and F1 is the S142 one, term by term (S_g = 1 restores the floor and J_g = 0). "
    "Conservation: the continuous equations conserve total water int m_t dV and total energy int e_t dV exactly in a closed sample "
    "(water flux S_g J + J_g and energy flux -k_v grad T_K + L_sub (S_g J + J_g) in conservation form; S152 S12). "
    "Known departure from brief section 3.4 (vapor does not pass through grains): C2 lets vapor diffuse through grains with "
    "conductance eps_g D_v, eps_g = 1.7e-3; through a 5 um grain in series in a 90 um sample the leak is 3.1% of the pore flux scale, "
    "and 0.31% for 50 um grains (S152 S18, S19); the latent heat it carries is conserved exactly. eps_g is bounded below by "
    "eps_lo = 1.02e-3 (grain-side vapor depression below U_imax rho_vs for every mesh with h = W, S152 S17) and above by "
    "eps_q l_g/L_s = 2.78e-3 (S152 S18). Known kink kept: a_s contains Max(1 - phi_e/w_wt, 0), a kink in phi at phi = 1 wherever ice "
    "is present (S152 neglected); it is kept so that the no-grain equations stay identical to S142, and it is the next candidate "
    "for a smooth form if Newton stalls near phi = 1. Other known limits, unchanged from S142 (S139, S135): "
    "(L1) contract states with ice_fraction + gas_fraction != w_wt lie outside the image of the forward map; for states in the image "
    "the round trip is exact up to round-off amplified by 1/(0.75 delta_w), at most 1.1e-10 in recovered phi. "
    "(L2) contact angle: the wall band of S_g is fixed by the mesh (xi_eq = 4.3e-8 m for p = 2, h = 0.15 um); the S087 bound "
    "(7.4e-8 m at 20 and 160 degrees) is met for 30 to 150 degrees only; at 20 and 160 degrees the estimated angle error is about 3 degrees. "
    "(L3) pore_mask is assumed evaluated with the field B-spline basis (p = 2) from control values in {0,1}, at the same points in "
    "to_contract and from_contract. (L4) deep-grain phi may store up to delta_w of ice; with C1 it no longer drifts there. "
    "(L5) under ice touching a grain f_gas <= 1.5 delta_w (no gas layer). (L6) water and energy counted through the outputs differ from "
    "the stored totals by delta_a rho_v f_ice (times L_sub), at most 5.3e-11 of the ice mass. (L7) at t = 0 |f_ice - I_h| <= 0.5 delta_w "
    "and |f_gas - G_h| <= 1.5 delta_w between nodes. (L8) contact-line grain-node phi adds O(p h W) per unit line length. "
    "(L9) phi_e'' jumps by up to 1/delta_w at the ramp ends. Storage rates are written with the clamps inactive, exact for phi in [0,1]. "
    "Resolution: W = h_m with one element per W (600 x 320 elements on 90 x 48 um); eps_g is a dimensionless coefficient declared "
    "with its bounds and sets no mesh spacing."
)

# params: add eps_g and the names its bounds use
new_params = [
    {"name": "eps_lo", "units": "1",
     "description": "lower bound on eps_g: supremum over h = W -> 0 and over the brief's ranges of the grain-side vapor-depression bound (S152 S17, Q1)",
     "value": 0.00102, "source": "S152"},
    {"name": "l_g", "units": "m",
     "description": "smallest grain size, 5 um (brief section 2), used in the leak bound eps_q l_g/L_s (S152 S18)",
     "value": 5e-06, "source": "S152"},
    {"name": "L_s", "units": "m",
     "description": "longest sample length along a flux, 90 um (brief requirement 4.10), used in the leak bound (S152 S18)",
     "value": 9e-05, "source": "S152"},
    {"name": "eps_gc", "units": "1",
     "description": "chosen value of eps_g, 1.7e-3: geometric mean of eps_lo and eps_q l_g/L_s rounded to two digits (S152 S19)",
     "value": 0.0017, "source": "S152"},
    {"name": "eps_g", "units": "1",
     "description": ("grain vapor conductance relative to D_v (change C2, S152 S11). A dimensionless numerical coefficient, not a length: "
                     "it sets no mesh spacing; the mesh is set by W alone (h = W). elements_per_length = 1 is given only because the format requires it. "
                     "Bounds: eps_lo = 1.02e-3 (S152 S17) to eps_q l_g/L_s = 2.78e-3 (S152 S18); value eps_gc = 1.7e-3 (S152 S19), inside the bounds "
                     "for every condition and every mesh with h = W. Known departure from brief section 3.4: vapor leaks through grains at 3.1% of the "
                     "pore flux scale for a 5 um grain in series in a 90 um sample, 0.31% for 50 um grains."),
     "resolution": {"bounds": ["eps_lo", "eps_q*l_g/L_s"], "choice": "eps_gc",
                    "elements_per_length": 1, "derived_in": ["S152"]}},
]
m['params'].extend(new_params)

# re-describe sources: keep values and sources (all checked against inputs)
for p in m['params']:
    if p['name'] == 'G_g':
        p['description'] = "gas-gradient coefficient 3.361208 (S048 symbol G_g); enters only the W bound"

fun = {f['name']: f for f in m['functions']}
fun['F_wet']['expr'] = ("sqrt(2)*W*cos_theta*phi*(1 - phi)*sqrt(grad_pore_mask_x**2 + grad_pore_mask_y**2 + "
                        "grad_pore_mask_z**2 + S_g**2*delta_a**2/W**2)")
fun['F_wet']['description'] = ("wetting term of the phi equation; the floor delta_a/W of |grad pore_mask| is weighted by S_g, "
                               "so F_wet = 0 deep in a grain (change C1, S152 S9; S135 S9)")
fun['N_pr']['description'] = "regularized |grad phi|^2 (defined in S087 as N_pr; S107 model)"
fun['Q_s']['description'] = "fitted travelling-wave ratio (defined in S087 S3 as Q_s; used in S152 S16)"

# insert J_g after J_z
idx = [f['name'] for f in m['functions']].index('J_z') + 1
jg = []
for c in 'xyz':
    jg.append({"name": "J_g" + c, "units": "kg/(m**2*s)",
               "expr": "-eps_g*(1 - S_g)*D_v*grad_rho_v_" + c,
               "description": c + " component of the grain-side vapor flux J_g = -eps_g (1 - S_g) D_v grad rho_v (change C2, S152 S11); 0 where S_g = 1"})
m['functions'][idx:idx] = jg

eq = m['equations']
eq['rho_v']['F1'] = ["-(S_g*J_%s + J_g%s)" % (c, c) for c in 'xyz']
eq['rho_v']['description'] = ("water mass per unit volume: d_t m_t + div(S_g J + J_g) = 0; F1 is minus the physical water flux "
                              "S_g J + J_g (S139 S8, S152 S11)")
eq['T_K']['F1'] = ["k_v*grad_T_K_%s - L_sub*(S_g*J_%s + J_g%s)" % (c, c, c) for c in 'xyz']
eq['T_K']['description'] = ("energy per unit volume: d_t e_t + div(-k_v grad T_K + L_sub (S_g J + J_g)) = 0; F1 is minus the physical "
                            "energy flux (S139 S8, S152 S11)")
eq['phi']['description'] = "phase-field equation R_phi of S135 S9 with F_wet of S152 S9 (change C1)"

json.dump(m, open('model.json', 'w'), indent=1)
print('written', len(m['params']), 'params', len(m['functions']), 'functions')
