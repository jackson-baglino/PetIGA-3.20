"""Build model.json = S142 model + exactly the S152 changes (C1, C2, eps_g)."""
import json, copy

src = json.load(open('inputs/S142_model.json'))
m = copy.deepcopy(src)

# ---------- description ----------
old = src['description']
head_old = "Phase-field model of water ice in the pores of a granular regolith: S123 (S107 equations, S087 values) with exactly the S135 and S139 changes."
assert old.startswith(head_old)
rest = old[len(head_old):]

head_new = ("Phase-field model of water ice in the pores of a granular regolith: S142 (S123 with exactly the S135 and S139 changes) "
            "plus exactly the S152 changes. S152 C1 (S152 S9): the floor of |grad pore_mask| in F_wet is weighted by S_g "
            "(delta_a**2/W**2 becomes S_g**2*delta_a**2/W**2), so F_wet = 0 deep in a grain and deep-grain phi is frozen (S152 S10); "
            "S_g depends on the input only, so no kink in the unknowns is added. S152 C2 (S152 S11): a grain-side vapor conductance "
            "J_g = -eps_g (1 - S_g) D_v grad rho_v is added to the water flux, and L_sub J_g to the energy flux, so rho_v stays "
            "determined inside grains (the grain block of the rho_v equation is elliptic with rate eps_g D_v/h^2, about 9e5 1/s at 193 K, "
            "instead of the pivot s_h w a_s >= 1e-11 s_h). S152 replaced no Min, Max or Abs term of S142 by a smooth form: its inventory "
            "(S152 S1 to S3) found the kinks inactive or harmless, and its changes are C1 and C2 only. With pore_mask = 1, S_g = 1, the "
            "C1 floor is delta_a**2/W**2 and J_g = 0, so every no-grain F0 and F1 is the S142 one, hence the S107 one (S152 S20).")
rest = rest.replace(
    " The only resolution length is W (mesh h = h_m = W, one element per W, 600 x 320 elements on 90 x 48 um).",
    " The only resolution length is W (mesh h = h_m = W, one element per W, 600 x 320 elements on 90 x 48 um). eps_g is a "
    "resolution coefficient (S152 S17 to S19): eps_g >= eps_lo = 1.02e-3 (supremum over h = W -> 0 and the brief's ranges; 5.5e-4 "
    "at h_m, worst case alpha_c = 1, 193 K, theta = 20 or 160 degrees), eps_g <= eps_q l_g/L_s = 2.78e-3; value rule: geometric "
    "mean of the two bounds, 1.68e-3, rounded to 1.7e-3, one value for every mesh with h = W and every condition; mesh rule: none "
    "beyond W = h (eps_g is a dimensionless coefficient, not a length).")
assert "eps_g is a resolution coefficient" in rest
rest = rest.replace(
    "(water flux S_g J and energy flux -k_v grad T_K + L_sub S_g J in conservation form)",
    "(water flux S_g J + J_g and energy flux -k_v grad T_K + L_sub (S_g J + J_g) in conservation form; C2 enters only the fluxes, "
    "with the same latent factor in both, and C1 only the phi equation, S152 S12)")
assert "S_g J + J_g" in rest
tail = (" New known limits from S152, each with its derived size: "
        "(L10, S152 S18, S19, answer to S152.Q1) known departure from brief section 3.4 (vapor does not pass through grains): "
        "C2 lets vapor pass through grains with conductance eps_g D_v; through a grain in series in a 90 um sample the leak is "
        "eps_g L_s/l_g = 3.1% of the pore flux scale for a 5 um grain and 0.31% for 50 um grains; the latent heat it carries, "
        "L_sub J_g, is conserved exactly. "
        "(L11, S152 S9) C1 changes F_wet by at most (sqrt(2)/4)|cos theta| delta_a (1 - S_g) <= 3.5e-6, relative about 1e-5 of the "
        "wall term in the band, and not at all in the pore. "
        "(L12, S152 S15 to S17, S19, A4, A5) grain-side vapor depression in the outer wall band (S_g <= 1/2, thickness p h/2 = h_m): "
        "Delta rho_v = q h_m^2/(2 eps_g D_v (1 - S_g)) with demand q <= 2 rho_i delta_w c_phi Q_max/tau_S041, c_phi = sqrt(3)/9 + "
        "s_cap c_g/16 + |cos theta| W/(4 h_m sqrt(delta_w)) (up to 236 at 20 and 160 degrees), Q_max = 1.266; at h_m with eps_g = 1.7e-3 "
        "it is at most 2.6e-3 rho_vs, below U_imax rho_vs = 8e-3 rho_vs; the rate bound uses only the local terms of R_phi (S152 A4), "
        "and a curved wall changes the band thickness by at most 7.5e-10 m (relative 5e-3). "
        "(L13, S152 neglected, answer to S152.Q3) the kink of a_s at phi = 1 (Max(1 - phi_e/w_wt, 0)) is kept unchanged; it is a kink in "
        "phi only and is active wherever ice is present; outside [0,1] the chain-rule dm_dt differs from d m_t/dt by relative at most "
        "rho_v/rho_i <= 5e-6, during Newton overshoot only. If Newton stalls near phi = 1, this kink is the next candidate for a smooth form. "
        "(L14, S152 neglected) Max(phi_t, 0) in G_lim sits at its kink at rest but multiplies a factor that is exactly 0 while "
        "rho_v > eps_v rho_vs, so the product is identically 0 nearby. "
        "(L15, S152 neglected) the inner wall band (S_g > 1/2) is not covered by the eps_g lower bound; there the regular flux "
        "S_g a_s D_v is at least half its pore value under gas, and under ice phi -> 1 is a fixed point.")
m['description'] = head_new + rest + tail

# ---------- params ----------
new_params = [
    {"name": "eps_lo", "units": "1",
     "description": "lower bound of eps_g: supremum over h = W -> 0 and the brief's ranges of 2*rho_i*delta_w*c_phi*Q_max*h_m**2/(D_v*U_imax*rho_vs*tau_S041), 1.02e-3 (1.018e-3 computed; 5.5e-4 at h_m) (S152 S17)",
     "value": 1.02e-3, "source": "S152"},
    {"name": "l_g", "units": "m",
     "description": "smallest grain size, 5 um (brief section 2); enters the eps_g upper bound (S152 S18)",
     "value": 5e-06, "source": "S152"},
    {"name": "L_s", "units": "m",
     "description": "largest sample length along a flux, 90 um (brief 4.10); enters the eps_g upper bound (S152 S18)",
     "value": 9e-05, "source": "S152"},
    {"name": "eps_g", "units": "1",
     "description": ("grain vapor conductance relative to D_v (S152 C2), a numerical resolution coefficient. Bounds: eps_lo <= eps_g "
                     "(grain-side vapor depression below U_imax rho_vs, S152 S17) and eps_g <= eps_q*l_g/L_s = 2.78e-3 (series leak through "
                     "a 5 um grain in a 90 um sample at most eps_q, S152 S18). Value rule: geometric mean sqrt(eps_lo*eps_q*l_g/L_s) = 1.68e-3, "
                     "rounded to two digits, 17/10000, one value for every mesh with h = W and every condition (S152 S19). Mesh rule: none "
                     "beyond W = h_m with one element per W; eps_g is dimensionless, not a length, so its elements_per_length (1) sets no "
                     "mesh spacing (S152 S19)."),
     "resolution": {"bounds": ["eps_lo", "eps_q*l_g/L_s"], "choice": "17/10000",
                    "elements_per_length": 1, "derived_in": ["S152"]}},
]
m['params'].extend(new_params)

# ---------- functions ----------
fn = {f['name']: f for f in m['functions']}
fw = fn['F_wet']
old_fw = fw['expr']
assert "delta_a**2/W**2)" in old_fw
fw['expr'] = old_fw.replace("delta_a**2/W**2)", "S_g**2*delta_a**2/W**2)")
fw['description'] = ("wetting term of the phi equation; the floor delta_a/W of |grad pore_mask| is weighted by S_g, so F_wet = 0 "
                     "deep in a grain (S152 C1, S9); otherwise as in S135 S9 and S139")

idx = [f['name'] for f in m['functions']].index('J_z') + 1
jg = []
for c in 'xyz':
    jg.append({"name": f"J_g{c}", "units": "kg/(m**2*s)",
               "expr": f"-eps_g*(1 - S_g)*D_v*grad_rho_v_{c}",
               "description": f"{c} component of the grain vapor-conductance flux J_g = -eps_g (1 - S_g) D_v grad rho_v (S152 C2, S11); 0 where S_g = 1"})
m['functions'][idx:idx] = jg

# ---------- equations ----------
eq = m['equations']
eq['rho_v']['F1'] = [f"-(S_g*J_{c} + J_g{c})" for c in 'xyz']
eq['rho_v']['description'] = ("water mass per unit volume: d_t m_t + div(S_g J + J_g) = 0; F1 is minus the physical water flux "
                              "S_g J + J_g (S139 S8, S14; S152 S11)")
eq['T_K']['F1'] = [f"k_v*grad_T_K_{c} - L_sub*(S_g*J_{c} + J_g{c})" for c in 'xyz']
eq['T_K']['description'] = ("energy per unit volume: d_t e_t + div(-k_v grad T_K + L_sub (S_g J + J_g)) = 0; F1 is minus the "
                            "physical energy flux (S139 S8, S14; S152 S11)")
eq['phi']['description'] = ("phase-field equation R_phi of S135 S9 (unchanged in S139), with the S152 C1 F_wet; no S120 extension term")

json.dump(m, open('model.json', 'w'), indent=1)
print('model.json written;', len(m['params']), 'params,', len(m['functions']), 'functions')
