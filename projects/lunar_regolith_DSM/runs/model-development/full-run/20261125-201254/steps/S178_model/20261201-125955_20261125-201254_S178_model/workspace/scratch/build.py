"""Build model.json from S164 plus exactly the S174 and S177 changes (S178)."""
import json, copy

old = json.load(open("inputs/S164_model.json"))

# ---------------- params ----------------
drop_params = {"eps_lo", "l_g", "L_s", "eps_gc", "eps_g"}
params = []
for p in old["params"]:
    if p["name"] in drop_params:
        continue
    p = copy.deepcopy(p)
    if p["name"] == "G_g":
        # S048 is not among the inputs; S091 (an input, cited by S107) holds 3.36120802
        p["value"] = 3.36120802
        p["source"] = "S091"
        p["description"] = "gas-gradient coefficient 3.36120802 (S091, as in the S107 model); enters only the W bound"
    if p["name"] == "W":
        p["resolution"]["derived_in"] = ["S085", "S087"]
        p["description"] = ("ice-gas interface width, the only resolution length (S139 S13). Upper bounds: curvature, heat jump, "
                            "Gibbs-Thomson gas gradient, coupling at T_hi (S087 S13); lower bound: mesh rule W >= h. Bounds, value "
                            "rule (W = h_m) and mesh rule (one element per W) unchanged from S107/S164.")
    if p["name"] == "s_cap":
        p["description"] = ("tilt bound and range of the Q fit (S087 S13 W bounds); the smooth tilt s_bar saturates at +-s_cap "
                            "(S177.Q3)")
    if p["name"] == "eps_q":
        p["description"] = "allowed relative flux error (S087 S13 W bounds); also the allowed relative grain leak in the epsilon_c bound (S177 S11)"
    params.append(p)

params.append({
    "name": "epsilon_d",
    "units": "1",
    "description": ("grain-side isotropic phi stiffness relative to the wall-normal extension stiffness (S174 S5, S15). "
                    "Dimensionless numerical coefficient, not a length; sets no mesh spacing. Derived bounds (S174 S15): "
                    "100 delta_w = 1e-4 <= epsilon_d (deep-grain relaxation within 0.01 tau_phi) and epsilon_d <= "
                    "0.1 deg * sin(20 deg) = 5.97e-4 (estimated contact-angle shift at most 0.1 deg); value 2.5e-4, "
                    "near the geometric mean 2.44e-4; angle shift <= 0.042 deg at 20 deg."),
    "value": 0.00025,
    "source": "S174",
})
params.append({
    "name": "epsilon_c",
    "units": "1",
    "description": (
        "NUMERICAL DEVICE (S177 S4): weight of the numerical grain gas, used for both the grain vapor storage "
        "epsilon_c (1 - S_g) rho_v and the grain vapor flux -epsilon_c (1 - S_g) D_v grad(rho_v T_K)/T_K, the pore-gas "
        "flux form of S107. Replaces eps_g. Not a length; sets no mesh spacing. "
        "Derived bound as a function of the grain-to-sample length ratio ell = l_g/L_s (capped at 1), with l_g the "
        "grain thickness along the flux and L_s the sample length along the flux (S177 S10, S11, worst case one grain in "
        "series, leak at most eps_q of the flux of the sample with the grain replaced by gas): "
        "delta_a (1 + delta_a)/2 = 5.0e-6 <= epsilon_c <= eps_hi(ell) = eps_q ell/(1 - eps_q (1 - ell)) "
        "= eps_q l_g/(L_s - eps_q (L_s - l_g)). Lower bound: conditioning rule, the grain rows are no weaker than the "
        "floor of a_s in the no-grain model (S177 S12). Design value L_s = 90 um (brief 4.10) with the thinnest grain "
        "l_g = 5 um (ell = 5/90): eps_hi = 2.92e-3; eps_hi = 5.81e-3, 1.44e-2, 2.84e-2, 5.00e-2 for l_g = 10, 25, 50, "
        "100 um (S177 S11). Rule for the value (S177 S13): the geometric mean of the two bounds at ell = 5/90, "
        "sqrt(5.0e-6 * 2.92e-3) = 1.21e-4, rounded down to a power of ten: 1e-4. Margin: factor 29.2 below eps_hi(5/90) "
        "and factor 20.0 above the lower bound. Resulting leak (departure from brief 3.4): 1.8e-3 of the gas-sample flux "
        "for a 5 um grain in 90 um, 1.8e-4 for 50 um, independent of temperature; its latent heat is conserved exactly. "
        "epsilon_c = 1e-4 stays below eps_hi for samples up to about 2.6 mm long with 5 um grains (S177.Q2)."),
    "value": 0.0001,
    "source": "S177",
})

# ---------------- functions ----------------
F = []
def fn(name, units, expr, desc):
    F.append({"name": name, "units": units, "expr": expr, "description": desc})

oldf = {f["name"]: f for f in old["functions"]}
def keep(name, desc=None):
    f = copy.deepcopy(oldf[name])
    if desc:
        f["description"] = desc
    F.append(f)

for n in ["T_0", "P_vs", "rho_vs", "D_v", "beta_sub", "d_0", "C_g", "eps_rho", "a_e", "cos_theta", "S_g"]:
    keep(n)
keep("w_wt", "phi relaxation weight delta_w + (1 - delta_w) S_g; used only in the phi equation (S177.Q4)")
fn("v_c", "1", "phi - 1 - delta_a/4", "offset of the C1 bend of g_c (S177 S3)")
fn("g_c", "1", "1 - phi + Min(Max(v_c, 0), delta_a/2)**2/delta_a + Max(v_c - delta_a/2, 0)",
   "C1 gas-share profile: 1 - phi for phi <= 1 + delta_a/4, quadratic bend, constant -delta_a/2 for phi >= 1 + 3 delta_a/4; no clamp at phi = 0 (S177 S3)")
fn("dg_c", "1", "-1 + Min(Max(v_c, 0), delta_a/2)/(delta_a/2)",
   "d g_c/d phi, continuous (S177 symbol dg_c); -1 for phi <= 1 + delta_a/4")
fn("a_s", "1", "delta_a + (1 - delta_a)*g_c",
   "gas share of the pore volume with the delta_a floor; equals the S164/S107 a_s on [0, 1 + delta_a/4]; floor delta_a (1 + delta_a)/2 (S177 S3)")
fn("A_v", "1", "S_g*a_s + epsilon_c*(1 - S_g)",
   "vapor storage weight: pore gas plus numerical grain gas, >= min(delta_a (1 + delta_a)/2, epsilon_c) > 0 (S177 S4, S7)")
keep("F_wet")
keep("N_pr")
fn("N_g", "1/m**2", "grad_pore_mask_x**2 + grad_pore_mask_y**2 + grad_pore_mask_z**2 + delta_a**2/W**2",
   "regularized |grad pore_mask|^2, denominator of the wall-normal projector P (S174 S4)")
fn("gp_dot", "1/m**2", "grad_pore_mask_x*grad_phi_x + grad_pore_mask_y*grad_phi_y + grad_pore_mask_z*grad_phi_z",
   "grad pore_mask . grad phi (S174 S4)")
for c in "xyz":
    fn(f"Kphi_{c}", "m",
       f"W**2*(S_g*grad_phi_{c} + (1 - S_g)*(grad_pore_mask_{c}*gp_dot/N_g + epsilon_d*(grad_phi_{c} - grad_pore_mask_{c}*gp_dot/N_g)))",
       f"{c} component of K grad phi, K = W^2 S_g I + W^2 (1 - S_g)[P + epsilon_d (I - P)], P = g g^T/N_g, g = grad pore_mask (S174 S5, S6); equals W^2 grad_phi_{c} where S_g = 1")
for c in "xyz":
    keep(f"grT_{c}")
keep("G_n")
for c in "xyz":
    keep(f"J_{c}", f"{c} component of the S107/S164 water flux per gas-weighted area, with the S177 a_s; physical pore flux S_g J")
for c in "xyz":
    fn(f"J_c{c}", "kg/(m**2*s)", f"-epsilon_c*(1 - S_g)*D_v*grT_{c}/T_K",
       f"{c} component of the numerical grain-gas vapor flux J_c = -epsilon_c (1 - S_g) D_v grad(rho_v T_K)/T_K, the pore-gas form of S107 (S177 S4); 0 where S_g = 1")
fn("k_v", "W/(m*K)", "k_i*S_g*phi + k_a*S_g*(1 - phi) + k_r*(1 - S_g)",
   "thermal conductivity with volume fractions S_g phi, S_g (1 - phi), 1 - S_g (S177 S5); equals S164 at S_g = 1")
fn("C_v", "J/(m**3*K)", "c_i*rho_i*S_g*phi + C_g*S_g*(1 - phi) + c_r*rho_r*(1 - S_g)",
   "volumetric heat capacity (S177 S5); grain-side phi stores no sensible heat where S_g = 0")
for n in ["lam_c", "tau_S041", "U_s", "rho_fl", "G_lim"]:
    keep(n)
fn("x_s", "1", "lam_c*U_s", "unbounded tilt lambda_c U_s (S087)")
fn("delta_s", "1", "s_cap/100",
   "half-width of the C1 corners of s_bar, s_cap/100 = 5e-3 (this step, S178 S7). Largest change of s_bar: delta_s/4 = s_cap/400, i.e. 1/400 = 0.25% of s_cap, only for |x_s| within delta_s of s_cap")
fn("s_bar", "1",
   "x_s - (Max(x_s - s_cap + delta_s, 0)**2 - Max(x_s - s_cap - delta_s, 0)**2)/(4*delta_s)"
   " + (Max(-x_s - s_cap + delta_s, 0)**2 - Max(-x_s - s_cap - delta_s, 0)**2)/(4*delta_s)",
   "C1 smooth tilt bound (S177.Q3): equals x_s for |x_s| <= s_cap - delta_s and +-s_cap for |x_s| >= s_cap + delta_s; "
   "nondecreasing, |s_bar| <= s_cap; largest change from the S164 clip delta_s/4 at |x_s| = s_cap")
keep("Q_s")
keep("tau_phi")
keep("f_dw")
keep("g_tl")
fn("dm_dt", "kg/(m**3*s)",
   "(rho_i + (1 - delta_a)*dg_c*rho_v)*S_g*phi_t + A_v*rho_v_t",
   "exact time derivative of the stored water m_t = rho_i S_g phi + rho_v A_v (S177 S5); grain-side phi (S_g = 0) stores no water")
fn("de_dt", "W/m**3",
   "C_v*T_K_t + (T_K - T_0)*(c_i*rho_i - C_g)*S_g*phi_t + L_sub*(A_v*rho_v_t + (1 - delta_a)*dg_c*rho_v*S_g*phi_t)",
   "exact time derivative of the stored energy e_t = C_v (T_K - T_0) + L_sub rho_v A_v (S177 S5); grain-side phi stores no latent or sensible heat")

# ---------------- equations ----------------
eqs = {
    "phi": {
        "F0": "w_wt*tau_phi*(phi_t + G_lim) + S_g*f_dw - S_g*lam_c*g_tl*U_s - F_wet",
        "F1": ["Kphi_x", "Kphi_y", "Kphi_z"],
        "description": "phase-field equation of S174 S6: R_phi = w tau_phi (phi_t + G_lim) + S_g f' - S_g lam_c g' U_s - F_wet - div(K grad phi); with pore_mask = 1 it is the S164/S107 equation term by term",
    },
    "rho_v": {
        "F0": "dm_dt",
        "F1": ["-(S_g*J_x + J_cx)", "-(S_g*J_y + J_cy)", "-(S_g*J_z + J_cz)"],
        "description": "water mass per unit volume (S177 S6): d_t m_t + div(S_g J + J_c) = 0; F1 is minus the physical water flux",
    },
    "T_K": {
        "F0": "de_dt",
        "F1": ["k_v*grad_T_K_x - L_sub*(S_g*J_x + J_cx)",
               "k_v*grad_T_K_y - L_sub*(S_g*J_y + J_cy)",
               "k_v*grad_T_K_z - L_sub*(S_g*J_z + J_cz)"],
        "description": "energy per unit volume (S177 S6): d_t e_t + div(-k_v grad T_K + L_sub (S_g J + J_c)) = 0; F1 is minus the physical energy flux",
    },
}

SG = "Min(Max(pore_mask, 0), 1)"
PH = "Min(Max(phi, 0), 1)"
to_c = {
    "ice_fraction": f"{SG}*{PH}",
    "gas_fraction": f"{SG}*(1 - {PH})",
    "T": "T_K - T_off",
    "rho_v": "rho_v",
}
from_c = {
    "phi": f"Min(Max(ice_fraction/Max({SG}, delta_w), 0), 1)",
    "rho_v": "rho_v",
    "T_K": "T + T_off",
}

INIT = ("ONE-TIME INITIALIZATION (S174 S13), run once after from_contract and before the first time step; the model "
        "format cannot express it (S174.Q2): (1) every phi control whose pore_mask control value is 1 (pore control) "
        "keeps its from_contract value; (2) the phi values of the controls whose pore_mask control value is 0 (grain "
        "controls) solve the linear Galerkin system int grad N_j . K_g grad phi_0 dV = 0 for every grain control j, "
        "with K_g = W^2 (1 - S_g)[P + epsilon_d (I - P)], P = g g^T/(|g|^2 + delta_a^2/W^2), g = grad pore_mask (the "
        "grain part of the phi flux, functions Kphi minus the S_g term); (3) the result is clipped to [0, 1]. "
        "It extends the pore-side phi into the grain along the wall normal, so ice touching a grain has phi = 1 in "
        "the band and no gas layer forms. Where S_g = 0 it changes no stored water or energy (grain-side phi stores "
        "neither). In the wall band (0 < S_g < 1) under pore ice it raises phi from S_g (pore controls 1, grain "
        "controls 0, partition of unity) to 1, so the stored and counted ice S_g phi rise once, before the first step, "
        "from S_g^2 to S_g, by S_g (1 - S_g) <= 1/4 per unit volume: this fills the gas layer of brief 12.2 that the "
        "local map leaves in the band (S178 S9).")

fields = copy.deepcopy(old["fields"])
for f in fields:
    if f["name"] == "phi":
        f["description"] = ("ice phase field: 1 in ice, 0 in gas, in [0,1] everywhere. In and near grains it is extended "
                            "by the grain-side flux of S174 (no meaning as a volume fraction where S_g = 0; it stores no "
                            "water and no heat there). from_contract: phi = Min(Max(ice_fraction/Max(S_g, delta_w), 0), 1), "
                            "finite everywhere (0 at grain nodes with ice_fraction = 0), so no grain_value is needed. "
                            "from_contract note: " + INIT)
    if f["name"] == "rho_v":
        f["description"] = ("vapor density per unit gas volume (S078); inside grains the vapor density of the numerical "
                            "grain gas of weight epsilon_c (S177 S4), determined everywhere (S177 S7)")

DESC = (
    "Phase-field model of water ice in the pores of a granular regolith: the S164 model plus exactly the S174 and S177 "
    "changes (S178). Away from grains (pore_mask = 1) every F0 and F1 is the S107/S164 one term by term for "
    "phi in [0, 1 + delta_a/4] and |lam_c U_s| <= s_cap - delta_s. "
    "(1) Grain-side phi (S174 S5, S6): the phi flux is K grad phi with K = W^2 S_g I + W^2 (1 - S_g)[P + epsilon_d "
    "(I - P)], P the regularized wall-normal projector of grad pore_mask, epsilon_d = 2.5e-4; stored ice is S_g phi "
    "(S177 S2), so grain-side phi stores no water and no latent or sensible heat. "
    + INIT + " "
    "(2) Vapor in grains (S177 S4): eps_g is removed; the grain is a numerical gas of weight epsilon_c = 1e-4 for "
    "both storage (A_v = S_g a_s + epsilon_c (1 - S_g)) and flux (J_c = -epsilon_c (1 - S_g) D_v grad(rho_v T_K)/T_K, "
    "the S107 pore-gas form); bound, margin and value rule in the epsilon_c declaration. "
    "a_s uses the C1 profile g_c of S177 S3 (no kink on physical states). "
    "(3) s_bar is the C1 smooth bound of S177.Q3 with delta_s = s_cap/100 = 5e-3; it changes s_bar by at most "
    "delta_s/4 = s_cap/400 (0.25% of s_cap), only for |lam_c U_s| within delta_s of s_cap; in the W design range "
    "|lam_c U_s| <= lam_c(T_off) U_imax = 0.30 < s_cap - delta_s it changes nothing (S178 S7). "
    "(4) Contract (S177.Q4): ice_fraction = S_g Min(Max(phi,0),1), gas_fraction = S_g - ice_fraction; back map "
    "phi = Min(Max(ice_fraction/Max(S_g, delta_w),0),1); the round trip is exact where S_g >= delta_w. "
    "Conservation: d_t m_t + div(S_g J + J_c) = 0 with m_t = rho_i S_g phi + rho_v A_v, and d_t e_t + div(-k_v grad "
    "T_K + L_sub (S_g J + J_c)) = 0 with e_t = C_v (T_K - T_0) + L_sub rho_v A_v; F0 are the exact chain-rule "
    "derivatives for every phi (dg_c is the derivative of g_c), so the continuous equations conserve total water "
    "and energy exactly in a closed sample. Known limits: (K1) vapor leaks through grains at 1.8e-3 of the gas-sample "
    "flux for a 5 um grain in a 90 um sample (S177 S13), a departure from brief 3.4; (K2) water and energy counted "
    "through the outputs differ from the stored totals by rho_v [delta_a S_g phi + epsilon_c (1 - S_g)] (times L_sub "
    "for energy) (S177 S14); (K3) backward Euler conserves m_t up to (1 - delta_a) S_g dphi drho_v per step (S177 S15); "
    "(K4) the contact angle is shifted by an estimated <= 0.042 deg by epsilon_d (S174 S15); the S164 wall-band "
    "angle limit (about 3 deg at 20 and 160 deg) is unchanged; (K5) the maximum principle 0 <= phi <= 1 holds for "
    "the continuous equation (S174 S10); B-spline controls may overshoot without the initialization (S174 S14). "
    "pore_mask is assumed evaluated with the field B-spline basis (p = 2) from control values in {0,1}. "
    "Resolution: W = h_m with one element per W (600 x 320 elements on 90 x 48 um); epsilon_c and epsilon_d are "
    "dimensionless coefficients, not lengths.")

model = {
    "name": old["name"],
    "description": DESC,
    "fields": fields,
    "aux": old["aux"],
    "params": params,
    "functions": F,
    "equations": eqs,
    "to_contract": to_c,
    "from_contract": from_c,
}
json.dump(model, open("model.json", "w"), indent=1)
print("written model.json:", len(params), "params,", len(F), "functions")
