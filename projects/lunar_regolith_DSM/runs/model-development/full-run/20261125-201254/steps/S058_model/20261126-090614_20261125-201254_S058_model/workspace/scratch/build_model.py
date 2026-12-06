"""Writes model.json (section 7 format) from the S050 consolidation with the S056/S057 decisions."""
import json

P = []  # params


def par(name, units, desc, **kw):
    d = {"name": name, "units": units, "description": desc}
    d.update(kw)
    P.append(d)


# ---- run conditions and solver parameters
par("temp0", "K", "run temperature in degrees C (solver); also the energy reference T_0 (S039, S050)", **{"from": "temp0"})
par("alpha_c", "1", "condensation coefficient, 1e-4 to 1 (run condition)", condition="alpha_c")
par("theta", "1", "Young contact angle through the ice, in radians, 20 to 160 degrees (run condition)", condition="theta")
# ---- parameters.json
pj = [
    ("rho_i", "kg/m^3", 919.0, "ice density"),
    ("k_i", "W/(m*K)", 2.29, "ice thermal conductivity"),
    ("c_i", "J/(kg*K)", 1960.0, "ice specific heat"),
    ("T_m", "K", 0.0, "melting temperature of ice, degrees C (upper end of the temperature range)"),
    ("M_a", "kg/mol", 0.0289644, "molar mass of dry air"),
    ("k_a", "W/(m*K)", 0.02, "thermal conductivity of the pore air"),
    ("c_a", "J/(kg*K)", 1044.0, "specific heat of the pore air at constant pressure (flagged for the user in parameters.json)"),
    ("rho_r", "kg/m^3", 2900, "grain (basalt) density"),
    ("k_r", "W/(m*K)", 1.7, "grain (basalt) thermal conductivity"),
    ("c_r", "J/(kg*K)", 840, "grain (basalt) specific heat"),
    ("L_sub", "J/kg", 2830000.0, "latent heat of sublimation"),
    ("gamma_iv", "J/m^2", 0.109, "ice-vapor surface energy"),
    ("m_w", "kg", 2.9915e-26, "mass of one water molecule"),
    ("k_B", "J/K", 1.380649e-23, "Boltzmann constant"),
    ("N_A", "1/mol", 6.02214076e+23, "Avogadro constant"),
    ("p_gas", "Pa", 101325.0, "pore gas pressure, 1 atm (Earth laboratory)"),
]
for n, u, v, d in pj:
    par(n, u, "parameters.json: " + d, value=v)

# ---- literature
par("T_abs", "K", "kelvin offset: T[K] = T[degC] + T_abs; T0 = 273.15 K (= 0 C) of Massman eq. 1", value=273.15,
    source="S053:massman_1998_f7c2-c011")
murphy = [("T_c1", "K", 180.0), ("p_c1", "Pa", 0.0053975), ("T_c2", "K", 210.0), ("p_c2", "Pa", 0.70202),
          ("T_c3", "K", 240.0), ("p_c3", "Pa", 27.272), ("T_c4", "K", 273.16), ("p_c4", "Pa", 611.657)]
for n, u, v in murphy:
    par(n, u, "Murphy and Koop (2005) Table C1 reference value of the ice vapour pressure (Eq. 7): "
        + ("temperature" if n.startswith("T") else "pressure"), value=v, source="S052:murphy_2005_322a-c014")
par("D_0F", "m^2/s", "diffusion coefficient of water vapor in air, Fourteau et al. (2021) Table D1 (via Calonne 2014); taken at 258 K and 1 atm (assumption A4); Massman (1998) gives 1.8% less at 258 K (known limit)",
    value=2e-05, source="S055:fourteau_2021_70f7-c002")
par("T_D", "K", "temperature of the Fourteau simulations, 258 K, at which D_0F is anchored (A4)", value=258.0,
    source="S055:fourteau_2021_70f7-c003")
par("alpha_D", "1", "temperature exponent 1.81 of the Massman (1998) one-parameter law D proportional to T^1.81",
    value=1.81, source="S053:massman_1998_f7c2-c006")

# ---- derived numbers (derivation steps)
der = [
    ("a_k", "1", 0.5539003, "thin-interface kinetic constant (S041 R4)"),
    ("q_2", "1", 1.9582, "Q(s) fit coefficient of s^2 (S049 S5)"),
    ("q_4", "1", -7.5986, "Q(s) fit coefficient of s^4 (S049 S5)"),
    ("q_6", "1", 24.7965, "Q(s) fit coefficient of s^6 (S049 S5)"),
    ("q_8", "1", -34.8477, "Q(s) fit coefficient of s^8 (S049 S5)"),
    ("G_g", "1", 3.361208, "gas-gradient coefficient of the Gibbs-Thomson temperature offset (S042 R6); used in the bounds of W"),
    ("m_ra", "1", 3.7532, "grain-air interface-resistance coefficient (S043 S13); used in the bounds of xi_g"),
    ("x_leak", "1", 17.486, "leak root b/xi_g at m = 5.457 and a 1% leak (S049 S9); used in the bounds of xi_g"),
    ("C_Y", "1", 0.5848, "Yu-trend contact-angle coefficient (S048 S8); used in the bounds of xi_g"),
    ("c_xi", "1", 0.7129, "mesh-rule factor xi_g >= c_xi h (S048 S2: 7.013 xi_g >= 5 h)"),
    ("A_st", "1", 0.5054, "wall-tilt constant: the 0/1 pore_mask staircase tilts the psi = 1/2 wall by theta_st = A_st (h_vox/ell_s)^b_st (S049 S6, FFT fit for ell_s/h_vox in [2, 12], max deviation 0.014 rad). Value rule: the fit. Mesh rule: h_vox = h = W for a 0/1 mask sampled at the mesh nodes, h_vox = 0 for an area-fraction mask. At the value rule (ell_s = 3.89 h) the tilt is 11.5 deg with a 0/1 mask and 0.36 deg with area fractions (S049 S6/S10). Reaching 2 deg with a 0/1 mask needs ell_s >= h_vox (A_st/eps_s)^(1/b_st) = 51 h, which the ell_s upper bound forbids: known limit; angle tests should use area-fraction masks"),
    ("b_st", "1", 0.6801, "exponent of the wall-tilt fit theta_st = A_st (h_vox/ell_s)^b_st (S049 S6)"),
]
for n, u, v, d in der:
    par(n, u, "derived: " + d, value=v)

# ---- design quantities and tolerances (S048 A5, S049 A5, this step)
des = [
    ("eps_chi", "1", 0.04, "tolerance on (W chi)^2 (S048 A5)"),
    ("R_min", "m", 1e-06, "smallest ice radius of curvature to be represented (design; S049 S10 needs >= 0.83 um at the value rule)"),
    ("U_imax", "1", 0.009, "largest interface supersaturation: gamma_T DeltaT_p/2 = 0.0088 at 193 K for any alpha_c (S049 S1 with ell_k/(ell_k+ell_p) <= 1)"),
    ("eps_q", "1", 0.05, "tolerance on heat and vapor flux across a gas layer (S048 A5)"),
    ("ell_T", "m", 2.5e-05, "thinnest gas layer carrying a heat or vapor flux at the value rule (S049 S10 needs >= 22.2 um)"),
    ("b_min", "m", 5e-06, "thinnest grain, neck or throat (smallest grains, brief section 2)"),
    ("eps_c", "1", 0.1, "tolerance on an ice-grain contact length (S049 A5)"),
    ("ell_c", "m", 7e-06, "smallest ice-grain contact length to be represented (S049 check)"),
    ("chi_c", "1/m", 200000.0, "largest ice-surface curvature at a contact line, 1/(5 um) (S049)"),
    ("eps_kg", "1", 0.05, "tolerance on xi_g kappa_g (S049 A5)"),
    ("kappa_gmax", "1/m", 400000.0, "largest grain-surface curvature, 1/(2.5 um) (S049 A5)"),
    ("eps_M", "1", 0.02, "tolerance on the initial ice-mass deficit of phi_0 = Min(1, f_ice0/w) (this step)"),
    ("ell_i", "m", 5e-06, "smallest ratio of initial ice volume to ice-grain contact area (this step)"),
    ("L_x", "m", 9e-05, "4.10 sample length in x (goal brief 4.10)"),
    ("L_y", "m", 4.8e-05, "4.10 sample length in y (goal brief 4.10)"),
    ("N_u", "1", 800000, "unknown budget 8 processes x 100,000 (goal brief 4.10)"),
    ("N_f", "1", 5, "number of unknown fields"),
]
for n, u, v, d in des:
    par(n, u, "design/tolerance: " + d, value=v)

# ---- resolution lengths
h_budget = "(N_f*(L_x + L_y) + sqrt(N_f**2*(L_x + L_y)**2 + (N_u - 4*N_f)*N_f*L_x*L_y))/(N_u - 4*N_f)"
W_hi = ("Min(Min(sqrt(eps_chi)*R_min, 6*(1/2)*gamma_iv*m_w/(sqrt(2)*rho_i*k_B*(T_m + T_abs)*U_imax)), "
        "Min(eps_q*ell_T/(2*(log(k_i/k_a)/sqrt(2))*(1 - k_a/k_i)), eps_q*ell_T/(2*G_g)))")
par("W", "m", "ice-gas interface width (numerical length). Upper bounds: curvature (W chi)^2 <= eps_chi, coupling lam_c U_imax <= s_cap = 1/2 at T_m (S049 S5), heat-flux jump 2 J_k (1-k_a/k_i) W/ell_T <= eps_q with J_k = ln(k_i/k_a)/sqrt2, Gibbs-Thomson offset 2 G_g W/ell_T <= eps_q (S048 S3-S4). No lower bound (W -> 0 is the sharp limit). Value rule: W = h with h from the 4.10 budget N_f (L_x/h+2)(L_y/h+2) = N_u, 0.16518 um (S048 S12). Mesh rule: one element per W (S048 S2).",
    resolution={"bounds": [0, W_hi], "choice": h_budget, "elements_per_length": 1,
                "derived_in": ["S048:S2", "S048:S3", "S048:S4", "S048:S12", "S049:S5", "S049:S10"]})
xi_lo = "log(2)/2*(pi**2/6 - 1)*cos(theta)**2*W**2*chi_c/((pi/90)*sin(theta))"
xi_hi = ("Min(Min(Min(eps_q*ell_T/(2*m_ra), b_min/x_leak), Min((eps_c*ell_c*sin(theta) - log(2)/sqrt(2)*W)/Max(Abs(cos(theta)), pi/90), "
         "(pi/90)*sin(theta)*ell_c/C_Y)), Min(Min(eps_kg/kappa_gmax, ell_s), 2*eps_M*ell_i))")
par("xi_g", "m", "width of the sharpened grain-wall indicator psi (numerical length). Lower bound: contact-angle error 0.2235 cos^2(theta) W^2 chi_c/(xi_g sin(theta)) <= 2 deg (S048 S7). Upper bounds: grain-air heat resistance 2 m_ra xi_g/ell_T <= eps_q, leak through grains b_min/x_leak, contact foot (xi_g |cos theta| + (ln2/sqrt2) W)/sin(theta) <= eps_c ell_c (S047), Yu trend xi_g <= eps_th sin(theta) ell_c/C_Y, wall curvature xi_g kappa_gmax <= eps_kg, xi_g <= ell_s (sharpening exponent m >= 1, S049), and the initial-mass rule xi_g <= 2 eps_M ell_i: phi_0 = Min(1, f_ice0/w) loses at most (1-delta_w) xi_g/2 of ice per unit ice-grain contact area, so the relative ice-mass deficit is <= xi_g A_c/(2 V_ice); tighten xi_g to 2 eps_M V_ice/A_c if a test needs a smaller deficit (this step). 1/Max(|cos theta|, pi/90) replaces 1/|cos theta| so that the foot bound is finite at 90 deg; it only lowers that bound. Value rule: xi_g = c_xi W = 0.7129 h (S048 S12). Mesh rule: c_xi = 0.7129 elements per xi_g (S048 S2).",
    resolution={"bounds": [xi_lo, xi_hi], "choice": "c_xi*W", "elements_per_length": 0.7129,
                "derived_in": ["S048:S2", "S048:S5", "S048:S6", "S048:S7", "S048:S8", "S048:S12", "S049:S9", "S049:S10", "S058:S6"]})
ls_hi = "sqrt(2*(W/2)/kappa_gmax)"
par("ell_s", "m", "smoothing length of psi_s, which filters pore_mask (numerical length). Lower bound: ell_s >= xi_g (sharpening exponent m = ell_s/xi_g >= 1). Upper bound: the shift ell_s^2 kappa_g/2 of a curved grain wall stays below delta_g, so ell_s <= sqrt(2 delta_g/kappa_gmax) (units: sqrt(m/(1/m)) = m) with delta_g = h/2 = W/2 (S049 S8, A5). Value rule: equality, 0.643 um = 3.89 h (S049 S9); the largest ell_s minimizes the staircase tilt of the 0/1 pore_mask (see A_st). Mesh rule: at least 2 elements per ell_s (range of the S049 S6 fit); not binding, since ell_s = 3.89 h. Grains and pores thinner than b_th = ell_s ln(ell_s/delta_g) = 1.44 um shift by more than delta_g (S049 S8, known limit).",
    resolution={"bounds": ["xi_g", ls_hi], "choice": ls_hi, "elements_per_length": 2,
                "derived_in": ["S049:S6", "S049:S7", "S049:S8", "S049:S9", "S049:S10"]})

# ---- functions
G = "(grad_psi_s_x**2 + grad_psi_s_y**2 + grad_psi_s_z**2)"
F = []


def fn(name, units, expr, desc):
    F.append({"name": name, "units": units, "expr": expr, "description": desc})


fn("T_K", "K", "T + T_abs", "absolute temperature (the field T is in degrees C)")
fn("m_sh", "1", "ell_s/xi_g", "sharpening exponent m (S049 S7)")
fn("psi", "1", "(1/2)*(2*Min(Max(psi_s, 0), 1/2))**m_sh - (1/2)*(2 - 2*Max(Min(psi_s, 1), 1/2))**m_sh + 1/2",
   "sharpened wall indicator S_m(psi_s), clamped to [0, 1] (S049 S7, S050 S1)")
fn("dpsi", "1", "m_sh*(2*Max(Min(psi_s, 1 - psi_s), 0))**(m_sh - 1)",
   "derivative S_m'(psi_s); 0 outside [0, 1]")
fn("w_wt", "1", "1/1000000 + (1 - 1/1000000)*psi", "storage weight and pore fraction w = delta_w + (1 - delta_w) psi, delta_w = 1e-6 (S043, S048 S11)")
fn("f_ice", "1", "w_wt*phi", "ice volume fraction")
fn("f_gas", "1", "w_wt*(1 - phi)", "gas volume fraction")
fn("f_rock", "1", "1 - w_wt", "grain volume fraction")
fn("C_g", "J/(m^3*K)", "p_gas*M_a*c_a/(N_A*k_B*(temp0 + T_abs))", "volumetric heat capacity of the pore air at T_0 (S038)")
fn("C_vol", "J/(m^3*K)", "f_ice*rho_i*c_i + f_gas*C_g + f_rock*rho_r*c_r", "volumetric heat capacity (S043)")
fn("k_vol", "W/(m*K)", "f_ice*k_i + f_gas*k_a + f_rock*k_r", "thermal conductivity, linear in the fractions (S042, S043)")
# Murphy Table C1 through the Eq. (6) form, normalized at row 4
for k in (1, 2, 3):
    fn(f"mx_{k}", "1", f"T_c4/T_c{k} - 1", f"Eq. (6) basis 1/T at Table C1 row {k}, as T_c4/T - 1")
    fn(f"my_{k}", "1", f"log(T_c{k}/T_c4)", f"Eq. (6) basis ln T at row {k}, as ln(T/T_c4)")
    fn(f"mz_{k}", "1", f"T_c{k}/T_c4 - 1", f"Eq. (6) basis T at row {k}, as T/T_c4 - 1")
    fn(f"mr_{k}", "1", f"log(p_c{k}/p_c4)", f"ln(p/p_c4) at row {k}")
fn("det_m", "1", "mx_1*(my_2*mz_3 - my_3*mz_2) - my_1*(mx_2*mz_3 - mx_3*mz_2) + mz_1*(mx_2*my_3 - mx_3*my_2)",
   "determinant of the 3x3 fit system")
fn("cf_1", "1", "(mr_1*(my_2*mz_3 - my_3*mz_2) - my_1*(mr_2*mz_3 - mr_3*mz_2) + mz_1*(mr_2*my_3 - mr_3*my_2))/det_m",
   "fit coefficient of (T_c4/T - 1) (Cramer)")
fn("cf_2", "1", "(mx_1*(mr_2*mz_3 - mr_3*mz_2) - mr_1*(mx_2*mz_3 - mx_3*mz_2) + mz_1*(mx_2*mr_3 - mx_3*mr_2))/det_m",
   "fit coefficient of ln(T/T_c4) (Cramer)")
fn("cf_3", "1", "(mx_1*(my_2*mr_3 - my_3*mr_2) - my_1*(mx_2*mr_3 - mx_3*mr_2) + mr_1*(mx_2*my_3 - mx_3*my_2))/det_m",
   "fit coefficient of (T/T_c4 - 1) (Cramer)")
fn("p_ice", "Pa", "p_c4*exp(cf_1*(T_c4/T_K - 1) + cf_2*log(T_K/T_c4) + cf_3*(T_K/T_c4 - 1))",
   "ice vapour pressure: the Murphy-Koop Eq. (6) form ln p = b0 + b1/T + b2 ln T + b3 T through four Table C1 rows (180, 210, 240, 273.16 K)")
fn("rho_vs", "kg/m^3", "m_w*p_ice/(k_B*T_K)", "saturation vapor density over flat ice (ideal gas)")
fn("D_v", "m^2/s", "D_0F*(T_K/T_D)**alpha_D", "vapor diffusivity in air at 1 atm, anchored at Fourteau's 2e-5 m^2/s at 258 K with Massman's exponent 1.81")
fn("beta_sub", "s/m", "sqrt(2*pi*m_w/(k_B*T_K))/alpha_c", "Hertz-Knudsen coefficient")
fn("d_0", "m", "gamma_iv*m_w/(rho_i*k_B*T_K)", "capillary length gamma_iv a^3/(k_B T), a^3 = m_w/rho_i")
fn("lam_c", "1", "sqrt(2)*W/(6*d_0)", "coupling constant (S041 R1)")
fn("U_sat", "1", "rho_v/rho_vs - 1", "supersaturation U")
fn("tau_41", "s", "W**2/(rho_vs*d_0)*(rho_i*beta_sub + a_k*(rho_i - rho_vs)*W/D_v)", "relaxation time of S041 R2")
fn("s_bar", "1", "Min(Max(lam_c*U_sat, -1/2), 1/2)", "tilt lam_c U clipped to [-s_cap, s_cap], s_cap = 1/2 (S049 S5)")
fn("Q_fit", "1", "1 + q_2*s_bar**2 + q_4*s_bar**4 + q_6*s_bar**6 + q_8*s_bar**8", "Q(s) = I(s)/I_W fit (S049 S5), >= 1 on |s| <= 1/2")
fn("tau_phi", "s", "tau_41/Q_fit", "relaxation time tau_41/Q(s_bar) (S049 S5, S050 S2)")
fn("G_lim", "1/s", "Max(0, (1/1000)*rho_vs/rho_v - 1)*Max(r_phi, 0)", "growth limiter of S039, eps_v = 1e-3")
fn("sigma_v", "1", "Min(1, rho_v/((1/1000)*rho_vs))", "vapor-availability factor of S039, eps_v = 1e-3")
fn("fp_dw", "1", "2*phi*(1 - phi)*(1 - 2*phi)", "double-well derivative f'(phi)")
fn("gp_tilt", "1", "30*phi**2*(1 - phi)**2", "tilt derivative g'(phi)")
fn("eps_grad", "1/m", "1/(10000*W)",
   "gradient regularization. Basis: the anti-trapping flux lost across an interface is <= 4 (pi/2) eps_grad/c = sqrt2 pi W eps_grad = 4.4e-4 of itself (c = sqrt2/W, pi/2 from the integral of 1/(1+x^2)), and the wall integral of |grad psi| loses <= 2 xi_g eps_grad (1 + ln(1/(2 xi_g eps_grad))) = 1.4e-3 of itself, i.e. delta(cos theta) <= 1.4e-3 |cos theta| (this step S7, S8). No lower bound is derived; a smaller value only worsens conditioning (known limit)")
fn("n_phi", "1/m", "sqrt(grad_phi_x**2 + grad_phi_y**2 + grad_phi_z**2 + eps_grad**2)", "regularized |grad phi|")
fn("A_psi", "1/m", f"sqrt(dpsi**2*{G} + eps_grad**2) - eps_grad",
   "regularized |grad psi| = |S_m'(psi_s) grad psi_s| of the wetting term; 0 where grad psi = 0")
for c in "xyz":
    fn(f"J_{c}", "kg/(m^2*s)",
       f"-D_v*(1 - phi)*(grad_rho_v_{c} + rho_v*grad_T_{c}/T_K) + sigma_v*(sqrt(2)/2)*W*(rho_i - rho_v)*r_phi*grad_phi_{c}/n_phi",
       f"water flux per unit gas-weighted area, component {c}: diffusion -D_v (1-phi) grad(rho_v T)/T plus anti-trapping a_at W (rho_i - rho_v) r_phi q_phi, a_at = 1/sqrt2 (S039, S041); the physical flux is psi J")

eqs = {
    "psi_s": {"F0": "psi_s - pore_mask",
              "F1": [f"ell_s**2*grad_psi_s_{c}" for c in "xyz"],
              "description": "Helmholtz filter of pore_mask (S049 S7, S050 S1). Boundary: natural or periodic always. The 0/1 staircase of a voxel mask is smoothed over ell_s and then sharpened to width xi_g; the residual wall tilt is A_st (h_vox/ell_s)^b_st (11.5 deg for a 0/1 mask, 0.36 deg for area fractions): known limit."},
    "r_phi": {"F0": "r_phi - phi_t",
              "description": "r_phi is the ice growth rate d(phi)/dt, an auxiliary field so that the anti-trapping flux in F1 needs no time derivative (S031, S039). Units: s^-1 for both terms."},
    "phi": {"F0": "w_wt*tau_phi*(r_phi + G_lim) + psi*fp_dw - psi*lam_c*gp_tilt*U_sat - sqrt(2)*W*cos(theta)*phi*(1 - phi)*A_psi",
            "F1": [f"psi*W**2*grad_phi_{c}" for c in "xyz"],
            "description": "phase-field equation with wetting (S046, S050 S3); dimensionless. Not a conservation law. Boundary: natural (a closed wall acts as a 90 deg contact) or periodic."},
    "rho_v": {"F0": "-(w_wt*(1 - phi)*rho_v_t + w_wt*(rho_i - rho_v)*phi_t)",
              "F1": [f"psi*J_{c}" for c in "xyz"],
              "description": "water balance -d_t[w(rho_i phi + (1-phi) rho_v)] - div(psi J) = 0 with d_t psi_s = 0 (S050 S4); F1 = psi J is the physical water flux [kg m^-2 s^-1]. Closed: natural. Held vapor: Dirichlet on rho_v."},
    "T": {"F0": "-(C_vol*T_t + w_wt*(rho_i*c_i - C_g)*(T - temp0)*phi_t + L_sub*w_wt*((1 - phi)*rho_v_t - rho_v*phi_t))",
          "F1": [f"-k_vol*grad_T_{c} + L_sub*psi*J_{c}" for c in "xyz"],
          "description": "energy balance -d_t[C (T - T_0) + L_sub w (1-phi) rho_v] - div(F_E) = 0 with d_t psi_s = 0 (S050 S5); F1 = F_E = -k grad T + L_sub psi J is the physical energy flux [W m^-2]. Closed: natural (no heat, no water). Held temperature: Dirichlet on T. At a held-vapor boundary where T is not held, the natural condition is F_E . nu = -k dT/dnu + L_sub psi J . nu = 0: zero total energy flux, so the latent heat carried out by escaping vapor is supplied by conduction into the boundary; to make such a boundary isothermal instead, hold T there as well (recommended for the open-sublimation test)."},
}

S_expr = "((1/2)*(2*Min(Max(psi_s, 0), 1/2))**(ell_s/xi_g) - (1/2)*(2 - 2*Max(Min(psi_s, 1), 1/2))**(ell_s/xi_g) + 1/2)"
w_expr = f"(1/1000000 + (1 - 1/1000000)*{S_expr})"
y_expr = "Min(Max((ice_fraction + gas_fraction - 1/1000000)/(1 - 1/1000000), 0), 1)"

model = {
    "name": "regolith_ice_pf",
    "description": "Pore-scale phase-field model of water ice in a granular regolith (S031 choice; S043 + S046 wetting, S041/S042 coefficients, S049 bounds, consolidated in S050; model step S058). Fields: psi_s (smoothed pore indicator), r_phi (ice growth rate), phi (ice phase field within the pore), rho_v (vapor density per gas volume), T (temperature, degrees C). Water and energy equations are per unit volume with F1 the physical flux. Initial state: phi_0 = Min(1, f_ice0/w), w = ice_fraction + gas_fraction; ice-mass deficit <= (1 - delta_w) xi_g/2 per unit ice-grain contact area (see xi_g). Vapor equation degenerates where phi = 1 exactly (gas fraction 0).",
    "fields": [
        {"name": "psi_s", "units": "1", "test_range": ["11/20", "19/20"], "grain_value": 0,
         "description": "smoothed pore indicator (1 pore, 0 grain); not physical; inside grains 0"},
        {"name": "r_phi", "units": "1/s", "test_range": ["1/10000000", "1/100000"], "grain_value": 0,
         "description": "ice growth rate d(phi)/dt; 0 inside grains (frozen there by the rate factor psi/w); from the contract it starts at 0, and R_phi sets it at the first step"},
        {"name": "phi", "units": "1", "test_range": ["1/5", "4/5"], "bounds": [0, 1], "grain_value": 0,
         "description": "ice phase field: 1 ice, 0 gas, within the pore; 0 inside grains (no meaning there)"},
        {"name": "rho_v", "units": "kg/m^3", "test_range": ["0.998*RVS0", "1.002*RVS0"], "bounds": [0, "rho_i"],
         "grain_value": "rho_v",
         "description": "water vapor density per unit gas volume; inside grains it keeps its initial value (no meaning there)"},
        {"name": "T", "units": "K", "test_range": ["temp0 - 1/100", "temp0 + 1/100"], "bounds": ["-T_abs", "T_m + 1"],
         "grain_value": "T",
         "description": "temperature in degrees C, one continuous field through ice, gas and grain; upper bound T_m plus the brief's 1 K in-sample difference"},
    ],
    "aux": [{"name": "pore_mask", "units": "1", "default": 1,
             "description": "grain geometry: 1 = pore space, 0 = grain, at the mesh nodes; filtered by the psi_s equation"}],
    "params": P,
    "functions": F,
    "equations": eqs,
    "to_contract": {
        "ice_fraction": f"{w_expr}*phi",
        "gas_fraction": f"{w_expr}*(1 - phi)",
        "T": "T",
        "rho_v": "rho_v",
    },
    "from_contract": {
        "psi_s": f"(1/2)*(2*Min({y_expr}, 1/2))**(xi_g/ell_s) - (1/2)*(2 - 2*Max({y_expr}, 1/2))**(xi_g/ell_s) + 1/2",
        "r_phi": "0",
        "phi": "Min(1, ice_fraction/Max(ice_fraction + gas_fraction, 1/1000000))",
        "rho_v": "rho_v",
        "T": "T",
    },
}

# rho_vs at temp0 written in params only, for the rho_v test range
TK0 = "(temp0 + T_abs)"
import re
sub = {}
for f in F:
    sub[f["name"]] = f["expr"]
order = ["mx_1", "my_1", "mz_1", "mr_1", "mx_2", "my_2", "mz_2", "mr_2", "mx_3", "my_3", "mz_3", "mr_3", "det_m", "cf_1", "cf_2", "cf_3"]


def expand(expr, names):
    for _ in range(10):
        for n in names:
            expr = re.sub(rf"\b{n}\b", "(" + sub[n] + ")", expr)
    return expr


p_ice0 = expand(f"p_c4*exp(cf_1*(T_c4/{TK0} - 1) + cf_2*log({TK0}/T_c4) + cf_3*({TK0}/T_c4 - 1))", order[::-1])
rvs0 = f"(m_w*{p_ice0}/(k_B*{TK0}))"
for fd in model["fields"]:
    if fd["name"] == "rho_v":
        fd["test_range"] = [f"998/1000*{rvs0}", f"1002/1000*{rvs0}"]

with open("model.json", "w") as fh:
    json.dump(model, fh, indent=1)
mx = 0
for f in F:
    mx = max(mx, len(f["expr"]))
print("written model.json; longest function", mx, "chars; rho_v test range chars", len(rvs0))
