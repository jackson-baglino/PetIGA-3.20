"""Builds model.json from the S050 equation set (with S038/S039/S041/S049 coefficients).
Run: python scratch/build_model.py  (writes ./model.json)"""
import json
import re
import sympy as sp

P = []  # params


def par(name, units, desc, **kw):
    d = {"name": name, "units": units, "description": desc}
    d.update(kw)
    P.append(d)


# ---- run conditions ------------------------------------------------------------
par("temp0", "K", "run temperature in degrees C, supplied by the solver; also the energy reference T_0 (ice at temp0 has zero energy, S038 A4/S039 A3)", **{"from": "temp0"})
par("alpha_c", "1", "condensation coefficient, run condition, 1e-4 to 1 (parameters.json conditions)", condition="alpha_c")
par("theta", "1", "Young contact angle of ice on the grain, measured through the ice, in radians; run condition, 20 to 160 degrees (parameters.json conditions)", condition="theta")

# ---- parameters.json -----------------------------------------------------------
pj = [
    ("rho_i", "kg/m^3", 919.0, "density of ice (parameters.json ice.rho_i)"),
    ("k_i", "W/(m*K)", 2.29, "thermal conductivity of ice (parameters.json ice.k_i)"),
    ("c_i", "J/(kg*K)", 1960.0, "specific heat of ice (parameters.json ice.c_i)"),
    ("T_m", "K", 0.0, "melting temperature of ice in degrees C (parameters.json ice.T_m); upper bound of T"),
    ("M_a", "kg/mol", 0.0289644, "molar mass of dry air (parameters.json pore_gas_air.M_a)"),
    ("k_a", "W/(m*K)", 0.02, "thermal conductivity of the pore air (parameters.json pore_gas_air.k_a)"),
    ("c_a", "J/(kg*K)", 1044.0, "specific heat of air at constant pressure (parameters.json pore_gas_air.c_a; flagged there for the user)"),
    ("rho_r", "kg/m^3", 2900.0, "density of the grains (parameters.json regolith.rho_r)"),
    ("k_r", "W/(m*K)", 1.7, "thermal conductivity of the grains (parameters.json regolith.k_r)"),
    ("c_r", "J/(kg*K)", 840.0, "specific heat of the grains (parameters.json regolith.c_r)"),
    ("L_sub", "J/kg", 2830000.0, "latent heat of sublimation (parameters.json L_sub)"),
    ("gamma_iv", "J/m^2", 0.109, "ice-vapor surface energy (parameters.json gamma_iv)"),
    ("m_w", "kg", 2.9915e-26, "mass of one water molecule (parameters.json m_w)"),
    ("k_B", "J/K", 1.380649e-23, "Boltzmann constant (parameters.json constants.k_B)"),
    ("N_A", "1/mol", 6.02214076e23, "Avogadro constant (parameters.json constants.N_A)"),
    ("p_gas", "Pa", 101325.0, "pore gas pressure, air at 1 atm (parameters.json conditions.pressure)"),
]
for n, u, v, d in pj:
    par(n, u, d, value=v)

# ---- literature ----------------------------------------------------------------
par("T_K0", "K", "0 degrees C in kelvin, 273.15 K (Massman T0 = 273.15 K, T in K); converts the solver's degrees C to kelvin", value=273.15, source="S053:massman_1998_f7c2-c011")
murphy = [("T_c1", "K", 180.0), ("p_c1", "Pa", 0.0053975), ("T_c2", "K", 210.0), ("p_c2", "Pa", 0.70202),
          ("T_c3", "K", 240.0), ("p_c3", "Pa", 27.272), ("T_c4", "K", 273.16), ("p_c4", "Pa", 611.657)]
for n, u, v in murphy:
    what = "temperature" if n.startswith("T") else "ice vapour pressure"
    par(n, u, f"Murphy and Koop (2005) Table C1 reference value ({what}) used as a node of the four-point fit of the Eq. (6) form ln p = b0 + b1/T + b2 ln T + b3 T", value=v, source="S052:murphy_2005_322a-c014")
par("D_F", "m^2/s", "diffusion coefficient of water vapor in air, 2e-5 m^2/s (Fourteau et al. 2021, Table D1), taken at the paper's mean simulation temperature T_F and at 1 atm (A4)", value=2e-5, source="S055:fourteau_2021_70f7-c002")
par("T_F", "K", "mean temperature of the Fourteau et al. (2021) simulations, 258 K, the anchor temperature of D_F", value=258.0, source="S055:fourteau_2021_70f7-c003")
par("alpha_D", "1", "temperature exponent 1.81 of the Massman (1998) law D proportional to T^1.81 (one-parameter mode)", value=1.81, source="S053:massman_1998_f7c2-c006")
par("p_unit", "Pa", "unit pressure 1 Pa (Murphy-Koop pressures are in Pa)", value=1.0)
par("T_unit", "K", "unit temperature 1 K (argument of the logarithm in the Murphy-Koop form)", value=1.0)

# ---- derived constants (derivation steps) --------------------------------------
dc = [
    ("a_k", "1", 0.5539003, "thin-interface kinetic constant of tau_phi (S041 R4, as collected in S050)"),
    ("q2", "1", 1.9582, "coefficient of s^2 in the fit Q(s) = I(s)/I_W (S049 S5)"),
    ("q4", "1", -7.5986, "coefficient of s^4 in Q(s) (S049 S5)"),
    ("q6", "1", 24.7965, "coefficient of s^6 in Q(s) (S049 S5)"),
    ("q8", "1", -34.8477, "coefficient of s^8 in Q(s) (S049 S5)"),
    ("s_cap", "1", 0.5, "clip of the tilt lam_c U and range of the Q fit (S049 S5)"),
    ("eps_v", "1", 0.001, "threshold of the growth limiter: active only where rho_v < eps_v rho_vs (S039 S3)"),
    ("delta_w", "1", 1e-06, "storage-weight regularization w = delta_w + (1 - delta_w) psi, at most 1e-5 (S043, S048 S11)"),
    ("delta_rho", "1", 1e-06, "floor of the limiter denominator: rho_v is replaced by Max(rho_v, delta_rho eps_v rho_vs) only inside the limiter ratio, so G_lim stays finite at rho_v = 0 (S058 S6)"),
    ("c_grad", "1", 1e-05, "value rule of the gradient floor eps_grad = c_grad/W; basis: anti-trapping loss <= sqrt(2) pi c_grad and wetting-term loss <= 2 c_xi c_grad (ln(1/(2 c_xi c_grad)) + 1) (S058 S7, S8); no lower bound derived"),
    ("c_W", "1", 1.0, "mesh rule W >= c_W h: 5.92 spacings across the 0.015-0.985 width of phi (S048 S2)"),
    ("c_xi", "1", 0.7129, "mesh rule xi_g >= c_xi h: 5 spacings across the 0.015-0.985 width of psi (S048 S2)"),
    ("N_f", "1", 5.0, "number of unknown fields (S048 A4)"),
    ("L_x", "m", 9e-05, "length of the 4.10 reference sample (goal brief 4.10: 90 um)"),
    ("L_y", "m", 4.8e-05, "width of the 4.10 reference sample (goal brief 4.10: 48 um)"),
    ("N_u", "1", 800000.0, "unknown budget, 8 processes x 100,000 unknowns (goal brief 4.10)"),
    ("eps_chi", "1", 0.04, "allowed (W chi)^2 thin-interface error of Gibbs-Thomson (S048 S3, A5)"),
    ("R_min", "m", 2.5e-06, "smallest ice radius of curvature the model is declared for (S048)"),
    ("U_imax", "1", 0.008, "largest interface supersaturation expected at alpha_c = 1e-3 in the 4.10 sample (S049 S1, S050 S10)"),
    ("eps_q", "1", 0.05, "allowed relative heat- or vapor-flux error across a gas layer (S048 A5)"),
    ("ell_T", "m", 2.5e-05, "thinnest gas layer carrying a heat or vapor flux that the model is declared for (S049 S10: >= 22.2 um)"),
    ("G_g", "1", 3.361208, "gas-gradient coefficient of the Gibbs-Thomson temperature offset (S042 R6)"),
    ("m_ra", "1", 3.7532, "grain-air interface-resistance coefficient (S043)"),
    ("b_min", "m", 5e-06, "thinnest grain or grain neck the model is declared for (smallest grains of the brief, 5 um; S049 S10 needs >= 2.06 um)"),
    ("x_leak", "1", 17.486, "leak root for eps_leak = 0.01 with the sharpening exponent m = 5.46 (S049 S9)"),
    ("eps_c", "1", 0.1, "allowed relative error of an ice-grain contact length (S048 A5)"),
    ("ell_c", "m", 7e-06, "smallest ice-grain contact length the model is declared for (S049 S10: >= 5.8 um)"),
    ("c_foot", "1", 0.4901291, "coefficient of W in the contact-foot bound (S047, S048 S6)"),
    ("c_ang", "1", 0.2235172, "coefficient of the contact-angle error bound (S048 S7)"),
    ("chi_c", "1/m", 200000.0, "ice-surface curvature at a contact line, 1/(5 um) (S048 S8)"),
    ("eps_th", "1", 0.034906585, "allowed contact-angle error, 2 degrees in radians (S048 A5)"),
    ("C_Y", "1", 0.5848, "coefficient of the Yu-trend angle error (S048 S8)"),
    ("eps_kap", "1", 0.05, "allowed xi_g kappa_g (S049 S10 entry 12)"),
    ("kappa_gmax", "1/m", 400000.0, "largest grain-surface curvature the model is declared for, 1/(2.5 um) (S049 A5)"),
]
for n, u, v, d in dc:
    par(n, u, d, value=v)

# ---- resolution lengths ----------------------------------------------------------
H_BUD = "((L_x + L_y) + sqrt((L_x + L_y)**2 + (N_u/N_f - 4)*L_x*L_y))/(N_u/N_f - 4)"
par("W", "m", "ice-gas interface width of phi (numerical length). Value rule: W = c_W h at the finest mesh spacing h that the unknown budget allows for an L_x x L_y sample (S048 S12; 0.16518 um for 90 x 48 um). Lower bound: that budget spacing. Upper bounds (S048 S3, S4; S049 entries 1-4): curvature W <= sqrt(eps_chi) R_min, coupling with the U-dependent tau_phi lam_c(T_K0 + T_m) U_imax <= s_cap, heat flux and Gibbs-Thomson temperature offset across a gas layer of thickness ell_T. Mesh rule: c_W = 1 element per W.",
    resolution={
        "bounds": [f"c_W*{H_BUD}",
                   "Min(Min(sqrt(eps_chi)*R_min, 6*s_cap*gamma_iv*m_w/(sqrt(2)*rho_i*k_B*(T_K0 + T_m)*U_imax)), Min(eps_q*ell_T/(2*(log(k_i/k_a)/sqrt(2))*(1 - k_a/k_i)), eps_q*ell_T/(2*G_g)))"],
        "choice": f"c_W*{H_BUD}",
        "elements_per_length": 1.0,
        "derived_in": ["S048:S2", "S048:S3", "S048:S4", "S048:S12", "S049:S10", "S049:S12"]})
par("xi_g", "m", "width of the sharpened wall indicator psi = S_m(psi_s) (the psi width; numerical length). Value rule: xi_g = c_xi h = c_xi W/c_W (S048 S12). Lower bounds: mesh rule and the W^2-angle trend (S048 S7). Upper bounds: heat resistance of grain walls, leak through the thinnest grain b_min, contact foot, Yu-trend angle error, xi_g kappa_g <= eps_kap, and xi_g <= ell_s (S048 S5, S6, S8; S049 entries 6-13). Mesh rule: c_xi = 0.7129 elements per xi_g (5 spacings across the 0.015-0.985 width).",
    resolution={
        "bounds": ["Max(c_xi*W/c_W, c_ang*cos(theta)**2*W**2*chi_c/(eps_th*sin(theta)))",
                   "Min(Min(Min(eps_q*ell_T/(2*m_ra), b_min/x_leak), Min((eps_c*ell_c*sin(theta) - c_foot*W)/Abs(cos(theta)), eps_th*sin(theta)*ell_c/C_Y)), Min(eps_kap/kappa_gmax, ell_s))"],
        "choice": "c_xi*W/c_W",
        "elements_per_length": 0.7129,
        "derived_in": ["S048:S2", "S048:S5", "S048:S6", "S048:S7", "S048:S8", "S048:S12", "S049:S10", "S049:S12"]})
par("ell_s", "m", "smoothing length of psi_s, the Helmholtz filter of pore_mask (numerical length). Value rule: ell_s = sqrt(2 delta_g/kappa_gmax) with the wall-shift tolerance delta_g = h/2 = W/(2 c_W) (S049 S8, S9: 0.643 um = 3.89 h). Bounds: xi_g <= ell_s (m = ell_s/xi_g >= 1, S050 S7) and the curved-wall shift ell_s^2 kappa_g/2 <= delta_g. Geometry conditions that go with it: grains and pores at least b_th = ell_s ln(ell_s/delta_g) = 1.44 um wide (S049 S8). 0/1 staircase: with a 0/1 nodal mask the grain wall tilts by theta_st = 0.5054 (h_vox/ell_s)^0.6801, 11.5 degrees at the value rule (0.36 degrees for an area-fraction mask); 2 degrees would need ell_s = 51 h_vox, above the curvature bound, so the staircase error is a known limit (S049 S6). Mesh rule: no own requirement; ell_s = 3.89 h at the value rule.",
    resolution={
        "bounds": ["xi_g", "sqrt(W/(c_W*kappa_gmax))"],
        "choice": "sqrt(W/(c_W*kappa_gmax))",
        "elements_per_length": 3.8904,
        "derived_in": ["S049:S6", "S049:S8", "S049:S9", "S049:S12", "S050:S7"]})

# ---- functions --------------------------------------------------------------------
F = []


def fn(name, units, expr, desc):
    F.append({"name": name, "units": units, "expr": expr, "description": desc})


fn("TK", "K", "T + T_K0", "temperature in kelvin")
# Murphy-Koop Eq. (6) form through the four Table C1 nodes (Gaussian elimination)
for j in range(1, 5):
    fn(f"fy{j}", "1", f"log(p_c{j}/p_unit)", f"ln of Table C1 pressure {j}")
    fn(f"fv{j}", "1", f"log(T_c{j}/T_unit)", f"ln of Table C1 temperature {j}")
for j in range(2, 5):
    fn(f"dU{j}", "1/K", f"1/T_c{j} - 1/T_c1", "elimination of b0: 1/T_j - 1/T_1")
    fn(f"yp{j}", "K", f"(fy{j} - fy1)/dU{j}", "elimination of b0, divided by dU_j")
    fn(f"vp{j}", "K", f"(fv{j} - fv1)/dU{j}", "elimination of b0, divided by dU_j")
    fn(f"xp{j}", "K^2", f"(T_c{j} - T_c1)/dU{j}", "elimination of b0, divided by dU_j")
for j in (3, 4):
    fn(f"Yd{j}", "K", f"yp{j} - yp2", "elimination of b1")
    fn(f"Vd{j}", "K", f"vp{j} - vp2", "elimination of b1")
    fn(f"Xd{j}", "K^2", f"xp{j} - xp2", "elimination of b1")
fn("det_b", "K^3", "Vd3*Xd4 - Vd4*Xd3", "determinant of the 2x2 system for b2, b3")
fn("b2_fit", "1", "(Yd3*Xd4 - Yd4*Xd3)/det_b", "fitted coefficient of ln T (Cramer)")
fn("b3_fit", "1/K", "(Vd3*Yd4 - Vd4*Yd3)/det_b", "fitted coefficient of T (Cramer)")
fn("b1_fit", "K", "yp2 - b2_fit*vp2 - b3_fit*xp2", "fitted coefficient of 1/T (back substitution)")
fn("b0_fit", "1", "fy1 - b1_fit/T_c1 - b2_fit*fv1 - b3_fit*T_c1", "fitted constant (back substitution)")
fn("p_ice", "Pa", "p_unit*exp(b0_fit + b1_fit/TK + b2_fit*log(TK/T_unit) + b3_fit*TK)", "saturation vapor pressure over ice, Eq. (6) form fitted through Murphy-Koop Table C1 at 180, 210, 240, 273.16 K")
fn("rho_vs", "kg/m^3", "m_w*p_ice/(k_B*TK)", "saturation vapor density over flat ice (ideal gas, S038 A3)")
fn("D_v", "m^2/s", "D_F*(TK/T_F)**alpha_D", "diffusivity of water vapor in air at 1 atm, anchored at D_F(T_F) (Fourteau), Massman exponent; 1.8 percent above Massman's 0.2178 cm^2/s law at T_F")
fn("d_0", "m", "gamma_iv*m_w/(rho_i*k_B*TK)", "capillary length at the local temperature (brief 3.3)")
fn("beta_sub", "s/m", "sqrt(2*pi*m_w/(k_B*TK))/alpha_c", "Hertz-Knudsen kinetic coefficient (brief 3.1)")
fn("lam_c", "1", "sqrt(2)*W/(6*d_0)", "coupling constant (S041 R1)")
fn("tau41", "s", "W**2/(rho_vs*d_0)*(rho_i*beta_sub + a_k*(rho_i - rho_vs)*W/D_v)", "relaxation time of S041 R2")
fn("U_sat", "1", "rho_v/rho_vs - 1", "supersaturation")
fn("s_bar", "1", "Min(Max(lam_c*U_sat, -s_cap), s_cap)", "clipped tilt (S049 S5)")
fn("Q_tw", "1", "1 + q2*s_bar**2 + q4*s_bar**4 + q6*s_bar**6 + q8*s_bar**8", "fitted ratio I(s)/I_W (S049 S5)")
fn("tau_phi", "s", "tau41/Q_tw", "U-dependent relaxation time (S050 S2)")
fn("sigma_v", "1", "Min(1, rho_v/(eps_v*rho_vs))", "vapor-availability factor of the limiter (S039)")
fn("G_lim", "1/s", "Max(0, eps_v*rho_vs/Max(rho_v, delta_rho*eps_v*rho_vs) - 1)*Max(r_phi, 0)", "growth limiter (S039 S3) with its denominator floored at delta_rho eps_v rho_vs (units kg/m^3)")
fn("m_sh", "1", "ell_s/xi_g", "sharpening exponent (S049 S7)")
fn("a_lo", "1", "Min(Max(psi_s, 0), 1/2)", "clamp of psi_s to [0, 1/2]")
fn("a_hi", "1", "Max(Min(psi_s, 1), 1/2)", "clamp of psi_s to [1/2, 1]")
fn("psi", "1", "(2*a_lo)**m_sh/2 - (2 - 2*a_hi)**m_sh/2 + 1/2", "sharpened wall indicator S_m(psi_s) (S050 S1)")
fn("dpsi", "1", "m_sh*(2*a_lo)**(m_sh - 1) + m_sh*(2 - 2*a_hi)**(m_sh - 1) - m_sh", "S_m'(psi_s), zero outside [0, 1]")
fn("w", "1", "delta_w + (1 - delta_w)*psi", "storage weight and pore fraction (S043)")
fn("eps_grad", "1/m", "c_grad/W", "floor of the gradient magnitudes |grad phi| and |grad psi| (units of a gradient, 1/m)")
fn("a_at", "1", "sqrt(2)/2", "anti-trapping coefficient 1/sqrt2 (S041 R3)")
fn("fp", "1", "2*phi*(1 - phi)*(1 - 2*phi)", "double-well derivative f'(phi) (S039)")
fn("gp", "1", "30*phi**2*(1 - phi)**2", "tilt derivative g'(phi) (S039)")
fn("C_g", "J/(m^3*K)", "p_gas*M_a*c_a/(N_A*k_B*(temp0 + T_K0))", "volumetric heat capacity of the pore air at the run temperature (S038)")
fn("C_v", "J/(m^3*K)", "w*phi*rho_i*c_i + w*(1 - phi)*C_g + (1 - w)*rho_r*c_r", "volumetric heat capacity (S043, S050)")
fn("dC_dpsis", "J/(m^3*K)", "(1 - delta_w)*dpsi*(phi*rho_i*c_i + (1 - phi)*C_g - rho_r*c_r)", "derivative of C_v with respect to psi_s")
fn("k_v", "W/(m*K)", "w*phi*k_i + w*(1 - phi)*k_a + (1 - w)*k_r", "thermal conductivity, linear interpolation (S042, S050)")
fn("Dg", "m^2/s", "D_v*(1 - phi)", "gas-weighted vapor diffusivity (S039)")
fn("at_c", "kg/(m^2*s)", "sigma_v*a_at*W*(rho_i - rho_v)*r_phi", "anti-trapping current magnitude (S039 S4, S041)")

GPHI = "sqrt(grad_phi_x**2 + grad_phi_y**2 + grad_phi_z**2 + eps_grad**2)"
GPSI2 = "(grad_psi_s_x**2 + grad_psi_s_y**2 + grad_psi_s_z**2)"
A_PSI = f"(sqrt(dpsi**2*{GPSI2} + eps_grad**2) - eps_grad)"


def J(i):
    return f"(-Dg*(grad_rho_v_{i} + rho_v*grad_T_{i}/TK) + at_c*grad_phi_{i}/{GPHI})"


eqs = {
    "psi_s": {"F0": "psi_s - pore_mask",
              "F1": [f"ell_s**2*grad_psi_s_{i}" for i in "xyz"],
              "description": "S050 R_psis: Helmholtz filter of pore_mask; not a conserved quantity; natural or periodic boundary condition only"},
    "r_phi": {"F0": "r_phi - phi_t",
              "description": "S050 R_phit: r_phi equals d(phi)/dt at every point of the domain (pore, wall layer and grain), as the Galerkin projection of phi_t on the spline space at each step"},
    "phi": {"F0": f"w*tau_phi*(r_phi + G_lim) + psi*fp - psi*lam_c*gp*U_sat - sqrt(2)*W*cos(theta)*phi*(1 - phi)*{A_PSI}",
            "F1": [f"psi*W**2*grad_phi_{i}" for i in "xyz"],
            "description": "S050 R_phi: phase-field equation with limiter, U-dependent relaxation time and wetting term; dimensionless; the floor eps_grad (1/m) regularizes |grad psi|"},
    "rho_v": {"F0": "-((1 - delta_w)*dpsi*psi_s_t*(rho_i*phi + (1 - phi)*rho_v) + w*(rho_i - rho_v)*phi_t + w*(1 - phi)*rho_v_t)",
              "F1": [f"psi*{J(i)}" for i in "xyz"],
              "description": "S050 R_m: water mass per unit volume, -d_t[w(rho_i phi + (1-phi) rho_v)] - div(psi J) = 0; F1 = psi J is the physical water flux (kg m^-2 s^-1); the psi_s_t term is the product rule for the storage weight (zero when pore_mask is fixed)"},
    "T": {"F0": "-((dC_dpsis*psi_s_t + w*(rho_i*c_i - C_g)*phi_t)*(T - temp0) + C_v*T_t + L_sub*((1 - delta_w)*dpsi*psi_s_t*(1 - phi)*rho_v + w*((1 - phi)*rho_v_t - rho_v*phi_t)))",
          "F1": [f"-k_v*grad_T_{i} + L_sub*psi*{J(i)}" for i in "xyz"],
          "description": "S050 R_e: energy per unit volume relative to ice at temp0, -d_t[C (T - temp0) + L_sub w (1-phi) rho_v] - div(F_E) = 0; F1 = F_E = -k grad T + L_sub psi J is the physical energy flux (W m^-2). At a held-rho_v boundary with natural T condition, F_E.nu = 0, i.e. k dT/dnu = L_sub psi J.nu: conduction supplies the latent heat carried out by the vapor; pair a held rho_v with a held T when that is not wanted."},
}

# ---- rho_vs(temp0) as a params-only expression for the rho_v test range ----------
fsym = {}
loc = {"Min": sp.Min, "Max": sp.Max, "Abs": sp.Abs}


def S(expr):
    return sp.sympify(expr, locals={**loc, **fsym})


for f in F:
    fsym[f["name"]] = S(f["expr"])
# test range only: ln p piecewise linear in 1/T through the same Table C1 nodes (error ~0.1 %)
U0 = "(1/(temp0 + T_K0))"
seg = []
for a, b in ((1, 2), (2, 3), (3, 4)):
    seg.append(f"(log(p_c{b}/p_c{a})/(1/T_c{b} - 1/T_c{a}))*(Min(Max({U0}, 1/T_c{b}), 1/T_c{a}) - 1/T_c{a})")
rvs0_str = f"m_w*p_c1*exp({' + '.join(seg)})/(k_B*(temp0 + T_K0))"

T_c1_lo = "T_c1 - T_K0"
fields = [
    {"name": "psi_s", "units": "1", "test_range": [0.55, 0.95],
     "description": "smoothed pore indicator: psi_s - div(ell_s^2 grad psi_s) = pore_mask (S050 S1); physical everywhere (no grain_value); the indicator used is psi = S_m(psi_s)"},
    {"name": "r_phi", "units": "1/s", "test_range": [1e-06, 1e-05], "grain_value": 0,
     "description": "rate field equal to d(phi)/dt everywhere (its own equation r_phi - phi_t = 0); the ice-fraction growth rate is w r_phi because w does not change in time; it carries the rate into the anti-trapping flux (F1 may not contain time derivatives); from_contract gives 0 as the starting value, the first step sets it; 0 inside grains"},
    {"name": "phi", "units": "1", "test_range": [0.2, 0.8], "bounds": [0, 1], "grain_value": 0,
     "description": "ice phase field, 1 in ice and 0 in gas within the pore (S039); ice_fraction = w phi. Initial state: phi_0 = Min(1, f_ice0/w) with w = f_ice0 + f_gas0 the given pore fraction (equal to the model's w for any state written by to_contract). Mass error of the initial ice: Delta m = rho_i int phi_0 (w_model - w_input) dV; on a flat wall int (psi - H) dd = 0 (S050 S9) so it vanishes; on a curved wall it is at most rho_i (ell_s^2 kappa_g/2) per unit ice-grain contact area (S049 S8), relative error O(ell_s^2 kappa_g/L_ice); no ice is clipped by Min when f_ice0 <= f_ice0 + f_gas0. No meaning inside grains (value 0)."},
    {"name": "rho_v", "units": "kg/m^3", "test_range": [f"997/1000*({rvs0_str})", f"1003/1000*({rvs0_str})"],
     "bounds": [0, "rho_i"], "grain_value": "rho_v",
     "description": "water vapor density per unit gas volume (S038); kept at its given value inside grains, where it has no meaning; read it only where gas_fraction > 0"},
    {"name": "T", "units": "K", "test_range": ["temp0 - T_unit/50", "temp0 - T_unit/100"], "bounds": [T_c1_lo, "T_m"],
     "description": "temperature in degrees C (solver convention), one continuous field through ice, gas and grain; bounded by the melting point and by the lowest node (180 K) of the saturation-law fit"},
]

PSI_INL = "((2*Min(Max(psi_s, 0), 1/2))**(ell_s/xi_g)/2 - (2 - 2*Max(Min(psi_s, 1), 1/2))**(ell_s/xi_g)/2 + 1/2)"
W_INL = f"(delta_w + (1 - delta_w)*{PSI_INL})"
PT = "Max(Min((ice_fraction + gas_fraction - delta_w)/(1 - delta_w), 1), 0)"
model = {
    "name": "regolith_ice_pf",
    "description": "Pore-scale ice-vapor-heat model in a fixed grain packing: one-sided quantitative phase field phi for ice (S039, S041), smoothed and sharpened grain indicator psi = S_m(psi_s) from pore_mask (S043, S049), wetting term (S046), U-dependent relaxation time (S049), growth limiter (S039); water and energy in conservation form with physical fluxes (S050). Saturation law: Eq. (6) form through Murphy-Koop Table C1; diffusivity: Fourteau D0 at 258 K with Massman exponent 1.81, at 1 atm. Built by S058.",
    "fields": fields,
    "aux": [{"name": "pore_mask", "units": "1", "default": 1, "description": "grain geometry, 1 in the pore space, 0 in a grain, nodal values (S049 A4); enters only as the source of the psi_s filter"}],
    "params": P,
    "functions": F,
    "equations": eqs,
    "to_contract": {"ice_fraction": f"{W_INL}*phi", "gas_fraction": f"{W_INL}*(1 - phi)", "T": "T", "rho_v": "rho_v"},
    "from_contract": {
        "psi_s": f"(2*Min({PT}, 1/2))**(xi_g/ell_s)/2 - (2 - 2*Max({PT}, 1/2))**(xi_g/ell_s)/2 + 1/2",
        "r_phi": "0",
        "phi": "Min(1, ice_fraction/Max(ice_fraction + gas_fraction, delta_w))",
        "rho_v": "rho_v",
        "T": "T",
    },
}
json.dump(model, open("model.json", "w"), indent=1)
print("wrote model.json; rho_v test-range expr chars:", len(rvs0_str))
for f in fields:
    for e in f["test_range"]:
        if isinstance(e, str):
            assert len(e) <= 6000
