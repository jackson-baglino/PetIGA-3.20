"""Build model.json from the S050 equation set (S051). Run: python scratch/build_model.py"""
import json

# ---------------------------------------------------------------- params
P = []
def par(name, units, desc, **kw):
    d = {"name": name, "units": units, "description": desc}
    d.update(kw)
    P.append(d)

# run conditions
par("temp0", "K", "run temperature in degrees C (solver); also the energy reference T_0 (S038/S050)", **{"from": "temp0"})
par("alpha_c", "1", "condensation coefficient, 1e-4 to 1 (run condition)", condition="alpha_c")
par("theta", "radian", "Young contact angle through the ice, 20 to 160 degrees, in radians (run condition)", condition="theta")

# parameters.json
par("rho_i", "kg/m^3", "ice density (parameters.json ice.rho_i)", value=919.0)
par("k_i", "W/(m*K)", "ice thermal conductivity (parameters.json ice.k_i)", value=2.29)
par("c_i", "J/(kg*K)", "ice specific heat (parameters.json ice.c_i)", value=1960.0)
par("T_m", "K", "melting temperature in degrees C (parameters.json ice.T_m); upper end of the temperature range", value=0.0)
par("M_a", "kg/mol", "molar mass of dry air (parameters.json pore_gas_air.M_a)", value=0.0289644)
par("k_a", "W/(m*K)", "pore-air thermal conductivity (parameters.json pore_gas_air.k_a)", value=0.02)
par("c_a", "J/(kg*K)", "pore-air specific heat at constant pressure (parameters.json pore_gas_air.c_a; flagged there for the user)", value=1044.0)
par("rho_r", "kg/m^3", "grain density (parameters.json regolith.rho_r)", value=2900.0)
par("k_r", "W/(m*K)", "grain thermal conductivity (parameters.json regolith.k_r)", value=1.7)
par("c_r", "J/(kg*K)", "grain specific heat (parameters.json regolith.c_r)", value=840.0)
par("L_sub", "J/kg", "latent heat of sublimation (parameters.json)", value=2830000.0)
par("gamma_iv", "J/m^2", "ice-vapor surface energy (parameters.json)", value=0.109)
par("m_w", "kg", "mass of one water molecule (parameters.json)", value=2.9915e-26)
par("k_B", "J/K", "Boltzmann constant (parameters.json)", value=1.380649e-23)
par("N_A", "1/mol", "Avogadro constant (parameters.json)", value=6.02214076e+23)
par("p_gas", "Pa", "pore gas pressure, 1 atm (parameters.json conditions.pressure)", value=101325.0)

# literature
par("T_C0", "K", "0 degC = 273.15 K: converts the solver's degrees C to kelvin (Massman STP definition)", value=273.15, source="S034:massman_1998_f7c2-c003")
par("mk_b0", "1", "Murphy-Koop 2005 Eq. (7) coefficient b0 = 9.550426", value=9.550426, source="S021:murphy_2005_322a-c001")
par("mk_b1", "K", "Murphy-Koop 2005 Eq. (7) coefficient b1 = -5723.265 K", value=-5723.265, source="S021:murphy_2005_322a-c001")
par("mk_b2", "1", "Murphy-Koop 2005 Eq. (7) coefficient b2 = 3.53068 of ln T", value=3.53068, source="S021:murphy_2005_322a-c001")
par("mk_b3", "1/K", "Murphy-Koop 2005 Eq. (7) coefficient b3 = -0.00728332 1/K", value=-0.00728332, source="S021:murphy_2005_322a-c001")
par("p_unit_MK", "Pa", "unit pressure: Murphy-Koop Eq. (7) gives p in Pa", value=1.0, source="S021:murphy_2005_322a-c001")
par("T_unit_MK", "K", "unit temperature inside the logarithm of Murphy-Koop Eq. (7) (T in K)", value=1.0, source="S021:murphy_2005_322a-c001")
par("D_M", "m^2/s", "Massman 1998 D(0,1) of water vapor in air, 0.2178 cm^2/s", value=2.178e-05, source="S034:massman_1998_f7c2-c001")
par("n_M", "1", "Massman 1998 temperature exponent 1.81 of Eq. (1)", value=1.81, source="S034:massman_1998_f7c2-c006")
par("T_M", "K", "Massman 1998 reference temperature T0 = 273.15 K of Eq. (1)", value=273.15, source="S034:massman_1998_f7c2-c003")
par("p_M", "Pa", "Massman 1998 reference pressure 1 atm = 101.325 kPa of Eq. (1)", value=101325.0, source="S034:massman_1998_f7c2-c003")
par("delta_max", "1", "upper limit 1e-5 of delta_w (Yu, Chen and Thornton 2012; S048 S11)", value=1e-05, source="S017:yu_chen_thornton_2012-c140")

# derived numbers (derivation steps)
par("a_k", "1", "thin-interface kinetic constant 0.5539003 (S041 R4)", value=0.5539003)
par("q_2", "1", "coefficient of s^2 in the fit Q(s) = I(s)/I_W (S049 S5)", value=1.9582)
par("q_4", "1", "coefficient of s^4 in Q(s) (S049 S5)", value=-7.5986)
par("q_6", "1", "coefficient of s^6 in Q(s) (S049 S5)", value=24.7965)
par("q_8", "1", "coefficient of s^8 in Q(s) (S049 S5)", value=-34.8477)
par("s_cap", "1", "clip of the tilt lam_c U and range of the Q fit (S049 S5); also s_lambda of the W coupling bound", value=0.5)
par("eps_v", "1", "threshold of the positivity limiter: active only where rho_v < eps_v rho_vs (S039)", value=0.001)
par("delta_w", "1", "storage-weight regularization (S043; S048 S11: 0 < delta_w <= delta_max, value 1e-6)", value=1e-06)
par("eps_grad", "1", "gradient-norm floor of this step (S051 S7): |grad phi| -> sqrt(|grad phi|^2 + (eps_grad/W)^2), |grad psi_s| -> sqrt(|grad psi_s|^2 + (eps_grad/ell_s)^2); relative change of the anti-trapping flux sqrt2 eps_grad, of the flat-wall wetting integral about 3 eps_grad^2", value=1e-06)
par("eps_fl", "1", "floor of rho_v in the denominator of G_lim (S051 S7): rho_v -> Max(rho_v, eps_fl eps_v rho_vs); changes G_lim only where rho_v < 1e-9 rho_vs", value=1e-06)
par("h_m", "m", "mesh spacing of the value rule: 0.16518 um from the 4.10 unknown budget (S048 S12); a test may set its own h (S048.Q, S049.Q4) and the resolution lengths follow", value=1.6518e-07)
par("c_W", "1", "mesh-rule factor W = c_W h (S048 S2, Yu c119/c120)", value=1.0)
par("c_xi", "1", "mesh-rule factor xi_g = c_xi h, 5/7.013 (S048 S2, Yu c063/c139)", value=0.7129)
par("kappa_gmax", "1/m", "largest grain-surface curvature, 1/(2.5 um) for 5 um grains in 2D (S049 A5)", value=400000.0)
# tolerances and feature sizes that enter the bounds (S048 A5, S049 A5; the S049 S12 evaluation set)
par("eps_chi", "1", "allowed (W chi)^2 thin-interface error (S048 S3)", value=0.04)
par("R_min", "m", "smallest ice radius of curvature to resolve (S048, 2.5 um)", value=2.5e-06)
par("U_imax", "1", "largest interface supersaturation expected (S049 S1: 0.0080 in the 4.10 sample at alpha_c = 1e-3)", value=0.008)
par("eps_q", "1", "allowed relative heat or vapor flux error across a gas layer (S048 A5)", value=0.05)
par("ell_T", "m", "thinnest gas layer carrying a heat or vapor flux (S049 S12 evaluation value 25 um; see the feature-size notes)", value=2.5e-05)
par("J_k", "1", "ice-air jump coefficient ln(k_i/k_a)/sqrt2 (S042 R3)", value=3.352092604)
par("G_g", "1", "gas-gradient coefficient of the Gibbs-Thomson temperature offset (S042 R6)", value=3.361208)
par("m_ra", "1", "grain-air interface-resistance coefficient (S043)", value=3.7532)
par("b_min", "m", "thinnest grain or grain neck (S048, 5 um)", value=5e-06)
par("x_leak", "1", "leak root b/xi_g at eps_leak = 0.01 and m = 5.457 (S049 S9)", value=17.486)
par("eps_c", "1", "allowed relative contact-length error (S047, S048 S6)", value=0.1)
par("ell_c", "m", "smallest ice-grain contact length (S049 S12 evaluation value 7 um)", value=7e-06)
par("c_foot", "1", "foot coefficient 0.4901291 of the S047 bound (S048 S6)", value=0.4901291)
par("c_ang", "1", "angle-error coefficient 0.2235172 of the kernel bound (S048 S7)", value=0.2235172)
par("eps_th", "1", "allowed contact-angle error, 2 degrees in radians (S048 A5)", value=0.034906585)
par("chi_c", "1/m", "ice-surface curvature at a contact line, 1/(5 um) (S048/S049)", value=200000.0)
par("C_Y", "1", "Yu-trend angle-error coefficient (S048 S8)", value=0.5848)
par("eps_kg", "1", "allowed relative wall-curvature correction xi_g kappa_g (S049 S10 entry 12)", value=0.05)

# resolution lengths
P.append({"name": "W", "units": "m",
          "description": "ice-gas interface width (S039/S048). Bounds: S048 S2 (mesh rule), S048 S3 (curvature, coupling with s_lambda = s_cap of S049 S5 at T_hi = T_m), S048 S4 (heat, Gibbs-Thomson offset). Value rule W = c_W h (S048 S12).",
          "resolution": {
              "bounds": ["c_W*h_m",
                         "Min(Min(sqrt(eps_chi)*R_min, 6*s_cap*gamma_iv*m_w/(sqrt(2)*rho_i*k_B*(T_C0 + T_m)*U_imax)), Min(eps_q*ell_T/(2*J_k*(1 - k_a/k_i)), eps_q*ell_T/(2*G_g)))"],
              "choice": "c_W*h_m",
              "elements_per_length": 1.0,
              "derived_in": ["S048:S2", "S048:S3", "S048:S4", "S048:S12", "S049:S5", "S049:S10", "S049:S12"]}})
P.append({"name": "xi_g", "units": "m",
          "description": "width of the sharpened grain-wall indicator psi = S_m(psi_s) (S043/S048/S049). Bounds: S048 S2 (mesh), S048 S7-S8 (angle window), S048 S5 (heat, leak with the S049 S9 root), S048 S6 (foot), S049 S10 entry 12 (kappa_g xi_g <= eps_kg), and xi_g <= ell_s/2 (m >= 2, S051 S8). Value rule xi_g = c_xi h.",
          "resolution": {
              "bounds": ["Max(c_xi*h_m, c_ang*cos(theta)**2*(c_W*h_m)**2*chi_c/(eps_th*sin(theta)))",
                         "Min(Min(Min(eps_q*ell_T/(2*m_ra), b_min/x_leak), Min((eps_c*ell_c*sin(theta) - c_foot*c_W*h_m)/Abs(cos(theta)), eps_th*sin(theta)*ell_c/C_Y)), Min(eps_kg/kappa_gmax, sqrt(h_m/kappa_gmax)/2))"],
              "choice": "c_xi*h_m",
              "elements_per_length": 0.7129,
              "derived_in": ["S048:S2", "S048:S5", "S048:S6", "S048:S7", "S048:S8", "S048:S12", "S049:S9", "S049:S10", "S049:S12"]}})
P.append({"name": "ell_s", "units": "m",
          "description": "smoothing length of psi_s, the filtered pore_mask (S049 S7-S9). Upper bound sqrt(2 delta_g/kappa_gmax) with delta_g = h/2 (wall shift, S049 S8); lower bound 2 xi_g so that m = ell_s/xi_g >= 2 keeps the Jacobian of S_m finite at its clamps (S051 S8; S050 S7 needs m >= 1). Value rule: the upper bound (S049 S9), 0.643 um = 3.89 h at the 4.10 value rule; elements_per_length 3.89 is that ratio, so all three resolution lengths give the same h at the value rule.",
          "resolution": {
              "bounds": ["2*c_xi*h_m", "sqrt(h_m/kappa_gmax)"],
              "choice": "sqrt(h_m/kappa_gmax)",
              "elements_per_length": 3.89,
              "derived_in": ["S049:S6", "S049:S7", "S049:S8", "S049:S9", "S049:S12", "S050:S1"]}})

# ---------------------------------------------------------------- functions
F = []
def fn(name, units, expr, desc):
    F.append({"name": name, "units": units, "expr": expr, "description": desc})

fn("T_K", "K", "T + T_C0", "local temperature in kelvin")
fn("T0_K", "K", "temp0 + T_C0", "run (reference) temperature in kelvin")
fn("rho_vs", "kg/m^3", "m_w*p_unit_MK*exp(mk_b0 + mk_b1/T_K + mk_b2*log(T_K/T_unit_MK) + mk_b3*T_K)/(k_B*T_K)",
   "saturation vapor density over flat ice, m_w p_ice(T)/(k_B T), Murphy-Koop Eq. (7) (S038 S10)")
fn("D_v", "m^2/s", "D_M*(p_M/p_gas)*(T_K/T_M)**n_M", "vapor diffusivity in air, Massman 1998 Eq. (1) (S038 S10)")
fn("d_0", "m", "gamma_iv*m_w/(rho_i*k_B*T_K)", "capillary length gamma_iv a^3/(k_B T), a^3 = m_w/rho_i, at the local T")
fn("beta_sub", "s/m", "sqrt(2*pi*m_w/(k_B*T_K))/alpha_c", "Hertz-Knudsen coefficient at the local T")
fn("lam_c", "1", "sqrt(2)*W/(6*d_0)",
   "coupling constant (S041 R1). Numerical coefficient with no freedom: fixed by W and Gibbs-Thomson; positive; no mesh rule; its bound is the coupling entry of the W bounds, lam_c U_i <= s_cap (S048 S11, S049 S5)")
fn("tau_S041", "s", "W**2/(rho_vs*d_0)*(rho_i*beta_sub + a_k*(rho_i - rho_vs)*W/D_v)", "relaxation time of S041 R2 (T only)")
fn("U_sat", "1", "rho_v/rho_vs - 1", "supersaturation U")
fn("s_bar", "1", "Min(Max(lam_c*U_sat, -s_cap), s_cap)", "clipped tilt (S049 S5)")
fn("Q_tw", "1", "1 + q_2*s_bar**2 + q_4*s_bar**4 + q_6*s_bar**6 + q_8*s_bar**8", "fitted ratio I(s)/I_W >= 1 on |s| <= 1/2 (S049 S5)")
fn("tau_phi", "s", "tau_S041/Q_tw",
   "phase-field relaxation time (S050 S2). Numerical coefficient with no freedom: value rule S041 R2 at the chosen W divided by Q; positive for all T, alpha_c, rho_v; no mesh rule (S048 S11)")
fn("sigma_v", "1", "Min(1, rho_v/(eps_v*rho_vs))", "vapor-availability factor (S039)")
fn("G_lim", "1/s", "Max(0, eps_v*rho_vs/Max(rho_v, eps_fl*eps_v*rho_vs) - 1)*Max(dphi, 0)",
   "growth limiter (S039) with the denominator floored (S051 S7)")
fn("m_sh", "1", "ell_s/xi_g", "sharpening exponent (S049 S7), 5.457 at the value rule")
fn("psi_lo", "1", "Min(Max(psi_s, 0), 1/2)", "clamped lower branch argument of S_m")
fn("psi_hi", "1", "Max(Min(psi_s, 1), 1/2)", "clamped upper branch argument of S_m")
fn("psi_w", "1", "(2*psi_lo)**m_sh/2 - (2 - 2*psi_hi)**m_sh/2 + 1/2", "sharpened wall indicator psi = S_m(psi_s) (S050 S1)")
fn("dpsi_w", "1", "m_sh*(2*psi_lo)**(m_sh - 1) + m_sh*(2 - 2*psi_hi)**(m_sh - 1) - m_sh", "S_m'(psi_s), zero outside [0, 1]")
fn("w_wt", "1", "delta_w + (1 - delta_w)*psi_w", "storage weight and pore fraction w (S043)")
fn("gpsis_mag", "1/m", "sqrt(grad_psi_s_x**2 + grad_psi_s_y**2 + grad_psi_s_z**2 + (eps_grad/ell_s)**2)", "|grad psi_s| with the S051 S7 floor")
fn("gpsi_mag", "1/m", "dpsi_w*gpsis_mag", "|grad psi| = S_m'(psi_s) |grad psi_s| (S050 S3)")
fn("gphi_mag", "1/m", "sqrt(grad_phi_x**2 + grad_phi_y**2 + grad_phi_z**2 + (eps_grad/W)**2)", "|grad phi| with the S051 S7 floor")
fn("fp_dw", "1", "2*phi*(1 - phi)*(1 - 2*phi)", "double-well derivative f'(phi) (S039)")
fn("gp_tilt", "1", "30*phi**2*(1 - phi)**2", "tilt derivative g'(phi) (S039)")
fn("J_at_c", "kg/(m*s)", "sigma_v*W*(rho_i - rho_v)*dphi/(sqrt(2)*gphi_mag)",
   "anti-trapping coefficient: J_at = J_at_c grad phi, a_at = 1/sqrt2 (S041 R3)")
fn("D_eff", "m^2/s", "D_v*(1 - phi)", "vapor diffusivity times the gas share of the pore")
fn("C_g", "J/(m^3*K)", "p_gas*M_a*c_a/(N_A*k_B*T0_K)", "volumetric heat capacity of the pore air at the run temperature (S038)")
fn("C_vol", "J/(m^3*K)", "w_wt*phi*rho_i*c_i + w_wt*(1 - phi)*C_g + (1 - w_wt)*rho_r*c_r", "volumetric heat capacity C (S043)")
fn("k_th", "W/(m*K)", "w_wt*phi*k_i + w_wt*(1 - phi)*k_a + (1 - w_wt)*k_r", "thermal conductivity k (S042/S043)")

# ---------------------------------------------------------------- equations
JV = "(-D_eff*(grad_rho_v_i + rho_v*grad_T_i/T_K) + J_at_c*grad_phi_i)"
EQ = {
    "psi_s": {"F0": "psi_s - pore_mask", "F1": "ell_s**2*grad_psi_s_i",
              "description": "S050 S1: smoothed pore indicator; not conserved; natural or periodic boundary condition always"},
    "dphi": {"F0": "dphi - phi_t",
             "description": "S050 S3 R_phi_t: auxiliary field equal to d(phi)/dt (phi_t is the solver's time derivative of phi)"},
    "phi": {"F0": "w_wt*tau_phi*(dphi + G_lim) + psi_w*fp_dw - psi_w*lam_c*gp_tilt*U_sat - sqrt(2)*W*cos(theta)*phi*(1 - phi)*gpsi_mag",
            "F1": "psi_w*W**2*grad_phi_i",
            "description": "S050 S3: phase-field equation with wetting; not conserved"},
    "rho_v": {"F0": "-w_wt*((rho_i - rho_v)*phi_t + (1 - phi)*rho_v_t)",
              "F1": "psi_w*" + JV,
              "description": "S050 S4: water mass per unit volume, -d_t[w(rho_i phi + (1-phi) rho_v)] - div(psi J) = 0 with d_t psi_s = 0; F1 = psi J is the physical water flux [kg m^-2 s^-1]"},
    "T": {"F0": "-(C_vol*T_t + (T - temp0)*w_wt*(rho_i*c_i - C_g)*phi_t + L_sub*w_wt*((1 - phi)*rho_v_t - rho_v*phi_t))",
          "F1": "-k_th*grad_T_i + L_sub*psi_w*" + JV,
          "description": "S050 S5: energy per unit volume, -d_t[C (T - T_0) + L_sub w (1-phi) rho_v] - div(F_E) = 0 with d_t psi_s = 0; F1 = F_E = -k grad T + L_sub psi J is the physical energy flux [W m^-2]"},
}

# ---------------------------------------------------------------- fields
RHOVS0 = "m_w*p_unit_MK*exp(mk_b0 + mk_b1/(temp0 + T_C0) + mk_b2*log((temp0 + T_C0)/T_unit_MK) + mk_b3*(temp0 + T_C0))/(k_B*(temp0 + T_C0))"
FIELDS = [
    {"name": "psi_s", "units": "1", "test_range": [0.6, 0.95],
     "description": "smoothed pore indicator: psi_s - div(ell_s^2 grad psi_s) = pore_mask; in [0,1] by the maximum principle; physical everywhere (also in grains)"},
    {"name": "dphi", "units": "1/s", "test_range": [1e-06, 0.0001], "grain_value": 0,
     "description": "auxiliary field equal to d(phi)/dt (S031/S039); no meaning in grains, where it is 0"},
    {"name": "phi", "units": "1", "test_range": [0.2, 0.8], "bounds": [0, 1], "grain_value": 0,
     "description": "ice phase field: 1 ice, 0 gas, within the pore; no meaning in grains, where it is 0 (frozen by the rate factor psi/w)"},
    {"name": "rho_v", "units": "kg/m^3", "test_range": [RHOVS0 + "*(1 - 1/200)", RHOVS0 + "*(1 + 1/200)"],
     "bounds": [0, "rho_i"], "grain_value": "rho_v",
     "description": "water vapor density per unit gas volume; no meaning in grains, where it keeps its initial value (the contract rho_v there)"},
    {"name": "T", "units": "K", "test_range": ["temp0 - 1/100", "temp0 + 1/100"],
     "description": "temperature in degrees C (solver convention), one continuous field through ice, gas and grain"},
]

# ---------------------------------------------------------------- contract
M = "(ell_s/xi_g)"
PSIW = f"((2*Min(Max(psi_s, 0), 1/2))**{M}/2 - (2 - 2*Max(Min(psi_s, 1), 1/2))**{M}/2 + 1/2)"
WW = f"(delta_w + (1 - delta_w)*{PSIW})"
PINV = "((ice_fraction + gas_fraction - delta_w)/(1 - delta_w))"
MI = "(xi_g/ell_s)"
TO = {"ice_fraction": f"{WW}*phi", "gas_fraction": f"{WW}*(1 - phi)", "T": "T", "rho_v": "rho_v"}
FROM = {
    "psi_s": f"(2*Min(Max({PINV}, 0), 1/2))**{MI}/2 - (2 - 2*Max(Min({PINV}, 1), 1/2))**{MI}/2 + 1/2",
    "dphi": "0",
    "phi": "Min(1, ice_fraction/Max(ice_fraction + gas_fraction, delta_w))",
    "rho_v": "rho_v",
    "T": "T",
}

DESC = open('scratch/description.txt').read().strip()

model = {
    "name": "regolith_ice_sbpf",
    "description": DESC,
    "fields": FIELDS,
    "aux": [{"name": "pore_mask", "units": "1", "default": 1,
             "description": "grain geometry: 1 = pore space, 0 = grain; nodal values used as spline coefficients and filtered by the psi_s equation"}],
    "params": P,
    "functions": F,
    "equations": EQ,
    "to_contract": TO,
    "from_contract": FROM,
}
json.dump(model, open('model.json', 'w'), indent=1)
print('wrote model.json: fields', len(FIELDS), 'params', len(P), 'functions', len(F))
