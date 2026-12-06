"""Builds model.json (S072) from the S031 choice, the S050 equations and the S071 regularization."""
import json

# ---------------------------------------------------------------- expressions
# finest spacing allowed by the 4.10 budget with whole elements (this step, S5):
# N_f (L_x/h + 3)(L_y/h + 3) = N_u  -> h_b
NU = "(n_proc*n_unk_proc)"
H_B = ("(2*L_x*L_y/(sqrt(9*(L_x + L_y)**2 - 4*L_x*L_y*(9 - %s/n_fields)) - 3*(L_x + L_y)))" % NU)
C_XI = "(5/(2*log(100/3)))"          # xi_g = c_xi h  (S048 S2: psi spans 2 ln(100/3) xi_g between 0.015 and 0.985)
W_CHOICE = H_B                        # W = c_W h, c_W = 1 (S048 S2)
XI_CHOICE = "%s*%s" % (C_XI, H_B)
ELLS_CHOICE = "sqrt(%s*R_gmin)" % H_B  # ell_s = sqrt(2 delta_g/kappa_gmax), delta_g = h/2, kappa_gmax = 1/R_gmin (S049 S9)

T_LOK = "(T_K0 + T_lo_C)"
T_HIK = "(T_K0 + T_m)"
U_IMAX = "((-b1/%s**2 + (b2 - 1)/%s + b3)*dT_samp*ell_p/(2*L_x))" % (T_LOK, T_LOK)  # gamma_T(T_lo) dT_p / 2 (S050 S10, ell_k/(ell_k+ell_p) <= 1)

W_HI = ("Min(Min(sqrt(eps_chi)*R_min, 6*s_cap*gamma_iv*m_w/(sqrt(2)*rho_i*k_B*%s*%s)), "
        "Min(eps_q*ell_T/(2*J_k*(1 - k_a/k_i)), eps_q*ell_T/(2*G_g)))" % (T_HIK, U_IMAX))
XI_LO = "c_ang*cos(theta)**2*W**2/(ell_c*(pi/90)*sin(theta))"
XI_HI = ("Min(Min(Min(eps_q*ell_T/(2*m_ra), b_min/x_leak), "
         "Min((eps_c*ell_c*sin(theta) - c_foot*W)/Abs(cos(theta)), (pi/90)*sin(theta)*ell_c/C_Y)), "
         "Min(eps_kg*R_gmin, ell_s/2))")
ELLS_LO = "2*xi_g"
ELLS_HI = ELLS_CHOICE

RHOVS0 = ("m_w*p_unit*exp(b0 + b1/(temp0 + T_K0) + b2*log((temp0 + T_K0)/T_unit) + b3*(temp0 + T_K0))"
          "/(k_B*(temp0 + T_K0))")

PSI_INLINE = ("(2*Min(Max(psi_s, 0), 1/2))**(ell_s/xi_g)*(1 - (2 - 2*Max(Min(psi_s, 1), 1/2))**(ell_s/xi_g)/2)")
W_INLINE = "(delta_w + (1 - delta_w)*%s)" % PSI_INLINE
PC = "Min(Max((ice_fraction + gas_fraction - delta_w)/(1 - delta_w), 0), 1)"
PSIS_MAP = ("(2*Min(%s, 1/2))**(xi_g/ell_s)/2 + 1/2 - (2 - 2*Max(%s, 1/2))**(xi_g/ell_s)/2" % (PC, PC))
PHI_MAP = "ice_fraction/Max(ice_fraction + gas_fraction, delta_w)"

# ---------------------------------------------------------------- params
def P(name, units, value, desc, source=None):
    d = {"name": name, "units": units, "value": value, "description": desc}
    if source:
        d["source"] = source
    return d

params = [
    {"name": "temp0", "units": "K", "from": "temp0", "description": "run temperature in degrees C (solver convention); T_0 = temp0 + T_K0 is the energy reference and the temperature of C_g (S038, S050)"},
    {"name": "alpha_c", "units": "1", "condition": "alpha_c", "description": "condensation coefficient, run condition, 1e-4 to 1 (expected >= 1e-3)"},
    {"name": "theta", "units": "1", "condition": "theta", "description": "Young contact angle of ice on the grain, measured through the ice, in radians; run condition, 20 to 160 degrees"},
    # parameters.json
    P("rho_i", "kg/m^3", 919.0, "density of ice (parameters.json)"),
    P("k_i", "W/(m*K)", 2.29, "thermal conductivity of ice (parameters.json)"),
    P("c_i", "J/(kg*K)", 1960.0, "specific heat of ice (parameters.json)"),
    P("T_m", "K", 0.0, "melting temperature of ice in degrees C, the upper end of the temperature range (parameters.json)"),
    P("T_lo_C", "K", -80.0, "lower end of the temperature range in degrees C (parameters.json conditions.temperature)"),
    P("M_a", "kg/mol", 0.0289644, "molar mass of dry air (parameters.json)"),
    P("k_a", "W/(m*K)", 0.02, "thermal conductivity of the pore air (parameters.json)"),
    P("c_a", "J/(kg*K)", 1044.0, "specific heat of the pore air at constant pressure (parameters.json; flagged there for the user's check)"),
    P("rho_r", "kg/m^3", 2900.0, "density of the basalt grains (parameters.json)"),
    P("k_r", "W/(m*K)", 1.7, "thermal conductivity of the grains (parameters.json)"),
    P("c_r", "J/(kg*K)", 840.0, "specific heat of the grains (parameters.json)"),
    P("L_sub", "J/kg", 2830000.0, "latent heat of sublimation (parameters.json)"),
    P("gamma_iv", "J/m^2", 0.109, "ice-vapor surface energy (parameters.json)"),
    P("m_w", "kg", 2.9915e-26, "mass of one water molecule (parameters.json)"),
    P("k_B", "J/K", 1.380649e-23, "Boltzmann constant (parameters.json)"),
    P("N_A", "1/mol", 6.02214076e+23, "Avogadro constant (parameters.json)"),
    P("p_gas", "Pa", 101325.0, "gas pressure in the pores, 1 atm (parameters.json conditions.pressure)"),
    P("p_atm", "Pa", 101325.0, "reference pressure p0 = 1 atm of the Massman law (massman_1998_f7c2-c001 states D at p0 = 1 atm); its value is the standard atmosphere of parameters.json conditions.pressure"),
    P("alpha_cmin", "1", 0.0001, "smallest condensation coefficient of the brief (parameters.json conditions.condensation_coefficient)"),
    # literature
    P("b0", "1", 9.550426, "Murphy and Koop 2005 Eq. (7): ln(p_ice/Pa) = b0 + b1/T + b2 ln(T/K) + b3 T, constant term", "S061:murphy_2005_322a-c001"),
    P("b1", "K", -5723.265, "Murphy and Koop 2005 Eq. (7), coefficient of 1/T", "S061:murphy_2005_322a-c001"),
    P("b2", "1", 3.53068, "Murphy and Koop 2005 Eq. (7), coefficient of ln(T)", "S061:murphy_2005_322a-c001"),
    P("b3", "1/K", -0.00728332, "Murphy and Koop 2005 Eq. (7), coefficient of T", "S061:murphy_2005_322a-c001"),
    P("D_v0", "m^2/s", 2.178e-05, "diffusivity of water vapor in air at T0 = 273.15 K and p0 = 1 atm, Massman 1998: 0.2178 cm^2/s (power-of-ten conversion to m^2/s)", "S060:massman_1998_f7c2-c007"),
    P("n_D", "1", 1.81, "temperature exponent of the Massman 1998 water-vapor law D = D(0,1)(p0/p)(T/T0)^1.81 (form: massman_1998_f7c2-c001)", "S060:massman_1998_f7c2-c007"),
    # definitions
    P("T_K0", "K", 273.15, "offset of the Celsius scale (exact by definition); also Massman's T0 = 273.15 K (massman_1998_f7c2-c001)"),
    P("T_unit", "K", 1.0, "one kelvin, to make the argument of ln(T) in the Murphy-Koop law dimensionless"),
    P("p_unit", "Pa", 1.0, "one pascal, the unit of p_ice in the Murphy-Koop law"),
    # goal brief
    P("L_x", "m", 9e-05, "length of the 4.10 sample, 90 um (goal brief requirement 4.10)"),
    P("L_y", "m", 4.8e-05, "width of the 4.10 sample, 48 um (goal brief requirement 4.10)"),
    P("n_proc", "1", 8, "number of processes of the 4.10 budget (goal brief 4.10)"),
    P("n_unk_proc", "1", 100000, "unknowns per process of the 4.10 budget (goal brief 4.10)"),
    P("n_fields", "1", 5, "unknown fields per node in this model (psi_s, dphi, phi, rho_v, T)"),
    P("R_gmin", "m", 2.5e-06, "smallest grain radius, half the smallest grain size 5 um (goal brief section 2); 1/kappa_gmax of S049 A5"),
    P("dT_samp", "K", 1.0, "largest temperature difference across the 90 um sample (goal brief section 2, S048 A5)"),
    # derived coefficients (S039-S071), each with its basis
    P("delta_w", "1", 1e-06, "storage-weight floor of w (derived choice of S043, bound delta_w <= 1e-5 in S048 S11)"),
    P("delta_a", "1", 1e-05, "floor of the gas factor a_g (derived choice of S071 S1; bounds delta_a_lo = 3.3e-7 <= delta_a <= delta_a_hi = 2.4e-5, S071 S7-S8)"),
    P("eps_v", "1", 0.001, "threshold of the vapor-availability factor sigma_v (derived choice of S039 S3)"),
    P("sig_min", "1", 1e-06, "floor of sigma_v in the denominator of G_lim, so that G_lim stays finite at rho_v = 0 (derived choice of S072 S4)"),
    P("a_k", "1", 0.5539003, "thin-interface kinetic constant (derived in S041 R4)"),
    P("q2", "1", 1.9582, "coefficient of s^2 in the fit Q(s) = I(s)/I_W (derived in S049 S5)"),
    P("q4", "1", -7.5986, "coefficient of s^4 in Q(s) (S049 S5)"),
    P("q6", "1", 24.7965, "coefficient of s^6 in Q(s) (S049 S5)"),
    P("q8", "1", -34.8477, "coefficient of s^8 in Q(s) (S049 S5)"),
    P("s_cap", "1", 0.5, "clip of the tilt lam_c U and range of the Q fit (derived choice of S049 S5)"),
    P("eps_chi", "1", 0.04, "allowed (W chi)^2 thin-interface error (tolerance chosen in S048 A5, confirmed in S071 Q4)"),
    P("eps_q", "1", 0.05, "allowed relative heat-flux error across a gas layer (tolerance chosen in S048 A5)"),
    P("eps_c", "1", 0.1, "allowed contact-foot length relative to the contact length (tolerance chosen in S048 A5)"),
    P("eps_kg", "1", 0.05, "allowed xi_g kappa_g (tolerance chosen in S049 A5)"),
    P("eps_leak", "1", 0.01, "allowed leak conductance ratio (tolerance chosen in S048 A5, reused in S071 A6)"),
    P("J_k", "1", 3.352, "ice-air conductive jump coefficient (derived in S042)"),
    P("G_g", "1", 3.3612, "gas-gradient coefficient of the Gibbs-Thomson temperature offset (derived in S042)"),
    P("m_ra", "1", 3.7532, "grain-air interface-resistance coefficient (derived in S043)"),
    P("x_leak", "1", 17.486, "root b/xi_g of the grain-leak law at m = 5.457 and eps_leak = 0.01 (derived in S049 S9)"),
    P("C_Y", "1", 0.5848, "calibration of the Yu contact-angle trend (derived in S048 S8)"),
    P("c_foot", "1", 0.4901291, "W coefficient of the contact-foot bound (derived in S047, used in S048 S6)"),
    P("c_ang", "1", 0.2235172, "coefficient of the contact-angle excess bound (derived in S048 S7)"),
    P("R_min", "m", 8.5e-07, "smallest ice radius for which the curvature error stays below eps_chi (known limit; S049 S10 gives R_min >= 0.826 um at the value rule)"),
    P("ell_T", "m", 2.25e-05, "thinnest gas layer for which heat and temperature-gradient fluxes stay within eps_q (known limit; S049 S10 gives 22.2 um)"),
    P("ell_c", "m", 5.9e-06, "shortest contact length (ice cap or bridge) for which the angle stays within 2 degrees and the foot within eps_c (known limit; S049 S10 gives 5.77 um)"),
    P("b_min", "m", 2.1e-06, "thinnest grain for which the grain leak stays below eps_leak (known limit; S049 S10 gives 2.06 um)"),
    P("ell_p", "m", 1e-05, "pore-scale distance between ice surfaces of the 4.10 sample (S048 A5); also the ice thickness of the S071 leak criterion"),
    P("R_ref", "m", 2.4e-05, "largest ice radius whose Gibbs-Thomson shift must be resolved (S071 S9, confirmed Q4)"),
    # run statistics of the S071 time-step budget (defaults are the S071 typical values)
    P("eps_m", "1", 1e-06, "allowed relative water-mass error over a run (S071 S13; default is S071's typical value, set per run with -gen_eps_m)"),
    P("t_r", "s", 100000.0, "simulated duration of the run (S071 S13; default is S071's typical value, set per run with -gen_t_r)"),
    P("r_v", "kg/(m^3*s)", 1e-10, "largest |d rho_v/dt| in the run (S071 S13; default is S071's typical value, set per run with -gen_r_v)"),
    P("P_def", "1/s", 0.0001, "pore-averaged phase-change rate, integral of w |phi_t| over V_p (S071 S12-S13; default is S071's typical value, set per run with -gen_P_def)"),
    P("M_0", "kg", 1e-10, "total water mass of the initial state (S071 S13; default is S071's typical value, set per run with -gen_M_0)"),
    P("V_p", "m^3", 3e-13, "pore volume, integral of w (S071 S13; default is S071's typical value, set per run with -gen_V_p)"),
    # resolution lengths
    {"name": "W", "units": "m", "description": "ice-gas interface width (numerical length, S039/S048). Value rule: W = c_W h_b with c_W = 1, h_b the finest whole-element spacing of the 4.10 budget (S048 S12, S072 S5): 0.16562 um. Upper bounds: curvature (S048 S3), coupling with the U-dependent tau_phi (S049 S5, S049 entry 2), heat and Gibbs-Thomson offset across gas layers (S048 S4). Lower limit: the mesh rule only (W >= 1 element, S048 S2).",
     "resolution": {"bounds": ["0", W_HI], "choice": W_CHOICE, "elements_per_length": 1.0, "derived_in": ["S048:S2", "S048:S3", "S048:S4", "S048:S12", "S049:S5", "S049:S10", "S072:S5"]}},
    {"name": "xi_g", "units": "m", "description": "width of the sharpened wall indicator psi (numerical length, S043/S048). Value rule: xi_g = h_b 5/(2 ln(100/3)) = 0.7129 h_b, so that psi spans 5 elements between 0.015 and 0.985 (S048 S2). Lower bound: contact-angle excess (S048 S7). Upper bounds: grain-air heat resistance (S048 S5), grain leak (S049 S9), contact foot (S048 S6), Yu angle trend (S048 S8), grain curvature (S049 entry 12), and xi_g <= ell_s/2 so that m_sh >= 2 (S072 S5).",
     "resolution": {"bounds": [XI_LO, XI_HI], "choice": XI_CHOICE, "elements_per_length": None, "derived_in": ["S048:S2", "S048:S5", "S048:S6", "S048:S7", "S048:S8", "S049:S9", "S049:S10", "S072:S5"]}},
    {"name": "ell_s", "units": "m", "description": "smoothing length of the pore indicator psi_s (numerical length, S049 S7). Value rule: ell_s = sqrt(2 delta_g/kappa_gmax) with delta_g = h_b/2 and kappa_gmax = 1/R_gmin, the largest value the wall-shift bound allows (S049 S8-S9): 0.6435 um. Lower bound 2 xi_g (m_sh >= 2 keeps the second derivative of S_m finite, S072 S5); the staircase bound of S049 S6 (h_vox (A_st/eps_s)^(1/b_st)) is met only for an anti-aliased mask and is stated as a known limit.",
     "resolution": {"bounds": [ELLS_LO, ELLS_HI], "choice": ELLS_CHOICE, "elements_per_length": None, "derived_in": ["S049:S6", "S049:S7", "S049:S8", "S049:S9", "S072:S5"]}},
]

import math
L_x, L_y, NUv, NF, Rg = 90e-6, 48e-6, 8 * 100000, 5, 2.5e-6
h_b = 2 * L_x * L_y / (math.sqrt(9 * (L_x + L_y) ** 2 - 4 * L_x * L_y * (9 - NUv / NF)) - 3 * (L_x + L_y))
for p in params:
    if p["name"] == "xi_g":
        p["resolution"]["elements_per_length"] = 5 / (2 * math.log(100 / 3))
    if p["name"] == "ell_s":
        p["resolution"]["elements_per_length"] = math.sqrt(Rg / h_b)

# ---------------------------------------------------------------- functions
def F(name, units, expr, desc):
    return {"name": name, "units": units, "expr": expr, "description": desc}

functions = [
    F("T0K", "K", "temp0 + T_K0", "run temperature T_0 in kelvin, energy reference (S038, S050)"),
    F("C_g", "J/(m^3*K)", "p_gas*M_a*c_a/(N_A*k_B*T0K)", "volumetric heat capacity of the pore air at T_0 (S038)"),
    F("TK", "K", "T + T_K0", "local temperature in kelvin"),
    F("rho_vs", "kg/m^3", "m_w*p_unit*exp(b0 + b1/TK + b2*log(TK/T_unit) + b3*TK)/(k_B*TK)", "saturation vapor density over flat ice m_w p_ice/(k_B T), p_ice from Murphy and Koop 2005 Eq. (7) (murphy_2005_322a-c001)"),
    F("D_v", "m^2/s", "D_v0*(TK/T_K0)**n_D*p_atm/p_gas", "diffusivity of water vapor in air, Massman 1998 (massman_1998_f7c2-c001 form, -c007 law)"),
    F("d_0", "m", "gamma_iv*m_w/(rho_i*k_B*TK)", "capillary length gamma_iv a^3/(k_B T), a^3 = m_w/rho_i"),
    F("beta_sub", "s/m", "sqrt(2*pi*m_w/(k_B*TK))/alpha_c", "Hertz-Knudsen kinetic coefficient"),
    F("lam_c", "1", "sqrt(2)*W/(6*d_0)", "coupling constant (S041 R1)"),
    F("tau_S041", "s", "W**2*(rho_i*beta_sub + a_k*(rho_i - rho_vs)*W/D_v)/(rho_vs*d_0)", "relaxation time of S041 R2"),
    F("U_s", "1", "rho_v/rho_vs - 1", "supersaturation"),
    F("s_bar", "1", "Min(Max(lam_c*U_s, -s_cap), s_cap)", "clipped tilt (S049 S5)"),
    F("Q_fit", "1", "1 + q2*s_bar**2 + q4*s_bar**4 + q6*s_bar**6 + q8*s_bar**8", "fitted I(s)/I_W (S049 S5)"),
    F("tau_phi", "s", "tau_S041/Q_fit", "U-dependent relaxation time (S049 S5, S050 S2)"),
    F("sigma_v", "1", "Min(1, rho_v/(eps_v*rho_vs))", "vapor-availability factor (S039 S3)"),
    F("G_lim", "1/s", "(1/Max(sigma_v, sig_min) - 1)*Max(dphi, 0)", "growth limiter (S039 S3) with the floor sig_min (S072 S4)"),
    F("m_sh", "1", "ell_s/xi_g", "sharpening exponent (S049 S7)"),
    F("c_lo", "1", "Min(Max(psi_s, 0), 1/2)", "lower clamp of psi_s"),
    F("c_hi", "1", "Max(Min(psi_s, 1), 1/2)", "upper clamp of psi_s"),
    F("psi", "1", "(2*c_lo)**m_sh*(1 - (2 - 2*c_hi)**m_sh/2)", "sharpened wall indicator S_m(psi_s), product form (S071 S14)"),
    F("dpsi", "1", "m_sh*(2*c_lo)**(m_sh - 1)*(2 - 2*c_hi)**(m_sh - 1)", "derivative S_m'(psi_s), product form (S072 S2)"),
    F("w", "1", "delta_w + (1 - delta_w)*psi", "pore weight (S043, S050)"),
    F("eta_a", "1", "delta_a/100", "half-width of the corner rounding of the gas factor (S072 S3)"),
    F("r_lo", "1", "Min(Max(phi/eta_a, 0), 1)", "ramp at phi = 0 (S072 S3)"),
    F("r_hi", "1", "Min(Max((1 - phi)/eta_a, 0), 1)", "ramp at phi = 1 (S072 S3)"),
    F("P_lo", "1", "Min(Max(phi, 0), eta_a)**2/(2*eta_a) + Max(phi - eta_a, 0)", "integral of r_lo (S072 S3)"),
    F("P_hi", "1", "Min(Max(1 - phi, 0), eta_a)**2/(2*eta_a) + Max(1 - phi - eta_a, 0)", "integral of r_hi (S072 S3)"),
    F("c_gas", "1", "phi - P_lo + P_hi", "clamp of 1 - phi to [0, 1] with corners rounded over eta_a (S072 S3)"),
    F("a_g", "1", "delta_a + (1 - delta_a)*c_gas", "floored gas factor (S071 S1, corners rounded in S072 S3)"),
    F("da_g", "1", "-(1 - delta_a)*(r_lo + r_hi - 1)", "exact derivative d a_g/d phi (S072 S3)"),
    F("fp", "1", "2*phi*(1 - phi)*(1 - 2*phi)", "double-well derivative f'(phi) (S039)"),
    F("gp", "1", "30*phi**2*(1 - phi)**2", "tilt derivative g'(phi) (S039)"),
    F("k_th", "W/(m*K)", "w*phi*k_i + w*(1 - phi)*k_a + (1 - w)*k_r", "conductivity (S042, S050)"),
    F("C_vol", "J/(m^3*K)", "w*phi*rho_i*c_i + w*(1 - phi)*C_g + (1 - w)*rho_r*c_r", "volumetric heat capacity (S050)"),
    F("g_n", "1/m", "1/(1000*W)", "floor of |grad phi| in the anti-trapping normal (S072 S4)"),
    F("nphi", "1/m", "sqrt(grad_phi_x**2 + grad_phi_y**2 + grad_phi_z**2 + g_n**2)", "regularized |grad phi| (S072 S4)"),
    F("g_s", "1/m", "1/(1000*ell_s)", "floor of |grad psi_s| in the wetting term (S072 S4)"),
    F("ngrad_psi", "1/m", "dpsi*sqrt(grad_psi_s_x**2 + grad_psi_s_y**2 + grad_psi_s_z**2 + g_s**2)", "regularized |grad psi| = S_m'(psi_s)|grad psi_s| (S050 S3, S072 S4)"),
    F("a_at", "1", "sqrt(2)/2", "anti-trapping coefficient (S041 R3)"),
    F("J_at", "kg/(m*s)","sigma_v*a_at*W*(rho_i - rho_v)*dphi/nphi", "anti-trapping flux per unit grad phi (S039, S050)"),
    F("D_g", "m^2/s", "D_v*a_g", "gas-weighted diffusivity (S071 S2)"),
    # S071 diagnostics (not used by the equations)
    F("eps_mach", "1", "1/2**52", "double-precision machine epsilon 2.22e-16 (S071)"),
    F("D_v_hi", "m^2/s", "D_v0*((T_K0 + T_m)/T_K0)**n_D*p_atm/p_gas", "D_v at the top of the range"),
    F("ell_kmax", "m", "sqrt(2*pi*m_w/(k_B*(T_K0 + T_m)))*D_v_hi/alpha_cmin", "largest kinetic length (S071 S7)"),
    F("ln_ida", "1", "log(1/delta_a)", "ln(1/delta_a) (S071 S6)"),
    F("delta_a_hi", "1", "eps_leak*(ell_p - sqrt(2)*W*ln_ida)/(ell_p + 2*ell_kmax)", "upper bound on delta_a from the tail leak (S071 S7)"),
    F("rho_vs_lo", "kg/m^3", "m_w*p_unit*exp(b0 + b1/(T_K0 + T_lo_C) + b2*log((T_K0 + T_lo_C)/T_unit) + b3*(T_K0 + T_lo_C))/(k_B*(T_K0 + T_lo_C))", "rho_vs at the bottom of the range"),
    F("delta_a_lo", "1", "eps_mach*rho_i/rho_vs_lo", "lower bound on delta_a from storage round-off (S071 S8)"),
    F("ell_k", "m", "beta_sub*D_v", "local kinetic length"),
    F("r_leak", "1", "delta_a*(ell_p + 2*ell_k)/(ell_p - sqrt(2)*W*ln_ida)", "known limit: leak conductance of an ice slab of thickness ell_p relative to a gas gap (S071 S6)"),
    F("eps_rho", "1", "gamma_iv*m_w/(100*rho_i*k_B*T0K*R_ref)", "relative vapor-density accuracy target 0.01 d_0(T_0)/R_ref (S071 S9)"),
    F("f_th", "1", "(eps_chi/15)**(1/3)", "gas-factor threshold of the relaxed target (S071 S10)"),
    F("err_rho", "1", "eps_rho*Min(1, f_th/a_g)", "allowed relative rho_v error (S071 S10)"),
    F("ro_excess", "1", "eps_mach*rho_i/(eps_rho*rho_vs*f_th)", "known limit: storage round-off over the relaxed budget; above 1 below about 203 K, 4.3 at 193.15 K (S071 S10)"),
    F("f_s", "1", "M_0/(rho_i*V_p)", "initial water mass as an ice share of the pore volume (S071 S13)"),
    F("tau_acc", "s", "eps_m*rho_i*f_s/((1 - delta_a)*t_r*r_v*P_def)", "largest step for the accumulated mass defect (S071 S13)"),
    F("tau_ro", "s", "eps_mach*t_r/eps_m", "smallest step for accumulated round-off (S071 S13)"),
    F("tau_m", "s", "Max(tau_acc, tau_ro)", "derived time-step scale of the water-mass budget (S071 S13, Q1 option b)"),
    F("E_past", "1", "eps_m*tau_ro/tau_acc", "known limit: relative run mass defect when tau_acc < tau_ro (S071 S13)"),
    F("eta_ceil", "1", "m_w*p_unit*exp(b0 + b1/(T_K0 + T_m) + b2*log((T_K0 + T_m)/T_unit) + b3*(T_K0 + T_m))/(k_B*(T_K0 + T_m))*(51/50)/rho_i", "step-independent ceiling of the mass defect per moved ice mass (S071 S12)"),
    F("loss_area", "m", "(1 - delta_w)*xi_g/2", "known limit: initial ice volume lost per unit ice-grain contact area (S071 S15)"),
]

FLUX = "psi*(-D_g*(grad_rho_v_i + rho_v*grad_T_i/TK) + J_at*grad_phi_i)"
equations = {
    "psi_s": {"F0": "psi_s - pore_mask", "F1": "ell_s**2*grad_psi_s_i",
              "description": "smoothed pore indicator: psi_s - div(ell_s^2 grad psi_s) = pore_mask (S050 S1); time independent, natural or periodic boundary condition"},
    "dphi": {"F0": "dphi - phi_t",
             "description": "auxiliary field equal to d phi/dt (S031, S050 S3)"},
    "phi": {"F0": "w*tau_phi*(dphi + G_lim) + psi*fp - psi*lam_c*gp*U_s - sqrt(2)*W*cos(theta)*phi*(1 - phi)*ngrad_psi",
            "F1": "psi*W**2*grad_phi_i",
            "description": "ice phase field with wetting (S050 S3); not a conservation law"},
    "rho_v": {"F0": "-(w*(rho_i + da_g*rho_v)*phi_t + w*a_g*rho_v_t)",
              "F1": FLUX,
              "description": "water mass per unit volume: -d_t[w(rho_i phi + a_g rho_v)] - div(psi J) = 0 (S071 S2); F1 = psi J is the physical water flux [kg m^-2 s^-1]"},
    "T": {"F0": "-(C_vol*T_t + (T - temp0)*w*(rho_i*c_i - C_g)*phi_t + L_sub*w*(da_g*rho_v*phi_t + a_g*rho_v_t))",
          "F1": "-k_th*grad_T_i + L_sub*" + FLUX,
          "description": "energy per unit volume: -d_t[C (T - T_0) + L_sub w a_g rho_v] - div(-k grad T + L_sub psi J) = 0 (S071 S3); F1 is the physical energy flux [W m^-2]"},
}

fields = [
    {"name": "psi_s", "units": "1", "test_range": [0.6, 0.9],
     "description": "smoothed pore indicator, 1 in the pore, 0 deep in a grain; physical everywhere (S050 S1). Its map back from the fractions is ill-conditioned near 0 and 1 (known limit).",
     "grain_value": PSIS_MAP},
    {"name": "dphi", "units": "1/s", "test_range": [1e-06, 2e-06],
     "description": "d phi/dt as a field (S031); 0 inside grains; its initial value is only a starting guess",
     "grain_value": "0"},
    {"name": "phi", "units": "1", "test_range": [0.2, 0.8], "bounds": ["-1/10", "11/10"],
     "description": "ice phase field, 1 in ice, 0 in gas; 0 inside grains (no meaning there). Physically in [0, 1] (S050 S7); the bounds [-0.1, 1.1] only stop wild Newton steps, since a_g, the contract and the wetting term are defined for any phi.",
     "grain_value": "0"},
    {"name": "rho_v", "units": "kg/m^3", "test_range": [RHOVS0 + "*(499/500)", RHOVS0 + "*(501/500)"], "bounds": ["0", "rho_i"],
     "description": "vapor density per unit gas volume; frozen at its initial value inside grains (no meaning there, S050 S12); never negative (requirement 4.8)",
     "grain_value": "rho_v"},
    {"name": "T", "units": "K", "test_range": ["temp0 - 1/100", "temp0 + 1/100"], "bounds": ["1 - T_K0", "T_K0"],
     "description": "temperature in degrees C (solver convention), continuous through ice, gas and grain; the bounds keep T above 0 K. The model holds from T_lo_C to T_m.",
     "grain_value": "T"},
]

description = (
    "Pore-scale model of water ice in a granular regolith (S072): one-sided quantitative phase field for the ice (S031 choice) "
    "with Hertz-Knudsen kinetics and Gibbs-Thomson through tau_phi and lam_c (S041, S049), smoothed-and-sharpened grain indicator "
    "psi = S_m(psi_s) from pore_mask (S049, S050), wetting term (S046), exact water and energy conservation (S050, S071). "
    "Fields: psi_s, dphi, phi, rho_v, T. "
    "KNOWN LIMITS (sizes from S048, S049, S071 and S072): "
    "(1) alpha_c near 1e-3 at the 4.10 budget: the interface tilt lam_c U_i reaches 0.23 of the 0.5 fit range at 193 K; the U-dependent tau_phi leaves a speed error up to 2.3e-4 (S049 S5); beyond U_cap = s_cap/lam_c (0.0171 at 193 K, 0.0121 at 273 K) the clip leaves the fit range and the speed error grows (0.21 at s = 0.5 without the fit, S049 S3); ice thinner than 3.0 um leaks more than 1 percent of a gas gap (5.8 um at alpha_c = 1e-4, S071 S7). "
    "(2) Round-off excess below about 203 K: the storage round-off eps_mach rho_i exceeds the relaxed vapor budget eps_rho rho_vs f_th, by 4.3 times at 193.15 K (function ro_excess; local estimate without diffusive smoothing, S071 S10). "
    "(3) Tail leak through ice: r_leak = delta_a (ell_p + 2 ell_k)/(ell_p - sqrt(2) W ln(1/delta_a)), 4.2e-3 at ell_p = 10 um in the worst case (273.15 K, alpha_c = 1e-4); for ell_p << ell_k the allowed delta_a scales as eps_leak ell_p/(2 ell_k) (S071 S6-S7). "
    "(4) Initial-ice loss at ice-grain contacts: at most (1 - delta_w) xi_g/2 per unit contact area (function loss_area), 1.2 percent of a 5 um ice layer; it scales with xi_g (S071 S15). "
    "(5) The map psi_s = S_m^-1((f_i + f_g - delta_w)/(1 - delta_w)) in from_contract is ill-conditioned near psi_s = 0 and 1: error 2.8e-4 at psi_s = 0.9997, 3e-14 on 0.1 < psi_s < 0.9 (S071 S14); tests should not read psi_s back near walls. "
    "(6) Geometry limits of the resolution lengths at the value rule: gas layers thinner than ell_T = 22.5 um carry heat and temperature-gradient fluxes with more than 5 percent error; contact lengths below ell_c = 5.9 um, grains thinner than b_min = 2.1 um, ice radii below R_min = 0.85 um and grain radii below R_gmin = 2.5 um exceed their tolerances (S048 S13, S049 S10). A 0/1 pore_mask tilts grain walls by up to 11.5 degrees at ell_s (S049 S6); an anti-aliased (area-fraction) mask gives 0.36 degrees. "
    "(7) Mass-defect time step: with tau_acc < tau_ro the relative run mass defect is E_past = eps_m tau_ro/tau_acc, capped by eta_ceil of the moved ice (S071 S12-S13). "
    "(8) Regularizations of S072: corners of the gas-factor clamp rounded over eta_a = delta_a/100 (a_g changes by at most eta_a/2); sigma_v floored at sig_min = 1e-6 in G_lim, so at rho_v = 0 growth is slowed by 1e-6 rather than stopped; |grad phi| and |grad psi_s| floored at 1/(1000 W) and 1/(1000 ell_s) (S072 S3-S4). "
    "psi_s is assumed time independent (S050 S4): the storage terms carry no d_t psi_s, so the first step after a from_contract initial state may change the stored mass by the change of w."
)

model = {
    "name": "regolith_ice_pf",
    "description": description,
    "fields": fields,
    "aux": [{"name": "pore_mask", "units": "1", "default": 1,
             "description": "grain geometry: 1 in the pore space, 0 in a grain, at the mesh nodes; filtered by the psi_s equation (S050 S1)"}],
    "params": params,
    "functions": functions,
    "equations": equations,
    "to_contract": {
        "ice_fraction": W_INLINE + "*Min(Max(phi, 0), 1)",
        "gas_fraction": W_INLINE + "*(1 - Min(Max(phi, 0), 1))",
        "T": "T",
        "rho_v": "rho_v",
    },
    "from_contract": {
        "psi_s": PSIS_MAP,
        "dphi": "0",
        "phi": PHI_MAP,
        "rho_v": "rho_v",
        "T": "T",
    },
}
json.dump(model, open("model.json", "w"), indent=1)
print("written model.json; h_b = %.6e m, epl xi_g = %.6f, epl ell_s = %.6f" % (h_b, 5 / (2 * math.log(100 / 3)), math.sqrt(Rg / h_b)))
