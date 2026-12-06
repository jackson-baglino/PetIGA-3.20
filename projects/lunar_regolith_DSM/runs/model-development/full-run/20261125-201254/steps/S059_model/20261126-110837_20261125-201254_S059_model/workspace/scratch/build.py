"""Builds model.json from the S050 equation set (S038 laws, S041/S049 coefficients, S048/S049 bounds)."""
import json

P = []


def par(name, units, desc, **kw):
    d = {"name": name, "units": units, "description": desc}
    d.update(kw)
    P.append(d)


# ---- parameters.json values
pj = "parameters.json"
par("rho_i", "kg/m^3", f"density of ice ({pj} ice.rho_i)", value=919.0)
par("c_i", "J/(kg*K)", f"specific heat of ice ({pj} ice.c_i)", value=1960.0)
par("k_i", "W/(m*K)", f"thermal conductivity of ice ({pj} ice.k_i)", value=2.29)
par("k_a", "W/(m*K)", f"thermal conductivity of pore air ({pj} pore_gas_air.k_a)", value=0.02)
par("c_a", "J/(kg*K)", f"specific heat of air at constant pressure ({pj} pore_gas_air.c_a)", value=1044.0)
par("M_a", "kg/mol", f"molar mass of dry air ({pj} pore_gas_air.M_a)", value=0.0289644)
par("rho_r", "kg/m^3", f"density of the grains ({pj} regolith.rho_r)", value=2900.0)
par("c_r", "J/(kg*K)", f"specific heat of the grains ({pj} regolith.c_r)", value=840.0)
par("k_r", "W/(m*K)", f"thermal conductivity of the grains ({pj} regolith.k_r)", value=1.7)
par("L_sub", "J/kg", f"latent heat of sublimation ({pj} water_vapor_and_phase_change.L_sub)", value=2830000.0)
par("gamma_iv", "J/m^2", f"ice-vapor surface energy ({pj} water_vapor_and_phase_change.gamma_iv)", value=0.109)
par("m_w", "kg", f"mass of one water molecule ({pj} water_vapor_and_phase_change.m_w)", value=2.9915e-26)
par("k_B", "J/K", f"Boltzmann constant ({pj} constants.k_B)", value=1.380649e-23)
par("N_A", "1/mol", f"Avogadro constant ({pj} constants.N_A)", value=6.02214076e23)
par("p_gas", "Pa", f"pore gas pressure, air at 1 atm ({pj} conditions.pressure)", value=101325.0)
par("p_M", "Pa", f"reference pressure 1 atm of the Massman law (S038 S10); the number is {pj} conditions.pressure", value=101325.0)
# ---- unit constants and the Celsius offset
par("T_off", "K", "offset between degrees Celsius and kelvin (SI definition of the degree Celsius); also the Massman reference temperature 0 degC (S038 S10)", value=273.15)
par("p_unit", "Pa", "unit pressure that makes Murphy-Koop Eq. (7) dimensionally explicit (S038 S10)", value=1.0)
par("T_unit", "K", "unit temperature inside the logarithm of Murphy-Koop Eq. (7) (S038 S10)", value=1.0)
# ---- run conditions
par("temp0", "K", "run temperature in degrees C, supplied by the solver; also the energy reference T_0 (S038 T_ref, S039 T_0)", **{"from": "temp0"})
par("alpha_c", "1", "condensation coefficient, 1e-4 to 1 (run condition)", condition="alpha_c")
par("theta", "1", "Young contact angle of ice on the grain, measured through the ice, in radians, 20 to 160 degrees (run condition)", condition="theta")
# ---- literature
par("b0", "1", "Murphy and Koop 2005 Eq. (7) coefficient (S038 S10)", value=9.550426, source="S052:murphy_2005_322a-c001")
par("b1", "K", "Murphy and Koop 2005 Eq. (7) coefficient of 1/T (S038 S10)", value=-5723.265, source="S052:murphy_2005_322a-c001")
par("b2", "1", "Murphy and Koop 2005 Eq. (7) coefficient of ln T (S038 S10)", value=3.53068, source="S052:murphy_2005_322a-c001")
par("b3", "1/K", "Murphy and Koop 2005 Eq. (7) coefficient of T (S038 S10)", value=-0.00728332, source="S052:murphy_2005_322a-c001")
par("D_M", "m^2/s", "diffusivity of water vapor in air at 0 degC and 1 atm, Massman 1998: 0.2178 cm^2/s = 2.178e-5 m^2/s (S038 S10)", value=2.178e-05, source="S053:massman_1998_f7c2-c001")
par("n_D", "1", "temperature exponent of the Massman 1998 law (S038 S10)", value=1.81, source="S053:massman_1998_f7c2-c006")
# ---- derived constants (derivation steps)
par("a_k", "1", "thin-interface kinetic constant (S041 S9, R4)", value=0.5539003)
par("q_2", "1", "coefficient of s^2 in the fitted Q(s) (S049 S5)", value=1.9582)
par("q_4", "1", "coefficient of -s^4 in the fitted Q(s) (S049 S5)", value=7.5986)
par("q_6", "1", "coefficient of s^6 in the fitted Q(s) (S049 S5)", value=24.7965)
par("q_8", "1", "coefficient of -s^8 in the fitted Q(s) (S049 S5)", value=34.8477)
par("s_cap", "1", "clip of the tilt lam_c U and range of the Q fit (S049 S5, S050 S2)", value=0.5)
par("G_g", "1", "gas-gradient coefficient of the Gibbs-Thomson temperature offset (S042 S11)", value=3.361208)
par("m_ra", "1", "grain-air interface-resistance coefficient (S043 S13, S048 S5)", value=3.7532)
par("x_leak", "1", "leak root b/xi_g for a 1% leak after sharpening with m = 5.46 (S049 S9)", value=17.49)
par("C_Y", "1", "calibration constant of the Yu trend of the angle error (S048 S8)", value=0.585)
par("c_xi", "1", "mesh constant: xi_g >= c_xi h (S048 S2)", value=0.7129)
# ---- numerical constants (not lengths)
par("delta_w", "1", "storage-weight regularization (S043 S3); derived bound delta_w <= 1e-5 (S048 S11)", value=1e-06)
par("eps_v", "1", "threshold of the vapor positivity limiter (S039 S3, S050)", value=0.001)
par("eps_fl", "1", "floor of rho_v in the growth limiter, as a fraction of eps_v rho_vs (model-file step; see answer)", value=1e-06)
par("g_fl", "1", "floor of |grad phi| and |grad psi_s| in units of 1/W and 1/ell_s (model-file step; S050 neglected list: floor << 1/W)", value=0.0001)
# ---- tolerances and geometry scales of the bounds (S048/S049)
par("eps_chi", "1", "tolerance (W chi)^2 of Gibbs-Thomson (S048 A5)", value=0.04)
par("eps_q", "1", "heat-flux tolerance (S048 A5)", value=0.05)
par("eps_c", "1", "contact-foot tolerance (S048 A5)", value=0.1)
par("eps_th", "1", "contact-angle tolerance, 2 degrees in radians (S048 A5)", value=0.03490658503988659)
par("eps_kap", "1", "tolerance kappa_g xi_g on grain curvature (S049 A5)", value=0.05)
par("R_min", "m", "smallest ice radius of curvature represented; S049 S10 needs >= 0.83 um at the value rule", value=1e-06)
par("R_cap", "m", "radius of the smallest ice cap in a contact-angle test, chi_c = 1/R_cap (S048 S13)", value=5e-06)
par("ell_T", "m", "thinnest gas layer carrying a heat flux; S049 S10 needs >= 22.2 um at the value rule", value=2.25e-05)
par("ell_c", "m", "shortest ice-grain contact length represented; S049 S10 needs >= 5.8 um", value=6e-06)
par("b_min", "m", "thinnest grain, 5 um (brief section 2; S048 S5)", value=5e-06)
par("R_gmin", "m", "smallest grain radius, 1/kappa_gmax = 2.5 um (S049 A5)", value=2.5e-06)
par("ell_p", "m", "diffusion distance between ice surfaces in the sample (S048 A5)", value=1e-05)
par("dT_s", "K", "temperature difference across the 4.10 sample (brief section 2; S048 A5)", value=1.0)
par("L_x", "m", "length of the 4.10 sample (brief 4.10)", value=9e-05)
par("L_y", "m", "height of the 4.10 sample (brief 4.10)", value=4.8e-05)
par("N_u", "1", "unknowns allowed in the 4.10 run: 8 processes x 100000 (brief 4.10)", value=800000.0)
par("N_f", "1", "unknowns per node: five fields (S048 A4)", value=5.0)

# ---- value rule (S048 S12, S049 S9)
H = "((L_x + L_y) + sqrt((L_x + L_y)**2 + (N_u/N_f - 4)*L_x*L_y))/(N_u/N_f - 4)"
WC = f"({H})"
XIC = f"(c_xi*{WC})"
ELLC = f"sqrt({WC}*R_gmin)"
TK0 = "(temp0 + T_off)"
d0_0 = f"(gamma_iv*m_w/(rho_i*k_B*{TK0}))"
gamT = f"(-b1/{TK0}**2 + b2/{TK0} + b3 - 1/{TK0})"
lk0 = f"(sqrt(2*pi*m_w/(k_B*{TK0}))/alpha_c*D_M*(p_M/p_gas)*({TK0}/T_off)**n_D)"
Ui0 = f"({gamT}*(dT_s*ell_p/L_x)/2*{lk0}/({lk0} + ell_p))"
Jk = "(log(k_i/k_a)/sqrt(2))"
W_hi = (f"Min(sqrt(eps_chi)*R_min, 3*sqrt(2)*s_cap*{d0_0}/{Ui0}, "
        f"eps_q*ell_T/(2*{Jk}*(1 - k_a/k_i)), eps_q*ell_T/(2*G_g))")
Xfoot = f"(eps_c*ell_c*sin(theta) - log(2)/sqrt(2)*{WC})"
xi_lo = f"log(2)/2*(pi**2/6 - 1)*cos(theta)**2*{WC}**2/(R_cap*eps_th*sin(theta))"
xi_hi = (f"Min(eps_q*ell_T/(2*m_ra), b_min/x_leak, {Xfoot}/Max(Abs(cos(theta)), {Xfoot}/({ELLC})), "
         f"eps_th*sin(theta)*ell_c/C_Y, eps_kap*R_gmin, {ELLC})")

par("W", "m", "width of the diffuse ice-gas interface (numerical length, S039, S041, S048, S049)",
    resolution={"bounds": [0, W_hi], "choice": WC, "elements_per_length": 1,
                "derived_in": ["S048", "S049"]})
par("xi_g", "m", "width of the sharpened wall indicator psi (numerical length, S043, S048, S049)",
    resolution={"bounds": [xi_lo, xi_hi], "choice": XIC, "elements_per_length": 0.7129,
                "derived_in": ["S043", "S046", "S047", "S048", "S049"]})
par("ell_s", "m", "smoothing length of the pore indicator psi_s (numerical length, S049 S7-S9)",
    resolution={"bounds": [XIC, ELLC], "choice": ELLC, "elements_per_length": 3.89,
                "derived_in": ["S049", "S050"]})

F = []


def fn(name, units, expr, desc):
    F.append({"name": name, "units": units, "expr": expr, "description": desc})


fn("TK", "K", "T + T_off", "absolute temperature from the solver's degrees C")
fn("T0K", "K", "temp0 + T_off", "absolute energy reference temperature T_0")
fn("m_sh", "1", "ell_s/xi_g", "sharpening exponent m (S049 S7, S050 S1)")
fn("a_lo", "1", "Min(Max(psi_s, 0), 1/2)", "lower clamp of psi_s in S_m (S050 S1)")
fn("a_hi", "1", "Max(Min(psi_s, 1), 1/2)", "upper clamp of psi_s in S_m (S050 S1)")
fn("psi", "1", "(2*a_lo)**m_sh/2 - (2 - 2*a_hi)**m_sh/2 + 1/2", "sharpened wall indicator S_m(psi_s) (S050 S1)")
fn("dpsi", "1", "m_sh*(2*a_lo)**(m_sh - 1) + m_sh*(2 - 2*a_hi)**(m_sh - 1) - m_sh", "S_m'(psi_s), so that grad psi = dpsi grad psi_s")
fn("w", "1", "delta_w + (1 - delta_w)*psi", "storage weight (S043 S3)")
fn("rho_vs", "kg/m^3", "m_w*p_unit*exp(b0 + b1/TK + b2*log(TK/T_unit) + b3*TK)/(k_B*TK)", "saturation vapor density over flat ice, Murphy-Koop Eq. (7) and the ideal gas law (S038 S10)")
fn("D_v", "m^2/s", "D_M*(p_M/p_gas)*(TK/T_off)**n_D", "diffusivity of vapor in air, Massman 1998 (S038 S10)")
fn("d0", "m", "gamma_iv*m_w/(rho_i*k_B*TK)", "capillary length at the local temperature")
fn("beta_sub", "s/m", "sqrt(2*pi*m_w/(k_B*TK))/alpha_c", "Hertz-Knudsen coefficient at the local temperature")
fn("lam_c", "1", "sqrt(2)*W/(6*d0)", "coupling constant (S041 S11)")
fn("tau41", "s", "W**2/(rho_vs*d0)*(rho_i*beta_sub + a_k*(rho_i - rho_vs)*W/D_v)", "relaxation time of S041 S12")
fn("U", "1", "rho_v/rho_vs - 1", "supersaturation")
fn("s_bar", "1", "Min(Max(lam_c*U, -s_cap), s_cap)", "clipped tilt (S049 S5)")
fn("Qfit", "1", "1 + q_2*s_bar**2 - q_4*s_bar**4 + q_6*s_bar**6 - q_8*s_bar**8", "fitted Q(s) (S049 S5)")
fn("tau_phi", "s", "tau41/Qfit", "U-dependent relaxation time (S050 S2)")
fn("sigma_v", "1", "Min(1, rho_v/(eps_v*rho_vs))", "vapor-availability factor (S039 S3)")
fn("G_lim", "1/s", "Max(0, eps_v*rho_vs - rho_v)/Max(rho_v, eps_fl*eps_v*rho_vs)*Max(phidot, 0)", "growth limiter (S039 S3) with a floor on rho_v in kg/m^3")
fn("fprime", "1", "2*phi*(1 - phi)*(1 - 2*phi)", "f'(phi) of the double well (S039 S1)")
fn("gprime", "1", "30*phi**2*(1 - phi)**2", "g'(phi) of the tilt (S039 S1)")
fn("m_wat", "kg/m^3", "rho_i*phi + (1 - phi)*rho_v", "water per unit pore volume (S039 S4)")
fn("C_g", "J/(m^3*K)", "p_gas*M_a*c_a/(N_A*k_B*T0K)", "volumetric heat capacity of pore air at T_0 (S038 S10)")
fn("C_vol", "J/(m^3*K)", "w*phi*rho_i*c_i + w*(1 - phi)*C_g + (1 - w)*rho_r*c_r", "volumetric heat capacity (S043 S3, S050)")
fn("k_vol", "W/(m*K)", "w*phi*k_i + w*(1 - phi)*k_a + (1 - w)*k_r", "conductivity (S043 S3, S050)")
fn("D_g", "m^2/(s*K)", "D_v*(1 - phi)/TK", "prefactor of the mole-fraction diffusive flux (S039 S4)")
fn("A_at", "kg/(m^2*s)", "sigma_v*W*(rho_i - rho_v)*phidot/sqrt(2)", "anti-trapping amplitude, a_at = 1/sqrt(2) (S041 S6)")

GPHI = "sqrt(grad_phi_x**2 + grad_phi_y**2 + grad_phi_z**2 + (g_fl/W)**2)"
GPSI = "(sqrt(grad_psi_s_x**2 + grad_psi_s_y**2 + grad_psi_s_z**2 + (g_fl/ell_s)**2) - g_fl/ell_s)"
DWT = "((1 - delta_w)*dpsi*psi_s_t)"
J = f"(-D_g*(TK*grad_rho_v_i + rho_v*grad_T_i) + A_at*grad_phi_i/{GPHI})"

EQ = {
    "psi_s": {"F0": "psi_s - pore_mask", "F1": "ell_s**2*grad_psi_s_i",
              "description": "S050 S1: psi_s - div(ell_s^2 grad psi_s) = pore_mask"},
    "phidot": {"F0": "phidot - phi_t", "description": "S050 R_phi_t: the field phidot equals the time derivative of phi"},
    "phi": {"F0": ("w*tau_phi*(phidot + G_lim) + psi*fprime - psi*lam_c*gprime*U"
                   f" - sqrt(2)*W*cos(theta)*phi*(1 - phi)*dpsi*{GPSI}"),
            "F1": "psi*W**2*grad_phi_i",
            "description": "S050 S3: wetted phase-field equation (not a conservation law)"},
    "rho_v": {"F0": f"-(w*((1 - phi)*rho_v_t + (rho_i - rho_v)*phi_t) + m_wat*{DWT})",
              "F1": f"psi*{J}",
              "description": "S050 S4: water mass per unit volume; F1 is the physical water flux psi J [kg m^-2 s^-1]"},
    "T": {"F0": (f"-(C_vol*T_t + (T - temp0)*({DWT}*(phi*rho_i*c_i + (1 - phi)*C_g - rho_r*c_r) + w*(rho_i*c_i - C_g)*phi_t)"
                 f" + L_sub*({DWT}*(1 - phi)*rho_v + w*((1 - phi)*rho_v_t - rho_v*phi_t)))"),
          "F1": f"-k_vol*grad_T_i + L_sub*psi*{J}",
          "description": "S050 S5: energy per unit volume relative to ice at T_0; F1 is the physical energy flux -k grad T + L_sub psi J [W m^-2]"},
}

PSI_P = "((2*Min(Max(psi_s, 0), 1/2))**(ell_s/xi_g)/2 - (2 - 2*Max(Min(psi_s, 1), 1/2))**(ell_s/xi_g)/2 + 1/2)"
WP = f"(delta_w + (1 - delta_w)*{PSI_P})"
RVS0 = f"(m_w*p_unit*exp(b0 + b1/{TK0} + b2*log({TK0}/T_unit) + b3*{TK0})/(k_B*{TK0}))"
PW = "((ice_fraction + gas_fraction - delta_w)/(1 - delta_w))"

model = {
    "name": "ice_pore_pf",
    "description": ("Pore-scale phase-field model of ice, vapor and heat in a granular regolith (S050 equation set). "
                    "Fields: psi_s smoothed pore indicator; phidot = d(phi)/dt; phi ice phase field; rho_v vapor density "
                    "per gas volume; T temperature in degrees C. Water and energy equations are -d_t(storage) - div(flux) = 0, "
                    "so F1 is the physical flux. Literature laws: Murphy and Koop 2005 Eq. (7) and Massman 1998 (S038 S10)."),
    "fields": [
        {"name": "psi_s", "units": "1", "test_range": [0.6, 0.95],
         "description": "smoothed pore indicator (S050 S1); time independent; natural or periodic boundary; not bounded (overshoots are clamped in psi)"},
        {"name": "phidot", "units": "1/s", "test_range": [1e-07, 1e-06],
         "description": "auxiliary field equal to d(phi)/dt (S039); needed because F1 may not hold time derivatives; 0 inside grains"},
        {"name": "phi", "units": "1", "test_range": [0.2, 0.8], "bounds": [0, 1], "grain_value": 0,
         "description": "ice phase field: 1 in ice, 0 in gas, within the pore (S039); 0 inside grains"},
        {"name": "rho_v", "units": "kg/m^3", "test_range": [f"{RVS0}*(1 - 1/5000)", f"{RVS0}*(1 + 1/5000)"],
         "bounds": [0, "rho_i"],
         "description": "vapor density per unit gas volume; never negative (requirement 4.8)"},
        {"name": "T", "units": "K", "test_range": ["temp0 - dT_s/1000", "temp0 + dT_s/1000"], "bounds": ["-T_off", "T_off"],
         "description": "temperature in degrees C, one field through ice, gas and grain; the lower bound is absolute zero, the upper bound is not physical"},
    ],
    "aux": [{"name": "pore_mask", "units": "1", "default": 1,
             "description": "grain geometry: 1 in the pore space, 0 in a grain; enters only as the source of the psi_s equation"}],
    "params": P,
    "functions": F,
    "equations": EQ,
    "to_contract": {
        "ice_fraction": f"{WP}*phi",
        "gas_fraction": f"{WP}*(1 - phi)",
        "T": "T",
        "rho_v": "rho_v",
    },
    "from_contract": {
        "psi_s": f"(2*Min(Max({PW}, 0), 1/2))**(xi_g/ell_s)/2 - (2 - 2*Max(Min({PW}, 1), 1/2))**(xi_g/ell_s)/2 + 1/2",
        "phidot": "0",
        "phi": "ice_fraction/(ice_fraction + gas_fraction)",
        "rho_v": "rho_v",
        "T": "T",
    },
}

with open("model.json", "w") as f:
    json.dump(model, f, indent=1)
print("wrote model.json:", len(P), "params,", len(F), "functions")
