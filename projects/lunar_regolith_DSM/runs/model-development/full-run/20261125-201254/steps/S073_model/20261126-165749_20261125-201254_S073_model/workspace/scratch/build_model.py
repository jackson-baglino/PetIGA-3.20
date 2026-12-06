"""Build model.json (S073) from the S050 equation set with the S071 changes."""
import json, math
from scipy.special import gamma as Gam
from scipy.optimize import brentq

# ---------------------------------------------------------------- numbers that are computed here
h_b = 1.6562e-7                      # ledger answer to S072
delta_g = h_b / 2                    # S049 A5: delta_g = half the input voxel
R_g = 3.4e-6                         # smallest grain radius admitted (S049 S10 R12 at xi_g = h_b: 3.31 um, rounded up)
kappa_gmax = 1.0 / R_g
ell_s_choice = math.sqrt(2 * delta_g / kappa_gmax)
epl_s = ell_s_choice / h_b
m_val = ell_s_choice / h_b           # m = ell_s / xi_g at xi_g = h_b
eps_leak = 0.01


def leak_ratio(x, m):
    Bm = math.sqrt(math.pi) * Gam(m / 2) / Gam((m + 1) / 2)
    return (x / m) * 2 ** (m - 1) * math.exp(-x / 2) / Bm


x_leak = brentq(lambda x: leak_ratio(x, m_val) - eps_leak, 2 * m_val, 200.0)

# ---------------------------------------------------------------- expression pieces (inline, not helpers)
TK = "(T + T_K0)"
SP = "m_sh*(2*Max(0, Min(psi_s, 1 - psi_s)))**(m_sh - 1)"          # S_m'(psi_s), step S4
GPSI = "sqrt(grad_psi_s_x**2 + grad_psi_s_y**2 + grad_psi_s_z**2 + (eps_n/ell_s)**2)"
GPHI = "sqrt(grad_phi_x**2 + grad_phi_y**2 + grad_phi_z**2 + (eps_n/W)**2)"
SSH_INLINE = "((2*Min(Max(psi_s, 0), 1/2))**(ell_s/xi_g)*(1 - (2 - 2*Max(Min(psi_s, 1), 1/2))**(ell_s/xi_g)/2))"
W_INLINE = f"(delta_w + (1 - delta_w)*{SSH_INLINE})"
RVS0 = ("(m_w*p_unit/(k_B*(temp0 + T_K0))*exp(b_0 + b_1/(temp0 + T_K0) + b_2*log((temp0 + T_K0)/T_unit) "
        "+ b_3*(temp0 + T_K0)))")


def J(i):
    return (f"(-D_v*a_g*(grad_rho_v_{i} + rho_v*grad_T_{i}/{TK}) "
            f"+ sigma_v*a_at*W*(rho_i - rho_v)*phidot*grad_phi_{i}/{GPHI})")


def P(name, units, desc, **kw):
    d = {"name": name, "units": units, "description": desc}
    d.update(kw)
    return d


PJ = "parameters.json"
params = [
    # run conditions and temperature
    P("temp0", "K", "run temperature in degrees C (solver); energy reference T_0 of S050 (Source: S050 symbol T_0)", **{"from": "temp0"}),
    P("alpha_c", "1", "condensation coefficient, run condition 1e-4 to 1 (parameters.json conditions)", condition="alpha_c"),
    P("theta", "1", "Young contact angle through the ice in radians, run condition 20 to 160 degrees (parameters.json conditions)", condition="theta"),
    P("T_K0", "K", "Celsius offset 273.15 K, by definition of the Celsius scale (ledger answer S072)", value=273.15),
    P("T_lo_C", "K", "lowest temperature of the brief, degrees C (Source: parameters.json conditions.temperature)", value=-80.0),
    P("T_hi_C", "K", "highest temperature of the brief, degrees C (Source: parameters.json conditions.temperature)", value=0.0),
    P("alpha_cmin", "1", "smallest condensation coefficient of the brief (Source: parameters.json conditions.condensation_coefficient)", value=0.0001),
    P("p_gas", "Pa", "pore gas pressure, 1 atm (Source: parameters.json conditions.pressure)", value=101325.0),
    # materials (parameters.json)
    P("rho_i", "kg/m^3", "ice density (Source: parameters.json ice.rho_i)", value=919.0),
    P("k_i", "W/(m*K)", "ice conductivity (Source: parameters.json ice.k_i)", value=2.29),
    P("c_i", "J/(kg*K)", "ice specific heat (Source: parameters.json ice.c_i)", value=1960.0),
    P("k_a", "W/(m*K)", "air conductivity (Source: parameters.json pore_gas_air.k_a)", value=0.02),
    P("c_a", "J/(kg*K)", "air specific heat (Source: parameters.json pore_gas_air.c_a)", value=1044.0),
    P("M_a", "kg/mol", "molar mass of dry air (Source: parameters.json pore_gas_air.M_a)", value=0.0289644),
    P("rho_r", "kg/m^3", "grain density (Source: parameters.json regolith.rho_r)", value=2900.0),
    P("k_r", "W/(m*K)", "grain conductivity (Source: parameters.json regolith.k_r)", value=1.7),
    P("c_r", "J/(kg*K)", "grain specific heat (Source: parameters.json regolith.c_r)", value=840.0),
    P("L_sub", "J/kg", "latent heat of sublimation (Source: parameters.json water_vapor_and_phase_change.L_sub)", value=2830000.0),
    P("gamma_iv", "J/m^2", "ice-vapor surface energy (Source: parameters.json water_vapor_and_phase_change.gamma_iv)", value=0.109),
    P("m_w", "kg", "mass of a water molecule (Source: parameters.json water_vapor_and_phase_change.m_w)", value=2.9915e-26),
    P("k_B", "J/K", "Boltzmann constant (Source: parameters.json constants.k_B)", value=1.380649e-23),
    P("N_A", "1/mol", "Avogadro constant (Source: parameters.json constants.N_A)", value=6.02214076e23),
    # literature
    P("b_0", "1", "Murphy-Koop 2005 Eq. (7) constant term", value=9.550426, source="S061:murphy_2005_322a-c001"),
    P("b_1", "K", "Murphy-Koop 2005 Eq. (7) coefficient of 1/T", value=-5723.265, source="S061:murphy_2005_322a-c001"),
    P("b_2", "1", "Murphy-Koop 2005 Eq. (7) coefficient of ln T", value=3.53068, source="S061:murphy_2005_322a-c001"),
    P("b_3", "1/K", "Murphy-Koop 2005 Eq. (7) coefficient of T", value=-0.00728332, source="S061:murphy_2005_322a-c001"),
    P("p_unit", "Pa", "unit pressure of Murphy-Koop Eq. (7), p in Pa (Source: derived, S038 step S10, symbol p_unit)", value=1.0),
    P("T_unit", "K", "unit temperature inside the logarithm of Murphy-Koop Eq. (7) (Source: derived, S038 step S10, symbol T_unit)", value=1.0),
    P("D_M", "m^2/s", "Massman 1998 D(0,1) for water vapor in air, 0.2178 cm^2/s = 2.178e-5 m^2/s at 0 C and 1 atm", value=2.178e-05, source="S060:massman_1998_f7c2-c007"),
    P("T_M", "K", "reference temperature T0 = 273.15 K of the Massman law", value=273.15, source="S060:massman_1998_f7c2-c001"),
    P("n_D", "1", "temperature exponent 1.81 of the Massman law", value=1.81, source="S060:massman_1998_f7c2-c005"),
    # derived coefficients of the phase-field model
    P("I_W", "1", "solvability integral sqrt(2)/6, so lam_c = sqrt(2) W/(6 d_0) = I_W W/d_0 (Source: derived, S041 steps S8 and S11)", value=math.sqrt(2) / 6),
    P("a_at", "1", "anti-trapping coefficient 1/sqrt(2) (Source: derived, S041 relation R3)", value=1 / math.sqrt(2)),
    P("a_k", "1", "thin-interface kinetic constant F_hat - K_hat (Source: derived, S041 relation R4)", value=0.5539003),
    P("g_c", "1", "coefficient of the tilt derivative g'(phi) = g_c phi^2 (1-phi)^2 (Source: derived, S039 step S1, g = phi^3 (10 - 15 phi + 6 phi^2))", value=30.0),
    P("q_2", "1", "Q(s) fit coefficient of s^2 (Source: derived, S049 step S5)", value=1.9582),
    P("q_4", "1", "Q(s) fit coefficient of s^4 (Source: derived, S049 step S5)", value=-7.5986),
    P("q_6", "1", "Q(s) fit coefficient of s^6 (Source: derived, S049 step S5)", value=24.7965),
    P("q_8", "1", "Q(s) fit coefficient of s^8 (Source: derived, S049 step S5)", value=-34.8477),
    P("s_cap", "1", "clip of the tilt and range of the Q fit (Source: derived, S049 step S5 and A5)", value=0.5),
    P("eps_v", "1", "positivity-limiter threshold (Source: derived, S039 symbol eps_v, value 1e-3)", value=0.001),
    P("delta_w", "1", "storage-weight floor (Source: derived, S048 step S11 and S050 symbol delta_w, value 1e-6)", value=1e-06),
    P("delta_a", "1", "floor of the gas factor a_g (Source: derived, S071 step S1, value 1e-5)", value=1e-05),
    P("eps_n", "1", "gradient floor: |grad phi| uses (eps_n/W)^2 and |grad psi_s| uses (eps_n/ell_s)^2 (Source: derived choice, S050 neglected-effects item 'Regularization of |grad phi| in J_at and of |grad psi| in the wetting term', a floor eps << 1/W left to the model step; this step S6)", value=0.001),
    # resolution lengths and the quantities in their bounds
    P("h_b", "m", "mesh spacing of the 4.10 budget, 0.16562 um (Source: derived, S048 step S12 budget; value from the ledger answer to S072)", value=h_b),
    P("c_W", "1", "mesh-rule factor W >= c_W h (Source: derived, S048 step S2)", value=1.0),
    P("eps_chi", "1", "allowed (W chi)^2 thin-interface error (Source: derived, S048 A5 and step S3)", value=0.04),
    P("R_min", "m", "smallest ice radius of curvature represented (Source: derived, S048 symbol R_min)", value=2.5e-06),
    P("s_lam", "1", "largest allowed interface tilt lam_c U_i, equal to s_cap with the U-dependent tau_phi (Source: derived, S049 step S5)", value=0.5),
    P("U_imax", "1", "largest interface supersaturation expected in the 4.10 sample (Source: derived, S049 step S10)", value=0.008),
    P("eps_q", "1", "allowed relative heat or vapor flux error across a gas layer (Source: derived, S048 A5)", value=0.05),
    P("ell_T", "m", "thinnest gas layer carrying a test flux (Source: derived, S049 step S12 check value 25 um; known geometry limit, this step S12)", value=2.5e-05),
    P("J_k", "1", "jump coefficient ln(k_i/k_a)/sqrt(2) (Source: derived, S042 relation R3)", value=3.352092604),
    P("G_g", "1", "gas-gradient coefficient of the Gibbs-Thomson temperature offset (Source: derived, S042 relation R6)", value=3.361208),
    P("m_ra", "1", "grain-air interface-resistance coefficient (Source: derived, S043, used in S048 step S5)", value=3.7532),
    P("b_min", "m", "thinnest grain, grain neck or pore throat (Source: derived, S048 symbol b_min)", value=5e-06),
    P("x_leak", "1", "leak root of (x/m) 2^(m-1) exp(-x/2)/B_m = eps_leak at m = ell_s/xi_g of the choices and eps_leak = 0.01 (Source: derived, S049 step S9 law; root computed in this step S12)", value=round(x_leak, 6)),
    P("eps_c", "1", "allowed relative error of an ice-grain contact length (Source: derived, S048 A5)", value=0.1),
    P("ell_c", "m", "smallest ice-grain contact length represented: S049 step S10 R10 solved at xi_g = h_b, theta = 20 deg gives 8.11 um, rounded up (Source: derived, this step S12; known geometry limit)", value=8.2e-06),
    P("F_hat", "1", "extrapolation integral (sqrt(2)/2) ln 2 in the foot bound (Source: derived, S041 step S7)", value=0.4901291),
    P("C_ex", "1", "coefficient of the excess-length angle bound (Source: derived, S048 step S7)", value=0.2235172),
    P("chi_c", "1/m", "ice-surface curvature at a contact line (Source: derived, S048 symbol chi_c)", value=200000.0),
    P("eps_th", "1", "allowed contact-angle error, 2 degrees in radians (Source: derived, S048 A5)", value=2 * math.pi / 180),
    P("C_Y", "1", "Yu-trend angle-error coefficient (Source: derived, S048 step S8)", value=0.5848),
    P("eps_kg", "1", "allowed relative wall-curvature correction xi_g kappa_g (Source: derived, S049 A5)", value=0.05),
    P("kappa_gmax", "1/m", "largest grain-surface curvature admitted, 1/(3.4 um): S049 step S10 R12 solved at xi_g = h_b gives 1/(3.31 um), rounded (Source: derived, this step S12; known geometry limit: grains at least 6.8 um across)", value=kappa_gmax),
    P("delta_g", "m", "allowed wall shift from smoothing, half the input voxel h_b/2 (Source: derived, S049 A5)", value=delta_g),
    P("h_vox", "m", "staircase step of pore_mask: 0 for an area-fraction (anti-aliased) mask (Source: derived, S049 step S12 check; a 0/1 mask is a known limit, S049 Q)", value=0.0),
    P("A_st", "1", "coefficient of the staircase wall-tilt fit (Source: derived, S049 step S6)", value=0.5054),
    P("b_st", "1", "exponent of the staircase wall-tilt fit (Source: derived, S049 step S6)", value=0.6801),
    P("eps_s", "1", "allowed wall-tilt error from the staircase, 2 degrees in radians (Source: derived, S049 A5)", value=2 * math.pi / 180),
    # run statistics (S071 defaults)
    P("eps_m", "1", "allowed relative water-mass error over a run (Source: derived run statistic, S071 step S13 default)", value=1e-06),
    P("t_r", "s", "simulated duration of a run (Source: derived run statistic, S071 step S13 default)", value=100000.0),
    P("r_v", "kg/(m^3*s)", "largest |d rho_v/dt| in the run (Source: derived run statistic, S071 step S12 default)", value=1e-10),
    P("P_def", "1/s", "pore-averaged phase-change rate (Source: derived run statistic, S071 step S12 default)", value=0.0001),
    P("f_s", "1", "initial water mass as an ice share of the pore volume M_0/(rho_i V_p) (Source: derived run statistic, S071 step S13 default)", value=0.36),
    P("eps_mach", "1", "double-precision unit round-off 2.220446e-16 (Source: derived, S071 step S8)", value=2.220446049250313e-16),
    P("rho_vmax", "kg/m^3", "largest vapor density in the run (Source: derived run statistic, S071 step S12 default)", value=6.3e-07),
    P("R_ref", "m", "largest ice radius whose Gibbs-Thomson shift is resolved (Source: derived, S071 step S9)", value=2.4e-05),
    P("eps_GT", "1", "resolved share of the Gibbs-Thomson shift, 1% (Source: derived, S071 step S9)", value=0.01),
]

res = []
res.append(P("W", "m", "ice-gas interface width (numerical length, S039/S048)", resolution={
    "bounds": ["c_W*h_b",
               "Min(Min(sqrt(eps_chi)*R_min, s_lam*gamma_iv*m_w/(I_W*rho_i*k_B*(T_hi_C + T_K0)*U_imax)), "
               "Min(eps_q*ell_T/(2*J_k*(1 - k_a/k_i)), eps_q*ell_T/(2*G_g)))"],
    "choice": "c_W*h_b",
    "elements_per_length": 1,
    "derived_in": ["S048.S2", "S048.S3", "S048.S4", "S049.S5", "S049.S10", "S073.S12"]}))
res.append(P("xi_g", "m", "width of the sharpened grain-wall indicator psi = S_sh(psi_s) (numerical length, S043/S048)", resolution={
    "bounds": ["Max(h_b, C_ex*cos(theta)**2*(c_W*h_b)**2*chi_c/(eps_th*sin(theta)))",
               "Min(Min(Min(eps_q*ell_T/(2*m_ra), b_min/x_leak), Min((eps_c*ell_c*sin(theta) - F_hat*c_W*h_b)/Abs(cos(theta)), "
               "eps_th*sin(theta)*ell_c/C_Y)), Min(eps_kg/kappa_gmax, sqrt(2*delta_g/kappa_gmax)))"],
    "choice": "h_b",
    "elements_per_length": 1,
    "derived_in": ["S048.S2", "S048.S5", "S048.S6", "S048.S7", "S048.S8", "S049.S9", "S049.S10", "S073.S12"]}))
res.append(P("ell_s", "m", "smoothing length of psi_s, which filters pore_mask (numerical length, S049)", resolution={
    "bounds": ["Max(h_b, h_vox*(A_st/eps_s)**(1/b_st))", "sqrt(2*delta_g/kappa_gmax)"],
    "choice": "sqrt(2*delta_g/kappa_gmax)",
    "elements_per_length": round(epl_s, 6),
    "derived_in": ["S049.S6", "S049.S8", "S049.S9", "S049.S10", "S073.S12"]}))
params += res

F = lambda n, e, u, d: {"name": n, "expr": e, "units": u, "description": d}
functions = [
    F("rho_vs", f"m_w*p_unit/(k_B*{TK})*exp(b_0 + b_1/{TK} + b_2*log({TK}/T_unit) + b_3*{TK})", "kg/m^3",
      "saturation vapor density over flat ice m_w p_ice(T)/(k_B T), Murphy-Koop Eq. (7) (S038 S10)"),
    F("D_v", f"D_M*({TK}/T_M)**n_D", "m^2/s", "vapor diffusivity in air at 1 atm, Massman 1998 (S038 S10, S071 A3)"),
    F("d_0", f"gamma_iv*m_w/(rho_i*k_B*{TK})", "m", "capillary length (parameters.json relation; S041)"),
    F("beta_sub", f"sqrt(2*pi*m_w/(k_B*{TK}))/alpha_c", "s/m", "Hertz-Knudsen coefficient (parameters.json relation; S041)"),
    F("C_g", "p_gas*M_a*c_a/(N_A*k_B*(temp0 + T_K0))", "J/(m^3*K)", "volumetric heat capacity of pore air at T_0 (S038 S10, S050)"),
    F("m_sh", "ell_s/xi_g", "1", "sharpening exponent (S050 relation R_m^sh)"),
    F("S_sh", "(2*Min(Max(psi_s, 0), 1/2))**m_sh*(1 - (2 - 2*Max(Min(psi_s, 1), 1/2))**m_sh/2)", "1",
      "sharpened wall indicator psi = S_m(psi_s), product form (S071 S14 = S050 S1)"),
    F("w_wt", "delta_w + (1 - delta_w)*S_sh", "1", "pore weight w (S050)"),
    F("a_g", "delta_a + (1 - delta_a)*Min(Max(1 - phi, 0), 1)", "1", "floored, clamped gas factor (S071 S1)"),
    F("U", "rho_v/rho_vs - 1", "1", "supersaturation (S050)"),
    F("sigma_v", "Min(1, rho_v/(eps_v*rho_vs))", "1", "vapor-availability factor (S039, S050)"),
    F("G_lim", "Max(0, eps_v*rho_vs/rho_v - 1)*(phidot + Abs(phidot))/2", "1/s",
      "growth limiter Max(0, eps_v rho_vs/rho_v - 1) Max(phidot, 0) (S039, S050), with Max(phidot, 0) written as (phidot + |phidot|)/2"),
    F("lam_c", "I_W*W/d_0", "1", "coupling constant sqrt(2) W/(6 d_0) (S041 R1)"),
    F("tau_S041", "W**2/(rho_vs*d_0)*(rho_i*beta_sub + a_k*(rho_i - rho_vs)*W/D_v)", "s", "relaxation time of S041 R2"),
    F("s_bar", "Min(Max(lam_c*U, -s_cap), s_cap)", "1", "clipped tilt (S049 S5, S050 S2)"),
    F("Q_tw", "1 + q_2*s_bar**2 + q_4*s_bar**4 + q_6*s_bar**6 + q_8*s_bar**8", "1", "fitted ratio I(s)/I_W (S049 S5, S050 symbol Q_tw)"),
    F("tau_phi", "tau_S041/Q_tw", "s", "relaxation time tau_S041/Q(s_bar) (S050 S2)"),
    F("f_p", "2*phi*(1 - phi)*(1 - 2*phi)", "1", "double-well derivative f'(phi) (S039, S050)"),
    F("g_p", "g_c*phi**2*(1 - phi)**2", "1", "tilt derivative g'(phi) (S039, S050)"),
    F("C_v", "w_wt*phi*rho_i*c_i + w_wt*(1 - phi)*C_g + (1 - w_wt)*rho_r*c_r", "J/(m^3*K)", "volumetric heat capacity C (S050, S071)"),
    F("k_v", "w_wt*phi*k_i + w_wt*(1 - phi)*k_a + (1 - w_wt)*k_r", "W/(m*K)", "conductivity k (S050, S071)"),
    # run statistics and accuracy targets of S071 (not used by the equations)
    F("ell_kmax", "sqrt(2*pi*m_w/(k_B*(T_hi_C + T_K0)))*D_M*((T_hi_C + T_K0)/T_M)**n_D/alpha_cmin", "m",
      "largest kinetic length over the brief's ranges (S071 S7)"),
    F("eps_rho", "eps_GT*gamma_iv*m_w/(rho_i*k_B*(temp0 + T_K0)*R_ref)", "1", "relative vapor-density accuracy target 0.01 d_0(T_0)/R_ref (S071 S9)"),
    F("f_th", "(2*eps_chi/g_c)**(1/3)", "1", "gas-factor threshold (eps_chi/15)^(1/3), with 15 = g_c/2 (S071 S10)"),
    F("err_rho", "eps_rho*Min(1, f_th/a_g)", "1", "allowed relative rho_v error at gas factor a_g (S071 S10)"),
    F("tau_acc", "eps_m*rho_i*f_s/((1 - delta_a)*t_r*r_v*P_def)", "s", "largest step for the accumulated mass defect (S071 S13)"),
    F("tau_ro", "eps_mach*t_r/eps_m", "s", "smallest step for accumulated round-off (S071 S13)"),
    F("tau_m", "Max(tau_acc, tau_ro)", "s", "mass time-step scale (S071 S13)"),
    F("E_past", "eps_m*tau_ro/tau_acc", "1", "relative run mass defect when the step is tau_ro (S071 S13)"),
    F("eta_ceil", "rho_vmax/rho_i", "1", "step-independent ceiling of the defect per moved ice mass (S071 S12)"),
]

eq = {
    "psi_s": {"F0": "psi_s - pore_mask",
              "F1": [f"ell_s**2*grad_psi_s_{c}" for c in "xyz"],
              "description": "smoothed pore indicator: psi_s - div(ell_s^2 grad psi_s) = pore_mask (S050 S1); natural or periodic boundaries"},
    "phidot": {"F0": "phidot - phi_t",
               "description": "auxiliary field equal to d(phi)/dt (S050 R_phi_t); named phidot because phi_t is the generator's name for d(phi)/dt"},
    "phi": {"F0": (f"w_wt*tau_phi*(phidot + G_lim) + S_sh*f_p - S_sh*lam_c*g_p*U "
                   f"- sqrt(2)*W*cos(theta)*phi*(1 - phi)*{SP}*{GPSI}"),
            "F1": [f"S_sh*W**2*grad_phi_{c}" for c in "xyz"],
            "description": "phase field with wetting (S050 S3); |grad psi| = S_m'(psi_s) |grad psi_s| (S050 S3), S_m' written out (S073 S4), floor eps_n (S073 S6)"},
    "rho_v": {"F0": (f"-(w_wt*(rho_i - (1 - delta_a)*rho_v)*phi_t + w_wt*a_g*rho_v_t "
                     f"+ (1 - delta_w)*{SP}*psi_s_t*(rho_i*phi + a_g*rho_v))"),
              "F1": [f"S_sh*{J(c)}" for c in "xyz"],
              "description": "water mass per unit volume: -d_t[w(rho_i phi + a_g rho_v)] - div(psi J) = 0 (S071 S2); F1 = psi J is the physical water flux [kg m^-2 s^-1]"},
    "T": {"F0": (f"-(C_v*T_t + (T - temp0)*(w_wt*(rho_i*c_i - C_g)*phi_t "
                 f"+ (phi*rho_i*c_i + (1 - phi)*C_g - rho_r*c_r)*(1 - delta_w)*{SP}*psi_s_t) "
                 f"+ L_sub*((1 - delta_w)*{SP}*psi_s_t*a_g*rho_v - w_wt*(1 - delta_a)*rho_v*phi_t + w_wt*a_g*rho_v_t))"),
          "F1": [f"-k_v*grad_T_{c} + L_sub*S_sh*{J(c)}" for c in "xyz"],
          "description": "energy per unit volume: -d_t[C (T - T_0) + L_sub w a_g rho_v] - div(-k grad T + L_sub psi J) = 0 (S071 S3); F1 is the physical energy flux [W m^-2]"},
}

fields = [
    {"name": "psi_s", "units": "1", "test_range": ["2/3", "9/10"],
     "description": "smoothed pore indicator (S050 S1), time independent; 1 in the pore, 0 in a grain; no bounds: a discrete overshoot is cut by the clamp in S_sh (S050 S7)"},
    {"name": "phidot", "units": "1/s", "test_range": ["P_def/2", "P_def"],
     "description": "auxiliary field equal to d(phi)/dt (S050 phi_t); not a contract quantity: from_contract gives its starting guess 0 (S050 S11)"},
    {"name": "phi", "units": "1", "test_range": ["1/4", "3/4"], "bounds": [0, 1],
     "description": "ice phase field, ice share of the pore weight w (S050); 0 <= phi <= 1 (S050 S7)"},
    {"name": "rho_v", "units": "kg/m^3", "test_range": [RVS0, f"{RVS0}*(1 + U_imax)"], "bounds": [0, "rho_i"],
     "description": "vapor density per unit gas volume (S050); rho_v >= 0 (S071 S5)"},
    {"name": "T", "units": "K", "test_range": ["temp0 - T_unit/64", "temp0 + T_unit/64"],
     "description": "temperature in degrees C (solver convention), one field through ice, gas and grain"},
]

model = {
    "name": "regolith_ice_pf",
    "description": ("Pore-scale phase-field model of water ice in a granular regolith (S031 choice; equations S050 with the "
                    "S071 gas-factor floor). Fields: psi_s (smoothed pore indicator from pore_mask), phidot (= d phi/dt), phi "
                    "(ice phase field), rho_v (vapor density per gas volume), T (degrees C). Water and energy are in "
                    "conservation form with F1 the physical flux. Built by velma-mathematician, step S073."),
    "fields": fields,
    "aux": [{"name": "pore_mask", "units": "1", "default": 1, "description": "grain geometry: 1 = pore space, 0 = grain; nodal values (area fractions recommended, S049)"}],
    "params": params,
    "functions": functions,
    "equations": eq,
    "to_contract": {
        "ice_fraction": f"{W_INLINE}*phi",
        "gas_fraction": f"{W_INLINE}*(1 - phi)",
        "T": "T",
        "rho_v": "rho_v",
    },
    "from_contract": {
        "psi_s": ("(2*Min(Min(Max((ice_fraction + gas_fraction - delta_w)/(1 - delta_w), 0), 1), 1/2))**(xi_g/ell_s)/2 + 1/2 "
                  "- (2 - 2*Max(Min(Max((ice_fraction + gas_fraction - delta_w)/(1 - delta_w), 0), 1), 1/2))**(xi_g/ell_s)/2"),
        "phidot": "0",
        "phi": "ice_fraction/Max(ice_fraction + gas_fraction, delta_w)",
        "rho_v": "rho_v",
        "T": "T",
    },
}
json.dump(model, open('model.json', 'w'), indent=1)
print('x_leak =', x_leak, ' m =', m_val, ' ell_s =', ell_s_choice, ' epl_s =', epl_s, ' kappa_gmax =', kappa_gmax)
