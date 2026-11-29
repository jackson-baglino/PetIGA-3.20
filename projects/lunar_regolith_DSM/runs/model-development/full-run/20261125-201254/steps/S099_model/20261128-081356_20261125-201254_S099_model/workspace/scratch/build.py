"""Builds model.json (S099). Every expression is written once here."""
import json

# ---------------------------------------------------------------- params
P = []


def par(name, units, desc, **kw):
    d = {"name": name, "units": units, "description": desc}
    d.update(kw)
    P.append(d)


# unit params
par("u_len", "m", "length unit: one micrometer. Every dimensional length of the derivation is written as its stated micrometer number times u_len (unit conversion, not a physical quantity)", value=1e-06)
par("P_u", "Pa", "pressure unit 1 Pa of the empirical vapor-pressure fit (parameters.json user_selected_laws: P_vs = (1 Pa) exp(...))", value=1.0)
par("T_u", "K", "temperature unit 1 K inside the logarithm of the vapor-pressure fit (parameters.json: ln(T / (1 K)))", value=1.0)
# run conditions
par("temp0", "K", "run temperature in degrees C (solver parameter temp0); a temperature difference from 0 degC, so its unit is K", **{"from": "temp0"})
par("alpha_c", "1", "condensation coefficient, run condition in [1e-4, 1]", condition="alpha_c")
par("theta", "1", "Young contact angle of ice on the grain in radians, run condition in [20, 160] degrees", condition="theta")
par("T_off", "K", "offset between the kelvin and Celsius scales: 0 degC = 273.15 K (T_hi of S087). Field T is in K; the contract temperature is T - T_off (degC)", value=273.15, source="S087")
# parameters.json
for n, u, v, d in [
    ("rho_i", "kg/m^3", 919.0, "density of ice (parameters.json ice.rho_i)"),
    ("k_i", "W/(m*K)", 2.29, "thermal conductivity of ice (parameters.json ice.k_i)"),
    ("c_i", "J/(kg*K)", 1960.0, "specific heat of ice (parameters.json ice.c_i)"),
    ("k_a", "W/(m*K)", 0.02, "thermal conductivity of pore air (parameters.json pore_gas_air.k_a)"),
    ("c_a", "J/(kg*K)", 1044.0, "specific heat of pore air at constant pressure (parameters.json pore_gas_air.c_a)"),
    ("M_a", "kg/mol", 0.0289644, "molar mass of dry air (parameters.json pore_gas_air.M_a)"),
    ("p_a", "Pa", 101325.0, "pore gas pressure, 1 atm (parameters.json conditions.pressure)"),
    ("rho_r", "kg/m^3", 2900.0, "density of the grains (parameters.json regolith.rho_r)"),
    ("k_r", "W/(m*K)", 1.7, "thermal conductivity of the grains (parameters.json regolith.k_r)"),
    ("c_r", "J/(kg*K)", 840.0, "specific heat of the grains (parameters.json regolith.c_r)"),
    ("L_sub", "J/kg", 2830000.0, "latent heat of sublimation (parameters.json water_vapor_and_phase_change.L_sub)"),
    ("gamma_iv", "J/m^2", 0.109, "ice-vapor surface energy (parameters.json water_vapor_and_phase_change.gamma_iv)"),
    ("m_w", "kg", 2.9915e-26, "mass of a water molecule (parameters.json water_vapor_and_phase_change.m_w)"),
    ("k_B", "J/K", 1.380649e-23, "Boltzmann constant (parameters.json constants.k_B)"),
    ("N_A", "1/mol", 6.02214076e+23, "Avogadro constant (parameters.json constants.N_A)"),
    ("k_p0", "K", -5865.0, "vapor-pressure fit coefficient (parameters.json user_selected_laws.k_p0)"),
    ("k_p1", "1", 22.24, "vapor-pressure fit coefficient (parameters.json user_selected_laws.k_p1)"),
    ("k_p2", "1/K", 0.01375, "vapor-pressure fit coefficient (parameters.json user_selected_laws.k_p2)"),
    ("k_p3", "1/K^2", -3.403e-05, "vapor-pressure fit coefficient (parameters.json user_selected_laws.k_p3)"),
    ("k_p4", "1/K^3", 2.697e-08, "vapor-pressure fit coefficient (parameters.json user_selected_laws.k_p4)"),
    ("k_p5", "1", 0.6918, "vapor-pressure fit coefficient of ln T (parameters.json user_selected_laws.k_p5)"),
    ("D_wa0", "m^2/s", 2.178e-05, "vapor diffusivity in air at T_wa0 and 1 atm (parameters.json user_selected_laws.D_wa0)"),
    ("T_wa0", "K", 273.15, "reference temperature of the diffusivity law (parameters.json user_selected_laws.T_wa0)"),
    ("n_wa", "1", 1.81, "temperature exponent of the diffusivity law (parameters.json user_selected_laws.n_wa)"),
]:
    par(n, u, d, value=v)
# numbers fixed by derivation steps
for n, u, v, s, d in [
    ("delta_w", "1", 1e-06, "S087", "storage-weight floor of w_wt (S087 group A: delta_w = 1e-6, range [eps_mach/delta_a, 1e-5])"),
    ("delta_a", "1", 1e-05, "S087", "gas-factor floor of a_g and regularization of the normal projector and of |grad psi| (S087: delta_a = 1e-5)"),
    ("a_k", "1", 0.5539003, "S087", "thin-interface kinetic constant F_hat - K_hat = 0.5539003 (S087 S1)"),
    ("eps_v", "1", 0.001, "S087", "growth-limiter threshold eps_v = 1e-3 (S087 group A)"),
    ("q_2", "1", 1.9582, "S087", "s^2 coefficient of the Q fit (S087 S3)"),
    ("q_4", "1", -7.5986, "S087", "s^4 coefficient of the Q fit (S087 S3)"),
    ("q_6", "1", 24.7965, "S087", "s^6 coefficient of the Q fit (S087 S3)"),
    ("q_8", "1", -34.8477, "S087", "s^8 coefficient of the Q fit (S087 S3)"),
    ("s_cap", "1", 0.5, "S087", "clip of the tilt s_bar and range of the Q fit, 0.5 (S087)"),
    ("c_g", "1", 30.0, "S087", "coefficient of the tilt function g_tl = c_g phi^2 (1-phi)^2: c_g = 1/int_0^1 p^2(1-p)^2 dp = 30 (S087 S2)"),
    ("n_rho", "1", 100.0, "S087", "inverse fraction of the Gibbs-Thomson shift that sets the vapor accuracy target eps_rho (S087 S4: n_rho = 100)"),
    ("R_ref_um", "1", 24.0, "S087", "R_ref in micrometers: largest resolved ice radius L_y/2 = 24.0 um (S087 S4)"),
    ("h_um", "1", 0.15, "S087", "mesh spacing in micrometers, 0.15 um (600 x 320 square elements, S087 S8)"),
    ("c_AA", "1", 0.7471, "S087", "area-fraction tilt lower bound factor ell_s >= 0.7471 h (S087 S15)"),
    ("x_leak", "1", 15.614, "S087", "root of the leak law at m = 4.0825, 15.614 (S087, S091 S15)"),
    ("eps_chi", "1", 0.04, "S087", "allowed (W chi)^2 thin-interface error, 0.04 (S087 A3)"),
    ("R_min_um", "1", 2.5, "S087", "smallest ice radius of curvature to represent, 2.5 um (S087 A3)"),
    ("eps_q", "1", 0.05, "S087", "allowed relative flux error across a gas layer, 0.05 (S087 A3)"),
    ("ell_T_um", "1", 25.0, "S087", "thinnest gas layer carrying heat or vapor flux in a test, 25 um (S087 A3)"),
    ("J_k", "1", 3.352, "S087", "ice-air jump coefficient 3.352 (S042, S087)"),
    ("U_imax", "1", 0.008025, "S085", "largest interface supersaturation of the 4.10 sample, 8.025e-03 (S085 S9)"),
    ("R_gmin_um", "1", 2.5, "S091", "smallest grain radius in micrometers, 2.5 um (S091 S10)"),
    ("b_min_um", "1", 5.0, "S091", "thinnest grain, neck or pore throat in micrometers, 5 um (S091 A5)"),
    ("m_l", "1", 16.721279, "S091", "largest sharpening exponent with x_leak(m) xi_g = b_min, 16.721279 (S091 S15)"),
    ("ell_st_um", "1", 1.5978356, "S091", "thin-feature upper bound of ell_s in micrometers, 1.5978356 um (S091 S16)"),
    ("T_hi", "K", 273.15, "S087", "highest temperature of the brief, 273.15 K (S087)"),
]:
    par(n, u, d, value=v, source=s)

XI_NOTE = ("width of the sharpened wall indicator psi = S_sh(psi_s) (numerical length). Value rule xi_g = h; mesh rule xi_g >= h "
           "(one element, S087 S8). Bounds written here: heat eps_q ell_T/(2 m_ra), leak b_min/x_leak and xi_g <= ell_s. "
           "Note (S087.Q1, S098.Q1): at xi_g = h = 0.15 um two S049 conditions are test-geometry minimums, not met by the "
           "S091 values and not written as bounds: grain curvature xi_g kappa_gmax = 0.06 > 0.05 (holds for grain radii >= 3 um), "
           "and the Yu angle trend needs contact lengths ell_c >= 7.35 um. The foot bound (eps_c ell_c sin(theta) - F_hat W)/|cos(theta)| "
           "(0.177 um at 20 deg, ell_c = 7 um) and the angle lower bound (0.074 um) hold at xi_g = h and are not written as bounds "
           "because the foot bound is singular at theta = pi/2 and the angle bound is below h.")

par("W", "m", "ice-gas interface width (numerical length). Value rule W = h, mesh rule W >= h (S085 S3, S087 S8, S087 S13)",
    resolution={"bounds": ["h_m", "Min(sqrt(eps_chi)*R_min, 6*s_cap*gamma_iv*m_w/(sqrt(2)*rho_i*k_B*T_hi*U_imax), eps_q*ell_T/(2*J_k*(1 - k_a/k_i)), eps_q*ell_T/(2*G_g))"],
                "choice": "h_m", "elements_per_length": 1, "derived_in": ["S085", "S087"]})
par("xi_g", "m", XI_NOTE,
    resolution={"bounds": ["h_m", "Min(eps_q*ell_T/(2*m_ra), b_min/x_leak, ell_s)"],
                "choice": "h_m", "elements_per_length": 1, "derived_in": ["S087", "S091"]})
par("ell_s", "m", "smoothing length of psi_s (numerical length). Value rule sqrt(2 delta_g/kappa_gmax) with delta_g = h/2 (S087 S8); mesh rule ell_s >= h; upper bounds: curved-wall shift, thin-feature ell_st, leak ell_sl (S087 S15, S091 S15-S16)",
    resolution={"bounds": ["Max(h_m, xi_g, c_AA*h_m)", "Min(sqrt(2*delta_g/kappa_gmax), ell_st, ell_sl)"],
                "choice": "sqrt(2*delta_g/kappa_gmax)", "elements_per_length": 1, "derived_in": ["S087", "S091"]})

# ---------------------------------------------------------------- functions
F = []


def fn(name, units, expr, desc):
    F.append({"name": name, "units": units, "expr": expr, "description": desc})


# constants and lengths (params only)
fn("T_0", "K", "temp0 + T_off", "run temperature in K and energy reference (S050)")
fn("cos_theta", "1", "cos(theta)", "cosine of the contact angle")
fn("h_m", "m", "h_um*u_len", "mesh spacing h = 0.15 um (S087 S8)")
fn("delta_g", "m", "h_m/2", "allowed wall shift from smoothing, h/2 (S087 S8)")
fn("R_gmin", "m", "R_gmin_um*u_len", "smallest grain radius 2.5 um (S091 S10)")
fn("kappa_gmax", "1/m", "1/R_gmin", "largest grain-surface curvature 1/R_gmin (S091 S10)")
fn("R_ref", "m", "R_ref_um*u_len", "largest ice radius whose Gibbs-Thomson shift is resolved, L_y/2 (S087 S4)")
fn("R_min", "m", "R_min_um*u_len", "smallest ice radius of curvature to represent (S087 A3)")
fn("ell_T", "m", "ell_T_um*u_len", "thinnest gas layer of a heat or vapor test (S087 A3)")
fn("b_min", "m", "b_min_um*u_len", "thinnest grain, neck or pore throat (S091 A5)")
fn("ell_st", "m", "ell_st_um*u_len", "thin-feature upper bound of ell_s: root of b_min/2 - ell arccosh(exp(b_min/(2 ell))/2) = delta_g (S091 S16)")
fn("ell_sl", "m", "m_l*xi_g", "leak upper bound of ell_s: m_l xi_g (S091 S15)")
fn("s_k", "1", "k_i/k_a", "conductivity ratio ice/air (S091 S12)")
fn("G_g", "1", "(s_k**3*(s_k**2 - 5*s_k + 10)*log(s_k)/(s_k - 1)**5 + 3*s_k*(s_k**2 - 6*s_k + 1)/(2*(s_k - 1)**4))/sqrt(2)",
   "gas-gradient coefficient of the Gibbs-Thomson temperature offset, closed form (S091 S12), 3.3612")
fn("m_ra", "1", "log((k_r + k_a)/(2*k_a)) - k_a*log(2*k_r/(k_r + k_a))/k_r", "grain-air interface-resistance coefficient, closed form (S091 S13), 3.7532")
fn("C_g", "J/(m^3*K)", "p_a*M_a*c_a/(k_B*N_A*T_0)", "volumetric heat capacity of the pore air, ideal gas at T_0 (S091 S11)")
fn("eps_rho", "1", "gamma_iv*m_w/(n_rho*rho_i*k_B*T_0*R_ref)", "relative vapor accuracy target d_0(T_0)/(n_rho R_ref) (S087 S4)")
fn("a_e", "1", "a_k - pi*delta_a/4", "kinetic constant with the projector shift (S078 S6, S087 S1)")
fn("m_sh", "1", "ell_s/xi_g", "sharpening exponent ell_s/xi_g (S087 S8)")
# material laws
fn("P_vs", "Pa", "P_u*exp(k_p0/T + k_p1 + k_p2*T + k_p3*T**2 + k_p4*T**3 + k_p5*log(T/T_u))",
   "saturation vapor pressure over flat ice (parameters.json user_selected_laws.vapor_pressure_ice), T in K")
fn("rho_vs", "kg/m^3", "m_w*P_vs/(k_B*T)", "saturation vapor density over flat ice, ideal gas; the only definition, used everywhere")
fn("D_v", "m^2/s", "D_wa0*(T/T_wa0)**n_wa", "vapor diffusivity in air at 1 atm (parameters.json user_selected_laws.vapor_diffusivity)")
fn("d_0", "m", "gamma_iv*m_w/(rho_i*k_B*T)", "capillary length gamma_iv a^3/(k_B T), a^3 = m_w/rho_i, at the local T")
fn("beta_sub", "s/m", "sqrt(2*pi*m_w/(k_B*T))/alpha_c", "Hertz-Knudsen kinetic coefficient at the local T")
# geometry
fn("S_sh", "1", "(2*Min(Max(psi_s, 0), 1/2))**m_sh*(1 - (2 - 2*Max(Min(psi_s, 1), 1/2))**m_sh/2)",
   "sharpened wall indicator psi = S_m(psi_s), product form (S071, S087)")
fn("dS_sh", "1", "m_sh*((2*Min(Max(psi_s, 0), 1/2))**(m_sh - 1) + (2 - 2*Max(Min(psi_s, 1), 1/2))**(m_sh - 1) - 1)",
   "derivative dS_m/dpsi_s (S087 S9)")
fn("w_wt", "1", "delta_w + (1 - delta_w)*S_sh", "storage weight (pore weight) w (S087)")
fn("w_dt", "1/s", "(1 - delta_w)*dS_sh*psi_s_t", "time derivative of w by the chain rule (S091 S2); zero for the time-independent psi_s")
fn("gpsi_n", "1/m", "sqrt(dS_sh**2*(grad_psi_s_x**2 + grad_psi_s_y**2 + grad_psi_s_z**2) + delta_a**2/W**2)",
   "floored norm of grad psi (S087 S10)")
fn("F_wet", "1", "sqrt(2)*W*cos_theta*phi*(1 - phi)*gpsi_n", "wetting term of the phase-field equation (S087)")
# phase and vapor transport
fn("a_g", "1", "delta_a + (1 - delta_a)*Min(Max(1 - phi, 0), 1)", "floored, clamped gas factor (S071, S087)")
fn("H_g", "1", "1",
   "derivative of the a_g clamp Min(Max(1-phi,0),1) with respect to (1-phi). Set to 1 (S091.Q2, option 1): exact on the admissible states 0 <= phi <= 1 that the phi bounds enforce; its value at the kinks phi = 0, 1 never affects conservation (S091 S7)")
fn("N_pr", "1/m^2", "grad_phi_x**2 + grad_phi_y**2 + grad_phi_z**2 + delta_a**2/W**2", "regularized |grad phi|^2 (S078)")
for c in "xyz":
    fn("gq_" + c, "K*kg/m^4", "rho_v*grad_T_%s + T*grad_rho_v_%s" % (c, c), "%s component of grad(rho_v T)" % c)
fn("G_n", "K*kg/m^3", "(grad_phi_x*gq_x + grad_phi_y*gq_y + grad_phi_z*gq_z)/N_pr", "projected gradient grad phi . grad(rho_v T)/N (S078)")
for c in "xyz":
    fn("J_" + c, "kg/(m^2*s)", "-D_v*(a_g*gq_%s + (1 - a_g)*grad_phi_%s*G_n)/T" % (c, c),
       "%s component of the water flux per unit gas-weighted area (S078 S2)" % c)
for c in "xyz":
    fn("qm_" + c, "kg/(m^2*s)", "S_sh*J_%s" % c, "%s component of the physical water flux psi J (S078 S3)" % c)
fn("k_v", "W/(m*K)", "k_i*w_wt*phi + k_a*w_wt*(1 - phi) + k_r*(1 - w_wt)", "conductivity (S050, S087)")
fn("C_v", "J/(m^3*K)", "c_i*rho_i*w_wt*phi + C_g*w_wt*(1 - phi) + c_r*rho_r*(1 - w_wt)", "volumetric heat capacity (S050, S087)")
# phase-field kinetics
fn("U_s", "1", "rho_v/rho_vs - 1", "supersaturation")
fn("lam_c", "1", "sqrt(2)*W/(6*d_0)", "coupling constant (S041, S087)")
fn("tau_S041", "s", "W**2*(rho_i*beta_sub + a_e*(rho_i - rho_vs)*W/D_v)/(rho_vs*d_0)", "relaxation time with a_e (S078 S6, S087)")
fn("s_bar", "1", "Min(Max(lam_c*U_s, -s_cap), s_cap)", "clipped tilt (S049, S087)")
fn("Q_s", "1", "1 + q_2*s_bar**2 + q_4*s_bar**4 + q_6*s_bar**6 + q_8*s_bar**8", "fitted travelling-wave ratio Q(s_bar) (S087 S3)")
fn("tau_phi", "s", "tau_S041/Q_s", "phase-field relaxation time (S087)")
fn("rho_fl", "kg/m^3", "eps_rho*rho_vs", "floor of the limiter denominator (S078 S10)")
fn("G_lim", "1/s", "Max(0, eps_v*rho_vs/Max(rho_v, rho_fl) - 1)*Max(phi_t, 0)", "floored growth limiter (S078 S10)")
fn("f_dw", "1", "2*phi*(1 - phi)*(1 - 2*phi)", "derivative of the double well phi^2 (1-phi)^2")
fn("g_tl", "1", "c_g*phi**2*(1 - phi)**2", "derivative of the tilt function, g(1) - g(0) = 1 (S087 S2)")
# storage derivatives (S091)
fn("dm_dt", "kg/(m^3*s)", "w_dt*(rho_i*phi + a_g*rho_v) + w_wt*(rho_i*phi_t - (1 - delta_a)*H_g*rho_v*phi_t + a_g*rho_v_t)",
   "time derivative of the stored water m_t = w (rho_i phi + a_g rho_v) (S091 S4)")
fn("dC_dt", "W/m^3", "C_v*T_t + (T - T_0)*(w_wt*(c_i*rho_i - C_g)*phi_t + (c_i*rho_i*phi + C_g*(1 - phi) - c_r*rho_r)*w_dt)",
   "time derivative of the sensible heat C (T - T_0) (S091 S5)")
fn("de_dt", "W/m^3", "dC_dt + L_sub*(w_dt*a_g*rho_v - w_wt*(1 - delta_a)*H_g*rho_v*phi_t + w_wt*a_g*rho_v_t)",
   "time derivative of the stored energy C (T - T_0) + L_sub w a_g rho_v (S091 S6)")

# ---------------------------------------------------------------- contract maps (params only, written in full)
MSH = "(ell_s/xi_g)"
S_SH_FULL = "(2*Min(Max(psi_s, 0), 1/2))**%s*(1 - (2 - 2*Max(Min(psi_s, 1), 1/2))**%s/2)" % (MSH, MSH)
W_FULL = "(delta_w + (1 - delta_w)*%s)" % S_SH_FULL
PW = "Min(Max((ice_fraction + gas_fraction - delta_w)/(1 - delta_w), 0), 1)"
INV = "(xi_g/ell_s)"
PSI_BACK = "(2*Min(%s, 1/2))**%s/2 + 1/2 - (2 - 2*Max(%s, 1/2))**%s/2" % (PW, INV, PW, INV)
PHI_BACK = "ice_fraction/Max(ice_fraction + gas_fraction, delta_w)"

T0 = "(temp0 + T_off)"
RHOVS0 = ("(m_w*P_u*exp(k_p0/{T} + k_p1 + k_p2*{T} + k_p3*{T}**2 + k_p4*{T}**3 + k_p5*log({T}/T_u))/(k_B*{T}))").format(T=T0)

model = {
    "name": "regolith_ice_pf",
    "description": ("Pore-scale phase-field model of water ice in a granular regolith (S078 equations with the S087 values and functions "
                    "and the S091 storage derivatives). Fields: psi_s (smoothed pore indicator from pore_mask), phi (ice phase field), "
                    "rho_v (vapor density per unit gas volume), T (temperature in K). Conservation equations are written per unit volume as "
                    "F0 - div F1 = 0 with F0 = -(rate of the stored quantity) and F1 = the physical flux (S078 S3). Field T is in K; the "
                    "contract temperature is in degC (T - T_off)."),
    "fields": [
        {"name": "psi_s", "units": "1", "bounds": [0, 1], "test_range": [0.55, 0.95], "grain_value": 0,
         "description": "smoothed pore indicator, psi_s - div(ell_s^2 grad psi_s) = pore_mask (S049 S7); in [0,1] by the maximum principle; grain_value 0 = its back map at ice_fraction = gas_fraction = 0"},
        {"name": "phi", "units": "1", "bounds": [0, 1], "test_range": [0.05, 0.95], "grain_value": 0,
         "description": "ice phase field, 1 in ice, 0 in gas; 0 inside grains (S078 S13)"},
        {"name": "rho_v", "units": "kg/m^3", "bounds": [0, "rho_i"],
         "test_range": ["%s*(1 - 1/200)" % RHOVS0, "%s*(1 + 1/200)" % RHOVS0],
         "description": "water vapor density per unit gas volume; no meaning inside grains (its map is the contract value)"},
        {"name": "T", "units": "K", "test_range": ["temp0 + T_off - T_u/100", "temp0 + T_off + T_u/100"],
         "description": "temperature in K, continuous through ice, gas and grain (unbounded)"},
    ],
    "aux": [{"name": "pore_mask", "units": "1", "default": 1, "description": "grain geometry: 1 in the pore space, 0 in a grain, at the mesh nodes"}],
    "params": P,
    "functions": F,
    "equations": {
        "psi_s": {"F0": "psi_s - pore_mask", "F1": ["ell_s**2*grad_psi_s_x", "ell_s**2*grad_psi_s_y", "ell_s**2*grad_psi_s_z"],
                  "description": "screened Poisson smoothing of pore_mask (S049 S7, S078 R_psi_s)"},
        "phi": {"F0": "w_wt*tau_phi*(phi_t + G_lim) + S_sh*f_dw - S_sh*lam_c*g_tl*U_s - F_wet",
                "F1": ["W**2*S_sh*grad_phi_x", "W**2*S_sh*grad_phi_y", "W**2*S_sh*grad_phi_z"],
                "description": "phase-field equation R_phi (S078 S12, with the S087 wetting floor), dimensionless"},
        "rho_v": {"F0": "-dm_dt", "F1": ["qm_x", "qm_y", "qm_z"],
                  "description": "water mass balance per unit volume: -d_t[w(rho_i phi + a_g rho_v)] - div(psi J) = 0; F1 is the physical water flux (S078 S3, S091 S4)"},
        "T": {"F0": "-de_dt", "F1": ["-k_v*grad_T_x + L_sub*qm_x", "-k_v*grad_T_y + L_sub*qm_y", "-k_v*grad_T_z + L_sub*qm_z"],
              "description": "energy balance per unit volume: -d_t[C(T-T_0) + L_sub w a_g rho_v] - div(-k grad T + L_sub psi J) = 0; F1 is the physical energy flux (S078 S3, S091 S6)"},
    },
    "to_contract": {
        "ice_fraction": "%s*phi" % W_FULL,
        "gas_fraction": "%s*(1 - phi)" % W_FULL,
        "T": "T - T_off",
        "rho_v": "rho_v",
    },
    "from_contract": {
        "psi_s": PSI_BACK,
        "phi": PHI_BACK,
        "rho_v": "rho_v",
        "T": "T + T_off",
    },
}

with open("model.json", "w") as f:
    json.dump(model, f, indent=1)
print("wrote model.json: params", len(P), "functions", len(F))
