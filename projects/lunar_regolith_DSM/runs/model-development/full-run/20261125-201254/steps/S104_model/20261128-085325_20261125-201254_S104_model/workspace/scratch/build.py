"""Build model.json from the derivation answers S078, S085, S087, S091, S103."""
import json

P = []


def par(name, units, value=None, source=None, desc=None, **kw):
    d = {"name": name, "units": units}
    if desc:
        d["description"] = desc
    if value is not None:
        d["value"] = value
    if source:
        d["source"] = source
    d.update(kw)
    P.append(d)


# ---- run inputs
par("temp0", "K", desc="run temperature in degrees C (solver supplies it); T_0 = temp0 + T_off", **{"from": "temp0"})
par("alpha_c", "1", desc="condensation coefficient, 1e-4 to 1 (run condition)", condition="alpha_c")
par("theta", "1", desc="Young contact angle of ice on the grain, radians, 20 to 160 deg (run condition)", condition="theta")
# ---- parameters.json
par("rho_i", "kg/m^3", 919.0, desc="ice density (parameters.json)")
par("k_i", "W/(m*K)", 2.29, desc="ice conductivity (parameters.json)")
par("c_i", "J/(kg*K)", 1960.0, desc="ice specific heat (parameters.json)")
par("M_a", "kg/mol", 0.0289644, desc="molar mass of dry air (parameters.json)")
par("k_a", "W/(m*K)", 0.02, desc="air conductivity (parameters.json)")
par("c_a", "J/(kg*K)", 1044.0, desc="air specific heat at constant pressure (parameters.json)")
par("p_a", "Pa", 101325.0, desc="pore gas pressure, 1 atm (parameters.json conditions.pressure)")
par("rho_r", "kg/m^3", 2900, desc="grain density (parameters.json)")
par("k_r", "W/(m*K)", 1.7, desc="grain conductivity (parameters.json)")
par("c_r", "J/(kg*K)", 840, desc="grain specific heat (parameters.json)")
par("L_sub", "J/kg", 2830000.0, desc="latent heat of sublimation (parameters.json)")
par("gamma_iv", "J/m^2", 0.109, desc="ice-vapor surface energy (parameters.json)")
par("m_w", "kg", 2.9915e-26, desc="mass of a water molecule (parameters.json)")
par("k_B", "J/K", 1.380649e-23, desc="Boltzmann constant (parameters.json)")
par("N_A", "1/mol", 6.02214076e+23, desc="Avogadro constant (parameters.json)")
par("P_u", "Pa", 1, desc="the (1 Pa) prefactor of the parameters.json vapor-pressure law")
par("T_u", "K", 1, desc="the 1 K inside ln(T/(1 K)) of the parameters.json vapor-pressure law")
par("k_p0", "K", -5865.0, desc="vapor-pressure fit coefficient (parameters.json)")
par("k_p1", "1", 22.24, desc="vapor-pressure fit coefficient (parameters.json)")
par("k_p2", "1/K", 0.01375, desc="vapor-pressure fit coefficient (parameters.json)")
par("k_p3", "1/K^2", -3.403e-05, desc="vapor-pressure fit coefficient (parameters.json)")
par("k_p4", "1/K^3", 2.697e-08, desc="vapor-pressure fit coefficient (parameters.json)")
par("k_p5", "1", 0.6918, desc="vapor-pressure fit coefficient of ln T (parameters.json)")
par("D_wa0", "m^2/s", 2.178e-05, desc="vapor diffusivity in air at T_wa0, 1 atm (parameters.json)")
par("T_wa0", "K", 273.15, desc="reference temperature of the diffusivity law (parameters.json)")
par("n_wa", "1", 1.81, desc="temperature exponent of the diffusivity law (parameters.json)")
# ---- numbers fixed by derivation steps
par("T_hi", "K", 273.15, "S087", "highest temperature of the brief (0 deg C)")
par("T_off", "K", 273.15, "S087", "Celsius offset, equal to T_hi of S087 (S103 S1)")
par("T_lo", "K", 193.15, "S087", "lowest temperature of the brief")
par("u_len", "m", 1, desc="unit length, 1 m (kept from S100)")
par("h_m", "m", 1.5e-07, "S087", "mesh spacing, 600 x 320 square elements on 90 x 48 um (S087 S8, S085 option b)")
par("c_g", "1", 30, "S087", "coefficient of the tilt g'(phi) = c_g phi^2 (1-phi)^2: 1/int_0^1 p^2(1-p)^2 dp (S087 S2)")
par("delta_w", "1", 1e-06, "S087", "storage-weight floor")
par("delta_a", "1", 1e-05, "S087", "gas-factor floor and projector regularization")
par("a_k", "1", 0.5539003, "S087", "S041 thin-interface kinetic constant F_hat - K_hat (S087 S1)")
par("eps_v", "1", 0.001, "S087", "growth-limiter threshold")
par("n_rho", "1", 100, "S087", "inverse fraction of the Gibbs-Thomson shift in the vapor accuracy target")
par("R_ref", "m", 2.4e-05, "S087", "largest ice radius whose Gibbs-Thomson shift is resolved, L_y/2")
par("s_cap", "1", 0.5, "S087", "tilt clip and range of the Q fit")
par("q_2", "1", 1.9582, "S087", "s^2 coefficient of the Q fit")
par("q_4", "1", -7.5986, "S087", "s^4 coefficient of the Q fit")
par("q_6", "1", 24.7965, "S087", "s^6 coefficient of the Q fit")
par("q_8", "1", -34.8477, "S087", "s^8 coefficient of the Q fit")
par("kappa_gmax", "1/m", 400000, "S087", "largest grain-surface curvature 1/(2.5 um)")
par("p_fl", "1", 1e-30, "S103", "denominator floor of the phi back map (S103 S7)")
par("dT_s", "K", 1, "S103", "temperature difference across a sample, 1 K; sets the T test_range")
# bound constants (S087 / S091)
par("eps_chi", "1", 0.04, "S087", "allowed (W chi)^2")
par("R_min", "m", 2.5e-06, "S087", "smallest ice radius of curvature to be represented")
par("U_imax", "1", 0.008, "S087", "largest interface supersaturation in a simulation")
par("eps_q", "1", 0.05, "S087", "allowed relative flux error across a gas layer")
par("ell_T", "m", 2.5e-05, "S087", "thinnest gas layer carrying a heat or vapor flux in a test")
par("J_k", "1", 3.352, "S087", "ice-air jump coefficient (S042)")
par("G_g", "1", 3.36120802, "S091", "gas-gradient coefficient (S091 S12)")
par("m_ra", "1", 3.75318304, "S091", "grain-air interface-resistance coefficient (S091 S13)")
par("ell_p", "m", 1e-05, "S087", "ice thickness a leak crosses")
par("eps_leak", "1", 0.01, "S087", "allowed leak conductance ratio")
par("ell_kmax", "m", 0.0015376, "S087", "largest kinetic length, T_hi and alpha_c = 1e-4")
par("ln_t", "1", 17.616, "S087", "log factor ln(sqrt2 delta_a^(-3/2)) of the ice-tail shortening")
par("b_min", "m", 5e-06, "S087", "thinnest grain, neck or pore throat")
par("x_leak", "1", 15.614, "S087", "root of the S049 S9 leak law at m = 4.0825")
par("eps_c", "1", 0.1, "S087", "allowed relative contact-length error")
par("ell_c", "m", 7e-06, "S087", "smallest ice-grain contact length to be represented")
par("F_hat", "1", 0.4901291, "S087", "foot coefficient ln2/sqrt2")
par("c_ex", "1", 0.2235172, "S087", "angle-error coefficient of S048 S7")
par("chi_c", "1/m", 200000, "S087", "ice-surface curvature at a contact line")
par("eps_th", "1", 0.0349, "S087", "allowed contact-angle error, 2 degrees in radians")
par("ell_st", "m", 1.598e-06, "S091", "thin-feature upper bound on ell_s (S091 S16)")
par("ell_sl", "m", 2.508e-06, "S091", "leak upper bound on ell_s, m_l xi_g (S091 S15)")

d0 = "gamma_iv*m_w/(rho_i*k_B*{T})"
# ---- resolution lengths (S087 S8, S13-S15; S085 S3-S5)
par("W", "m", desc="ice-gas interface width. Value rule W = h (S087 S8); mesh rule W >= h.", resolution={
    "bounds": [
        "Max(Max(h_m, delta_a*n_rho*R_ref), sqrt(eps_chi)*" + d0.format(T="T_lo") + "/(1 - eps_v))",
        "Min(Min(Min(sqrt(eps_chi)*R_min, 6*s_cap*" + d0.format(T="T_hi") + "/(sqrt(2)*U_imax)), "
        "Min(eps_q*ell_T/(2*J_k*(1 - k_a/k_i)), eps_q*ell_T/(2*G_g))), "
        "(ell_p - delta_a*(ell_p + 2*ell_kmax)/eps_leak)/(sqrt(2)*ln_t))"],
    "choice": "h_m", "elements_per_length": 1, "derived_in": ["S087", "S085", "S078"]})
par("xi_g", "m", desc="width of the sharpened wall indicator. Value rule xi_g = h (S087 S8); mesh rule xi_g >= h. "
    "Not in the bounds (S087 S14, accepted as test-geometry minimums): grain radius >= 3.0 um (xi_g kappa_g <= 0.05) "
    "and contact length >= 7.35 um (Yu angle trend).", resolution={
    "bounds": [
        "Max(h_m, c_ex*cos(theta)**2*W**2*chi_c/(eps_th*sin(theta)))",
        "Min(Min(eps_q*ell_T/(2*m_ra), b_min/x_leak), Min((eps_c*ell_c*sin(theta) - F_hat*W)/Abs(cos(theta)), ell_s))"],
    "choice": "h_m", "elements_per_length": 1, "derived_in": ["S087", "S085", "S091"]})
par("ell_s", "m", desc="smoothing length of psi_s. Value rule sqrt(2 delta_g/kappa_gmax) with delta_g = h/2 (S087 S8); "
    "mesh rule ell_s >= h.", resolution={
    "bounds": ["Max(h_m, xi_g)", "Min(Min(sqrt(h_m/kappa_gmax), ell_st), ell_sl)"],
    "choice": "sqrt(h_m/kappa_gmax)", "elements_per_length": 1, "derived_in": ["S087", "S091"]})

F = []


def fn(name, units, expr, desc):
    F.append({"name": name, "units": units, "description": desc, "expr": expr})


fn("T_0", "K", "temp0 + T_off", "run temperature in K and energy reference")
fn("C_g", "J/(m^3*K)", "p_a*M_a*c_a/(k_B*N_A*T_0)", "volumetric heat capacity of the pore air at T_0, ideal gas (S091 S11)")
fn("a_e", "1", "a_k - pi/4*delta_a", "kinetic constant with the projector shift (S078 S6)")
fn("eps_rho", "1", "gamma_iv*m_w/(n_rho*rho_i*k_B*T_0*R_ref)", "vapor accuracy target and G_lim floor factor (S087 S4)")
fn("m_sh", "1", "ell_s/xi_g", "sharpening exponent (S087 S8)")
fn("P_vs", "Pa", "P_u*exp(k_p0/T + k_p1 + k_p2*T + k_p3*T**2 + k_p4*T**3 + k_p5*log(T/T_u))",
   "saturation vapor pressure over flat ice (parameters.json user_selected_laws)")
fn("rho_vs", "kg/m^3", "m_w*P_vs/(k_B*T)", "saturation vapor density over flat ice")
fn("D_v", "m^2/s", "D_wa0*(T/T_wa0)**n_wa", "vapor diffusivity in air at 1 atm (parameters.json)")
fn("beta_sub", "s/m", "sqrt(2*pi*m_w/(k_B*T))/alpha_c", "Hertz-Knudsen coefficient")
fn("d_0", "m", "gamma_iv*m_w/(rho_i*k_B*T)", "capillary length at the local temperature")
fn("S_sh", "1", "(2*Min(Max(psi_s, 0), 1/2))**m_sh*(1 - (2 - 2*Max(Min(psi_s, 1), 1/2))**m_sh/2)",
   "sharpened wall indicator S_m(psi_s), product form; also the contract pore fraction")
fn("dS_sh", "1", "m_sh*((2*Min(Max(psi_s, 0), 1/2))**(m_sh - 1) + (2 - 2*Max(Min(psi_s, 1), 1/2))**(m_sh - 1) - 1)",
   "dS_m/dpsi_s (S087 S9)")
fn("gpsi_n", "1/m", "sqrt(dS_sh**2*(grad_psi_s_x**2 + grad_psi_s_y**2 + grad_psi_s_z**2) + delta_a**2/W**2)",
   "floored |grad S_m(psi_s)| (S087 S10)")
fn("F_wet", "1", "sqrt(2)*W*cos(theta)*phi*(1 - phi)*gpsi_n", "wetting term of R_phi (S087 S11)")
fn("w_wt", "1", "delta_w + (1 - delta_w)*S_sh", "storage weight")
fn("a_g", "1", "delta_a + (1 - delta_a)*Min(Max(1 - phi, 0), 1)", "floored, clamped gas factor")
fn("N_pr", "1/m^2", "grad_phi_x**2 + grad_phi_y**2 + grad_phi_z**2 + delta_a**2/W**2", "regularized |grad phi|^2 (S078 S1)")
for c in "xyz":
    fn("gq_" + c, "K*kg/m^4", "T*grad_rho_v_%s + rho_v*grad_T_%s" % (c, c), "%s component of grad(rho_v T)" % c)
fn("G_n", "K*kg/m^3", "(grad_phi_x*gq_x + grad_phi_y*gq_y + grad_phi_z*gq_z)/N_pr", "projected gradient (S078 S2)")
for c in "xyz":
    fn("J_" + c, "kg/(m^2*s)", "-D_v*(a_g*gq_%s + (1 - a_g)*grad_phi_%s*G_n)/T" % (c, c),
       "%s component of the water flux per gas-weighted area (S078 S2); physical flux is S_sh J" % c)
fn("k_v", "W/(m*K)", "k_i*w_wt*phi + k_a*w_wt*(1 - phi) + k_r*(1 - w_wt)", "conductivity")
fn("C_v", "J/(m^3*K)", "c_i*rho_i*w_wt*phi + C_g*w_wt*(1 - phi) + c_r*rho_r*(1 - w_wt)", "volumetric heat capacity")
fn("lam_c", "1", "sqrt(2)*W/(6*d_0)", "coupling constant (S041/S087 S2)")
fn("tau_S041", "s", "W**2*(rho_i*beta_sub + a_e*(rho_i - rho_vs)*W/D_v)/(rho_vs*d_0)", "relaxation time of S041 with a_e")
fn("U_s", "1", "rho_v/rho_vs - 1", "supersaturation")
fn("s_bar", "1", "Min(Max(lam_c*U_s, -s_cap), s_cap)", "clipped tilt")
fn("Q_s", "1", "1 + q_2*s_bar**2 + q_4*s_bar**4 + q_6*s_bar**6 + q_8*s_bar**8", "Q fit (S049 S5)")
fn("tau_phi", "s", "tau_S041/Q_s", "phase-field relaxation time")
fn("rho_fl", "kg/m^3", "eps_rho*rho_vs", "floor of the limiter denominator (S078 S10)")
fn("G_lim", "1/s", "Max(0, eps_v*rho_vs/Max(rho_v, rho_fl) - 1)*Max(phi_t, 0)", "growth limiter (S078 S10)")
fn("g_tl", "1", "c_g*phi**2*(1 - phi)**2", "tilt function g'(phi)")
fn("f_dw", "1", "2*phi*(1 - phi)*(1 - 2*phi)", "double-well derivative f'(phi)")
fn("H_g", "1", "1", "derivative of the a_g clamp; equal to 1 on 0 < phi < 1, the bounds of phi (S091 S3)")
fn("w_dt", "1/s", "(1 - delta_w)*dS_sh*psi_s_t", "time derivative of w (S091 S2; zero by S091 S1)")
fn("dm_dt", "kg/(m^3*s)",
   "w_dt*(rho_i*phi + a_g*rho_v) + w_wt*(rho_i*phi_t - (1 - delta_a)*H_g*rho_v*phi_t + a_g*rho_v_t)",
   "time derivative of the stored water m_t = w(rho_i phi + a_g rho_v) (S091 S4)")
fn("dC_dt", "W/m^3",
   "C_v*T_t + (T - T_0)*(w_wt*(c_i*rho_i - C_g)*phi_t + (c_i*rho_i*phi + C_g*(1 - phi) - c_r*rho_r)*w_dt)",
   "time derivative of the sensible heat C (T - T_0) (S091 S5)")
fn("de_dt", "W/m^3",
   "dC_dt + L_sub*(w_dt*a_g*rho_v - w_wt*(1 - delta_a)*H_g*rho_v*phi_t + w_wt*a_g*rho_v_t)",
   "time derivative of the stored energy e_t = C (T - T_0) + L_sub w a_g rho_v (S091 S6)")

EQ = {
    "psi_s": {"F0": "psi_s - pore_mask", "F1": ["ell_s**2*grad_psi_s_x", "ell_s**2*grad_psi_s_y", "ell_s**2*grad_psi_s_z"],
              "description": "smoothed pore indicator: psi_s - div(ell_s^2 grad psi_s) = pore_mask (S078)"},
    "phi": {"F0": "w_wt*tau_phi*(phi_t + G_lim) + S_sh*f_dw - S_sh*lam_c*g_tl*U_s - F_wet",
            "F1": ["W**2*S_sh*grad_phi_x", "W**2*S_sh*grad_phi_y", "W**2*S_sh*grad_phi_z"],
            "description": "phase field R_phi (S078 S12 with the S087 wetting floor)"},
    "rho_v": {"F0": "-dm_dt", "F1": ["S_sh*J_x", "S_sh*J_y", "S_sh*J_z"],
              "description": "water mass per unit volume: -d_t m_t - div(S_m J) = 0; F1 is the physical water flux (S078 S3)"},
    "T": {"F0": "-de_dt", "F1": ["-k_v*grad_T_x + L_sub*S_sh*J_x", "-k_v*grad_T_y + L_sub*S_sh*J_y",
                                 "-k_v*grad_T_z + L_sub*S_sh*J_z"],
          "description": "energy per unit volume: -d_t e_t - div(-k grad T + L_sub S_m J) = 0; F1 is the physical energy flux (S078 S3)"},
}

SM = "(2*Min(Max(psi_s, 0), 1/2))**(ell_s/xi_g)*(1 - (2 - 2*Max(Min(psi_s, 1), 1/2))**(ell_s/xi_g)/2)"
PHC = "Min(Max(phi, 0), 1)"
PC = "Min(Max(ice_fraction + gas_fraction, 0), 1)"
TO = {
    "ice_fraction": SM + "*" + PHC,
    "gas_fraction": SM + "*(1 - " + PHC + ")",
    "T": "T - T_off",
    "rho_v": "rho_v",
}
FROM = {
    "psi_s": "(2*Min(%s, 1/2))**(xi_g/ell_s)/2 + 1/2 - (2 - 2*Max(%s, 1/2))**(xi_g/ell_s)/2" % (PC, PC),
    "phi": "Min(Max(ice_fraction/Max(ice_fraction + gas_fraction, p_fl), 0), 1)",
    "T": "T + T_off",
    "rho_v": "rho_v",
}

T0 = "(temp0 + T_off)"
RVS0 = "m_w*P_u*exp(k_p0/{T} + k_p1 + k_p2*{T} + k_p3*{T}**2 + k_p4*{T}**3 + k_p5*log({T}/T_u))/(k_B*{T})".format(T=T0)
FIELDS = [
    {"name": "psi_s", "units": "1", "description": "smoothed pore indicator (S078, S091 S1); time independent after the first solve",
     "test_range": ["3/5", "9/10"], "bounds": [0, 1], "grain_value": 0},
    {"name": "phi", "units": "1", "description": "ice phase field, 1 in ice, 0 in gas and in grains (S078)",
     "test_range": ["1/5", "4/5"], "bounds": [0, 1], "grain_value": 0},
    {"name": "rho_v", "units": "kg/m^3", "description": "vapor density per unit gas volume (S078); no meaning in grains",
     "test_range": [RVS0 + "*(1 - 1/1000)", RVS0 + "*(1 + 1/1000)"], "bounds": [0, "rho_i"]},
    {"name": "T", "units": "K", "description": "temperature in kelvin (the contract T is T - T_off, in degrees C)",
     "test_range": [T0 + " - dT_s/20", T0 + " + dT_s/20"], "bounds": [0, "2*T_hi"]},
]

NOTES = (
    "Pore-scale phase-field model of ice, vapor and heat in a granular regolith (S078 equations; S087 values, "
    "functions and resolution lengths; S091 storage derivatives; S103 output contract). Fields psi_s, phi, rho_v, T "
    "(T in K). Mesh: h = 0.15 um, 600 x 320 elements on 90 x 48 um. "
    "Note 1 (S102.Q1, S103 S12): the contract uses S_m(psi_s) as the pore fraction, so the contract totals "
    "rho_i ice_fraction + rho_v gas_fraction can differ from the stored water w(rho_i phi + a_g rho_v) by at most "
    "delta_w (ice) and delta_a (vapor), relative: 0 <= m_t - contract <= delta_w rho_i + delta_a rho_v per unit volume. "
    "Note 2 (S102.Q3, S103.Q3, S103 S13): from_contract gives psi_s = S_m^-1(pore_mask); psi_s has no time "
    "derivative and snaps to its elliptic solution at the first solve, so the state at t = 0 can mismatch. The net "
    "pore-volume change is zero at flat walls and at most delta_g = h/2 per wall area at curved ones, and pore space "
    "moves only within xi_g of the walls. "
    "Note 3: rho_v is not clipped in the contract, so a negative undershoot stays visible. "
    "Note 4: H_g = 1 is exact on the bounds 0 <= phi <= 1 (S091 S3).")

model = {
    "name": "regolith_ice_pf",
    "description": NOTES,
    "fields": FIELDS,
    "aux": [{"name": "pore_mask", "units": "1", "default": 1,
             "description": "grain geometry: 1 in the pore space, 0 in a grain (nodal samples)"}],
    "params": P,
    "functions": F,
    "equations": EQ,
    "to_contract": TO,
    "from_contract": FROM,
}

if __name__ == "__main__":
    with open("model.json", "w") as f:
        json.dump(model, f, indent=1)
    print("wrote model.json:", len(P), "params,", len(F), "functions")
