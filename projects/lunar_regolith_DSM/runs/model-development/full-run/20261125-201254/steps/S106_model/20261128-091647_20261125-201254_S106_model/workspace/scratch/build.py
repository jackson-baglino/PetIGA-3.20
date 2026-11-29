"""Writes model.json (S106). Every expression is a string; check.py parses and tests them."""
import json, os

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "model.json")


def P(name, units, desc, **kw):
    d = {"name": name, "units": units, "description": desc}
    d.update(kw)
    return d


params = [
    # run conditions
    P("temp0", "K", "run temperature in degrees C, supplied by the solver (a Celsius value carried in K as a temperature difference)", **{"from": "temp0"}),
    P("alpha_c", "1", "condensation coefficient, run condition in [1e-4, 1] (brief 3.1)", condition="alpha_c"),
    P("theta", "1", "Young contact angle of ice on the grain in radians, run condition in [20, 160] degrees (brief 3.7)", condition="theta"),
    # parameters.json
    P("rho_i", "kg/m^3", "density of ice (parameters.json ice.rho_i)", value=919.0),
    P("k_i", "W/(m*K)", "thermal conductivity of ice (parameters.json ice.k_i)", value=2.29),
    P("c_i", "J/(kg*K)", "specific heat of ice (parameters.json ice.c_i)", value=1960.0),
    P("M_a", "kg/mol", "molar mass of dry air (parameters.json pore_gas_air.M_a)", value=0.0289644),
    P("k_a", "W/(m*K)", "thermal conductivity of pore air (parameters.json pore_gas_air.k_a)", value=0.02),
    P("c_a", "J/(kg*K)", "specific heat of pore air at constant pressure (parameters.json pore_gas_air.c_a; flagged there for the user)", value=1044.0),
    P("rho_r", "kg/m^3", "density of the basalt grains (parameters.json regolith.rho_r)", value=2900.0),
    P("k_r", "W/(m*K)", "thermal conductivity of the grains (parameters.json regolith.k_r)", value=1.7),
    P("c_r", "J/(kg*K)", "specific heat of the grains (parameters.json regolith.c_r)", value=840.0),
    P("L_sub", "J/kg", "latent heat of sublimation (parameters.json)", value=2830000.0),
    P("gamma_iv", "J/m^2", "ice-vapor surface energy (parameters.json)", value=0.109),
    P("m_w", "kg", "mass of one water molecule (parameters.json)", value=2.9915e-26),
    P("k_B", "J/K", "Boltzmann constant (parameters.json constants)", value=1.380649e-23),
    P("N_A", "1/mol", "Avogadro constant (parameters.json constants)", value=6.02214076e+23),
    P("p_a", "Pa", "pore gas pressure, 1 atm (parameters.json conditions.pressure)", value=101325.0),
    P("P_unit", "Pa", "the (1 Pa) prefactor of the vapor-pressure fit P_vs (parameters.json user_selected_laws.vapor_pressure_ice)", value=1.0),
    P("T_unit", "K", "the (1 K) inside ln(T/(1 K)) of the vapor-pressure fit (parameters.json user_selected_laws.vapor_pressure_ice)", value=1.0),
    P("k_p0", "K", "vapor-pressure fit coefficient (parameters.json)", value=-5865.0),
    P("k_p1", "1", "vapor-pressure fit coefficient (parameters.json)", value=22.24),
    P("k_p2", "1/K", "vapor-pressure fit coefficient (parameters.json)", value=0.01375),
    P("k_p3", "1/K^2", "vapor-pressure fit coefficient (parameters.json)", value=-3.403e-05),
    P("k_p4", "1/K^3", "vapor-pressure fit coefficient (parameters.json)", value=2.697e-08),
    P("k_p5", "1", "vapor-pressure fit coefficient of ln T (parameters.json)", value=0.6918),
    P("D_wa0", "m^2/s", "vapor diffusivity in air at T_wa0 and 1 atm (parameters.json)", value=2.178e-05),
    P("T_wa0", "K", "reference temperature of the diffusivity law (parameters.json)", value=273.15),
    P("n_wa", "1", "temperature exponent of the diffusivity law (parameters.json)", value=1.81),
    # derivation-fixed numbers
    P("T_off", "K", "Celsius offset 273.15 K = T_hi of S087 (S103 S1)", value=273.15, source="S087"),
    P("T_hi", "K", "highest temperature of the brief, 273.15 K (S087)", value=273.15, source="S087"),
    P("delta_w", "1", "storage-weight floor 1e-6 (S087 S6)", value=1e-06, source="S087"),
    P("delta_a", "1", "gas-factor floor and projector regularization 1e-5 (S087 S7)", value=1e-05, source="S087"),
    P("a_k", "1", "S041 thin-interface kinetic constant F_hat - K_hat = 0.5539003 (S087 S1)", value=0.5539003, source="S087"),
    P("c_g", "1", "coefficient of g'(phi) = c_g phi^2 (1-phi)^2, 30 (S087 S2)", value=30.0, source="S087"),
    P("eps_v", "1", "growth-limiter threshold 1e-3 (S087 S5)", value=0.001, source="S087"),
    P("n_rho", "1", "inverse fraction of the Gibbs-Thomson shift in the vapor accuracy target, 100 (S087 S4)", value=100.0, source="S087"),
    P("R_ref", "m", "largest ice radius whose Gibbs-Thomson shift is resolved, L_y/2 = 24 um (S087 S4)", value=2.4e-05, source="S087"),
    P("s_cap", "1", "tilt clip and range of the Q fit, 0.5 (S087)", value=0.5, source="S087"),
    P("q_2", "1", "s^2 coefficient of the Q fit (S087 S3)", value=1.9582, source="S087"),
    P("q_4", "1", "s^4 coefficient of the Q fit (S087 S3)", value=-7.5986, source="S087"),
    P("q_6", "1", "s^6 coefficient of the Q fit (S087 S3)", value=24.7965, source="S087"),
    P("q_8", "1", "s^8 coefficient of the Q fit (S087 S3)", value=-34.8477, source="S087"),
    P("p_fl", "1", "denominator floor of the phi back map, 1e-30 (S103 S7)", value=1e-30, source="S103"),
    # numbers used only in the resolution bounds
    P("h_m", "m", "mesh spacing 0.15 um: 600 x 320 square elements on 90 x 48 um (S087 S8)", value=1.5e-07, source="S087"),
    P("kappa_gmax", "1/m", "largest grain-surface curvature 1/(2.5 um) = 4.0e5 m^-1 (S091 S10)", value=400000.0, source="S091"),
    P("eps_chi", "1", "allowed (W chi)^2 thin-interface error 0.04 (S087)", value=0.04, source="S087"),
    P("R_min", "m", "smallest ice radius of curvature to be represented, 2.5 um (S087)", value=2.5e-06, source="S087"),
    P("U_imax", "1", "largest interface supersaturation in a simulation, 0.008 (S087)", value=0.008, source="S087"),
    P("eps_q", "1", "allowed relative flux error across a gas layer, 0.05 (S087)", value=0.05, source="S087"),
    P("ell_T", "m", "thinnest gas layer carrying a heat or vapor flux in a test, 25 um (S087 A3)", value=2.5e-05, source="S087"),
    P("J_k", "1", "ice-air jump coefficient 3.352 (S087)", value=3.352, source="S087"),
    P("G_g", "1", "gas-gradient coefficient 3.36120802 (S091 S12)", value=3.36120802, source="S091"),
    P("m_ra", "1", "grain-air interface-resistance coefficient 3.75318304 (S091 S13)", value=3.75318304, source="S091"),
    P("b_min", "m", "thinnest grain, neck or pore throat, 5 um (S091 A5)", value=5e-06, source="S091"),
    P("x_leak", "1", "root of the leak law at m = 4.0825, 15.614 (S091 S15)", value=15.614, source="S091"),
    P("c_ex", "1", "angle-error coefficient (pi^2-6) ln2/12 = 0.2235171 (S091 S14)", value=0.2235171, source="S091"),
    P("chi_c", "1/m", "ice-surface curvature at a contact line, 2e5 m^-1 (S087)", value=200000.0, source="S087"),
    P("eps_th", "1", "allowed contact-angle error, 2 degrees = 0.0349 rad (S087)", value=0.0349, source="S087"),
    P("ell_st", "m", "thin-feature upper bound on ell_s, 1.598 um (S091 S16)", value=1.598e-06, source="S091"),
    P("ell_sl", "m", "leak upper bound on ell_s, 2.508 um (S091 S15)", value=2.508e-06, source="S091"),
    # resolution lengths
    P("W", "m", "ice-gas interface width (numerical length)", resolution={
        "bounds": ["h_m",
                   "Min(sqrt(eps_chi)*R_min, 6*s_cap*gamma_iv*m_w/(sqrt(2)*rho_i*k_B*T_hi*U_imax), eps_q*ell_T/(2*J_k*(1 - k_a/k_i)), eps_q*ell_T/(2*G_g))"],
        "choice": "h_m", "elements_per_length": 1, "derived_in": ["S085", "S087"]}),
    P("xi_g", "m", "width of the sharpened wall indicator S_sh (numerical length)", resolution={
        "bounds": ["Max(h_m, c_ex*cos(theta)**2*h_m**2*chi_c/(eps_th*sin(theta)))",
                   "Min(eps_q*ell_T/(2*m_ra), b_min/x_leak)"],
        "choice": "h_m", "elements_per_length": 1, "derived_in": ["S087", "S091"]}),
    P("ell_s", "m", "smoothing length of psi_s (numerical length)", resolution={
        "bounds": ["h_m", "Min(sqrt(h_m/kappa_gmax), ell_st, ell_sl)"],
        "choice": "sqrt(h_m/kappa_gmax)", "elements_per_length": 1, "derived_in": ["S085", "S087", "S091"]}),
]

F = lambda name, units, expr, desc: {"name": name, "units": units, "expr": expr, "description": desc}

grad2 = lambda u: f"(grad_{u}_x**2 + grad_{u}_y**2 + grad_{u}_z**2)"
S_expr = "(2*Min(Max(psi_s, 0), 1/2))**m_sh*(1 - (2 - 2*Max(Min(psi_s, 1), 1/2))**m_sh/2)"

functions = [
    F("T_0", "K", "temp0 + T_off", "run temperature in kelvin, energy reference (S050/S091)"),
    F("C_g", "J/(m^3*K)", "p_a*M_a*c_a/(k_B*N_A*T_0)", "volumetric heat capacity of pore air at T_0 (S091 S11)"),
    F("eps_rho", "1", "gamma_iv*m_w/(n_rho*rho_i*k_B*T_0*R_ref)", "vapor accuracy target d_0(T_0)/(n_rho R_ref) (S087 S4)"),
    F("a_e", "1", "a_k - pi/4*delta_a", "kinetic constant with the projector shift (S078 S6, S087)"),
    F("m_sh", "1", "ell_s/xi_g", "sharpening exponent (S087 S8)"),
    F("P_vs", "Pa", "P_unit*exp(k_p0/T_K + k_p1 + k_p2*T_K + k_p3*T_K**2 + k_p4*T_K**3 + k_p5*log(T_K/T_unit))", "saturation vapor pressure over flat ice (parameters.json user_selected_laws)"),
    F("rho_vs", "kg/m^3", "m_w*P_vs/(k_B*T_K)", "saturation vapor density over flat ice (S085/S087)"),
    F("D_v", "m^2/s", "D_wa0*(T_K/T_wa0)**n_wa", "vapor diffusivity in air at 1 atm (parameters.json)"),
    F("d_0", "m", "gamma_iv*m_w/(rho_i*k_B*T_K)", "capillary length at the local temperature (brief 3.3)"),
    F("beta_sub", "s/m", "sqrt(2*pi*m_w/(k_B*T_K))/alpha_c", "Hertz-Knudsen coefficient (brief 3.1)"),
    F("S_sh", "1", S_expr, "sharpened wall indicator S_m(psi_s), product form (S087)"),
    F("dS_sh", "1", "m_sh*((2*Min(Max(psi_s, 0), 1/2))**(m_sh - 1) + (2 - 2*Max(Min(psi_s, 1), 1/2))**(m_sh - 1) - 1)", "dS_m/dpsi_s (S087 S9)"),
    F("gpsi_n", "1/m", f"sqrt(dS_sh**2*{grad2('psi_s')} + delta_a**2/W**2)", "floored norm of grad S_sh (S087 S10)"),
    F("F_wet", "1", "sqrt(2)*W*cos(theta)*phi*(1 - phi)*gpsi_n", "wetting term of R_phi (S087)"),
    F("w_wt", "1", "delta_w + (1 - delta_w)*S_sh", "storage weight (S087)"),
    F("a_g", "1", "delta_a + (1 - delta_a)*Min(Max(1 - phi, 0), 1)", "floored gas factor (S087)"),
    F("N_pr", "1/m^2", f"{grad2('phi')} + delta_a**2/W**2", "regularized |grad phi|^2 (S078 S1)"),
    F("G_n", "K*kg/m^3", "(grad_phi_x*(T_K*grad_rho_v_x + rho_v*grad_T_K_x) + grad_phi_y*(T_K*grad_rho_v_y + rho_v*grad_T_K_y) + grad_phi_z*(T_K*grad_rho_v_z + rho_v*grad_T_K_z))/N_pr", "projected gradient grad phi . grad(rho_v T)/N (S078 S2)"),
]
for c in "xyz":
    functions.append(F(f"J_{c}", "kg/(m^2*s)",
                       f"-D_v/T_K*(a_g*(T_K*grad_rho_v_{c} + rho_v*grad_T_K_{c}) + (1 - a_g)*grad_phi_{c}*G_n)",
                       f"{c} component of the water flux per gas-weighted area (S078 S2); physical flux S_sh J"))
functions += [
    F("k_v", "W/(m*K)", "k_i*w_wt*phi + k_a*w_wt*(1 - phi) + k_r*(1 - w_wt)", "conductivity (S087)"),
    F("C_v", "J/(m^3*K)", "c_i*rho_i*w_wt*phi + C_g*w_wt*(1 - phi) + c_r*rho_r*(1 - w_wt)", "volumetric heat capacity (S087)"),
    F("lam_c", "1", "sqrt(2)*W/(6*d_0)", "coupling constant (S087 S2)"),
    F("tau_S041", "s", "W**2*(rho_i*beta_sub + a_e*(rho_i - rho_vs)*W/D_v)/(rho_vs*d_0)", "relaxation time of S041 with a_e (S078 S6, S087)"),
    F("U_s", "1", "rho_v/rho_vs - 1", "supersaturation (S078)"),
    F("s_bar", "1", "Min(Max(lam_c*U_s, -s_cap), s_cap)", "clipped tilt (S087)"),
    F("Q_s", "1", "1 + q_2*s_bar**2 + q_4*s_bar**4 + q_6*s_bar**6 + q_8*s_bar**8", "fitted travelling-wave ratio (S087 S3)"),
    F("tau_phi", "s", "tau_S041/Q_s", "phase-field relaxation time (S087)"),
    F("rho_fl", "kg/m^3", "eps_rho*rho_vs", "floor of the limiter denominator (S078 S10)"),
    F("G_lim", "1/s", "Max(0, eps_v*rho_vs/Max(rho_v, rho_fl) - 1)*Max(phi_t, 0)", "growth limiter with floored denominator (S078 S10)"),
    F("w_dt", "1/s", "(1 - delta_w)*dS_sh*psi_s_t", "time derivative of w (S091 S2); zero in a run since psi_s_t = 0"),
    F("dm_dt", "kg/(m^3*s)", "w_dt*(rho_i*phi + a_g*rho_v) + w_wt*(rho_i*phi_t - (1 - delta_a)*rho_v*phi_t + a_g*rho_v_t)", "time derivative of the stored water w(rho_i phi + a_g rho_v) (S091 S4) with H_g = 1 on the bounded set phi in [0,1]"),
    F("dC_dt", "W/m^3", "C_v*T_K_t + (T_K - T_0)*(w_wt*(c_i*rho_i - C_g)*phi_t + (c_i*rho_i*phi + C_g*(1 - phi) - c_r*rho_r)*w_dt)", "time derivative of the sensible heat C (T - T_0) (S091 S5)"),
    F("de_dt", "W/m^3", "dC_dt + L_sub*(w_dt*a_g*rho_v - w_wt*(1 - delta_a)*rho_v*phi_t + w_wt*a_g*rho_v_t)", "time derivative of the stored energy (S091 S6) with H_g = 1 on phi in [0,1]"),
]

rho_vs0 = "m_w*P_unit*exp(k_p0/(temp0 + T_off) + k_p1 + k_p2*(temp0 + T_off) + k_p3*(temp0 + T_off)**2 + k_p4*(temp0 + T_off)**3 + k_p5*log((temp0 + T_off)/T_unit))/(k_B*(temp0 + T_off))"

fields = [
    {"name": "psi_s", "units": "1", "description": "smoothed pore indicator, psi_s - div(ell_s^2 grad psi_s) = pore_mask (S078/S091); time independent",
     "test_range": ["3/5", "9/10"], "bounds": [0, 1], "grain_value": 0},
    {"name": "phi", "units": "1", "description": "ice phase field: 1 ice, 0 gas; 0 in grains (S078 S13)",
     "test_range": ["1/5", "4/5"], "bounds": [0, 1], "grain_value": 0},
    {"name": "rho_v", "units": "kg/m^3", "description": "water vapor density per unit gas volume (S078); no meaning inside grains, where it keeps its value",
     "test_range": [f"({rho_vs0})*(1 - 1/1000)", f"({rho_vs0})*(1 + 1/1000)"], "bounds": [0, "rho_i"]},
    {"name": "T_K", "units": "K", "description": "temperature in kelvin; the contract temperature is T_K - T_off in degrees C",
     "test_range": ["temp0 + T_off - T_off/5000", "temp0 + T_off + T_off/5000"]},
]

C = "Min(Max(phi, 0), 1)"
SC = S_expr.replace("m_sh", "(ell_s/xi_g)")
p_c = "Min(Max(ice_fraction + gas_fraction, 0), 1)"
model = {
    "name": "regolith_ice_pf",
    "description": ("Phase-field model of water ice in the pores of a granular regolith (S078/S087/S091/S103; rewritten in S106). "
                    "Fields psi_s (smoothed pore indicator), phi (ice phase field), rho_v (vapor density per gas volume), T_K (temperature in K). "
                    "pore_mask enters only the psi_s equation; the contract maps use S_sh(psi_s), not pore_mask. "
                    "Notes: (1) H_g of S091 is 1 here: the bounds keep phi in [0,1], where the a_g clamp is inactive and H_g = 1 except at phi = 0, 1, where phi_t = 0 almost everywhere (S091 S7). "
                    "(2) psi_s has no time derivative in its equation; w_dt keeps the S091 chain-rule form and vanishes in a run. "
                    "(3) The G_lim floor makes vapor positivity approximate (undershoot <= 9.6e-6 rho_vs, S078 S11). "
                    "(4) The contract water ice + vapor differs from the stored water by <= delta_w rho_i + delta_a rho_v per unit volume (S103 S12). "
                    "(5) At t = 0 the solver replaces the back-mapped psi_s by the elliptic solution (S103 S13). "
                    "(6) Two xi_g bounds of S087 S14 (Yu angle trend, grain curvature) fail at xi_g = h and are test-geometry minimums, not in the bounds; the theta-dependent foot bound is also left out (it is infinite at 90 degrees)."),
    "fields": fields,
    "aux": [{"name": "pore_mask", "units": "1", "default": 1, "description": "grain geometry: 1 = pore space, 0 = grain, at the mesh nodes"}],
    "params": params,
    "functions": functions,
    "equations": {
        "psi_s": {"F0": "psi_s - pore_mask", "F1": "ell_s**2*grad_psi_s_i",
                  "description": "screened Poisson smoothing of the grain geometry (S078)"},
        "phi": {"F0": "w_wt*tau_phi*(phi_t + G_lim) + 2*S_sh*phi*(1 - phi)*(1 - 2*phi) - c_g*S_sh*lam_c*phi**2*(1 - phi)**2*U_s - F_wet",
                "F1": "W**2*S_sh*grad_phi_i",
                "description": "R_phi of S078 S12 (dimensionless)"},
        "rho_v": {"F0": "-dm_dt", "F1": ["S_sh*J_x", "S_sh*J_y", "S_sh*J_z"],
                  "description": "water mass per unit volume, R_m of S078 S3; F1 = S_sh J is the physical water flux"},
        "T_K": {"F0": "-de_dt", "F1": ["-k_v*grad_T_K_x + L_sub*S_sh*J_x", "-k_v*grad_T_K_y + L_sub*S_sh*J_y", "-k_v*grad_T_K_z + L_sub*S_sh*J_z"],
                "description": "energy per unit volume, R_e of S078 S3; F1 = -k grad T + L_sub S_sh J is the physical energy flux"},
    },
    "to_contract": {
        "ice_fraction": f"{SC}*{C}",
        "gas_fraction": f"{SC}*(1 - {C})",
        "T": "T_K - T_off",
        "rho_v": "rho_v",
    },
    "from_contract": {
        "psi_s": f"(2*Min({p_c}, 1/2))**(xi_g/ell_s)/2 + 1/2 - (2 - 2*Max({p_c}, 1/2))**(xi_g/ell_s)/2",
        "phi": "Min(Max(ice_fraction/Max(ice_fraction + gas_fraction, p_fl), 0), 1)",
        "rho_v": "rho_v",
        "T_K": "T + T_off",
    },
}

with open(OUT, "w") as f:
    json.dump(model, f, indent=1)
print("wrote", os.path.abspath(OUT), "params", len(params), "functions", len(functions))
