"""Builds model.json (S092) from S078 as consolidated by S087 and S091."""
import json

TK = "(T + 273.15)"
T0K = "(temp0 + 273.15)"
RHOVS0 = ("m_w*exp(k_p0/(temp0 + 273.15) + k_p1 + k_p2*(temp0 + 273.15) + k_p3*(temp0 + 273.15)**2"
          " + k_p4*(temp0 + 273.15)**3 + k_p5*log(temp0 + 273.15))/(k_B*(temp0 + 273.15))")
SX = "(2*Min(Max(psi_s, 0), 1/2))**(ell_s/xi_g)*(1 - (2 - 2*Max(Min(psi_s, 1), 1/2))**(ell_s/xi_g)/2)"
WX = "(delta_w + (1 - delta_w)*" + SX + ")"
PW = "Min(Max((ice_fraction + gas_fraction - delta_w)/(1 - delta_w), 0), 1)"
SK = "(k_i/k_a)"
G_G = ("(1/sqrt(2))*({s}**3*({s}**2 - 5*{s} + 10)*log({s})/({s} - 1)**5"
       " + 3*{s}*({s}**2 - 6*{s} + 1)/(2*({s} - 1)**4))").format(s=SK)
M_RA = "(log((k_r + k_a)/(2*k_a)) - k_a*log(2*k_r/(k_r + k_a))/k_r)"
C_ANG = "((pi**2 - 6)*log(2)/12)"
D0_HI = "(gamma_iv*m_w/(rho_i*k_B*273.15))"

PJ = "parameters.json"


def P(name, units, value=None, desc="", source=None, **kw):
    d = {"name": name, "units": units}
    if desc:
        d["description"] = desc
    if value is not None:
        d["value"] = value
    if source:
        d["source"] = source
    d.update(kw)
    return d


params = [
    # run conditions
    P("temp0", "K", desc="run temperature T_0 (degrees C), supplied by the solver; energy reference of e_t", **{"from": "temp0"}),
    P("alpha_c", "1", desc="condensation coefficient, run condition in [1e-4, 1]", condition="alpha_c"),
    P("theta", "radian", desc="Young contact angle of ice on the grain (radians), run condition in [20, 160] degrees", condition="theta"),
    # parameters.json
    P("rho_i", "kg/m^3", 919.0, "ice density (parameters.json ice.rho_i)"),
    P("k_i", "W/(m*K)", 2.29, "ice conductivity (parameters.json ice.k_i)"),
    P("c_i", "J/(kg*K)", 1960.0, "ice specific heat (parameters.json ice.c_i)"),
    P("M_a", "kg/mol", 0.0289644, "molar mass of dry air (parameters.json pore_gas_air.M_a)"),
    P("k_a", "W/(m*K)", 0.02, "air conductivity (parameters.json pore_gas_air.k_a)"),
    P("c_a", "J/(kg*K)", 1044.0, "air specific heat at constant pressure (parameters.json pore_gas_air.c_a)"),
    P("p_a", "Pa", 101325.0, "pore gas pressure, 1 atm (parameters.json conditions.pressure)"),
    P("rho_r", "kg/m^3", 2900.0, "grain density (parameters.json regolith.rho_r)"),
    P("k_r", "W/(m*K)", 1.7, "grain conductivity (parameters.json regolith.k_r)"),
    P("c_r", "J/(kg*K)", 840.0, "grain specific heat (parameters.json regolith.c_r)"),
    P("L_sub", "J/kg", 2830000.0, "latent heat of sublimation (parameters.json)"),
    P("gamma_iv", "J/m^2", 0.109, "ice-vapor surface energy (parameters.json)"),
    P("m_w", "kg", 2.9915e-26, "mass of a water molecule (parameters.json)"),
    P("k_B", "J/K", 1.380649e-23, "Boltzmann constant (parameters.json)"),
    P("N_A", "1/mol", 6.02214076e+23, "Avogadro constant (parameters.json)"),
    P("k_p0", "K", -5865.0, "vapor-pressure law coefficient (parameters.json user_selected_laws)"),
    P("k_p1", "1", 22.24, "vapor-pressure law coefficient (parameters.json user_selected_laws)"),
    P("k_p2", "1/K", 0.01375, "vapor-pressure law coefficient (parameters.json user_selected_laws)"),
    P("k_p3", "1/K^2", -3.403e-05, "vapor-pressure law coefficient (parameters.json user_selected_laws)"),
    P("k_p4", "1/K^3", 2.697e-08, "vapor-pressure law coefficient (parameters.json user_selected_laws)"),
    P("k_p5", "1", 0.6918, "vapor-pressure law coefficient of ln T (parameters.json user_selected_laws)"),
    P("D_wa0", "m^2/s", 2.178e-05, "vapor diffusivity in air at T_wa0 and 1 atm (parameters.json user_selected_laws)"),
    P("T_wa0", "K", 273.15, "reference temperature of the diffusivity law (parameters.json user_selected_laws)"),
    P("n_wa", "1", 1.81, "temperature exponent of the diffusivity law (parameters.json user_selected_laws)"),
    # numbers fixed by derivation steps
    P("n_rho", "1", 100.0, "inverse fraction of the Gibbs-Thomson shift that sets the vapor accuracy target eps_rho = d_0(T_0)/(n_rho R_ref) (S087 S4)", "S087"),
    P("R_ref", "m", 2.4e-05, "largest ice radius whose Gibbs-Thomson shift is resolved, L_y/2 = 24 um (S087 S4)", "S087"),
    P("c_g", "1", 30.0, "coefficient of g'(phi) = c_g phi^2 (1-phi)^2, the inverse of int_0^1 p^2(1-p)^2 dp (S087 S2)", "S087"),
    P("a_k", "1", 0.5539003, "S041 thin-interface kinetic constant F_hat - K_hat (S087 S1)", "S087"),
    P("delta_w", "1", 1e-06, "storage-weight floor of w (S087 S6)", "S087"),
    P("delta_a", "1", 1e-05, "gas-factor floor and projector regularization (S087 S7)", "S087"),
    P("eps_v", "1", 0.02, "growth-limiter threshold: vapor below eps_v rho_vs throttles growth; S087 S5 admissible range eps_rho < eps_v < 0.998 and S087's requirement eps_v >= 0.0172 for e_neg <= eps_rho, rounded to 0.02 as S087 proposes", "S087"),
    P("q_2", "1", 1.9582, "s^2 coefficient of the Q(s) fit (S087 S3)", "S087"),
    P("q_4", "1", -7.5986, "s^4 coefficient of the Q(s) fit (S087 S3)", "S087"),
    P("q_6", "1", 24.7965, "s^6 coefficient of the Q(s) fit (S087 S3)", "S087"),
    P("q_8", "1", -34.8477, "s^8 coefficient of the Q(s) fit (S087 S3)", "S087"),
    P("s_cap", "1", 0.5, "clip of the tilt s_bar and range of the Q fit (S087)", "S087"),
    P("h_m", "m", 1.5e-07, "mesh spacing h = L_x/600 = 0.15 um, 600 x 320 elements for the 90 x 48 um sample (S087 S8)", "S087"),
    P("x_leak", "1", 15.614, "root of the S049 S9 leak law at m = 4.0825 (S087 S12, S091 S15); xi_g <= b_min/x_leak", "S087"),
    P("b_min", "m", 5e-06, "thinnest grain, neck or pore throat of the tests (S087 A3)", "S087"),
    P("J_k", "1", 3.352, "ice-air heat-jump coefficient (S042, used in the W bound of S087)", "S087"),
    P("eps_q", "1", 0.05, "allowed relative flux error across a gas layer (S087 A3)", "S087"),
    P("ell_T", "m", 2.5e-05, "thinnest gas layer carrying a heat or vapor flux in a test (S087 A3)", "S087"),
    P("eps_chi", "1", 0.04, "allowed (W chi)^2 (S087 A3)", "S087"),
    P("R_min", "m", 2.5e-06, "smallest ice radius of curvature to be represented (S087 A3)", "S087"),
    P("U_imax", "1", 0.008, "largest interface supersaturation in a simulation (S087 S13)", "S087"),
    P("chi_c", "1/m", 200000.0, "ice-surface curvature at a contact line (S087)", "S087"),
    P("R_gmin", "m", 2.5e-06, "smallest grain radius; kappa_gmax = 1/R_gmin (S091 S10)", "S091"),
    P("ell_thin", "m", 1.598e-06, "thin-feature upper bound on ell_s: b_th(ell_s) = b_min (S091 S16, ell_st)", "S091"),
    P("ell_leak", "m", 2.508e-06, "leak upper bound on ell_s: m_l xi_g with x_leak(m_l) xi_g = b_min (S091 S15, ell_sl)", "S091"),
    # resolution lengths
    P("W", "m", desc="ice-gas interface width (numerical length); value W = h (S087 S8). Bounds: lower delta_a n_rho R_ref (wetting floor, S087 S7); upper min of the curvature, heat-jump (J_k), gas-gradient (G_g, closed form of S091 S12) and Gibbs-Thomson tilt bounds (S087 S13)",
      resolution={"bounds": ["delta_a*n_rho*R_ref",
                             "Min(sqrt(eps_chi)*R_min, eps_q*ell_T/(2*J_k*(1 - k_a/k_i)), eps_q*ell_T/(2*" + G_G + "), 6*s_cap*" + D0_HI + "/(sqrt(2)*U_imax))"],
                  "choice": "h_m", "elements_per_length": 1, "derived_in": ["S087", "S091"]}),
    P("xi_g", "m", desc="width of the sharpened wall indicator (numerical length); value xi_g = h, mesh rule xi_g >= h (S087 S8). Bounds: lower the contact-angle bound c_ang cos^2 W^2 chi_c/(eps_th sin) with c_ang = c_ex = (pi^2-6) ln2/12 (S091 S14) and eps_th = 2 degrees; upper min of the heat bound eps_q ell_T/(2 m_ra) (m_ra closed form of S091 S13) and the leak bound b_min/x_leak (S091 S15). The foot, Yu and grain-curvature bounds of S087 S14 are not imposed here (see the model description)",
      resolution={"bounds": [C_ANG + "*cos(theta)**2*W**2*chi_c/((pi/90)*sin(theta))",
                             "Min(eps_q*ell_T/(2*" + M_RA + "), b_min/x_leak)"],
                  "choice": "h_m", "elements_per_length": 1, "derived_in": ["S087", "S091"]}),
    P("ell_s", "m", desc="smoothing length of psi_s (numerical length); value sqrt(2 delta_g/kappa_gmax) with delta_g = h/2 and kappa_gmax = 1/R_gmin, i.e. sqrt(h R_gmin) = 0.6124 um (S087 S8, S091 S10). Bounds: lower xi_g (m >= 1, S087 S9/S15); upper min of the curved-wall shift sqrt(2 delta_g/kappa_gmax), ell_thin and ell_leak (S087 S15, S091 S15-S16). Mesh rule ell_s >= h",
      resolution={"bounds": ["xi_g", "Min(sqrt(2*(h_m/2)/(1/R_gmin)), ell_thin, ell_leak)"],
                  "choice": "sqrt(2*(h_m/2)/(1/R_gmin))", "elements_per_length": 1, "derived_in": ["S087", "S091"]}),
]

F = []


def fn(name, units, expr, desc=""):
    d = {"name": name, "units": units, "expr": expr}
    if desc:
        d["description"] = desc
    F.append(d)


fn("TK", "K", "T + 273.15", "temperature in kelvin (the field T is in degrees C)")
fn("T0K", "K", "temp0 + 273.15", "run temperature T_0 in kelvin")
fn("cos_th", "1", "cos(theta)", "cosine of the contact angle")
fn("C_g", "J/(m^3*K)", "p_a*M_a*c_a/(k_B*N_A*T0K)", "volumetric heat capacity of the pore air at T_0, rho_a(T_0) c_a (S091 S11)")
fn("P_vs", "Pa", "exp(k_p0/TK + k_p1 + k_p2*TK + k_p3*TK**2 + k_p4*TK**3 + k_p5*log(TK))", "saturation vapor pressure over flat ice (parameters.json user_selected_laws)")
fn("rho_vs", "kg/m^3", "m_w*P_vs/(k_B*TK)", "saturation vapor density over flat ice (ideal gas)")
fn("D_v", "m^2/s", "D_wa0*(TK/T_wa0)**n_wa", "vapor diffusivity in air at 1 atm (parameters.json user_selected_laws)")
fn("beta_sub", "s/m", "sqrt(2*pi*m_w/(k_B*TK))/alpha_c", "Hertz-Knudsen coefficient (parameters.json interface_relations)")
fn("m_sh", "1", "ell_s/xi_g", "sharpening exponent ell_s/xi_g (S087 S8)")
fn("c_m", "1", "Min(Max(psi_s, 0), 1/2)", "clamped argument c of S_m (S087 S9)")
fn("d_m", "1", "Max(Min(psi_s, 1), 1/2)", "clamped argument d of S_m (S087 S9)")
fn("S_sh", "1", "(2*c_m)**m_sh*(1 - (2 - 2*d_m)**m_sh/2)", "sharpened wall indicator psi = S_m(psi_s) (S078/S087)")
fn("dS_sh", "1", "m_sh*((2*c_m)**(m_sh - 1) + (2 - 2*d_m)**(m_sh - 1) - 1)", "dS_m/dpsi_s (S087 S9)")
fn("w_wt", "1", "delta_w + (1 - delta_w)*S_sh", "storage weight w (S078/S087)")
fn("w_dt", "1/s", "(1 - delta_w)*dS_sh*psi_s_t", "time derivative of w (S091 S2); zero for the time-independent psi_s (S091 S1)")
fn("a_g", "1", "delta_a + (1 - delta_a)*Min(Max(1 - phi, 0), 1)", "floored, clamped gas factor (S078/S087)")
fn("H_g", "1", "1", "derivative of the clamp Min(Max(1-phi,0),1) with respect to (1-phi), written as the constant 1: exact inside the bounds on phi (0 < phi < 1); conservation is unaffected (S091 S7)")
fn("gpsi_n", "1/m", "sqrt(dS_sh**2*(grad_psi_s_x**2 + grad_psi_s_y**2 + grad_psi_s_z**2) + delta_a**2/W**2)", "floored norm of grad psi (S087 S10)")
fn("F_wet", "1", "sqrt(2)*W*cos_th*phi*(1 - phi)*gpsi_n", "wetting term of R_phi (S087 S11)")
fn("N_pr", "1/m^2", "grad_phi_x**2 + grad_phi_y**2 + grad_phi_z**2 + delta_a**2/W**2", "regularized |grad phi|^2 (S078 S1)")
fn("gRT_x", "K*kg/m^4", "TK*grad_rho_v_x + rho_v*grad_T_x", "x component of grad(rho_v T), T in kelvin")
fn("gRT_y", "K*kg/m^4", "TK*grad_rho_v_y + rho_v*grad_T_y", "y component of grad(rho_v T)")
fn("gRT_z", "K*kg/m^4", "TK*grad_rho_v_z + rho_v*grad_T_z", "z component of grad(rho_v T)")
fn("G_n", "K*kg/m^3", "(grad_phi_x*gRT_x + grad_phi_y*gRT_y + grad_phi_z*gRT_z)/N_pr", "projected gradient (S078 S2)")
fn("J_x", "kg/(m^2*s)", "-D_v/TK*(a_g*gRT_x + (1 - a_g)*grad_phi_x*G_n)", "water flux per gas-weighted area, x (S078 S2)")
fn("J_y", "kg/(m^2*s)", "-D_v/TK*(a_g*gRT_y + (1 - a_g)*grad_phi_y*G_n)", "water flux per gas-weighted area, y (S078 S2)")
fn("J_z", "kg/(m^2*s)", "-D_v/TK*(a_g*gRT_z + (1 - a_g)*grad_phi_z*G_n)", "water flux per gas-weighted area, z (S078 S2)")
fn("k_v", "W/(m*K)", "k_i*w_wt*phi + k_a*w_wt*(1 - phi) + k_r*(1 - w_wt)", "conductivity (S078)")
fn("C_v", "J/(m^3*K)", "c_i*rho_i*w_wt*phi + C_g*w_wt*(1 - phi) + c_r*rho_r*(1 - w_wt)", "volumetric heat capacity (S078)")
fn("U_s", "1", "rho_v/rho_vs - 1", "supersaturation (S078)")
fn("eps_rho", "1", "gamma_iv*m_w/(n_rho*rho_i*k_B*T0K*R_ref)", "vapor accuracy target d_0(T_0)/(n_rho R_ref) (S087 S4)")
fn("rho_fl", "kg/m^3", "eps_rho*rho_vs", "floor of the limiter denominator (S078 S10)")
fn("G_lim", "1/s", "Max(0, eps_v*rho_vs/Max(rho_v, rho_fl) - 1)*Max(phi_t, 0)", "growth limiter (S078 S10)")
fn("lam_c", "1", "sqrt(2)*W*rho_i*k_B*TK/(6*gamma_iv*m_w)", "coupling constant sqrt2 W/(6 d_0) (S078 S6, S087 S2)")
fn("s_bar", "1", "Min(Max(lam_c*U_s, -s_cap), s_cap)", "clipped tilt (S078)")
fn("Q_s", "1", "1 + q_2*s_bar**2 + q_4*s_bar**4 + q_6*s_bar**6 + q_8*s_bar**8", "fitted travelling-wave ratio Q(s_bar) (S087 S3)")
fn("a_e", "1", "a_k - pi/4*delta_a", "kinetic constant with the projector shift (S078 S6)")
fn("tau_S041", "s", "W**2*rho_i*k_B*TK*(rho_i*beta_sub + a_e*(rho_i - rho_vs)*W/D_v)/(rho_vs*gamma_iv*m_w)", "relaxation time of S041 with a_e (S078 S6)")
fn("tau_phi", "s", "tau_S041/Q_s", "relaxation time (S078)")
fn("dm_dt", "kg/(m^3*s)", "w_dt*(rho_i*phi + a_g*rho_v) + w_wt*(rho_i*phi_t - (1 - delta_a)*H_g*rho_v*phi_t + a_g*rho_v_t)", "time derivative of the stored water mass m_t = w(rho_i phi + a_g rho_v) (S091 S4)")
fn("dC_dt", "W/m^3", "C_v*T_t + (TK - T0K)*(w_wt*(c_i*rho_i - C_g)*phi_t + (c_i*rho_i*phi + C_g*(1 - phi) - c_r*rho_r)*w_dt)", "time derivative of the sensible heat C (T - T_0) (S091 S5)")
fn("de_dt", "W/m^3", "dC_dt + L_sub*(w_dt*a_g*rho_v - w_wt*(1 - delta_a)*H_g*rho_v*phi_t + w_wt*a_g*rho_v_t)", "time derivative of the stored energy C (T - T_0) + L_sub w a_g rho_v (S091 S6)")

model = {
    "name": "regolith_ice_pf",
    "description": (
        "Pore-scale phase-field model of water ice in a granular regolith (S078 as consolidated by S087 and S091; retry of S088). "
        "Fields: psi_s (smoothed pore indicator, screened Poisson of pore_mask), phi (ice phase field, 1 ice, 0 gas, 0 in grains), "
        "rho_v (vapor density per unit gas volume, kg m^-3) and T (temperature, degrees C). Equations: R_psi_s = psi_s - pore_mask - div(ell_s^2 grad psi_s); "
        "R_phi = w tau_phi (phi_t + G_lim) - div(psi W^2 grad phi) + psi f'(phi) - psi lam_c g'(phi) U - F_wet; "
        "R_m = -dm_dt - div(psi J) (F1 = psi J, the physical water flux); R_e = -de_dt - div(-k grad T + L_sub psi J) (F1 the physical energy flux). "
        "Storage derivatives dm_dt, dC_dt, de_dt and w_dt are S091's chain-rule forms; H_g is the constant 1: exact inside the bounds on phi; conservation is unaffected (S091 S7). "
        "Laws rho_vs (via P_vs) and D_v are the parameters.json user_selected_laws. "
        "Bounds of xi_g: S087 S14 found the Yu angle-trend bound (contact length >= 7.35 um) and the grain-curvature bound (grain radius >= 3.0 um) violated at xi_g = h; "
        "they are test-geometry minimums and are not imposed. The foot bound (xi_g <= (eps_c ell_c sin(theta) - F_hat W)/|cos(theta)|) is not imposed because it is unbounded at theta = 90 degrees; it holds at 20 degrees (1.77e-7 m)."),
    "fields": [
        {"name": "psi_s", "units": "1", "description": "smoothed pore indicator (S049/S078), in [0, 1] by the maximum principle; time independent",
         "test_range": ["3/5", "9/10"], "bounds": [0, 1]},
        {"name": "phi", "units": "1", "description": "ice phase field: 1 in ice, 0 in gas; 0 inside grains",
         "test_range": ["1/5", "4/5"], "bounds": [0, 1], "grain_value": 0},
        {"name": "rho_v", "units": "kg/m^3", "description": "water vapor density per unit gas volume; no meaning inside grains (frozen there)",
         "test_range": ["(99/100)*" + RHOVS0, "(101/100)*" + RHOVS0], "bounds": [0, "rho_i"]},
        {"name": "T", "units": "K", "description": "temperature in degrees C (the solver's convention), physical everywhere",
         "test_range": ["temp0 - 1/2", "temp0 + 1/2"]},
    ],
    "aux": [{"name": "pore_mask", "units": "1", "default": 1, "description": "grain geometry: 1 = pore space, 0 = grain, sampled at the mesh nodes; source of psi_s"}],
    "params": params,
    "functions": F,
    "equations": {
        "psi_s": {"F0": "psi_s - pore_mask", "F1": "ell_s**2*grad_psi_s_i", "description": "screened Poisson smoothing of pore_mask (S078 R_psi_s)"},
        "phi": {"F0": "w_wt*tau_phi*(phi_t + G_lim) + 2*S_sh*phi*(1 - phi)*(1 - 2*phi) - c_g*S_sh*lam_c*phi**2*(1 - phi)**2*U_s - F_wet",
                "F1": "W**2*S_sh*grad_phi_i", "description": "phase-field equation R_phi (S078 S12)"},
        "rho_v": {"F0": "-dm_dt", "F1": ["S_sh*J_x", "S_sh*J_y", "S_sh*J_z"],
                  "description": "water mass balance R_m per unit volume; F1 = psi J is the physical water flux (S078 S3, S091 S4)"},
        "T": {"F0": "-de_dt", "F1": ["-k_v*grad_T_x + L_sub*S_sh*J_x", "-k_v*grad_T_y + L_sub*S_sh*J_y", "-k_v*grad_T_z + L_sub*S_sh*J_z"],
              "description": "energy balance R_e per unit volume; F1 = -k grad T + L_sub psi J is the physical energy flux (S078 S3, S091 S6)"},
    },
    "to_contract": {
        "ice_fraction": WX + "*phi",
        "gas_fraction": WX + "*(1 - phi)",
        "T": "T",
        "rho_v": "rho_v",
    },
    "from_contract": {
        "psi_s": "(2*Min(" + PW + ", 1/2))**(xi_g/ell_s)/2 + 1/2 - (2 - 2*Max(" + PW + ", 1/2))**(xi_g/ell_s)/2",
        "phi": "ice_fraction/(ice_fraction + gas_fraction)",
        "rho_v": "rho_v",
        "T": "T",
    },
}

with open("model.json", "w") as f:
    json.dump(model, f, indent=1)
print("wrote model.json:", len(params), "params,", len(F), "functions")
