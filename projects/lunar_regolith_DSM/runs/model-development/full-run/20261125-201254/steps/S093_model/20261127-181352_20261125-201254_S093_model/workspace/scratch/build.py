"""Writes model.json from the S078/S085/S087/S091 derivations, with every
log/exp argument dimensionless and every Max/Min/Add argument in one unit."""
import json

P = []


def par(name, units, desc, **kw):
    d = {"name": name, "units": units, "description": desc}
    d.update(kw)
    P.append(d)


PJ = "parameters.json"
# --- solver-supplied and run conditions
par("temp0", "K", "run temperature in degrees C (solver convention)", **{"from": "temp0"})
par("T_off", "K", "offset from degrees C to kelvin; unit conversion", value=273.15)
par("T_u", "K", "unit temperature, makes the arguments of log and exp in P_vs dimensionless; unit constant", value=1.0)
par("P_u", "Pa", "unit pressure, gives the dimensionless exp(...) of the user-selected law its unit Pa; unit constant", value=1.0)
par("alpha_c", "1", "condensation coefficient (run condition)", condition="alpha_c")
par("theta", "radian", "contact angle of ice on the grain, radians (run condition)", condition="theta")
# --- parameters.json
par("rho_i", "kg/m^3", PJ + " ice.rho_i", value=919.0)
par("k_i", "W/(m*K)", PJ + " ice.k_i", value=2.29)
par("c_i", "J/(kg*K)", PJ + " ice.c_i", value=1960.0)
par("T_m", "K", PJ + " ice.T_m, melting temperature in degrees C (solver convention)", value=0.0)
par("T_lo_C", "K", PJ + " conditions.temperature lower end, degrees C (solver convention)", value=-80.0)
par("dT_s", "K", PJ + " conditions.temperature note: temperature differences within one simulation below 1 K", value=1.0)
par("p_a", "Pa", PJ + " conditions.pressure", value=101325.0)
par("M_a", "kg/mol", PJ + " pore_gas_air.M_a", value=0.0289644)
par("k_a", "W/(m*K)", PJ + " pore_gas_air.k_a", value=0.02)
par("c_a", "J/(kg*K)", PJ + " pore_gas_air.c_a", value=1044.0)
par("rho_r", "kg/m^3", PJ + " regolith.rho_r", value=2900.0)
par("k_r", "W/(m*K)", PJ + " regolith.k_r", value=1.7)
par("c_r", "J/(kg*K)", PJ + " regolith.c_r", value=840.0)
par("L_sub", "J/kg", PJ + " water_vapor_and_phase_change.L_sub", value=2830000.0)
par("gamma_iv", "J/m^2", PJ + " water_vapor_and_phase_change.gamma_iv", value=0.109)
par("m_w", "kg", PJ + " water_vapor_and_phase_change.m_w", value=2.9915e-26)
par("k_p0", "K", PJ + " user_selected_laws.k_p0", value=-5865.0)
par("k_p1", "1", PJ + " user_selected_laws.k_p1", value=22.24)
par("k_p2", "1/K", PJ + " user_selected_laws.k_p2", value=0.01375)
par("k_p3", "1/K^2", PJ + " user_selected_laws.k_p3", value=-3.403e-05)
par("k_p4", "1/K^3", PJ + " user_selected_laws.k_p4", value=2.697e-08)
par("k_p5", "1", PJ + " user_selected_laws.k_p5 (coefficient of ln(T/1 K))", value=0.6918)
par("D_wa0", "m^2/s", PJ + " user_selected_laws.D_wa0", value=2.178e-05)
par("T_wa0", "K", PJ + " user_selected_laws.T_wa0", value=273.15)
par("n_wa", "1", PJ + " user_selected_laws.n_wa", value=1.81)
par("k_B", "J/K", PJ + " constants.k_B", value=1.380649e-23)
par("N_A", "1/mol", PJ + " constants.N_A", value=6.02214076e+23)
# --- numbers fixed by derivation steps
par("delta_w", "1", "storage-weight floor (S087 S6)", value=1e-06, source="S087")
par("delta_a", "1", "gas-factor floor and projector regularization (S087 S7)", value=1e-05, source="S087")
par("eps_v", "1", "growth-limiter threshold (S087 S5)", value=0.001, source="S087")
par("n_rho", "1", "inverse fraction of the Gibbs-Thomson shift in eps_rho (S087 S4)", value=100.0, source="S087")
par("L_y", "m", "sample length in y, 48 um; R_ref = L_y/2 (S087 S4)", value=4.8e-05, source="S087")
par("c_g", "1", "coefficient of g'(phi) = c_g phi^2 (1-phi)^2 (S087 S2)", value=30.0, source="S087")
par("K_hat", "1", "solvability integral of S041, recomputed in S087 S1", value=-0.0637712, source="S087")
par("q_2", "1", "s^2 coefficient of the Q fit (S087 S3)", value=1.9582, source="S087")
par("q_4", "1", "s^4 coefficient of the Q fit (S087 S3)", value=-7.5986, source="S087")
par("q_6", "1", "s^6 coefficient of the Q fit (S087 S3)", value=24.7965, source="S087")
par("q_8", "1", "s^8 coefficient of the Q fit (S087 S3)", value=-34.8477, source="S087")
par("s_cap", "1", "tilt clip and range of the Q fit (S087)", value=0.5, source="S087")
par("h_m", "m", "mesh spacing 0.15 um, 600 x 320 square elements on 90 x 48 um (S087 S8)", value=1.5e-07, source="S087")
par("R_gmin", "m", "smallest grain radius, 2.5 um (S091 S10)", value=2.5e-06, source="S091")
par("H_g", "1", "derivative of the a_g clamp Min(Max(1-phi,0),1) with respect to (1-phi): 1 on 0<phi<1, which the phi bounds [0,1] keep; its value at the kinks phi = 0, 1 never enters the conserved totals (S091 S3, S7; H_g = 1 option of S091)", value=1.0, source="S091")
# --- numbers in the resolution-length bounds
par("eps_chi", "1", "allowed (W chi)^2 (S087)", value=0.04, source="S087")
par("R_min", "m", "smallest ice radius of curvature to be represented (S087)", value=2.5e-06, source="S087")
par("eps_q", "1", "allowed relative flux error across a gas layer (S087)", value=0.05, source="S087")
par("ell_T", "m", "thinnest gas layer carrying a heat or vapor flux in a test (S087)", value=2.5e-05, source="S087")
par("J_k", "1", "ice-air jump coefficient (S087)", value=3.352, source="S087")
par("U_imax", "1", "largest interface supersaturation in a simulation (S087)", value=0.008, source="S087")
par("eps_c", "1", "allowed relative contact-length error (S087)", value=0.1, source="S087")
par("ell_c", "m", "smallest ice-grain contact length to be represented (S087)", value=7e-06, source="S087")
par("chi_c", "1/m", "ice-surface curvature at a contact line (S087)", value=200000.0, source="S087")
par("b_min", "m", "thinnest grain, neck or pore throat (S091 S15)", value=5e-06, source="S091")
par("x_leak", "1", "root of the S049 S9 leak law at m = 4.0825 (S091 S15)", value=15.614, source="S091")
par("ell_st", "m", "thin-feature upper bound on ell_s (S091 S16)", value=1.598e-06, source="S091")
par("m_l", "1", "largest sharpening exponent of the leak law (S091 S15)", value=16.721, source="S091")

# closed forms used in the bounds (S091 S12-S14)
s_k = "(k_i/k_a)"
G_g = (f"(({s_k}**3*({s_k}**2 - 5*{s_k} + 10)*log({s_k})/({s_k} - 1)**5"
       f" + 3*{s_k}*({s_k}**2 - 6*{s_k} + 1)/(2*({s_k} - 1)**4))/2**(1/2))")
m_ra = "(log((k_r + k_a)/(2*k_a)) - k_a*log(2*k_r/(k_r + k_a))/k_r)"
c_ex = "((pi**2 - 6)*log(2)/12)"
F_hat = "(log(2)/2**(1/2))"
eps_th = "(pi/90)"
d0_hi = "(gamma_iv*m_w/(rho_i*k_B*(T_m + T_off)))"
ell_s_choice = "(h_m*R_gmin)**(1/2)"

par("W", "m", "ice-gas interface width (resolution length); bounds: mesh rule W >= h (S087 S8); curvature, coupling and heat-flux upper bounds (S087 S13, S085 S6, S091 S12)",
    resolution={
        "bounds": ["h_m",
                   f"Min(eps_chi**(1/2)*R_min, 6*s_cap*{d0_hi}/(2**(1/2)*U_imax), eps_q*ell_T/(2*J_k*(1 - k_a/k_i)), eps_q*ell_T/(2*{G_g}))"],
        "choice": "h_m", "elements_per_length": 1, "derived_in": ["S085", "S087", "S091"]})
par("xi_g", "m", "width of the sharpened wall indicator (resolution length); bounds: mesh rule and contact-angle lower bound; heat, leak, foot and m >= 1 upper bounds (S087 S8, S12, S14, S15; S091 S13-S15). Not included: the two bounds S087 S14 reports as failing at xi_g = h (xi_g kappa_gmax <= 0.05 and the Yu angle trend), see the questions of S087",
    resolution={
        "bounds": [f"Max(h_m, {c_ex}*cos(theta)**2*h_m**2*chi_c/({eps_th}*sin(theta)))",
                   f"Min(eps_q*ell_T/(2*{m_ra}), b_min/x_leak, (eps_c*ell_c*sin(theta) - {F_hat}*h_m)/Max(Abs(cos(theta)), h_m/ell_c), {ell_s_choice})"],
        "choice": "h_m", "elements_per_length": 1, "derived_in": ["S087", "S091"]})
par("ell_s", "m", "smoothing length of psi_s (resolution length); value rule sqrt(2 delta_g/kappa_gmax) with delta_g = h/2, kappa_gmax = 1/R_gmin; bounds: mesh rule ell_s >= h, curved-wall shift, thin-feature and leak upper bounds (S087 S8, S15; S091 S15, S16)",
    resolution={
        "bounds": ["h_m", f"Min({ell_s_choice}, ell_st, m_l*h_m)"],
        "choice": ell_s_choice, "elements_per_length": 4.0825, "derived_in": ["S087", "S091"]})

F = []


def fn(name, units, expr, desc):
    F.append({"name": name, "units": units, "expr": expr, "description": desc})


fn("TK", "K", "T + T_off", "temperature in kelvin; T is in degrees C in the solver")
fn("T_0", "K", "temp0 + T_off", "run temperature in kelvin, energy reference (S050, S091)")
fn("C_g", "J/(m^3*K)", "p_a*M_a*c_a/(k_B*N_A*T_0)", "volumetric heat capacity of the pore air at T_0, ideal gas (S091 S11)")
fn("kappa_gmax", "1/m", "1/R_gmin", "largest grain-surface curvature (S091 S10); its value rule is used in ell_s as sqrt(h_m R_gmin)")
fn("R_ref", "m", "L_y/2", "largest ice radius whose Gibbs-Thomson shift is resolved (S087 S4)")
fn("P_vs", "Pa", "P_u*exp(k_p0/TK + k_p1 + k_p2*TK + k_p3*TK**2 + k_p4*TK**3 + k_p5*log(TK/T_u))",
   "saturation vapor pressure over flat ice, parameters.json user_selected_laws.vapor_pressure_ice, with T/(1 K) inside the log and the result times 1 Pa (same value)")
fn("rho_vs", "kg/m^3", "m_w*P_vs/(k_B*TK)", "saturation vapor density over flat ice")
fn("D_v", "m^2/s", "D_wa0*(TK/T_wa0)**n_wa", "vapor diffusivity in air, parameters.json user_selected_laws.vapor_diffusivity")
fn("beta_sub", "s/m", "(2*pi*m_w/(k_B*TK))**(1/2)/alpha_c", "kinetic coefficient (parameters.json interface_relations)")
fn("d_0", "m", "gamma_iv*m_w/(rho_i*k_B*TK)", "capillary length at the local temperature")
fn("m_sh", "1", "ell_s/xi_g", "sharpening exponent (S087 S8)")
fn("S_sh", "1", "(2*Min(Max(psi_s, 0), 1/2))**m_sh*(1 - (2 - 2*Max(Min(psi_s, 1), 1/2))**m_sh/2)", "sharpened wall indicator psi = S_m(psi_s) (S078, S087)")
fn("dS_sh", "1", "m_sh*((2*Min(Max(psi_s, 0), 1/2))**(m_sh - 1) + (2 - 2*Max(Min(psi_s, 1), 1/2))**(m_sh - 1) - 1)", "dS_m/dpsi_s (S087 S9)")
fn("w_wt", "1", "delta_w + (1 - delta_w)*S_sh", "pore weight (S078)")
fn("a_g", "1", "delta_a + (1 - delta_a)*Min(Max(1 - phi, 0), 1)", "gas factor (S078)")
fn("gpsi_n", "1/m", "(dS_sh**2*(grad_psi_s_x**2 + grad_psi_s_y**2 + grad_psi_s_z**2) + delta_a**2/W**2)**(1/2)", "floored |grad psi| (S087 S10)")
fn("F_wet", "1", "2**(1/2)*W*cos(theta)*phi*(1 - phi)*gpsi_n", "wetting term of R_phi (S087 S11)")
fn("N_pr", "1/m^2", "grad_phi_x**2 + grad_phi_y**2 + grad_phi_z**2 + delta_a**2/W**2", "regularized |grad phi|^2 (S078 S1)")
for c in "xyz":
    fn(f"gq_{c}", "K*kg/m^4", f"TK*grad_rho_v_{c} + rho_v*grad_T_{c}", f"{c} component of grad(rho_v T), T in kelvin")
fn("G_n", "K*kg/m^3", "(grad_phi_x*gq_x + grad_phi_y*gq_y + grad_phi_z*gq_z)/N_pr", "projected gradient (S078 S2)")
for c in "xyz":
    fn(f"J_{c}", "kg/(m^2*s)", f"-D_v*(a_g*gq_{c} + (1 - a_g)*grad_phi_{c}*G_n)/TK", f"{c} component of the water flux per gas-weighted area (S078 S2)")
fn("k_v", "W/(m*K)", "k_i*w_wt*phi + k_a*w_wt*(1 - phi) + k_r*(1 - w_wt)", "conductivity (S078)")
fn("C_v", "J/(m^3*K)", "c_i*rho_i*w_wt*phi + C_g*w_wt*(1 - phi) + c_r*rho_r*(1 - w_wt)", "volumetric heat capacity (S078)")
fn("U_s", "1", "rho_v/rho_vs - 1", "supersaturation: vapor density over saturation vapor density (S078)")
fn("eps_rho", "1", "gamma_iv*m_w/(n_rho*rho_i*k_B*T_0*R_ref)", "vapor accuracy target d_0(T_0)/(n_rho R_ref) (S087 S4)")
fn("rho_fl", "kg/m^3", "eps_rho*rho_vs", "floor of the G_lim denominator (S078 S10)")
fn("G_lim", "1/s", "Max(0, eps_v*rho_vs/Max(rho_v, rho_fl) - 1)*Max(phi_t, 0)", "growth limiter; both arguments of the inner Max are vapor densities (S078 S10)")
fn("lam_c", "1", "2**(1/2)*W/(6*d_0)", "coupling constant sqrt2 W/(6 d_0(T)) (S087 S2)")
fn("a_e", "1", f"{F_hat} - K_hat - pi*delta_a/4", "kinetic constant a_k - (pi/4) delta_a, a_k = F_hat - K_hat with F_hat = ln2/sqrt2 (S087 S1, S078 S6)")
fn("tau_S041", "s", "W**2*(rho_i*beta_sub + a_e*(rho_i - rho_vs)*W/D_v)/(rho_vs*d_0)", "relaxation time of S041 (S078 S6)")
fn("s_bar", "1", "Min(Max(lam_c*U_s, -s_cap), s_cap)", "clipped tilt; lam_c U_s and s_cap are both dimensionless (S078)")
fn("Q_s", "1", "1 + q_2*s_bar**2 + q_4*s_bar**4 + q_6*s_bar**6 + q_8*s_bar**8", "fitted travelling-wave ratio (S087 S3)")
fn("tau_phi", "s", "tau_S041/Q_s", "relaxation time (S078)")
fn("w_dt", "1/s", "(1 - delta_w)*dS_sh*psi_s_t", "time derivative of w (S091 S2)")
fn("dm_dt", "kg/(m^3*s)", "w_dt*(rho_i*phi + a_g*rho_v) + w_wt*(rho_i*phi_t - (1 - delta_a)*H_g*rho_v*phi_t + a_g*rho_v_t)", "time derivative of the stored water mass (S091 S4)")
fn("dC_dt", "W/m^3", "C_v*T_t + (TK - T_0)*(w_wt*(c_i*rho_i - C_g)*phi_t + (c_i*rho_i*phi + C_g*(1 - phi) - c_r*rho_r)*w_dt)", "time derivative of the sensible heat (S091 S5)")
fn("de_dt", "W/m^3", "dC_dt + L_sub*(w_dt*a_g*rho_v - w_wt*(1 - delta_a)*H_g*rho_v*phi_t + w_wt*a_g*rho_v_t)", "time derivative of the stored energy (S091 S6)")

eq = {
    "psi_s": {"F0": "psi_s - pore_mask", "F1": "ell_s**2*grad_psi_s_i",
              "description": "smoothed pore indicator: psi_s - div(ell_s^2 grad psi_s) = pore_mask (S078)"},
    "phi": {"F0": "w_wt*tau_phi*(phi_t + G_lim) + 2*S_sh*phi*(1 - phi)*(1 - 2*phi) - c_g*S_sh*lam_c*phi**2*(1 - phi)**2*U_s - F_wet",
            "F1": "W**2*S_sh*grad_phi_i",
            "description": "phase field R_phi (S078 S12), dimensionless"},
    "rho_v": {"F0": "dm_dt", "F1": ["-S_sh*J_x", "-S_sh*J_y", "-S_sh*J_z"],
              "description": "water mass per unit volume: d_t m_t + div(psi J) = 0, i.e. -R_m of S078 S3; F1 = -(physical water flux psi J), the sign convention of the format example"},
    "T": {"F0": "de_dt", "F1": ["k_v*grad_T_x - L_sub*S_sh*J_x", "k_v*grad_T_y - L_sub*S_sh*J_y", "k_v*grad_T_z - L_sub*S_sh*J_z"],
          "description": "energy per unit volume: d_t e_t + div(-k grad T + L_sub psi J) = 0, i.e. -R_e of S078 S3; F1 = -(physical energy flux)"},
}

S_inl = "(2*Min(Max(psi_s, 0), 1/2))**(ell_s/xi_g)*(1 - (2 - 2*Max(Min(psi_s, 1), 1/2))**(ell_s/xi_g)/2)"
w_inl = f"(delta_w + (1 - delta_w)*{S_inl})"
to_c = {"ice_fraction": f"{w_inl}*phi", "gas_fraction": f"{w_inl}*(1 - phi)", "T": "T", "rho_v": "rho_v"}

p_w = "(ice_fraction + gas_fraction - delta_w)/(1 - delta_w)"
from_c = {
    "psi_s": f"(2*Min(Max({p_w}, 0), 1/2))**(xi_g/ell_s)/2 + 1/2 - (2 - 2*Max(Min({p_w}, 1), 1/2))**(xi_g/ell_s)/2",
    "phi": "ice_fraction/Max(ice_fraction + gas_fraction, delta_w)",
    "rho_v": "rho_v",
    "T": "T",
}
TKc = "(T + T_off)"
rho_vs_T = (f"m_w*P_u*exp(k_p0/{TKc} + k_p1 + k_p2*{TKc} + k_p3*{TKc}**2 + k_p4*{TKc}**3 + k_p5*log({TKc}/T_u))/(k_B*{TKc})")
T0c = "(temp0 + T_off)"
rho_vs_0 = (f"m_w*P_u*exp(k_p0/{T0c} + k_p1 + k_p2*{T0c} + k_p3*{T0c}**2 + k_p4*{T0c}**3 + k_p5*log({T0c}/T_u))/(k_B*{T0c})")

fields = [
    {"name": "psi_s", "units": "1", "description": "smoothed pore indicator, in [0,1] by the maximum principle (S078)",
     "bounds": [0, 1], "test_range": ["11/20", "19/20"]},
    {"name": "phi", "units": "1", "description": "ice phase field: 1 ice, 0 gas; 0 inside grains (S078 S13)",
     "bounds": [0, 1], "test_range": ["1/5", "4/5"], "grain_value": 0},
    {"name": "rho_v", "units": "kg/m^3", "description": "vapor density per unit gas volume; no meaning inside grains, where it stays frozen (S078 S13)",
     "bounds": [0, "rho_i"], "test_range": [f"999*{rho_vs_0}/1000", f"1001*{rho_vs_0}/1000"],
     "grain_value": rho_vs_T},
    {"name": "T", "units": "K", "description": "temperature in degrees C (solver convention), physical everywhere",
     "bounds": ["T_lo_C - dT_s", "T_m + dT_s"], "test_range": ["temp0 - dT_s/20", "temp0 + dT_s/20"]},
]

model = {
    "name": "ice_pore_pf",
    "description": ("Pore-scale phase-field model of ice in a granular regolith (S078 equations, S085/S087 lengths and numbers, "
                    "S091 storage derivatives and closed forms). Fields psi_s (smoothed pore indicator), phi (ice phase field), "
                    "rho_v (vapor density), T (degrees C). S093: every log/exp argument dimensionless, T in kelvin is T + T_off, "
                    "supersaturation and the G_lim floor compare vapor densities."),
    "fields": fields,
    "aux": [{"name": "pore_mask", "units": "1", "default": 1, "description": "grain geometry: 1 = pore space, 0 = grain"}],
    "params": P,
    "functions": F,
    "equations": eq,
    "to_contract": to_c,
    "from_contract": from_c,
}
json.dump(model, open("model.json", "w"), indent=1)
print("wrote model.json:", len(fields), "fields,", len(P), "params,", len(F), "functions")
for k, v in list(eq.items()):
    for kk, vv in v.items():
        if isinstance(vv, str):
            assert len(vv) < 6000
print("max expr length:", max(len(f["expr"]) for f in F), len(from_c["psi_s"]), len(rho_vs_T))
