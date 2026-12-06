"""Builds model.json from S078, S085, S087, S091 (see the answer's steps)."""
import json

NEWTON = 5  # Newton steps for the implicit thin-feature length ell_st (S091 S16)

P = []


def par(name, units, desc, **kw):
    d = {"name": name, "units": units, "description": desc}
    d.update(kw)
    P.append(d)


PJ = "parameters.json"
# ---- parameters.json values
par("rho_i", "kg/m^3", f"density of ice ({PJ} ice.rho_i)", value=919.0)
par("k_i", "W/(m*K)", f"thermal conductivity of ice ({PJ})", value=2.29)
par("c_i", "J/(kg*K)", f"specific heat of ice ({PJ})", value=1960.0)
par("k_a", "W/(m*K)", f"thermal conductivity of pore air ({PJ})", value=0.02)
par("c_a", "J/(kg*K)", f"specific heat of air at constant pressure ({PJ}; flagged for the user there)", value=1044.0)
par("M_a", "kg/mol", f"molar mass of dry air ({PJ})", value=0.0289644)
par("p_a", "Pa", f"pore gas pressure, 1 atm ({PJ} conditions.pressure)", value=101325.0)
par("rho_r", "kg/m^3", f"grain density, basalt ({PJ})", value=2900.0)
par("k_r", "W/(m*K)", f"grain conductivity, basalt ({PJ})", value=1.7)
par("c_r", "J/(kg*K)", f"grain specific heat, basalt ({PJ})", value=840.0)
par("L_sub", "J/kg", f"latent heat of sublimation ({PJ})", value=2830000.0)
par("gamma_iv", "J/m^2", f"ice-vapor surface energy ({PJ})", value=0.109)
par("m_w", "kg", f"mass of one water molecule ({PJ})", value=2.9915e-26)
par("k_B", "J/K", f"Boltzmann constant ({PJ})", value=1.380649e-23)
par("N_A", "1/mol", f"Avogadro constant ({PJ})", value=6.02214076e23)
par("k_p0", "K", f"vapor-pressure fit coefficient ({PJ} user_selected_laws)", value=-5865.0)
par("k_p1", "1", f"vapor-pressure fit coefficient ({PJ} user_selected_laws)", value=22.24)
par("k_p2", "1/K", f"vapor-pressure fit coefficient ({PJ} user_selected_laws)", value=0.01375)
par("k_p3", "1/K^2", f"vapor-pressure fit coefficient ({PJ} user_selected_laws)", value=-3.403e-05)
par("k_p4", "1/K^3", f"vapor-pressure fit coefficient ({PJ} user_selected_laws)", value=2.697e-08)
par("k_p5", "1", f"vapor-pressure fit coefficient of ln T ({PJ} user_selected_laws)", value=0.6918)
par("P_ref", "Pa", f"the (1 Pa) prefactor of the vapor-pressure law ({PJ} user_selected_laws.vapor_pressure_ice)", value=1.0)
par("T_u", "K", f"the (1 K) inside the logarithm of the vapor-pressure law ({PJ} user_selected_laws.vapor_pressure_ice)", value=1.0)
par("D_wa0", "m^2/s", f"vapor diffusivity in air at T_wa0 and 1 atm ({PJ} user_selected_laws)", value=2.178e-05)
par("T_wa0", "K", f"reference temperature of the diffusivity law ({PJ} user_selected_laws)", value=273.15)
par("n_wa", "1", f"temperature exponent of the diffusivity law ({PJ} user_selected_laws)", value=1.81)
par("T_off", "K", f"offset from degrees C to kelvin, 273.15 K (the value of {PJ} T_wa0, the 0 degC reference); T_0 = temp0 + T_off", value=273.15)
par("T_m", "K", f"melting temperature of ice in degrees C, 0 ({PJ} ice.T_m); T_off + T_m = 273.15 K is the highest temperature of the brief", value=0.0)
par("dT_s", "K", f"largest temperature difference within one sample, 1 K ({PJ} conditions.temperature note); used only in test_range", value=1.0)
# ---- run conditions
par("temp0", "K", "run temperature in degrees C (solver parameter temp0); converted to kelvin by T_0 = temp0 + T_off", **{"from": "temp0"})
par("alpha_c", "1", "condensation coefficient, 1e-4 to 1 (run condition)", condition="alpha_c")
par("theta", "1", "Young contact angle of ice on the grain, in radians, 20 to 160 degrees (run condition)", condition="theta")
# ---- numbers fixed by derivation steps
par("c_g", "1", "coefficient of the tilt function g'(phi) = c_g phi^2 (1-phi)^2: c_g = 1/int_0^1 p^2(1-p)^2 dp = 30 (S087 S2)", value=30.0, source="S087")
par("delta_w", "1", "storage-weight floor 1e-6, in [eps_mach/delta_a, 1e-5] (S087 S6)", value=1e-06, source="S087")
par("delta_a", "1", "gas-factor floor and projector regularization 1e-5, in [3.3e-7, 2.03e-5] (S087 S7)", value=1e-05, source="S087")
par("a_k", "1", "S041 thin-interface kinetic constant F_hat - K_hat = 0.4901291 + 0.0637712 (S087 S1)", value=0.5539003, source="S087")
par("eps_v", "1", "growth-limiter threshold 1e-3 (S039; range checked in S087 S5)", value=0.001, source="S087")
par("q_2", "1", "s^2 coefficient of the Q fit (S049 S5, rechecked S087 S3)", value=1.9582, source="S087")
par("q_4", "1", "s^4 coefficient of the Q fit (S087 S3)", value=-7.5986, source="S087")
par("q_6", "1", "s^6 coefficient of the Q fit (S087 S3)", value=24.7965, source="S087")
par("q_8", "1", "s^8 coefficient of the Q fit (S087 S3)", value=-34.8477, source="S087")
par("s_cap", "1", "clip of the tilt and range of the Q fit, 0.5 (S049; S087)", value=0.5, source="S087")
par("n_rho", "1", "inverse fraction of the Gibbs-Thomson shift in the vapor accuracy target, 100, in [100, 167] (S087 S4)", value=100.0, source="S087")
par("L_y", "m", "sample length in y, 48 um (requirement 4.10); R_ref = L_y/2 (S087 S4)", value=4.8e-05, source="S087")
par("h_m", "m", "mesh spacing h = 0.15 um: 600 x 320 square elements on the 90 x 48 um sample, 4 fields, 775,376 unknowns (S085 S2 option b, S087 S8)", value=1.5e-07, source="S087")
par("R_gmin", "m", "smallest grain radius 2.5 um, half the smallest grain size of the brief; kappa_gmax = 1/R_gmin (S091 S10)", value=2.5e-06, source="S091")
par("eps_chi", "1", "allowed (W chi)^2 thin-interface error, 0.04 (S048; S087)", value=0.04, source="S087")
par("R_min", "m", "smallest ice radius of curvature to be represented, 2.5 um (S087 A3)", value=2.5e-06, source="S087")
par("U_imax", "1", "largest interface supersaturation expected in the 4.10 sample, 0.0080 (S085 S9)", value=0.008, source="S085")
par("J_k", "1", "ice-air conductivity jump coefficient 3.352 (S042, via S087)", value=3.352, source="S087")
par("eps_q", "1", "allowed relative heat or vapor-flux error across a gas layer, 0.05 (S048; S087)", value=0.05, source="S087")
par("ell_T", "m", "thinnest gas layer carrying a heat or vapor flux in a test, 25 um (S087 A3)", value=2.5e-05, source="S087")
par("x_leak", "1", "root of the S049 S9 leak law at m = 4.0825, 15.614 (S091 S15)", value=15.614, source="S091")
par("b_min", "m", "thinnest grain, neck or pore throat, 5 um (S091 A5)", value=5e-06, source="S091")
par("chi_c", "1/m", "ice-surface curvature at a contact line, 200000 m^-1 (S048, via S087)", value=200000.0, source="S087")
par("m_l", "1", "largest sharpening exponent with x_leak(m) xi_g = b_min, 16.721 (S091 S15); ell_sl = m_l xi_g", value=16.721, source="S091")

# ---- G_g and m_ra as derived closed forms (S091 S12, S13), s = k_i/k_a
s = "(k_i/k_a)"
G_g = f"(({s}**3*({s}**2 - 5*{s} + 10)*log({s}))/({s} - 1)**5 + 3*{s}*({s}**2 - 6*{s} + 1)/(2*({s} - 1)**4))/sqrt(2)"
m_ra = "(log((k_r + k_a)/(2*k_a)) - k_a*log(2*k_r/(k_r + k_a))/k_r)"
c_ex = "((pi**2 - 6)*log(2)/12)"
eps_th = "(pi/90)"
T_hi = "(T_off + T_m)"
ell_s_rule = "sqrt(2*(h_m/2)/(1/R_gmin))"

W_hi = (f"Min(sqrt(eps_chi)*R_min, 6*s_cap*gamma_iv*m_w/(sqrt(2)*rho_i*k_B*{T_hi}*U_imax), "
        f"eps_q*ell_T/(2*J_k*(1 - k_a/k_i)), eps_q*ell_T/(2*{G_g}))")
par("W", "m", "ice-gas interface width (numerical length). Value rule W = h (S085 S3, S087 S8): every other W bound is an upper bound. Upper bounds (S085 S6, S087 S13): curvature sqrt(eps_chi) R_min, coupling 6 s_cap d_0(T_hi)/(sqrt2 U_imax), heat jump eps_q ell_T/(2 J_k (1-k_a/k_i)), Gibbs-Thomson offset eps_q ell_T/(2 G_g); none depends on T, alpha_c or theta except through T_hi.",
    resolution={"bounds": ["h_m", W_hi], "choice": "h_m", "elements_per_length": 1,
                "derived_in": ["S085", "S087"]})

xi_lo = f"Max(h_m, {c_ex}*cos(theta)**2*W**2*chi_c/({eps_th}*sin(theta)))"
xi_hi = f"Min(eps_q*ell_T/(2*{m_ra}), b_min/x_leak, ell_s)"
XI_NOTE = ("width of the sharpened wall indicator (numerical length). Value rule xi_g = h, mesh rule xi_g >= h (S087 S8). "
           "Bounds: lower = mesh rule and the angle lower bound c_ex cos^2(theta) W^2 chi_c/(eps_theta sin theta) (S048 S7, c_ex from S091 S14); "
           "upper = heat eps_q ell_T/(2 m_ra), leak b_min/x_leak (S091 S15), and xi_g <= ell_s. "
           "NOTES (answer to S095.Q1, values unchanged): three S087 S14 entries are not in 'bounds' and are stated as test-geometry minimums. "
           "(1) Grain curvature: xi_g kappa_gmax <= eps_kappa = 0.05 is not met with kappa_gmax = 1/R_gmin = 1/(2.5 um) (0.060); it holds for grain radii >= xi_g/0.05 = 3.0 um. "
           "(2) Yu angle trend: xi_g <= eps_theta sin(theta) ell_c/C_Y needs contact lengths ell_c >= 7.35 um at 20 or 160 deg (test length 7 um). "
           "(3) Contact foot: xi_g <= (eps_c ell_c sin(theta) - F_hat W)/|cos(theta)| holds (needs ell_c >= 6.27 um at 20 deg) but divides by |cos(theta)| = 0 at 90 deg, so it is stated here, not in 'bounds'.")
par("xi_g", "m", XI_NOTE,
    resolution={"bounds": [xi_lo, xi_hi], "choice": "h_m", "elements_per_length": 1,
                "derived_in": ["S087", "S091"]})

ell_lo = "Max(h_m, xi_g)"
ell_hi = f"Min({ell_s_rule}, m_l*xi_g)"
par("ell_s", "m", "smoothing length of psi_s (numerical length). Value rule ell_s = sqrt(2 delta_g/kappa_gmax) with delta_g = h/2 and kappa_gmax = 1/R_gmin (S049 S9, S085 S4, S087 S8): 0.6124 um. Lower bounds: mesh rule ell_s >= h and m = ell_s/xi_g >= 1 (S087 S15). Upper bounds: curved-wall shift (the value rule), leak ell_sl = m_l xi_g (S091 S15), thin feature ell_st (S091 S16; implicit, given as function ell_st = 1.598 um, not binding, not in 'bounds'). One element per length is the mesh rule; the W and xi_g rules give the finer mesh h.",
    resolution={"bounds": [ell_lo, ell_hi], "choice": ell_s_rule, "elements_per_length": 1,
                "derived_in": ["S087", "S091"]})

# ---- functions
F = []


def fn(name, units, expr, desc):
    F.append({"name": name, "units": units, "expr": expr, "description": desc})


fn("T_0", "K", "temp0 + T_off", "run temperature in kelvin, energy reference (S050)")
fn("C_g", "J/(m^3*K)", "p_a*M_a*c_a/(k_B*N_A*T_0)", "volumetric heat capacity of the pore air, ideal gas at T_0 (S091 S11)")
fn("eps_rho", "1", "gamma_iv*m_w/(n_rho*rho_i*k_B*T_0*(L_y/2))", "vapor accuracy target d_0(T_0)/(n_rho R_ref), R_ref = L_y/2 (S087 S4)")
fn("P_vs", "Pa", "P_ref*exp(k_p0/T + k_p1 + k_p2*T + k_p3*T**2 + k_p4*T**3 + k_p5*log(T/T_u))",
   "saturation vapor pressure over flat ice, parameters.json user_selected_laws (T in K)")
fn("rho_vs", "kg/m^3", "m_w*P_vs/(k_B*T)", "saturation vapor density over flat ice (the one vapor-density scale compared with rho_v)")
fn("D_v", "m^2/s", "D_wa0*(T/T_wa0)**n_wa", "vapor diffusivity in air at 1 atm, parameters.json user_selected_laws")
fn("d_0", "m", "gamma_iv*m_w/(rho_i*k_B*T)", "capillary length at the local temperature")
fn("beta_sub", "s/m", "sqrt(2*pi*m_w/(k_B*T))/alpha_c", "Hertz-Knudsen coefficient")
fn("cos_th", "1", "cos(theta)", "cosine of the contact angle")
fn("m_sh", "1", "ell_s/xi_g", "sharpening exponent (S085 S4, S087 S8): 4.0825")
fn("S_sh", "1", "(2*Min(Max(psi_s, 0), 1/2))**m_sh*(1 - (2 - 2*Max(Min(psi_s, 1), 1/2))**m_sh/2)",
   "sharpened wall indicator psi = S_m(psi_s), product form (S071/S078)")
fn("dS_sh", "1", "m_sh*((2*Min(Max(psi_s, 0), 1/2))**(m_sh - 1) + (2 - 2*Max(Min(psi_s, 1), 1/2))**(m_sh - 1) - 1)",
   "derivative dS_m/dpsi_s (S087 S9)")
fn("w_wt", "1", "delta_w + (1 - delta_w)*S_sh", "storage weight (S050)")
fn("H_g", "1", "1", "derivative of the a_g clamp Min(Max(1-phi,0),1) with respect to (1-phi). NOTE (S091 S3, S7; S091.Q2): it is 1 for 0 < phi < 1, which the field bounds phi in [0,1] keep; its value at the kinks phi = 0, 1 never affects conservation, so H_g = 1 is exact on every admitted state.")
fn("w_dt", "1/s", "(1 - delta_w)*dS_sh*psi_s_t", "time derivative of w by the chain rule (S091 S2); 0 for the time-independent psi_s")
fn("a_g", "1", "delta_a + (1 - delta_a)*Min(Max(1 - phi, 0), 1)", "floored, clamped gas factor (S071)")
for c in "xyz":
    fn(f"gq_{c}", "K*kg/m^4", f"T*grad_rho_v_{c} + rho_v*grad_T_{c}", f"{c} component of grad(rho_v T) (product rule)")
fn("N_pr", "1/m^2", "grad_phi_x**2 + grad_phi_y**2 + grad_phi_z**2 + delta_a**2/W**2", "regularized |grad phi|^2 (S078 S1)")
fn("G_n", "K*kg/m^3", "(grad_phi_x*gq_x + grad_phi_y*gq_y + grad_phi_z*gq_z)/N_pr", "projected gradient (S078 S2)")
for c in "xyz":
    fn(f"J_{c}", "kg/(m^2*s)", f"-D_v/T*(a_g*gq_{c} + (1 - a_g)*grad_phi_{c}*G_n)",
       f"{c} component of the water flux per gas-weighted area; the physical flux is S_sh J (S078 S2)")
fn("k_v", "W/(m*K)", "k_i*w_wt*phi + k_a*w_wt*(1 - phi) + k_r*(1 - w_wt)", "conductivity (S050)")
fn("C_v", "J/(m^3*K)", "c_i*rho_i*w_wt*phi + C_g*w_wt*(1 - phi) + c_r*rho_r*(1 - w_wt)", "volumetric heat capacity (S050)")
fn("U_s", "1", "rho_v/rho_vs - 1", "supersaturation")
fn("lam_c", "1", "sqrt(2)*W/(6*d_0)", "coupling constant (S041)")
fn("a_e", "1", "a_k - pi/4*delta_a", "kinetic constant with the projector shift (S078 S6): 0.5538925")
fn("tau_S041", "s", "W**2/(rho_vs*d_0)*(rho_i*beta_sub + a_e*(rho_i - rho_vs)*W/D_v)", "relaxation time (S041, S078 S6)")
fn("s_bar", "1", "Min(Max(lam_c*U_s, -s_cap), s_cap)", "clipped tilt (S049)")
fn("Q_s", "1", "1 + q_2*s_bar**2 + q_4*s_bar**4 + q_6*s_bar**6 + q_8*s_bar**8", "Q fit (S049 S5)")
fn("tau_phi", "s", "tau_S041/Q_s", "phase-field relaxation time (S050)")
fn("rho_fl", "kg/m^3", "eps_rho*rho_vs", "floor of the limiter denominator (S078 S10)")
fn("G_lim", "1/s", "Max(0, eps_v*rho_vs/Max(rho_v, rho_fl) - 1)*Max(phi_t, 0)", "growth limiter with floored denominator (S078 S10)")
fn("f_dw", "1", "2*phi*(1 - phi)*(1 - 2*phi)", "double-well derivative f'(phi) (S050)")
fn("g_tl", "1", "c_g*phi**2*(1 - phi)**2", "tilt derivative g'(phi), c_g = 30 (S087 S2)")
fn("gpsi_n", "1/m", "sqrt(dS_sh**2*(grad_psi_s_x**2 + grad_psi_s_y**2 + grad_psi_s_z**2) + delta_a**2/W**2)", "floored |grad psi| (S087 S10)")
fn("F_wet", "1", "sqrt(2)*W*cos_th*phi*(1 - phi)*gpsi_n", "wetting term (S087)")
fn("dm_dt", "kg/(m^3*s)", "w_dt*(rho_i*phi + a_g*rho_v) + w_wt*(rho_i*phi_t - (1 - delta_a)*H_g*rho_v*phi_t + a_g*rho_v_t)",
   "time derivative of the stored water mass w(rho_i phi + a_g rho_v) (S091 S4)")
fn("dC_dt", "W/m^3", "C_v*T_t + (T - T_0)*(w_wt*(c_i*rho_i - C_g)*phi_t + (c_i*rho_i*phi + C_g*(1 - phi) - c_r*rho_r)*w_dt)",
   "time derivative of the sensible heat C (T - T_0) (S091 S5)")
fn("de_dt", "W/m^3", "dC_dt + L_sub*(w_dt*a_g*rho_v - w_wt*(1 - delta_a)*H_g*rho_v*phi_t + w_wt*a_g*rho_v_t)",
   "time derivative of the stored energy C (T - T_0) + L_sub w a_g rho_v (S091 S6)")
# documentation of the length relations (not used in the equations)
fn("kappa_gmax", "1/m", "1/R_gmin", "largest grain-surface curvature (S091 S10); used in the ell_s rule")
fn("delta_g", "m", "h_m/2", "allowed wall shift from smoothing (S049 A5, S087 S8)")
fn("ell_sl", "m", "m_l*xi_g", "leak upper bound on ell_s (S091 S15): 2.508 um")
fn("st_r", "1", "h_m/(2*b_min)", "delta_g/b_min, parameter of the thin-feature equation (S091 S16)")
fn("st_v0", "1", "log(1/st_r)", "seed of Newton's method for v = b_min/ell_st")
for k in range(NEWTON):
    v = f"st_v{k}"
    fn(f"st_z{k}", "1", f"exp({v}/2)/2", "Newton step: z = exp(v/2)/2")
    fn(f"st_q{k}", "1", f"sqrt(st_z{k}**2 - 1)", "Newton step: sqrt(z^2 - 1)")
    fn(f"st_A{k}", "1", f"{v}/2 - log(st_z{k} + st_q{k})", "Newton step: A(v) = v/2 - arccosh(z), the wall shift over ell")
    fn(f"st_v{k+1}", "1",
       f"{v} - (log(st_A{k}) - log(st_r*{v}))/((1/2 - st_z{k}/(2*st_q{k}))/st_A{k} - 1/{v})",
       "Newton step on G(v) = ln A(v) - ln(st_r v) = 0")
fn("ell_st", "m", f"b_min/st_v{NEWTON}",
   "thin-feature upper bound on ell_s: root of b_min/2 - ell arccosh(exp(b_min/(2 ell))/2) = delta_g (S091 S16), 1.598 um, by Newton's method")

# ---- full contract expressions (no intermediate names)
M = "(ell_s/xi_g)"
S_full = f"((2*Min(Max(psi_s, 0), 1/2))**{M}*(1 - (2 - 2*Max(Min(psi_s, 1), 1/2))**{M}/2))"
w_full = f"(delta_w + (1 - delta_w)*{S_full})"
pw = "((ice_fraction + gas_fraction - delta_w)/(1 - delta_w))"
psi_back = f"(2*Min({pw}, 1/2))**(1/{M})/2 + 1/2 - (2 - 2*Max({pw}, 1/2))**(1/{M})/2"
phi_back = "ice_fraction/(ice_fraction + gas_fraction)"

T0x = "(temp0 + T_off)"
rvs0 = f"(m_w*P_ref*exp(k_p0/{T0x} + k_p1 + k_p2*{T0x} + k_p3*{T0x}**2 + k_p4*{T0x}**3 + k_p5*log({T0x}/T_u))/(k_B*{T0x}))"

model = {
    "name": "regolith_ice_pf",
    "description": ("Pore-scale phase-field model of water ice in a granular regolith (S078 equations with the S087 values and functions and the S091 storage derivatives). "
                    "Fields psi_s (smoothed pore indicator), phi (ice phase field), rho_v (vapor density per gas volume), T (temperature in kelvin). "
                    "The water and energy equations are per unit volume; their F1 is minus the physical flux (F0 - div F1 = 0 means d_t(storage) + div(flux) = 0). "
                    "Mesh: h = 0.15 um, 600 x 320 elements for the 90 x 48 um sample. "
                    "FIELD BOUNDS (answer to S095.Q2): psi_s in [0,1] (maximum principle, S078 S13); phi in [0,1] (requirement 4.8; keeps H_g = 1 exact); "
                    "rho_v in [0, rho_i] (requirement 4.8; no vapor denser than ice); T has no bound (only absolute zero bounds it)."),
    "fields": [
        {"name": "psi_s", "units": "1", "description": "smoothed pore indicator, psi_s - div(ell_s^2 grad psi_s) = pore_mask; physical everywhere",
         "test_range": ["3/5", "9/10"], "bounds": [0, 1]},
        {"name": "phi", "units": "1", "description": "ice phase field, 1 in ice, 0 in gas; 0 inside grains",
         "test_range": ["1/5", "4/5"], "bounds": [0, 1], "grain_value": phi_back},
        {"name": "rho_v", "units": "kg/m^3", "description": "water vapor density per unit gas volume; no meaning inside grains (kept at the contract value there)",
         "test_range": [f"{rvs0}*(1 - 1/1000)", f"{rvs0}*(1 + 1/1000)"], "bounds": [0, "rho_i"], "grain_value": "rho_v"},
        {"name": "T", "units": "K", "description": "temperature in kelvin, continuous through ice, gas and grain",
         "test_range": ["temp0 + T_off - dT_s/20", "temp0 + T_off + dT_s/20"]},
    ],
    "aux": [{"name": "pore_mask", "units": "1", "default": 1,
             "description": "grain geometry: 1 = pore space, 0 = grain; drives psi_s"}],
    "params": P,
    "functions": F,
    "equations": {
        "psi_s": {"F0": "psi_s - pore_mask", "F1": "ell_s**2*grad_psi_s_i",
                  "description": "screened smoothing of the mask (S049 S7, S078)"},
        "phi": {"F0": "w_wt*tau_phi*(phi_t + G_lim) + S_sh*f_dw - S_sh*lam_c*g_tl*U_s - F_wet",
                "F1": "W**2*S_sh*grad_phi_i",
                "description": "phase-field equation R_phi (S078 S12 with the S087 wetting term)"},
        "rho_v": {"F0": "dm_dt", "F1": ["-S_sh*J_x", "-S_sh*J_y", "-S_sh*J_z"],
                  "description": "water mass balance per unit volume, d_t[w(rho_i phi + a_g rho_v)] + div(S_sh J) = 0 (S078 S3, S091 S4)"},
        "T": {"F0": "de_dt", "F1": ["k_v*grad_T_x - L_sub*S_sh*J_x", "k_v*grad_T_y - L_sub*S_sh*J_y", "k_v*grad_T_z - L_sub*S_sh*J_z"],
              "description": "energy balance per unit volume, d_t[C(T-T_0) + L_sub w a_g rho_v] + div(-k grad T + L_sub S_sh J) = 0 (S078 S3, S091 S6)"},
    },
    "to_contract": {
        "ice_fraction": f"{w_full}*phi",
        "gas_fraction": f"{w_full}*(1 - phi)",
        "T": "T",
        "rho_v": "rho_v",
    },
    "from_contract": {
        "psi_s": psi_back,
        "phi": phi_back,
        "rho_v": "rho_v",
        "T": "T",
    },
}

with open("model.json", "w") as f:
    json.dump(model, f, indent=1)
print("wrote model.json:", len(P), "params,", len(F), "functions")
