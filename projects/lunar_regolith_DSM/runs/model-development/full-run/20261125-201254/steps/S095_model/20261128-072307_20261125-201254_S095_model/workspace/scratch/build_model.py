"""Build model.json (S095). Every expression is written here once; check.py tests it."""
import json, os

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, '..', 'model.json')

# ---------- shared params-only sub-expressions (for bounds, test ranges, contract) ----------
TK0 = "(temp0 + T_C0)"
PVS0 = (f"P_unit*exp(k_p0/{TK0} + k_p1 + k_p2*{TK0} + k_p3*{TK0}**2 + k_p4*{TK0}**3"
        f" + k_p5*log({TK0}/T_unit))")
RVS0 = f"m_w*{PVS0}/(k_B*{TK0})"          # rho_vs(temp0), kg m^-3
HM = "(L_x/600)"                          # mesh spacing h (S087 S8)
D0HI = "gamma_iv*m_w/(rho_i*k_B*(T_m + T_C0))"   # d_0(T_hi)
SK = "(k_i/k_a)"
GG = (f"(({SK})**3*(({SK})**2 - 5*{SK} + 10)*log({SK})/({SK} - 1)**5"
      f" + 3*{SK}*(({SK})**2 - 6*{SK} + 1)/(2*({SK} - 1)**4))/sqrt(2)")   # S091 S12
MRA = "(log((k_r + k_a)/(2*k_a)) - k_a*log(2*k_r/(k_r + k_a))/k_r)"     # S091 S13
CEX = "((pi**2 - 6)*log(2)/12)"                                         # S091 S14
FHAT = "(log(2)/sqrt(2))"                                               # S091 S14
EPSTH = "(pi/90)"                                                       # 2 degrees
MSH = "(ell_s/xi_g)"
SSH = (f"(2*Min(Max(psi_s, 0), 1/2))**{MSH}*(1 - (2 - 2*Max(Min(psi_s, 1), 1/2))**{MSH}/2)")
WWT = f"(delta_w + (1 - delta_w)*{SSH})"
PW = "Min(Max((ice_fraction + gas_fraction - delta_w)/(1 - delta_w), 0), 1)"

PJ = "parameters.json"
params = [
    # run conditions and run temperature
    dict(name="temp0", units="K", **{"from": "temp0"},
         description="run temperature in degrees C (solver convention); T_0 = temp0 + T_C0 in kelvin is the energy reference and the temperature of C_g and eps_rho"),
    dict(name="alpha_c", units="1", condition="alpha_c",
         description="condensation coefficient, 1e-4 to 1 (parameters.json conditions)"),
    dict(name="theta", units="radian", condition="theta",
         description="Young contact angle of ice on the grain, in radians, 20 to 160 degrees (parameters.json conditions)"),
    # parameters.json values
    dict(name="rho_i", units="kg/m**3", value=919.0, description=f"ice density ({PJ} ice.rho_i)"),
    dict(name="k_i", units="W/(m*K)", value=2.29, description=f"ice conductivity ({PJ} ice.k_i)"),
    dict(name="c_i", units="J/(kg*K)", value=1960.0, description=f"ice specific heat ({PJ} ice.c_i)"),
    dict(name="T_m", units="K", value=0.0, description=f"melting temperature in degrees C ({PJ} ice.T_m); upper end of the brief's range"),
    dict(name="T_min_C", units="K", value=-80.0, description=f"lowest temperature of the brief in degrees C ({PJ} conditions.temperature)"),
    dict(name="dT_s", units="K", value=1.0, description=f"largest temperature difference within one simulation, 1 K ({PJ} conditions.temperature note)"),
    dict(name="T_C0", units="K", value=273.15, description="offset between degrees C and kelvin, 273.15 K (SI definition of the degree Celsius; the same number is T_wa0 in parameters.json); T in kelvin is T + T_C0"),
    dict(name="p_a", units="Pa", value=101325.0, description=f"pore gas pressure, air at 1 atm ({PJ} conditions.pressure)"),
    dict(name="M_a", units="kg/mol", value=0.0289644, description=f"molar mass of dry air ({PJ} pore_gas_air.M_a)"),
    dict(name="k_a", units="W/(m*K)", value=0.02, description=f"air conductivity ({PJ} pore_gas_air.k_a)"),
    dict(name="c_a", units="J/(kg*K)", value=1044.0, description=f"air specific heat at constant pressure ({PJ} pore_gas_air.c_a; flagged there for the user)"),
    dict(name="rho_r", units="kg/m**3", value=2900.0, description=f"grain density ({PJ} regolith.rho_r)"),
    dict(name="k_r", units="W/(m*K)", value=1.7, description=f"grain conductivity ({PJ} regolith.k_r)"),
    dict(name="c_r", units="J/(kg*K)", value=840.0, description=f"grain specific heat ({PJ} regolith.c_r)"),
    dict(name="L_sub", units="J/kg", value=2830000.0, description=f"latent heat of sublimation ({PJ})"),
    dict(name="gamma_iv", units="J/m**2", value=0.109, description=f"ice-vapor surface energy ({PJ})"),
    dict(name="m_w", units="kg", value=2.9915e-26, description=f"mass of a water molecule ({PJ})"),
    dict(name="k_B", units="J/K", value=1.380649e-23, description=f"Boltzmann constant ({PJ})"),
    dict(name="N_A", units="1/mol", value=6.02214076e+23, description=f"Avogadro constant ({PJ})"),
    dict(name="P_unit", units="Pa", value=1.0, description=f"the 1 Pa factor of the vapor-pressure fit ({PJ} user_selected_laws.vapor_pressure_ice)"),
    dict(name="T_unit", units="K", value=1.0, description=f"the 1 K inside the logarithm of the vapor-pressure fit ({PJ} user_selected_laws.vapor_pressure_ice)"),
    dict(name="k_p0", units="K", value=-5865.0, description=f"vapor-pressure fit coefficient ({PJ})"),
    dict(name="k_p1", units="1", value=22.24, description=f"vapor-pressure fit coefficient ({PJ})"),
    dict(name="k_p2", units="1/K", value=0.01375, description=f"vapor-pressure fit coefficient ({PJ})"),
    dict(name="k_p3", units="1/K**2", value=-3.403e-05, description=f"vapor-pressure fit coefficient ({PJ})"),
    dict(name="k_p4", units="1/K**3", value=2.697e-08, description=f"vapor-pressure fit coefficient ({PJ})"),
    dict(name="k_p5", units="1", value=0.6918, description=f"vapor-pressure fit coefficient of ln T ({PJ})"),
    dict(name="D_wa0", units="m**2/s", value=2.178e-05, description=f"vapor diffusivity in air at T_wa0 and 1 atm ({PJ})"),
    dict(name="T_wa0", units="K", value=273.15, description=f"reference temperature of the diffusivity law ({PJ})"),
    dict(name="n_wa", units="1", value=1.81, description=f"temperature exponent of the diffusivity law ({PJ})"),
    # numbers fixed by derivation steps
    dict(name="delta_w", units="1", value=1e-06, source="S087", description="storage-weight floor, admissible range [eps_mach/delta_a, 1e-5] (S087 S6)"),
    dict(name="delta_a", units="1", value=1e-05, source="S087", description="gas-factor floor and projector regularization, admissible range [3.3e-7, 2.03e-5] at W = h (S087 S7)"),
    dict(name="eps_v", units="1", value=0.001, source="S087", description="growth-limiter threshold (S039), admissible range (eps_rho, 0.998) (S087 S5)"),
    dict(name="n_rho", units="1", value=100.0, source="S087", description="inverse fraction of the Gibbs-Thomson shift in the vapor accuracy target eps_rho, range [100, 167] (S087 S4)"),
    dict(name="L_x", units="m", value=9e-05, source="S087", description="sample length in x of requirement 4.10, 90 um; mesh spacing h = L_x/600 = 0.15 um (600 x 320 elements, S087 S8)"),
    dict(name="L_y", units="m", value=4.8e-05, source="S087", description="sample length in y of requirement 4.10, 48 um; R_ref = L_y/2 (S087 S4)"),
    dict(name="K_hat", units="1", value=-0.0637712, source="S087", description="S041 solvability integral (S087 S1); a_k = F_hat - K_hat = 0.5539003 with F_hat = ln2/sqrt2"),
    dict(name="q_2", units="1", value=1.9582, source="S087", description="s^2 coefficient of the Q(s) fit (S049 S5, rechecked S087 S3)"),
    dict(name="q_4", units="1", value=-7.5986, source="S087", description="s^4 coefficient of the Q(s) fit"),
    dict(name="q_6", units="1", value=24.7965, source="S087", description="s^6 coefficient of the Q(s) fit"),
    dict(name="q_8", units="1", value=-34.8477, source="S087", description="s^8 coefficient of the Q(s) fit"),
    dict(name="s_cap", units="1", value=0.5, source="S087", description="clip of the tilt s_bar and range of the Q fit (S049)"),
    dict(name="H_g", units="1", value=1.0, source="S091",
         description="derivative of the a_g clamp Min(Max(1 - phi, 0), 1) with respect to 1 - phi (S091 S3). NOTE: it is 1 on 0 < phi < 1 and 0 outside [0, 1]; the bounds [0, 1] on phi keep every accepted state in [0, 1], where H_g = 1 is exact, and its value at the kinks phi = 0, 1 never enters (S091 S7). The Abs-ratio form would give 0/0 at phi = 0 inside grains."),
    dict(name="R_gmin", units="m", value=2.5e-06, source="S091", description="smallest grain radius, 2.5 um (S049 A5, S091 S10); kappa_gmax = 1/R_gmin"),
    dict(name="eps_chi", units="1", value=0.04, source="S087", description="allowed (W chi)^2 thin-interface error (S048)"),
    dict(name="R_min", units="m", value=2.5e-06, source="S087", description="smallest ice radius of curvature to be represented (test length)"),
    dict(name="U_imax", units="1", value=0.008, source="S085", description="largest interface supersaturation expected in the 4.10 sample (S085 S9)"),
    dict(name="eps_q", units="1", value=0.05, source="S087", description="allowed relative heat or vapor flux error across a gas layer (S048)"),
    dict(name="ell_T", units="m", value=2.5e-05, source="S087", description="thinnest gas layer carrying a test's heat or vapor flux (test length)"),
    dict(name="J_k", units="1", value=3.352, source="S087", description="ice-air conductivity jump coefficient (S042)"),
    dict(name="eps_c", units="1", value=0.1, source="S087", description="allowed relative error of an ice-grain contact length (S047/S048)"),
    dict(name="ell_c", units="m", value=7e-06, source="S087", description="smallest ice-grain contact length to be represented (test length)"),
    dict(name="chi_c", units="1/m", value=200000.0, source="S087", description="ice-surface curvature at a contact line (S048)"),
    dict(name="b_min", units="m", value=5e-06, source="S087", description="thinnest grain, neck or pore throat (test length)"),
    dict(name="x_leak", units="1", value=15.614, source="S087", description="root of the S049 S9 leak law at m = 4.0825 (S087, S091 S15)"),
    dict(name="ell_st", units="m", value=1.5978356e-06, source="S091", description="thin-feature upper bound on ell_s, b_th(ell_s, h/2) = b_min (S091 S16)"),
    dict(name="ell_sl", units="m", value=2.5081919e-06, source="S091", description="leak upper bound on ell_s, m_l xi_g with m_l = 16.721 (S091 S15)"),
    # resolution lengths
    dict(name="W", units="m",
         description="ice-gas interface width (numerical length). Value rule W = h = L_x/600 = 0.15 um; every other bound is an upper bound (S085 S3, S087 S8, S087 S13).",
         resolution=dict(
             bounds=[HM,
                     f"Min(Min(sqrt(eps_chi)*R_min, 6*s_cap*{D0HI}/(sqrt(2)*U_imax)), Min(eps_q*ell_T/(2*J_k*(1 - k_a/k_i)), eps_q*ell_T/(2*{GG})))"],
             choice=HM, elements_per_length=1, derived_in=["S085", "S087"])),
    dict(name="xi_g", units="m",
         description=("width of the sharpened wall indicator (numerical length). Value rule xi_g = h (mesh rule xi_g >= h, S087 S8). "
                      "Bounds: lower max(h, angle lower bound c_ex cos^2(theta) W^2 chi_c/(eps_theta sin theta)); upper min(heat eps_q ell_T/(2 m_ra), leak b_min/x_leak, "
                      "foot (eps_c ell_c sin theta - F_hat W)/|cos theta|), with W at its choice h and eps_theta = 2 deg; |cos theta| is floored at 1/1000 in the foot bound only, "
                      "where the bound exceeds 0.1 mm and never binds (S087 S12, S087 S14, S091 S14-S15). "
                      "NOTE (xi_g notes, S087 S14 and the foreman's S093.Q2): two S049 bounds fail at xi_g = h and are stated as test-geometry minimums, not as bounds: "
                      "grain radius >= xi_g/eps_kappa = 3.0 um (eps_kappa = 0.05; with R_gmin = 2.5 um, xi_g kappa_gmax = 0.060), and ice-grain contact length "
                      "ell_c >= C_Y xi_g/(eps_theta sin theta) = 7.35 um at 20 and 160 degrees (C_Y = 0.5848).")
         ,
         resolution=dict(
             bounds=[f"Max({HM}, {CEX}*cos(theta)**2*{HM}**2*chi_c/({EPSTH}*sin(theta)))",
                     f"Min(Min(eps_q*ell_T/(2*{MRA}), b_min/x_leak), (eps_c*ell_c*sin(theta) - {FHAT}*{HM})/Max(Abs(cos(theta)), 1/1000))"],
             choice=HM, elements_per_length=1, derived_in=["S087", "S091"])),
    dict(name="ell_s", units="m",
         description=("smoothing length of psi_s (numerical length). Value rule ell_s = sqrt(2 delta_g/kappa_gmax) with delta_g = h/2 and kappa_gmax = 1/R_gmin, "
                      "so ell_s = sqrt(h R_gmin) = 0.6124 um and m_sh = ell_s/xi_g = 4.0825 (S087 S8). Bounds: lower h (mesh rule, and m_sh >= 1 at xi_g = h); "
                      "upper min(curved-wall shift sqrt(2 delta_g/kappa_gmax), thin feature ell_st, leak ell_sl) (S087 S15, S091 S15-S16)."),
         resolution=dict(
             bounds=[HM, f"Min(Min(sqrt({HM}*R_gmin), ell_st), ell_sl)"],
             choice=f"sqrt({HM}*R_gmin)", elements_per_length=1, derived_in=["S087", "S091"])),
]

functions = [
    ("T_K", "K", "temperature in kelvin (the field T is in degrees C)", "T + T_C0"),
    ("T_0", "K", "run temperature in kelvin, energy reference", "temp0 + T_C0"),
    ("P_vs", "Pa", "saturation vapor pressure over flat ice (parameters.json user_selected_laws); every exp and log argument is dimensionless",
     "P_unit*exp(k_p0/T_K + k_p1 + k_p2*T_K + k_p3*T_K**2 + k_p4*T_K**3 + k_p5*log(T_K/T_unit))"),
    ("rho_vs", "kg/m**3", "saturation vapor density over flat ice, ideal gas m_w P_vs/(k_B T); used wherever rho_v is compared or combined with the saturation state",
     "m_w*P_vs/(k_B*T_K)"),
    ("D_v", "m**2/s", "vapor diffusivity in air at 1 atm (parameters.json user_selected_laws)", "D_wa0*(T_K/T_wa0)**n_wa"),
    ("beta_sub", "s/m", "Hertz-Knudsen coefficient (parameters.json interface_relations)", "sqrt(2*pi*m_w/(k_B*T_K))/alpha_c"),
    ("d_0", "m", "capillary length gamma_iv a^3/(k_B T), a^3 = m_w/rho_i, at the local temperature", "gamma_iv*m_w/(rho_i*k_B*T_K)"),
    ("m_sh", "1", "sharpening exponent ell_s/xi_g (S087 S8)", "ell_s/xi_g"),
    ("cos_th", "1", "cosine of the contact angle", "cos(theta)"),
    ("F_hat", "1", "S041 extrapolation integral ln2/sqrt2 = 0.4901291 (closed form, S091 S14)", "log(2)/sqrt(2)"),
    ("a_k", "1", "S041 kinetic constant F_hat - K_hat = 0.5539003 (S087 S1)", "F_hat - K_hat"),
    ("a_e", "1", "kinetic constant with the projector shift, a_k - (pi/4) delta_a (S078 S6)", "a_k - pi*delta_a/4"),
    ("C_g", "J/(m**3*K)", "volumetric heat capacity of the pore air at T_0, ideal gas (S091 S11)", "p_a*M_a*c_a/(k_B*N_A*T_0)"),
    ("R_ref", "m", "largest ice radius whose Gibbs-Thomson shift is resolved, L_y/2 (S087 S4)", "L_y/2"),
    ("eps_rho", "1", "vapor accuracy target and floor factor of G_lim, d_0(T_0)/(n_rho R_ref) (S087 S4)", "gamma_iv*m_w/(n_rho*rho_i*k_B*T_0*R_ref)"),
    ("c_lo", "1", "clamped argument of the lower branch of S_sh (branch selector)", "Min(Max(psi_s, 0), 1/2)"),
    ("c_hi", "1", "clamped argument of the upper branch of S_sh (branch selector)", "Max(Min(psi_s, 1), 1/2)"),
    ("S_sh", "1", "sharpened wall indicator psi = S_m(psi_s), product form (S071/S087)", "(2*c_lo)**m_sh*(1 - (2 - 2*c_hi)**m_sh/2)"),
    ("dS_sh", "1", "derivative dS_m/dpsi_s (S087 S9)", "m_sh*((2*c_lo)**(m_sh - 1) + (2 - 2*c_hi)**(m_sh - 1) - 1)"),
    ("w_wt", "1", "pore (storage) weight delta_w + (1 - delta_w) S_sh (S087)", "delta_w + (1 - delta_w)*S_sh"),
    ("w_dt", "1/s", "time derivative of w_wt by the chain rule (S091 S2); zero because psi_s is time independent (S091 S1)", "(1 - delta_w)*dS_sh*psi_s_t"),
    ("a_g", "1", "floored, clamped gas factor (S071/S087)", "delta_a + (1 - delta_a)*Min(Max(1 - phi, 0), 1)"),
    ("N_pr", "1/m**2", "regularized squared phase-field gradient of the normal projector (S078 S1)",
     "grad_phi_x**2 + grad_phi_y**2 + grad_phi_z**2 + delta_a**2/W**2"),
    ("gq_x", "K*kg/m**4", "x component of grad(rho_v T) with T in kelvin", "T_K*grad_rho_v_x + rho_v*grad_T_x"),
    ("gq_y", "K*kg/m**4", "y component of grad(rho_v T)", "T_K*grad_rho_v_y + rho_v*grad_T_y"),
    ("gq_z", "K*kg/m**4", "z component of grad(rho_v T)", "T_K*grad_rho_v_z + rho_v*grad_T_z"),
    ("G_n", "K*kg/m**3", "projected gradient grad(phi).grad(rho_v T)/N (S078 S2)", "(grad_phi_x*gq_x + grad_phi_y*gq_y + grad_phi_z*gq_z)/N_pr"),
    ("J_x", "kg/(m**2*s)", "x component of the water flux per gas-weighted area (S078 S2); physical flux S_sh J", "-D_v/T_K*(a_g*gq_x + (1 - a_g)*grad_phi_x*G_n)"),
    ("J_y", "kg/(m**2*s)", "y component of the water flux (S078 S2)", "-D_v/T_K*(a_g*gq_y + (1 - a_g)*grad_phi_y*G_n)"),
    ("J_z", "kg/(m**2*s)", "z component of the water flux (S078 S2)", "-D_v/T_K*(a_g*gq_z + (1 - a_g)*grad_phi_z*G_n)"),
    ("k_v", "W/(m*K)", "conductivity w phi k_i + w (1 - phi) k_a + (1 - w) k_r (S050)", "k_i*w_wt*phi + k_a*w_wt*(1 - phi) + k_r*(1 - w_wt)"),
    ("C_v", "J/(m**3*K)", "volumetric heat capacity (S050)", "c_i*rho_i*w_wt*phi + C_g*w_wt*(1 - phi) + c_r*rho_r*(1 - w_wt)"),
    ("lam_c", "1", "coupling constant sqrt2 W/(6 d_0) (S041)", "sqrt(2)*W/(6*d_0)"),
    ("tau_S041", "s", "relaxation time of S041 with a_e (S078 S6): W^2 [rho_i beta_sub + a_e (rho_i - rho_vs) W/D_v]/(rho_vs d_0)",
     "W**2*(rho_i*beta_sub + a_e*(rho_i - rho_vs)*W/D_v)/(rho_vs*d_0)"),
    ("U_s", "1", "supersaturation rho_v/rho_vs - 1", "rho_v/rho_vs - 1"),
    ("s_bar", "1", "clipped tilt (S049)", "Min(Max(lam_c*U_s, -s_cap), s_cap)"),
    ("Q_s", "1", "fitted travelling-wave ratio Q(s_bar) (S049 S5)", "1 + q_2*s_bar**2 + q_4*s_bar**4 + q_6*s_bar**6 + q_8*s_bar**8"),
    ("tau_phi", "s", "phase-field relaxation time tau_S041/Q_s", "tau_S041/Q_s"),
    ("rho_fl", "kg/m**3", "floor of the limiter denominator eps_rho rho_vs (S078 S10)", "eps_rho*rho_vs"),
    ("G_lim", "1/s", "growth limiter with floored denominator (S078 S10); both arguments of the inner Max are vapor densities",
     "Max(0, eps_v*rho_vs/Max(rho_v, rho_fl) - 1)*Max(phi_t, 0)"),
    ("f_dw", "1", "derivative of the double well, 2 phi (1 - phi)(1 - 2 phi)", "2*phi*(1 - phi)*(1 - 2*phi)"),
    ("g_tl", "1", "tilt function g'(phi) = 30 phi^2 (1 - phi)^2 (S087 S2)", "30*phi**2*(1 - phi)**2"),
    ("gpsi_n", "1/m", "floored norm of grad psi = S_m' grad psi_s (S087 S10)",
     "sqrt(dS_sh**2*(grad_psi_s_x**2 + grad_psi_s_y**2 + grad_psi_s_z**2) + delta_a**2/W**2)"),
    ("F_wet", "1", "wetting term sqrt2 W cos(theta) phi (1 - phi) |grad psi|_n (S087)", "sqrt(2)*W*cos_th*phi*(1 - phi)*gpsi_n"),
    ("dm_dt", "kg/(m**3*s)", "time derivative of the stored water w (rho_i phi + a_g rho_v) (S091 S4)",
     "w_dt*(rho_i*phi + a_g*rho_v) + w_wt*(rho_i*phi_t - (1 - delta_a)*H_g*rho_v*phi_t + a_g*rho_v_t)"),
    ("dC_dt", "W/m**3", "time derivative of the sensible heat C (T - T_0) (S091 S5); T - temp0 is the same difference in degrees C",
     "C_v*T_t + (T - temp0)*(w_wt*(c_i*rho_i - C_g)*phi_t + (c_i*rho_i*phi + C_g*(1 - phi) - c_r*rho_r)*w_dt)"),
    ("de_dt", "W/m**3", "time derivative of the stored energy C (T - T_0) + L_sub w a_g rho_v (S091 S6)",
     "dC_dt + L_sub*(w_dt*a_g*rho_v - w_wt*(1 - delta_a)*H_g*rho_v*phi_t + w_wt*a_g*rho_v_t)"),
]

model = {
    "name": "pf_ice_regolith",
    "description": ("Phase-field model of water ice in the pores of a granular regolith (S078/S087/S091): smoothed pore indicator psi_s from pore_mask, "
                    "ice phase field phi with Gibbs-Thomson coupling, Hertz-Knudsen kinetics (tau_phi), wetting at a prescribed contact angle, "
                    "vapor density rho_v per unit gas volume with a normal-enhanced diffusive flux, and temperature T (degrees C) with latent heat. "
                    "Water and energy equations are in conservation form, F0 = minus the storage rate, F1 = the physical flux. "
                    "Mesh: h = 0.15 um (600 x 320 elements for 90 x 48 um, 775,376 unknowns, S087 S8)."),
    "fields": [
        dict(name="psi_s", units="1", test_range=["3/5", "9/10"],
             description="smoothed pore indicator, solution of psi_s - div(ell_s^2 grad psi_s) = pore_mask; time independent (S091 S1). No bounds: it is a numerical field, in [0, 1] by the maximum principle, and S_sh clamps its argument."),
        dict(name="phi", units="1", test_range=["1/5", "4/5"], bounds=[0, 1], grain_value="0",
             description="ice phase field, 1 in ice, 0 in gas; 0 inside grains"),
        dict(name="rho_v", units="kg/m**3",
             test_range=[f"(1 - 1/1000)*{RVS0}", f"(1 + 1/1000)*{RVS0}"],
             bounds=[0, f"m_w*p_a/(k_B*(T_min_C - dT_s + T_C0))"],
             description="water vapor density per unit gas volume; physically between 0 and the density of water vapor at the full gas pressure p_a at the lowest temperature"),
        dict(name="T", units="K", test_range=["temp0 - dT_s/20", "temp0 + dT_s/20"],
             bounds=["T_min_C - dT_s", "T_m + dT_s"],
             description="temperature in degrees C (solver convention), continuous through ice, gas and grain; bounds: the brief's range widened by the in-sample difference dT_s"),
    ],
    "aux": [dict(name="pore_mask", units="1", default=1,
                 description="grain geometry sampled at the mesh nodes: 1 in the pore space, 0 in a grain; source of psi_s")],
    "params": params,
    "functions": [dict(name=n, units=u, description=d, expr=e) for (n, u, d, e) in functions],
    "equations": {
        "psi_s": {"description": "screened Poisson smoothing of pore_mask (S049 S7)",
                  "F0": "psi_s - pore_mask",
                  "F1": ["ell_s**2*grad_psi_s_x", "ell_s**2*grad_psi_s_y", "ell_s**2*grad_psi_s_z"]},
        "phi": {"description": "phase-field equation R_phi (S078 S12, S087): w tau_phi (phi_t + G_lim) - div(psi W^2 grad phi) + psi f' - psi lam_c g' U - F_wet = 0",
                "F0": "w_wt*tau_phi*(phi_t + G_lim) + S_sh*f_dw - S_sh*lam_c*g_tl*U_s - F_wet",
                "F1": ["S_sh*W**2*grad_phi_x", "S_sh*W**2*grad_phi_y", "S_sh*W**2*grad_phi_z"]},
        "rho_v": {"description": "water mass balance per unit volume (S078 S3, S091 S4): -d_t[w (rho_i phi + a_g rho_v)] - div(psi J) = 0; F1 is the physical water flux",
                  "F0": "-dm_dt",
                  "F1": ["S_sh*J_x", "S_sh*J_y", "S_sh*J_z"]},
        "T": {"description": "energy balance per unit volume (S078 S3, S091 S6): -d_t[C (T - T_0) + L_sub w a_g rho_v] - div(-k grad T + L_sub psi J) = 0; F1 is the physical energy flux",
              "F0": "-de_dt",
              "F1": ["-k_v*grad_T_x + L_sub*S_sh*J_x", "-k_v*grad_T_y + L_sub*S_sh*J_y", "-k_v*grad_T_z + L_sub*S_sh*J_z"]},
    },
    "to_contract": {
        "ice_fraction": f"{WWT}*phi",
        "gas_fraction": f"{WWT}*(1 - phi)",
        "T": "T",
        "rho_v": "rho_v",
    },
    "from_contract": {
        "psi_s": f"(2*Min({PW}, 1/2))**(xi_g/ell_s)/2 + 1/2 - (2 - 2*Max({PW}, 1/2))**(xi_g/ell_s)/2",
        "phi": "ice_fraction/(ice_fraction + gas_fraction)",
        "rho_v": "rho_v",
        "T": "T",
    },
}

with open(OUT, 'w') as f:
    json.dump(model, f, indent=1)
print("wrote", os.path.normpath(OUT), "fields", len(model["fields"]), "params", len(params), "functions", len(functions))
