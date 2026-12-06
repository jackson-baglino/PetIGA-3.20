"""Builds model.json (S062). Run: python scratch/build.py"""
import json

# ---------- inline pieces used where functions may not be available ----------
TK0 = "(temp0 + T_zeroC)"
RVS_T0 = (f"m_w*p_unit/(k_B*{TK0})*exp(b0 + b1/{TK0} + b2*log({TK0}/T_unit) + b3*{TK0})")
TKc = "(T + T_zeroC)"
RVS_Tc = (f"m_w*p_unit/(k_B*{TKc})*exp(b0 + b1/{TKc} + b2*log({TKc}/T_unit) + b3*{TKc})")
PSI_IN = ("((2*Min(Max(psi_s, 0), 1/2))**(ell_s/xi_g)/2 - (2 - 2*Max(Min(psi_s, 1), 1/2))**(ell_s/xi_g)/2 + 1/2)")
W_IN = f"(delta_w + (1 - delta_w)*{PSI_IN})"
P_INV = "Max(Min((ice_fraction + gas_fraction - delta_w)/(1 - delta_w), 1), 0)"

J_I = ("(-D_v*(1 - phi)*(grad_rho_v_i + rho_v*grad_T_i/TK)"
       " + sigma_v*a_at*W*(rho_i - rho_v)*phidot*grad_phi_i/q_phi)")


import re


def comps(s):
    """explicit [x, y, z] components: only grad_<name>_i tokens are replaced (rho_i, k_i, c_i stay)"""
    return [re.sub(r"\b(grad_[A-Za-z0-9_]+?)_i\b", r"\1_" + c, s) for c in "xyz"]


def P(name, units, desc, **kw):
    d = {"name": name, "units": units, "description": desc}
    d.update(kw)
    return d


PJ = "parameters.json"
params = [
    P("temp0", "K", "run temperature in degrees C (solver convention), supplied by the solver; also the energy reference T_0 of S038/S039 (ice at temp0 has zero energy)", **{"from": "temp0"}),
    P("alpha_c", "1", "condensation coefficient, run condition in [1e-4, 1] (parameters.json conditions)", condition="alpha_c"),
    P("theta", "1", "Young contact angle of ice on the grain, measured through the ice, in radians; run condition in [20, 160] degrees (parameters.json conditions)", condition="theta"),
    # ---- parameters.json ----
    P("T_lo", "K", "lowest run temperature, -80 degrees C (parameters.json conditions.temperature)", value=-80.0),
    P("T_hi", "K", "highest run temperature, 0 degrees C (parameters.json conditions.temperature; T_m of ice)", value=0.0),
    P("dT_margin", "K", "margin of the temperature bounds beyond the parameters.json range (work order: about 1 K, the largest temperature difference within a sample)", value=1.0),
    P("dT_test", "K", "half width of the temperature test_range: 0.01 K keeps rho_vs within 0.2% so the tilt clip is not crossed in the Jacobian test", value=0.01),
    P("p_gas", "Pa", "pore gas pressure, 1 atm (parameters.json conditions.pressure)", value=101325.0),
    P("rho_i", "kg/m^3", "density of ice (parameters.json)", value=919.0),
    P("k_i", "W/(m*K)", "thermal conductivity of ice (parameters.json)", value=2.29),
    P("c_i", "J/(kg*K)", "specific heat of ice (parameters.json)", value=1960.0),
    P("M_a", "kg/mol", "molar mass of dry air (parameters.json)", value=0.0289644),
    P("k_a", "W/(m*K)", "thermal conductivity of pore air (parameters.json)", value=0.02),
    P("c_a", "J/(kg*K)", "specific heat of air at constant pressure (parameters.json; flagged there)", value=1044.0),
    P("rho_r", "kg/m^3", "density of the basalt grains (parameters.json)", value=2900.0),
    P("k_r", "W/(m*K)", "thermal conductivity of the grains (parameters.json)", value=1.7),
    P("c_r", "J/(kg*K)", "specific heat of the grains (parameters.json)", value=840.0),
    P("L_sub", "J/kg", "latent heat of sublimation (parameters.json)", value=2830000.0),
    P("gamma_iv", "J/m^2", "ice-vapor surface energy (parameters.json)", value=0.109),
    P("m_w", "kg", "mass of one water molecule (parameters.json)", value=2.9915e-26),
    P("k_B", "J/K", "Boltzmann constant (parameters.json)", value=1.380649e-23),
    P("N_A", "1/mol", "Avogadro constant (parameters.json)", value=6.02214076e23),
    # ---- literature ----
    P("T_zeroC", "K", "0 degrees C in kelvin, T0 = 273.15 K of Massman Eq. (1); converts the solver's degrees C to K in every law", value=273.15, source="S053:massman_1998_f7c2-c011"),
    P("b0", "1", "Murphy and Koop (2005) Eq. (7) constant term", value=9.550426, source="S061:murphy_2005_322a-c001"),
    P("b1", "K", "Murphy and Koop (2005) Eq. (7) coefficient of 1/T", value=-5723.265, source="S061:murphy_2005_322a-c001"),
    P("b2", "1", "Murphy and Koop (2005) Eq. (7) coefficient of ln(T/K)", value=3.53068, source="S061:murphy_2005_322a-c001"),
    P("b3", "1/K", "Murphy and Koop (2005) Eq. (7) coefficient of T", value=-0.00728332, source="S061:murphy_2005_322a-c001"),
    P("p_unit", "Pa", "unit of Murphy-Koop Eq. (7): pressure in Pa", value=1.0, source="S061:murphy_2005_322a-c002"),
    P("T_unit", "K", "unit of Murphy-Koop Eq. (7): temperature in K (argument of the logarithm)", value=1.0, source="S061:murphy_2005_322a-c002"),
    P("D_F", "m^2/s", "diffusivity of water vapor in air used by Fourteau et al. (2021), Table D1: the anchor of D_v. Known limit: with the Massman exponent it gives 2.2176e-5 m^2/s at 273.15 K, 1.8% above Massman's 0.2178 cm^2/s", value=2e-05, source="S055:fourteau_2021_70f7-c002"),
    P("T_F", "K", "temperature of the D_F anchor: Fourteau et al. run all simulations at a mean temperature of 258 K", value=258.0, source="S055:fourteau_2021_70f7-c003"),
    P("p_F", "Pa", "pressure of the D_F anchor: no pressure is stated (fourteau_2021_70f7-c004), so 1 atm is assumed (assumption A4; value of parameters.json conditions.pressure)", value=101325.0),
    P("n_D", "1", "temperature exponent of the diffusivity, Massman (1998) one-parameter value 1.81", value=1.81, source="S060:massman_1998_f7c2-c005"),
    # ---- derived constants (derivation steps) ----
    P("a_k", "1", "thin-interface kinetic constant F_hat - K_hat (S041 S9)", value=0.5539003),
    P("q2", "1", "fit coefficient of Q(s) = I(s)/I_W, s^2 term (S049 S5)", value=1.9582),
    P("q4", "1", "fit coefficient of Q(s), s^4 term (S049 S5)", value=-7.5986),
    P("q6", "1", "fit coefficient of Q(s), s^6 term (S049 S5)", value=24.7965),
    P("q8", "1", "fit coefficient of Q(s), s^8 term (S049 S5)", value=-34.8477),
    P("s_cap", "1", "clip of the tilt lam_c U and range of the Q fit (S049 S5); also the allowed coupling in the W bound", value=0.5),
    P("delta_w", "1", "storage-weight regularization in grains (S043 S3); bound delta_w <= 1e-5 (S048 S11)", value=1e-06),
    P("eps_v", "1", "threshold of the growth limiter: growth is slowed only where rho_v < eps_v rho_vs (S039 S3)", value=0.001),
    P("eps_fl", "1", "relative floor of rho_v inside the limiter: rho_fl = eps_fl eps_v rho_vs (kg m^-3); growth at rho_v <= rho_fl is slowed by eps_fl instead of stopped (S062 S4)", value=1e-06),
    P("e_phi", "1", "floor of |grad phi| relative to the largest gradient sqrt(2)/(4W) of the equilibrium profile; anti-trapping current lost <= (pi/2) e_phi = 1.6e-3 (S062 S6); no derived lower bound (known limit: the Jacobian of grad phi/q_phi grows as 1/eps_phi)", value=0.001),
    P("e_psi", "1", "floor of |grad psi| relative to the wall gradient 1/(2 xi_g); wetting drive lost <= e_psi(1 + ln(1/e_psi)) = 1.5e-5 (S062 S5)", value=1e-06),
    P("phi_eps", "1", "top clip of the initial phase field, phi <= 1 - phi_eps, so the vapor row is not identically zero in bulk ice; ice-mass error <= phi_eps (S062 S13)", value=1e-06),
    P("h_mesh", "m", "mesh spacing of the value rule: 0.16518 um from the 8 x 100,000 unknown budget for the 90 x 48 um sample with 5 fields (S048 S12); set per test", value=1.6518e-07),
    # ---- tolerances and geometry descriptors of the bounds (S048 A5, S049 A5, this step) ----
    P("eps_chi", "1", "allowed (W chi)^2 thin-interface curvature error (S048 S3)", value=0.04),
    P("R_min", "m", "smallest ice radius of curvature to be represented (S048)", value=2.5e-06),
    P("U_imax", "1", "largest interface supersaturation expected (0.008 in the 4.10 sample at alpha_c = 1e-3, S049 S1)", value=0.008),
    P("eps_q", "1", "allowed relative heat or vapor flux error across a gas layer (S048 S4)", value=0.05),
    P("ell_T", "m", "thinnest gas layer carrying the heat or vapor flux of a test; heat tests need >= 22.2 um at h_mesh = 0.165 um, or a finer h_mesh (S049 S10)", value=2.5e-05),
    P("G_g", "1", "gas-gradient coefficient of the Gibbs-Thomson temperature offset (S042 S11)", value=3.361208),
    P("m_ra", "1", "grain-air interface-resistance coefficient (S043 S13)", value=3.7532),
    P("b_min", "m", "thinnest grain, grain neck or pore throat (S048/S049)", value=5e-06),
    P("x_leak", "1", "root of the leak law for m = 5.457 at eps_leak = 0.01 (S049 S9)", value=17.486),
    P("eps_c", "1", "allowed relative error of an ice-grain contact length (S048 S6)", value=0.1),
    P("ell_c", "m", "smallest ice-grain contact length to be represented (S049)", value=7e-06),
    P("c_ang", "1", "coefficient of the contact-angle error bound |ell_ex| <= c_ang a^2 xi_g (S048 S7)", value=0.2235172),
    P("chi_c", "m^-1", "ice-surface curvature at a contact line (S048)", value=200000.0),
    P("eps_th", "1", "allowed contact-angle error, 2 degrees in radians (S048)", value=0.0349066),
    P("C_Y", "1", "coefficient of the Yu-trend angle error (S048 S8)", value=0.5848),
    P("eps_kg", "1", "allowed wall-curvature correction xi_g kappa_g (S049)", value=0.05),
    P("kappa_gmax", "m^-1", "largest grain-surface curvature, 1/(2.5 um) for 5 um grains in 2D (S049 A5)", value=400000.0),
    P("eps_m", "1", "allowed relative error of the initial ice mass (S062 S13)", value=0.05),
    P("delta_ice", "m", "thinnest initial ice on grains, as V_ice/A_ice-grain (S062 S13)", value=5e-06),
    P("psi_span", "1", "0.015-0.985 width of the psi profile in units of xi_g (S048 S2)", value=7.0131),
]

C_RES = 0  # placeholder
W_hi = ("Min(sqrt(eps_chi)*R_min, 6*s_cap*gamma_iv*m_w/(sqrt(2)*rho_i*k_B*(T_hi + T_zeroC)*U_imax), "
        "eps_q*ell_T/(2*G_g), eps_q*ell_T/(2*(log(k_i/k_a)/sqrt(2))*(1 - k_a/k_i)))")
xi_lo = "c_ang*cos(theta)**2*W**2*chi_c/(eps_th*sin(theta))"
xi_hi = ("Min(eps_q*ell_T/(2*m_ra), b_min/x_leak, (eps_c*ell_c*sin(theta) - sqrt(2)*log(2)*W/2)/Abs(cos(theta)), "
         "eps_th*sin(theta)*ell_c/C_Y, eps_kg/kappa_gmax, ell_s/2, 2*eps_m*delta_ice - ell_s**2*kappa_gmax)")
ell_lo = "2*xi_g"
ell_hi = "sqrt(h_mesh/kappa_gmax)"

params += [
    P("W", "m", "width of the diffuse ice-gas interface (numerical length). Bounds: W <= sqrt(eps_chi) R_min (curvature, S048 S3); W <= 6 s_cap d_0(T_hi)/(sqrt2 U_imax) (coupling with the U-dependent tau_phi, S049 S5); W <= eps_q ell_T/(2 G_g) and <= eps_q ell_T/(2 J_k (1 - k_a/k_i)) (heat and temperature-gradient tests across a gas layer of thickness ell_T, S048 S4: the heat tests need ell_T >= 22.2 um at W = 0.165 um, or a finer h_mesh); no derived lower bound besides the mesh rule. Value rule: W = h_mesh. Mesh rule: 1 element per W (5.92 elements across the 0.015-0.985 width of phi, S048 S2).",
      resolution={"bounds": [0, W_hi], "choice": "h_mesh", "elements_per_length": 1.0,
                  "derived_in": ["S041:S16", "S048:S2", "S048:S3", "S048:S4", "S048:S12", "S049:S3", "S049:S5", "S049:S10"]}),
    P("xi_g", "m", "width of the sharpened grain-wall indicator psi (the 'psi width', numerical length). Lower bound: contact-angle error c_ang cos^2(theta) W^2 chi_c/(eps_th sin(theta)) (S048 S7). Upper bounds: grain-air heat resistance eps_q ell_T/(2 m_ra) (S048 S5; heat tests need ell_T >= 17.7 um at the value rule or a finer h_mesh); leak b_min/x_leak (S049 S9); contact foot (eps_c ell_c sin(theta) - F_hat W)/|cos(theta)| (S048 S6); Yu trend eps_th sin(theta) ell_c/C_Y (S048 S8); eps_kg/kappa_gmax (S049 S10); ell_s/2 (m_sh >= 2, S062 S12); thin initial ice 2 eps_m delta_ice - ell_s^2 kappa_gmax (S062 S13: tighten xi_g when the initial ice is thin). Value rule: xi_g = 5 h_mesh/psi_span = 0.7129 h_mesh. Mesh rule: psi_span/5 = 1.4026 elements per xi_g (5 elements across the 0.015-0.985 width of psi).",
      resolution={"bounds": [xi_lo, xi_hi], "choice": "5*h_mesh/psi_span", "elements_per_length": 1.40262,
                  "derived_in": ["S043:S13", "S048:S2", "S048:S5", "S048:S6", "S048:S7", "S048:S8", "S049:S9", "S049:S10", "S062:S12", "S062:S13"]}),
    P("ell_s", "m", "smoothing length of the field psi_s that filters pore_mask (numerical length). Lower bound 2 xi_g (sharpening exponent m_sh = ell_s/xi_g >= 2 keeps the Jacobian of S_m finite at psi_s = 0, S062 S12; S049 needed only m >= 1). Upper bound sqrt(2 delta_g/kappa_gmax) with the allowed wall shift delta_g = h_mesh/2, i.e. sqrt(h_mesh/kappa_gmax) (S049 S8); grains and pores must also be thicker than b_th ~ ell_s ln(ell_s/delta_g) = 1.44 um. Value rule: the upper bound, 0.643 um = 3.89 h_mesh, which minimizes the staircase tilt. Staircase of a 0/1 pore_mask: wall tilt up to 0.5054 (h_vox/ell_s)^0.6801 rad, 11.5 degrees at the value rule (0.36 degrees for area-fraction masks) (S049 S6); this error is not bounded, it is a known limit. Mesh rule: 3.89 elements per ell_s.",
      resolution={"bounds": [ell_lo, ell_hi], "choice": "sqrt(h_mesh/kappa_gmax)", "elements_per_length": 3.89,
                  "derived_in": ["S049:S6", "S049:S7", "S049:S8", "S049:S9", "S050:S1", "S062:S12"]}),
]

functions = [
    ("TK", "K", "absolute temperature T + 273.15 K", "T + T_zeroC"),
    ("T0K", "K", "absolute run temperature", "temp0 + T_zeroC"),
    ("rho_vs", "kg/m^3", "saturation vapor density over flat ice, m_w p_ice/(k_B T), p_ice from Murphy-Koop Eq. (7) at the local T", "m_w*p_unit/(k_B*TK)*exp(b0 + b1/TK + b2*log(TK/T_unit) + b3*TK)"),
    ("D_v", "m^2/s", "vapor diffusivity in air: Fourteau anchor D_F at T_F, 1 atm, with Massman exponent n_D and inverse pressure law", "D_F*(p_F/p_gas)*(TK/T_F)**n_D"),
    ("d_0", "m", "capillary length gamma_iv m_w/(rho_i k_B T) at the local T", "gamma_iv*m_w/(rho_i*k_B*TK)"),
    ("beta_sub", "s/m", "Hertz-Knudsen kinetic coefficient sqrt(2 pi m_w/(k_B T))/alpha_c at the local T", "sqrt(2*pi*m_w/(k_B*TK))/alpha_c"),
    ("C_g", "J/(m^3*K)", "volumetric heat capacity of pore air at the run temperature, p M_a c_a/(N_A k_B T_0) (S038)", "p_gas*M_a*c_a/(N_A*k_B*T0K)"),
    ("lam_c", "1", "coupling constant sqrt(2) W/(6 d_0) (S041 S11)", "sqrt(2)*W/(6*d_0)"),
    ("tau41", "s", "relaxation time of S041 S12", "W**2/(rho_vs*d_0)*(rho_i*beta_sub + a_k*(rho_i - rho_vs)*W/D_v)"),
    ("U", "1", "supersaturation rho_v/rho_vs - 1", "rho_v/rho_vs - 1"),
    ("s_bar", "1", "tilt lam_c U clipped to [-s_cap, s_cap] (S049 S5)", "Min(Max(lam_c*U, -s_cap), s_cap)"),
    ("Q_s", "1", "fitted I(s)/I_W (S049 S5), >= 1 on |s| <= 1/2", "1 + q2*s_bar**2 + q4*s_bar**4 + q6*s_bar**6 + q8*s_bar**8"),
    ("tau_phi", "s", "relaxation time tau41/Q(s_bar) (S050 S2)", "tau41/Q_s"),
    ("m_sh", "1", "sharpening exponent ell_s/xi_g", "ell_s/xi_g"),
    ("psi_lo", "1", "psi_s clamped to [0, 1/2]", "Min(Max(psi_s, 0), 1/2)"),
    ("psi_hi", "1", "psi_s clamped to [1/2, 1]", "Max(Min(psi_s, 1), 1/2)"),
    ("psi", "1", "sharpened wall indicator S_m(psi_s) (S049 S7, S050 S1)", "(2*psi_lo)**m_sh/2 - (2 - 2*psi_hi)**m_sh/2 + 1/2"),
    ("dpsi", "1", "S_m'(psi_s), zero outside [0, 1]", "m_sh*((2*psi_lo)**(m_sh - 1) + (2 - 2*psi_hi)**(m_sh - 1) - 1)"),
    ("w", "1", "storage weight and pore fraction delta_w + (1 - delta_w) psi (S043 S3)", "delta_w + (1 - delta_w)*psi"),
    ("dw", "1", "dw/dpsi_s", "(1 - delta_w)*dpsi"),
    ("a_at", "1", "anti-trapping coefficient 1/sqrt(2) (S041 S6)", "sqrt(2)/2"),
    ("fp", "1", "double-well derivative f'(phi) = 2 phi (1 - phi)(1 - 2 phi)", "2*phi*(1 - phi)*(1 - 2*phi)"),
    ("gp", "1", "tilt derivative g'(phi) = 30 phi^2 (1 - phi)^2", "30*phi**2*(1 - phi)**2"),
    ("gpsi2", "m^-2", "|grad psi|^2 = S_m'(psi_s)^2 |grad psi_s|^2", "dpsi**2*(grad_psi_s_x**2 + grad_psi_s_y**2 + grad_psi_s_z**2)"),
    ("eps_psi", "m^-1", "floor of |grad psi|: e_psi times the wall gradient 1/(2 xi_g)", "e_psi/(2*xi_g)"),
    ("A_psi", "m^-1", "regularized |grad psi| = sqrt(|grad psi|^2 + eps_psi^2) - eps_psi: zero where grad psi = 0, within eps_psi of |grad psi| everywhere", "sqrt(gpsi2 + eps_psi**2) - eps_psi"),
    ("gphi2", "m^-2", "|grad phi|^2", "grad_phi_x**2 + grad_phi_y**2 + grad_phi_z**2"),
    ("eps_phi", "m^-1", "floor of |grad phi|: e_phi times the largest equilibrium gradient sqrt(2)/(4 W)", "e_phi*sqrt(2)/(4*W)"),
    ("q_phi", "m^-1", "regularized |grad phi| = sqrt(|grad phi|^2 + eps_phi^2) in the anti-trapping normal", "sqrt(gphi2 + eps_phi**2)"),
    ("sigma_v", "1", "vapor-availability factor Min(1, rho_v/(eps_v rho_vs)), kept >= 0 (S039 S3)", "Max(0, Min(1, rho_v/(eps_v*rho_vs)))"),
    ("rho_fl", "kg/m^3", "floor of rho_v in the limiter, eps_fl eps_v rho_vs", "eps_fl*eps_v*rho_vs"),
    ("r_phi", "1/s", "ice growth rate seen by the relaxation term: phidot + G_lim = phidot/sigma_v for growth (S039 S3). It equals the unlimited rate phidot wherever rho_v >= eps_v rho_vs or phidot <= 0", "phidot + Max(0, eps_v*rho_vs/Max(rho_v, rho_fl) - 1)*Max(phidot, 0)"),
    ("C_vol", "J/(m^3*K)", "volumetric heat capacity w phi rho_i c_i + w (1 - phi) C_g + (1 - w) rho_r c_r (S043 S5)", "w*phi*rho_i*c_i + w*(1 - phi)*C_g + (1 - w)*rho_r*c_r"),
    ("k_vol", "W/(m*K)", "conductivity w phi k_i + w (1 - phi) k_a + (1 - w) k_r (S043 S5)", "w*phi*k_i + w*(1 - phi)*k_a + (1 - w)*k_r"),
]
functions = [{"name": n, "units": u, "description": d, "expr": e} for (n, u, d, e) in functions]

fields = [
    {"name": "psi_s", "units": "1", "description": "smoothed pore indicator, solution of psi_s - div(ell_s^2 grad psi_s) = pore_mask (S050 S1); time independent; natural or periodic boundary only. Not a physical quantity: a discrete overshoot outside [0, 1] is cut off by the clamps of S_m, so it has no bounds.",
     "test_range": [0.55, 0.95]},
    {"name": "phidot", "units": "1/s", "description": "time derivative of phi carried as a field (renamed from phi_t of S039-S050); 0 inside grains. No physical bound.",
     "test_range": [1e-07, 1e-06]},
    {"name": "phi", "units": "1", "description": "ice phase field: ice share of the pore space, 1 in ice, 0 in gas (S039); 0 inside grains (no meaning there)",
     "test_range": [0.2, 0.8], "bounds": [0, 1], "grain_value": 0},
    {"name": "rho_v", "units": "kg/m^3", "description": "water vapor density in the pore gas; inside grains it keeps its initial value rho_vs(T) (no meaning there). test_range is within 0.1% of rho_vs(temp0), so the tilt clip and the limiter kinks are not crossed.",
     "test_range": [f"(999/1000)*{RVS_T0}", f"(1001/1000)*{RVS_T0}"], "bounds": [0, "rho_i"], "grain_value": RVS_Tc},
    {"name": "T", "units": "K", "description": "temperature in degrees C (solver convention), one field through ice, gas and grain. Bounds: the parameters.json range plus 1 K. test_range is +-0.01 K so that rho_vs varies by < 0.2% and the tilt clip is not crossed.",
     "test_range": ["temp0 - dT_test", "temp0 + dT_test"], "bounds": ["T_lo - dT_margin", "T_hi + dT_margin"]},
]

equations = {
    "psi_s": {"F0": "psi_s - pore_mask", "F1": "ell_s**2*grad_psi_s_i",
              "description": "screened-Poisson smoothing of pore_mask (S050 S1). Not a conservation law; natural (zero normal derivative) or periodic boundary whatever the other fields' conditions."},
    "phidot": {"F0": "phidot - phi_t", "description": "phidot equals the time derivative of phi"},
    "phi": {"F0": "w*tau_phi*r_phi + psi*fp - psi*lam_c*gp*U - sqrt(2)*W*cos(theta)*phi*(1 - phi)*A_psi",
            "F1": "psi*W**2*grad_phi_i",
            "description": "phase-field equation with grains, wetting, U-dependent relaxation time and growth limiter (S050 S3). Not a conservation law."},
    "rho_v": {"F0": "-(w*((rho_i - rho_v)*phi_t + (1 - phi)*rho_v_t) + dw*psi_s_t*(rho_i*phi + (1 - phi)*rho_v))",
              "F1": "psi*" + J_I,
              "description": "water mass per unit volume: F0 = -d_t[w (rho_i phi + (1 - phi) rho_v)] by the chain rule, F1 = psi J = physical water flux (S050 S4). Natural condition: no water flux."},
    "T": {"F0": ("-(C_vol*T_t + (T - temp0)*(dw*psi_s_t*(phi*rho_i*c_i + (1 - phi)*C_g - rho_r*c_r) + w*phi_t*(rho_i*c_i - C_g))"
                 " + L_sub*(dw*psi_s_t*(1 - phi)*rho_v + w*((1 - phi)*rho_v_t - rho_v*phi_t)))"),
          "F1": "-k_vol*grad_T_i + L_sub*psi*" + J_I,
          "description": "energy per unit volume relative to ice at temp0: F0 = -d_t[C_vol (T - temp0) + L_sub w (1 - phi) rho_v], F1 = F_E = -k grad T + L_sub psi J = physical energy flux (S050 S5). Natural condition: F_E . nu = 0. At a boundary where rho_v is held, hold T as well; otherwise F_E . nu = 0 there makes conduction supply the latent heat of the vapor that leaves (S050 Q2, S062 S8)."},
}

to_contract = {
    "ice_fraction": f"{W_IN}*phi",
    "gas_fraction": f"{W_IN}*(1 - phi)",
    "T": "T",
    "rho_v": "rho_v",
}
from_contract = {
    "psi_s": f"(2*Min({P_INV}, 1/2))**(xi_g/ell_s)/2 - (2 - 2*Max({P_INV}, 1/2))**(xi_g/ell_s)/2 + 1/2",
    "phidot": "0",
    "phi": "Min(ice_fraction/(ice_fraction + gas_fraction), 1 - phi_eps)",
    "rho_v": "rho_v",
    "T": "T",
}

model = {
    "name": "regolith_ice_pf",
    "description": ("Pore-scale model of water ice in a granular regolith (S062): one-sided quantitative phase field phi for ice "
                    "(S039, S041) with anti-trapping, U-dependent relaxation time (S049), growth limiter (S039), smoothed-boundary grains "
                    "through psi = S_m(psi_s) with psi_s filtered from pore_mask (S043, S049, S050), wetting term (S046), water and energy "
                    "in conservation form with F1 the physical flux (S050). Contract: ice_fraction = w phi, gas_fraction = w (1 - phi), "
                    "T, rho_v. Initial ice map: phi = Min(f_i/(f_i + f_g), 1 - phi_eps), 0 in grains; relative initial ice-mass error "
                    "<= (xi_g + ell_s^2 kappa_gmax)/(2 delta_ice) + phi_eps, linear in xi_g and quadratic in ell_s (S062 S13). Boundaries: "
                    "closed = natural on all fields; held T or rho_v = Dirichlet on that field (hold T too where rho_v is held); periodic; "
                    "psi_s always natural or periodic."),
    "fields": fields,
    "aux": [{"name": "pore_mask", "units": "1", "default": 1,
             "description": "grain geometry, 1 in pore space, 0 in grain, at the mesh nodes. Used only as the source of psi_s; walls are the psi = 1/2 contour of S_m(psi_s). A 0/1 staircase tilts walls by up to 0.5054 (h_vox/ell_s)^0.6801 rad (11.5 deg at the value rule; 0.36 deg for area-fraction masks) (S049 S6)."}],
    "params": params,
    "functions": functions,
    "equations": equations,
    "to_contract": to_contract,
    "from_contract": from_contract,
}

for eq in equations.values():
    if "F1" in eq:
        eq["F1"] = comps(eq["F1"])

with open("model.json", "w") as f:
    json.dump(model, f, indent=1)
print("wrote model.json:", len(fields), "fields,", len(params), "params,", len(functions), "functions")
