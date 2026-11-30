"""Build model.json for candidate C from parameters.json and the S013-S022 derivations.

Every physical number is read from inputs/parameters.json (no value typed here except
cos_theta = cos(90 deg) = 0, an integer, and the solver temp0 = -20 from the brief).
"""
import json
import math

P = json.load(open('inputs/parameters.json'))['parameters']
v = lambda k: P[k]['value']

# ---- test_range computations (S020 expressions, evaluated numerically) ----
temp0 = -20.0                      # solver temp0, brief section 4 / work order
T0, T_abs0 = v('T0'), v('T_abs0')
T_lo_from_params = 2 * (T0 - T_abs0)      # S020: 2(T0 - T_abs0)
T_lo_from_temp0 = 2 * temp0               # same expression with the solver's temp0
T_hi = 0.0                                 # S020: 0 degC
K = [v('ashrae_K%d' % i) for i in range(6)]
rho_a, b_vs, rho_vs0 = v('rho_a'), v('b_vs'), v('rho_vs')


def rho_vs_S022(Tc):
    TK = Tc + T_abs0
    X = (TK / T0) ** K[5] * math.exp(K[0] * (1 / TK - 1 / T0) + K[2] * (TK - T0)
                                     + K[3] * (TK ** 2 - T0 ** 2) + K[4] * (TK ** 3 - T0 ** 3))
    return rho_a * b_vs * rho_vs0 * X / (rho_a * b_vs + rho_vs0 * (1 - X))


def rho_vs_orig(Tc):
    TK = Tc + T_abs0
    pvs = math.exp(K[0] / TK + K[1] + K[2] * TK + K[3] * TK ** 2 + K[4] * TK ** 3 + K[5] * math.log(TK))
    return rho_a * b_vs * pvs / (v('p_atm') - pvs)


rho_hi = rho_vs_S022(T_hi)
rho_hi_orig = rho_vs_orig(T_hi)
# high-precision value of the original law at 0 degC (40 digits, from the parameters.json floats)
import mpmath as mp
mp.mp.dps = 40
g = lambda k: mp.mpf(repr(v(k)))
TKm = g('T_abs0')
Km = [g('ashrae_K%d' % i) for i in range(6)]
pvs_m = mp.e ** (Km[0] / TKm + Km[1] + Km[2] * TKm + Km[3] * TKm ** 2 + Km[4] * TKm ** 3 + Km[5] * mp.log(TKm))
rho_hi_mp = g('rho_a') * g('b_vs') * pvs_m / (g('p_atm') - pvs_m)
# never narrow: round the largest value UP at 10 significant digits
top = max(rho_hi_mp, mp.mpf(repr(rho_hi)), mp.mpf(repr(rho_hi_orig)))
e10 = mp.floor(mp.log10(top)) - 9
rho_v_hi = float(mp.ceil(top / mp.mpf(10) ** e10) * mp.mpf(10) ** e10)
assert mp.mpf(repr(rho_v_hi)) >= top
print('rho_v_hi high precision =', mp.nstr(rho_hi_mp, 25), '; rounded up (10 sig.) =', repr(rho_v_hi))
T_lo = min(T_lo_from_params, T_lo_from_temp0)  # never narrow

print('T_lo: 2(T0-T_abs0) =', repr(T_lo_from_params), '; 2*temp0 =', repr(T_lo_from_temp0), '; used', repr(T_lo))
print('rho_v_hi: S022 form =', repr(rho_hi), '; original ASHRAE =', repr(rho_hi_orig), '; used', repr(rho_v_hi))


def par(name, key, units, desc):
    return {"name": name, "units": units, "value": v(key),
            "description": desc + " (parameters.json %s)" % key}


params = [
    {"name": "eps", "units": "m", "from": "eps", "description": "interface width from the solver"},
    {"name": "phase_lo", "units": "1", "from": "phase_lo", "description": "solver lower phase bound (phi bounds)"},
    {"name": "phase_hi", "units": "1", "from": "phase_hi", "description": "solver upper phase bound (phi bounds)"},
    par("rho_i", "rho_i", "kg/m^3", "density of ice"),
    par("k_i", "k_i", "W/(m*K)", "thermal conductivity of ice"),
    par("k_a", "k_a", "W/(m*K)", "thermal conductivity of air"),
    par("k_g", "k_g", "W/(m*K)", "thermal conductivity of grain"),
    par("C_i", "C_i", "J/(m^3*K)", "volumetric heat capacity of ice"),
    par("C_a", "C_a", "J/(m^3*K)", "volumetric heat capacity of air"),
    par("C_g", "C_g", "J/(m^3*K)", "volumetric heat capacity of grain"),
    par("L_sub", "L_sub", "J/kg", "latent heat of sublimation"),
    par("T_abs0", "T_abs0", "K", "0 degC in kelvin"),
    par("T0", "T0", "K", "reference temperature (enthalpy and rho_vs reference)"),
    par("rho_a", "rho_a", "kg/m^3", "density of air"),
    par("b_vs", "b_vs", "1", "molar-mass ratio in the humidity ratio"),
    par("rho_vs0", "rho_vs", "kg/m^3", "saturation vapor density at T0"),
    par("K0", "ashrae_K0", "K", "ASHRAE coefficient 0"),
    par("K2", "ashrae_K2", "1/K", "ASHRAE coefficient 2"),
    par("K3", "ashrae_K3", "1/K^2", "ASHRAE coefficient 3"),
    par("K4", "ashrae_K4", "1/K^3", "ASHRAE coefficient 4"),
    par("K5", "ashrae_K5", "1", "ASHRAE coefficient 5"),
    par("D_v0", "D_v0", "m^2/s", "vapor diffusivity in air at 273.15 K"),
    par("n_D", "D_exp", "1", "temperature exponent of D_v"),
    par("D_v0T", "D_v", "m^2/s", "vapor diffusivity at T0"),
    par("d0", "d0", "m", "capillary length (supersaturation form)"),
    par("beta_hk", "beta", "s/m", "Hertz-Knudsen coefficient, density form"),
    par("a1", "a1", "1", "thin-interface constant"),
    par("a2", "a2", "1", "thin-interface constant"),
    {"name": "cos_theta", "units": "1", "value": 0,
     "description": "cos(theta) with theta = 90 degree (parameters.json theta); cos(90 deg) = 0 exactly"},
]

functions = [
    {"name": "T_K", "units": "K", "expr": "T + T_abs0", "description": "absolute temperature (S022)"},
    {"name": "p_ratio", "units": "1",
     "expr": "(T_K/T0)**K5*exp(K0*(1/T_K - 1/T0) + K2*(T_K - T0) + K3*(T_K**2 - T0**2) + K4*(T_K**3 - T0**3))",
     "description": "p_vs(T)/p_vs(T0), X of S022 S4"},
    {"name": "rho_vs", "units": "kg/m^3",
     "expr": "rho_a*b_vs*rho_vs0*p_ratio/(rho_a*b_vs + rho_vs0*(1 - p_ratio))",
     "description": "saturation vapor density over flat ice (S022 S6)"},
    {"name": "D_v", "units": "m^2/s", "expr": "D_v0*(T_K/T_abs0)**n_D",
     "description": "vapor diffusivity in air (S013 S12)"},
    {"name": "C_vol", "units": "J/(m^3*K)", "expr": "psi*phi*C_i + psi*(1 - phi)*C_a + (1 - psi)*C_g",
     "description": "volume-fraction heat capacity (S016 S1)"},
    {"name": "k_eff", "units": "W/(m*K)", "expr": "psi*phi*k_i + psi*(1 - phi)*k_a + (1 - psi)*k_g",
     "description": "volume-fraction conductivity (S016 S2)"},
    {"name": "D_heat", "units": "m^2/s", "expr": "(k_i/C_i + k_a/C_a)/2",
     "description": "mean thermal diffusivity of ice and air (S015 S11)"},
    {"name": "lambda_phi", "units": "1", "expr": "a1*eps*rho_i/(d0*rho_vs0)",
     "description": "phase-field coupling constant (S015 S11), depends on eps"},
    {"name": "tau_phi", "units": "s",
     "expr": "eps*lambda_phi*(beta_hk/a1 + a2*eps*(1/D_heat + 1/D_v0T))",
     "description": "phase-field relaxation time (S015 S11), depends on eps"},
    {"name": "grad_psi_norm", "units": "1/m",
     "expr": "sqrt(grad_psi_x**2 + grad_psi_y**2 + grad_psi_z**2)",
     "description": "|grad psi| in the wetting term (S015 S3)"},
]

equations = {
    "phi": {
        "F0": "tau_phi*phi_t + psi*phi*(1 - phi)*(1 - 2*phi)"
              " - psi*lambda_phi*phi**2*(1 - phi)**2*(rho_v - rho_vs)/rho_i"
              " - eps*cos_theta*grad_psi_norm*phi*(1 - phi)",
        "F1": "psi*eps**2*grad_phi_i",
        "description": "S015 phase-field equation (regularized storage tau_phi, smoothed boundary, wetting term)"},
    "T": {
        "F0": "C_vol*T_t + psi*(C_i - C_a)*(T + T_abs0 - T0)*phi_t - L_sub*rho_i*psi*phi_t",
        "F1": "k_eff*grad_T_i",
        "description": "S016 energy equation per unit volume, d_t H - div(k grad T); F1 = k grad T (minus the physical heat flux q)"},
    "rho_v": {
        "F0": "psi*rho_i*phi_t + rho_v_t",
        "F1": "psi*(1 - phi)*D_v*grad_rho_v_i",
        "description": "S014 water equation per unit volume, d_t(psi rho_i phi + rho_v) - div(psi(1-phi) D_v grad rho_v)"},
}

model = {
    "name": "psi_sbm_icevapor",
    "description": "Candidate C (S012): two-phase ice/vapor phase field in the pore space with a fixed grain field psi "
                   "(smoothed boundary). Equations from S014 (water), S015 (phi), S016 (energy); rho_vs(T) from S022; "
                   "fraction map and test ranges from S020 (S024: test_range ends evaluated numerically).",
    "fields": [
        {"name": "phi", "units": "1", "description": "ice fraction of the pore space (1 ice, 0 gas)",
         "test_range": [0, 1], "bounds": ["phase_lo", "phase_hi"]},
        {"name": "T", "units": "degC", "description": "temperature, degrees C (solver unit)",
         "test_range": [T_lo, T_hi]},
        {"name": "rho_v", "units": "kg/m^3", "description": "vapor mass density",
         "test_range": [0, rho_v_hi]},
    ],
    "aux": [{"name": "psi", "units": "1", "default": 1, "description": "grain indicator: 1 = pore space, 0 = grain"}],
    "params": params,
    "functions": functions,
    "equations": equations,
    "to_contract": {"ice_fraction": "psi*phi", "gas_fraction": "psi*(1 - phi)", "T": "T", "rho_v": "rho_v"},
    "from_contract": {"phi": "ice_fraction/(ice_fraction + gas_fraction)", "T": "T", "rho_v": "rho_v"},
}

json.dump(model, open('model.json', 'w'), indent=1)
print('wrote model.json')
