"""Build model.json for candidate C from S013-S016, S020, S022 and parameters.json.
Every numeric param value is read from parameters.json here (never typed).
The test_range numbers are computed here with the S022 law."""
import json, math

P = json.load(open('inputs/parameters.json'))['parameters']
v = lambda key: P[key]['value']

# ---- params: (model name, parameters.json key, pint units, description) ----
param_map = [
    ('rho_i', 'rho_i', 'kg/m^3', 'density of ice'),
    ('rho_a', 'rho_a', 'kg/m^3', 'density of air (only in rho_vs, S022)'),
    ('b_vs', 'b_vs', '1', 'molar-mass ratio in the humidity ratio (S022)'),
    ('rho_vs0', 'rho_vs', 'kg/m^3', 'saturation vapor density over flat ice at T0 (parameters.json rho_vs; S022 reference)'),
    ('T0', 'T0', 'K', 'reference temperature of the run (enthalpy reference, S016 A4; S022 reference)'),
    ('T_abs0', 'T_abs0', 'K', '0 degrees C in kelvin'),
    ('K0', 'ashrae_K0', 'K', 'ASHRAE coefficient 0 (S022)'),
    ('K2', 'ashrae_K2', '1/K', 'ASHRAE coefficient 2 (S022)'),
    ('K3', 'ashrae_K3', '1/K^2', 'ASHRAE coefficient 3 (S022)'),
    ('K4', 'ashrae_K4', '1/K^3', 'ASHRAE coefficient 4 (S022)'),
    ('K5', 'ashrae_K5', '1', 'ASHRAE coefficient 5 (S022)'),
    ('D_v0', 'D_v0', 'm^2/s', 'vapor diffusivity in air at 273.15 K (S013 S12)'),
    ('n_D', 'D_exp', '1', 'temperature exponent of D_v (S013 S12)'),
    ('D_v0T', 'D_v', 'm^2/s', 'vapor diffusivity at T0 (parameters.json D_v), used in tau_phi (S015 S11)'),
    ('k_i', 'k_i', 'W/(m*K)', 'thermal conductivity of ice'),
    ('k_a', 'k_a', 'W/(m*K)', 'thermal conductivity of air'),
    ('k_g', 'k_g', 'W/(m*K)', 'thermal conductivity of grain (user choice, unverified)'),
    ('C_i', 'C_i', 'J/(m^3*K)', 'volumetric heat capacity of ice'),
    ('C_a', 'C_a', 'J/(m^3*K)', 'volumetric heat capacity of air'),
    ('C_g', 'C_g', 'J/(m^3*K)', 'volumetric heat capacity of grain (user choice, unverified)'),
    ('L_sub', 'L_sub', 'J/kg', 'latent heat of sublimation'),
    ('d0', 'd0', 'm', 'capillary length, supersaturation form (S015 S11)'),
    ('beta_hk', 'beta', 's/m', 'Hertz-Knudsen kinetic coefficient, density form (parameters.json beta; renamed: beta is a SymPy function)'),
    ('a1', 'a1', '1', 'thin-interface constant of this form of the phi equation (S015 S10)'),
    ('a2', 'a2', '1', 'thin-interface constant of this form of the phi equation (S015 S10)'),
    ('cos_theta', 'cos_theta', '1', 'cosine of the Young contact angle, parameters.json cos_theta used directly (S026.Q1 option a)'),
]
params = [{'name': 'eps', 'units': 'm', 'from': 'eps',
           'description': 'interface width, read from the solver'}]
for name, key, units, desc in param_map:
    params.append({'name': name, 'units': units, 'value': v(key),
                   'description': desc + ' [parameters.json ' + key + ']'})

TK = '(T + T_abs0)'
functions = [
    ('norm_grad_psi', '1/m', 'sqrt(grad_psi_x**2 + grad_psi_y**2 + grad_psi_z**2)',
     '|grad psi| for the wetting term (S015 S3)'),
    ('D_v', 'm^2/s', f'D_v0*({TK}/T_abs0)**n_D', 'vapor diffusivity in air, T in degrees C (S013 S12)'),
    ('X_vs', '1', f'({TK}/T0)**K5*exp(K0*(1/{TK} - 1/T0) + K2*({TK} - T0) + K3*({TK}**2 - T0**2) + K4*({TK}**3 - T0**3))',
     'pressure ratio p_vs(T)/p_vs(T0) (S022 S4)'),
    ('rho_vs', 'kg/m^3', 'rho_a*b_vs*rho_vs0*X_vs/(rho_a*b_vs + rho_vs0*(1 - X_vs))',
     'saturation vapor density over flat ice, T in degrees C (S022 S6)'),
    ('D_heat', 'm^2/s', '(k_i/C_i + k_a/C_a)/2', 'mean thermal diffusivity of ice and air (S015 S11)'),
    ('lambda_phi', '1', 'a1*eps*rho_i/(d0*rho_vs0)', 'phase-field coupling constant (S015 S11)'),
    ('tau_phi', 's', 'eps*lambda_phi*(beta_hk/a1 + a2*eps*(1/D_heat + 1/D_v0T))',
     'phase-field relaxation time (S015 S11)'),
    ('C_vol', 'J/(m^3*K)', 'psi*phi*C_i + psi*(1 - phi)*C_a + (1 - psi)*C_g',
     'heat capacity per unit volume, volume-fraction sum (S016 S1)'),
    ('k_eff', 'W/(m*K)', 'psi*phi*k_i + psi*(1 - phi)*k_a + (1 - psi)*k_g',
     'effective thermal conductivity, volume-fraction sum (S016 S2)'),
]
functions = [{'name': n, 'units': u, 'expr': e, 'description': d} for n, u, e, d in functions]

# ---- test ranges computed with the S022 law (S020 S8, S9) ----
T0, Ta = v('T0'), v('T_abs0')
T_lo = round(2 * (T0 - Ta), 9)   # 2(T0 - T_abs0) in degC; round off the float noise of 253.15-273.15
T_hi = 0.0
def rho_vs(TC):
    TKv = TC + Ta
    X = (TKv / T0) ** v('ashrae_K5') * math.exp(v('ashrae_K0') * (1 / TKv - 1 / T0) + v('ashrae_K2') * (TKv - T0)
                                                + v('ashrae_K3') * (TKv ** 2 - T0 ** 2) + v('ashrae_K4') * (TKv ** 3 - T0 ** 3))
    ab = v('rho_a') * v('b_vs')
    return ab * v('rho_vs') * X / (ab + v('rho_vs') * (1 - X))
rv_hi = rho_vs(T_hi)
print('T test_range', [T_lo, T_hi], ' raw 2(T0-T_abs0) =', repr(2 * (T0 - Ta)))
print('rho_v test_range', [0.0, rv_hi])

model = {
    'name': 'psi_sbm_C',
    'description': ('Candidate C (S012): fixed grain field psi (1 pore, 0 grain) in a two-phase ice/vapor phase field '
                    '(smoothed boundary), with wetting term. phi equation S015 (regularized storage tau_phi), '
                    'energy S016 (enthalpy, volume-fraction C and k), water S014 (ghost-vapor storage), '
                    'rho_vs(T) S022, fractions and test ranges S020. Fluxes F1 are minus the physical fluxes '
                    '(solver form F0 - div F1 = 0).'),
    'fields': [
        {'name': 'phi', 'units': '1', 'description': 'ice fraction of the pore space (1 ice, 0 gas); ice volume fraction psi*phi',
         'test_range': [0, 1], 'bounds': ['phase_lo', 'phase_hi'], 'grain_value': '0'},
        {'name': 'T', 'units': 'degC', 'description': 'temperature in degrees C (solver unit), in pore and grain',
         'test_range': [T_lo, T_hi]},
        {'name': 'rho_v', 'units': 'kg/m^3', 'description': 'vapor density; physical in the gas, ghost value in ice and grain (S014)',
         'test_range': [0, rv_hi]},
    ],
    'aux': [{'name': 'psi', 'units': '1', 'default': 1, 'description': 'grain indicator: 1 = pore space, 0 = grain'}],
    'params': params + [
        {'name': 'phase_lo', 'units': '1', 'from': 'phase_lo', 'description': 'solver lower phase bound (bounds of phi)'},
        {'name': 'phase_hi', 'units': '1', 'from': 'phase_hi', 'description': 'solver upper phase bound (bounds of phi)'},
    ],
    'functions': functions,
    'equations': {
        'phi': {
            'description': 'S015 result: dimensionless phi equation with storage tau_phi everywhere (S015 S6)',
            'F0': ('tau_phi*phi_t + psi*phi*(1 - phi)*(1 - 2*phi) '
                   '- psi*lambda_phi*phi**2*(1 - phi)**2*(rho_v - rho_vs)/rho_i '
                   '- eps*cos_theta*norm_grad_psi*phi*(1 - phi)'),
            'F1': 'psi*eps**2*grad_phi_i',
        },
        'T': {
            'description': 'S016 result: energy per unit volume [J m^-3 s^-1]; F1 = k grad T = minus the heat flux [W m^-2]',
            'F0': 'C_vol*T_t + psi*(C_i - C_a)*(T + T_abs0 - T0)*phi_t - L_sub*rho_i*psi*phi_t',
            'F1': 'k_eff*grad_T_i',
        },
        'rho_v': {
            'description': 'S014 result: water per unit volume [kg m^-3 s^-1]; F1 = psi(1-phi) D_v grad rho_v = minus the vapor mass flux [kg m^-2 s^-1]',
            'F0': 'psi*rho_i*phi_t + rho_v_t',
            'F1': 'psi*(1 - phi)*D_v*grad_rho_v_i',
        },
    },
    'to_contract': {
        'ice_fraction': 'psi*phi',
        'gas_fraction': 'psi*(1 - phi)',
        'T': 'T',
        'rho_v': 'rho_v',
    },
    'from_contract': {
        'phi': 'ice_fraction/psi',
        'T': 'T',
        'rho_v': 'rho_v',
    },
}
json.dump(model, open('model.json', 'w'), indent=1)
print('wrote model.json with', len(model['params']), 'params,', len(functions), 'functions')
