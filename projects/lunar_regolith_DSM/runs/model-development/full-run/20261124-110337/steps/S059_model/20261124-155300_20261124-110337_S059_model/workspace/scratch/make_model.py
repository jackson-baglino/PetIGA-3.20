"""Build model.json from S044's model.json, changing only the phi-equation kinetics (S058)."""
import json

with open('inputs/S044_model.json') as f:
    m = json.load(f)

# 1. remove the params/functions used only by the old a2 correction
removed_params = {'a2', 'D_v0T'}
m['params'] = [p for p in m['params'] if p['name'] not in removed_params]
m['functions'] = [fn for fn in m['functions'] if fn['name'] != 'D_heat']

# 2. new eps-free helpers drho_vs0 and I_k (S058 S9, S7/S13), inserted before lambda_phi
new_funcs = [
    {
        "name": "drho_vs0",
        "units": "kg/(m^3*K)",
        "expr": "rho_vs0*(rho_a*b_vs + rho_vs0)/(rho_a*b_vs)*(-K0/T0**2 + K2 + 2*K3*T0 + 3*K4*T0**2 + K5/T0)",
        "description": "slope d rho_vs/dT of the S022 saturation law at T0 (S058 S9); constant, does not depend on eps"
    },
    {
        "name": "I_k",
        "units": "1",
        "expr": "(3*(k_i/k_a)**3 - 21*(k_i/k_a)**2 + 21*(k_i/k_a) - 3 + 2*(k_i/k_a)**2*((k_i/k_a)**2 - 5*(k_i/k_a) + 10)*log(k_i/k_a))/(2*(k_i/k_a - 1)**5)",
        "description": "conductivity-ratio integral int_0^1 (1-p)^2(6p^2+3p+1)/(1+(r-1)p) dp, r = k_i/k_a, closed form (S058 S7, S13); constant, does not depend on eps"
    },
]
idx = [fn['name'] for fn in m['functions']].index('lambda_phi')
m['functions'][idx:idx] = new_funcs

# 3. new tau_phi (S058 S8); lambda_phi unchanged
for fn in m['functions']:
    if fn['name'] == 'tau_phi':
        fn['expr'] = "eps*lambda_phi*(beta_hk + drho_vs0*L_sub*eps*I_k/k_a)/a1"
        fn['description'] = ("phase-field relaxation time (S058 S8): leading Hertz-Knudsen term plus the heat-conduction "
                             "correction of the one-sided model; the S015 a2*eps*(1/D_heat + 1/D_v) term is removed (S058 S5). "
                             "Sharp-interface reference: gas-side outer fields extrapolated to the phi = 1/2 level (S058 A5).")
    if fn['name'] == 'lambda_phi':
        fn['description'] = "phase-field coupling constant (S015 S11; re-derived unchanged in S058 S3)"

for p in m['params']:
    if p['name'] == 'L_sub':
        p['description'] = "latent heat of sublimation (energy equation; tau_phi heat term, S058 S8) [parameters.json L_sub]"
    if p['name'] == 'k_i':
        p['description'] = "thermal conductivity of ice (also in I_k, S058) [parameters.json k_i]"
    if p['name'] == 'k_a':
        p['description'] = "thermal conductivity of air (also in I_k and tau_phi, S058) [parameters.json k_a]"
    if p['name'] == 'rho_a':
        p['description'] = "density of air (in rho_vs, S022, and drho_vs0, S058 S9) [parameters.json rho_a]"
    if p['name'] == 'a1':
        p['description'] = "thin-interface constant of this form of the phi equation (S015 S10; re-derived as 5 in S058 S2) [parameters.json a1]"

m['description'] = m['description'].replace(
    "phi equation S015 (regularized storage tau_phi)",
    "phi equation S015 (regularized storage tau_phi) with kinetics of S058 (tau_phi without the a2 term, with the one-sided heat term)")
m['equations']['phi']['description'] = ("S015 result: dimensionless phi equation with storage tau_phi everywhere (S015 S6); "
                                        "tau_phi and lambda_phi from S058")

with open('model.json', 'w') as f:
    json.dump(m, f, indent=1)
print('written; params:', [p['name'] for p in m['params']])
print('functions:', [fn['name'] for fn in m['functions']])
