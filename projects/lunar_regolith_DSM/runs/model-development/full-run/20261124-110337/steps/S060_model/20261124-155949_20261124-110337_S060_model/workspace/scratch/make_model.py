"""Build model.json from inputs/S044_model.json with the S058 tau_phi (S060 work order)."""
import json, copy

src = json.load(open('inputs/S044_model.json'))
m = copy.deepcopy(src)

m['name'] = 'psi_sbm_C'
m['description'] = (
    "Candidate C (S012): fixed grain field psi (1 pore, 0 grain) in a two-phase ice/vapor phase field "
    "(smoothed boundary), with wetting term. phi equation S015 with lambda_phi (S015 S11, unchanged) and "
    "tau_phi from S058 (one-sided thin-interface analysis: the a2*eps*(1/D_heat + 1/D_v) term is dropped, "
    "the heat term drho_vs0*L_sub*eps*I_k/k_a is added; reference convention: the sharp-interface kinetic law "
    "refers to the gas-side outer fields rho_v and T extrapolated to the phi = 1/2 level, S058 A5). "
    "Energy S016 (enthalpy, volume-fraction C and k), water S043 (vapor storage weight psi(1-phi)+delta_v, "
    "exchange psi(rho_i-rho_v) phi_t, sealed grain flux), rho_vs(T) S022, fractions and test ranges S020; "
    "water and energy equations and contract maps unchanged from S044. Fluxes F1 are minus the physical "
    "fluxes (solver form F0 - div F1 = 0). Known difference under criterion 2: what is conserved exactly is "
    "W + delta_v*rho_v, with W = psi*(rho_i*phi + (1-phi)*rho_v) the contract water; contract water itself is "
    "conserved to a relative O(delta_v) of the vapor content (S043 S10)."
)

# params: drop those no longer used (a2, D_v0T); everything else unchanged
drop_params = {'a2', 'D_v0T'}
m['params'] = [p for p in m['params'] if p['name'] not in drop_params]

# functions: drop D_heat (unused), replace tau_phi, add k_r, I_k, drho_vs0 before tau_phi
new_funcs = []
for f in m['functions']:
    if f['name'] == 'D_heat':
        continue
    if f['name'] == 'tau_phi':
        new_funcs.append({
            "name": "drho_vs0",
            "units": "kg/(m^3*K)",
            "expr": "rho_vs0*(rho_a*b_vs + rho_vs0)/(rho_a*b_vs)*(-K0/T0**2 + K2 + 2*K3*T0 + 3*K4*T0**2 + K5/T0)",
            "description": "slope d rho_vs/dT of the S022 saturation law at T0 (S058 S9); does not depend on eps"
        })
        new_funcs.append({
            "name": "k_r",
            "units": "1",
            "expr": "k_i/k_a",
            "description": "conductivity ratio r = k_i/k_a (S058 S7); built from parameter names"
        })
        new_funcs.append({
            "name": "I_k",
            "units": "1",
            "expr": "(3*(k_r - 1)*((k_r - 1)**2 - 4*(k_r - 1) - 4) + 2*k_r**2*((k_r - 1)**2 - 3*(k_r - 1) + 6)*log(k_r))/(2*(k_r - 1)**5)",
            "description": "I_k = int_0^1 (1-p)^2(6p^2+3p+1)/(1+(r-1)p) dp in closed form (S058 S7, S13), rewritten in s = r - 1 so only integers up to 6 appear (S060); does not depend on eps"
        })
        new_funcs.append({
            "name": "tau_phi",
            "units": "s",
            "expr": "eps*lambda_phi*(beta_hk/a1 + drho_vs0*L_sub*eps*I_k/(a1*k_a))",
            "description": "phase-field relaxation time (S058 S8): eps*lambda_phi/a1*(beta + drho_vs0*L*eps*I_k/k_a); gas-side extrapolated reference convention (S058 A5)"
        })
        continue
    new_funcs.append(f)
m['functions'] = new_funcs

json.dump(m, open('model.json', 'w'), indent=1)
print('wrote model.json:', len(m['params']), 'params,', len(m['functions']), 'functions')
