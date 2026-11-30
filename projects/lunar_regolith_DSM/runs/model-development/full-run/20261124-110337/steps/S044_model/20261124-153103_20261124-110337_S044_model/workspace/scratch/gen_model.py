"""Build model.json from S028's passing model.json, changing only the water equation (S043)."""
import json, copy

src = json.load(open('inputs/S028_model.json'))
m = copy.deepcopy(src)

m['description'] = (
    "Candidate C (S012): fixed grain field psi (1 pore, 0 grain) in a two-phase ice/vapor phase field "
    "(smoothed boundary), with wetting term. phi equation S015 (regularized storage tau_phi), energy S016 "
    "(enthalpy, volume-fraction C and k), water S043 (vapor storage weight psi(1-phi)+delta_v, exchange "
    "psi(rho_i-rho_v) phi_t, sealed grain flux; replaces S014), rho_vs(T) S022, fractions and test ranges S020. "
    "Fluxes F1 are minus the physical fluxes (solver form F0 - div F1 = 0). Known difference under criterion 2: "
    "what is conserved exactly is W + delta_v*rho_v, with W = psi*(rho_i*phi + (1-phi)*rho_v) the contract water; "
    "contract water itself is conserved to a relative O(delta_v) of the vapor content (S043 S10)."
)

for f in m['fields']:
    if f['name'] == 'rho_v':
        f['description'] = ("vapor density; physical in the gas; in ice and grain a stored value held by the "
                            "storage floor delta_v (S043 S9)")

# delta_v: helper function, defined from params only (no typed number, no eps)
delta_v = {
    "name": "delta_v",
    "units": "1",
    "expr": "rho_vs0/rho_i",
    "description": ("vapor storage floor (regularization) of the water equation, rho_vs0/rho_i (S043 S7, S8); "
                    "constant, does not depend on eps. Chosen, not derived uniquely. Consistent, not validated.")
}
# insert after D_v (it depends only on params; position is free)
names = [f['name'] for f in m['functions']]
m['functions'].insert(names.index('D_v') + 1, delta_v)

m['equations']['rho_v'] = {
    "description": ("S043 result: water per unit volume [kg m^-3 s^-1] = d_t[psi(rho_i phi + (1-phi) rho_v) + "
                    "delta_v rho_v] - div F1; exchange psi(rho_i - rho_v) phi_t, vapor storage weight "
                    "psi(1-phi) + delta_v; F1 = psi(1-phi) D_v grad rho_v = minus the vapor mass flux "
                    "[kg m^-2 s^-1], zero where psi = 0 (sealed grain). delta_v term: chosen, not derived "
                    "uniquely; consistent, not validated. Criterion 2: exactly conserved is W + delta_v*rho_v."),
    "F0": "psi*(rho_i - rho_v)*phi_t + (psi*(1 - phi) + delta_v)*rho_v_t",
    "F1": "psi*(1 - phi)*D_v*grad_rho_v_i"
}

json.dump(m, open('model.json', 'w'), indent=1)
print('written model.json')
