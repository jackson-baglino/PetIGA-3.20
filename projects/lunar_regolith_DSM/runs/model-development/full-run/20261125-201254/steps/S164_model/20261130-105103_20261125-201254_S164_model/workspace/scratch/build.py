import json, copy
m = json.load(open('inputs/S154_model.json'))
old_desc = m['description']
s_old = "eps_g is a dimensionless coefficient declared with its bounds and sets no mesh spacing."
assert s_old in old_desc
m['description'] = old_desc.replace(
    s_old,
    "eps_g is a dimensionless coefficient declared as a plain value param (value 1.7e-3, source S152), not as a resolution param; it sets no mesh spacing, and the mesh comes from W alone.")
new_eps_g = {
    "name": "eps_g",
    "units": "1",
    "description": "grain vapor conductance relative to D_v (change C2, S152 S11). A dimensionless numerical coefficient, not a length, declared as a plain value: it sets no mesh spacing; W is the only resolution length and the mesh spacing comes from W alone (h = W). Derived bounds: eps_lo = 1.02e-3 below, the supremum of the S152 S17 lower-bound expression over the brief's ranges of temperature and alpha_c and over h = W -> 0 (so it holds for every mesh with h = W), up to eps_q l_g/L_s = 2.78e-3 above (series leak through a 5 um grain in a 90 um sample at most eps_q of the pore flux, S152 S18). Reason for the value 1.7e-3 (S152 S19): the geometric mean sqrt(eps_lo * eps_q l_g/L_s) = 1.68e-3 rounded to two digits, which leaves a factor of about 1.6 of margin from each bound. Known departure from brief section 3.4: vapor leaks through grains at 3.1% of the pore flux scale for a 5 um grain in series in a 90 um sample, 0.31% for 50 um grains.",
    "value": 0.0017,
    "source": "S152"
}
idx = [i for i, p in enumerate(m['params']) if p['name'] == 'eps_g']
assert len(idx) == 1
m['params'][idx[0]] = new_eps_g
json.dump(m, open('model.json', 'w'), indent=1)
print('written')
