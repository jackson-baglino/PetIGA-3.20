"""Build model.json = S180 model + exactly the S200 edits (S200.Q3 list)."""
import json, copy

src = json.load(open('inputs/S180_model.json'))
m = copy.deepcopy(src)
m['name'] = 'ice_regolith_pf'

SG = 'Min(Max(pore_mask, 0), 1)'

# ---------------------------------------------------------------- description
m['description'] = (
 "Phase-field model of water ice in the pores of a granular regolith: the S180 model plus exactly the S200 edits "
 "listed in S200.Q3, and nothing else. Away from grains (pore_mask = 1, so S_g = 1, w_b = 1, grad pore_mask = 0, "
 "Kphi = 0, J_c = 0) every F0 and F1 is the S180 (and so S107) one term by term, with the stored ice S_g phi written "
 "as the new field q_c, which the algebraic equation q_c = S_g phi = phi fixes there (S200 S15); the S179 s_bar "
 "exception of S180 (tau_phi within 6.2e-4 relative of S107, only for 0.495 < |x_s| < 0.505) is unchanged. "
 "EDITS (S200). (E1, S200 S2) new field q_c, the counted ice (ice volume per total volume), bounds [0, 1], "
 "with the algebraic index-1 equation F0 = q_c - S_g phi and no flux (dR/dq_c = 1, no time derivative); in Galerkin "
 "form q_c is the L2 projection of S_g phi. (E2, S200 S6) the phi relaxation weight w_wt = delta_w + (1 - delta_w) S_g "
 "is replaced by w_b = delta_w + (1 - delta_w) Max(0, 1 - (1 - S_g)/delta_w): 1 at S_g = 1, delta_w wherever "
 "S_g <= 1 - delta_w, so phi in the grain-surface band and in the grains is quasi-static and set by the model's own "
 "phi equation (pore-side value carried along the wall normal by Kphi, S174), not by data; w_b <= w_wt pointwise, the "
 "steady phi equation and so the contact angle are unchanged (S200 S11). (E3, S200 S4, S5) stored water "
 "m_t = rho_i q_c + rho_v A_v and stored energy e_t = C_v (T_K - T_0) + L_sub rho_v A_v, with A_v = S_g - "
 "(1 - delta_a)(q_c - S_g B_c), C_v = c_i rho_i q_c + C_g (S_g - q_c) + c_r rho_r (1 - S_g), k_v = k_i q_c + "
 "k_a (S_g - q_c) + k_r (1 - S_g); B_c(phi) is the S177 C1 bend (B_c = g_c - (1 - phi), 0 for phi <= 1 + delta_a/4). "
 "dm_dt and de_dt are the exact chain-rule time derivatives of m_t and e_t (S200 S5): they contain only q_c_t, phi_t "
 "(through dB_c, 0 on the physical branch), rho_v_t and T_K_t, and no gradient of a time derivative. (E4, S200 S4, S13) "
 "the grain vapor storage eps_c (1 - S_g) is removed from A_v, so A_v = 0 in grains (the rho_v rows there are "
 "elliptic, with conductance eps_c (1 - S_g) D_v > 0, index 1); the grain conductance flux J_c = -eps_c (1 - S_g) D_v "
 "grad(rho_v T_K)/T_K is kept. (E5, S200 S3) from_contract sets q_c = Min(Max(ice_fraction, 0), 1); phi keeps the "
 "local S180 map, which now serves only as the initial value from which the band and grain phi relax; to_contract "
 "gives ice_fraction = q_c and gas_fraction = S_g - q_c. (E6) the one-time initialization of S180 (S174 S13) is "
 "deleted: no computation outside the equations remains. CONTRACT CONVENTION (S200 A2 and S200.Q2 answer; not a "
 "computation, a convention of the harness): the gridded ice_fraction, like pore_mask, is used as nodal control values "
 "of the field B-spline basis (p = 2); with 0 <= ice_fraction_j <= pore_mask_j this gives 0 <= q_c <= S_g at t = 0 "
 "and q_c = S_g exactly under full ice (ice_fraction_j = pore_mask_j), so the conversion produces no gas at an "
 "ice-grain contact (S200 S3). If the harness instead interpolated or projected nodal values, a thin gas layer of "
 "the size of the band interpolation error would be counted at t = 0. FIRST-STEP BAND EXCHANGE TRANSIENT (S200 S9, "
 "S14; S200.Q5 answer, recorded here): starting from raw contract data (grain controls of phi at 0, q_c from the "
 "data), the first backward-Euler step draws water D_1 = int (q_c^1 - q_c^0) dn per unit wall area of at most "
 "1.9e-4 h at Delta t = 0.01 tau_phi (from 4.6e-5 h at 20 degrees to 1.9e-4 h at 160 degrees) and 1.8e-5 h at "
 "Delta t = tau_phi (h = mesh spacing), against 7h/30 = 0.233 h for the S180 initialization; the local deficit "
 "S_g (1 - phi) is at most 1.7e-4 and decays as the deep grain extends (5.4e-5 after 5 steps, 9.4e-6 after 40). "
 "For oblique walls the estimate is about 2.2e-4 h (band integral at most 0.267 h, S200 S14). At -80 C, "
 "1.9e-4 h is about 2.6e-8 kg per m^2 of wall, more than the vapor in a 90 um pore column; the water drawn returns "
 "to the band as the grain extends. It comes from 1D Galerkin computations across a flat wall (S200 A3). "
 "CONSERVATION: water flux S_g J + J_c and energy flux -k_v grad T_K + L_sub (S_g J + J_c) in conservation form with "
 "F0 the exact time derivative, so int m_t dV and int e_t dV are conserved exactly in a closed sample (S200 S5). "
 "NO GAS AT A CONTACT (S200 S7, S8, S10): phi = 1 in band and grain under pore ice (phi = 0 under gas) is an exact "
 "solution for every theta (f_dw, g_tl and F_wet carry phi (1 - phi); phi itself is kept in them), then q_c = S_g "
 "and gas_fraction = 0 exactly; it is stable with lowest decay rate at least 2.015/tau_phi from 20 to 160 degrees; "
 "behind a moving contact line, band gas falls to at most 2.5e-15 h (advancing) and ice left to at most 2e-10 h "
 "after 10 steps (receding) in 1D tests. KNOWN LIMITS. (L1, S200 S13) water and energy counted through the outputs "
 "differ from the stored totals by exactly delta_a rho_v q_c (times L_sub for the latent part), at most 5.3e-11 of "
 "the ice and 0 in grains; the S180 eps_c offset is gone. (L2, S177 S10 to S13, S200 S15) grain vapor leak through "
 "J_c, a departure from brief 3.4: r_b = eps_c/(l + eps_c (1 - l)), 1.8e-3 for a 5 um grain in series in 90 um, "
 "1.8e-4 for 50 um; its latent heat is conserved exactly. (L3, S164 L3, S200 S11) contact-angle error set by the "
 "mesh-fixed wall band (about 3 degrees at 20 and 160 degrees); epsilon_d adds at most 0.042 degrees. (L4, S164 L3) "
 "pore_mask is evaluated with the field B-spline basis (p = 2) from control values in {0,1}, at the same points in "
 "to_contract and from_contract. (L5, S200 neglected) backward Euler conserves int m_t up to (1 - delta_a) "
 "Delta q_c Delta rho_v per step, O(Delta t). (L6, S200 S12) the continuous equations keep 0 <= phi <= 1 and "
 "0 <= q_c <= S_g exactly; in the 1D discrete runs the controls of phi and q_c left these ranges by at most 2.0e-5 "
 "and 2.3e-5, so to_contract ice_fraction and gas_fraction can leave [0, S_g] by that much. (L7, S200 S10) the band "
 "lags a moving contact line by its relaxation time, delta_w times that of S180. Resolution: W = h_m with one element "
 "per W (600 x 320 elements on 90 x 48 um); W is the only resolution length. eps_c, epsilon_d and delta_s are "
 "dimensionless coefficients declared as plain value params; they set no mesh spacing."
)

# ---------------------------------------------------------------- fields
fields = m['fields']
phi = fields[0]
assert phi['name'] == 'phi'
phi['description'] = (
 "ice phase field: 1 in ice, 0 in gas. In the grain-surface band and in grains it is quasi-static (weight w_b = delta_w, "
 "S200 S6) and set by the model's own phi equation, which carries the pore-side value along the wall normal (Kphi, "
 "S174); it is not counted there: the counted ice is q_c = S_g phi. from_contract keeps the local S180 map (0 at grain "
 "nodes), which serves only as the initial value from which band and grain phi relax; no initialization step "
 "(S200 S3, S9). Every contract map is finite at pore_mask = 0, so no grain_value is needed.")
qc = {
 "name": "q_c",
 "units": "1",
 "description": ("counted ice: ice volume per total volume, fixed by the algebraic index-1 equation q_c = S_g phi "
                 "(S200 S2); it carries the stored ice, water and heat and is the output ice fraction. from_contract "
                 "takes it from the gridded ice fraction (nodal control values, as pore_mask), clipped to [0, 1] (S200 S3)."),
 "test_range": ["1/5", "4/5"],
 "bounds": [0, 1],
}
fields.insert(1, qc)
fields[2]['description'] = ("vapor density per unit gas volume (S078); in grains, where it stores nothing (A_v = 0, "
                            "S200 S4), it is fixed by the elliptic grain conductance eps_c (1 - S_g) D_v (S200 S13)")

# ---------------------------------------------------------------- params: descriptions only
for p in m['params']:
    if p['name'] == 'delta_w':
        p['description'] = ("floor of the phi relaxation weight w_b (S087; S200 S6) and of the S_g denominator in the "
                            "phi from_contract map (S177 Q4)")
    if p['name'] == 'eps_c':
        p['description'] = p['description'].replace(
            "numerical device: weight of the grain gas for both vapor storage and vapor conductance relative to free gas (S177 S4)",
            "numerical device: weight of the grain gas conductance relative to free gas (S177 S4); since S200 S4 it no longer weights a grain vapor storage")
        assert 'no longer' in p['description']
    if p['name'] == 'delta_a':
        p['description'] = ("gas-factor floor and projector regularization (S087); sets the B_c bend (S177 S3, S200 S4) "
                            "and the N_g, N_pr floors delta_a^2/W^2 (S179 S6)")

# ---------------------------------------------------------------- functions
F = m['functions']
names = [f['name'] for f in F]

def idx(n):
    return [f['name'] for f in F].index(n)

# E2: w_wt -> w_b
F[idx('w_wt')] = {
 "name": "w_b", "units": "1",
 "expr": "delta_w + (1 - delta_w)*Max(0, 1 - (1 - S_g)/delta_w)",
 "description": ("phi relaxation weight (S200 S6), replaces the S180 w_wt: 1 at S_g = 1, delta_w wherever "
                 "S_g <= 1 - delta_w; used only in the phi equation"),
}
# E3: B_c and dB_c replace dg_c (dg_c was used only in dm_dt, de_dt)
F[idx('dg_c')] = {
 "name": "B_c", "units": "1",
 "expr": "Min(Max(v_c, 0), delta_a/2)**2/delta_a + Max(v_c - delta_a/2, 0)",
 "description": "C1 bend B_c = g_c - (1 - phi) of S177 S3 (S200 symbol B_c); 0 for phi <= 1 + delta_a/4",
}
F.insert(idx('B_c') + 1, {
 "name": "dB_c", "units": "1",
 "expr": "Min(Max(v_c, 0), delta_a/2)/(delta_a/2)",
 "description": "dB_c/dphi (S200 symbol dB_c); 0 for phi <= 1 + delta_a/4, 1 for phi >= 1 + 3 delta_a/4",
})
# E3, E4: A_v
F[idx('A_v')] = {
 "name": "A_v", "units": "1",
 "expr": "S_g - (1 - delta_a)*(q_c - S_g*B_c)",
 "description": ("vapor storage weight A_v = S_g - (1 - delta_a)(q_c - S_g B_c) (S200 S4); equals S_g a_s when "
                 "q_c = S_g phi; 0 in grains (grain vapor storage removed, S200 S4, S13)"),
}
F[idx('k_v')] = {
 "name": "k_v", "units": "W/(m*K)",
 "expr": "k_i*q_c + k_a*(S_g - q_c) + k_r*(1 - S_g)",
 "description": "thermal conductivity from the volume fractions q_c, S_g - q_c, 1 - S_g (S200 S4)",
}
F[idx('C_v')] = {
 "name": "C_v", "units": "J/(m**3*K)",
 "expr": "c_i*rho_i*q_c + C_g*(S_g - q_c) + c_r*rho_r*(1 - S_g)",
 "description": "volumetric heat capacity from the volume fractions q_c, S_g - q_c, 1 - S_g (S200 S4)",
}
F[idx('dm_dt')] = {
 "name": "dm_dt", "units": "kg/(m**3*s)",
 "expr": "rho_i*q_c_t + A_v*rho_v_t - (1 - delta_a)*rho_v*(q_c_t - S_g*dB_c*phi_t)",
 "description": "exact time derivative of the stored water m_t = rho_i q_c + rho_v A_v (S200 S5)",
}
F[idx('de_dt')] = {
 "name": "de_dt", "units": "W/m**3",
 "expr": ("C_v*T_K_t + (T_K - T_0)*(c_i*rho_i - C_g)*q_c_t + L_sub*(A_v*rho_v_t - (1 - delta_a)*rho_v*"
          "(q_c_t - S_g*dB_c*phi_t))"),
 "description": "exact time derivative of the stored energy e_t = C_v (T_K - T_0) + L_sub rho_v A_v (S200 S5)",
}
# A_v must come after B_c: check order
order = [f['name'] for f in F]
assert order.index('B_c') < order.index('A_v'), order
assert order.index('v_c') < order.index('B_c')

# ---------------------------------------------------------------- equations
E = m['equations']
newE = {}
newE['phi'] = copy.deepcopy(E['phi'])
assert 'w_wt*' in newE['phi']['F0']
newE['phi']['F0'] = newE['phi']['F0'].replace('w_wt*', 'w_b*')
newE['phi']['description'] = ("phase-field equation of S174 S6 with the S200 S6 weight w_b: F1 = S_g W^2 grad phi + Kphi "
                              "(pore part plus grain-side part K_g grad phi, S179 S7); with pore_mask = 1 it is the S180 "
                              "and S107 equation")
newE['q_c'] = {"F0": "q_c - S_g*phi",
               "description": "counted ice, algebraic index-1 constraint q_c = S_g phi with no flux (S200 S2)"}
newE['rho_v'] = copy.deepcopy(E['rho_v'])
newE['rho_v']['description'] = ("water mass per unit volume: d_t m_t + div(S_g J + J_c) = 0 with m_t = rho_i q_c + "
                                "rho_v A_v; F1 is minus the physical water flux S_g J + J_c (S200 S5)")
newE['T_K'] = copy.deepcopy(E['T_K'])
newE['T_K']['description'] = ("energy per unit volume: d_t e_t + div(-k_v grad T_K + L_sub (S_g J + J_c)) = 0 with "
                              "e_t = C_v (T_K - T_0) + L_sub rho_v A_v; F1 is minus the physical energy flux (S200 S5)")
m['equations'] = newE

# ---------------------------------------------------------------- contract
m['to_contract'] = {
 "ice_fraction": "q_c",
 "gas_fraction": SG + " - q_c",
 "T": "T_K - T_off",
 "rho_v": "rho_v",
}
m['from_contract'] = {
 "phi": src['from_contract']['phi'],
 "q_c": "Min(Max(ice_fraction, 0), 1)",
 "rho_v": "rho_v",
 "T_K": "T + T_off",
}

# no stale names
exprs = [f['expr'] for f in F] + [e['F0'] for e in newE.values()] + \
    [c for e in newE.values() for c in e.get('F1', [])] + list(m['to_contract'].values())
for bad in ['w_wt', 'dg_c']:
    assert not any(bad in s for s in exprs), bad

json.dump(m, open('model.json', 'w'), indent=1)
print('wrote model.json; fields', [f['name'] for f in m['fields']], '; functions', len(F))
