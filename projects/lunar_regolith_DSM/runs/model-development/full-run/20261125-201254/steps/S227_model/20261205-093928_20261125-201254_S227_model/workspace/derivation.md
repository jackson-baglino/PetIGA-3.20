# 20261125-201254_S227_model

Run `20261205-093928_20261125-201254_S227_model` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Write model.json from the S202 model plus exactly the changes derived in S221, S223 and S224, so that the locked tests can be rerun on the current design. (1) S221: the vapor conductance and grain flux inside the grains, with its leak bound held at the coarsest declared mesh; use the corrected conductance floor from S226 (accepted answer S226.Q4: the floor bend applies above the stated phi threshold). This targets RP_D_5um (vapor leak through the smallest grain). (2) S223: the wall-treatment change that removes the thin gas film found at 148-160 deg and makes the no-gas contact the only stable state from 20 to 160 deg, within the 0.8M-unknown cap. (3) S224: its change for the lifted contact line (RP_CA_90_undercut). (4) Declare as derived model outputs the diagnostics named in S224, S225 and S226: R_lim, tau_phi, the time derivative of the stored-water integral of g_w, lambda_t, Theta_w, T_K and the wall phi profile. S225 and S226 make no change to the equations beyond these outputs. Keep everything else in S202 unchanged, including the conversion of gridded ice and grain data that carries the ice field into the grain along the wall normal (requirement 4.5). Keep the output-contract ice and gas fractions consistent with the stored water next to the grain surface (RP_W fails; section 15 item 1). Each parameter keeps its source, derived bound, rule for its value and mesh rule. In answer.json, list each edit against S202 with the step it comes from.  Your inputs are in inputs/: goal.md (the goal brief; section 7 defines the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads), model_example.json (a small valid example of the format only: heat conduction in one uniform material, with made-up properties), the chosen approach (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the grain geometry as the aux field pore_mask, the parameters, helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field.  Parameters: a number from parameters.json is a param whose value equals it; a number fixed by a derivation step is a param with its value and "source": "<derive step id>" (that step must be given as input and contain the number); a number from the literature is a param with its value and "source": "<read step id>:<claim id>" of a quote-checked claim whose quote contains that number (a power-of-ten unit conversion is allowed); the run temperature is read with "from": "temp0" (in degrees C); alpha_c and the contact angle theta (in radians) are params with "condition"; a numerical length is a param with "resolution": its derived bounds and its value rule as expressions in the params, its mesh rule (elements across one such length) and the derivation steps they come from. Only integers and simple fractions may appear bare; pi is available by name. Conditions and resolution lengths have no value in the file: the solver sets them for each simulation.  pore_mask is the gridded grain geometry (1 in the pore space, 0 in a grain), sampled at the mesh nodes; how the model uses it is yours. ice_fraction and gas_fraction are the local volume fractions of ice and gas, each between 0 and 1 with ice_fraction + gas_fraction <= 1 (the rest is grain); for a model with sharp interfaces they are 0 or 1. Inside a grain a field may have no meaning and a map may be 0/0 there: give such a field a 'grain_value' (its value where pore_mask = 0), which from_contract uses there and nowhere else; every contract map must give finite values where pore_mask = 0. Temperatures in the solver are in degrees C. Write each conserved quantity's equation per unit volume so that its F1 is the physical flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $\phi$ | ice phase field (field), 1 in ice, 0 in gas | 1 | 0.5 | introduced |
| $q_c$ | counted ice per total volume (field) | 1 | 0.5 | introduced |
| $\rho_v$ | vapor density per unit gas volume (field) | $\mathrm{kg\,m^{-3}}$ | 1e-06 | introduced |
| $T_K$ | temperature in kelvin (field) | $\mathrm{K}$ | 200 | introduced |
| $P_m$ | gridded grain geometry (aux), 1 in pore, 0 in grain | 1 | 1 | introduced |
| $S_g$ | clamped pore indicator Min(Max(pore_mask,0),1) | 1 | 1 | introduced |
| $\epsilon_c$ | grain vapor conductance weight in J_c (param) | 1 | 1e-05 | introduced |
| $\delta_a$ | gas-factor floor and regularization (param, S087) | 1 | 1e-05 | introduced |
| $\delta_w$ | floor of w_b and threshold of chi_b (param, S087) | 1 | 1e-06 | introduced |
| $\epsilon_d$ | isotropic grain-side stiffness ratio (param, S174) | 1 | 0.00025 | introduced |
| $W$ | ice-gas interface width, the resolution length | $\mathrm{m}$ | 1.5e-07 | introduced |
| $h$ | mesh spacing of a given mesh (h_m or the coarsest declared, W upper bound) | $\mathrm{m}$ | 1.5e-07 | introduced |
| $h_m$ | design mesh spacing (param, S087) | $\mathrm{m}$ | 1.5e-07 | introduced |
| $r_{max}$ | allowed grain leak ratio (S221) | 1 | 0.001 | introduced |
| $r_b$ | grain leak ratio: column flux with the grain over the free-gas flux (S221) | 1 | 0.0002 | introduced |
| $l_g$ | grain thickness on the S_g = 1/2 level set (S221) | $\mathrm{m}$ | 5e-06 | introduced |
| $L_c$ | leak test column length (S221) | $\mathrm{m}$ | 0.0001 | introduced |
| $I_g$ | grain-side band resistance integral (S221 S6) | 1 | 700 | introduced |
| $I_p$ | pore-side band resistance integral (S221 S6) | 1 | 1.25 | introduced |
| $a_s$ | gas share in the pore flux, delta_a + (1 - delta_a) g_c (S202 function) | 1 | 1 | introduced |
| $\chi_b$ | core indicator complement Min(1, S_g/delta_w) (S223) | 1 | 1 | introduced |
| $\mathbf K_\phi$ | grain-side phi extension flux (functions Kphi_x, Kphi_y, Kphi_z) | $\mathrm{m}$ | 1e-07 | introduced |
| $P_n$ | normal projection coefficient (grad P_m . grad phi)/N_g (S202 function) | 1 | 1 | introduced |
| $w_b$ | phi relaxation weight (S202 function) | 1 | 1 | introduced |
| $\tau_\phi$ | phase-field relaxation time (S202 function), also a derived output | $\mathrm{s}$ | 100 | introduced |
| $G_{lim}$ | growth limiter (S202 function) | $\mathrm{s^{-1}}$ | 0 | introduced |
| $R_{lim}$ | derived output: limiter share of the phi residual | 1 | 0 | introduced |
| $g_w$ | derived output: gas-covered wall density (1 - phi)\|grad P_m\| | $\mathrm{m^{-1}}$ | 3e+06 | introduced |
| $\dot g_w$ | derived output: time derivative of g_w, -phi_t \|grad P_m\|; its volume integral is d/dt of the gas-covered wall area | $\mathrm{m^{-1}\,s^{-1}}$ | 0.001 | introduced |
| $\phi_w$ | derived output: wall phi profile, phi \|grad P_m\| | $\mathrm{m^{-1}}$ | 3e+06 | introduced |
| $\lambda_t$ | derived output: tangential eigenvalue of the water conductance over D_v | 1 | 1 | introduced |
| $\Theta_w$ | derived output: water transport potential rho_v T_K | $\mathrm{K\,kg\,m^{-3}}$ | 0.0002 | introduced |
| $T_{K,out}$ | derived output: the temperature field T_K | $\mathrm{K}$ | 200 | introduced |
| $m_t$ | stored water per unit volume rho_i q_c + rho_v A_v (S202) | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $m_{out}$ | water counted through the outputs rho_i f_ice + rho_v f_gas | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $A_v$ | vapor storage weight (S202 function) | 1 | 0.5 | introduced |
| $f_{ice}$ | contract ice_fraction | 1 | 0.5 | introduced |
| $f_{gas}$ | contract gas_fraction | 1 | 0.5 | introduced |
| $\rho_i$ | density of ice (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $\mathbf J_w$ | physical water flux S_g J + J_c (S202) | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-09 | introduced |
| $\mathbf J_e$ | physical energy flux -k_v grad T_K + L_sub J_w (S202) | $\mathrm{W\,m^{-2}}$ | 0.001 | introduced |
| $e_t$ | stored energy per unit volume (S202) | $\mathrm{J\,m^{-3}}$ | 1e+03 | introduced |
| $R_\phi$ | residual F0 - div F1 of the phi equation | 1 | 0 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; the temperature range and conditions of the brief (given).
- **A2.** A2: As in S202 L4, $P_m$ and the gridded ice fraction are control values of the $p=2$ field basis, so $\|\nabla P_m\|$ integrates to 1 across a flat wall band (S223 A4); this gives $\phi_w$ its meaning as a wall profile.
- **A3.** A3: The coarsest declared mesh is $h$ = the W upper bound with one element per W, $1.8595\times10^{-7}$ m (S223 S19); a 5 $\mu$m grain there is 26 controls.
- **A4.** A4: The diagnostics are written as helper functions that no residual uses, because the schema has no output section; the solver can evaluate them from the fields.

## Derivation

### S1. Baseline: the S202 file and what may change

I start from the S202 model file and change only what S221, S223 and S224 derive, plus the outputs named in S224 to S226. A field-by-field comparison of the new file with S202 lists every change. Fields, aux, both contract maps and the text of all four equations stay the same.

$$
\text{model.json}-\text{S202}=\{\epsilon_c;\ \chi_b;\ K_{\phi,x},K_{\phi,y},K_{\phi,z};\ R_{lim},g_w,\dot g_w,\phi_w,\lambda_t,\Theta_w,T_{K,out}\}
$$

*Uses:* given. *Operation:* field-by-field comparison of model.json with S202_model.json. *Checked by:* `check_diff` in `scratch/check.py`: param eps_c: value 0.0001 -> 1e-05, source S177 -> S221; functions added: chi_b, R_lim, g_w, g_w_t, phi_w, lam_t, Theta_w, T_K_out; expr changed: Kphi_x, Kphi_y, Kphi_z; S202 function order kept: True; fields, aux, to_contract, from_contract unchanged; equations phi, q_c, rho_v, T_K: F0/F1 text unchanged

### S2. Edit E1: grain conductance eps_c = delta_a

S221 S10 sets the grain vapor conductance weight to $\epsilon_c=\delta_a=10^{-5}$ and keeps the form of $\mathbf J_c$. Only the value of the parameter changes, and its source becomes S221, which contains the number.

$$
\epsilon_c=\delta_a=10^{-5},\qquad \mathbf J_c=-\epsilon_c(1-S_g)D_v\frac{\nabla(\rho_vT_K)}{T_K}
$$

*Uses:* given. *Operation:* substitution of the S221 S10 value into the eps_c param. *Checked by:* `check_eps_c` in `scratch/check.py`: eps_c = 1e-05 = delta_a: True ; (check_names: eps_c source S221 contains 1e-05: True)

### S3. Leak bound held at the coarsest declared mesh

The S221 sufficient bound is $\epsilon_c\le r_{max}(l_g-2h)/L_c$. The coarsest mesh the W rule allows is $h=1.8595\times10^{-7}$ m (W at its upper bound, one element per W). There a 5 $\mu$m grain is 26 controls, the bound is $4.46\times10^{-5}$ and $r_b=2.24\times10^{-4}<r_{max}$, as in S223 S19. I write this into the eps_c description.

$$
\epsilon_c-\frac{r_{max}(l_g-2h)}{L_c}=-3.46\times10^{-5}<0,\quad r_b=\frac{L_c}{L_c-l_g-2h+\frac{l_g-2h}{\epsilon_c}+2h(I_g+I_p)}=2.24\times10^{-4}
$$

*Uses:* S2, given. *Operation:* substitution of $h$ into the S221 S5 resistance and S9 bound. *Checked by:* `check_eps_c` in `scratch/check.py`: coarsest declared h = W upper bound = 1.8595e-07 ; h=1.5000e-07 n=33 bound=4.650e-05 eps_c-bound=-3.65e-05 r_b=2.149e-04 ; h=1.8595e-07 n=26 bound=4.463e-05 eps_c-bound=-3.46e-05 r_b=2.239e-04 ; (n=27: bound 4.649e-05, r_b 2.150e-04)

### S4. Corrected conductance floor (S226.Q4)

Above $\phi=1+3\delta_a/4$ the $B_c$ bend gives $a_s=\delta_a(1+\delta_a)/2$, not $\delta_a$ (S226 S3). So the smallest eigenvalue of the water conductance over $D_v$ is at least $\min(\delta_a(1+\delta_a)/2,\epsilon_c)=5\times10^{-6}>0$ (S226 S4). This corrects the eps_c description only; no expression changes.

$$
\lambda_{min}\ge S_g\min(a_s,1)+\epsilon_c(1-S_g)\ge\min\big(\tfrac12\delta_a(1+\delta_a),\epsilon_c\big)=5.0\times10^{-6}
$$

*Uses:* S2, given. *Operation:* minimum of $a_s(\phi)$; lower bound of a function linear in $S_g$. *Checked by:* `check_floor` in `scratch/check.py`: min a_s = 5.000050e-06 ; delta_a(1+delta_a)/2 = 5.000050e-06 ; min lam_t over random (S_g, phi): 5.000e-06 ; min lower bound of lam_n: 5.000e-06 ; floor = 5.000e-06

### S5. Edit E2a: the core indicator chi_b

S223 S10 introduces $\chi_b$: 1 in the band and pore, 0 in the grain core, and linear in the sliver $0<S_g<\delta_w$. I add it as a function right after $w_b$, written with Min. It equals the sqrt form of the S223 result on $[0,1]$.

$$
\chi_b=\min(1,S_g/\delta_w)=\tfrac12\Big(1+\frac{S_g}{\delta_w}-\sqrt{(1-S_g/\delta_w)^2}\Big)
$$

*Uses:* given. *Operation:* definition (S223 S10). *Checked by:* `check_kphi` in `scratch/check.py`: max |Min form - sqrt form of chi_b| on S_g in [0,1]: 5.6e-17

### S6. Edit E2b: K_phi weighted by 1 - chi_b

S223 S10 replaces the prefactor $1-S_g$ of the grain-side extension flux by $1-\chi_b$. Then $\mathbf K_\phi=0$ in the band and pore, so the band is a pure smoothed-boundary operator and no gas film is held from 20 to 160 degrees. In the core it is the S202 extension. This is the only change to any residual expression.

$$
\mathbf K_\phi=W^2(1-\chi_b)\big[(1-\epsilon_d)\nabla P_m\,P_n+\epsilon_d\nabla\phi\big]
$$

*Uses:* S5, given. *Operation:* replacement of the prefactor in Kphi_x, Kphi_y, Kphi_z. *Checked by:* `check_kphi` in `scratch/check.py`: Kphi_x(file) - Kphi_x(S223 S10) = 0 ; prefactor 1-chi_b at S_g=1: 0 (S202: 0) ; at S_g=0: 1 (S202: 1)

### S7. The residuals change only where derived

I evaluate every $F_0$ and $F_1$ of the new file and of S202 at random states in the pore, the grain core and the band. Against S202 with $\epsilon_c=10^{-5}$ substituted, the only entries that differ are the $\phi$ fluxes in the band, which is the S223 change (S223 S21). Against S202 as it stands, the water and energy fluxes also differ in the grain, through $\epsilon_c$ alone.

$$
(1-\chi_b)-(1-S_g)=S_g-\chi_b\ne0\ \text{only for}\ 0<S_g<1
$$

*Uses:* S2, S6. *Operation:* numerical comparison of residuals at random states. *Checked by:* `check_identity` in `scratch/check.py`: vs S202 with eps_c = 1e-5: pore none; core none; band phi.F1 x, y, z only ; vs S202: pore none; core rho_v.F1 (0.9 rel, the eps_c change) and T_K.F1 (4.8e-8, via L_sub J_c); band phi.F1 plus rho_v.F1 1.5e-4 and T_K.F1 4e-8 (eps_c)

### S8. Edit E3: no equation change for the lifted contact line

S224 derives the free-surface balance $R_{GT}=0$ and declares diagnostics, but no change to an equation; its own question says no change could be derived. S225 S11 then shows the relaxation term is not at fault and sets $\Delta F_0=0$. So the file has no edit for RP_CA_90_undercut beyond the S223 wall change and the outputs.

$$
\Delta F_0=0:\quad w_b\tau_\phi(\partial_t\phi+G_{lim})\ \text{unchanged}
$$

*Uses:* given. *Operation:* substitution $\Delta F_0=0$ (S225 S11). *Checked by:* `check_diff` in `scratch/check.py`: equation phi: F0/F1 text unchanged (F0 contains w_b*tau_phi*(phi_t + G_lim) as in S202)

### S9. Edit E4: derived model outputs

The schema has no output section, so I declare each diagnostic as a function that no residual uses: $R_{lim}$ (S224, S225), $\tau_\phi$ (already a function, now marked as an output), $g_w$ (S223 S22), its time derivative $\dot g_w$, whose volume integral is $d/dt\int g_w\,dV$, $\lambda_t$ and $\Theta_w$ (S226 S10), $T_K$, and the wall profile $\phi_w=\phi|\nabla P_m|$ (S226.Q1).

$$
R_{lim}=w_b\tau_\phi G_{lim},\ g_w=(1-\phi)|\nabla P_m|,\ \dot g_w=-\partial_t\phi|\nabla P_m|,\ \phi_w=\phi|\nabla P_m|,\ \lambda_t=S_ga_s+\epsilon_c(1-S_g),\ \Theta_w=\rho_vT_K
$$

*Uses:* given. *Operation:* definition; time derivative with $P_m$ fixed. *Checked by:* `check_diag` in `scratch/check.py`: file - derivation: R_lim 0, g_w 0, phi_w 0, lam_t 0, Theta_w 0, T_K_out 0 ; g_w_t - d g_w/dt: 0 ; phi_w + g_w - |grad P_m|: 0 ; diagnostics used in a residual or other function: []

### S10. Contract kept, consistent with the stored water

Both contract maps are S202 unchanged, and S221 to S226 do not touch $q_c$, $A_v$ or $\phi$'s grain value. So in the constrained state $q_c=S_g\phi$ the outputs count the stored water up to the S107 floor $\delta_a\rho_vq_c$, and $f_{ice}+f_{gas}\le S_g$. The conversion that carries the ice field into the grain (requirement 4.5) is unchanged too.

$$
m_t-m_{out}=\rho_v(A_v-f_{gas})=\delta_a\rho_vq_c,\qquad f_{ice}+f_{gas}\le S_g
$$

*Uses:* S1, given. *Operation:* subtraction $m_t-m_{out}$ at random constrained states. *Checked by:* `check_contract` in `scratch/check.py`: constrained state q_c = S_g phi: max |m_t - m_out - delta_a rho_v q_c| / m_t = 2.2e-16 ; max (ice+gas - S_g): 1.1e-16 ; contract maps identical to S202: True

### S11. Exact conservation is unchanged

The water and energy equations keep $F_0$ = exact time derivative of $m_t$, $e_t$ and $F_1$ = minus the physical flux. $\mathbf K_\phi$ and $\chi_b$ enter neither, and $\epsilon_c$ enters only inside $\mathbf J_w$. So the divergence theorem still conserves $\int m_t$ and $\int e_t$ exactly in a closed sample (S221 S13, S223 S18).

$$
\frac{d}{dt}\int m_t\,dV=-\oint\mathbf J_w\cdot\mathbf n\,dA=0,\qquad \frac{d}{dt}\int e_t\,dV=-\oint\mathbf J_e\cdot\mathbf n\,dA=0
$$

*Uses:* S7, S8. *Operation:* divergence theorem over a closed domain. *Checked by:* `check_identity` in `scratch/check.py`: vs S202 with eps_c = 1e-5: rho_v and T_K F0 and F1 identical in pore, core and band (no entry differs)

### S12. Units of every term

I give each param, field, gradient and rate its pint units and evaluate every function and equation term. Each function matches its declared units, and every $F_1$ per metre matches its $F_0$.

$$
[\chi_b]=[R_{lim}]=[\lambda_t]=1,\ [K_{\phi,i}]=\mathrm m,\ [g_w]=[\phi_w]=\mathrm m^{-1},\ [\dot g_w]=\mathrm m^{-1}\mathrm s^{-1},\ [\Theta_w]=\mathrm{K\,kg\,m^{-3}}
$$

*Uses:* S5, S6, S9. *Operation:* dimensional evaluation of each term. *Checked by:* `check_units` in `scratch/check.py`: unit errors: [] ; chi_b dimensionless, Kphi_x meter, R_lim dimensionless, g_w 1/meter, g_w_t 1/meter/second, phi_w 1/meter, lam_t dimensionless, Theta_w kelvin*kilogram/meter**3, T_K_out kelvin ; F0: phi, q_c dimensionless; rho_v kg m^-3 s^-1; T_K W m^-3

### S13. Names, numbers and sources

Every name is declared before use, no bare decimal appears, each field has one equation and one from_contract map, and the new eps_c source S221 contains its number. The sources of the other params are kept from S202; those that cite S087 or S091 cannot be checked here, because those steps are not among my inputs.

$$
\text{undeclared}=\varnothing,\quad \text{bare decimals}=\varnothing,\quad 1\text{e-}05\in\text{S221}
$$

*Uses:* S1, S2, S9. *Operation:* parse of every expression; search of each cited input step. *Checked by:* `check_names` in `scratch/check.py`: undeclared: [] ; bare decimals in functions: [] ; one equation and one from_contract per field: True ; eps_c source S221 contains 1e-05: True ; 21 sourced params cite S087 or S091, not in inputs (inherited from S202); none with a missing number in an input step ; (check_schema: jsonschema not installed)

## Result

$$
\epsilon_c=\delta_a=10^{-5},\quad \mathbf K_\phi=W^2(1-\chi_b)\big[(1-\epsilon_d)\nabla P_m\,P_n+\epsilon_d\nabla\phi\big],\ \chi_b=\min(1,S_g/\delta_w);\quad R_{lim}=w_b\tau_\phi G_{lim},\ g_w=(1-\phi)|\nabla P_m|,\ \dot g_w=-\partial_t\phi\,|\nabla P_m|,\ \phi_w=\phi|\nabla P_m|,\ \lambda_t=S_ga_s+\epsilon_c(1-S_g),\ \Theta_w=\rho_vT_K
$$

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Sliver $0<S_g<\delta_w$ where $\mathbf K_\phi$ blends between core and band (term kept) | Width $\sqrt{2\delta_w}h_m=1.4\times10^{-3}h_m$. It moves the band-entry slope ratio by at most $7\times10^{-4}$, against the margin $1-\|\cos\theta\|\ge0.06$ (S223 S12). |
| Output-counted versus stored water (contract kept from S202) | $\delta_a\rho_vq_c$ in the constrained state, at most $5.3\times10^{-11}$ of the ice (S202 S9). The discrete gap next to the grain (brief 15.1) comes from the $q_c$ projection, not from the maps; no input step derives a change for it (see questions). |
| Grain leak through $\mathbf J_c$ (term kept) | $r_b=2.15\times10^{-4}$ at $h_m$ and $2.24\times10^{-4}$ at the coarsest mesh, below $r_{max}=10^{-3}$ at every temperature (S221 S8, S223 S19). |

## Questions

- {'to': 'foreman', 'text': 'The work order names an S224 change for the lifted contact line, but S224 derives none: its result is the free-surface balance $R_{GT}=0$ plus diagnostics, and its own question says no change could be derived. S225 S11 then sets $\\Delta F_0=0$. So the only edit in the file that bears on RP_CA_90_undercut is the S223 wall change (E2), plus the outputs. Please confirm that no other S224 change was meant.'}
- {'to': 'foreman', 'text': 'S226 S10 declares $\\lambda_n$ as a derived output as well as $\\lambda_t$. The work order lists only $\\lambda_t$, so I left $\\lambda_n$ out. Should it be added? It would be one more function: $S_g[a_s+(1-a_s)\|\\nabla\\phi\|^2/N_{pr}]+\\epsilon_c(1-S_g)$.'}
- {'to': 'foreman', 'text': 'Brief 15.1: the ice and gas fractions written by the conversion still differ slightly from the stored water next to the grain surface. The contract maps are S202 unchanged and agree with the stored water up to $\\delta_a\\rho_vq_c$ in the constrained state (S10). The remaining gap comes from the discrete $q_c$ projection (S202 Q3, S200 S12), and none of S221 to S226 derives a change for it. Is a derivation step for it planned? Without one, RP_W may still flag it.'}
- {'to': 'foreman', 'text': 'I kept 21 parameter sources that cite S087 and S091 from S202. Those steps are not among my inputs, so I could not recheck their numbers. Also, the work order mentions a *choice.json among the inputs, but none was there; I did not need it for this edit-only step.'}
- {'to': 'foreman', 'text': 'The diagnostics $g_w$, $\\dot g_w$ and $\\phi_w$ use the unregularized $\|\\nabla P_m\|$, as derived in S223 S22. No residual uses them, but if the code generator also differentiates unused functions, $\\sqrt{0}$ has an undefined derivative wherever $\\nabla P_m=0$. Please confirm the generator skips functions that no residual uses.'}

