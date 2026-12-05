# 20261125-201254_S230_model

Run `20261205-101239_20261125-201254_S230_model` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Retry of S229 with one change: make every check function finish quickly. S229 passed every grader check (sourcing, numbers, resolution lengths, the code generator's schema, names, units and form, the contract round trip, fractions, finite maps in the grains). It failed only because all 12 check functions (check_edits, check_sources, check_s223, check_identity, ...) timed out at the 240 s rerun limit. Rewrite each check to run in a few seconds. Use no large random sampling, no symbolic simplification of the full residuals, and no loops over meshes or files. Evaluate at a small fixed set of representative states, or compare strings and names directly. Keep each check's purpose. Keep the model content exactly as in S229: S202 plus exactly the S221, S223 and S224 changes, with the corrected conductance floor from S226 (S226.Q4) and the S223 wall change. S224 and S225 change no equation. Keep the S202 contract maps and the S202 conversion of gridded data along the wall normal. Keep the diagnostics as settled in S229.Q1-Q2: g_w uses N_g; omit the time derivative of g_w and phi_w and list them as omitted; use N_pr in lam_n and the S202 tau_phi. Keep the sourcing that passed in S229 (citing S087 is acceptable; descriptions have no bare decimal literals). List each edit against S202 with its source step.  Your inputs are in inputs/: goal.md (the goal brief; section 7 defines the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads), model_example.json (a small valid example of the format only: heat conduction in one uniform material, with made-up properties), the chosen approach (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the grain geometry as the aux field pore_mask, the parameters, helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field.  Parameters: a number from parameters.json is a param whose value equals it; a number fixed by a derivation step is a param with its value and "source": "<derive step id>" (that step must be given as input and contain the number); a number from the literature is a param with its value and "source": "<read step id>:<claim id>" of a quote-checked claim whose quote contains that number (a power-of-ten unit conversion is allowed); the run temperature is read with "from": "temp0" (in degrees C); alpha_c and the contact angle theta (in radians) are params with "condition"; a numerical length is a param with "resolution": its derived bounds and its value rule as expressions in the params, its mesh rule (elements across one such length) and the derivation steps they come from. Only integers and simple fractions may appear bare; pi is available by name. Conditions and resolution lengths have no value in the file: the solver sets them for each simulation.  pore_mask is the gridded grain geometry (1 in the pore space, 0 in a grain), sampled at the mesh nodes; how the model uses it is yours. ice_fraction and gas_fraction are the local volume fractions of ice and gas, each between 0 and 1 with ice_fraction + gas_fraction <= 1 (the rest is grain); for a model with sharp interfaces they are 0 or 1. Inside a grain a field may have no meaning and a map may be 0/0 there: give such a field a 'grain_value' (its value where pore_mask = 0), which from_contract uses there and nowhere else; every contract map must give finite values where pore_mask = 0. Temperatures in the solver are in degrees C. Write each conserved quantity's equation per unit volume so that its F1 is the physical flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $S_g$ | clamped pore indicator Min(Max(pore_mask,0),1) (S202 function) | 1 | 1 | introduced |
| $\chi_b$ | core indicator complement Min(1, S_g/delta_w) of S223 S10: 1 in the band and pore, 0 in the grain core | 1 | 1 | introduced |
| $\mathbf K_\phi$ | grain-side extension flux of the phi equation (components Kphi_x, Kphi_y, Kphi_z) | $\mathrm{m}$ | 1e-07 | introduced |
| $P_n$ | normal projection coefficient (grad pore_mask . grad phi)/N_g (S202 function) | 1 | 1 | introduced |
| $N_g$ | regularized squared norm \|grad pore_mask\|^2 + delta_a^2/W^2 (S202 function) | $\mathrm{m^{-2}}$ | 4.4e+13 | introduced |
| $N_{pr}$ | regularized \|grad phi\|^2 + delta_a^2/W^2 (S202 function) | $\mathrm{m^{-2}}$ | 1e+13 | introduced |
| $a_s$ | gas share of the pore flux, delta_a + (1 - delta_a) g_c (S202 function) | 1 | 1 | introduced |
| $\epsilon_c$ | grain vapor conductance weight, now delta_a (S221) | 1 | 1e-05 | introduced |
| $\delta_a$ | gas-factor floor and regularization (S087 param) | 1 | 1e-05 | introduced |
| $\delta_w$ | floor of w_b and threshold of chi_b (S087 param) | 1 | 1e-06 | introduced |
| $\epsilon_d$ | isotropic grain-side stiffness ratio (S174 param) | 1 | 0.00025 | introduced |
| $g_w$ | diagnostic: gas-covered wall density (1 - phi) sqrt(N_g) | $\mathrm{m^{-1}}$ | 3e+06 | introduced |
| $R_{lim}$ | diagnostic: limiter share of the phi residual, w_b tau_phi G_lim | 1 | 0 | introduced |
| $\lambda_t$ | diagnostic: tangential eigenvalue of the water conductance over D_v | 1 | 1 | introduced |
| $\lambda_n$ | diagnostic: eigenvalue of the water conductance over D_v along grad phi | 1 | 1 | introduced |
| $\Theta_w$ | diagnostic: water transport potential rho_v T_K | $\mathrm{K\,kg\,m^{-3}}$ | 0.2 | introduced |
| $w_b$ | phi relaxation weight (S202 function) | 1 | 1 | introduced |
| $\tau_\phi$ | phase-field relaxation time (S202 function), also a diagnostic | $\mathrm{s}$ | 100 | introduced |
| $G_{lim}$ | growth limiter (S202 function) | $\mathrm{s^{-1}}$ | 0 | introduced |
| $m_t$ | stored water per unit volume rho_i q_c + rho_v A_v | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $e_t$ | stored energy per unit volume C_v (T_K - T_0) + L_sub rho_v A_v | $\mathrm{J\,m^{-3}}$ | 1e+03 | introduced |
| $\mathbf J_w$ | physical water flux S_g J + J_c | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-09 | introduced |
| $r_b$ | grain leak ratio of S221 | 1 | 0.0002 | introduced |
| $r_{max}$ | allowed leak ratio (S221) | 1 | 0.001 | introduced |
| $l_g$ | grain thickness on the S_g = 1/2 level set (S221) | $\mathrm{m}$ | 5e-06 | introduced |
| $L_c$ | leak-test column length (S221) | $\mathrm{m}$ | 0.0001 | introduced |
| $h_m$ | mesh spacing (S087 param) | $\mathrm{m}$ | 1.5e-07 | introduced |
| $f_{ice}$ | contract ice_fraction | 1 | 0.5 | introduced |
| $f_{gas}$ | contract gas_fraction | 1 | 0.5 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; the temperature range and conditions of the brief (given).
- **A2.** A2: The S229 model file is not among my inputs. I rebuilt it from S202 with the edits named in the work order (S221 $\epsilon_c=\delta_a$; S223 prefactor $1-\chi_b$; S226.Q4 floor in descriptions; diagnostics per S229.Q1-Q2).
- **A3.** A3: Diagnostics are declared as helper functions that no equation uses, because the schema has no separate outputs section.
- **A4.** A4: $\chi_b$ is written as Min(1, $S_g/\delta_w$). This equals the S223 form $(1+S_g/\delta_w-\sqrt{(1-S_g/\delta_w)^2})/2$ for $S_g\ge0$, without its 0/0 derivative at $S_g=\delta_w$.

## Derivation

### S1. Start from S202; list every edit

The model content must be S202 plus exactly the S221 and S223 changes, the S226 floor correction and the settled diagnostics. A build script copies S202 and applies only those edits. The check compares the result with S202 item by item.

$$
\Delta(\text{model},\text{S202})=\{K_{\phi,x},K_{\phi,y},K_{\phi,z}\ \text{changed};\ \chi_b,g_w,R_{lim},\lambda_t,\lambda_n,\Theta_w\ \text{added};\ \epsilon_c\ \text{value}\}
$$

*Uses:* given. *Operation:* item-by-item comparison of model.json with S202_model.json. *Checked by:* `check_edits` in `scratch/check.py`: changed functions: ['Kphi_x', 'Kphi_y', 'Kphi_z'] ; added: ['chi_b', 'g_w', 'R_lim', 'lam_t', 'lam_n', 'Theta_w'] ; removed: [] ; equations changed: [] ; params changed: ['eps_c'] (eps_c 0.0001 -> 1e-05) ; fields same: True ; contract maps same: True ; only the expected edits: True

### S2. S221 edit: grain conductance equal to the gas floor

S221 S10 sets $\epsilon_c=\delta_a$, below its sufficient leak bound for the smallest grain. The param has value 1e-05 with source S221. The form of $\mathbf J_c$ does not change.

$$
\epsilon_c=\delta_a,\quad \epsilon_c-\frac{r_{max}(l_g-2h_m)}{L_c}<0,\quad r_b=2.15\times10^{-4}<r_{max}
$$

*Uses:* S1, given. *Operation:* substitution of the S221 value. *Checked by:* `check_s221` in `scratch/check.py`: eps_c = 1e-05, delta_a = 1e-05, equal: True ; r_b = 2.1491e-04 (< r_max 0.001) ; bound 4.6500e-05, eps_c below: True

### S3. S223 edit: extension flux only in the grain core

S223 S10 replaces the prefactor $1-S_g$ of $\mathbf K_\phi$ by $1-\chi_b$. I write $\chi_b$ with Min instead of the sqrt form, because the generator differentiates a kink as a step, while the sqrt form gives 0/0 at $S_g=\delta_w$. The check evaluates $\mathbf K_\phi$ at five fixed values of $S_g$.

$$
\mathbf K_\phi=W^2(1-\chi_b)\big[(1-\epsilon_d)\nabla P_m\,P_n+\epsilon_d\nabla\phi\big],\qquad \chi_b=\min(1,S_g/\delta_w)
$$

*Uses:* S1, given. *Operation:* replacement of the prefactor; definition of $\chi_b$. *Checked by:* `check_s223` in `scratch/check.py`: S_g, chi_b, Kphi_x new, Kphi_x S202: (0, 0, 4.725e-08, 4.725e-08), (5e-07, 0.5, 2.362e-08, 4.725e-08), (1e-06, 1, 0, 4.725e-08), (0.3, 1, 0, 3.307e-08), (1, 1, 0, 0) ; core equal to S202: True ; zero for S_g >= delta_w: True ; chi_b at delta_w/2 = 1/2: True

### S4. Same as S202 away from the band

Where $S_g=1$, $1-\chi_b=1-S_g=0$, and in the core both prefactors are 1. So every $F_0$ and $F_1$ equals S202 there, and in the band only the $\phi$ flux differs (S223 S21). The check uses three fixed states plus one band state.

$$
(1-\chi_b)-(1-S_g)=S_g-\chi_b\neq0\ \text{only for}\ 0<S_g<1
$$

*Uses:* S2, S3. *Operation:* numerical comparison of all residual terms at fixed states. *Checked by:* `check_identity` in `scratch/check.py`: max relative difference to S202 at pore_mask = 1 and in the core: {'phi': 0.0, 'q_c': 0.0, 'rho_v': 0.0, 'T_K': 0.0} ; in the band (pore_mask = 1/2): phi 5.00e-01, q_c 0, rho_v 0, T_K 0 (only phi differs): True

### S5. Conservation form unchanged

Neither edit touches the water or energy equations. Their $F_0$ is still the exact time derivative of $m_t$ and $e_t$, and $F_1$ is still minus the physical flux. I check the rates against central differences along one fixed path.

$$
F_0^{\rho_v}=\partial_tm_t,\quad F_0^{T_K}=\partial_te_t,\quad \frac{d}{dt}\int m_t\,dV=-\oint\mathbf J_w\cdot\mathbf n\,dA=0
$$

*Uses:* S4. *Operation:* central finite difference of $m_t$, $e_t$ at one fixed state. *Checked by:* `check_s202_rates` in `scratch/check.py`: relative difference of dm_dt, de_dt to central differences of m_t, e_t (dt = 1e-2, 1e-3): (3.3e-11, 2.5e-09), (1.5e-09, 5.9e-08)

### S6. S226 correction: the stated conductance floor

S226 S3-S4 (Q4) shows that the floor is $\min(\delta_a(1+\delta_a)/2,\epsilon_c)$, not $\delta_a$, because of the $B_c$ bend. Only descriptions change. I evaluate the floor at 48 fixed states.

$$
\min(\lambda_t,\lambda_n)\ge\min\big(\tfrac12\delta_a(1+\delta_a),\epsilon_c\big)
$$

*Uses:* S2, given. *Operation:* evaluation of $\lambda_t$, $\lambda_n$ at a fixed grid of $\phi$, $S_g$, $|\nabla\phi|$. *Checked by:* `check_floor` in `scratch/check.py`: min(lam_t, lam_n) over 48 fixed states: 5.000050e-06 ; floor Min(delta_a(1+delta_a)/2, eps_c) = 5.000050e-06 ; ratio 1.000000

### S7. Diagnostics as settled in S229.Q1-Q2

I declare the diagnostics as helper functions that no equation uses: $g_w$ with $N_g$, $R_{lim}$, $\lambda_t$, $\lambda_n$ with $N_{pr}$, $\Theta_w$, and the S202 $\tau_\phi$ as it stands. The time derivatives of $g_w$ and $\phi_w$ are omitted and listed as omitted in the model description.

$$
g_w=(1-\phi)\sqrt{N_g},\ R_{lim}=w_b\tau_\phi G_{lim},\ \lambda_t=S_ga_s+\epsilon_c(1-S_g),\ \lambda_n=S_g\Big(a_s+(1-a_s)\frac{|\nabla\phi|^2}{N_{pr}}\Big)+\epsilon_c(1-S_g),\ \Theta_w=\rho_vT_K
$$

*Uses:* S3, S6, given. *Operation:* definition. *Checked by:* `check_diagnostics` in `scratch/check.py`: g_w uses N_g: True ; lam_n uses N_pr: True ; R_lim: w_b*tau_phi*G_lim ; tau_phi as S202: True ; functions using a diagnostic: [] ; equations using a diagnostic: [] ; time derivatives of diagnostics declared: False ; g_w at a band state 3.000000e+06 vs (1-phi)sqrt(N_g) 3.000000e+06

### S8. S202 contract maps kept

The to_contract and from_contract maps are copied from S202 unchanged. I check the round trip at the corners of the test ranges, a second forward conversion, the fraction bounds, and finiteness at $P_m=0$.

$$
f_{ice}=\min(\max(q_c,0),S_g),\ f_{gas}=\min\big(\max(S_g,\delta_w)(1-\phi_c),S_g-f_{ice}\big),\ 0\le f_{ice}+f_{gas}\le S_g
$$

*Uses:* S1. *Operation:* composition of the maps at fixed states. *Checked by:* `check_contract` in `scratch/check.py`: round trip at pore_mask = 1 (test-range corners): max rel error 2.8e-16 ; second forward conversion: max change 0.0e+00 ; 0 <= ice, gas and ice + gas <= S_g: True ; finite incl. pore_mask = 0: True

### S9. Units of every term

Each name gets a pint quantity, and every function, $F_0$, $F_1$ and contract map is evaluated once. Pint raises an error on any sum of unlike terms, and each result is compared with its declared units.

$$
[F_0^\phi]=1,\ [F_1^\phi]=\mathrm m,\ [F_0^{\rho_v}]=\mathrm{kg\,m^{-3}s^{-1}},\ [F_0^{T_K}]=\mathrm{W\,m^{-3}},\ [g_w]=\mathrm m^{-1}
$$

*Uses:* S3, S7. *Operation:* dimensional evaluation. *Checked by:* `check_units` in `scratch/check.py`: unit errors (every term of every function, F0, F1/m and contract map; pint raises on any sum of unlike terms): []

### S10. Names, sources, descriptions and schema

Every name is declared before use, there is one equation and one from_contract map per field, and no expression or description contains a decimal literal. Section references are written as 'brief section 3 item 4'. Every sourced number is found in its cited step, and the parameters.json values match the file.

$$
\text{undeclared}=\varnothing,\quad 24/24\ \text{sourced numbers found}
$$

*Uses:* S1, S2, S7. *Operation:* string and name comparison; structural schema check. *Checked by:* `check_names` in `scratch/check.py`: undeclared names: [] ; bare decimals in expressions: [] ; decimal literals in descriptions: [] ; one equation and one from_contract per field: True ; names unique: True ; longest expression 184. check_sources: sourced params: 24, number not found in cited step: [] ; parameters.json params not equal: [] ; value params with no source: [] ; conditions/resolution/from without value: True. check_schema (structural, jsonschema not installed): errors []

## Result

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Floor of $g_w$ in the pore | Because $g_w$ uses $N_g$, it equals $(1-\phi)\delta_a/W$ where $\nabla P_m=0$, about 67 m$^{-1}$, against about $3\times10^6$ m$^{-1}$ at a wall. It is a diagnostic only. |
| Sliver $0<S_g<\delta_w$ where $\chi_b$ blends | Width $\sqrt{2\delta_w}h_m$; it moves the band-entry slope ratio by at most $7\times10^{-4}$ (S223 S12). |

## Questions

- {'to': 'foreman', 'text': 'The work order says to omit the time derivatives of $g_w$ and $\\phi_w$. No input defines $\\phi_w$, so I only list it as omitted in the model description and declare no function by that name. Please confirm that nothing else was meant.'}
- {'to': 'foreman', 'text': 'jsonschema is not installed here, so check_schema is a structural check (required keys, one value kind per param, allowed field keys). The full schema validation is left to the grader.'}

