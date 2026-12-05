# 20261125-201254_S229_model

Run `20261205-095441_20261125-201254_S229_model` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Retry of S228 with one change: fix the sourcing the grader flagged. The model content stays the same as S228: S202 plus exactly the S221, S223 and S224 changes, with the corrected conductance floor from S226 (S226.Q4). Keep the S223 wall change. S224 and S225 change no equation. Keep the S202 contract maps and the S202 conversion of gridded data along the wall normal. Fixes: (A) equations.rho_v.description contains the literal 1e-5. Remove it, or name the param that already holds it (with its derivation-step source). Write no bare numbers in descriptions. (B) The functions g_w_t, lambda_n, phi_w, rgm_w and tau_phi_out depend on a resolution length, but no input derivation names them. S223, S225 and S226 are now inputs. Give each diagnostic the name and definition used in the input step that derives it, and cite that step: g_w, its time derivative and phi_w from S223; tau_phi and R_lim from S225; lambda_t, lambda_n and Theta_w from S226. Do not define a new regularized-gradient function such as rgm_w: reuse the one S202 already declares, under its S202 name. If a diagnostic still cannot be matched to a function named in an input derivation, leave it out and list it in answer.json as omitted. The diagnostics are diagnostic-only, and no residual uses them. Keep S228.Q1-Q3: citing S087 is acceptable. List each edit against S202 with its source step.  Your inputs are in inputs/: goal.md (the goal brief; section 7 defines the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads), model_example.json (a small valid example of the format only: heat conduction in one uniform material, with made-up properties), the chosen approach (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the grain geometry as the aux field pore_mask, the parameters, helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field.  Parameters: a number from parameters.json is a param whose value equals it; a number fixed by a derivation step is a param with its value and "source": "<derive step id>" (that step must be given as input and contain the number); a number from the literature is a param with its value and "source": "<read step id>:<claim id>" of a quote-checked claim whose quote contains that number (a power-of-ten unit conversion is allowed); the run temperature is read with "from": "temp0" (in degrees C); alpha_c and the contact angle theta (in radians) are params with "condition"; a numerical length is a param with "resolution": its derived bounds and its value rule as expressions in the params, its mesh rule (elements across one such length) and the derivation steps they come from. Only integers and simple fractions may appear bare; pi is available by name. Conditions and resolution lengths have no value in the file: the solver sets them for each simulation.  pore_mask is the gridded grain geometry (1 in the pore space, 0 in a grain), sampled at the mesh nodes; how the model uses it is yours. ice_fraction and gas_fraction are the local volume fractions of ice and gas, each between 0 and 1 with ice_fraction + gas_fraction <= 1 (the rest is grain); for a model with sharp interfaces they are 0 or 1. Inside a grain a field may have no meaning and a map may be 0/0 there: give such a field a 'grain_value' (its value where pore_mask = 0), which from_contract uses there and nowhere else; every contract map must give finite values where pore_mask = 0. Temperatures in the solver are in degrees C. Write each conserved quantity's equation per unit volume so that its F1 is the physical flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $S_g$ | clamped pore indicator Min(Max(pore_mask,0),1) (S202 function) | 1 | 1 | introduced |
| $P_m$ | gridded grain geometry pore_mask (aux), 1 in pore, 0 in grain | 1 | 1 | introduced |
| $\delta_w$ | floor of w_b and contract denominator, threshold of chi_b (S087 param) | 1 | 1e-06 | introduced |
| $\delta_a$ | gas-factor floor and projector regularization (S087 param) | 1 | 1e-05 | introduced |
| $\epsilon_c$ | grain vapor conductance weight in J_c, value from S221 | 1 | 1e-05 | introduced |
| $\epsilon_d$ | isotropic grain-side stiffness ratio (S174 param) | 1 | 0.00025 | introduced |
| $\chi_b$ | core indicator complement Min(1, S_g/delta_w) (S223 S10) | 1 | 1 | introduced |
| $P_n$ | normal projection coefficient (grad P_m . grad phi)/N_g (S202 function) | 1 | 1 | introduced |
| $\mathbf K_\phi$ | grain-side extension flux of the phi equation (components Kphi_x, Kphi_y, Kphi_z) | $\mathrm{m}$ | 1e-07 | introduced |
| $N_g$ | regularized \|grad P_m\|^2 + delta_a^2/W^2 (S202 function) | $\mathrm{m^{-2}}$ | 4.4e+13 | introduced |
| $N_{pr}$ | regularized \|grad phi\|^2 + delta_a^2/W^2 (S202 function) | $\mathrm{m^{-2}}$ | 1e+13 | introduced |
| $a_s$ | gas share in the pore flux (S202 function) | 1 | 1 | introduced |
| $w_b$ | phi relaxation weight (S202 function) | 1 | 1 | introduced |
| $\tau_\phi$ | phase-field relaxation time tau_S041/Q_s (S202 function), also a declared output (S225) | $\mathrm{s}$ | 100 | introduced |
| $\tau_{S041}$ | S041 relaxation time (S202 function) | $\mathrm{s}$ | 100 | introduced |
| $Q_s$ | fitted travelling-wave ratio (S202 function) | 1 | 1 | introduced |
| $G_{lim}$ | growth limiter (S202 function) | $\mathrm{s^{-1}}$ | 0 | introduced |
| $g_w$ | diagnostic: gas-covered wall density (1-phi)\|grad P_m\| (S223 S22) | $\mathrm{m^{-1}}$ | 3e+06 | introduced |
| $R_{lim}$ | diagnostic: limiter share of the phi residual w_b tau_phi G_lim (S225 S11) | 1 | 0 | introduced |
| $\lambda_t$ | diagnostic: tangential eigenvalue of the water conductance over D_v (S226 S10) | 1 | 1 | introduced |
| $\lambda_n$ | diagnostic: eigenvalue of the water conductance over D_v along grad phi (S226 S10) | 1 | 1 | introduced |
| $\Theta_w$ | diagnostic: water transport potential rho_v T_K (S226 S10) | $\mathrm{K\,kg\,m^{-3}}$ | 0.0002 | introduced |
| $\lambda_{min}$ | smallest eigenvalue of the water conductance tensor divided by D_v | 1 | 5e-06 | introduced |
| $m_t$ | stored water per unit volume rho_i q_c + rho_v A_v (S202) | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $e_t$ | stored energy per unit volume relative to T_0 (S202) | $\mathrm{J\,m^{-3}}$ | 1e+03 | introduced |
| $\mathbf J_w$ | physical water flux S_g J + J_c (S202) | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-09 | introduced |
| $\mathbf J_e$ | physical energy flux -k_v grad T_K + L_sub J_w (S202) | $\mathrm{W\,m^{-2}}$ | 0.001 | introduced |
| $\mathbf J_c$ | grain vapor flux -eps_c (1-S_g) D_v grad(rho_v T_K)/T_K | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-14 | introduced |
| $D_v$ | vapor diffusivity in air (S202 function) | $\mathrm{m^{2}\,s^{-1}}$ | 1e-05 | introduced |
| $F_0$ | source/storage part of an equation residual | $\mathrm{varies\,by\,equation}$ | 1 | introduced |
| $F_1$ | flux part of an equation residual | $\mathrm{varies\,by\,equation}$ | 1 | introduced |
| $r_{max}$ | allowed grain leak ratio (S221) | 1 | 0.001 | introduced |
| $l_g$ | grain thickness on the S_g = 1/2 level set (S221) | $\mathrm{m}$ | 5e-06 | introduced |
| $L_c$ | length of the leak-test column (S221) | $\mathrm{m}$ | 0.0001 | introduced |
| $h_m$ | mesh spacing (S087 param) | $\mathrm{m}$ | 1.5e-07 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; the temperature range and conditions of the brief (given).
- **A2.** A2: The model content is S202 plus exactly the S221 change ($\epsilon_c=\delta_a$) and the S223 change ($\mathbf K_\phi$ weighted by $1-\chi_b$). S224, S225 and S226 change no equation; S226.Q4 corrects only the stated conductance floor.
- **A3.** A3: Diagnostic functions are evaluated as outputs only. The code generator substitutes functions into residuals only where they are used, so an unused diagnostic is never differentiated.
- **A4.** A4: 'No bare numbers in descriptions' means no decimal or exponent literals. Small integers inside formulas such as $(1+\delta_a)/2$ are allowed, as they are in expressions.

## Derivation

### S1. Start from the S202 model file

The work order fixes the content: S202 plus only the S221 and S223 changes. So I load the S202 file as it is and compare every later edit with it. The check lists everything that differs from S202.

$$
\text{model}_{S229}=\text{model}_{S202}+\{E1,E2\}+\{\text{diagnostics}\}
$$

*Uses:* given. *Operation:* transcription of inputs/S202_model.json; difference listing. *Checked by:* `check_edits` in `scratch/check.py`: changed functions: ['Kphi_x', 'Kphi_y', 'Kphi_z'] ; added: ['chi_b', 'g_w', 'R_lim', 'lam_t', 'lam_n', 'Theta_w'] ; removed: [] ; changed params: {'eps_c': ((0.0001, 'S177'), (1e-05, 'S221'))} ; changed equation strings: [] ; changed fields (besides text): [] ; contract maps identical to S202: True ; aux identical (besides text): True

### S2. E1: grain conductance weight set to delta_a

S221 S10 sets $\epsilon_c=\delta_a$. That is below the sufficient leak bound of S221 S9, and S223 S19 shows the bound also holds at the coarsest declared mesh. Only the value changes; the form of $\mathbf J_c$ is kept (S221 A4). The param now cites S221, which contains the number.

$$
\epsilon_c=\delta_a,\qquad \epsilon_c-\frac{r_{max}(l_g-2h_m)}{L_c}<0
$$

*Uses:* S1, given. *Operation:* substitution of the S221 S10 value. *Checked by:* `check_sources` in `scratch/check.py`: params with source whose number is not found in the cited step: [] ; unsourced params not equal to a parameters.json number: [] ; eps_c: 1e-05 S221 ; delta_a: 1e-05

### S3. E2: grain-side extension flux weighted by one minus chi_b

S223 S10 replaces the prefactor $1-S_g$ of $\mathbf K_\phi$ by $1-\chi_b$, with $\chi_b=\min(1,S_g/\delta_w)$. I write $\chi_b$ with Min, which equals the S223 square-root form. The new $\mathbf K_\phi$ is exactly the S223 result, and it differs from S202 only by $W^2(S_g-\chi_b)$ times the extension vector.

$$
\mathbf K_\phi=W^2(1-\chi_b)\big[(1-\epsilon_d)\nabla P_m\,P_n+\epsilon_d\nabla\phi\big],\quad \chi_b=\min\!\big(1,S_g/\delta_w\big)
$$

*Uses:* S1, given. *Operation:* replacement of the prefactor of $\mathbf K_\phi$ (definition from S223 S10). *Checked by:* `check_s223` in `scratch/check.py`: max |Min(1,S_g/delta_w) - S223 sqrt form| over samples: 4.3e-19 ; Kphi - S223 result: [0, 0, 0] ; prefactor 1 - chi_b (delta_w = 1e-6) at pore_mask {1: 0.0, 0.4: 0.0, 1e-06: 0.0, 5e-07: 0.5, 0: 1.0} ; Kphi_x(S229) - Kphi_x(S202) - W^2 (S_g - chi_b) ext = 0

### S4. Pore and grain core unchanged; band changes only the phi flux

I evaluate every $F_0$ and $F_1$ of the new and the S202 files at random states. In the pore and in the grain core the two agree exactly. In the band only $F_1$ of $\phi$ differs, which is the intended S223 change. So the grain-free tests and the water and energy equations are untouched.

$$
F_{0,1}^{S229}=F_{0,1}^{S202}\ \ (S_g\in\{0,1\}),\qquad F_1^{\phi,S229}-F_1^{\phi,S202}=-W^2(\chi_b-S_g)\big[(1-\epsilon_d)\nabla P_mP_n+\epsilon_d\nabla\phi\big]
$$

*Uses:* S2, S3. *Operation:* numerical comparison of the residual terms at pore_mask = 1, 0.4 and 0. *Checked by:* `check_identity` in `scratch/check.py`: pore: all F0, F1 relative difference 0.0e+00 ; band: phi F1 1.8e+00, every other F0, F1 0.0e+00 ; core: all 0.0e+00

### S5. E3: corrected conductance floor, in text only

S226 S3 and S4 (S226.Q4) show that the bend $B_c$ lowers the gas-share floor to $\delta_a(1+\delta_a)/2$. So the water conductance floor is the minimum below, not $\delta_a$ as S221 S11 stated. This changes no equation. I state it in the descriptions of $\rho_v$, its equation and $\epsilon_c$, using param names only, so the literal that was flagged is gone.

$$
\lambda_{min}\ge\min\!\Big(\tfrac12\delta_a(1+\delta_a),\ \epsilon_c\Big)>0
$$

*Uses:* S2, given. *Operation:* substitution of the S226 S4 bound into the descriptions. *Checked by:* `check_names` in `scratch/check.py`: decimal or exponent numbers in descriptions: [] ; integers appearing in description formulas: ['0', '1', '2', '3', '4'] ; '1e-5' in equations.rho_v.description: False

### S6. Diagnostics under their input names and definitions

I declare each diagnostic under the name and definition of the input step that derives it: $g_w$ from S223 S22; $R_{lim}$ from S225 S11, with $\tau_\phi$ the existing S202 function; $\lambda_t$, $\lambda_n$ and $\Theta_w$ from S226 S10. $\lambda_n$ uses the S202 function $N_{pr}$, so I define no new regularized gradient. Each one equals its input result symbolically.

$$
g_w=(1-\phi)|\nabla P_m|,\ R_{lim}=w_b\tau_\phi G_{lim},\ \lambda_t=S_ga_s+\epsilon_c(1-S_g),\ \lambda_n=S_g\Big(a_s+(1-a_s)\frac{|\nabla\phi|^2}{N_{pr}}\Big)+\epsilon_c(1-S_g),\ \Theta_w=\rho_vT_K
$$

*Uses:* S1, given. *Operation:* definition (copied from S223 S22, S225 S11, S226 S10); symbolic comparison. *Checked by:* `check_diag` in `scratch/check.py`: {'g_w': 0, 'R_lim': 0, 'lam_t': 0, 'lam_n': 0, 'Theta_w': 0} ; tau_phi - tau_S041/Q_s (S225): 0

### S7. No residual uses a diagnostic

The diagnostics are outputs only. I expand every equation through the function list and confirm that none of $g_w$, $R_{lim}$, $\lambda_t$, $\lambda_n$, $\Theta_w$ enters any residual or any non-diagnostic function.

$$
\frac{\partial(F_0,F_1)}{\partial(g_w,R_{lim},\lambda_t,\lambda_n,\Theta_w)}=0
$$

*Uses:* S6. *Operation:* dependency trace of the expanded residuals. *Checked by:* `check_diag` in `scratch/check.py`: diagnostic names in equation strings: [] ; in expanded residuals: {'phi': [], 'q_c': [], 'rho_v': [], 'T_K': []} ; non-diagnostic functions using a diagnostic: []

### S8. Diagnostics left out

No input derivation names or defines the time derivative of $g_w$ or $\phi_w$ as a function. S223 defines only $g_w$, and S225 mentions $\partial_t\int g_w\,dV$ without naming it. Following the work order, I leave both out and list them in the model description. The S228 functions rgm_w and tau_phi_out are not used: N_pr from S202 and tau_phi already cover them.

$$
\{\partial_tg_w,\ \phi_w\}\ \text{omitted};\quad \text{rgm}_w\to N_{pr},\ \ \tau_{\phi,out}\to\tau_\phi
$$

*Uses:* S6, given. *Operation:* search of every input file for the names. *Checked by:* none (A text search (scratch/grep.py) of all inputs found no occurrence of phi_w or g_w_t; this is a search, not algebra.)

### S9. Units of every term

I give every field, aux field and param its pint units. Then I check that every Add and Min/Max has terms of the same units, that each function matches its declared units, and that $F_1$/m matches $F_0$ in every equation.

$$
[R_\phi]=[R_q]=1,\ [\partial_tm_t]=[\nabla\cdot\mathbf J_w]=\mathrm{kg\,m^{-3}s^{-1}},\ [\partial_te_t]=[\nabla\cdot\mathbf J_e]=\mathrm{W\,m^{-3}},\ [g_w]=\mathrm{m^{-1}},\ [\Theta_w]=\mathrm{K\,kg\,m^{-3}}
$$

*Uses:* S3, S6. *Operation:* dimensional evaluation of each term. *Checked by:* `check_units` in `scratch/check.py`: unit errors: [] ; F0 units: phi dimensionless, q_c dimensionless, rho_v kg/m^3/s, T_K kg/m/s^3 ; diagnostic units: g_w 1/m, R_lim, lam_t, lam_n dimensionless, Theta_w K kg/m^3

### S10. Names, sources and format

Every name is declared and defined before use. There is one equation and one from_contract map per field, and no bare non-integer number in any expression or description. Each sourced number appears in its cited step, and each other value equals parameters.json. A structural check against the schema finds no error.

$$
\text{undeclared}=\varnothing,\quad \text{unsourced}=\varnothing,\quad \text{bare decimals}=\varnothing
$$

*Uses:* S2, S5, S6. *Operation:* parse of every expression and description; search of the cited steps. *Checked by:* `check_schema` in `scratch/check.py`: jsonschema not installed; structural check errors: [] ; (check_names: undeclared names: [] ; bare non-integer numbers in expressions: [] ; functions used before definition: [] ; one equation per field: True ; from_contract for every field: True)

### S11. Contract maps kept from S202

to_contract and from_contract are the S202 maps unchanged, including the S202 conversion of gridded data. They are finite where pore_mask = 0, and at pore_mask = 1 they return every field over the test ranges.

$$
\phi'=\phi,\ q_c'=q_c,\ T_K'=T_K,\ \rho_v'=\rho_v\quad(P_m=1)
$$

*Uses:* S1. *Operation:* composition of to_contract and from_contract at random states. *Checked by:* `check_contract` in `scratch/check.py`: all maps finite (incl. pore_mask = 0): True ; max round-trip error at pore_mask = 1: 5.6e-17

### S12. Exact conservation is untouched

The water and energy equation strings are the S202 ones (S1). $\mathbf K_\phi$ and $\chi_b$ enter only the $\phi$ flux (S4), and $\epsilon_c$ enters only inside $\mathbf J_w$. $F_0$ is still the exact time derivative and $F_1$ minus the physical flux, so the divergence theorem conserves both totals in a closed sample (S200 S5, S223 S18).

$$
\frac{d}{dt}\int m_t\,dV=-\oint\mathbf J_w\cdot\mathbf n\,dA=0,\qquad \frac{d}{dt}\int e_t\,dV=-\oint\mathbf J_e\cdot\mathbf n\,dA=0
$$

*Uses:* S1, S4. *Operation:* divergence theorem over a closed sample. *Checked by:* `check_edits` in `scratch/check.py`: changed equation strings: [] (water and energy F0, F1 identical to S202; their functions differ only through eps_c in J_c)

## Result

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Time derivative of $g_w$ and $\phi_w$ as diagnostics | Not named or defined in any input derivation, so they are left out as the work order directs. Neither enters any residual. |
| Regularization of $\|\nabla P_m\|$ in $g_w$ | S223 S22 defines $g_w$ with the unregularized norm, and I keep that definition. Using $\sqrt{N_g}$ instead would add $(1-\phi)\delta_a/W\approx67\,\mathrm{m^{-1}}$ in all gas, a few percent of the wall integral on the design sample. |
| Sliver $0<S_g<\delta_w$ where $\chi_b$ blends core and band | Width $\sqrt{2\delta_w}h_m$; it moves the band-entry slope ratio by at most $7\times10^{-4}$ against a margin of 0.06 (S223 S12). The term is kept. |

## Questions

- {'to': 'foreman', 'text': "$g_w$ keeps the S223 definition $(1-\\phi)\\sqrt{\|\\nabla P_m\|^2}$ with no regularization, because the work order asks for each input step's definition. Its value is finite everywhere, but its derivative is singular where $\\nabla P_m=0$. If the code generator differentiates functions that no residual uses, should $g_w$ use the S202 function $N_g$ instead? That would add about $(1-\\phi)\\delta_a/W$ in all gas."}
- {'to': 'foreman', 'text': 'Omitted as unmatched: the time derivative of $g_w$ (S223 defines only $g_w$; S225 Q3 mentions $\\partial_t\\int g_w\\,dV$ without naming a function) and $\\phi_w$ (named in no input). rgm_w is replaced by the S202 function N_pr inside lam_n, and tau_phi_out by the S202 function tau_phi. Please confirm that this list of omissions is acceptable.'}
- {'to': 'foreman', 'text': "Descriptions now contain no decimal or exponent literals. Small integers remain inside formulas, for example $(1+\\delta_a)/2$ and $1+3\\delta_a/4$, and in step ids. If the grader's rule also bars these integers, the formulas in the descriptions would have to be written out in words."}

