# 20261125-201254_S164_model

Run `20261130-105103_20261125-201254_S164_model` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Retry of S154 with one change, from the answer to S154.Q1: declare eps_g as a plain value parameter, not as a resolution parameter. Value 0.0017, dimensionless, source S152. In its description, state its derived bounds (eps_lo = 1.02e-3, the supremum of the S152 S17 expression over the ranges of temperature and alpha_c and over h -> 0, up to eps_q*l_g/L_s). Also state the reason for the chosen value, and that it sets no mesh spacing. Keep eps_lo as a value param with source S152. W stays the only resolution length, and the mesh spacing comes from W alone. Change nothing else: every field, equation, parameter, source, from_contract and to_contract expression must be identical to the S154 model.json. Evidence for the change: on the S155 code (from S154), all locked tests stopped before finishing, including the three tests with no grain, which finished and passed on the S142 code. The only declaration that differs between the two for the no-grain case is eps_g in resolution form. Keep every citation as in S154, using the inputs given.  Your inputs are in inputs/: goal.md (the goal brief; section 7 defines the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads), model_example.json (a small valid example of the format only: heat conduction in one uniform material, with made-up properties), the chosen approach (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the grain geometry as the aux field pore_mask, the parameters, helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field.  Parameters: a number from parameters.json is a param whose value equals it; a number fixed by a derivation step is a param with its value and "source": "<derive step id>" (that step must be given as input and contain the number); a number from the literature is a param with its value and "source": "<read step id>:<claim id>" of a quote-checked claim whose quote contains that number (a power-of-ten unit conversion is allowed); the run temperature is read with "from": "temp0" (in degrees C); alpha_c and the contact angle theta (in radians) are params with "condition"; a numerical length is a param with "resolution": its derived bounds and its value rule as expressions in the params, its mesh rule (elements across one such length) and the derivation steps they come from. Only integers and simple fractions may appear bare; pi is available by name. Conditions and resolution lengths have no value in the file: the solver sets them for each simulation.  pore_mask is the gridded grain geometry (1 in the pore space, 0 in a grain), sampled at the mesh nodes; how the model uses it is yours. ice_fraction and gas_fraction are the local volume fractions of ice and gas, each between 0 and 1 with ice_fraction + gas_fraction <= 1 (the rest is grain); for a model with sharp interfaces they are 0 or 1. Inside a grain a field may have no meaning and a map may be 0/0 there: give such a field a 'grain_value' (its value where pore_mask = 0), which from_contract uses there and nowhere else; every contract map must give finite values where pore_mask = 0. Temperatures in the solver are in degrees C. Write each conserved quantity's equation per unit volume so that its F1 is the physical flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $P_m$ | aux field: gridded grain geometry, 1 in the pore and 0 in a grain | 1 | 1 | introduced |
| $S_g$ | clamped pore indicator min(max(P_m,0),1) (S135 S1) | 1 | 1 | introduced |
| $\epsilon_g$ | grain vapor conductance relative to D_v; now a plain value param, 1.7e-3 (S152) | 1 | 0.0017 | introduced |
| $\epsilon_{g,c}$ | chosen value of eps_g, 1.7e-3 (S152 S19), kept unchanged from S154 | 1 | 0.0017 | introduced |
| $\epsilon_{lo}$ | lower bound on eps_g, 1.02e-3 (S152 S17) | 1 | 0.00102 | introduced |
| $\epsilon_{hi}$ | upper bound eps_q l_g/L_s on eps_g (S152 S18) | 1 | 0.00278 | introduced |
| $\ell_g$ | smallest grain size, 5 um (S152 S18) | $\mathrm{m}$ | 5e-06 | introduced |
| $L_s$ | longest sample length along a flux, 90 um (S152 S18) | $\mathrm{m}$ | 9e-05 | introduced |
| $\mathbf J_g$ | grain-side vapor flux (functions J_gx, J_gy, J_gz) | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-12 | introduced |
| $D_v(T_K)$ | vapor diffusivity in air | $\mathrm{m^{2}\,s^{-1}}$ | 1.1e-05 | introduced |
| $h$ | mesh spacing, set by W alone (h = W = h_m) | $\mathrm{m}$ | 1.5e-07 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; the temperature range and conditions of the brief (given).
- **A2.** A2: As in S154, $P_m$ is evaluated with the field B-spline basis ($p=2$) from control values in $\{0,1\}$.
- **A3.** A3: As in S154, the storage rates use the chain rule with the clamps inactive, which is exact for $\phi\in[0,1]$.

## Derivation

### S1. Base file: the S154 model

I copy S154_model.json unchanged as the starting point, as the order requires. A script compares every top-level key, every param and the param order with S154 after the edit, and only $\epsilon_g$ (and one sentence of the model description) differ.

$$
\text{model}=\text{S154}\ \text{except the declaration of}\ \epsilon_g
$$

*Uses:* given. *Operation:* transcription of S154; key-by-key comparison after the edit. *Checked by:* `check_diff` in `scratch/check.py`: DIFF: top-level keys differing (besides params, description): [] ; params differing: ['eps_g'] ; param order same: True

### S2. eps_g as a plain value param

I replace the resolution block of $\epsilon_g$ with value 0.0017 and source S152, which states $1.7\times10^{-3}$. Its description gives the derived bounds, the reason for the value, and says that it sets no mesh spacing. $W$ is now the only resolution param, so the mesh spacing comes from $W$ alone: $h=W=h_m$ with one element per $W$.

$$
\epsilon_g=1.7\times10^{-3}\ (\text{value, S152}),\qquad h=W/1=h_m=1.5\times10^{-7}\,\mathrm{m}
$$

*Uses:* S1. *Operation:* replace the param entry (resolution form to value form). *Checked by:* `check_eps_g` in `scratch/check.py`: EPS_G: kinds ['value'] ; value 0.0017 ; source S152 ; units 1 ; resolution params ['W'] ; '1.7e-3' in S152: True ; '1.02' in S152: True ; W choice h_m elements_per_length 1 -> mesh spacing h = h_m = 1.5e-7 m

### S3. Bounds and reason for the value

The description states the bounds from S152. $\epsilon_{lo}=1.02\times10^{-3}$ is the supremum of the S17 expression over temperature, $\alpha_c$ and $h=W\to0$, and $\epsilon_q\ell_g/L_s$ is the upper bound. The value is their geometric mean rounded to two digits (S152 S19). I check that it lies inside the bounds and equals the unchanged $\epsilon_{g,c}$.

$$
\epsilon_{lo}=1.02\times10^{-3}\le\epsilon_g=1.7\times10^{-3}\le\epsilon_{hi}=\frac{\epsilon_q\ell_g}{L_s}=2.78\times10^{-3},\quad\sqrt{\epsilon_{lo}\epsilon_{hi}}=1.68\times10^{-3}
$$

*Uses:* S2. *Operation:* numeric evaluation of the S152 bounds and value rule. *Checked by:* `check_bounds` in `scratch/check.py`: BOUNDS: eps_lo = 1.020e-03 <= eps_g = 1.70e-03 <= eps_hi = 2.7778e-03: True ; geometric mean 1.6833e-03 -> 1.7e-03 ; margins 1.67, 1.63 ; eps_g == eps_gc: True

### S4. Equations unchanged; no-grain case is S142

Equations and functions match S154 string for string. At $P_m=1$, $\mathbf J_g$ vanishes, and with it the water and energy $F_1$ reduce exactly to the S142 ones. So the no-grain tests now see the S142 equations and a declaration with no resolution form for $\epsilon_g$.

$$
P_m\equiv1:\ \mathbf J_g=-\epsilon_g(1-S_g)D_v\nabla\rho_v=0,\quad F_1-F_1^{S142}=0
$$

*Uses:* S1, S2. *Operation:* substitution $P_m=1$; symbolic subtraction from S142. *Checked by:* `check_nograin` in `scratch/check.py`: NOGRAIN: J_g at pore_mask=1: 0 ; equations identical to S154: True ; functions identical to S154: True ; F1 minus S142 with J_g=0: [0, 0, 0, 0, 0, 0]

### S5. Units and names

$\epsilon_g$ is dimensionless, so $\mathbf J_g$ keeps flux units and $L_{sub}\mathbf J_g$ matches $k_v\nabla T_K$. Every name in every expression is declared. The params $\epsilon_{lo}$, $\ell_g$, $L_s$ and $\epsilon_{g,c}$ are kept as ordered, but no expression uses them anymore.

$$
[\mathbf J_g]=\mathrm{kg\,m^{-2}\,s^{-1}},\quad[L_{sub}\mathbf J_g]=[k_v\nabla T_K]=\mathrm{W\,m^{-2}}
$$

*Uses:* S2, S4. *Operation:* pint evaluation; token scan. *Checked by:* `check_units` in `scratch/check.py`: UNITS: J_g kilogram / meter ** 2 / second ; same as kg/(m^2 s): True ; L_sub J_g vs k grad T: True. STRUCT (check_struct): jsonschema not installed ; undeclared [] ; params not used in any expression ['eps_lo', 'l_g', 'L_s', 'eps_gc']

## Result

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Vapor leak through grains (C2) | Unchanged from S154. The relative series leak $\epsilon_gL_s/\ell_g$ is $3.1\times10^{-2}$ for 5 $\mu$m grains and $3.1\times10^{-3}$ for 50 $\mu$m grains. It is kept and stated as a departure from brief 3.4. |
| Kink of $a_s$ at $\phi=1$ | Unchanged from S154 and S142, so the no-grain equations stay identical. |

## Questions

- {'to': 'foreman', 'text': 'Just as I suspected: model.json now declares eps_g as a plain value (0.0017, source S152), and W is the only resolution param. Because of this, the params eps_lo, l_g, L_s and eps_gc are no longer used in any expression. They appear only in the eps_g description. I kept them as the order says (change nothing else), and the schema allows them. If the code generator or tests reject unused params, they can be removed without changing the equations.'}
- {'to': 'foreman', 'text': "Beyond the eps_g entry, one sentence of the top-level model description changed. It used to say eps_g was 'declared with its bounds'; it now says eps_g is a plain value param and the mesh comes from W alone. jsonschema is not installed in the sandbox, so I checked the oneOf rule (eps_g has only 'value') by script, not with a validator."}

