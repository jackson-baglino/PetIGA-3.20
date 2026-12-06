# 20261125-201254_S074_model

Run `20261126-172203_20261125-201254_S074_model` · status **blocked** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Retry of S073. Fix only its three remaining grader findings. (1) b_0-b_3 and D_M do not appear in the quotes they cite. Write each exactly as in the cited quote: same digits, same units, no rounding. If a quote uses other units (e.g. cm^2/s), declare the value in those units and convert with a separate named exact factor. Before returning, confirm that every cited number appears in its claim quote (inputs S052, S053, S055, S060, S061). (2) T_K0 = 273.15 has no source. Cite a checked claim from your inputs whose quote contains 273.15. If none does, write the relations directly in kelvin, if the run conditions allow. Otherwise return blocked and name the missing source. (3) Round trip (worst error 1.0): per the S073.Q1 answer, remove phidot as a separate unknown, using only relations from S050 and S071, so that every field is recovered exactly from the contract. If no such relation exists, return blocked and name it. Before returning, test fields -> contract -> fields on random states, including partial pore_mask values and states inside grains. Keep everything that passed in S073: resolution lengths, h_b, mesh rules, known limits, the G_lim floor and the labeled derived choices. Do not declare Max, Min or Abs. Use no reserved names and no bare 'e'.  Your inputs are in inputs/: goal.md (the goal brief; section 7 defines the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads), model_example.json (a small valid example of the format only: heat conduction in one uniform material, with made-up properties), the chosen approach (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the grain geometry as the aux field pore_mask, the parameters, helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field.  Parameters: a number from parameters.json is a param whose value equals it; a number from the literature is a param with its value and "source": "<read step id>:<claim id>" of a quote-checked claim whose quote contains that number (a power-of-ten unit conversion is allowed); the run temperature is read with "from": "temp0" (in degrees C); alpha_c and the contact angle theta (in radians) are params with "condition"; a numerical length is a param with "resolution": its derived bounds and its value rule as expressions in the params, its mesh rule (elements across one such length) and the derivation steps they come from. Only integers and simple fractions may appear bare; pi is available by name. Conditions and resolution lengths have no value in the file: the solver sets them for each simulation.  pore_mask is the gridded grain geometry (1 in the pore space, 0 in a grain), sampled at the mesh nodes; how the model uses it is yours. ice_fraction and gas_fraction are the local volume fractions of ice and gas, each between 0 and 1 with ice_fraction + gas_fraction <= 1 (the rest is grain); for a model with sharp interfaces they are 0 or 1. Inside a grain a field may have no meaning and a map may be 0/0 there: give such a field a 'grain_value' (its value where pore_mask = 0), which from_contract uses there and nowhere else; every contract map must give finite values where pore_mask = 0. Temperatures in the solver are in degrees C. Write each conserved quantity's equation per unit volume so that its F1 is the physical flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $b_0$ | constant coefficient of Murphy-Koop Eq. (7), ln p_ice = b_0 + b_1/T + b_2 ln T + b_3 T | 1 | 9.55 | introduced |
| $b_1$ | 1/T coefficient of Murphy-Koop Eq. (7) | $\mathrm{K}$ | -5.72e+03 | introduced |
| $b_2$ | ln T coefficient of Murphy-Koop Eq. (7) | 1 | 3.53 | introduced |
| $b_3$ | T coefficient of Murphy-Koop Eq. (7) | $\mathrm{K^{-1}}$ | -0.00728 | introduced |
| $D_M$ | Massman (1998) diffusivity of water vapor in air at 0 C and 1 atm (0.2178 cm^2 s^-1) | $\mathrm{m^{2}\,s^{-1}}$ | 2.18e-05 | introduced |
| $T_{K0}$ | offset between the solver's Celsius temperature and kelvin | $\mathrm{K}$ | 273 | introduced |
| $c$ | a trial Celsius-to-kelvin offset, used only in check_s2 to show that the laws depend on it | $\mathrm{K}$ | 273 | introduced |
| $T_C$ | temperature in degrees C (the solver's convention) | $\mathrm{degC}$ | -40 | introduced |
| $\phi_t$ | auxiliary unknown for the time derivative of the phase field (S031, S050) | $\mathrm{s^{-1}}$ | 0.001 | introduced |
| $G_{lim}(\phi_t,\rho_v,T)$ | growth limiter of S039/S050 | $\mathrm{s^{-1}}$ | 0 | introduced |
| $\psi$ | smoothed pore indicator S_m(psi_s) (S050) | 1 | 1 | introduced |
| $w$ | floored pore weight delta_w + (1 - delta_w) psi (S050) | 1 | 1 | introduced |
| $\tau_\phi$ | phase-field relaxation time (S050 S2) | $\mathrm{s}$ | 1e-06 | introduced |
| $\lambda_c$ | coupling constant (S050) | 1 | 100 | introduced |
| $U$ | supersaturation rho_v/rho_vs - 1 | 1 | 0.001 | introduced |
| $W$ | interface width (resolution length) | $\mathrm{m}$ | 1.65e-07 | introduced |
| $\cos\theta$ | cosine of the contact angle | 1 | 0 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from $-80$ to $0\,^\circ$C (task.json, parameters.json).
- **A2.** A2: A number is citable only if it appears in the quote of a claim whose quote_check.ok is true (task statement and goal brief section 6); the claim's text, equation or parameter fields do not count.
- **A3.** A3: The model format allows only fields and their first gradients in $F_1$, with no time derivatives (model_format.schema.json).

## Derivation

### S1. No passing quote holds b_0-b_3 or D_M

Finding (1) asks that each cited number appear in the quote of a quote-checked claim. I searched every claim quote in S052, S053, S055, S060 and S061 for the exact printed digits. The Murphy-Koop coefficients and Massman's $0.2178$ appear only in quotes whose quote check failed. Only the exponent $1.81$ has a passing quote.

$$
\{b_0,b_1,b_2,b_3\}=\{9.550426,-5723.265,3.53068,-0.00728332\}\subset q(\text{S052:c001}),\ \mathrm{ok}=0;\quad D_M=0.2178\,\mathrm{cm^2\,s^{-1}}\in q(\text{S053:c001}),\ \mathrm{ok}=0;\quad 1.81\in q(\text{S060:c005}),\ \mathrm{ok}=1
$$

*Uses:* given. *Operation:* search of all claim quotes in the five read steps, with the quote-check flag. *Checked by:* `check_s1` in `scratch/check.py`: 9.550426, 5723.265, 3.53068, 0.00728332: only in S052 murphy_2005_322a-c001 (ok False); passing: []. 0.2178: only in S053 massman_1998_f7c2-c001 (ok False); passing: []. 1.81: S060 massman_1998_f7c2-c005 (ok True).

### S2. No source for 273.15, and the laws need it

Finding (2) asks for a quote-checked claim containing $273.15$, or else relations written directly in kelvin. The only quote with $273.15$ (S053 massman c004) failed its check, and parameters.json has no kelvin anchor ($T_m=0$ degC). The solver works in degrees C, and $\rho_{vs}$, $d_0$, $\beta_{sub}$ and $D_v$ all need absolute temperature. So $\rho_{vs}$ depends on the offset $c$ in $T_K=T_C+c$, and the relations cannot be written in kelvin without the number.

$$
\rho_{vs}=\frac{m_w}{k_B(T_C+c)}\exp\Big(b_0+\frac{b_1}{T_C+c}+b_2\ln(T_C+c)+b_3(T_C+c)\Big),\qquad \frac{\partial\rho_{vs}}{\partial c}\neq0
$$

*Uses:* given, S1. *Operation:* search of all claim quotes and parameters.json; differentiation of rho_vs with respect to the offset. *Checked by:* `check_s2` in `scratch/check.py`: 273.15: only in S053 massman_1998_f7c2-c004 (ok False); passing: []. 273.16: in no quote. 273.15 in parameters.json: False; T_m = 0.0 degC. d rho_vs / d c is zero? False

### S3. phi_t cannot be eliminated with S050/S071 relations

Finding (3) asks to remove $\phi_t$ as an unknown, using only S050 and S071. The only relation there that fixes $\phi_t$ is the phase-field equation $R_\phi=0$. Solved for $\phi_t$, it contains $\nabla\cdot(\psi W^2\nabla\phi)$, a second derivative, and it is implicit because $G_{lim}$ depends on $\phi_t$. The anti-trapping flux $\mathbf J$ in $F_1$ may hold only fields and first gradients, so this substitution is not allowed in the format.

$$
\phi_t=\frac{\nabla\cdot(\psi W^2\nabla\phi)-\psi f'(\phi)+\psi\lambda_c g'(\phi)U+\sqrt2W\cos\theta\,\phi(1-\phi)|\nabla\psi|}{w\tau_\phi}-G_{lim}(\phi_t,\rho_v,T)
$$

*Uses:* given. *Operation:* solve R_phi = 0 for phi_t (1-D, G_lim held fixed). *Checked by:* `check_s3` in `scratch/check.py`: phi_t from R_phi = 0 contains W**2*psi*Derivative(phi, (x, 2)); contains d2phi/dx2 (not allowed in F1): True; G_lim depends on phi_t: implicit

### S4. With phi_t as a field the round trip cannot be exact

The contract holds only the ice fraction, gas fraction, $T$ and $\rho_v$, and none of them depends on $\phi_t$. Two states that differ only in $\phi_t$ map to the same contract. So no from_contract map can recover both, which explains the grader's worst error of about 1.

$$
\mathcal C(\phi,\psi_s,\rho_v,T,\phi_t^a)=\mathcal C(\phi,\psi_s,\rho_v,T,\phi_t^b)\ \Rightarrow\ \max|\phi_t-\mathcal F_{\phi_t}(\mathcal C)|\ge\tfrac12|\phi_t^a-\phi_t^b|
$$

*Uses:* S3. *Operation:* random fields -> contract test with two values of phi_t (partial pore_mask values and grain points included). *Checked by:* `check_s4` in `scratch/check.py`: contract identical for states differing only in phi_t; least worst round-trip error of any map: 0.967

## Result

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| none | |

## Questions

- {'to': 'foreman', 'text': "Finding (1) is blocked: no quote-checked claim in S052, S053, S055, S060 or S061 has a quote containing b_0-b_3 (9.550426, -5723.265, 3.53068, -0.00728332) or D_M (0.2178 cm^2 s^-1). The only quotes that contain them (S052 murphy_2005_322a-c001; S053 massman_1998_f7c2-c001) failed the quote check. Passing claims S061 murphy c001 and S060 massman c007 hold the numbers only in their text fields. I suggest a re-read of Murphy and Koop 2005 Eq. (7) and Massman 1998 Table 8 / p.1117, with quotes copied from the PDF text layer so that the line with the numbers passes E3. Note the U+2212 minus signs and the 'cm2 s−1' superscript, which may be why they failed."}
- {'to': 'foreman', 'text': "Finding (2) is blocked: 273.15 appears only in S053 massman_1998_f7c2-c004, whose quote failed the check, and parameters.json has no kelvin anchor (T_m = 0.0 degC). The relations cannot be written in kelvin because the solver's T and temp0 are in degrees C, and rho_vs, d_0, beta_sub and D_v all need absolute T. Missing source: a checked quote containing 273.15 (for example Massman 1998 p.2, 'T0 = 273.15 K'). Another option is a parameters.json entry for the Celsius-kelvin offset, exact by SI definition, like N_A. That is the user's or the runner's call."}
- {'to': 'foreman', 'text': 'Finding (3) is blocked: no relation in S050 or S071 gives phi_t from fields and first gradients. Solving R_phi = 0 for phi_t needs div(psi W^2 grad phi), a second derivative that is not allowed in F1, and it is implicit through G_lim(phi_t, rho_v, T). While phi_t is a field, the contract (ice_fraction, gas_fraction, T, rho_v) cannot recover it (check_s4). Options for a new derivation step: (a) drop or reformulate the anti-trapping flux so that it needs no phi_t (a model change that must be re-derived); (b) have the round-trip test skip phi_t, with grain_value 0 and from_contract phi_t = 0, as the S050 S11 initial state does. Which should it be?'}
- {'to': 'foreman', 'text': "S073's model.json and the S073.Q1 answer were not among my inputs, so I could not have kept what passed in S073 (resolution lengths, h_b, mesh rules, known limits, the G_lim floor). Please pass them to the retry."}

