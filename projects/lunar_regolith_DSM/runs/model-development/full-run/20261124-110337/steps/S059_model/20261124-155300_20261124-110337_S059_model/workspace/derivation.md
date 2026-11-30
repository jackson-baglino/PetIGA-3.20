# 20261124-110337_S059_model

Run `20261124-155300_20261124-110337_S059_model` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Update model.json for chosen candidate C. Start from S044's passing model.json and change only the phi-equation kinetics, as S058 derived and graded and as answered in S058.Q1. Keep lambda_phi unchanged. In tau_phi, remove the old diffuse-layer correction term that used a2 and D_heat, and add S058's heat term with the new eps-free names drho_vs0 and I_k. Remove a2 and D_heat if nothing else uses them. Every eps-dependent quantity keeps the name it has in S058, and eps is read from the solver. Per S058.Q4: check model_format.schema.json for a declared log function. If log is declared, use it for I_k. If not, write I_k with declared functions only, or say in the answer that it cannot be done. Do not type a computed number, and do not add anything to parameters.json. Every value must come from parameters.json. Keep the gas-side extrapolated reference convention from S058 A5 and state it in the answer. Change nothing else: the water, energy and contract maps stay as in S044. Do not tune toward any test.  Your inputs are in inputs/: goal.md (the goal brief; sections 6 and 7 define the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads) and model_example.json (a small valid example: heat conduction through grains), the chosen model (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation of the chosen model in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the fixed grain field psi as an aux field, the parameters (numbers from parameters.json with their units, or solver values through 'from'), helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field. The grain fraction is 1 - psi, so ice_fraction + gas_fraction must equal psi everywhere. Inside a grain (psi = 0) a field may have no meaning, and a map such as ice_fraction/psi is 0/0 there: give such a field a 'grain_value' (its value where psi = 0, e.g. "0"), which from_contract uses at psi = 0 and nowhere else; every contract map must give finite values at psi = 0. Temperatures in the solver are in degrees C (temp0 = -20). The unknowns must include T (degrees C) and rho_v (kg m^-3) under exactly those names. Every physical number must be a value from parameters.json (as a param whose value equals it, or a solver value through 'from'); only integers and simple fractions may appear bare. Write the energy equation per unit volume so its F1 is the heat flux, and the water equation per unit volume so its F1 is the vapor mass flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $\rho_{vs}'(T_0)$ | slope of the S022 saturation law at $T_0$ (model.json function drho_vs0); does not depend on $\epsilon$ | $\mathrm{kg\,m^{-3}\,K^{-1}}$ | 8.15e-05 | introduced |
| $I_k$ | dimensionless integral that depends on the conductivity ratio $r=k_i/k_a$ (model.json function I_k, closed form with log); does not depend on $\epsilon$ | 1 | 0.0415 | introduced |
| $r$ | conductivity ratio $k_i/k_a$, written inline in I_k | 1 | 114 | introduced |
| $\lambda_\phi$ | phase-field coupling constant (unchanged from S044) | 1 | 4.58e+09 | introduced |
| $\tau_\phi$ | phase-field relaxation time (S058 form) | $\mathrm{s}$ | 5.76e+03 | introduced |
| $\beta$ | Hertz-Knudsen coefficient in density form (parameters.json beta; model.json name beta_hk, as in S044) | $\mathrm{s\,m^{-1}}$ | 7.33 | introduced |
| $L$ | latent heat of sublimation (parameters.json L_sub) | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $a_2$ | old Karma-Rappel constant; removed from model.json | 1 | 0.158 | introduced |
| $D_{heat}$ | old mean thermal diffusivity; removed from model.json | $\mathrm{m^{2}\,s^{-1}}$ | 7.78e-06 | introduced |
| $D_v(T_0)$ | vapor diffusivity at $T_0$ (parameters.json D_v); used only in the removed term, so it was removed from model.json | $\mathrm{m^{2}\,s^{-1}}$ | 1.9e-05 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm, around $-20\,^\circ$C (work order).
- **A2.** A2: Sharp-interface reference convention of S058 A5, kept here: the kinetic law refers to the gas-side outer fields ($\rho_v$ and $T$) extrapolated to the $\phi=1/2$ level set. The heat term in $\tau_\phi$ depends on this convention.
- **A3.** A3: S058.Q1 is answered as S058 proposed: $\lambda_\phi$ is unchanged; in $\tau_\phi$ the $a_2$ term is replaced by the heat term.

## Derivation

### S1. Check that log is declared

S058.Q4 asks whether the model format accepts log for the closed form of $I_k$. The schema description lists the allowed operators and functions, and log is among them. So $I_k$ can be written directly as an expression, with no computed number.

$$
\text{allowed: } \exp,\ \log,\ \sqrt{\ },\ \tanh,\dots\ \Rightarrow\ \ln r \text{ may be used in } I_k
$$

*Uses:* given. *Operation:* read model_format.schema.json. *Checked by:* `check_schema` in `scratch/check.py`: SCHEMA: jsonschema not installed; checked required keys by hand: True; SCHEMA: log declared in allowed functions: True

### S2. Add the eps-free helper drho_vs0

The new heat term needs $\rho_{vs}'(T_0)$. It is written as a function of the existing parameters exactly as in S058 S9, so it holds no typed number.

$$
\rho_{vs}'(T_0)=\frac{\rho_{vs}(T_0)(\rho_ab+\rho_{vs}(T_0))}{\rho_ab}\Big(-\frac{K_0}{T_0^2}+K_2+2K_3T_0+3K_4T_0^2+\frac{K_5}{T_0}\Big)
$$

*Uses:* given. *Operation:* transcribe S058 S9 into model.json function drho_vs0. *Checked by:* `check_vs_s058` in `scratch/check.py`: model.json minus S058 result (symbolic): drho_vs0: 0; drho_vs0 = 8.152100e-05; eps in drho_vs0: False

### S3. Add the eps-free helper I_k

The closed form of S058 S7 and S13 is written with $r=k_i/k_a$ inline and log, which S1 showed is declared. It agrees with direct quadrature of the defining integral.

$$
I_k=\frac{3r^3-21r^2+21r-3+2r^2(r^2-5r+10)\ln r}{2(r-1)^5},\quad r=\frac{k_i}{k_a}
$$

*Uses:* S1. *Operation:* transcribe the closed form of S058 S13 into model.json function I_k. *Checked by:* `check_vs_s058` in `scratch/check.py`: I_k: 0 (symbolic difference); I_k = 4.151499e-02; I_k quadrature = 0.0415149867; eps in I_k: False

### S4. Replace tau_phi; keep lambda_phi

Following S058 S8 and S058.Q1, the S015 term $a_2\epsilon(1/D_{heat}+1/D_v)$ is removed and the heat term is added. $\lambda_\phi$ keeps its S044 expression. The sharp-interface reference stays the gas-side outer fields extrapolated to the $\phi=1/2$ level (S058 A5).

$$
\tau_\phi=\frac{\epsilon\lambda_\phi}{a_1}\Big(\beta+\frac{\rho_{vs}'(T_0)L\epsilon I_k}{k_a}\Big)
$$

*Uses:* S2, S3. *Operation:* substitute S058 S8 for the tau_phi expression. *Checked by:* `check_vs_s058` in `scratch/check.py`: model.json minus S058 result (symbolic): {'lambda_phi': 0, 'tau_phi': 0, 'drho_vs0': 0, 'I_k': 0}; lambda_phi = 4.578147e+09; tau_phi = 5.764091e+03; tau_phi(eps/2)/tau_phi(eps) = 0.249993

### S5. Remove the unused a2, D_heat and D_v0T

After S4, nothing uses the parameter $a_2$ or the function $D_{heat}$, so they are removed as the work order says. The parameter D_v0T (parameters.json D_v) appeared only in the removed term, so it is now unused and is removed as part of the same change. The water equation uses the temperature-dependent function $D_v(T)$, which is unchanged.

$$
\{a_2,\ D_{heat},\ D_v(T_0)\}\cap\text{names used}=\varnothing
$$

*Uses:* S4. *Operation:* delete unused declarations; scan all expressions for names. *Checked by:* `check_names` in `scratch/check.py`: NAMES: undeclared names: [] ; unused params: [] ; unused functions: [] ; a2, D_heat, D_v0T as names in any expression or param: []

### S6. Nothing else changed

A diff against S044 shows that only the kinetics declarations differ. Every F0 and F1, the fields, aux, to_contract and from_contract are identical, so the water, energy and contract maps stay as in S044.

$$
\Delta(\text{S044}\to\text{S059})=\{\tau_\phi,\ \rho_{vs}'(T_0),\ I_k,\ -a_2,\ -D_{heat},\ -D_v(T_0)\}
$$

*Uses:* S4, S5. *Operation:* compare model.json with S044 model.json entry by entry. *Checked by:* `check_diff` in `scratch/check.py`: DIFF: functions changed: ['D_heat', 'I_k', 'drho_vs0', 'tau_phi'] ; params changed: ['D_v0T', 'a2'] ; F0/F1 identical: True ; fields identical: True ; aux identical: True ; to_contract identical: True ; from_contract identical: True

### S7. Units of the new terms

Both terms in the $\tau_\phi$ bracket are in s/m, so $\tau_\phi$ is in seconds and $\tau_\phi\partial_t\phi$ is dimensionless, like the other terms of the $\phi$ equation. At the parameters.json $\epsilon$, the heat term is $5.6\times10^{-5}$ of the leading term.

$$
[\beta]=\Big[\frac{\rho_{vs}'(T_0)L\epsilon I_k}{k_a}\Big]=\mathrm{s\,m^{-1}},\quad[\tau_\phi]=\mathrm s
$$

*Uses:* S2, S3, S4. *Operation:* evaluate with pint quantities (any sum of unlike units raises an error). *Checked by:* `check_units` in `scratch/check.py`: drho_vs0 = 8.152100e-05 kilogram / kelvin / meter ** 3 (match True); I_k = 4.151499e-02 dimensionless (match True); lambda_phi = 4.578147e+09 dimensionless (match True); tau_phi = 5.764091e+03 second (match True); tau bracket terms: beta_hk [second / meter], drho_vs0*L_sub*eps*I_k/k_a [second / meter]; ratio heat/leading = 5.606e-05; tau_phi*phi_t -> dimensionless

### S8. Values come from parameters.json; round trip intact

Every param value equals its parameters.json entry, with matching units. $\epsilon$ and the phase bounds come from the solver. The only bare numbers are integers. The contract round trip and $\psi=0$ behavior are unchanged from S044.

$$
\phi=\frac{\psi\phi}{\psi}\ (\psi>0),\quad \phi=0\ (\psi=0),\quad \psi\phi+\psi(1-\phi)=\psi
$$

*Uses:* S6. *Operation:* compare params with parameters.json; scan for bare numbers; symbolic round trip. *Checked by:* `check_params` in `scratch/check.py`: all valued params equal parameters.json (True), units True; eps, phase_lo, phase_hi from the solver; bare numbers: ['1','10','2','21','3','5']. check_roundtrip: from(to(phi)) - phi = 0 ; grain_value phi = 0 ; ice+gas-psi = 0

## Result

$$
\tau_\phi=\frac{\epsilon\lambda_\phi}{a_1}\Big(\beta+\frac{\rho_{vs}'(T_0)\,L\,\epsilon\,I_k}{k_a}\Big),\quad \lambda_\phi=\frac{a_1\epsilon\rho_i}{d_0\rho_{vs}(T_0)}\ \text{(unchanged)}
$$

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Gas-gradient offset $-\rho_{vs}'(T_0)\epsilon I_k(r-1)G_a$ in the kinetic law (S058 S11) | It cannot be absorbed into $\tau_\phi$ and is not part of the S058 result, so it is not in model.json. It is $O(\epsilon)$ and zero without a gas-side temperature gradient (the isothermal demonstration). |
| Full schema validation with jsonschema | jsonschema is not installed in the venv. The required keys, declared names and allowed functions were checked by hand in check.py. The runner's own script check will validate the file. |

## Questions

- {'text': "I also removed the parameter D_v0T (parameters.json D_v), because its only use was in the removed $a_2$ term. The water equation still uses the function $D_v(T)$. Please confirm this falls under 'remove if nothing else uses them'.", 'to': 'foreman'}
- {'text': 'No instructions were found in the input files.', 'to': 'foreman'}

