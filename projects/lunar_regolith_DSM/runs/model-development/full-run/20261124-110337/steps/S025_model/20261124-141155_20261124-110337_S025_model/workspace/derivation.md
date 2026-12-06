# 20261124-110337_S025_model

Run `20261124-141155_20261124-110337_S025_model` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Rewrite model.json for chosen candidate C exactly as in S024 and keep everything that passed. That means: fields phi, T (degrees C) and rho_v (kg m^-3), plus the fixed psi and its gradient; physical numbers from parameters.json; eps from the solver; eps-dependent names as in the derivations; the S020 fraction map; S022's rho_vs(T); numeric or solver-parameter test_range entries; the round trip; and ice + gas = psi. Make one change. S024 failed only at 'contract maps finite inside and at the edge of a grain'. At psi = 0, the field-from-contract map raised ZeroDivisionError for ice shares 0, 0.5 and 1. The maps passed at psi = 1e-12, 1e-6 and 1e-3. The suspect is the map that recovers phi from the ice fraction and psi. Brief section 6: a field with no meaning inside a grain states its value there with 'grain_value', used only where psi = 0. Add 'grain_value' to every field whose map divides by psi, in the format of model_format.schema.json. Take the value from that field's test_range or a solver parameter (for example phase_lo). Invent no new number. State why it has no physical effect, and confirm that no equation changes. Change nothing else. Before finishing, check with a tool that every map is finite at psi = 0, 1e-12, 1e-6, 1e-3 and 1 for ice shares 0, 0.5 and 1, and that the round trip still holds where psi > 0. Avoid reserved SymPy names. Record every doubt as a question.  Your inputs are in inputs/: goal.md (the goal brief; sections 6 and 7 define the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads) and model_example.json (a small valid example: heat conduction through grains), the chosen model (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation of the chosen model in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the fixed grain field psi as an aux field, the parameters (numbers from parameters.json with their units, or solver values through 'from'), helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field. The grain fraction is 1 - psi, so ice_fraction + gas_fraction must equal psi everywhere. Inside a grain (psi = 0) a field may have no meaning, and a map such as ice_fraction/psi is 0/0 there: give such a field a 'grain_value' (its value where psi = 0, e.g. "0"), which from_contract uses at psi = 0 and nowhere else; every contract map must give finite values at psi = 0. Temperatures in the solver are in degrees C (temp0 = -20). The unknowns must include T (degrees C) and rho_v (kg m^-3) under exactly those names. Every physical number must be a value from parameters.json (as a param whose value equals it, or a solver value through 'from'); only integers and simple fractions may appear bare. Write the energy equation per unit volume so its F1 is the heat flux, and the water equation per unit volume so its F1 is the vapor mass flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $\phi$ | ice fraction of the pore space (field phi); ice volume fraction is \psi\phi | 1 | 0.5 | introduced |
| $\psi$ | fixed grain field (aux psi), 1 in pore, 0 in grain | 1 | 1 | introduced |
| $T$ | temperature field, degrees C (solver unit) | $\mathrm{degC}$ | -20 | introduced |
| $\rho_v$ | vapor density field | $\mathrm{kg\,m^{-3}}$ | 0.000849 | introduced |
| $f_{ice}$ | contract ice volume fraction (ice_fraction) | 1 | 0.5 | introduced |
| $f_{gas}$ | contract gas volume fraction (gas_fraction) | 1 | 0.5 | introduced |
| $s$ | ice share of the pore space used in the finiteness test, f_ice = s psi, f_gas = (1-s) psi | 1 | 0.5 | introduced |
| $\phi_g$ | grain_value of phi, its value where psi = 0 exactly | 1 | 0 | introduced |
| $R_\phi$ | phi residual F0 - div F1 (S015) | 1 | 0 | introduced |
| $R_E$ | energy residual (S016) | $\mathrm{J\,m^{-3}\,s^{-1}}$ | 0 | introduced |
| $R_r$ | water residual (S014) | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 0 | introduced |
| $\tau_\phi$ | phase-field relaxation time (S015 S11), function in model.json | $\mathrm{s}$ | 5.86e+03 | introduced |
| $\lambda_\phi$ | phase-field coupling constant (S015 S11), function in model.json | 1 | 4.58e+09 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density over flat ice (S022), function in model.json | $\mathrm{kg\,m^{-3}}$ | 0.000849 | introduced |
| $D_v(T)$ | vapor diffusivity in air (S013 S12), function in model.json | $\mathrm{m^{2}\,s^{-1}}$ | 1.9e-05 | introduced |
| $C(\psi,\phi)$ | volume-fraction heat capacity (S016 S1) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 9.01e+05 | introduced |
| $k(\psi,\phi)$ | volume-fraction conductivity (S016 S2) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.16 | introduced |
| $C_g$ | grain heat capacity per volume (parameters.json) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 2.44e+06 | introduced |
| $k_g$ | grain conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.7 | introduced |
| $\phi_{lo}^{solver}$ | solver lower phase bound (from: phase_lo), used as the lower bound of phi | 1 | 0 | introduced |
| $\phi_{hi}^{solver}$ | solver upper phase bound (from: phase_hi), used as the upper bound of phi | 1 | 1 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm, around $-20\,^\circ$C (work order). The passing derivations S014, S015, S016, S020 and S022 are taken as given.
- **A2.** A2: The S024 model.json is not in inputs/. Its content is assumed to be the transcription of those derivations shown in S1. Any S024 choice that the derivations do not fix (model name, parameter names such as beta_dens, D_vT0 and theta, $\phi$ bounds, the form of $\cos\theta$) is my reconstruction.
- **A3.** A3: In unit checks, the solver field $T$ ($^\circ$C) counts as a difference from $0\,^\circ$C, so $T+T_{abs0}$ is in K (S022 A3).

## Derivation

### S1. Rebuild the S024 model content

The S024 model.json was not passed in inputs/, so I rebuilt it from the passing derivations. I kept fields $\phi$, $T$ (degC) and $\rho_v$; aux $\psi$; physical numbers from parameters.json; $\epsilon$, phase_lo and phase_hi from the solver; $\lambda_\phi$, $\tau_\phi$ under their S015 names; the S020 map and test ranges; and $\rho_{vs}(T)$ from S022. Every valued parameter equals its parameters.json entry. $\beta$ is renamed beta_dens because beta is a SymPy function.

$$
f_{ice}=\psi\phi,\quad f_{gas}=\psi(1-\phi),\quad f_{ice}+f_{gas}=\psi
$$

*Uses:* given, A1. *Operation:* transcription of S014, S015, S016, S020 and S022 into the model_format schema. *Checked by:* `check_params` in `scratch/check.py`: PARAMS: 26 valued params, all equal to parameters.json: True; from-solver: ['eps', 'phase_lo', 'phase_hi']; bare numbers in functions and equations: ['1', '180', '2', '3', '3.141592653589793']; NAMES: 44 names; clashes with SymPy namespace: []; undeclared tokens: []; MAP ice+gas-psi = 0

### S2. Equations equal the derivation results

I form $F_0-\nabla\cdot F_1$ for each model equation in 3D with SymPy and subtract the result_expr of the derivation that produced it. $\rho_{vs}$, $D_v$, $\lambda_\phi$, $\tau_\phi$ and $\cos\theta$ stay symbolic here. All three differences are zero, so no equation changed.

$$
R_\phi^{model}-R_\phi^{S015}=0,\quad R_E^{model}-R_E^{S016}=0,\quad R_r^{model}-R_r^{S014}=0
$$

*Uses:* S1, given. *Operation:* symbolic subtraction of the derivation residuals. *Checked by:* `check_equations` in `scratch/check.py`: EQ phi: model residual - S015 result_expr = 0; EQ T: model residual - S016 result_expr = 0; EQ rho_v: model residual - S014 result_expr = 0

### S3. Helper functions equal the derivations

The model's $\rho_{vs}$, $D_v$, $\lambda_\phi$ and $\tau_\phi$ are compared with S022, S013 S12 and S015 S11. They are identical, and at $-20\,^\circ$C $\rho_{vs}$ reproduces parameters.json.

$$
\rho_{vs}(-20\,^\circ\mathrm C)=8.4868527712\times10^{-4}\ \mathrm{kg\,m^{-3}},\quad \lambda_\phi=4.578\times10^{9},\quad \tau_\phi=5.860\times10^{3}\ \mathrm s
$$

*Uses:* S1. *Operation:* symbolic subtraction; numerical evaluation. *Checked by:* `check_functions` in `scratch/check.py`: FUNC rho_vs - S022: 0; D_v - S013 S12: 0; lambda_phi - S015 S11: 0 ; tau_phi - S015 S11: 0; rho_vs(-20 C) = 8.4868527712e-04 (parameters.json 8.4868527712e-04); rho_vs(0 C) = 5.0472491172e-03 (rho_v test_range hi 5.0472491170e-03); lambda_phi = 4.5781e+09, tau_phi = 5.8604e+03 s; cos_theta = 6.123e-17

### S4. Units of every term

Every additive term of every $F_0$, and every $F_1$, is evaluated with pint. $T$ counts as a temperature difference from $0\,^\circ$C (S022 A3). The energy $F_1$ is in W m$^{-2}$ and the water $F_1$ in kg m$^{-2}$ s$^{-1}$, as the brief requires.

$$
[F_0^\phi]=1,\ [F_1^\phi]=\mathrm m;\quad [F_0^T]=\mathrm{J\,m^{-3}s^{-1}},\ [F_1^T]=\mathrm{W\,m^{-2}};\quad [F_0^{\rho_v}]=\mathrm{kg\,m^{-3}s^{-1}},\ [F_1^{\rho_v}]=\mathrm{kg\,m^{-2}s^{-1}}
$$

*Uses:* S1. *Operation:* dimensional analysis with pint. *Checked by:* `check_units` in `scratch/check.py`: UNITS phi: 4 F0 terms all -> dimensionless ; F1 -> meter ; div F1 -> dimensionless; UNITS T: 3 F0 terms all -> joule / meter ** 3 / second ; F1 -> watt / meter ** 2; UNITS rho_v: 2 F0 terms all -> kilogram / meter ** 3 / second ; F1 -> kilogram / meter ** 2 / second

### S5. Locate the map that fails at psi = 0

For each from_contract map I check whether $\psi$ is in its denominator. Only $\phi=f_{ice}/\psi$ is. Evaluated at $\psi=0$, $f_{ice}=0$ without a grain value, it raises ZeroDivisionError, which reproduces the S024 failure. The maps for $T$ and $\rho_v$ are the identity.

$$
\phi=\frac{f_{ice}}{\psi}\ \xrightarrow{\ \psi=0\ }\ \frac{0}{0}
$$

*Uses:* S1. *Operation:* denominator test of each from_contract map; evaluation at psi = 0. *Checked by:* `check_contract` in `scratch/check.py`: MAP from_contract phi = ice_fraction/psi : divides by psi = True; T = T : False; rho_v = rho_v : False; MAP raw pore map at psi=0 (without grain_value): ZeroDivisionError (float division by zero)

### S6. Add grain_value to phi

Following brief section 6 and the schema field grain_value, $\phi$ gets $\phi_g=0$, which from_contract uses only where $\psi=0$ exactly. The value is the lower end of the $\phi$ test_range [0, 1], so no new number is invented. It is also the grain value S015 A4 and S020 S6 already prescribed. No other field divides by $\psi$, so none gets a grain_value.

$$
\phi=\begin{cases}f_{ice}/\psi, & \psi>0\\ \phi_g=0, & \psi=0\end{cases}
$$

*Uses:* S5, given. *Operation:* definition: piecewise from_contract for phi. *Checked by:* `check_contract` in `scratch/check.py`: MAP from_contract phi = ice_fraction/psi : divides by psi = True, grain_value given = True

### S7. Why grain_value has no physical effect

Set $\psi=0$ and $\nabla\psi=0$ (grain interior) in all three equations. The energy and water rows then contain no $\phi$ at all. The $\phi$ row reduces to $\tau_\phi\partial_t\phi$, so in the grain $\phi$ is a stored ghost that keeps its initial value. The contract gives $f_{ice}=f_{gas}=0$ there for any $\phi$. So the value only sets the initial ghost, and no equation changes.

$$
R_\phi\big|_{\psi=0}=\tau_\phi\partial_t\phi,\quad R_E\big|_{\psi=0}=C_g\partial_tT-\nabla\cdot(k_g\nabla T),\quad R_r\big|_{\psi=0}=\partial_t\rho_v,\quad f_{ice}=f_{gas}=0
$$

*Uses:* S2, S6. *Operation:* substitute psi = 0, grad psi = 0 into every F0, F1 and to_contract map. *Checked by:* `check_grain` in `scratch/check.py`: GRAIN phi at psi=0: F0 = tau_phi*phi_t (written out), F1 = [0,0,0], phi-dependence: ['phi_t']; GRAIN T at psi=0: F0 = C_g*T_t ; F1 = k_g grad T ; phi-dependence: []; GRAIN rho_v at psi=0: F0 = rho_v_t ; F1 = [0,0,0] ; phi-dependence: []; MAP to_contract at psi=0, phi in {0,0.5,1}: ice_fraction 0.0, gas_fraction 0.0

### S8. Every map finite on the required grid

Evaluate from_contract and then to_contract at $\psi\in\{0,10^{-12},10^{-6},10^{-3},1\}$ with ice shares $s\in\{0,0.5,1\}$, where $f_{ice}=s\psi$ and $f_{gas}=(1-s)\psi$. Every value is finite, and the contract comes back exactly, including at $\psi=0$.

$$
\forall\,\psi\in\{0,10^{-12},10^{-6},10^{-3},1\},\ s\in\{0,\tfrac12,1\}:\ \phi,\,T,\,\rho_v,\,f_{ice},\,f_{gas}\ \text{finite}
$$

*Uses:* S6. *Operation:* numerical evaluation on the 5 x 3 grid. *Checked by:* `check_contract` in `scratch/check.py`: MAP finite at psi in {0,1e-12,1e-6,1e-3,1} x share {0,0.5,1}: True; psi=0 s=0,0.5,1 -> phi=0 err=0; psi=1e-12 s=0.5 -> phi=0.5 err=0; ... psi=1 s=1 -> phi=1 err=0

### S9. Round trip still holds where psi > 0

For 20000 random states with $\psi>0$ (including $10^{-12}$), the maps fields to contract to fields and contract to fields to contract both come back to rounding error. The grain_value is never used there, so the round trip is unchanged.

$$
\phi\to(\psi\phi,\psi(1-\phi))\to\frac{\psi\phi}{\psi}=\phi\quad(\psi>0)
$$

*Uses:* S6, S1. *Operation:* numerical round trip on random states. *Checked by:* `check_contract` in `scratch/check.py`: MAP round trip (psi>0, 20000 random): max rel err fields->contract->fields = 1.11e-16 ; contract->fields->contract = 1.11e-16

## Result

$$
\phi\big|_{\psi=0}=0\ (\text{grain\_value}),\qquad \phi=\frac{f_{ice}}{\psi}\ (\psi>0),\qquad f_{ice}=\psi\phi,\ f_{gas}=\psi(1-\phi)
$$

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Effect of the grain-node $\phi$ value in elements that straddle the grain surface (discrete) | In the continuous equations, $\phi$ at $\psi=0$ affects nothing but its own ghost storage (S7). On a mesh, a node with $\psi=0$ next to one with $\psi>0$ shares element quadrature points where $\psi>0$. Its initial $\phi$ therefore enters, weighted by $\psi$, within about one element of the surface. The value 0 is the one S015 A4 already prescribed for the initial state, so this is unchanged from the derivations. |
| Rounding of the $\rho_v$ test_range upper end | 5.047249117e-3 against the computed 5.0472491172e-3, a relative difference of $4\times10^{-11}$. It is a test sampling range, not a model value. |
| $\cos\theta$ evaluated as $\cos(90\cdot3.141592653589793/180)$ | Gives $6.1\times10^{-17}$ instead of 0. The wetting term is then about $10^{-16}$ of the other $\phi$ terms. |

## Questions

- {'text': "The S024 model.json was not passed to me, so I rebuilt model.json from the passing derivations (S014, S015, S016, S020, S022) and parameters.json, and changed only the $\\phi$ grain_value. Its equations match the derivations exactly (check_equations), but choices that the derivations leave open may differ from S024: parameter names (beta_dens, D_vT0, theta), the $\\phi$ bounds [phase_lo, phase_hi], and the form of $\\cos\\theta$. Should this file be diffed against S024's before codegen?", 'to': 'foreman'}
- {'text': 'grain_value for $\\phi$ is 0, the lower end of its test_range and the grain value of S015 A4 and S020 S6. The work order also suggests phase_lo. Since $f_{ice}=\\psi\\phi$ is 0 at $\\psi=0$ for any value, either has no physical effect. Is 0 acceptable?', 'to': 'foreman'}
- {'text': '$\\cos\\theta$ is written as cos(theta*3.141592653589793/180), with theta = 90 degree from parameters.json. The literal $\\pi$ is a mathematical constant, not a physical number, but it is not an integer or a simple fraction. Is that accepted, or did S024 write $\\cos\\theta$ differently (for example as a param)?', 'to': 'foreman'}
- {'text': 'The $\\phi$ bounds are [phase_lo, phase_hi] from the solver, whose values are not in my inputs (still open from S020). The test_range is [0, 1]. If phase_lo > 0 or phase_hi < 1, the random test states would leave the bounds. Please confirm their values.', 'to': 'foreman'}
- {'text': "jsonschema is not installed in my environment, so I could not validate model.json against model_format.schema.json with a tool. I followed the schema by hand (grain_value is a number, test_range has 2 numbers, params use value or from). The runner's schema check is the authority.", 'to': 'foreman'}
- {'text': 'Still open from S013 and S016: $F_1$ is $+k\\nabla T$ and $+\\psi(1-\\phi)D_v\\nabla\\rho_v$, which is minus the physical fluxes, as the solver form $F_0-\\nabla\\cdot F_1$ with $F_0=\\partial_t(\\text{density})$ requires. I kept that unchanged, as in S024.', 'to': 'foreman'}
- {'text': 'No instructions were found in the input files.', 'to': 'foreman'}

