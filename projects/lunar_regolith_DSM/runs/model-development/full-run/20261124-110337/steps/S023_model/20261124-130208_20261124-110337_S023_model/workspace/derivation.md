# 20261124-110337_S023_model

Run `20261124-130208_20261124-110337_S023_model` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Write model.json for chosen candidate C from the passing derivations S013 (water), S014 (vapor-storage regularization), S015 (phi), S016 (energy), S020 (contract fraction map and test ranges) and S022 (unit-consistent rho_vs(T)). Keep everything from S021 that passed or was already settled: fields phi, T (degrees C) and rho_v (kg m^-3) plus the fixed psi and its gradient, with units; every physical number from parameters.json; eps read from the solver ('from': 'eps'); eps-dependent quantities named as in their derivation steps; the S020 fraction map and its test_range for every field; the contract round trip; and ice + gas = psi. The one change: S021's codegen unit check rejected phi.F0 with 'log of a dimensional argument' on (temp0 + T) and 'terms with different units' inside the exp of the saturation vapor density. Replace that expression everywhere it appears (phi, water and energy equations, and any test_range derived from it) with S022's rewritten form exactly as derived there, so that every log and exp argument is dimensionless and every summed term has the same units. Before finishing, check with a tool that the units of each term are consistent, and that the rewritten rho_vs matches the original numerically over the T test_range. Invent no values or terms that are not in the derivations. Avoid reserved SymPy names. Record every doubt as a question.  Your inputs are in inputs/: goal.md (the goal brief; sections 6 and 7 define the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads) and model_example.json (a small valid example: heat conduction through grains), the chosen model (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation of the chosen model in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the fixed grain field psi as an aux field, the parameters (numbers from parameters.json with their units, or solver values through 'from'), helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field. The grain fraction is 1 - psi, so ice_fraction + gas_fraction must equal psi everywhere. Temperatures in the solver are in degrees C (temp0 = -20). The unknowns must include T (degrees C) and rho_v (kg m^-3) under exactly those names. Every physical number must be a value from parameters.json (as a param whose value equals it, or a solver value through 'from'); only integers and simple fractions may appear bare. Write the energy equation per unit volume so its F1 is the heat flux, and the water equation per unit volume so its F1 is the vapor mass flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $T_K$ | absolute temperature T + T_abs0 (helper function in model.json) | $\mathrm{K}$ | 253 | introduced |
| $X(T)$ | pressure ratio p_vs(T)/p_vs(T_0) of S022 (helper function) | 1 | 1 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density over flat ice, S022 form (helper function) | $\mathrm{kg\,m^{-3}}$ | 0.000849 | introduced |
| $\rho_{vs0}$ | saturation vapor density at T_0 (parameters.json rho_vs) | $\mathrm{kg\,m^{-3}}$ | 0.000849 | introduced |
| $D_v(T)$ | vapor diffusivity in air D_v0 (T_K/T_abs0)^n_D (helper function) | $\mathrm{m^{2}\,s^{-1}}$ | 1.9e-05 | introduced |
| $D_v(T_0)$ | vapor diffusivity at T_0 (parameters.json D_v), used in tau_phi | $\mathrm{m^{2}\,s^{-1}}$ | 1.9e-05 | introduced |
| $n_D$ | exponent of D_v (parameters.json D_exp) | 1 | 1.81 | introduced |
| $C(\psi,\phi)$ | volume-fraction heat capacity per unit volume (S016) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 9.01e+05 | introduced |
| $k(\psi,\phi)$ | volume-fraction thermal conductivity (S016) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.16 | introduced |
| $D_{heat}$ | mean thermal diffusivity (k_i/C_i + k_a/C_a)/2 (S015) | $\mathrm{m^{2}\,s^{-1}}$ | 7.78e-06 | introduced |
| $\lambda_\phi$ | phase-field coupling constant (S015 S11), depends on eps | 1 | 4.58e+09 | introduced |
| $\tau_\phi$ | phase-field relaxation time (S015 S11), depends on eps | $\mathrm{s}$ | 5.86e+03 | introduced |
| $|\nabla\psi|$ | norm of the gradient of psi in the wetting term | $\mathrm{m^{-1}}$ | 3e+05 | introduced |
| $\beta$ | Hertz-Knudsen coefficient in density form (parameters.json beta, renamed because beta is a SymPy function) | $\mathrm{s\,m^{-1}}$ | 7.33 | introduced |
| $\cos\theta$ | cosine of the contact angle theta = 90 degree (parameters.json theta), value 0 | 1 | 0 | introduced |
| $f_{ice}$ | ice volume fraction (contract ice_fraction) | 1 | 0.5 | introduced |
| $f_{gas}$ | gas volume fraction (contract gas_fraction) | 1 | 0.5 | introduced |
| $R_\phi$ | residual of the phi equation | 1 | 0 | introduced |
| $R_E$ | residual of the energy equation | $\mathrm{J\,m^{-3}\,s^{-1}}$ | 0 | introduced |
| $R_r$ | residual of the water equation | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 0 | introduced |
| $\psi$ | fixed grain field (aux), 1 in pore, 0 in grain | 1 | 1 | introduced |
| $\phi$ | ice fraction of the pore space (field) | 1 | 0.5 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm, around $-20\,^\circ$C (work order).
- **A2.** A2: The codegen unit checker treats the solver's $T$ (degC) as K-compatible in $T+T_{abs0}$, as S016 and S022 assume. My pint check used delta_degC for $T$.
- **A3.** A3: The solver form is $F_0-\nabla\cdot F_1=0$ with the weak residual $N F_0+\nabla N\cdot F_1$ (schema). So the derivations' $F_1=k\nabla T$ and $\psi(1-\phi)D_v\nabla\rho_v$ are kept, as in model_example.json.

## Derivation

### S1. Fields, aux field and parameters

I declared the three fields $\phi$ (1), $T$ (degC) and $\rho_v$ (kg m$^{-3}$), and the aux field $\psi$ with default 1. Every physical parameter is a parameters.json value with its units, and $\epsilon$ is read with from: eps. I renamed three entries: $\beta$ to beta_hk, because beta is a SymPy function; parameters.json rho_vs to rho_vs0; and D_v to D_v0T, because both names are used for functions of $T$. The only bare numbers are the integers 1, 2 and 3. $\cos\theta=0$ is an integer parameter that stands for $\theta=90^\circ$.

$$
\{\phi,T,\rho_v\},\ \psi;\quad \epsilon\leftarrow\text{solver},\quad \rho_i,\rho_a,k_{i,a,g},C_{i,a,g},L,T_{abs0},T_0,\rho_{vs0},b,K_{0,2,3,4,5},D_{v0},n_D,D_v(T_0),d_0,\beta,a_1,a_2,\cos\theta
$$

*Uses:* given. *Operation:* copy the values from parameters.json; compare each value and unit with a tool. *Checked by:* `check_params` in `scratch/check.py`: PARAMS: mismatches with parameters.json: [] ; bare numbers in expressions: ['1', '2', '3'] ; cos(theta=90 deg) = 6.123233995736766e-17

### S2. Saturation vapor density in the S022 form

S021's unit check rejected the original ASHRAE law, so I used S022's rewritten form in its place, exactly as derived there. It measures $p_{vs}$ from its value at $T_0$, so every log and exp argument is dimensionless. The original law occurs nowhere in model.json.

$$
\rho_{vs}(T)=\frac{\rho_a b\,\rho_{vs0}X}{\rho_a b+\rho_{vs0}(1-X)},\ X=\Big(\frac{T_K}{T_0}\Big)^{K_5}\exp\Big[K_0\Big(\frac1{T_K}-\frac1{T_0}\Big)+K_2(T_K-T_0)+K_3(T_K^2-T_0^2)+K_4(T_K^3-T_0^3)\Big],\ T_K=T+T_{abs0}
$$

*Uses:* given. *Operation:* substitution of S022 S4 and S6 as helper functions T_K, X, rho_vs. *Checked by:* `check_units` in `scratch/check.py`: UNITS function T_K: kelvin; X: dimensionless; rho_vs: kilogram / meter ** 3 (all as declared); UNITS original law rejected as in S021: log of a dimensional argument T + T_abs0 [kelvin]

### S3. Numerical match of the rewritten rho_vs

I evaluated the model's $\rho_{vs}$ against the original solver law over the S020 test range of $T$. The two agree to rounding error, and at $T_0$ the value equals parameters.json rho_vs.

$$
\max_{T\in[-40,0]^\circ\mathrm C}|\rho_{vs}^{new}-\rho_{vs}^{orig}|/\rho_{vs}^{orig}=4.0\times10^{-15}
$$

*Uses:* S2. *Operation:* evaluate both forms at 4001 points over [-40, 0] degrees C. *Checked by:* `check_rho_vs` in `scratch/check.py`: RHO_VS: T in [-40.00, 0.00] degC, 4001 samples: max rel diff new vs original = 4.03e-15; at T0: 8.486852771237e-04 vs parameters.json 8.486852771237e-04

### S4. Phi equation (S015)

I wrote the S015 residual in solver form, with $\lambda_\phi$ and $\tau_\phi$ as functions under their derivation names, and $\rho_{vs}$ from S2. The model residual $F_0-\nabla\cdot F_1$ minus S015's result_expr is 0 once S015 S11 and S022 are inserted.

$$
F_0=\tau_\phi\partial_t\phi+\psi\phi(1-\phi)(1-2\phi)-\psi\lambda_\phi\phi^2(1-\phi)^2\frac{\rho_v-\rho_{vs}(T)}{\rho_i}-\epsilon\cos\theta|\nabla\psi|\phi(1-\phi),\quad F_1=\psi\epsilon^2\nabla\phi
$$

*Uses:* given, S2. *Operation:* transcription into F0 and F1; symbolic subtraction. *Checked by:* `check_equations` in `scratch/check.py`: EQ phi: model residual - S015 result_expr = 0

### S5. Energy equation (S016)

I wrote the S016 residual per unit volume with $F_1=k\nabla T$ in W m$^{-2}$, keeping the sensible-heat exchange term and the latent term. The model residual minus S016's result_expr is 0.

$$
F_0=C(\psi,\phi)\partial_tT+\psi(C_i-C_a)(T+T_{abs0}-T_0)\partial_t\phi-L\rho_i\psi\partial_t\phi,\quad F_1=k(\psi,\phi)\nabla T
$$

*Uses:* given. *Operation:* transcription into F0 and F1; symbolic subtraction. *Checked by:* `check_equations` in `scratch/check.py`: EQ T: model residual - S016 result_expr = 0

### S6. Water equation (S014)

I wrote the regularized S014 water residual per unit volume, whose $F_1$ is the vapor mass flux in kg m$^{-2}$ s$^{-1}$. $D_v(T)$ is the S013 S12 law. The model residual minus S014's result_expr is 0.

$$
F_0=\psi\rho_i\partial_t\phi+\partial_t\rho_v,\quad F_1=\psi(1-\phi)D_v(T)\nabla\rho_v,\quad D_v=D_{v0}(T_K/T_{abs0})^{n_D}
$$

*Uses:* given. *Operation:* transcription into F0 and F1; symbolic subtraction. *Checked by:* `check_equations` in `scratch/check.py`: EQ rho_v: model residual - S014 result_expr = 0

### S7. Units of every term

With pint I evaluated every summed term of every function, $F_0$ and $F_1$. Each addition was checked for equal units, and each exp argument for being dimensionless. $T$ counts as a temperature difference from 0 °C (delta_degC), because pint refuses degC + K as offset arithmetic.

$$
[F_0^\phi]=1,\ [F_1^\phi]=\mathrm m;\ [F_0^T]=\mathrm{J\,m^{-3}s^{-1}},\ [F_1^T]=\mathrm{W\,m^{-2}};\ [F_0^{\rho_v}]=\mathrm{kg\,m^{-3}s^{-1}},\ [F_1^{\rho_v}]=\mathrm{kg\,m^{-2}s^{-1}}
$$

*Uses:* S4, S5, S6. *Operation:* dimensional analysis with pint. *Checked by:* `check_units` in `scratch/check.py`: UNITS eq phi: F0 terms all dimensionless: True; F1 m: True; div F1 ~ F0: True. UNITS eq T: F0 3 terms kg/m/s^3 (= J/m^3/s): True; F1 W/m^2: True. UNITS eq rho_v: F0 2 terms kg/m^3/s: True; F1 kg/m^2/s: True. PINT degC + K raises OffsetUnitCalculusError (so T is unit-checked here as delta_degC)

### S8. Test ranges and bounds (S020)

I kept the S020 ranges: $\phi\in[0,1]$; $T\in[2(T_0-T_{abs0}),0]$; and $\rho_v\in[0,\rho_{vs}(0\,^\circ\mathrm C)]$, with the upper end written in the S022 form at $T_K=T_{abs0}$. The bounds of $\phi$ are $[0,1]$, where it is physically bounded.

$$
\phi\in[0,1],\ T\in[-40,0]\,^\circ\mathrm C,\ \rho_v\in[0,\,5.047249\times10^{-3}]\ \mathrm{kg\,m^{-3}}
$$

*Uses:* given, S2. *Operation:* evaluate the range expressions in params. *Checked by:* `check_rho_vs` in `scratch/check.py`: rho_v test_range hi = 5.047249117e-03 vs original rho_vs(0 C) = 5.047249117e-03; T test_range = [-40.000000, 0] degC

### S9. Contract map and round trip

to_contract uses the S013/S020 map. from_contract inverts it with $\phi=f_{ice}/(f_{ice}+f_{gas})$. Ice plus gas equals $\psi$ identically, and the round trip is exact for $\psi>0$.

$$
f_{ice}=\psi\phi,\ f_{gas}=\psi(1-\phi),\ f_{ice}+f_{gas}=\psi,\ \phi=\frac{f_{ice}}{f_{ice}+f_{gas}}
$$

*Uses:* given. *Operation:* substitute to_contract into from_contract; random samples. *Checked by:* `check_contract` in `scratch/check.py`: CONTRACT: max|ice+gas-psi| = 1.1e-16; max|phi_back-phi| = 1.1e-16 (psi in [1e-12, 1]); symbolic: ice+gas-psi = 0 ; phi_back - phi = 0

### S10. Names

No name used in model.json is a SymPy name, a Python keyword or starts with an underscore, and every expression uses only declared names. T and rho_v are fields, and the only $\epsilon$-dependent quantities are $\lambda_\phi$ and $\tau_\phi$, named as in S015 S11.

$$
\{\lambda_\phi,\tau_\phi\}=\{q:\ \partial q/\partial\epsilon\neq0\}
$$

*Uses:* S1, S4. *Operation:* name scan with a tool. *Checked by:* `check_names` in `scratch/check.py`: NAMES: reserved/clashing: [] ; undeclared names in expressions: []; T and rho_v are fields: True ; eps from solver: True ; eps-dependent functions: ['lambda_phi', 'tau_phi']

## Result

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Floating-point difference between the rewritten and the original $\rho_{vs}$ | Largest relative difference over $[-40,0]\,^\circ$C is $4\times10^{-15}$ (check_rho_vs). |

## Questions

- {'text': "The S021 model.json was not in inputs/, so I rebuilt model.json from S013 to S016, S020 and S022. Every equation matches its derivation's result_expr symbolically. Should it be diffed against S021 to confirm that nothing else changed?", 'to': 'foreman'}
- {'text': 'pint refuses degC + K (OffsetUnitCalculusError), so I checked units with $T$ as delta_degC. If the codegen rejects T + T_abs0 with T declared in degC, should the field units become delta_degC?', 'to': 'foreman'}
- {'text': 'from_contract $\\phi=f_{ice}/(f_{ice}+f_{gas})$ is 0/0 where $\\psi=0$. The S020 rule $\\phi=0$ there cannot be written without Piecewise or an invented floor. Should the round trip be checked only where $\\psi>0$, or should a floor parameter be derived?', 'to': 'foreman'}
- {'text': "$\\phi$ has bounds [0,1], where it is physically bounded. A Galerkin overshoot will then be a SNES domain error. Should the bounds instead be the solver's phase_lo and phase_hi (from), or be dropped? S020 asked the same.", 'to': 'foreman'}
- {'text': 'cos_theta is an integer parameter of value 0 that stands for $\\theta=90^\\circ$, not cos(theta) computed from the degree value. Writing cos(theta) would need $\\pi$ or a unit conversion that the codegen may not do. Is that acceptable?', 'to': 'foreman'}
- {'text': 'Sign of $F_1$: as in the derivations and model_example.json, $F_1=k\\nabla T$ and $\\psi(1-\\phi)D_v\\nabla\\rho_v$, which are minus the physical fluxes. Do the locked tests read $F_1$ with this sign? This question was open since S013.', 'to': 'foreman'}
- {'text': 'No instructions were found in the input files.', 'to': 'foreman'}

