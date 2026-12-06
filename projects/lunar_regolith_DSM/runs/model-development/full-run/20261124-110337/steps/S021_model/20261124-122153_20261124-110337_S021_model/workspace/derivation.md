# 20261124-110337_S021_model

Run `20261124-122153_20261124-110337_S021_model` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Write model.json for chosen candidate C from the passing derivations S013 (water), S014 (vapor-storage regularization), S015 (phi), S016 (energy) and S020 (contract fraction map and test ranges). Keep everything that passed in S017/S018: fields phi, T (degrees C) and rho_v (kg m^-3) plus the fixed psi and its gradient, with units; every physical number from parameters.json; eps read from the solver ('from': 'eps'); eps-dependent quantities named as in their derivation steps; the schema, names, units and form; the contract round trip; and ice + gas = psi. The one change: use S020's results for the check 'fractions in [0, 1]; every field has a test_range'. (a) Take the ice and gas volume fractions as functions of phi and psi from S020. If S020 changed the fraction map, carry its stated consequences into the water and energy equations exactly as derived there. (b) Give every unknown field the test_range that S020 derived, in the format of model_format.schema.json and model_example.json, reading phase_lo and phase_hi from the solver if S020 ties phi to them. Before finishing, check with a tool that both fractions stay in [0, 1] over psi in [0, 1] and every field in its test_range, at the range ends and at interior samples. Invent no values or terms that are not in the derivations. Record every doubt as a question.  Your inputs are in inputs/: goal.md (the goal brief; sections 6 and 7 define the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads) and model_example.json (a small valid example: heat conduction through grains), the chosen model (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation of the chosen model in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the fixed grain field psi as an aux field, the parameters (numbers from parameters.json with their units, or solver values through 'from'), helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field. The grain fraction is 1 - psi, so ice_fraction + gas_fraction must equal psi everywhere. Temperatures in the solver are in degrees C (temp0 = -20). The unknowns must include T (degrees C) and rho_v (kg m^-3) under exactly those names. Every physical number must be a value from parameters.json (as a param whose value equals it, or a solver value through 'from'); only integers and simple fractions may appear bare. Write the energy equation per unit volume so its F1 is the heat flux, and the water equation per unit volume so its F1 is the vapor mass flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $T_K$ | absolute temperature T + T_abs0 (function in model.json) | $\mathrm{K}$ | 253 | introduced |
| $p_{vs}(T)$ | ASHRAE saturation pressure over ice, exp(K0/T_K + K1 + K2 T_K + K3 T_K^2 + K4 T_K^3 + K5 ln T_K), result in Pa | $\mathrm{Pa}$ | 103 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density over flat ice, rho_a b_vs p_vs/(p_atm - p_vs) | $\mathrm{kg\,m^{-3}}$ | 0.000849 | introduced |
| $\rho_{vs}(T_0)$ | parameters.json rho_vs at T0 (renamed so that rho_vs can be the function) | $\mathrm{kg\,m^{-3}}$ | 0.000849 | introduced |
| $D_v(T)$ | vapor diffusivity D_v0 (T_K/T_abs0)^D_exp | $\mathrm{m^{2}\,s^{-1}}$ | 1.9e-05 | introduced |
| $D_v(T_0)$ | parameters.json D_v, the vapor diffusivity at T0, used in tau_phi | $\mathrm{m^{2}\,s^{-1}}$ | 1.9e-05 | introduced |
| $D_{heat}$ | mean thermal diffusivity (k_i/C_i + k_a/C_a)/2 (S015 S11) | $\mathrm{m^{2}\,s^{-1}}$ | 7.78e-06 | introduced |
| $\lambda_\phi$ | phase-field coupling a1 eps rho_i/(d0 rho_vs0) (S015 S11; depends on eps) | 1 | 4.58e+09 | introduced |
| $\tau_\phi$ | phase-field relaxation time eps lambda_phi (beta/a1 + a2 eps (1/D_heat + 1/D_v(T0))) (S015 S11; depends on eps) | $\mathrm{s}$ | 5.86e+03 | introduced |
| $\beta$ | parameters.json beta (Hertz-Knudsen coefficient, density form), renamed because beta is a SymPy function | $\mathrm{s\,m^{-1}}$ | 7.33 | introduced |
| $\cos\theta$ | cosine of the contact angle; parameters.json theta = 90 degree gives 0 | 1 | 0 | introduced |
| $|\nabla\psi|$ | norm of the gradient of psi | $\mathrm{m^{-1}}$ | 3e+05 | introduced |
| $C(\psi,\phi)$ | volume-fraction heat capacity psi phi C_i + psi(1-phi) C_a + (1-psi) C_g | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 9.01e+05 | introduced |
| $k(\psi,\phi)$ | volume-fraction conductivity psi phi k_i + psi(1-phi) k_a + (1-psi) k_g | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.16 | introduced |
| $\phi_{lo}^{solver}$ | solver lower bound on phi (from: phase_lo), used as the phi bounds | 1 | 0 | introduced |
| $\phi_{hi}^{solver}$ | solver upper bound on phi (from: phase_hi), used as the phi bounds | 1 | 1 | introduced |
| $f_{ice}$ | ice volume fraction (contract ice_fraction) | 1 | 0.5 | introduced |
| $f_{gas}$ | gas volume fraction (contract gas_fraction) | 1 | 0.5 | introduced |
| $R_\phi$ | phi residual (S015) | 1 | 0 | introduced |
| $R_E$ | energy residual per unit volume (S016) | $\mathrm{J\,m^{-3}\,s^{-1}}$ | 0 | introduced |
| $R_r$ | regularized water residual per unit volume (S014) | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 0 | introduced |
| $F_1$ | flux part of a residual in the solver form F_0 - div F_1 | $\mathrm{varies\,by\,equation}$ | 1 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm, around $-20\,^\circ$C (work order).
- **A2.** A2: The passing derivations S014 (water), S015 ($\phi$), S016 (energy) and S020 (fraction map, test ranges) are taken as given. S020 keeps the S013 map, so part (a) brings no change to the water and energy equations.
- **A3.** A3: $\cos\theta$ is entered as the param value 0, the exact cosine of the parameters.json $\theta=90^\circ$, because the solver's cos would read 90 as radians.
- **A4.** A4: The bounds of $\phi$ are taken from the solver (phase_lo, phase_hi); $T$ and $\rho_v$ get no bounds.

## Derivation

### S1. Fraction map and contract translation

S020 keeps the S013 map unchanged, so the water and energy equations stay as derived. to_contract writes $f_{ice}=\psi\phi$ and $f_{gas}=\psi(1-\phi)$, so $f_{ice}+f_{gas}=\psi$ holds exactly. from_contract inverts the map wherever $\psi>0$.

$$
f_{ice}=\psi\phi,\quad f_{gas}=\psi(1-\phi),\quad f_{ice}+f_{gas}=\psi,\quad \phi=\frac{f_{ice}}{f_{ice}+f_{gas}}\ (\psi>0)
$$

*Uses:* given. *Operation:* take the S020 S4 and S6 map; write to_contract and from_contract. *Checked by:* `check_contract` in `scratch/check.py`: CONTRACT: phi test_range [0.0, 1.0]; 72 samples: min fraction 0.0, max fraction 1, max |ice+gas-psi| 5.6e-17; round trip max |phi_back-phi| (psi>0) 1.1e-16; psi = 0 points where from_contract phi is 0/0: 9; symbolic ice+gas-psi = 0, phi_back - phi = 0

### S2. Test ranges from S020

Each unknown gets the test range that S020 derived. For $\phi$ this is the invariant interval $[0,1]$ (S020 S3). For $T$ it is $[2(T_0-T_{abs0}),0]$ in $^\circ$C (S8). For $\rho_v$ it is $[0,\rho_{vs}(0\,^\circ\mathrm{C})]$ (S9), written as an expression in the parameters.json ASHRAE constants so that no number is typed. S020 does not tie the $\phi$ test range to phase_lo and phase_hi, so the range is the literal $[0,1]$.

$$
\phi\in[0,1],\quad T\in[2(T_0-T_{abs0}),0]\,^\circ\mathrm{C},\quad \rho_v\in\Big[0,\frac{\rho_ab\,p_{vs}(T_{abs0})}{p_{atm}-p_{vs}(T_{abs0})}\Big]
$$

*Uses:* given, S1. *Operation:* transcribe the S020 S3, S8 and S9 ranges; evaluate at the ends and at interior samples. *Checked by:* `check_ranges` in `scratch/check.py`: RANGES: test ranges {'phi': [0.0, 1.0], 'T': [-40.0, 0.0], 'rho_v': [0.0, 0.005047249]}; on T range: min T+T_abs0 = 233.15 K, rho_vs from 1.0550e-04 to 5.047249e-03 (increasing True), D_v from 1.6353e-05 to 2.1780e-05; rho_vs(T_hi) - rho_v test_hi = -8.7e-18; min C_vol = 1400.004, min k_eff = 0.020 on [0,1]^2; samples inside ranges: True

### S3. Parameters from parameters.json and the solver

Every physical number is a param whose value and units equal a parameters.json entry. $\epsilon$, phase_lo and phase_hi are read from the solver. Three names change to avoid clashes: beta becomes beta_hk (a SymPy function), rho_vs becomes rho_vs0 (the function takes the name rho_vs), and D_v at $T_0$ becomes D_v0T. The only bare numbers are 1, 2 and 3.

$$
\{\rho_i,k_i,k_a,k_g,C_i,C_a,C_g,L,T_{abs0},T_0,D_{v0},n_D,D_v(T_0),\rho_a,b,p_{atm},K_0..K_5,\rho_{vs}(T_0),d_0,\beta,a_1,a_2\}\subset\texttt{parameters.json},\quad \epsilon\leftarrow\texttt{solver}
$$

*Uses:* given. *Operation:* compare each param with parameters.json; list the names and bare numbers in every expression. *Checked by:* `check_params` in `scratch/check.py`: PARAMS: all value params equal parameters.json in value and units except as listed: ['eps<-solver:eps', 'phase_lo<-solver:phase_lo', 'phase_hi<-solver:phase_hi', 'cos_theta=0 vs cos(theta)=6.1e-17']; NAMES: undeclared names: []; bare numbers used: ['1', '2', '3']; equations for every field: True; from_contract for every field: True

### S4. Material laws and the parameters that depend on eps

The helper functions give $D_v(T)$ (S013 S12), $\rho_{vs}(T)$ (S015, parameters.json b_vs), and $\lambda_\phi$, $\tau_\phi$, $D_{heat}$ (S015 S11). The parameters that depend on $\epsilon$ keep their derivation names. Their values at the parameters.json $\epsilon$ match S015.

$$
\lambda_\phi=\frac{a_1\epsilon\rho_i}{d_0\rho_{vs}(T_0)},\ \tau_\phi=\epsilon\lambda_\phi\Big[\frac{\beta}{a_1}+a_2\epsilon\Big(\frac1{D_{heat}}+\frac1{D_v(T_0)}\Big)\Big],\ D_v=D_{v0}\Big(\frac{T+T_{abs0}}{T_{abs0}}\Big)^{n_D}
$$

*Uses:* given, S3. *Operation:* subtract the derivation formulas symbolically; evaluate numerically. *Checked by:* `check_functions` in `scratch/check.py`: FUNCS: model - derivation (D_v, lambda_phi, tau_phi, rho_vs): [0, 0, 0, 0]; lambda_phi = 4.5781e+09, tau_phi = 5.8604e+03 s (S015: 4.5781e+09, 5.8604e+03); rho_vs(T0) = 8.4868527712e-04 vs rho_vs0 8.4868527712e-04; D_v(T0) = 1.8979543001e-05 vs D_v0T 1.8979543001e-05

### S5. phi equation

$F_0$ and $F_1$ of the $\phi$ entry are built from the model's symbols, and $F_0-\nabla\cdot F_1$ is subtracted from the S015 result_expr. The grain regularization is already in $\tau_\phi\partial_t\phi$, and the wall term with $\cos\theta$ is kept.

$$
F_0=\tau_\phi\partial_t\phi+\psi\phi(1-\phi)(1-2\phi)-\psi\lambda_\phi\phi^2(1-\phi)^2\frac{\rho_v-\rho_{vs}(T)}{\rho_i}-\epsilon\cos\theta|\nabla\psi|\phi(1-\phi),\quad F_1=\psi\epsilon^2\nabla\phi
$$

*Uses:* S4, given. *Operation:* build F0 - div F1 symbolically and subtract the S015 result. *Checked by:* `check_phi_eq` in `scratch/check.py`: PHI: model F0 - div F1 minus S015 result_expr = 0

### S6. Energy equation per unit volume

$T$ is in $^\circ$C, $F_0$ is $\partial_tH$ expanded as in S016 S4, and $F_1=k\nabla T$ is in W m$^{-2}$. S020 left the fraction map unchanged, so nothing from S016 changes.

$$
F_0=C(\psi,\phi)\partial_tT+\psi(C_i-C_a)(T+T_{abs0}-T_0)\partial_t\phi-L\rho_i\psi\partial_t\phi,\quad F_1=k(\psi,\phi)\nabla T
$$

*Uses:* S1, S3, given. *Operation:* build F0 - div F1 symbolically and subtract the S016 result. *Checked by:* `check_T_eq` in `scratch/check.py`: ENERGY: model F0 - div F1 minus S016 result_expr = 0

### S7. Water equation per unit volume

The $\rho_v$ entry is the regularized water equation of S014. $F_0$ is in kg m$^{-3}$ s$^{-1}$, and $F_1$ is the vapor mass flux term in kg m$^{-2}$ s$^{-1}$. It is unchanged because the fraction map is unchanged.

$$
F_0=\psi\rho_i\partial_t\phi+\partial_t\rho_v,\quad F_1=\psi(1-\phi)D_v(T)\nabla\rho_v
$$

*Uses:* S1, S4, given. *Operation:* build F0 - div F1 symbolically and subtract the S014 result. *Checked by:* `check_rho_v_eq` in `scratch/check.py`: WATER: model F0 - div F1 minus S014 result_expr = 0

### S8. Units of every term

Each additive term of every $F_0$ and $F_1$ is evaluated with pint, treating differences of $T$ in $^\circ$C as K. All terms agree within each equation. The one inhomogeneous expression is the empirical ASHRAE law $p_{vs}$, which takes $\ln$ of $T$ in K and returns Pa. This is inherent in the parameters.json law, and the function is declared in Pa.

$$
[F_0^\phi]=1,\ [F_1^\phi]=\mathrm{m};\ [F_0^T]=\mathrm{J\,m^{-3}s^{-1}},\ [F_1^T]=\mathrm{W\,m^{-2}};\ [F_0^{\rho_v}]=\mathrm{kg\,m^{-3}s^{-1}},\ [F_1^{\rho_v}]=\mathrm{kg\,m^{-2}s^{-1}}
$$

*Uses:* S5, S6, S7. *Operation:* dimensional analysis with pint, term by term. *Checked by:* `check_units` in `scratch/check.py`: UNITS: T_K ok | p_vs: NOT HOMOGENEOUS (log of dimensioned argument (kelvin)) | rho_vs ok | D_v ok | D_heat ok | lambda_phi ok | tau_phi ok | grad_psi_norm ok | C_vol ok | k_eff ok | phi: F0 terms ['dimensionless'] (12 terms), F1 ['meter'] | T: F0 terms ['joule / meter ** 3 / second'] (8 terms), F1 ['watt / meter ** 2'] | rho_v: F0 terms ['kilogram / meter ** 3 / second'] (2 terms), F1 ['kilogram / meter ** 2 / second'] | range T: kelvin | range rho_v: NOT HOMOGENEOUS (log of dimensioned argument (kelvin))

### S9. Reduction of the phi equation at psi = 1

Setting $\psi=1$ in the model's $\phi$ residual gives the current code's equation exactly (S015 S13). The water and energy differences at $\psi=1$ are the ones S014 and S016 stated.

$$
R_\phi|_{\psi=1}=\tau_\phi\partial_t\phi-\epsilon^2\nabla^2\phi+\phi(1-\phi)(1-2\phi)-\lambda_\phi\phi^2(1-\phi)^2\frac{\rho_v-\rho_{vs}(T)}{\rho_i}
$$

*Uses:* S5. *Operation:* substitute psi = 1 and subtract the current code residual. *Checked by:* `check_reduction` in `scratch/check.py`: REDUCTION: phi eq at psi=1 minus current code (S015 S13) = 0

## Result

$$
R_\phi=\tau_\phi\partial_t\phi+\psi\phi(1-\phi)(1-2\phi)-\psi\lambda_\phi\phi^2(1-\phi)^2\frac{\rho_v-\rho_{vs}(T)}{\rho_i}-\epsilon\cos\theta|\nabla\psi|\phi(1-\phi)-\nabla\cdot(\psi\epsilon^2\nabla\phi)=0;\ R_E=C\partial_tT+\psi(C_i-C_a)(T+T_{abs0}-T_0)\partial_t\phi-L\rho_i\psi\partial_t\phi-\nabla\cdot(k\nabla T)=0;\ R_r=\psi\rho_i\partial_t\phi+\partial_t\rho_v-\nabla\cdot(\psi(1-\phi)D_v(T)\nabla\rho_v)=0;\ f_{ice}=\psi\phi,\ f_{gas}=\psi(1-\phi)
$$

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Nothing is dropped from the derivations | Every term of S014, S015 and S016 is in model.json. The symbolic differences are 0 (check_phi_eq, check_T_eq, check_rho_v_eq). |

## Questions

- {'text': "The S017/S018 model.json files and the choice.json were not in inputs/, so I rebuilt model.json from S014, S015, S016 and S020. I cannot confirm that the names, units strings (T as 'degC') and form are identical to what passed there. Should the runner diff it against the S018 file?", 'to': 'foreman'}
- {'text': 'Bounds of $\\phi$: I set them to [phase_lo, phase_hi] from the solver, while test_range is [0, 1] (S020). S020 S3 says the fractions stay in [0, 1] only if $0\\le$ phase_lo and phase_hi $\\le1$, and the values are not in my inputs. Should the bounds be the literal [0, 1] instead? That could make small Galerkin overshoots domain errors.', 'to': 'foreman'}
- {'text': 'from_contract gives $\\phi=f_{ice}/(f_{ice}+f_{gas})$, which is 0/0 where $\\psi=0$ exactly. S015 A4 and S020 S6 want $\\phi=0$ there, but no kink-free expression can do that without inventing a floor value. Should the initial-state script handle $\\psi=0$ points, or is a floor number acceptable?', 'to': 'foreman'}
- {'text': 'The parameters.json ASHRAE law $p_{vs}=\\exp(K_0/T+K_1+K_2T+K_3T^2+K_4T^3+K_5\\ln T)$ is empirical. It takes $\\ln$ of $T$ in K and returns Pa, so a strict pint check of the p_vs function and of the rho_v test_range upper end flags it as not homogeneous (check_units). The function is declared with units Pa. Will the script unit check accept declared function units?', 'to': 'foreman'}
- {'text': "cos_theta is a param with value 0 (cos 90 deg), not a value taken directly from parameters.json theta. Is this acceptable under the 'integers may appear bare' rule?", 'to': 'foreman'}
- {'text': 'Still open from S013 and S016: $F_1$ is $+k\\nabla T$ and $+\\psi(1-\\phi)D_v\\nabla\\rho_v$, which is minus the physical fluxes, consistent with the solver form $F_0-\\nabla\\cdot F_1$. The ghost vapor (S014) makes the contract water drift by about $10^{-6}$ relative.', 'to': 'foreman'}
- {'text': 'jsonschema is not installed in my environment, so schema validation of model.json was not run by my checks; names, equations per field and from_contract per field were checked by hand-written code. No instructions were found in the input files.', 'to': 'foreman'}

