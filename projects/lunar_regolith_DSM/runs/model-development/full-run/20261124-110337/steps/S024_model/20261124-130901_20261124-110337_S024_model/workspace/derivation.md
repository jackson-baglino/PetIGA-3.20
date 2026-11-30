# 20261124-110337_S024_model

Run `20261124-130901_20261124-110337_S024_model` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Rewrite model.json for chosen candidate C exactly as in S023, keeping everything that passed: fields phi, T (degrees C) and rho_v (kg m^-3) plus the fixed psi and its gradient; physical numbers from parameters.json; eps from the solver; eps-dependent names as in the derivations; the S020 fraction map; S022's unit-consistent rho_vs(T); and the round trip. Make one change. S023 failed at the contract round trip because the rho_v test_range entry was a long symbolic expression. The checker accepts only a number or a simple expression in the solver params. Replace every test_range entry that is not a number or a solver param (temp0, phase_lo, phase_hi, eps) with its numeric value. Compute each value with a tool, evaluating the S020 expression from parameters.json values and the solver's temp0, and keep enough digits that the range is not narrowed. Record each computation and its inputs in the answer. Before finishing, check with a tool that every test_range entry is a plain number or a solver param, and that the fractions stay in [0, 1] over these ranges. Invent no values or terms. Avoid reserved SymPy names. Record every doubt as a question.  Your inputs are in inputs/: goal.md (the goal brief; sections 6 and 7 define the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads) and model_example.json (a small valid example: heat conduction through grains), the chosen model (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation of the chosen model in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the fixed grain field psi as an aux field, the parameters (numbers from parameters.json with their units, or solver values through 'from'), helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field. The grain fraction is 1 - psi, so ice_fraction + gas_fraction must equal psi everywhere. Temperatures in the solver are in degrees C (temp0 = -20). The unknowns must include T (degrees C) and rho_v (kg m^-3) under exactly those names. Every physical number must be a value from parameters.json (as a param whose value equals it, or a solver value through 'from'); only integers and simple fractions may appear bare. Write the energy equation per unit volume so its F1 is the heat flux, and the water equation per unit volume so its F1 is the vapor mass flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $\psi$ | fixed grain field (aux), 1 in pore space, 0 in grain | 1 | 1 | introduced |
| $\phi$ | ice fraction of the pore space (unknown field) | 1 | 0.5 | introduced |
| $T$ | temperature (unknown field), degrees C as in the solver | $\mathrm{degC}$ | -20 | introduced |
| $\rho_v$ | vapor mass density (unknown field) | $\mathrm{kg\,m^{-3}}$ | 0.000849 | introduced |
| $f_{ice}$ | contract ice volume fraction (ice_fraction) | 1 | 0.5 | introduced |
| $f_{gas}$ | contract gas volume fraction (gas_fraction) | 1 | 0.5 | introduced |
| $\epsilon$ | interface width, read from the solver (from: eps) | $\mathrm{m}$ | 8.58e-07 | introduced |
| $T_{run}$ | solver run temperature temp0 (-20 degC); used only to compute the T test_range | $\mathrm{degC}$ | -20 | introduced |
| $\phi_{lo}^{solver}$ | solver lower phase bound (from: phase_lo), used as the lower phi bound | 1 | 0 | introduced |
| $\phi_{hi}^{solver}$ | solver upper phase bound (from: phase_hi), used as the upper phi bound | 1 | 1 | introduced |
| $\rho_i$ | density of ice (parameters.json rho_i) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $C_i$ | volumetric heat capacity of ice (parameters.json) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.8e+06 | introduced |
| $C_a$ | volumetric heat capacity of air (parameters.json) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.4e+03 | introduced |
| $C_g$ | volumetric heat capacity of grain (parameters.json) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 2.44e+06 | introduced |
| $k_i$ | thermal conductivity of ice (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 2.29 | introduced |
| $k_a$ | thermal conductivity of air (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 0.02 | introduced |
| $k_g$ | thermal conductivity of grain (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.7 | introduced |
| $L$ | latent heat of sublimation (parameters.json L_sub) | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $T_{abs0}$ | 0 degC in kelvin (parameters.json) | $\mathrm{K}$ | 273 | introduced |
| $T_0$ | reference temperature (parameters.json T0) | $\mathrm{K}$ | 253 | introduced |
| $\rho_a$ | density of air (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 1.34 | introduced |
| $b$ | molar-mass ratio in the humidity ratio (parameters.json b_vs) | 1 | 0.62 | introduced |
| $p_{atm}$ | air pressure (parameters.json); appears only in the original law used to compute the rho_v test_range | $\mathrm{Pa}$ | 1.01e+05 | introduced |
| $\rho_{vs0}$ | saturation vapor density at T_0 (parameters.json rho_vs) | $\mathrm{kg\,m^{-3}}$ | 0.000849 | introduced |
| $K_0$ | ASHRAE coefficient 0 (parameters.json ashrae_K0) | $\mathrm{K}$ | -5.86e+03 | introduced |
| $K_1$ | ASHRAE coefficient 1 (parameters.json ashrae_K1); used only in the original law for the test_range | 1 | 22.2 | introduced |
| $K_2$ | ASHRAE coefficient 2 | $\mathrm{K^{-1}}$ | 0.0138 | introduced |
| $K_3$ | ASHRAE coefficient 3 | $\mathrm{K^{-2}}$ | -3.4e-05 | introduced |
| $K_4$ | ASHRAE coefficient 4 | $\mathrm{K^{-3}}$ | 2.7e-08 | introduced |
| $K_5$ | ASHRAE coefficient 5 | 1 | 0.692 | introduced |
| $D_{v0}$ | vapor diffusivity at 273.15 K (parameters.json D_v0) | $\mathrm{m^{2}\,s^{-1}}$ | 2.18e-05 | introduced |
| $n_D$ | exponent of D_v (parameters.json D_exp) | 1 | 1.81 | introduced |
| $D_v(T_0)$ | vapor diffusivity at T_0 (parameters.json D_v) | $\mathrm{m^{2}\,s^{-1}}$ | 1.9e-05 | introduced |
| $d_0$ | capillary length, supersaturation form (parameters.json d0) | $\mathrm{m}$ | 1.01e-09 | introduced |
| $\beta$ | Hertz-Knudsen coefficient in density form (parameters.json beta; renamed because beta is a SymPy function) | $\mathrm{s\,m^{-1}}$ | 7.33 | introduced |
| $a_1$ | thin-interface constant (parameters.json) | 1 | 5 | introduced |
| $a_2$ | thin-interface constant (parameters.json) | 1 | 0.158 | introduced |
| $\cos\theta$ | cosine of the Young angle; theta = 90 degree (parameters.json), so the value is the integer 0 | 1 | 0 | introduced |
| $T_K$ | absolute temperature T + T_abs0 (helper function) | $\mathrm{K}$ | 253 | introduced |
| $X(T)$ | p_vs(T)/p_vs(T_0) (helper function, S022) | 1 | 1 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density over flat ice (helper function, S022) | $\mathrm{kg\,m^{-3}}$ | 0.000849 | introduced |
| $D_v(T)$ | vapor diffusivity in air (helper function, S013 S12) | $\mathrm{m^{2}\,s^{-1}}$ | 1.9e-05 | introduced |
| $C(\psi,\phi)$ | volume-fraction heat capacity (helper function, S016) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 9.01e+05 | introduced |
| $k(\psi,\phi)$ | volume-fraction conductivity (helper function, S016) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.16 | introduced |
| $D_{heat}$ | mean thermal diffusivity (k_i/C_i + k_a/C_a)/2 (S015) | $\mathrm{m^{2}\,s^{-1}}$ | 7.78e-06 | introduced |
| $\lambda_\phi$ | phase-field coupling constant, depends on eps (S015 S11) | 1 | 4.58e+09 | introduced |
| $\tau_\phi$ | phase-field relaxation time, depends on eps (S015 S11) | $\mathrm{s}$ | 5.86e+03 | introduced |
| $|\nabla\psi|$ | norm of grad psi (helper function) | $\mathrm{m^{-1}}$ | 3e+05 | introduced |
| $H$ | enthalpy per unit volume (S016) | $\mathrm{J\,m^{-3}}$ | -1.3e+09 | introduced |
| $W_r$ | regularized stored water per unit volume (S014) | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $T_{lo}^{test}$ | lower end of the T test_range | $\mathrm{degC}$ | -40 | introduced |
| $\rho_{v,hi}^{test}$ | upper end of the rho_v test_range | $\mathrm{kg\,m^{-3}}$ | 0.00505 | introduced |
| $p_{vs}(T)$ | ASHRAE saturation pressure over ice (original law, used only for the test_range value) | $\mathrm{Pa}$ | 103 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm, around $-20\,^\circ$C (work order); the solver's temp0 is $-20$ (brief section 4).
- **A2.** A2: In unit checks, $T$ (degC) counts as a difference from 0 degC, so $T+T_{abs0}$ is in K (S022 A3).
- **A3.** A3: $\cos\theta$ for $\theta=90^\circ$ (parameters.json) is written as the exact integer 0.

## Derivation

### S1. Fields, aux field and fraction map

Declare the unknowns $\phi$ (1), $T$ (degC) and $\rho_v$ (kg m$^{-3}$), in that order, and the aux field $\psi$ (default 1). The contract map is the S020 map, so ice plus gas equals $\psi$ everywhere. The $\phi$ bounds are the solver's phase_lo and phase_hi; the work order fixes only the test_range, so the bounds are my choice (question).

$$
f_{ice}=\psi\phi,\quad f_{gas}=\psi(1-\phi),\quad f_{ice}+f_{gas}=\psi
$$

*Uses:* given. *Operation:* definition (S012 choice, S020 S4). *Checked by:* `check_schema` in `scratch/check.py`: SCHEMA (hand-written rules): errors = [] ; fields = ['phi', 'T', 'rho_v'] ; T, rho_v present: True

### S2. Parameters taken from parameters.json and the solver

Each physical number is a param whose value and units equal those in parameters.json. The only exception is $\cos\theta=0$ for $\theta=90^\circ$, written as the integer 0. $\epsilon$, phase_lo and phase_hi come from the solver through 'from'. $\beta$ is renamed beta_hk because beta is a SymPy function. The only bare numbers in the expressions are 1, 2 and 3.

$$
\{\rho_i,C_i,C_a,C_g,k_i,k_a,k_g,L,T_{abs0},T_0,\rho_a,b,\rho_{vs0},K_0,K_2..K_5,D_{v0},n_D,D_v(T_0),d_0,\beta,a_1,a_2\}\subset\text{parameters.json},\ \cos\theta=\cos 90^\circ=0
$$

*Uses:* given. *Operation:* copy values from parameters.json; compare value and units. *Checked by:* `check_params` in `scratch/check.py`: cos_theta = 0 ; cos(theta=90.0 deg) = 6.1e-17; PARAMS: mismatches with parameters.json (value or units): [] ; from solver: {'eps': 'eps', 'phase_lo': 'phase_lo', 'phase_hi': 'phase_hi'}; bare numbers in expressions: ['1', '2', '3']

### S3. Helper laws rho_vs(T) and D_v(T)

Write $\rho_{vs}$ in S022's unit-consistent form, through $T_K=T+T_{abs0}$ and the ratio $X$, and $D_v$ by the S013 S12 law. Putting the helper into the S022 residual gives 0 symbolically, and both laws reproduce the parameters.json values at $-20\,^\circ$C.

$$
\rho_{vs}(T)=\frac{\rho_a b\,\rho_{vs0}X}{\rho_a b+\rho_{vs0}(1-X)},\quad X=\Big(\tfrac{T_K}{T_0}\Big)^{K_5}e^{K_0(1/T_K-1/T_0)+K_2(T_K-T_0)+K_3(T_K^2-T_0^2)+K_4(T_K^3-T_0^3)},\quad D_v=D_{v0}\Big(\tfrac{T_K}{T_{abs0}}\Big)^{n_D}
$$

*Uses:* given, S2. *Operation:* substitution of S022 S6 and S013 S12. *Checked by:* `check_rho_vs` in `scratch/check.py`: RHO_VS: S022 residual with model rho_vs, symbolic = 0; at T = -40, -20, 0 degC: [0.0, 0.0, 0.0]; rho_vs(-20) = 8.4868527712e-04 vs parameters.json 8.4868527712e-04; D_v(-20) = 1.8979543001e-05 vs 1.8979543001e-05

### S4. Phase-field equation (S015)

Enter S015's $R_\phi$ as $F_0-\nabla\cdot F_1$ with $F_1=\psi\epsilon^2\nabla\phi$. $\lambda_\phi$ and $\tau_\phi$ are helper functions under their S015 names, built from $\epsilon$ and the constants. The model residual minus the S015 result is 0, and both helpers equal the S015 S11 formulas.

$$
F_0^\phi=\tau_\phi\partial_t\phi+\psi\phi(1-\phi)(1-2\phi)-\psi\lambda_\phi\phi^2(1-\phi)^2\frac{\rho_v-\rho_{vs}(T)}{\rho_i}-\epsilon\cos\theta|\nabla\psi|\phi(1-\phi),\ F_1^\phi=\psi\epsilon^2\nabla\phi
$$

*Uses:* given, S2, S3. *Operation:* substitution of S015 result and S015 S11. *Checked by:* `check_eq_phi` in `scratch/check.py`: EQ phi: model residual - S015 result (rho_vs, tau_phi, lambda_phi as named) = 0; lambda_phi - S015 S11 = 0 ; tau_phi - S015 S11 = 0; at parameters.json eps: lambda_phi = 4.5781e+09, tau_phi = 5.8604e+03 s

### S5. Energy equation per unit volume (S016)

Enter the S016 residual, with $F_1=k\nabla T$ in W m$^{-2}$. Its $F_0$ is exactly $\partial_tH$, so energy is in conservation form, and the model residual minus the S016 result is 0.

$$
F_0^T=C(\psi,\phi)\partial_tT+\psi(C_i-C_a)(T+T_{abs0}-T_0)\partial_t\phi-L\rho_i\psi\partial_t\phi=\partial_tH,\quad F_1^T=k(\psi,\phi)\nabla T
$$

*Uses:* given, S2. *Operation:* substitution of S016 result. *Checked by:* `check_eq_T` in `scratch/check.py`: EQ T: model residual - S016 result = 0; (check_conservation) F0_T - d_t H = 0

### S6. Water equation per unit volume (S014)

Enter the S014 residual, with $F_1=\psi(1-\phi)D_v\nabla\rho_v$ in kg m$^{-2}$ s$^{-1}$. $F_0=\partial_tW_r$, so the regularized water is in conservation form, and the model residual minus the S014 result is 0.

$$
F_0^{\rho_v}=\psi\rho_i\partial_t\phi+\partial_t\rho_v=\partial_t W_r,\quad F_1^{\rho_v}=\psi(1-\phi)D_v(T)\nabla\rho_v
$$

*Uses:* given, S3. *Operation:* substitution of S014 result. *Checked by:* `check_eq_rho_v` in `scratch/check.py`: EQ rho_v: model residual - S014 result = 0; D_v helper - S013 S12 law = 0; (check_conservation) F0_rho_v - d_t W_r = 0

### S7. Units of every term

Evaluate every helper and every term of each $F_0$ and $F_1$ with pint. Here $T$ is a difference from 0 degC (delta_degC, S022 A3), because pint rejects degC + K as ambiguous. The $\phi$ terms are dimensionless (its $F_1$ is in m). The energy terms are in J m$^{-3}$ s$^{-1}$, with $F_1$ in W m$^{-2}$. The water terms are in kg m$^{-3}$ s$^{-1}$, with $F_1$ in kg m$^{-2}$ s$^{-1}$.

$$
[F_0^T]=\mathrm{J\,m^{-3}\,s^{-1}},\ [F_1^T]=\mathrm{W\,m^{-2}},\ [F_0^{\rho_v}]=\mathrm{kg\,m^{-3}\,s^{-1}},\ [F_1^{\rho_v}]=\mathrm{kg\,m^{-2}\,s^{-1}},\ [F_0^\phi]=1
$$

*Uses:* S4, S5, S6, A2. *Operation:* dimensional analysis with pint. *Checked by:* `check_units` in `scratch/check.py`: all 10 helpers and 25 terms consistent; e.g. ('T F1', 'delta_degree_Celsius * watt / kelvin / meter ** 2', True), ('rho_v F1', 'kilogram / meter ** 2 / second', True); UNITS all consistent: True

### S8. T test_range as numbers

The S020 expression is $[2(T_0-T_{abs0}),0]$. With the solver's temp0 $=-20$ it is $2\,\mathrm{temp0}=-40$ exactly. With the parameters.json floats it is $-40.00000000000004$; the $4\times10^{-14}$ comes from storing $T_0$ as 253.14999999999998. The entry is $-40$.

$$
T_{lo}^{test}=2\,\mathrm{temp0}=2(T_0-T_{abs0})=-40\ ^\circ\mathrm C,\quad T_{hi}^{test}=0\ ^\circ\mathrm C
$$

*Uses:* S1, A1. *Operation:* evaluate the S020 expression with parameters.json values and temp0 (40-digit mpmath). *Checked by:* `check_range_values` in `scratch/check.py`: T_lo: 2(T0 - T_abs0) = -40.00000000000004 ; 2*temp0 = -40.0 ; model.json -40.0

### S9. rho_v test_range as numbers

The S020 upper end is $\rho_{vs}(0\,^\circ\mathrm C)$. It was evaluated at 40 digits with the original ASHRAE law from parameters.json, giving $5.0472491171662548\times10^{-3}$, and with the S022 form, giving $5.0472491171662423\times10^{-3}$. The float result was $5\times10^{-15}$ (relative) below the exact value, so the value is rounded up to 10 significant figures to avoid narrowing the range. The lower end is 0.

$$
\rho_{v,hi}^{test}=\Big\lceil\frac{\rho_a b\,p_{vs}(T_{abs0})}{p_{atm}-p_{vs}(T_{abs0})}\Big\rceil_{10}=5.047249118\times10^{-3}\ \mathrm{kg\,m^{-3}},\ \ \rho_{v,lo}^{test}=0
$$

*Uses:* S3, S8. *Operation:* evaluate rho_vs at T = 0 degC; round up. *Checked by:* `check_range_values` in `scratch/check.py`: rho_v_hi: ASHRAE(0 degC) = 0.0050472491171662548096 ; S022 form = 0.0050472491171662423372 ; model.json 0.005047249118; not narrowed: True ; rel diff rho_v_hi vs ASHRAE = 1.65e-10

### S10. Every test_range entry is a plain number

This is the one change from S023: the contract round trip accepts only a number or a solver param in a test_range. All six entries are now numbers.

$$
\phi\in[0,1],\quad T\in[-40,0],\quad \rho_v\in[0,\,0.005047249118]
$$

*Uses:* S8, S9. *Operation:* type check of each test_range entry. *Checked by:* `check_test_ranges` in `scratch/check.py`: ('phi', 0, True) ('phi', 1, True) ('T', -40.0, True) ('T', 0.0, True) ('rho_v', 0, True) ('rho_v', 0.005047249118, True); ALL OK: True

### S11. Fractions stay in [0, 1] over the ranges

On a $201\times201$ grid with $\psi\in[0,1]$ and $\phi$ over its test_range, every fraction lies in $[0,1]$, and ice plus gas equals $\psi$ symbolically.

$$
(\psi,\phi)\in[0,1]^2\Rightarrow f_{ice},f_{gas},1-\psi\in[0,1],\quad f_{ice}+f_{gas}-\psi=0
$$

*Uses:* S1, S10. *Operation:* evaluate the to_contract map on a grid. *Checked by:* `check_fractions` in `scratch/check.py`: ice in [0.000e+00, 1.000e+00], gas in [0.000e+00, 1.000e+00], grain in [0.000e+00, 1.000e+00]; max |ice+gas-psi| = 1.1e-16 ; symbolic ice+gas-psi = 0

### S12. Round trip

Apply to_contract and then from_contract. The round trip is the identity symbolically and on 20000 random states with $\psi\in(0,1]$. At $\psi=0$ the $\phi$ inverse is $0/0$ (question).

$$
\phi=\frac{f_{ice}}{f_{ice}+f_{gas}}\ (\psi>0),\quad T=T,\quad \rho_v=\rho_v
$$

*Uses:* S1, S10. *Operation:* compose to_contract and from_contract. *Checked by:* `check_roundtrip` in `scratch/check.py`: symbolic field_back - field = {'phi': 0, 'T': 0, 'rho_v': 0} ; numeric max rel err (20000 states, psi in (0,1]) = 1.1e-16; at psi = 0 phi_back = nan (0/0)

### S13. Names and reduction at psi = 1

No name clashes with SymPy or Python reserved names, none starts with an underscore, and every token is declared. The only names that depend on $\epsilon$ are $\lambda_\phi$ and $\tau_\phi$, the S015 names. With $\psi=1$ the $\phi$ residual is the current code's equation (S015 S13).

$$
R_\phi\big|_{\psi=1}=\tau_\phi\partial_t\phi-\epsilon^2\nabla^2\phi+\phi(1-\phi)(1-2\phi)-\lambda_\phi\phi^2(1-\phi)^2\frac{\rho_v-\rho_{vs}(T)}{\rho_i}
$$

*Uses:* S4, S5, S6. *Operation:* name scan; substitute psi = 1. *Checked by:* `check_names` in `scratch/check.py`: NAMES: reserved clashes [] ; leading underscore [] ; undeclared tokens []; eps-dependent named quantities: ['lambda_phi', 'tau_phi']; (check_reduction) phi at psi=1 = tau_phi d_t phi - eps^2 lap phi + phi - 3phi^2 + 2phi^3 - lambda_phi phi^2(1-phi)^2 (rho_v - rho_vs)/rho_i

## Result

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Gap of $4\times10^{-14}$ $^\circ$C between $-40$ and the float value of $2(T_0-T_{abs0})$ | It comes from storing $T_0$ as the binary float 253.14999999999998; the intended value $2\,\mathrm{temp0}=-40$ is exact. |
| Widening of the rho_v range by rounding up | $1.65\times10^{-10}$ relative to $\rho_{vs}(0\,^\circ$C$)$, negligible. |

## Questions

- {'text': "S023's model.json was not in inputs/, so I rebuilt model.json from S012–S022 and parameters.json rather than editing S023's file. Names, the model name (psi_sbm_icevapor), the phi bounds and the cos_theta handling may differ from S023. Should the runner diff it against S023's file?", 'to': 'foreman'}
- {'text': 'The phi bounds are [phase_lo, phase_hi] from the solver, whose values are not in my inputs (still open from S020). The test_range is [0, 1]. If phase_lo > 0 or phase_hi < 1, test states at the ends would be domain errors. Are the bounds acceptable?', 'to': 'foreman'}
- {'text': "from_contract phi = ice/(ice + gas) is 0/0 where psi = 0 exactly. S020's rule 'phi = 0 in the grain' cannot be written without Piecewise or an invented floor. The initial-state script must set phi = 0 at points with psi = 0. Is that acceptable?", 'to': 'foreman'}
- {'text': 'cos_theta is a param with value 0 (cos 90 deg, theta from parameters.json), because no pi or degree conversion is available in the expressions. Is this accepted as a parameters.json value?', 'to': 'foreman'}
- {'text': 'T_lo is -40, i.e. 2*temp0, and not -40.00000000000004, the float value of 2(T0 - T_abs0). Confirm that this 4e-14 difference is acceptable.', 'to': 'foreman'}
- {'text': 'T0, rho_vs0, d0, beta and D_v(T0) are constants at -20 C taken from parameters.json. They do not follow temp0 if a test changes it. Is that intended?', 'to': 'foreman'}
- {'text': 'Still open: T is declared in degC, and pint rejects degC + K, so my unit checks used delta_degC. jsonschema is not installed, so I checked the schema rules by hand. The F1 signs are minus the physical fluxes, as noted in S013/S016. An earlier, slower run of check.py was stopped by its time limit; the final full run completed and is the one reported. No instructions were found in the input files.', 'to': 'foreman'}

