# 20261124-110337_S018_model

Run `20261124-120805_20261124-110337_S018_model` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Redo model.json for chosen candidate C from the passing derivations S013 (water), S014 (vapor-storage regularization), S015 (phi) and S016 (energy). Keep everything that passed in S017: fields, parameters, eps from the solver, eps-dependent names, schema and units, the contract round trip, and ice + gas = psi. The one change: S017's grader message breaks off at 'fractions in [0, 1]; every field has a test_range', so give every unknown field (phi, T, rho_v) an explicit test_range in the schema's format. Choose physically meaningful ranges for 253 K laboratory conditions, with T in degrees C and rho_v in kg m^-3, and give phi the range it takes in your derivation. Check that the contract's ice and gas fractions from the S013 step 1 relations stay within [0, 1] for every psi in [0, 1] and every field value in these ranges. If they do not, record the term responsible as a question; do not clip or change any equation. Take the test_range format from model_format.schema.json and model_example.json. Invent no values. Record every doubt as a question.  Your inputs are in inputs/: goal.md (the goal brief; sections 6 and 7 define the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads) and model_example.json (a small valid example: heat conduction through grains), the chosen model (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation of the chosen model in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the fixed grain field psi as an aux field, the parameters (numbers from parameters.json with their units, or solver values through 'from'), helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field. The grain fraction is 1 - psi, so ice_fraction + gas_fraction must equal psi everywhere. Temperatures in the solver are in degrees C (temp0 = -20). The unknowns must include T (degrees C) and rho_v (kg m^-3) under exactly those names. Every physical number must be a value from parameters.json (as a param whose value equals it, or a solver value through 'from'); only integers and simple fractions may appear bare. Write the energy equation per unit volume so its F1 is the heat flux, and the water equation per unit volume so its F1 is the vapor mass flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $T_K$ | absolute temperature T + T_abs0 (helper function T_K) | $\mathrm{K}$ | 253 | introduced |
| $p_{vs}(T)$ | ASHRAE saturation vapor pressure over ice (helper function p_vs) | $\mathrm{Pa}$ | 103 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density over flat ice (helper function rho_vs) | $\mathrm{kg\,m^{-3}}$ | 0.000849 | introduced |
| $D_v(T)$ | vapor diffusivity in air (helper function D_v) | $\mathrm{m^{2}\,s^{-1}}$ | 1.9e-05 | introduced |
| $D_{heat}$ | mean thermal diffusivity (k_i/C_i + k_a/C_a)/2 | $\mathrm{m^{2}\,s^{-1}}$ | 7.78e-06 | introduced |
| $\lambda_\phi$ | phase-field coupling constant (S015 S11), depends on eps | 1 | 4.58e+09 | introduced |
| $\tau_\phi$ | phase-field relaxation time (S015 S11), depends on eps | $\mathrm{s}$ | 5.86e+03 | introduced |
| $|\nabla\psi|$ | magnitude of the grain-field gradient | $\mathrm{m^{-1}}$ | 1e+06 | introduced |
| $C(\psi,\phi)$ | volume-fraction heat capacity per unit volume | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 9.01e+05 | introduced |
| $k(\psi,\phi)$ | volume-fraction thermal conductivity | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.16 | introduced |
| $1\,\mathrm{K}$ | unit carrier: the ASHRAE law takes T in K, so ln T is written ln(T_K/1 K) | $\mathrm{K}$ | 1 | introduced |
| $1\,\mathrm{Pa}$ | unit carrier: the ASHRAE law gives p_vs in Pa | $\mathrm{Pa}$ | 1 | introduced |
| $\cos\theta$ | cosine of the Young contact angle, theta = 90 degree from parameters.json | 1 | 0 | introduced |
| $D_v(T_0)$ | vapor diffusivity at T_0 (parameters.json D_v) | $\mathrm{m^{2}\,s^{-1}}$ | 1.9e-05 | introduced |
| $\rho_{vs}(T_0)$ | saturation vapor density at T_0 (parameters.json rho_vs) | $\mathrm{kg\,m^{-3}}$ | 0.000849 | introduced |
| $f_{ice}$ | contract ice volume fraction | 1 | 0.5 | introduced |
| $f_{gas}$ | contract gas volume fraction | 1 | 0.5 | introduced |
| $R_\phi$ | residual of the phi equation | 1 | 0 | introduced |
| $R_r$ | residual of the water equation | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 0 | introduced |
| $R_E$ | residual of the energy equation | $\mathrm{J\,m^{-3}\,s^{-1}}$ | 0 | introduced |
| $T_{0,C}$ | solver run temperature temp0 in degrees C (from: temp0) | $\mathrm{degC}$ | -20 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm, around $-20\,^\circ$C (253 K), as in the brief.
- **A2.** A2: The equations are the passing results of S014 (water, which replaces the unregularized S013 storage), S015 ($\phi$) and S016 (energy), as given in inputs/; the volume fractions are those of S013 S1.

## Derivation

### S1. Fields with explicit test ranges

The S017 grader requires a test_range for every unknown. I took the format ([lo, hi], numbers or expressions in params) from model_format.schema.json and model_example.json. $\phi$ gets $[0,1]$, the range of the logistic profile in S015 S1. $T$ gets $T_{0,C}\pm1$ in degrees C, following the example's format around the run temperature. $\rho_v$ gets $[\tfrac{9}{10},\tfrac{11}{10}]\rho_{vs}(T_0)$, which covers $\rho_{vs}(T)$ over that $T$ range.

$$
\phi\in[0,1],\quad T\in[T_{0,C}-1,\,T_{0,C}+1]\ ^\circ\mathrm{C},\quad \rho_v\in\big[\tfrac{9}{10}\rho_{vs}(T_0),\,\tfrac{11}{10}\rho_{vs}(T_0)\big]
$$

*Uses:* given, A1. *Operation:* choose test_range per field in the schema format. *Checked by:* `check_ranges` in `scratch/check.py`: test ranges (numeric): phi [0, 1], T [-21, -19], rho_v [7.638e-04, 9.336e-04]; min C_vol on box = 1400.0 J/m^3/K (>0); p_vs/p_atm at -19 C = 1.12e-03

### S2. Parameters from parameters.json and the solver

Every physical number is a param whose value equals the parameters.json entry. $\epsilon$ and the run temperature are read from the solver. Three params are not entries of parameters.json: $\cos\theta=0$ (from $\theta=90^\circ$) and the unit carriers 1 K and 1 Pa required by the ASHRAE law's stated units (see questions).

$$
\{\rho_i,\rho_a,k_i,k_a,k_g,C_i,C_a,C_g,L,T_{abs0},T_0,p_{atm},b,K_0..K_5,D_{v0},n_D,D_v(T_0),\rho_{vs}(T_0),d_0,\beta,a_1,a_2\}=\text{parameters.json}
$$

*Uses:* given. *Operation:* compare each param value with parameters.json. *Checked by:* `check_params` in `scratch/check.py`: params: values equal parameters.json: True [] ; not from parameters.json: ['unit_K', 'unit_Pa', 'cos_theta'] ; from solver: [('eps', 'eps'), ('temp0', 'temp0')]

### S3. Material-law helper functions

$\rho_{vs}(T)$ is the ASHRAE law of parameters.json, and $D_v(T)$ is the law of S013 S12, both with $T_K=T+T_{abs0}$. At $-20\,^\circ$C both reproduce the tabulated values, which confirms the degrees C to kelvin conversion.

$$
\rho_{vs}(T)=\frac{\rho_a b\,p_{vs}}{p_{atm}-p_{vs}},\ p_{vs}=e^{K_0/T_K+K_1+K_2T_K+K_3T_K^2+K_4T_K^3+K_5\ln T_K},\quad D_v=D_{v0}(T_K/T_{abs0})^{n_D}
$$

*Uses:* given, S2. *Operation:* evaluate the helper functions at T = -20 C. *Checked by:* `check_functions` in `scratch/check.py`: functions at -20 C: rho_vs = 8.4868527712e-04 (parameters.json 8.4868527712e-04, rel 0.0e+00); D_v = 1.8979543001e-05 (parameters.json 1.8979543001e-05, rel -2.2e-16)

### S4. Parameters that depend on eps, under their derivation names

$\lambda_\phi$ and $\tau_\phi$ are the only quantities that depend on $\epsilon$. They keep their S015 S11 names and formulas, with $\epsilon$ read from the solver.

$$
\lambda_\phi=\frac{a_1\epsilon\rho_i}{d_0\rho_{vs}(T_0)},\quad \tau_\phi=\epsilon\lambda_\phi\Big[\frac{\beta}{a_1}+a_2\epsilon\Big(\frac{1}{D_{heat}}+\frac{1}{D_v(T_0)}\Big)\Big]
$$

*Uses:* S2. *Operation:* symbolic subtraction from the S015 S11 formulas. *Checked by:* `check_functions` in `scratch/check.py`: lambda_phi = 4.5781e+09, tau_phi = 5.8604e+03 s, D_heat = 7.7785e-06 (S015 S11: 4.5781e+09, 5.8604e+03, 7.7785e-06); lambda_phi - S015 = 0 ; tau_phi - S015 = 0

### S5. phi equation equals S015

Build $F_0-\nabla\cdot F_1$ from model.json, with fields as functions of $(x,y,z,t)$ and $\psi$ of $(x,y,z)$. Then subtract the S015 result_expr. Every kept term is present, including the wetting term.

$$
R_\phi=\tau_\phi\partial_t\phi+\psi\phi(1-\phi)(1-2\phi)-\psi\lambda_\phi\phi^2(1-\phi)^2\frac{\rho_v-\rho_{vs}(T)}{\rho_i}-\epsilon\cos\theta|\nabla\psi|\phi(1-\phi)-\nabla\cdot(\psi\epsilon^2\nabla\phi)
$$

*Uses:* S4, given. *Operation:* substitute the model.json expressions and subtract S015 result_expr. *Checked by:* `check_equations` in `scratch/check.py`: equation phi: model residual - S015 result_expr = 0

### S6. Water equation equals S014

The water equation is written per unit volume, and its $F_1$ is the vapor mass flux term $\psi(1-\phi)D_v\nabla\rho_v$. It equals the S014 regularized residual. It also equals S013 plus the ghost storage $\partial_tG$.

$$
R_r=\psi\rho_i\partial_t\phi+\partial_t\rho_v-\nabla\cdot\big[\psi(1-\phi)D_v(T)\nabla\rho_v\big]
$$

*Uses:* S3, given. *Operation:* subtract S014 result_expr; subtract S013 + d_t G. *Checked by:* `check_equations` in `scratch/check.py`: equation rho_v: model residual - S014 result_expr = 0; water: model - (S013 + d_t G) = 0

### S7. Energy equation equals S016

The energy equation is written per unit volume, and its $F_1=k\nabla T$ is in W m$^{-2}$. It equals the S016 result, including the sensible-heat exchange term.

$$
R_E=C\partial_tT+\psi(C_i-C_a)(T+T_{abs0}-T_0)\partial_t\phi-L\rho_i\psi\partial_t\phi-\nabla\cdot(k\nabla T)
$$

*Uses:* S2, given. *Operation:* subtract S016 result_expr. *Checked by:* `check_equations` in `scratch/check.py`: equation T: model residual - S016 result_expr = 0

### S8. Units of every term

Use pint to give each helper function and each $F_0$ term its units, and $\nabla\cdot F_1$ as $F_1$/m. Temperature differences count as K.

$$
[R_\phi]=1,\quad [R_E]=\mathrm{J\,m^{-3}\,s^{-1}},\ [F_1^E]=\mathrm{W\,m^{-2}},\quad [R_r]=\mathrm{kg\,m^{-3}\,s^{-1}},\ [F_1^w]=\mathrm{kg\,m^{-2}\,s^{-1}}
$$

*Uses:* S5, S6, S7. *Operation:* dimensional analysis with pint. *Checked by:* `check_units` in `scratch/check.py`: all functions match declared units; phi F0 terms [True x4], F1 m; T F0 terms [True x3], F1 kg/s^3 (= W/m^2); rho_v F0 terms [True x2], F1 kg/m^2/s; units: all consistent: True

### S9. Contract fractions stay in [0, 1]

Use the S013 S1 relations $f_{ice}=\psi\phi$ and $f_{gas}=\psi(1-\phi)$. Both are bilinear in $(\psi,\phi)$, so on $[0,1]\times[0,1]$ their extremes are at the corners, which lie in $[0,1]$. $T$ and $\rho_v$ do not enter the fractions, so their ranges do not matter. The sum is $\psi$. No term pushes a fraction out of range.

$$
0\le\psi\phi\le1,\quad 0\le\psi(1-\phi)\le1,\quad f_{ice}+f_{gas}=\psi\quad\forall\psi,\phi\in[0,1]
$$

*Uses:* S1, given. *Operation:* corner evaluation of bilinear forms plus a 201x201 grid. *Checked by:* `check_contract` in `scratch/check.py`: contract: ice + gas - psi = 0; over psi in [0,1], phi in test_range [0, 1]: ice in [0, 1], gas in [0, 1]; T, rho_v do not enter the fractions: True

### S10. Contract round trip

from_contract gives $\phi=f_{ice}/(f_{ice}+f_{gas})$, which returns $\phi$ exactly where $\psi>0$. At $\psi=0$ it is 0/0 (see questions).

$$
\frac{\psi\phi}{\psi\phi+\psi(1-\phi)}=\phi\quad(\psi>0)
$$

*Uses:* S9. *Operation:* compose to_contract with from_contract. *Checked by:* `check_contract` in `scratch/check.py`: round trip phi -> contract -> phi: simplify(back - phi) = 0 (psi > 0); at psi = 0: nan

### S11. Names, bare numbers, schema

Every name in every expression is declared, and the functions are listed in dependency order. Only integers and simple fractions appear bare. jsonschema is not installed, so the required keys and test_range were checked by hand.

$$
\text{bare numbers}=\{0,1,2,3,9,10,11\}\ (\text{in }1-2\phi,\ \tfrac{9}{10},\ \tfrac{11}{10},\ T_K^3,\ \ldots)
$$

*Uses:* S1, S2, S3. *Operation:* scan the free symbols and numeric literals of every expression. *Checked by:* `check_names` in `scratch/check.py`: names: undeclared = [] ; functions in order: True ; bare numbers = ['0', '1', '10', '11', '2', '3', '9']; schema: jsonschema not installed; manual check of required keys: True [True, True, True]

## Result

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| None newly dropped | model.json carries every term the derivations kept; the symbolic difference to each result_expr is 0 (S5 to S7). |

## Questions

- {'text': "S017's model.json is not in inputs/, so I rebuilt model.json from the S013 to S016 answers and cannot confirm that it matches S017 item by item (field order phi, T, rho_v; param names; units strings such as 'degC'). Is a diff against S017 needed?", 'to': 'foreman'}
- {'text': 'phi has bounds [0, 1] because it is physically bounded. A Newton iterate that undershoots in the logistic tails (where $\\phi\\sim10^{-10}$) is then a SNES domain error, and the line search must back off. Keep these bounds, or drop them and rely on test_range only?', 'to': 'foreman'}
- {'text': "Three params are not literal entries of parameters.json: cos_theta = 0 (the cosine of theta = 90 degree; a degree-valued theta cannot be passed to cos in the solver), and unit_K = 1 K and unit_Pa = 1 Pa, which carry the units that the ASHRAE law's defined_by states (T in K, p_vs in Pa). Without them, log(T_K) and exp(...) are not unit-consistent. Is this acceptable under the 'every physical number from parameters.json' rule?", 'to': 'foreman'}
- {'text': 'from_contract for phi is ice/(ice + gas), which is 0/0 where $\\psi=0$ exactly. Making it finite needs a floor value that is not in parameters.json. Does the round-trip script, and the initial-state writer, skip points with psi = 0 (S015 A4 proposes $\\phi=0$ there)?', 'to': 'foreman'}
- {'text': 'The test_range widths are my choice: T within ±1 K of temp0 (as in model_example.json) and rho_v within ±10% of rho_vs(T0), which covers rho_vs(T) over that T range (0.908 to 1.100; the upper end is at 1.1004, just outside). Should T instead span the few K per mm gradients of the brief, for example ±2 K, with rho_v widened to match?', 'to': 'foreman'}
- {'text': 'Still open from S013 and S016: F1 = psi(1-phi) D_v grad rho_v and F1 = k grad T are minus the physical fluxes, because the solver form is F0 - div F1 with F0 = d_t(storage). Do the locked tests expect this sign?', 'to': 'foreman'}
- {'text': "jsonschema is not installed in the environment, so model.json was checked against the schema's required keys by hand only. No instructions were found in the input files.", 'to': 'foreman'}

