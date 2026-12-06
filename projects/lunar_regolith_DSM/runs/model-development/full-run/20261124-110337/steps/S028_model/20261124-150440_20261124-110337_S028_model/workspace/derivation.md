# 20261124-110337_S028_model

Run `20261124-150440_20261124-110337_S028_model` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Write model.json for chosen candidate C (S012) from the passing derivations S013, S014, S015, S016, S020 and S022. S025's file was not kept, so build it fresh. Carry over every fix that S023-S025's checks showed was needed. (1) Fields phi, T (degrees C) and rho_v (kg m^-3), plus the fixed psi and its gradient, with units. (2) Every physical number from parameters.json. eps comes from the solver ('from': 'eps'). Quantities that depend on eps carry their names from the derivations. (3) The S022 rho_vs(T) everywhere. (4) Every test_range entry is a plain number computed with a tool, or a solver param. Never a symbolic expression. (5) A grain_value, taken from the test_range or a solver param, for every field whose map divides by psi. (6) The S020 fraction map, ice + gas = psi, and the round trip. (7) No reserved SymPy names. The one new change, as the user decided (S026.Q1, option a): the contact-angle term uses the parameters.json entry cos_theta (units 1) directly as a param. Remove any function named cos_theta so the names do not clash. Do not type pi or 180. Before finishing, check with a tool: no bare non-integer literal remains; every map is finite at psi = 0, 1e-12, 1e-6, 1e-3 and 1 for ice shares 0, 0.5 and 1; the round trip holds where psi > 0; and the units are consistent. Invent no values or terms. Record every doubt as a question.  Your inputs are in inputs/: goal.md (the goal brief; sections 6 and 7 define the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads) and model_example.json (a small valid example: heat conduction through grains), the chosen model (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation of the chosen model in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the fixed grain field psi as an aux field, the parameters (numbers from parameters.json with their units, or solver values through 'from'), helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field. The grain fraction is 1 - psi, so ice_fraction + gas_fraction must equal psi everywhere. Inside a grain (psi = 0) a field may have no meaning, and a map such as ice_fraction/psi is 0/0 there: give such a field a 'grain_value' (its value where psi = 0, e.g. "0"), which from_contract uses at psi = 0 and nowhere else; every contract map must give finite values at psi = 0. Temperatures in the solver are in degrees C (temp0 = -20). The unknowns must include T (degrees C) and rho_v (kg m^-3) under exactly those names. Every physical number must be a value from parameters.json (as a param whose value equals it, or a solver value through 'from'); only integers and simple fractions may appear bare. Write the energy equation per unit volume so its F1 is the heat flux, and the water equation per unit volume so its F1 is the vapor mass flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $|\nabla\psi|$ | norm of the gradient of the grain field, sqrt(grad_psi_x^2+grad_psi_y^2+grad_psi_z^2), in the wetting term | $\mathrm{m^{-1}}$ | 3e+05 | introduced |
| $X(T)$ | pressure ratio p_vs(T)/p_vs(T_0) of S022 S4 | 1 | 1 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density over flat ice, S022 form, T in degrees C | $\mathrm{kg\,m^{-3}}$ | 0.000849 | introduced |
| $\rho_{vs0}$ | saturation vapor density at T_0 (parameters.json rho_vs) | $\mathrm{kg\,m^{-3}}$ | 0.000849 | introduced |
| $D_v(T)$ | vapor diffusivity in air, D_v0((T+T_abs0)/T_abs0)^n_D | $\mathrm{m^{2}\,s^{-1}}$ | 1.9e-05 | introduced |
| $D_v(T_0)$ | vapor diffusivity at T_0 (parameters.json D_v), used in tau_phi | $\mathrm{m^{2}\,s^{-1}}$ | 1.9e-05 | introduced |
| $n_D$ | temperature exponent of D_v (parameters.json D_exp) | 1 | 1.81 | introduced |
| $D_{heat}$ | mean thermal diffusivity (k_i/C_i+k_a/C_a)/2 | $\mathrm{m^{2}\,s^{-1}}$ | 7.8e-06 | introduced |
| $\lambda_\phi$ | phase-field coupling constant a_1 eps rho_i/(d_0 rho_vs0) (S015 S11) | 1 | 4.58e+09 | introduced |
| $\tau_\phi$ | phase-field relaxation time (S015 S11) | $\mathrm{s}$ | 5.86e+03 | introduced |
| $\beta$ | Hertz-Knudsen coefficient in density form (parameters.json beta), renamed because beta is a SymPy function | $\mathrm{s\,m^{-1}}$ | 7.33 | introduced |
| $\cos\theta$ | parameters.json cos_theta, used directly as a param (S026.Q1 option a) | 1 | 0 | introduced |
| $C(\psi,\phi)$ | volume-fraction heat capacity per unit volume | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 9.01e+05 | introduced |
| $k(\psi,\phi)$ | volume-fraction thermal conductivity | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.16 | introduced |
| $K_0$ | ASHRAE coefficient 0 (K2..K5 likewise, parameters.json ashrae_K2..K5) | $\mathrm{K}$ | -5.86e+03 | introduced |
| $\phi_{lo}^{solver}$ | solver lower phase bound, used as the lower bound of phi | 1 | 0 | introduced |
| $\phi_{hi}^{solver}$ | solver upper phase bound, used as the upper bound of phi | 1 | 1 | introduced |
| $f_{ice}$ | ice volume fraction (contract ice_fraction) | 1 | 0.5 | introduced |
| $f_{gas}$ | gas volume fraction (contract gas_fraction) | 1 | 0.5 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm, around $-20\,^\circ$C (work order).
- **A2.** A2: The derivation results S014 (water), S015 ($\phi$, with $\lambda_\phi$ and $\tau_\phi$), S016 (energy), S020 (fractions and test ranges) and S022 ($\rho_{vs}$) are taken as given and passed.
- **A3.** A3: In unit checks, the solver $T$ (degC) counts as a temperature difference from $0\,^\circ$C, so $T+T_{abs0}$ is in K (S022 A3).
- **A4.** A4: The solver phase bounds phase_lo and phase_hi are suitable bounds for $\phi$.

## Derivation

### S1. Fields, aux field and parameters

The fields are $\phi$ (1), $T$ (degC) and $\rho_v$ (kg m$^{-3}$), in that order, plus the aux field $\psi$ (default 1), whose gradient is available as grad_psi_x/y/z. Every numeric parameter is read from parameters.json by scratch/gen_model.py, so none is typed by hand. $\epsilon$ comes from the solver. $\beta$ is renamed beta_hk because beta is a SymPy function. $\cos\theta$ is the parameters.json entry cos_theta, used directly, and no function named cos_theta exists.

$$
u=(\phi,T,\rho_v),\quad \psi\ \text{aux},\quad \epsilon\leftarrow\text{solver},\quad \{\rho_i,\rho_a,b,\rho_{vs0},T_0,T_{abs0},K_0,K_2..K_5,D_{v0},n_D,D_v(T_0),k_{i,a,g},C_{i,a,g},L,d_0,\beta,a_1,a_2,\cos\theta\}\leftarrow\text{parameters.json}
$$

*Uses:* given. *Operation:* collect fields and parameters from S012, S013-S016, S020, S022 and parameters.json. *Checked by:* `check_params` in `scratch/check.py`: PARAMS: all values equal parameters.json: True; eps<-solver eps; cos_theta=0.0 (cos_theta equal); phase_lo, phase_hi <- solver

### S2. Helper functions

Write each material law as a function. $D_v$ comes from S013 S12, $X$ and $\rho_{vs}$ from S022 S4 and S6, $\lambda_\phi$, $\tau_\phi$ and $D_{heat}$ from S015 S11, and $C$ and $k$ from S016 S1 and S2. The $\epsilon$-dependent quantities keep their derivation names lambda_phi and tau_phi.

$$
\rho_{vs}=\frac{\rho_a b\rho_{vs0}X}{\rho_a b+\rho_{vs0}(1-X)},\ \lambda_\phi=\frac{a_1\epsilon\rho_i}{d_0\rho_{vs0}},\ \tau_\phi=\epsilon\lambda_\phi\Big[\frac{\beta}{a_1}+a_2\epsilon\Big(\frac{1}{D_{heat}}+\frac{1}{D_v(T_0)}\Big)\Big],\ D_v=D_{v0}\Big(\frac{T+T_{abs0}}{T_{abs0}}\Big)^{n_D}
$$

*Uses:* S1, given. *Operation:* substitution of the derivation formulas. *Checked by:* `check_functions` in `scratch/check.py`: FUNC rho_vs: model - S022 law = 0; FUNC D_v: model - S013 S12 = 0; FUNC lambda_phi, tau_phi, D_heat: model - S015 S11 = 0 0 0; FUNC C_vol, k_eff: model - S016 S1/S2 = 0 0

### S3. phi equation

This is the S015 result in the form $F_0-\nabla\cdot F_1$, with storage $\tau_\phi$ everywhere (the S015 S6 regularization), and the wetting term using the param cos_theta.

$$
F_0=\tau_\phi\partial_t\phi+\psi\phi(1-\phi)(1-2\phi)-\psi\lambda_\phi\phi^2(1-\phi)^2\frac{\rho_v-\rho_{vs}(T)}{\rho_i}-\epsilon\cos\theta|\nabla\psi|\phi(1-\phi),\quad F_1=\psi\epsilon^2\nabla\phi
$$

*Uses:* S2, given. *Operation:* split the S015 residual into F0 and F1. *Checked by:* `check_eq_phi` in `scratch/check.py`: EQ phi: model residual - S015 result_expr = 0

### S4. Energy equation

This is the S016 result per unit volume. $F_1=k\nabla T$ is in W m$^{-2}$ and is minus the physical heat flux, as the solver form requires.

$$
F_0=C(\psi,\phi)\partial_tT+\psi(C_i-C_a)(T+T_{abs0}-T_0)\partial_t\phi-L\rho_i\psi\partial_t\phi,\quad F_1=k(\psi,\phi)\nabla T
$$

*Uses:* S2, given. *Operation:* split the S016 residual into F0 and F1. *Checked by:* `check_eq_T` in `scratch/check.py`: EQ T: model residual - S016 result_expr = 0

### S5. Water equation

This is the S014 result per unit volume, with the ghost-vapor storage. $F_1$ is in kg m$^{-2}$ s$^{-1}$ and is minus the physical vapor mass flux.

$$
F_0=\psi\rho_i\partial_t\phi+\partial_t\rho_v,\quad F_1=\psi(1-\phi)D_v(T)\nabla\rho_v
$$

*Uses:* S2, given. *Operation:* split the S014 residual into F0 and F1. *Checked by:* `check_eq_rho_v` in `scratch/check.py`: EQ rho_v: model residual - S014 result_expr = 0

### S6. Units of every term

Check with pint that every $F_0$ term and $\nabla\cdot F_1$ have the units of their equation: 1 for $\phi$, J m$^{-3}$ s$^{-1}$ for $T$ and kg m$^{-3}$ s$^{-1}$ for $\rho_v$. In this check $T$ is treated as a temperature difference from $0\,^\circ$C (S022 A3).

$$
[F_0^\phi]=1,\ [F_1^\phi]=\mathrm{m};\quad [F_0^T]=\mathrm{J\,m^{-3}s^{-1}},\ [F_1^T]=\mathrm{W\,m^{-2}};\quad [F_0^{\rho_v}]=\mathrm{kg\,m^{-3}s^{-1}},\ [F_1^{\rho_v}]=\mathrm{kg\,m^{-2}s^{-1}}
$$

*Uses:* S3, S4, S5. *Operation:* dimensional analysis with pint. *Checked by:* `check_units` in `scratch/check.py`: UNITS eq phi: 4 F0 terms in 1: all True; F1 in m: True; div F1 in F0 units: True. eq T: 3 terms J/(m^3*s) True; F1 W/m^2 True. eq rho_v: 2 terms kg/(m^3*s) True; F1 kg/(m^2*s) True; all 9 functions have their declared units

### S7. Contract maps and round trip

These are the S020 fraction maps. The inverse $\phi=f_{ice}/\psi$ is the S020 form $f_{ice}/(f_{ice}+f_{gas})$, since $f_{ice}+f_{gas}=\psi$ identically. Because it divides by $\psi$, $\phi$ gets grain_value 0 (S015 A4, S020 S6). $T$ and $\rho_v$ map to themselves and need no grain value.

$$
f_{ice}=\psi\phi,\ f_{gas}=\psi(1-\phi),\ f_{ice}+f_{gas}=\psi;\qquad \phi=\frac{f_{ice}}{\psi}\ (\psi>0),\ \phi=0\ (\psi=0)
$$

*Uses:* given, S1. *Operation:* definition and inversion of the S020 map. *Checked by:* `check_contract` in `scratch/check.py`: CONTRACT: all from/to maps finite at psi in {0,1e-12,1e-6,1e-3,1} x share {0,0.5,1}: True; round trip contract->fields->contract max error where psi>0: 0.00e+00; fields->contract->fields: 0.00e+00; ice_fraction + gas_fraction - psi = 0; grain_value of phi = 0

### S8. Test ranges as plain numbers

The test ranges are the S020 ranges, each computed with a tool. $\phi\in[0,1]$. $T\in[2(T_0-T_{abs0}),0]=[-40,0]$ degC. $\rho_v\in[0,\rho_{vs}(0\,^\circ\mathrm C)]$, evaluated with the S022 law. None of the three is written as a symbolic expression.

$$
\phi\in[0,1],\quad T\in[-40,0]\ ^\circ\mathrm C,\quad \rho_v\in[0,\ 5.047249117\times10^{-3}]\ \mathrm{kg\,m^{-3}}
$$

*Uses:* S2, given. *Operation:* numerical evaluation with parameters.json values. *Checked by:* `check_test_range` in `scratch/check.py`: RANGE: 2(T0 - T_abs0) = -40.0 degC; rho_vs(0 C) from the model function = 0.005047249117166234; model rho_v test_range [0, 0.005047249117166228]; on T in [-40,0]: rho_vs in [1.0550e-04, 5.0472e-03], T+T_abs0 min 233.15 K

### S9. Format rules: names, literals, eps values

Confirm the format rules. No declared name is a SymPy, Python keyword or builtin name. No bare non-integer literal appears in any expression, and no pi or 180. Every token used is declared. The $\epsilon$-dependent quantities reproduce the S015 numbers and scale with $\epsilon$ as expected.

$$
\lambda_\phi(\epsilon_{par})=4.5781\times10^{9},\quad \tau_\phi(\epsilon_{par})=5.8604\times10^{3}\ \mathrm{s}
$$

*Uses:* S1, S2, S3, S4, S5, S7. *Operation:* token scan and numerical evaluation. *Checked by:* `check_literals` in `scratch/check.py`: LITERALS: bare non-integer literals in expressions: []; bare integers used: ['0','1','2','3']; NAMES (check_names): reserved/keyword clashes: []; undeclared tokens: []; pi: False, 180: False; EPS (check_eps_values): lambda_phi = 4.5781e+09, tau_phi = 5.8604e+03 s; SCHEMA (check_schema, manual; jsonschema not installed): problems found: []

## Result

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Every effect the derivations S013-S016, S020 and S022 neglected | No term was dropped or added in writing model.json: the SymPy checks show that each residual equals its derivation's result_expr exactly. |

## Questions

- {'text': 'The outputs of S023-S025 were not in inputs/, so I could carry over only the fixes the work order lists in items (1)-(7). Are there other fixes from those checks that model.json must include?', 'to': 'foreman'}
- {'text': 'The bounds of $\\phi$ are the solver params [phase_lo, phase_hi], whose values are not in my inputs. Exact bounds [0, 1] would cause domain errors at small Galerkin overshoots. $T$ and $\\rho_v$ have no bounds, because the schema needs two finite ends and parameters.json gives no upper end. Is that acceptable?', 'to': 'foreman'}
- {'text': "The jsonschema package is not installed, so model.json was checked against the schema only by a hand-written structural check (no problems found). The runner's own schema check should confirm it.", 'to': 'foreman'}
- {'text': "T is declared with units 'degC', and the unit checks treat $T+T_{abs0}$ as kelvin. If the runner's pint check rejects offset units in products such as $C\\,\\partial_tT$, should T be declared as 'delta_degC'?", 'to': 'foreman'}
- {'text': 'As in S013 and S016, $F_1$ is minus the physical flux, because the solver form is $F_0-\\nabla\\cdot F_1$ (the same as the format example $k\\nabla T$). Please confirm that the locked tests read it with that sign.', 'to': 'foreman'}
- {'text': 'from_contract writes $\\phi$ = ice_fraction/psi, as the schema example does. That equals the S020 form ice/(ice+gas) whenever the contract satisfies ice + gas = $\\psi$. Is that the intended form?', 'to': 'foreman'}

