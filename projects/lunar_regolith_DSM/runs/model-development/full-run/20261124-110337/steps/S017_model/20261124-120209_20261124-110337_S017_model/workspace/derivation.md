# 20261124-110337_S017_model

Run `20261124-120209_20261124-110337_S017_model` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Write model.json for chosen candidate C in the required format (brief section 6), using only the passing derivations: the water equation from S013 with the S014 regularization, the phi equation from S015 and the energy equation from S016. Fields: T (degrees C), rho_v (kg m^-3), phi, plus the fixed psi and its gradient, each with units. Write the water equation per unit volume, with F1 the vapor mass flux. Write the energy equation per unit volume, with F1 the heat flux. Take every physical number from parameters.json. Read eps from the solver ('from': 'eps'). Give every eps-dependent quantity the name it has in the derivation step that derived it. Give the contract translation both ways: ice fraction, gas fraction, T and rho_v from the fields, and each field from the contract quantities and psi, consistent with S013 step 1. Include the reduction at psi = 1 and the free energy if the derivation gives one. Invent no values or terms that are not in the derivations. Record every doubt as a question.  Your inputs are in inputs/: goal.md (the goal brief; sections 6 and 7 define the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads) and model_example.json (a small valid example: heat conduction through grains), the chosen model (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation of the chosen model in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the fixed grain field psi as an aux field, the parameters (numbers from parameters.json with their units, or solver values through 'from'), helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field. The grain fraction is 1 - psi, so ice_fraction + gas_fraction must equal psi everywhere. Temperatures in the solver are in degrees C (temp0 = -20). The unknowns must include T (degrees C) and rho_v (kg m^-3) under exactly those names. Every physical number must be a value from parameters.json (as a param whose value equals it, or a solver value through 'from'); only integers and simple fractions may appear bare. Write the energy equation per unit volume so its F1 is the heat flux, and the water equation per unit volume so its F1 is the vapor mass flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $T_K$ | absolute temperature T + T_abs0 (model.json function) | $\mathrm{K}$ | 253 | introduced |
| $p_{vs}(T_0)$ | ASHRAE saturation pressure at T_0, recovered from rho_vs0 = rho_a b p_vs0/(p_atm - p_vs0) | $\mathrm{Pa}$ | 103 | introduced |
| $p_{vs}(T)$ | ASHRAE saturation pressure over ice, written relative to T_0 | $\mathrm{Pa}$ | 103 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density over flat ice (S015) | $\mathrm{kg\,m^{-3}}$ | 0.000849 | introduced |
| $\rho_{vs}(T_0)$ | parameters.json rho_vs | $\mathrm{kg\,m^{-3}}$ | 0.000849 | introduced |
| $D_v(T)$ | vapor diffusivity D_v0 ((T+T_abs0)/T_abs0)^n_D (S013 S12) | $\mathrm{m^{2}\,s^{-1}}$ | 1.9e-05 | introduced |
| $D_v(T_0)$ | parameters.json D_v, used in tau_phi | $\mathrm{m^{2}\,s^{-1}}$ | 1.9e-05 | introduced |
| $D_{heat}$ | (k_i/C_i + k_a/C_a)/2 (S015 S11) | $\mathrm{m^{2}\,s^{-1}}$ | 7.78e-06 | introduced |
| $\lambda_\phi$ | phase-field coupling, a1 eps rho_i/(d0 rho_vs0) (S015 S11) | 1 | 4.58e+09 | introduced |
| $\tau_\phi$ | phase-field relaxation time (S015 S11) | $\mathrm{s}$ | 5.86e+03 | introduced |
| $\cos\theta$ | cosine of the Young contact angle, 0 at theta = 90 degree | 1 | 0 | introduced |
| $|\nabla\psi|$ | norm of the grain-field gradient | $\mathrm{m^{-1}}$ | 1e+06 | introduced |
| $C(\psi,\phi)$ | volume-fraction heat capacity (S016 S1) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 9.01e+05 | introduced |
| $k(\psi,\phi)$ | volume-fraction conductivity (S016 S2) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.16 | introduced |
| $f_{ice}$ | contract ice fraction | 1 | 0.5 | introduced |
| $f_{gas}$ | contract gas fraction | 1 | 0.5 | introduced |
| $R_\phi$ | phi residual | 1 | 0 | introduced |
| $R_E$ | energy residual | $\mathrm{J\,m^{-3}\,s^{-1}}$ | 0 | introduced |
| $R_r$ | water residual | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 0 | introduced |
| $\tilde F$ | nondimensional free energy of the phi equation (S015) | $\mathrm{m^{3}}$ | 1e-18 | introduced |
| $n_D$ | exponent of D_v (parameters.json D_exp) | 1 | 1.81 | introduced |
| $K_0,\dots,K_5$ | ASHRAE coefficients (parameters.json) | $\mathrm{K^n}$ | 1 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm, around $-20\,^\circ$C (work order).
- **A2.** A2: The passing derivations S013+S014 (water), S015 (phi) and S016 (energy) are taken as given, with their open foreman questions answered as each assumed: $\xi_T=\xi_v=1$, $T_{ref}=T_0$, and the solver sign $F_1=k\nabla T$ and $F_1=\psi(1-\phi)D_v\nabla\rho_v$ (the same convention as model_example.json).

## Derivation

### S1. Fields, aux and parameters

The unknowns are $\phi$, $T$ (degrees C) and $\rho_v$, plus the aux field $\psi$. Every parameter value is taken from parameters.json, and $\epsilon$ comes from the solver. The check matches each parameter value with a parameters.json entry and lists every bare number used in the expressions.

$$
(\phi,T,\rho_v;\ \psi),\quad \epsilon\leftarrow\text{solver}
$$

*Uses:* given. *Operation:* transcription of parameters.json; eps through from: eps. *Checked by:* `check_params` in `scratch/check.py`: PARAMS: not found in parameters.json: []; BARE numbers in expressions: ['0','1','10','11','2','3','9'] (check_bare_numbers)

### S2. Saturation density in a dimensionally clean form

The ASHRAE law $\exp(K_0/T+K_1+\dots+K_5\ln T)$ Pa takes the logarithm of a temperature in K and has an implicit 1 Pa factor. Divide it by its value at $T_0$: $K_1$ cancels, and $p_{vs}(T_0)$ follows exactly from $\rho_{vs}(T_0)$ by inverting $\rho_{vs}=\rho_a b\,p_{vs}/(p_{atm}-p_{vs})$. The result is the same law, with every term carrying units.

$$
p_{vs}(T)=\frac{p_{atm}\rho_{vs}(T_0)}{\rho_ab+\rho_{vs}(T_0)}\exp\Big[K_0\big(\tfrac1{T_K}-\tfrac1{T_0}\big)+K_2(T_K-T_0)+K_3(T_K^2-T_0^2)+K_4(T_K^3-T_0^3)+K_5\ln\tfrac{T_K}{T_0}\Big],\ \rho_{vs}=\frac{\rho_abp_{vs}}{p_{atm}-p_{vs}}
$$

*Uses:* given. *Operation:* divide by the value at T0; invert the rho_vs relation at T0. *Checked by:* `check_material_laws` in `scratch/check.py`: RHOVS: rel diff vs direct ASHRAE 1.41e-15 (-20 C), 1.04e-15 (-25 C), 2.23e-15 (-15 C); rho_vs(T0) = parameters.json rho_vs; D_v(T0) = parameters.json D_v; LAMBDA_PHI = 4.57815e+09, TAU_PHI = 5.86043e+03 s

### S3. phi equation

Transcribe the S015 result, including the regularized storage $\tau_\phi\partial_t\phi$ and the formulas for $\lambda_\phi$ and $\tau_\phi$ under their S015 names. The check rebuilds $F_0-\nabla\cdot F_1$ from model.json and subtracts the S015 result_expr, with $\cos\theta$ kept symbolic.

$$
F_0=\tau_\phi\partial_t\phi+\psi\phi(1-\phi)(1-2\phi)-\psi\lambda_\phi\phi^2(1-\phi)^2\frac{\rho_v-\rho_{vs}(T)}{\rho_i}-\epsilon\cos\theta|\nabla\psi|\phi(1-\phi),\ F_1=\psi\epsilon^2\nabla\phi
$$

*Uses:* S1, S2, given. *Operation:* transcription and SymPy comparison. *Checked by:* `check_phi` in `scratch/check.py`: PHI: model residual - S015 result = 0; cos_theta function in model.json = 0; cos(90 deg) = 0

### S4. Water equation per unit volume

Transcribe the S013 water equation with the S014 regularization. $F_1$ is the vapor mass flux in the solver's sign. The check compares the residual with the S014 result_expr.

$$
F_0=\psi\rho_i\partial_t\phi+\partial_t\rho_v,\quad F_1=\psi(1-\phi)D_v(T)\nabla\rho_v
$$

*Uses:* S1, S2, given. *Operation:* transcription and SymPy comparison. *Checked by:* `check_water` in `scratch/check.py`: WATER: model residual - S014 result = 0

### S5. Energy equation per unit volume

Transcribe the S016 result. $F_1=k\nabla T$ is the heat flux in the solver's sign, the same as in the brief's calibration example. The check compares the residual with the S016 result_expr.

$$
F_0=C\partial_tT+\psi(C_i-C_a)(T+T_{abs0}-T_0)\partial_t\phi-L\rho_i\psi\partial_t\phi,\quad F_1=k\nabla T
$$

*Uses:* S1, given. *Operation:* transcription and SymPy comparison. *Checked by:* `check_energy` in `scratch/check.py`: ENERGY: model residual - S016 result = 0

### S6. Units of every term

Use pint to check that every $F_0$ term of an equation has one unit, and that $\nabla\cdot F_1$ has the same unit. $T$ is treated as a kelvin-sized quantity, since only differences and $T+T_{abs0}$ appear.

$$
[R_\phi]=1,\ [R_E]=\mathrm{J\,m^{-3}\,s^{-1}},\ [F_1^E]=\mathrm{W\,m^{-2}},\ [R_r]=\mathrm{kg\,m^{-3}\,s^{-1}},\ [F_1^w]=\mathrm{kg\,m^{-2}\,s^{-1}}
$$

*Uses:* S3, S4, S5. *Operation:* dimensional analysis with pint. *Checked by:* `check_units` in `scratch/check.py`: UNITS phi: F0 terms dimensionless, div F1 dimensionless; T: F0 terms kg/(m s^3), F1 kg/s^3 (W/m^2); rho_v: F0 terms kg/(m^3 s), F1 kg/(m^2 s); p_vs exponent terms all dimensionless

### S7. Contract translation both ways

From S013 step S1: the ice fraction is $\psi\phi$, the gas fraction is $\psi(1-\phi)$, and $\phi=f_{ice}/(f_{ice}+f_{gas})$. $T$ and $\rho_v$ map to themselves. The round trip is exact wherever $\psi>0$. At $\psi=0$ the expression for $\phi$ is $0/0$ (see questions).

$$
f_{ice}=\psi\phi,\ f_{gas}=\psi(1-\phi),\ \phi=\frac{f_{ice}}{f_{ice}+f_{gas}}
$$

*Uses:* given. *Operation:* definition and inversion of the volume fractions. *Checked by:* `check_roundtrip` in `scratch/check.py`: ROUNDTRIP: max error over 1000 states (psi in [1e-6,1]) = 1.11e-16; at psi = 0 the phi rule is 0/0

### S8. Reduction at psi = 1

Set $\psi=1$ in the model.json residuals. The $\phi$ equation then equals the current code's equation, and the water equation equals $\rho_i$ times Kaempfer & Plapp Eq. 35. The energy differences are those stated in S016 S10. The reduction and the S015 free energy are written into the description, because the schema has no field for them.

$$
R_\phi|_{\psi=1}-R_{cur}=0,\quad R_r|_{\psi=1}-\rho_iR_{KP35}=0
$$

*Uses:* S3, S4. *Operation:* substitute psi = 1 and subtract. *Checked by:* `check_reduction` in `scratch/check.py`: REDUCTION phi(psi=1) - current code = 0; REDUCTION water(psi=1) - rho_i*KP35 = 0

### S9. Format

Check model.json against the schema by hand, since jsonschema is not installed: required keys, name patterns, every name declared, and the contract keys. The check also tests how pint treats the solver unit degC.

$$
\text{model.json}\in\text{schema}
$$

*Uses:* S1, S3, S4, S5, S7. *Operation:* structural check. *Checked by:* `check_schema` in `scratch/check.py`: SCHEMA: undeclared names []; manual structural check passed; PINT degC + K raises OffsetUnitCalculusError

## Result

$$
\text{model.json: } R_\phi=\tau_\phi\partial_t\phi+\psi f'(\phi)-\psi\lambda_\phi g(\phi)\tfrac{\rho_v-\rho_{vs}(T)}{\rho_i}-\epsilon\cos\theta|\nabla\psi|\phi(1-\phi)-\nabla\cdot(\psi\epsilon^2\nabla\phi),\ R_E=C\partial_tT+\psi(C_i-C_a)(T+T_{abs0}-T_0)\partial_t\phi-L\rho_i\psi\partial_t\phi-\nabla\cdot(k\nabla T),\ R_r=\psi\rho_i\partial_t\phi+\partial_t\rho_v-\nabla\cdot(\psi(1-\phi)D_v(T)\nabla\rho_v)
$$

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Wetting term at $\theta\neq90^\circ$ | Kept in $F_0$, but $\cos\theta$ is the exact value 0 at the parameters.json $\theta=90^\circ$, so the term is zero in the code. |
| Every effect that S013 to S016 neglected | Not revisited here; the model contains exactly the terms of those results (check_phi, check_water and check_energy give a difference of 0). |

## Questions

- {'text': '$\\cos\\theta$ is written as a function with the integer expression 0, its exact value at $\\theta=90^\\circ$. The expression language has no $\\pi$, and a parameter in degrees would be passed to C cos() as 90 rad. To allow other angles, should the foreman add $\\cos\\theta$ as a parameter, or should codegen convert degrees?', 'to': 'foreman'}
- {'text': "T is declared with units 'degC', as the work order requires. pint raises OffsetUnitCalculusError on degC + K, and the term $T+T_{abs0}$ appears in $D_v$, $\\rho_{vs}$ and the energy equation. model_example.json declares T as 'K'. Which unit string does the grader's unit check expect?", 'to': 'foreman'}
- {'text': 'from_contract gives $\\phi=f_{ice}/(f_{ice}+f_{gas})$, which is $0/0$ where $\\psi=0$ exactly. No continuous expression can be exact for every $\\psi>0$ and still finite at $\\psi=0$. Should the initial-state script set $\\phi=0$ where $\\psi=0$ (S015 A4), or is $\\psi>0$ guaranteed in the geometry files?', 'to': 'foreman'}
- {'text': 'The schema has no key for a free energy or a reduction, so both are in the top-level description string. Where does the free-energy-decrease script read the free energy from?', 'to': 'foreman'}
- {'text': 'Bounds: $T\\in[-T_{abs0},0]$ ($T_K>0$ for the logarithm; no liquid water in the model) and $\\rho_v\\in[0,\\rho_i]$, a loose physical upper bound. I gave $\\phi$ no bounds: it is physically in [0,1], but the phase field overshoots by round-off, and a domain error there could stall the line search. Are these choices accepted?', 'to': 'foreman'}
- {'text': '$\\rho_{vs}(T)$ is written relative to $T_0$, with $p_{vs}(T_0)$ recovered from parameters.json rho_vs, so that every term has units. $K_1$ then cancels and is not a parameter. The law agrees with the direct ASHRAE form to $2\\times10^{-15}$. Is this rewrite accepted?', 'to': 'foreman'}
- {'text': 'Questions still open from S013 to S016: the sign of $F_1$ (I followed model_example.json, $F_1=k\\nabla T$), $\\xi_v=\\xi_T=1$, $T_{ref}=T_0$, the arithmetic-mean conductivity, and the grain values marked unverified. No instructions were found in the input files.', 'to': 'foreman'}

