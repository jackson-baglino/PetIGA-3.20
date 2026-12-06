# 20261124-110337_S060_model

Run `20261124-155949_20261124-110337_S060_model` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Repeat S059 with one change. S059 failed only the check 'every physical number is a value from parameters.json': the expression for functions.I_k contains a bare number reported as '21' (twice). Rewrite I_k so it contains no bare number except small integers and simple fractions. Every physical value must come in by name from parameters.json, for example the conductivities k_i and k_a or their ratio built from those names, and never as a typed or precomputed value. If a literal stands for a ratio or a constant that has been worked out, replace it with the expression in parameter names. Use log only if model_format.schema.json declares it. Otherwise write I_k with declared functions only, or say in the answer that this cannot be done. Do not add anything to parameters.json. Keep everything else as in S059: start from S044's model.json and keep lambda_phi unchanged. In tau_phi, drop the a2*eps*(1/D_heat+1/D_v) term and add S058's heat term with the names drho_vs0 and I_k. eps is read from the solver, and each eps-dependent quantity keeps its S058 name. Keep D_v0T if the function D_v(T) uses it. State the gas-side extrapolated reference convention (S058 A5) in the answer. The water and energy equations and the contract maps stay exactly as in S044. Do not tune toward any test.  Your inputs are in inputs/: goal.md (the goal brief; sections 6 and 7 define the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads) and model_example.json (a small valid example: heat conduction through grains), the chosen model (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation of the chosen model in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the fixed grain field psi as an aux field, the parameters (numbers from parameters.json with their units, or solver values through 'from'), helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field. The grain fraction is 1 - psi, so ice_fraction + gas_fraction must equal psi everywhere. Inside a grain (psi = 0) a field may have no meaning, and a map such as ice_fraction/psi is 0/0 there: give such a field a 'grain_value' (its value where psi = 0, e.g. "0"), which from_contract uses at psi = 0 and nowhere else; every contract map must give finite values at psi = 0. Temperatures in the solver are in degrees C (temp0 = -20). The unknowns must include T (degrees C) and rho_v (kg m^-3) under exactly those names. Every physical number must be a value from parameters.json (as a param whose value equals it, or a solver value through 'from'); only integers and simple fractions may appear bare. Write the energy equation per unit volume so its F1 is the heat flux, and the water equation per unit volume so its F1 is the vapor mass flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $r$ | conductivity ratio k_i/k_a, a model.json function built from the parameter names k_i and k_a | 1 | 114 | introduced |
| $s$ | shifted ratio r - 1 (written inline as (k_r - 1) in model.json) | 1 | 114 | introduced |
| $I_k$ | dimensionless heat integral of S058 S7, int_0^1 (1-p)^2(6p^2+3p+1)/(1+(r-1)p) dp | 1 | 0.0415 | introduced |
| $p$ | integration variable of I_k (phase-field value across the layer) | 1 | 0.5 | introduced |
| $\rho_{vs}'(T_0)$ | slope of the saturation vapor density at T_0 (S058 S9) | $\mathrm{kg\,m^{-3}\,K^{-1}}$ | 8.15e-05 | introduced |
| $\tau_\phi$ | phase-field relaxation time (S058 name) | $\mathrm{s}$ | 5.76e+03 | introduced |
| $\lambda_\phi$ | phase-field coupling constant (S015/S058 name, unchanged) | 1 | 4.58e+09 | introduced |
| $\beta$ | Hertz-Knudsen coefficient, density form (parameters.json beta; model.json name beta_hk) | $\mathrm{s\,m^{-1}}$ | 7.33 | introduced |
| $L$ | latent heat of sublimation | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $\epsilon$ | interface width, read from the solver | $\mathrm{m}$ | 8.58e-07 | introduced |
| $a_1$ | thin-interface constant (parameters.json a1 = 5) | 1 | 5 | introduced |
| $k_i$ | thermal conductivity of ice | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 2.29 | introduced |
| $k_a$ | thermal conductivity of air | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 0.02 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm, around $-20\,^\circ$C, as in the brief.
- **A2.** A2: Reference convention (S058 A5): the sharp-interface kinetic law refers to the gas-side outer fields $\rho_v$ and $T$ extrapolated to the $\phi=1/2$ level set. The heat term of $\tau_\phi$ depends on this convention, at the $5.6\times10^{-5}$ level.

## Derivation

### S1. Factor the S058 numerator

The S058 closed form of $I_k$ has the integers 21 and 10, which the format check rejected. The cubic factors as $3(r-1)(r^2-6r+1)$. Shifting to $s=r-1$ turns both quadratics into polynomials whose coefficients are at most 6.

$$
3r^3-21r^2+21r-3=3s\,(s^2-4s-4),\qquad r^2-5r+10=s^2-3s+6,\qquad s=r-1
$$

*Uses:* given. *Operation:* factor the cubic; substitute $r=s+1$ into the quadratics. *Checked by:* `check_s1` in `scratch/check.py`: S1: cubic - 3(r-1)(r^2-6r+1) = 0 ; r^2-6r+1 - (s^2-4s-4) at r=s+1 = 0 ; r^2-5r+10 - (s^2-3s+6) at r=s+1 = 0

### S2. I_k with only small integers

Substitute S1 into the S058 closed form. In model.json, $r$ is the function k_r = k_i/k_a and $s$ is written as (k_r - 1), so the conductivities come in only by name. log is one of the functions the schema allows. The new form is identical to S058's form and agrees with direct quadrature.

$$
I_k=\frac{3s(s^2-4s-4)+2r^2(s^2-3s+6)\ln r}{2s^5}=0.0415149867\ \text{at } r=k_i/k_a=114.5
$$

*Uses:* S1, given. *Operation:* substitution of S1 into the S058 closed form of $I_k$. *Checked by:* `check_s2` in `scratch/check.py`: S2: simplify(I_k(model) - I_k(S058)) = 0; r = 114.5; I_k(model) = 0.0415149867; quadrature = 0.0415149867; rel diff = 0.0e+00; r = 2, 0.5, 10 also match quadrature to 1e-10; bare numbers in I_k: ['1', '2', '3', '4', '5', '6']

### S3. tau_phi, lambda_phi and drho_vs0 as in S058

In tau_phi, the term $a_2\epsilon(1/D_{heat}+1/D_v)$ is dropped and S058's heat term is added. lambda_phi is kept from S044 unchanged, and drho_vs0 is the S058 S9 formula in parameter names. SymPy confirms each one equals the S058 result. The convention behind tau_phi is the one from S058 A5: the sharp-interface kinetic law uses the gas-side outer fields $\rho_v$ and $T$, extrapolated to the $\phi=1/2$ level.

$$
\tau_\phi=\epsilon\lambda_\phi\Big(\frac{\beta}{a_1}+\frac{\rho_{vs}'(T_0)L\epsilon I_k}{a_1k_a}\Big),\quad \lambda_\phi=\frac{a_1\epsilon\rho_i}{d_0\rho_{vs}(T_0)}
$$

*Uses:* S2, given, A1. *Operation:* substitution into the S058 result; compare with SymPy. *Checked by:* `check_s3` in `scratch/check.py`: S3: tau_phi(model) - tau_phi(S058) = 0 ; lambda_phi unchanged from S044: True ; drho_vs0(model) - S058 S9 = 0

### S4. Values and units

Evaluate the helper functions at the parameters.json values and check their units with pint. The values reproduce S058 (tau_phi = 5764.091 s), and the heat term is $5.6\times10^{-5}$ of the leading term.

$$
\rho_{vs}'(T_0)=8.1521\times10^{-5}\,\mathrm{kg\,m^{-3}K^{-1}},\ \tau_\phi=5.764091\times10^{3}\,\mathrm s,\ [\beta/a_1]=[\rho_{vs}'L\epsilon/(a_1k_a)]=\mathrm{s\,m^{-1}}
$$

*Uses:* S3. *Operation:* numerical evaluation; pint unit check of every term. *Checked by:* `check_s4` in `scratch/check.py`: S4: drho_vs0 = 8.152100e-05, I_k = 4.15149867e-02, lambda_phi = 4.578147e+09, tau_phi = 5.764091e+03 s; heat part / leading = 5.6056e-05; bracket terms of drho_vs0 all 1/kelvin; drho_vs0 -> kg/(K m^3); k_i/k_a dimensionless; tau bracket terms s/m, s/m; tau_phi -> second

### S5. Everything else unchanged from S044

The phi, energy and water equations, the fields, the aux field and both contract maps are identical to S044. The only things removed are those the new tau_phi no longer uses: the param a2 and the function D_heat. D_v0T is removed too, because $D_v(T)$ uses $D_{v0}$, $T_{abs0}$ and $n_D$, not D_v0T.

$$
F_0,F_1\ (\phi,T,\rho_v),\ \text{to/from contract}=\text{S044};\quad \text{removed: }a_2,\ D_{heat},\ D_{v0T}
$$

*Uses:* S3. *Operation:* compare model.json with inputs/S044_model.json. *Checked by:* `check_s5` in `scratch/check.py`: S5: equations identical to S044: phi, T, rho_v True; to_contract/from_contract identical: True; fields, aux identical: True; functions changed/added: drho_vs0, k_r, I_k, tau_phi; removed: D_heat; params removed: D_v0T, a2

### S6. Names, values and bare numbers

Every param value equals its parameters.json entry. Every name is declared before it is used, and every param is used. Across all functions and equations, the only bare numbers are the integers 1 to 6. Schema validation could not run because jsonschema is not installed.

$$
\text{bare numbers}\subset\{1,2,3,4,5,6\}
$$

*Uses:* S5. *Operation:* scan model.json. *Checked by:* `check_s6` in `scratch/check.py`: S6: params whose value differs from parameters.json: []; undeclared names: []; unused params: []; bare numbers in all functions and equations: ['1', '2', '3', '4', '5', '6']; jsonschema not installed

### S7. eps scaling and grain finiteness

tau_phi must scale as $\epsilon^2$ at leading order, and every helper must stay finite in a grain ($\psi=0$).

$$
\tau_\phi(\epsilon/2)/\tau_\phi(\epsilon)=0.249993
$$

*Uses:* S4. *Operation:* evaluate at $\epsilon/2$ and at $\psi=0$. *Checked by:* `check_s7` in `scratch/check.py`: S7: tau_phi(eps/2)/tau_phi(eps) = 0.249993 (leading 0.25); functions at psi=0 finite: True

## Result

$$
I_k=\frac{3s\,(s^2-4s-4)+2r^2\,(s^2-3s+6)\ln r}{2s^5},\quad r=\frac{k_i}{k_a},\ s=r-1;\qquad \tau_\phi=\epsilon\lambda_\phi\Big(\frac{\beta}{a_1}+\frac{\rho_{vs}'(T_0)\,L\,\epsilon\,I_k}{a_1k_a}\Big)
$$

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Gas-gradient offset $-\rho_{vs}'(T_0)\epsilon I_k(r-1)G_a$ found in S058 S11 | Not representable in $\tau_\phi$, because it scales with $G_a$, not with $v$. It is left out of model.json, as in S058; that step reported it as an open finding. |
| Round-off in $I_k$ for $r$ near 1 | Cancellation in the $s^5$ denominator occurs only when $k_i\approx k_a$. At $r=114.5$ the closed form matches quadrature to $10^{-10}$. |

## Questions

- {'text': "Removed from model.json because the new tau_phi no longer uses them: the param a2, the param D_v0T and the function D_heat. Please confirm that this matches S059. I did not have S059's model.json, so I rebuilt it from S044 plus S058 as the work order describes.", 'to': 'foreman'}
- {'text': 'The schema could not be validated with jsonschema, because it is not installed in the sandbox. The script check of the model should confirm it.', 'to': 'foreman'}
- {'text': 'No instructions were found in the input files.', 'to': 'foreman'}

