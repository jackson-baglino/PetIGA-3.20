# 20261125-201254_S082_model

Run `20261126-194752_20261125-201254_S082_model` · status **blocked** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Write model.json from S078. Use fields psi_s, phi, rho_v, T. Use the S078 normal-enhanced mobility (a_e = 0.5538925) and the G_lim floor exactly as derived. Take resolution lengths, h_b, mesh rules and bounds from S048/S049/S050/S071. (1) Cite S080 for b0-b3. Cite S060 for the exponent 1.81. For D(0,1), cite any passing claim (S055, S053, S034, S076) whose quote contains its number. For 273.15 K, use parameters.json if it has it, or else a passing claim whose quote contains it. Cite only quotes that contain the number. If a number has none, return blocked and name it. (2) For each field, give the forward and back contract maps and its value inside grains. (3) Record these ledger answers as notes. Restart from contract quantities needs backward Euler, or a first step that re-initializes the rate vector. Solver condition: in bulk ice the Newton tolerance on phi keeps \|grad phi\| W well below c_n sqrt(delta_a); state the leak if it is violated. Derived choices: the mobility, eps_F, and the floor rho_fl = eps_rho rho_vs. The floor's rate effect is at most eps_rho/eps_v. The undershoot is an estimate, not a proof. Keep the field bound rho_v in [0, rho_i]. Known limit: slab shortening 4.12 um. The thinnest ice leaking at most 1% is 7.2 um at alpha_c = 1e-4 and 4.4 um at alpha_c = 1e-3. The delta_a bound is 1.907e-5 and delta_a = 1e-5. Max(phi_t, 0) and Max(rho_v, rho_fl) need a piecewise Jacobian. No declared Max/Min/Abs; matching units inside them; no reserved names or bare 'e'.  Your inputs are in inputs/: goal.md (the goal brief; section 7 defines the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads), model_example.json (a small valid example of the format only: heat conduction in one uniform material, with made-up properties), the chosen approach (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the grain geometry as the aux field pore_mask, the parameters, helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field.  Parameters: a number from parameters.json is a param whose value equals it; a number from the literature is a param with its value and "source": "<read step id>:<claim id>" of a quote-checked claim whose quote contains that number (a power-of-ten unit conversion is allowed); the run temperature is read with "from": "temp0" (in degrees C); alpha_c and the contact angle theta (in radians) are params with "condition"; a numerical length is a param with "resolution": its derived bounds and its value rule as expressions in the params, its mesh rule (elements across one such length) and the derivation steps they come from. Only integers and simple fractions may appear bare; pi is available by name. Conditions and resolution lengths have no value in the file: the solver sets them for each simulation.  pore_mask is the gridded grain geometry (1 in the pore space, 0 in a grain), sampled at the mesh nodes; how the model uses it is yours. ice_fraction and gas_fraction are the local volume fractions of ice and gas, each between 0 and 1 with ice_fraction + gas_fraction <= 1 (the rest is grain); for a model with sharp interfaces they are 0 or 1. Inside a grain a field may have no meaning and a map may be 0/0 there: give such a field a 'grain_value' (its value where pore_mask = 0), which from_contract uses there and nowhere else; every contract map must give finite values where pore_mask = 0. Temperatures in the solver are in degrees C. Write each conserved quantity's equation per unit volume so that its F1 is the physical flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $b_0$ | constant term of Murphy and Koop Eq. (7), ln p_ice = b0 + b1/T + b2 ln T + b3 T (printed 9.550426) | 1 | 9.55 | introduced |
| $b_1$ | coefficient of 1/T in Murphy and Koop Eq. (7) (printed -5723.265) | $\mathrm{K}$ | -5.72e+03 | introduced |
| $b_2$ | coefficient of ln T in Murphy and Koop Eq. (7) (printed 3.53068) | 1 | 3.53 | introduced |
| $b_3$ | coefficient of T in Murphy and Koop Eq. (7) (printed -0.00728332) | $\mathrm{K^{-1}}$ | -0.00728 | introduced |
| $D(0,1)$ | Massman diffusivity of water vapor in air at 0 degC and 1 atm (0.2178 cm^2 s^-1 = 2.178e-5 m^2 s^-1) | $\mathrm{m^{2}\,s^{-1}}$ | 2.18e-05 | introduced |
| $n_D$ | Massman temperature exponent of the diffusivity (1.81) | 1 | 1.81 | introduced |
| $T_{abs}$ | offset between degrees Celsius and kelvin, 273.15 K, used to convert the solver temperature to kelvin and as T_0 in the Massman law | $\mathrm{K}$ | 273 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm, with the temperature range and conditions of the brief (task.json).
- **A2.** A2: A citation is valid only if the claim's quote_check.ok is true and its quote contains the number, allowing a power-of-ten unit conversion (task.json rule (1) and the parameter rules).

## Derivation

### S1. parameters.json does not hold the literature numbers or 273.15

The work order says to take 273.15 K from parameters.json if it is there, and otherwise from a passing claim. parameters.json gives $T_m=0$ in degrees C and nothing else in kelvin. None of $b_0$ to $b_3$, $D(0,1)$ or $n_D$ appears there either, so every one of them needs a quote-checked claim.

$$
\{b_0,b_1,b_2,b_3,D(0,1),n_D,T_{abs}\}\cap\mathrm{parameters.json}=\varnothing
$$

*Uses:* given. *Operation:* text search of parameters.json for each required number. *Checked by:* `check_s1` in `scratch/check.py`: S1: numbers found in parameters.json: {'b0': [], 'b1': [], 'b2': [], 'b3': [], 'D01': [], 'n_D': [], 'T_abs': []}

### S2. Audit of the claims each number may cite

For each number I list the claims in the allowed read steps whose quote contains the number, and keep only those whose quote check passed. $n_D=1.81$ has S060:massman_1998_f7c2-c005, and $T_{abs}=273.15$ has S080:murphy_2005_322a-c007 (Table C1 row). $b_0$ to $b_3$ appear only in the quote of S080:murphy_2005_322a-c002, and $D(0,1)=0.2178$ appears only in S053:massman_1998_f7c2-c001. Both of those failed the quote check.

$$
\#\{\text{passing claims whose quote contains }x\}=\begin{cases}0,&x\in\{b_0,b_1,b_2,b_3,D(0,1)\}\\1,&x\in\{n_D,T_{abs}\}\end{cases}
$$

*Uses:* S1, given. *Operation:* filter claims by step, by quote_check.ok and by whether the quote contains the number. *Checked by:* `check_s2` in `scratch/check.py`: S2: b0..b3: passing [] ; check failed ['S080:murphy_2005_322a-c002'] ; D01: passing [] ; check failed ['S053:massman_1998_f7c2-c001'] ; n_D: passing ['S060:massman_1998_f7c2-c005'] ; T_abs: passing ['S080:murphy_2005_322a-c007'] (S053/S076 c004 failed)

### S3. Rule (1) stops the model file

The work order says to cite only quotes that contain the number, and to return blocked and name any number that has none. $\rho_{vs}(T)$ needs $b_0$ to $b_3$, and $D_v(T)$ needs $D(0,1)$. Every equation uses both, so I cannot write a valid model.json without them. I wrote no model.json; the rest of the inputs (S078 equations, S048/S049/S050/S071 bounds and value rules) are read and ready to use.

$$
\rho_{vs}=\frac{m_w}{k_BT}\exp\Big(b_0+\frac{b_1}{T}+b_2\ln T+b_3T\Big),\quad D_v=D(0,1)\Big(\frac{T}{T_{abs}}\Big)^{n_D}:\ b_0,b_1,b_2,b_3,D(0,1)\ \text{uncited}
$$

*Uses:* S2. *Operation:* apply rule (1) of the work order. *Checked by:* none (A decision step that applies the work order's rule to the S2 result; no algebra to check.)

## Result

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| none | |

## Questions

- {'to': 'foreman', 'text': "Blocked by rule (1): no passing claim has a quote that contains the Murphy-Koop Eq. (7) coefficients b0 = 9.550426, b1 = -5723.265, b2 = 3.53068, b3 = -0.00728332. The only quote with them is S080:murphy_2005_322a-c002, and its quote check failed (likely the Unicode minus signs and the equation line). c001 passes, but its quote ('With temperature in K and pressure in Pa the result is:') holds no number. How should this be settled?", 'options': ['Re-read Murphy 2005 p.4 with a quote of 8+ words of text-layer prose or digits that contains the coefficients', 'Accept the c001 citation for the coefficients printed in its equation field (this relaxes rule (1))', 'Derive b0-b3 by fitting the four passing Table C1 values (c006: 180, 210 K; c007: 273.15, 273.16 K) and cite those']}
- {'to': 'foreman', 'text': "Blocked by rule (1): no passing claim in S055, S053, S034 or S076 has a quote that contains D(0,1) = 0.2178 cm^2/s. The only one is S053:massman_1998_f7c2-c001 ('are the same ( = 0.2178 cm2 s−1) primarily because the difference'), and its check failed. S060:massman_1998_f7c2-c009 is also failing and holds no number. Please schedule a re-read of Massman 1998 (the Table 2 water-vapor row, or the sentence with 0.2178) that gets a passing quote, or name another passing source."}
- {'to': 'foreman', 'text': "These numbers are covered and ready: 1.81 cites S060:massman_1998_f7c2-c005. 273.15 cites S080:murphy_2005_322a-c007 (a Table C1 row whose quote begins '273.15'; parameters.json has only T_m = 0 degC). Please confirm that a table-row quote is an acceptable source for the C-to-K offset, since it is the row label and not a stated conversion."}
- {'to': 'foreman', 'text': "For the rerun, please confirm what 'h_b' means. I read it as the 4.10 budget mesh spacing h = 0.16518 um (S048 S12, h_bud). It would be a value param, with W = c_W h_b (1 element per W), xi_g = 0.7129 h_b (0.7129 elements) and ell_s = sqrt(2 (h_b/2) kappa_gmax) = 0.643 um (3.89 elements). Note: S048's budget assumed N_f = 5 fields, and the S078 model has 4 (psi_s, phi, rho_v, T). Keep h_b = 0.16518 um as instructed, or recompute it for N_f = 4?"}

