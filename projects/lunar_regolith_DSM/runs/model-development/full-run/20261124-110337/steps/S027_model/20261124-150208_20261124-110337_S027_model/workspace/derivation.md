# 20261124-110337_S027_model

Run `20261124-150208_20261124-110337_S027_model` · status **blocked** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Rewrite model.json for chosen candidate C exactly as in S025, keeping everything that passed there: fields phi, T (degrees C), rho_v (kg m^-3), fixed psi and its gradient; physical numbers from parameters.json; eps from the solver; eps-dependent names as in the derivations; S020 fraction map; S022 rho_vs(T); numeric/solver-param test_range entries; grain_value entries; round trip; ice + gas = psi; finite maps at psi = 0. Make ONE change: S025 failed only at 'every physical number is a value from parameters.json', on functions.cos_theta, which contains the bare literals 3.141592653589793 and 180 (a degree-to-radian conversion). Remove these literals. Use the first route that exists, in this order, and say which one you used: (a) a parameters.json entry that already gives the ice-grain contact angle in radians or as its cosine; (b) a constant such as pi declared in model_format.schema.json or used in model_example.json, together with the angle entry from parameters.json; (c) otherwise, do not invent a constant: leave cos_theta unchanged and record a question to the user that can be answered in one line. Before finishing, check with a tool that the new cos_theta equals S025's value numerically, that no bare non-integer literal remains anywhere in the file, and that no equation changes apart from this expression. Avoid reserved SymPy names. Record every doubt as a question.  Your inputs are in inputs/: goal.md (the goal brief; sections 6 and 7 define the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads) and model_example.json (a small valid example: heat conduction through grains), the chosen model (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation of the chosen model in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the fixed grain field psi as an aux field, the parameters (numbers from parameters.json with their units, or solver values through 'from'), helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field. The grain fraction is 1 - psi, so ice_fraction + gas_fraction must equal psi everywhere. Inside a grain (psi = 0) a field may have no meaning, and a map such as ice_fraction/psi is 0/0 there: give such a field a 'grain_value' (its value where psi = 0, e.g. "0"), which from_contract uses at psi = 0 and nowhere else; every contract map must give finite values at psi = 0. Temperatures in the solver are in degrees C (temp0 = -20). The unknowns must include T (degrees C) and rho_v (kg m^-3) under exactly those names. Every physical number must be a value from parameters.json (as a param whose value equals it, or a solver value through 'from'); only integers and simple fractions may appear bare. Write the energy equation per unit volume so its F1 is the heat flux, and the water equation per unit volume so its F1 is the vapor mass flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $\theta_{\mathrm{rad}}$ | ice-grain contact angle in radians (parameters.json entry theta_rad, value 1.5707963267948966) | 1 | 1.57 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm, around $-20\,^\circ$C, as in the brief.
- **A2.** A2: S025's functions.cos_theta has the form $\cos(\theta\cdot 3.141592653589793/180)$, with $\theta$ the parameters.json angle in degrees, as the work order describes. I could not read that file to confirm this.

## Derivation

### S1. The inputs do not include S025's model file

The work order says to rewrite S025's model.json with one change and to check that no other equation changes. I listed every file in the working folder: S025's model.json is not there, and neither is the chosen model's choice.json.

$$
\text{model.json}_{S025} \notin \text{inputs/}
$$

*Uses:* given. *Operation:* list the working folder and search it for model.json, choice.json and the text 'S025'. *Checked by:* `check_inputs_have_s025` in `scratch/check.py`: files: S013, S014, S015, S016, S020, S022 answers, goal.md, model_example.json, model_format.schema.json, parameters.json, task.json; model.json present: False; choice.json present: False; 'S025' appears only in task.json

### S2. Route (a) exists: the angle in radians is in parameters.json

parameters.json has theta_rad (units rad, value 1.5707963267948966) and cos_theta (value 0.0). So route (a) applies and routes (b) and (c) are not needed. Using $\theta_{\mathrm{rad}}$ keeps the same expression, $\cos$ of the angle, without the bare literals 3.141592653589793 and 180.

$$
\cos\theta = \cos\left(\theta_{\mathrm{rad}}\right)
$$

*Uses:* given. *Operation:* substitute $\theta\,\pi/180 \to \theta_{\mathrm{rad}}$ (a parameters.json entry). *Checked by:* `check_route_a` in `scratch/check.py`: theta_rad entry present: True rad; theta_rad == theta*pi/180: True

### S3. The new expression matches S025's value bit for bit

I compared the S025 form as the task describes it, $\cos(90\cdot 3.141592653589793/180)$, with $\cos(\theta_{\mathrm{rad}})$. They are the same double. The cos_theta parameter (0.0) would differ by $6\times10^{-17}$, so I prefer theta_rad.

$$
\cos\left(\tfrac{90\,\pi}{180}\right) = \cos\left(\theta_{\mathrm{rad}}\right) = 6.123233995736766\times10^{-17}
$$

*Uses:* S2. *Operation:* evaluate both numerically. *Checked by:* `check_route_a` in `scratch/check.py`: S025 form = 6.123233995736766e-17; cos(theta_rad) = 6.123233995736766e-17, equal bitwise: True; cos_theta param = 0.0, |diff| = 6.1e-17

## Result

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| none | |

## Questions

- {'text': 'I can\'t find S025\'s model.json (or the chosen model\'s choice.json) in inputs/. The work order asks me to rewrite that file exactly with one change and to check that nothing else changes, and I am not allowed to read outside my working folder. Please add S025\'s model.json (and choice.json) to inputs/ and run this step again. Rebuilding the whole model from the S013–S022 derivations would not be \'exactly as in S025\'. With the file present, the only edit is functions.cos_theta -> "cos(theta_rad)", plus a param theta_rad (units rad, value 1.5707963267948966, from parameters.json).', 'to': 'foreman'}
- {'text': "Route (a) has two possible entries. I chose theta_rad, because cos(theta_rad) equals S025's value bit for bit. The other entry, the cos_theta param (0.0), would also work but differs by 6e-17. Also, a param named cos_theta would clash with the function of the same name. Please confirm theta_rad.", 'to': 'foreman'}

