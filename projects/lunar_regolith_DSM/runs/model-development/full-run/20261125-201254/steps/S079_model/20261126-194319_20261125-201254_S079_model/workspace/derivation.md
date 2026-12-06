# 20261125-201254_S079_model

Run `20261126-194319_20261125-201254_S079_model` · status **blocked** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Retry of S074 with new inputs. Write model.json from S078: fields psi_s, phi, rho_v, T, with the normal-enhanced mobility (a_e = 0.5538925) and the G_lim floor exactly as S078 derived them. Keep what passed in S073/S074: resolution lengths, h_b, mesh rules, labeled derived choices. (1) Cite S075 for b_0-b_3, S076 for D(0,1) and T0 = 273.15 K (use T0 for the Celsius-to-kelvin offset), and S060 for the temperature exponent. Write each number exactly as quoted. Where a quote uses other units, declare the value in those units and convert with a named exact factor. Confirm that every cited number appears in its quote. (2) Give a forward and a back map for each field, and its value inside grains. Test fields -> contract -> fields on random states, including partial pore_mask values and states inside grains. (3) Record the ledger answers S077.Q2-Q5 and S078.Q1-Q4 in the model file: known limits with their values, derived choices (eps_F, the mobility, the floor), the rho_v field bound, the Newton-tolerance condition, the restart note and the piecewise Jacobian note. Do not declare Max, Min or Abs. Use matching units inside them. Use no reserved names and no bare 'e'. If a number has no passing quote, return blocked and name it.  Your inputs are in inputs/: goal.md (the goal brief; section 7 defines the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads), model_example.json (a small valid example of the format only: heat conduction in one uniform material, with made-up properties), the chosen approach (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the grain geometry as the aux field pore_mask, the parameters, helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field.  Parameters: a number from parameters.json is a param whose value equals it; a number from the literature is a param with its value and "source": "<read step id>:<claim id>" of a quote-checked claim whose quote contains that number (a power-of-ten unit conversion is allowed); the run temperature is read with "from": "temp0" (in degrees C); alpha_c and the contact angle theta (in radians) are params with "condition"; a numerical length is a param with "resolution": its derived bounds and its value rule as expressions in the params, its mesh rule (elements across one such length) and the derivation steps they come from. Only integers and simple fractions may appear bare; pi is available by name. Conditions and resolution lengths have no value in the file: the solver sets them for each simulation.  pore_mask is the gridded grain geometry (1 in the pore space, 0 in a grain), sampled at the mesh nodes; how the model uses it is yours. ice_fraction and gas_fraction are the local volume fractions of ice and gas, each between 0 and 1 with ice_fraction + gas_fraction <= 1 (the rest is grain); for a model with sharp interfaces they are 0 or 1. Inside a grain a field may have no meaning and a map may be 0/0 there: give such a field a 'grain_value' (its value where pore_mask = 0), which from_contract uses there and nowhere else; every contract map must give finite values where pore_mask = 0. Temperatures in the solver are in degrees C. Write each conserved quantity's equation per unit volume so that its F1 is the physical flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $b_0$ | constant term of Murphy and Koop Eq. (7), $\ln p_{ice}=b_0+b_1/T+b_2\ln T+b_3T$ | 1 | 9.55 | introduced |
| $b_1$ | coefficient of $1/T$ in Murphy and Koop Eq. (7) | $\mathrm{K}$ | -5.72e+03 | introduced |
| $b_2$ | coefficient of $\ln T$ in Murphy and Koop Eq. (7) | 1 | 3.53 | introduced |
| $b_3$ | coefficient of $T$ in Murphy and Koop Eq. (7) | $\mathrm{K^{-1}}$ | -0.00728 | introduced |
| $D(0,1)$ | diffusivity of water vapor in air at 0 degC and 1 atm (Massman 1998) | $\mathrm{m^{2}\,s^{-1}}$ | 2.18e-05 | introduced |
| $T_0$ | reference temperature of the diffusivity law, also the Celsius-to-kelvin offset | $\mathrm{K}$ | 273 | introduced |
| $\alpha_D$ | temperature exponent of the diffusivity law | 1 | 1.81 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; the temperature range and conditions of the brief (task.json).

## Derivation

### S1. Quote check of every cited literature number

The work order says to confirm that every cited number appears in a passing quote and to return blocked if any number has none. I searched every claim in the S060, S075 and S076 claim files for each number the model needs: $b_0$ to $b_3$, $D(0,1)$, $T_0$ and $\alpha_D$.

$$
\{b_0,b_1,b_2,b_3,D(0,1),T_0\}\ \text{have no passing quote};\quad \alpha_D=1.81\ \text{passes (S060:massman\_1998\_f7c2-c005)}
$$

*Uses:* given. *Operation:* string search of each number in the quote of every claim, filtered by quote_check.ok. *Checked by:* `check_quotes` in `scratch/check.py`: b0 = 9.550426: quotes containing it: []; b1 = 5723.265: []; b2 = 3.53068: []; b3 = 0.00728332: []; D01 = 0.2178: []; T0 = 273.15: [('S075','murphy_2005_322a-c010',False), ('S076','massman_1998_f7c2-c004',False)], passing anywhere: 0; alpha_D = 1.81: [('S060','massman_1998_f7c2-c005',True), ('S076','massman_1998_f7c2-c007',False), ('S076','massman_1998_f7c2-c010',False)], passing in S060: 1

## Result

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| none | |

## Questions

- {'to': 'foreman', 'text': "BLOCKED: six literature numbers have no passing quote that contains them, so I wrote no model.json. (1) Murphy and Koop Eq. (7) coefficients $b_0=9.550426$, $b_1=-5723.265$, $b_2=3.53068$, $b_3=-0.00728332$. The only S075 claim that carries them, murphy_2005_322a-c001, passes the quote check, but its quote ('was then fitted to the numerical results with a constraint at the triple point') contains none of the four numbers. They appear only in the claim's equation and parameter fields, which the script does not check. (2) $D(0,1)=0.2178$ cm$^2$ s$^{-1}$: S076 claims c001 and c002, and S060 c009, all fail the quote check, and none of their quotes contains 0.2178. (3) $T_0=273.15$ K: it appears in the quotes of S076 massman_1998_f7c2-c004 and S075 murphy_2005_322a-c010, but both fail the check (found_on empty). Only the exponent 1.81 passes (S060:massman_1998_f7c2-c005). Suggested reread: ask the reader for quotes that contain the numbers in plain text. For $D(0,1)$, the reader flagged the p.13 text 'are the same ( = 0.2178 cm2 s−1) primarily because'. For $T_0$, try the p.2 text around 'T0 = 273.15 K', allowing for the page offset (S076 reports offset 3). For $b_0$ to $b_3$, try a text-layer string from the Eq. (7) line on p.4 of the PDF, or the Table C1 check values. Another option is a script-level rule that a quote-checked claim's equation field may carry the number."}
- {'to': 'foreman', 'text': "The work order asks me to record the ledger answers S077.Q2-Q5 and S078.Q1-Q4 in the model file. My inputs hold S078's questions but neither the ledger answers nor S077's answer. The S073/S074 model files whose passing parts I am to keep (resolution lengths, $h_b$, mesh rules, labeled derived choices) are also missing. Please pass the ledger entries and the S073/S074 model.json (or their grader reports) on the retry, so I do not have to reconstruct them."}

