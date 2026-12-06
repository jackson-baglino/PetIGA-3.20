# 20261125-201254_S141_model

Run `20261130-033210_20261125-201254_S141_model` · status **blocked** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Retry of S140 with one change. S140 failed only one check: 'functions.gP_n depends on a resolution length but is not named in any input derivation'. Every other check passed, including the round trip, the contract maps, the parameter sources and the check reruns. Keep the S140 file exactly as it was, except for gP_n. Fix gP_n as follows. (a) If no expression uses gP_n once the S120 extension term is removed, or if it was used only by removed names (psi_s, the S138.Q1/S139.Q2 lists), delete it. (b) If it is still used, cite the input derivation step that defines it. S120, S043, S046, S047, S048 and S050 are now inputs. If none of them names it, return blocked and give the expression that uses it. Do not invent a citation. After the change, run the same self-contained checks again: each under 30 s, no symbolic simplification of the full system. Rerun the numeric round trip over 20 random states with pore_mask in [0, 1] for T_K, phi and rho_v. Apply the S140.Q1-Q4 answers as given. The no-grain equations stay identical to S107.  Your inputs are in inputs/: goal.md (the goal brief; section 7 defines the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads), model_example.json (a small valid example of the format only: heat conduction in one uniform material, with made-up properties), the chosen approach (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the grain geometry as the aux field pore_mask, the parameters, helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field.  Parameters: a number from parameters.json is a param whose value equals it; a number fixed by a derivation step is a param with its value and "source": "<derive step id>" (that step must be given as input and contain the number); a number from the literature is a param with its value and "source": "<read step id>:<claim id>" of a quote-checked claim whose quote contains that number (a power-of-ten unit conversion is allowed); the run temperature is read with "from": "temp0" (in degrees C); alpha_c and the contact angle theta (in radians) are params with "condition"; a numerical length is a param with "resolution": its derived bounds and its value rule as expressions in the params, its mesh rule (elements across one such length) and the derivation steps they come from. Only integers and simple fractions may appear bare; pi is available by name. Conditions and resolution lengths have no value in the file: the solver sets them for each simulation.  pore_mask is the gridded grain geometry (1 in the pore space, 0 in a grain), sampled at the mesh nodes; how the model uses it is yours. ice_fraction and gas_fraction are the local volume fractions of ice and gas, each between 0 and 1 with ice_fraction + gas_fraction <= 1 (the rest is grain); for a model with sharp interfaces they are 0 or 1. Inside a grain a field may have no meaning and a map may be 0/0 there: give such a field a 'grain_value' (its value where pore_mask = 0), which from_contract uses there and nowhere else; every contract map must give finite values where pore_mask = 0. Temperatures in the solver are in degrees C. Write each conserved quantity's equation per unit volume so that its F1 is the physical flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|

## Assumptions

- none

## Derivation

### S1. Scan the inputs for the S140 file and for gP_n

The work order asks me to keep the S140 model file exactly as it was and change only $gP_n$. So I first need that file, the S140.Q1–Q4 answers, and some input that defines $gP_n$. I listed every file in the working folder and searched all of inputs/ for the strings 'S140', 'gP_n' and 'gP'.

$$
\#\{\text{inputs containing 'S140'}\}=0,\quad \#\{\text{inputs containing 'gP\_n'}\}=0
$$

*Uses:* given. *Operation:* file listing and text search of inputs/ (scratch/ls.py, scratch/grep.py). *Checked by:* none (scratch/ls.py lists 47 input files. The model files are S107_model.json and S123_model.json; the latest derivation is S139_answer.json. There is no S140 model.json or S140 answer. scratch/grep.py finds no match for 'S140', 'gP_n' or 'gP' in any input. The only 'S138' matches are inside S139_answer.json, which itself says that the S138 answer is not in inputs/.)

## Result

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| none | |

## Questions

- {'to': 'foreman', 'text': 'The S140 model.json is not in inputs/. The work order says to keep it exactly as it was except for gP_n. I cannot rebuild it from S139_answer.json and S123_model.json without inventing content, so I need that file. Please add the S140 model.json (and its answer, if there is one) to the inputs.'}
- {'to': 'foreman', 'text': 'The S140.Q1–Q4 answers that the work order says to apply as given are not in inputs/. Please add them.'}
- {'to': 'foreman', 'text': "The string 'gP_n' does not appear in any input, including S120, S043, S046, S047, S048 and S050. Without the S140 file I cannot tell which expression uses gP_n, so I cannot decide between case (a), delete it, and case (b), cite it or return blocked. My best guess is that gP_n enters through the limiter G_lim in the S139 phase-field equation, but that is a guess and I am not using it. Once the S140 file is in the inputs, I will run the usage scan and the 20-state round trip."}

