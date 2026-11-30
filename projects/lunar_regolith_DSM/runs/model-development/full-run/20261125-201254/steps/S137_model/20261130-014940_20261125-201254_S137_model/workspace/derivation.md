# 20261125-201254_S137_model

Run `20261130-014940_20261125-201254_S137_model` · status **blocked** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Retry of S136, with every source the file cites now given as an input. Write model.json as S123 plus exactly the S135 changes, with the S136 work-order items (1)-(5) and the answers to S136.Q1-Q3. S136 failed for three reasons. Fix each one. (A) Sources: the parameters delta_w, delta_a, a_k, eps_v, c_g and q_2 cite S087, and the functions N_pr, Q_s, gP_n, s_bar and tau_S041 use resolution lengths. Those steps were not inputs; they are now. Every parameter and every function that uses a resolution length must cite an input step that names it. (B) Round trip: going from the fields to the contract and back did not return T_K, phi and rho_v (worst relative error 0.988 over 20 random states). Find the cause for each field. The T_K error suggests a mismatch between to_contract and from_contract. Make from_contract recover each field that has a time derivative on every state. If grain-node phi cannot be recovered under the S135 design, return blocked with that reason. Do not guess a formula. (C) Checks: every rerun timed out after 240 s. Each check must be self-contained and finish in under 30 s, with no symbolic simplification of the full system. Include a numeric round-trip check over random states, with pore_mask in [0, 1]. The no-grain equations stay identical to S107.  Your inputs are in inputs/: goal.md (the goal brief; section 7 defines the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads), model_example.json (a small valid example of the format only: heat conduction in one uniform material, with made-up properties), the chosen approach (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the grain geometry as the aux field pore_mask, the parameters, helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field.  Parameters: a number from parameters.json is a param whose value equals it; a number fixed by a derivation step is a param with its value and "source": "<derive step id>" (that step must be given as input and contain the number); a number from the literature is a param with its value and "source": "<read step id>:<claim id>" of a quote-checked claim whose quote contains that number (a power-of-ten unit conversion is allowed); the run temperature is read with "from": "temp0" (in degrees C); alpha_c and the contact angle theta (in radians) are params with "condition"; a numerical length is a param with "resolution": its derived bounds and its value rule as expressions in the params, its mesh rule (elements across one such length) and the derivation steps they come from. Only integers and simple fractions may appear bare; pi is available by name. Conditions and resolution lengths have no value in the file: the solver sets them for each simulation.  pore_mask is the gridded grain geometry (1 in the pore space, 0 in a grain), sampled at the mesh nodes; how the model uses it is yours. ice_fraction and gas_fraction are the local volume fractions of ice and gas, each between 0 and 1 with ice_fraction + gas_fraction <= 1 (the rest is grain); for a model with sharp interfaces they are 0 or 1. Inside a grain a field may have no meaning and a map may be 0/0 there: give such a field a 'grain_value' (its value where pore_mask = 0), which from_contract uses there and nowhere else; every contract map must give finite values where pore_mask = 0. Temperatures in the solver are in degrees C. Write each conserved quantity's equation per unit volume so that its F1 is the physical flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $S_g$ | local pore indicator $\min(\max(P_m,0),1)$ (S135 S1) | 1 | 1 | introduced |
| $w$ | storage weight $\delta_w+(1-\delta_w)S_g$ (S135 S3) | 1 | 1 | introduced |
| $\phi_e$ | stored ice content, $\phi$ capped at $S_g$ by $C^1$ ramps of width $\delta_w$ (S135 S4) | 1 | 0.5 | introduced |
| $R_\delta$ | ramp function of S135 S4 | 1 | 0 | introduced |
| $a_s$ | gas share of the pore weight (S135 S5) | 1 | 0.5 | introduced |
| $f_{ice}$ | contract ice fraction $=\phi_e$ | 1 | 0.5 | introduced |
| $f_{gas}$ | contract gas fraction $=wa_s$ | 1 | 0.5 | introduced |
| $P_m$ | aux grain geometry, 1 in pore and 0 in grain | 1 | 1 | introduced |
| $\phi_b$ | phi returned by from_contract | 1 | 0.5 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; the temperature range and conditions of the brief (given).
- **A2.** A2: The S135 design is taken exactly as given in S135_answer.json: $f_{ice}=\phi_e$ and $f_{gas}=wa_s$, with $\phi_e$ the capped content of S135 S4.

## Derivation

### S1. S135 forward map of the ice fraction

Under the S135 design, the contract ice fraction is the capped content $\phi_e$. The gas fraction is $wa_s$, which depends on $\phi$ only through $\phi_e$. So the contract carries $\phi$ only through $\phi_e(\phi,S_g)$.

$$
f_{ice}=\phi_e(\phi,S_g),\quad f_{gas}=w\,a_s(\phi_e/w),\quad T=T_K-T_{off},\quad \rho_v=\rho_v
$$

*Uses:* given. *Operation:* transcription of S135 S4 and S5. *Checked by:* none (Transcription of S135 S4 and S5; forward() in scratch/check.py implements it.)

### S2. The cap makes the map flat in phi

For $\phi>S_g+\delta_w$, the first ramp has slope 1 and cancels the identity, so $\partial\phi_e/\partial\phi=0$ and $\phi_e=S_g-\delta_w/2$. At $S_g=0$, $\phi_e=0$ for every $\phi$. Two states that differ only in $\phi$ above the cap therefore give the same four contract values.

$$
\frac{\partial\phi_e}{\partial\phi}\Big|_{\phi>S_g+\delta_w}=0:\quad (f_{ice},f_{gas})(\phi{=}0.5,P_m{=}0.3)=(f_{ice},f_{gas})(\phi{=}0.7,P_m{=}0.3)
$$

*Uses:* S1. *Operation:* differentiate $\phi_e$ in $\phi$; evaluate at two states. *Checked by:* `check_noninjective` in `scratch/check.py`: p=0.3, phi=0.5 vs 0.7 -> f_ice 0.2999995 0.2999995, f_gas 4.19999499996779e-06 (both), identical: True ; p=0: f_ice ~1e-17 for phi = 0.2 and 0.8 (round-off), f_gas = 1e-6 ; max |d phi_e| per step above the cap at S_g = 0.3: 4.5e-08 (round-off)

### S3. phi has a time derivative at grain points

In $F_0$ of the $\phi$ equation, $\partial_t\phi$ carries the coefficient $w\tau_\phi\ge\delta_w\tau_\phi>0$, including at $P_m=0$. So grain-node $\phi$ is a dynamic unknown that the work order requires from_contract to recover.

$$
w|_{P_m=0}=\delta_w=10^{-6}>0
$$

*Uses:* given. *Operation:* evaluate $w$ at $P_m=0$. *Checked by:* `check_grain_rate` in `scratch/check.py`: w at pore_mask=0 = 1e-06 > 0 -> phi_t enters the phi equation at grain points

### S4. Round trip over random states

With the S135 S12 back map and random states ($P_m\in[0,1]$, $\phi$, $\rho_v$ and $T_K$ in their test ranges), $T_K$ and $\rho_v$ round-trip exactly, and so does $\phi$ wherever $\phi\le S_g-\delta_w$. About half the states have the cap active, and there the error in $\phi$ reaches 1. By S2, no local from_contract can do better.

$$
\max\frac{|T_{K,b}-T_K|}{T_K}=\max\frac{|\rho_{v,b}-\rho_v|}{\rho_v}=0,\qquad \max\frac{|\phi_b-\phi|}{\phi}=1\ \text{(cap active)}
$$

*Uses:* S2, S3. *Operation:* numerical round trip, 20000 states at each of temp0 = -80, -40, 0 C. *Checked by:* `check_roundtrip` in `scratch/check.py`: temp0=-80 C: T_K 0.0e+00 ; rho_v 0.0e+00 ; phi all 1.000 ; phi where phi <= S_g - delta_w 0.0e+00 ; share of states with cap active 0.501 (-40 C: 0.503, 0 C: 0.500, same errors)

## Result

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| none | |

## Questions

- {'to': 'foreman', 'text': "Blocked, as the work order directs for this case. Under the S135 design, the contract cannot determine grain-node phi, or any phi above the cap S_g - delta_w. The forward map f_ice = phi_e(phi, S_g) is flat in phi there: at pore_mask = 0, phi_e = 0 for every phi, and at pore_mask = 0.3, phi = 0.5 and phi = 0.7 give identical (f_ice, f_gas, T, rho_v). Yet phi_t enters the phi equation at those points with coefficient w tau_phi >= delta_w tau_phi > 0. So no from_contract can recover phi on every state; in random states about half have the cap active. T_K and rho_v round-trip exactly (error 0) with the S123/S135 maps T = T_K - T_off and T_K = T + T_off. The 0.988 T_K error in S136 therefore came from something in S136's own file, which is not in my inputs. One possibility I cannot confirm: a grain_value on T_K or rho_v, which from_contract applies at pore_mask = 0 instead of the exact map. How should the design change?", 'options': ['Pin grain-side phi: replace w tau_phi phi_t by a non-dynamic equation where pore_mask < 1 (needs a derive step)', 'Relax the round-trip requirement for phi to points where phi <= S_g - delta_w (the harness states)', 'Make the cap strictly monotone so phi_e is invertible (needs a derive step; the inverse may not be closed-form)', 'Return to the S123 design with f_ice = w phi, which is invertible']}
- {'to': 'foreman', 'text': "The statement asks for 'the S136 work-order items (1)-(5) and the answers to S136.Q1-Q3', but neither S136's work order nor its answer is in inputs/. Even after the design question is settled, I cannot apply them without their text. Please include them, or the S136 task and answer, in the next work order."}

