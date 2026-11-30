# 20261124-110337_S012_choose

Run `20261124-113156_20261124-110337_S012_choose` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Score at least four distinct model types from the read literature on all seven criteria of brief section 5 (0-3 each), citing checked claim IDs for every score that rests on the literature, and choose one, giving the reason. Candidates should span at least: the current two-phase ice/vapor phase field with grains only at the domain boundary; a three-phase field (ice, gas, grain as a phase); a fixed grain field psi entering a two-phase ice/vapor phase field (the diffuse-solid or smoothed-boundary approach), with a wetting or contact-angle term; and an interfacially consistent multi-phase formulation (sintering or compound-droplet type). For each one, state how it handles the meeting of the stationary grain surface and the moving ice surface without spurious films, whether water and energy are conserved exactly, how it recovers Gibbs-Thomson with d0, how it imposes the contact angle, how it reduces at psi = 1, and whether it fits the required solver form of section 6. Record every doubt as a question.  Your inputs are in inputs/: goal.md (the goal brief; read it all, especially sections 3 to 7), parameters.json, and the claims files of the papers read so far (*claims.json). Each claim has an id, a verbatim quote, and quote_check.ok, which is true when a script found the quote on its page; each claims file also lists the paper's extracted equations (marked mineru-extraction, not quote-checked).  Score at least four distinct model types found in these papers on each of the seven criteria of the brief (section 5), from 0 to 3. For every score that rests on the literature, cite the ids of claims whose quote_check.ok is true; give the verbatim quote text in your reason, not a paraphrase. Criterion 6 (the required solver form, section 6) is a hard constraint: a type that cannot be written in that form scores 0 and cannot be chosen. Then choose one type.  Write choice.json in your working folder with exactly this shape: {"candidates": [{"name": str, "description": str, "scores": {"1": {"score": 0-3, "claims": [claim ids], "why": str}, ..., "7": {...}}}], "chosen": the name of one candidate, "reason": str, "fields": [{"name": str, "units": str, "meaning": str}], "equations": [one sentence per equation to be derived]}. In scratch/check.py write a function check_choice() that loads choice.json and asserts that every candidate scores all seven criteria; name it as the check of your scoring step. Return status done with result_expr "" and your scoring in steps.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $\psi$ | given fixed grain field, 1 in pore space and 0 in grain (the brief's field; listed because the work order defines no symbols) | 1 | 1 | introduced |
| $\phi$ | ice fraction of the pore space in the chosen model (1 ice, 0 gas); ice volume fraction is \psi\phi | 1 | 0.5 | introduced |
| $\theta$ | Young contact angle of ice on grain, measured through the ice (parameters.json) | $\mathrm{degree}$ | 90 | introduced |
| $S_c^{(k)}$ | score of candidate c on criterion k of brief section 5 | 1 | 2 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm, around $-20\,^\circ$C, as in the brief (work order assumption).

## Derivation

### S1. Candidate model types

Group the model types found in the eight claims files into six distinct candidates. Together they cover the four types the work order requires, plus two more: the compound-droplet Cahn-Hilliard type and Bouvet's nonlocal Allen-Cahn type.

$$
\{A, B, C, D, E, F\}: A = \text{two-phase } \phi \text{ (walls only at the domain edge)},\; B = \text{three-phase (grain as phase)},\; C = \psi\text{-smoothed two-phase},\; D = \text{sintering Model II},\; E = \text{compound droplet},\; F = \text{nonlocal Allen-Cahn}
$$

*Uses:* given. *Operation:* classification of the read papers by model type. *Checked by:* none (A classification of the papers; a tool cannot check it. The candidate list is in choice.json.)

### S2. Scores on the seven criteria

Score each candidate from 0 to 3 on each criterion of brief section 5. Every score that rests on the literature cites claims with quote_check.ok true, and the reason gives each quote word for word. A script inserts the quotes by claim id, so none is retyped.

$$
S^{(1..7)}_A=(1,2,3,1,3,3,3),\; S_B=(1,1,1,2,2,2,1),\; S_C=(3,3,3,3,3,3,2),\; S_D=(2,1,1,2,1,2,0),\; S_E=(1,1,0,3,1,2,1),\; S_F=(1,1,2,0,1,0,0)
$$

*Uses:* S1, given, A1. *Operation:* scoring against brief section 5, with quotes inserted from the claims files. *Checked by:* `check_choice` in `scratch/check.py`: OK: 6 candidates x 7 criteria scored; 65 claim citations, all quote_check.ok and verbatim in why; chosen = C: scores {'A:': [1, 2, 3, 1, 3, 3, 3], 'B:': [1, 1, 1, 2, 2, 2, 1], 'C:': [3, 3, 3, 3, 3, 3, 2], 'D:': [2, 1, 1, 2, 1, 2, 0], 'E:': [1, 1, 0, 3, 1, 2, 1], 'F:': [1, 1, 2, 0, 1, 0, 0]}

### S3. Hard constraint: solver form

Apply criterion 6. Candidate F's Lagrange multiplier is a ratio of integrals over the whole domain, so its equation is not local and cannot be written as $F_0 - \nabla\cdot F_1$. F scores 0 and cannot be chosen. All other candidates fit the form, D and E only after splitting Cahn-Hilliard into two second-order equations.

$$
S_F^{(6)} = 0 \Rightarrow F \notin \text{choosable}
$$

*Uses:* S2. *Operation:* apply criterion 6 as a filter. *Checked by:* `check_choice` in `scratch/check.py`: The function asserts that the chosen candidate has criterion 6 > 0 and that no candidate with criterion 6 = 0 is chosen; it passed.

### S4. Choice of type C

Choose C. Its smallest score is 2, it keeps the calibrated Kaempfer-Plapp equations exactly where $\psi = 1$, it adds no phase that could form a gas film, and it fits the solver form with the same three unknowns. A cannot place grains inside the domain, which the demonstration case needs.

$$
\text{chosen} = C:\; \text{fields } (\phi, T, \rho_v),\; \text{ice} = \psi\phi,\; \text{gas} = \psi(1-\phi),\; \text{grain} = 1-\psi
$$

*Uses:* S2, S3. *Operation:* select the candidate with the best scores among those that pass the hard constraint. *Checked by:* `check_choice` in `scratch/check.py`: chosen = C, and it is in the candidate list; T and rho_v are among the fields.

## Result

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Liquid water phase (Moure & Fu ternary model) | At $-20\,^\circ$C there is no melt; the brief's scope is ice, vapor and heat only. |
| Fluid flow and hydrodynamic coupling (Oktasendra, Yang compound droplets, Frank) | The brief has vapor moving by diffusion in still air; those papers serve only as sources for how the solid is represented and how the contact angle is set. |

## Questions

- {'text': 'Inside the grain ($\\psi = 0$) the $\\phi$ and $\\rho_v$ equations of type C degenerate: their storage and flux terms are multiplied by $\\psi$, so the Jacobian is singular there. Should the derivation add a small floor $\\psi_{min}$ (a numerical parameter not in parameters.json), keep a non-degenerate relaxation of $\\phi$ to 0 inside the grain, or use another regularization?', 'to': 'foreman'}
- {'text': 'In the contract round trip, $\\phi = \\text{ice}/(\\text{ice}+\\text{gas})$ is undefined where $\\psi = 0$. Which value should $\\phi$ take inside the grain (for example 0), and should the round-trip check be applied only where $\\psi > 0$?', 'to': 'foreman'}
- {'text': "No paper read gives a thin-interface analysis of the $\\psi$-weighted $\\phi$ equation within a few $\\epsilon$ of the contact line. Criterion 3 for C rests on the $\\psi = 1$ reduction to Kaempfer & Plapp. Is it acceptable to label the near-contact-line Gibbs-Thomson behavior 'consistent, not validated' (brief section 13)?", 'to': 'foreman'}
- {'text': 'The score of 3 for C on criterion 2 (exact water and energy conservation) rests on writing $\\psi$ into the stored quantities and fluxes. It still has to be shown in derivation steps, including the choice of enthalpy density with latent heat $L$ and the volume-fraction heat capacity. Is it agreed that this is the first derivation objective?', 'to': 'foreman'}
- {'text': "With $\\theta = 90^\\circ$ (parameters.json), the wetting term vanishes, so no test or demonstration exercises the contact-angle term. Should it still be derived and included in model.json, labeled 'consistent, not validated'?", 'to': 'foreman'}
- {'text': 'The score of 3 for C on criterion 1 (no spurious films) rests on the fact that no third phase is among the unknowns. Oktasendra reports a small, localized distortion at the three-phase contact line. Do you accept 3, or should it be 2 until the demonstration shows no film?', 'to': 'foreman'}
- {'text': "Candidate B's poor score on criterion 1 rests mainly on brief section 3, the earlier failed attempt. The Moure & Fu claim on the spurious third phase and the $\\Lambda$ term (moure_fu_2024-c008, c018) failed the quote check and is not cited. Is the brief enough evidence here?", 'to': 'foreman'}
- {'text': 'No instructions were found inside the claims files. The Chadwick flags mention an advertisement banner on page 1, which contains no instructions.', 'to': 'foreman'}

