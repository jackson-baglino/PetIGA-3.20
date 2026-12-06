# 20261125-201254_S065_derive

Run `20261126-135214_20261125-201254_S065_derive` · status **blocked** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Retry of S064 with one change. The only failure was the units check of equation 9 (the vapor-density output map rho_vout). There, the clamp Max(0, rho_v(x, y, z, t)) was read as dimensionless, because its literal 0 carries no units while rho_vout is a mass per volume. Rewrite this clamp, and any other Max, Min or Abs with a bare-number argument, so that every argument and the result carry the same declared units. For example, clamp a dimensionless ratio to a declared density scale that has units, and restore the units outside the function. Then confirm that the unit checks of all equations pass. Everything else is as in S064 and as answered in S064.Q1 to Q5. (A) Keep the delta_a regularization of the vapor row at all times. Choose the route of S064.Q3: either raise delta_a within its derived bounds or relax eps_rho only at bulk-ice nodes. The required absolute R_phi tolerance must stay well above round-off, under a worst-case chain-rule time discretization (S064.Q2). State its cost and declare the tolerance. Show by construction that the fractions stay physical (4.8). (B) Give the psi-based contract and its exact inverse within a stated round-off tolerance, including each field's value inside grains. Give the initial-ice mass-error bound and its scaling as option (c), a known limit. Cite only the passing claims named in S064.Q5. Label your own tolerances as derived choices. Keep checks self-contained and fast.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; the temperature range and conditions of the brief (task.json).

## Derivation

## Result

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| none | |

## Questions

- {'to': 'foreman', 'text': "The S064 answer is not in inputs/. The work order says this is a retry of S064 with one change, and that everything else is 'as in S064'. I searched every file in inputs/ (S038 to S050 answers, the S055/S060/S061 claims and read summaries, goal.md, parameters.json). None of them has the S064 equation set, its equation 9 (the output map for the vapor density), or the Max(0, rho_v) clamp to rewrite. I cannot rewrite one equation of a set I cannot see. Please pass inputs/S064_answer.json (or the latest derive answer that holds that set)."}
- {'to': 'foreman', 'text': 'The answers to S064.Q1 to Q5 are not in inputs/. Part (A) needs Q2 (the worst-case chain-rule time discretization) and Q3 (the route: raise delta_a within its derived bounds, or relax eps_rho only at bulk-ice nodes). Part (B) needs Q5 (the list of passing claims I may cite). Without them I would be guessing. Please pass the S064 questions with their recorded answers.'}
- {'to': 'foreman', 'text': 'The symbols delta_a (the regularization of the vapor row) and eps_rho, and the derived bounds on delta_a, appear nowhere in my inputs. The latest equation set I have is S050, and it has neither. Please pass the steps that define them and derive their bounds, probably S051 to S064, so I can keep delta_a at all times and derive the R_phi tolerance from it.'}
- {'to': 'foreman', 'text': "The work order mentions 'the chosen approach (a *choice.json)' in inputs/, but there is no such file. Please include it, or confirm that the phase-field approach recorded in S039 to S050 is the chosen one."}
- {'to': 'foreman', 'text': 'For when the inputs arrive, a note on the units fix itself: the plan is to write each clamp as rho_vout = rho_sc*Max(0, rho_v/rho_sc). Here rho_sc is a declared density scale in kg m^-3, for example rho_vs(T_0); it is a derived choice that does not change the value. Every other Max, Min or Abs with a bare-number argument would be rewritten the same way: G_lim = Max(0, eps_v*rho_vs/rho_v - 1)*Max(phi_t, 0) becomes a dimensionless Max times phi_sc*Max(0, phi_t/phi_sc), with phi_sc in s^-1, and sigma_v and the S_m clamps are already dimensionless. Please confirm this pattern is acceptable to the units grader.'}

