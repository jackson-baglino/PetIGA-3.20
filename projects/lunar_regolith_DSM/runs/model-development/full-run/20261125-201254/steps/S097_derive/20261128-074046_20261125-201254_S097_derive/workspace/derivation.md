# 20261125-201254_S097_derive

Run `20261128-074046_20261125-201254_S097_derive` · status **blocked** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Retry of S096 with one change: fix units. Everything else S096 passed stays exactly as it was: the per-field output and back maps for psi_s, phi, rho_v and T, each under its own field name, written in full in the outputs and pore_mask; the test ranges; the grain values; the round-trip checks (20 random states, worst relative error per field below 1e-10); and the restated derivations of the 30 in g_tl, ell_st and ell_sl from S087/S091. The grader failed only these equations. Each one sets a dimensional name equal to a bare number: eq 12 kappa_gmax (1/length) = 400000; eq 17 ell_st (length) = 1.59784e-6; eq 21 ell_sl (length) = 2.50819e-6; eq 22 b_min (length) = 1/200000; eq 23 delta_g (length) = 3/40000000; eq 24 xi_g (length) = 3/20000000. Give each value its correct units: multiply by a declared unit param of value 1 (for example 1 m), or write it as a derived expression in declared dimensional quantities. Do not change any value. Do the same for any other number assigned to a dimensional name. Field T and the contract temperature are in kelvin, and temp0 is in Celsius, converted with a declared 273.15 K offset param (answer S096.Q2). Check every equation's units yourself before returning. Use only declared names plus exp, log, sqrt, tanh, sin, cos, Max, Min, Abs, pi; no reserved names, no bare 'e'. result_expr under 6000 characters; checks self-contained and fast.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $u_\ell$ | unit-length parameter, value 1 m, used to give a bare number the units of length | $\mathrm{m}$ | 1 | introduced |
| $T_{off}$ | Celsius-to-kelvin offset, 273.15 K (S096.Q2) | $\mathrm{K}$ | 273 | introduced |
| $\vartheta_0$ | run temperature in degrees Celsius, as a temperature difference from 0 degC | $\mathrm{K}$ | -73.2 | introduced |
| $R_{g,min}$ | smallest grain radius, 2.5 um (S049 A5, S091) | $\mathrm{m}$ | 2.5e-06 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; the temperature range and conditions of the brief (task.json).

## Derivation

### S1. Unit-correct forms of the six failed entries

This step only shows the fix pattern; it is not the full result, because S096's tuple is not in my inputs. Each bare number assigned to a length becomes a multiple of $u_\ell=1$ m, or a derived expression such as $1/R_{g,min}$ or $\xi_g/2$. The values do not change, and $T_0$ is formed from the Celsius reading plus $T_{off}$.

$$
\kappa_{g,max}-\frac{1}{R_{g,min}}=0,\ \ell_{st}-1.59784\times10^{-6}u_\ell=0,\ \ell_{sl}-2.50819\times10^{-6}u_\ell=0,\ b_{min}-\frac{u_\ell}{200000}=0,\ \delta_g-\frac{\xi_g}{2}=0,\ \xi_g-\frac{3u_\ell}{20000000}=0,\ T_0-(\vartheta_0+T_{off})=0
$$

*Uses:* given. *Operation:* multiply each bare number by $u_\ell$, or substitute the defining expression. *Checked by:* `check_fixes` in `scratch/check.py`: eq12 kappa_gmax - 1/R_gmin | units 1 / meter | value 5.8e-11 ; eq12 alt 400000/u_len | 1/meter | 0.0 ; eq17 | meter | 0.0 ; eq21 | meter | 0.0 ; eq22 | meter | 0.0 ; eq23 delta_g - xi_g/2 | meter | 0.0 ; eq24 | meter | 0.0 ; T_0 - (temp0 + T_off) | kelvin | T_0 = 200.0

## Result

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| none | |

## Questions

- {'to': 'foreman', 'text': "My glasses! I can't see without my glasses! The work order says to keep S096 exactly as it was and fix only the units. But S096's answer is not in inputs/: I have only goal.md, parameters.json, and the S078, S085, S087 and S091 answers, and no *choice.json. Without S096 I cannot reproduce its tuple or its equation numbering (eq 12, 17, 21-24), its per-field output and back maps, its test ranges, grain values or round-trip checks, or its names (g_tl, temp0, the contract temperature). None of these names appears in the inputs I have. Rebuilding them from S078/S087 would be a guess, not the S096 content. Please pass S096_answer.json (and the choice.json) and rerun this step.", 'options': ['Pass S096_answer.json and the choice.json, then rerun S097', 'Rebuild the contract from S078/S087/S091 as a new step (not identical to S096)']}
- {'to': 'foreman', 'text': 'Once S096 is available, I plan these unit fixes, with every value unchanged (checked with pint in check_fixes): declare u_len = 1 m and T_off = 273.15 K. Eq 12 becomes kappa_gmax - 1/R_gmin, with R_gmin - 5*u_len/2000000, or kappa_gmax - 400000/u_len. Eq 17 becomes ell_st - 1.59784e-6*u_len. Eq 21 becomes ell_sl - 2.50819e-6*u_len. Eq 22 becomes b_min - u_len/200000. Eq 23 becomes delta_g - xi_g/2. Eq 24 becomes xi_g - 3*u_len/20000000. T_0 becomes T_0 - (temp0 + T_off), with temp0 in degC treated as a temperature difference (K). Do you agree with using derived expressions (1/R_gmin, xi_g/2) where a definition exists, and u_len otherwise?', 'options': ['Yes: derived expressions where they exist, u_len otherwise', 'Use u_len everywhere, keeping the numbers literally']}

