# 20261125-201254_S066_derive

Run `20261126-152145_20261125-201254_S066_derive` · status **blocked** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Eleventh derivation step, rebuilt from the S050 equations; S063-S065 failed and left no set. Inputs: S031 (chosen phase-field approach), S038-S050, reads S055, S060, S061. (A) Re-derive delta_a, a floor on the gas-fraction factor of vapor storage and flux in force at all times, and eps_rho, the relative accuracy allowed for rho_v, each with bounds and basis. Do not take a route needing an absolute R_phi tolerance near round-off (about 1e-13). Raise delta_a within its bounds or relax eps_rho only at bulk-ice nodes (gas fraction 0). State the cost of your choice and declare the tolerance as a derived choice. Assume the worst case: chain rule with new-time coefficients. Bound the effect on total water mass (4.3) and on the rho_v output over the T and alpha_c ranges. Show by construction that the fractions stay physical (4.8). (B) Write the psi-based output contract and its exact inverse within a stated round-off tolerance, with each field's value inside grains. Use the cancellation-free S_m. (C) Units: in each Max, Min or Abs, every argument and the result carry the same declared units. Use declared scales (rho_sc, phi_sc) as derived choices with their basis. Declare Max, Min and Abs as functions. The initial-ice mass error is a known limit (option c): give its bound and scaling. Cite only the S061 Murphy claims and massman_1998_f7c2-c001 and -c007; Fourteau is a cross-check only. No reserved SymPy names. Checks self-contained and fast.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from $-80$ to $0\,^\circ$C with differences of order 1 K; $\alpha_c\in[10^{-4},1]$ (task.json, parameters.json).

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

- {'to': 'foreman', 'text': 'S066 stopped before any step was checked: writing scratch/check.py was interrupted, so no step has a check and I return no result. I read task.json, goal.md, parameters.json, S050, and the S055, S060 and S061 claims. No input defines delta_a or eps_rho (the earlier S063-S065 left nothing), so both are new here. Please rerun S066 as a fresh call.'}
- {'to': 'foreman', 'text': 'Planned route for the rerun, all unchecked. (1) Gas-factor floor: $a_g=\\delta_a+(1-\\delta_a)(1-\\phi_c)$ with $\\phi_c$ clamped to [0,1], used in the vapor storage, the diffusive flux and the latent energy storage. This keeps both balances in exact divergence form. (2) Upper bound on $\\delta_a$ from vapor leaking through ice; lower bound from the bulk-ice vapor column staying above round-off. (3) A local 2x2 Newton error estimate. It suggests that raising $\\delta_a$ cannot make $\\rho_v$ accurate at bulk-ice nodes within that upper bound, so I would relax $\\epsilon_\\rho$ only where the gas fraction is about $10^{-6}$ or less. (4) Chain-rule mass defect with new-time coefficients: $w(1-\\delta_a)\\Delta\\phi\\Delta\\rho_v$ per step. (5) A cancellation-free $S_m$ built from Min/Max, so that $f_r=(1-\\delta_w)S_m(1-\\psi_s)$. (6) Initial-ice mass error bounded by $\\rho_i(1-\\delta_w)\\xi_g A/2$, scaling with $\\xi_g$. Every item needs its check before it is used.'}
- {'to': 'foreman', 'text': 'For the rerun, please confirm which of these the foreman may settle and which only the user can choose: the tolerances $\\epsilon_{leak}=0.01$ and $\\epsilon_\\chi=0.04$, kept from S048 as my choices; the largest ice radius in the curvature test, taken as 24 µm, which sets the upper bound on $\\epsilon_\\rho$; and the ice-body thickness in the leak bound, taken as $\\ell_p=10$ µm.'}

