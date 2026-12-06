# 20261123-224245_S012_choose

Run `20261123-232131_20261123-224245_S012_choose` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Score at least 4 distinct model types on all seven criteria of brief section 5 (0-3 each), citing checked claim IDs from the input read steps for every literature-based score, then choose one and write choice.json. Candidates should include at least: (a) the current two-phase phase field with grains as a domain boundary (Kaempfer & Plapp / Moure & Fu); (b) diffuse solid / smoothed boundary method, with a fixed grain field psi embedded in a two-phase ice-gas phase field; (c) a three-phase ice-gas-grain phase field (ternary / modified multi-phase); (d) a three-phase sintering-type model that is interfacially consistent. Score criterion 6 (solver form, section 6) strictly: a candidate that cannot be written as F0 - div F1 = 0 in fields plus psi and grad psi scores 0 and cannot be chosen. Under criterion 5, state the heat-capacity difference (sum of each phase's rho*c weighted by its volume fraction, versus the current blended product). Use no numbers from memory.  Your inputs are in inputs/: goal.md (the goal brief; read it all, especially sections 3 to 7), parameters.json, and the claims files of the papers read so far (*claims.json). Each claim has an id, a verbatim quote, and quote_check.ok, which is true when a script found the quote on its page; each claims file also lists the paper's extracted equations (marked mineru-extraction, not quote-checked).  Score at least four distinct model types found in these papers on each of the seven criteria of the brief (section 5), from 0 to 3. For every score that rests on the literature, cite the ids of claims whose quote_check.ok is true; give the verbatim quote text in your reason, not a paraphrase. Criterion 6 (the required solver form, section 6) is a hard constraint: a type that cannot be written in that form scores 0 and cannot be chosen. Then choose one type.  Write choice.json in your working folder with exactly this shape: {"candidates": [{"name": str, "description": str, "scores": {"1": {"score": 0-3, "claims": [claim ids], "why": str}, ..., "7": {...}}}], "chosen": the name of one candidate, "reason": str, "fields": [{"name": str, "units": str, "meaning": str}], "equations": [one sentence per equation to be derived]}. In scratch/check.py write a function check_choice() that loads choice.json and asserts that every candidate scores all seven criteria; name it as the check of your scoring step. Return status done with result_expr "" and your scoring in steps.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $\phi$ | ice fraction of the pore space (1 ice, 0 gas); ice volume fraction is $\psi\phi$ | 1 | 0.5 | introduced |
| $\psi$ | fixed grain field, 1 in pore space, 0 in grain (given by the brief) | 1 | 1 | introduced |
| $C(\phi,\psi)$ | heat capacity per unit volume, volume-fraction sum of the phases' $\rho c$ | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 9e+05 | introduced |
| $C_{b}(\phi)$ | current model's blended heat capacity $[\phi\rho_i+(1-\phi)\rho_a][\phi c_i+(1-\phi)c_a]$ | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 6.9e+05 | introduced |
| $C_i$ | volumetric heat capacity of ice (parameters.json) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.8e+06 | introduced |
| $C_a$ | volumetric heat capacity of air (parameters.json) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.4e+03 | introduced |
| $C_g$ | volumetric heat capacity of grain (parameters.json) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 2.44e+06 | introduced |
| $\rho_i$ | ice density | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $\rho_a$ | air density | $\mathrm{kg\,m^{-3}}$ | 1.34 | introduced |
| $c_i$ | specific heat of ice, $C_i/\rho_i$ | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 1.96e+03 | introduced |
| $c_a$ | specific heat of air, $C_a/\rho_a$ | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 1.04e+03 | introduced |
| $c(x,t)$ | generic transported concentration in the SBM equation of Chadwick et al. | $\mathrm{kg\,m^{-3}}$ | 0.00085 | introduced |
| $D$ | generic diffusivity in the SBM equation | $\mathrm{m^{2}\,s^{-1}}$ | 1.9e-05 | introduced |
| $\tau$ | phase-field relaxation time | $\mathrm{s}$ | 5.86e+03 | introduced |
| $W$ | phase-field interface width | $\mathrm{m}$ | 8.6e-07 | introduced |
| $\lambda$ | phase-field coupling constant | 1 | 1 | introduced |
| $\Delta u$ | supersaturation driving term $u-u_{eq}(T)$ | 1 | 1e-06 | introduced |
| $\epsilon$ | length multiplying the wetting term (Yang et al. 2023) | $\mathrm{m}$ | 8.6e-07 | introduced |
| $\theta$ | ice-grain contact angle | $\mathrm{rad}$ | 1.57 | introduced |
| $R$ | residual $F_0-\nabla\cdot F_1$ of the $\phi$ equation | 1 | 0 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions, air at 1 atm near $-20\,^\circ$C, as in the brief.
- **A2.** A2: The grain field $\psi$ is fixed in time ($\partial_t\psi=0$), as in brief section 4.
- **A3.** A3: The heat capacity per unit volume is the volume-fraction sum of the phases' $\rho c$ (brief section 4).
- **A4.** A4: The specific heats are $c_i=C_i/\rho_i$ and $c_a=C_a/\rho_a$, computed from parameters.json.

## Derivation

### S1. Checked claims and candidate types

I read all claims files and kept only claims with quote_check.ok true. They give five distinct model types: (A) the current two-phase model with the grain as the domain edge, (B) the smoothed-boundary method with a fixed $\psi$, (C) a ternary ice-gas-grain phase field, (D) the interfacially consistent sintering model, and (E) volume-conserving Allen-Cahn. Every cited quote is copied by script from the claims files, so it is verbatim.

$$
\{A,B,C,D,E\},\quad \text{claims cited}=55,\ \text{all } \mathrm{ok}=\mathrm{true}
$$

*Uses:* given. *Operation:* inventory of claims with quote_check.ok = true, grouped by model type. *Checked by:* `check_choice` in `scratch/check.py`: candidates: 5 all score 7 criteria; claims cited: 55 (all ok, quotes verbatim)

### S2. SBM transport is in conservation form

Chadwick's SBM equation carries $1/\psi$ factors and the paper does not state conservation. Multiplying by $\psi$ gives a divergence form, because $\psi$ does not depend on time. This supports criterion 2 for B.

$$
\psi\left[\partial_t c-\frac{1}{\psi}\nabla\cdot(\psi D\nabla c)\right]=\partial_t(\psi c)-\nabla\cdot(\psi D\nabla c)
$$

*Uses:* given, A2. *Operation:* multiply the SBM equation by $\psi$ and use $\partial_t\psi=0$. *Checked by:* `check_s2` in `scratch/check.py`: psi*(SBM eq) - conservative form = 0

### S3. Heat-capacity difference (criterion 5)

The brief asks for the difference between the volume-fraction sum of $\rho c$ and the current blended product. Expanding the product gives a term that vanishes in the bulk phases and peaks inside the interface. With the parameters.json values at $\phi=1/2$, the blended value is 23 % lower ($6.91\times10^5$ vs $9.01\times10^5$ J m$^{-3}$ K$^{-1}$).

$$
C_b(\phi)-\left[\phi\rho_i c_i+(1-\phi)\rho_a c_a\right]=-\phi(1-\phi)(\rho_i-\rho_a)(c_i-c_a)
$$

*Uses:* given, A3, A4. *Operation:* expand the blended product and subtract the volume-fraction sum (at $\psi=1$). *Checked by:* `check_s3` in `scratch/check.py`: blended - vfsum = phi*(c_a - c_i)*(phi - 1)*(rho_a - rho_i) ; equals target: True; phi=1/2: blended=6.912e+05, vfsum=9.013e+05, rel diff=-0.233; units J/K/m^3 for both

### S4. Reduction of B at psi = 1

For B, I write the $\psi$-weighted phase-field residual, which includes the $|\nabla\psi|$ wetting term of Yang et al. Setting $\psi\equiv1$ returns the Kaempfer-Plapp residual exactly. This supports criterion 5 (only the heat capacity of S3 differs).

$$
R=\psi\left[\tau\partial_t\phi-(\phi-\phi^3)-\lambda\Delta u(1-\phi^2)^2\right]+\epsilon\phi(\phi-1)|\nabla\psi|\cos\theta-\nabla\cdot(\psi W^2\nabla\phi)\;\xrightarrow{\psi=1}\;\tau\partial_t\phi-(\phi-\phi^3)-\lambda\Delta u(1-\phi^2)^2-W^2\nabla^2\phi
$$

*Uses:* given, S2. *Operation:* substitute $\psi=1$, $\nabla\psi=0$. *Checked by:* `check_s4` in `scratch/check.py`: residual(psi=1) - KP residual = 0

### S5. Scores on the seven criteria

Each candidate gets a 0-3 score on every criterion, with the verbatim quotes in the reasons. Criterion 6 is scored strictly: E needs a ratio of domain integrals as its Lagrange multiplier, so it cannot be written as $F_0-\nabla\cdot F_1=0$ and scores 0.

$$
\Sigma_A=16,\ \Sigma_B=20,\ \Sigma_C=14,\ \Sigma_D=10,\ \Sigma_E=3\ (\text{E: criterion }6=0)
$$

*Uses:* S1, S2, S3, S4. *Operation:* score each type against brief section 5 and sum the scores. *Checked by:* `check_choice` in `scratch/check.py`: totals: A 16, B 20, C 14, D 10, E 3; chosen: B_smoothed_boundary_two_phase_in_pore criterion 6: 3

### S6. Choice and fields

B is the only type with at least 2 on every criterion, and it passes criterion 6. It keeps the calibrated two-phase physics and adds grains through the fixed $\psi$ without a third phase. The contract maps ice to $\psi\phi$, gas to $\psi(1-\phi)$ and grain to $1-\psi$.

$$
\text{chosen}=B:\ (\phi,T,\rho_v;\psi),\quad C(\phi,\psi)=\psi\phi C_i+\psi(1-\phi)C_a+(1-\psi)C_g
$$

*Uses:* S5. *Operation:* choose the highest-scoring admissible type. *Checked by:* `check_choice` in `scratch/check.py`: chosen in candidates, criterion 6 > 0, fields include T and rho_v; choice.json written

## Result

$$
\text{chosen: B, smoothed-boundary two-phase model; fields } \phi, T, \rho_v \text{ with fixed } \psi;\; C(\phi,\psi)=\psi\phi C_i+\psi(1-\phi)C_a+(1-\psi)C_g
$$

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Inside the grain ($\psi=0$), the $\psi$-weighted $\phi$ and water equations degenerate | This is not neglected but deferred to the derivation. A non-degenerate time term there (for example $\tau\partial_t\phi$ without the $\psi$ factor) keeps the equations solvable and does not change the physics in the pore. It is listed in choice.json. |
| Moving the Yang et al. wetting term from Cahn-Hilliard to our Allen-Cahn $\phi$ equation | The term is local and of the same form, but its derivation for Allen-Cahn is a derivation step and not taken from a paper. For $\theta=90^\circ$ (parameters.json), $\cos\theta=0$ and the term vanishes. |
| Moure & Fu time-scaling factors $\xi_T$ and $\xi_v$ | They change transients, not the equilibrium or the conservation form. Keeping them or not is a stated choice for the derivation. |

## Questions

- Not blocking: inside the grain, should $\phi$ and $\rho_v$ be frozen by a non-degenerate time term (my plan), or should the derivation use another regularization? The brief does not fix this.

