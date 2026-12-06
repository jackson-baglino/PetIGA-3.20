# 20261125-145343_S034_choose

Run `20261125-180719_20261125-145343_S034_choose` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Score at least four distinct pore-scale modeling approaches for the evolution of water ice in the pores of a granular regolith against all twelve criteria of the brief: requirements 1 to 11 of section 4, plus criterion 12, the hard computational constraint (finite elements with PETSc/PetIGA, a fixed structured spline mesh, implicit time stepping). Use the checked claims from the input read steps. Candidate families to consider include: diffuse-interface (phase-field) models of ice and vapor with grains entering through the gridded pore mask (for example smoothed-boundary or diffuse-solid treatment); grand-potential phase-field formulations; sharp-interface front tracking or level-set models; and multi-phase-field models that treat grain, ice and gas as separate phases. For each criterion, give each approach a score and cite the checked claims behind it. Choose one approach and state why. Name any numerical lengths the chosen approach introduces; their bounds are derived later. If no approach that meets the requirements can be solved under criterion 12, say so explicitly. Also list every topic for which the checked claims are thin or missing, for example the saturation vapor density law over ice and its coefficients, or the law for vapor diffusivity in air.  Your inputs are in inputs/: goal.md (the goal brief; read it all), parameters.json, and the claims files of the papers read so far (*claims.json). Each claim has an id, a verbatim quote, and quote_check.ok, which is true when a script found the quote on its page; each claims file also lists the paper's extracted equations (marked mineru-extraction, not quote-checked).  Score at least four distinct modeling approaches found in these papers on each of twelve criteria, from 0 to 3: criteria 1 to 11 are the requirements of section 4 of the brief, and criterion 12 is the computational constraint of section 5 (finite elements with PETSc and PetIGA, in the form of section 7). Criterion 12 is a hard constraint: an approach that cannot be solved that way scores 0 and cannot be chosen; if the approach you judge best scores 0 there, say so in a question to the user. For every score that rests on the literature, cite the ids of claims whose quote_check.ok is true; give the verbatim quote text in your reason, not a paraphrase. Then choose one approach.  Write choice.json in your working folder with exactly this shape: {"candidates": [{"name": str, "description": str, "scores": {"1": {"score": 0-3, "claims": [claim ids], "why": str}, ..., "12": {...}}}], "chosen": the name of one candidate, "reason": str, "fields": [{"name": str, "units": str, "meaning": str}], "equations": [one sentence per equation to be derived], "lengths": [one sentence per numerical length the approach introduces, empty if none], "literature_gaps": [{"topic": str, "why": str, "what to add": str}, one per topic the papers read so far do not cover well enough for this choice, empty if none]}. In scratch/check.py write a function check_choice() that loads choice.json and asserts that every candidate scores all twelve criteria; name it as the check of your scoring step. Return status done with result_expr "" and your scoring in steps.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $s_{X,c}$ | score of candidate X on criterion c (0 to 3) | 1 | 2 | introduced |
| $\Sigma_X$ | sum of the scores of candidate X over criteria 1 to 11 | 1 | 24 | introduced |
| $\psi$ | the known field pore_mask: 1 in pore space, 0 in grains | 1 | 1 | introduced |
| $W$ | width of the diffuse ice–gas interface (numerical length) | $\mathrm{m}$ | 1e-06 | introduced |
| $h$ | mesh spacing | $\mathrm{m}$ | 2.5e-07 | introduced |
| $D_v$ | diffusivity of water vapor in air (literature value 2e-5 used only for the estimate) | $\mathrm{m^{2}\,s^{-1}}$ | 2e-05 | introduced |
| $\ell_k$ | kinetic length D_v beta_sub that sets the thin-interface bound on W | $\mathrm{m}$ | 1.4e-07 | introduced |
| $N_u$ | number of unknowns for the 2D 90 um x 48 um sample with three fields | 1 | 2.09e+05 | introduced |
| $L_x$ | sample width, 90 um | $\mathrm{m}$ | 9e-05 | introduced |
| $L_y$ | sample height, 48 um | $\mathrm{m}$ | 4.8e-05 | introduced |
| $\lambda$ | phase-field coupling constant, d_0' = a_1 W/lambda | 1 | 4e+08 | introduced |
| $N_{claims}$ | number of claims whose quote_check.ok is true across the 21 claims files | 1 | 865 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm, and the temperature range and conditions of the brief (work order).
- **A2.** A2: For the affordability estimate only, $D_v = 2\times10^{-5}$ m$^2$ s$^{-1}$ (fourteau_2021_fe26-c041) and four mesh spacings per $W$ (chadwick_2018_c8fb-c014 gives 4 to 6 grid points). Neither value enters the model.
- **A3.** A3: A score rests on what the checked claims show. Where a mechanism is plausible but no checked claim covers it (for example, a contact angle at a smoothed grain boundary), the score is at most 1.

## Derivation

### S1. Collect the checked claims

Scores may cite only claims whose quote was found on its page. So the first step keeps only those claims from the 21 claims files in inputs/ and lists them with their quotes.

$$
N_{claims} = 865
$$

*Uses:* given. *Operation:* filter the claims files on quote_check.ok = true. *Checked by:* none (Done by scratch/ls.py, which printed 865 and wrote scratch/claims.txt. This is a data selection, not a mathematical step.)

### S2. Define five distinct candidates

The brief asks for at least four distinct approaches found in the papers. From the claims: (A) a Kaempfer–Plapp thin-interface phase field with grains through a smoothed boundary from $\psi$ (Strachota, Chadwick); (B) Plapp's grand-potential phase field; (C) a sharp interface by front tracking or level set (Braun, Bouvet 2024, Fourteau); (D) a multi-phase field with grain, ice and gas as separate phases (Zhang, Yang); (E) kinetic-limited Allen–Cahn mean-curvature flow (Bouvet 2022).

$$
X \in \{A, B, C, D, E\}
$$

*Uses:* S1. *Operation:* classification of the modeling families in the checked claims. *Checked by:* none (A modeling judgment; there is nothing to compute.)

### S3. Score every candidate on all twelve criteria

Each candidate gets a score from 0 to 3 on requirements 1–11 and on criterion 12, citing checked claims. The verbatim quotes are copied into each reason by scratch/build_choice.py, so none is retyped by hand. Totals: $\Sigma_A=24$, $\Sigma_B=22$, $\Sigma_C=28$, $\Sigma_D=18$, $\Sigma_E=11$; on criterion 12, $s_{C,12}=0$ and every other candidate scores at least 2.

$$
s_{X,c} \in \{0,1,2,3\},\quad c = 1,\dots,12
$$

*Uses:* S2, S1. *Operation:* scoring against the brief's section 4 and section 5. *Checked by:* `check_choice` in `scratch/check.py`: check_choice: OK, 5 candidates, all 12 criteria scored; chosen = A: | A: [2,2,3,3,2,1,2,2,2,2,3,2] sum(1-11)=24 crit12=2 | B: [2,2,3,3,2,1,1,2,2,1,3,2] 22, 2 | C: [3,3,3,2,3,1,3,3,3,2,2,0] 28, 0 | D: [2,1,3,2,1,2,1,1,2,1,2,2] 18, 2 | E: [1,1,1,0,0,0,0,2,2,3,1,3] 11, 3

### S4. Affordability estimate for A

The score of A on requirement 10 rests on a count of unknowns. For the $90\,\mu$m $\times$ $48\,\mu$m sample with $h = W/4$ and three fields, $W = 1\,\mu$m gives $N_u \approx 2.1\times10^5$, below $8\times10^5$; $W = 0.5\,\mu$m gives $8.3\times10^5$, just above. The kinetic length $\ell_k = D_v\beta_{sub}$ runs from about $1.4\times10^{-7}$ m at $\alpha_c = 1$ to about $1.4\times10^{-3}$ m at $\alpha_c = 10^{-4}$.

$$
N_u = 3\left(\frac{L_x}{h}+1\right)\left(\frac{L_y}{h}+1\right),\quad h = \frac{W}{4},\quad \ell_k = D_v\,\beta_{sub}
$$

*Uses:* S3, given. *Operation:* evaluate beta_sub from parameters.json and count mesh nodes. *Checked by:* `check_affordability` in `scratch/check.py`: T=263 K: alpha=1e-4 -> D_v*beta_sub=1.44e-3 m; alpha=1e-3 -> 1.44e-4 m; alpha=1 -> 1.44e-7 m (similar at 193 K and 273 K). W=2e-6: unknowns 5.27e4 fits; W=1e-6: 2.09e5 fits; W=5e-7: 8.33e5 exceeds 8e5.

### S5. Apply the hard constraint

Criterion 12 is a hard constraint. The sharp-interface candidate C needs a body-fitted remeshed mesh, or interface conditions imposed on a surface cutting through a fixed mesh. Neither fits the fields-only form $F_0 - \nabla\cdot F_1$ on a fixed spline mesh, and regularizing C to make it fit turns it into A. So C is excluded, even though it has the highest $\Sigma$.

$$
s_{C,12} = 0 \Rightarrow C \text{ excluded}
$$

*Uses:* S3. *Operation:* exclude every candidate with s_{X,12} = 0. *Checked by:* `check_choice` in `scratch/check.py`: check_choice asserts that the chosen candidate has crit12 > 0; it passed (A: crit12 = 2).

### S6. Choose A

Among the admissible candidates, A has the highest sum and no score of 0. It recovers C's interface conditions in the thin-interface limit, with an error that can be derived as a function of $W$. B is shown only for isothermal systems and is degenerate in ice. D risks spurious third phases. E has no vapor transport and no grains.

$$
\Sigma_A = 24 > \Sigma_B = 22 > \Sigma_D = 18 > \Sigma_E = 11
$$

*Uses:* S3, S5. *Operation:* maximum of Sigma_X over candidates with s_{X,12} > 0. *Checked by:* `check_choice` in `scratch/check.py`: Totals as printed in S3.

### S7. Name A's numerical lengths and the literature gaps

A introduces three numerical lengths, whose bounds are derived later: the interface width $W$, the width of the smoothed grain boundary in $\psi$, and a regularization length for the interface normals. Six topics are thin or missing in the checked claims and are listed in choice.json under literature_gaps.

$$
W \ll \min(R,\ \ell_k\text{-type lengths}),\quad h = W/n_W
$$

*Uses:* S6, S4. *Operation:* list the lengths and the gaps. *Checked by:* none (These are statements for the later derivation; the bounds are derived later, so there is nothing to compute yet.)

## Result

$$
\text{chosen} = A:\ \text{thin-interface ice–vapor phase field with smoothed-boundary grains},\quad s_{A,12}=2>0,\ s_{C,12}=0
$$

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Anisotropic or faceted attachment kinetics | The brief prescribes one isotropic $\alpha_c$ per run. Kaempfer and Plapp (c051) note that faceting would make the bounds on $W$ impossible to meet for all orientations. |
| Surface diffusion as a sintering mechanism | The brief's physics is vapor transport only. The claims (molaro c004, demmenie c001) find vapor transport dominant for ice sintering, except at very small necks. |
| Convection of the pore air | Excluded by the brief (diffusion only). Rayleigh numbers in snow are at most about 0.85 (bouvet_2024_3aa7-c066), and the pores here are far smaller. |

## Questions

- {'to': 'foreman', 'text': "The sharp-interface candidate C has the highest total on requirements 1–11 ($\\Sigma_C=28$ against $\\Sigma_A=24$) but scores 0 on criterion 12. I judge A the best approach overall, not C. A's diffuse interface handles the gridded grain input and topology changes, and it recovers C's conditions as $W\\to0$. So I do not think the brief's 'stop and ask the user' case applies. If you read the brief differently, please pass this to the user."}
- {'to': 'foreman', 'text': 'The literature gaps in choice.json should go to the user as additions to the Zotero library. Two of them are needed before the model file can be written: the saturation vapor density law over ice with coefficients down to 193 K (Murphy and Koop 2005) and the law for vapor diffusivity in air (Massman 1998). The wetting condition at a smoothed boundary and the one-sided thin-interface/antitrapping analysis (Karma 2001; Echebarria et al. 2004) are needed for requirements 6, 1, 2 and 9.'}
- {'to': 'foreman', 'text': 'Note for the derivation steps: at $\\alpha_c = 1$ the kinetic length $D_v\\beta_{sub}$ is about 0.14 µm, smaller than an affordable $W \\approx 1$ µm. So the bound cannot be $W \\ll D_v\\beta_{sub}$; the derivation must use the thin-interface correction of $\\tau$ (Karma; kaempfer_plapp_2009-c019). Also, the antitrapping flux contains $\\partial_t\\phi$, which the model format does not allow in $F_1$, so it needs an auxiliary field.'}

