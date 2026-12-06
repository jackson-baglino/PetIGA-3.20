# 20261125-201254_S031_choose

Run `20261125-230020_20261125-201254_S031_choose` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Score at least four distinct pore-scale modeling approaches for water ice in a granular regolith against all twelve criteria: requirements 4.1 to 4.11 of the brief, plus criterion 12, the hard constraint of finite elements in PETSc/PetIGA on a fixed structured spline mesh with implicit time stepping. Cite checked claims from the input read steps. Candidates may include: a phase-field model for ice with grains as a fixed diffuse domain or smoothed boundary; a phase-field model with a thin-interface analysis and anti-trapping-type corrections; a multi-phase diffuse-interface model with the solid as a phase; and a sharp-interface or level-set formulation. For each approach, state how it handles Gibbs-Thomson at the local temperature, Hertz-Knudsen kinetics over the full ranges of condensation coefficient and temperature, exact conservation of water mass and energy, grains of any shape anywhere, absence of spurious phases or gas layers at grains, the prescribed contact angle, positivity of phase fractions and vapor, any numerical length it introduces, and cost for the 90 x 48 micrometre 2D sample. Choose one approach and say why. If the best approach cannot be solved under criterion 12, or the constraint is a real obstacle, say so explicitly as an open question for the user instead of forcing a choice. List as open questions any literature gaps that the choice or the coming derivation depends on.  Your inputs are in inputs/: goal.md (the goal brief; read it all), parameters.json, and the claims files of the papers read so far (*claims.json). Each claim has an id, a verbatim quote, and quote_check.ok, which is true when a script found the quote on its page; each claims file also lists the paper's extracted equations (marked mineru-extraction, not quote-checked).  Score at least four distinct modeling approaches found in these papers on each of twelve criteria, from 0 to 3: criteria 1 to 11 are the requirements of section 4 of the brief, and criterion 12 is the computational constraint of section 5 (finite elements with PETSc and PetIGA, in the form of section 7). Criterion 12 is a hard constraint: an approach that cannot be solved that way scores 0 and cannot be chosen; if the approach you judge best scores 0 there, say so in a question to the user. For every score that rests on the literature, cite the ids of claims whose quote_check.ok is true; give the verbatim quote text in your reason, not a paraphrase. Then choose one approach.  Write choice.json in your working folder with exactly this shape: {"candidates": [{"name": str, "description": str, "scores": {"1": {"score": 0-3, "claims": [claim ids], "why": str}, ..., "12": {...}}}], "chosen": the name of one candidate, "reason": str, "fields": [{"name": str, "units": str, "meaning": str}], "equations": [one sentence per equation to be derived], "lengths": [one sentence per numerical length the approach introduces, empty if none], "literature_gaps": [{"topic": str, "why": str, "what to add": str}, one per topic the papers read so far do not cover well enough for this choice, empty if none]}. In scratch/check.py write a function check_choice() that loads choice.json and asserts that every candidate scores all twelve criteria; name it as the check of your scoring step. Return status done with result_expr "" and your scoring in steps.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $W$ | width of the diffuse ice-gas interface (numerical length) | $\mathrm{m}$ | 7e-07 | introduced |
| $\xi$ | width of the smoothed grain surface in the pore indicator (numerical length) | $\mathrm{m}$ | 5e-07 | introduced |
| $h$ | mesh spacing | $\mathrm{m}$ | 1.6e-07 | introduced |
| $\psi$ | smoothed pore indicator from pore_mask, 1 in pore, 0 in grain | 1 | 1 | introduced |
| $\phi$ | ice phase field inside the pore space, 1 in ice, 0 in gas | 1 | 0.5 | introduced |
| $\phi_t$ | auxiliary field equal to the time derivative of the phase field | $\mathrm{s^{-1}}$ | 1e-05 | introduced |
| $d_0(T)$ | capillary length gamma_iv a^3/(k_B T) at the local temperature | $\mathrm{m}$ | 1.3e-09 | introduced |
| $\beta_{sub}(T,\alpha_c)$ | kinetic attachment coefficient sqrt(2 pi m_w/(k_B T))/alpha_c | $\mathrm{s\,m^{-1}}$ | 0.0084 | introduced |
| $D_v$ | diffusivity of water vapor in air (order-of-magnitude value only; law still to be cited) | $\mathrm{m^{2}\,s^{-1}}$ | 2e-05 | introduced |
| $\ell_k$ | kinetic length beta_sub D_v comparing attachment and diffusion | $\mathrm{m}$ | 1.7e-07 | introduced |
| $N_n$ | number of mesh nodes allowed for the 2D sample | 1 | 1.6e+05 | introduced |
| $N_f$ | number of unknown fields of the chosen model | 1 | 5 | introduced |
| $S_j$ | total score of candidate j over the twelve criteria | 1 | 31 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; the temperature range $-80$ to $0\,^{\circ}\mathrm{C}$ and the conditions of the brief.
- **A2.** A2: For the cost estimate only, the vapor diffusivity is taken as $D_v\approx2\times10^{-5}\,\mathrm{m^2\,s^{-1}}$, the constant used by Fourteau 2021 and Bouvet 2024. It is not a model value.

## Derivation

### S1. Five candidate approaches

I read every claims file and grouped the methods in the papers into five distinct approaches. These are: the Kaempfer–Plapp phase field with grains as a smoothed domain (PF-KP-SB); the same model with a thin-interface analysis and an anti-trapping current (PF-TI-AT-SB); a multi-phase diffuse-interface model with the grain as a fixed phase (MP-DI); a sharp-interface or level-set model (SI-LS); and the kinetics-limited phase field of Bouvet 2022 (PF-KL).

$$
j \in \{\text{PF-KP-SB},\ \text{PF-TI-AT-SB},\ \text{MP-DI},\ \text{SI-LS},\ \text{PF-KL}\}
$$

*Uses:* given. *Operation:* classification of the methods in the input claims. *Checked by:* none (This is a reading step: grouping papers into approaches is a judgment, and no tool can check it.)

### S2. Scales that set the kinetics and cost scores

Before scoring kinetics and cost, I computed $d_0(T)$, $\beta_{sub}$ over the range of $\alpha_c$, the kinetic length $\ell_k=\beta_{sub}D_v$, and the mesh spacing allowed for the 90 x 48 micrometre sample with 5 fields. At $\alpha_c=1$, $\ell_k$ is about 0.15 micrometre, below the affordable $W$ of about 0.7 micrometre. So a model without a thin-interface kinetic correction cannot reach $\alpha_c=1$.

$$
\ell_k=\beta_{sub}D_v\approx1.4\text{--}1.7\times10^{-7}\,\mathrm{m}\ (\alpha_c=1),\quad h\ge\sqrt{\frac{90\times48\,\mu\mathrm{m}^2}{8\times10^5/N_f}}=0.164\,\mu\mathrm{m},\quad W\approx4\text{--}5\,h
$$

*Uses:* S1, given. *Operation:* evaluate the defining relations of parameters.json and count unknowns. *Checked by:* `check_cost` in `scratch/check.py`: d0 = 1.331e-9 m at 193.15 K, 9.408e-10 m at 273.15 K; beta_sub = 8.4e-3 to 84 s/m (193 K), 7.06e-3 to 70.6 s/m (273 K); beta*D = 1.4e-7 to 1.7e-3 m; 5 fields: nodes <= 160000, h >= 0.164 um, W = 0.66-0.82 um

### S3. Scores on all twelve criteria

I scored each candidate from 0 to 3 on requirements 4.1 to 4.11 and on criterion 12, citing only claims whose quote check passed. The build script copies each quote verbatim into the reason. Totals: PF-TI-AT-SB 31, PF-KP-SB 26, SI-LS 24 (but 0 on criterion 12), MP-DI 19, PF-KL 14.

$$
S_j=\sum_{c=1}^{12}s_{j,c},\quad S=(26,\,31,\,19,\,24,\,14),\quad s_{\text{SI-LS},12}=0
$$

*Uses:* S1, S2, A1. *Operation:* score each candidate against each criterion. *Checked by:* `check_choice` in `scratch/check.py`: candidates 5 all 12 criteria scored; totals {'PF-KP-SB': 26, 'PF-TI-AT-SB': 31, 'MP-DI': 19, 'SI-LS': 24, 'PF-KL': 14} ; cited claims 107 all quote_check.ok and verbatim; chosen PF-TI-AT-SB

### S4. Choice: thin-interface phase field with smoothed grains

PF-TI-AT-SB has the highest total, no criterion below 2, and passes the hard constraint. The sharp-interface model SI-LS cannot be written as $F_0-\nabla\cdot F_1=0$ on a fixed spline mesh, so it is excluded, but it was not the best overall. The chosen model has five fields $\psi,\phi,\rho_v,T,\phi_t$ and two numerical lengths, $W$ and $\xi$. The auxiliary field $\phi_t$ keeps the time derivative out of the anti-trapping flux in $F_1$.

$$
j^*=\arg\max_{j:\,s_{j,12}>0}S_j=\text{PF-TI-AT-SB},\quad u=(\psi,\phi,\rho_v,T,\phi_t)
$$

*Uses:* S3. *Operation:* choose the highest-scoring candidate with a nonzero score on criterion 12. *Checked by:* `check_choice` in `scratch/check.py`: asserts the chosen candidate has the maximum total and a nonzero score on criterion 12: passed

## Result

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Temperature dependence of $D_v$ in the cost estimate | It changes $\ell_k$ by a factor below 2 over the range. It does not change which candidates can reach $\alpha_c=1$. |
| Wall-clock time per test | It cannot be estimated without the solver. The 30-minute limit is left open, which is why PF-TI-AT-SB scores 2, not 3, on criterion 10. |

## Questions

- {'to': 'user', 'text': 'No paper read so far gives a law for the diffusivity of water vapor in air as a function of temperature and pressure; the brief requires one, cited, over -80 to 0 C at 1 atm. Bouvet et al. 2024 cite Massman (1998) for their constants. May the run fetch it, or will you add a source to Zotero?', 'options': ['Add Massman (1998) to Zotero and read it', 'I will add another source', 'Search the library with: diffusion coefficient water vapor air temperature pressure']}
- {'to': 'user', 'text': 'The derivation needs a thin-interface analysis for growth from vapor. Vapor diffuses only in the gas, the density jump is large, ice and air conduct heat very differently, and d_0 and beta_sub depend on temperature. No paper read covers this; Kaempfer and Plapp call it beyond their scope. Should these be added: Karma and Rappel (1998), Almgren (1999) on unequal conductivities, Ohno and Matsuura (2009), Plapp (2011)?', 'options': ['Add them and read them before the derivation', 'Derive from Echebarria 2004 and Karma 2001 alone', 'Add only Karma and Rappel (1998) and Almgren (1999)']}
- {'to': 'user', 'text': 'No paper read so far shows a contact-angle condition for a growing (non-conserved) phase field at a smoothed wall over 20 to 160 degrees with no gas layer. Should the Warren et al. paper that Yu, Chen and Thornton cite for this condition, and Ding and Spelt (2007), be added?', 'options': ['Add both', 'Derive from Yu, Chen and Thornton alone']}
- {'to': 'foreman', 'text': 'The anti-trapping flux contains the time derivative of phi, which the model format forbids in F_1. I plan to add an auxiliary unknown phi_t with the equation phi_t - d(phi)/dt = 0, so the model has 5 fields (h about 0.16 micrometre, W about 0.7 micrometre). Please confirm this is acceptable.'}
- {'to': 'foreman', 'text': 'pore_mask arrives as a 0/1 field at the nodes, but the smoothed-boundary method needs a smooth profile of width xi. I plan to build psi inside the model with a time-independent smoothing equation driven by pore_mask. The alternative is to supply a pre-smoothed pore_mask (tanh of the signed distance, as in Yu, Chen and Thornton). Which should the derivation assume?'}

