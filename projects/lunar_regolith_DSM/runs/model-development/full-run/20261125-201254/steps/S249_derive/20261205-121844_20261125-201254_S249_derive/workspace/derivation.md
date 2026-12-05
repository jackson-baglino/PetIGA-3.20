# 20261125-201254_S249_derive

Run `20261205-121844_20261125-201254_S249_derive` · status **blocked** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> One operation, from the S230 model. Find which S230 term makes the first implicit time step unsolvable from the RP_CA_90_undercut initial state, and give a change that makes it solvable while keeping the wedge-closing drive. Evidence: the S230 code passes RP_CA_90, CA_60, CA_120, CL_grow, CL_shrink, CORE_90 and CORE_150. The undercut test fails at 0 % with DIVERGED_STEP_REJECTED (52 failed solves). The S202 model, before the S224-S226 changes, ran this setup and only stalled. Setup: the RP_CA_90 cap at -20 C, with gas pushed 2.5 um under each edge in the rows within 0.3 um of the wall, open to the outside gas. Under the wedge, the ice field inside the grain is continued as gas. Suspects, in order: (a) the S224/S225 wedge or relaxation term (g_w, N_g, the projected (1 - a_s) grad(phi) G_n flux). At the start, gas fraction and mask gradient are both of order one over a 2.5 um band, so this term may be stiff; compare its time scale with the S202 tau_phi. (b) A regularization in it that vanishes or changes sign at gas-wall contact, which would make the Jacobian non-smooth. (c) The conversion inside the grain under the wedge. Give the stiff coefficient's size and the corrected definition. Show that conservation and the passing tests' behavior are unchanged, and that the no-gas contact is still an exact, stable solution. List every edit for the next model step.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\phi$ | ice phase field (S230 field), 1 in ice, 0 in gas | 1 | 0.5 | introduced |
| $q_c$ | counted ice per total volume (S230 field), index-1 relation q_c = S_g clamp(phi) | 1 | 0.5 | introduced |
| $\rho_v$ | vapor density per unit gas volume (S230 field) | $\mathrm{kg\,m^{-3}}$ | 0.00088 | introduced |
| $S_g$ | clamped pore indicator Min(Max(pore_mask,0),1) (S230 function) | 1 | 0.6 | introduced |
| $\chi_b$ | core indicator complement Min(1, S_g/delta_w) (S230 function, from S223 S10) | 1 | 1 | introduced |
| $\mathbf K_\phi$ | grain-side extension flux of the phi equation (S230 Kphi_x, Kphi_y, Kphi_z) | $\mathrm{m}$ | 1e-07 | introduced |
| $\epsilon_c$ | grain vapor conductance weight (S230 param; 1e-4 in S202) | 1 | 1e-05 | introduced |
| $g_w$ | diagnostic gas-covered wall density (1-phi) sqrt(N_g) (S230 function, used by no equation) | $\mathrm{m^{-1}}$ | 3e+06 | introduced |
| $N_g$ | regularized squared norm of grad pore_mask (S230 function, unchanged since S202) | $\mathrm{m^{-2}}$ | 4.4e+13 | introduced |
| $G_n$ | projected gradient of rho_v T_K along grad phi (S230 function, unchanged since S202) | $\mathrm{K\,kg\,m^{-3}}$ | 0.1 | introduced |
| $w_b$ | phi relaxation weight (S230 function), delta_w in the wall band | 1 | 1e-06 | introduced |
| $\tau_\phi$ | phase-field relaxation time tau_S041/Q_s (S230 function) | $\mathrm{s}$ | 0.27 | introduced |
| $\delta_w$ | floor of w_b and threshold of chi_b (S230 param) | 1 | 1e-06 | introduced |
| $\epsilon_d$ | isotropic grain-core stiffness ratio (S230 param) | 1 | 0.00025 | introduced |
| $W$ | ice-gas interface width, W = h_m (S230 resolution length) | $\mathrm{m}$ | 1.5e-07 | introduced |
| $h_m$ | mesh spacing (S230 param) | $\mathrm{m}$ | 1.5e-07 | introduced |
| $\rho_i$ | density of ice (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $\rho_{vs}$ | saturation vapor density over flat ice at the local temperature (S230 function) | $\mathrm{kg\,m^{-3}}$ | 0.00088 | introduced |
| $A_v$ | vapor storage weight S_g - (1-delta_a)(q_c - S_g B_c) (S230 function) | 1 | 0.5 | introduced |
| $R_q$ | residual of the index-1 relation, q_c - S_g Min(Max(phi,0),1), at a quadrature point | 1 | 0.05 | introduced |
| $\Delta q_c$ | change of q_c over the first time step | 1 | 0.05 | introduced |
| $\Delta\rho_v$ | change of rho_v over the first time step | $\mathrm{kg\,m^{-3}}$ | 0.0009 | introduced |
| $\Delta t$ | time step of backward Euler | $\mathrm{s}$ | 2.7e-05 | introduced |
| $t_b$ | relaxation time of the phi rows in the wall band, w_b tau_phi = delta_w tau_phi | $\mathrm{s}$ | 2.7e-07 | introduced |
| $t_c$ | relaxation time of the phi extension in the grain core per element, delta_w tau_phi h_m^2/(epsilon_d W^2) | $\mathrm{s}$ | 0.0011 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; the temperature range and conditions of the brief (given).
- **A2.** A2: The undercut start is written by the S202/S230 conversion: control values $q_c=P_m\phi$ at the nodes, $\phi$ continued into the grain along the wall normal, and set to 0 in the grain under the wedge. The interfaces are $\tanh$ profiles of width $W$, and $P_m$ has control values in $\{0,1\}$ (S223 A4).
- **A3.** A3: Reduced check model: 2D, $p=2$, $h_m=W=1.5\times10^{-7}$ m, $40\times22$ elements, a flat wall, a 12-element (1.8 $\mu$m) two-row wedge instead of 2.5 $\mu$m, isothermal ($T_K$ fixed at 253.15 K, no energy row), $\rho_v$ held at $\rho_{vs}$ on the top edge, finite-difference Jacobian, full Newton with backtracking, no bound rejection, $\theta=90^\circ$.

## Derivation

### S1. Only two equation changes from S202 to S230

To find which term separates a stalling run (S202) from a failing one (S230), I compare the two model files item by item, and I trace which functions any equation uses. The only changes are the prefactor of $\mathbf K_\phi$, from $1-S_g$ to $1-\chi_b$ (S223), and $\epsilon_c$, from $10^{-4}$ to $10^{-5}$ (S221). $g_w$ is used by no equation. $N_g$, $G_n$ and the projected flux $(1-a_s)\nabla\phi\,G_n$ are the same strings in S202. So suspect (a), as named, is not a change between the two runs, and $g_w$ cannot be stiff because no equation contains it.

$$
\Delta(\text{S230},\text{S202})=\{\mathbf K_\phi:\ 1-S_g\to1-\chi_b,\ \ \epsilon_c:10^{-4}\to10^{-5}\},\quad g_w\notin\text{equations},\quad N_g,\ G_n,\ \mathbf J\ \text{unchanged}
$$

*Uses:* given. *Operation:* item-by-item comparison of S202_model.json and S230_model.json; reachability of each function from the four equations. *Checked by:* `check_s1` in `scratch/check.py`: S1 changed functions: ['Kphi_x', 'Kphi_y', 'Kphi_z'] ; new functions: ['chi_b', 'g_w', 'R_lim', 'lam_t', 'lam_n', 'Theta_w'] ; params changed: [('eps_c', 0.0001, 1e-05)] ; equation strings changed: [] ; new functions used by an equation: [] ; chi_b used: True ; N_g used: True ; G_n used: True ; N_g, G_n unchanged since S202: True

### S2. Time scales of the phi rows at -20 C

The work order asks how the stiff coefficient compares with $\tau_\phi$. The stiffest $\phi$ coefficient in both models is the band weight $w_b\tau_\phi=\delta_w\tau_\phi$, which S230 did not change. I evaluate it, and the grain-core extension time, at $-20\,^\circ$C.

$$
\tau_\phi=0.270\ \text{s}\ (\alpha_c=1),\ 169\ \text{s}\ (\alpha_c=10^{-3});\quad t_b=\delta_w\tau_\phi=2.7\times10^{-7}\ \text{to}\ 1.7\times10^{-4}\ \text{s};\quad t_c=\frac{\delta_w\tau_\phi h_m^2}{\epsilon_dW^2}=1.1\times10^{-3}\ \text{to}\ 0.68\ \text{s}
$$

*Uses:* S1, given. *Operation:* evaluation of the S230 functions $\tau_\phi$, $w_b$ at $T_K=253.15$ K, $\alpha_c\in\{1,10^{-3}\}$. *Checked by:* `check_s2` in `scratch/check.py`: alpha 1e+00: tau_phi 2.697e-01 s ; band delta_w tau_phi 2.697e-07 s ; core extension time 1.079e-03 s ; alpha 1e-03: tau_phi 1.690e+02 s ; band 1.690e-04 s ; core 6.760e-01 s ; rho_vs 8.844e-04 kg/m3, rho_i/rho_vs 1.039e+06

### S3. The undercut start violates the index-1 relation

Backward Euler cannot remove a defect in a row that has no time derivative by shrinking $\Delta t$. So I evaluate the $q_c$ relation at the quadrature points for the start written by the S202 conversion ($q_c$ control $=P_m\phi$ at the nodes), on a reduced $p=2$, $h_m=W$ mesh. For the plain cap it holds to $1.3\times10^{-7}$. With the two-row undercut it is off by $4.8\times10^{-2}$, where the ice-gas interface of the wedge roof overlaps the wall band ($S_g=0.61$). Of that, $9.5\times10^{-3}$ remains when the grain under the wedge is not set to gas.

$$
\max|R_q|=\max\big|q_c-S_g\min(\max(\phi,0),1)\big|=\begin{cases}1.3\times10^{-7}&\text{cap}\\4.8\times10^{-2}&\text{undercut}\\9.5\times10^{-3}&\text{undercut, grain not overridden}\end{cases}
$$

*Uses:* given, A2, A3. *Operation:* evaluation of $R_q$ at the quadrature points of the converted start. *Checked by:* `check_s3` in `scratch/check.py`: cap: 1.323e-07 at (5.11, 4.11) S_g 0.606 phi 1.000 ; undercut 2 rows: 4.841e-02 at (12.50, 4.11) S_g 0.606 phi 0.207 ; grain under wedge not overridden: 9.469e-03 at (19.11, 4.11) ; undercut 4 rows: 4.836e-02

### S4. The defect makes a step-size-independent water impulse

As $\Delta t\to0$, $\phi$ barely moves (S2), so the $q_c$ row forces $\Delta q_c\to-R_q$, a jump that does not shrink with $\Delta t$. The water row then gives $\rho_i\Delta q_c+A_v\Delta\rho_v-(1-\delta_a)\rho_v\Delta q_c=O(\Delta t)$. With $\rho_i/\rho_{vs}=1.04\times10^6$, a defect of $10^{-2}$ asks for a vapor change of about $10^4\rho_{vs}/A_v$, far outside the physical range, at every step size. This mechanism would explain a failure that no amount of step cutting cures.

$$
\Delta\rho_v\to-\frac{(\rho_i-(1-\delta_a)\rho_v)\,\Delta q_c}{A_v},\qquad \frac{|\Delta\rho_v|}{\rho_{vs}}\approx\frac{1.04\times10^6\,|R_q|}{A_v}
$$

*Uses:* S3, given. *Operation:* limit $\Delta t\to0$ of the backward-Euler water row with $\Delta\phi\to0$; solve for $\Delta\rho_v$. *Checked by:* `check_s4` in `scratch/check.py`: S230 undercut dt/tau 1e-08: rho_v/rho_vs in [-2.06e+00, 2.60e+01], phi min -9.41e-04 ; dt/tau 1e-04: rho_v/rho_vs in [9.96e-01, 1.01e+00], phi min -4.29e-03 (units: [rho_i Delta q_c / A_v] = kg m^-3 = [Delta rho_v])

### S5. The reduced model does not separate S202 from S230

I take one backward-Euler Newton step with the S202 and the S230 $\phi$ flux and $\epsilon_c$ (isothermal, reduced domain), for the cap and for the undercut. Both models converge to the same states within a few percent. In both, the undercut drives $\phi$ to about $-4.5\times10^{-3}$ at $\Delta t=10^{-4}\tau_\phi$, against $-5\times10^{-8}$ for the cap, and $\rho_v$ outside $[0,\rho_i]$-meaningful values at $10^{-8}\tau_\phi$. So neither S230 edit is shown to be the term that makes the step unsolvable, and the defect of S3 is common to both models. This contradicts the reported S202 stall, and I cannot resolve that from my inputs.

$$
\min\phi\big|_{\Delta t=10^{-4}\tau_\phi}^{\text{undercut}}=-4.66\times10^{-3}\ (\text{S202}),\ -4.29\times10^{-3}\ (\text{S230});\qquad \min\phi\big|^{\text{cap}}\approx-4\times10^{-8}
$$

*Uses:* S1, S3, S4, A2, A3. *Operation:* one backward-Euler Newton step of the reduced Galerkin model for both variants. *Checked by:* `check_s4` in `scratch/check.py`: S202 cap 1e-4: phi min -4.83e-08 ; S202 undercut 1e-4: -4.66e-03 ; 1e-8: -9.25e-04, rho_v/rho_vs [-4.98e-01, 2.55e+01] ; S230 cap 1e-4: -3.39e-08 ; S230 undercut 1e-4: -4.29e-03 ; 1e-8: -9.41e-04, rho_v/rho_vs [-2.06e+00, 2.60e+01]

## Result

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Energy equation and latent-heat coupling in the reduced check | Isothermal reduction (A3). The energy row stores latent heat only through $L_{sub}\rho_vA_v$, about $10^{-6}$ of $\rho_i$ per unit $q_c$, so it should not change the $q_c$ impulse of S4. It may matter for the real solver's convergence test, which was not reproduced. |
| Wedge length 1.8 $\mu$m instead of 2.5 $\mu$m, and the coarse reduced domain | The defect of S3 sits at the wedge roof and tip, a few elements wide, so it does not depend on the wedge length. The domain size only sets the vapor supply at finite $\Delta t$. |
| The real solver's bound handling and tolerances | Not in my inputs. The reduced Newton has no bound rejection, so it shows where states go, not how PETSc rejects them. |

## Questions

- {'to': 'foreman', 'text': "Suspect (a), as named, is not a change between the two runs. $g_w$ is used by no equation, and $N_g$, $G_n$ and the projected flux $(1-a_s)\\nabla\\phi\\,G_n$ are the same in S202 and S230 (S1). S224 and S225 changed no equation, so S230 has no 'wedge-closing drive' term to keep or rescale. The only equation edits are the $\\mathbf K_\\phi$ prefactor $1-\\chi_b$ (S223) and $\\epsilon_c=10^{-5}$ (S221). Please confirm that the work order should target these two edits, not a wedge term."}
- {'to': 'foreman', 'text': "My reduced model (S5) gives the same first step for the S202 and the S230 $\\phi$ flux. What it shows instead: the undercut start breaks the index-1 relation $q_c=S_g\\phi$ by $4.8\\times10^{-2}$ at the quadrature points, against $1.3\\times10^{-7}$ for the plain cap (S3). That forces a vapor jump of about $10^6\|R_q\|\\rho_{vs}/A_v$ that does not shrink with $\\Delta t$ (S4), which matches 'fails at 0 %, every step cut fails'. It points to suspect (c), the start and conversion, rather than a model term. To decide, can the main session provide either (1) the S202 run's own first-step log and setup file, to confirm it used the same start (the grain under the wedge set to gas, two gas rows), or (2) for the S230 failure, the field and node where the first rejection occurs and the reason PETSc gives (domain error, bound, or SNES divergence)?", 'options': ['Send the S202 setup and log for the undercut, to compare starts', 'Send the S230 first-rejection field, node and reason', 'Rerun S230 undercut with q_c initialized from the relation (q_c = L2 projection of S_g phi)', "Rerun S202 on today's undercut setup"]}
- {'to': 'foreman', 'text': "If (c) is confirmed, the repair is a consistent start, not a change to the $\\phi$ equation. But the consistent start itself, the $L^2$ projection of $S_g\\,\\mathrm{clamp}(\\phi)$, has $q_c$ controls down to $-4.2\\times10^{-2}$ in the undercut (scratch/undercut_out.txt, 'proj' rows), below the $q_c$ bound. So a correct fix needs either a bound-preserving conversion (for example, the wedge roof placed at least $2W$ above the band, or $\\phi$ written with the relation enforced by a lumped projection), or a derivation that the solver's bound tolerance admits it. Which should the next step derive?"}

