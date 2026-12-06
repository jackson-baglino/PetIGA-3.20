# 20261124-110337_S014_derive

Run `20261124-114146_20261124-110337_S014_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Settle open question S013.Q2 for the water equation derived in S013. The suspected problem is the vapor-density storage term. It vanishes in grain (psi=0) and in full ice (phi=1), which leaves rho_v undetermined there and makes the Jacobian singular. Compare the regularization options in S013.Q2 and choose one. In small graded steps, show that (1) rho_v is determined at every point, including inside grain and inside ice; (2) total water (ice plus vapor) is still conserved exactly by the continuous equations, with any added term written in conservation form or shown to integrate to zero; (3) no vapor flux passes through the grain surface; (4) the equation still has the S013 reduction at psi=1, or the differences are stated. Use no number that is not in parameters.json. If the regularization needs a small parameter, derive it as a formula in the solver's eps and physical constants, and give it a name to carry into model.json. If it cannot be done without an invented value, say so and record the gap as a question to the user. Record every other doubt as a question.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen model (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...). Declare every symbol and function you use in symbols, with units and a typical SI value at -20 C; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example phi(x, y, z, t).

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\psi$ | given fixed grain field psi(x,y,z), 1 in pore space, 0 in grain | 1 | 1 | introduced |
| $\phi$ | ice fraction of the pore space, phi(x,y,z,t) (1 ice, 0 gas) | 1 | 0.5 | introduced |
| $\rho_v$ | vapor density field rho_v(x,y,z,t); physical in the gas, a ghost (stored, not transported) in ice and grain | $\mathrm{kg\,m^{-3}}$ | 0.000849 | introduced |
| $T$ | temperature T(x,y,z,t), degrees C as in the solver | $\mathrm{degC}$ | -20 | introduced |
| $\rho_i$ | density of ice (parameters.json rho_i) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $D_v(T)$ | vapor diffusivity in air, D_v0((T+T_abs0)/T_abs0)^n_D (S013 step S12; parameters.json D_v0, D_exp, T_abs0) | $\mathrm{m^{2}\,s^{-1}}$ | 1.9e-05 | introduced |
| $D_{v0}$ | vapor diffusivity in air at 273.15 K (parameters.json D_v0) | $\mathrm{m^{2}\,s^{-1}}$ | 2.18e-05 | introduced |
| $n_D$ | temperature exponent of D_v (parameters.json D_exp) | 1 | 1.81 | introduced |
| $T_{abs0}$ | 0 degrees C in kelvin (parameters.json T_abs0) | $\mathrm{K}$ | 273 | introduced |
| $W$ | contract water (ice plus vapor in gas) per unit total volume, psi(rho_i phi + (1-phi) rho_v) (S013 S2) | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $G$ | ghost vapor density stored in ice and grain, (1 - psi(1-phi)) rho_v | $\mathrm{kg\,m^{-3}}$ | 0.000425 | introduced |
| $W_r$ | regularized stored water density, W + G = psi rho_i phi + rho_v | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $F_1$ | solver flux of the water equation, psi(1-phi) D_v grad rho_v (minus the physical vapor mass flux, as in S013) | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 5e-05 | introduced |
| $R_{013}$ | S013 water residual, psi(rho_i - rho_v) d_t phi + psi(1-phi) d_t rho_v - div F_1 | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 0 | introduced |
| $R_r$ | regularized water residual (this step's result) | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 0 | introduced |
| $c_v$ | coefficient of d_t rho_v in a water residual (storage weight of the vapor unknown) | 1 | 1 | introduced |
| $A$ | a generic term added to the water residual to regularize it | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 0 | introduced |
| $J_{vv}$ | rho_v-rho_v block of the discrete Jacobian, shift times mass matrix plus diffusion matrix | $\mathrm{kg\,m^{-3}\,s^{-1}\,per\,(kg\,m^-3)}$ | 1 | introduced |
| $a_s$ | time-integrator shift (d(d_t u)/du of the implicit scheme), of order 1/Delta t | $\mathrm{s^{-1}}$ | 1 | introduced |
| $M_{c}$ | mass matrix weighted with the storage coefficient c_v | 1 | 1 | introduced |
| $K_{D}$ | stiffness matrix of the flux psi(1-phi) D_v grad rho_v | $\mathrm{s^{-1}}$ | 1 | introduced |
| $\rho_{vs}(T_0)$ | saturation vapor density over flat ice at T_0 (parameters.json rho_vs) | $\mathrm{kg\,m^{-3}}$ | 0.000849 | introduced |
| $\phi_{KP}$ | Kaempfer & Plapp phase field, 2 phi - 1 | 1 | 0 | introduced |
| $u$ | Kaempfer & Plapp dimensionless water field, (rho_v - rho_vs(T_0))/rho_i (S013 A5) | 1 | 1e-07 | introduced |
| $D(\phi_{KP})$ | Kaempfer & Plapp diffusivity D_v(1-phi_KP)/2 | $\mathrm{m^{2}\,s^{-1}}$ | 1e-05 | introduced |
| $\Omega$ | computational domain (periodic or no-flux outer boundary) | $\mathrm{m^{3}}$ | 1e-12 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm, around $-20\,^\circ$C; vapor moves by Fickian diffusion with $D_v(T)$ from parameters.json (work order).
- **A2.** A2: The S013 result (flux $F_1=\psi(1-\phi)D_v(T)\nabla\rho_v$, $\partial_t\psi=0$, the volume fractions $\psi\phi$, $\psi(1-\phi)$, $1-\psi$) is taken as given.
- **A3.** A3: The solver integrates in time implicitly with a shift $a_s>0$ (generic solver loop), so a positive storage weight makes the $\rho_v$ block of the Jacobian nonsingular.
- **A4.** A4: The initial $\rho_v$ in ice and grain is set by the initial-state script (for example to $\rho_{vs}(T)$); it is a ghost value with no physical meaning there.

## Derivation

### S1. Diagnosis: the vapor storage weight vanishes

Differentiate the S013 residual with respect to $\partial_t\rho_v$. The weight is the gas fraction $\psi(1-\phi)$, which is 0 in grain and in ice, and the flux carries the same factor, so nothing in $R_{013}$ fixes $\rho_v$ there. With the logistic profile, $1-\phi$ is $4.5\times10^{-5}$ at $10\epsilon$ inside the ice and $4.2\times10^{-18}$ at $40\epsilon$, which is below double-precision machine epsilon. So the singularity is real in floating point, even though the logistic profile never reaches 0 exactly.

$$
c_v=\frac{\partial R_{013}}{\partial(\partial_t\rho_v)}=\psi(1-\phi),\qquad c_v\big|_{\psi=0}=c_v\big|_{\phi=1}=0
$$

*Uses:* given. *Operation:* partial derivative of R_013 with respect to d_t rho_v. *Checked by:* `check_s1` in `scratch/check.py`: S1: coefficient of d_t rho_v in S013: (1 - phi)*psi | psi=0 -> 0 | phi=1 -> 0; 1-phi at 10, 20, 40 eps inside ice = 4.540e-05, 2.061e-09, 4.248e-18; machine epsilon = 2.22e-16

### S2. Comparison of the options; what is possible

Any added term $A$ whose domain integral is zero for every field is a divergence, $A=\nabla\cdot\mathbf{g}$ (null-Lagrangian argument). With zero flux into a grain, $\nabla\cdot\mathbf{g}=0$ inside it is a Neumann problem, which leaves $\rho_v$ undetermined up to a constant per grain. So a single local term cannot give all three at once: exact conservation of contract water, zero grain flux, and a determined $\rho_v$. The options of S013.Q2 compare as follows. (a) A gas-fraction floor $\delta$ in the flux leaks $O(\delta)$ through the grain and needs an invented $\delta$. (b) A storage $\delta\,\partial_t\rho_v$ needs an invented $\delta$. (c) Relaxation to $\rho_{vs}(T)$ is a non-conservative source with an invented rate. The option chosen, (d), is option (b) with unit weight: a ghost vapor stored at density $\rho_v$ in ice and grain. It is written as a time derivative of a density, needs no new number, and is the Kaempfer & Plapp storage.

$$
\int_\Omega A\,dV=0\ \forall(\phi,\rho_v)\Rightarrow A=\nabla\cdot\mathbf{g};\qquad \text{chosen: } A=\partial_t G,\ G=(1-\psi(1-\phi))\rho_v
$$

*Uses:* S1, given. *Operation:* case comparison of the regularization options against requirements (1)-(4). *Checked by:* none (This is a structural argument about the class of admissible terms (null Lagrangians plus the Neumann null space), not an identity a tool can check. The chosen term is checked in S3 to S10.)

### S3. Regularized stored water density

Add the ghost density $G$, the vapor at density $\rho_v$ in the ice fraction $\psi\phi$ and the grain fraction $1-\psi$, to the contract water $W$ (S013 S2). The sum simplifies to $\psi\rho_i\phi+\rho_v$, so the storage weight of $\rho_v$ becomes 1 everywhere.

$$
W_r=W+G=\psi\big(\rho_i\phi+(1-\phi)\rho_v\big)+(1-\psi(1-\phi))\rho_v=\psi\rho_i\phi+\rho_v
$$

*Uses:* S2, given. *Operation:* add G to W and simplify. *Checked by:* `check_s3` in `scratch/check.py`: S3: W + (f_ice + f_grain) rho_v - (psi rho_i phi + rho_v) = 0; units of terms: kilogram / meter ** 3 (both)

### S4. Regularized water residual

Replace $W$ by $W_r$ in the conservation law of S013 S7 and keep the flux $F_1$ unchanged. Expanding with $\partial_t\psi=0$ shows that $R_r=R_{013}+\partial_tG$: the only added term is a time derivative of a density, so it is in conservation form. The coefficient of $\partial_t\rho_v$ is now 1.

$$
R_r=\partial_t W_r-\nabla\cdot F_1=\psi\rho_i\partial_t\phi+\partial_t\rho_v-\nabla\cdot\big[\psi(1-\phi)D_v(T)\nabla\rho_v\big]=R_{013}+\partial_tG
$$

*Uses:* S3, given. *Operation:* substitute W_r into the S013 conservation law, product rule (d_t psi = 0). *Checked by:* `check_s4` in `scratch/check.py`: S4: R_r - (R_013 + d_t G) = 0 ; R_r - expanded form = 0; coefficient of d_t rho_v in R_r: 1

### S5. Units of every term

Check that the three terms of $R_r$ have the units of the water equation, kg m$^{-3}$ s$^{-1}$, as the brief requires (section 6).

$$
[\psi\rho_i\partial_t\phi]=[\partial_t\rho_v]=[\nabla\cdot(\psi(1-\phi)D_v\nabla\rho_v)]=\mathrm{kg\,m^{-3}\,s^{-1}}
$$

*Uses:* S4. *Operation:* dimensional analysis with pint. *Checked by:* `check_s5` in `scratch/check.py`: S5: psi rho_i d_t phi -> kg/m^3/s; d_t rho_v -> kg/m^3/s; div(psi(1-phi) D grad rho_v) -> kg/m^3/s

### S6. Requirement 1: rho_v is determined everywhere

In ice and grain, $R_r=0$ is the ODE $\partial_t\rho_v=-\psi\rho_i\partial_t\phi+\nabla\cdot F_1$, so $\rho_v$ follows from its initial value; deep in ice or grain, where both right-hand terms vanish, it stays frozen. The $\rho_v$-$\rho_v$ block of the implicit Jacobian is $a_s$ times the unit mass matrix plus a positive semidefinite diffusion matrix, so it is positive definite for any shift $a_s>0$. A 1D sample (grain, pore and ice, $15\epsilon$ deep each side) gives a smallest eigenvalue of $1.0$ instead of $1.0\times10^{-6}$, and a condition number of $1.8\times10^{2}$ instead of $1.8\times10^{8}$. The $\phi$ rows are not part of this step (see questions).

$$
J_{vv}=a_s M_{c}+K_{D},\quad c_v=1\Rightarrow M_{c}\succ0,\ K_{D}\succeq0\Rightarrow J_{vv}\succ0
$$

*Uses:* S4. *Operation:* Jacobian of R_r with respect to rho_v; eigenvalue bound. *Checked by:* `check_s6` in `scratch/check.py`: S6: reg=False: min storage = 3.059e-07, min eig(J) = 1.013e-06, cond = 1.756e+08; reg=True: min storage = 1.000e+00, min eig(J) = 1.000e+00, cond = 1.779e+02; K PSD: min eig(K) = -1.47e-15 (round-off)

### S7. Requirement 2: exact conservation of the regularized water

Integrate $R_r=0$ over the domain and apply the divergence theorem. With periodic or no-flux outer boundaries, $\int W_r$ is constant exactly, for any $\phi$ equation. The check integrates $\partial_xF_1$ over a periodic 1D cell with arbitrary smooth $\psi$, $\phi$, $\rho_v$ and $D_v$.

$$
\frac{d}{dt}\int_\Omega(\psi\rho_i\phi+\rho_v)\,dV=\oint_{\partial\Omega}\psi(1-\phi)D_v\nabla\rho_v\cdot\hat{\mathbf n}\,dS=0
$$

*Uses:* S4. *Operation:* integrate over Omega, divergence theorem. *Checked by:* `check_s7` in `scratch/check.py`: S7: integral over periodic cell of d_x F_1 = 0; numeric mean of d_x F_1 at t=0.3: 1.1e-16

### S8. Requirement 2, contract water: the stated difference

Subtract $G$ from $W_r$ (S3) and use S7. The contract water (ice plus vapor in the gas) changes only by minus the change of the ghost vapor. So it is not exactly conserved: by S2, no regularization can make it exact while keeping $\rho_v$ determined and the grain sealed. The drift is bounded by the ghost content. When ice forms, $\psi\rho_v\Delta\phi$ of ghost vapor appears per $\psi\rho_i\Delta\phi$ of ice, a relative size of $\rho_{vs}/\rho_i=9.23\times10^{-7}$. The grain-side ghost changes only in a layer a few $\epsilon$ thick, by $\Delta\rho_v\ll\rho_{vs}$.

$$
\frac{d}{dt}\int_\Omega W\,dV=-\frac{d}{dt}\int_\Omega(1-\psi(1-\phi))\rho_v\,dV,\qquad \frac{|\Delta\int G|}{|\Delta\int\psi\rho_i\phi|}\lesssim\frac{\rho_{vs}(T_0)}{\rho_i}
$$

*Uses:* S3, S7. *Operation:* subtract d_t int G from S7. *Checked by:* `check_s10` in `scratch/check.py`: S10: rho_vs/rho_i = 9.2349e-07 (identity W = W_r - G is check_s3)

### S9. Requirement 3: no vapor flux into the grain

The regularization changes only the storage. The flux $F_1$ is the one in S013 and still carries the factor $\psi$, so it is identically zero where $\psi=0$. For a region whose boundary lies in the grain, the net vapor flux is zero (S013 S4, S5). In a 1D sample with an arbitrary gradient, $|F_1|$ falls from $1.6\times10^{-3}$ to $1.2\times10^{-13}$ kg m$^{-2}$ s$^{-1}$ across $40\,\mu$m. The ghost vapor in the grain is only stored, never transported through it.

$$
F_1\big|_{\psi=0}=0\ \Rightarrow\ \oint_{\partial V\subset\{\psi=0\}}F_1\cdot\hat{\mathbf n}\,dS=0
$$

*Uses:* S4. *Operation:* evaluate F_1 at psi = 0. *Checked by:* `check_s8` in `scratch/check.py`: S8: |F1| at x = -20, 0, +20 um: 1.611e-03, 8.054e-04, 1.226e-13 kg m^-2 s^-1; F1.subs(psi=0) = [0, 0, 0]

### S10. Requirement 4: reduction at psi = 1

Set $\psi=1$. $R_r$ is then exactly $\rho_i$ times the Kaempfer & Plapp Eq. 35 residual (p. 7, equation, not quote-checked), with $\phi_{KP}=2\phi-1$ and $u=(\rho_v-\rho_{vs}(T_0))/\rho_i$ (S013 A5). That is the current model's water equation, except that $D_v(T)$ replaces a constant $D_v$. It differs from the S013 reduction (Moure & Fu Eq. 14 with $\xi_v=1$) by $\partial_t(\phi\rho_v)$: the Stefan factor is $\rho_i$ instead of $\rho_i-\rho_v$, and vapor is stored in the ice.

$$
R_r\big|_{\psi=1}=\rho_i\Big[\partial_tu-\nabla\cdot(D(\phi_{KP})\nabla u)+\tfrac12\partial_t\phi_{KP}\Big],\qquad R_r\big|_{\psi=1}-R_{013}\big|_{\psi=1}=\partial_t(\phi\rho_v)
$$

*Uses:* S4, given. *Operation:* substitute psi = 1 and the K&P variables; subtract. *Checked by:* `check_s9` in `scratch/check.py`: S9: R_r(psi=1) - rho_i*KP35 = 0; R_r(psi=1) - R_013(psi=1) = phi*d_t rho_v + rho_v*d_t phi = d_t(phi rho_v)? True

## Result

$$
R_r = \psi\rho_i\,\partial_t\phi + \partial_t\rho_v - \nabla\cdot\big[\psi(1-\phi)D_v(T)\nabla\rho_v\big] = \partial_t\big[\psi\rho_i\phi+\rho_v\big]-\nabla\cdot F_1 = 0,\quad F_1=\psi(1-\phi)D_v(T)\nabla\rho_v
$$

Graded SymPy form:

```
psi(x, y, z)*rho_i*Derivative(phi(x, y, z, t), t) + Derivative(rho_v(x, y, z, t), t) - Derivative(psi(x, y, z)*(1 - phi(x, y, z, t))*D_v(T(x, y, z, t))*Derivative(rho_v(x, y, z, t), x), x) - Derivative(psi(x, y, z)*(1 - phi(x, y, z, t))*D_v(T(x, y, z, t))*Derivative(rho_v(x, y, z, t), y), y) - Derivative(psi(x, y, z)*(1 - phi(x, y, z, t))*D_v(T(x, y, z, t))*Derivative(rho_v(x, y, z, t), z), z)
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Drift of the contract water (ice plus vapor in the gas) caused by the ghost vapor $G$ | Kept in the equation. The drift is $-\frac{d}{dt}\int G$, of relative size up to $\rho_{vs}/\rho_i=9.2\times10^{-7}$ of the mass that changes phase, plus a grain-side layer of thickness of order $\epsilon$ in which $\rho_v$ changes by $\Delta\rho_v\ll\rho_{vs}$. |
| Stefan-factor term $\rho_v\partial_t\phi$ (present in S013, absent here) | Relative size $\rho_{vs}/\rho_i\approx9.2\times10^{-7}$ of $\rho_i\partial_t\phi$. It is not dropped: it is absorbed exactly into the ghost storage $\partial_t(\phi\rho_v)$ (S10). |
| Extra vapor storage in the grain-side and ice-side diffuse layers, which slows vapor transients | Vapor storage is itself quasi-static here: the Péclet number $v\epsilon/D_v$ is tiny, and the storage term is of order $\rho_{vs}/\rho_i$ relative to the phase-change term. The ghost layer is about $\epsilon\ln(D_vt/\epsilon^2)$ thick, against pores of 10 to 100 $\mu$m. |

## Questions

- {'text': 'The regularization chosen (ghost vapor in ice and grain, $W_r=\\psi\\rho_i\\phi+\\rho_v$) conserves $W_r$ exactly, but the contract water $\\psi(\\rho_i\\phi+(1-\\phi)\\rho_v)$ drifts by $-\\Delta\\int(1-\\psi(1-\\phi))\\rho_v$, about $10^{-6}$ relative (S8). By S2, no local regularization can make contract water exact while keeping $\\rho_v$ determined and the grain sealed. Is this stated difference acceptable for criterion 2? The alternative is to keep S013 unregularized and accept a singular Jacobian.', 'to': 'foreman'}
- {'text': 'The regularization needs no small parameter, so nothing depending on $\\epsilon$ goes into model.json from this step. Please confirm that no $\\delta$ or floor should be named.', 'to': 'foreman'}
- {'text': 'The $\\phi$ equation is still degenerate in the grain, where its terms carry $\\psi$ (S012.Q1). The water row is now regular, but the full Jacobian stays singular in the grain until the $\\phi$ equation is regularized too. Which derivation step settles that?', 'to': 'foreman'}
- {'text': 'For energy to be consistent, the latent-heat source should use the same exchange rate $\\psi\\rho_i\\partial_t\\phi$ as this water equation. The ghost vapor carries no latent heat. Should the energy derivation adopt $L\\psi\\rho_i\\partial_t\\phi$, the K&P form, rather than $L\\psi(\\rho_i-\\rho_v)\\partial_t\\phi$?', 'to': 'foreman'}
- {'text': 'The contract reports $\\rho_v$ at every point, but in ice and grain it is a ghost value. Should tests and movies mask $\\rho_v$ where the gas fraction is near 0, and what initial value should the initial-state script use there ($\\rho_{vs}(T)$ is proposed)?', 'to': 'foreman'}
- {'text': 'These questions from S013 are still open: the sign of $F_1$ against the physical flux, $\\psi$ written without $t$, and the Moure & Fu factor $\\xi_v$, which is not included here.', 'to': 'foreman'}

