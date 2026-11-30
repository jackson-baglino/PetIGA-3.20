# 20261124-110337_S043_derive

Run `20261124-152253_20261124-110337_S043_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Repeat S042 with one change: check.py must be self-contained. It may import only the standard library, sympy and numpy, and nothing from the solver or a module named 'sim'. Every check function must rerun inside your working folder. Scope, as in S042: re-derive the water equation of chosen candidate C with the fixed grain field psi, per unit volume. Evidence: locked test D1_series fails. Its description says that across a 40 um impermeable grain layer the steady vapor flux must be below 1% of the free-gas flux, and that rho_v flattens in both pores, starting from the free-gas linear profile. So the test steps in time from an initial state (this answers S042.Q2). W1 (water conservation) also fails. The parallel-layer vapor tests pass. S042 found that the flux F1 does not leak. The suspect is the vapor storage weight in F0 (S014's weight 1), which differs from the flux weighting. Show in graded steps: (1) the storage weight in F0 and the exchange term, consistent with the flux weighting, so that contract water (ice plus vapor) is conserved; (2) that F1 vanishes in grain and the grain surface is no-flux; (3) the reduction at psi = 1 against S013/S014, stating any difference; (4) the regularization that keeps the equation well posed at psi = 0, as a named quantity. Justify it from parameters.json values whose defining equations are in the same form (section 4), or from eps. Do not type a number. Say whether its value is derived or chosen.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen model (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...). Declare every symbol and function you use in symbols, with units and a typical SI value at -20 C; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example phi(x, y, z, t).

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\psi$ | given fixed grain field psi(x,y,z), 1 in pore space, 0 in grain; written without t so that d_t psi = 0 | 1 | 1 | introduced |
| $\phi$ | ice fraction of the pore space phi(x,y,z,t), 1 ice, 0 gas; ice volume fraction psi*phi | 1 | 0.5 | introduced |
| $\rho_v$ | vapor density field rho_v(x,y,z,t); physical in the gas, a stored ghost value in ice and grain | $\mathrm{kg\,m^{-3}}$ | 0.000849 | introduced |
| $T$ | temperature T(x,y,z,t), degrees C as in the solver | $\mathrm{degC}$ | -20 | introduced |
| $\rho_i$ | density of ice (parameters.json rho_i) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $\rho_{vs}(T_0)$ | saturation vapor density over flat ice at T_0 (parameters.json rho_vs) | $\mathrm{kg\,m^{-3}}$ | 0.000849 | introduced |
| $\delta_v$ | vapor storage floor (regularization), rho_vs0/rho_i; constant; value chosen, scale from parameters.json; does not depend on eps | 1 | 9.24e-07 | introduced |
| $D_v(T)$ | vapor diffusivity in air, D_v0((T+T_abs0)/T_abs0)^n_D (S013 S12) | $\mathrm{m^{2}\,s^{-1}}$ | 1.9e-05 | introduced |
| $D_{v0}$ | vapor diffusivity in air at 273.15 K (parameters.json D_v0) | $\mathrm{m^{2}\,s^{-1}}$ | 2.18e-05 | introduced |
| $n_D$ | temperature exponent of D_v (parameters.json D_exp) | 1 | 1.81 | introduced |
| $T_{abs0}$ | 0 degrees C in kelvin (parameters.json T_abs0) | $\mathrm{K}$ | 273 | introduced |
| $W$ | contract water per unit total volume, psi(rho_i phi + (1-phi) rho_v) | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $G$ | ghost vapor of S014, (1 - psi(1-phi)) rho_v | $\mathrm{kg\,m^{-3}}$ | 0.000425 | introduced |
| $W_\delta$ | stored water of the regularized equation, W + delta_v rho_v | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $F_1$ | solver flux of the water equation, psi(1-phi) D_v grad rho_v (sign convention of S013) | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 5e-05 | introduced |
| $\mathbf{j}$ | Fick vapor flux per unit gas cross-section, -D_v grad rho_v | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 0.0001 | introduced |
| $\dot m$ | ice production (exchange) rate per unit total volume, psi rho_i d_t phi | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 0.001 | introduced |
| $R_{vap}$ | vapor balance residual | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 0 | introduced |
| $R_{ice}$ | ice balance residual | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 0 | introduced |
| $R_{013}$ | unregularized water residual of S013 | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 0 | introduced |
| $R_{014}$ | water residual of S014 (vapor storage weight 1) | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 0 | introduced |
| $R$ | water residual of this step (result) | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 0 | introduced |
| $c_v$ | coefficient of d_t rho_v in a water residual (vapor storage weight) | 1 | 1 | introduced |
| $J_{vv}$ | rho_v-rho_v block of the implicit Jacobian, a_s M_c + K_D | $\mathrm{kg\,m^{-3}\,s^{-1}\,per\,(kg\,m^-3)}$ | 1e+03 | introduced |
| $a_s$ | time-integrator shift, of order 1/Delta t | $\mathrm{s^{-1}}$ | 1e+03 | introduced |
| $M_c$ | mass matrix weighted with c_v | 1 | 1 | introduced |
| $K_D$ | stiffness matrix of the flux psi(1-phi) D_v grad rho_v | $\mathrm{s^{-1}}$ | 1e+09 | introduced |
| $\phi_{KP}$ | Kaempfer & Plapp phase field 2 phi - 1 | 1 | 0 | introduced |
| $u$ | Kaempfer & Plapp water field (rho_v - rho_vs0)/rho_i (S013 A5) | 1 | 1e-07 | introduced |
| $D(\phi_{KP})$ | Kaempfer & Plapp diffusivity D_v(1-phi_KP)/2 | $\mathrm{m^{2}\,s^{-1}}$ | 1e-05 | introduced |
| $\Omega$ | computational domain (periodic or no-flux outer boundary) | $\mathrm{m^{3}}$ | 1e-12 | introduced |
| $\hat{\mathbf n}_g$ | unit normal of the grain surface, pore to grain, -grad psi/\|grad psi\| | 1 | 1 | introduced |
| $\beta$ | Hertz-Knudsen coefficient in density form (parameters.json beta), only used to cross-check delta_v | $\mathrm{s\,m^{-1}}$ | 7.33 | introduced |
| $\beta_\sigma$ | Hertz-Knudsen coefficient in supersaturation form (parameters.json beta_sigma), only used to cross-check delta_v | $\mathrm{s\,m^{-1}}$ | 7.94e+06 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm, around $-20\,^\circ$C; vapor moves by Fickian diffusion with $D_v(T)$ from parameters.json (work order).
- **A2.** A2: Inside diffuse layers, the gas area fraction of a cut equals its volume fraction $\psi(1-\phi)$ (S013 A2), so the flux is $\psi(1-\phi)\mathbf j$.
- **A3.** A3: Grains are impermeable and hold no water; $\partial_t\psi=0$; ice is immobile with constant $\rho_i$ (brief section 4; S013 A3, A4).
- **A4.** A4: The initial $\rho_v$ in ice and grain is set by the initial-state script (for example $\rho_{vs}(T)$); with the floor it stays near that value where the gas fraction is 0.
- **A5.** A5: The solver integrates implicitly with shift $a_s>0$, and $\phi\in[0,1]$, $\psi\in[0,1]$ (S020).

## Derivation

### S1. Vapor and ice balances; storage weight equals flux weight

Vapor lives in the gas fraction $\psi(1-\phi)$. So its stored mass is $\psi(1-\phi)\rho_v$, and by S013 A2 its flux is the same fraction times the Fick flux. Ice $\psi\rho_i\phi$ changes only by the exchange $\dot m$. The weight of $\partial_t\rho_v$ and the weight in $F_1$ are therefore the same quantity, the gas fraction.

$$
R_{vap}=\partial_t[\psi(1-\phi)\rho_v]-\nabla\cdot[\psi(1-\phi)D_v(T)\nabla\rho_v]+\dot m,\quad R_{ice}=\partial_t[\psi\rho_i\phi]-\dot m,\quad \dot m=\psi\rho_i\partial_t\phi
$$

*Uses:* given, A2, A3. *Operation:* write separate vapor and ice balances with the exchange term (S013 S6). *Checked by:* `check_s1` in `scratch/check.py`: S1: R_vap + R_ice - R_013 = 0 ; d_t W - div F1 - R_013 = 0; vapor storage weight = (1 - phi)*psi ; flux weight F1/(D_v grad rho_v) = (1 - phi)*psi ; equal: True; coefficient of d_t phi in R_013 = (rho_i - rho_v)*psi ; exchange mdot = rho_i*psi*d_t phi

### S2. Contract water is exactly conserved

Add the two balances of S1: $\dot m$ cancels, and what remains is $\partial_t W-\nabla\cdot F_1$ with $W$ the contract water. Expanding with $\partial_t\psi=0$ gives the exchange coefficient $\psi(\rho_i-\rho_v)$. Integrating over $\Omega$ with periodic or no-flux outer boundaries shows that $\int W$ is constant exactly.

$$
R_{013}=\psi(\rho_i-\rho_v)\partial_t\phi+\psi(1-\phi)\partial_t\rho_v-\nabla\cdot F_1,\qquad \frac{d}{dt}\int_\Omega W\,dV=\oint_{\partial\Omega}F_1\cdot\hat{\mathbf n}\,dS=0
$$

*Uses:* S1, A3. *Operation:* add R_vap and R_ice; product rule; integrate over Omega, divergence theorem. *Checked by:* `check_s2` in `scratch/check.py`: S2: integral over periodic cell of d_x F1 = 0 => d/dt int W dV = 0 when R_013 = 0 (identity part in check_s1)

### S3. Diagnosis of S014: weight 1 stores a ghost

Subtract $R_{013}$ from $R_{014}$. The S014 storage weight 1 differs from the flux weight $\psi(1-\phi)$ by the ghost $G$. So S014 conserves $W+G$, not $W$, and the contract water drifts by $-\frac{d}{dt}\int G$. This is the suspect named in the work order.

$$
R_{014}-R_{013}=\partial_t G,\quad G=(1-\psi(1-\phi))\rho_v\ \Rightarrow\ \frac{d}{dt}\int_\Omega W\,dV=-\frac{d}{dt}\int_\Omega G\,dV
$$

*Uses:* S2, given. *Operation:* subtract R_013 from R_014. *Checked by:* `check_s3` in `scratch/check.py`: S3: R_014 - R_013 - d_t G = 0 ; S014 storage weight = 1 , flux weight = psi*(1 - phi); 1D closed cell without ice: rel. change of contract water: S014 -8.8e-13, new 2.7e-14

### S4. Size of the S014 drift (finding)

A 1D closed cell is set up: pore, a $40\,\mu$m grain, pore. A prescribed ice front grows by about 10% of the vapor content, integrated conservatively. With weight 1, the contract water changes by 0.33 of the ice change, because $\rho_v$ near the front, inside the ice-side diffuse layer, changes and that ghost is counted. S014 S8 estimated $\rho_{vs}/\rho_i$, which is wrong by orders of magnitude. With the weight of S1 plus the floor of S7, the drift is $2\times10^{-6}$ of the ice change.

$$
\frac{\Delta\int W}{\Delta\int\psi\rho_i\phi}\Big|_{S014}=3.3\times10^{-1},\qquad \frac{\Delta\int W}{\Delta\int\psi\rho_i\phi}\Big|_{R}=2.1\times10^{-6}
$$

*Uses:* S3. *Operation:* numerical evaluation of S3 on a 1D sample. *Checked by:* `check_s8` in `scratch/check.py`: S8: S014: contract water change / ice change = 3.287e-01 ; / vapor content = 5.949e-02; new: contract water change / ice change = 2.121e-06 ; / vapor content = 3.839e-07; bound delta_v = 9.235e-07

### S5. F1 vanishes in grain; the grain surface is no-flux

$F_1$ carries the factor $\psi$, so it is identically zero where $\psi=0$. In sharp form, $\psi\nabla\cdot\mathbf j=\nabla\cdot(\psi\mathbf j)-\mathbf j\cdot\nabla\psi$, and $\nabla\psi=-|\nabla\psi|\hat{\mathbf n}_g$ sits only on the grain surface. So writing $\psi$ inside the divergence imposes $\hat{\mathbf n}_g\cdot\mathbf j=0$. For a $40\,\mu$m logistic grain layer, the steady series flux is $6.8\times10^{-9}$ of the free-gas flux, far below the 1% of D1. Nothing in S7 changes $F_1$.

$$
F_1\big|_{\psi=0}=0,\qquad \psi\nabla\cdot\mathbf j=\nabla\cdot(\psi\mathbf j)+|\nabla\psi|\,\hat{\mathbf n}_g\cdot\mathbf j,\qquad \frac{F_{grain}}{F_{free}}=\frac{\int dx/D_v}{\int dx/(\psi D_v)}=6.8\times10^{-9}
$$

*Uses:* S1, A3. *Operation:* evaluate F_1 at psi = 0; product rule; series resistance of the 1D layer. *Checked by:* `check_s4` in `scratch/check.py`: S4: F1 at psi = 0: [0, 0, 0]; psi div j - [div(psi j) - j.grad psi] = 0; steady series flux / free-gas flux across 40 um grain = 6.759e-09 ; psi at grain centre = 1.534e-10

### S6. Degeneracy of S2 where the gas fraction is 0

In $R_{013}$ the coefficient of $\partial_t\rho_v$ is $c_v=\psi(1-\phi)$, and the flux carries the same factor. Where $\psi=0$ (grain) or $1-\phi=0$ (ice), with exact zeros as occur when the logistic underflows, the row of $\rho_v$ is identically zero and the Jacobian is singular. In the 1D sample, 116 rows are zero.

$$
c_v=\frac{\partial R_{013}}{\partial(\partial_t\rho_v)}=\psi(1-\phi),\qquad \psi(1-\phi)=0\ \Rightarrow\ R_{013}=\psi\rho_i\partial_t\phi\ \text{(no }\rho_v\text{)}
$$

*Uses:* S2. *Operation:* partial derivative of R_013 with respect to d_t rho_v and to rho_v at psi(1-phi) = 0. *Checked by:* `check_s7` in `scratch/check.py`: S7: exact zeros, delta_v=0: min storage = 0.000e+00, min eig(J) = 0.000e+00, number of zero rows = 116

### S7. Regularization: a constant vapor storage floor

Add $\partial_t(\delta_v\rho_v)$ to $R_{013}$, with $\delta_v$ a dimensionless constant. Because it is the time derivative of a density, the equation stays in conservation form for $W_\delta=W+\delta_v\rho_v$. $F_1$ is unchanged, so S5 still holds. $\delta_v$ must be constant: if it depended on $T$, $\delta\partial_t\rho_v$ would differ from $\partial_t(\delta\rho_v)$ by $\rho_v\delta'(T)\partial_tT$.

$$
R=R_{013}+\partial_t(\delta_v\rho_v)=\psi(\rho_i-\rho_v)\partial_t\phi+\big(\psi(1-\phi)+\delta_v\big)\partial_t\rho_v-\nabla\cdot\big[\psi(1-\phi)D_v(T)\nabla\rho_v\big]=\partial_tW_\delta-\nabla\cdot F_1
$$

*Uses:* S2, S6. *Operation:* add d_t(delta_v rho_v) to R_013; product rule. *Checked by:* `check_s5` in `scratch/check.py`: S5: R - R_013 - d_t(delta_v rho_v) = 0 ; d_t(W + delta_v rho_v) - div F1 - R = 0 ; coefficient of d_t rho_v = delta_v - (phi - 1)*psi; if delta depended on T: d_t(delta rho_v) - delta d_t rho_v = rho_v*d_t T*delta'(T) (not zero -> delta must be constant)

### S8. Value of the floor: chosen, scale from parameters.json

$\delta_v$ must satisfy machine epsilon $\ll\delta_v\ll1$: the lower bound keeps the row nonsingular, and the upper bound keeps the water error (S10) small. Both $\rho_{vs}(T_0)$ and $\rho_i$ are defined as mass per unit volume (the same form, brief section 4). Their ratio is the relative error the current model already accepts when it replaces $\rho_i-\rho_v$ by $\rho_i$. parameters.json uses the same ratio to convert $\beta_\sigma$ to $\beta$. The value is chosen, not derived: any constant in this range gives a well-posed equation. It does not depend on $\epsilon$.

$$
\delta_v=\frac{\rho_{vs}(T_0)}{\rho_i}=\frac{\beta}{\beta_\sigma}=9.23\times10^{-7},\qquad \frac{\delta_v}{2.2\times10^{-16}}=4.2\times10^{9}
$$

*Uses:* S7, given. *Operation:* take the ratio of two same-form parameters.json values. *Checked by:* `check_s6` in `scratch/check.py`: S6: delta_v = rho_vs0/rho_i = 9.234878e-07 ; beta/beta_sigma (parameters.json conversion) = 9.234878e-07 ; machine eps = 2.220e-16 ; delta_v/machine eps = 4.16e+09

### S9. Well-posedness at psi = 0

Now $c_v=\psi(1-\phi)+\delta_v\ge\delta_v>0$ for $(\psi,\phi)\in[0,1]^2$ (S020). The $\rho_v$ block of the implicit Jacobian is $a_s$ times a positive definite mass matrix plus a positive semidefinite stiffness matrix, so its smallest eigenvalue is at least $a_s\delta_v$. Where $\psi=0$ exactly, the equation is the ODE $\delta_v\partial_t\rho_v=0$: $\rho_v$ keeps its initial value (A4). In the 1D sample the zero rows disappear, and the smallest eigenvalue is $a_s\delta_v$.

$$
J_{vv}=a_sM_c+K_D,\quad c_v\ge\delta_v\Rightarrow\lambda_{min}(J_{vv})\ge a_s\delta_v\lambda_{min}(M)>0
$$

*Uses:* S7, S8, A4, A5. *Operation:* Jacobian of R with respect to rho_v; eigenvalue bound. *Checked by:* `check_s7` in `scratch/check.py`: S7: exact zeros, delta_v=rho_vs0/rho_i: min storage = 9.235e-07, min eig(J) = 9.235e-04 (a_s = 1e3), zero rows = 0; logistic psi without exact zeros: Jacobi-scaled cond 1.647e+06 for delta_v=0 and for delta_v (no loss from the floor); min eig(K) = -8.84e-09 vs max 1.65e+09 (PSD up to round-off)

### S10. Conservation: exact for W_delta, contract water to O(delta_v)

Integrate S7 over $\Omega$. $\int W_\delta$ is exactly constant, so the contract water changes only by $-\delta_v$ times the change of $\int\rho_v$. Relative to the vapor content, the drift is at most of order $\delta_v$. In the 1D front test of S4 it is $3.8\times10^{-7}$ of the vapor content and $2.1\times10^{-6}$ of the ice change, against 0.33 for S014.

$$
\frac{d}{dt}\int_\Omega W_\delta\,dV=0,\qquad \frac{d}{dt}\int_\Omega W\,dV=-\delta_v\frac{d}{dt}\int_\Omega\rho_v\,dV
$$

*Uses:* S7, S4. *Operation:* integrate over Omega, divergence theorem; subtract d_t int delta_v rho_v. *Checked by:* `check_s8` in `scratch/check.py`: S8: new: contract water change / ice change = 2.121e-06 ; / vapor content = 3.839e-07 ; bound delta_v = 9.235e-07

### S11. Reduction at psi = 1 against S013 and S014

Set $\psi=1$. $R$ differs from S013 only by the floor $\delta_v\partial_t\rho_v$. It differs from S014, which equals $\rho_i$ times Kaempfer & Plapp Eq. 35 (current model), by $-\partial_t(\phi\rho_v)+\delta_v\partial_t\rho_v$. The first part is the vapor that K&P store inside the ice. Its $\partial_t\phi$ part is $\rho_v/\rho_i\approx9.2\times10^{-7}$ of the phase-change term. $D_v(T)$ replaces the constant $D_v$, as in S013.

$$
R\big|_{\psi=1}-R_{013}\big|_{\psi=1}=\delta_v\partial_t\rho_v,\qquad R\big|_{\psi=1}-\rho_i\Big[\partial_tu-\nabla\cdot(D(\phi_{KP})\nabla u)+\tfrac12\partial_t\phi_{KP}\Big]=-\partial_t(\phi\rho_v)+\delta_v\partial_t\rho_v
$$

*Uses:* S7, given. *Operation:* substitute psi = 1 and the K&P variables; subtract. *Checked by:* `check_s9` in `scratch/check.py`: S9: (R - R_013)|psi=1 = delta_v*Derivative(rho_v, t) ; (R - R_014)|psi=1 - [-d_t(phi rho_v) + delta_v d_t rho_v] = 0 ; (R - rho_i KP35)|psi=1 - [same] = 0

### S12. Units of every term

Check that each term of $R$ is in kg m$^{-3}$ s$^{-1}$ and that $F_1$ is in kg m$^{-2}$ s$^{-1}$, as brief section 6 requires. $\delta_v$ is dimensionless.

$$
[\psi(\rho_i-\rho_v)\partial_t\phi]=[(\psi(1-\phi)+\delta_v)\partial_t\rho_v]=[\nabla\cdot F_1]=\mathrm{kg\,m^{-3}\,s^{-1}},\quad [F_1]=\mathrm{kg\,m^{-2}\,s^{-1}},\quad[\delta_v]=1
$$

*Uses:* S7, S8. *Operation:* dimensional analysis with sympy.physics.units. *Checked by:* `check_s10` in `scratch/check.py`: S10: all three terms -> kilogram/(meter**3*second) True; F1 -> kilogram/(meter**2*second) True; delta_v -> 1 (dimensionless)

### S13. Illustration: series grain layer from the free-gas linear profile

Step a 1D sample in time with implicit Euler: pore $40\,\mu$m, grain $40\,\mu$m, pore $40\,\mu$m, fixed $\rho_v$ at the ends, starting from the free-gas linear profile, as D1 describes. With the weight of S7, by $t=4\times10^{-4}$ s the grain flux is $3\times10^{-7}$ of the free-gas flux and the pore gradients are $1.5\times10^{-5}$ of the initial gradient. With the S014 weight 1, the ghost vapor stored in the grain-side diffuse layer keeps feeding the pores: at $2\times10^{-3}$ s the flux is still $1.1\times10^{-3}$ and the pore gradient $1.2\times10^{-3}$. This is a likely cause of the D1 failure, but it is not a proof, because the test itself is not visible to me.

$$
\frac{\max|F_1|_{grain}}{F_{free}}\Big|_{t=4\times10^{-4}\,\mathrm s}=3.1\times10^{-7}\ (R),\quad 6.4\times10^{-3}\ (R_{014})
$$

*Uses:* S5, S7, S3. *Operation:* numerical time integration of the 1D residual (finite volume, implicit Euler). *Checked by:* `check_s11` in `scratch/check.py`: S11: S014 weight 1: t=1e-04 s: F1/F_free=4.92e-02, pore grad/initial 1.57e-01 | t=4e-04: 6.42e-03, 7.62e-03 | t=2e-03: 1.14e-03, 1.16e-03; new weight psi+delta_v: t=1e-04: 1.54e-03, 7.42e-02 | t=4e-04: 3.12e-07, 1.47e-05 | t=2e-03: 6.77e-09, 6.78e-09

## Result

$$
R = \psi(\rho_i-\rho_v)\,\partial_t\phi + \big(\psi(1-\phi)+\delta_v\big)\,\partial_t\rho_v - \nabla\cdot\big[\psi(1-\phi)D_v(T)\nabla\rho_v\big] = \partial_t\big[\psi(\rho_i\phi+(1-\phi)\rho_v)+\delta_v\rho_v\big]-\nabla\cdot F_1 = 0,\quad F_1=\psi(1-\phi)D_v(T)\nabla\rho_v,\quad \delta_v=\frac{\rho_{vs}(T_0)}{\rho_i}
$$

Graded SymPy form:

```
psi(x, y, z)*(rho_i - rho_v(x, y, z, t))*Derivative(phi(x, y, z, t), t) + (psi(x, y, z)*(1 - phi(x, y, z, t)) + delta_v)*Derivative(rho_v(x, y, z, t), t) - Derivative(psi(x, y, z)*(1 - phi(x, y, z, t))*D_v(T(x, y, z, t))*Derivative(rho_v(x, y, z, t), x), x) - Derivative(psi(x, y, z)*(1 - phi(x, y, z, t))*D_v(T(x, y, z, t))*Derivative(rho_v(x, y, z, t), y), y) - Derivative(psi(x, y, z)*(1 - phi(x, y, z, t))*D_v(T(x, y, z, t))*Derivative(rho_v(x, y, z, t), z), z)
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Contract-water drift caused by the floor, $-\delta_v\frac{d}{dt}\int\rho_v$ | Kept in the equation. Its relative size is about $\delta_v=9.2\times10^{-7}$ of the vapor content ($3.8\times10^{-7}$ in the 1D test, check_s8). |
| Extra vapor storage $\delta_v$ in pure gas | Kept. It changes the vapor storage there by the factor $1+\delta_v$, a relative $9.2\times10^{-7}$ change in transient time scales. |
| Stefan flow and non-dilute corrections to Fick's law | Relative size $\rho_{vs}/\rho_a\approx6.3\times10^{-4}$ (S013); not in the brief's physics. |
| Knudsen correction to $D_v$ in narrow gaps | Kn $\lesssim10^{-1}$ in the narrowest necks, $\sim10^{-3}$ typically (S013); not in parameters.json. |
| Floating-point leakage through the grain | The steady flux ratio is $6.8\times10^{-9}$ for a $40\,\mu$m layer at the parameters.json $\epsilon$ (check_s4), set by $\psi$ at the grain center, not by $\delta_v$. |

## Questions

- {'text': 'Exact conservation of contract water together with a determined $\\rho_v$ and a sealed grain cannot all hold with any local term (S014 S2). This result conserves $W+\\delta_v\\rho_v$ exactly, and contract water to a relative $O(\\delta_v)\\approx10^{-6}$ of the vapor content (S10). Is this stated difference acceptable for criterion 2 and test W1? The alternative is $\\delta_v=0$, which gives a singular Jacobian wherever $\\psi(1-\\phi)$ underflows to 0 (S6).', 'to': 'foreman'}
- {'text': 'The value $\\delta_v=\\rho_{vs}(T_0)/\\rho_i$ is chosen, not derived. Any constant with machine epsilon $\\ll\\delta_v\\ll1$ is well posed, and this one matches the error scale the current model already accepts in its Stefan factor. model.json should name it delta_v, defined as rho_vs0/rho_i (no $\\epsilon$ dependence). Please confirm this choice is acceptable under brief section 4.', 'to': 'foreman'}
- {'text': 'Finding: S014 S8 bounded the S014 contract-water drift by $\\rho_{vs}/\\rho_i$. The 1D test (check_s8) gives 0.33 of the ice change instead, because $\\rho_v$ changes inside the ice-side diffuse layer, where the ghost weight is $O(1)$. That claim of S014 should be withdrawn.', 'to': 'foreman'}
- {'text': "The S042 answer was not in inputs/. I worked from the work order's summary of it (F1 does not leak; D1 steps in time from the free-gas linear profile). Should this be compared with S042's steps?", 'to': 'foreman'}
- {'text': 'Energy consistency: the exchange rate here is $\\dot m=\\psi\\rho_i\\partial_t\\phi$, the same as in the S016 latent-heat term $L\\rho_i\\psi\\partial_t\\phi$, so S016 needs no change. Note that the $\\partial_t\\phi$ coefficient in the water equation is $\\psi(\\rho_i-\\rho_v)$, because the gas volume shrinks. The floor carries no latent heat. Please confirm S016 stays as it is.', 'to': 'foreman'}
- {'text': 'No instructions were found in the input files.', 'to': 'foreman'}

