# 20261125-201254_S226_derive

Run `20261205-093245_20261125-201254_S226_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> One operation, from S202 plus the S221, S223, S224 and S225 changes. RP_CA_90_undercut still fails. Main session correction (2026-12-05): the run is at -20 C. Over 1.4e5 s every node's wall gas share, phase-field profile and U_s are unchanged to every printed digit, and 1e4 times tighter tolerances give the same state. Creep would predict about 7 um of motion, so S225's creep conclusion does not apply: this is a stationary discrete solution. In it U_s is about -2e-4 in the wedge and -1.65e-4 at the free surface. By S225 S4 that is impossible with a positive-definite vapor mobility. Derive which term of the vapor flux J allows zero net flux despite this gradient. Prime suspect: the projected term weighted by (1 - a_s) along grad(phi) with G_n, in the wedge's interface band where a_s nears delta_a. Also rule the delta_w floor band and the h_m = W resolution (S222) in or out. Name the term. Derive one change that makes the vapor mobility positive definite on every path. Show: the lifted line re-wets under the kinetic law with Gibbs-Thomson; the no-gas contact is exact and the only stable state from 20 to 160 deg (keep S223); stored water is exactly conserved; the S221 leak bound holds at the coarsest mesh; the contact angle is recovered; fields stay in bounds; the passing tests are undisturbed; the 0.8M cap holds. Declare diagnostics as model outputs. If nothing works, name the term at fault.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\phi$ | ice phase field (S202 field), 1 in ice, 0 in gas | 1 | 0.5 | introduced |
| $\rho_v$ | vapor density per unit gas volume (S202 field) | $\mathrm{kg\,m^{-3}}$ | 0.00088 | introduced |
| $T_K$ | temperature in kelvin (S202 field) | $\mathrm{K}$ | 253 | introduced |
| $S_g$ | clamped pore indicator Min(Max(pore_mask,0),1) (S202 function) | 1 | 1 | introduced |
| $a_s$ | gas share in the pore flux, delta_a + (1-delta_a) g_c(phi) (S202 function) | 1 | 1 | introduced |
| $\epsilon_c$ | grain vapor conductance weight, 1e-5 (S221) | 1 | 1e-05 | introduced |
| $\delta_a$ | gas-factor floor and projector regularization, 1e-5 (S087) | 1 | 1e-05 | introduced |
| $\delta_w$ | floor of the phi relaxation weight w_b and of the contract denominator, 1e-6 (S087) | 1 | 1e-06 | introduced |
| $W$ | ice-gas interface width, W = h_m (S202 resolution length) | $\mathrm{m}$ | 1.5e-07 | introduced |
| $h_m$ | mesh spacing 1.5e-7 m (S202) | $\mathrm{m}$ | 1.5e-07 | introduced |
| $D_v$ | vapor diffusivity in air at 1 atm (S202 function) | $\mathrm{m^{2}\,s^{-1}}$ | 1.9e-05 | introduced |
| $\rho_{vs}$ | saturation vapor density over flat ice at T_K (S202 function) | $\mathrm{kg\,m^{-3}}$ | 0.00088 | introduced |
| $P_{vs}$ | saturation vapor pressure over flat ice (S202 function) | $\mathrm{Pa}$ | 103 | introduced |
| $U_s$ | supersaturation rho_v/rho_vs - 1 (S202 function) | 1 | -0.0002 | introduced |
| $G_n$ | projected gradient grad(phi).grad(rho_v T_K)/N_pr (S202 function) | $\mathrm{K\,kg\,m^{-3}}$ | 1e-05 | introduced |
| $N_{pr}$ | regularized \|grad phi\|^2 + delta_a^2/W^2 (S202 function) | $\mathrm{m^{-2}}$ | 1e+13 | introduced |
| $r_n$ | normal weight \|grad phi\|^2/N_pr, in [0,1) | 1 | 0.9 | introduced |
| $\mathbf J_w$ | physical water flux S_g J + J_c (S202) | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $\mathbf M_w$ | water conductance tensor divided by D_v: J_w = -(D_v/T_K) M_w grad(rho_v T_K) | 1 | 1 | introduced |
| $\hat{\mathbf n}$ | unit vector along grad phi | 1 | 1 | introduced |
| $\lambda_t$ | derived model output (diagnostic): eigenvalue of M_w for directions tangential to the phi isolines | 1 | 1 | introduced |
| $\lambda_n$ | derived model output (diagnostic): eigenvalue of M_w along grad phi | 1 | 1 | introduced |
| $\Theta_w$ | derived model output (diagnostic): the water transport potential rho_v T_K, uniform at every stationary state | $\mathrm{K\,kg\,m^{-3}}$ | 0.22 | introduced |
| $\Delta\mathbf J$ | change to the vapor flux J derived in this step (zero) | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 0 | introduced |
| $w$ | test function of the Galerkin water equation (p=2 B-spline) | 1 | 1 | introduced |
| $\mathsf K$ | Galerkin water conductance matrix, entries int grad N_i . D_v M_w grad N_j / T_K dV | $\mathrm{m^{3}\,s^{-1}\,K^{-1}}$ | 1e-18 | introduced |
| $\Delta T$ | temperature difference between the free surface and the wedge | $\mathrm{K}$ | 0.000365 | introduced |
| $\Delta U_s$ | reported supersaturation difference between free surface and wedge, 3.5e-5 | 1 | 3.5e-05 | introduced |
| $\kappa_p$ | smallest conductance (in units of D_v) along the path between free surface and wedge | 1 | 1e-05 | introduced |
| $\ell$ | length of that path | $\mathrm{m}$ | 1e-06 | introduced |
| $t_{obs}$ | observation time of the stationary state, 1.4e5 s | $\mathrm{s}$ | 1.4e+05 | introduced |
| $\Delta x$ | ice displacement driven by the path flux over t_obs | $\mathrm{m}$ | 1e-09 | introduced |
| $\rho_i$ | density of ice (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; the temperature range and conditions of the brief (given).
- **A2.** A2: The reported RP_CA_90_undercut state (main session, 2026-12-05): $T\approx-20\,^\circ$C, stationary over $t_{obs}=1.4\times10^5$ s, $U_s\approx-2\times10^{-4}$ in the wedge and $-1.65\times10^{-4}$ at the free surface.
- **A3.** A3: As in S202 L4, the fields are $p=2$ B-splines on the S202 mesh, and the residual is integrated with Gauss quadrature (positive weights).
- **A4.** A4: Each outer boundary is closed, held at a uniform vapor density and temperature, or periodic.

## Derivation

### S1. The water flux as a conductance tensor

To ask whether any term can carry zero net flux against a gradient, I write the S202 water flux $\mathbf J_w=S_g\mathbf J+\mathbf J_c$ as one tensor acting on $\nabla(\rho_vT_K)$. The projected term $(1-a_s)\nabla\phi\,G_n$ is the rank-one part $\hat{\mathbf n}\hat{\mathbf n}^T$ weighted by $r_n=|\nabla\phi|^2/N_{pr}$.

$$
\mathbf J_w=-\frac{D_v}{T_K}\mathbf M_w\nabla(\rho_vT_K),\quad \mathbf M_w=S_g\big[a_s\mathbf I+(1-a_s)r_n\hat{\mathbf n}\hat{\mathbf n}^T\big]+\epsilon_c(1-S_g)\mathbf I,\quad r_n=\frac{|\nabla\phi|^2}{|\nabla\phi|^2+\delta_a^2/W^2}
$$

*Uses:* given. *Operation:* substitution of $G_n=\nabla\phi\cdot\nabla(\rho_vT_K)/N_{pr}$ into S202 $\mathbf J$, $\mathbf J_c$. *Checked by:* `check_units` in `scratch/check.py`: a_s term: kilogram / meter ** 2 / second ; projected term: kilogram / meter ** 2 / second ; r = |grad phi|^2/N_pr: dimensionless

### S2. Eigenvalues of the conductance

$\mathbf M_w$ is symmetric. Any vector normal to $\nabla\phi$ is an eigenvector with $\lambda_t$; $\nabla\phi$ itself has $\lambda_n$. The projected term changes only $\lambda_n$, which is a convex combination of $a_s$ and 1 (weight $r_n<1$).

$$
\lambda_t=S_ga_s+\epsilon_c(1-S_g),\qquad \lambda_n=S_g\big[a_s(1-r_n)+r_n\big]+\epsilon_c(1-S_g)
$$

*Uses:* S1. *Operation:* apply $\mathbf M_w$ to $\hat{\mathbf n}$ and to a vector normal to it. *Checked by:* `check_s1` in `scratch/check.py`: M g / g_x = (N*a + g_x**2*(1 - a) - g_y**2*(a - 1) - g_z**2*(a - 1))/N ; M t / t = a ; lam_n - [a(1-r)+r] at r=|g|^2/N: 0

### S3. Range of the gas share

From $a_s=\delta_a+(1-\delta_a)(1-\phi+B_c)$, $a_s$ is 1 in gas and $\delta_a$ in ice. Above $\phi=1+3\delta_a/4$ the bend gives $g_c=-\delta_a/2$, so the true floor is $\delta_a(1+\delta_a)/2$, half the $\delta_a$ stated in S221 S11. Below $\phi=0$, $a_s>1$.

$$
\tfrac12\delta_a(1+\delta_a)\le a_s\le 1-\phi_{min}\ \ (\phi\ge\phi_{min}),\qquad a_s\in[\delta_a,1]\ \text{on}\ \phi\in[0,1]
$$

*Uses:* given. *Operation:* evaluation of $a_s(\phi)$ over $\phi\in[-0.5,1.5]$. *Checked by:* `check_s2` in `scratch/check.py`: min a_s over phi in [-0.5,1.5]: 5.000050e-06 at phi-1 = 2.500e-01 ; delta_a(1+delta_a)/2 = 5.000050e-06 ; max a_s: 1.5000 ; a_s on [0,1]: min 1.000e-05 (phi=1) max 1.000 (phi=0)

### S4. The projected term cannot make the mobility indefinite

By S2, $\lambda_n\ge\min(a_s,1)S_g+\epsilon_c(1-S_g)$ and $\lambda_t$ is the same with $a_s$. With S3 both are positive at every point and every quadrature point, for every $\phi$, $\nabla\phi$ and $S_g$. So the prime suspect, the $(1-a_s)\nabla\phi\,G_n$ term, only adds conductance along $\nabla\phi$ (or, for $\phi<0$, removes less than it adds). It is ruled out.

$$
\lambda_{min}(\mathbf M_w)\ge S_g\min(a_s,1)+\epsilon_c(1-S_g)\ge\min\big(\tfrac12\delta_a(1+\delta_a),\epsilon_c\big)=5.0\times10^{-6}>0
$$

*Uses:* S2, S3. *Operation:* lower bound of the two eigenvalues; minimum of a linear function of $S_g$ on $[0,1]$. *Checked by:* `check_s3` in `scratch/check.py`: min eigenvalue of M_w over 2e5 random states: 5.000e-06 ; min lam_min/[S_g min(a_s,1)+eps_c(1-S_g)]: 1.000000 ; global floor min(delta_a(1+delta_a)/2, eps_c) = 5.000e-06

### S5. A stationary state has uniform rho_v T_K, also with a temperature field

With $\partial_tq_c=\partial_t\phi=\partial_t\rho_v=0$, the water equation is $\nabla\cdot\mathbf J_w=0$. I multiply by $\Theta_w-\Theta_b$ with $\Theta_w=\rho_vT_K$ and integrate by parts. The boundary term vanishes on closed, held and periodic parts. By S4 the integrand is positive unless $\nabla\Theta_w=0$. This extends S225 S4 to a nonuniform $T_K$.

$$
0=-\int(\Theta_w-\Theta_b)\nabla\cdot\mathbf J_w\,dV=-\int\frac{D_v}{T_K}\nabla\Theta_w\cdot\mathbf M_w\nabla\Theta_w\,dV\ \Rightarrow\ \nabla(\rho_vT_K)=0
$$

*Uses:* S1, S4, A4. *Operation:* multiply by $\Theta_w-\Theta_b$, integrate over the sample, integration by parts. *Checked by:* none (Same integration by parts as S225 S4 (checked there), with the positive weight $D_v/T_K$ and the floor of S4 (checked in check_s3).)

### S6. The discrete water operator has only constants in its null space

In the $p=2$ Galerkin form with Gauss weights $>0$, $w^T\mathsf Kw=\sum_q\omega_q\nabla w\cdot D_v\mathbf M_w\nabla w/T_K\ge0$, and it is zero only if $\nabla w=0$ at every Gauss point, which for a $p=2$ spline means $w$ constant. I build $\mathsf K$ on a $12\times12$ element patch at $h=W$, with a wall band, a wedge and a gap thinner than $W$. The null space is the constants. So the $h_m=W$ resolution (S222) cannot create a zero-conductance mode: it is ruled out.

$$
w^T\mathsf Kw=\sum_q\omega_q\frac{D_v}{T_K}\nabla w\cdot\mathbf M_w\nabla w\big|_q>0\ \ \forall w\ne\text{const}
$$

*Uses:* S4, A3. *Operation:* quadratic form of the assembled matrix; eigen-decomposition. *Checked by:* `check_s4` in `scratch/check.py`: wedge: two smallest eigenvalues -7.072e-17 4.444e-06 (largest 1.847e+00) ; null vector spread 1.6e-10 ; K symmetric: True ; thin_gap: -4.415e-17 4.444e-06 (largest 1.422e+00) ; null vector spread 1.5e-10 ; K symmetric: True

### S7. The delta_w floor band is not in the flux

I trace every function that $\mathbf J$, $\mathbf J_c$ and $\mathbf J_w$ use in the S202 file. None depends on $\delta_w$, $w_b$, $\chi_b$ or $\mathbf K_\phi$; $W$ enters only through the $\delta_a^2/W^2$ in $N_{pr}$. So the $\delta_w$ floor band acts only on the $\phi$ rows and cannot hold a vapor gradient: it is ruled out for $\mathbf J$.

$$
\frac{\partial\mathbf J_w}{\partial\delta_w}=0,\qquad \mathbf J_w=\mathbf J_w\big(\phi,\nabla\phi,S_g,\rho_v,T_K;\delta_a,\epsilon_c,W\big)
$$

*Uses:* given. *Operation:* dependency trace of the S202 function list. *Checked by:* `check_s7` in `scratch/check.py`: Jw_x : depends on delta_w: False ; w_b: False ; chi_b/Kphi: False ; W: True ; via: ['B_c', 'G_n', 'N_pr', 'a_s', 'g_c'] ; Jc_x: delta_w False, W False

### S8. A stationary U_s difference needs a temperature difference

By S5, $\rho_v=\Theta_w/T_K$ at rest, so $1+U_s=\Theta_wk_B/(m_wP_{vs}(T_K))$. Different $U_s$ at two points of one stationary state then need different $T_K$. At 253.15 K, $\Delta U_s=3.5\times10^{-5}$ needs $\Delta T=3.65\times10^{-4}$ K. In a stationary state with uniform held temperature the energy equation gives uniform $T_K$, so the reported state is not a stationary solution of the model.

$$
\frac{dU_s}{dT_K}\Big|_{\Theta_w}=-(1+U_s)\frac{d\ln P_{vs}}{dT_K}=-0.0960\,\mathrm K^{-1},\qquad \Delta T=\frac{\Delta U_s}{0.0960\,\mathrm K^{-1}}=3.65\times10^{-4}\,\mathrm K
$$

*Uses:* S5, A2, A4. *Operation:* substitution of $\rho_v=\Theta_w/T_K$ into $U_s$; differentiation in $T_K$. *Checked by:* `check_s5` in `scratch/check.py`: (1+U_s) at uniform rho_v T_K = C*k_B*exp(-(...))/m_w ; d ln P_vs/dT at 253.15 K = 0.09596 1/K ; Delta T needed for Delta U_s = 3.50e-05 : 3.65e-04 K

### S9. Only the delta_a floor can make the exchange invisible

If $T_K$ is uniform, the state can only be nearly stationary, and the exchange it carries in $t_{obs}$ must be invisible. Through gas ($\kappa_p=1$, 5 $\mu$m) it would move $1.8\times10^{-5}$ m $=119W$ of ice. Through a 1 $\mu$m seal at the floor $a_s=\delta_a$ it moves $6\times10^{-3}W$, and through the grain ($\epsilon_c$) $1.2\times10^{-3}W$. So the term that holds the gradient is the isotropic $a_s\nabla(\rho_vT_K)$ at its floor: the wedge must be cut off from the free-surface gas by a region with $\phi\approx1$ (ice touching the wall band). That is vapor not passing through ice (brief 3.4), which is correct physics.

$$
\Delta x=\frac{D_v\kappa_p\rho_{vs}\Delta U_s\,t_{obs}}{\rho_i\ell}=\begin{cases}119\,W&\kappa_p=1,\ \ell=5\,\mu\mathrm m\\6.0\times10^{-3}W&\kappa_p=\delta_a,\ \ell=1\,\mu\mathrm m\\1.2\times10^{-3}W&\kappa_p=\epsilon_c,\ \ell=5\,\mu\mathrm m\end{cases}
$$

*Uses:* S2, S4, A2. *Operation:* flux estimate $D_v\kappa_p\rho_{vs}\Delta U_s/\ell$; displacement over $t_{obs}$. *Checked by:* `check_s6` in `scratch/check.py`: rho_vs(253.15 K) = 8.8436e-04 ; D_v = 1.8980e-05 ; gas path: 1.79e-05 m = 1.19e+02 W ; ice seal delta_a, 1 um: 8.95e-10 m = 5.97e-03 W ; grain eps_c, 5 um: 1.79e-10 m = 1.19e-03 W

### S10. The change: none to J; diagnostics declared

By S4 the vapor mobility is already positive definite on every path. Raising the $\delta_a$ floor would only add vapor transport through ice, which brief 3.4 forbids, and it would not close a sealed pocket at a physical rate. So I change nothing in $\mathbf J$. I declare $\lambda_t$, $\lambda_n$ and $\Theta_w=\rho_vT_K$ as derived outputs, so a run can show where the path is sealed and whether $\Theta_w$ is uniform.

$$
\Delta\mathbf J=0,\quad \lambda_t=S_ga_s+\epsilon_c(1-S_g),\quad \lambda_n=S_g[a_s(1-r_n)+r_n]+\epsilon_c(1-S_g),\quad \Theta_w=\rho_vT_K
$$

*Uses:* S4, S9. *Operation:* definition. *Checked by:* none (Definition; the eigenvalue forms are checked in check_s1.)

### S11. What the null change keeps, and what it does not show

No equation changes, so exact water and energy conservation (S223 S18), the S221 leak bound at the coarsest mesh, the exact and stable no-gas contact from 20 to 160 degrees (S223 S12 to S16), the contact angle (S223 S20), the field bounds (S223 S17), the passing tests and the 775,376-unknown count all stay as before; the diagnostics are outputs, not fields. Re-wetting under the kinetic law with Gibbs-Thomson follows from S225 S10 only for a wedge connected to the outer gas. A sealed pocket closes only at the $\delta_a$ rate of S9, and I cannot show that it re-wets.

$$
N_{unk}=4(600+2)(320+2)=775376<8\times10^5,\qquad \frac{d}{dt}\int m_t\,dV=-\oint\mathbf J_w\cdot\mathbf n\,dA=0
$$

*Uses:* S10, given. *Operation:* substitution $\Delta\mathbf J=0$ into the earlier results. *Checked by:* none (No new algebra: the earlier results apply unchanged (checked in S221, S223, S225).)

### S12. Units

Both terms of $\mathbf J$ are in kg m$^{-2}$ s$^{-1}$, $r_n$, $\lambda_t$, $\lambda_n$ and $\Delta U_s$ are dimensionless, and the displacement of S9 is a length.

$$
[\mathbf J]=\mathrm{kg\,m^{-2}\,s^{-1}},\quad [r_n]=[\lambda_t]=[\lambda_n]=1,\quad [\Delta x]=\mathrm m,\quad [\Theta_w]=\mathrm{K\,kg\,m^{-3}}
$$

*Uses:* S1, S8, S9. *Operation:* dimensional evaluation of each term. *Checked by:* `check_units` in `scratch/check.py`: a_s term: kilogram / meter ** 2 / second ; projected term: kilogram / meter ** 2 / second ; r dimensionless ; ice displacement: meter ; dlnP/dT * DeltaT: dimensionless

## Result

$$
\lambda_t=S_ga_s+\epsilon_c(1-S_g),\quad \lambda_n=S_g\Big(a_s+(1-a_s)\frac{|\nabla\phi|^2}{|\nabla\phi|^2+\delta_a^2/W^2}\Big)+\epsilon_c(1-S_g),\quad \Theta_w=\rho_vT_K,\quad \Delta\mathbf J=0
$$

Graded SymPy form:

```
(lam_t(x, y, z, t) - (S_g(x, y, z)*a_s(x, y, z, t) + eps_c*(1 - S_g(x, y, z))), lam_n(x, y, z, t) - (S_g(x, y, z)*(a_s(x, y, z, t) + (1 - a_s(x, y, z, t))*(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2 + delta_a**2/W**2)) + eps_c*(1 - S_g(x, y, z))), Theta_w(x, y, z, t) - rho_v(x, y, z, t)*T_K(x, y, z, t), Delta_J(x, y, z, t))
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Temperature dependence of $D_v/T_K$ inside the conductance | It is a positive weight and enters only S5 and S6, where only its sign matters. |
| Thin-gap geometry in the discrete check (2D patch, $12\times12$ elements) | It is a test of the null space, not a proof for every mesh. The proof is the quadratic-form argument of S6, which holds for any mesh with positive Gauss weights. |
| Displacement estimates of S9 (path length and cross-section) | These are order-of-magnitude figures. The four-order-of-magnitude gap between a gas path ($119W$) and the floor paths ($\le6\times10^{-3}W$) does not depend on factors of a few in $\ell$. |

## Questions

- {'to': 'foreman', 'text': 'Just as I suspected: no term of the vapor flux can hold this gradient. The water conductance is positive definite at every point and every quadrature point, with floor $\\min(\\delta_a(1+\\delta_a)/2,\\epsilon_c)=5\\times10^{-6}$ (S4). The projected $(1-a_s)\\nabla\\phi\\,G_n$ term only adds conductance along $\\nabla\\phi$. The $\\delta_w$ band is not in $\\mathbf J$ (S7), and the $p=2$, $h=W$ Galerkin operator has only constants in its null space (S6). So all three suspects are ruled out, and the requested change does not exist: the mobility is already positive definite. The state can be explained only by (a) a temperature difference of $3.65\\times10^{-4}$ K between the two points (S8), or (b) a wedge sealed from the outer gas by ice touching the wall band, so that exchange runs at the $\\delta_a$ floor (S9). Which is it? Please output $\\lambda_t$, $\\Theta_w=\\rho_vT_K$, $T_K$ and $\\phi$ along the wall from the wedge to the outer gas.', 'options': ['Rerun and output lambda_t, Theta_w, T_K and phi along the wall', 'Check first whether the test holds temperature or vapor at a boundary', 'Evaluate the S202 water residual on the saved state with an independent script']}
- {'to': 'foreman', 'text': "Both reported facts, the free surface stationary at $U_s\\ne d_0\\chi$ (S224, S225) and a stationary $U_s$ difference (here), contradict the model's own equations, independently of each other. If $T_K$ is uniform and the wedge is open, the likeliest common cause is outside the continuous model: how $U_s$ is computed in the printout (control values rather than point values, or $\\rho_{vs}$ at a different temperature), or a generated residual that differs from the model file. Should a script compute $\\int\\nabla w\\cdot\\mathbf J_w\\,dV$ and the $\\phi$ residual of the saved state from the model file, to compare with the solver's residual?"}
- {'to': 'foreman', 'text': 'If the wedge turns out to be a sealed gas pocket, it closes only at the $\\delta_a$ rate (S9). Physically, trapped air cannot vanish either, and the model does not track air. Does the lifted-line test expect a pocket that the model has sealed to re-wet? That is a decision for the user.'}
- {'to': 'foreman', 'text': 'Minor correction to S221 S11 and S223: the conductance floor is $\\delta_a(1+\\delta_a)/2$, not $\\delta_a$, for $\\phi>1+3\\delta_a/4$, because of the $B_c$ bend (S3). This does not change the leak bound or the ellipticity.'}

