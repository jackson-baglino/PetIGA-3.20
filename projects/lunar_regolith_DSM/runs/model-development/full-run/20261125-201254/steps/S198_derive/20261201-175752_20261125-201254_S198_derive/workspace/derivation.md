# 20261125-201254_S198_derive

Run `20261201-175752_20261125-201254_S198_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> One redesign step from the S180 model (as defined by S174, S177 and S179), using the checked claims of S195 (ice field carried into a solid along the wall normal), S196 (when thin films are metastable) and S197 (a wall energy that sets a contact angle with no wall film). Derive how phi is defined inside the grains and in the grain-surface band, through from_contract or the equations themselves, with no one-time initialization. Requirement 4.5: no gas at an ice-grain contact must be an exact, stable solution at 20 to 160 degrees, at rest and while a contact line moves, and for later states (ice that touches a grain again). Test evidence (brief 12, 14): with phi zero in the grain, gas bubbles open at the wall, and water reaches the wall through the ice (vapor passes through ice); with phi extended along the normal, there is no gas. In a closed box, phi leaves its range by about 1% near the grain, and the output-fraction water differs from the stored water. Keep the vapor flux through grains negligible (RP_D_series). Keep the equations unchanged away from grains. Show: (a) exactness and stability, (b) the contact angle is kept, (c) phi stays within bounds, (d) output water equals stored water. Name the term behind each finding. Then either state that the S180 band change is gone (S180.Q2 lapses) or bound that band error for walls oblique to the mesh.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\phi(x,y,z,t)$ | ice phase field (S180 field); in grains it is the extension along the wall normal and stores nothing | 1 | 1 | introduced |
| $P_m(x,y,z)$ | grain geometry input, 1 in pore and 0 in grain, p=2 B-spline from control values in {0,1} | 1 | 1 | introduced |
| $S_g(x,y,z)$ | clamped pore indicator Min(Max(P_m,0),1) (S180) | 1 | 1 | introduced |
| $\mathbf g$ | grain-surface normal vector grad P_m | $\mathrm{m^{-1}}$ | 6.7e+06 | introduced |
| $N_g(x,y,z)$ | \|grad P_m\|^2 + delta_a^2/W^2 (S179 S6, unchanged) | $\mathrm{m^{-2}}$ | 4.5e+13 | introduced |
| $p$ | normal eigenvalue \|grad P_m\|^2/N_g of the S174 projector | 1 | 1 | introduced |
| $\phi_w(x,y,z,t)$ | new: pore-side value of phi carried across the grain-surface band by linear extrapolation along the wall normal; used in every stored and counted quantity | 1 | 1 | introduced |
| $\phi_h$ | discrete phi, sum of basis functions times control values | 1 | 0.5 | introduced |
| $\phi_p$ | value of the pore controls near a wall point (uniform case) | 1 | 1 | introduced |
| $c$ | value of the grain controls near a wall point (uniform case); 0 from from_contract | 1 | 0 | introduced |
| $w(x,y,z)$ | phi relaxation weight, new form delta_w + (1 - delta_w) S_g^m_b | 1 | 1 | introduced |
| $m_b$ | new: exponent of the band relaxation weight (instantaneous wall relaxation); bound m_b >= 300, value 1000 | 1 | 1e+03 | introduced |
| $\delta_w$ | weight floor (S087), 1e-6 | 1 | 1e-06 | introduced |
| $\delta_a$ | gas floor and projector regularization (S087), 1e-5 | 1 | 1e-05 | introduced |
| $\epsilon_d$ | isotropic grain-side stiffness ratio (S174), 2.5e-4 | 1 | 0.00025 | introduced |
| $\epsilon_c$ | grain-gas weight (S177), 1e-4 | 1 | 0.0001 | introduced |
| $\rho_i$ | ice density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $\rho_v(x,y,z,t)$ | vapor density (S180 field) | $\mathrm{kg\,m^{-3}}$ | 0.001 | introduced |
| $T_K(x,y,z,t)$ | temperature (S180 field) | $\mathrm{K}$ | 200 | introduced |
| $T_0$ | run temperature, energy reference (S180) | $\mathrm{K}$ | 200 | introduced |
| $L_{sub}$ | latent heat of sublimation (parameters.json) | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $a_s(\phi_w)$ | gas share delta_a + (1 - delta_a) g_c(phi_w) (S177 form, argument phi_w) | 1 | 0.5 | introduced |
| $A_v(x,y,z,t)$ | vapor storage weight S_g a_s(phi_w) + eps_c (1 - S_g) | 1 | 0.5 | introduced |
| $C_v(x,y,z,t)$ | volumetric heat capacity c_i rho_i S_g phi_w + C_g S_g (1 - phi_w) + c_r rho_r (1 - S_g) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 2e+06 | introduced |
| $k_v(x,y,z,t)$ | conductivity k_i S_g phi_w + k_a S_g (1 - phi_w) + k_r (1 - S_g) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1 | introduced |
| $\mathbf J$ | pore water flux per gas-weighted area (S180, with a_s(phi_w)); components J_x, J_y, J_z | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-09 | introduced |
| $\mathbf J_c$ | grain vapor flux -eps_c (1 - S_g) D_v grad(rho_v T_K)/T_K (S177, unchanged); components Jc_x, Jc_y, Jc_z | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-13 | introduced |
| $\tau_\phi$ | phase-field relaxation time (S180, unchanged) | $\mathrm{s}$ | 100 | introduced |
| $G_{lim}$ | growth limiter (S180, unchanged) | $\mathrm{s^{-1}}$ | 0 | introduced |
| $f'(\phi)$ | double-well derivative 2 phi (1-phi)(1-2 phi) (S180) | 1 | 0.1 | introduced |
| $g'(\phi)$ | tilt derivative c_g phi^2 (1-phi)^2 (S180) | 1 | 1 | introduced |
| $\lambda_c$ | coupling constant sqrt(2) W/(6 d_0) (S180) | 1 | 35 | introduced |
| $U_s$ | supersaturation rho_v/rho_vs - 1 (S180) | 1 | 0.001 | introduced |
| $F_{wet}(\phi)$ | wetting term sqrt(2) W cos(theta) phi (1-phi) sqrt(\|grad P_m\|^2 + S_g^2 delta_a^2/W^2) (S180, unchanged, argument phi) | 1 | 0.1 | introduced |
| $\mathbf K_\phi$ | grain-side phi flux K_g grad phi (S179 S7, unchanged); components Kphi_x, Kphi_y, Kphi_z | $\mathrm{m}$ | 1e-09 | introduced |
| $W$ | ice-gas interface width (S180), equal to h_m | $\mathrm{m}$ | 1.5e-07 | introduced |
| $h$ | mesh spacing (h = W) | $\mathrm{m}$ | 1.5e-07 | introduced |
| $\theta$ | Young contact angle (run condition) | 1 | 1.57 | introduced |
| $m_t$ | stored water per unit volume rho_i S_g phi_w + rho_v A_v | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $e_t$ | stored energy per unit volume C_v (T_K - T_0) + L_sub rho_v A_v | $\mathrm{J\,m^{-3}}$ | 1e+03 | introduced |
| $I_c$ | output ice fraction S_g Min(Max(phi_w,0),1) | 1 | 0.5 | introduced |
| $G_c$ | output gas fraction S_g - I_c | 1 | 0.5 | introduced |
| $m_{out}$ | water counted through the outputs rho_i I_c + rho_v G_c | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $\mu_{min}$ | lowest decay rate of a perturbation of the no-gas state | $\mathrm{s^{-1}}$ | 0.02 | introduced |
| $\mathsf A$ | Galerkin matrix of the linearized steady phi operator at phi = 1 (or 0) | $\mathrm{m^{3}}$ | 1e-21 | introduced |
| $\mathsf M_w$ | Galerkin mass matrix int w tau_phi N_j N_k dV | $\mathrm{s\,m^{3}}$ | 1e-19 | introduced |
| $N_j$ | quadratic B-spline basis function of control j | 1 | 0.5 | introduced |
| $x_s$ | tilt argument lambda_c U_s used in the 1D moving-front test | 1 | 0.3 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; the temperature range and conditions of the brief (given).
- **A2.** A2: As in S180 (L4), $P_m$ and $\phi$ use the same $p=2$ B-spline basis, and the $P_m$ control values are in $\{0,1\}$, so in the band $\phi_h=\sum_kN_k\phi_k$ splits into pore and grain controls by partition of unity.
- **A3.** A3: The model is solved by Galerkin IGA with a consistent mass matrix and implicit time stepping (PetIGA); grain controls are those whose $P_m$ control value is 0.
- **A4.** A4: The 1D tests take $W=h$, a flat wall, $U_s=0$ (or a constant tilt $x_s=\pm0.3$ in S12), nondimensional $\tau_\phi=1$, and no vapor or heat coupling. The water demand is measured as the change of $\int S_g\phi_w\,dn$.
- **A5.** A5: The code generator can evaluate the gradient of a time derivative, $\nabla\partial_t\phi$, in $F_0$; this is needed for the exact $\partial_t\phi_w$ (see questions).
- **A6.** A6: from_contract is the S180 local map, unchanged: $\phi=\min(\max(I_c/\max(S_g,\delta_w),0),1)$, which gives $\phi=0$ at grain nodes.

## Derivation

### S1. Diagnosis: the band counts the grain controls

In S180 the stored ice is $\rho_iS_g\phi_h$. In the band where $0<P_m<1$, partition of unity gives $\phi_h=\phi_pP_m+c(1-P_m)$, so the counted ice depends on the grain controls through $cS_g(1-S_g)$. A local from_contract sets $c=0$ (S174 S3), and the relaxation weight $w=S_g$ makes $c$ lag, which pulls the pore controls down. A 1D Galerkin run of the S180 $\phi$ equation from the from_contract state reproduces brief 12.2, 12.3 and 14.1: band gas 0.25, controls up to 1.03, and a net band-ice demand of $0.233h$.

$$
\rho_iS_g\phi_h=\rho_iS_g\big[\phi_pP_m+c(1-P_m)\big]\ \Rightarrow\ \max S_g(1-\phi_h)=0.249,\ \max\phi_j=1.030,\ \int\Delta(S_g\phi_h)\,dn=0.233h
$$

*Uses:* given. *Operation:* partition of unity; 1D Galerkin IGA simulation of the S180 phi equation across a flat wall ($W=h$, $U_s=0$). *Checked by:* `check_s7` in `scratch/check.py`: S180 w=S_g counted with phi: theta 20: max band gas 2.49e-01, max over-fill 1.24e-02, water change 2.33e-01 h, final 2.33e-01 h, controls [0, 1.02789]; theta 90: controls max 1.02891; theta 160: controls max 1.03041

### S2. Normal extrapolation: the pore-side value in the band

Following the ghost and mirror construction of shahmardi_2021_6c1a-c002 and c005 (values carried along the wall normal by linear extrapolation), I define $\phi_w$: $\phi$ extrapolated along $\mathbf g=\nabla P_m$ to the pore edge of the band, a distance $(1-S_g)/|\mathbf g|$ away. For uniform pore and grain controls this gives $\phi_p$ exactly, up to a factor $1-p\sim\delta_a^2/(W^2|\mathbf g|^2)$, for any grain-control value $c$ and any wall shape.

$$
\phi_w=\phi+\frac{(1-S_g)\,\mathbf g\cdot\nabla\phi}{N_g}=\phi_p+(c-\phi_p)(1-S_g)(1-p)
$$

*Uses:* S1. *Operation:* definition; substitution of $\phi_h$ and $\nabla\phi_h=(\phi_p-c)\mathbf g$. *Checked by:* `check_s2` in `scratch/check.py`: phi_w - [phi_p + (c - phi_p)(1 - S_g)(1 - p)] = 0 ; d phi_w / d c = -delta_a**2*(P - 1)/(W**2*g_x**2 + W**2*g_y**2 + W**2*g_z**2 + delta_a**2)

### S3. Nothing changes away from grains

Where $P_m\equiv1$, $S_g=1$ and $\mathbf g=0$, so $\phi_w=\phi$ and the new weight $w=1$. Every $F_0$ and $F_1$ is therefore the S180 (and S107) one term by term, as the work order requires.

$$
S_g=1:\ \phi_w-\phi=0,\quad w-1=0
$$

*Uses:* S2. *Operation:* substitution $S_g=1$, $\mathbf g=0$. *Checked by:* `check_s3` in `scratch/check.py`: pore (S_g = 1): phi_w - phi = 0 ; w_wt - 1 = 0

### S4. Stored water and energy use $\phi_w$

I replace $\phi$ by $\phi_w$ in every stored and counted quantity: the ice $\rho_iS_g\phi_w$, the gas share $a_s(\phi_w)$, $A_v$, $C_v$, $k_v$, and to_contract. The $\phi$ equation itself keeps $\phi$ (S7 says why). $F_0$ of the water and energy equations is the exact time derivative, which now contains $\nabla\partial_t\phi$ through $\partial_t\phi_w$, so both totals are conserved exactly in conservation form, as in S177 S6.

$$
\partial_tm_t=(\rho_i-(1-\delta_a)\rho_v)S_g\,\partial_t\phi_w+A_v\partial_t\rho_v,\quad \partial_t\phi_w=\partial_t\phi+\frac{(1-S_g)\,\mathbf g\cdot\nabla\partial_t\phi}{N_g}
$$

*Uses:* S2, S3. *Operation:* chain rule on $m_t=\rho_iS_g\phi_w+\rho_vA_v$ (and on $e_t$). *Checked by:* `check_s4` in `scratch/check.py`: d m_t/dt - [(rho_i - (1-delta_a) rho_v) S_g d_t phi_w + A_v d_t rho_v] = 0

### S5. Band change for any wall orientation: S180.Q2 lapses

By S2, raising the grain controls from $c=0$ to $c=1$ under uniform ice changes the counted ice by $S_g(1-S_g)(1-p)$, not by the S180 amount $S_g(1-S_g)$. On 2D quadratic-spline walls at 0 to 45 degrees to the mesh, the S180 band change is 0.233h to 0.267h per unit wall length. The new change is at most $8\times10^{-10}h$. So the band change is gone, and the oblique-wall bound S180.Q2 asked for is no longer needed.

$$
\frac1L\int S_g(1-S_g)(1-p)\,dA\le7.9\times10^{-10}h\quad\text{vs. S180}\ \frac1L\int S_g(1-S_g)\,dA=0.233h\text{ to }0.267h
$$

*Uses:* S2, S4. *Operation:* integration of $S_g(1-S_g)(1-p)$ over the band of 2D tensor B-spline walls (sampled 8x8 per element). *Checked by:* `check_s5` in `scratch/check.py`: wall angle 0: S180 0.2333 h, new 8.34e-11 h; 10: 0.2538 h, 2.98e-10 h; 22.5: 0.2659 h, 5.09e-10 h; 30: 0.2671 h, 6.26e-10 h; 45: 0.2568 h, 7.90e-10 h; max local 1.28e-08

### S6. Band relaxation weight: instantaneous wall relaxation

The lag of the grain controls behind the pore controls is set by the $\phi$ storage weight $w$ in the band. I sharpen it to $S_g^{m_b}$. This is the limit of instantaneous wall relaxation, a zero contact-line friction $\mu_f$ (shahmardi_2021_6c1a-c013, c015, c031; sibley_2013_331a-c023), in which the band holds its static balance at every instant. $w=1$ wherever $P_m=1$, and $w\ge\delta_w>0$ everywhere. $w$ multiplies only $\partial_t\phi$.

$$
w=\delta_w+(1-\delta_w)S_g^{m_b},\qquad w|_{S_g=1}=1
$$

*Uses:* S1, S3. *Operation:* definition. *Checked by:* `check_s3` in `scratch/check.py`: pore (S_g = 1): phi_w - phi = 0 ; w_wt - 1 = 0

### S7. Rejected: $\phi_w$ inside the local terms of the $\phi$ equation

Using $\phi_w$ in $f'$, $g'$ and $F_{wet}$ would make the band forces independent of $c$. But the extrapolated argument breaks the maximum principle, because $\phi_w$ is not a convex combination of control values. A 1D run at $160^\circ$ from the from_contract state ends in a spurious state with grain controls at $-2.27$ and band gas 1.13. So the $\phi$ equation keeps $\phi$, and $\phi_w$ enters only stored and counted quantities.

$$
\theta=160^\circ:\ \min_j\phi_j=-2.27,\ \max S_g(1-\phi_w)=1.13\ (\text{rejected})
$$

*Uses:* S2, S6. *Operation:* 1D Galerkin IGA simulation with $f'(\phi_w)$, $F_{wet}(\phi_w)$. *Checked by:* none (From scratch/sim1d_b.py, not check.py: theta 160, m 1 and m 4, phi_w in local terms: cmin -2.272 and -2.348, gasmax 1.134 and 1.136; theta 20 with the same variant stays bounded.)

### S8. (a) From from_contract to the no-gas state, with no initialization

from_contract stays local and unchanged ($\phi=0$ at grain nodes). By S2, at $t=0$ the counted band gas under ice is already $S_g(1-S_g)(1-p)\approx10^{-10}$. In the first steps the grain controls are carried to the pore value at no water cost. With $m_b=1000$, the transient band gas is at most $1.8\times10^{-4}$, the transient water change at most $2.1\times10^{-4}h$, and the net change $8\times10^{-11}h$, compared with 0.249, $0.233h$ and $0.233h$ in S180.

$$
\max_t S_g(1-\phi_w)\le1.8\times10^{-4},\quad \max_t\Big|\int\Delta(S_g\phi_w)dn\Big|\le2.1\times10^{-4}h,\quad \phi_j\le1+4\times10^{-5}
$$

*Uses:* S2, S4, S6. *Operation:* 1D Galerkin IGA simulation from the from_contract state (pore controls 1, grain controls 0), $\Delta t=0.02\tau_\phi$, $T=10\tau_\phi$. *Checked by:* `check_s7` in `scratch/check.py`: new w=S_g^1000 counted with phi_w: theta 20: gas 1.05e-04, over-fill 2.05e-05, water 1.21e-04 h, final 8.33e-11 h, controls [0, 1.00001]; theta 90: 1.22e-04, 1.79e-05, 1.43e-04 h, 8.33e-11 h, [0, 1.00002]; theta 160: 1.76e-04, 1.68e-05, 2.14e-04 h, 8.33e-11 h, [0, 1.00004]

### S9. Bound and value of $m_b$

The transient band gas falls as $m_b$ grows: about $4\times10^{-3}$ at 100, $6\times10^{-4}$ at 300 and $2\times10^{-4}$ at 1000 (worst case $160^\circ$, $\Delta t=0.005\tau_\phi$). Lower bound: band gas $\le10^{-3}$ requires $m_b\ge300$. There is no upper bound from the physics, since $w=1$ exactly where $P_m=1$. The weight is below 1/2 only for $S_g<1-\ln2/m_b$, within $0.037h$ of the band's pore edge at $m_b=1000$. Rule: $m_b=1000$. It is not a length, so it sets no mesh spacing.

$$
m_b\ge300\ (\max S_g(1-\phi_w)\le10^{-3}),\qquad m_b=1000:\ \max S_g(1-\phi_w)\le2.3\times10^{-4}
$$

*Uses:* S6, S8. *Operation:* 1D simulation sweep over $m_b$ and $\Delta t$. *Checked by:* `check_s8` in `scratch/check.py`: theta 160 dt 0.005: m_b 100: 4.08e-03, 300: 5.71e-04, 1000: 2.34e-04, 3000: 1.24e-04; dt 0.020: 3.16e-03, 4.22e-04, 1.76e-04, 9.63e-05

### S10. (a) Exactness of the no-gas state

For $\phi\equiv1$ (ice over and into the grain) or $\phi\equiv0$, every local term of the $\phi$ equation carries $\phi(1-\phi)$, and a constant has no flux (S174 S7). So the residual is exactly 0, and $\phi_w=\phi$ gives counted gas $S_g(1-\phi_w)=0$. By S2 the counted state is also exact for any grain-control value $c$ under uniform pore ice. That is the case for a later state as well, such as ice that touches a grain again.

$$
R_\phi|_{\phi\equiv1}=R_\phi|_{\phi\equiv0}=0,\qquad S_g(1-\phi_w)|_{\phi_p=1}=S_g(1-S_g)(1-p)(1-c)\le1.3\times10^{-8}
$$

*Uses:* S2, S4, S6. *Operation:* substitution $\phi=1$, $\phi=0$. *Checked by:* `check_s9` in `scratch/check.py`: gas-on-wall theta 20 and 160: |residual| 0.0e+00 (ice state: S174 S7, analytic); max local band factor 1.28e-08 from check_s5

### S11. (a) Stability for 20 to 160 degrees and any $w>0$

The linearized steady operator $\mathsf A$ at the no-gas state is that of S180, because $\phi_w$ does not enter the $\phi$ equation. Its smallest eigenvalue is positive at every angle. Since $\mathsf M_w$ is symmetric positive definite for any $w\ge\delta_w$, Sylvester's law of inertia keeps every decay rate positive. The lowest decay rate rises at $160^\circ$ from $0.89/\tau_\phi$ ($w=S_g$) to $2.03/\tau_\phi$.

$$
\mathsf A\succ0\ (\lambda_{min}=1.0\times10^{-5}),\ \mathsf M_w\succ0\ \Rightarrow\ \mu_{min}\tau_\phi\ge2.03\ (m_b=1000,\ 20^\circ\text{ to }160^\circ)
$$

*Uses:* S6, S10. *Operation:* linearization (numerical Jacobian); generalized eigenvalues of $(\mathsf A,\mathsf M_w)$. *Checked by:* `check_s9` in `scratch/check.py`: lowest decay rate (1/tau) w=S_g / w=S_g^1000: 20: 2.0345/2.0414; 60: 2.0296/2.0409; 90: 2.0000/2.0399; 120: 1.6228/2.0378; 140: 1.2099/2.0349; 160: 0.8858/2.0299; min eig of steady operator 1.032e-05 (ice and gas states)

### S12. (a) Moving front: ice arriving at and leaving the wall

I drive a flat ice front with the tilt $x_s=\pm0.3$ (W design range) onto a wall whose grain controls are 0, and off a wall whose grain controls are 1. In 1D, no gas is left under the arriving ice and no ice is left on the grain behind the receding front, at every angle tested. This is a 1D check only; a 2D contact line on a grain is not tested here.

$$
\text{advance: }\max S_g(1-\phi_w)\le1.1\times10^{-16},\quad \text{recede: }\max S_g\phi_w\le1.5\times10^{-32}\ (m_b=1000)
$$

*Uses:* S6, S10. *Operation:* 1D Galerkin IGA simulation with the tilt term, $\Delta t=0.1\tau_\phi$, $40\tau_\phi$. *Checked by:* `check_s10` in `scratch/check.py`: m_b 1000: advance gas left 1.11e-16 (theta 20, 90, 160); recede ice left 1.43e-32, 3.22e-33, 1.45e-33; m_b 1: at most 3.60e-15

### S13. (b) The contact angle is kept

At rest, $\partial_t\phi=0$, so $w$ drops out. Since $\phi_w$ does not enter the $\phi$ equation, the static $\phi$ problem is the S180 one term by term. The ice cap at rest has uniform $\rho_v$ and $T_K$, so $\mathbf J=0$ whatever $a_s(\phi_w)$ is. The static angle is therefore the S180 angle (L3: mesh band about $3^\circ$ at 20 and 160 degrees; $\epsilon_d$ at most $0.042^\circ$). While the line moves, instantaneous wall relaxation (S6) holds the microscopic angle at the static one (sibley_2013_331a-c023).

$$
\partial_t\phi=0:\ S_gf'(\phi)-S_g\lambda_cg'U_s-F_{wet}(\phi)-\nabla\cdot(S_gW^2\nabla\phi+\mathbf K_\phi)=0\ (\text{S180, unchanged})
$$

*Uses:* S6, S7, S11. *Operation:* set $\partial_t=0$ in the system; comparison with the S180 static equations. *Checked by:* none (Structural argument: the static phi equation contains neither w nor phi_w. A 2D test of the cap angle and of a moving cap is needed (see questions).)

### S14. (c) Bounds

The continuous $\phi$ equation is S180's, apart from the positive factor $w$, so the S174 S10 maximum principle still gives $0\le\phi\le1$. The discrete overshoot near the grain (brief 12.3, about 1%) came from the lagging band ($w=S_g$, term $\mathbf K_\phi$ pulling the pore controls). With $m_b=1000$ it is at most $4\times10^{-5}$. On 1D normal slices through contact lines ($\theta$ from 20 to 160 degrees, grain controls from the steady extension), $\phi_w$ never leaves $[0,1]$. The output fractions are clipped to $[0,S_g]$.

$$
0\le\phi\le1,\ \max_j\phi_j-1\le4\times10^{-5},\ \max S_g\,\mathrm{dist}(\phi_w,[0,1])=0,\ \max S_g|\phi_w-\phi|=3.3\times10^{-2}
$$

*Uses:* S4, S8, S11. *Operation:* maximum principle; 1D evaluation of $\phi_w$ on tanh contact-line profiles. *Checked by:* `check_s11` in `scratch/check.py`: contact-line normal slices, theta 20..160: max S_g * dist(phi_w, [0,1]) = 0.000e+00 ; max S_g |phi_w - phi| = 3.303e-02 (controls bound from check_s7: max 1.00004)

### S15. (d) Output water equals stored water

to_contract gives $I_c=S_g\min(\max(\phi_w,0),1)$ and $G_c=S_g-I_c$. These are the same $\phi_w$ as in $m_t$ and $e_t$, so for $\phi_w\in[0,1]$ the only differences are the S180 L1 floors, with $\phi$ replaced by $\phi_w$. In S180 the mismatch came from the clip acting on the overshoot (term: $\min(\max(\phi,0),1)$ in to_contract against $\phi$ in $m_t$). With S14 it is gone up to $\rho_iS_g\,\mathrm{dist}(\phi_w,[0,1])\le\rho_i\cdot4\times10^{-5}$ during the first steps.

$$
m_t-m_{out}=\rho_v\big[\delta_aS_g\phi_w+\epsilon_c(1-S_g)\big],\qquad e_t-e_{out}=L_{sub}\rho_v\big[\delta_aS_g\phi_w+\epsilon_c(1-S_g)\big]
$$

*Uses:* S4, S14. *Operation:* algebraic identity with the clip inactive. *Checked by:* `check_s15` in `scratch/check.py`: m_t - m_out = rho_v*(S_g*delta_a*phi_w - S_g*epsilon_c + epsilon_c) ; e_t - e_out = L_sub*rho_v*(S_g*delta_a*phi_w - S_g*epsilon_c + epsilon_c)

### S16. Units

$\phi_w$ is dimensionless: $(\mathrm m^{-1}\cdot\mathrm m^{-1})/\mathrm m^{-2}$. The new storage term $\rho_iS_g\partial_t\phi_w$ has the units of $A_v\partial_t\rho_v$, and $L_{sub}$ times it is in W m$^{-3}$. $w$ and $S_g^{m_b}$ are dimensionless. The fluxes are those of S180.

$$
[\phi_w]=1,\ [\rho_iS_g\partial_t\phi_w]=[A_v\partial_t\rho_v]=\mathrm{kg\,m^{-3}s^{-1}},\ [L_{sub}\rho_iS_g\partial_t\phi_w]=\mathrm{W\,m^{-3}}
$$

*Uses:* S2, S4, S6. *Operation:* pint evaluation of each new term. *Checked by:* `check_s12` in `scratch/check.py`: [(1-S_g) grad P_m . grad phi / N_g] = dimensionless ; [rho_i S_g d_t phi_w] = kilogram / meter ** 3 / second ; [A_v d_t rho_v] = kilogram / meter ** 3 / second ; [L_sub rho_i S_g d_t phi_w] watt / meter ** 3

### S17. The changed system

The S180 model with exactly two changes: $\phi_w$ (S2) in every stored and counted quantity (S4, S15), and $w=\delta_w+(1-\delta_w)S_g^{m_b}$ (S6). from_contract stays local, and the one-time initialization of S174 S13 is removed. $\mathbf J_c$ and $\epsilon_c$ are unchanged, so the grain vapor leak stays S177 L2 ($r_b=1.8\times10^{-3}$ for a 5 $\mu$m grain in 90 $\mu$m).

$$
\partial_t[\rho_iS_g\phi_w+\rho_vA_v]+\nabla\cdot(S_g\mathbf J+\mathbf J_c)=0,\ \ w\tau_\phi(\partial_t\phi+G_{lim})+S_gf'-S_g\lambda_cg'U_s-F_{wet}-\nabla\cdot(S_gW^2\nabla\phi+\mathbf K_\phi)=0
$$

*Uses:* S4, S6, S15. *Operation:* assembly of S2, S4, S6 into the S180 system. *Checked by:* none (scratch/result.py parses the five-component result; with S_g = 1 the first two components reduce to phi_w - phi and w_wt - 1.)

## Result

$$
\phi_w=\phi+\frac{(1-S_g)\,\nabla P_m\cdot\nabla\phi}{N_g},\quad w=\delta_w+(1-\delta_w)S_g^{m_b},\quad \partial_t\big[\rho_iS_g\phi_w+\rho_vA_v(\phi_w)\big]+\nabla\cdot(S_g\mathbf J+\mathbf J_c)=0,\quad \partial_t\big[C_v(\phi_w)(T_K-T_0)+L_{sub}\rho_vA_v(\phi_w)\big]-\nabla\cdot\big(k_v(\phi_w)\nabla T_K-L_{sub}(S_g\mathbf J+\mathbf J_c)\big)=0,\quad w\tau_\phi(\partial_t\phi+G_{lim})+S_gf'(\phi)-S_g\lambda_cg'(\phi)U_s-F_{wet}(\phi)-\nabla\cdot(S_gW^2\nabla\phi+\mathbf K_\phi)=0
$$

Graded SymPy form:

```
(phi_w(x, y, z, t) - (phi(x, y, z, t) + (1 - S_g(x, y, z))*(Derivative(pore_mask(x, y, z), x)*Derivative(phi(x, y, z, t), x) + Derivative(pore_mask(x, y, z), y)*Derivative(phi(x, y, z, t), y) + Derivative(pore_mask(x, y, z), z)*Derivative(phi(x, y, z, t), z))/N_g(x, y, z)), w_wt(x, y, z) - (delta_w + (1 - delta_w)*S_g(x, y, z)**m_b), Derivative(rho_i*S_g(x, y, z)*phi_w(x, y, z, t) + rho_v(x, y, z, t)*A_v(x, y, z, t), t) + Derivative((S_g(x, y, z)*J_x(x, y, z, t) + Jc_x(x, y, z, t)), x) + Derivative((S_g(x, y, z)*J_y(x, y, z, t) + Jc_y(x, y, z, t)), y) + Derivative((S_g(x, y, z)*J_z(x, y, z, t) + Jc_z(x, y, z, t)), z), Derivative(C_v(x, y, z, t)*(T_K(x, y, z, t) - T_0) + L_sub*rho_v(x, y, z, t)*A_v(x, y, z, t), t) - (Derivative(k_v(x, y, z, t)*Derivative(T_K(x, y, z, t), x) - L_sub*(S_g(x, y, z)*J_x(x, y, z, t) + Jc_x(x, y, z, t)), x) + Derivative(k_v(x, y, z, t)*Derivative(T_K(x, y, z, t), y) - L_sub*(S_g(x, y, z)*J_y(x, y, z, t) + Jc_y(x, y, z, t)), y) + Derivative(k_v(x, y, z, t)*Derivative(T_K(x, y, z, t), z) - L_sub*(S_g(x, y, z)*J_z(x, y, z, t) + Jc_z(x, y, z, t)), z)), w_wt(x, y, z)*tau_phi(x, y, z, t)*(Derivative(phi(x, y, z, t), t) + G_lim(x, y, z, t)) + S_g(x, y, z)*f_dw(x, y, z, t) - S_g(x, y, z)*lam_c(x, y, z, t)*g_tl(x, y, z, t)*U_s(x, y, z, t) - F_wet(x, y, z, t) - (Derivative(S_g(x, y, z)*W**2*Derivative(phi(x, y, z, t), x) + Kphi_x(x, y, z, t), x) + Derivative(S_g(x, y, z)*W**2*Derivative(phi(x, y, z, t), y) + Kphi_y(x, y, z, t), y) + Derivative(S_g(x, y, z)*W**2*Derivative(phi(x, y, z, t), z) + Kphi_z(x, y, z, t), z)))
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Regularization factor $1-p$ in $\phi_w$ (term kept) | Counted band ice depends on the grain controls only through $S_g(1-S_g)(1-p)$, at most $1.3\times10^{-8}$ locally and $8\times10^{-10}h$ per unit wall length for walls at 0 to 45 degrees to the mesh (S5). |
| Start-up transient of the grain extension (term kept) | With $m_b=1000$, band gas is at most $2.3\times10^{-4}$, water exchange at most $2.1\times10^{-4}h$ per unit wall area, and the net change is $8\times10^{-11}h$, in the first few steps only (S8, S9). |
| $\phi_w-\phi$ near contact lines in stored quantities (term kept) | At most $S_g\|\phi_w-\phi\|=3.3\times10^{-2}$, over a region of about $W\times2h$ per contact line. It counts the pore-edge value instead of the mixed band value, with no overshoot of $[0,1]$ (S14). Estimated from 1D normal slices, not from a 2D cap. |
| Tilt and double-well acting on the grain controls in the band (terms kept) | They move only $c$, which no stored quantity sees (S2), so they cost no water. They only shift the steady extension, and the angle at rest is unaffected (S13). |
| Projected vapor flux along the wall normal inside the band while $c$ lags (term kept) | It opens only where $\nabla\phi=(1-c)\mathbf g\ne0$, which lasts a few steps (S8). It connects to no free gas, since $\nabla\phi=0$ and $a_s=\delta_a$ in the ice above. |
| Grain vapor leak through $\epsilon_c$ (term kept, unchanged) | S177 L2: $r_b=1.8\times10^{-3}$ for a 5 $\mu$m grain in series in 90 $\mu$m, and $1.8\times10^{-4}$ for 50 $\mu$m. |

## Questions

- {'to': 'foreman', 'text': 'The exact water and energy rates need $\\partial_t\\phi_w=\\partial_t\\phi+(1-S_g)\\,\\nabla P_m\\cdot\\nabla(\\partial_t\\phi)/N_g$, i.e. the gradient of $\\phi_t$ inside $F_0$ (grad_phi_t_x, grad_phi_t_y, grad_phi_t_z). Brief 7 says $F_0$ may depend on the fields, their time derivatives and gradients. Does the code generator provide the gradient of a time derivative? PetIGA can evaluate it from the same coefficient array. If it cannot, exact conservation with $\\phi_w$ cannot be written in this format, and the format would need extending.'}
- {'to': 'foreman', 'text': 'My evidence for (a) under a moving contact line and for (b) is 1D: a flat front arriving at and leaving the wall, stability at 20 to 160 degrees, and an argument that the static equation is the S180 one. The brief 8 wetting tests (cap angle, growing and shrinking cap on a grain) should be run on the regenerated model before it is accepted.'}
- {'to': 'foreman', 'text': 'I tried $\\phi_w$ inside the double-well and wetting terms too (S7). It produced a spurious state at 160 degrees, so I kept $\\phi$ there. This finding should stay with the model, so a later round does not reintroduce it.'}
- {'to': 'foreman', 'text': 'The work order mentions a chosen approach (*choice.json), but no such file was in inputs/. I used S180 (with S174, S177 and S179) as the definition of the approach, as S180 did.'}

