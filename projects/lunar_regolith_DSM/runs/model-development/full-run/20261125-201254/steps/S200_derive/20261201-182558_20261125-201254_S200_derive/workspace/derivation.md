# 20261125-201254_S200_derive

Run `20261201-182558_20261125-201254_S200_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Retry of S199 with one change: S199 failed only because result_expr exceeded 6000 characters. Declare named intermediate quantities in symbols, each short and with units (grain-side ice extension, counted ice, stored water, stored energy, each flux), and write result_expr only in those names, well under 6000 characters. Keep check.py self-contained (stdlib, numpy, scipy, sympy) and declare every vector component. Same goals as S198/S199 (this confirms S199.Q1, S198.Q4). Start from S180 (with S174, S177, S179) and use the claims of S195, S196 and S197. Derive how the ice field is defined in the grains and the grain-surface band, through from_contract or the equations. Prefer no initialization. Away from grains, leave the equations unchanged. Keep vapor flux through grains negligible. Show: (a) no gas at a contact is an exact, stable solution at 20-160 degrees, at rest and with a moving contact line; (b) the angle is kept; (c) the ice field stays in bounds; (d) output water equals stored water. Conserve water and energy exactly with the allowed dependencies only (no gradient of a time derivative). Your counted-ice field with an algebraic equation is acceptable; state that it is an index-1 constraint. Keep the ice field itself in the double-well and wetting terms (S198.Q3). Say whether the S180 band change is gone; if not, derive a bound for oblique walls. Restate the open items of S199.Q3-Q5 as questions.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\phi$ | ice phase field (S180 field): 1 in ice, 0 in gas; in the band and grains it is defined by the quasi-static band equation (S6), not by data | 1 | 0.5 | introduced |
| $q_c$ | counted ice: ice volume per total volume, a new unknown field fixed by the algebraic index-1 constraint q_c = S_g phi; it carries the stored ice and is the output ice fraction | 1 | 0.5 | introduced |
| $\rho_v$ | vapor density per unit gas volume (S180 field) | $\mathrm{kg\,m^{-3}}$ | 1.8e-06 | introduced |
| $T_K$ | temperature in kelvin (S180 field) | $\mathrm{K}$ | 200 | introduced |
| $P_m$ | geometry input: 1 in pore, 0 in grain; p=2 B-spline from control values in {0,1} | 1 | 1 | introduced |
| $S_g$ | clamped pore indicator Min(Max(pore_mask,0),1) (S180) | 1 | 1 | introduced |
| $w_b$ | phi relaxation weight: 1 at S_g = 1, delta_w wherever S_g <= 1 - delta_w; replaces the S180 w_wt and makes the band and grain phi quasi-static | 1 | 1 | introduced |
| $N_g$ | \|grad P_m\|^2 + delta_a^2/W^2 (S179 S6) | $\mathrm{m^{-2}}$ | 4.5e+13 | introduced |
| $P_n$ | normal projection coefficient (grad P_m . grad phi)/N_g, so that P grad phi = grad P_m P_n | 1 | 1 | introduced |
| $K_{\phi,x}$ | x component of the grain-side ice extension flux K_g grad phi (S174 S5, S179 S7), written with P_n | $\mathrm{m}$ | 1e-07 | introduced |
| $K_{\phi,y}$ | y component of the grain-side ice extension flux | $\mathrm{m}$ | 1e-07 | introduced |
| $K_{\phi,z}$ | z component of the grain-side ice extension flux | $\mathrm{m}$ | 1e-07 | introduced |
| $\tau_\phi$ | phase-field relaxation time tau_S041/Q_s(s_bar) (S180 function, unchanged), as a field of (x,y,z,t) | $\mathrm{s}$ | 100 | introduced |
| $G_{lim}$ | growth limiter (S180 function, unchanged) | $\mathrm{s^{-1}}$ | 0 | introduced |
| $f'$ | double-well derivative 2 phi(1-phi)(1-2phi) (S180), of the ice field phi itself | 1 | 0.1 | introduced |
| $g'$ | tilt derivative c_g phi^2(1-phi)^2 (S180) | 1 | 1 | introduced |
| $\lambda_c$ | coupling constant sqrt(2) W/(6 d_0(T_K)) (S180) | 1 | 27 | introduced |
| $U_s$ | supersaturation rho_v/rho_vs(T_K) - 1 (S180) | 1 | 0.001 | introduced |
| $F_{wet}$ | wetting term sqrt(2) W cos(theta) phi(1-phi) sqrt(\|grad P_m\|^2 + S_g^2 delta_a^2/W^2) (S180, unchanged, in phi itself) | 1 | 0.1 | introduced |
| $B_c$ | C1 bend of S177 S3, B_c = g_c - (1 - phi); 0 for phi <= 1 + delta_a/4 | 1 | 0 | introduced |
| $B_c'$ | d B_c/d phi; 0 for phi <= 1 + delta_a/4 | 1 | 0 | introduced |
| $A_v$ | vapor storage weight S_g - (1-delta_a)(q_c - S_g B_c); equals S_g a_s when q_c = S_g phi; 0 in grains (no grain vapor storage) | 1 | 0.5 | introduced |
| $C_v$ | volumetric heat capacity c_i rho_i q_c + C_g (S_g - q_c) + c_r rho_r (1 - S_g) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.8e+06 | introduced |
| $k_v$ | thermal conductivity k_i q_c + k_a (S_g - q_c) + k_r (1 - S_g) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1 | introduced |
| $m_t$ | stored water per unit volume rho_i q_c + rho_v A_v | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $e_t$ | stored energy per unit volume C_v (T_K - T_0) + L_sub rho_v A_v | $\mathrm{J\,m^{-3}}$ | 1e+03 | introduced |
| $J_x$ | x component of the S180 pore water flux per gas-weighted area -D_v(a_s grad(rho_v T_K) + (1-a_s) grad phi G_n)/T_K (unchanged); J_y, J_z likewise | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-09 | introduced |
| $J_y$ | y component of the S180 pore water flux (unchanged) | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-09 | introduced |
| $J_z$ | z component of the S180 pore water flux (unchanged) | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-09 | introduced |
| $J_{c,x}$ | x component of the S180 grain vapor flux -eps_c (1-S_g) D_v d_x(rho_v T_K)/T_K (unchanged) | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-13 | introduced |
| $J_{c,y}$ | y component of the S180 grain vapor flux (unchanged) | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-13 | introduced |
| $J_{c,z}$ | z component of the S180 grain vapor flux (unchanged) | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-13 | introduced |
| $J_{w,x}$ | x component of the physical water flux S_g J + J_c | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-09 | introduced |
| $J_{w,y}$ | y component of the physical water flux | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-09 | introduced |
| $J_{w,z}$ | z component of the physical water flux | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-09 | introduced |
| $J_{e,x}$ | x component of the physical energy flux -k_v d_x T_K + L_sub Jw_x | $\mathrm{W\,m^{-2}}$ | 1e+03 | introduced |
| $J_{e,y}$ | y component of the physical energy flux | $\mathrm{W\,m^{-2}}$ | 1e+03 | introduced |
| $J_{e,z}$ | z component of the physical energy flux | $\mathrm{W\,m^{-2}}$ | 1e+03 | introduced |
| $W$ | ice-gas interface width, the resolution length (S180), W = h_m | $\mathrm{m}$ | 1.5e-07 | introduced |
| $\delta_w$ | relaxation-weight floor 1e-6 (S087) | 1 | 1e-06 | introduced |
| $\delta_a$ | gas-factor floor and projector regularization 1e-5 (S087) | 1 | 1e-05 | introduced |
| $\epsilon_d$ | isotropic grain-side stiffness ratio 2.5e-4 (S174) | 1 | 0.00025 | introduced |
| $\epsilon_c$ | grain vapor conductance weight 1e-4 (S177); now used for conductance only | 1 | 0.0001 | introduced |
| $\rho_i$ | ice density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $L_{sub}$ | latent heat of sublimation (parameters.json) | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $c_i$ | specific heat of ice (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 1.96e+03 | introduced |
| $C_g$ | volumetric heat capacity of pore air at T_0 (S180) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.8e+03 | introduced |
| $c_r$ | grain specific heat (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 840 | introduced |
| $\rho_r$ | grain density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 2.9e+03 | introduced |
| $k_i$ | ice conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 2.29 | introduced |
| $k_a$ | air conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 0.02 | introduced |
| $k_r$ | grain conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.7 | introduced |
| $T_0$ | run temperature in kelvin, energy reference (S180) | $\mathrm{K}$ | 200 | introduced |
| $I_c$ | contract ice volume fraction (input data), per control I_{c,j} | 1 | 0.5 | introduced |
| $P_j$ | control value of pore_mask at control j, in {0,1} | 1 | 1 | introduced |
| $N_j$ | quadratic B-spline basis function of control j | 1 | 0.5 | introduced |
| $c$ | value of the phi grain controls next to the wall | 1 | 0 | introduced |
| $h$ | mesh spacing, h = h_m = W | $\mathrm{m}$ | 1.5e-07 | introduced |
| $\mu_{min}$ | lowest decay rate of a perturbation of the wall state | $\mathrm{s^{-1}}$ | 0.02 | introduced |
| $V$ | linearized local coefficient across the wall, 2 S_g +- sqrt(2) W cos(theta)\|grad P_m\|_reg | 1 | 1 | introduced |
| $u$ | perturbation of phi about the wall state (1 - phi or phi) | 1 | 0.01 | introduced |
| $\Delta t$ | time step | $\mathrm{s}$ | 100 | introduced |
| $D_1$ | water drawn by the first time step per unit wall area, int (q_c^1 - q_c^0) dn | $\mathrm{m}$ | 3e-11 | introduced |
| $m_{out}$ | water counted through the outputs rho_i f_ice + rho_v f_gas | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $f_{ice}$ | output ice fraction, = q_c | 1 | 0.5 | introduced |
| $f_{gas}$ | output gas fraction, = S_g - q_c | 1 | 0.5 | introduced |
| $A_b(\alpha)$ | band integral int S_g(1-S_g) dA per unit wall length (2D) for a staircase wall at angle alpha to the mesh | $\mathrm{m}$ | 4e-08 | introduced |
| $\cos\theta$ | cosine of the Young contact angle (run condition) | 1 | 0 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; the temperature range and conditions of the brief (given).
- **A2.** A2: As in S180 L4, $P_m$ is the $p=2$ B-spline of control values $P_j\in\{0,1\}$. The gridded contract ice fraction is used the same way, as control values $I_{c,j}$ with $0\le I_{c,j}\le P_j$ (setups give 0 at grain nodes).
- **A3.** A3: The numerical checks (S8 to S12) are 1D Galerkin computations with quadratic B-splines across a flat wall: $h=W$, $U_s=0$, $\epsilon_d=2.5\times10^{-4}$, $\delta_w=10^{-6}$, $\delta_a=10^{-5}$, and backward Euler with Newton. A moving contact line is represented locally by the switched-state tests of S10; no 2D contact-line run was made.
- **A4.** A4: The design choices made here are the counted-ice field $q_c$, the band weight $w_b$, and the removal of grain vapor storage. Everything else is S180 unchanged, including $\phi$ in $f'$, $g'$ and $F_{wet}$ (S198.Q3).

## Derivation

### S1. Why S180 needs a grain extension that counts

In S180 the stored ice is $S_g\phi$. Under pore ice, partition of unity gives $\phi_h=S_g+c(1-S_g)$ in the band, where $c$ is the value of the grain controls. A local from_contract can only give $c=0$ (S174 S3). The stored ice then falls short of $S_g$ by $S_g(1-S_g)(1-c)$, so the extension has to draw that ice from somewhere: by the one-time initialization (the S180 band change) or from the vapor (the bubbles of brief 14.1).

$$
S_g\phi_h=S_g^2+cS_g(1-S_g),\qquad S_g-S_g\phi_h=S_g(1-S_g)(1-c)
$$

*Uses:* given. *Operation:* partition of unity of the $p=2$ basis; subtraction. *Checked by:* `check_s1` in `scratch/check.py`: S180 stored ice under pore ice with grain controls c: -S**2*c + S**2 + S*c ; deficit S_g - stored: S*(S - 1)*(c - 1) ; at c=0: -S*(S - 1)

### S2. Counted ice as an index-1 algebraic field

I add the unknown $q_c$, the counted ice per total volume, and fix it by an algebraic equation with no time derivative. Its derivative with respect to $q_c$ is 1, so $q_c$ is uniquely fixed by $\phi$: an index-1 constraint. In Galerkin form, $q_c$ is the $L^2$ projection of $S_g\phi$, and the mass matrix is nonsingular. Its only role at $t=0$ is that its value comes from the data, not from $\phi$.

$$
R_q=q_c-S_g\phi=0,\qquad \frac{\partial R_q}{\partial q_c}=1,\quad \frac{\partial R_q}{\partial(\partial_tq_c)}=0
$$

*Uses:* S1. *Operation:* definition; derivative of the residual with respect to $q_c$. *Checked by:* `check_s2` in `scratch/check.py`: dR_q/dq = 1 ; dR_q/dq_t = 0 (no time derivative) ; solved q = [S*phi]

### S3. Contract maps without initialization

from_contract sets $q_c=\min(\max(I_c,0),1)$, and $\phi$ keeps the local S180 map, which now serves only as the initial guess in the band. to_contract gives $f_{ice}=q_c$ and $f_{gas}=S_g-q_c$. With data used as control values like $P_m$ (A2), $0\le I_{c,j}\le P_j$ gives $0\le q_c\le S_g$, and full ice ($I_{c,j}=P_j$) gives $q_c=S_g$ exactly. So the conversion produces no gas at a contact, and no initialization step is needed.

$$
q_c^0=\sum_jN_jI_{c,j}\in[0,S_g],\qquad I_{c,j}=P_j\ \Rightarrow\ f_{gas}^0=S_g-q_c^0=0
$$

*Uses:* S2, A2. *Operation:* partition of unity: $q_{c,h}^0=\sum_jN_jI_{c,j}\le\sum_jN_jP_j=S_g$. *Checked by:* `check_s3` in `scratch/check.py`: random admissible data: min q_h^0 = 0.0  max (q_h^0 - S_g) = 0.00e+00 ; full ice (I_j = P_j): max |S_g - q_h^0| = 0.0

### S4. Stored water and energy in terms of q_c

I write the vapor weight, $m_t$, $C_v$ and $k_v$ with $q_c$ in place of $S_g\phi$. I keep the S177 bend through $B_c(\phi)$, which is 0 on the physical branch. With $q_c=S_g\phi$ these equal the S180 forms, and at $S_g=1$ they equal S107. The grain vapor storage $\epsilon_c(1-S_g)$ is removed, so $A_v=0$ in grains; S13 shows why this is allowed. The floor of $A_v$ stays $S_g\delta_a(1+\delta_a)/2$.

$$
A_v=S_g-(1-\delta_a)(q_c-S_gB_c),\ m_t=\rho_iq_c+\rho_vA_v,\ e_t=C_v(T_K-T_0)+L_{sub}\rho_vA_v,\ C_v=c_i\rho_iq_c+C_g(S_g-q_c)+c_r\rho_r(1-S_g)
$$

*Uses:* S2, given. *Operation:* substitution $S_g\phi\to q_c$ in the S180 storages. *Checked by:* `check_s4` in `scratch/check.py`: A_v - a_s(S180) at S_g=1,q=phi: 0 ; m_t - m_t(S180): 0 ; C_v - C_v(S180) with q=S_g phi: 0 ; A_v on physical branch: S + delta_a*q - q ; min A_v/S_g over phi in [0,1.01]: 5.000050e-06 (delta_a(1+delta_a)/2 = 5.00005e-06)

### S5. Exact storage rates and conservation

$F_0$ for water and energy is the chain-rule time derivative of $m_t$ and $e_t$. It contains only $\partial_tq_c$, $\partial_t\phi$ (through $B_c'$), $\partial_t\rho_v$ and $\partial_tT_K$, and no gradient of a time derivative. $F_1$ is minus the physical flux $\mathbf J_w$ or $\mathbf J_e$. In a closed sample the divergence theorem conserves $\int m_t$ and $\int e_t$ exactly.

$$
\partial_tm_t=\rho_i\partial_tq_c+A_v\partial_t\rho_v-(1-\delta_a)\rho_v(\partial_tq_c-S_gB_c'\partial_t\phi),\quad \frac{d}{dt}\int m_t\,dV=-\oint\mathbf J_w\cdot\mathbf n\,dA=0
$$

*Uses:* S4. *Operation:* chain rule; divergence theorem over a closed domain. *Checked by:* `check_s5` in `scratch/check.py`: d m_t/dt - F0_water: 0 ; d e_t/dt - F0_energy: 0 ; B_c, B_c' continuous at v=da/2: 0 0 ; time derivatives in F0: phi_t, q_t, rho_v_t, T_K_t only; F1 contains none ; max |d B_c/dphi| on phi<=1+da/4: 0.0

### S6. Quasi-static band: the ice field in grain and band is set by the equation

I replace $w=\delta_w+(1-\delta_w)S_g$ by $w_b$. It equals 1 at $S_g=1$ and $\delta_w$ wherever $S_g\le1-\delta_w$, which is all of the band except a sliver of $1.4\times10^{-3}h$. The band and grain $\phi$ then relax $1/\delta_w$ times faster than the pore, so they follow the pore-side values. This is the instantaneous wall relaxation of a natural wetting condition (sibley_2013_331a-c023; shahmardi_2021_6c1a-c018 with $\mu_f\to0$), and the field is updated inside the solid too (shahmardi_2021_6c1a-c007). Since $w_b\le w$ pointwise, decay rates can only rise.

$$
w_b=\delta_w+(1-\delta_w)\max\Big(0,1-\frac{1-S_g}{\delta_w}\Big),\quad w_b|_{S_g=1}=1,\quad w_b\le\delta_w+(1-\delta_w)S_g
$$

*Uses:* S3, given. *Operation:* definition; pointwise comparison. *Checked by:* `check_s6` in `scratch/check.py`: w_b(1) = 1.0 ; max(w_b - w_S180) over S_g in [0,1]: 0.0 ; w_b at S_g = 1 - 1e-6: 1e-06 ; at 0.5: 1e-06 ; band sliver with w_b > delta_w, in units of h: sqrt(2 delta_w) = 1.41e-03

### S7. (a) No gas at a contact is an exact solution

$f'$, $g'$ and $F_{wet}$ all carry the factor $\phi(1-\phi)$, and a constant has no flux. So $\phi\equiv1$ in band and grain under pore ice is an exact solution for every $\theta$, and so is $\phi\equiv0$ under gas. Then $q_c=S_g$ and $f_{gas}=0$ exactly. $F_{wet}$ is the derivative of a wall energy with zero slope at both bulk values, the form that excludes a wall film (sibley_2013_331a-c007, c011).

$$
\big(S_gf'-S_g\lambda_cg'U_s-F_{wet}\big)\big|_{\phi\in\{0,1\}}=0,\quad q_c|_{\phi=1}=S_g,\quad f_{gas}=0
$$

*Uses:* S2, S6. *Operation:* substitution $\phi=1$ and $\phi=0$. *Checked by:* `check_s7` in `scratch/check.py`: local terms at phi=1: 0 ; at phi=0: 0 ; q at phi=1: S ; gas S_g - q: 0

### S8. (a) Stable at rest for 20 to 160 degrees

I linearize about the wall states. The operator $-\partial_n(K\partial_n)+V$ is positive definite (S174 S8), and $w_b\le w$ (S6), so the lowest decay rate cannot fall. The 1D $p=2$ Galerkin computation gives at least $2.015/\tau_\phi$ for ice and gas on the wall at every angle; at $160^\circ$ the S180 weight gave $0.886/\tau_\phi$. A single double-well field also cannot hold a metastable film (wang_2010_612c-c011, c012).

$$
w_b\tau_\phi\partial_tu=\partial_n(K\partial_nu)-Vu,\quad \mu_{min}\tau_\phi\ge2.015\ (20^\circ\text{ to }160^\circ,\ \text{ice and gas})
$$

*Uses:* S6, S7, A3. *Operation:* linearization; generalized eigenvalue $A u=\mu w_b\tau_\phi Mu$. *Checked by:* `check_s8` in `scratch/check.py`: lowest decay rate x tau (S180 w ice, w_b ice, w_b gas): 20: 2.0159, 2.0181, 2.0151; 60: 2.0143, 2.018, 2.0172; 90: 2.0, 2.0177, 2.0177; 120: 1.6228, 2.0172, 2.018; 140: 1.2099, 2.0164, 2.018; 160: 0.8858, 2.0151, 2.0181

### S9. First step from raw contract data: the S180 band change is gone

I start from the contract with grain controls of $\phi$ at 0, $q_c^0=P_j$ and no initialization, and take one backward-Euler step. Because $q_c^0$ comes from the data and the band $\phi$ is quasi-static, the water drawn $D_1=\int(q_c^1-q_c^0)dn$ is at most $1.9\times10^{-4}h$ at $\Delta t=0.01\tau_\phi$ and $1.8\times10^{-5}h$ at $\tau_\phi$. S180 needed $7h/30=0.233h$. The local deficit is at most $1.7\times10^{-4}$ and decays as the deep grain extends ($9.4\times10^{-6}$ after 40 steps).

$$
|D_1|\le1.9\times10^{-4}h\ (\Delta t\ge0.01\tau_\phi)\ \ \text{vs}\ \ \int S_g(1-S_g)\,dn=\tfrac{7}{30}h,\qquad \max S_g(1-\phi_h^1)\le1.7\times10^{-4}
$$

*Uses:* S3, S6, A3. *Operation:* 1D Galerkin backward-Euler step; integration over the band. *Checked by:* `check_s9` in `scratch/check.py`: 7/30 reproduced (0.23333) ; dt=0.01: draw -4.6e-05 (20 deg) to -1.9e-04 h (160 deg), S180 weight -0.230 to -0.235 h ; dt=1: -2.6e-06 to -1.8e-05 h, S180 weight -0.057 to -0.226 h ; theta=160: max local deficit 1.7e-04, 5.4e-05, 9.4e-06 after 1, 5, 40 steps

### S10. (a) Moving contact line: no gas behind, no ice left behind

Locally, a contact line passing a wall point switches the pore side under a band that still holds the old phase. Advancing case (pore ice, band gas): over 20 steps the band gas falls to $\le2.5\times10^{-15}h$ at every angle. Receding case (pore gas, band ice): the ice left is $\le1.8\times10^{-5}h$ after one step and $\le2\times10^{-10}h$ after ten. The band lags the pore by its relaxation time, $\delta_w$ times that of S180.

$$
\int S_g(1-\phi_h)\,dn\le2.5\times10^{-15}h\ \text{(advancing)},\qquad \int S_g\phi_h\,dn\le2\times10^{-10}h\ \text{(receding, 10 steps)}
$$

*Uses:* S6, S8, A3. *Operation:* 1D Galerkin backward-Euler steps from switched states. *Checked by:* `check_s10` in `scratch/check.py`: advancing, 20 steps dt=tau: band gas 1.9e-17 to 2.5e-15 h, controls in [0.8076,1.0] (deep grain lagging) ; receding: ice left 1.8e-05 (20 deg) to 2.6e-06 h (160 deg) after 1 step, 2.0e-10 to 1.4e-11 h after 10 steps

### S11. (b) The contact angle is kept

$w_b$ multiplies only $\partial_t\phi$, so the steady band equation, and with it the S135 band integral that gives Young's angle, is that of S180. So the angle error is unchanged: about $3^\circ$ from the mesh band (S164 L3) plus at most $0.042^\circ$ from $\epsilon_d$. Numerically, the steady states for the two weights differ by $2.6\times10^{-9}$. While the contact line moves, the quasi-static band keeps the microscopic angle at its static value (sibley_2013_331a-c023).

$$
\partial_{w}\big(R_\phi|_{\partial_t\phi=0}\big)=0\ \Rightarrow\ \cos\theta_{model}=\cos\theta_{S180}
$$

*Uses:* S6, given. *Operation:* set $\partial_t\phi=0$; numerical steady solve with both weights. *Checked by:* `check_s11` in `scratch/check.py`: steady residual (phi_t = 0) depends on w: False ; steady states from the same guess, max |phi_new - phi_old| controls: 2.6e-09

### S12. (c) The ice field stays in bounds

The S174 S10 maximum principle needs only $w_b\tau_\phi>0$, a positive semidefinite flux tensor and local terms that vanish at $\phi=0,1$, so $0\le\phi\le1$ continues to hold. Then $0\le q_c\le S_g$ and $A_v\ge\delta_aS_g$. In the discrete 1D runs, the controls leave $[0,1]$ by at most $2.0\times10^{-5}$ and $q_{c,h}$ leaves $[0,S_g]$ by at most $2.3\times10^{-5}$; brief 12.3 reported about $10^{-2}$.

$$
0\le\phi\le1\Rightarrow0\le q_c\le S_g,\quad A_v\ge\delta_aS_g;\quad \text{discrete: }|\phi_j-\mathrm{clip}(\phi_j)|\le2.0\times10^{-5}
$$

*Uses:* S6, S7. *Operation:* maximum principle; numerical bounds. *Checked by:* `check_s12` in `scratch/check.py`: over angles, both states, 5 steps dt=0.01 tau: min phi_j -1.99e-05 max phi_j - 1 1.99e-05 min q_h -2.31e-05 max q_h - S_g 2.31e-05

### S13. (d) Output water equals stored water

With $f_{ice}=q_c$ and $f_{gas}=S_g-q_c$, the output-counted and stored water differ only by the S107 gas floor $\delta_a\rho_vq_c$. That is at most $\delta_a\rho_{vs}/\rho_i=5.3\times10^{-11}$ of the ice, and it is 0 in grains. The S180 grain offset is gone because $A_v=0$ there. The grain $\rho_v$ rows are then elliptic (no storage), with conductance $\epsilon_c(1-S_g)D_v>0$, which is also index 1.

$$
m_t-m_{out}=\delta_a\rho_vq_c,\qquad e_t-e_{out}\big|_{lat}=L_{sub}\delta_a\rho_vq_c,\qquad (m_t-m_{out})|_{S_g=0}=0
$$

*Uses:* S3, S4, S5. *Operation:* algebraic identity. *Checked by:* `check_s13` in `scratch/check.py`: m_t - m_out = delta_a*q*rho_v ; latent e_t - e_out = L_sub*delta_a*q*rho_v ; grain (S_g=0, q=0): 0 ; max relative to ice: 5.28e-11

### S14. Bound for oblique walls

The S180 one-time rise was $\int S_g(1-S_g)$ per unit wall area, derived only for a flat wall. Evaluating the tensor $p=2$ indicator for staircase walls at 0 to $45^\circ$, the band integral is at most $0.267h$ (at $30^\circ$). Since this design has no rise, the bound now limits only the S9 transient. Scaling S9 by the 1D ratio $8\times10^{-4}$ gives an estimate of about $2.2\times10^{-4}h$ for oblique walls.

$$
A_b(\alpha)=\frac{1}{\ell_{wall}}\int S_g(1-S_g)\,dA\le0.267h\ \ (0\le\alpha\le45^\circ),\quad A_b(0)=\tfrac{7}{30}h
$$

*Uses:* S9, A2. *Operation:* 2D Gauss quadrature over periodic offsets. *Checked by:* `check_s16` in `scratch/check.py`: (angle, min, max)/h: (0, 0.2333, 0.2333), (10, 0.2487, 0.2551), (20, 0.2615, 0.2645), (30, 0.2635, 0.2664), (45, 0.2535, 0.2583)

### S15. Unchanged away from grains; assembled result

At $S_g=1$: $w_b=1$, $\mathbf K_\phi=0$, $q_c=\phi$, $\mathbf J_c=0$ and $A_v=a_s$, so every equation is the S180/S107 one, up to the substitution $q_c=\phi$. The grain vapor flux keeps $\epsilon_c=10^{-4}$, a leak of $1.8\times10^{-3}$ for a 5 $\mu$m grain in series. The result tuple parses with only declared names, at 2751 characters.

$$
R_\phi|_{S_g=1}=\tau_\phi(\partial_t\phi+G_{lim})+f'-\lambda_cg'U_s-F_{wet}-W^2\nabla^2\phi,\quad R_q|_{S_g=1}=q_c-\phi
$$

*Uses:* S2, S4, S5, S6. *Operation:* substitution $S_g=1$; parse of the result. *Checked by:* `check_result` in `scratch/check.py`: result_expr length: 2751 ; undeclared names: [] ; parsed tuple entries: 22 ; phi residual at S_g=1 minus S107/S180 form: 0 ; q constraint at S_g=1: q_c - phi ; check_s15: r_b 1.797e-03 (5 um), 1.800e-04 (50 um)

### S16. Units of every term

Every term of $R_\phi$ and $R_q$ is dimensionless, and $K_{\phi,i}$ is in m. Every term of the water equation is in kg m$^{-3}$ s$^{-1}$, with flux in kg m$^{-2}$ s$^{-1}$. Every term of the energy equation is in W m$^{-3}$.

$$
[w_b\tau_\phi\partial_t\phi]=[q_c]=1,\ [\rho_i\partial_tq_c]=[\nabla\cdot\mathbf J_w]=\mathrm{kg\,m^{-3}s^{-1}},\ [\partial_te_t]=[\nabla\cdot\mathbf J_e]=\mathrm{W\,m^{-3}}
$$

*Uses:* S4, S5, S6. *Operation:* dimensional evaluation of each term. *Checked by:* `check_s14` in `scratch/check.py`: phi terms: {m^0 kg^0 s^0 K^0} ; water terms: {m^-3 kg^1 s^-1} ; flux: m^-2 kg^1 s^-1 ; energy terms: {m^-1 kg^1 s^-3} (= W m^-3) ; K_phi: m

## Result

$$
\Big(w_b\tau_\phi(\partial_t\phi+G_{lim})+S_gf'-S_g\lambda_cg'U_s-F_{wet}-\nabla\cdot(S_gW^2\nabla\phi+\mathbf K_\phi),\ \ q_c-S_g\phi,\ \ \partial_tm_t+\nabla\cdot\mathbf J_w,\ \ \partial_te_t+\nabla\cdot\mathbf J_e\Big)=0,\ \ w_b=\delta_w+(1-\delta_w)\max\big(0,1-\tfrac{1-S_g}{\delta_w}\big),\ \mathbf K_\phi=W^2(1-S_g)\big[(1-\epsilon_d)\nabla P_m\,P_n+\epsilon_d\nabla\phi\big],\ A_v=S_g-(1-\delta_a)(q_c-S_gB_c),\ m_t=\rho_iq_c+\rho_vA_v,\ e_t=C_v(T_K-T_0)+L_{sub}\rho_vA_v,\ \mathbf J_w=S_g\mathbf J+\mathbf J_c,\ \mathbf J_e=-k_v\nabla T_K+L_{sub}\mathbf J_w
$$

Graded SymPy form:

```
(w_b(x, y, z)*tau_phi(x, y, z, t)*(Derivative(phi(x, y, z, t), t) + G_lim(x, y, z, t)) + S_g(x, y, z)*f_dw(x, y, z, t) - S_g(x, y, z)*lambda_c(x, y, z, t)*g_tl(x, y, z, t)*U_s(x, y, z, t) - F_wet(x, y, z, t) - Derivative(S_g(x, y, z)*W**2*Derivative(phi(x, y, z, t), x) + Kphi_x(x, y, z, t), x) - Derivative(S_g(x, y, z)*W**2*Derivative(phi(x, y, z, t), y) + Kphi_y(x, y, z, t), y) - Derivative(S_g(x, y, z)*W**2*Derivative(phi(x, y, z, t), z) + Kphi_z(x, y, z, t), z), q_c(x, y, z, t) - S_g(x, y, z)*phi(x, y, z, t), Derivative(m_t(x, y, z, t), t) + Derivative(Jw_x(x, y, z, t), x) + Derivative(Jw_y(x, y, z, t), y) + Derivative(Jw_z(x, y, z, t), z), Derivative(e_t(x, y, z, t), t) + Derivative(Je_x(x, y, z, t), x) + Derivative(Je_y(x, y, z, t), y) + Derivative(Je_z(x, y, z, t), z), S_g(x, y, z) - Min(Max(pore_mask(x, y, z), 0), 1), w_b(x, y, z) - (delta_w + (1 - delta_w)*Max(0, 1 - (1 - S_g(x, y, z))/delta_w)), P_n(x, y, z, t) - (Derivative(pore_mask(x, y, z), x)*Derivative(phi(x, y, z, t), x) + Derivative(pore_mask(x, y, z), y)*Derivative(phi(x, y, z, t), y) + Derivative(pore_mask(x, y, z), z)*Derivative(phi(x, y, z, t), z))/N_g(x, y, z), Kphi_x(x, y, z, t) - W**2*(1 - S_g(x, y, z))*((1 - epsilon_d)*Derivative(pore_mask(x, y, z), x)*P_n(x, y, z, t) + epsilon_d*Derivative(phi(x, y, z, t), x)), Kphi_y(x, y, z, t) - W**2*(1 - S_g(x, y, z))*((1 - epsilon_d)*Derivative(pore_mask(x, y, z), y)*P_n(x, y, z, t) + epsilon_d*Derivative(phi(x, y, z, t), y)), Kphi_z(x, y, z, t) - W**2*(1 - S_g(x, y, z))*((1 - epsilon_d)*Derivative(pore_mask(x, y, z), z)*P_n(x, y, z, t) + epsilon_d*Derivative(phi(x, y, z, t), z)), B_c(x, y, z, t) - (Min(Max(phi(x, y, z, t) - 1 - delta_a/4, 0), delta_a/2)**2/delta_a + Max(phi(x, y, z, t) - 1 - 3*delta_a/4, 0)), A_v(x, y, z, t) - (S_g(x, y, z) - (1 - delta_a)*(q_c(x, y, z, t) - S_g(x, y, z)*B_c(x, y, z, t))), C_v(x, y, z, t) - (c_i*rho_i*q_c(x, y, z, t) + C_g*(S_g(x, y, z) - q_c(x, y, z, t)) + c_r*rho_r*(1 - S_g(x, y, z))), k_v(x, y, z, t) - (k_i*q_c(x, y, z, t) + k_a*(S_g(x, y, z) - q_c(x, y, z, t)) + k_r*(1 - S_g(x, y, z))), m_t(x, y, z, t) - (rho_i*q_c(x, y, z, t) + rho_v(x, y, z, t)*A_v(x, y, z, t)), e_t(x, y, z, t) - (C_v(x, y, z, t)*(T_K(x, y, z, t) - T_0) + L_sub*rho_v(x, y, z, t)*A_v(x, y, z, t)), Jw_x(x, y, z, t) - (S_g(x, y, z)*J_x(x, y, z, t) + Jc_x(x, y, z, t)), Jw_y(x, y, z, t) - (S_g(x, y, z)*J_y(x, y, z, t) + Jc_y(x, y, z, t)), Jw_z(x, y, z, t) - (S_g(x, y, z)*J_z(x, y, z, t) + Jc_z(x, y, z, t)), Je_x(x, y, z, t) - (-k_v(x, y, z, t)*Derivative(T_K(x, y, z, t), x) + L_sub*Jw_x(x, y, z, t)), Je_y(x, y, z, t) - (-k_v(x, y, z, t)*Derivative(T_K(x, y, z, t), y) + L_sub*Jw_y(x, y, z, t)), Je_z(x, y, z, t) - (-k_v(x, y, z, t)*Derivative(T_K(x, y, z, t), z) + L_sub*Jw_z(x, y, z, t)))
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| First-step water exchange of the band (term kept; no initialization) | $\|D_1\|\le1.9\times10^{-4}h$ per unit wall area at $\Delta t=0.01\tau_\phi$ and $1.8\times10^{-5}h$ at $\tau_\phi$, which is $8\times10^{-4}$ of the S180 band change $7h/30$. The local deficit is at most $1.7\times10^{-4}$ and decays as the grain extends. Estimated at most $2.2\times10^{-4}h$ on oblique walls (S14). |
| Grain vapor leak through $\mathbf J_c$ (term kept) | With $\epsilon_c=10^{-4}$: $r_b=1.8\times10^{-3}$ for a 5 $\mu$m grain in series in 90 $\mu$m, and $1.8\times10^{-4}$ for 50 $\mu$m, at every temperature (S177). |
| Output-counted versus stored water and energy (term kept) | Exactly $\delta_a\rho_vq_c$ (times $L_{sub}$), the S107 gas floor. It is at most $5.3\times10^{-11}$ of the ice and 0 in grains. |
| Lag of the band behind a moving contact line (term kept) | The band relaxes on $\delta_w$ times the S180 band time. The lag distance is estimated at $O(\delta_w)=10^{-6}$ of the S180 lag; numerically, ice left after a receding passage is $\le2\times10^{-10}h$ after 10 steps. |
| Discrete overshoot of controls and of the $L^2$ projection $q_{c,h}$ | At most $2.0\times10^{-5}$ ($\phi$) and $2.3\times10^{-5}$ ($q_c$) in the 1D runs. The continuous equations satisfy the bounds exactly (S12). |
| Time-discrete conservation error of the chain-rule $F_0$ | As in S177 S15: $(1-\delta_a)\Delta q_c\Delta\rho_v$ per backward-Euler step, at most $5.3\times10^{-6}$ of the ice change per step and $O(\Delta t)$; zero for the continuous equations. |
| Contact-angle shift from $\epsilon_d$ (term kept) | At most $0.042^\circ$ (S174 S15), unchanged, since the steady band equation is unchanged (S11). |

## Questions

- {'to': 'foreman', 'text': 'The S198 and S199 answers were not in my inputs, so I cannot restate S199.Q3 to Q5 word for word. Please pass them. From the work order I understand the open items to be: (Q3) the index-1 status of the counted-ice constraint, answered here in S2; (Q4) whether the S180 band change is gone, answered in S9 and S14; and (Q5) how from_contract treats grain points, answered in S3. If S199.Q3 to Q5 say something else, those items are still open.'}
- {'to': 'foreman', 'text': 'S3 assumes the harness uses the gridded ice fraction as control values, the same way it uses pore_mask (S180 L4). If it instead interpolates or projects the nodal values, $q_c^0$ under full ice differs from $S_g$ by the interpolation error of the band, and a thin gas layer is counted at $t=0$. Which convention does the harness use?'}
- {'to': 'foreman', 'text': 'The model-file step needs these edits: a new field q_c (bounds [0,1], with the algebraic equation $F_0=q_c-S_g\\phi$, $F_1=0$); w_wt replaced by $w_b$; $A_v$, $m_t$, $e_t$, $C_v$ and $k_v$ written in q_c, with dm_dt and de_dt from S5; grain vapor storage $\\epsilon_c(1-S_g)$ removed from $A_v$, with $\\mathbf J_c$ kept; from_contract q_c = Min(Max(ice_fraction,0),1); to_contract ice_fraction = q_c and gas_fraction = S_g - q_c; the one-time initialization deleted. Should a later step write it?'}
- {'to': 'foreman', 'text': 'My moving-contact-line evidence is 1D (switched states across a flat wall). The locked wetting tests (a growing and a shrinking cap) are the real check of (a) and (b) for a moving contact line. Should they run on this design before any further repair?'}
- {'to': 'foreman', 'text': 'The first-step band exchange is largest at small time steps ($1.9\\times10^{-4}h$ at $\\Delta t=0.01\\tau_\\phi$). At $-80\\,^\\circ$C that is about $2.6\\times10^{-8}$ kg per m$^2$ of wall, more than the vapor in a 90 $\\mu$m pore column, and it returns to the band as the grain extends. Is this transient acceptable, or should the first step be at least $\\tau_\\phi$?'}

