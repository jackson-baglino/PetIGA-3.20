# 20261125-201254_S199_derive

Run `20261201-181316_20261125-201254_S199_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Retry of S198 with the same physics goals (a)-(d) and the same scope. S198 failed only in packaging: (1) Declare in symbols every name you use, including every vector component (J_x, J_y, J_z, Jc_x, Jc_y, Jc_z, Kphi_x, Kphi_y, Kphi_z and any others). (2) check.py must be self-contained: put every helper, including the 1D simulation now in sim1d, inside check.py itself. Import only the standard library, numpy, scipy and sympy, and make every check function rerun on its own. (3) Settle S198.Q1: the format (brief 7) lists the fields, their time derivatives and their gradients as allowed in F0. It does not plainly list the gradient of a time derivative, so do not rely on it. Choose a formulation in which water and energy are conserved exactly using only the allowed dependencies, for example by carrying the stored ice in its own form or by moving that term into a flux. If exact conservation cannot be had without it, state this plainly, with the term that needs it. Keep phi, not phi_w, in the double-well and wetting terms (your S198 finding at 160 degrees, S198.Q3). Keep the equations unchanged away from grains. Then either state that the S180 band change is gone, or bound it for walls oblique to the mesh.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\phi(x,y,z,t)$ | ice phase field (S180 field), 1 in ice, 0 in gas; extended into grains along the wall normal | 1 | 0.5 | introduced |
| $\psi(x,y,z,t)$ | NEW field: stored ice volume per unit total volume, carried in its own form; set by the algebraic equation R_psi = 0 | 1 | 0.5 | introduced |
| $\rho_v(x,y,z,t)$ | vapor density per unit gas volume (S180 field) | $\mathrm{kg\,m^{-3}}$ | 1e-06 | introduced |
| $T_K(x,y,z,t)$ | temperature in kelvin (S180 field) | $\mathrm{K}$ | 200 | introduced |
| $P_m(x,y,z)$ | geometry input, 1 in pore and 0 in grain (quadratic B-spline from control values in {0,1}) | 1 | 1 | introduced |
| $S_g$ | clamped pore indicator Min(Max(pore_mask,0),1), written S_g(pore_mask) | 1 | 1 | introduced |
| $w$ | phi relaxation weight delta_w + (1-delta_w) S_g (S180), written w_wt(pore_mask) | 1 | 1 | introduced |
| $\tau_\phi$ | phase-field relaxation time tau_S041/Q_s (S180), function of T_K and rho_v | $\mathrm{s}$ | 100 | introduced |
| $G_{lim}$ | growth limiter of S180, function of T_K, rho_v and phi_t | $\mathrm{s^{-1}}$ | 0 | introduced |
| $f'(\phi)$ | double-well derivative 2 phi (1-phi)(1-2 phi) (S180), in phi not phi_w | 1 | 0.1 | introduced |
| $g'(\phi)$ | tilt derivative c_g phi^2 (1-phi)^2 (S180) | 1 | 1 | introduced |
| $\lambda_c$ | coupling constant sqrt(2) W/(6 d_0) (S180), function of T_K | 1 | 35 | introduced |
| $U_s$ | supersaturation rho_v/rho_vs - 1 (S180) | 1 | 0.001 | introduced |
| $\cos\theta$ | cosine of the Young contact angle (run condition) | 1 | 0 | introduced |
| $W$ | ice-gas interface width, the only resolution length (S180; W = h_m) | $\mathrm{m}$ | 1.5e-07 | introduced |
| $\delta_a$ | gas-share floor and projector regularization, 1e-5 (S087) | 1 | 1e-05 | introduced |
| $\epsilon_d$ | isotropic grain-side stiffness ratio, 2.5e-4 (S174) | 1 | 0.00025 | introduced |
| $\epsilon_c$ | grain-gas weight for vapor storage and conductance, 1e-4 (S177) | 1 | 0.0001 | introduced |
| $\rho_i$ | ice density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $L_{sub}$ | latent heat of sublimation (parameters.json) | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $k_i$ | ice conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 2.29 | introduced |
| $k_a$ | air conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 0.02 | introduced |
| $k_r$ | grain conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.7 | introduced |
| $c_i$ | ice specific heat (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 1.96e+03 | introduced |
| $C_g$ | volumetric heat capacity of pore air at T_0 (S180) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.8e+03 | introduced |
| $c_r$ | grain specific heat (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 840 | introduced |
| $\rho_r$ | grain density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 2.9e+03 | introduced |
| $T_0$ | run temperature in kelvin, energy reference (S180) | $\mathrm{K}$ | 200 | introduced |
| $G_s(\psi,S_g)$ | NEW gas share of a control volume: S_g - psi + Min(Max(v,0),delta_a/2)^2/delta_a + Max(v - delta_a/2,0) with v = psi - S_g - delta_a/4; equals S180 g_c(phi) at S_g = 1, psi = phi | 1 | 0.5 | introduced |
| $G_s'$ | NEW dG_s/dpsi = -1 + Min(Max(v,0),delta_a/2)/(delta_a/2) | 1 | -1 | introduced |
| $a_s(\phi)$ | gas share delta_a + (1-delta_a) g_c(phi) used in the pore vapor flux J (S180, unchanged) | 1 | 0.5 | introduced |
| $D_v(T_K)$ | vapor diffusivity in air at 1 atm (S180 law) | $\mathrm{m^{2}\,s^{-1}}$ | 1.2e-05 | introduced |
| $\phi_w$ | pore-side value of phi: phi + (1-S_g)(grad P_m . grad phi)/N_g (S198) | 1 | 1 | introduced |
| $N_g$ | \|grad P_m\|^2 + delta_a^2/W^2 (S179) | $\mathrm{m^{-2}}$ | 4.4e+13 | introduced |
| $N_{pr}$ | \|grad phi\|^2 + delta_a^2/W^2 (S087) | $\mathrm{m^{-2}}$ | 4.4e+13 | introduced |
| $G_n$ | projected gradient (grad phi . grad(rho_v T_K))/N_pr (S180) | $\mathrm{K\,kg\,m^{-3}}$ | 1e-07 | introduced |
| $A_v$ | vapor storage weight S_g delta_a + (1-delta_a) G_s + eps_c (1-S_g) | 1 | 0.5 | introduced |
| $m_t$ | stored water per unit volume rho_i psi + rho_v A_v | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $e_t$ | stored energy per unit volume C_v (T_K - T_0) + L_sub rho_v A_v | $\mathrm{J\,m^{-3}}$ | 1e+03 | introduced |
| $C_v$ | volumetric heat capacity c_i rho_i psi + C_g (S_g - psi) + c_r rho_r (1 - S_g) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 2e+06 | introduced |
| $k_v$ | conductivity k_i psi + k_a (S_g - psi) + k_r (1 - S_g) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1 | introduced |
| $\mathbf J$ | pore water flux per gas-weighted area, -D_v (a_s grad(rho_v T_K) + (1-a_s) grad(phi) G_n)/T_K (S180, unchanged) | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-09 | introduced |
| $J_x$ | x component of J | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-09 | introduced |
| $J_y$ | y component of J | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-09 | introduced |
| $J_z$ | z component of J | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-09 | introduced |
| $\mathbf J_c$ | grain vapor flux -eps_c (1-S_g) D_v grad(rho_v T_K)/T_K (S180, unchanged) | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-13 | introduced |
| $J_{c,x}$ | x component of J_c | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-13 | introduced |
| $J_{c,y}$ | y component of J_c | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-13 | introduced |
| $J_{c,z}$ | z component of J_c | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-13 | introduced |
| $\mathbf K_\phi$ | grain-side phi flux W^2 (1-S_g)[P + epsilon_d (I - P)] grad phi (S180, unchanged) | $\mathrm{m}$ | 1e-07 | introduced |
| $K_{\phi,x}$ | x component of Kphi | $\mathrm{m}$ | 1e-07 | introduced |
| $K_{\phi,y}$ | y component of Kphi | $\mathrm{m}$ | 1e-07 | introduced |
| $K_{\phi,z}$ | z component of Kphi | $\mathrm{m}$ | 1e-07 | introduced |
| $F_{wet}$ | wetting term sqrt(2) W cos(theta) phi (1-phi) sqrt(\|grad P_m\|^2 + S_g^2 delta_a^2/W^2) (S180, in phi) | 1 | 0.1 | introduced |
| $R_\phi$ | residual of the phi equation | 1 | 0 | introduced |
| $R_\psi$ | residual of the stored-ice equation | 1 | 0 | introduced |
| $R_m$ | residual of the water equation | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 0 | introduced |
| $R_e$ | residual of the energy equation | $\mathrm{W\,m^{-3}}$ | 0 | introduced |
| $I_h$ | contract ice volume fraction (data) interpolated with the field basis | 1 | 0.5 | introduced |
| $\phi_0$ | phi after the one-time grain extension (S174 S13) | 1 | 1 | introduced |
| $d$ | uniform grain-side deficit 1 - c of an incompletely extended phi | 1 | 0.5 | introduced |
| $h$ | mesh spacing (h = W = h_m) | $\mathrm{m}$ | 1.5e-07 | introduced |
| $\alpha$ | angle of a straight wall to the mesh axes in the 2D tests | 1 | 0.785 | introduced |
| $\Delta_b$ | one-time change of counted ice at the initialization, int (psi_0 - I_h) dA in 2D | $\mathrm{m^{2}}$ | 2e-16 | introduced |
| $N_j$ | quadratic B-spline basis function of control j | 1 | 0.5 | introduced |
| $\mathsf A_{gg}$ | grain-grain block of the initialization matrix int grad N_j . K_g grad N_k dV | $\mathrm{m^{3}}$ | 1e-21 | introduced |
| $F(x)$ | generic flux in the 1D divergence-theorem check | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-09 | introduced |
| $\rho_{vs}$ | saturation vapor density over flat ice (S180 law) | $\mathrm{kg\,m^{-3}}$ | 1e-06 | introduced |
| $L_p$ | pore depth used to express a band change as a vapor column (48 um sample height) | $\mathrm{m}$ | 4.8e-05 | introduced |
| $\Delta$ | stored-ice change per unit wall area (ice thickness) | $\mathrm{m}$ | 1.5e-16 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; the temperature range and conditions of the brief (given).
- **A2.** A2: As in S180 L4, $P_m$, $\phi$ and $\psi$ use the same $p=2$ B-spline basis, $P_m$ control values are in $\{0,1\}$, and the contract maps act on control values. So under full pore ice, the data give $I_h=P_m=S_g$.
- **A3.** A3: The S174 S13 one-time initialization (pore controls held, grain controls solve $\int\nabla N_j\cdot\mathsf K_g\nabla\phi_0\,dV=0$, clip to $[0,1]$) is kept from S180 and runs before $t=0$. After it, $\psi_0$ is set from $R_\psi=0$.
- **A4.** A4: The 1D and 2D tests use $h=W$, $\tau_\phi=1$, $U_s=0$, straight walls, and Galerkin quadratic IGA with a consistent mass matrix.
- **A5.** A5: The S198 goals (a) to (d) were not among my inputs. I took them to be: (a) exact water and energy conservation within the format, (b) the conversion of gridded data gives no gas at contacts, (c) unchanged equations away from grains, and (d) a statement on the S180 band change.

## Derivation

### S1. Why the S198 storage leaves the format

S198 stored ice as $S_g\phi_w$ with $\phi_w$ built from $\nabla\phi$. Its time derivative contains $\nabla\partial_t\phi$, which brief 7 does not plainly allow in $F_0$. The S180 storage $S_g\phi$ does not contain it.

$$
\partial_t(S_g\phi_w)=S_g\partial_t\phi+\frac{S_g(1-S_g)}{N_g}\nabla P_m\cdot\nabla(\partial_t\phi),\quad \phi_w=\phi+\frac{(1-S_g)\nabla P_m\cdot\nabla\phi}{N_g}
$$

*Uses:* given. *Operation:* time derivative of the S198 stored ice. *Checked by:* `check_s1` in `scratch/check.py`: d/dt(S_g phi_w) contains d2 phi/dx dt: True ; d/dt(S_g phi) contains it: False

### S2. Stored ice carried as its own field

I add a field $\psi$ (stored ice per unit volume) with an algebraic equation: $F_0=\psi-S_g\phi_w$, $F_1=0$. $F_0$ depends only on fields, their gradients, $P_m$ and $\nabla P_m$, so it is allowed. Storage then needs only $\partial_t\psi$.

$$
R_\psi=\psi-S_g\Big(\phi+\frac{(1-S_g)\nabla P_m\cdot\nabla\phi}{N_g}\Big)=0
$$

*Uses:* S1. *Operation:* definition of a new unknown and its equation. *Checked by:* `check_units` in `scratch/check.py`: psi eq : all terms dimensionless, same: True

### S3. phi_w at the fill-0, partly extended and extended states

Under full pore ice, the local conversion gives $\phi_h=P_m$ (fill 0), and the extension gives $\phi=1$. For every uniform grain deficit $d$, $\phi_w$ is 1 up to a $\delta_a^2$ regularization term. Across a 1D wall that term is at most $5\times10^{-11}$, and its integral is $8.3\times10^{-11}h$.

$$
\phi_w=1-\frac{d(1-S_g)\delta_a^2/W^2}{N_g}\quad(d=1:\ \text{fill }0,\ d=0:\ \text{extended})
$$

*Uses:* S2, A2. *Operation:* substitution of $\phi=1-d(1-P_m)$ into $\phi_w$. *Checked by:* `check_s3` in `scratch/check.py`: fill-0, uniform d, extended: phi_w - expected = 0 ; 1D wall, W = h: max S(1-S)(da/W)^2/N_g = 5.000e-11 ; integral = 8.333e-11 h

### S4. Gas share and vapor storage in terms of psi

The gas share of a control volume is $S_g-\psi$, with the S177 $C^1$ bend moved to $\psi=S_g+\delta_a/4$. It never falls below $-\delta_a/2$. At $S_g=1$ it is the S180 $g_c(\phi)$ with $\phi=\psi$. Hence $A_v\ge5.0\times10^{-6}$ everywhere.

$$
G_s=S_g-\psi+\frac{\min(\max(v,0),\delta_a/2)^2}{\delta_a}+\max(v-\tfrac{\delta_a}{2},0),\ v=\psi-S_g-\tfrac{\delta_a}{4},\quad A_v=S_g\delta_a+(1-\delta_a)G_s+\epsilon_c(1-S_g)
$$

*Uses:* S2, given. *Operation:* definition; branchwise evaluation. *Checked by:* `check_s4` in `scratch/check.py`: max |G_s - (S_g - psi)| on psi <= S_g + da/4: 0.0 ; min G_s: -5.000000e-06 (-da/2) ; max |G_s(psi=phi, S_g=1) - g_c^S180(phi)|: 0.0 ; slope jump at bend ends: 1.00e-06 (finite-difference step) ; min A_v: 5.0000e-06

### S5. Water storage rate

With $m_t=\rho_i\psi+\rho_vA_v(\psi,S_g)$, the chain rule gives $F_0$ in terms of $\partial_t\psi$ and $\partial_t\rho_v$ only. $S_g$ is fixed in time. The result is exact on all three branches of $G_s$.

$$
\partial_tm_t=(\rho_i+(1-\delta_a)\rho_vG_s')\partial_t\psi+A_v\partial_t\rho_v
$$

*Uses:* S4. *Operation:* chain rule on $m_t$. *Checked by:* `check_s5` in `scratch/check.py`: d m_t/dt - dm_dt per branch: linear 0, bend 0, beyond 0 ; time derivatives appearing: T_K_t, psi_t, rho_v_t

### S6. Energy storage rate

With $e_t=C_v(T_K-T_0)+L_{sub}\rho_vA_v$, where $C_v$ uses the volume fractions $\psi$, $S_g-\psi$ and $1-S_g$, the chain rule again needs only $\partial_tT_K$, $\partial_t\psi$ and $\partial_t\rho_v$.

$$
\partial_te_t=C_v\partial_tT_K+(T_K-T_0)(c_i\rho_i-C_g)\partial_t\psi+L_{sub}\big(A_v\partial_t\rho_v+(1-\delta_a)\rho_vG_s'\partial_t\psi\big)
$$

*Uses:* S4. *Operation:* chain rule on $e_t$. *Checked by:* `check_s5` in `scratch/check.py`: d e_t/dt - de_dt per branch: linear 0, bend 0, beyond 0

### S7. Exact conservation in a closed sample

I keep the S180 fluxes: water $S_g\mathbf J+\mathbf J_c$, energy $-k_v\nabla T_K+L_{sub}(S_g\mathbf J+\mathbf J_c)$. $F_0$ is the exact rate of S5 and S6. Integrating over the sample and applying the divergence theorem with zero boundary flux gives $d_t\int m_t=d_t\int e_t=0$. This uses only allowed dependencies, so no term needs $\nabla\partial_t\phi$.

$$
\frac{d}{dt}\int_\Omega m_t\,dV=-\oint_{\partial\Omega}(S_g\mathbf J+\mathbf J_c)\cdot\mathbf n\,dA=0,\quad \frac{d}{dt}\int_\Omega e_t\,dV=0
$$

*Uses:* S5, S6, given. *Operation:* integrate over the domain; divergence theorem. *Checked by:* `check_s7` in `scratch/check.py`: int_a^b dF/dx dx = -F(a) + F(b) -> 0 when F(a) = F(b) = 0 ; periodic sum of discrete divergence: 0.0e+00

### S8. Unchanged away from grains

At $P_m=1$ ($S_g=1$, $\nabla P_m=0$), $R_\psi=0$ gives $\psi=\phi$. Then $A_v$, $C_v$, $k_v$ and both storage rates equal their S180 forms term by term. The $\phi$ equation and the fluxes are S180's. Wherever $\phi$ is extended ($\nabla\phi=0$), $\psi=S_g\phi$ as in S180.

$$
P_m\equiv1:\ \psi=\phi,\ \ (A_v,C_v,k_v,\partial_tm_t,\partial_te_t)=(\cdot)^{S180}
$$

*Uses:* S2, S4, S5, S6. *Operation:* substitution $S_g=1$, $\nabla P_m=0$, $\psi=\phi$. *Checked by:* `check_s8` in `scratch/check.py`: R_psi at S_g=1, grad P_m=0: psi - phi ; new - S180 for A_v, C_v, k_v, dm_dt, de_dt: [0, 0, 0, 0, 0] ; R_psi with grad phi = 0: psi - S_g*phi

### S9. phi equation kept, with phi in the double well and wetting

Following S198.Q3, the $\phi$ equation is the S180 one unchanged. $f'$, $g'$ and $F_{wet}$ act on $\phi$, and the flux includes the grain-side extension $\mathbf K_\phi$. $\phi_w$ enters only through $\psi$.

$$
R_\phi=w\tau_\phi(\partial_t\phi+G_{lim})+S_gf'(\phi)-S_g\lambda_cg'(\phi)U_s-F_{wet}(\phi)-\nabla\cdot(S_gW^2\nabla\phi+\mathbf K_\phi)
$$

*Uses:* given. *Operation:* transcription of the S180 phi equation. *Checked by:* `check_result` in `scratch/check.py`: tuple length: 4 ; R_phi is the S180 F0 - div F1 with phi in f_dw, g_tl and F_wet

### S10. Conversion and the 1D band change

from_contract sets $\psi=I$ (the data ice fraction) and $\phi$ by the S180 map (fill 0 in grains). to_contract gives $\min(\max(\psi,0),S_g)$ and $S_g$ minus that. Then the S174 S13 one-time extension runs. Under full ice it returns grain controls of exactly 1, so $S_g\phi_w(\phi_0)=S_g=I_h$: counted ice does not change. S180's count $S_g\phi$ rose by $7h/30$ at this point.

$$
\int(S_g\phi_w(\phi_0)-I_h)\,dn=0\quad\text{vs. S180: }\int S_g(\phi_0-\phi_{fill0})\,dn=\tfrac{7}{30}h
$$

*Uses:* S3, S8, A2, A3. *Operation:* partition of unity; Galerkin solve of the S174 S13 extension. *Checked by:* `check_s10` in `scratch/check.py`: init grain controls: max |phi_0 - 1| = 4.7e-15 ; int (psi_after_init - I_h) dx = -1.3e-16 h ; int (S_g phi_w(fill0) - I_h) dx = -8.33e-11 h ; S180 count change = 0.2333 h (7/30)

### S11. Oblique walls under uniform cover: band change gone

Under uniform ice (or gas), the constant $\phi_0\equiv1$ (or 0) satisfies the extension equations by partition of unity. The grain block $\mathsf A_{gg}$ is SPD because $\mathsf K_g$ is positive definite wherever $1-S_g>0$, which includes every grain support. So $\phi_0$ is constant at any wall angle, $\nabla\phi_0=0$, and $\psi_0=S_g\phi_0=I_h$ exactly. Staircase walls at 0 to 63 degrees confirm this.

$$
\phi_0\equiv\text{const}\ \Rightarrow\ \Delta_b=\int(\psi_0-I_h)\,dA=0\quad\forall\alpha
$$

*Uses:* S10, A2, A3. *Operation:* uniqueness of the SPD solve; 2D quadratic-IGA evaluation at several $\alpha$. *Checked by:* `check_s11` in `scratch/check.py`: alpha 0, 10, 26.57, 45, 63 deg: max|phi_0-1| <= 7.3e-15 ; min eig grain block >= 1.17e-05 ; int (psi_after - I_h) <= 8.9e-16 h^2 ; fill-0 deficit max 3.9e-09, int <= 1.3e-08 h^2 ; min |grad P_m| h in band >= 0.177

### S12. Contact lines on oblique walls: a residual one-time change

Where a contact line meets the wall, $\phi_0$ varies along the wall, so $\psi_0=S_g\phi_w(\phi_0)$ need not equal $I_h$. On a wall along the mesh the change is 0. At 26.6 and 45 degrees I measured $\int|\psi_0-I_h|=0.118h^2$ per contact line, with net change $+0.009$ to $+0.010\,h^2$ and local maximum 0.059. This is a measured value on one geometry, not a bound.

$$
\alpha=0:\ \Delta_b=0;\quad \alpha\in\{26.6^\circ,45^\circ\}:\ \int|\psi_0-I_h|\,dA=0.118h^2,\ \Delta_b=+0.010h^2
$$

*Uses:* S11. *Operation:* 2D quadratic-IGA evaluation with a contact line (initialization clipped to [0, 1]). *Checked by:* `check_s12` in `scratch/check.py`: alpha 0: int |S_g phi_w - I_h| = 0.0000 h^2 ; alpha 26.57: +0.0100 net, 0.1179 abs, max 0.059, min psi -0.0042, max(psi - S_g) 0.0163 ; alpha 45: +0.0086 net, 0.1176 abs, max 0.059

### S13. Without the initialization the count moves in time

If $\phi$ extends itself from fill 0 by the S180 equation, the grain controls relax unevenly. $\int S_g\phi_w$ then dips by 0.12 to 0.22 $h$ before returning to its start value. So $\phi_w$ removes the end change (S180: $0.233h$) but not the transient, and the one-time initialization is still needed.

$$
\max_t\Big|\int S_g\phi_w\,dn-\int S_g\phi_w\,dn\Big|_{t=0}\Big|=0.12h\ (20^\circ)\ \text{to}\ 0.22h\ (160^\circ),\ \text{end change}\le4.2\times10^{-8}h
$$

*Uses:* S3, S9, A4. *Operation:* 1D Galerkin quadratic-IGA integration of the S180 phi equation across a flat wall. *Checked by:* `check_s13` in `scratch/check.py`: theta 20: 1.225e-01 h, end 8.3e-11 h ; theta 90: 1.497e-01 h, end 8.3e-11 h ; theta 160: 2.176e-01 h, end -4.2e-08 h ; S180 end change 0.2333 h ; phi_w in band down to -0.68

### S14. Why any band change matters: vapor equivalent

A stored-ice change $\Delta$ per wall area must come from vapor. Even $\Delta=10^{-9}h$ equals 0.47% of a 48 $\mu$m vapor column at $-80^\circ$C. So the transients of S13 would empty the pore vapor, which is the bubble mechanism of brief 14.1.

$$
\frac{\rho_i\Delta}{\rho_{vs}L_p}=4.7\times10^{-3}\ (193\,\mathrm K),\ 5.9\times10^{-7}\ (273\,\mathrm K)\quad(\Delta=10^{-9}h)
$$

*Uses:* S13. *Operation:* ratio of the ice column to the vapor column. *Checked by:* `check_s14` in `scratch/check.py`: T = 193.15 K: rho_vs = 6.153e-07, ratio 4.667e-03 ; T = 273.15 K: rho_vs = 4.850e-03, ratio 5.922e-07

### S15. Units of every term

Every term of $R_\phi$ and $R_\psi$ is dimensionless. Every term of $R_m$ is in kg m$^{-3}$ s$^{-1}$, and every term of $R_e$ is in W m$^{-3}$. $c_i\rho_i$ and $C_g$ share units, and $\mathbf J$ and $\mathbf K_\phi$ have the units of their fluxes.

$$
[R_\phi]=[R_\psi]=1,\ [R_m]=\mathrm{kg\,m^{-3}s^{-1}},\ [R_e]=\mathrm{W\,m^{-3}}
$$

*Uses:* S2, S5, S6, S9. *Operation:* dimensional exponent evaluation over (m, kg, s, K). *Checked by:* `check_units` in `scratch/check.py`: psi eq, phi eq: dimensionless, same True ; water: m^-3 kg s^-1, same True ; energy: m^-1 kg s^-3, same True ; c_i rho_i vs C_g True ; J units True ; K_phi in m True

### S16. The model as four residuals

I collect S2, S5 to S7 and S9 into the system for $(\phi,\psi,\rho_v,T_K)$, written with Derivative and the declared names. The S180 one-time initialization is kept.

$$
(R_\phi,\ R_\psi,\ R_m,\ R_e)=0
$$

*Uses:* S2, S5, S6, S7, S9. *Operation:* assembly; SymPy construction and parse. *Checked by:* `check_result` in `scratch/check.py`: written 10797 characters ; tuple length: 4 ; names: C_g, D_v, G_lim, G_s, L_sub, S_g, T_0, T_K, U_s, W, a_s, c_i, c_r, cos_theta, dG_s, delta_a, eps_c, epsilon_d, f_dw, g_tl, k_a, k_i, k_r, lam_c, phi, pore_mask, psi, rho_i, rho_r, rho_v, t, tau_phi, w_wt, x, y, z

## Result

$$
\Big(R_\phi=w\tau_\phi(\partial_t\phi+G_{lim})+S_gf'(\phi)-S_g\lambda_cg'(\phi)U_s-F_{wet}(\phi)-\nabla\cdot(S_gW^2\nabla\phi+\mathbf K_\phi),\ \ R_\psi=\psi-S_g\phi_w,\ \ R_m=(\rho_i+(1-\delta_a)\rho_vG_s')\partial_t\psi+A_v\partial_t\rho_v+\nabla\cdot(S_g\mathbf J+\mathbf J_c),\ \ R_e=C_v\partial_tT_K+(T_K-T_0)(c_i\rho_i-C_g)\partial_t\psi+L_{sub}\big(A_v\partial_t\rho_v+(1-\delta_a)\rho_vG_s'\partial_t\psi\big)-\nabla\cdot\big(k_v\nabla T_K-L_{sub}(S_g\mathbf J+\mathbf J_c)\big)\Big)=0,\quad \phi_w=\phi+\frac{(1-S_g)\nabla P_m\cdot\nabla\phi}{N_g},\ A_v=S_g\delta_a+(1-\delta_a)G_s(\psi,S_g)+\epsilon_c(1-S_g)
$$

Graded SymPy form:

```
(-sqrt(2)*W*cos_theta*(1 - phi(x, y, z, t))*sqrt(Derivative(pore_mask(x, y, z), x)**2 + Derivative(pore_mask(x, y, z), y)**2 + Derivative(pore_mask(x, y, z), z)**2 + delta_a**2*S_g(pore_mask(x, y, z))**2/W**2)*phi(x, y, z, t) + (G_lim(T_K(x, y, z, t), rho_v(x, y, z, t), Derivative(phi(x, y, z, t), t)) + Derivative(phi(x, y, z, t), t))*tau_phi(T_K(x, y, z, t), rho_v(x, y, z, t))*w_wt(pore_mask(x, y, z)) - S_g(pore_mask(x, y, z))*U_s(T_K(x, y, z, t), rho_v(x, y, z, t))*g_tl(phi(x, y, z, t))*lam_c(T_K(x, y, z, t)) + S_g(pore_mask(x, y, z))*f_dw(phi(x, y, z, t)) - Derivative(W**2*(1 - S_g(pore_mask(x, y, z)))*(epsilon_d*(-(Derivative(phi(x, y, z, t), x)*Derivative(pore_mask(x, y, z), x) + Derivative(phi(x, y, z, t), y)*Derivative(pore_mask(x, y, z), y) + Derivative(phi(x, y, z, t), z)*Derivative(pore_mask(x, y, z), z))*Derivative(pore_mask(x, y, z), x)/(Derivative(pore_mask(x, y, z), x)**2 + Derivative(pore_mask(x, y, z), y)**2 + Derivative(pore_mask(x, y, z), z)**2 + delta_a**2/W**2) + Derivative(phi(x, y, z, t), x)) + (Derivative(phi(x, y, z, t), x)*Derivative(pore_mask(x, y, z), x) + Derivative(phi(x, y, z, t), y)*Derivative(pore_mask(x, y, z), y) + Derivative(phi(x, y, z, t), z)*Derivative(pore_mask(x, y, z), z))*Derivative(pore_mask(x, y, z), x)/(Derivative(pore_mask(x, y, z), x)**2 + Derivative(pore_mask(x, y, z), y)**2 + Derivative(pore_mask(x, y, z), z)**2 + delta_a**2/W**2)) + W**2*S_g(pore_mask(x, y, z))*Derivative(phi(x, y, z, t), x), x) - Derivative(W**2*(1 - S_g(pore_mask(x, y, z)))*(epsilon_d*(-(Derivative(phi(x, y, z, t), x)*Derivative(pore_mask(x, y, z), x) + Derivative(phi(x, y, z, t), y)*Derivative(pore_mask(x, y, z), y) + Derivative(phi(x, y, z, t), z)*Derivative(pore_mask(x, y, z), z))*Derivative(pore_mask(x, y, z), y)/(Derivative(pore_mask(x, y, z), x)**2 + Derivative(pore_mask(x, y, z), y)**2 + Derivative(pore_mask(x, y, z), z)**2 + delta_a**2/W**2) + Derivative(phi(x, y, z, t), y)) + (Derivative(phi(x, y, z, t), x)*Derivative(pore_mask(x, y, z), x) + Derivative(phi(x, y, z, t), y)*Derivative(pore_mask(x, y, z), y) + Derivative(phi(x, y, z, t), z)*Derivative(pore_mask(x, y, z), z))*Derivative(pore_mask(x, y, z), y)/(Derivative(pore_mask(x, y, z), x)**2 + Derivative(pore_mask(x, y, z), y)**2 + Derivative(pore_mask(x, y, z), z)**2 + delta_a**2/W**2)) + W**2*S_g(pore_mask(x, y, z))*Derivative(phi(x, y, z, t), y), y) - Derivative(W**2*(1 - S_g(pore_mask(x, y, z)))*(epsilon_d*(-(Derivative(phi(x, y, z, t), x)*Derivative(pore_mask(x, y, z), x) + Derivative(phi(x, y, z, t), y)*Derivative(pore_mask(x, y, z), y) + Derivative(phi(x, y, z, t), z)*Derivative(pore_mask(x, y, z), z))*Derivative(pore_mask(x, y, z), z)/(Derivative(pore_mask(x, y, z), x)**2 + Derivative(pore_mask(x, y, z), y)**2 + Derivative(pore_mask(x, y, z), z)**2 + delta_a**2/W**2) + Derivative(phi(x, y, z, t), z)) + (Derivative(phi(x, y, z, t), x)*Derivative(pore_mask(x, y, z), x) + Derivative(phi(x, y, z, t), y)*Derivative(pore_mask(x, y, z), y) + Derivative(phi(x, y, z, t), z)*Derivative(pore_mask(x, y, z), z))*Derivative(pore_mask(x, y, z), z)/(Derivative(pore_mask(x, y, z), x)**2 + Derivative(pore_mask(x, y, z), y)**2 + Derivative(pore_mask(x, y, z), z)**2 + delta_a**2/W**2)) + W**2*S_g(pore_mask(x, y, z))*Derivative(phi(x, y, z, t), z), z), -((1 - S_g(pore_mask(x, y, z)))*(Derivative(phi(x, y, z, t), x)*Derivative(pore_mask(x, y, z), x) + Derivative(phi(x, y, z, t), y)*Derivative(pore_mask(x, y, z), y) + Derivative(phi(x, y, z, t), z)*Derivative(pore_mask(x, y, z), z))/(Derivative(pore_mask(x, y, z), x)**2 + Derivative(pore_mask(x, y, z), y)**2 + Derivative(pore_mask(x, y, z), z)**2 + delta_a**2/W**2) + phi(x, y, z, t))*S_g(pore_mask(x, y, z)) + psi(x, y, z, t), (rho_i + (1 - delta_a)*dG_s(psi(x, y, z, t), S_g(pore_mask(x, y, z)))*rho_v(x, y, z, t))*Derivative(psi(x, y, z, t), t) + (delta_a*S_g(pore_mask(x, y, z)) + eps_c*(1 - S_g(pore_mask(x, y, z))) + (1 - delta_a)*G_s(psi(x, y, z, t), S_g(pore_mask(x, y, z))))*Derivative(rho_v(x, y, z, t), t) + Derivative(-eps_c*(1 - S_g(pore_mask(x, y, z)))*(T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), x) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), x))*D_v(T_K(x, y, z, t))/T_K(x, y, z, t) - ((1 - a_s(phi(x, y, z, t)))*((T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), x) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), x))*Derivative(phi(x, y, z, t), x) + (T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), y) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), y))*Derivative(phi(x, y, z, t), y) + (T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), z) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), z))*Derivative(phi(x, y, z, t), z))*Derivative(phi(x, y, z, t), x)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2 + delta_a**2/W**2) + (T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), x) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), x))*a_s(phi(x, y, z, t)))*D_v(T_K(x, y, z, t))*S_g(pore_mask(x, y, z))/T_K(x, y, z, t), x) + Derivative(-eps_c*(1 - S_g(pore_mask(x, y, z)))*(T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), y) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), y))*D_v(T_K(x, y, z, t))/T_K(x, y, z, t) - ((1 - a_s(phi(x, y, z, t)))*((T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), x) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), x))*Derivative(phi(x, y, z, t), x) + (T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), y) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), y))*Derivative(phi(x, y, z, t), y) + (T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), z) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), z))*Derivative(phi(x, y, z, t), z))*Derivative(phi(x, y, z, t), y)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2 + delta_a**2/W**2) + (T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), y) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), y))*a_s(phi(x, y, z, t)))*D_v(T_K(x, y, z, t))*S_g(pore_mask(x, y, z))/T_K(x, y, z, t), y) + Derivative(-eps_c*(1 - S_g(pore_mask(x, y, z)))*(T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), z) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), z))*D_v(T_K(x, y, z, t))/T_K(x, y, z, t) - ((1 - a_s(phi(x, y, z, t)))*((T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), x) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), x))*Derivative(phi(x, y, z, t), x) + (T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), y) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), y))*Derivative(phi(x, y, z, t), y) + (T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), z) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), z))*Derivative(phi(x, y, z, t), z))*Derivative(phi(x, y, z, t), z)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2 + delta_a**2/W**2) + (T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), z) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), z))*a_s(phi(x, y, z, t)))*D_v(T_K(x, y, z, t))*S_g(pore_mask(x, y, z))/T_K(x, y, z, t), z), L_sub*((1 - delta_a)*dG_s(psi(x, y, z, t), S_g(pore_mask(x, y, z)))*rho_v(x, y, z, t)*Derivative(psi(x, y, z, t), t) + (delta_a*S_g(pore_mask(x, y, z)) + eps_c*(1 - S_g(pore_mask(x, y, z))) + (1 - delta_a)*G_s(psi(x, y, z, t), S_g(pore_mask(x, y, z))))*Derivative(rho_v(x, y, z, t), t)) + (-C_g + c_i*rho_i)*(-T_0 + T_K(x, y, z, t))*Derivative(psi(x, y, z, t), t) + (C_g*(S_g(pore_mask(x, y, z)) - psi(x, y, z, t)) + c_i*rho_i*psi(x, y, z, t) + c_r*rho_r*(1 - S_g(pore_mask(x, y, z))))*Derivative(T_K(x, y, z, t), t) - Derivative(-L_sub*(-eps_c*(1 - S_g(pore_mask(x, y, z)))*(T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), x) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), x))*D_v(T_K(x, y, z, t))/T_K(x, y, z, t) - ((1 - a_s(phi(x, y, z, t)))*((T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), x) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), x))*Derivative(phi(x, y, z, t), x) + (T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), y) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), y))*Derivative(phi(x, y, z, t), y) + (T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), z) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), z))*Derivative(phi(x, y, z, t), z))*Derivative(phi(x, y, z, t), x)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2 + delta_a**2/W**2) + (T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), x) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), x))*a_s(phi(x, y, z, t)))*D_v(T_K(x, y, z, t))*S_g(pore_mask(x, y, z))/T_K(x, y, z, t)) + (k_a*(S_g(pore_mask(x, y, z)) - psi(x, y, z, t)) + k_i*psi(x, y, z, t) + k_r*(1 - S_g(pore_mask(x, y, z))))*Derivative(T_K(x, y, z, t), x), x) - Derivative(-L_sub*(-eps_c*(1 - S_g(pore_mask(x, y, z)))*(T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), y) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), y))*D_v(T_K(x, y, z, t))/T_K(x, y, z, t) - ((1 - a_s(phi(x, y, z, t)))*((T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), x) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), x))*Derivative(phi(x, y, z, t), x) + (T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), y) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), y))*Derivative(phi(x, y, z, t), y) + (T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), z) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), z))*Derivative(phi(x, y, z, t), z))*Derivative(phi(x, y, z, t), y)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2 + delta_a**2/W**2) + (T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), y) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), y))*a_s(phi(x, y, z, t)))*D_v(T_K(x, y, z, t))*S_g(pore_mask(x, y, z))/T_K(x, y, z, t)) + (k_a*(S_g(pore_mask(x, y, z)) - psi(x, y, z, t)) + k_i*psi(x, y, z, t) + k_r*(1 - S_g(pore_mask(x, y, z))))*Derivative(T_K(x, y, z, t), y), y) - Derivative(-L_sub*(-eps_c*(1 - S_g(pore_mask(x, y, z)))*(T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), z) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), z))*D_v(T_K(x, y, z, t))/T_K(x, y, z, t) - ((1 - a_s(phi(x, y, z, t)))*((T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), x) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), x))*Derivative(phi(x, y, z, t), x) + (T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), y) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), y))*Derivative(phi(x, y, z, t), y) + (T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), z) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), z))*Derivative(phi(x, y, z, t), z))*Derivative(phi(x, y, z, t), z)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2 + delta_a**2/W**2) + (T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), z) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), z))*a_s(phi(x, y, z, t)))*D_v(T_K(x, y, z, t))*S_g(pore_mask(x, y, z))/T_K(x, y, z, t)) + (k_a*(S_g(pore_mask(x, y, z)) - psi(x, y, z, t)) + k_i*psi(x, y, z, t) + k_r*(1 - S_g(pore_mask(x, y, z))))*Derivative(T_K(x, y, z, t), z), z))
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| $\delta_a^2$ regularization deficit of $\phi_w$ at the fill-0 state (term kept) | At most $5\times10^{-11}$ locally on a flat wall and $3.9\times10^{-9}$ on oblique walls. Integral $8.3\times10^{-11}h$ per unit wall area. It matters only if $\psi$ were set from fill-0 $\phi$; with A3, $\psi_0=I_h$ exactly under uniform cover. |
| One-time counted-ice change at contact lines on oblique walls (kept, measured) | $\int\|\psi_0-I_h\|=0.118h^2$ per contact line in 2D (net $+0.010h^2$), local maximum 0.059. It is 0 on walls along the mesh. Measured, not bounded: see questions. |
| Pore vapor flux $\mathbf J$ still uses $a_s(\phi)$ and $\nabla\phi$ (S180, unchanged) | This is out of the work order's scope. After the initialization $\phi$ is extended, so $a_s(\phi)=a_s(\phi_w)$ under uniform cover, and the difference is confined to contact-line bands. |
| $\psi$ slightly outside $[0,S_g]$ at oblique contact lines after the initialization | Observed $-0.0042\le\psi$ and $\psi-S_g\le0.016$. Outputs are clamped, so counted and stored ice differ by at most that, locally, over an area of about $h^2$. |
| S180 known limits L1 to L5 (output offset $\delta_a$, grain leak $\epsilon_c$, contact-angle band error, backward-Euler $O(\Delta t)$ storage error) | Unchanged by this step. Sizes as stated in S180: $\le5.3\times10^{-11}$ of ice, leak $1.8\times10^{-3}$ for a 5 $\mu$m grain, about $3^\circ$ at 20 and 160 degrees. |

## Questions

- {'to': 'foreman', 'text': "The S198 work order, answer and goals (a) to (d) were not in my inputs (only S174, S177, S179, S180 and the claims). I inferred the goals as stated in A5 and rebuilt the S198 $\\phi_w$ from the work order's hints. Please confirm that these are the intended goals."}
- {'to': 'foreman', 'text': 'Exact conservation without $\\nabla\\partial_t\\phi$ is achieved by a new field $\\psi$ with the algebraic equation $\\psi-S_g\\phi_w=0$ ($F_1=0$). The water and energy $F_0$ then use only $\\partial_t\\psi$, $\\partial_t\\rho_v$ and $\\partial_tT_K$. Can the code generator and solver handle an equation with no time derivative (an index-1 algebraic constraint)? Its Jacobian block in $\\psi$ is the mass matrix.'}
- {'to': 'foreman', 'text': 'The one-time initialization is still required (S13): without it, $\\int S_g\\phi_w$ dips by 0.12 to 0.22 $h$ while $\\phi$ extends itself, and that much ice is many times the pore vapor (S14). After the extension solve, $\\psi$ must be set from $R_\\psi=0$ (an $L^2$ projection), or left at $I$, which is identical under uniform cover. Which harness step runs both?'}
- {'to': 'foreman', 'text': 'Band change: under uniform ice or gas cover it is gone at every wall orientation (exactly, by uniqueness of the extension solve; numerically at most $10^{-15}h^2$ at 0 to 63 degrees). At contact lines on oblique walls a one-time change remains: $0.118h^2$ absolute per contact line in my 2D test, and 0 on walls along the mesh. This is a measurement on one geometry, not a derived bound. Is that enough, or should a bound be derived?'}
- {'to': 'foreman', 'text': 'S13 also applies during a run. Ice that touches a grain again, or a contact line that advances over grain previously under gas, makes $\\phi$ extend dynamically. The counted ice $\\psi$ then dips transiently by up to about $0.2h$ per unit of newly covered wall, drawn from vapor. Neither this formulation nor S180 removes that, and it bears on the moving-contact-line tests (brief 14.3). It needs a design decision: for example, a faster grain-side relaxation (smaller $w$ in the band), or a stored-ice rate that excludes grain-side motion.'}

