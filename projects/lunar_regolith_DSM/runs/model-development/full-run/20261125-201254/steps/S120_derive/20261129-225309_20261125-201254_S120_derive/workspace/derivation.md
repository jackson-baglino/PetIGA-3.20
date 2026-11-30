# 20261125-201254_S120_derive

Run `20261129-225309_20261125-201254_S120_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Retry of S119 with one main change: consistent units. S119 failed only the units checks of equations 1 and 2. The normal-gradient terms (grad d_g dotted with grad phi_0, and with grad rho_v0) carry an extra 1/length relative to the relaxation terms they are added to (the chi_p terms). Give each such term a declared length or rate factor, with its derived bound or value rule. Per the answer to S119.Q1: use no precomputed signed distance d_g. The extension into grains comes from the model itself: local contract maps, plus field equations inside grains driven by pore_mask and its gradient. Any extra field is a declared unknown with its own equation. Tasks as in S119, in small checked steps. (1) The map from ice fraction and pore_mask to the fields, including values inside grains and across the diffuse grain surface: no gas layer at ice-grain contact, no ice in grains (4.5). (2) That the extended field stays in place inside grains over long times, keeping 4.3, 4.6, 4.8 and Gibbs-Thomson in the pores. (3) Contract ice and gas fractions whose water equals the stored water. Keep the earlier decisions: S119.Q2 option (a), with the excess stated, and the a_g floor unchanged; S119.Q4, the unclamped phi in f_ice; the Q3 cause marked as a hypothesis. Name each changed term and why. Change nothing the passing energy and Gibbs-Thomson tests depend on unless you show it is required.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\psi_s$ | field psi_s(x,y,z,t): smoothed pore indicator, the solution of $\psi_s-\nabla\cdot(\ell_s^2\nabla\psi_s)=P_m$ (S078, unchanged) | 1 | 0.9 | introduced |
| $\phi$ | field phi(x,y,z,t): ice phase field; in the pore 1 in ice and 0 in gas; in the grain-side wall layer it is the pore-edge value carried along the grain normal; deep in a grain it keeps its mapped value (0) | 1 | 0.5 | introduced |
| $\rho_v$ | field rho_v(x,y,z,t): vapor density per unit gas volume (unchanged equation) | $\mathrm{kg\,m^{-3}}$ | 1e-06 | introduced |
| $T_K$ | field T_K(x,y,z,t): temperature in kelvin (unchanged equation) | $\mathrm{K}$ | 200 | introduced |
| $P_m$ | geometry input pore_mask(x,y,z): 1 in pore, 0 in grain, interpolated between nodes | 1 | 1 | introduced |
| $S_m$ | function S_sh(x,y,z,t): sharpened wall indicator $S_m(\psi_s)$ (S087, unchanged) | 1 | 1 | introduced |
| $w$ | function w_wt(x,y,z,t): storage weight $\delta_w+(1-\delta_w)S_m$ (unchanged) | 1 | 1 | introduced |
| $a_g$ | function a_g(x,y,z,t): floored, clamped gas factor $\delta_a+(1-\delta_a)\min(\max(1-\phi,0),1)$ (unchanged) | 1 | 0.5 | introduced |
| $\tau_\phi$ | function tau_phi(x,y,z,t): phase-field relaxation time $\tau^{S041}_\phi/Q(\bar s)$ (unchanged) | $\mathrm{s}$ | 2e+03 | introduced |
| $\tau^{S041}_\phi$ | relaxation time of S041 with $a_e$, $\frac{W^2}{\rho_{vs}d_0}[\rho_i\beta_{sub}+a_e(\rho_i-\rho_{vs})W/D_v]$ | $\mathrm{s}$ | 2e+03 | introduced |
| $G_{lim}$ | function G_lim(x,y,z,t): growth limiter (S078, unchanged) | $\mathrm{s^{-1}}$ | 0 | introduced |
| $f'$ | function f_dw(x,y,z,t): double-well derivative $2\phi(1-\phi)(1-2\phi)$ | 1 | 0.1 | introduced |
| $g'$ | function g_tl(x,y,z,t): tilt derivative $c_g\phi^2(1-\phi)^2$ | 1 | 1 | introduced |
| $U$ | function U_s(x,y,z,t): supersaturation $\rho_v/\rho_{vs}-1$ | 1 | 0.005 | introduced |
| $\lambda_c$ | coupling constant lam_c(T) $=\sqrt2W/(6d_0)$ (S041) | 1 | 29 | introduced |
| $F_{wet}$ | function F_wet(x,y,z,t): wetting term $\sqrt2W\cos\theta\,\phi(1-\phi)\|\nabla S_m\|_n$ (unchanged) | 1 | 0.1 | introduced |
| $D_v$ | vapor diffusivity in air D_v(T) $=D_{wa0}(T/T_{wa0})^{n_{wa}}$ (parameters.json law) | $\mathrm{m^{2}\,s^{-1}}$ | 1.2e-05 | introduced |
| $\rho_{vs}$ | saturation vapor density over flat ice rho_vs(T) (parameters.json law) | $\mathrm{kg\,m^{-3}}$ | 1e-06 | introduced |
| $d_0$ | capillary length d_0(T) $=\gamma_{iv}m_w/(\rho_ik_BT)$ | $\mathrm{m}$ | 1.3e-09 | introduced |
| $D_e$ | function D_e(x,y,z,t): extension diffusivity, the vapor-limited deposition diffusivity $D_v\rho_{vs}/(c_v\rho_i)$ | $\mathrm{m^{2}\,s^{-1}}$ | 6e-15 | introduced |
| $\tau_e$ | function tau_e(x,y,z,t): extension time over one wall width, $\xi_g^2/D_e$ | $\mathrm{s}$ | 5 | introduced |
| $\chi_e$ | function chi_e(x,y,z,t): grain weight of the extension, $wS_m\min(\max(1-P_m,0),1)$; zero wherever pore_mask = 1 | 1 | 0.1 | introduced |
| $N_\psi$ | function N_psi(x,y,z,t): regularized $\|\nabla\psi_s\|^2+\delta_a^2/\ell_s^2$ | $\mathrm{m^{-2}}$ | 6e+11 | introduced |
| $G_e$ | function G_e(x,y,z,t): normal projection $\nabla\psi_s\cdot\nabla\phi/N_\psi$ | 1 | 0.1 | introduced |
| $F_{ex,x}$ | function F_ex_x(x,y,z,t): x component of the extension flux $\mathbf F_{ex}$ in $F_1$ of $R_\phi$ (likewise F_ex_y, F_ex_z) | $\mathrm{m}$ | 1e-08 | introduced |
| $F_{ex,y}$ | function F_ex_y(x,y,z,t): y component of $\mathbf F_{ex}$ | $\mathrm{m}$ | 1e-08 | introduced |
| $F_{ex,z}$ | function F_ex_z(x,y,z,t): z component of $\mathbf F_{ex}$ | $\mathrm{m}$ | 1e-08 | introduced |
| $\mathbf F_{ex}$ | extension flux vector $(F_{ex,x},F_{ex,y},F_{ex,z})$ | $\mathrm{m}$ | 1e-08 | introduced |
| $\mathbf n_g$ | unit grain normal $\nabla\psi_s/\|\nabla\psi_s\|$ (points from grain into pore) | 1 | 1 | introduced |
| $f_{ice}$ | function f_ice(x,y,z,t): contract ice volume fraction, $w\phi$ (unclamped $\phi$, S119.Q4) | 1 | 0.4 | introduced |
| $f_{gas}$ | function f_gas(x,y,z,t): contract gas volume fraction, $wa_g$ (S119.Q2 option (a) as read here) | 1 | 0.4 | introduced |
| $m_t$ | function m_t(x,y,z,t): stored water per unit volume $w(\rho_i\phi+a_g\rho_v)$ (unchanged) | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $w_b$ | function w_b(x,y,z,t): storage weight recovered from the contract fractions | 1 | 1 | introduced |
| $\psi_b$ | function psi_b(x,y,z,t): back map of $\psi_s$ | 1 | 0.97 | introduced |
| $\phi_b$ | function phi_b(x,y,z,t): back map of $\phi$ | 1 | 0.5 | introduced |
| $W$ | ice-gas interface width (numerical length, S087), 0.15 um | $\mathrm{m}$ | 1.5e-07 | introduced |
| $\xi_g$ | wall-indicator width (numerical length, S087), 0.15 um | $\mathrm{m}$ | 1.5e-07 | introduced |
| $\ell_s$ | smoothing length of $\psi_s$ (S087), 0.612 um | $\mathrm{m}$ | 6.12e-07 | introduced |
| $\delta_a$ | gas-factor floor and projector regularization, 1e-5 (S087) | 1 | 1e-05 | introduced |
| $\delta_w$ | storage-weight floor, 1e-6 (S087) | 1 | 1e-06 | introduced |
| $\rho_i$ | ice density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $c_v$ | declared rate factor of the extension: $\tau_e=c_v\rho_i\xi_g^2/(D_v\rho_{vs})$; bounds in this step set, value 2 | 1 | 2 | introduced |
| $k_n$ | vapor-drop constant of a grain-side fill, $c_v\max(\rho_v(0)-\rho_{v,min})/\rho_{vs}$ from the 1D quasi-static computation of check_s4: 0.3161 | 1 | 0.316 | introduced |
| $\epsilon_n$ | allowed vapor drop across the grain-side layer during a fill, relative to $\rho_{vs}$: 1/4 (design choice) | 1 | 0.25 | introduced |
| $\epsilon_e$ | allowed lag of the grain-side layer, $\tau_e/\tau_\phi$: 0.1 (design choice) | 1 | 0.1 | introduced |
| $a_e$ | kinetic constant $a_k-\pi\delta_a/4=0.5538925$ (S078) | 1 | 0.554 | introduced |
| $Q_{max}$ | largest value of the S087 Q fit on $\|\bar s\|\le s_{cap}$: 1.26596 (check_s5) | 1 | 1.27 | introduced |
| $T_{lo}$ | lowest temperature of the brief, 193.15 K | $\mathrm{K}$ | 193 | introduced |
| $T_{hi}$ | highest temperature of the brief, 273.15 K | $\mathrm{K}$ | 273 | introduced |
| $m$ | sharpening exponent $\ell_s/\xi_g=4.083$ (S087) | 1 | 4.08 | introduced |
| $s$ | coordinate along $\mathbf n_g$ through a flat wall, 0 at the wall, negative in the grain | $\mathrm{m}$ | 1e-07 | introduced |
| $r$ | vapor density in units of $\rho_{vs}$ in the 1D fill computation | 1 | 1 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from 193.15 to 273.15 K with differences of order 1 K; $\alpha_c\in[10^{-4},1]$ (given).
- **A2.** A2: The base is the S107 model: the S078 equations, S087 values, S091 time derivatives and S103 contract. $\psi_s$, $\rho_v$ and $T_K$ equations, $m_t$, $e_t$, $C$, $k$ and the $a_g$ floor are unchanged.
- **A3.** A3: On the grain side of a wall, $S_m\approx\tfrac12e^{s/\xi_g}$ and $w\approx S_m$ (flat-wall profile of S103 S13), and the extension dominates the S-weighted pore terms there because $\tau_\phi/\tau_e\ge1/0.0186$.
- **A4.** A4: Fill estimate (S9): quasi-static vapor, vapor storage neglected, normal transport factor 1 (vapor reaches the wall through gas or an interface region), and the initial nodal map is 0 at grain nodes and linear over one element to the wall.
- **A5.** A5: The S119 answers are read as follows. Q1: no precomputed $d_g$. Q2 option (a): $f_{gas}=wa_g$ with the excess $\delta_aw\phi$ stated and the $a_g$ floor unchanged. Q4: unclamped $\phi$ in $f_{ice}$. The S119 answer itself was not in inputs/.

## Derivation

### S1. Why the conversion gas layer persists

On the grain side of the wall layer, $w\approx S_m$, and every term of $R_\phi$ carries $S_m$. So the local relaxation rate there is about $1/\tau_\phi$, which over the brief's ranges is about 0.2 s at 0 $^\circ$C with $\alpha_c=1$ and up to days at $-80\,^\circ$C with $\alpha_c=10^{-4}$. A gas layer created by setting $\phi=0$ at grain nodes therefore closes only on the time scale $\tau_\phi$. A term with its own, faster time scale is needed on the grain side only.

$$
\partial_t\phi\approx\frac{1}{S_m\tau_\phi}\Big[\nabla\cdot(S_mW^2\nabla\phi)-S_mf'+S_m\lambda_cg'U+F_{wet}\Big]=O(\tau_\phi^{-1})
$$

*Uses:* given. *Operation:* divide $R_\phi$ by $w\tau_\phi$ where $w\approx S_m$. *Checked by:* none (An order-of-magnitude reading of the S107 equation, so there is nothing to compute. The $\tau_\phi$ values over the grid are printed by check_s5 through $\tau_e/\tau_\phi$.)

### S2. Grain normal from the model's own psi_s

Per S119.Q1, no precomputed $d_g$ is used. The elliptic field $\psi_s$, driven by pore_mask, has a gradient normal to the wall everywhere near a grain. I regularize its norm with $\delta_a/\ell_s$ so the projection is finite where $\nabla\psi_s=0$. $G_e$ is dimensionless, and $G_e\nabla\psi_s=\mathbf n_g(\mathbf n_g\cdot\nabla\phi)$ up to the factor $|\nabla\psi_s|^2/N_\psi\le1$.

$$
N_\psi=|\nabla\psi_s|^2+\frac{\delta_a^2}{\ell_s^2},\qquad G_e=\frac{\nabla\psi_s\cdot\nabla\phi}{N_\psi},\qquad G_e\nabla\psi_s=\frac{|\nabla\psi_s|^2}{N_\psi}\,\mathbf n_g(\mathbf n_g\cdot\nabla\phi)
$$

*Uses:* given. *Operation:* definition: regularized normal projection. *Checked by:* `check_s1` in `scratch/check.py`: S1: ... N_psi 1 / meter ** 2 ; G_e dimensionless ...

### S3. Grain weight driven by pore_mask

The extension must act only on the grain side. The factor $1-P_m$ (clamped) is exactly 0 wherever pore_mask is 1, so the pore equations are untouched. The factor $wS_m$ makes the extension rate decay like $S_m$ with depth (S5), so deep grain values, which carry the $\delta_w$ water weight, are not moved.

$$
\chi_e=w\,S_m\,\min(\max(1-P_m,0),1),\qquad \chi_e|_{P_m=1}=0,\quad \chi_e|_{S_m=0}=0
$$

*Uses:* S1. *Operation:* definition: product of weights. *Checked by:* `check_s2` in `scratch/check.py`: S2: ... chi_e at pore_mask=1: 0 ; at S=0: 0 ; at pore_mask=0, S=1/2, w=1/2: 1/4

### S4. Extension flux with consistent units

S119 added a normal-gradient term to a relaxation term, which left an extra 1/length. Here the normal-gradient operator enters $F_1$ of $R_\phi$, next to $S_mW^2\nabla\phi$, as a weighted normal diffusion. Its declared rate factor is $D_e=\xi_g^2/\tau_e=D_v\rho_{vs}/(c_v\rho_i)$, the vapor-limited deposition diffusivity. $\tau_\phi D_e$ is in m$^2$, so $\mathbf F_{ex}$ is in m like $S_mW^2\nabla\phi$. The S119 relaxation term and the $\nabla d_g\cdot\nabla\rho_{v0}$ term are removed (see S8).

$$
R_\phi=w\tau_\phi(\partial_t\phi+G_{lim})+S_mf'-S_m\lambda_cg'U-F_{wet}-\nabla\cdot\big(S_mW^2\nabla\phi+\mathbf F_{ex}\big),\quad \mathbf F_{ex}=\tau_\phi D_e\chi_eG_e\nabla\psi_s
$$

*Uses:* S2, S3. *Operation:* add $\mathbf F_{ex}$ to $F_1$ of $R_\phi$. *Checked by:* `check_s1` in `scratch/check.py`: S1: D_e meter ** 2 / second ; tau_e second ; ... F_ex meter ; S W^2 grad phi meter ; same: True ; xi_g^2/tau_e == D_e: True

### S5. Normal form: transport from the pore edge into the grain

On the grain side ($P_m=0$, $w\approx S_m=\tfrac12e^{s/\xi_g}$), the extension dominates the pore terms, and $R_\phi$ reduces along $\mathbf n_g$ to a diffusion plus an advection of speed $2D_eS_m/\xi_g$ toward $s<0$. So values are carried from the pore edge into the grain, and the steady state is $\mathbf n_g\cdot\nabla\phi=0$: $\phi$ is constant along the normal, the extension the brief's experiment used. The rate is $S_m/\tau_e$, and it vanishes with depth.

$$
\partial_t\phi=\frac{D_e}{S_m}\partial_s\big(S_m^2\partial_s\phi\big)=D_e\Big(S_m\partial_s^2\phi+\frac{2S_m}{\xi_g}\partial_s\phi\Big),\qquad \partial_t\phi=0\iff\partial_s\phi=0
$$

*Uses:* S4, A3. *Operation:* divide by $w\tau_\phi$; restrict to one normal line; expand the derivative. *Checked by:* `check_s3` in `scratch/check.py`: S3: (1/S) d/ds(S^2 dphi/ds) - [S phi'' + (2S/xi) phi'] = 0 ; constant phi is steady: True

### S6. No new extrema: phi stays in [0,1] (4.8)

The extension tensor $\tau_\phi D_e\chi_e\nabla\psi_s\otimes\nabla\psi_s/N_\psi$ is positive semidefinite, so it is a degenerate elliptic operator with a maximum principle and creates no values outside the range of the pore-edge data. In the 1D fill, $\phi$ stayed in $[0,1]$.

$$
\tau_\phi D_e\chi_e\frac{\nabla\psi_s\otimes\nabla\psi_s}{N_\psi}\succeq0\ \Rightarrow\ \min\phi_{edge}\le\phi\le\max\phi_{edge}
$$

*Uses:* S4, S5. *Operation:* eigenvalues of the extension tensor; 1D fill run. *Checked by:* `check_s2` in `scratch/check.py`: S2: min eig/max eig of tau D_e chi n n^T = -4.5e-16 (>= -1e-15 means PSD); S4: phi range during fill [0.000e+00, 1.000000]

### S7. Pores, Gibbs-Thomson and wetting unchanged

Wherever $P_m=1$, $\chi_e=0$, so $R_\phi$ is the S107 equation. Ice disks, flat fronts and energy tests without grains are therefore unchanged (4.1, 4.2). Across a wall layer, the integral of $\nabla\cdot\mathbf F_{ex}$ along the normal is the flux difference between the pore end ($P_m=1$) and the deep end ($S_m\to0$), which is 0. So the integrated wetting balance $W^2\partial_n\phi=\sqrt2W\cos\theta\,\phi(1-\phi)$ that sets $\theta$ (4.6) is unchanged; only where it applies moves, within the pore-side reach of $1-P_m$.

$$
\int_{-\infty}^{s_P}\partial_s(\mathbf F_{ex}\cdot\mathbf n_g)\,ds=\big[\tau_\phi D_e\chi_e\partial_s\phi\big]_{S_m\to0}^{P_m=1}=0
$$

*Uses:* S3, S4. *Operation:* integrate $\nabla\cdot\mathbf F_{ex}$ along $\mathbf n_g$ across the layer. *Checked by:* `check_s8` in `scratch/check.py`: S8: extension flux at deep end -> 0 ; at pore end (pore_mask = 1) = 0 ; so the integral of div F_ex across the layer is 0

### S8. Water and energy stay exact (4.3); no vapor extension

Only $R_\phi$ changes, and it is not a conservation law. The water and energy equations keep $F_0=\partial_tm_t$ and $\partial_te_t$ with the S107 fluxes, so their totals change only through boundary fluxes. The S119 term $\nabla d_g\cdot\nabla\rho_{v0}$ is dropped. In the water equation, any extension of $\rho_v$ would be either a flux, which would carry vapor through grains along $\mathbf n_g\otimes\mathbf n_g$ (a leak through impermeable grains), or a source, which would break 4.3. In grains, $\rho_v$ keeps the S107 behavior.

$$
\frac{d}{dt}\int_\Omega m_t\,dV=-\oint_{\partial\Omega}S_m\mathbf J\cdot\boldsymbol\nu\,dA,\qquad\frac{d}{dt}\int_\Omega e_t\,dV=-\oint_{\partial\Omega}(-k\nabla T_K+L_{sub}S_m\mathbf J)\cdot\boldsymbol\nu\,dA
$$

*Uses:* S4, given. *Operation:* inspection of the unchanged $R_m$, $R_e$. *Checked by:* none (No tool check: the two equations are identical to S107 (S078 S3 showed their conservation form). The new term is only in $R_\phi$.)

### S9. Vapor drawn by a grain-side fill

Filling the grain-side layer with ice takes water $\rho_iw\partial_t\phi$, which must arrive as vapor through $S_mD_v\nabla\rho_v$. In the quasi-static limit, with normal transport factor 1 (A4) and the length and time scaled by $\xi_g$ and $\tau_e$, the vapor equation is $\partial_\sigma(S_m\partial_\sigma r)=w\partial_T\phi/c_v$. I solved S5 in 1D from the FE nodal map (0 at grain nodes, linear over one element to the wall). The largest drop is $k_n/c_v$ with $k_n=0.3161$, the same on two grids. The residual gas $\int S_m(1-\phi)$ falls from $0.316\xi_g$ to $0.069\xi_g$ at $10\tau_e$ and $0.0155\xi_g$ at $60\tau_e$.

$$
\frac{\rho_v(0)-\rho_{v,min}}{\rho_{vs}}=\frac{k_n}{c_v},\qquad k_n=\max_t\int_{-\infty}^0\frac{1}{S_m}\int_{-\infty}^{s}w\,\partial_t\phi\,\tau_e\,\frac{ds'}{\xi_g}\frac{ds}{\xi_g}=0.3161
$$

*Uses:* S5, A4. *Operation:* quasi-static vapor balance; implicit 1D solve of S5; quadrature. *Checked by:* `check_s4` in `scratch/check.py`: S4: k_n = max c_v*(r(0)-r_min) = 0.3161 (N=1250), 0.3161 (N=2500) ; residual gas thickness /xi at T=0: 0.316, T=1: 0.215, T=10: 0.069, T=60: 0.0155

### S10. Lower bound on c_v (vapor stays positive, 4.8)

I require the drop of S9 to stay below $\epsilon_n\rho_{vs}$ with $\epsilon_n=1/4$, so $\rho_v\ge\tfrac34\rho_{vs}$ near saturation. Because $D_e\propto D_v\rho_{vs}$, the bound does not depend on $T$ or $\alpha_c$.

$$
c_v\ge\frac{k_n}{\epsilon_n}=1.264
$$

*Uses:* S9. *Operation:* impose $k_n/c_v\le\epsilon_n$ and solve for $c_v$. *Checked by:* `check_s5` in `scratch/check.py`: S5: ... LB = k_n/eps_n = 1.264 ...

### S11. Upper bound on c_v (grain side keeps up with the pore, 4.5)

The grain-side layer should follow the pore-edge $\phi$ with a lag $\tau_e/\tau_\phi\le\epsilon_e=0.1$, so that no gas layer opens under growing ice. With $\tau_\phi\ge\tau^{S041}_\phi/Q_{max}$ and $\tau^{S041}_\phi\ge W^3a_e(\rho_i-\rho_{vs})/(D_v\rho_{vs}d_0)$, $D_v$ and $\rho_{vs}$ cancel. The worst case takes $d_0$ at $T_{lo}$ and $\rho_{vs}/\rho_i$ at $T_{hi}$.

$$
c_v\le\frac{\epsilon_e\,a_e\,(1-\rho_{vs}(T_{hi})/\rho_i)\,W^3}{Q_{max}\,\xi_g^2\,d_0(T_{lo})}=4.933
$$

*Uses:* S4, S5, given. *Operation:* impose $\tau_e\le\epsilon_e\tau_\phi$; substitute the lower bound of $\tau_\phi$; solve for $c_v$. *Checked by:* `check_s5` in `scratch/check.py`: S5: Q on [0,s_cap]: min 1.0000, max 1.26596 ; d_0(T_lo) = 1.3305e-09 m ; ... UB = 4.933

### S12. Value rule for c_v

$c_v=2$ is 1.6 times the lower bound and 2.5 times below the upper bound for every $T$ and $\alpha_c$. One value serves every condition because both bounds are condition-free. Then $\tau_e$ is 5.8 s at $-80\,^\circ$C, 0.021 s at $-40\,^\circ$C and $3.9\times10^{-4}$ s at $0\,^\circ$C, and the worst lag over the grid is $\tau_e/\tau_\phi=0.0186$. The length factor needs no separate rule, because $\xi_g$ cancels in $D_e=\xi_g^2/\tau_e$.

$$
c_v=2,\qquad \tau_e=\frac{c_v\rho_i\xi_g^2}{D_v\rho_{vs}}\in[3.9\times10^{-4},5.8]\ \mathrm s,\qquad \max\frac{\tau_e}{\tau_\phi}=0.0186
$$

*Uses:* S10, S11. *Operation:* choose a value inside $[1.264,4.933]$; evaluate $\tau_e$ and $\tau_e/\tau_\phi$ on $T\in\{193,233,273\}$ K, $\alpha_c\in\{10^{-4},10^{-3},1\}$. *Checked by:* `check_s5` in `scratch/check.py`: S5: ... c_v = 2.0 inside: True ; tau_e [s] at (T, alpha_c): (193,0.0001) 5.78e+00, (233,0.0001) 2.12e-02, (273,0.0001) 3.92e-04 ; worst tau_e/tau_phi over grid = 0.0186 (<= eps_e = 0.1)

### S13. Contract fractions whose water equals the stored water

With the unclamped $\phi$ in $f_{ice}$ (S119.Q4) and $f_{gas}=wa_g$ (S119.Q2 option (a) as I read it, with the $a_g$ floor unchanged), the contract water equals $m_t$ identically, so the output water is conserved exactly as the stored water is. The stated excess is that the fractions sum to $w(1+\delta_a\phi)$, at most $\delta_a=10^{-5}$ above the pore weight. On the grain side of the layer, after the fill, $f_{gas}=w\delta_a$ under ice: no gas layer (4.5). Deep in a grain, $f_{ice}=\delta_w\phi\le10^{-6}$.

$$
f_{ice}=w\phi,\quad f_{gas}=wa_g,\quad m_t-(\rho_if_{ice}+\rho_vf_{gas})=0,\quad f_{ice}+f_{gas}-w=\delta_aw\phi\le\delta_a
$$

*Uses:* S8, given. *Operation:* multiply $w$ by $\phi$ and by $a_g$; form $\rho_if_{ice}+\rho_vf_{gas}$; expand $a_g$ for $\phi\in[0,1]$. *Checked by:* `check_s6` in `scratch/check.py`: S6: m_t - (rho_i f_ice + rho_v f_gas) = 0 ; f_ice + f_gas - w - delta_a w phi = 0 ; max excess over phi,w in [0,1]: delta_a

### S14. Local back maps and values in grains

Inverting S13 gives $w=f_{ice}+f_{gas}-\delta_af_{ice}$, then $\psi_s=S_m^{-1}((w-\delta_w)/(1-\delta_w))$ and $\phi=f_{ice}/w$, with guards. The round trip is exact to round-off. For harness inputs at grain nodes ($P_m=0$), the maps give $\psi_s=\phi=0$. The extension of S4 then carries the pore-edge value into the grain-side layer over a few $\tau_e$ (S9), while deep grain values stay 0. At pore nodes, $\phi_b=s_h/(1-\delta_as_h)$, clamped, which differs from the share by at most $10^{-5}$.

$$
w_b=\min(\max(f_{ice}+f_{gas}-\delta_af_{ice},\delta_w),1),\ \psi_b=S_m^{-1}\Big(\frac{w_b-\delta_w}{1-\delta_w}\Big),\ \phi_b=\min\Big(\max\Big(\frac{f_{ice}}{w_b},0\Big),1\Big)
$$

*Uses:* S13, S5. *Operation:* solve S13 for $w$, $\psi_s$, $\phi$; evaluate at harness inputs. *Checked by:* `check_s7` in `scratch/check.py`: S7: model states: max |S_m(psi_b)-S_m(psi)| = 4.4e-16, max |phi_b-phi| (S>1e-9) = 2.2e-16 ; harness (P, share) -> (psi_b, phi_b): (0,*)->(0,0); (1,0)->(1,0); (1,0.5)->(0.970196,0.500003); (1,1)->(0.964681,1.0)

### S15. Units and collected result

Every term of $F_0$ of $R_\phi$ and of $\nabla\cdot F_1$ is dimensionless, the bound entries are dimensionless, and $m_t$ and the contract water are in kg m$^{-3}$. The tuple holds the definitions ($D_e,\tau_e,\chi_e,N_\psi,G_e,\mathbf F_{ex}$), the new $R_\phi$, the contract and back maps, the two bounds (entries $\le0$), and the value of $c_v$.

$$
(R_{D_e},R_{\tau_e},R_{\chi_e},R_{N_\psi},R_{G_e},R_{F_{ex,x}},R_{F_{ex,y}},R_{F_{ex,z}},R_\phi,R_{f_{ice}},R_{f_{gas}},R_{water},R_{excess},R_{w_b},R_{\psi_b},R_{\phi_b})=0,\ \tfrac{k_n}{\epsilon_n}-c_v\le0,\ c_v-c_{v,max}\le0,\ c_v-2=0
$$

*Uses:* S4, S10, S11, S12, S13, S14. *Operation:* pint evaluation of each term; parse the tuple. *Checked by:* `check_units_all` in `scratch/check.py`: UNITS: R_phi F0 and div F1 all dimensionless: True ; UB factor W^3/(xi^2 d_0): True ; m_t and contract water: True kilogram / meter ** 3 ; RESULT: entries 19 ; undeclared []

## Result

$$
\begin{aligned}&R_\phi=w\tau_\phi(\partial_t\phi+G_{lim})+S_mf'-S_m\lambda_cg'U-F_{wet}-\nabla\cdot\big(S_mW^2\nabla\phi+\mathbf F_{ex}\big)=0,\quad \mathbf F_{ex}=\tau_\phi D_e\,\chi_e\,\frac{\nabla\psi_s\cdot\nabla\phi}{N_\psi}\nabla\psi_s,\\&D_e=\frac{D_v\rho_{vs}}{c_v\rho_i},\ \tau_e=\frac{\xi_g^2}{D_e},\ \chi_e=wS_m\min(\max(1-P_m,0),1),\ N_\psi=|\nabla\psi_s|^2+\frac{\delta_a^2}{\ell_s^2};\\&f_{ice}=w\phi,\ f_{gas}=wa_g,\ m_t=\rho_if_{ice}+\rho_vf_{gas},\ f_{ice}+f_{gas}=w(1+\delta_a\phi);\\&w_b=\min(\max(f_{ice}+f_{gas}-\delta_af_{ice},\delta_w),1),\ \psi_b=S_m^{-1}\Big(\frac{w_b-\delta_w}{1-\delta_w}\Big),\ \phi_b=\min(\max(f_{ice}/w_b,0),1);\\&\frac{k_n}{\epsilon_n}\le c_v\le\frac{\epsilon_ea_e(1-\rho_{vs}(T_{hi})/\rho_i)W^3}{Q_{max}\xi_g^2d_0(T_{lo})},\quad c_v=2\end{aligned}
$$

Graded SymPy form:

```
(D_e(x, y, z, t) - D_v(T_K(x, y, z, t))*rho_vs(T_K(x, y, z, t))/(c_v*rho_i), tau_e(x, y, z, t) - xi_g**2/D_e(x, y, z, t), chi_e(x, y, z, t) - w_wt(x, y, z, t)*S_sh(x, y, z, t)*Min(Max(1 - pore_mask(x, y, z), 0), 1), N_psi(x, y, z, t) - (Derivative(psi_s(x, y, z, t), x)**2 + Derivative(psi_s(x, y, z, t), y)**2 + Derivative(psi_s(x, y, z, t), z)**2 + delta_a**2/ell_s**2), G_e(x, y, z, t) - (Derivative(psi_s(x, y, z, t), x)*Derivative(phi(x, y, z, t), x) + Derivative(psi_s(x, y, z, t), y)*Derivative(phi(x, y, z, t), y) + Derivative(psi_s(x, y, z, t), z)*Derivative(phi(x, y, z, t), z))/N_psi(x, y, z, t), F_ex_x(x, y, z, t) - tau_phi(x, y, z, t)*D_e(x, y, z, t)*chi_e(x, y, z, t)*G_e(x, y, z, t)*Derivative(psi_s(x, y, z, t), x), F_ex_y(x, y, z, t) - tau_phi(x, y, z, t)*D_e(x, y, z, t)*chi_e(x, y, z, t)*G_e(x, y, z, t)*Derivative(psi_s(x, y, z, t), y), F_ex_z(x, y, z, t) - tau_phi(x, y, z, t)*D_e(x, y, z, t)*chi_e(x, y, z, t)*G_e(x, y, z, t)*Derivative(psi_s(x, y, z, t), z), w_wt(x, y, z, t)*tau_phi(x, y, z, t)*(Derivative(phi(x, y, z, t), t) + G_lim(x, y, z, t)) + S_sh(x, y, z, t)*f_dw(x, y, z, t) - S_sh(x, y, z, t)*lam_c(T_K(x, y, z, t))*g_tl(x, y, z, t)*U_s(x, y, z, t) - F_wet(x, y, z, t) - Derivative(S_sh(x, y, z, t)*W**2*Derivative(phi(x, y, z, t), x) + F_ex_x(x, y, z, t), x) - Derivative(S_sh(x, y, z, t)*W**2*Derivative(phi(x, y, z, t), y) + F_ex_y(x, y, z, t), y) - Derivative(S_sh(x, y, z, t)*W**2*Derivative(phi(x, y, z, t), z) + F_ex_z(x, y, z, t), z), f_ice(x, y, z, t) - w_wt(x, y, z, t)*phi(x, y, z, t), f_gas(x, y, z, t) - w_wt(x, y, z, t)*a_g(x, y, z, t), m_t(x, y, z, t) - (rho_i*f_ice(x, y, z, t) + rho_v(x, y, z, t)*f_gas(x, y, z, t)), f_ice(x, y, z, t) + f_gas(x, y, z, t) - w_wt(x, y, z, t)*(1 + delta_a*phi(x, y, z, t)), w_b(x, y, z, t) - Min(Max(f_ice(x, y, z, t) + f_gas(x, y, z, t) - delta_a*f_ice(x, y, z, t), delta_w), 1), psi_b(x, y, z, t) - ((2*Min((w_b(x, y, z, t) - delta_w)/(1 - delta_w), 1/2))**(1/m_sh)/2 + 1/2 - (2 - 2*Max((w_b(x, y, z, t) - delta_w)/(1 - delta_w), 1/2))**(1/m_sh)/2), phi_b(x, y, z, t) - Min(Max(f_ice(x, y, z, t)/w_b(x, y, z, t), 0), 1), k_n/eps_n - c_v, c_v - eps_e*a_e*(1 - rho_vs(T_hi)/rho_i)*W**3/(Q_max*xi_g**2*d_0(T_lo)), c_v - 2)
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Shift of the point where the wetting condition applies | The integrated wetting balance is unchanged (S7), but where $1-P_m>0$ on the pore side (within about one element, $h=0.15\,\mu$m, of the wall) the strong extension pins $\partial_n\phi\approx0$. The balance is then applied up to about $h$ farther into the pore: the contact angle is unchanged, but the wall is displaced by up to $h$, about $h/R_{cap}\approx1.5\%$ for a 10 um cap. This is comparable to the S087 allowance $\delta_g=h/2$. It is kept in the model, not removed. |
| $\delta_w$ water drawn by deep fill | Where the fill reaches $S_m<\delta_w$, the water needed is $\delta_w\rho_i\Delta\phi$. The ratio of what is needed to the vapor supply is $\delta_w\rho_i\xi_g^2/(\tau_eD_v\rho_{vs})=\delta_w/c_v=5\times10^{-7}$. |
| Vapor storage during the fill | Neglected in the quasi-static estimate of S9. Its ratio to the ice term is $a_g\rho_v/\rho_i\le\rho_{vs}(T_{hi})/\rho_i=5\times10^{-6}$. |
| Lag of the grain-side layer behind the pore edge | At most $\tau_e/\tau_\phi=0.0186$ over the grid (S12). The transient gas under ice that grows toward a grain is about $0.02\,\xi_g/2$. |
| Residual gas after the conversion fill | $\int S_m(1-\phi)\,ds=0.069\,\xi_g$ at $10\tau_e$ and $0.0155\,\xi_g$ at $60\tau_e$ (S9). $60\tau_e$ is at most 6 minutes, at $-80\,^\circ$C. |
| Contract excess and harness back-map error | Kept and stated: $f_{ice}+f_{gas}-w=\delta_aw\phi\le10^{-5}$, and $\phi_b-s_h\le\delta_as_h^2/(1-\delta_a)\le10^{-5}$ for harness inputs. |
| Projector cutoff deep in grains | The floor $\delta_a/\ell_s$ turns $\mathbf F_{ex}$ off below about $\ell_s\ln(1/(2\delta_a))=6.6\,\mu$m. There $S_m\sim e^{-44}$, so no fraction or flux depends on $\phi$. |
| Deep-grain $\rho_v$ rescaling when $\phi$ fills | Where the fill completes, the local $wa_g\rho_v$ is kept, so $\rho_v$ rises by $a_{g,old}/a_{g,new}\le1/\delta_a$. This is the same as inside pore ice in S107. It is bounded by $\rho_{vs}(T_{hi})/\delta_a=485$ kg m$^{-3}<\rho_i$, and $\rho_v$ has no meaning there. |

## Questions

- {'to': 'foreman', 'text': "Inputs: the S119 answer, its questions and the *choice.json were not in inputs/ (only S047, S078, S087, S091, S103, S107, the brief and parameters.json). I read S119.Q2 option (a) as f_gas = w a_g, with the excess delta_a w phi stated, and Q4 as f_ice = w phi, unclamped. I replaced S119's chi_p relaxation term and its grad d_g terms with one divergence-form normal extension flux in F_1 of R_phi. Please confirm this reading of option (a) before the model file is written."}
- {'to': 'foreman', 'text': "Known limit, a hypothesis to test: when ice already touches a grain at t = 0, the local maps give phi = 0 at grain nodes. Filling the grain-side layer then needs about rho_i xi_g/2 of water per wall area. The c_v bounds assume that this vapor arrives through gas (A4). Under ice in contact, that water can only come from the psi_s snap release on the pore side (S103 S13), carried through ice where a_g = delta_a. The fill may then be starved and slowed by G_lim, leaving a thin gas layer for longer than 60 tau_e. Options: (a) accept, and test it with the 'no gas layer' and 'ice bridge' tests; (b) add a harness initialization that solves psi_s and the phi extension before t = 0 (nonlocal, as in the brief's experiment); (c) have me derive a water-neutral initial fill. Which one?"}
- {'to': 'foreman', 'text': 'Hypothesis, not shown: the cause of brief item 12.3 (phi leaving its range by about 1% next to grains) is the conversion gas layer plus the psi_s snap at the first step. With this change, the output water equals the stored water identically (S13), so the second half of 12.3 is fixed by construction. The out-of-range phi should be retested.'}
- {'to': 'foreman', 'text': 'Numerics: tau_phi D_e / W^2 = tau_phi/tau_e (xi_g/W)^2 reaches about 3e5 at -80 C with alpha_c = 1e-4. The grain-side rows of R_phi are therefore stiff. This is fine for implicit stepping, but the Newton and linear solver tolerances for phi near walls may need checking. F_ex depends on rho_v and T_K through tau_phi and D_e, and the generator must include those Jacobian terms.'}

