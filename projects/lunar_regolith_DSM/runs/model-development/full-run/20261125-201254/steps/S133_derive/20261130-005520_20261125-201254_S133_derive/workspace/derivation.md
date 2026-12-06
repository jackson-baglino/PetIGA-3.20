# 20261125-201254_S133_derive

Run `20261130-005520_20261125-201254_S133_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> One derivation step: re-derive only the model's conversion from the output contract into its fields (from_contract), starting from the S123 model. Change nothing else. (1) psi_s: S123 computes psi_s from the ice and gas fractions, so inside ice with no grain it sits near 0.96 instead of its no-grain value. That leaves a jump at every ice surface. Newton then moves psi_s and rho_v so far at the first step that its line search rejects the update (diagnosis of 2026-11-30, item 1). Derive an initial psi_s that solves psi_s's own equation for the given grain geometry and does not depend on the ice; S107 gave psi_s = 1 where there is no grain. Show that its residual vanishes at t = 0. (2) Ice field inside grains: S123 sets it to 0 at every grid point inside the grain mask. Under the smoothed grain indicator this leaves a gas layer under ice that touches a grain (brief section 12, items 2 and 3). Derive an initial extension of the ice field into the grain from the pore-side values along the surface normal, as brief section 12.2 describes. Derive it so that the back map returns the given ice and gas fractions, and the ice field stays in [0, 1]. For each change, state the residual it leaves in each equation at t = 0 and its effect on the stored water and energy. Do not change the extension term in the equations; a later step handles it.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\psi_s$ | field psi_s(x,y,z,t): smoothed pore indicator, solution of $\psi_s-\nabla\cdot(\ell_s^2\nabla\psi_s)=P_m$ (S123, unchanged) | 1 | 0.9 | introduced |
| $\phi$ | field phi(x,y,z,t): ice phase field (S123, unchanged equation) | 1 | 0.5 | introduced |
| $\psi_s^0$ | initial psi_s(x,y,z): the unique solution of the psi_s equation for the given pore_mask, with the run's boundary conditions for psi_s; it does not depend on the ice | 1 | 0.9 | introduced |
| $\phi^0$ | initial phi(x,y,z): $\phi_b$ where the contract reports pore space; in $\Omega_g$, the value of $\phi_b$ at the pore-side exit point of the ascent curve of $\psi_s^0$ | 1 | 0.5 | introduced |
| $P_m$ | geometry input pore_mask(x,y,z): 1 in pore, 0 in grain | 1 | 1 | introduced |
| $\ell_s$ | smoothing length of psi_s, $\sqrt{h_mR_{gmin}}$ (S123 resolution length) | $\mathrm{m}$ | 6.12e-07 | introduced |
| $I$ | contract ice volume fraction given at t = 0, ice_fraction(x,y,z) | 1 | 0.4 | introduced |
| $G$ | contract gas volume fraction given at t = 0, gas_fraction(x,y,z) | 1 | 0.4 | introduced |
| $w_b$ | S123 pore weight from the contract, $\min(\max(I+G-\delta_aI,\delta_w),1)$ (unchanged) | 1 | 1 | introduced |
| $\phi_b$ | S123 local back map of phi, $\min(\max(I/w_b,0),1)$ (unchanged) | 1 | 0.5 | introduced |
| $\chi_g$ | indicator of the extension set $\Omega_g$: 1 where $I+G-\delta_aI<\delta_w$ (the contract reports no pore space), else 0 | 1 | 0.3 | introduced |
| $\delta_a$ | gas-factor floor (S087), 1e-5 | 1 | 1e-05 | introduced |
| $\delta_w$ | storage-weight floor (S087), 1e-6 | 1 | 1e-06 | introduced |
| $\xi_g$ | wall-indicator width (S087), 0.15 um | $\mathrm{m}$ | 1.5e-07 | introduced |
| $S_m$ | sharpened wall indicator $S_m(\psi_s)$ (S087) | 1 | 1 | introduced |
| $w$ | storage weight $\delta_w+(1-\delta_w)S_m$; $w^0$ is its value at $\psi_s^0$ | 1 | 1 | introduced |
| $a_g$ | floored gas factor $\delta_a+(1-\delta_a)\min(\max(1-\phi,0),1)$ | 1 | 0.5 | introduced |
| $m_t$ | stored water per volume $w(\rho_i\phi+a_g\rho_v)$ | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $e_t$ | stored energy per volume $C_v(T_K-T_0)+L_{sub}wa_g\rho_v$ | $\mathrm{J\,m^{-3}}$ | 1e+03 | introduced |
| $s$ | coordinate along the wall normal, 0 at a flat wall, negative in the grain | $\mathrm{m}$ | 1e-07 | introduced |
| $\mathbf X(\mathbf x)$ | exit point: where the ascent curve $d\mathbf x/d\sigma=\nabla\psi_s^0/\|\nabla\psi_s^0\|$ from a grain point $\mathbf x$ first leaves $\Omega_g$ | $\mathrm{m}$ | 1e-06 | introduced |
| $\Omega_g$ | extension set, where $\chi_g=1$ | 1 | 1 | introduced |
| $\kappa_g$ | grain-surface curvature (sum of principal curvatures), at most $1/R_{gmin}$ | $\mathrm{m^{-1}}$ | 4e+05 | introduced |
| $\Delta m$ | change of the initial stored water per volume caused by a change, relative to S123 | $\mathrm{kg\,m^{-3}}$ | 0.009 | introduced |
| $\Delta e$ | change of the initial stored energy per volume caused by a change, relative to S123 | $\mathrm{J\,m^{-3}}$ | 1e+03 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from $-80$ to $0\,^\circ$C with differences of order 1 K (given).
- **A2.** A2: $\psi_s^0$ uses the boundary conditions the run applies to $\psi_s$ (natural zero flux, or periodic). The harness input has $I=G=0$ at grain nodes and $I+G=P_m$ at pore nodes.
- **A3.** A3: The 'surface normal' of brief 12.2 is taken as the model's own normal, the ascent direction of $\psi_s^0$. For disks and spheres it equals the closest-point normal. Points on a saddle separatrix of $\psi_s^0$ (a measure-zero set) take either neighboring value.

## Derivation

### S1. Why the S123 psi_s back map makes Newton fail

S123 inverts $w$ from $I+G-\delta_aI$. In pure ice, $w_b=1-\delta_a$ maps to $\psi_s=0.9647$; in gas, it maps to 1. The first solve replaces $\psi_s$ by its elliptic solution, so $w$ jumps by $\delta_a$ inside ice. Because $m_t$ is conserved, $\phi$ or $\rho_v$ must absorb $\rho_i\delta_a$, which is 1.9 to $1.5\times10^4$ times $\rho_{vs}$. That is the rejected first update.

$$
\psi_b(1,0)=0.9647,\ \psi_b(0,1)=1,\quad \frac{\rho_i\,\Delta w}{\rho_{vs}}=\frac{\rho_i\delta_a}{\rho_{vs}(T)}\in[1.89,\,1.49\times10^4]
$$

*Uses:* given. *Operation:* evaluate the S123 back map at $(I,G)=(1,0)$ and $(0,1)$; form $\rho_i\Delta w/\rho_{vs}$. *Checked by:* `check_s1` in `scratch/check.py`: S1: psi_b(ice) = 0.9647, psi_b(gas) = 1.0000, w(ice) = 0.99999000, dw = 1.000e-05, rho_i dw = 9.190e-03 kg/m3 ; T=193.15: rho_i*dw/rho_vs = 1.49e+04; T=273.15: rho_i*dw/rho_vs = 1.89

### S2. Initial psi_s: the solution of its own equation

I define $\psi_s^0$ as the solution of the $\psi_s$ equation with the given $P_m$ and the run's boundary conditions for $\psi_s$. Its weak form $\int(\psi v+\ell_s^2\nabla\psi\cdot\nabla v)=\int P_mv$ is coercive on $H^1$, so the solution is unique (Lax–Milgram). Its data are $P_m$ only, so it does not depend on the ice. With no grain, $\psi_s^0=1$ (the S107 value). At a flat wall, the closed form satisfies both sides and is $C^1$.

$$
\psi_s^0-\ell_s^2\nabla^2\psi_s^0-P_m=0;\quad P_m\equiv1\Rightarrow\psi_s^0=1;\quad \psi_s^0=\tfrac12e^{s/\ell_s}\ (s<0),\ 1-\tfrac12e^{-s/\ell_s}\ (s>0)
$$

*Uses:* given, A2. *Operation:* definition; substitution into $R_\psi$. *Checked by:* `check_s2` in `scratch/check.py`: S2: no-grain residual = 0 ; flat wall residual grain side = 0, pore side = 0 ; jump of psi at wall = 0, jump of dpsi/ds = 0

### S3. psi_s never moves: no snap, w_dt = 0

The $\psi_s$ equation has no time derivative, and its data $P_m$ are fixed. By the uniqueness of S2, $\psi_s(t)=\psi_s^0$ for all $t$, so $\dot w=(1-\delta_w)S_m'\partial_t\psi_s=0$. The $\psi_s$ rows are linear and decoupled. Their discrete residual at $t=0$ is zero, so Newton's first update of $\psi_s$ is zero, and the S1 transfer does not occur.

$$
R_\psi|_{t=0}=0,\qquad \psi_s(\mathbf x,t)=\psi_s^0(\mathbf x),\qquad \dot w=(1-\delta_w)S_m'\,\partial_t\psi_s=0
$$

*Uses:* S2. *Operation:* uniqueness of the time-independent problem; substitute $\partial_t\psi_s=0$ into $\dot w$. *Checked by:* `check_s3` in `scratch/check.py`: S3: w_dt at psi_s_t = 0 -> 0

### S4. psi_s^0 has no maximum inside a grain

By the maximum principle, $0<\psi_s^0\le1$ whenever some pore exists. Inside a grain, $P_m=0$, so $\nabla^2\psi_s^0=\psi_s^0/\ell_s^2>0$, and $\psi_s^0$ has no local maximum there. With zero-flux walls, the Hopf lemma excludes a boundary maximum. So every ascent curve of $\psi_s^0$ from a grain point leaves the grain, except on a measure-zero set (saddle separatrices). A 2D finite-difference solve confirms this.

$$
\nabla^2\psi_s^0=\frac{\psi_s^0}{\ell_s^2}>0\ \text{in }\{P_m=0\}\ \Rightarrow\ \text{no interior maximum}
$$

*Uses:* S2. *Operation:* strong maximum principle applied to S2 in $\{P_m=0\}$; 2D numerical solve (disk grain, $R=2\,\mu$m, $h=0.05\,\mu$m). *Checked by:* `check_s4` in `scratch/check.py`: S4: max |discrete residual| = 6.22e-13 ; psi range [0.0937, 0.9996] ; min psi in grain = 9.374e-02 > 0 ; min lap psi on interior grain nodes = 2.500e+11 1/m2 (>0) ; local maxima of psi inside grain: 0

### S5. Pore points: the S123 phi map, kept

Where the contract reports pore space, $\phi^0=\phi_b$ as in S123. With the geometric $w^0$, the forward map returns the given fractions scaled by one factor $w^0/w_b$. This factor is 1 wherever the smoothed geometry matches the given pore weight, for $G\ge\delta_aI$. In pure ice ($G=0$), the clamp gives $f_{gas}=w^0\delta_a$, the known floor excess.

$$
f_{ice}=\frac{w^0}{w_b}I,\qquad f_{gas}=\frac{w^0}{w_b}G\qquad(G\ge\delta_aI)
$$

*Uses:* given, S2. *Operation:* substitute $\phi=I/w_b$ and $w_b=I+G-\delta_aI$ into $f_{ice}=w\phi$, $f_{gas}=wa_g$. *Checked by:* `check_s5` in `scratch/check.py`: S5: f_ice - (w0/w_b) I = 0 ; f_gas - (w0/w_b) G = 0 (for G >= delta_a I)

### S6. Extension set chosen so the back map stays exact on model states

I extend only where the contract reports less than the floor pore space, $I+G-\delta_aI<\delta_w$. Gridded grain input ($I=G=0$) falls in this set. On any model state, $I+G-\delta_aI=w\ge\delta_w$, so model output never falls in it, and the S123 back map returns $\phi$ exactly everywhere, including grain-side nodes.

$$
\chi_g=\mathbb 1\big[I+G-\delta_aI<\delta_w\big],\qquad (I+G-\delta_aI)\big|_{\text{model}}=w\ge\delta_w,\qquad \phi_b\big|_{\text{model}}=\phi
$$

*Uses:* S5. *Operation:* substitute $f_{ice}=w\phi$, $f_{gas}=wa_g$ into $I+G-\delta_aI$ and into $\phi_b$. *Checked by:* `check_s6` in `scratch/check.py`: S6: on model states I + G - delta_a I = w (>= delta_w, so never in Omega_g) ; back map phi = phi

### S7. Extension along the model's own normal

In $\Omega_g$, each point takes $\phi_b$ at the exit point $\mathbf X(\mathbf x)$ of its ascent curve of $\psi_s^0$. These curves are the lines of $\mathbf n_g=\nabla\psi_s/|\nabla\psi_s|$, the normal the extension term uses (S120 S2). By S4, the exit point exists almost everywhere. Being constant along these curves is the PDE $\nabla\psi_s^0\cdot\nabla\phi^0=0$, with inflow data $\phi_b$ on the pore side.

$$
\phi^0(\mathbf x)=\phi_b(\mathbf X(\mathbf x)),\quad\text{i.e.}\quad \chi_g\,\nabla\psi_s^0\cdot\nabla\phi^0=0,\quad (1-\chi_g)(\phi^0-\phi_b)=0
$$

*Uses:* S4, S6, A3. *Operation:* definition by characteristics of $\nabla\psi_s^0\cdot\nabla\phi^0=0$. *Checked by:* none (A definition. Its consequences are checked in check_s8 (range, agreement with closest-point normals) and check_s9 ($F_{ex}=0$).)

### S8. phi^0 stays in [0, 1]

Each extended value is a value of $\phi_b\in[0,1]$, or a convex combination of such values at the exit point (B-spline and bilinear bases are nonnegative and sum to 1). So $0\le\phi^0\le1$ and no new extrema appear. In the 2D test, all 5020 grain nodes found an exit point. For a disk, the ascent curves are radial and match the closest-point normals, except at the 0.8% of nodes that lie on the contact-line discontinuity.

$$
0\le\min\phi_b\le\phi^0\le\max\phi_b\le1
$$

*Uses:* S7, S5. *Operation:* convexity of the interpolation; 2D ascent-curve tracing compared with the closest-point (EDT) extension. *Checked by:* `check_s8` in `scratch/check.py`: S8: grain nodes 5020, exits not found 0 ; phi0 range [0.000000, 1.000000] ; ascent vs closest point: fraction |diff|>0.5 = 0.0080, median |diff| = 0.0e+00

### S9. Residuals at t = 0 in each equation

$R_\psi=0$ by S3. In $R_\phi$, $G_e\propto\nabla\psi_s\cdot\nabla\phi=0$ in $\Omega_g$, so $\mathbf F_{ex}=0$: the unchanged extension term starts at its steady state. Under ice ($\phi^0=1$) or gas ($\phi^0=0$), $f'$, $g'$ and $F_{wet}$ vanish and $\nabla\phi^0=0$ across the wall, so the gas-layer forcing of S123 is gone. What remains is the pore-side residual of the given state and, at contact lines, the $S_m$-weighted terms. $R_m$ and $R_e$ gain no $\dot w$ source (S3); their spatial parts are those of the given $\rho_v$, $T$.

$$
\mathbf F_{ex}\big|_{t=0}=\tau_\phi D_e\chi_e\frac{\nabla\psi_s^0\cdot\nabla\phi^0}{N_\psi}\nabla\psi_s^0=0,\quad \big(S_mf'-S_m\lambda_cg'U-F_{wet}\big)\big|_{\phi\in\{0,1\}}=0
$$

*Uses:* S3, S7. *Operation:* substitute $\nabla\psi_s\cdot\nabla\phi=0$ into $\mathbf F_{ex}$; evaluate the local terms at $\phi\in\{0,1\}$. *Checked by:* `check_s9` in `scratch/check.py`: S9: F_ex_x with grad phi . grad psi = 0 -> 0 ; local terms at phi=1: 0, at phi=0: 0

### S10. Stored water: effect of the extension

Since $\partial m_t/\partial\phi=w(\rho_i-(1-\delta_a)\rho_v)$, the extension adds $\Delta m$ in $\Omega_g$ compared with the S123 zero fill. At a flat wall, $\int_{-\infty}^0S_m\,ds=\xi_g/2$ and $\int(S_m-H)\,ds=0$. So the extended model's ice water equals the input ice water, up to the $\delta_w$ term. S123 was short by $\rho_i\phi_e\xi_g/2$ per contact area.

$$
\Delta m=w^0\big(\rho_i-(1-\delta_a)\rho_v\big)\phi^0\ \text{in }\Omega_g,\qquad \int_{-\infty}^{\infty}\big(S_m(\psi_s^0)-H(s)\big)ds=\frac{\xi_g}{2}-\frac{\xi_g}{2}=0
$$

*Uses:* S7, S2. *Operation:* differentiate $m_t$ in $\phi$; integrate the flat-wall $S_m(\psi_s^0)$ along $s$. *Checked by:* `check_s10` in `scratch/check.py`: S10: S_m grain side = exp(s/xi_g)/2, pore side = 1 - exp(-s/xi_g)/2 ; int_(-oo,0) S ds = xi_g/2 ; int_0^oo (S-1) ds = -xi_g/2 ; net = 0 ; dm_t/dphi = w*(delta_a*rho_v + rho_i - rho_v)

### S11. Stored energy: effect of the extension

I differentiate $e_t$ in $\phi$ at fixed $w$, $T_K$ and $\rho_v$. The sensible part is at most $0.9$ MJ m$^{-3}$ per kelvin of $T_K-T_0$ at the wall ($w=1/2$). The latent part is at most $6.9$ kJ m$^{-3}$. Both apply only in $\Omega_g$ weighted by $w^0$, and both are zero for $T_K=T_0$ and $\rho_v\to0$.

$$
\Delta e=w^0\Big[(c_i\rho_i-C_g)(T_K-T_0)-L_{sub}(1-\delta_a)\rho_v\Big]\phi^0\ \text{in }\Omega_g
$$

*Uses:* S7. *Operation:* differentiate $e_t$ in $\phi$; evaluate the sizes. *Checked by:* `check_s11` in `scratch/check.py`: S11: de_t/dphi = w*(C_g*T_0 - C_g*T_K + L_sub*delta_a*rho_v - L_sub*rho_v - T_0*c_i*rho_i + T_K*c_i*rho_i) ; ... sizes at w=1/2: sensible 8.998e+05 J/m3/K, latent 6.863e+03 J/m3

### S12. Stored water and energy: effect of the new psi_s

Compared with S123's initial $w=w_b$, the new weight changes $m_t$ and $e_t$ by $(w^0-w_b)$ times $\partial_w m_t$ and $\partial_w e_t$. In bulk ice, $w^0-w_b=\delta_a$ (relative $10^{-5}$). At flat walls the net is zero (S10). S123 also reached this state, but only through its first-step snap. The equations then conserve the totals exactly from $t=0$, because they are unchanged.

$$
\Delta m=(w^0-w_b)(\rho_i\phi+a_g\rho_v),\quad \Delta e=(w^0-w_b)\big[(c_i\rho_i\phi+C_g(1-\phi)-c_r\rho_r)(T_K-T_0)+L_{sub}a_g\rho_v\big]
$$

*Uses:* S3, S10. *Operation:* differentiate $m_t$, $e_t$ in $w$; evaluate $w^0-w_b$ in bulk ice. *Checked by:* `check_s12` in `scratch/check.py`: S12: bulk ice (w0 - w_b) = 1.000e-05 -> relative water change 1.0e-05 ; latent part ratio rho_vs/rho_i at 273 K = 5.28e-06

### S13. Curved grains: the remaining geometric shift

At a convex grain, $\psi_s^0$ moves the wall into the grain by $\ell_s^2\kappa_g/2$. Once the ice fills the grain side, the model's ice exceeds the input by this shift times the contact area. In the 2D test this is $+2.2\%$ of the ice, compared with $-1.1\%$ for the S123 zero fill, and it matches the prediction to 1%. The shift is S087's $\delta_g$ allowance ($\le h/2$ at $R_{gmin}$), not a new error.

$$
\int\big(w^0\phi^0-I\big)dA\approx\frac{\ell_s^2\kappa_g}{2}\,\phi_e\,\ell_{contact}
$$

*Uses:* S10, S8. *Operation:* 2D node sums of $w^0\phi^0$ against the input $I$; compare with $\ell_s^2\kappa_g/2\times$ contact arc. *Checked by:* `check_s13` in `scratch/check.py`: S13: extended - input = 5.839e-13 m2 ; predicted ell_s^2 kappa/2 * arc = 5.890e-13 m2 ; ice volume per depth [m2]: input 2.6025e-11, extended 2.6609e-11 (rel +2.24e-02), zero-fill 2.5747e-11 (rel -1.07e-02)

### S14. Collected result and units

The initialization is the tuple below, set to zero at $t=0$. Entries 1 and 2 give $\psi_s$, and entries 3 to 5 give $\phi$. $\rho_v$ and $T_K$ keep their S123 maps, and the equations are unchanged. Every term of entry 2 is dimensionless, and entry 5 has units of m$^{-2}$.

$$
\Big(\psi_s|_{t=0}-\psi_s^0,\ \psi_s^0-\ell_s^2\nabla^2\psi_s^0-P_m,\ \phi|_{t=0}-\phi^0,\ (1-\chi_g)(\phi^0-\phi_b),\ \chi_g\nabla\psi_s^0\cdot\nabla\phi^0\Big)=0
$$

*Uses:* S2, S5, S6, S7. *Operation:* collect; pint evaluation of each term. *Checked by:* `check_units` in `scratch/check.py`: UNITS: R_psi terms ['dimensionless', 'dimensionless', 'dimensionless'] ; extension condition 1 / meter ** 2 ; dm/dphi kilogram / meter ** 3 ; de/dphi terms ['joule / meter ** 3', 'joule / meter ** 3']

## Result

$$
\Big(\psi_s|_{t=0}-\psi_s^0,\ \ \psi_s^0-\ell_s^2\nabla^2\psi_s^0-P_m,\ \ \phi|_{t=0}-\phi^0,\ \ (1-\chi_g)(\phi^0-\phi_b),\ \ \chi_g\,\nabla\psi_s^0\cdot\nabla\phi^0\Big)=0
$$

Graded SymPy form:

```
(psi_s(x, y, z, 0) - psi_s0(x, y, z), psi_s0(x, y, z) - ell_s**2*(Derivative(psi_s0(x, y, z), x, x) + Derivative(psi_s0(x, y, z), y, y) + Derivative(psi_s0(x, y, z), z, z)) - pore_mask(x, y, z), phi(x, y, z, 0) - phi0(x, y, z), (1 - chi_g(x, y, z))*(phi0(x, y, z) - phi_b(x, y, z)), chi_g(x, y, z)*(Derivative(psi_s0(x, y, z), x)*Derivative(phi0(x, y, z), x) + Derivative(psi_s0(x, y, z), y)*Derivative(phi0(x, y, z), y) + Derivative(psi_s0(x, y, z), z)*Derivative(phi0(x, y, z), z)))
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Geometric wall shift at curved grains | $\ell_s^2\kappa_g/2\le h/2$ per contact area (S087 $\delta_g$). It gave $+2.2\%$ of the ice in a 2D test with $R=2\,\mu$m. It is kept, not removed; it belongs to $w(\psi_s)$, which this step does not change. |
| $\delta_w$ ice deep in grains | The extension fills whole grains, which adds $\delta_w\rho_i\phi^0$ per grain volume, relative $\le10^{-6}$. It is kept. |
| Gas floor in pure ice | $f_{gas}=w^0\delta_a$ where $G=0$, an excess of $10^{-5}$ in volume and $\delta_a\rho_v/\rho_i\le5\times10^{-11}$ in water. This is the known S120 excess, unchanged. |
| Discrete undershoot of $\psi_s^0$ with quadratic splines | The continuum and finite-difference solutions lie in $(0,1]$. With an IGA mass matrix, small undershoots below 0 deep in grains are possible, but $S_m$ clamps $\psi_s$, so no term changes. This was not measured on the IGA discretization. |
| Contact-line points where ascent and closest-point normals disagree | 0.8% of grain nodes in the 2D test, all on the discontinuity line of the extended contact-line value, where both choices are equally valid. |

## Questions

- {'to': 'foreman', 'text': "Both initializations are nonlocal: psi_s^0 is one linear solve of the (decoupled) psi_s rows, and phi^0 is a transport sweep along the ascent curves of psi_s^0 over the grain nodes where I + G - delta_a I < delta_w. The from_contract format holds only local expressions. Should the model file get an 'initialize' entry (solve the psi_s rows first, then extend phi), or should the harness do this outside the model? The local fallback psi_s = pore_mask leaves the residual -ell_s^2 lap(pore_mask) and does not meet the work order."}
- {'to': 'foreman', 'text': "I read 'the back map returns the given ice and gas fractions' as follows: the S123 back map stays exact on every model state (S6), and the forward map of the initial state returns (w0/w_b)(I, G) at pore points (S5). With psi_s tied to the geometry, the forward map cannot return the given fractions exactly within ell_s of a wall. Please confirm this reading."}
- {'to': 'foreman', 'text': 'May the harness use the closest-point (EDT) extension in place of ascent-curve tracing? They agree exactly for disks and spheres. Elsewhere, closest-point normals leave G_e != 0 and therefore a small F_ex at t = 0.'}

