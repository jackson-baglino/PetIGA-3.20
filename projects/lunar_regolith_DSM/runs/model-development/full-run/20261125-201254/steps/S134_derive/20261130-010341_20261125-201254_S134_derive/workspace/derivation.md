# 20261125-201254_S134_derive

Run `20261130-010341_20261125-201254_S134_derive` · status **blocked** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> One derivation step: re-derive from_contract as LOCAL expressions only, starting from S123 and S133. Change nothing else; leave the extension term in the equations as it is (a later step handles it). Per the answers to S133.Q1-Q3: no initialize entry and no harness extension. from_contract may use only the contract quantities, pore_mask and grad pore_mask at the same point; take normals from grad pore_mask. (1) psi_s: make it independent of the ice and exactly equal to its no-grain value where no grain is near (as in the Gibbs-Thomson tests). Near grains, state and bound the residual in psi_s's own equation at t = 0 and the psi_s change it causes at the first step. (2) Ice field on the grain side of the diffuse grain surface: derive a local extension from the local values and the normal. It must leave no gas layer under ice that touches a grain (brief 12.2) and keep the ice field in [0, 1]. (3) Round trip: the back map must be exact on every state. The forward map must return the given fractions exactly at pore points away from walls. In the wall band, bound the departure and show that the water counted through the output fractions stays conserved. For each change, state the residual at t = 0 in each equation and the effect on stored water and energy. Keep the checks self-contained and fast.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\psi_s$ | field psi_s(x,y,z,t): smoothed pore indicator, solution of $\psi_s-\nabla\cdot(\ell_s^2\nabla\psi_s)=P_m$ (S123, unchanged) | 1 | 0.9 | introduced |
| $\phi$ | field phi(x,y,z,t): ice phase field (S123, unchanged) | 1 | 0.5 | introduced |
| $P_m$ | geometry input pore_mask(x,y,z): 1 in pore, 0 in grain | 1 | 1 | introduced |
| $\psi^E$ | psi_E(x,y,z): exact solution of the psi_s equation for the given $P_m$ (S133's $\psi_s^0$); the value $\psi_s$ takes after the first solve | 1 | 0.9 | introduced |
| $\Delta\psi$ | first-step change of psi_s, $\psi^E-P_m$ | 1 | 0.1 | introduced |
| $\Delta w$ | first-step change of the storage weight, $w(\psi^E)-w(P_m)$ | 1 | 0.1 | introduced |
| $R_\psi$ | residual of the psi_s equation at t = 0 | 1 | 0.1 | introduced |
| $d$ | distance from a point to the nearest wall (grain surface) | $\mathrm{m}$ | 1e-06 | introduced |
| $s$ | signed coordinate along the wall normal, 0 at a flat wall, negative in the grain | $\mathrm{m}$ | 1e-07 | introduced |
| $\ell_s$ | smoothing length of psi_s, $\sqrt{h_mR_{gmin}}$ (S123) | $\mathrm{m}$ | 6.12e-07 | introduced |
| $\xi_g$ | width of the sharpened wall indicator (S123) | $\mathrm{m}$ | 1.5e-07 | introduced |
| $h$ | mesh spacing (S123) | $\mathrm{m}$ | 1.5e-07 | introduced |
| $m$ | sharpening exponent $\ell_s/\xi_g$ (S123) | 1 | 4.08 | introduced |
| $S_m(\psi)$ | sharpened wall indicator of S123 | 1 | 1 | introduced |
| $w$ | storage weight $\delta_w+(1-\delta_w)S_m(\psi_s)$ (S123) | 1 | 1 | introduced |
| $\delta_a$ | gas-factor floor (S087), 1e-5 | 1 | 1e-05 | introduced |
| $\delta_w$ | storage-weight floor (S087), 1e-6 | 1 | 1e-06 | introduced |
| $I$ | contract ice volume fraction ice_fraction(x,y,z,t) | 1 | 0.4 | introduced |
| $G$ | contract gas volume fraction gas_fraction(x,y,z,t) | 1 | 0.4 | introduced |
| $w_b$ | S123 pore weight read from the contract, $\min(\max(I+G-\delta_aI,\delta_w),1)$ | 1 | 1 | introduced |
| $\phi_b$ | S123 back map of phi, $\min(\max(I/w_b,0),1)$ | 1 | 0.5 | introduced |
| $\phi_g$ | value a local map would assign to phi at a grain point where $I=G=0$ | 1 | 0.5 | introduced |
| $\phi_e$ | ice field at the pore-side edge of a wall | 1 | 1 | introduced |
| $f_{ice}$ | output ice fraction $w\phi$ (S120) | 1 | 0.4 | introduced |
| $f_{gas}$ | output gas fraction $wa_g$ (S120) | 1 | 0.4 | introduced |
| $a_g$ | floored gas factor $\delta_a+(1-\delta_a)\min(\max(1-\phi,0),1)$ (S123) | 1 | 0.5 | introduced |
| $m_t$ | stored water per volume $w(\rho_i\phi+a_g\rho_v)$ (S123) | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $\rho_i$ | ice density, parameters.json | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $\rho_v$ | field rho_v(x,y,z,t): vapor density | $\mathrm{kg\,m^{-3}}$ | 0.001 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density over flat ice (S123 law) | $\mathrm{kg\,m^{-3}}$ | 0.001 | introduced |
| $D_v(T)$ | vapor diffusivity in air (S123 law) | $\mathrm{m^{2}\,s^{-1}}$ | 2e-05 | introduced |
| $\Delta t_{snap}$ | first time step below which the first-step psi_s change forces $\rho_v<0$ under ice that touches a grain (order estimate) | $\mathrm{s}$ | 6 | introduced |
| $L_{sub}$ | latent heat of sublimation, parameters.json | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $c_i$ | specific heat of ice, parameters.json | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 1.96e+03 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; the temperature range and conditions of the brief (given).
- **A2.** A2: At grain points, the contract input has $I=G=0$ and $P_m=0$; at pore points, $I+G=1$. The contract defines grain as $1-I-G$, and brief 12.2 reports that the S123 map gives $\phi=0$ at every grain point.
- **A3.** A3: For the order estimates, the nodes nearest a flat wall lie at $s=\pm h/2$, and under ice the vapor flux is $-D_v\delta_a\nabla\rho_v$, because $\nabla\phi=0$ and $a_g=\delta_a$.

## Derivation

### S1. Local psi_s: the pore mask itself

The only ice-independent local data are $P_m$ and $\nabla P_m$. I take $\psi_s|_{t=0}=\min(\max(P_m,0),1)$. It equals the no-grain value 1 exactly wherever $P_m\equiv1$. Where $P_m$ is locally constant, its residual is zero, and in a domain with no grain it is the exact solution.

$$
\psi_s|_{t=0}=P_m,\qquad R_\psi|_{t=0}=P_m-\ell_s^2\nabla^2P_m-P_m=-\ell_s^2\nabla^2P_m
$$

*Uses:* given. *Operation:* definition; substitute into the $\psi_s$ equation. *Checked by:* `check_s1` in `scratch/check.py`: S1: residual where P_m locally constant = 0 ; clamp of binary P_m: Min(Max(0,0),1) = 0 , Min(Max(1,0),1) = 1

### S2. First-step psi_s change at a flat wall

The $\psi_s$ rows are linear and decoupled and have no time derivative, so the first solve sets $\psi_s=\psi^E$ exactly. At a flat wall, $\psi^E$ has a closed form, which gives the change $\Delta\psi=\psi^E-P_m$ exactly.

$$
\Delta\psi=\tfrac12e^{s/\ell_s}\ (s<0),\qquad \Delta\psi=-\tfrac12e^{-s/\ell_s}\ (s>0),\qquad |\Delta\psi|=\tfrac12e^{-d/\ell_s}
$$

*Uses:* S1. *Operation:* solve $\psi-\ell_s^2\psi''=H(s)$ on each side; subtract $P_m$. *Checked by:* `check_s2` in `scratch/check.py`: S2: flat-wall elliptic residuals grain 0 pore 0 ; jumps 0 0 ; psi^E - P_m grain side = exp(s/ell_s)/2 , pore side = -exp(-s/ell_s)/2

### S3. Bound on the psi_s change for any grain shape

In a ball of radius $d$ that holds only pore (or only grain), $1-\psi^E$ (or $\psi^E$) solves $u-\ell_s^2\nabla^2u=0$ with $0\le u\le1$ on the sphere. The maximum principle bounds it by the radial solution normalized to 1. This holds for any geometry, and it is exactly zero with no grains (the Gibbs–Thomson tests).

$$
|\Delta\psi(\mathbf x)|\le\frac{d/\ell_s}{\sinh(d/\ell_s)}\ (3D),\qquad |\Delta\psi(\mathbf x)|\le\frac{1}{I_0(d/\ell_s)}\ (2D)
$$

*Uses:* S1. *Operation:* comparison principle with the radial solutions $\sinh(r)/r$ (3D) and $I_0(r)$ (2D). *Checked by:* `check_s3` in `scratch/check.py`: S3: radial ODE residual 3D 0 , 2D 0 ; (d/ell, flat 1/2 e^-r, 3D r/sinh r, 2D 1/I0(r)): [(1, 0.18394, 0.85092, 0.78985), (2, 0.06767, 0.55144, 0.43868), (5, 0.00337, 0.06738, 0.03671), (10, 2e-05, 0.00091, 0.00036)]

### S4. First-step change of the storage weight

Because $P_m\in\{0,1\}$, the S123 product form of $S_m$ gives $\Delta w$ exactly in terms of $|\Delta\psi|$. At a flat wall this is $\tfrac12e^{-d/\xi_g}$, which is 0.30 at the node nearest the wall when the nodes lie at $s=\pm h/2$, then 0.11, 0.04 and 0.015. At $d=10\ell_s$ it is below $3\times10^{-12}$.

$$
|\Delta w|=(1-\delta_w)\frac{(2|\Delta\psi|)^{m}}{2}\ \overset{\text{flat}}{=}\ (1-\delta_w)\tfrac12e^{-d/\xi_g}
$$

*Uses:* S2, S3. *Operation:* substitute $\psi^E=P_m+\Delta\psi$ into $w=\delta_w+(1-\delta_w)S_m(\psi)$. *Checked by:* `check_s4` in `scratch/check.py`: S4: m_sh = 4.0825 ; max |Delta w - identity| = 2.2e-16 ; (s/h, dpsi, dw, 1/2 e^{-s/xi_g}) at nodes: [(0.5, 0.4424, 0.3033, 0.3033), (1.5, 0.3463, 0.1116, 0.1116), (2.5, 0.271, 0.041, 0.041), (3.5, 0.2121, 0.0151, 0.0151)] ; at d = 10 ell_s: dpsi <= 9.08e-04, dw <= 3.23e-12

### S5. Stored water: net zero at flat walls, total conserved

The $w_{dt}$ term is part of $dm_{dt}$, so the unchanged equations conserve $\int m_t$ exactly through the snap. The initial total differs from S133's elliptic start by $\int\Delta w(\rho_i\phi+a_g\rho_v)$. When $\phi$ is the same on both sides of the wall, this is zero at flat walls. At curved walls it is the S133 S13 shift $\ell_s^2\kappa_g/2$.

$$
\int_{-\infty}^{0}\tfrac12e^{s/\xi_g}ds+\int_0^{\infty}\big(-\tfrac12e^{-s/\xi_g}\big)ds=\frac{\xi_g}{2}-\frac{\xi_g}{2}=0
$$

*Uses:* S4. *Operation:* integrate $\Delta w$ across a flat wall. *Checked by:* `check_s5` in `scratch/check.py`: S5: integral of Delta w grain side = xi_g/2 , pore side = -xi_g/2 , net = 0

### S6. Local water exchange forced by the snap under ice

Under ice ($\phi=1$ on both sides), the snap releases $\rho_i\Delta w$ on the pore side and demands it on the grain side. Only vapor can carry it, with storage and conductance both weighted by $\delta_a$. Keeping $\rho_v\ge0$ at the first step then needs $\Delta t\gtrsim\Delta t_{snap}$: 6 s at 0 °C, 320 s at −40 °C, $8.8\times10^4$ s at −80 °C. The energy equation sees the same exchange as latent heat, of order $L_{sub}\rho_i\Delta w/C_v\approx440$ K if it were held locally, so it shows up as a $T_K$ dipole. The total energy is conserved.

$$
\Delta t_{snap}\sim\frac{\rho_i\,\Delta w\,h^2}{D_v(T)\,\delta_a\,\rho_{vs}(T)}
$$

*Uses:* S4, S5. *Operation:* balance the source $\rho_i\Delta w/\Delta t$ against the vapor flux $D_v\delta_a\rho_{vs}/h$ over one spacing (order estimate). *Checked by:* `check_s6` in `scratch/check.py`: S6: Delta w at nearest node = 0.3033 ; (T, rho_vs, D_v, dt_snap) = [(193.15, '6.153e-07', '1.163e-05', '8.76e+04 s'), (233.15, '1.195e-04', '1.635e-05', '3.21e+02 s'), (273.15, '4.850e-03', '2.178e-05', '5.94e+00 s')] ; L rho_i dw / (c_i rho_i) = 438 K ; units -> second

### S7. A local extension cannot see the ice across the wall

At a grain point, the contract gives $I=G=0$ (the rest is grain), and $P_m=0$. A grain point next to ice and one next to gas can have identical $(I,G,P_m,\nabla P_m)$. Any map of these local values therefore gives both points the same $\phi_g$.

$$
(I,G,P_m,\nabla P_m)_{\text{ice wall}}=(I,G,P_m,\nabla P_m)_{\text{gas wall}}\ \Rightarrow\ \phi_g^{\text{ice wall}}=\phi_g^{\text{gas wall}}
$$

*Uses:* given, S1. *Operation:* exhibit two states with equal local inputs. *Checked by:* `check_s7` in `scratch/check.py`: S7: inputs at the grain node equal for ice-wall and gas-wall states: True

### S8. Both constant fills violate a requirement

With $\phi_g=0$, there is a gas layer under ice (brief 12.2). With $\phi_g=1$, after the snap every gas wall carries grain-side ice that needs $\rho_i\xi_g/2$ of water per wall area. That is 284 times the vapor held in a 50 µm pore at 0 °C, so the result is spurious ice (requirement 4.5) or $\rho_v<0$. An intermediate $\phi_g$ has both defects in proportion. So item (2) cannot be met by a local map.

$$
\frac{\rho_i\xi_g/2}{\rho_{vs}(273\,\mathrm K)\cdot50\,\mu\mathrm m}=284
$$

*Uses:* S7, S4. *Operation:* evaluate $\phi_g\in\{0,1\}$ against brief 12.2 and requirement 4.5. *Checked by:* `check_s8` in `scratch/check.py`: S8: water to fill the grain side, rho_i xi_g/2 = 6.89e-05 kg/m2 ; vapor in a 50 um pore at 0 C = 2.42e-07 kg/m2 ; ratio 284

### S9. Back map of phi exact; output water equals stored water

On any model state with $\phi\in[0,1]$, $I+G-\delta_aI=w\ge\delta_w$, so the S123 back map returns $\phi$ exactly at every point, including the grain side. Also $\rho_iI+\rho_vG=m_t$ identically, so the water counted through the output fractions is conserved whenever $\int m_t$ is, which the unchanged equations guarantee.

$$
I+G-\delta_aI=w,\quad \phi_b=\phi,\quad \rho_iI+\rho_vG-m_t=0
$$

*Uses:* given. *Operation:* substitute $I=w\phi$, $G=wa_g$. *Checked by:* `check_s9` in `scratch/check.py`: S9: model state: I+G-delta_a I = w ; phi_b = phi ; rho_i f_ice + rho_v f_gas - m_t = 0 ; f_ice+f_gas-w = delta_a*phi*w

### S10. Forward map away from walls: exact only up to the a_g floor

Away from walls, $w=1$, and the S120 forward maps give $f_{ice}+f_{gas}=1+\delta_a\phi$. Input with $I+G=1$ and $I>0$ therefore cannot be returned exactly by any $\phi$. The S123 back map returns both fractions scaled by $1/(1-\delta_aI)$, a relative departure of at most $\delta_a=10^{-5}$.

$$
f_{ice}=\frac{I}{1-\delta_aI},\quad f_{gas}=\frac{G}{1-\delta_aI},\quad f_{ice}+f_{gas}\big|_{w=1}=1+\delta_a\phi
$$

*Uses:* S9. *Operation:* substitute $\phi=I/(1-\delta_aI)$, $w=1$ into $f_{ice}$, $f_{gas}$. *Checked by:* `check_s10` in `scratch/check.py`: S10: w=1, I+G=1: f_ice/I = -1/(I*delta_a - 1) ; f_gas/G = -1/(I*delta_a - 1) ; f_ice+f_gas-(I+G) = -I*delta_a/(I*delta_a - 1) ; f_ice+f_gas at w=1 for any phi = delta_a*p + 1

### S11. Back map of psi_s is not exact in the wall band

An ice-independent back map returns $P_m$, while the model state holds $\psi^E$. The round-trip error is $|\Delta\psi|$ of S2 and S3: 0.44 at the node nearest a wall and 0.004 at $20h$. It is zero with no grains. Exactness on every model state would require reading $w$ from $I+G-\delta_aI$, which depends on the ice (S133 S1).

$$
|\psi_{s,back}-\psi_s|=|P_m-\psi^E|=|\Delta\psi|
$$

*Uses:* S2, S3. *Operation:* compose the forward and back maps for $\psi_s$. *Checked by:* `check_s11` in `scratch/check.py`: S11: |psi_back - psi_model| = |P_m - psi^E| at s/h: [(0.5, 0.4424), (1.5, 0.3463), (5, 0.1469), (20, 0.0037)]

## Result

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Wall curvature in the flat-wall formulas of S2 and S4 | Corrections are of relative order $\ell_s\kappa_g\le\ell_s/R_{gmin}=0.24$. S3 gives a curvature-free bound that holds for any geometry. |
| Discrete (IGA) form of $\psi^E$ and of $P_m$ between nodes | Node values follow the continuum solution only up to $O(h/\ell_s)$. Not measured on the spline discretization. |
| $\delta_w$ storage deep in grains | At most $10^{-6}$ relative. Unchanged from S123. |

## Questions

- {'to': 'user', 'text': "I've hit a dead end on item (2). With only local inputs, the ice field on the grain side can't be built (steps S7 and S8). At a grain point the contract gives I = G = 0, so a grain point next to ice looks the same as one next to gas. Filling with 0 leaves the gas layer of brief 12.2. Filling with 1 coats every gas wall with spurious ice, needing about 284 times the pore's vapor. Which should change?", 'options': ['Allow an initialize entry or harness extension (S133 route: elliptic psi_s, extension along its normal)', 'Evaluate from_contract on interpolated I, G inside wall elements, so phi = I/(I+G) carries the edge value', 'Accept phi = 0 in grains for now and leave the fill to the extension term (later step)']}
- {'to': 'foreman', 'text': "The local psi_s = P_m still snaps at the first solve: Delta w is up to 0.30 at the nodes next to a wall (S4). Under ice touching a grain, this forces a water exchange through vapor stored at only delta_a. Keeping rho_v >= 0 then needs a first step of at least about 6 s at 0 C and 9e4 s at -80 C (S6). S133's elliptic start avoided this. Please reconsider the no-initialize answer to S133.Q1, or accept this first-step constraint."}
- {'to': 'foreman', 'text': "Item (3) asks for two things that cannot both hold exactly. (a) Exact forward fractions at pore points: with S120's to_contract, f_ice + f_gas = 1 + delta_a phi away from walls, so input with I + G = 1 and I > 0 cannot be returned exactly; the departure is 1/(1 - delta_a I), at most 1e-5 (S10). (b) An exact back map for psi_s on every state: this would need psi_s to be read from the ice-dependent I + G - delta_a I (S11). Please confirm that these bounded departures are acceptable."}

