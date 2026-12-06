# 20261125-201254_S138_derive

Run `20261130-015209_20261125-201254_S138_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> One derivation step from S123 plus S135. Change only how phi is defined and stored near and inside grains. Problem (S137.Q1): the forward map from phi to the contract is flat in phi at grain nodes and where the cap S_g - delta_w is active, yet phi_t enters phi's equation there. The contract cannot recover phi, and the model grader requires an exact round trip over random states (pore_mask in [0, 1]) for every field that has a time derivative. Choose and justify one route: (a) make the forward map strictly invertible in phi on every state; (b) choose a field variable that is directly recoverable from the contract quantities and pore_mask; or (c) another route that you derive. Keep the S135 aims: grain-side ice creates no gas and stores no water, energy or ice; no gas layer under ice at a grain (req. 4.5); phi within its bounds; no-grain equations identical to S107. State the residual at t = 0 in each equation and the effect on stored water and energy. S137.Q2, the S136 items to carry: (1) S135's local clamped grain indicator replaces psi_s. (2) S135's gas fraction and stored quantities; local from_contract; no initialize entry. (3) gas_fraction is the physical air volume. (4) Remove the unused names of S135.Q5 and S136.Q2, only if nothing references them. (5) State the known limits of S135.Q1-Q3 and S136.Q1-Q2. Include a fast numeric round-trip check (under 30 s), with no symbolic simplification of the full system.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\phi$ | field phi(x,y,z,t): ice phase field, 1 in ice and 0 in gas; bounds [0,1]. In the pore it is the ice fraction; where phi > S_g (grain side) its excess y_c is stored, strictly increasing, in the floor room c_p | 1 | 0.5 | introduced |
| $\rho_v$ | field rho_v(x,y,z,t): vapor density per unit gas volume (S107) | $\mathrm{kg\,m^{-3}}$ | 2e-06 | introduced |
| $T_K$ | field T_K(x,y,z,t): temperature in kelvin (S107) | $\mathrm{K}$ | 200 | introduced |
| $P_m$ | geometry input pore_mask(x,y,z): 1 in pore, 0 in grain at control points, evaluated with the field basis (S135 A2); its gradient is given | 1 | 1 | introduced |
| $S_g$ | local clamped pore indicator min(max(P_m,0),1) (S135 S1); replaces S_m(psi_s) | 1 | 1 | introduced |
| $w$ | storage (pore) weight delta_w + (1 - delta_w) S_g; fixed in time | 1 | 1 | introduced |
| $c_p$ | floor room above the pore indicator, c_p = w - S_g = delta_w (1 - S_g); saturation width of the ice cap | 1 | 5e-07 | introduced |
| $y_c$ | grain-side excess of phi over the pore indicator, max(min(phi,1) - S_g, 0) | 1 | 0 | introduced |
| $\phi_e$ | stored ice content: phi where phi <= S_g, S_g + c_p y_c/(y_c + c_p) where phi > S_g; strictly increasing in phi for S_g < 1, equal to phi where S_g = 1 | 1 | 0.5 | introduced |
| $\phi_e'$ | d phi_e/d phi, 1 - y_c(y_c + 2c_p)/(y_c + c_p)^2 = c_p^2/(y_c + c_p)^2 on the cap branch (clamp at phi = 1 inactive, A4) | 1 | 1 | introduced |
| $a_s$ | gas share of the pore weight delta_a + (1 - delta_a) clamp(1 - phi_e/w) (S135) | 1 | 0.5 | introduced |
| $f_{ice}$ | contract ice volume fraction = phi_e | 1 | 0.5 | introduced |
| $f_{gas}$ | contract gas fraction = physical air volume w - phi_e, written in a cancellation-free form | 1 | 0.5 | introduced |
| $m_t$ | stored water per unit volume | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $C_v$ | volumetric heat capacity | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1e+06 | introduced |
| $e_t$ | stored energy per unit volume relative to T_0 | $\mathrm{J\,m^{-3}}$ | 1e+03 | introduced |
| $k_v$ | thermal conductivity | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1 | introduced |
| $G_n$ | projected gradient (grad phi . grad(rho_v T_K))/(\|grad phi\|^2 + delta_a^2/W^2) (S107) | $\mathrm{K\,kg\,m^{-3}}$ | 0.0001 | introduced |
| $J_x$ | x component of the water flux per gas-weighted area; physical flux S_g J | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 3e-09 | introduced |
| $J_y$ | y component of J | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 3e-09 | introduced |
| $J_z$ | z component of J | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 3e-09 | introduced |
| $D_v(T_K)$ | vapor diffusivity in air D_wa0 (T_K/T_wa0)^n_wa (S107) | $\mathrm{m^{2}\,s^{-1}}$ | 1.3e-05 | introduced |
| $\tau_\phi$ | phase-field relaxation time (S107) | $\mathrm{s}$ | 10 | introduced |
| $G_{lim}$ | growth limiter (S107) | $\mathrm{s^{-1}}$ | 0 | introduced |
| $f'$ | double-well derivative 2 phi (1-phi)(1-2phi) (S107) | 1 | 0.1 | introduced |
| $g'$ | tilt derivative c_g phi^2 (1-phi)^2 (S107) | 1 | 1 | introduced |
| $U$ | supersaturation rho_v/rho_vs - 1 (S107) | 1 | 0.001 | introduced |
| $\lambda_c$ | coupling constant sqrt(2) W/(6 d_0) (S107) | 1 | 30 | introduced |
| $F_{wet}$ | wetting term of the phi equation (S135) | 1 | 1e-05 | introduced |
| $T_0$ | run temperature in kelvin, energy reference (S107) | $\mathrm{K}$ | 200 | introduced |
| $C_g$ | volumetric heat capacity of pore air at T_0 (S107) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.84e+03 | introduced |
| $\rho_i$ | ice density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $c_i$ | specific heat of ice (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 1.96e+03 | introduced |
| $\rho_r$ | grain density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 2.9e+03 | introduced |
| $c_r$ | grain specific heat (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 840 | introduced |
| $k_i$ | ice conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 2.29 | introduced |
| $k_a$ | air conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 0.02 | introduced |
| $k_r$ | grain conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.7 | introduced |
| $L_{sub}$ | latent heat of sublimation (parameters.json) | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $W$ | ice-gas interface width, resolution length = h_m (S107) | $\mathrm{m}$ | 1.5e-07 | introduced |
| $\theta$ | Young contact angle (run condition) | 1 | 1.57 | introduced |
| $\delta_w$ | storage-weight floor (S087), 1e-6 | 1 | 1e-06 | introduced |
| $\delta_a$ | gas-factor floor (S087), 1e-5 | 1 | 1e-05 | introduced |
| $T_{off}$ | Celsius offset 273.15 K (S107) | $\mathrm{K}$ | 273 | introduced |
| $I_c$ | contract ice fraction given at t = 0 (ice_fraction) | 1 | 0.5 | introduced |
| $G_c$ | contract gas fraction given at t = 0 (gas_fraction) | 1 | 0.5 | introduced |
| $G_u$ | gas fraction used by the back map: G_c, raised to w - I_c only for contract states whose volume defect w - I_c - G_c exceeds w/2 (harness grain points) | 1 | 0.5 | introduced |
| $\rho_{v,c}$ | contract vapor density given at t = 0 | $\mathrm{kg\,m^{-3}}$ | 2e-06 | introduced |
| $T_c$ | contract temperature in degrees C at t = 0 (solver convention, carried in K units as in S107) | $\mathrm{K}$ | -73 | introduced |
| $h$ | mesh spacing 0.15 um (S107) | $\mathrm{m}$ | 1.5e-07 | introduced |
| $p$ | polynomial degree of the B-spline basis (2) | 1 | 2 | introduced |
| $s$ | coordinate normal to a flat wall, 0 at the voxel boundary, negative in the grain | $\mathrm{m}$ | 1e-07 | introduced |
| $\Delta M$ | water stored per wall area when the grain-side nodes next to an ice-covered wall rise from the fill 0 to 1 | $\mathrm{kg\,m^{-2}}$ | 3.4e-10 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from $-80$ to $0\,^\circ$C with differences of order 1 K (given).
- **A2.** A2: As in S135 A2: $P_m=\sum_AN_AP_A$ with the field B-spline basis ($p=2$), $P_A\in\{0,1\}$; harness contract states have $I_c=G_c=0$ at grain points and $I_c+G_c=1$ at pore points.
- **A3.** A3: from_contract is local (contract quantities, pore_mask and its gradient), with no initialize entry (S134 summary, as in S135 A3).
- **A4.** A4: As in S091.Q2 and S135 A4, storage rates are written with the clamps at $\phi=0,1$ inactive; this is exact for $\phi\in[0,1]$, which the $\phi$ equation keeps invariant.
- **A5.** A5: The round-trip grader applies to_contract and then from_contract pointwise in IEEE double precision, on states with $P_m\in[0,1]$ and $\phi$ within its test range or bounds $[0,1]$.

## Derivation

### S1. Why the S135 map loses phi, and the route

In S135, $\phi_e$ has zero slope in $\phi$ where $S_g=0$ and where the cap is active, and $f_{gas}=wa_s$ depends on $\phi$ only through $\phi_e$. So no back map can recover $\phi$ there. I take route (a): keep the cap at $S_g$, but let $\phi$ above $S_g$ fill, strictly and without bound in $\phi$, the floor room $c_p=w-S_g$ that the storage weight already holds. The room is $O(\delta_w)$, so the stored amount stays at floor level.

$$
c_p\equiv w-S_g=\delta_w+(1-\delta_w)S_g-S_g=\delta_w(1-S_g)\in[0,\delta_w]
$$

*Uses:* given, A2. *Operation:* definition of the floor room; expand $w-S_g$. *Checked by:* `check_s3` in `scratch/check.py`: S3: sympy w - S - delta_w(1-S) = 0

### S2. Strictly increasing stored ice content

I define the excess $y_c$ of $\phi$ over $S_g$ and subtract $y_c^2/(y_c+c_p)$ from $\phi$. Below the cap this gives $\phi_e=\phi$. Above it, $\phi_e=S_g+c_py_c/(y_c+c_p)$, which rises toward $w$ but never reaches it. The guard $10^{-100}$ is active only at $S_g=1$, $y_c=0$, where the quotient is $0/0$ and its value is 0. In double precision, $y_c+c_p\ge c_p\ge1.1\times10^{-22}$ whenever $S_g<1$.

$$
y_c=\max(\min(\phi,1)-S_g,0),\quad \phi_e=\phi-\frac{y_c^2}{y_c+c_p}=\begin{cases}\phi,&\phi\le S_g\\ S_g+\dfrac{c_py_c}{y_c+c_p},&S_g<\phi\le1\end{cases}
$$

*Uses:* S1. *Operation:* definition; algebraic rearrangement of the cap branch. *Checked by:* `check_s2` in `scratch/check.py`: S2: S=1: max|phi_e - phi| over phi in [-0.3,1.3] = 0.0 ; phi=0: max|phi_e| over S in [0,1] = 0.0 ; phi=S: max|phi_e - S| = 0.0 ; on [0,1]^2: min phi_e = 0.0 ; max(phi_e - w) = 0.0 ; sympy (S+y) - y^2/(y+c) - (S + c y/(y+c)) = 0

### S3. Slope: strictly positive and continuous

I differentiate $\phi_e$ in $\phi$. The slope is 1 below the cap and $c_p^2/(y_c+c_p)^2>0$ above it. Both sides give 1 at $\phi=S_g$, so $\phi_e$ is $C^1$ and strictly increasing on $[0,1]$ for every $S_g<1$. At $S_g=1$, $\phi_e=\phi$ and the slope is 1.

$$
\phi_e'=\frac{\partial\phi_e}{\partial\phi}=1-\frac{y_c(y_c+2c_p)}{(y_c+c_p)^2}=\frac{c_p^2}{(y_c+c_p)^2}\ (\phi>S_g),\qquad \phi_e'=1\ (\phi\le S_g)
$$

*Uses:* S2, A4. *Operation:* differentiate in $\phi$ (chain rule); evaluate one-sided slopes. *Checked by:* `check_s2` in `scratch/check.py`: S2: min dphi_e/dphi for S<1, phi in [0,1] = 9.99644811372491e-13 (> 0: strictly increasing) ; S=0.3: slope below = 1.000000, above = 0.998574 ; sympy d/dy[(S+y) - y^2/(y+c)] - c^2/(y+c)^2 = 0 ; sympy 1 - y(y+2c)/(y+c)^2 - c^2/(y+c)^2 = 0

### S4. Gas fraction = physical air volume, cancellation-free

Following S137.Q2 item 3, gas_fraction is the air volume $w-\phi_e$, the same air volume that $C_v$ and $k_v$ use. On the cap branch, $w-\phi_e=c_p^2/(y_c+c_p)$. I write it in that form so the tiny grain-side gas keeps full relative precision. Then $f_{ice}+f_{gas}=w$ exactly, and $0\le f_{gas}$ on $[0,1]$.

$$
f_{ice}=\phi_e,\qquad f_{gas}=w-\phi_e=\max(S_g-\phi,0)+\frac{c_p^2}{y_c+c_p}-\max(\phi-1,0)
$$

*Uses:* S1, S2. *Operation:* substitute S2 into $w-\phi_e$ on each branch; combine with Max. *Checked by:* `check_s3` in `scratch/check.py`: S3: max |f_ice + f_gas - w| (phi<=1) = 2.7755575615628914e-16 ; min f_gas on phi in [0,1] = 0.0 ; max f_gas - delta_w(1-S) where phi>=S: 1.0587911840678754e-22 ; sympy (S + c) - (S + c y/(y+c)) - c^2/(y+c) = 0

### S5. Inverse on each branch

Below the cap, $f_{gas}=S_g-\phi+c_p\ge c_p$ and $\phi=f_{ice}\le S_g$. On the cap branch, $f_{gas}<c_p$ and solving $f_{gas}=c_p^2/(y_c+c_p)$ gives $y_c$. The term $c_p(c_p-f_{gas})/f_{gas}$ is $\le0$ below the cap and equals $y_c$ above it, so the two branches combine with Min and Max into one local formula.

$$
\phi=\min(f_{ice},S_g)+\max\Big(\frac{c_p(c_p-f_{gas})}{f_{gas}},0\Big)
$$

*Uses:* S2, S4. *Operation:* solve S4 for $y_c$ on the cap branch; combine branches with Min/Max. *Checked by:* `check_s4` in `scratch/check.py`: S4: bounds [0,1]: max |phi_b - phi| = 3.33e-16, max rel = 4.44e-16, at P=0 max err = 3.33e-16

### S6. Local back map that also takes harness states

Harness grain points have $I_c=G_c=0$, which is outside the image of S4, where $f_{gas}\ge c_p^2/(1+c_p)>0$. Taken literally, S5 would give $\phi=1$ there. Image states satisfy $w-I_c-G_c=0$ to round-off, and harness grain points have $w-I_c-G_c=w$. So I replace $G_c$ by $w-I_c$ only when that defect exceeds $w/2$. Harness grain points then map to the fill 0 and pore points to $\min(I_c,1)$, as in S135. The outer clamp keeps $\phi$ in its bounds.

$$
G_u=\max\big(G_c,\,2(w-I_c-G_c)-w\big),\quad \phi|_{t=0}=\min\!\Big(\max\!\Big(\min(I_c,S_g)+\max\Big(\frac{c_p(c_p-G_u)}{\max(G_u,10^{-100})},0\Big),0\Big),1\Big)
$$

*Uses:* S5, A2, A3. *Operation:* gate on the volume defect with Max; substitute into S5; clamp to [0,1]. *Checked by:* `check_s4` in `scratch/check.py`: S4: harness (grain; pore 0.3/0.7; pore ice; pore gas) -> phi = [0.  0.3 1.  0. ]

### S7. Fast numeric round trip on random states

This is the check the grader asks for. It uses 2,000,000 random states with $P_m\in[0,1]$ (including exact 0 and 1) and $\phi$ in the test range and in the full bounds. I apply to_contract (S2, S4) and then from_contract (S6) in double precision, with no symbolic work. $\rho_v$ and $T_K$ are identity maps. The round trip is exact to round-off, including at grain points, where $f_{ice}$ and $f_{gas}$ now differ for different $\phi$.

$$
\max|\phi_b-\phi|=3.3\times10^{-16}\ \ (P_m\in[0,1],\ \phi\in[0,1]),\qquad \rho_{v,b}=\rho_v,\ T_{K,b}=T_K
$$

*Uses:* S4, S6, A5. *Operation:* numeric composition of the forward and back maps (vectorized NumPy). *Checked by:* `check_s4` in `scratch/check.py`: S4: test range [0.2,0.8]: max |phi_b - phi| = 3.33e-16, max rel = 4.93e-16, at P=0 max err = 2.22e-16 ; P=0, phi=0.2,0.5,0.8: f_ice = [9.9999500e-07 9.9999800e-07 9.9999875e-07]  f_gas = [4.99997500e-12 1.99999600e-12 1.24999844e-12] ; rho_v round trip max err = 0.0 ; T_K max err = 0.0 ; time 0.21 s

### S8. No-grain equations identical to S107

With $P_m\equiv1$: $S_g=1$, $c_p=0$ and $y_c=0$ for every $\phi$. So $\phi_e=\phi$, $\phi_e'=1$, $w=1$ and $a_s=a_g$, for all $\phi$, including values outside $[0,1]$. Every stored quantity, flux and the $\phi$ equation (unchanged from S135) reduce to S107 term by term.

$$
P_m\equiv1:\ (w,\phi_e,\phi_e',a_s,m_t,C_v,k_v)=(1,\phi,1,a_g,m_t,C_v,k_v)_{S107}
$$

*Uses:* S2, S3, A4. *Operation:* substitute $P_m=1$ and compare with S107 numerically over $\phi\in[-0.3,1.3]$. *Checked by:* `check_s5` in `scratch/check.py`: S5: S=1, phi in [-0.3,1.3]: max|w-1| = 0.0 ; phi_e-phi 0.0 ; a_s-a_g 0.0 ; m_t 0.0 ; C_v 0.0 ; k_v 0.0 ; dphi_e/dphi - 1 0.0

### S9. No gas layer under ice at a grain; phi in bounds

Under ice with pore nodes at 1 and any grain-node values in $[0,1]$, $\phi_h\ge S_g$. So $\phi_e\ge S_g$ and $f_{gas}\le c_p=\delta_w(1-S_g)$, the floor (req. 4.5). With the fill 0, $\phi_e=S_g$ exactly; S135 was off by $\delta_w/2$ there. The $\phi$ equation is unchanged from S135, so S135 S10 still holds ($0\le\phi\le1$).

$$
f_{gas}\le\delta_w(1-S_g)\ \text{under ice},\qquad \phi_e=S_g\ \text{(fill 0)},\qquad f_{ice}=0\ \text{in gas at a grain (fill 0)}
$$

*Uses:* S2, S4. *Operation:* evaluate on a 1D quadratic B-spline wall (fill 0, and 200 random grain-node sets). *Checked by:* `check_s6` in `scratch/check.py`: S6: ice touching grain, fill 0: max |f_ice - S_g| = 8.88e-16 ; max f_gas - delta_w(1-S) = 1.06e-22 ; 200 random grain-node values in [0,1] under ice: max (f_gas - delta_w(1-S)) = 9.4e-38 ; gas touching grain, fill 0: max f_ice = 0.0 ; S135 departure under ice was 0.5 delta_w = 5e-07

### S10. Storage rates by the chain rule

Since $\partial_tw=0$ and the clamp in $a_s$ is inactive ($0\le\phi_e\le w$), $m_t=\rho_vw+(\rho_i-(1-\delta_a)\rho_v)\phi_e$. Its time derivative uses $\phi_e'$ from S3. The energy rate follows in the same way and keeps the S135 form, with the new $\phi_e'$.

$$
\partial_tm_t=\big(\rho_i-(1-\delta_a)\rho_v\big)\phi_e'\partial_t\phi+wa_s\partial_t\rho_v,\quad \partial_te_t=C_v\partial_tT_K+(T_K-T_0)(c_i\rho_i-C_g)\phi_e'\partial_t\phi+L_{sub}\big(wa_s\partial_t\rho_v-(1-\delta_a)\rho_v\phi_e'\partial_t\phi\big)
$$

*Uses:* S3, S4, A4. *Operation:* product and chain rule in $t$. *Checked by:* `check_s7` in `scratch/check.py`: S7: chain-rule dm_t/dt vs 60-digit central difference, max err / (rho_i|phi_t|+|rho_v_t|) = 4.2e-16 ; sympy cap branch d m_t/dt - chain-rule form = 0

### S11. Water and energy counted through the contract

With $f_{gas}=w-f_{ice}$, the grain counted as $1-f_{ice}-f_{gas}=1-w$ is exact, so the sensible energy through the contract equals $e_t$'s (the S135.Q4 gap is gone). Water and latent energy differ from $m_t$ and $e_t$ only by the vapor that the S107 floor $\delta_a$ stores under ice. The model's own $m_t$ and $e_t$ are conserved exactly.

$$
m_t-(\rho_if_{ice}+\rho_vf_{gas})=\delta_a\rho_vf_{ice},\qquad e_t-e_c=L_{sub}\delta_a\rho_vf_{ice}\le0.14\ \mathrm{J\,m^{-3}}
$$

*Uses:* S4, S10. *Operation:* substitute S4 into $\rho_if_{ice}+\rho_vf_{gas}$ and into the energy count; subtract. *Checked by:* `check_s9` in `scratch/check.py`: S9: max |m_t - m_c - delta_a rho_v f_ice| / m_scale = 1.2e-16 ; max |e_t - e_c - L delta_a rho_v f_ice| = 5.5e-08 J m^-3 ; max L delta_a rho_v f_ice = 0.134 ; max delta_a rho_v/rho_i = 5.3e-11

### S12. Residuals at t = 0 and their effect on water and energy

Water and energy: $w$ is fixed and the harness state is stored exactly ($f_{ice}=I_h$ where $\phi_h\le S_g$), so $R_m$ and $R_e$ at $t=0$ get no source from the conversion. $\phi$: in the wall band $|S_gf'|\le0.155$, which drives the grain-side nodes. Their rise stores at most $\rho_i\delta_w(1-S_g)$ per volume. That is $3.4\times10^{-10}$ kg m$^{-2}$ per ice-covered wall area, $2\times10^5$ times less than the S123 fill demand, with latent energy $9.8\times10^{-4}$ J m$^{-2}$. No gas is created (S9).

$$
\Delta M=\rho_i\!\int\!\Delta\phi_e\,ds\le\rho_i\!\int\!\delta_w(1-S_g)\,ds=3.4\times10^{-10}\,\mathrm{kg\,m^{-2}},\quad L_{sub}\Delta M=9.8\times10^{-4}\,\mathrm{J\,m^{-2}}
$$

*Uses:* S2, S6, S9. *Operation:* evaluate the residuals on the fill-0 harness state of a 1D quadratic B-spline wall; integrate the change of $\rho_i\phi_e$ when the wall grain nodes rise 0 to 1. *Checked by:* `check_s8` in `scratch/check.py`: S8: water stored if the two wall grain nodes rise 0->1: 3.447e-10 kg m^-2 = rho_i delta_w x 2.501 h ; L dM = 9.756e-04 J m^-2 ; all grain nodes 0->1: max (phi_e1 - phi_e0)/(delta_w(1-S)) = 1.00000008 (round-off) ; max |S_g f'(phi_h)| in band at t=0 = 0.155 ; harness fill 0: max |f_ice - I_h| = 0.0

### S13. Collected equations and units

The result is S135's tuple with $\phi_e$, $\phi_e'$, $f_{gas}$ and the $\phi$ back map replaced by S2 to S6, $m_t$ and $e_t$ written with $wa_s$, and the new definitions $c_p$, $y_c$ and $G_u$. All new quantities are dimensionless. The water equation is in kg m$^{-3}$ s$^{-1}$ and the energy equation in W m$^{-3}$, as in S135.

$$
\partial_tm_t+\nabla\cdot(S_g\mathbf J)=0,\quad \partial_te_t-\nabla\cdot(k_v\nabla T_K-L_{sub}S_g\mathbf J)=0,\quad R_\phi=0
$$

*Uses:* S2, S3, S4, S6, S10. *Operation:* collect; pint evaluation of each new term. *Checked by:* `check_units` in `scratch/check.py`: UNITS: phi_e terms ['dimensionless', 'dimensionless'] ; f_gas terms ['dimensionless', 'dimensionless'] ; G_u ['dimensionless'] ; back ['dimensionless'] ; water ['kilogram / meter ** 3 / second' x2] ; dm_dt kilogram / meter ** 3 / second

## Result

$$
\Big(S_g-\min(\max(P_m,0),1),\ w-\big(\delta_w+(1-\delta_w)S_g\big),\ c_p-\delta_w(1-S_g),\ y_c-\max(\min(\phi,1)-S_g,0),\ \phi_e-\Big(\phi-\frac{y_c^2}{\max(y_c+c_p,10^{-100})}\Big),\ \phi_e'-\Big(1-\frac{y_c(y_c+2c_p)}{\max((y_c+c_p)^2,10^{-100})}\Big),\ a_s-\big(\delta_a+(1-\delta_a)\min(\max(1-\phi_e/w,0),1)\big),\ f_{ice}-\phi_e,\ f_{gas}-\Big(\max(S_g-\phi,0)+\frac{c_p^2}{\max(y_c+c_p,10^{-100})}-\max(\phi-1,0)\Big),\ m_t-(\rho_i\phi_e+\rho_vwa_s),\ C_v-\big(c_i\rho_i\phi_e+C_g(w-\phi_e)+c_r\rho_r(1-w)\big),\ e_t-\big(C_v(T_K-T_0)+L_{sub}\rho_vwa_s\big),\ k_v-\big(k_i\phi_e+k_a(w-\phi_e)+k_r(1-w)\big),\ \mathbf J+\tfrac{D_v}{T_K}\big[a_s\nabla(\rho_vT_K)+(1-a_s)\nabla\phi\,G_n\big],\ \partial_tm_t+\nabla\cdot(S_g\mathbf J),\ \partial_te_t-\nabla\cdot(k_v\nabla T_K-L_{sub}S_g\mathbf J),\ F_{wet}-\sqrt2W\cos\theta\,\phi(1-\phi)\sqrt{|\nabla P_m|^2+\delta_a^2/W^2},\ w\tau_\phi(\partial_t\phi+G_{lim})+S_gf'-S_g\lambda_cg'U-F_{wet}-\nabla\cdot(S_gW^2\nabla\phi),\ G_u-\max\big(G_c,2(w-I_c-G_c)-w\big),\ \phi|_{t=0}-\min\!\Big(\max\!\Big(\min(I_c,S_g)+\max\Big(\frac{c_p(c_p-G_u)}{\max(G_u,10^{-100})},0\Big),0\Big),1\Big),\ \rho_v|_{t=0}-\rho_{v,c},\ T_K|_{t=0}-(T_c+T_{off})\Big)=0
$$

Graded SymPy form:

```
(S_g(x, y, z) - Min(Max(pore_mask(x, y, z), 0), 1), w_wt(x, y, z) - (delta_w + (1 - delta_w)*S_g(x, y, z)), c_p(x, y, z) - delta_w*(1 - S_g(x, y, z)), y_c(x, y, z, t) - Max(Min(phi(x, y, z, t), 1) - S_g(x, y, z), 0), phi_e(x, y, z, t) - (phi(x, y, z, t) - y_c(x, y, z, t)**2/Max(y_c(x, y, z, t) + c_p(x, y, z), 1e-100)), dphe(x, y, z, t) - (1 - y_c(x, y, z, t)*(y_c(x, y, z, t) + 2*c_p(x, y, z))/Max((y_c(x, y, z, t) + c_p(x, y, z))**2, 1e-100)), a_s(x, y, z, t) - (delta_a + (1 - delta_a)*Min(Max(1 - phi_e(x, y, z, t)/w_wt(x, y, z), 0), 1)), f_ice(x, y, z, t) - phi_e(x, y, z, t), f_gas(x, y, z, t) - (Max(S_g(x, y, z) - phi(x, y, z, t), 0) + c_p(x, y, z)**2/Max(y_c(x, y, z, t) + c_p(x, y, z), 1e-100) - Max(phi(x, y, z, t) - 1, 0)), m_t(x, y, z, t) - (rho_i*phi_e(x, y, z, t) + rho_v(x, y, z, t)*w_wt(x, y, z)*a_s(x, y, z, t)), C_v(x, y, z, t) - (c_i*rho_i*phi_e(x, y, z, t) + C_g*(w_wt(x, y, z) - phi_e(x, y, z, t)) + c_r*rho_r*(1 - w_wt(x, y, z))), e_t(x, y, z, t) - (C_v(x, y, z, t)*(T_K(x, y, z, t) - T_0) + L_sub*rho_v(x, y, z, t)*w_wt(x, y, z)*a_s(x, y, z, t)), k_v(x, y, z, t) - (k_i*phi_e(x, y, z, t) + k_a*(w_wt(x, y, z) - phi_e(x, y, z, t)) + k_r*(1 - w_wt(x, y, z))), G_n(x, y, z, t) - (Derivative(phi(x, y, z, t), x)*(T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), x) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), x)) + Derivative(phi(x, y, z, t), y)*(T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), y) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), y)) + Derivative(phi(x, y, z, t), z)*(T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), z) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), z)))/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2 + delta_a**2/W**2), J_x(x, y, z, t) + D_v(T_K(x, y, z, t))*(a_s(x, y, z, t)*(T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), x) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), x)) + (1 - a_s(x, y, z, t))*Derivative(phi(x, y, z, t), x)*G_n(x, y, z, t))/T_K(x, y, z, t), J_y(x, y, z, t) + D_v(T_K(x, y, z, t))*(a_s(x, y, z, t)*(T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), y) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), y)) + (1 - a_s(x, y, z, t))*Derivative(phi(x, y, z, t), y)*G_n(x, y, z, t))/T_K(x, y, z, t), J_z(x, y, z, t) + D_v(T_K(x, y, z, t))*(a_s(x, y, z, t)*(T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), z) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), z)) + (1 - a_s(x, y, z, t))*Derivative(phi(x, y, z, t), z)*G_n(x, y, z, t))/T_K(x, y, z, t), Derivative(m_t(x, y, z, t), t) + Derivative(S_g(x, y, z)*J_x(x, y, z, t), x) + Derivative(S_g(x, y, z)*J_y(x, y, z, t), y) + Derivative(S_g(x, y, z)*J_z(x, y, z, t), z), Derivative(e_t(x, y, z, t), t) - (Derivative(k_v(x, y, z, t)*Derivative(T_K(x, y, z, t), x) - L_sub*S_g(x, y, z)*J_x(x, y, z, t), x) + Derivative(k_v(x, y, z, t)*Derivative(T_K(x, y, z, t), y) - L_sub*S_g(x, y, z)*J_y(x, y, z, t), y) + Derivative(k_v(x, y, z, t)*Derivative(T_K(x, y, z, t), z) - L_sub*S_g(x, y, z)*J_z(x, y, z, t), z)), F_wet(x, y, z, t) - sqrt(2)*W*cos(theta)*phi(x, y, z, t)*(1 - phi(x, y, z, t))*sqrt(Derivative(pore_mask(x, y, z), x)**2 + Derivative(pore_mask(x, y, z), y)**2 + Derivative(pore_mask(x, y, z), z)**2 + delta_a**2/W**2), w_wt(x, y, z)*tau_phi(x, y, z, t)*(Derivative(phi(x, y, z, t), t) + G_lim(x, y, z, t)) + S_g(x, y, z)*f_dw(x, y, z, t) - S_g(x, y, z)*lam_c(x, y, z, t)*g_tl(x, y, z, t)*U_s(x, y, z, t) - F_wet(x, y, z, t) - (Derivative(S_g(x, y, z)*W**2*Derivative(phi(x, y, z, t), x), x) + Derivative(S_g(x, y, z)*W**2*Derivative(phi(x, y, z, t), y), y) + Derivative(S_g(x, y, z)*W**2*Derivative(phi(x, y, z, t), z), z)), G_u(x, y, z) - Max(G_c(x, y, z), 2*(w_wt(x, y, z) - I_c(x, y, z) - G_c(x, y, z)) - w_wt(x, y, z)), phi(x, y, z, 0) - Min(Max(Min(I_c(x, y, z), S_g(x, y, z)) + Max(c_p(x, y, z)*(c_p(x, y, z) - G_u(x, y, z))/Max(G_u(x, y, z), 1e-100), 0), 0), 1), rho_v(x, y, z, 0) - rho_vc(x, y, z), T_K(x, y, z, 0) - (T_c(x, y, z) + T_off))
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Grain-side ice stored in the floor room | Grain-side $\phi>S_g$ stores at most $\rho_i\delta_w(1-S_g)\le9.2\times10^{-4}$ kg m$^{-3}$ (relative $10^{-6}$ of ice), and the matching air shrinks by the same volume. This is the price of strict invertibility, at the $\delta_w$ floor level. It is kept in the result. |
| Vapor in the $\delta_a$ floor under ice, not in the contract counts | $m_t-(\rho_if_{ice}+\rho_vf_{gas})=\delta_a\rho_vf_{ice}\le5.3\times10^{-11}\rho_i$, and the matching energy is $\le0.14$ J m$^{-3}$ ($\sim10^{-7}$ of the sensible heat per kelvin). It comes from the S107 storage, which must stay identical without grains. It is kept. |
| Newton stiffness of the cap | $\phi_e''$ jumps to $-2/c_p$ (up to $-2\times10^6$) at $\phi=S_g$, and $\phi_e'$ falls to about $10^{-12}$ deep in the cap. Water and energy rows are then nearly blind to grain-side $\phi$. The $\phi$ rows keep $w\tau_\phi\partial_t\phi$, so the Jacobian is not singular. This has not been tested. |
| Grain-node values at contact lines and next to gas (S135 neglected item 4) | Where grain-node $\phi>0$ lies under gas, $\phi_h\le S_g$ counts as ice: $O(phW)$ per contact-line length. The fill 0 from the back map and the fixed point at $\phi=0$ keep it away elsewhere. Unchanged by this step. |
| Vapor starvation of the grain-side rise | The $\Delta M=3.4\times10^{-10}$ kg m$^{-2}$ must come through the floor gas. $G_{lim}$ slows the rise, or nearby pore ice gives up $O(\delta_w)$. Either way no gas above the floor is made (S9). |
| Division guard $10^{-100}$ | Active only where the guarded quotient is exactly $0/0$ ($S_g=1$, $y_c=0$, or $G_u=0$ with $c_p=0$). Every positive denominator in the image is at least about $10^{-44}$ in double precision. |

## Questions

- {'to': 'foreman', 'text': "S136 (its answers, Q1 and Q2) is not in inputs/. I could not carry the S136.Q1-Q2 limits (item 5) or check the S136.Q2 list of unused names (item 4). Please supply S136 or confirm what those items say. From S135.Q5, nothing in this result references the following names any more, so they can be removed: field psi_s and its equation; xi_g, ell_s, m_sh, ell_st, ell_sl, c_ext, S_sh, dS_sh, w_dt, a_g, gpsi_n, chi_e, N_psi, G_e, F_ex_x/y/z, D_e; and S135's ramp functions R_delta and r_delta. R_gmin was used only in the ell_s bounds and choice."}
- {'to': 'foreman', 'text': "Item 3: I set gas_fraction = w - phi_e, the air volume, with no delta_a term. As a result, energy counted through the outputs (grain = 1 - f_ice - f_gas) matches e_t in its sensible part exactly, which closes the 24 J m^-3 K^-1 gap of S135.Q4. Water and latent energy through the outputs now miss delta_a rho_v f_ice (at most 5.3e-11 of ice mass and 0.14 J m^-3). The alternative, S135's w a_s, makes the water count exact but brings back the S135.Q4 sensible gap, and it loses digits in the grain-side inversion. Please confirm the choice."}
- {'to': 'foreman', 'text': 'Known limits carried forward: (S135.Q1) the contact angle is guaranteed only for 30 to 150 degrees with the mesh-fixed wall band. (S135.Q2) This is now resolved: the back map is exact to 3e-16 on every state with pore_mask in [0,1] and phi in [0,1]; restarting from contract output no longer resets grain-node phi. (S135.Q3) The result still rests on pore_mask being evaluated with the field B-spline basis. New: the back map uses a volume-defect gate to recognize harness grain points (I = G = 0). A contract state that is neither in the image nor a harness state is mapped by the same formula, without any guarantee.'}

