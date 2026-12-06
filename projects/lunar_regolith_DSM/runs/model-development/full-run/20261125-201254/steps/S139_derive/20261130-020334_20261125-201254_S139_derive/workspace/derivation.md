# 20261125-201254_S139_derive

Run `20261130-020334_20261125-201254_S139_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Retry of S138 with one change: S138 failed only in parsing, because the name 'e' was not declared. Declare every name you use. Never write a bare 'e': use exp(...) or a declared name such as e_t. Otherwise redo S138: start from S123 plus S135 and change only how phi is defined and stored near and inside grains, so that the back map recovers phi exactly on every state with pore_mask in [0, 1] (S137.Q1). Keep the S135 aims: grain-side ice creates no gas and stores nothing; no gas layer under ice at a grain (req. 4.5); phi within its bounds; no-grain equations identical to S107. State the residual at t = 0 in each equation and the effect on stored water and energy. S136 text (S137.Q2, S138.Q1): gas_fraction = w - phi_e, the air volume. State the departures: outputs vs m_t and e_t differ by delta_a rho_v f_ice (relative about 5.3e-11); forward gas departure about 1.5 delta_w. Show that the outputs are conserved in time up to this bound. Keep the clamp of ice_fraction to [0, w] as a round-off guard only. m_sh is removed and dC_dt is folded into de_dt. Remove chi_c, m_ra, b_min, x_leak, ell_st, ell_sl, R_gmin and the S138.Q1 list only if nothing references them. S138.Q2: gas_fraction = w - phi_e is confirmed. S138.Q3: the volume-defect gate is accepted; state as known limits that states outside the image get no guarantee, plus the S135.Q1-Q3 limits. Include a fast numeric round-trip check (under 30 s), with no symbolic simplification.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\phi$ | field phi(x,y,z,t): ice phase field, 1 in ice and 0 in gas; in a grain any value in [0,1] is allowed and is recovered exactly by the back map | 1 | 0.5 | introduced |
| $\rho_v$ | field rho_v(x,y,z,t): vapor density per unit gas volume (S107) | $\mathrm{kg\,m^{-3}}$ | 2e-06 | introduced |
| $T_K$ | field T_K(x,y,z,t): temperature in kelvin (S107) | $\mathrm{K}$ | 200 | introduced |
| $P_m$ | geometry input pore_mask(x,y,z), 1 in pore and 0 in grain at the control points, with its gradient (S135 A2) | 1 | 1 | introduced |
| $S_g$ | local pore indicator min(max(P_m,0),1) (S135 S1) | 1 | 1 | introduced |
| $w$ | pore weight delta_w + (1 - delta_w) S_g, fixed in time (S135 S3) | 1 | 1 | introduced |
| $\sigma$ | floored indicator max(S_g, delta_w) that places the ice-cap ramp | 1 | 1 | introduced |
| $a$ | start of the ice-cap ramp, sigma - delta_w (>= 0) | 1 | 1 | introduced |
| $\lambda$ | scale w/(delta_w + (1 - delta_w) sigma); equals 1 for S_g >= delta_w, in [1/2, 1] below | 1 | 1 | introduced |
| $\kappa$ | ramp strength (1 - delta_w)(1 - sigma)/(1 - sigma + delta_w/2), in [0, 1); 0 in the pore | 1 | 0 | introduced |
| $R_\delta$ | C^1 ramp R_delta(X) = min(max(X,0),delta_w)^2/(2 delta_w) + max(X - delta_w, 0), inlined in result_expr | 1 | 0 | introduced |
| $r_\delta$ | ramp slope r_delta(X) = min(max(X,0),delta_w)/delta_w, inlined in result_expr | 1 | 0 | introduced |
| $\phi_e$ | stored ice content lambda (phi - kappa R_delta(phi - a)); strictly increasing in phi, 0 at phi = 0 and w at phi = 1 | 1 | 0.5 | introduced |
| $\phi_e'$ | d phi_e / d phi = lambda (1 - kappa r_delta(phi - a)), at least 0.75 delta_w | 1 | 1 | introduced |
| $a_s$ | gas share of the pore weight with the delta_a floor (S135 S5) | 1 | 0.5 | introduced |
| $f_{ice}$ | contract ice fraction phi_e, clamped to [0, w] as a round-off guard only | 1 | 0.5 | introduced |
| $f_{gas}$ | contract gas fraction w - f_ice, the air volume | 1 | 0.5 | introduced |
| $m_t$ | stored water per unit volume | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $C_v$ | volumetric heat capacity | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1e+06 | introduced |
| $e_t$ | stored energy per unit volume relative to T_0 | $\mathrm{J\,m^{-3}}$ | 1e+03 | introduced |
| $k_v$ | thermal conductivity | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1 | introduced |
| $G_n$ | projected gradient (grad phi . grad(rho_v T_K))/(\|grad phi\|^2 + delta_a^2/W^2) (S107) | $\mathrm{K\,kg\,m^{-3}}$ | 0.0001 | introduced |
| $J_x$ | x component of the water flux per gas-weighted area; physical flux S_g J | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 3e-09 | introduced |
| $J_y$ | y component of J | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 3e-09 | introduced |
| $J_z$ | z component of J | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 3e-09 | introduced |
| $D_v(T_K)$ | vapor diffusivity in air D_wa0 (T_K/T_wa0)^n_wa (S107) | $\mathrm{m^{2}\,s^{-1}}$ | 1.3e-05 | introduced |
| $\dot m$ | time derivative of m_t by the chain rule (F0 of the water equation) | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 1e-06 | introduced |
| $\dot e$ | time derivative of e_t by the chain rule, with the former dC_dt folded in (F0 of the energy equation) | $\mathrm{W\,m^{-3}}$ | 1 | introduced |
| $F_{wet}$ | wetting term of the phi equation (S135 S9) | 1 | 1e-05 | introduced |
| $\tau_\phi$ | phase-field relaxation time (S107) | $\mathrm{s}$ | 10 | introduced |
| $G_{lim}$ | growth limiter (S107) | $\mathrm{s^{-1}}$ | 0 | introduced |
| $f'$ | double-well derivative 2 phi (1 - phi)(1 - 2 phi) (S107) | 1 | 0.1 | introduced |
| $g'$ | tilt derivative c_g phi^2 (1 - phi)^2 (S107) | 1 | 1 | introduced |
| $U$ | supersaturation rho_v/rho_vs - 1 (S107) | 1 | 0.001 | introduced |
| $\lambda_c$ | coupling constant sqrt(2) W/(6 d_0) (S107) | 1 | 30 | introduced |
| $R_\phi$ | residual of the phi equation, unchanged from S135 S9 | 1 | 0 | introduced |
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
| $\delta_w$ | storage-weight floor and ramp width (S087), 1e-6 | 1 | 1e-06 | introduced |
| $\delta_a$ | gas-factor floor (S087), 1e-5 | 1 | 1e-05 | introduced |
| $T_{off}$ | Celsius offset 273.15 K (S107) | $\mathrm{K}$ | 273 | introduced |
| $I_c$ | contract ice fraction (ice_fraction) given to the back map | 1 | 0.5 | introduced |
| $g_b$ | back-map intermediate: clamped ice fraction divided by lambda | 1 | 0.5 | introduced |
| $u_c$ | back-map intermediate: part of g_b inside the quadratic piece | 1 | 0 | introduced |
| $\phi_b$ | phi recovered by the back map from (ice_fraction, pore_mask) | 1 | 0.5 | introduced |
| $\rho_{v,c}$ | contract vapor density at t = 0 | $\mathrm{kg\,m^{-3}}$ | 2e-06 | introduced |
| $T_c$ | contract temperature in degrees C at t = 0 (solver convention, carried in K units as in S107) | $\mathrm{K}$ | -73 | introduced |
| $\rho_{vs}(T_K)$ | saturation vapor density over flat ice (S107 law from parameters.json); 4.85e-3 kg m^-3 at 273.15 K | $\mathrm{kg\,m^{-3}}$ | 2e-06 | introduced |
| $h$ | mesh spacing 0.15 um (S107) | $\mathrm{m}$ | 1.5e-07 | introduced |
| $p$ | polynomial degree of the B-spline basis (2) | 1 | 2 | introduced |
| $I_h$ | contract ice fraction interpolated with the field basis from node values | 1 | 0.5 | introduced |
| $G_h$ | contract gas fraction interpolated with the field basis from node values | 1 | 0.5 | introduced |
| $M_{out}$ | total water counted through the outputs, integral of rho_i f_ice + rho_v f_gas | $\mathrm{kg}$ | 1e-11 | introduced |
| $A_v$ | integral of rho_v f_ice over the sample | $\mathrm{kg}$ | 1e-20 | introduced |
| $E_{out}$ | energy per unit volume counted through the outputs, (c_i rho_i f_ice + C_g f_gas + c_r rho_r (1 - f_ice - f_gas))(T_K - T_0) + L_sub rho_v f_gas | $\mathrm{J\,m^{-3}}$ | 1e+03 | introduced |
| $\Delta M$ | water per wall area taken into storage when the band grain nodes rise from 0 to 1 under ice | $\mathrm{kg\,m^{-2}}$ | 4.5e-10 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from $-80$ to $0\,^\circ$C with differences of order 1 K (given).
- **A2.** A2: As in S135 A2: $P_m=\sum_AN_AP_A$ with the nonnegative field B-spline basis ($p=2$), $P_A\in\{0,1\}$; harness states have $I_c=G_c=0$ at grain points and $I_c+G_c=1$ at pore points.
- **A3.** A3: to_contract and from_contract evaluate pore_mask, and hence $S_g$, at the same points, so the round trip is taken at one value of $S_g$; from_contract uses ice_fraction and pore_mask only, and contract states with $f_{ice}+f_{gas}\ne w$ lie outside the image and get no guarantee (S138.Q3 gate).
- **A4.** A4: As in S091.Q2 and S135 A4, the storage rates are written with the clamps inactive; this is exact for $\phi\in[0,1]$, which the unchanged $\phi$ equation keeps invariant (S135 S10).

## Derivation

### S1. Kept from S135

Only the stored-ice map and the back map change. $S_g$, $w$, the flux $\mathbf J$ with $G_n$, the $\phi$ equation $R_\phi$ with $F_{wet}$, and the forms $m_t=\rho_i\phi_e+\rho_vwa_s$, $C_v$, $e_t$, $k_v$ written in $\phi_e$ are taken unchanged from S135 S1, S3, S6 and S9.

$$
S_g=\min(\max(P_m,0),1),\quad w=\delta_w+(1-\delta_w)S_g,\quad \partial_tw=0
$$

*Uses:* given. *Operation:* transcription of S135 S1, S3, S6, S9. *Checked by:* none (Transcription from inputs/S135_answer.json; the no-grain identity of these forms is checked again in check_s5.)

### S2. Why S135's cap must change

S135 has $\phi_e=0$ for every $\phi$ at $S_g=0$ and a flat cap for $\phi>S_g$, so $\phi$ cannot be recovered from $f_{ice}$ (S137.Q1). An exact back map needs $\phi\mapsto\phi_e$ strictly increasing on $[0,1]$ for every $S_g\in[0,1]$. The other aims are $\phi_e(0)=0$ and $\phi_e(1)=w$ (bounds), $\phi_e(S_g)\ge w-O(\delta_w)$ (no gas layer), $\phi_e\equiv\phi$ at $S_g=1$ (S107), and a $C^1$ map whose $\phi_e'$ can be written with Min and Max, as exact storage rates require.

$$
\partial_\phi\phi_e>0,\ \phi_e(0)=0,\ \phi_e(1)=w,\ \phi_e(S_g)\ge w-\tfrac32\delta_w,\ \phi_e|_{S_g=1}=\phi
$$

*Uses:* S1. *Operation:* statement of the requirements the new map must satisfy. *Checked by:* none (A design statement, not a derivation; S3 to S7 check each item.)

### S3. Ramp placement and strength

I place one $C^1$ ramp of width $\delta_w$ ending at $\sigma=\max(S_g,\delta_w)$, so it starts at $a=\sigma-\delta_w\ge0$ and never acts at $\phi=0$. Its strength $\kappa$ makes the far slope reach exactly $w(\sigma)$ at $\phi=1$, and $\lambda$ rescales to $w(S_g)$ when $S_g<\delta_w$. At $S_g=1$, $\kappa=0$ and $\lambda=1$.

$$
\sigma=\max(S_g,\delta_w),\ a=\sigma-\delta_w,\ \kappa=\frac{(1-\delta_w)(1-\sigma)}{1-\sigma+\delta_w/2},\ \lambda=\frac{w}{\delta_w+(1-\delta_w)\sigma}
$$

*Uses:* S2. *Operation:* definition. *Checked by:* `check_s1` in `scratch/check.py`: S1: kappa in [0.000000, 0.999999] (< 1) ; min(1 - kappa) = 1.500e-06 ; lambda in [0.500000, 1.000000] ; lambda = 1 for S >= delta_w: True ; a >= 0: True ; a <= 1 - delta_w: True

### S4. Stored ice content and its slope

With $R_\delta(1-a)=1-\sigma+\delta_w/2$, $\phi_e(1)=\lambda(1-(1-\delta_w)(1-\sigma))=w$, and $\phi_e(0)=0$ because $R_\delta(-a)=0$. The slope is at least $\lambda(1-\kappa)\ge0.75\delta_w>0$, so the map is strictly increasing. It equals $\phi$ for $\phi\le S_g-\delta_w$, and equals $\phi$ for every $\phi$ at $S_g=1$.

$$
\phi_e=\lambda\big(\phi-\kappa R_\delta(\phi-a)\big),\qquad \phi_e'=\lambda\big(1-\kappa r_\delta(\phi-a)\big)\ge\tfrac34\delta_w
$$

*Uses:* S3. *Operation:* definition; evaluation at $\phi=0,1$; differentiation in $\phi$. *Checked by:* `check_s2` in `scratch/check.py`: S2: max|phi_e(0,S)| = 0.0e+00 ; max|phi_e(1,S) - w| = 2.2e-16 ; min(phi_e) = 0.0e+00 ; max(phi_e - w) = 2.2e-16 ; S=1 identity, max|phi_e - phi| over phi in [-0.3,1.3] = 0.0e+00 ; dphi_e = 1: True ; min dphi_e/dphi = 7.500e-07 (0.750 delta_w) ; max |dphi_e - central difference| = 2.50e-04 (step 1e-9 across the 1/delta_w jump of the second derivative) ; phi <= S - delta_w: max|phi_e - phi| = 0.0e+00

### S5. Output fractions: gas is the air volume

I set $f_{ice}=\phi_e$ and $f_{gas}=w-f_{ice}$ (S138.Q2). By S4, $0\le\phi_e\le w$ for $\phi\in[0,1]$, so the clamp of $f_{ice}$ to $[0,w]$ acts only on round-off, and $f_{ice}+f_{gas}=w$ exactly.

$$
f_{ice}=\min(\max(\phi_e,0),w),\qquad f_{gas}=w-f_{ice},\qquad f_{ice}+f_{gas}=w
$$

*Uses:* S4. *Operation:* definition; substitution of the bounds of S4. *Checked by:* `check_s4` in `scratch/check.py`: S4: volume f_ice + f_gas - w: max 0.0e+00 (4.2e6 states)

### S6. No gas layer under ice at a grain; grain-side ice stores almost nothing

Under ice, pore nodes are 1, so $\phi_h\ge S_g$ for any grain-node values in $[0,1]$. Since $f_{gas}$ falls as $\phi$ rises, $f_{gas}\le w-\phi_e(S_g,S_g)\le\tfrac32\delta_w$ (req. 4.5). For the same reason, grain-side $\phi$ above $S_g$ adds at most $\tfrac32\delta_w$ of ice.

$$
f_{gas}\le w-\phi_e(S_g,S_g)=\delta_w(1-S_g)+\tfrac{\kappa}{2}\delta_w\le\tfrac32\delta_w
$$

*Uses:* S4, S5. *Operation:* monotonicity of $\phi_e$; evaluation on a 1D quadratic B-spline wall. *Checked by:* `check_s3` in `scratch/check.py`: S3: fill 0 under ice: max f_gas = 1.500e-06 = 1.500 delta_w ; gas per wall area = 4.999e-06 h ; 200 random grain-node values in [0,1]: max f_gas = 1.445 delta_w ; w - phi_e(S,S) over S in [0,1]: max = 1.5000 delta_w

### S7. Exact back map by piecewise inversion

With $g=f_{ice}/\lambda$, the map has three pieces: $g=\phi$ for $\phi\le a$; $g=\phi-\kappa(\phi-a)^2/(2\delta_w)$ on $[a,a+\delta_w]$; and $g=(1-\kappa)\phi+\kappa(a+\delta_w/2)$ above. I invert each piece: the quadratic root in $[0,\delta_w]$, written without dividing by $\kappa$, and a linear solve. Then I add the clamped parts. The result is exact for all $S_g\in[0,1]$ and $\phi\in[0,1]$.

$$
\phi_b=\min(g_b,a)+\frac{2u_c}{1+\sqrt{1-2\kappa u_c/\delta_w}}+\frac{\max(g_b-a-\delta_w(1-\kappa/2),0)}{1-\kappa},\ u_c=\min(\max(g_b-a,0),\delta_w(1-\tfrac\kappa2))
$$

*Uses:* S4, S5. *Operation:* inversion of each piece (quadratic formula, rationalized) and sum of clamped pieces. *Checked by:* `check_s4` in `scratch/check.py`: S4: 4200260 states, round trip max |phi_b - phi| = 1.08e-10 ; max |phi_b - phi| * min slope = 1.81e-16 ; max |f_ice(phi_b) - f_ice| = 1.11e-16 ; phi_b in [0,1]: True ; time 0.45 s ; harness pore nodes (S=1): max|phi_b - I| = 0.0e+00 ; grain nodes (S=0, I=0): phi_b = 0.0e+00

### S8. Storage rates by the chain rule (dC_dt folded in)

Since $\partial_tw=0$ and the clamp in $a_s$ is inactive for $\phi\in[0,1]$ (A4), $wa_s=w-(1-\delta_a)\phi_e$. Differentiating $m_t$ and $e_t$ in $t$ gives $F_0$ of the water and energy equations exactly. The S123 $dC_{dt}$ becomes the first two terms of $\dot e$.

$$
\dot m=(\rho_i-(1-\delta_a)\rho_v)\phi_e'\partial_t\phi+wa_s\partial_t\rho_v,\ \ \dot e=C_v\partial_tT_K+(T_K-T_0)(c_i\rho_i-C_g)\phi_e'\partial_t\phi+L_{sub}(wa_s\partial_t\rho_v-(1-\delta_a)\rho_v\phi_e'\partial_t\phi)
$$

*Uses:* S1, S4. *Operation:* product and chain rule in $t$. *Checked by:* `check_s5` in `scratch/check.py`: S5: 394 states in all three pieces of phi_e (50 digits): max rel |dm_dt - central diff of m_t| = 3.1e-18 ; max rel |de_dt - central diff of e_t| = 2.1e-29

### S9. No-grain equations identical to S107

At $P_m\equiv1$: $S_g=\sigma=w=\lambda=1$, $\kappa=0$, so $\phi_e=\phi$ and $\phi_e'=1$ for every $\phi$, and $a_s=a_g$. Every storage, flux and rate is the S107 one, and $R_\phi$ is unchanged from S135 S11.

$$
P_m\equiv1:\ (\phi_e,\phi_e',a_s,m_t,C_v,k_v,e_t)=(\phi,1,a_g,m_t,C_v,k_v,e_t)_{S107}
$$

*Uses:* S4, S8. *Operation:* substitution of $S_g=1$ and term-by-term comparison. *Checked by:* `check_s5` in `scratch/check.py`: S5: S_g = 1: max|m_t - m_t(S107)| = 0.0e+00 ; max|C_v - C_v(S107)| = 0.0e+00 ; max|a_s - a_g| = 0.0e+00 ; max|dphi_e - 1| = 0.0e+00

### S10. Outputs vs stored water and energy

Substituting S5 into $m_t$ gives $wa_s=f_{gas}+\delta_af_{ice}$. The output water therefore falls short of $m_t$ by $\delta_a\rho_vf_{ice}$. The sensible energy counted with $f_{ice}$, $f_{gas}$ and $1-f_{ice}-f_{gas}=1-w$ equals $C_v(T_K-T_0)$ exactly, so the energy gap is $L_{sub}\delta_a\rho_vf_{ice}$. Relative to the ice it is $\delta_a\rho_v/\rho_i\le5.3\times10^{-11}$.

$$
m_t-(\rho_if_{ice}+\rho_vf_{gas})=\delta_a\rho_vf_{ice},\quad e_t-E_{out}=L_{sub}\delta_a\rho_vf_{ice},\quad \frac{\delta_a\rho_{vs}(T_{off})}{\rho_i}=5.3\times10^{-11}
$$

*Uses:* S5, S1. *Operation:* substitution of S5 into $m_t$ and $e_t$. *Checked by:* `check_s6` in `scratch/check.py`: S6: max |m_t - (rho_i f_ice + rho_v f_gas) - delta_a rho_v f_ice| / m_t = 2.2e-16 ; rho_vs(T_hi) = 4.8498e-03 kg m^-3 ; delta_a rho_v,max / rho_i = 5.320e-11 ; at rho_vs(T_hi) only: 5.277e-11 ; max |e_t - E_out - L delta_a rho_v f_ice| / (L rho_i + |C_v (T-T0)|) = 1.9e-17

### S11. Outputs conserved in time up to the bound

Integrate the water equation over a closed sample: $\int m_t$ is constant. By S10, $M_{out}(t)=\int m_t-\delta_aA_v(t)$ with $A_v=\int\rho_vf_{ice}\ge0$. So $M_{out}$ changes only by $\delta_a\Delta A_v$, which is at most $5.3\times10^{-11}$ of the larger ice mass. The energy output is bounded the same way, with a factor $L_{sub}$.

$$
\frac{|M_{out}(t)-M_{out}(0)|}{\rho_i\max_\tau\int f_{ice}dV}\le\frac{\delta_a\max\rho_v}{\rho_i}\approx5.3\times10^{-11}
$$

*Uses:* S10, S8. *Operation:* integrate over the closed domain; divergence theorem; bound $|A_v(t)-A_v(0)|\le\max(A_v)$. *Checked by:* `check_s6` in `scratch/check.py`: S6: toy history: max |M_out(t) - M_out(0)| / (rho_i int f_ice) = 5.22e-11 <= 5.28e-11

### S12. Residuals at t = 0 and their effect on stored water and energy

For harness states, the back map gives $\phi=I_c$ at pore nodes and 0 at grain nodes: the same initial fields as S135. So $R_\phi(0)$ is the S135 value ($|S_gf'|\le0.155$ in the wall band), and $R_m$, $R_e$ get no conversion source ($\partial_tw=0$, no $\psi_s$). Stored minus contract water at $t=0$ is $\rho_i(f_{ice}-I_h)+\rho_v(f_{gas}-G_h)+\delta_a\rho_vf_{ice}$, with $|f_{ice}-I_h|\le\tfrac12\delta_w$ and $|f_{gas}-G_h|\le\tfrac32\delta_w$. The relaxation of grain-side $\phi$ driven by $R_\phi$ stores at most $\Delta M=4.5\times10^{-10}$ kg m$^{-2}$, redistributed with exact total conservation.

$$
|f_{ice}-I_h|\le\tfrac12\delta_w,\ |f_{gas}-G_h|\le\tfrac32\delta_w,\ \Delta M=4.5\times10^{-10}\,\mathrm{kg\,m^{-2}}\le\tfrac32\rho_i\delta_w(p+2)h,\ L_{sub}\Delta M=1.3\times10^{-3}\,\mathrm{J\,m^{-2}}
$$

*Uses:* S6, S7, S10. *Operation:* evaluate each residual and departure on harness states of a 1D quadratic B-spline wall; integrate $\rho_i\Delta\phi_e$ when the band grain nodes rise 0 to 1. *Checked by:* `check_s8` in `scratch/check.py`: S3: 200 harness states: max |f_ice - I_h| = 0.500 delta_w ; max |f_gas - G_h| = 1.500 delta_w ; t=0 fill-0 state: max |S_g f'(phi_h)| in band = 0.155 ; S8: dM = 4.478e-10 kg m^-2 ; rho_i int over their support of (w - phi_e) = 5.511e-10 ; bound 1.5 rho_i delta_w (p+2) h = 8.271e-10 ; L dM = 1.27e-03 J m^-2 ; f_gas after: max 1.00e-06 ; deep grain phi = 0: phi_e = 0.0e+00

### S13. Model-file names removed

After the S135 changes and these, the only resolution length left is $W$. A scan of every function, equation and $W$ bound shows that chi_c, m_ra, b_min, x_leak, ell_st, ell_sl, R_gmin and c_ext are referenced nowhere, nor are m_sh, dC_dt and C_v_t. They can be removed. No bare e is used.

$$
\{\chi_c,m_{ra},b_{min},x_{leak},\ell_{st},\ell_{sl},R_{gmin},c_{ext},m_{sh},dC_{dt}\}\cap\text{referenced}=\varnothing
$$

*Uses:* S8, S1. *Operation:* token scan of the new function set built from S123_model.json. *Checked by:* `check_s9` in `scratch/check.py`: S9: referenced in the new model: chi_c, m_ra, b_min, x_leak, ell_st, ell_sl, R_gmin, c_ext, xi_g, ell_s, m_sh, dC_dt, C_v_t all False ; params unreferenced: ['R_gmin', 'b_min', 'c_ext', 'chi_c', 'ell_sl', 'ell_st', 'm_ra', 'x_leak'] ; undeclared names: [] ; bare 'e' token used: False

### S14. Collected equations and units

The result collects the definitions, the three field equations and the local back map. Each term of the water equation is in kg m$^{-3}$ s$^{-1}$ and each term of the energy equation in W m$^{-3}$. $\phi_e$, $\sigma$, $a$, $\kappa$, $\lambda$ and the ramps are dimensionless.

$$
\dot m+\nabla\cdot(S_g\mathbf J)=0,\quad \dot e-\nabla\cdot(k_v\nabla T_K-L_{sub}S_g\mathbf J)=0,\quad R_\phi=0,\quad \phi|_{t=0}=\phi_b
$$

*Uses:* S4, S5, S7, S8, S1. *Operation:* collect; pint evaluation of each term; SymPy parse of the tuple. *Checked by:* `check_units` in `scratch/check.py`: UNITS: water ['kilogram / meter ** 3 / second'] ; energy ['watt / meter ** 3'] ; m_t kilogram / meter ** 3 ; e_t joule / meter ** 3 ; (scratch/parse.py: parsed tuple of 31 equations, unknown names: [])

## Result

$$
\Big(S_g-\min(\max(P_m,0),1),\ w-(\delta_w+(1-\delta_w)S_g),\ \sigma-\max(S_g,\delta_w),\ a-(\sigma-\delta_w),\ \lambda-\tfrac{w}{\delta_w+(1-\delta_w)\sigma},\ \kappa-\tfrac{(1-\delta_w)(1-\sigma)}{1-\sigma+\delta_w/2},\ \phi_e-\lambda\big(\phi-\kappa R_\delta(\phi-a)\big),\ \phi_e'-\lambda\big(1-\kappa r_\delta(\phi-a)\big),\ a_s-\big(\delta_a+(1-\delta_a)\min(\max(1-\tfrac{\phi_e}{w},0),1)\big),\ f_{ice}-\min(\max(\phi_e,0),w),\ f_{gas}-(w-f_{ice}),\ m_t-(\rho_i\phi_e+\rho_vwa_s),\ C_v-(c_i\rho_i\phi_e+C_g(w-\phi_e)+c_r\rho_r(1-w)),\ e_t-(C_v(T_K-T_0)+L_{sub}\rho_vwa_s),\ k_v-(k_i\phi_e+k_a(w-\phi_e)+k_r(1-w)),\ \mathbf J+\tfrac{D_v}{T_K}[a_s\nabla(\rho_vT_K)+(1-a_s)\nabla\phi\,G_n],\ \dot m-\big((\rho_i-(1-\delta_a)\rho_v)\phi_e'\partial_t\phi+wa_s\partial_t\rho_v\big),\ \dot e-\big(C_v\partial_tT_K+(T_K-T_0)(c_i\rho_i-C_g)\phi_e'\partial_t\phi+L_{sub}(wa_s\partial_t\rho_v-(1-\delta_a)\rho_v\phi_e'\partial_t\phi)\big),\ \dot m+\nabla\cdot(S_g\mathbf J),\ \dot e-\nabla\cdot(k_v\nabla T_K-L_{sub}S_g\mathbf J),\ R_\phi,\ g_b-\tfrac{\min(\max(I_c,0),w)}{\lambda},\ u_c-\min(\max(g_b-a,0),\delta_w(1-\tfrac{\kappa}{2})),\ \phi_b-\Big(\min(g_b,a)+\tfrac{2u_c}{1+\sqrt{1-2\kappa u_c/\delta_w}}+\tfrac{\max(g_b-a-\delta_w(1-\kappa/2),0)}{1-\kappa}\Big),\ \phi|_{t=0}-\phi_b,\ \rho_v|_{t=0}-\rho_{v,c},\ T_K|_{t=0}-(T_c+T_{off})\Big)=0
$$

Graded SymPy form:

```
(S_g(x, y, z) - Min(Max(pore_mask(x, y, z), 0), 1), w_wt(x, y, z) - (delta_w + (1 - delta_w)*S_g(x, y, z)), sig_g(x, y, z) - Max(S_g(x, y, z), delta_w), a_r(x, y, z) - (sig_g(x, y, z) - delta_w), lam_s(x, y, z) - w_wt(x, y, z)/(delta_w + (1 - delta_w)*sig_g(x, y, z)), kap(x, y, z) - (1 - delta_w)*(1 - sig_g(x, y, z))/(1 - sig_g(x, y, z) + delta_w/2), phi_e(x, y, z, t) - lam_s(x, y, z)*(phi(x, y, z, t) - kap(x, y, z)*(Min(Max(phi(x, y, z, t) - a_r(x, y, z), 0), delta_w)**2/(2*delta_w) + Max(phi(x, y, z, t) - a_r(x, y, z) - delta_w, 0))), dphi_e(x, y, z, t) - lam_s(x, y, z)*(1 - kap(x, y, z)*Min(Max(phi(x, y, z, t) - a_r(x, y, z), 0), delta_w)/delta_w), a_s(x, y, z, t) - (delta_a + (1 - delta_a)*Min(Max(1 - phi_e(x, y, z, t)/w_wt(x, y, z), 0), 1)), f_ice(x, y, z, t) - Min(Max(phi_e(x, y, z, t), 0), w_wt(x, y, z)), f_gas(x, y, z, t) - (w_wt(x, y, z) - f_ice(x, y, z, t)), m_t(x, y, z, t) - (rho_i*phi_e(x, y, z, t) + rho_v(x, y, z, t)*w_wt(x, y, z)*a_s(x, y, z, t)), C_v(x, y, z, t) - (c_i*rho_i*phi_e(x, y, z, t) + C_g*(w_wt(x, y, z) - phi_e(x, y, z, t)) + c_r*rho_r*(1 - w_wt(x, y, z))), e_t(x, y, z, t) - (C_v(x, y, z, t)*(T_K(x, y, z, t) - T_0) + L_sub*rho_v(x, y, z, t)*w_wt(x, y, z)*a_s(x, y, z, t)), k_v(x, y, z, t) - (k_i*phi_e(x, y, z, t) + k_a*(w_wt(x, y, z) - phi_e(x, y, z, t)) + k_r*(1 - w_wt(x, y, z))), G_n(x, y, z, t) - (Derivative(phi(x, y, z, t), x)*(T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), x) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), x)) + Derivative(phi(x, y, z, t), y)*(T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), y) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), y)) + Derivative(phi(x, y, z, t), z)*(T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), z) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), z)))/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2 + delta_a**2/W**2), J_x(x, y, z, t) + D_v(T_K(x, y, z, t))*(a_s(x, y, z, t)*(T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), x) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), x)) + (1 - a_s(x, y, z, t))*Derivative(phi(x, y, z, t), x)*G_n(x, y, z, t))/T_K(x, y, z, t), J_y(x, y, z, t) + D_v(T_K(x, y, z, t))*(a_s(x, y, z, t)*(T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), y) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), y)) + (1 - a_s(x, y, z, t))*Derivative(phi(x, y, z, t), y)*G_n(x, y, z, t))/T_K(x, y, z, t), J_z(x, y, z, t) + D_v(T_K(x, y, z, t))*(a_s(x, y, z, t)*(T_K(x, y, z, t)*Derivative(rho_v(x, y, z, t), z) + rho_v(x, y, z, t)*Derivative(T_K(x, y, z, t), z)) + (1 - a_s(x, y, z, t))*Derivative(phi(x, y, z, t), z)*G_n(x, y, z, t))/T_K(x, y, z, t), dm_dt(x, y, z, t) - ((rho_i - (1 - delta_a)*rho_v(x, y, z, t))*dphi_e(x, y, z, t)*Derivative(phi(x, y, z, t), t) + w_wt(x, y, z)*a_s(x, y, z, t)*Derivative(rho_v(x, y, z, t), t)), de_dt(x, y, z, t) - (C_v(x, y, z, t)*Derivative(T_K(x, y, z, t), t) + (T_K(x, y, z, t) - T_0)*(c_i*rho_i - C_g)*dphi_e(x, y, z, t)*Derivative(phi(x, y, z, t), t) + L_sub*(w_wt(x, y, z)*a_s(x, y, z, t)*Derivative(rho_v(x, y, z, t), t) - (1 - delta_a)*rho_v(x, y, z, t)*dphi_e(x, y, z, t)*Derivative(phi(x, y, z, t), t))), dm_dt(x, y, z, t) + Derivative(S_g(x, y, z)*J_x(x, y, z, t), x) + Derivative(S_g(x, y, z)*J_y(x, y, z, t), y) + Derivative(S_g(x, y, z)*J_z(x, y, z, t), z), de_dt(x, y, z, t) - (Derivative(k_v(x, y, z, t)*Derivative(T_K(x, y, z, t), x) - L_sub*S_g(x, y, z)*J_x(x, y, z, t), x) + Derivative(k_v(x, y, z, t)*Derivative(T_K(x, y, z, t), y) - L_sub*S_g(x, y, z)*J_y(x, y, z, t), y) + Derivative(k_v(x, y, z, t)*Derivative(T_K(x, y, z, t), z) - L_sub*S_g(x, y, z)*J_z(x, y, z, t), z)), F_wet(x, y, z, t) - sqrt(2)*W*cos(theta)*phi(x, y, z, t)*(1 - phi(x, y, z, t))*sqrt(Derivative(pore_mask(x, y, z), x)**2 + Derivative(pore_mask(x, y, z), y)**2 + Derivative(pore_mask(x, y, z), z)**2 + delta_a**2/W**2), w_wt(x, y, z)*tau_phi(x, y, z, t)*(Derivative(phi(x, y, z, t), t) + G_lim(x, y, z, t)) + S_g(x, y, z)*f_dw(x, y, z, t) - S_g(x, y, z)*lam_c(x, y, z, t)*g_tl(x, y, z, t)*U_s(x, y, z, t) - F_wet(x, y, z, t) - (Derivative(S_g(x, y, z)*W**2*Derivative(phi(x, y, z, t), x), x) + Derivative(S_g(x, y, z)*W**2*Derivative(phi(x, y, z, t), y), y) + Derivative(S_g(x, y, z)*W**2*Derivative(phi(x, y, z, t), z), z)), g_b(x, y, z) - Min(Max(I_c(x, y, z), 0), w_wt(x, y, z))/lam_s(x, y, z), u_c(x, y, z) - Min(Max(g_b(x, y, z) - a_r(x, y, z), 0), delta_w*(1 - kap(x, y, z)/2)), phi_b(x, y, z) - (Min(g_b(x, y, z), a_r(x, y, z)) + 2*u_c(x, y, z)/(1 + sqrt(1 - 2*kap(x, y, z)*u_c(x, y, z)/delta_w)) + Max(g_b(x, y, z) - a_r(x, y, z) - delta_w*(1 - kap(x, y, z)/2), 0)/(1 - kap(x, y, z))), phi(x, y, z, 0) - phi_b(x, y, z), rho_v(x, y, z, 0) - rho_vc(x, y, z), T_K(x, y, z, 0) - (T_c(x, y, z) + T_off))
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Floor gas and grain-side storage | $f_{gas}\le\tfrac32\delta_w$ under ice touching a grain, and grain-side $\phi$ can store at most $\tfrac32\delta_w$ of ice ($w=\delta_w$ deep in a grain, versus 0 in S135). This is the existing $\delta_w$ floor class, relative size $\le1.5\times10^{-6}$. It is kept in the result. |
| Output-vs-stored gap $\delta_a\rho_vf_{ice}$ | Relative to the ice it is $\delta_a\rho_{vs}(T_{off})/\rho_i=5.3\times10^{-11}$ at most. It comes from the $\delta_a$ storage floor that keeps the $\rho_v$ equation nondegenerate under ice. It is kept. |
| Round-off amplification of the back map | The smallest slope of $\phi_e$ is $0.75\delta_w$, so round-off of $f_{ice}$ (about $10^{-16}$) becomes up to $1.1\times10^{-10}$ in recovered grain-side $\phi$. The recovered $f_{ice}$ matches to $1.1\times10^{-16}$. |
| Grain-side relaxation driven by $R_\phi(0)$ | It stores at most $\Delta M=4.5\times10^{-10}$ kg m$^{-2}$ per wall area ($L_{sub}\Delta M=1.3\times10^{-3}$ J m$^{-2}$). This is 8 times S135's $5.3\times10^{-11}$, because deep-grain points now hold up to $\delta_w$. Total water and energy stay exactly conserved. |
| Grain-node values at contact lines | Where $\phi_h<S_g-\delta_w$, grain-node values add up to $1-S_g$ to $f_{ice}$ within $ph/2$ of the wall and $W$ of the contact line. This is $O(phW)$ per unit line length, unchanged from S135. |
| Newton stiffness of the ramp | $\phi_e''$ jumps by up to $1/\delta_w$ at the ramp ends, as in S135's ramp. This is untested in the solver. |

## Questions

- {'to': 'foreman', 'text': 'Known limits to state in the model file: (1) contract states outside the image (f_ice + f_gas != w) get no guarantee from the back map (S138.Q3 gate); (2) S135.Q1: contact angle guaranteed only for 30 to 150 degrees with the mesh-fixed wall band; (3) S135.Q3: the round trip and band results assume pore_mask is evaluated with the field basis and at the same points in to_contract and from_contract (A2, A3). S135.Q2 (non-invertible back map) is resolved by this step. Please confirm that these are the limits to carry.'}
- {'to': 'foreman', 'text': "The S138 answer and the 'S138.Q1 list' are not in inputs/. I removed only names that the scan shows unreferenced: chi_c, m_ra, b_min, x_leak, ell_st, ell_sl, R_gmin, c_ext, plus m_sh, dC_dt (folded into de_dt) and C_v_t. If the S138.Q1 list contains other names, they should be scanned the same way (check_s9) before removal."}
- {'to': 'foreman', 'text': 'The new map lets deep-grain phi store up to delta_w (S135 stored 0 there), so the grain-side relaxation bound is Delta M = 4.5e-10 kg m^-2, versus 5.3e-11 in S135. Both are far below any test tolerance I can estimate, and the totals stay exactly conserved. Is this acceptable?'}

