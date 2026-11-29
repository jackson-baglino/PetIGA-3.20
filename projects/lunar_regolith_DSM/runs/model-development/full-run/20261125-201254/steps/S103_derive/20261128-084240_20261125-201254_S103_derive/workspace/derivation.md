# 20261125-201254_S103_derive

Run `20261128-084240_20261125-201254_S103_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Retry of S102 with one change: write temperature differences (dT_s etc.) in units 'K'. Never use 'delta_kelvin'. Use only plain registry units: K, Pa, m, s, kg, J, W, mol, 1. The rest is as in S102. Output contract only; change no law, bound, mesh rule or resolution length. Declare psi_s, phi, rho_v, T, pore_mask and every name you use, with units. (A) For each field, write the forward map (ice fraction, gas fraction, contract temperature in deg C, vapor density) and the back map, in full under the field's own name. Field T is in K. T_off = 273.15 K, sourced to S087 via T_hi. temp0 is in deg C. Give psi_s and phi a grain_value. S_m(psi_s) may serve as the pore fraction (S102.Q1). The harness sets ice = share*pore_mask and gas = (1-share)*pore_mask. Each back map must exactly invert its forward map. Maps must be finite at pore_mask 0, 1e-12, 1e-6 and 1e-3 for shares 0, 0.5 and 1. Guards stay inactive over psi_s [3/5, 9/10], phi [1/5, 4/5], T = (temp0+T_off) +- dT_s/20 (dT_s = 1 K), rho_v = rho_vs(temp0+T_off)(1 +- 1e-3). Notes: the gap between contract totals and stored mass (at most delta_w, delta_a); the t = 0 mismatch of a psi_s built by the back map. (B) Checks: 20 random states, both directions, pore_mask varied, error below 1e-10; grain-edge finiteness. (C) Remove unused params. Use only declared names plus exp, log, sqrt, tanh, sin, cos, Max, Min, Abs, pi. No bare 'e'. Keep result_expr under 6000 characters. Keep checks fast.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\psi_s$ | field psi_s(x,y,z,t): smoothed pore indicator, solution of psi_s - div(ell_s^2 grad psi_s) = pore_mask (S078, S091); in [0,1] | 1 | 1 | introduced |
| $\phi$ | field phi(x,y,z,t): ice phase field, 1 in ice, 0 in gas, 0 in grains (S078) | 1 | 0.5 | introduced |
| $\rho_v$ | field rho_v(x,y,z,t): vapor density per unit gas volume (S078) | $\mathrm{kg\,m^{-3}}$ | 1e-06 | introduced |
| $T$ | field T(x,y,z,t): temperature in kelvin (S078) | $\mathrm{K}$ | 200 | introduced |
| $P_m$ | geometry input pore_mask(x,y,z): 1 in pore, 0 in grain; the harness sets ice = share*pore_mask, gas = (1-share)*pore_mask | 1 | 1 | introduced |
| $S_m(\psi_s)$ | function S_sh(x,y,z,t): sharpened wall indicator (S078/S087), used here as the contract pore fraction (S102.Q1) | 1 | 1 | introduced |
| $m$ | sharpening exponent ell_s/xi_g = 4.0825 (S087 S8) | 1 | 4.08 | introduced |
| $\phi_c$ | function phi_c(x,y,z,t): phi clamped to [0,1] (guard; inactive for physical states) | 1 | 0.5 | introduced |
| $f_i$ | function f_ice(x,y,z,t): contract ice volume fraction | 1 | 0.4 | introduced |
| $f_g$ | function f_gas(x,y,z,t): contract gas volume fraction | 1 | 0.3 | introduced |
| $T_C$ | function temp_C(x,y,z,t): contract temperature, T - T_off; its value in K equals the Celsius temperature | $\mathrm{K}$ | -73 | introduced |
| $\rho_{v,c}$ | function rho_vc(x,y,z,t): contract vapor density per unit gas volume | $\mathrm{kg\,m^{-3}}$ | 1e-06 | introduced |
| $T_{off}$ | Celsius offset 273.15 K, equal to T_hi of S087 (highest brief temperature, 0 deg C) | $\mathrm{K}$ | 273 | introduced |
| $T_{hi}$ | highest temperature of the brief, 273.15 K (S087) | $\mathrm{K}$ | 273 | introduced |
| $p_c$ | function p_c(x,y,z,t): pore fraction recovered from the contract, f_ice + f_gas clamped to [0,1] | 1 | 1 | introduced |
| $\psi_b$ | function psi_b(x,y,z,t): back map of psi_s, S_m^{-1}(p_c) | 1 | 0.8 | introduced |
| $\phi_b$ | function phi_b(x,y,z,t): back map of phi, the ice share f_ice/(f_ice+f_gas) with floor p_fl | 1 | 0.5 | introduced |
| $T_b$ | function T_b(x,y,z,t): back map of T | $\mathrm{K}$ | 200 | introduced |
| $\rho_{vb}$ | function rho_vb(x,y,z,t): back map of rho_v | $\mathrm{kg\,m^{-3}}$ | 1e-06 | introduced |
| $p_{fl}$ | denominator floor of the phi back map, 1e-30: below the smallest tested pore fraction 1e-12, far above double underflow | 1 | 1e-30 | introduced |
| $\psi_{gr}$ | grain_value of psi_s: 0 (back-map value at pore fraction 0; deep-grain limit of the elliptic psi_s) | 1 | 0 | introduced |
| $\phi_{gr}$ | grain_value of phi: 0 (S078 S13: phi frozen at 0 in grains) | 1 | 0 | introduced |
| $w$ | function w_wt(x,y,z,t): storage weight delta_w + (1-delta_w) S_m (S087) | 1 | 1 | introduced |
| $a_g$ | function a_g(x,y,z,t): floored gas factor delta_a + (1-delta_a) clamp(1-phi) (S087) | 1 | 0.5 | introduced |
| $m_t$ | function m_t(x,y,z,t): stored water mass per unit volume w(rho_i phi + a_g rho_v) (S087) | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $\Delta m_c$ | function dm_c(x,y,z,t): stored water mass minus contract water mass per unit volume | $\mathrm{kg\,m^{-3}}$ | 0.0005 | introduced |
| $\delta_w$ | storage-weight floor 1e-6 (S087) | 1 | 1e-06 | introduced |
| $\delta_a$ | gas-factor floor 1e-5 (S087) | 1 | 1e-05 | introduced |
| $\rho_i$ | ice density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $T_{C,0}$ | run temperature as a Celsius value (T_0 - T_off); used only for the guard ranges and checks | $\mathrm{K}$ | -40 | introduced |
| $\Delta T_s$ | temperature difference across a sample, 1 K (brief section 2); used only for the guard ranges and checks | $\mathrm{K}$ | 1 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density m_w P_vs(T)/(k_B T), parameters.json law (S087); used only for the guard ranges and checks | $\mathrm{kg\,m^{-3}}$ | 1e-06 | introduced |
| $s_h$ | ice share of the pore space set by the harness, in [0,1] | 1 | 0.5 | introduced |
| $\psi_s^*$ | solution of psi_s - div(ell_s^2 grad psi_s) = pore_mask (S091 S1), the psi_s the solver holds after its first solve | 1 | 0.9 | introduced |
| $\ell_s$ | smoothing length of psi_s, 0.6124 um (S087) | $\mathrm{m}$ | 6.12e-07 | introduced |
| $\xi_g$ | width of the sharpened wall indicator, 0.15 um (S087) | $\mathrm{m}$ | 1.5e-07 | introduced |
| $\delta_g$ | allowed wall shift from smoothing, h/2 (S087) | $\mathrm{m}$ | 7.5e-08 | introduced |
| $d$ | distance from a flat grain wall | $\mathrm{m}$ | 1e-07 | introduced |
| $q$ | 2 - 2 p_c on the upper branch of the inverse (positive for p_c < 1) | 1 | 0.2 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from 193.15 to 273.15 K with differences of order 1 K (given).
- **A2.** A2: Physical states have $\phi\in[0,1]$, and $\psi_s\in[0,1]$ by the maximum principle of its elliptic equation (S078 S13, S091 S1).
- **A3.** A3: $S_m(\psi_s)$ serves as the contract pore fraction (S102.Q1), not the storage weight $w$.
- **A4.** A4: Grain values: $\phi=0$ (S078 S13) and $\psi_s=0$, the back-map value at pore fraction 0.
- **A5.** A5: $\delta_w\le\delta_a$ ($10^{-6}\le10^{-5}$, S087), used for the mass-gap bound.

## Derivation

### S1. Celsius offset

The contract temperature is the Celsius temperature. The offset is $T_{hi}=273.15$ K of S087, which is $0\,^\circ$C, the top of the brief's range. Writing $T_C=T-T_{off}$ keeps $T_C$ in K (a temperature difference), so no offset unit is needed.

$$
T_{off}-T_{hi}=0,\qquad T_{hi}=273.15\,\mathrm K
$$

*Uses:* given. *Operation:* definition, sourced to S087's $T_{hi}$. *Checked by:* `check_s1` in `scratch/check.py`: S1: T_off - T_hi = 0.0 ; T_hi (S087) = 273.15 K = T_m(0 degC) + 273.15 K

### S2. S_m as pore fraction; branches

S102.Q1 lets $S_m(\psi_s)$ serve as the pore fraction. I use the S087 product form. On $[0,\tfrac12]$ it is $\tfrac12(2\psi_s)^m$, and on $[\tfrac12,1]$ it is $1-\tfrac12(2-2\psi_s)^m$. Both branches equal $\tfrac12$ at $\psi_s=\tfrac12$ and are strictly increasing on $(0,1)$, so $S_m$ is a bijection of $[0,1]$.

$$
S_m(\psi_s)=(2c)^m\Big(1-\tfrac12(2-2d)^m\Big),\ c=\min(\max(\psi_s,0),\tfrac12),\ d=\max(\min(\psi_s,1),\tfrac12),\ S_m'>0\ \text{on }(0,1)
$$

*Uses:* given, A3. *Operation:* evaluate the product form on each branch; differentiate. *Checked by:* `check_s2` in `scratch/check.py`: S2: S_m branch values at 1/2: 1/2 1/2 ; dS/ds lo = m*(2*s)**m/(2*s) ; hi = m*(2 - 2*s)**(m - 1) ; parsed S_sh at s=0.3 minus lo: 0 ; at s=0.8 minus hi: 0

### S3. Forward maps of the fractions

The ice fraction is the pore fraction times the clamped phase field, and the gas fraction is the rest of the pore. Their sum is $S_m$, and the ice share is $\phi_c$. Both are therefore recoverable. The clamp keeps both fractions non-negative (requirement 4.8).

$$
f_i=S_m(\psi_s)\,\phi_c,\quad f_g=S_m(\psi_s)(1-\phi_c),\quad \phi_c=\min(\max(\phi,0),1),\quad f_i+f_g=S_m
$$

*Uses:* S2, A2. *Operation:* multiply $S_m$ by $\phi_c$ and by $1-\phi_c$. *Checked by:* `check_s3` in `scratch/check.py`: S3: f_ice + f_gas = S ; f_ice/(f_ice+f_gas) = phi

### S4. Forward maps of temperature and vapor

The contract temperature is $T$ shifted by $T_{off}$. The contract vapor density is the field itself, per unit gas volume. No guard is applied, so a negative undershoot stays visible to the tests.

$$
T_C=T-T_{off},\qquad \rho_{v,c}=\rho_v
$$

*Uses:* S1, given. *Operation:* definition. *Checked by:* `check_s14` in `scratch/check.py`: S14: temp_C - (T - T_off) -> {'kelvin'} OK ; rho_vb - rho_vc -> {'kilogram / meter ** 3'} OK

### S5. Pore fraction from the contract

By S3, $f_i+f_g=S_m(\psi_s)$. So the sum of the contract fractions, clamped to $[0,1]$ as a guard, is the argument of the inverse. In the harness it equals pore_mask up to round-off.

$$
p_c=\min(\max(f_i+f_g,0),1)=S_m(\psi_s)\ \ (\text{and }=P_m\text{ for the harness states})
$$

*Uses:* S3. *Operation:* add the two fraction maps. *Checked by:* `check_s3` in `scratch/check.py`: S3: f_ice + f_gas = S

### S6. Back map of psi_s

I invert each branch of $S_m$: $p=\tfrac12(2\psi)^m$ gives $\psi=\tfrac12(2p)^{1/m}$, and $p=1-\tfrac12(2-2\psi)^m$ gives $\psi=1-\tfrac12(2-2p)^{1/m}$. I join the two branches with Min/Max, as in S2. The inverse is exact both ways on $[0,1]$, and it is finite at $p_c=0$ and $p_c=1$, where the roots are of 0.

$$
\psi_b=\tfrac12\big(2\min(p_c,\tfrac12)\big)^{1/m}+\tfrac12-\tfrac12\big(2-2\max(p_c,\tfrac12)\big)^{1/m}
$$

*Uses:* S2, S5. *Operation:* solve each branch for $\psi_s$; combine with Min/Max. *Checked by:* `check_s6` in `scratch/check.py`: S6: S_m(inv(p)) - p: 0 0 ; inv(S_m(s)) - s: 0 0 ; parsed psi_b minus branch: 0 0

### S7. Back map of phi

By S3 the ice share $f_i/(f_i+f_g)$ equals $\phi_c$. The denominator is floored at $p_{fl}=10^{-30}$ so that the map is finite at pore fraction 0. The floor is inactive for every pore fraction $\ge10^{-30}$, which includes all the tested ones. The outer clamp is a guard and is inactive for shares in $[0,1]$.

$$
\phi_b=\min\Big(\max\Big(\frac{f_i}{\max(f_i+f_g,p_{fl})},0\Big),1\Big)
$$

*Uses:* S3. *Operation:* divide $f_i$ by $f_i+f_g$. *Checked by:* `check_s7` in `scratch/check.py`: S7: phi_b(f_i=S phi, f_g=S(1-phi)) - phi = 0

### S8. Back maps of T and rho_v

I invert the two affine maps of S4 directly.

$$
T_b=T_C+T_{off},\qquad \rho_{vb}=\rho_{v,c}
$$

*Uses:* S4. *Operation:* solve S4 for $T$ and $\rho_v$. *Checked by:* `check_s8` in `scratch/check.py`: S8: T_b(temp_C(T)) - T = 0 ; rho_vb(rho_vc(rho_v)) - rho_v = 0

### S9. Grain values

At pore fraction 0 the back maps give $\psi_b=0$ and $\phi_b=0$. These are the grain values: $\phi=0$ in grains (S078 S13), and $\psi_s\to0$ deep in a grain. $T$ is physical in grains. $\rho_v$ has no meaning there and keeps its value, as in S078 S13.

$$
\psi_{gr}=\psi_b|_{p_c=0}=0,\qquad \phi_{gr}=\phi_b|_{p_c=0}=0
$$

*Uses:* S6, S7, A4. *Operation:* evaluate S6 and S7 at $f_i=f_g=0$. *Checked by:* `check_s9` in `scratch/check.py`: S9: at pore fraction 0: psi_b = 0.0 , phi_b = 0.0 ; grain values psi_gr = 0.0 , phi_gr = 0.0

### S10. Guards inactive over the stated ranges

I evaluate every guard (the $\phi$ clamp, the $p_c$ clamp, the floor $p_{fl}$, the $\phi_b$ clamp) over $\psi_s\in[\tfrac35,\tfrac9{10}]$, $\phi\in[\tfrac15,\tfrac45]$, $T=T_{C,0}+T_{off}\pm\Delta T_s/20$ with $\Delta T_s=1$ K, and $\rho_v=\rho_{vs}(1\pm10^{-3})$ for $T_{C,0}$ across $[-80,0]$ K. None is active. The Min/Max in $S_m$ and in $\psi_b$ are branch selectors, not guards.

$$
\text{all guards inactive for }\psi_s\in[\tfrac35,\tfrac9{10}],\ \phi\in[\tfrac15,\tfrac45],\ |T-(T_{C,0}+T_{off})|\le\tfrac{\Delta T_s}{20},\ |\rho_v/\rho_{vs}-1|\le10^{-3}
$$

*Uses:* S3, S5, S6, S7. *Operation:* numerical evaluation on the corners and random interior points. *Checked by:* `check_s10` in `scratch/check.py`: S10: states tested 72000 ; guards active: none

### S11. Round trips and grain-edge finiteness

I run 20 random states in both directions, with pore_mask spread over 12 decades and including 0, $10^{-12}$, 0.5 and 1. The errors are at round-off, far below $10^{-10}$. For pore_mask $0,10^{-12},10^{-6},10^{-3}$ and shares $0,\tfrac12,1$, every map value is finite.

$$
\max|\mathrm{back}\circ\mathrm{fwd}-\mathrm{id}|=4.8\times10^{-15},\quad \max\frac{|\mathrm{fwd}\circ\mathrm{back}-\mathrm{id}|}{P_m}=6.3\times10^{-14}
$$

*Uses:* S3, S4, S6, S7, S8. *Operation:* numerical composition of the parsed result entries. *Checked by:* `check_s11` in `scratch/check.py`: S11: 20 states; max error fields->contract->fields = 4.77e-15 ; contract->fields->contract (relative to pore_mask) = 6.28e-14 ; grain edge ...: non-finite [] ; max abs fraction error 6.51e-19

### S12. Gap between contract mass and stored mass

The stored water is $m_t=w(\rho_i\phi+a_g\rho_v)$, and the contract total is $\rho_if_i+\rho_{v,c}f_g$. For $\phi\in[0,1]$ the difference is an identity in the two floors. With $\delta_w\le\delta_a$ it is bounded by $\delta_w\rho_i+\delta_a\rho_v$ per unit volume, about $10^{-6}$ of the ice mass.

$$
\Delta m_c=m_t-(\rho_if_i+\rho_{v,c}f_g)=\delta_w(1-S_m)(\rho_i\phi+a_g\rho_v)+S_m\delta_a\phi\rho_v\le\delta_w\rho_i+\delta_a\rho_v
$$

*Uses:* S3, S4, A2, A5. *Operation:* subtract; expand $w-S_m=\delta_w(1-S_m)$ and $a_g-(1-\phi)=\delta_a\phi$. *Checked by:* `check_s12` in `scratch/check.py`: S12: identity residual 0 ; max over 20000 states of gap - (delta_w rho_i + delta_a rho_v) = -5.092e-06 (<= 0 expected)

### S13. t = 0 mismatch of the back-mapped psi_s

For a 0/1 mask the back map gives $\psi_b=S_m^{-1}(P_m)\in\{0,1\}$. The solver's $\psi_s^*$ solves $\psi_s-\nabla\cdot(\ell_s^2\nabla\psi_s)=P_m$ and has no time derivative (S091 S1), so the first solve replaces $\psi_b$ by $\psi_s^*$. They differ by up to $\tfrac12$ at a wall, decaying as $\tfrac12e^{-d/\ell_s}$. In the pore fraction, $S_m(\psi_s^*)-P_m=\mp\tfrac12e^{-d/\xi_g}$, which integrates to zero across a flat wall. The net pore volume per wall area changes only by the curvature shift $\le\delta_g$ (S087 S12), and pore space moves locally within $\xi_g$.

$$
\int_{-\infty}^{\infty}\big(S_m(\psi_s^*)-P_m\big)\,dd=-\frac{\xi_g}{2}+\frac{\xi_g}{2}=0\ (\text{flat wall}),\qquad |\psi_b-\psi_s^*|_{d=0}=\tfrac12
$$

*Uses:* S6, given. *Operation:* evaluate $S_m$ on the flat-wall profile $\psi_s^*=1-\tfrac12e^{-d/\ell_s}$ (pore), $\tfrac12e^{-d/\ell_s}$ (grain); integrate over $d$. *Checked by:* `check_s13` in `scratch/check.py`: S13: S_m(psi_s*) on pore side = 1 - exp(-d/xi_g)/2 ; integral of S_m - P_m across a flat wall = 0 ; one side alone = +- xi_g/2 ; back-map psi_s - psi_s* at the wall = +-1/2

### S14. Units

I check every entry with pint. The fractions are dimensionless. $T_C$, $T_b$, $T_{off}$, $\Delta T_s$ and $T_{C,0}$ are all in K, and the densities and the mass gap are in kg m$^{-3}$.

$$
[T_C]=[T_{off}]=[\Delta T_s]=\mathrm K,\quad[f_i]=[f_g]=[\psi_b]=[\phi_b]=1,\quad[\Delta m_c]=[\rho_{v,c}]=\mathrm{kg\,m^{-3}}
$$

*Uses:* S1, S4, S8, S12. *Operation:* pint evaluation of each term. *Checked by:* `check_s14` in `scratch/check.py`: S14: all 8 relations OK (kelvin; kilogram / meter ** 3; dimensionless)

### S15. Collected result

Entries 1-7 are the offset and the forward maps. Entries 8-12 are the back maps, and 13-14 the grain values. Entries 15-18 define the mass gap, all $=0$. Entry 19 is the bound $\Delta m_c-(\delta_w\rho_i+\delta_a\rho_v)\le0$.

$$
(R_1,\dots,R_{18})=0,\qquad R_{19}\le0
$$

*Uses:* S1, S3, S4, S6, S7, S8, S9, S12. *Operation:* collect the relations. *Checked by:* `check_s15` in `scratch/check.py`: S15: entries 19 ; chars 1205 ; names outside the declared set: [] ; bare 'e' or E: False

## Result

$$
\begin{aligned}&\text{forward: } f_i=S_m(\psi_s)\,\phi_c,\ f_g=S_m(\psi_s)(1-\phi_c),\ \phi_c=\min(\max(\phi,0),1),\ T_C=T-T_{off},\ \rho_{v,c}=\rho_v,\ T_{off}=T_{hi}=273.15\,\mathrm K;\\&\text{back: } p_c=\min(\max(f_i+f_g,0),1),\ \psi_b=\tfrac12(2\min(p_c,\tfrac12))^{1/m}+\tfrac12-\tfrac12(2-2\max(p_c,\tfrac12))^{1/m},\ \phi_b=\min\!\Big(\max\!\Big(\frac{f_i}{\max(f_i+f_g,p_{fl})},0\Big),1\Big),\ T_b=T_C+T_{off},\ \rho_{vb}=\rho_{v,c};\\&\text{grain values } \psi_{gr}=\phi_{gr}=0;\quad \Delta m_c=m_t-(\rho_if_i+\rho_{v,c}f_g)\le\delta_w\rho_i+\delta_a\rho_v\ (\text{last entry}\le0)\end{aligned}
$$

Graded SymPy form:

```
(T_off - T_hi, S_sh(x, y, z, t) - (2*Min(Max(psi_s(x, y, z, t), 0), 1/2))**m_sh*(1 - (2 - 2*Max(Min(psi_s(x, y, z, t), 1), 1/2))**m_sh/2), phi_c(x, y, z, t) - Min(Max(phi(x, y, z, t), 0), 1), f_ice(x, y, z, t) - S_sh(x, y, z, t)*phi_c(x, y, z, t), f_gas(x, y, z, t) - S_sh(x, y, z, t)*(1 - phi_c(x, y, z, t)), temp_C(x, y, z, t) - (T(x, y, z, t) - T_off), rho_vc(x, y, z, t) - rho_v(x, y, z, t), p_c(x, y, z, t) - Min(Max(f_ice(x, y, z, t) + f_gas(x, y, z, t), 0), 1), psi_b(x, y, z, t) - ((2*Min(p_c(x, y, z, t), 1/2))**(1/m_sh)/2 + 1/2 - (2 - 2*Max(p_c(x, y, z, t), 1/2))**(1/m_sh)/2), phi_b(x, y, z, t) - Min(Max(f_ice(x, y, z, t)/Max(f_ice(x, y, z, t) + f_gas(x, y, z, t), p_fl), 0), 1), T_b(x, y, z, t) - (temp_C(x, y, z, t) + T_off), rho_vb(x, y, z, t) - rho_vc(x, y, z, t), psi_gr, phi_gr, w_wt(x, y, z, t) - (delta_w + (1 - delta_w)*S_sh(x, y, z, t)), a_g(x, y, z, t) - (delta_a + (1 - delta_a)*Min(Max(1 - phi(x, y, z, t), 0), 1)), m_t(x, y, z, t) - w_wt(x, y, z, t)*(rho_i*phi(x, y, z, t) + a_g(x, y, z, t)*rho_v(x, y, z, t)), dm_c(x, y, z, t) - (m_t(x, y, z, t) - (rho_i*f_ice(x, y, z, t) + rho_vc(x, y, z, t)*f_gas(x, y, z, t))), dm_c(x, y, z, t) - (delta_w*rho_i + delta_a*rho_v(x, y, z, t)))
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Gap between contract water and stored water | Kept as entries 18-19: $\Delta m_c\le\delta_w\rho_i+\delta_a\rho_v$, a relative size of about $10^{-6}$ of the ice mass. |
| t = 0 mismatch of the back-mapped $\psi_s$ | Not in the maps. The first solve replaces $S_m^{-1}(P_m)$ by the elliptic $\psi_s^*$. Locally $\psi_s$ changes by up to 1/2 within about $\ell_s=0.61\,\mu$m of a wall, and pore space moves within $\xi_g$. Net pore volume per wall area changes by $\le\delta_g=0.075\,\mu$m (curvature only), so the stored initial ice changes by about $\rho_i s_h\delta_g$ per unit wall area. |
| Round-off in the root and power of the $S_m$ inverse | Measured below $10^{-13}$ relative to pore_mask (S11); the limit is $10^{-10}$. |

## Questions

- {'to': 'foreman', 'text': "S102's answer and the *choice.json were not in inputs/ (only S078, S085, S087, S091, the brief and parameters.json). I rebuilt the contract from S078 S13 and S087 with S_m(psi_s) as the pore fraction (S102.Q1). Please confirm that this matches S102's intended layout and names (f_ice, f_gas, temp_C, rho_vc; back maps psi_b, phi_b, T_b, rho_vb)."}
- {'to': 'foreman', 'text': 'I did not clip rho_v at 0 in either map, so negative undershoots (S078 Q on the G_lim floor) stay visible to the tests. Should the contract instead clip rho_v with Max(rho_v, 0)? A clip is exactly invertible for rho_v >= 0 and inactive over the stated range.'}
- {'to': 'foreman', 'text': 't = 0 mismatch: the back map gives psi_s = S_m^{-1}(pore_mask), which is 0 or 1 for a binary mask. psi_s has no time derivative, so the first implicit solve snaps it to the elliptic solution. That shifts pore space within xi_g of walls, with zero net volume at flat walls and at most delta_g per wall area at curved ones. Should the harness instead initialize psi_s by solving its elliptic equation and set phi = Min(1, f_ice0/w) (S087 phi_0), so that t = 0 is consistent?'}

