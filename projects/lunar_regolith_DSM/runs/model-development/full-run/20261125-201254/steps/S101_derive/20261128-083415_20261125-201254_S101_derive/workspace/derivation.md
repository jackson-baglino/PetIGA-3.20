# 20261125-201254_S101_derive

Run `20261128-083415_20261125-201254_S101_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Small step: output contract only. Change no law, bound, mesh rule or resolution length. Fields: psi_s, phi, rho_v, T. (A) For each field, write the forward map (to ice fraction, gas fraction, contract temperature, vapor density) and the back map, in full under the field's own name, with no undeclared names. Contract temperature is in deg C (answer S098.Q2; the harness passed -20.0). The field T is in K. Declare T_off = 273.15 K, sourced to S087. temp0 is in deg C. S099 and S100 failed the round trip with error 1.0: a back map returned 0 or a constant. Suspects: psi_s cannot be recovered when a fraction uses pore_mask instead of psi_s; a guard active in range; temperature offset. Give psi_s and phi a grain_value. Maps must be finite at pore_mask 0, 1e-12, 1e-6, 1e-3, with ice shares 0, 0.5, 1. Guards stay inactive over: psi_s [3/5, 9/10], phi [1/5, 4/5], T = (temp0+T_off) +- dT_s/20, rho_v = rho_vs(temp0+T_off)(1 +- 1e-3). (B) Checks: 20 random states, both directions, worst relative error per field below 1e-10. Also check grain-edge finiteness. (C) Dimensional numbers get u_len (1 m) or are written as derived expressions. Drop unused params. Use only declared names plus exp, log, sqrt, tanh, sin, cos, Max, Min, Abs, pi. No bare 'e'. result_expr under 6000 characters. Checks fast and self-contained.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $f_i$ | function f_i(x,y,z,t): contract ice volume fraction | 1 | 0.4 | introduced |
| $f_g$ | function f_g(x,y,z,t): contract gas volume fraction (grain fraction is 1 - f_i - f_g) | 1 | 0.4 | introduced |
| $T_c$ | function T_c(x,y,z,t): contract temperature in degrees Celsius (a temperature difference from T_off, so its dimension is that of K) | $\mathrm{K}$ | -20 | introduced |
| $\rho_c$ | function rho_c(x,y,z,t): contract vapor density per unit gas volume | $\mathrm{kg\,m^{-3}}$ | 0.00088 | introduced |
| $T_{off}$ | Celsius-to-Kelvin offset, 273.15 K (S087: T_hi = 273.15 K, the 0 degC upper bound of the brief) | $\mathrm{K}$ | 273 | introduced |
| $\delta_w$ | storage-weight floor, 1e-6 (S087) | 1 | 1e-06 | introduced |
| $m$ | sharpening exponent ell_s/xi_g = 4.0825 (S087) | 1 | 4.08 | introduced |
| $\psi_{s,g}$ | grain_value of psi_s: 0 inside a grain (value returned by the back map at zero pore fraction) | 1 | 0 | introduced |
| $\phi_g$ | grain_value of phi: 0 inside a grain (S078 S13; value returned by the back map at zero pore fraction) | 1 | 0 | introduced |
| $S_m(\psi_s)$ | sharpened wall indicator of S087 (product form), written out inline in the result | 1 | 1 | introduced |
| $p_w$ | recovered sharpened indicator (f_i+f_g-delta_w)/(1-delta_w), written out inline in the result | 1 | 0.9 | introduced |
| $w$ | pore weight delta_w + (1-delta_w) S_m(psi_s) (S087), written out inline | 1 | 0.9 | introduced |
| $\mathrm{temp0}$ | run temperature in deg C passed by the harness (-20.0); used only for the check ranges | $\mathrm{K}$ | -20 | introduced |
| $\Delta T_s$ | temperature-difference scale of the guard-range test; taken as 1 K (order 1 K of the brief) in the checks | $\mathrm{K}$ | 1 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density m_w P_vs(T)/(k_B T), parameters.json law; used only for the check range of rho_v | $\mathrm{kg\,m^{-3}}$ | 0.00088 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; the temperature range and conditions of the brief (task.json).
- **A2.** A2: The S087 definitions are unchanged: $w=\delta_w+(1-\delta_w)S_m(\psi_s)$ with the product-form $S_m$, $\delta_w=10^{-6}$, $m=\ell_s/\xi_g$; $f_i=w\phi$, $f_g=w(1-\phi)$.
- **A3.** A3: The contract temperature is in deg C ($T_c=T-T_{off}$, $T_{off}=273.15$ K, S098.Q2); the field $T$ is in K.
- **A4.** A4: The 'pore_mask' values of the grain-edge test are read as the pore fraction $f_i+f_g$ given to the back map; the forward map was also tested with $\psi_s$ equal to these values.
- **A5.** A5: $\Delta T_s=1$ K in the round-trip check (the brief's temperature differences are of order 1 K).

## Derivation

### S1. Sharpened indicator and its inverse

The fractions depend on $\psi_s$ only through the S087 indicator $S_m$. On $[0,\tfrac12]$ it is $(2\psi_s)^m/2$, and on $[\tfrac12,1]$ it is $1-(2-2\psi_s)^m/2$. Each branch is strictly increasing and both meet at $\tfrac12$, so $S_m$ can be inverted branch by branch. The inner $\min/\max$ with $\tfrac12$ select the branch; they are part of the law, not guards.

$$
S_m^{-1}(p)=\tfrac12\big(2\min(p,\tfrac12)\big)^{1/m}+\tfrac12-\tfrac12\big(2-2\max(p,\tfrac12)\big)^{1/m},\quad p\in[0,1]
$$

*Uses:* given. *Operation:* split the product form into branches and invert each. *Checked by:* `check_s1` in `scratch/check.py`: S1: S(Sinv(p))-p lo/hi: 0 0 ; Sinv(S(p))-p lo/hi: 0 0 ; product form minus branch at p=0.1,0.3,0.6,0.9: [0.0, 0.0, 0.0, 0.0] ; S(1/2) both branches: 1/2 1/2

### S2. Forward fractions use psi_s, not pore_mask

I write the ice and gas fractions from the fields alone, with $w=\delta_w+(1-\delta_w)S_m(\psi_s)$. If $w$ were built from the fixed pore_mask, $\psi_s$ would not appear, and the back map would return a constant. That is one of the S099/S100 suspects. Here the sum $f_i+f_g=w$ carries $\psi_s$, and the ratio $f_i/(f_i+f_g)$ carries $\phi$.

$$
f_i=w\phi,\ f_g=w(1-\phi),\ f_i+f_g=w,\ p_w=\frac{f_i+f_g-\delta_w}{1-\delta_w}=S_m(\psi_s),\ \frac{f_i}{f_i+f_g}=\phi
$$

*Uses:* S1. *Operation:* evaluate the S087 fractions with $w$ written out. *Checked by:* `check_s2` in `scratch/check.py`: S2: f_i+f_g-w = 0 ; p_w - S = 0 ; f_i/(f_i+f_g) - phi = 0

### S3. Back maps for psi_s and phi with guards

Substituting $p_w$ into S1 gives $\psi_s$. There are two guards, $\max(p_w,0)$ and $\min(p_w,1)$. They keep the fractional powers real when the pore fraction drops below $\delta_w$ (for example 0). For $\phi$, the denominator gets the floor $\max(f_i+f_g,\delta_w)$. That floor never acts on a forward image, because $w\ge\delta_w$, but it keeps $0/0$ out at a zero pore fraction.

$$
\psi_s=\tfrac12\big(2\min(\max(p_w,0),\tfrac12)\big)^{1/m}+\tfrac12-\tfrac12\big(2-2\max(\min(p_w,1),\tfrac12)\big)^{1/m},\quad \phi=\frac{f_i}{\max(f_i+f_g,\delta_w)}
$$

*Uses:* S1, S2. *Operation:* substitute $p_w$ of S2 into S1; add range guards. *Checked by:* `check_s4` in `scratch/check.py`: S4: guards active in range: none (psi_s in [3/5,9/10], phi in [1/5,4/5])

### S4. Temperature offset and vapor density

The field $T$ is in K and the contract temperature is in deg C, so $T_c=T-T_{off}$ and $T=T_c+T_{off}$, with $T_{off}=273.15$ K. The run's center is $T=\mathrm{temp0}+T_{off}$, which gives $T_c=-20$ for $\mathrm{temp0}=-20$. The vapor density is per unit gas volume both in the field and in the contract, so its map is the identity.

$$
T_c=T-T_{off},\quad T=T_c+T_{off},\quad \rho_c=\rho_v,\quad \rho_v=\rho_c
$$

*Uses:* given. *Operation:* shift by the declared offset; identity. *Checked by:* `check_s3` in `scratch/check.py`: S3: back(forward(T)) - T = 0 ; T_c at T = temp0 + T_off (temp0=-20): -20.0

### S5. Units of each map

Every term of each entry must carry the same units. The fractions and $p_w$ are dimensionless, so the exponent $1/m$ is too. $T_c$, $T$ and $T_{off}$ are temperatures, and $\rho_c$ and $\rho_v$ are mass densities.

$$
[f_i]=[f_g]=[p_w]=1,\quad [T_c]=[T]=[T_{off}]=\mathrm{K},\quad [\rho_c]=[\rho_v]=\mathrm{kg\,m^{-3}}
$$

*Uses:* S2, S3, S4. *Operation:* dimensional check with pint. *Checked by:* `check_units` in `scratch/check.py`: UNITS: f_i dimensionless ; T_c [temperature] ; T back [temperature] ; rho_c [mass] / [length] ** 3 ; psi back exponent 1/m_sh dimensionless

### S6. Round trip on 20 random states each way

I evaluate the maps as parsed from the result. The states are drawn from $\psi_s\in[\tfrac35,\tfrac9{10}]$, $\phi\in[\tfrac15,\tfrac45]$, $T=\mathrm{temp0}+T_{off}\pm\Delta T_s/20$ and $\rho_v=\rho_{vs}(1\pm10^{-3})$, and from the matching contract states. The worst relative error is $4.4\times10^{-14}$, for $\psi_s$ near $9/10$, where $1-S_m\approx3.5\times10^{-4}$ costs a few digits. That is far below $10^{-10}$.

$$
\max_k\frac{|u_k^{back(fwd)}-u_k|}{|u_k|}\le4.4\times10^{-14},\quad \max_k\frac{|c_k^{fwd(back)}-c_k|}{|c_k|}\le3.0\times10^{-15}
$$

*Uses:* S3, S4. *Operation:* numerical composition back(forward(.)) and forward(back(.)). *Checked by:* `check_s4` in `scratch/check.py`: S4: field->contract->field worst rel err: psi_s 4.43e-14, phi 1.60e-16, T 0, rho_v 0 ; contract->field->contract: f_i 3.02e-15, f_g 2.80e-15, T_c 7.10e-16, rho_c 0 ; all < 1e-10: True ; guards active in range: none ; T0 = 253.15 rho_vs(T0) = 8.8436e-04 ; m_sh = 4.08248

### S7. Grain values and finiteness at the grain edge

I set the pore fraction $f_i+f_g$ to $0$, $10^{-12}$, $10^{-6}$ and $10^{-3}$ with ice shares $0$, $0.5$ and $1$. Both maps stay finite in every case. At a zero pore fraction, the back map returns $\psi_s=0$ and $\phi=0$, which are the declared grain values $\psi_{s,g}$ and $\phi_g$.

$$
\psi_s\big|_{f_i+f_g=0}=0=\psi_{s,g},\quad \phi\big|_{f_i+f_g=0}=0=\phi_g
$$

*Uses:* S3. *Operation:* evaluate the maps at the edge values. *Checked by:* `check_s5` in `scratch/check.py`: S5: all finite: True ; back map at zero pore fraction gives psi_s, phi = 0.0 0.0 (grain values 0, 0)

## Result

$$
\begin{aligned}&f_i=\big[\delta_w+(1-\delta_w)S_m(\psi_s)\big]\phi,\quad f_g=\big[\delta_w+(1-\delta_w)S_m(\psi_s)\big](1-\phi),\quad T_c=T-T_{off},\quad \rho_c=\rho_v,\\&S_m(\psi_s)=\big(2\min(\max(\psi_s,0),\tfrac12)\big)^{m}\Big(1-\tfrac12\big(2-2\max(\min(\psi_s,1),\tfrac12)\big)^{m}\Big),\\&\psi_s=\tfrac12\big(2\min(\max(p_w,0),\tfrac12)\big)^{1/m}+\tfrac12-\tfrac12\big(2-2\max(\min(p_w,1),\tfrac12)\big)^{1/m},\ p_w=\frac{f_i+f_g-\delta_w}{1-\delta_w},\\&\phi=\frac{f_i}{\max(f_i+f_g,\delta_w)},\quad T=T_c+T_{off},\quad \rho_v=\rho_c,\quad \psi_{s,g}=0,\ \phi_g=0\end{aligned}
$$

Graded SymPy form:

```
(f_i(x, y, z, t) - (delta_w + (1 - delta_w)*(2*Min(Max(psi_s(x, y, z, t), 0), 1/2))**m_sh*(1 - (2 - 2*Max(Min(psi_s(x, y, z, t), 1), 1/2))**m_sh/2))*phi(x, y, z, t), f_g(x, y, z, t) - (delta_w + (1 - delta_w)*(2*Min(Max(psi_s(x, y, z, t), 0), 1/2))**m_sh*(1 - (2 - 2*Max(Min(psi_s(x, y, z, t), 1), 1/2))**m_sh/2))*(1 - phi(x, y, z, t)), T_c(x, y, z, t) - (T(x, y, z, t) - T_off), rho_c(x, y, z, t) - rho_v(x, y, z, t), psi_s(x, y, z, t) - ((2*Min(Max((f_i(x, y, z, t) + f_g(x, y, z, t) - delta_w)/(1 - delta_w), 0), 1/2))**(1/m_sh)/2 + 1/2 - (2 - 2*Max(Min((f_i(x, y, z, t) + f_g(x, y, z, t) - delta_w)/(1 - delta_w), 1), 1/2))**(1/m_sh)/2), phi(x, y, z, t) - f_i(x, y, z, t)/Max(f_i(x, y, z, t) + f_g(x, y, z, t), delta_w), T(x, y, z, t) - (T_c(x, y, z, t) + T_off), rho_v(x, y, z, t) - rho_c(x, y, z, t), psi_sg, phi_g)
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Round-off in recovering $\psi_s$ near $\psi_s=9/10$ through $1-S_m$ | The measured relative error is $4.4\times10^{-14}$, below the $10^{-10}$ target. The term is kept, since the maps are exact. |
| Floor $\max(f_i+f_g,\delta_w)$ in the $\phi$ back map | It never acts on a forward image, because $w\ge\delta_w$. It acts only on out-of-image inputs with pore fraction below $10^{-6}$. Relative change in range: 0. |

## Questions

- {'text': "I read the grain-edge test's 'pore_mask' values (0, 1e-12, 1e-6, 1e-3) as the pore fraction $f_i+f_g$ given to the back map, because the maps here do not use pore_mask at all. If the harness feeds pore_mask into the maps in some other way, please say how.", 'to': 'foreman'}
- {'text': 'The value of $\\Delta T_s$ was not given; the round-trip check uses 1 K. The maps do not depend on it.', 'to': 'foreman'}

