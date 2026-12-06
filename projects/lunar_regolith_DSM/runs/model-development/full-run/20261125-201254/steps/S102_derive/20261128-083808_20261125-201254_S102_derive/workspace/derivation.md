# 20261125-201254_S102_derive

Run `20261128-083808_20261125-201254_S102_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Retry of S101 with one change: declare the fields psi_s, phi, rho_v and T in symbols, with units (T in K, rho_v a vapor density, psi_s and phi dimensionless). Also declare pore_mask and every name you use. S101 failed only at parsing because these names were undeclared. The scope is unchanged: output contract only. Change no law, bound, mesh rule or resolution length. (A) For each field, write the forward map (to ice fraction, gas fraction, contract temperature in deg C, vapor density) and the back map, in full under the field's own name. The field T is in K. Declare T_off = 273.15 K, sourced to S087. temp0 is in deg C. Give psi_s and phi a grain_value. How the harness works: it sets pore_mask, then ice fraction = share*pore_mask and gas fraction = (1-share)*pore_mask. Each back map must be the true inverse of its forward map for the given pore_mask. The maps must be finite at pore_mask 0, 1e-12, 1e-6 and 1e-3, with shares 0, 0.5 and 1. Guards must stay inactive over: psi_s [3/5, 9/10]; phi [1/5, 4/5]; T = (temp0+T_off) +- dT_s/20, with dT_s = 1 K; rho_v = rho_vs(temp0+T_off)(1 +- 1e-3). (B) Checks: 20 random states, both directions, with pore_mask varied. The worst relative error per field must be below 1e-10. Also check grain-edge finiteness. (C) Use u_len (1 m) for dimensional numbers. Use only declared names plus exp, log, sqrt, tanh, sin, cos, Max, Min, Abs and pi. No bare 'e'. Keep result_expr under 6000 characters. Keep checks fast.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\psi_s$ | field psi_s(x,y,z,t): smoothed pore indicator (S049/S078/S087); its value inside grains is psi_s_grain = 0 | 1 | 0.8 | introduced |
| $\phi$ | field phi(x,y,z,t): ice phase field, 1 in ice, 0 in gas (S078/S087); its value inside grains is phi_grain = 0 | 1 | 0.5 | introduced |
| $\rho_v$ | field rho_v(x,y,z,t): water vapor density per unit gas volume (S078); frozen at its initial value inside grains, where it has no meaning | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $T$ | field T(x,y,z,t): absolute temperature, physical in ice, gas and grain (S078) | $\mathrm{K}$ | 200 | introduced |
| $P_m$ | geometry input pore_mask(x,y,z): 1 in pore, 0 in grain. The test harness sets f_ice = share*pore_mask and f_gas = (1-share)*pore_mask | 1 | 1 | introduced |
| $f_i$ | contract output f_ice(x,y,z,t): local ice volume fraction | 1 | 0.4 | introduced |
| $f_g$ | contract output f_gas(x,y,z,t): local gas volume fraction (the rest, 1 - f_ice - f_gas, is grain) | 1 | 0.4 | introduced |
| $T_C$ | contract output T_C(x,y,z,t): the temperature in deg C. In equations it is the K-sized difference T - T_off, so its units are written delta_degC (1 delta_degC = 1 K) | $\mathrm{delta_degC}$ | -73.2 | introduced |
| $\rho_{out}$ | contract output rho_out(x,y,z,t): vapor density per unit gas volume | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $T_{off}$ | offset between kelvin and deg C, 273.15 K; set equal to S087's T_hi = 273.15 K (S087 symbol T_hi, the 0 deg C upper bound of the brief) | $\mathrm{K}$ | 273 | introduced |
| $T_{hi}$ | highest temperature of the brief, 273.15 K (S087) | $\mathrm{K}$ | 273 | introduced |
| $\epsilon_f$ | floor on f_ice + f_gas in the phi back map, 1e-30. It keeps the map finite at pore_mask = 0 and is inactive whenever f_ice + f_gas >= 1e-30 | 1 | 1e-30 | introduced |
| $m$ | sharpening exponent of S_m, ell_s/xi_g = 4.0825 (S087) | 1 | 4.08 | introduced |
| $\psi_{s,grain}$ | grain_value of psi_s: 0, equal to the back map at pore_mask = 0 | 1 | 0 | introduced |
| $\phi_{grain}$ | grain_value of phi: 0, equal to the back map at pore_mask = 0 | 1 | 0 | introduced |
| $S_m(\psi_s)$ | sharpened pore indicator of S087 (S_sh), written out in full in the result; equal to the pore volume fraction f_ice + f_gas in this contract | 1 | 0.9 | introduced |
| $p_c$ | clamped pore fraction Min(Max(f_ice+f_gas,0),1), the argument of the psi_s back map (written out in full in the result) | 1 | 0.9 | introduced |
| $s_h$ | ice share of the pore space that the test harness sets: f_ice = s_h P_m | 1 | 0.5 | introduced |
| $T_{0,C}$ | run temperature in deg C (solver run condition). It sets only the guard test range T = temp0 + T_off +- dT_s/20 | $\mathrm{delta_degC}$ | -73.2 | introduced |
| $\Delta T_s$ | temperature spread of a sample, 1 K (work order); guard test range +- dT_s/20 | $\mathrm{K}$ | 1 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density m_w P_vs(T)/(k_B T), with P_vs from parameters.json user_selected_laws. Used only for the guard test range of rho_v | $\mathrm{kg\,m^{-3}}$ | 1e-06 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from 193.15 to 273.15 K (from $-80$ to $0$ deg C), with differences of order 1 K (task.json, parameters.json).
- **A2.** A2: The model is the S078/S087 four-field model ($\psi_s,\phi,\rho_v,T$), with $S_m$ in S087's product form and $m=\ell_s/\xi_g=4.0825$. No law, bound, mesh rule or resolution length is changed.
- **A3.** A3: In the contract, the pore volume fraction is $S_m(\psi_s)$, not the storage weight $w=\delta_w+(1-\delta_w)S_m$. This is so that $f_i+f_g$ can equal any pore_mask in $[0,1]$, as the work order's exact inverse requires (a contract choice made in this step; see questions).
- **A4.** A4: The harness supplies $f_i=s_hP_m$ and $f_g=(1-s_h)P_m$ with $P_m\in[0,1]$ and $s_h\in[0,1]$ (task.json).

## Derivation

### S1. Pore fraction from the model's indicator

The model represents the pore space by the sharpened indicator $S_m(\psi_s)$ of S087. I take it as the contract's pore fraction $f_i+f_g$. Unlike the storage weight $w=\delta_w+(1-\delta_w)S_m$, $S_m$ covers all of $[0,1]$, so it can match any pore_mask from 0 to 1. $S_m$ is continuous and strictly increasing, with $S_m(0)=0$, $S_m(\tfrac12)=\tfrac12$ and $S_m(1)=1$.

$$
S_m(\psi_s)=\begin{cases}\tfrac12(2\psi_s)^{m},&0\le\psi_s\le\tfrac12\\1-\tfrac12(2-2\psi_s)^{m},&\tfrac12\le\psi_s\le1\end{cases}
$$

*Uses:* given. *Operation:* evaluate the S087 product form of $S_m$ on its two branches. *Checked by:* `check_s1` in `scratch/check.py`: S1: low branch (2psi)^m/2 True; high branch 1-(2-2psi)^m/2 True; S(0)=0.0, S(1/2)=0.5, S(1)=1.0; strictly increasing on [0,1]: True

### S2. Forward maps of the four fields

The ice fraction is the pore fraction times the ice phase field, and the gas fraction is the pore fraction times $(1-\phi)$. The contract temperature is $T$ shifted by $T_{off}$ to deg C, and the vapor density is passed through unchanged. Every term carries its units: fractions are 1, temperatures are K-sized, and densities are kg m$^{-3}$.

$$
f_i=S_m(\psi_s)\,\phi,\quad f_g=S_m(\psi_s)(1-\phi),\quad T_C=T-T_{off},\quad \rho_{out}=\rho_v
$$

*Uses:* S1, A1. *Operation:* definition of the contract outputs in terms of the fields. *Checked by:* `check_units` in `scratch/check.py`: UNITS: R_fi:ok R_fg:ok R_TC:ok R_rho:ok R_psi:ok R_phi:ok R_T:ok R_rhob:ok R_Toff:ok

### S3. Sum of the fractions

Adding the two fraction maps removes $\phi$. This leaves an equation for $\psi_s$ alone, which is the first back map to solve.

$$
f_i+f_g=S_m(\psi_s)
$$

*Uses:* S2. *Operation:* add the $f_i$ and $f_g$ maps. *Checked by:* `check_s3` in `scratch/check.py`: S3: f_i + f_g - S = 0 ; f_i/(f_i+f_g) - phi = 0

### S4. Back map of psi_s

I invert each branch of S1 for $\psi_s$ and join the branches with min and max at $p=\tfrac12$. Rounding can push $f_i+f_g$ just above 1, where $(2-2p)^{1/m}$ would be complex, so the argument is clamped to $[0,1]$. The clamp only acts outside $[0,1]$, and $S_m^{-1}(S_m(\psi_s))=\psi_s$ holds exactly on both branches.

$$
\psi_s=\tfrac12(2\min(p_c,\tfrac12))^{1/m}+\tfrac12-\tfrac12(2-2\max(p_c,\tfrac12))^{1/m},\quad p_c=\min(\max(f_i+f_g,0),1)
$$

*Uses:* S1, S3. *Operation:* invert $S_m$ branch by branch; clamp the argument to $[0,1]$. *Checked by:* `check_s2` in `scratch/check.py`: S2: Sinv(S(psi)) - psi, low branch: 0; high branch: 0

### S5. Back map of phi

Dividing $f_i$ by the sum of S3 gives $\phi$. The denominator is floored at $\epsilon_f=10^{-30}$, so the map gives $0$ and not $0/0$ at pore_mask $0$. The floor is inactive, and the map exact, whenever $f_i+f_g\ge10^{-30}$; that includes pore_mask $10^{-12}$.

$$
\phi=\frac{f_i}{\max(f_i+f_g,\epsilon_f)}
$$

*Uses:* S2, S3. *Operation:* divide the $f_i$ map by S3; floor the denominator. *Checked by:* `check_s3` in `scratch/check.py`: S3: f_i + f_g - S = 0 ; f_i/(f_i+f_g) - phi = 0

### S6. Back maps of T and rho_v

The temperature and vapor maps are affine and the identity, so solving them for the fields is one rearrangement each. $T_{off}$ is set equal to S087's $T_{hi}=273.15$ K, which keeps the equation dimensionally consistent without a bare number.

$$
T=T_C+T_{off},\quad \rho_v=\rho_{out},\quad T_{off}=T_{hi}=273.15\ \mathrm K
$$

*Uses:* S2. *Operation:* solve the $T_C$ and $\rho_{out}$ maps for $T$ and $\rho_v$. *Checked by:* `check_s4` in `scratch/check.py`: S4: back(fwd(T)) - T = 0 ; fwd(back(T_C)) - T_C = 0 ; rho: identity

### S7. Exact inverse for the harness's pore_mask

The harness sets $f_i=s_hP_m$ and $f_g=(1-s_h)P_m$. Then S4 gives $S_m(\psi_s)=P_m$ and S5 gives $\phi=s_h$, so the forward maps return $f_i=s_hP_m$ and $f_g=(1-s_h)P_m$. This holds for every $P_m\in[\epsilon_f,1]$. Twenty random states were run in both directions, with $P_m$ drawn log-uniformly from $[10^{-12},1]$ and the field ranges of the work order.

$$
S_m\big(\psi_s(s_hP_m,(1-s_h)P_m)\big)\,\phi=s_hP_m,\quad S_m(\psi_s)(1-\phi)=(1-s_h)P_m
$$

*Uses:* S2, S4, S5, S6. *Operation:* substitute the harness fractions into the back maps, then into the forward maps; numerical round trip of the result expression. *Checked by:* `check_roundtrip` in `scratch/check.py`: fields->outputs->fields worst rel err: psi_s 6.21e-14, phi 2.08e-16, T 0, rho_v 0; outputs->fields->outputs: f_ice 1.21e-13, f_gas 1.21e-13, T_C 4.63e-15, rho_out 0, pore_mask range [5.3e-12, 3.3e-01]; all below 1e-10: True (max 1.21e-13)

### S8. Grain values and grain-edge finiteness

At $P_m=0$ the back maps give $\psi_s=S_m^{-1}(0)=0$ and $\phi=0/\epsilon_f=0$; these are the grain values, consistent with S087's statement that $\phi=0$ in grains. At $P_m\in\{0,10^{-12},10^{-6},10^{-3},1\}$ with $s_h\in\{0,\tfrac12,1\}$, every back map and forward map is finite. The fractions return with absolute errors no larger than $2.4\times10^{-15}$.

$$
\psi_{s,grain}=0,\quad \phi_{grain}=0
$$

*Uses:* S4, S5, S6. *Operation:* evaluate the maps at the grain-edge states. *Checked by:* `check_edges` in `scratch/check.py`: EDGES non-finite cases: []; e.g. pm=1e-12, sh=0.5: psi=0.0006813, phi=0.5, abs frac err=4.3e-26; pm=1, sh=1.0: psi=1, phi=1, abs frac err=2.4e-15; GRAIN VALUES at pore_mask 0: psi_s = 0.0, phi = 0.0

### S9. Guards inactive over the stated ranges

For $\psi_s\in[\tfrac35,\tfrac9{10}]$, the pore fraction lies in $[0.79894,0.99930]$, strictly inside $(0,1)$ and far above $\epsilon_f$. So the clamp of S4 and the floor of S5 are inactive there. For $\phi\in[\tfrac15,\tfrac45]$, $T=(T_{0,C}+T_{off})\pm\Delta T_s/20$ and $\rho_v=\rho_{vs}(1\pm10^{-3})$, the maps contain no guard at all. The min and max at $\tfrac12$ only select a branch; they do not change values.

$$
S_m([\tfrac35,\tfrac9{10}])=[0.79894,\,0.99930]\subset(\epsilon_f,1)
$$

*Uses:* S1, S4, S5. *Operation:* evaluate $S_m$ at the ends of the $\psi_s$ range; compare with the guard thresholds. *Checked by:* `check_guards` in `scratch/check.py`: GUARDS: psi_s in [0.6,0.9] -> f_i+f_g in [0.798936, 0.999299]: clamp [0,1] inactive True; eps_f floor inactive True; T and rho_v maps have no guard

### S10. Collected contract

The result collects the four forward maps, the four back maps written out under each field's own name, and the values of $T_{off}$, $\epsilon_f$ and the two grain values. Each entry is written as $R=0$. The expression has 802 characters and uses only declared names, Min and Max.

$$
(f_i-S_m\phi,\ f_g-S_m(1-\phi),\ T_C-(T-T_{off}),\ \rho_{out}-\rho_v,\ \psi_s-S_m^{-1}(p_c),\ \phi-\tfrac{f_i}{\max(f_i+f_g,\epsilon_f)},\ T-(T_C+T_{off}),\ \rho_v-\rho_{out},\ T_{off}-T_{hi},\ \epsilon_f-10^{-30},\ \psi_{s,grain},\ \phi_{grain})
$$

*Uses:* S2, S4, S5, S6, S8. *Operation:* collect S2, S4, S5, S6, S8 as a tuple of residuals. *Checked by:* `check_length` in `scratch/check.py`: LENGTH of result_expr: 802 chars; entries: 12; NAMES: T, T_C, T_hi, T_off, eps_f, f_gas, f_ice, m_sh, phi, phi_grain, psi_s, psi_s_grain, rho_out, rho_v, t, x, y, z

## Result

$$
\begin{aligned}&\text{forward: } f_i=S_m(\psi_s)\,\phi,\ f_g=S_m(\psi_s)(1-\phi),\ T_C=T-T_{off},\ \rho_{out}=\rho_v,\quad S_m(\psi)=(2\min(\max(\psi,0),\tfrac12))^{m}\big(1-\tfrac12(2-2\max(\min(\psi,1),\tfrac12))^{m}\big);\\&\text{back: } \psi_s=\tfrac12(2\min(p_c,\tfrac12))^{1/m}+\tfrac12-\tfrac12(2-2\max(p_c,\tfrac12))^{1/m},\ p_c=\min(\max(f_i+f_g,0),1),\ \phi=\frac{f_i}{\max(f_i+f_g,\epsilon_f)},\ T=T_C+T_{off},\ \rho_v=\rho_{out};\\&T_{off}=T_{hi}=273.15\,\mathrm K,\ \epsilon_f=10^{-30},\ \psi_{s,grain}=0,\ \phi_{grain}=0\end{aligned}
$$

Graded SymPy form:

```
(f_ice(x, y, z, t) - (2*Min(Max(psi_s(x, y, z, t), 0), 1/2))**m_sh*(1 - (2 - 2*Max(Min(psi_s(x, y, z, t), 1), 1/2))**m_sh/2)*phi(x, y, z, t), f_gas(x, y, z, t) - (2*Min(Max(psi_s(x, y, z, t), 0), 1/2))**m_sh*(1 - (2 - 2*Max(Min(psi_s(x, y, z, t), 1), 1/2))**m_sh/2)*(1 - phi(x, y, z, t)), T_C(x, y, z, t) - (T(x, y, z, t) - T_off), rho_out(x, y, z, t) - rho_v(x, y, z, t), psi_s(x, y, z, t) - ((2*Min(Min(Max(f_ice(x, y, z, t) + f_gas(x, y, z, t), 0), 1), 1/2))**(1/m_sh)/2 + 1/2 - (2 - 2*Max(Min(Max(f_ice(x, y, z, t) + f_gas(x, y, z, t), 0), 1), 1/2))**(1/m_sh)/2), phi(x, y, z, t) - f_ice(x, y, z, t)/Max(f_ice(x, y, z, t) + f_gas(x, y, z, t), eps_f), T(x, y, z, t) - (T_C(x, y, z, t) + T_off), rho_v(x, y, z, t) - rho_out(x, y, z, t), T_off - T_hi, eps_f - 1/10**30, psi_s_grain - 0, phi_grain - 0)
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Difference between the contract fractions ($S_m\phi$, $S_m(1-\phi)$) and the model's stored-mass weights ($w\phi$, $wa_g$) | $w-S_m=\delta_w(1-S_m)\le\delta_w=10^{-6}$, and $a_g-(1-\phi)\le\delta_a=10^{-5}$. A water or energy total computed from the contract therefore differs from the model's $m_t$ and $e_t$ by at most about $10^{-6}$ relative in ice mass and $10^{-5}$ relative in vapor mass. Nothing is dropped from the maps themselves; this note is for test tolerances. |
| Floor $\epsilon_f$ in the $\phi$ back map | Active only when $f_i+f_g<10^{-30}$, that is $\psi_s<2.7\times10^{-8}$, deep inside grains. There the inverse is not exact, but the absolute error in the fractions is below $10^{-30}$. |
| Clamp of $f_i+f_g$ to $[0,1]$ in the $\psi_s$ back map | It acts only on rounding excursions of about $2\times10^{-16}$ beyond $[0,1]$, so the change in $\psi_s$ is at most of order $(10^{-16})^{1/m}\approx10^{-4}$, and only at $P_m=1$ exactly. The forward fraction returns to 1 within $2.4\times10^{-15}$ (S8). |

## Questions

- {'to': 'foreman', 'text': "Contract choice (A3): S078 S13 had f_i = w phi and f_g = w(1 - phi), with w = delta_w + (1 - delta_w) S_m >= 1e-6. That form cannot invert exactly for pore_mask below 1e-6 (pore_mask 0 and 1e-12 are required). So this contract uses S_m(psi_s) as the pore fraction. Contract totals then differ from the model's stored mass by at most delta_w = 1e-6 (ice) and delta_a = 1e-5 (vapor) relative. Please confirm, and tell the test builders about this tolerance."}
- {'to': 'foreman', 'text': "T_off is 'sourced to S087', but S087 has no T_off. It has T_hi = 273.15 K (the 0 deg C upper bound of the brief), so I wrote T_off - T_hi = 0. Please confirm this is the intended source, or name the claim or standard (the SI definition of deg C) to cite instead."}
- {'to': 'foreman', 'text': "The psi_s back map sets psi_s so that S_m(psi_s) equals the given pore fraction. In the model, psi_s also obeys its own smoothing equation driven by pore_mask, so an initial state built from the back map may not be a solution of that equation. Please confirm the back map is meant only for the contract (outputs and test inputs), and that psi_s's initial condition comes from its own equation."}
- The work order mentions a *choice.json in inputs/, but none was passed; it was not needed for this step. u_len was not needed either: the only dimensional constant, T_off, is tied to the declared T_hi.

