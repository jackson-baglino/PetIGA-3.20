# 20261125-201254_S104_model

Run `20261128-085325_20261125-201254_S104_model` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Rewrite model.json as S100 did, with one change. S100 passed every check except the contract round trip (worst error 1.0). Keep everything from S100 unchanged: the fields psi_s, phi, rho_v and T; the laws, resolution lengths, bounds and mesh (h = 0.15 um, 600 x 320); h_m as a param sourced to its derive step; u_len = 1 m; the named param for the 30 in g_tl with its source; no qm_x, qm_y or qm_z; P_vs with its 1 Pa and 1 K params; rho_vs defined once; and the field bounds, S091 storage derivatives and notes. THE CHANGE: replace the whole output contract with the one from S103. Copy its forward maps (f_ice, f_gas, temp_C, rho_vc) and back maps (psi_b, phi_b, T_b, rho_vb) exactly, including the grain_values for psi_s and phi. The contract temperature is in deg C, T_off = 273.15 K is sourced to S087 through T_hi, and the field T is in K. Use S_m(psi_s) as the pore fraction. Do not clip rho_v. Add these notes, as in the S102.Q1, S102.Q3 and S103.Q3 answers: (1) the contract totals can differ from the stored mass by at most delta_w (ice) and delta_a (vapor), relative; (2) psi_s snaps to its elliptic solution at the first solve, so t = 0 can mismatch. The net volume change is zero at flat walls and at most delta_g per wall area at curved ones, within xi_g of the walls. Before returning, check yourself: a 20-state round trip per field with error below 1e-10; finite maps at pore_mask 0, 1e-12, 1e-6 and 1e-3; and units. Use no reserved names and no bare 'e'.  Your inputs are in inputs/: goal.md (the goal brief; section 7 defines the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads), model_example.json (a small valid example of the format only: heat conduction in one uniform material, with made-up properties), the chosen approach (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the grain geometry as the aux field pore_mask, the parameters, helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field.  Parameters: a number from parameters.json is a param whose value equals it; a number fixed by a derivation step is a param with its value and "source": "<derive step id>" (that step must be given as input and contain the number); a number from the literature is a param with its value and "source": "<read step id>:<claim id>" of a quote-checked claim whose quote contains that number (a power-of-ten unit conversion is allowed); the run temperature is read with "from": "temp0" (in degrees C); alpha_c and the contact angle theta (in radians) are params with "condition"; a numerical length is a param with "resolution": its derived bounds and its value rule as expressions in the params, its mesh rule (elements across one such length) and the derivation steps they come from. Only integers and simple fractions may appear bare; pi is available by name. Conditions and resolution lengths have no value in the file: the solver sets them for each simulation.  pore_mask is the gridded grain geometry (1 in the pore space, 0 in a grain), sampled at the mesh nodes; how the model uses it is yours. ice_fraction and gas_fraction are the local volume fractions of ice and gas, each between 0 and 1 with ice_fraction + gas_fraction <= 1 (the rest is grain); for a model with sharp interfaces they are 0 or 1. Inside a grain a field may have no meaning and a map may be 0/0 there: give such a field a 'grain_value' (its value where pore_mask = 0), which from_contract uses there and nowhere else; every contract map must give finite values where pore_mask = 0. Temperatures in the solver are in degrees C. Write each conserved quantity's equation per unit volume so that its F1 is the physical flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $\psi_s$ | field psi_s(x,y,z,t): smoothed pore indicator (S078, S091 S1) | 1 | 1 | introduced |
| $\phi$ | field phi(x,y,z,t): ice phase field, 1 in ice, 0 in gas and in grains | 1 | 0.5 | introduced |
| $\rho_v$ | field rho_v(x,y,z,t): vapor density per unit gas volume | $\mathrm{kg\,m^{-3}}$ | 1e-06 | introduced |
| $T$ | field T(x,y,z,t): temperature in kelvin | $\mathrm{K}$ | 200 | introduced |
| $P_m$ | aux field: 1 in the pore space, 0 in a grain | 1 | 1 | introduced |
| $S_m$ | function S_m(psi_s): sharpened wall indicator, product form; also the contract pore fraction | 1 | 1 | introduced |
| $m$ | sharpening exponent ell_s/xi_g | 1 | 4.08 | introduced |
| $w$ | storage weight delta_w + (1-delta_w) S_m | 1 | 1 | introduced |
| $a_g$ | floored, clamped gas factor delta_a + (1-delta_a) clamp(1-phi) | 1 | 0.5 | introduced |
| $\mathbf J$ | water flux per gas-weighted area (S078 S2); S_m J is the physical flux | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $k$ | mixture conductivity | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.2 | introduced |
| $\tau_\phi$ | phase-field relaxation time tau_S041/Q(s_bar) | $\mathrm{s}$ | 2.4e+05 | introduced |
| $\lambda_c$ | coupling constant sqrt2 W/(6 d_0) | 1 | 26 | introduced |
| $U$ | supersaturation rho_v/rho_vs - 1 | 1 | 0.005 | introduced |
| $G_{lim}$ | growth limiter with floored denominator (S078 S10) | $\mathrm{s^{-1}}$ | 0 | introduced |
| $g'$ | tilt function c_g phi^2 (1-phi)^2, c_g = 30 | 1 | 1.88 | introduced |
| $f'$ | double-well derivative 2 phi(1-phi)(1-2phi) | 1 | 0 | introduced |
| $F_{wet}$ | wetting term sqrt2 W cos(theta) phi(1-phi)\|grad psi\|_n | 1 | 0.01 | introduced |
| $H_g$ | derivative of the a_g clamp; 1 on 0<phi<1 | 1 | 1 | introduced |
| $m_t$ | stored water per unit volume w(rho_i phi + a_g rho_v) | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $e_t$ | stored energy per unit volume C(T-T_0) + L_sub w a_g rho_v | $\mathrm{J\,m^{-3}}$ | 1e+03 | introduced |
| $C$ | volumetric heat capacity | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1e+06 | introduced |
| $T_0$ | run temperature in K, temp0 + T_off | $\mathrm{K}$ | 233 | introduced |
| $T_{off}$ | Celsius offset 273.15 K (= T_hi of S087) | $\mathrm{K}$ | 273 | introduced |
| $T_{C,0}$ | run temperature in degrees C supplied by the solver | $\mathrm{K}$ | -40 | introduced |
| $h$ | mesh spacing 0.15 um (S087) | $\mathrm{m}$ | 1.5e-07 | introduced |
| $W$ | ice-gas interface width (resolution length) | $\mathrm{m}$ | 1.5e-07 | introduced |
| $\xi_g$ | wall-indicator width (resolution length) | $\mathrm{m}$ | 1.5e-07 | introduced |
| $\ell_s$ | smoothing length of psi_s (resolution length) | $\mathrm{m}$ | 6.12e-07 | introduced |
| $\kappa_{g,max}$ | largest grain curvature 1/(2.5 um) | $\mathrm{m^{-1}}$ | 4e+05 | introduced |
| $\delta_w$ | storage-weight floor 1e-6 | 1 | 1e-06 | introduced |
| $\delta_a$ | gas-factor floor 1e-5 | 1 | 1e-05 | introduced |
| $\delta_g$ | allowed wall shift h/2 | $\mathrm{m}$ | 7.5e-08 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density m_w P_vs(T)/(k_B T) | $\mathrm{kg\,m^{-3}}$ | 1e-06 | introduced |
| $P_{vs}(T)$ | saturation vapor pressure, parameters.json law with P_u = 1 Pa, T_u = 1 K | $\mathrm{Pa}$ | 0.04 | introduced |
| $D_v(T)$ | vapor diffusivity D_wa0 (T/T_wa0)^n_wa | $\mathrm{m^{2}\,s^{-1}}$ | 1.16e-05 | introduced |
| $f_i$ | contract ice fraction | 1 | 0.4 | introduced |
| $f_g$ | contract gas fraction | 1 | 0.3 | introduced |
| $\phi_c$ | phi clamped to [0,1] | 1 | 0.5 | introduced |
| $T_C$ | contract temperature T - T_off (degrees C) | $\mathrm{K}$ | -40 | introduced |
| $\rho_{v,c}$ | contract vapor density | $\mathrm{kg\,m^{-3}}$ | 1e-06 | introduced |
| $p_c$ | pore fraction from the contract, clamp(f_i + f_g) | 1 | 1 | introduced |
| $p_{fl}$ | denominator floor 1e-30 of the phi back map (S103) | 1 | 1e-30 | introduced |
| $\psi_b$ | back map of psi_s | 1 | 0.8 | introduced |
| $\phi_b$ | back map of phi | 1 | 0.5 | introduced |
| $T_b$ | back map of T | $\mathrm{K}$ | 233 | introduced |
| $\rho_{vb}$ | back map of rho_v | $\mathrm{kg\,m^{-3}}$ | 1e-06 | introduced |
| $\Delta m_c$ | stored water minus contract water per unit volume | $\mathrm{kg\,m^{-3}}$ | 0.0005 | introduced |
| $u_{len}$ | unit length 1 m (kept from S100) | $\mathrm{m}$ | 1 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from 193.15 to 273.15 K with differences of order 1 K (given).
- **A2.** A2: S100's model.json was not in my inputs. I rebuilt it from S078 (equations), S087 (values, functions, resolution lengths), S091 (storage derivatives, $C_g$) and S103 (contract), and followed the features the work order lists for S100.
- **A3.** A3: The bounds $0\le\phi\le1$ and $0\le\psi_s\le1$ are the physical ranges. On them $H_g=1$ is exact (S091 S3, option 1 of S091.Q2).
- **A4.** A4: The two $\xi_g$ bounds that fail at $\xi_g=h$ (S087 S14) are test-geometry minimums (grain radius $\ge3\,\mu$m, contact length $\ge7.35\,\mu$m), as in option 1 of S087.Q1, and are not in the declared bounds.

## Derivation

### S1. Fields and the psi_s equation

The fields are $\psi_s,\phi,\rho_v,T$ (S078 S12), with $T$ in K. $P_m$ enters only through the screened Poisson equation for $\psi_s$. Its $F_1=\ell_s^2\nabla\psi_s$ follows from S078 directly.

$$
F_0=\psi_s-P_m,\qquad F_1=\ell_s^2\nabla\psi_s
$$

*Uses:* given. *Operation:* write S078's $R_{\psi_s}$ as $F_0-\nabla\cdot F_1$. *Checked by:* `check_equations` in `scratch/check.py`: EQUATIONS: psi_s: |model - derivation| = 0.0e+00 (residual scale 5.0e-01)

### S2. Material laws and parameter values

I take each law once as a helper function: $P_{vs}$ (with $P_u=1$ Pa and $T_u=1$ K), $\rho_{vs}=m_wP_{vs}/(k_BT)$, $D_v$, $\beta_{sub}$, $d_0$, $C_g$ (S091 S11), $\epsilon_\rho$, $a_e$, $S_m$, $S_m'$, $|\nabla\psi|_n$, $w$, $a_g$, $N$, $G_n$, $\mathbf J$, $k$, $C$, $\lambda_c$, $\tau_\phi$, $G_{lim}$, and $g'=c_g\phi^2(1-\phi)^2$ with $c_g=30$ (S087 S2). The numbers come from parameters.json or from S087/S091/S103; every sourced number is present in its cited step.

$$
\rho_{vs}=\frac{m_wP_u}{k_BT}\exp\Big(\frac{k_{p0}}{T}+k_{p1}+k_{p2}T+k_{p3}T^2+k_{p4}T^3+k_{p5}\ln\frac{T}{T_u}\Big),\ C_g=\frac{p\,M_ac_a}{k_BN_AT_0},\ T_0=T_{C,0}+T_{off}
$$

*Uses:* given, A2. *Operation:* transcribe the S078/S087/S091 definitions; look up each number in its cited step. *Checked by:* `check_sources` in `scratch/check.py`: SOURCES: params whose number is not found in the cited step: []

### S3. Phase-field equation

This is the S078 S12 residual with the S087 S10 floored wetting norm, written in the format. Every term of the derivation is kept.

$$
F_0=w\tau_\phi(\partial_t\phi+G_{lim})+S_mf'-S_m\lambda_cg'U-F_{wet},\qquad F_1=W^2S_m\nabla\phi
$$

*Uses:* S2. *Operation:* split S078 $R_\phi$ into $F_0$ and $F_1$. *Checked by:* `check_equations` in `scratch/check.py`: EQUATIONS: phi: |model - derivation| = 0.0e+00 (residual scale 1.9e+02)

### S4. Water balance per unit volume

The balance is $-\partial_tm_t-\nabla\cdot(S_m\mathbf J)=0$ (S078 S3). So $F_1=S_m\mathbf J$ is the physical water flux, and $F_0=-\dot m_t$ is the chain-rule derivative of S091 S4.

$$
F_0=-\dot m_t,\qquad F_1=S_m\mathbf J
$$

*Uses:* S2, S6. *Operation:* write S078 $R_m$ as $F_0-\nabla\cdot F_1$. *Checked by:* `check_equations` in `scratch/check.py`: EQUATIONS: rho_v: |model - derivation| = 8.0e-15 (residual scale 1.8e+02)

### S5. Energy balance per unit volume

The balance is $-\partial_te_t-\nabla\cdot(-k\nabla T+L_{sub}S_m\mathbf J)=0$ (S078 S3), with $e_t=C(T-T_0)+L_{sub}wa_g\rho_v$. $F_1$ is the physical energy flux.

$$
F_0=-\dot e_t,\qquad F_1=-k\nabla T+L_{sub}S_m\mathbf J
$$

*Uses:* S2, S6. *Operation:* write S078 $R_e$ as $F_0-\nabla\cdot F_1$. *Checked by:* `check_equations` in `scratch/check.py`: EQUATIONS: T: |model - derivation| = 2.3e-10 (residual scale 8.1e+05), i.e. round-off

### S6. Storage derivatives with H_g = 1

$F_0$ may contain only first time derivatives of the fields, so I use the S091 chain-rule forms $\dot m_t$ and $\dot e_t$. The clamp derivative $H_g$ is 1 on $0<\phi<1$. The bounds $[0,1]$ on $\phi$ make $H_g=1$ exact wherever the solver evaluates it, and the $0/0$ of the Abs form never occurs (S091.Q2).

$$
\dot m_t=\dot w(\rho_i\phi+a_g\rho_v)+w\big(\rho_i\partial_t\phi-(1-\delta_a)H_g\rho_v\partial_t\phi+a_g\partial_t\rho_v\big),\quad \dot w=(1-\delta_w)S_m'\partial_t\psi_s
$$

*Uses:* S2, A3. *Operation:* product rule on $m_t$ and $e_t$ (S091 S4-S6) with $H_g=1$. *Checked by:* `check_storage` in `scratch/check.py`: STORAGE: chain-rule F0 vs d/dt of stored quantity: mass rel diff 4.6e-17, energy rel diff 4.7e-19

### S7. Resolution lengths W, xi_g, ell_s

These are the S087 value rules at $h=0.15\,\mu$m, with one element per length as the mesh rule. The bounds are the S087/S091 bounds written in the params. The two $\xi_g$ entries that fail at $\xi_g=h$ (S087 S14) are stated as test-geometry minimums, not as bounds. Each choice lies inside its bounds for $T_{C,0}\in\{-80,0\}$, $\alpha_c\in\{10^{-4},1\}$ and $\theta$ from $20^\circ$ to $160^\circ$.

$$
W=\xi_g=h\in[1.5,\,1.66\text{--}1.86]\times10^{-7}\,\mathrm m,\quad \ell_s=\sqrt{2\delta_g/\kappa_{g,max}}=6.124\times10^{-7}\,\mathrm m\in[h,\,6.124\times10^{-7}]
$$

*Uses:* given, A4. *Operation:* evaluate bounds and choices over the corners of the condition ranges. *Checked by:* `check_resolution` in `scratch/check.py`: RESOLUTION: W [1.5e-07, 1.859e-07] choice 1.5e-07; xi_g [1.5e-07, 1.665e-07] choice 1.5e-07; ell_s [1.5e-07, 6.124e-07] choice 6.124e-07 ; choice outside bounds: []

### S8. Contract forward maps (S103)

I copy S103 S3-S4. $S_m(\psi_s)$ is the pore fraction, the ice share is the clamped $\phi$, the temperature is in degrees C, and $\rho_v$ is not clipped. $S_m$ is written inline with $m=\ell_s/\xi_g$.

$$
f_i=S_m(\psi_s)\phi_c,\ f_g=S_m(\psi_s)(1-\phi_c),\ \phi_c=\min(\max(\phi,0),1),\ T_C=T-T_{off},\ \rho_{v,c}=\rho_v
$$

*Uses:* given, A1. *Operation:* copy S103 forward maps. *Checked by:* `check_roundtrip` in `scratch/check.py`: ROUNDTRIP: fields->contract->fields max rel error psi_s 3.3e-15, phi 1.1e-16, rho_v 0, T 0 (20 states x 3 temperatures)

### S9. Back maps and grain values (S103)

I copy S103 S5-S9: $\psi_b=S_m^{-1}(p_c)$ branch by branch, $\phi_b$ with the floor $p_{fl}$, and the grain values $\psi_s=\phi=0$. Every map is finite at pore_mask $0,10^{-12},10^{-6},10^{-3}$. Near $\psi_s=1$ the inverse loses digits because $S_m'\to0$: the error is $8\times10^{-13}$ at 0.99 and $2.5\times10^{-10}$ at 0.999.

$$
\psi_b=\tfrac12(2\min(p_c,\tfrac12))^{1/m}+\tfrac12-\tfrac12(2-2\max(p_c,\tfrac12))^{1/m},\ \phi_b=\min\!\Big(\max\!\Big(\frac{f_i}{\max(f_i+f_g,p_{fl})},0\Big),1\Big),\ T_b=T_C+T_{off},\ \rho_{vb}=\rho_{v,c}
$$

*Uses:* S8. *Operation:* copy S103 back maps; compose with S8 on 20 random states. *Checked by:* `check_roundtrip` in `scratch/check.py`: contract->fields->contract: ice 3.3e-14, gas 5.5e-14 (relative to pore_mask), T 2.7e-14, rho_v 0 ; all below 1e-10: True ; non-finite: [] ; conditioning: psi_s = 0.999 -> 2.5e-10

### S10. Note 1: contract mass versus stored mass

The contract total uses $S_m$ and $1-\phi$, but the storage uses $w$ and $a_g$. So the two differ by at most $\delta_w$ (ice) and $\delta_a$ (vapor), relative (S103 S12). This is written in the model description.

$$
0\le\Delta m_c=m_t-(\rho_if_i+\rho_{v,c}f_g)\le\delta_w\rho_i+\delta_a\rho_v
$$

*Uses:* S8, S2. *Operation:* subtract the contract water from $m_t$ on 20000 random states. *Checked by:* `check_massgap` in `scratch/check.py`: MASSGAP: min gap 0.000e+00 (>= 0 expected), max(gap - bound) -3.518e-07 (<= 0 expected)

### S11. Note 2: psi_s at t = 0

from_contract gives $\psi_s=S_m^{-1}(P_m)$, but $\psi_s$ has no time derivative, so the first solve snaps it to the elliptic solution. The net pore-volume change is zero at flat walls and at most $\delta_g$ per wall area at curved ones, within $\xi_g$ of the walls (S103 S13). This is written in the model description.

$$
\int(S_m(\psi_s^*)-P_m)\,dd=0\ (\text{flat wall}),\qquad |\Delta V|/A\le\delta_g\ (\text{curved})
$$

*Uses:* S9, S1. *Operation:* restate S103 S13. *Checked by:* none (Restated from S103 S13, which checked it (check_s13); no new computation here.)

### S12. Format, names and units

I check the file against the schema's rules by hand, because jsonschema is not installed. I also check that every name is declared, that no name is reserved, that there is no bare e and no bare non-integer number, and the units of every term of every equation, bound and map.

$$
[F_0]=[\nabla\cdot F_1]:\ 1,\ 1,\ \mathrm{kg\,m^{-3}s^{-1}},\ \mathrm{W\,m^{-3}}
$$

*Uses:* S1, S3, S4, S5, S7, S8, S9. *Operation:* schema rules; name scan; pint evaluation of every additive term. *Checked by:* `check_units` in `scratch/check.py`: SCHEMA: rule violations [] ; NAMES: undeclared [] ; reserved [] ; bare e [] ; non-integer bare numbers [] ; UNITS: function unit mismatches [] ; equations psi_s 1/1, phi 1/1, rho_v kg m^-3 s^-1 both, T kg m^-1 s^-3 both

## Result

$$
\begin{aligned}&\psi_s-P_m-\nabla\cdot(\ell_s^2\nabla\psi_s)=0,\quad w\tau_\phi(\partial_t\phi+G_{lim})+S_mf'-S_m\lambda_cg'U-F_{wet}-\nabla\cdot(W^2S_m\nabla\phi)=0,\\&-\dot m_t-\nabla\cdot(S_m\mathbf J)=0,\quad-\dot e_t-\nabla\cdot(-k\nabla T+L_{sub}S_m\mathbf J)=0;\\&f_i=S_m(\psi_s)\phi_c,\ f_g=S_m(\psi_s)(1-\phi_c),\ T_C=T-T_{off},\ \rho_{v,c}=\rho_v;\ \psi_b=S_m^{-1}(p_c),\ \phi_b=\min\!\big(\max(f_i/\max(f_i+f_g,p_{fl}),0),1\big),\ T_b=T_C+T_{off},\ \rho_{vb}=\rho_{v,c}\end{aligned}
$$

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Round-off of the $\psi_s$ back map near $\psi_s=1$ | Because $S_m'\to0$, the error is $\epsilon_{mach}/S_m'$: $8\times10^{-13}$ at $\psi_s=0.99$ and $2.5\times10^{-10}$ at 0.999. It is below $10^{-13}$ over the test range $[0.6,0.9]$ and for every harness state (contract to fields to contract). |
| Gap between contract water and stored water | $\le\delta_w\rho_i+\delta_a\rho_v$, about $10^{-6}$ relative. Stated as note 1. |
| t = 0 mismatch of $\psi_s$ | Net pore volume per wall area changes by $\le\delta_g=0.075\,\mu$m (zero at flat walls). Stated as note 2. |

## Questions

- {'to': 'foreman', 'text': "S100's model.json was not in inputs/, so I rebuilt the whole file from S078/S087/S091/S103 and the feature list in the work order. Names may differ from S100: for example J_x/J_y/J_z, gq_x/gq_y/gq_z for grad(rho_v T), g_tl, f_dw and H_g. u_len = 1 m is declared but no expression uses it, because I could not see where S100 used it. Please diff the new file against S100's model.json before code generation."}
- {'to': 'foreman', 'text': 'Field bounds I chose: psi_s [0,1], phi [0,1] (these make H_g = 1 exact), rho_v [0, rho_i] and T [0, 2 T_hi] K. The upper bounds on rho_v and T are loose guards, not physical limits. Hard [0,1] bounds on phi and psi_s cause a SNES domain error if the discrete solution overshoots by round-off, for example spline overshoot at a 0/1 mask edge or in a tanh tail at W = h. Keep these bounds, or widen them slightly?'}
- {'to': 'foreman', 'text': 'The field named T is in kelvin, as the work order asks, but the schema says T is in degrees C in this solver. The contract converts with T_off. Please confirm that boundary conditions that hold T at a given temperature are applied through the contract and not to the field directly.'}

