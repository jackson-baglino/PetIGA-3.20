# 20261125-201254_S073_model

Run `20261126-165749_20261125-201254_S073_model` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Retry of S072, fixing only the four grader findings. Follow the ledger answers to S072.Q1-Q5: cite any checked claim from S052, S053, S055, S060 or S061 that holds the number; run statistics are derived params with S071 defaults; h_b = 0.16562 um; geometry limits are known limits; T_K0 comes from parameters.json or is a named param, the Celsius offset by definition. (1) Bare numbers flagged: 100, 30, 1000, 52, 15 and 51 in eta_a, gp, g_n, g_s, eps_mach, eps_rho, f_th and eta_ceil. Make each one a named param with its source: parameters.json, a checked claim, or a labeled derived choice that names the input step and item. (2) Every resolution length, xi_g included, needs at least 1 element per length at h_b. If the bounds cannot allow that, return blocked and name the bound. (3) Use only functions defined in an input derive step, under the names used there. Remove helpers that no input derivation defines (C_vol, Q_fit, delta_a_hi, dpsi, g_n, g_s), or replace them with the derived expression they stand for. (4) Contract round trip (worst error was 1.0): make each back map the exact inverse of its forward map, following S071's contract. Test the round trip on random states, including partial pore_mask values and states inside grains, before you return. Do not declare Max, Min or Abs. Use no reserved names and no bare 'e'.  Your inputs are in inputs/: goal.md (the goal brief; section 7 defines the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads), model_example.json (a small valid example of the format only: heat conduction in one uniform material, with made-up properties), the chosen approach (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the grain geometry as the aux field pore_mask, the parameters, helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field.  Parameters: a number from parameters.json is a param whose value equals it; a number from the literature is a param with its value and "source": "<read step id>:<claim id>" of a quote-checked claim whose quote contains that number (a power-of-ten unit conversion is allowed); the run temperature is read with "from": "temp0" (in degrees C); alpha_c and the contact angle theta (in radians) are params with "condition"; a numerical length is a param with "resolution": its derived bounds and its value rule as expressions in the params, its mesh rule (elements across one such length) and the derivation steps they come from. Only integers and simple fractions may appear bare; pi is available by name. Conditions and resolution lengths have no value in the file: the solver sets them for each simulation.  pore_mask is the gridded grain geometry (1 in the pore space, 0 in a grain), sampled at the mesh nodes; how the model uses it is yours. ice_fraction and gas_fraction are the local volume fractions of ice and gas, each between 0 and 1 with ice_fraction + gas_fraction <= 1 (the rest is grain); for a model with sharp interfaces they are 0 or 1. Inside a grain a field may have no meaning and a map may be 0/0 there: give such a field a 'grain_value' (its value where pore_mask = 0), which from_contract uses there and nowhere else; every contract map must give finite values where pore_mask = 0. Temperatures in the solver are in degrees C. Write each conserved quantity's equation per unit volume so that its F1 is the physical flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $\psi_s$ | field: smoothed pore indicator (S050 S1), time independent | 1 | 1 | introduced |
| $\dot\phi$ | field: auxiliary rate field equal to d(phi)/dt (S050 phi_t), renamed because phi_t is the generator's name for d(phi)/dt | $\mathrm{s^{-1}}$ | 1e-05 | introduced |
| $\phi$ | field: ice phase field, ice share of the pore weight | 1 | 0.5 | introduced |
| $\rho_v$ | field: vapor density per unit gas volume | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $T$ | field: temperature in degrees C (solver convention); differences in K | $\mathrm{K}$ | -73 | introduced |
| $T_K$ | absolute temperature T + T_K0 (written inline, not a helper) | $\mathrm{K}$ | 200 | introduced |
| $T_{K0}$ | Celsius offset 273.15 K, by definition | $\mathrm{K}$ | 273 | introduced |
| $T_0$ | energy reference, the run temperature temp0 (degrees C) | $\mathrm{K}$ | -73 | introduced |
| $P_m$ | aux field: grain geometry, 1 in pore, 0 in grain | 1 | 1 | introduced |
| $S_m$ | sharpened wall indicator S_m(psi_s), product form (S071 S14) | 1 | 1 | introduced |
| $S_m'(\psi_s)$ | derivative of S_m with respect to psi_s, written out in step S4 | 1 | 0.1 | introduced |
| $m$ | sharpening exponent ell_s/xi_g (4.531 at the choices) | 1 | 4.53 | introduced |
| $w$ | pore weight delta_w + (1 - delta_w) S_m | 1 | 1 | introduced |
| $a_g$ | floored, clamped gas factor (S071 S1) | 1 | 0.5 | introduced |
| $\delta_a$ | floor of the gas factor, 1e-5 (S071) | 1 | 1e-05 | introduced |
| $\delta_w$ | storage-weight floor, 1e-6 (S048/S050) | 1 | 1e-06 | introduced |
| $\rho_i$ | ice density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $L_{sub}$ | latent heat of sublimation (parameters.json) | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $\rho_{vs}$ | saturation vapor density over flat ice, Murphy-Koop Eq. (7) | $\mathrm{kg\,m^{-3}}$ | 6.1e-07 | introduced |
| $D_v$ | vapor diffusivity in air at 1 atm, Massman 1998 | $\mathrm{m^{2}\,s^{-1}}$ | 1.16e-05 | introduced |
| $b_0,b_1,b_2,b_3$ | Murphy-Koop Eq. (7) coefficients 9.550426, -5723.265 K, 3.53068, -0.00728332 K^-1 (b_0 shown) | 1 | 9.55 | introduced |
| $p_u$ | unit pressure 1 Pa of Murphy-Koop Eq. (7) (S038) | $\mathrm{Pa}$ | 1 | introduced |
| $T_u$ | unit temperature 1 K inside the logarithm of Eq. (7) (S038) | $\mathrm{K}$ | 1 | introduced |
| $D_M$ | Massman D(0,1) for water vapor in air, 2.178e-5 m^2/s | $\mathrm{m^{2}\,s^{-1}}$ | 2.18e-05 | introduced |
| $T_M$ | Massman reference temperature 273.15 K | $\mathrm{K}$ | 273 | introduced |
| $n_D$ | Massman temperature exponent 1.81 | 1 | 1.81 | introduced |
| $I_W$ | solvability integral sqrt(2)/6 (S041 S8) | 1 | 0.236 | introduced |
| $g_c$ | coefficient 30 of g'(phi) (S039 S1) | 1 | 30 | introduced |
| $\lambda_c$ | coupling constant I_W W/d_0 (S041 R1) | 1 | 29 | introduced |
| $d_0$ | capillary length gamma_iv m_w/(rho_i k_B T_K) | $\mathrm{m}$ | 1.33e-09 | introduced |
| $\tau_\phi$ | relaxation time tau_S041/Q(s_bar) (S050 S2) | $\mathrm{s}$ | 2.4e+05 | introduced |
| $G_{lim}$ | growth limiter (S039) | $\mathrm{s^{-1}}$ | 0 | introduced |
| $\sigma_v$ | vapor-availability factor (S039) | 1 | 1 | introduced |
| $U$ | supersaturation rho_v/rho_vs - 1 | 1 | 0.005 | introduced |
| $f'(\phi)$ | double-well derivative 2 phi(1-phi)(1-2phi) | 1 | 0.1 | introduced |
| $g'(\phi)$ | tilt derivative g_c phi^2(1-phi)^2 | 1 | 1 | introduced |
| $a_{at}$ | anti-trapping coefficient 1/sqrt2 (S041 R3) | 1 | 0.707 | introduced |
| $\mathbf J$ | water flux per gas-weighted area; the physical flux is S_m J | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $C$ | volumetric heat capacity (S050) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1e+06 | introduced |
| $k$ | conductivity (S050) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.2 | introduced |
| $\epsilon_n$ | gradient floor (S050 neglected item left to the model step), 1e-3 | 1 | 0.001 | introduced |
| $W$ | ice-gas interface width (resolution length) | $\mathrm{m}$ | 1.66e-07 | introduced |
| $\xi_g$ | width of the sharpened wall indicator (resolution length) | $\mathrm{m}$ | 1.66e-07 | introduced |
| $\ell_s$ | smoothing length of psi_s (resolution length) | $\mathrm{m}$ | 7.5e-07 | introduced |
| $h_b$ | mesh spacing of the 4.10 budget, 0.16562 um (ledger) | $\mathrm{m}$ | 1.66e-07 | introduced |
| $\delta_g$ | allowed wall shift from smoothing, h_b/2 (S049 A5) | $\mathrm{m}$ | 8.28e-08 | introduced |
| $\kappa_{g,max}$ | largest grain-surface curvature admitted, 1/(3.4 um) | $\mathrm{m^{-1}}$ | 2.94e+05 | introduced |
| $\ell_T$ | thinnest gas layer carrying a test flux, 25 um | $\mathrm{m}$ | 2.5e-05 | introduced |
| $\ell_c$ | smallest ice-grain contact length, 8.2 um | $\mathrm{m}$ | 8.2e-06 | introduced |
| $b_{min}$ | thinnest grain or throat, 5 um (S048) | $\mathrm{m}$ | 5e-06 | introduced |
| $x_{leak}$ | leak root at m = 4.531, 16.219 (S049 S9 law) | 1 | 16.2 | introduced |
| $m_{ra}$ | grain-air resistance coefficient 3.7532 (S043) | 1 | 3.75 | introduced |
| $\epsilon_q$ | allowed flux error across a gas layer, 0.05 (S048) | 1 | 0.05 | introduced |
| $\epsilon_\kappa$ | allowed wall-curvature correction, 0.05 (S049) | 1 | 0.05 | introduced |
| $\epsilon_\theta$ | allowed contact-angle error, 2 degrees in rad (S048) | 1 | 0.0349 | introduced |
| $C_Y$ | Yu-trend coefficient 0.5848 (S048 S8) | 1 | 0.585 | introduced |
| $f_i$ | ice volume fraction (contract) | 1 | 0.4 | introduced |
| $f_g$ | gas volume fraction (contract) | 1 | 0.3 | introduced |
| $p_c$ | clamped normalized pore weight (f_i + f_g - delta_w)/(1 - delta_w) in [0,1] | 1 | 1 | introduced |
| $\tau_m$ | mass time-step scale max(tau_acc, tau_ro) (S071) | $\mathrm{s}$ | 3.7e+05 | introduced |
| $\tau_{acc}$ | largest step for the accumulated mass defect (S071) | $\mathrm{s}$ | 3.7e+05 | introduced |
| $\tau_{ro}$ | smallest step for accumulated round-off (S071) | $\mathrm{s}$ | 2.2e-05 | introduced |
| $f_{th}$ | gas-factor threshold (S071 S10) | 1 | 0.139 | introduced |
| $\epsilon_\chi$ | allowed (W chi)^2 error, 0.04 | 1 | 0.04 | introduced |
| $\mathbf F_E$ | physical energy flux -k grad T + L_sub S_m J | $\mathrm{W\,m^{-2}}$ | 1 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from $-80$ to $0\,^\circ$C with differences of order 1 K; $\alpha_c\in[10^{-4},1]$; $\theta\in[20^\circ,160^\circ]$ (task.json, parameters.json).
- **A2.** A2: The equation set is S050 with the S071 changes ($a_g$ in vapor storage, vapor flux and latent storage), with the S071 S14 output contract. Functions keep the names those derivations use.
- **A3.** A3: The ledger answers to S072.Q1-Q5 as quoted in the work order: checked claims from S052/S053/S055/S060/S061 that hold the number; run statistics as parameters with S071 defaults; $h_b=0.16562\,\mu$m; geometry limits are known limits; $T_{K0}$ is the Celsius offset by definition.
- **A4.** A4: $0\le\phi\le1$ (S050 S7, enforced by the field bounds), so the clamp in $a_g$ is inactive and $a_g'=-(1-\delta_a)$ in the storage derivative.
- **A5.** A5: pore_mask is supplied as area fractions ($h_{vox}=0$), as in the S049 S12 evaluation; a 0/1 voxel mask is the known staircase limit of S049.
- **A6.** A6: Known geometry limits at $\xi_g=h_b$: test gas layers at least $\ell_T=25\,\mu$m thick, ice-grain contacts at least $\ell_c=8.2\,\mu$m long, grain radii at least $3.4\,\mu$m, grains and throats at least $b_{min}=5\,\mu$m thick; the S048/S049 tolerances are unchanged.

## Derivation

### S1. Field set and names

The unknowns are the five S050 fields in S043 order. The S050 rate field $\phi_t$ is renamed $\dot\phi$, because the generator already uses the name phi_t for $\partial_t\phi$; with the old name, the equation $\phi_t-\partial_t\phi$ could not be written.

$$
(\psi_s,\dot\phi,\phi,\rho_v,T),\qquad R_{\dot\phi}=\dot\phi-\partial_t\phi=0
$$

*Uses:* given, A2. *Operation:* choose the fields and rename the rate field to avoid the generator's u_t names. *Checked by:* `check_s12` in `scratch/check.py`: S12: schema jsonschema not installed; manual: ok (includes: no field name equals another field's _t name) ; undeclared names [] ; grain_value fields []

### S2. Every number as a named parameter

Fix (1): every coefficient becomes a named parameter with its source: parameters.json, a quote-checked claim whose record holds the number, or a derived value that names its step. $\lambda_c=\sqrt2W/(6d_0)$ is written $I_W W/d_0$ with $I_W=\sqrt2/6$ (S041 S8). The 15 in $f_{th}$ is $g_c/2$. $\epsilon_{mach}$, $\eta_{ceil}$ and $\epsilon_\rho$ take values from S071.

$$
\lambda_c=\frac{\sqrt2W}{6d_0}=I_W\frac{W}{d_0},\quad g'(\phi)=g_c\phi^2(1-\phi)^2,\quad f_{th}=\Big(\frac{\epsilon_\chi}{15}\Big)^{1/3}=\Big(\frac{2\epsilon_\chi}{g_c}\Big)^{1/3}
$$

*Uses:* given, A3. *Operation:* replace each bare coefficient by a parameter; rewrite 6 and 15 through I_W and g_c. *Checked by:* `check_s1` in `scratch/check.py`: S1: parameters.json mismatches: [] ; T range ok: True ; alpha_cmin ok: True ; literature: b_0..b_3 S061:murphy_2005_322a-c001, D_M S060:massman_1998_f7c2-c007, T_M S060:massman_1998_f7c2-c001, n_D S060:massman_1998_f7c2-c005: quote_ok True and number in claim record True for all ; value params without a stated source: []

### S3. Material laws with the solver's Celsius temperature

The solver's $T$ is in degrees C, so every kelvin law uses $T_K=T+T_{K0}$, written inline because no derivation defines a helper for it. $D_v$ is the Massman law at $p=p_0=1$ atm, as in S071 A3.

$$
\rho_{vs}=\frac{m_wp_u}{k_BT_K}\exp\Big(b_0+\frac{b_1}{T_K}+b_2\ln\frac{T_K}{T_u}+b_3T_K\Big),\quad D_v=D_M\Big(\frac{T_K}{T_M}\Big)^{n_D},\quad T_K=T+T_{K0}
$$

*Uses:* S2, A1, A2. *Operation:* substitute $T_K=T+T_{K0}$ into the S038 S10 laws. *Checked by:* `check_s2` in `scratch/check.py`: S2: T=193.15: rho_vs=6.14828e-07 (S050 6.1483e-07), D_v=1.16316e-05 (S050 1.1632e-05) ; T=273.15: rho_vs=4.84791e-03 (S050 4.8479e-03), D_v=2.17800e-05 ; p_ice(210 K) = 0.70202 Pa (Table C1 0.70202) ; C_g(193.15 K) = 1907.9 (S050 1907.9)

### S4. Sharpening and its derivative in closed form

The wetting term needs $|\nabla\psi|=S_m'(\psi_s)|\nabla\psi_s|$ (S050 S3), and the storage needs $\partial_tw$. The generator cannot differentiate a function in a field equation, so $S_m'$ must be written out. One Max/Min expression gives both branches and is 0 outside $[0,1]$. Fix (3): it is inline, not a new helper.

$$
S_m'(\psi_s)=m\big(2\max(0,\min(\psi_s,1-\psi_s))\big)^{m-1},\qquad S_m=\big(2\min(\max(\psi_s,0),\tfrac12)\big)^m\Big(1-\tfrac12\big(2-2\max(\min(\psi_s,1),\tfrac12)\big)^m\Big)
$$

*Uses:* S1, A2. *Operation:* differentiate each branch of $S_m$; merge with $\min(\psi_s,1-\psi_s)$. *Checked by:* `check_s4` in `scratch/check.py`: S4: d/dpsi of the two pieces minus m(2psi)^(m-1), m(2-2psi)^(m-1): 0, 0 ; max rel. err of the merged form: 0.0e+00 ; value at psi=-0.2,0,1,1.3: 0,0,0,0. S3: max |product form - S050 sum form| on [-0.3,1.3] = 2.0e-15

### S5. Storage terms by the chain rule

$F_0$ may use only $u_t$ names, so $-\partial_t$ of each storage is expanded by the chain rule. The $\partial_t\psi_s$ term is kept so the balance stays exact while $\psi_s$ settles in the first step. On $0\le\phi\le1$ (A4) the clamp in $a_g$ is inactive, so $a_g'=-(1-\delta_a)$. The energy storage is expanded the same way.

$$
\partial_t[w(\rho_i\phi+a_g\rho_v)]=w\big(\rho_i-(1-\delta_a)\rho_v\big)\partial_t\phi+wa_g\partial_t\rho_v+(1-\delta_w)S_m'(\psi_s)(\rho_i\phi+a_g\rho_v)\partial_t\psi_s
$$

*Uses:* S4, A4, A2. *Operation:* product and chain rule on $w(\rho_i\phi+a_g\rho_v)$ and on $C(T-T_0)+L_{sub}wa_g\rho_v$. *Checked by:* `check_s5` in `scratch/check.py`: S5: rho_v: F0 = -2.427094e-01, -d_t(storage) = -2.427094e-01, rel diff 1.1e-16 ; T: F0 = 3.802290e+02, -d_t(storage) = 3.802290e+02, rel diff 0.0e+00

### S6. Gradient floors

S050 left the regularization of $|\nabla\phi|$ and $|\nabla\psi|$ to this step. Without it the residual or Jacobian is 0/0 wherever a gradient is exactly 0, for example in a grain-free domain. Each floor multiplies a factor that vanishes there ($\dot\phi$ in bulk, $S_m'$ at $\psi_s\in\{0,1\}$).

$$
\frac{\nabla\phi}{|\nabla\phi|}\to\frac{\nabla\phi}{\sqrt{|\nabla\phi|^2+(\epsilon_n/W)^2}},\qquad|\nabla\psi|\to S_m'(\psi_s)\sqrt{|\nabla\psi_s|^2+(\epsilon_n/\ell_s)^2}
$$

*Uses:* S4, A2. *Operation:* replace $|\mathbf g|$ by $\sqrt{|\mathbf g|^2+\epsilon^2}$. *Checked by:* `check_s7` in `scratch/check.py`: S7: center factor - 1 = -4.0e-06 ; phi_t-weighted relative change of the anti-trapping flux over the profile = 1.1e-03 ; floor of |grad psi_s| = 1.333e+03 1/m vs wall gradient ~6.663e+05 1/m. S13: 0 non-finite residual or Jacobian entries at zero-gradient states

### S7. The five equations in the form F0 - div F1 = 0

The S050 $R_{\psi_s}$, $R_{\dot\phi}$ and $R_\phi$ and the S071 $R_m$ and $R_e$ are written with S3-S6. $F_1$ is the physical water flux $S_m\mathbf J$ and the physical energy flux $\mathbf F_E$. The check evaluates $F_0-\nabla\cdot F_1$ from the model strings on smooth 3D fields, against the parsed S050/S071 result_expr, at three $(T,\alpha_c,\theta)$ points.

$$
F_0^{\rho_v}=-\partial_t[w(\rho_i\phi+a_g\rho_v)],\ F_1^{\rho_v}=S_m\mathbf J;\quad F_0^{T}=-\partial_t[C(T-T_0)+L_{sub}wa_g\rho_v],\ F_1^{T}=-k\nabla T+L_{sub}S_m\mathbf J;\quad F_1^{\phi}=S_mW^2\nabla\phi,\ F_1^{\psi_s}=\ell_s^2\nabla\psi_s
$$

*Uses:* S3, S5, S6, A2. *Operation:* substitute S3-S6 into S050 R_psis, R_phi and S071 R_m, R_e; split into F0 and F1. *Checked by:* `check_s6` in `scratch/check.py`: S6 (eps_n = 0): [-80 C, 1e-3, 20 deg] psi_s rel 1.7e-16 | phi rel 1.8e-15 | rho_v rel 3.9e-16 | T rel 2.9e-16 ; [-40 C, 1, 90 deg] 1.7e-16, 1.2e-14, 1.3e-16, 1.5e-16 ; [0 C, 1e-4, 160 deg] 1.7e-16, 3.9e-16, 3.1e-16, 1.5e-16

### S8. Conservation kept (4.3)

Both balances are pure divergence laws. Subtracting $L_{sub}$ times the water equation leaves conduction plus the latent source, so no spurious source appears. On a periodic or closed domain the boundary fluxes vanish.

$$
\mathbf F_1^{T}-L_{sub}\mathbf F_1^{\rho_v}=-k\nabla T,\qquad F_0^T-L_{sub}F_0^{\rho_v}=-\partial_t[C(T-T_0)]+L_{sub}\rho_i\partial_t(w\phi)
$$

*Uses:* S7. *Operation:* subtract $L_{sub}\times$ the water equation; integrate over the domain. *Checked by:* `check_s8` in `scratch/check.py`: S8: F1_T - L_sub F1_rho_v + k grad T = [0, 0, 0] ; (F0_T - L_sub F0_rho_v) - [reduced energy storage] = 0 ; periodic: F1_m(L)-F1_m(0) = 7.6e-23 (scale 1.7e-10), F1_E(L)-F1_E(0) = 2.7e-10 (scale 2.1e+05)

### S9. Units of every term

Every additive term, every Min/Max argument pair and every function argument is checked with pint. This found $\max(0,\dot\phi)$ mixing a pure number with s$^{-1}$, so $G_{lim}$ now writes $\max(\dot\phi,0)$ as the identical $(\dot\phi+|\dot\phi|)/2$. The $T$ test range uses $T_u/64$, not a bare $1/64$.

$$
[R_{\psi_s}]=[R_\phi]=1,\ [R_{\dot\phi}]=\mathrm s^{-1},\ [R_{\rho_v}]=\mathrm{kg\,m^{-3}s^{-1}},\ [R_T]=\mathrm{W\,m^{-3}},\ \max(\dot\phi,0)=\tfrac12(\dot\phi+|\dot\phi|)
$$

*Uses:* S7. *Operation:* pint evaluation of each term of F0, F1, the functions, bounds, test ranges and contract. *Checked by:* `check_s9` in `scratch/check.py`: S9: units: psi_s: ok [dimensionless] ; phidot: ok [1 / second] ; phi: ok [dimensionless] ; rho_v: ok [kilogram / meter ** 3 / second] ; T: ok [kilogram / meter / second ** 3] ; functions, resolution bounds, test ranges, contract: all consistent

### S10. Output contract and its exact inverse

Fix (4). The forward maps are those of S071 S14. The back maps invert them exactly on the range of the forward maps. Clamping $p_c$ to $[0,1]$ and flooring $f_i+f_g$ at $\delta_w$ change nothing on that range, but keep every map finite at any contract state, including grains with $f_i=f_g=0$. So no grain_value is needed. $\dot\phi$ is not a contract quantity; its back map is the S050 S11 starting guess 0.

$$
f_i=w\phi,\ f_g=w(1-\phi);\quad\psi_s=\tfrac12(2\min(p_c,\tfrac12))^{1/m}+\tfrac12-\tfrac12(2-2\max(p_c,\tfrac12))^{1/m},\ p_c=\min\Big(\max\Big(\frac{f_i+f_g-\delta_w}{1-\delta_w},0\Big),1\Big),\ \phi=\frac{f_i}{\max(f_i+f_g,\delta_w)},\ \dot\phi=0
$$

*Uses:* S4, A2. *Operation:* invert $w$, $S_m$ and the ice share pointwise; random-state round trips. *Checked by:* `check_s11` in `scratch/check.py`: S11: 200000 random states (25% pore_mask=0, 25% partial): finite True/True ; fields->contract->fields max err phi 1.1e-16, rho_v 0, T 0, psi_s 1.2e-07 on 1e-3<=psi_s<=0.999 ; at pore_mask=0: phi 1.1e-16 ; contract->fields->contract: ice 5.0e-16, gas 5.6e-16 ; grain contract (0,0): psi_s=0, phi=0 ; grain_value used: False

### S11. Run statistics and accuracy targets of S071

Per the ledger, the S071 run statistics are parameters with S071 defaults. The derived quantities are functions under their S071 names. No equation uses them; the solver can read $\tau_m$ as the time-step scale.

$$
\tau_{acc}=\frac{\epsilon_m\rho_if_s}{(1-\delta_a)t_rr_vP_{def}},\ \tau_{ro}=\frac{\epsilon_{mach}t_r}{\epsilon_m},\ \tau_m=\max(\tau_{acc},\tau_{ro}),\ \epsilon_\rho=\epsilon_{GT}\frac{d_0(T_0)}{R_{ref}},\ \eta_{ceil}=\frac{\rho_{v,max}}{\rho_i}
$$

*Uses:* S2, A3. *Operation:* write the S071 S9-S13 relations as functions of parameters. *Checked by:* `check_s12` in `scratch/check.py`: S12: functions not named in an input derivation [] ; undeclared names [] ; non-integer or large bare numbers []

### S12. Resolution lengths with at least one element per length

Fix (2): $W=\xi_g=h_b$ with one element each, and $\ell_s=\sqrt{2\delta_g/\kappa_{g,max}}$ (S049 value rule), so all three give mesh $h_b$. At $\xi_g=h_b$ the S048/S049 bounds hold only if the geometry admits it: $\ell_T\ge25\,\mu$m, $\ell_c\ge8.2\,\mu$m, grain radius $\ge3.4\,\mu$m, and an area-fraction mask. Per the ledger these are known limits, so no bound blocks.

$$
h_b\le\xi_g\le\min\Big(\frac{\epsilon_q\ell_T}{2m_{ra}},\frac{b_{min}}{x_{leak}},\frac{\epsilon_c\ell_c\sin\theta-\hat FW}{|\cos\theta|},\frac{\epsilon_\theta\sin\theta\,\ell_c}{C_Y},\frac{\epsilon_\kappa}{\kappa_{g,max}},\ell_s\Big),\quad W=\xi_g=h_b,\ \ell_s=\sqrt{\frac{2\delta_g}{\kappa_{g,max}}}=4.531h_b
$$

*Uses:* S7, A3, A5, A6. *Operation:* evaluate every S048/S049 bound at the choices over theta in [20, 160] deg; solve the binding ones for the geometry limits. *Checked by:* `check_s10` in `scratch/check.py`: S10: all inside over 20..160 deg with >= 1 element per length and h = h_b: True ; xi_g upper entries at 20 deg: heat 1.6652e-07, leak 3.0827e-07, foot 2.1207e-07, Yu 1.6740e-07, kappa_g 1.7000e-07, ell_s 7.5041e-07 ; W: curv 5.0e-07, coupling 2.4948e-07, heat 1.8809e-07, GT 1.8595e-07 ; leak ratio at x_leak (m=4.5309) 0.010000 ; b_th = 1.778e-06 <= b_min ; delta_a = 1e-05 in [3.319e-07, 2.367e-05]: True

### S13. Format, names, numbers, test ranges

The file must pass the schema and the grader's rules: no undeclared or reserved names, no declared Max/Min/Abs, no bare e, no bare numbers other than small integers and simple fractions. Test ranges must avoid every kink: the tilt clip, the limiter, the clamps of $a_g$ and $S_m$, and $\max(\dot\phi,0)$.

$$
|\lambda_cU|<s_{cap},\ \rho_v>\epsilon_v\rho_{vs},\ \tfrac14\le\phi\le\tfrac34,\ \tfrac23\le\psi_s\le\tfrac9{10},\ \dot\phi>0\ \text{on the test ranges}
$$

*Uses:* S7, S10, S12. *Operation:* schema and token scan; evaluate the kink measures at the test-range corners for temp0 in {-80, -40, 0} C and alpha_c in {1e-4, 1}. *Checked by:* `check_s13` in `scratch/check.py`: S13: non-finite residual or Jacobian entries at degenerate states: 0 ; largest |lam_c U|/s_cap = 0.767 ; smallest rho_v/(eps_v rho_vs) = 997.5. S12: manual schema ok ; reserved names declared [] ; integers used bare 0,1,2,3,4,6,8,9,10,64 (exponents and fraction terms only)

## Result

$$
\begin{aligned}&\psi_s-P_m-\nabla\cdot(\ell_s^2\nabla\psi_s)=0,\quad \dot\phi-\partial_t\phi=0,\\&w\tau_\phi(\dot\phi+G_{lim})+S_mf'(\phi)-S_m\lambda_cg'(\phi)U-\sqrt2W\cos\theta\,\phi(1-\phi)S_m'(\psi_s)\sqrt{|\nabla\psi_s|^2+(\epsilon_n/\ell_s)^2}-\nabla\cdot(S_mW^2\nabla\phi)=0,\\&-\partial_t[w(\rho_i\phi+a_g\rho_v)]-\nabla\cdot(S_m\mathbf J)=0,\quad -\partial_t[C(T-T_0)+L_{sub}wa_g\rho_v]-\nabla\cdot(-k\nabla T+L_{sub}S_m\mathbf J)=0,\\&\mathbf J=-D_va_g\Big(\nabla\rho_v+\frac{\rho_v\nabla T}{T_K}\Big)+\sigma_va_{at}W(\rho_i-\rho_v)\dot\phi\frac{\nabla\phi}{\sqrt{|\nabla\phi|^2+(\epsilon_n/W)^2}},\quad W=\xi_g=h_b,\ \ell_s=\sqrt{2\delta_g/\kappa_{g,max}}\end{aligned}
$$

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Gradient floors $\epsilon_n$ in the anti-trapping normal and the wetting term | At the interface center the factor changes by $4\times10^{-6}$; weighted by $\dot\phi$ over the profile, the anti-trapping flux changes by $1.1\times10^{-3}$ of itself, and anti-trapping is an $O(Wv_n/D_v)\le2\times10^{-11}$ effect here (S049). The $\|\nabla\psi_s\|$ floor is $2\times10^{-3}$ of the wall gradient, and $S_m'=0$ where $\nabla\psi_s=0$ in a pore. |
| Clamp derivative of $a_g$ outside $0\le\phi\le1$ | The storage uses $a_g'=-(1-\delta_a)$, which is exact on the invariant set $[0,1]$ (S050 S7), and the $\phi$ bounds keep accepted states there. |
| Pressure factor $p_0/p$ of the Massman law | Both are 1 atm (A1), so the factor is exactly 1 and is dropped, as in S071 A3. |
| Massman extrapolation below $-20\,^\circ$C, Stefan flow, $T$ dependence of $C_g$ | Carried over from S038/S050: about $\pm7\%$ in $D_v$ at 193 K; Stefan flow $\le0.6\%$ at 273 K; $C_g$ varies by $\le5\times10^{-3}$ over 1 K and is $\sim10^{-3}$ of the ice heat capacity. |
| Precision of the $\psi_s$ back map near $\psi_s\to0$ or 1 | Exact in exact arithmetic. In double precision the error is $1.2\times10^{-7}$ on $10^{-3}\le\psi_s\le0.999$ (S071 Q4); the test range $[2/3,9/10]$ stays where it is about $10^{-14}$. |

## Questions

- {'to': 'foreman', 'text': "The rate field phidot (S050's phi_t) has no contract quantity, so field -> contract -> field cannot recover it. Its back map is the S050 S11 starting guess 0. Every other field round-trips exactly (phi 1.1e-16, psi_s 1.2e-7 near the clamps), with no grain_value. Please confirm that the round-trip test leaves phidot out, or compares contract -> fields -> contract, where the error is 5.6e-16."}
- {'to': 'foreman', 'text': "Fix (2) puts xi_g = h_b, so the S048/S049 geometry bounds now bind at larger sizes. I declared them as known limits: test gas layers at least 25 um (heat bound, 0.5% margin), ice-grain contacts at least 8.2 um at 20/160 deg (was 5.8 um), grain radius at least 3.4 um (kappa_g bound), and an area-fraction pore_mask. Grains under 6.8 um across, which are inside the brief's 5-100 um range, exceed the 5% wall-curvature tolerance. Please confirm these limits, or say which tolerance to relax."}
- {'to': 'foreman', 'text': 'G_lim (S039) divides by rho_v. At rho_v = 0 exactly (allowed by the bounds, and possible at a boundary held at zero vapor density) the residual is inf*0 = NaN. Should tests hold rho_v > 0 at open boundaries (for example at least eps_v rho_vs), or should a later derivation step add a floor to the limiter?'}
- {'to': 'foreman', 'text': "phi has bounds [0, 1] and rho_v has [0, rho_i], because S050 S7 proves those bounds and A4 relies on them. If quadratic-spline overshoot of order 1e-6 near interfaces triggers repeated SNES domain errors, the alternative is to drop the phi bound and rely on the clamp in a_g. That would make a_g' = -(1 - delta_a) approximate outside [0, 1]. Please flag this if the code step sees line-search stalls."}

