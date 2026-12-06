# 20261125-201254_S086_model

Run `20261127-161934_20261125-201254_S086_model` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Write model.json from S078 with the fields psi_s, phi, rho_v and T, using S078's mobility (a_e = 0.5538925) and its G_lim floor exactly. Change from S082: take the vapour pressure over ice and the vapour diffusivity from parameters.json, group user_selected_laws (k_p0..k_p5, D_wa0, T_wa0, n_wa). Do not cite them. Use 273.15 as the Celsius offset without a source. Cite no Murphy-Koop or Massman claims. Value rule for the 90 x 48 um sample: square elements, h = 0.15 um (600 x 320, 775,376 unknowns). This gives W = 0.15 um, xi_g = 0.1069 um, ell_s = 0.6124 um and m_sh = ell_s/xi_g, with delta_g = h/2 (S049). Take the bounds and mesh rules from S048/S049/S050/S071/S085. Known limits (notes): recompute at h = 0.15 um, with the unchanged S078/S071 formulas: c_t; the delta_a leak bound (delta_a = 1e-5 must meet it); the thinnest ice with at most 1% leak at alpha_c = 1e-4 and 1e-3; the loss for a 5 um layer; and the largest tilt at 193 K and alpha_c = 1e-3. Report any failing bound and do not adjust it. Also state the 11.1 deg staircase tilt (0/1 mask), ell_T >= 19.9/15.8 um, ell_c >= 5.16 um, and the wall error of 0.89-1.26%. Keep S082's notes on restart, the phi Newton tolerance, the floor, and rho_v in [0, rho_i]. Give the forward and back contract maps and the value inside grains for each field. Max terms need piecewise Jacobians. Do not declare Max, Min or Abs. Use matching units inside them, and no reserved names or bare 'e'.  Your inputs are in inputs/: goal.md (the goal brief; section 7 defines the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads), model_example.json (a small valid example of the format only: heat conduction in one uniform material, with made-up properties), the chosen approach (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the grain geometry as the aux field pore_mask, the parameters, helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field.  Parameters: a number from parameters.json is a param whose value equals it; a number from the literature is a param with its value and "source": "<read step id>:<claim id>" of a quote-checked claim whose quote contains that number (a power-of-ten unit conversion is allowed); the run temperature is read with "from": "temp0" (in degrees C); alpha_c and the contact angle theta (in radians) are params with "condition"; a numerical length is a param with "resolution": its derived bounds and its value rule as expressions in the params, its mesh rule (elements across one such length) and the derivation steps they come from. Only integers and simple fractions may appear bare; pi is available by name. Conditions and resolution lengths have no value in the file: the solver sets them for each simulation.  pore_mask is the gridded grain geometry (1 in the pore space, 0 in a grain), sampled at the mesh nodes; how the model uses it is yours. ice_fraction and gas_fraction are the local volume fractions of ice and gas, each between 0 and 1 with ice_fraction + gas_fraction <= 1 (the rest is grain); for a model with sharp interfaces they are 0 or 1. Inside a grain a field may have no meaning and a map may be 0/0 there: give such a field a 'grain_value' (its value where pore_mask = 0), which from_contract uses there and nowhere else; every contract map must give finite values where pore_mask = 0. Temperatures in the solver are in degrees C. Write each conserved quantity's equation per unit volume so that its F1 is the physical flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $T_K$ | local temperature in kelvin, T + T_C0 (the solver's T is in degrees C) | $\mathrm{K}$ | 200 | introduced |
| $T_{C0}$ | Celsius offset 273.15 | $\mathrm{K}$ | 273 | introduced |
| $P_u$ | unit of the vapor-pressure law, 1 Pa | $\mathrm{Pa}$ | 1 | introduced |
| $T_u$ | unit of T inside ln T of the vapor-pressure law, 1 K | $\mathrm{K}$ | 1 | introduced |
| $P_{vs}(T_K)$ | saturation vapor pressure over ice (parameters.json user_selected_laws) | $\mathrm{Pa}$ | 0.0357 | introduced |
| $\rho_{vs}(T_K)$ | saturation vapor density m_w P_vs/(k_B T_K) | $\mathrm{kg\,m^{-3}}$ | 6.15e-07 | introduced |
| $D_v(T_K)$ | vapor diffusivity D_wa0 (T_K/T_wa0)^n_wa | $\mathrm{m^{2}\,s^{-1}}$ | 1.16e-05 | introduced |
| $\psi_s$ | field: smoothed pore indicator | 1 | 1 | introduced |
| $\phi$ | field: ice phase field (1 ice, 0 gas) | 1 | 0.5 | introduced |
| $\rho_v$ | field: vapor density per unit gas volume | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $T$ | field: temperature in degrees C | $\mathrm{K}$ | -73 | introduced |
| $P_m$ | aux field pore_mask (1 pore, 0 grain) | 1 | 1 | introduced |
| $\psi=S_m(\psi_s)$ | sharpened wall indicator, product form (S071) | 1 | 1 | introduced |
| $S_m'(\psi_s)$ | derivative of S_m: m min((2p)^{m-1},(2-2p)^{m-1}), p = clamp(psi_s,0,1) | 1 | 1 | introduced |
| $m$ | sharpening exponent ell_s/xi_g = 5.726 | 1 | 5.73 | introduced |
| $w$ | pore weight delta_w + (1-delta_w) psi | 1 | 1 | introduced |
| $a_g$ | floored clamped gas factor | 1 | 0.5 | introduced |
| $N$ | regularized \|grad phi\|^2 + (delta_a/W)^2 | $\mathrm{m^{-2}}$ | 3.7e+13 | introduced |
| $G_n$ | projected gradient grad phi . grad(rho_v T_K)/N | $\mathrm{K\,kg\,m^{-3}}$ | 2e-09 | introduced |
| $\mathbf J$ | water flux per gas-weighted area (S078 S2) | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $g_{fl}$ | floor of \|grad psi_s\| in the wetting term, delta_a/W | $\mathrm{m^{-1}}$ | 66.7 | introduced |
| $C_g$ | volumetric heat capacity of air at T_0, p M_a c_a/(N_A k_B T_0) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.91e+03 | introduced |
| $k$ | mixture conductivity | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.2 | introduced |
| $C$ | mixture volumetric heat capacity | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1e+06 | introduced |
| $U$ | supersaturation rho_v/rho_vs - 1 | 1 | 0.005 | introduced |
| $G_{lim}$ | floored growth limiter | $\mathrm{s^{-1}}$ | 0 | introduced |
| $\rho_{fl}$ | limiter floor eps_rho rho_vs | $\mathrm{kg\,m^{-3}}$ | 3.4e-13 | introduced |
| $\epsilon_\rho$ | vapor accuracy target 0.01 d_0(T_0)/R_ref | 1 | 5.5e-07 | introduced |
| $\lambda_c$ | coupling constant sqrt2 W/(6 d_0) | 1 | 26.6 | introduced |
| $a_e$ | kinetic constant a_k - pi delta_a/4 = 0.5538925 | 1 | 0.554 | introduced |
| $\tau_\phi$ | relaxation time tau_S041/Q(s_bar) | $\mathrm{s}$ | 2.4e+05 | introduced |
| $T_0$ | run temperature temp0 (energy reference) | $\mathrm{K}$ | -73 | introduced |
| $h$ | mesh spacing (= h_vox for a nodal mask), 0.15 um | $\mathrm{m}$ | 1.5e-07 | introduced |
| $h_{vox}$ | spacing of the nodal pore_mask, set equal to h | $\mathrm{m}$ | 1.5e-07 | introduced |
| $x_{leak}$ | grain-leak root at m = 5.726 | 1 | 17.9 | introduced |
| $c_t$ | ice-slab shortening sqrt2 W ln(sqrt2 delta_a^{-3/2}) | $\mathrm{m}$ | 3.74e-06 | introduced |
| $\theta_{st}$ | wall tilt from a 0/1 mask staircase | 1 | 0.194 | introduced |
| $s$ | interface tilt lam_c U_i | 1 | 0.213 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; the temperature range ($-80$ to $0\,^\circ$C) and conditions of the brief.
- **A2.** A2: The S078 equation set is the model (fields $\psi_s,\phi,\rho_v,T$). $\psi_s$ is time independent ($\partial_t\psi_s=0$, S050 S1/S4), and $\phi$ is bounded to $[0,1]$ by the field bounds.
- **A3.** A3: The test-geometry lengths in the bound expressions are the S085 S12 values ($\ell_T=25$, $\ell_c=7$, $b_{min}=5$, $R_{min}=2.5\,\mu$m, $U_{i,max}=0.008025$, $\chi_c=2\times10^5$ m$^{-1}$). Tests may override them with -gen_.

## Derivation

### S1. Value rule at h = 0.15 um

The work order fixes square elements with $h=0.15\,\mu$m. The S048/S049/S085 value rules then give $W=h$, $\xi_g=c_\xi h$ and $\ell_s=\sqrt{2\delta_g/\kappa_{g,max}}$ with $\delta_g=h/2$. In the file these are the `choice` expressions in $h_{vox}$, and the elements-per-length numbers give the same spacing $h$ for all three.

$$
W=h=0.15\,\mu\mathrm m,\ \xi_g=0.712952h=0.1069\,\mu\mathrm m,\ \ell_s=\sqrt{h/\kappa_{g,max}}=0.6124\,\mu\mathrm m,\ m=\ell_s/\xi_g=5.726,\ 4\cdot602\cdot322=775{,}376
$$

*Uses:* given. *Operation:* substitute $h=0.15\,\mu$m into the S085 S3-S4 value rules. *Checked by:* `check_value_rule` in `scratch/check.py`: VALUE: W = 0.1500 um, xi_g = 0.1069 um, ell_s = 0.6124 um, m_sh = 5.7262, delta_g = 0.075 um ; mesh 600 x 320, unknowns 775376 (<= 800000: True) ; spacing choice/epl: 0.1500 um for all three

### S2. Laws from parameters.json

The work order replaces the cited laws with the parameters.json group user_selected_laws, with no citation. $T$ is in degrees C in the solver, so every law uses $T_K=T+T_{C0}$. The unit parameters $P_u$ and $T_u$ (1 Pa, 1 K) make the fit unit-clean.

$$
\rho_{vs}=\frac{m_wP_u}{k_BT_K}\exp\Big(\frac{k_{p0}}{T_K}+k_{p1}+k_{p2}T_K+k_{p3}T_K^2+k_{p4}T_K^3+k_{p5}\ln\frac{T_K}{T_u}\Big),\quad D_v=D_{wa0}\Big(\frac{T_K}{T_{wa0}}\Big)^{n_{wa}}
$$

*Uses:* given. *Operation:* write $P_{vs}$, $\rho_{vs}$, $D_v$ in $T_K$. *Checked by:* `check_laws` in `scratch/check.py`: LAWS: T=193.15 rho_vs=6.1531e-07 D_v=1.1632e-05 ; T=273.15 rho_vs=4.8498e-03 D_v=2.1780e-05 (S085: 6.1531e-07, 4.8498e-03, 1.1632e-05)

### S3. Storage rates with time-independent psi_s

The format has no $\partial_t$ operator, so I expand each storage by the chain rule in $\phi_t,\partial_t\rho_v,T_t$. $\psi_s$ has no time derivative and $P_m$ is fixed, so $\partial_t\psi_s=0$ and $w$ leaves the derivative (S050 S4). With the bounds $\phi\in[0,1]$ the clamp in $a_g$ is inactive, so $\partial_ta_g=-(1-\delta_a)\phi_t$ exactly.

$$
\partial_t[w(\rho_i\phi+a_g\rho_v)]=w\big(\rho_i\phi_t-(1-\delta_a)\phi_t\rho_v+a_g\partial_t\rho_v\big),\ \partial_t[C(T-T_0)]=w\phi_t(\rho_ic_i-C_g)(T-T_0)+CT_t
$$

*Uses:* given, A2. *Operation:* chain rule with $\partial_t\psi_s=0$. *Checked by:* `check_vs_s078` in `scratch/check.py`: S078: max relative difference of F0, F1x-z, model vs S078 transcription (chain rule taken by SymPy, psi_s_t = 0), 18 random states: rho_v 4.3e-16, T 2.1e-16

### S4. The four equations in F0 - div F1 form

I copy the S078 residuals with the normal-enhanced mobility, $a_e$ and the floored $G_{lim}$ unchanged. $F_1$ of the water and energy equations is the physical flux ($\psi\mathbf J$, $-k\nabla T+L_{sub}\psi\mathbf J$). $\max(\phi_t,0)$ is written $(\phi_t+|\phi_t|)/2$, so no Max mixes $\mathrm{s^{-1}}$ with a bare 0. The only change is a floor on $|\nabla\psi_s|$ in the wetting term, at $g_{fl}=\delta_a/W$. Without it the Jacobian is $0/0$ where $\nabla\psi_s=0$, for example everywhere when there are no grains.

$$
F_0^\phi=w\tau_\phi(\phi_t+G_{lim})+2\psi\phi(1-\phi)(1-2\phi)-30\psi\lambda_c\phi^2(1-\phi)^2U-\sqrt2W\cos\theta\,\phi(1-\phi)S_m'\sqrt{\max(|\nabla\psi_s|^2,g_{fl}^2)},\ \mathbf F_1^\phi=\psi W^2\nabla\phi
$$

*Uses:* S2, S3, given. *Operation:* term-by-term transcription of S078 S3/S12 into the format. *Checked by:* `check_vs_s078` in `scratch/check.py`: S078: max relative difference: psi_s 0.0e+00, phi 2.5e-10 (a_e = a_k - pi delta_a/4 = 0.55389245 against the rounded 0.5538925), rho_v 4.3e-16, T 2.1e-16

### S5. Helper identities and the cost of the floor

$S_m'$ is written as $m\min((2p)^{m-1},(2-2p)^{m-1})$. It must equal the derivative of the product-form $S_m$, and be 0 where the clamp holds. The floor changes the wetting term by at most $\sqrt2Wm g_{fl}/4$, and only where $|\nabla\psi_s|<g_{fl}$, which is a region of width about $g_{fl}\ell_s^2$.

$$
\Big|\Delta F_0^\phi\Big|\le\frac{\sqrt2\,W\,m\,g_{fl}}{4}=\frac{\sqrt2\,m\,\delta_a}{4}=2.0\times10^{-5}\ \text{on a width}\sim g_{fl}\ell_s^2=2.5\times10^{-11}\,\mathrm m
$$

*Uses:* S4. *Operation:* numerical differentiation; error bound. *Checked by:* `check_helpers` in `scratch/check.py`: HELPERS: max|dS_sh - numeric dS/dpsi_s| = 9.2e-10 ; max|product - sum form| = 5.6e-17 ; floor 66.7 m^-1, max change 2.0e-05, width 2.5e-11 m

### S6. Conservation of water and energy

Requirement 4.3 needs $R_e-L_{sub}R_m$ to be conduction plus the ice latent source, and both fluxes to integrate to zero on a periodic sample.

$$
R_e-L_{sub}R_m=-\partial_t[C(T-T_0)]+L_{sub}\rho_iw\phi_t+\nabla\cdot(k\nabla T)
$$

*Uses:* S3, S4. *Operation:* subtract $L_{sub}R_m$ from $R_e$; integrate $\partial_xF_1$ over one period. *Checked by:* `check_conservation` in `scratch/check.py`: CONSERV: F0 part difference = 0 ; F1 part = [0, 0, 0] ; periodic int d_x(psi J) = -5.0e-26 (scale 6.7e-08), int d_x F_E = -1.5e-12 (scale 9.3e+03)

### S7. Units of every term

Every term must have one unit per equation. All Max/Min arguments must have matching units, and exp, log, cos and sin must see dimensionless arguments.

$$
[F_0^{\psi_s}]=[F_0^\phi]=1,\ [F_0^{\rho_v}]=[\nabla\cdot\mathbf F_1^{\rho_v}]=\mathrm{kg\,m^{-3}s^{-1}},\ [F_0^T]=[\nabla\cdot\mathbf F_1^T]=\mathrm{W\,m^{-3}}
$$

*Uses:* S4. *Operation:* pint evaluation of every function and equation. *Checked by:* `check_units` in `scratch/check.py`: UNITS: function mismatches [] ; all four equations: terms same True, div F1 same True ; resolution bounds/choices: meter

### S8. Output contract, back maps, grain values

Forward maps (S078 S13): $f_i=w\phi$, $f_g=w(1-\phi)$, then $T$ and $\rho_v$. Back maps: $\psi_s=S_m^{-1}(p_w)$ with $p_w$ clamped to $[0,1]$, and $\phi=f_i/\max(f_i+f_g,\delta_w)$ clamped to $[0,1]$. Both are exact for consistent fractions and finite in grains. Grain values: $\phi=0$; $\rho_v$ and $T$ as given; $\psi_s$ by its own map.

$$
p_w=\min\Big(\max\Big(\frac{f_i+f_g-\delta_w}{1-\delta_w},0\Big),1\Big),\ \psi_s=\tfrac12(2\min(p_w,\tfrac12))^{1/m}+\tfrac12-\tfrac12(2-2\max(p_w,\tfrac12))^{1/m}
$$

*Uses:* S1, given. *Operation:* evaluate the maps and their round trip; evaluate them at $P_m=0$ with zero fractions. *Checked by:* `check_contract` in `scratch/check.py`: CONTRACT: round trip psi_s err 1.4e-13, phi err 1.1e-16 ; fractions in [0,1], sum <= 1 ; at pore_mask=0 with zero fractions all maps and grain values finite

### S9. Leak root at the new exponent

The $\xi_g$ leak bound needs the S049 S9 root at $m=5.726$. The same code reproduces S085's 17.9196 at $m=5.7713$.

$$
\frac{x}{m}\frac{2^{m-1}e^{-x/2}}{B_m}=0.01\ \Rightarrow\ x_{leak}(5.726)=17.857
$$

*Uses:* S1. *Operation:* Brent root of the S049 leak law. *Checked by:* `check_xleak` in `scratch/check.py`: XLEAK: m = 5.7262 -> x_leak = 17.8572 (file 17.8572) ; m=5.7713 -> 17.9196 (S085 17.9196)

### S10. Resolution bounds against the choices

The S048/S049/S085 bounds are written as expressions in the parameters, with the test lengths of S085 S12, and evaluated for $\theta$ from $20^\circ$ to $160^\circ$. $W$ and $\xi_g$ lie inside their bounds. As instructed, the failing staircase bound on $\ell_s$ is kept unchanged: it fails for a 0/1 mask and holds for an area-fraction mask.

$$
W\in[0.150,0.186]\,\mu\mathrm m,\ \xi_g\in[0.1069,0.125]\,\mu\mathrm m,\ \ell_s=0.612<h_{vox}(A_{st}/\epsilon_s)^{1/b_{st}}=7.63\,\mu\mathrm m\ (\text{fails, 0/1 mask})
$$

*Uses:* S1, S9. *Operation:* evaluate bounds and choice over the condition ranges. *Checked by:* `check_bounds` in `scratch/check.py`: BOUNDS: W in [0.1500, 0.1859] True ; xi_g in [0.1069, 0.1250] True ; ell_s: choice 0.6124 in [7.6347, 0.6124]: lo False hi True ; area-fraction mask lower bound 0.1069 um

### S11. Known limits at h = 0.15 um

These are the S078/S071 formulas, unchanged, evaluated at $W=0.15\,\mu$m with the parameters.json laws. No bound is adjusted.

$$
c_t=3.737\,\mu\mathrm m,\ \delta_a\le2.03\times10^{-5},\ r_{leak}=4.93\times10^{-3},\ \ell_{p,min}=6.82,\ 4.05\,\mu\mathrm m,\ \tfrac{\xi_g}{2b_i}=1.07\%,\ s_{max}=0.213
$$

*Uses:* S1, S2. *Operation:* substitute $W$, $\xi_g$ into S078 S9, S071 S15, S085 S9. *Checked by:* `check_limits` in `scratch/check.py`: LIMITS: c_t = 3.7369 um ; delta_a upper bound = 2.0300e-05 (1e-5 meets: True) ; leak ratio = 4.9261e-03 ; thinnest ice 6.819 um (1e-4), 4.048 um (1e-3) ; loss 1.0694% ; tilt 193 K a=1e-3: s = 0.2132

### S12. Test-geometry minimums

The work order asks me to state S085's figures. Recomputed at $h=0.15\,\mu$m they shift slightly, and I report both.

$$
\ell_T\ge20.2/16.1\,\mu\mathrm m\ (\text{S085: }19.9/15.8),\ \ell_c\ge5.24\,\mu\mathrm m\ (5.16),\ d_0/\xi_g=0.88\text{--}1.24\%\ (0.89\text{--}1.26\%),\ \theta_{st}=11.1^\circ
$$

*Uses:* S1. *Operation:* evaluate the S048/S049 entries at $W$, $\xi_g$, $\ell_s$. *Checked by:* `check_test_minimums` in `scratch/check.py`: TESTMIN: ell_T >= 19.94 (heat W), 20.17 (GT W), 16.06 um (xi_g) ; ell_c >= 5.088 (foot), 5.238 um (Yu) ; d0/xi_g = 0.880%..1.244% ; staircase 11.12 deg

### S13. Names, format, reserved words

Every expression may use only declared names. No reserved name or bare e may be declared, and Max, Min and Abs may not be declared. jsonschema is not installed, so I check the structure by hand against the schema file.

$$
\text{undeclared}=\varnothing,\ \text{reserved}=\varnothing
$$

*Uses:* S4, S8, S10. *Operation:* parse every expression. *Checked by:* `check_names` in `scratch/check.py`: NAMES: undeclared [] ; reserved names declared [] ; manual structural check errors: [] ; 4 fields, 38 functions, 67 params

## Result

$$
R_{\psi_s}=\psi_s-P_m-\nabla\cdot(\ell_s^2\nabla\psi_s),\ R_\phi=w\tau_\phi(\partial_t\phi+G_{lim})-\nabla\cdot(\psi W^2\nabla\phi)+\psi f'-30\psi\lambda_c\phi^2(1-\phi)^2U-\sqrt2W\cos\theta\,\phi(1-\phi)|\nabla\psi|,\ R_m=-w\partial_t(\rho_i\phi+a_g\rho_v)-\nabla\cdot(\psi\mathbf J),\ R_e=-\partial_t[C(T-T_0)]-L_{sub}w\partial_t(a_g\rho_v)-\nabla\cdot(-k\nabla T+L_{sub}\psi\mathbf J)
$$

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| $w\,\partial_t$ terms from $\partial_t\psi_s$ in the storages | $\psi_s$ has no time derivative in its equation and $P_m$ is fixed, so $\partial_t\psi_s=0$ exactly. Keeping the term would turn a wrong $\psi_s$ guess at the first step into a spurious change of $\phi$. |
| Floor of $\|\nabla\psi_s\|$ at $\delta_a/W$ in the wetting term | It changes the term by at most $2\times10^{-5}$, and only on a width of about $2.5\times10^{-11}$ m around critical points of $\psi_s$. It keeps the Jacobian finite. |
| $a_e$ written as $a_k-\pi\delta_a/4=0.55389245$ instead of 0.5538925 | The relative difference is $8\times10^{-8}$ in $a_e$, or $2.5\times10^{-10}$ in $F_0^\phi$. |

## Questions

- {'to': 'foreman', 'text': 'S082 was not in my inputs. I rebuilt its notes in the model description: (1) restart: psi_s is recomputed from pore_mask; (2) the phi Newton tolerance must be well below delta_a, for example 1e-7; (3) the G_lim floor; (4) rho_v in [0, rho_i]. Please check them against S082.'}
- {'to': 'foreman', 'text': 'The staircase lower bound on ell_s fails for a 0/1 mask, and I did not adjust it. The choice is 0.612 um; the bound h_vox (A_st/eps_s)^(1/b_st) is 7.63 um, a tilt of 11.1 deg. The bound holds with an area-fraction mask (h_vox -> 0). If the file validator requires the choice to lie inside the bounds, model.json will fail on this entry.'}
- {'to': 'foreman', 'text': 'Changes from S078: (a) \|grad psi_s\| has a floor at delta_a/W in the wetting term, so the Jacobian stays finite (effect at most 2e-5); (b) the storages drop d_t psi_s, which is exactly 0; (c) Max(phi_t, 0) is written (phi_t + Abs(phi_t))/2. psi_s and T have no bounds. psi_s may overshoot [0, 1] discretely (S050 S7), and a T_m bound would reject the 0 C end of the range. Please confirm.'}
- {'to': 'foreman', 'text': 'At h = 0.15 um the test minimums are ell_T >= 20.2/16.1 um, ell_c >= 5.24 um and d_0/xi_g = 0.88-1.24%. The figures S085 gave at h_b (19.9/15.8 um, 5.16 um, 0.89-1.26%) are also stated in the file. The resolution bounds use the S085 S12 test lengths as parameter values. The tests should override them for each test.'}

