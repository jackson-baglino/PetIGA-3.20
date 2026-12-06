# 20261125-201254_S106_model

Run `20261128-091647_20261125-201254_S106_model` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Rewrite model.json as in S105 (which failed only the round trip and the w_dot check), with two changes. 1 (round trip, error 1.0): the harness varies the field states but holds pore_mask fixed. Suspect: psi_b computes psi_s from pore_mask, so it cannot recover a random psi_s. Recover psi_s from the contract ice and gas fractions instead. No map may use pore_mask where its inverse does not. Check phi_b, T_b and rho_vb the same way. Keep the grain_values and finite maps at pore_mask 0, 1e-12, 1e-6 and 1e-3. 2 (w_dot): every function that depends on W, xi_g or ell_s must have the name it has in the input derive step that defines it. Rename w_dot to that name, or inline its expression. Add no new such function. Keep everything else from S105: fields psi_s, phi, rho_v and T_K (none named T); contract temperature in deg C, T_off sourced to S087; laws, lengths, bounds, elements_per_length = 1, h = 0.15 um, 600 x 320; sourced params; P_vs with its 1 Pa and 1 K params; bounds psi_s, phi in [0,1], rho_v in [0, rho_i]; all notes. Before returning, run 20 random states both ways with pore_mask fixed and temperature in deg C. Error below 1e-10 per quantity. Check units. No bare 'e', no reserved names.  Your inputs are in inputs/: goal.md (the goal brief; section 7 defines the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads), model_example.json (a small valid example of the format only: heat conduction in one uniform material, with made-up properties), the chosen approach (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the grain geometry as the aux field pore_mask, the parameters, helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field.  Parameters: a number from parameters.json is a param whose value equals it; a number fixed by a derivation step is a param with its value and "source": "<derive step id>" (that step must be given as input and contain the number); a number from the literature is a param with its value and "source": "<read step id>:<claim id>" of a quote-checked claim whose quote contains that number (a power-of-ten unit conversion is allowed); the run temperature is read with "from": "temp0" (in degrees C); alpha_c and the contact angle theta (in radians) are params with "condition"; a numerical length is a param with "resolution": its derived bounds and its value rule as expressions in the params, its mesh rule (elements across one such length) and the derivation steps they come from. Only integers and simple fractions may appear bare; pi is available by name. Conditions and resolution lengths have no value in the file: the solver sets them for each simulation.  pore_mask is the gridded grain geometry (1 in the pore space, 0 in a grain), sampled at the mesh nodes; how the model uses it is yours. ice_fraction and gas_fraction are the local volume fractions of ice and gas, each between 0 and 1 with ice_fraction + gas_fraction <= 1 (the rest is grain); for a model with sharp interfaces they are 0 or 1. Inside a grain a field may have no meaning and a map may be 0/0 there: give such a field a 'grain_value' (its value where pore_mask = 0), which from_contract uses there and nowhere else; every contract map must give finite values where pore_mask = 0. Temperatures in the solver are in degrees C. Write each conserved quantity's equation per unit volume so that its F1 is the physical flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $\psi_s$ | field: smoothed pore indicator, solution of psi_s - div(ell_s^2 grad psi_s) = pore_mask | 1 | 1 | introduced |
| $\phi$ | field: ice phase field (1 ice, 0 gas, 0 in grains) | 1 | 0.5 | introduced |
| $\rho_v$ | field: vapor density per unit gas volume | $\mathrm{kg\,m^{-3}}$ | 1e-06 | introduced |
| $T_K$ | field: temperature in kelvin | $\mathrm{K}$ | 200 | introduced |
| $P_m$ | aux field: grain geometry, 1 in pore, 0 in grain | 1 | 1 | introduced |
| $T_{off}$ | Celsius offset 273.15 K (S087 T_hi) | $\mathrm{K}$ | 273 | introduced |
| $T_C$ | contract temperature T_K - T_off (Celsius value) | $\mathrm{K}$ | -73 | introduced |
| $T_0$ | function T_0 = temp0 + T_off: run temperature in K | $\mathrm{K}$ | 200 | introduced |
| $S_m$ | function S_sh(psi_s): sharpened wall indicator, product form with exponent m_sh = ell_s/xi_g | 1 | 1 | introduced |
| $m$ | function m_sh = ell_s/xi_g, sharpening exponent | 1 | 4.08 | introduced |
| $S_m'$ | function dS_sh: dS_m/dpsi_s | 1 | 1 | introduced |
| $\phi_c$ | phi clamped to [0,1] (inlined in to_contract) | 1 | 0.5 | introduced |
| $f_i$ | contract ice volume fraction (ice_fraction) | 1 | 0.4 | introduced |
| $f_g$ | contract gas volume fraction (gas_fraction) | 1 | 0.3 | introduced |
| $p_c$ | pore fraction recovered from the contract, f_i + f_g clamped to [0,1] | 1 | 1 | introduced |
| $p_{fl}$ | denominator floor of the phi back map, 1e-30 (S103) | 1 | 1e-30 | introduced |
| $w$ | function w_wt: storage weight delta_w + (1 - delta_w) S_m | 1 | 1 | introduced |
| $a_g$ | function a_g: floored gas factor delta_a + (1 - delta_a) clamp(1 - phi) | 1 | 0.5 | introduced |
| $N$ | function N_pr: \|grad phi\|^2 + (delta_a/W)^2 | $\mathrm{m^{-2}}$ | 3e+13 | introduced |
| $G_n$ | function G_n: grad phi . grad(rho_v T_K)/N | $\mathrm{K\,kg\,m^{-3}}$ | 2e-09 | introduced |
| $\mathbf J$ | functions J_x, J_y, J_z: water flux per gas-weighted area; physical flux S_m J | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $D_v(T_K)$ | function D_v: vapor diffusivity D_wa0 (T_K/T_wa0)^n_wa | $\mathrm{m^{2}\,s^{-1}}$ | 1.16e-05 | introduced |
| $\rho_{vs}(T_K)$ | function rho_vs = m_w P_vs/(k_B T_K) | $\mathrm{kg\,m^{-3}}$ | 6.15e-07 | introduced |
| $P_{vs}(T_K)$ | function P_vs: saturation vapor pressure, parameters.json fit with its 1 Pa and 1 K params | $\mathrm{Pa}$ | 0.0357 | introduced |
| $d_0(T_K)$ | function d_0: capillary length | $\mathrm{m}$ | 1.33e-09 | introduced |
| $k$ | function k_v: conductivity | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.2 | introduced |
| $C$ | function C_v: volumetric heat capacity | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1e+06 | introduced |
| $C_g$ | function C_g: pore-air volumetric heat capacity at T_0 | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.84e+03 | introduced |
| $\tau_\phi$ | function tau_phi = tau_S041/Q_s | $\mathrm{s}$ | 2.4e+05 | introduced |
| $G_{lim}$ | function G_lim: growth limiter with floored denominator | $\mathrm{s^{-1}}$ | 0 | introduced |
| $\lambda_c$ | function lam_c = sqrt2 W/(6 d_0) | 1 | 26 | introduced |
| $U$ | function U_s = rho_v/rho_vs - 1 | 1 | 0.001 | introduced |
| $c_g$ | param c_g = 30 (S087) | 1 | 30 | introduced |
| $F_{wet}$ | function F_wet: wetting term sqrt2 W cos(theta) phi (1 - phi) gpsi_n | 1 | 0.01 | introduced |
| $\dot w$ | function w_dt (S091 name, replaces w_dot): (1 - delta_w) dS_sh psi_s_t | $\mathrm{s^{-1}}$ | 0 | introduced |
| $H_g$ | derivative of the a_g clamp (S091); equal to 1 on the bounded set and inlined | 1 | 1 | introduced |
| $\dot m$ | function dm_dt: time derivative of the stored water | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 0.001 | introduced |
| $\dot C_t$ | function dC_dt: time derivative of the sensible heat | $\mathrm{W\,m^{-3}}$ | 1e+03 | introduced |
| $\dot e$ | function de_dt: time derivative of the stored energy | $\mathrm{W\,m^{-3}}$ | 1e+03 | introduced |
| $m_t$ | stored water w(rho_i phi + a_g rho_v) (checks only) | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $e_t$ | stored energy C(T_K - T_0) + L_sub w a_g rho_v (checks only) | $\mathrm{J\,m^{-3}}$ | 1e+03 | introduced |
| $W$ | resolution length: ice-gas interface width, choice h_m | $\mathrm{m}$ | 1.5e-07 | introduced |
| $\xi_g$ | resolution length: width of S_m, choice h_m | $\mathrm{m}$ | 1.5e-07 | introduced |
| $\ell_s$ | resolution length: smoothing length, choice sqrt(h_m/kappa_gmax) | $\mathrm{m}$ | 6.12e-07 | introduced |
| $h$ | mesh spacing 0.15 um (600 x 320) | $\mathrm{m}$ | 1.5e-07 | introduced |
| $\kappa_{g,max}$ | largest grain curvature 4e5 m^-1 (S091) | $\mathrm{m^{-1}}$ | 4e+05 | introduced |
| $\psi_{gr}$ | grain_value of psi_s (0) | 1 | 0 | introduced |
| $\phi_{gr}$ | grain_value of phi (0) | 1 | 0 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from $-80$ to $0\,^\circ$C, with differences of order 1 K (given).
- **A2.** A2: The field bounds keep $\phi\in[0,1]$ and $\psi_s\in[0,1]$, so the $a_g$ clamp is inactive and $H_g=1$ almost everywhere in time (S091 S3, S7).
- **A3.** A3: to_contract and from_contract may use only fields, aux, params and the contract quantities, not functions (schema text). So $S_m$, $m$ and $\phi_c$ are written out in the maps.
- **A4.** A4: The model is rebuilt from S078, S085, S087, S091 and S103, because S105's model.json was not among the inputs.

## Derivation

### S1. Forward contract maps without pore_mask

The contract fractions are written from the field $\psi_s$ through $S_m(\psi_s)$, the S103 product form with $m=\ell_s/\xi_g$, and not from $P_m$. The harness holds $P_m$ fixed while it varies the fields, so the maps must depend only on the fields. Since to_contract may use only fields, aux and params, $S_m$ and the clamp $\phi_c$ are written out in full.

$$
f_i=S_m(\psi_s)\,\phi_c,\quad f_g=S_m(\psi_s)(1-\phi_c),\quad \phi_c=\min(\max(\phi,0),1),\quad T_C=T_K-T_{off},\quad \rho_{v,c}=\rho_v
$$

*Uses:* given. *Operation:* substitute S103 S2-S4 with $S_m$ and $\phi_c$ written out. *Checked by:* `check_roundtrip` in `scratch/check.py`: ROUNDTRIP: ... pore_mask in any map: False

### S2. Back maps from the contract fractions

By S1, $f_i+f_g=S_m(\psi_s)$. So $\psi_s$ is recovered by inverting $S_m$ on the clamped sum of the contract fractions, with exponent $1/m=\xi_g/\ell_s$, and $\phi$ from the ice share. Neither map uses $P_m$, so each inverts its forward map whatever $P_m$ is. $T_K$ and $\rho_v$ invert directly.

$$
\psi_s=\tfrac12\big(2\min(p_c,\tfrac12)\big)^{\xi_g/\ell_s}+\tfrac12-\tfrac12\big(2-2\max(p_c,\tfrac12)\big)^{\xi_g/\ell_s},\ p_c=\min(\max(f_i+f_g,0),1),\ \phi=\min\Big(\max\Big(\frac{f_i}{\max(f_i+f_g,p_{fl})},0\Big),1\Big),\ T_K=T_C+T_{off}
$$

*Uses:* S1. *Operation:* invert S1 branch by branch (S103 S5-S8); write out $p_c$. *Checked by:* `check_roundtrip` in `scratch/check.py`: ROUNDTRIP: 20 states, pore_mask fixed, T in deg C ; fields->contract->fields max rel err {'psi_s': '1.7e-15', 'phi': '1.7e-16', 'rho_v': '0.0e+00', 'T_K': '0.0e+00'} ; contract->fields->contract max err (fractions abs, T and rho_v rel) {'ice_fraction': '2.2e-16', 'gas_fraction': '1.7e-16', 'T': '1.4e-14', 'rho_v': '0.0e+00'} ; non-finite []

### S3. Grain values and finiteness at the grain edge

At pore fraction 0, the back maps of S2 give $\psi_s=0$ and $\phi=0$. These are kept as the grain values (S103 S9). Every map is finite at $P_m=0,10^{-12},10^{-6},10^{-3}$ for ice shares $0,\tfrac12,1$.

$$
\psi_{gr}=0,\quad \phi_{gr}=0
$$

*Uses:* S2, given. *Operation:* evaluate S2 at $f_i=f_g=0$ and at the small pore fractions. *Checked by:* `check_roundtrip` in `scratch/check.py`: ROUNDTRIP: ... grain-edge non-finite []

### S4. Water flux

The flux of S078 S2 is written with the derivation's names $N$, $G_n$, $J_x$, $J_y$, $J_z$. The kelvin field $T_K$ takes the place of $T$, so $\partial_i(\rho_vT_K)=T_K\partial_i\rho_v+\rho_v\partial_iT_K$.

$$
J_i=-\frac{D_v(T_K)}{T_K}\Big[a_g\partial_i(\rho_vT_K)+(1-a_g)\partial_i\phi\,G_n\Big],\quad G_n=\frac{\nabla\phi\cdot\nabla(\rho_vT_K)}{N}
$$

*Uses:* given. *Operation:* substitute S078 S2 with the product rule on $\rho_vT_K$. *Checked by:* `check_equations` in `scratch/check.py`: EQUATIONS: J - S078 S2 = [0, 0, 0] ; tau_S041 - S078 = 0 ; lam_c - S087 = 0

### S5. Phase-field equation

$R_\phi$ of S078 S12 is split into $F_0$ (relaxation, double well, coupling, wetting) and $F_1=W^2S_m\nabla\phi$. The coupling uses $c_g=30$ (S087 S2), and the wetting term uses $|\nabla\psi|_n$ (S087 S10).

$$
F_0=w\tau_\phi(\partial_t\phi+G_{lim})+2S_m\phi(1-\phi)(1-2\phi)-c_gS_m\lambda_c\phi^2(1-\phi)^2U-F_{wet},\quad F_1=W^2S_m\nabla\phi
$$

*Uses:* given. *Operation:* split S078 S12 into $F_0-\nabla\cdot F_1$. *Checked by:* `check_equations` in `scratch/check.py`: EQUATIONS: R_phi F0 - S078 S12 = 0 ; F1_phi - W^2 S_sh dphi = 0

### S6. Stored-water derivative with H_g = 1

$F_0$ may contain only field rates, so the storage derivative uses the chain-rule form of S091 S4. The weight rate keeps the S091 name, w_dt. The bounds keep $\phi\in[0,1]$, where the $a_g$ clamp returns $1-\phi$. So $H_g=1$, except at $\phi=0,1$, where $\partial_t\phi=0$ almost everywhere (S091 S7). This replaces the Abs-ratio form, which is $0/0$ in grains.

$$
\dot m=\dot w(\rho_i\phi+a_g\rho_v)+w\big(\rho_i\partial_t\phi-(1-\delta_a)\rho_v\partial_t\phi+a_g\partial_t\rho_v\big),\quad \dot w=(1-\delta_w)S_m'\partial_t\psi_s
$$

*Uses:* given, A2. *Operation:* product rule on $m_t$ (S091 S4) with $H_g=1$. *Checked by:* `check_storage` in `scratch/check.py`: STORAGE: symbolic dm_dt - d_t[w(rho_i phi + a_g rho_v)] = 0 ; numeric dm 3.0e-16

### S7. Stored-energy derivative

As in S6, this is S091 S5-S6 with $H_g=1$. $T_0=\mathrm{temp0}+T_{off}$, and $C_g$ is evaluated at $T_0$, so neither depends on time. The numeric check uses random interior states with $\partial_t\psi_s\neq0$, so the $\dot w$ terms are tested too. The residual of $\dot e-L_{sub}\dot m$, $1.3\times10^{-11}$, is the round-off left when the large terms $L_{sub}\rho_i\partial_t\phi$ cancel.

$$
\dot e=C\partial_tT_K+(T_K-T_0)\big[w(\rho_ic_i-C_g)\partial_t\phi+(\rho_ic_i\phi+C_g(1-\phi)-\rho_rc_r)\dot w\big]+L_{sub}\big[\dot wa_g\rho_v-w(1-\delta_a)\rho_v\partial_t\phi+wa_g\partial_t\rho_v\big]
$$

*Uses:* given, S6. *Operation:* product rule on $C(T_K-T_0)+L_{sub}wa_g\rho_v$ (S091 S5, S6). *Checked by:* `check_storage` in `scratch/check.py`: STORAGE: numeric max |residual|/|term| over 30 interior states with psi_s_t != 0: {'dm': '3.0e-16', 'de': '3.3e-15', 'de-Ldm': '1.3e-11'}

### S8. Conservation equations with F1 the physical flux

$R_m$ and $R_e$ of S078 S3 are already in the form $F_0-\nabla\cdot F_1$. Taking $F_0=-\dot m$ and $F_0=-\dot e$ makes each $F_1$ the physical flux, as section 7 requires.

$$
R_m=-\dot m-\nabla\cdot(S_m\mathbf J),\qquad R_e=-\dot e-\nabla\cdot(-k\nabla T_K+L_{sub}S_m\mathbf J)
$$

*Uses:* S4, S6, S7. *Operation:* identify $F_0$ and $F_1$ in S078 S3. *Checked by:* `check_equations` in `scratch/check.py`: EQUATIONS: F1_m - S_sh J = [0, 0, 0] ; F1_e - (-k dT + L F1_m) = [0, 0, 0] ; F0_m + dm_dt = 0 ; F0_e + de_dt = 0

### S9. Smoothing equation

The $\psi_s$ equation of S078 is the only place where $P_m$ enters the model.

$$
F_0=\psi_s-P_m,\qquad F_1=\ell_s^2\nabla\psi_s
$$

*Uses:* given. *Operation:* identify $F_0$ and $F_1$. *Checked by:* `check_equations` in `scratch/check.py`: EQUATIONS: F0_psi - (psi_s - P_m) = 0

### S10. Function names

22 functions depend on $W$, $\xi_g$ or $\ell_s$. Each one has the name its input derivation step uses: w_dt (S091) replaces w_dot, and no new such function is added. The contract maps use no functions; they are written out in full.

$$
\{S_m,S_m',|\nabla\psi|_n,F_{wet},w,N,G_n,J_{x,y,z},k,C,\lambda_c,\tau^{S041}_\phi,\bar s,Q_s,\tau_\phi,G_{lim},\dot w,\dot m,\dot C_t,\dot e,m\}\subset\text{input names}
$$

*Uses:* S1, S2, S6. *Operation:* compare each name with the symbol lists of S078, S085, S087, S091, S103. *Checked by:* `check_fnames` in `scratch/check.py`: FNAMES: depending on W/xi_g/ell_s: 22 ; without a defining input step: [] ; w_dot present: False ; w_dt defined in: ['S091'] ; other functions not named in an input step: []

### S11. Parameters and resolution lengths

Values from parameters.json are copied exactly. Each derived number carries the id of an input step that contains it, and the 1 Pa and 1 K of $P_{vs}$ are params. The three resolution lengths have elements_per_length 1 on the $600\times320$, $h=0.15\,\mu$m mesh, and each choice lies inside its bounds for $\theta\in[20^\circ,160^\circ]$.

$$
W=\xi_g=h\in[h,\,0.1859\,\mu\mathrm m]\ \text{and}\ [h,\,0.1665\,\mu\mathrm m],\qquad \ell_s=\sqrt{h/\kappa_{g,max}}=0.6124\,\mu\mathrm m\in[h,\,0.6124\,\mu\mathrm m]
$$

*Uses:* given. *Operation:* compare with parameters.json and the input steps; evaluate the bounds over the condition ranges. *Checked by:* `check_resolution` in `scratch/check.py`: PARAMS: parameters.json mismatches [] ; sourced numbers not found in their step [] ; RESOLUTION: choice inside bounds for theta 20-160 deg, all T and alpha_c: True ; W [0.1500, 0.1859, 0.1500] xi_g [0.1500, 0.1665, 0.1500] ell_s [0.1500, 0.6124, 0.6124] um ; elements_per_length [1, 1, 1]

### S12. Units

pint evaluates each term of every function, equation, contract map, bound and test range. The check found a real problem: a bare $1/20$ in the $T_K$ test range had no unit. It is now $T_{off}/5000$, about 0.055 K, the same range S103 used.

$$
[R_m]=\mathrm{kg\,m^{-3}s^{-1}},\ [R_e]=\mathrm{W\,m^{-3}},\ [R_\phi]=[R_{\psi_s}]=1,\ [T_C]=\mathrm K
$$

*Uses:* S4, S5, S8, S9, S1, S2. *Operation:* pint evaluation of each additive term. *Checked by:* `check_units` in `scratch/check.py`: UNITS: problems [] ; psi_s: ['dimensionless'] ; phi: ['dimensionless'] ; rho_v: ['kilogram / meter ** 3 / second'] ; T_K: ['kilogram / meter / second ** 3'] ; to T: kelvin

### S13. Test ranges, guards and names

At 4000 random test states, no clamp or floor is active and every term is finite. Every test range lies strictly inside its bounds. There is no bare e, no reserved name and no field named T.

$$
|\lambda_cU|<s_{cap},\quad \epsilon_v\rho_{vs}<\max(\rho_v,\rho_{fl}),\quad \rho_v>\rho_{fl}
$$

*Uses:* S11, S12. *Operation:* numerical evaluation at random test states; token scan. *Checked by:* `check_ranges` in `scratch/check.py`: RANGES: 4000 random test states ; guards active [] ; non-finite states 0 ; test_range not strictly inside bounds [] ; NAMES: undeclared/ordering [] ; non-integer bare numbers [] ; bare e [] ; reserved [] ; T not a field True

## Result

$$
\text{model.json: } R_{\psi_s}=\psi_s-P_m-\nabla\cdot(\ell_s^2\nabla\psi_s),\ R_\phi=w\tau_\phi(\partial_t\phi+G_{lim})+2S_m\phi(1-\phi)(1-2\phi)-c_gS_m\lambda_c\phi^2(1-\phi)^2U-F_{wet}-\nabla\cdot(W^2S_m\nabla\phi),\ R_m=-\dot m-\nabla\cdot(S_m\mathbf J),\ R_e=-\dot e-\nabla\cdot(-k\nabla T_K+L_{sub}S_m\mathbf J);\ f_i=S_m\phi_c,\ f_g=S_m(1-\phi_c),\ T_C=T_K-T_{off};\ \psi_s=S_m^{-1}(f_i+f_g),\ \phi=\frac{f_i}{\max(f_i+f_g,p_{fl})}
$$

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Value of $H_g$ at $\phi=0$ and $\phi=1$ | $\partial_t\phi=0$ almost everywhere on those level sets (S091 S7), so the value never enters the storage derivatives, and conservation is unaffected. |
| Gap between contract water and stored water | It is at most $\delta_w\rho_i+\delta_a\rho_v$ per unit volume, about $10^{-6}$ of the ice mass (S103 S12). This is stated in the model description. |
| Undershoot of $\rho_v$ below zero allowed by the $G_{lim}$ floor | Estimated at most $9.6\times10^{-6}\rho_{vs}$ (S078 S11). Kept as in the derivation and stated in the notes. |

## Questions

- {'to': 'foreman', 'text': "S105's model.json was not among my inputs, so I rebuilt the file from S078, S085, S087, S091 and S103 and kept every rule in the work order. Please compare it with S105 for anything S105 had that the work order does not list. The model name, the descriptions and the order of the params may differ."}
- {'to': 'foreman', 'text': 'The xi_g bounds include only the bounds that hold at xi_g = h: lower Max(h, the angle bound) and upper Min(heat, leak). Three are left out. The Yu angle-trend and grain-curvature bounds fail at xi_g = h (S087 S14) and are treated as minimum test geometries. The foot bound divides by \|cos(theta)\|, so it is infinite at 90 degrees. Should these be added in a guarded form?'}
- {'to': 'foreman', 'text': "H_g (S091) is inlined as 1 in dm_dt and de_dt. The bounds keep phi in [0,1], where this is exact almost everywhere. The Abs-ratio form would be 0/0 at phi = 0 in grains. Please confirm this settles S091's question about H_g."}
- {'to': 'foreman', 'text': 'I changed the T_K test range from +-1/20 to +-T_off/5000 (about 0.055 K). The bare 1/20 carried no unit and failed the pint check.'}

