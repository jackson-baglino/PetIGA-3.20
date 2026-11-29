# 20261125-201254_S105_model

Run `20261128-090634_20261125-201254_S105_model` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Rewrite model.json as S104 did (it passed every check except the contract round trip, error 1.0), with one change: the temperature convention, per the answer to S104.Q3. THE CHANGE: the schema treats a field named T as degrees C. Rename the kelvin temperature unknown to T_K everywhere (laws, storage, fluxes, bounds, test_range). Name no field T. Write the contract temperature map (T_K to deg C) and its back map (deg C to T_K) as exact inverses, with T_off = 273.15 K sourced to S087 via T_hi. The harness passes the temperature in deg C (e.g. -20.0). Read model_format.schema.json and model_example.json for other reserved field names and contract conventions (map direction, output names, units) and follow them exactly. Keep the rest of S104: fields psi_s, phi, rho_v; the S103 maps for ice, gas and vapor with grain_values; S_m(psi_s) as the pore fraction; no rho_v clip; laws, resolution lengths, bounds, mesh (h = 0.15 um, 600 x 320); h_m sourced; the named param for the 30 in g_tl; P_vs with its 1 Pa and 1 K params; rho_vs defined once; bounds psi_s, phi in [0,1], rho_v >= 0; the S102.Q3/S103.Q3 notes. Drop unused params. Before returning, check: a 20-state round trip per contract quantity, driven as the schema describes (temperature in deg C), error below 1e-10; finite maps at pore_mask 0, 1e-12, 1e-6, 1e-3; units. No reserved names, no bare 'e'.  Your inputs are in inputs/: goal.md (the goal brief; section 7 defines the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads), model_example.json (a small valid example of the format only: heat conduction in one uniform material, with made-up properties), the chosen approach (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the grain geometry as the aux field pore_mask, the parameters, helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field.  Parameters: a number from parameters.json is a param whose value equals it; a number fixed by a derivation step is a param with its value and "source": "<derive step id>" (that step must be given as input and contain the number); a number from the literature is a param with its value and "source": "<read step id>:<claim id>" of a quote-checked claim whose quote contains that number (a power-of-ten unit conversion is allowed); the run temperature is read with "from": "temp0" (in degrees C); alpha_c and the contact angle theta (in radians) are params with "condition"; a numerical length is a param with "resolution": its derived bounds and its value rule as expressions in the params, its mesh rule (elements across one such length) and the derivation steps they come from. Only integers and simple fractions may appear bare; pi is available by name. Conditions and resolution lengths have no value in the file: the solver sets them for each simulation.  pore_mask is the gridded grain geometry (1 in the pore space, 0 in a grain), sampled at the mesh nodes; how the model uses it is yours. ice_fraction and gas_fraction are the local volume fractions of ice and gas, each between 0 and 1 with ice_fraction + gas_fraction <= 1 (the rest is grain); for a model with sharp interfaces they are 0 or 1. Inside a grain a field may have no meaning and a map may be 0/0 there: give such a field a 'grain_value' (its value where pore_mask = 0), which from_contract uses there and nowhere else; every contract map must give finite values where pore_mask = 0. Temperatures in the solver are in degrees C. Write each conserved quantity's equation per unit volume so that its F1 is the physical flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $T_K$ | field T_K(x,y,z,t): temperature in kelvin (the S078 field T, renamed so that no field is named T) | $\mathrm{K}$ | 200 | introduced |
| $T_C$ | contract temperature in degrees C, the quantity the harness passes as T | $\mathrm{K}$ | -73 | introduced |
| $T_{off}$ | Celsius offset 273.15 K, equal to T_hi of S087 | $\mathrm{K}$ | 273 | introduced |
| $T_{run}$ | run temperature in kelvin, temp0 + T_off; the energy reference T_0 of S078 | $\mathrm{K}$ | 200 | introduced |
| $T_{C,0}$ | run temperature supplied by the solver, in degrees C | $\mathrm{K}$ | -73 | introduced |
| $\Delta T_s$ | largest temperature difference in one simulation, 1 K; used only in the T_K test_range | $\mathrm{K}$ | 1 | introduced |
| $\psi_s$ | field: smoothed pore indicator | 1 | 1 | introduced |
| $\phi$ | field: ice phase field | 1 | 0.5 | introduced |
| $\rho_v$ | field: vapor density per unit gas volume | $\mathrm{kg\,m^{-3}}$ | 1e-06 | introduced |
| $P_m$ | aux field: grain geometry, 1 in pore, 0 in grain | 1 | 1 | introduced |
| $S_m(\psi_s)$ | sharpened wall indicator, used as the pore fraction | 1 | 1 | introduced |
| $m$ | sharpening exponent ell_s/xi_g | 1 | 4.08 | introduced |
| $w$ | storage weight delta_w + (1 - delta_w) S_m | 1 | 1 | introduced |
| $\dot w$ | time derivative of w, (1 - delta_w) S_m' d_t psi_s | $\mathrm{s^{-1}}$ | 0 | introduced |
| $a_g$ | floored gas factor | 1 | 0.5 | introduced |
| $\mathbf J$ | water flux per gas-weighted area (components J_x, J_y, J_z) | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $k$ | conductivity | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.2 | introduced |
| $C$ | volumetric heat capacity | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1e+06 | introduced |
| $C_g$ | volumetric heat capacity of the pore air at T_run | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.84e+03 | introduced |
| $\tau_\phi$ | phase-field relaxation time | $\mathrm{s}$ | 2.4e+05 | introduced |
| $\lambda_c$ | coupling constant sqrt2 W/(6 d_0) | 1 | 26 | introduced |
| $U$ | supersaturation rho_v/rho_vs - 1 | 1 | 0.005 | introduced |
| $G_{lim}$ | growth limiter | $\mathrm{s^{-1}}$ | 0 | introduced |
| $F_{wet}$ | wetting term of the phase-field equation | 1 | 0.01 | introduced |
| $c_g$ | coefficient 30 of g'(phi) | 1 | 30 | introduced |
| $\dot m$ | time derivative of the stored water w(rho_i phi + a_g rho_v) | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 0.001 | introduced |
| $\dot e$ | time derivative of the stored energy C(T_K - T_run) + L_sub w a_g rho_v | $\mathrm{W\,m^{-3}}$ | 1e+03 | introduced |
| $\dot C_t$ | time derivative of the sensible heat C(T_K - T_run) | $\mathrm{W\,m^{-3}}$ | 1e+03 | introduced |
| $P_{vs}(T_K)$ | saturation vapor pressure over ice (parameters.json law) | $\mathrm{Pa}$ | 0.16 | introduced |
| $\rho_{vs}(T_K)$ | saturation vapor density m_w P_vs/(k_B T_K) | $\mathrm{kg\,m^{-3}}$ | 1.6e-06 | introduced |
| $D_v(T_K)$ | vapor diffusivity in air | $\mathrm{m^{2}\,s^{-1}}$ | 1.2e-05 | introduced |
| $d_0(T_K)$ | capillary length | $\mathrm{m}$ | 1.3e-09 | introduced |
| $\beta_{sub}(T_K)$ | Hertz-Knudsen coefficient | $\mathrm{s\,m^{-1}}$ | 8.4 | introduced |
| $P_1$ | the 1 Pa prefactor of the vapor-pressure law | $\mathrm{Pa}$ | 1 | introduced |
| $T_1$ | the 1 K inside the logarithm of the vapor-pressure law | $\mathrm{K}$ | 1 | introduced |
| $p_c$ | pore fraction recovered from the contract, clamp(f_i + f_g) | 1 | 1 | introduced |
| $f_i$ | contract ice_fraction | 1 | 0.4 | introduced |
| $f_g$ | contract gas_fraction | 1 | 0.3 | introduced |
| $\phi_c$ | phi clamped to [0,1] | 1 | 0.5 | introduced |
| $p_{fl}$ | denominator floor 1e-30 of the phi back map (S103) | 1 | 1e-30 | introduced |
| $F_0$ | source/storage part of an equation F0 - div F1 = 0 | $\mathrm{equation-dependent}$ | 1 | introduced |
| $\mathbf F_1$ | flux part of an equation (minus the physical flux for the conserved quantities) | $\mathrm{equation-dependent}$ | 1 | introduced |
| $W$ | interface width (resolution length), choice h | $\mathrm{m}$ | 1.5e-07 | introduced |
| $\xi_g$ | wall-indicator width (resolution length), choice h | $\mathrm{m}$ | 1.5e-07 | introduced |
| $\ell_s$ | smoothing length (resolution length), choice sqrt(h/kappa_gmax) | $\mathrm{m}$ | 6.12e-07 | introduced |
| $h$ | mesh spacing 0.15 um (S087) | $\mathrm{m}$ | 1.5e-07 | introduced |
| $\kappa_{g,max}$ | largest grain curvature 1/(2.5 um) | $\mathrm{m^{-1}}$ | 4e+05 | introduced |
| $\ell_k$ | kinetic length beta_sub D_v at T_run, used in the W leak bound | $\mathrm{m}$ | 9.8e-05 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T_C$ from $-80$ to $0\,^\circ$C with differences of order 1 K (given).
- **A2.** A2: Admitted states have $\psi_s,\phi\in[0,1]$ and $\rho_v\ge0$ (field bounds), so the $a_g$ clamp derivative is $H_g=1$ wherever $\partial_t\phi\ne0$ (S091 S7).
- **A3.** A3: The S104 layout (not in my inputs) matches S078 + S087 + S091 + S103 with the names used here; F1 of a conserved quantity is minus its physical flux, as in model_example.json.

## Derivation

### S1. Kelvin unknown and the temperature maps

The schema reads a field named T as degrees C, so I renamed the kelvin unknown $T$ of S078 to $T_K$ everywhere. The contract temperature is $T_C=T_K-T_{off}$, and its back map is $T_K=T_C+T_{off}$. These are exact inverses, with $T_{off}=273.15$ K $=T_{hi}$ of S087. Because $T_C$ is a difference of two values in K, no offset unit is needed, as in the schema example.

$$
T_C=T_K-T_{off},\qquad T_K=T_C+T_{off},\qquad T_{off}=T_{hi}=273.15\,\mathrm K
$$

*Uses:* given. *Operation:* rename $T\to T_K$; define the affine map and its inverse. *Checked by:* `check_contract` in `scratch/check.py`: EXAMPLE: T = -20.0 deg C -> T_K = 253.14999999999998 -> T = -20.0 ; NAMES: ... field named T: False

### S2. Run temperature in kelvin

The solver supplies temp0 in degrees C. The S078 energy reference $T_0$, $C_g$ (S091 S11) and $\epsilon_\rho$ (S087 S4) need it in kelvin. So I define $T_{run}$ once as a function.

$$
T_{run}=T_{C,0}+T_{off},\qquad C_g=\frac{p\,M_ac_a}{k_BN_AT_{run}}
$$

*Uses:* S1, given. *Operation:* substitution of S1 into $T_0$. *Checked by:* `check_units` in `scratch/check.py`: UNITS: ... any WRONG/mismatch: False

### S3. Material laws of the local temperature

I write the parameters.json laws once each, as functions of $T_K$: $P_{vs}$ with its 1 Pa and 1 K params, $\rho_{vs}=m_wP_{vs}/(k_BT_K)$, $D_v$, $d_0$ and $\beta_{sub}$. Every later function uses these by name.

$$
\rho_{vs}=\frac{m_wP_1}{k_BT_K}\exp\Big(\frac{k_{p0}}{T_K}+k_{p1}+k_{p2}T_K+k_{p3}T_K^2+k_{p4}T_K^3+k_{p5}\ln\frac{T_K}{T_1}\Big)
$$

*Uses:* given, S1. *Operation:* definition from parameters.json with $T\to T_K$. *Checked by:* `check_equations` in `scratch/check.py`: EQS: S087 definitions found: [... 'tau_S041', 'tau_phi', ...]; residuals agree (see S6)

### S4. S087 functions with T renamed

I take $S_m$, $S_m'$, $|\nabla\psi|_n$, $F_{wet}$, $w$, $a_g$, $N$, $G_n$, $\mathbf J$, $k$, $C$, $\lambda_c$, $a_e$, $\tau^{S041}_\phi$, $\bar s$, $Q$, $\tau_\phi$, $\epsilon_\rho$, $\rho_{fl}$ and $G_{lim}$ from S087/S078, with $T\to T_K$ and $T_0\to T_{run}$. The gradient of $\rho_vT_K$ is expanded by the product rule into g_rTx, g_rTy and g_rTz, because the format gives only gradients of fields.

$$
\mathbf J=-\frac{D_v}{T_K}\Big[a_g\nabla(\rho_vT_K)+(1-a_g)G_n\nabla\phi\Big],\quad\nabla(\rho_vT_K)=T_K\nabla\rho_v+\rho_v\nabla T_K
$$

*Uses:* given, S1, S2, S3. *Operation:* substitution of S1-S3 into the S087 function entries; product rule for $\nabla(\rho_vT_K)$. *Checked by:* `check_equations` in `scratch/check.py`: EQS: S087 definitions found: ['C_v', 'C_v_t', 'F_wet', 'G_lim', 'G_n', 'J_x', 'J_y', 'J_z', 'N_pr', 'Q_s', 'S_sh', 'U_s', 'a_g', 'dS_sh', 'e_t', 'gpsi_n', 'k_v', 'lam_c', 'm_t', 'rho_fl', 's_bar', 'tau_S041', 'tau_phi', 'w_wt']

### S5. Storage derivatives with H_g = 1

The format needs $F_0$ in the fields and their time derivatives. I use the S091 chain-rule forms $\dot m$ and $\dot e$, keeping the $\dot w$ terms. I set $H_g=1$: the bounds keep $\phi\in[0,1]$, and $\partial_t\phi=0$ almost everywhere on $\phi\in\{0,1\}$ (S091 S7). So this is exact on every admitted state and has no 0/0.

$$
\dot m=\dot w(\rho_i\phi+a_g\rho_v)+w\big(\rho_i\partial_t\phi-(1-\delta_a)\rho_v\partial_t\phi+a_g\partial_t\rho_v\big)
$$

*Uses:* given, S4, A2. *Operation:* substitution of $H_g=1$ into S091 S4-S6. *Checked by:* `check_equations` in `scratch/check.py`: rho_v rel diff 4.8e-23 ; T_K rel diff 0.0e+00 against S078's -Derivative(m_t, t), -Derivative(e_t, t) taken directly (psi_s time-dependent in the test fields, phi in (0,1))

### S6. Equations in F0 - div F1 form

I write the four S078 residuals in the format. $\psi_s$ and $\phi$ keep their sign. The water and energy residuals are multiplied by $-1$, so that $F_0$ is the storage rate and $-F_1$ is the physical flux, as in the example ($F_1=k\nabla T$). The 30 is the param $c_g$. The wetting term is S087's $F_{wet}$.

$$
F_0^{(\rho_v)}=\dot m,\ \mathbf F_1^{(\rho_v)}=-S_m\mathbf J;\quad F_0^{(T_K)}=\dot e,\ \mathbf F_1^{(T_K)}=k\nabla T_K-L_{sub}S_m\mathbf J;\quad \mathbf F_1^{(\phi)}=W^2S_m\nabla\phi
$$

*Uses:* S4, S5, given. *Operation:* multiply $R_m$ and $R_e$ by $-1$; split into $F_0$ and $F_1$. *Checked by:* `check_equations` in `scratch/check.py`: EQS temp0=-40 alpha_c=0.001 theta=70 deg: psi_s rel diff 0.0e+00 ; phi rel diff 1.7e-16 ; rho_v rel diff 4.8e-23 ; T_K rel diff 0.0e+00 (two points); temp0=-75 alpha_c=1 theta=150 deg: phi rel diff 4.7e-14 (pi/4 vs 0.7853982 in a_e), others <= 4.2e-23

### S7. Contract maps of S103, written inline

The forward and back maps are those of S103 S3-S8, with $T$ replaced by $T_K$ (S1). They are written only in fields, aux and params, with $m=\ell_s/\xi_g$ inline, so they need no helper functions. The grain values are $\psi_s=\phi=0$. $\rho_v$ is not clipped.

$$
f_i=S_m\phi_c,\ f_g=S_m(1-\phi_c);\ \psi_s=\tfrac12(2\min(p_c,\tfrac12))^{1/m}+\tfrac12-\tfrac12(2-2\max(p_c,\tfrac12))^{1/m},\ \phi=\min\Big(\max\Big(\frac{f_i}{\max(f_i+f_g,p_{fl})},0\Big),1\Big)
$$

*Uses:* S1, given. *Operation:* substitution of S1 into the S103 maps. *Checked by:* `check_contract` in `scratch/check.py`: ROUNDTRIP contract->fields->contract (20 states, T in deg C) max abs err: ice 2.17e-19, gas 2.17e-19, T 2.31e-14, rho_v 0 ; fields->contract->fields: psi_s 6.60e-13, phi 2.78e-17, rho_v 0, T_K 0 ; all below 1e-10: True ; FINITE at pore_mask 0,1e-12,1e-6,1e-3: non-finite []

### S8. Resolution lengths, bounds and mesh rule

$W=\xi_g=h$ and $\ell_s=\sqrt{h/\kappa_{g,max}}$ (S087 S8). The bounds are the S085/S087/S091 ones that hold, with one element per length. The $W$ leak bound uses $\ell_k(\alpha_c,T_{run})$. The two failing $\xi_g$ bounds of S087 S14 are left out and listed as known limits.

$$
h\le W\le\min\Big(\sqrt{\epsilon_\chi}R_{min},\tfrac{6s_{cap}d_0(T_{off})}{\sqrt2U_{i,max}},\tfrac{\epsilon_q\ell_T}{2J_k(1-k_a/k_i)},\tfrac{\epsilon_q\ell_T}{2G_g},\tfrac{\ell_p-\delta_a(\ell_p+2\ell_k)/\epsilon_{leak}}{\sqrt2\ln_t}\Big),\ h\le\ell_s\le\min(\sqrt{h/\kappa_{g,max}},\ell_{st},\ell_{sl})
$$

*Uses:* given. *Operation:* collect the S087 S7/S13-S15 and S091 S15-S16 bounds as expressions in the params. *Checked by:* `check_resolution` in `scratch/check.py`: RES (worst corner T=0 C, alpha_c=1e-4): W: [0.15, 0.1859] um ; xi_g: [0.15, 0.1665] um ; ell_s: [0.15, 0.6124] um, choice 0.6124 ; RES: choice inside bounds over 45 condition corners: True

### S9. Units of every term

I evaluate every function, $F_0$, $\nabla\cdot F_1$, contract map, bound and test range with pint. Every sum and every Min/Max has the same units in all its arguments, and every exp, log and cos argument is dimensionless.

$$
[F_0^{(\rho_v)}]=\mathrm{kg\,m^{-3}s^{-1}},\ [F_0^{(T_K)}]=\mathrm{W\,m^{-3}},\ [F_0^{(\phi)}]=[F_0^{(\psi_s)}]=1,\ [T_C]=\mathrm K
$$

*Uses:* S3, S4, S5, S6, S7, S8. *Operation:* pint evaluation of each term. *Checked by:* `check_units` in `scratch/check.py`: UNITS: psi_s: F0 dimensionless ; phi: F0 dimensionless ; rho_v: F0 kilogram / meter ** 3 / second ; T_K: F0 kilogram / meter / second ** 3 ; to T: kelvin ; ... any WRONG/mismatch: False

### S10. Names

I check that every name is declared before use, that no field, param or function is named T, ice_fraction or gas_fraction, that no name is a SymPy singleton or a bare e, that no name ends in a field's _t or starts with grad_, and that every param is used.

$$
\text{undeclared}=\varnothing,\ \text{reserved}=\varnothing,\ \text{unused params}=\varnothing
$$

*Uses:* S6, S7, S8. *Operation:* token scan of every expression. *Checked by:* `check_names` in `scratch/check.py`: NAMES: undeclared/bad [] ; reserved [] ; _t/grad clashes [] ; duplicates [] ; unused params [] ; field named T: False ; SCHEMA: jsonschema not installed

## Result

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Two $\xi_g$ bounds of S087 S14 (grain curvature $\xi_g\kappa_g\le0.05$; Yu angle trend) | Both fail at $\xi_g=h$ unless grain radii are at least 3.0 $\mu$m and contact lengths at least 7.35 $\mu$m. S087.Q1 treats them as test-geometry minimums, so they are noted in the description and left out of the bounds. |
| $\xi_g$ angle lower bound and $W$ lower bounds from $\epsilon_v$ | They are at most 0.074 $\mu$m and $\sim10^{-9}$ m, both below $h=0.15\,\mu$m, so the lower bound $h$ dominates over all $\theta$ and $T$. |
| $\pi/4$ instead of S078's 0.7853982 in $a_e$ | The relative difference in $R_\phi$ is at most $5\times10^{-14}$ (check_equations). |
| Round-off in the contract maps | Errors are at most $6.6\times10^{-13}$ in $\psi_s$ and $2.3\times10^{-14}$ K in $T$, far below $10^{-10}$. |

## Questions

- {'to': 'foreman', 'text': "The S104 model.json, the S102.Q3 text and the S104.Q3 answer were not in inputs/, and neither was a *choice.json. I rebuilt the file from S078/S085/S087/S091/S103 with the T -> T_K change. Equations match S078's residuals, with S087's functions, to round-off. Please compare the result with S104's file for anything that differs, for example param names, the rho_v upper bound and the dropped xi_g bounds."}
- {'to': 'foreman', 'text': 'Each resolution length has elements_per_length = 1, the derived mesh rule (one element per length). For ell_s this makes choice/elements = 0.612 um, while W and xi_g give 0.15 um. The intended mesh is the minimum, 0.15 um. Should ell_s instead state 4.08 elements per length, so that all three give h?', 'options': ['Keep 1 for every length (mesh = smallest choice/epl)', 'Set ell_s elements_per_length = ell_s/h = 4.0825']}
- {'to': 'foreman', 'text': 'rho_v needs a two-sided bounds entry. I used [0, rho_i]: the upper value is a physical cap that is never active. I left out the two failing xi_g bounds of S087 S14 (per S087.Q1), and I set H_g = 1 in the storage derivatives (S091.Q2). Please confirm these three choices.'}
- {'to': 'foreman', 'text': 'jsonschema is not installed in the venv, so I did not validate the schema with a tool. The name, unit, round-trip, finiteness and bounds checks all passed.'}

