# 20261125-201254_S094_model

Run `20261127-210217_20261125-201254_S094_model` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Retry of S093 with one change: fix the contract round trip. Keep exactly as in S093 everything it passed: sources, the unit fixes, resolution lengths and mesh (h = 0.15 um, 600 x 320), fractions, H_g = 1 with its note, the S091 storage derivatives, field bounds, grain values, and test ranges (T = temp0 +- dT_s/20; rho_v within 1e-3 of rho_vs(temp0)), as recorded in answer S093.Q1. The failure: across 20 random states in the test ranges, mapping the fields to the outputs and back gave a worst relative error of 1.0. At least one field is not recovered at all. Check psi_s, phi, rho_v and T one at a time. For each, the output map and back map must be exact inverses throughout its test range. Suspects: (1) The Max(., delta_w) floor, or any clip, in phi's back map. Any floor or clip must be inactive inside the test ranges. (2) A back map that returns a grain value, a constant or zero in place of the true inverse. (3) A back map that is missing or swapped between fields; psi_s must be recoverable. (4) A pore_mask factor in the fraction maps that the back map does not undo. Check the round trip yourself on sample states before returning. Change no value, bound, mesh rule, law or source. Use no reserved names and no bare 'e'.  Your inputs are in inputs/: goal.md (the goal brief; section 7 defines the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads), model_example.json (a small valid example of the format only: heat conduction in one uniform material, with made-up properties), the chosen approach (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the grain geometry as the aux field pore_mask, the parameters, helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field.  Parameters: a number from parameters.json is a param whose value equals it; a number fixed by a derivation step is a param with its value and "source": "<derive step id>" (that step must be given as input and contain the number); a number from the literature is a param with its value and "source": "<read step id>:<claim id>" of a quote-checked claim whose quote contains that number (a power-of-ten unit conversion is allowed); the run temperature is read with "from": "temp0" (in degrees C); alpha_c and the contact angle theta (in radians) are params with "condition"; a numerical length is a param with "resolution": its derived bounds and its value rule as expressions in the params, its mesh rule (elements across one such length) and the derivation steps they come from. Only integers and simple fractions may appear bare; pi is available by name. Conditions and resolution lengths have no value in the file: the solver sets them for each simulation.  pore_mask is the gridded grain geometry (1 in the pore space, 0 in a grain), sampled at the mesh nodes; how the model uses it is yours. ice_fraction and gas_fraction are the local volume fractions of ice and gas, each between 0 and 1 with ice_fraction + gas_fraction <= 1 (the rest is grain); for a model with sharp interfaces they are 0 or 1. Inside a grain a field may have no meaning and a map may be 0/0 there: give such a field a 'grain_value' (its value where pore_mask = 0), which from_contract uses there and nowhere else; every contract map must give finite values where pore_mask = 0. Temperatures in the solver are in degrees C. Write each conserved quantity's equation per unit volume so that its F1 is the physical flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $T_K$ | absolute temperature T + T_K0 (the solver's T is in degrees C) | $\mathrm{K}$ | 200 | introduced |
| $T_{K0}$ | kelvin offset, 273.15 K (S087 T_hi) | $\mathrm{K}$ | 273 | introduced |
| $\Delta T_s$ | largest temperature difference within a sample, 1 K (S091 A1) | $\mathrm{K}$ | 1 | introduced |
| $w$ | storage weight delta_w + (1 - delta_w) S_m(psi_s) | 1 | 1 | introduced |
| $S_m(\psi_s)$ | sharpened wall indicator (S087) | 1 | 1 | introduced |
| $m$ | sharpening exponent ell_s/xi_g = 4.0824829 | 1 | 4.08 | introduced |
| $p_w$ | recovered sharpened indicator (f_i + f_g - delta_w)/(1 - delta_w) | 1 | 0.9 | introduced |
| $f_i$ | contract ice_fraction | 1 | 0.4 | introduced |
| $f_g$ | contract gas_fraction | 1 | 0.4 | introduced |
| $\mathbf J$ | water flux per gas-weighted area (S078 S2) | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $a_g$ | floored, clamped gas factor | 1 | 0.5 | introduced |
| $k$ | mixture conductivity | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.2 | introduced |
| $m_t$ | stored water mass w(rho_i phi + a_g rho_v) | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $e_t$ | stored energy C(T - T_0) + L_sub w a_g rho_v | $\mathrm{J\,m^{-3}}$ | 1e+03 | introduced |
| $C$ | volumetric heat capacity | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1e+06 | introduced |
| $T_0$ | run temperature in kelvin, temp0 + T_K0 | $\mathrm{K}$ | 213 | introduced |
| $R_\phi$ | phase-field residual of S078 S12 | 1 | 0.01 | introduced |
| $\tau_\phi$ | phase-field relaxation time | $\mathrm{s}$ | 2.4e+05 | introduced |
| $G_{lim}$ | growth limiter | $\mathrm{s^{-1}}$ | 0 | introduced |
| $\lambda_c$ | coupling constant sqrt2 W/(6 d_0) | 1 | 25 | introduced |
| $U$ | supersaturation rho_v/rho_vs - 1 | 1 | 0.001 | introduced |
| $|\nabla\psi|_n$ | floored norm of grad psi | $\mathrm{m^{-1}}$ | 1e+06 | introduced |
| $P_{vs}(T_K)$ | saturation vapor pressure over ice (parameters.json law) | $\mathrm{Pa}$ | 0.16 | introduced |
| $\rho_{vs}(T_K)$ | saturation vapor density m_w P_vs/(k_B T_K) | $\mathrm{kg\,m^{-3}}$ | 1.6e-06 | introduced |
| $D_v(T_K)$ | vapor diffusivity in air | $\mathrm{m^{2}\,s^{-1}}$ | 1.2e-05 | introduced |
| $h$ | mesh spacing L_x/600 = 0.15 um | $\mathrm{m}$ | 1.5e-07 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from $-80$ to $0$ °C with in-sample differences of order 1 K; $\alpha_c\in[10^{-4},1]$, $\theta\in[20^\circ,160^\circ]$.
- **A2.** A2: The solver's sign convention $F_0-\nabla\cdot F_1$ with $F_1$ equal to minus the physical flux, as in model_example.json ($F_1=k\nabla T$).
- **A3.** A3: S093's model file was not among my inputs. Values, laws and rules are taken from S078, S085, S087 and S091, which are the sources S093 used.

## Derivation

### S1. Fields, names and the form of the model file

The fields are $\psi_s,\phi,\rho_v,T$ (S078 S12). Every name in the equations, the functions and the contract is declared, and the file has one equation and one back map per field. The schema validator was not available, so the file was checked against the schema's rules by hand and by the name parser.

$$
u=(\psi_s,\phi,\rho_v,T),\qquad F_0(u,\partial_tu,\nabla u,P_m)-\nabla\cdot F_1(u,\nabla u,P_m)=0
$$

*Uses:* given. *Operation:* parse every expression with SymPy against the declared names. *Checked by:* `check_names` in `scratch/check.py`: S1: schema jsonschema not installed ; equations for every field: True ; from_contract for every field: True ; undeclared names: [] ; reserved names: []

### S2. Kelvin temperature for the laws

The solver's $T$ is in degrees C, while every law ($\rho_{vs}$, $D_v$, $\beta_{sub}$, $d_0$, $\lambda_c$) uses kelvin. So each law gets $T_K=T+T_{K0}$, and the run temperature becomes $T_0=\mathrm{temp0}+T_{K0}$. Gradients and time derivatives of $T$ and $T_K$ are equal.

$$
T_K=T+T_{K0},\quad\rho_{vs}=\frac{m_wP_{vs}(T_K)}{k_BT_K},\quad P_{vs}=\exp\Big(\frac{k_{p0}}{T_K}+k_{p1}+k_{p2}T_K+k_{p3}T_K^2+k_{p4}T_K^3+k_{p5}\ln T_K\Big),\quad D_v=D_{wa0}\Big(\frac{T_K}{T_{wa0}}\Big)^{n_{wa}}
$$

*Uses:* given, A1. *Operation:* substitute $T\to T+T_{K0}$ in the laws of parameters.json and S087. *Checked by:* `check_phase` in `scratch/check.py`: S5: ... lam_c - S078 form 0 (with T_K = T + T_K0)

### S3. Fluxes: F1 is minus the physical flux

Following the format example ($F_0-\nabla\cdot F_1$ with $F_1=k\nabla T$), the water equation is $-R_m$, so $F_1=-\psi\mathbf J$. The energy equation's $F_1$ is $k\nabla T-L_{sub}\psi\mathbf J$. This also confirms that energy minus $L_{sub}$ times water leaves pure conduction.

$$
F_1^{(\rho_v)}=-\psi\mathbf J=\frac{S_mD_v}{T_K}\big[a_g\nabla(\rho_vT_K)+(1-a_g)G_n\nabla\phi\big],\quad F_1^{(T)}=k\nabla T-L_{sub}\psi\mathbf J
$$

*Uses:* S2, given. *Operation:* substitute S078 S2 with $\partial_i(\rho_vT_K)=T_K\partial_i\rho_v+\rho_v\partial_iT$. *Checked by:* `check_fluxes` in `scratch/check.py`: S3: F1 residuals vs S078 (x,y,z; water, energy, energy - L_sub water - k grad T): [0, 0, 0, 0, 0, 0, 0, 0, 0]

### S4. Storage terms from S091

$F_0$ of the water and energy equations are S091's chain-rule derivatives, including $\dot w=(1-\delta_w)S_m'\partial_t\psi_s$ and $H_g=1$. On the interior branch ($\tfrac12<\psi_s<1$, $0<\phi<1$) they equal the exact time derivatives of $m_t$ and $e_t$.

$$
F_0^{(\rho_v)}=\partial_t\big[w(\rho_i\phi+a_g\rho_v)\big],\qquad F_0^{(T)}=\partial_t\big[C(T_K-T_0)+L_{sub}wa_g\rho_v\big]
$$

*Uses:* S2, given. *Operation:* compare with $\partial_t m_t$ and $\partial_t e_t$ computed by SymPy. *Checked by:* `check_storage` in `scratch/check.py`: S4: F0(rho_v) - d_t[w(rho_i phi + a_g rho_v)] = 0 ; F0(T) - d_t[C(T-T_0) + L_sub w a_g rho_v] = max |residual|/|d_t e_t| over 50 random states = 1.3e-16

### S5. Phase-field and smoothing equations

$F_0$ and $F_1$ of $\phi$ reproduce S078 S12, with S087's $F_{wet}$ and $c_g=30$. The $\psi_s$ equation is $\psi_s-P_m-\nabla\cdot(\ell_s^2\nabla\psi_s)=0$.

$$
R_\phi=w\tau_\phi(\partial_t\phi+G_{lim})-\nabla\cdot(S_mW^2\nabla\phi)+S_mf'(\phi)-S_m\lambda_cg'(\phi)U-\sqrt2W\cos\theta\,\phi(1-\phi)|\nabla\psi|_n
$$

*Uses:* given. *Operation:* symbolic comparison with S078 S12 and S087. *Checked by:* `check_phase` in `scratch/check.py`: S5: R_phi residual 0 ; F1 residual 0 ; lam_c - S078 form 0 ; psi_s eq F1 = ell_s^2 grad psi_s: True

### S6. Back maps are exact inverses

Since $f_i+f_g=w\ge\delta_w>0$, $\phi=f_i/(f_i+f_g)$ needs no floor. $p_w=(f_i+f_g-\delta_w)/(1-\delta_w)=S_m(\psi_s)$, and each branch of $S_m^{-1}$ inverts its branch of $S_m$ exactly. The $[0,1]$ clip on $p_w$ only guards against round-off at $\psi_s=0,1$.

$$
S_m^{-1}(p)=\tfrac12(2\min(p,\tfrac12))^{1/m}+\tfrac12-\tfrac12(2-2\max(p,\tfrac12))^{1/m},\quad S_m^{-1}(S_m(\psi_s))=\psi_s,\quad\frac{w\phi}{w\phi+w(1-\phi)}=\phi
$$

*Uses:* S1. *Operation:* compose the maps branch by branch. *Checked by:* `check_inverse` in `scratch/check.py`: S6: inverse residual lower branch 0 ; upper branch 0 ; product form - branch at 0.3, 0.7: [0.0, 0.0] ; phi map residual 0 ; p_w residual 0

### S7. Round trip on random states, one field at a time

I mapped random states in the test ranges to the contract and back, with $P_m=1$, $P_m=0$ and random $P_m$, for $\mathrm{temp0}$ from $-80$ to $-1$ °C. No field has a constant grain value: a constant (the suspected cause of the error of 1.0) would replace the true inverse where $P_m=0$. Every map is finite there anyway. The $p_w$ clip and the kink at $\tfrac12$ stay inactive over the test range of $\psi_s$.

$$
\max\frac{|u_{back}-u|}{|u|}:\ \psi_s\ 8.1\times10^{-13},\ \phi\ 3.0\times10^{-16},\ \rho_v\ 0,\ T\ 0
$$

*Uses:* S6. *Operation:* numerical composition of to_contract and from_contract. *Checked by:* `check_roundtrip` in `scratch/check.py`: S7: states 720 ; worst relative round-trip error per field (pore_mask in {1, 0, random}): {'psi_s': '7.8e-14', 'phi': '2.1e-16', 'rho_v': '0.0e+00', 'T': '0.0e+00'} ; grain_value declared: [] ; double precision, 20000 states: psi_s 8.1e-13, phi 3.0e-16, rho_v 0, T 0 ; p_w over the psi_s test range: [0.674789, 0.999959] (clip [0,1] and kink 1/2 inactive: True); S7b: finite at pore_mask = 0: True

### S8. Units of every term

Every sum, Max/Min argument, exponent and transcendental argument in every function, equation, bound and test range is checked with pint. The vapor-pressure law gives Pa by its definition.

$$
[F_0^{(\rho_v)}]=[\nabla\cdot F_1^{(\rho_v)}]=\mathrm{kg\,m^{-3}s^{-1}},\ [F_0^{(T)}]=\mathrm{W\,m^{-3}},\ [R_\phi]=[R_{\psi_s}]=1
$$

*Uses:* S3, S4, S5. *Operation:* pint evaluation of each term. *Checked by:* `check_units` in `scratch/check.py`: S8: functions checked 36 ; equation F0 units {'psi_s': 'dimensionless', 'phi': 'dimensionless', 'rho_v': 'kilogram / meter ** 3 / second', 'T': 'watt / meter ** 3'} ; unit issues: []

### S9. Resolution lengths and mesh

$W=\xi_g=h=L_x/600$ and $\ell_s=\sqrt{2\delta_g/\kappa_{g,max}}$ with $\delta_g=h/2$ (S087 S8). Each choice lies inside its bounds for $\theta$ from 20° to 160°, and choice/elements_per_length gives $h=0.15\,\mu$m for all three.

$$
W,\xi_g=\frac{L_x}{600}=0.15\,\mu\mathrm m,\quad\ell_s=\sqrt{\frac{L_x}{600\,\kappa_{g,max}}}=0.6124\,\mu\mathrm m=4.0825\,h
$$

*Uses:* given. *Operation:* evaluate bounds and choices over the range of $\theta$. *Checked by:* `check_resolution` in `scratch/check.py`: S9: W: [2.4e-08, 1.859e-07] choice 1.5e-07 ; xi_g@20deg: [7.439e-08, 1.665e-07] choice 1.5e-07 ; ell_s: [1.5e-07, 6.124e-07] choice 6.124e-07 h 1.5e-07 ; all inside: True

### S10. Sources of the numbers

Every param without a source equals its parameters.json value. Every param with a source has its value appear in that step's answer.

$$
\#\{\text{params with value}\}=55,\quad\text{mismatches}=0
$$

*Uses:* given. *Operation:* string search of each value in the cited input. *Checked by:* `check_sources` in `scratch/check.py`: S10: params with value 55 ; mismatches / not found: []

## Result

$$
f_i=w\phi,\ f_g=w(1-\phi),\ w=\delta_w+(1-\delta_w)S_m(\psi_s)\ \Longleftrightarrow\ \phi=\frac{f_i}{f_i+f_g},\ \psi_s=S_m^{-1}\Big(\frac{f_i+f_g-\delta_w}{1-\delta_w}\Big),\ T=T,\ \rho_v=\rho_v
$$

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Two failing $\xi_g$ upper bounds of S087 S14 (grain curvature $\xi_g\kappa_{g,max}\le0.05$; Yu angle trend $\ell_c\ge7.35\,\mu$m) | They are not in the declared bounds because the choice $\xi_g=h$ violates them (0.060 and 7.35 vs 7 µm). Following S087's first option, I treat them as test-geometry minimums: grain radius $\ge3\,\mu$m and contact length $\ge7.35\,\mu$m. |
| Foot bound on $\xi_g$ and the $U_{i,max}$ bound on $W$ | The foot bound divides by $\|\cos\theta\|$, which is singular at 90°, and $U_{i,max}$ has no sourced value. Both hold at the chosen lengths (S087 S12: $\ell_c\ge6.27\,\mu$m; S13: $U_{i,max}\le0.0133$). |
| Clip of $p_w$ to $[0,1]$ in the $\psi_s$ back map | It is inactive in the test range ($p_w\in[0.675,0.99996]$). It only stops round-off from giving NaN at $\psi_s=0$ or 1. |

## Questions

- {'to': 'foreman', 'text': "Neither S093's model.json nor answer S093.Q1 was among my inputs, so I rebuilt the model from S078, S085, S087 and S091. Please compare it with S093 on these points. (a) No field has a grain_value. Every map is finite where pore_mask = 0 (w >= delta_w > 0), and a constant grain value (for example phi = 0) replaces the true inverse there, which would give exactly the relative error of 1.0 that was reported. (b) Test ranges: psi_s [0.55, 0.95], phi [0.05, 0.95], rho_v = rho_vs(temp0)(1 +- 1e-3), T = temp0 +- dT_s/20 with dT_s = 1 K (source S091). (c) Bounds: psi_s and phi in [0,1], rho_v in [0, rho_i], T in [T_min - dT_s, T_m + dT_s]. (d) The two xi_g bounds that fail in S087 S14 are left out of the declared bounds, as noted under neglected effects."}
- The jsonschema package is not installed in my environment, so the file was not validated against model_format.schema.json by a tool. The names, fields, equations and contract keys were checked by my parser.

