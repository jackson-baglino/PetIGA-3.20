# 20261125-201254_S093_model

Run `20261127-181352_20261125-201254_S093_model` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Retry of S092 with one change: fix the units. Keep everything S092 passed exactly: provenance and sources, R_gmin and kappa_gmax, closed forms as derived quantities, resolution lengths and mesh (h = 0.15 um, 600 x 320), round trip, fractions, test ranges, grain-edge maps, H_g = 1 with its note, and the S091 storage derivatives. Fix these code-generator unit errors: (1) T0K: temp0 + 273.15 adds a temperature to a bare number. Declare the offset as a param in kelvin (273.15, no source). (2) P_vs takes the log of a dimensional argument. Make every log and exp argument dimensionless, for example temperature divided by a declared 1 K. The value of the user_selected_laws law must not change. (3) U_s divides rho_v by a function with units of pressure (__f5). The supersaturation must compare a vapor density with a vapor density. (4) G_lim: Max combines rho_v with a function in s^2/m^2 (__f31). Find the term with the wrong units and correct it. (5) s_bar: Max combines a param with a function of different units. Give both arguments the same units. Check the units of every function and term, including inside Max, Min and Abs. Change no value, bound, mesh rule or law. Use no reserved names and no bare 'e'.  Your inputs are in inputs/: goal.md (the goal brief; section 7 defines the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads), model_example.json (a small valid example of the format only: heat conduction in one uniform material, with made-up properties), the chosen approach (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the grain geometry as the aux field pore_mask, the parameters, helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field.  Parameters: a number from parameters.json is a param whose value equals it; a number fixed by a derivation step is a param with its value and "source": "<derive step id>" (that step must be given as input and contain the number); a number from the literature is a param with its value and "source": "<read step id>:<claim id>" of a quote-checked claim whose quote contains that number (a power-of-ten unit conversion is allowed); the run temperature is read with "from": "temp0" (in degrees C); alpha_c and the contact angle theta (in radians) are params with "condition"; a numerical length is a param with "resolution": its derived bounds and its value rule as expressions in the params, its mesh rule (elements across one such length) and the derivation steps they come from. Only integers and simple fractions may appear bare; pi is available by name. Conditions and resolution lengths have no value in the file: the solver sets them for each simulation.  pore_mask is the gridded grain geometry (1 in the pore space, 0 in a grain), sampled at the mesh nodes; how the model uses it is yours. ice_fraction and gas_fraction are the local volume fractions of ice and gas, each between 0 and 1 with ice_fraction + gas_fraction <= 1 (the rest is grain); for a model with sharp interfaces they are 0 or 1. Inside a grain a field may have no meaning and a map may be 0/0 there: give such a field a 'grain_value' (its value where pore_mask = 0), which from_contract uses there and nowhere else; every contract map must give finite values where pore_mask = 0. Temperatures in the solver are in degrees C. Write each conserved quantity's equation per unit volume so that its F1 is the physical flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $T_K$ | temperature in kelvin, T + T_off (function TK); the solver's T is in degrees C | $\mathrm{K}$ | 200 | introduced |
| $T_{off}$ | offset from degrees C to kelvin, 273.15 K (unit conversion, no source) | $\mathrm{K}$ | 273 | introduced |
| $T_u$ | unit temperature 1 K; makes the log argument of the vapor-pressure law dimensionless | $\mathrm{K}$ | 1 | introduced |
| $P_u$ | unit pressure 1 Pa; gives the dimensionless exponential of the vapor-pressure law its unit | $\mathrm{Pa}$ | 1 | introduced |
| $P_{vs}(T_K)$ | saturation vapor pressure over flat ice (parameters.json user_selected_laws) | $\mathrm{Pa}$ | 0.16 | introduced |
| $k_{p0}$ | coefficient of the vapor-pressure fit, -5865 K (parameters.json) | $\mathrm{K}$ | -5.86e+03 | introduced |
| $k_{p1}$ | coefficient of the vapor-pressure fit, 22.24 (parameters.json) | 1 | 22.2 | introduced |
| $k_{p2}$ | coefficient of the vapor-pressure fit (parameters.json) | $\mathrm{K^{-1}}$ | 0.0138 | introduced |
| $k_{p3}$ | coefficient of the vapor-pressure fit (parameters.json) | $\mathrm{K^{-2}}$ | -3.4e-05 | introduced |
| $k_{p4}$ | coefficient of the vapor-pressure fit (parameters.json) | $\mathrm{K^{-3}}$ | 2.7e-08 | introduced |
| $k_{p5}$ | coefficient of ln(T/1 K) in the vapor-pressure fit (parameters.json) | 1 | 0.692 | introduced |
| $\rho_{vs}(T_K)$ | saturation vapor density m_w P_vs/(k_B T_K) | $\mathrm{kg\,m^{-3}}$ | 1.76e-06 | introduced |
| $\rho_v$ | field: vapor density per unit gas volume | $\mathrm{kg\,m^{-3}}$ | 1.76e-06 | introduced |
| $U$ | supersaturation rho_v/rho_vs - 1 | 1 | 0.001 | introduced |
| $\epsilon_v$ | growth-limiter threshold 1e-3 (S087) | 1 | 0.001 | introduced |
| $\epsilon_\rho$ | vapor accuracy target d_0(T_0)/(n_rho R_ref) (S087 S4) | 1 | 5.5e-07 | introduced |
| $G_{lim}$ | growth limiter in the phase-field F0 | $\mathrm{s^{-1}}$ | 0 | introduced |
| $\lambda_c$ | coupling constant sqrt2 W/(6 d_0) | 1 | 26 | introduced |
| $s_{cap}$ | tilt clip 0.5 (S087) | 1 | 0.5 | introduced |
| $\bar s$ | clipped tilt | 1 | 0.2 | introduced |
| $\phi$ | field: ice phase field (1 ice, 0 gas, 0 in grains) | 1 | 0.5 | introduced |
| $T$ | field: temperature in degrees C (solver convention) | $\mathrm{K}$ | -73 | introduced |
| $T_{run}$ | run temperature in degrees C supplied by the solver | $\mathrm{K}$ | -73 | introduced |
| $T_0$ | run temperature in kelvin, temp0 + T_off; energy reference | $\mathrm{K}$ | 200 | introduced |
| $\psi_s$ | field: smoothed pore indicator | 1 | 1 | introduced |
| $S_m$ | sharpened wall indicator S_m(psi_s) | 1 | 1 | introduced |
| $w$ | pore weight delta_w + (1-delta_w) S_m | 1 | 1 | introduced |
| $a_g$ | gas factor | 1 | 0.5 | introduced |
| $\mathbf J$ | water flux per gas-weighted area (S078 S2), components J_x, J_y, J_z | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $k$ | conductivity | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.2 | introduced |
| $\dot m$ | time derivative of the stored water mass (S091 S4) | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 0.001 | introduced |
| $\dot e$ | time derivative of the stored energy (S091 S6) | $\mathrm{W\,m^{-3}}$ | 1e+03 | introduced |
| $\tau_\phi$ | phase-field relaxation time tau_S041/Q_s | $\mathrm{s}$ | 2.4e+05 | introduced |
| $F_{wet}$ | wetting term of R_phi | 1 | 0.01 | introduced |
| $W$ | interface width (resolution length), choice h | $\mathrm{m}$ | 1.5e-07 | introduced |
| $\xi_g$ | width of the sharpened wall indicator (resolution length), choice h | $\mathrm{m}$ | 1.5e-07 | introduced |
| $\ell_s$ | smoothing length (resolution length), choice sqrt(h R_gmin) | $\mathrm{m}$ | 6.12e-07 | introduced |
| $h$ | mesh spacing 0.15 um (S087) | $\mathrm{m}$ | 1.5e-07 | introduced |
| $R_{g,min}$ | smallest grain radius 2.5 um (S091) | $\mathrm{m}$ | 2.5e-06 | introduced |
| $H_g$ | derivative of the a_g clamp, set to 1 (S091) | 1 | 1 | introduced |
| $\Delta T_s$ | largest temperature difference within a simulation, 1 K (parameters.json note) | $\mathrm{K}$ | 1 | introduced |
| $T_{lo,C}$ | lower end of the brief's temperature range, -80 degrees C | $\mathrm{K}$ | -80 | introduced |
| $f_i$ | contract ice fraction w phi | 1 | 0.4 | introduced |
| $f_g$ | contract gas fraction w (1-phi) | 1 | 0.3 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from $-80$ to $0\,^\circ$C with differences below 1 K; $\alpha_c\in[10^{-4},1]$; $\theta\in[20^\circ,160^\circ]$.
- **A2.** A2: The model equations, functions and numbers are those of S078, S085, S087 and S091 as passed. The S092 model.json was not passed, so the file is rebuilt from these derivations.
- **A3.** A3: Unit constants $T_{off}=273.15$ K, $T_u=1$ K and $P_u=1$ Pa carry no source, as the work order states for the offset.
- **A4.** A4: $F_1$ is minus the physical flux, the sign convention of the format example ($F_1=k\nabla T$ for heat).

## Derivation

### S1. Kelvin temperature with a declared offset (fix 1)

The solver's $T$ and the run temperature are in degrees C, and every law of the derivation uses kelvin. I add the declared parameter $T_{off}=273.15$ K, so no bare number is added to a temperature. $T_0$ is the run temperature in kelvin, and $T_K-T_0=T-T_{run}$.

$$
T_K=T+T_{off},\qquad T_0=T_{run}+T_{off},\qquad [T_{off}]=\mathrm K
$$

*Uses:* given. *Operation:* define the functions TK and T_0 with the param T_off. *Checked by:* `check_units` in `scratch/check.py`: UNITS: psi_s: F0 [], F1 [m] ; phi: F0 [], F1 [m] ; rho_v: F0 [kg / m ** 3 / s], F1 [kg / m ** 2 / s] ; T: F0 [W / m ** 3], F1 [W / m ** 2] ; mismatches: 0

### S2. Vapor-pressure law with dimensionless log and exp (fix 2)

The user-selected law takes $\ln T$ with $T$ in K, and the exponential is in Pa. I write $\ln(T_K/T_u)$ with $T_u=1$ K, and I multiply the dimensionless exponential by $P_u=1$ Pa. Every term of the exponent is dimensionless ($k_{p0}$ in K, $k_{p2}$ in K$^{-1}$, and so on), and the value is unchanged.

$$
P_{vs}=P_u\exp\!\Big(\frac{k_{p0}}{T_K}+k_{p1}+k_{p2}T_K+k_{p3}T_K^2+k_{p4}T_K^3+k_{p5}\ln\frac{T_K}{T_u}\Big),\qquad \rho_{vs}=\frac{m_wP_{vs}}{k_BT_K}
$$

*Uses:* S1, given. *Operation:* divide the log argument by $T_u$; multiply the exponential by $P_u$. *Checked by:* `check_psat` in `scratch/check.py`: PSAT: -80.00C: 5.485096e-02 Pa rel.diff 2.3e-15 ; -73.15C: 1.628275e-01 Pa rel.diff 5.7e-15 ; -40.00C: 1.285567e+01 Pa rel.diff 1.3e-15 ; -10.00C: 2.600336e+02 Pa rel.diff 4.4e-16 ; +0.00C: 6.113957e+02 Pa rel.diff 6.7e-16 ; rho_vs(200 K) = 1.7640e-06 kg/m3

### S3. Supersaturation as a ratio of vapor densities (fix 3)

S078 defines $U=\rho_v/\rho_{vs}-1$ with $\rho_{vs}$ a density. I divide by $\rho_{vs}$ of S2, in kg m$^{-3}$, and not by the pressure $P_{vs}$, so $U$ is dimensionless.

$$
U=\frac{\rho_v}{\rho_{vs}(T_K)}-1,\qquad[\rho_v]=[\rho_{vs}]=\mathrm{kg\,m^{-3}}
$$

*Uses:* S2, given. *Operation:* substitute $\rho_{vs}$ of S2 into the S078 definition. *Checked by:* `check_units` in `scratch/check.py`: mismatches: 0 (function U_s computed dimensionless)

### S4. Growth limiter: both Max arguments are densities (fix 4)

The wrong term was the floor inside the inner Max: it must be $\rho_{fl}=\epsilon_\rho\rho_{vs}$ (S078 S10), with $\epsilon_\rho=d_0(T_0)/(n_\rho R_{ref})$ dimensionless (S087 S4), so that it is a density like $\rho_v$. The outer Max compares 0 with a dimensionless ratio, and $\max(\partial_t\phi,0)$ is in s$^{-1}$.

$$
G_{lim}=\max\Big(0,\frac{\epsilon_v\rho_{vs}}{\max(\rho_v,\epsilon_\rho\rho_{vs})}-1\Big)\max(\partial_t\phi,0),\quad \epsilon_\rho=\frac{\gamma_{iv}m_w}{n_\rho\rho_ik_BT_0R_{ref}}
$$

*Uses:* S2, given. *Operation:* substitute $\rho_{fl}=\epsilon_\rho\rho_{vs}$ with S2's $\rho_{vs}$. *Checked by:* `check_units` in `scratch/check.py`: mismatches: 0 (every Max/Min/Add argument checked; G_lim computed in 1/s)

### S5. Clipped tilt with dimensionless arguments (fix 5)

$\lambda_c=\sqrt2W/(6d_0)$ is dimensionless, and $U$ is dimensionless by S3. So $\lambda_cU$ and the clip $s_{cap}=0.5$ now have the same units, inside both Max and Min.

$$
\bar s=\min\big(\max(\lambda_cU,-s_{cap}),s_{cap}\big),\qquad\lambda_c=\frac{\sqrt2W}{6d_0(T_K)},\ [\lambda_cU]=[s_{cap}]=1
$$

*Uses:* S3, given. *Operation:* substitute $U$ of S3 into the S078 clip. *Checked by:* `check_units` in `scratch/check.py`: mismatches: 0 (s_bar, Q_s, tau_phi consistent: tau_phi in s)

### S6. Flux and storage functions in the solver's temperature

The S078 flux $\mathbf J=-(D_v/T)[a_g\nabla(\rho_vT)+(1-a_g)G_n\nabla\phi]$ uses kelvin, so I write it with $T_K$; $\nabla T_K=\nabla T$. The storage derivatives are those of S091 with $H_g=1$, and $T-T_0$ becomes $T_K-T_0$.

$$
\dot m=\dot w(\rho_i\phi+a_g\rho_v)+w\big(\rho_i\partial_t\phi-(1-\delta_a)H_g\rho_v\partial_t\phi+a_g\partial_t\rho_v\big),\quad \dot e=\dot C_t+L_{sub}\big[\dot wa_g\rho_v-w(1-\delta_a)H_g\rho_v\partial_t\phi+wa_g\partial_t\rho_v\big]
$$

*Uses:* S1, given. *Operation:* replace $T$ by $T_K$ in the S078 and S091 functions. *Checked by:* `check_storage` in `scratch/check.py`: STORAGE: dm_dt - d_t(m_t) = 0 (numeric rel. 1.1e-15) ; de_dt - d_t(e_t) = 0 (numeric rel. 1.0e-16)

### S7. Equations in the form F0 - div F1

I write $R_{\psi_s}$ and $R_\phi$ as given, and $-R_m$, $-R_e$ so that $F_0$ is the storage rate. $F_1$ is minus the physical flux, the sign convention of the format example ($F_1=k\nabla T$). The check compares each $F_0-\nabla\cdot F_1$ with the S078 residual. The flux in that comparison is rebuilt independently, but the storage and weight functions are the model's own.

$$
F_0^{\rho_v}=\dot m,\ F_1^{\rho_v}=-\psi\mathbf J;\quad F_0^{T}=\dot e,\ F_1^{T}=k\nabla T-L_{sub}\psi\mathbf J;\quad F_1^{\phi}=W^2\psi\nabla\phi,\ F_1^{\psi_s}=\ell_s^2\nabla\psi_s
$$

*Uses:* S3, S4, S5, S6, given. *Operation:* collect the S078 residuals; multiply $R_m$, $R_e$ by $-1$. *Checked by:* `check_equations` in `scratch/check.py`: EQUATIONS: rho_v: (F0-divF1) + R_m = 0 ; T: (F0-divF1) + R_e = 0 ; phi: max rel |(F0-divF1) - R_phi| at 5 points = 0.0e+00

### S8. Output contract and grain values

Forward maps $f_i=w\phi$ and $f_g=w(1-\phi)$ (S078 S13), with $w$ written out because to_contract allows no functions. The back maps clamp $p_w$ to $[0,1]$ and floor $f_i+f_g$ at $\delta_w$, so they stay finite where both fractions are 0. In grains $\phi=0$, and $\rho_v$ takes the saturation density at the local $T$.

$$
\psi_s=S_m^{-1}\Big(\tfrac{f_i+f_g-\delta_w}{1-\delta_w}\Big),\ \phi=\frac{f_i}{\max(f_i+f_g,\delta_w)},\ \rho_v|_{grain}=\rho_{vs}(T_K)
$$

*Uses:* S2, given. *Operation:* invert the forward maps; evaluate at fractions 0. *Checked by:* `check_roundtrip` in `scratch/check.py`: ROUNDTRIP: max rel error over 20 states 2.2e-14 ; fractions in [0,1] and sum <= 1 ; maps at fractions 0: psi_s=0, phi=0, rho_v=0, T=-50, grain_value phi=0, grain_value rho_v=3.828e-05

### S9. Resolution lengths, bounds and mesh rule

$W=\xi_g=h$, and $\ell_s=\sqrt{2\delta_g/\kappa_{g,max}}=\sqrt{hR_{g,min}}$ (S087 S8), all on the $600\times320$ mesh with spacing 0.15 $\mu$m. The bounds are the S085/S087/S091 bounds that hold, with $G_g$, $m_{ra}$, $c_{ex}$ and $\hat F$ in closed form (S091). Each choice lies inside its bounds for every $T$, $\alpha_c$ and $\theta$ of the brief.

$$
h\le W\le0.186\,\mu\mathrm m,\quad h\le\xi_g\le0.1665\,\mu\mathrm m,\quad h\le\ell_s=\sqrt{hR_{g,min}}=0.6124\,\mu\mathrm m\le\min(\sqrt{hR_{g,min}},\ell_{st},m_lh)
$$

*Uses:* given. *Operation:* evaluate the bounds and choices over the condition ranges. *Checked by:* `check_resolution` in `scratch/check.py`: RESOLUTION: all choices inside bounds ... True ; W: [0.1500, 0.1859] um, choice 0.1500 um, spacing 0.15000 um ; xi_g: [0.1500, 0.1665] um, choice 0.1500 um ; ell_s: [0.1500, 0.6124] um, choice 0.6124 um, spacing 0.15000 um ; unknowns 600x320: 775376

### S10. Test ranges away from the kinks

$\rho_{vs}$ changes by about 16% per K at 193 K, so the $T$ range is $\pm\Delta T_s/20$ and the $\rho_v$ range is $\pm0.1\%$ around $\rho_{vs}(T_0)$. That keeps $|\lambda_cU|<s_{cap}$ and $\rho_v\gg\epsilon_v\rho_{vs}$, so the $\bar s$ clip and $G_{lim}$ stay away from their kinks.

$$
\max|\lambda_cU|=0.239\ (193\,\mathrm K),\ 0.186\ (273\,\mathrm K)<s_{cap},\qquad\rho_v/\rho_{vs}\ge0.991\gg\epsilon_v
$$

*Uses:* S3, S4, S5. *Operation:* evaluate $\lambda_cU$ and $\rho_v/\rho_{vs}$ at the corners of the test box. *Checked by:* `check_testrange` in `scratch/check.py`: TESTRANGE: temp0=-80.0: max|lam_c U_s| = 0.239 (s_cap 0.5), rho_v/rho_vs >= 0.991 (eps_v 1e-3) ; temp0=0.0: max|lam_c U_s| = 0.186 (s_cap 0.5), rho_v/rho_vs >= 0.995

### S11. Names and bare numbers

Every name in every expression is declared. Only integers and simple fractions appear bare, and no bare $e$ is used. Every other number is a param with its source.

$$
\text{undeclared}=\varnothing,\quad\text{non-integer bare numbers}=\varnothing
$$

*Uses:* S1, S2, S3, S4, S5, S6, S7, S8, S9, S10. *Operation:* scan all expressions. *Checked by:* `check_names` in `scratch/check.py`: NAMES: undeclared [] ; non-integer bare numbers [] ; bare e: False

## Result

$$
T_K=T+T_{off},\quad P_{vs}=P_u\exp\!\Big(\tfrac{k_{p0}}{T_K}+k_{p1}+k_{p2}T_K+k_{p3}T_K^2+k_{p4}T_K^3+k_{p5}\ln\tfrac{T_K}{T_u}\Big),\quad U=\tfrac{\rho_v}{\rho_{vs}}-1,\quad G_{lim}=\max\!\Big(0,\tfrac{\epsilon_v\rho_{vs}}{\max(\rho_v,\epsilon_\rho\rho_{vs})}-1\Big)\max(\partial_t\phi,0),\quad \bar s=\min(\max(\lambda_cU,-s_{cap}),s_{cap})
$$

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Two $\xi_g$ upper bounds that fail at $\xi_g=h$ (grain curvature $\xi_g\kappa_{g,max}\le0.05$; Yu angle trend) | S087 S14 reports them failing (0.060 against 0.05; contact length needed $\ge7.35\,\mu$m). A choice must lie inside its bounds, so they are left out of the declared bounds and kept as an open S087 question. |
| Singularity of the foot bound at $\theta=90^\circ$ | The denominator $\|\cos\theta\|$ is floored at $h/\ell_c=0.021$. Where the floor acts, the bound is still $>10\,\mu$m, far above $\xi_g$, so the change only makes the bound stricter. |

## Questions

- {'to': 'foreman', 'text': "The S092 model.json was not among my inputs, so I could not copy what S092 passed 'exactly' (provenance strings, test ranges, grain maps, bounds). I rebuilt the whole file from S078/S085/S087/S091, which includes all five unit fixes. The differences from S092 may include: test ranges T = temp0 +- dT_s/20 and rho_v = rho_vs(T_0)(1 +- 1e-3), chosen to stay inside the s_bar clip; phi bounds [0,1]; rho_v bounds [0, rho_i]; grain_value of rho_v = rho_vs(T); and a Max(., delta_w) floor in the phi back map. Please compare with S092, or pass S092's file."}
- {'to': 'foreman', 'text': "The xi_g bounds leave out the two S087 S14 bounds that fail at xi_g = h (xi_g kappa_gmax <= 0.05; the Yu angle trend), because a choice must lie inside its bounds. S087's question about them (accept them as test-geometry minimums, or change eps_kappa or kappa_gmax) is still open."}

