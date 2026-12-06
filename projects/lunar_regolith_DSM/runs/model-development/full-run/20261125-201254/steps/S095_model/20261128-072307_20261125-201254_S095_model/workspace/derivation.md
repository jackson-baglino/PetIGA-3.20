# 20261125-201254_S095_model

Run `20261128-072307_20261125-201254_S095_model` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Retry of S094. Failed steps cannot be inputs, so both fixes are spelled out here. (1) Units (S093 passed them; S094 lost them). P_vs follows the user_selected_laws form: a 1 Pa factor and T/(1 K) inside the log, with 1 Pa and 1 K declared as params of value 1. Every log and exp argument is dimensionless. Suspected cause of the U_s, tau_S041, G_lim and s_bar errors: the saturation pressure P_vs is used where a vapor density is needed. Define rho_vs once as a vapor density from P_vs and the parameters.json constants. Use it wherever rho_v is compared or combined with it. Max, Min and Abs arguments must have matching units. (2) Round trip (S093's only failure). In the pore space and across the test ranges, each back map must exactly invert its output map, for psi_s, phi, rho_v and T separately. No floor (for example Max(., delta_w)), clip or grain value may be active there. Test ranges: psi_s [3/5, 9/10], phi [1/5, 4/5], T = temp0 +- dT_s/20, rho_v = rho_vs(temp0)(1 +- 1e-3). Keep everything else as S092 and S093 passed it: sources (derive step ids), closed forms, R_gmin = 2.5e-06 m with kappa_gmax = 1/R_gmin, resolution lengths, mesh h = 0.15 um (600 x 320), bounds, xi_g notes (answer S093.Q2), H_g = 1 with its note, S091 storage derivatives. Before returning, check the units and the round trip yourself. Use no reserved names and no bare 'e'.  Your inputs are in inputs/: goal.md (the goal brief; section 7 defines the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads), model_example.json (a small valid example of the format only: heat conduction in one uniform material, with made-up properties), the chosen approach (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the grain geometry as the aux field pore_mask, the parameters, helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field.  Parameters: a number from parameters.json is a param whose value equals it; a number fixed by a derivation step is a param with its value and "source": "<derive step id>" (that step must be given as input and contain the number); a number from the literature is a param with its value and "source": "<read step id>:<claim id>" of a quote-checked claim whose quote contains that number (a power-of-ten unit conversion is allowed); the run temperature is read with "from": "temp0" (in degrees C); alpha_c and the contact angle theta (in radians) are params with "condition"; a numerical length is a param with "resolution": its derived bounds and its value rule as expressions in the params, its mesh rule (elements across one such length) and the derivation steps they come from. Only integers and simple fractions may appear bare; pi is available by name. Conditions and resolution lengths have no value in the file: the solver sets them for each simulation.  pore_mask is the gridded grain geometry (1 in the pore space, 0 in a grain), sampled at the mesh nodes; how the model uses it is yours. ice_fraction and gas_fraction are the local volume fractions of ice and gas, each between 0 and 1 with ice_fraction + gas_fraction <= 1 (the rest is grain); for a model with sharp interfaces they are 0 or 1. Inside a grain a field may have no meaning and a map may be 0/0 there: give such a field a 'grain_value' (its value where pore_mask = 0), which from_contract uses there and nowhere else; every contract map must give finite values where pore_mask = 0. Temperatures in the solver are in degrees C. Write each conserved quantity's equation per unit volume so that its F1 is the physical flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $T_K$ | temperature in kelvin, T + T_C0 (the field T is in degrees C) | $\mathrm{K}$ | 200 | introduced |
| $T_{C0}$ | offset between degrees C and kelvin, 273.15 K | $\mathrm{K}$ | 273 | introduced |
| $T_{run}$ | run temperature in degrees C, supplied by the solver | $\mathrm{K}$ | -73 | introduced |
| $T_0$ | run temperature in kelvin, temp0 + T_C0; energy reference | $\mathrm{K}$ | 200 | introduced |
| $P_u$ | the 1 Pa factor of the vapor-pressure fit | $\mathrm{Pa}$ | 1 | introduced |
| $T_u$ | the 1 K inside the logarithm of the fit | $\mathrm{K}$ | 1 | introduced |
| $P_{vs}(T_K)$ | saturation vapor pressure over flat ice (parameters.json law) | $\mathrm{Pa}$ | 0.055 | introduced |
| $\rho_{vs}(T_K)$ | saturation vapor density m_w P_vs/(k_B T_K) | $\mathrm{kg\,m^{-3}}$ | 6.15e-07 | introduced |
| $\psi_s$ | field: smoothed pore indicator | 1 | 1 | introduced |
| $\phi$ | field: ice phase field | 1 | 0.5 | introduced |
| $\rho_v$ | field: vapor density per unit gas volume | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $T$ | field: temperature in degrees C | $\mathrm{K}$ | -73 | introduced |
| $P_m$ | aux field: 1 in pore, 0 in grain | 1 | 1 | introduced |
| $S_m(\psi_s)$ | sharpened wall indicator psi | 1 | 1 | introduced |
| $S_m'$ | derivative of S_m | 1 | 1 | introduced |
| $w$ | pore weight delta_w + (1 - delta_w) S_m | 1 | 1 | introduced |
| $\dot w$ | time derivative of w | $\mathrm{s^{-1}}$ | 0 | introduced |
| $a_g$ | floored clamped gas factor | 1 | 0.5 | introduced |
| $N$ | regularized \|grad phi\|^2 | $\mathrm{m^{-2}}$ | 3e+13 | introduced |
| $G_n$ | projected gradient grad phi . grad(rho_v T_K)/N | $\mathrm{K\,kg\,m^{-3}}$ | 2e-09 | introduced |
| $\mathbf J$ | water flux per gas-weighted area (components J_x, J_y, J_z) | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $k$ | mixture conductivity | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.2 | introduced |
| $C$ | volumetric heat capacity | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1e+06 | introduced |
| $C_g$ | volumetric heat capacity of pore air at T_0 | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.84e+03 | introduced |
| $D_v(T_K)$ | vapor diffusivity in air | $\mathrm{m^{2}\,s^{-1}}$ | 1.16e-05 | introduced |
| $\beta_{sub}$ | Hertz-Knudsen coefficient | $\mathrm{s\,m^{-1}}$ | 8.4 | introduced |
| $d_0(T_K)$ | capillary length | $\mathrm{m}$ | 1.33e-09 | introduced |
| $\lambda_c$ | coupling constant sqrt2 W/(6 d_0) | 1 | 26 | introduced |
| $\tau^{S041}_\phi$ | relaxation time of S041 with a_e | $\mathrm{s}$ | 2.1e+05 | introduced |
| $\tau_\phi$ | tau_S041/Q_s | $\mathrm{s}$ | 2e+05 | introduced |
| $U$ | supersaturation rho_v/rho_vs - 1 | 1 | 0.005 | introduced |
| $\bar s$ | clipped tilt | 1 | 0.2 | introduced |
| $Q(\bar s)$ | fitted travelling-wave ratio | 1 | 1.05 | introduced |
| $\epsilon_\rho$ | vapor accuracy target d_0(T_0)/(n_rho R_ref) | 1 | 5.5e-07 | introduced |
| $\rho_{fl}$ | limiter floor eps_rho rho_vs | $\mathrm{kg\,m^{-3}}$ | 3.4e-13 | introduced |
| $G_{lim}$ | growth limiter | $\mathrm{s^{-1}}$ | 0 | introduced |
| $|\nabla\psi|_n$ | floored norm of grad psi | $\mathrm{m^{-1}}$ | 1e+06 | introduced |
| $F_{wet}$ | wetting term of R_phi | 1 | 0.01 | introduced |
| $\dot m$ | rate of stored water per volume | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 0.001 | introduced |
| $\dot C_t$ | rate of sensible heat per volume | $\mathrm{W\,m^{-3}}$ | 1e+03 | introduced |
| $\dot e$ | rate of stored energy per volume | $\mathrm{W\,m^{-3}}$ | 1e+03 | introduced |
| $p_w$ | recovered sharpened indicator (f_i + f_g - delta_w)/(1 - delta_w), clamped to [0,1] | 1 | 0.99 | introduced |
| $f_i$ | contract ice_fraction | 1 | 0.4 | introduced |
| $f_g$ | contract gas_fraction | 1 | 0.4 | introduced |
| $m$ | sharpening exponent ell_s/xi_g | 1 | 4.08 | introduced |
| $h$ | mesh spacing L_x/600 | $\mathrm{m}$ | 1.5e-07 | introduced |
| $\Delta T_s$ | largest temperature difference in one simulation, 1 K | $\mathrm{K}$ | 1 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from $-80$ to $0\,^\circ$C with differences up to $\Delta T_s=1$ K; $\alpha_c\in[10^{-4},1]$; $\theta\in[20^\circ,160^\circ]$ (task.json, parameters.json).
- **A2.** A2: The solver's temperature field and $T_{run}$ are in degrees C, declared with units K like the format example; $T_K=T+273.15$ K.

## Derivation

### S1. Fields, geometry input and mesh

The model's unknowns are those of S078 S12: $\psi_s,\phi,\rho_v,T$. The grains enter only through the aux field $P_m$ (pore_mask), which is the source of $\psi_s$. The mesh is S087 S8's: $h=L_x/600=0.15\,\mu$m, 600 by 320 elements, 775,376 unknowns.

$$
u=(\psi_s,\phi,\rho_v,T),\quad h=\frac{L_x}{600}=0.15\,\mu\mathrm m
$$

*Uses:* given, A1. *Operation:* select the S078/S087 field set and the S087 S8 mesh. *Checked by:* `check_lint` in `scratch/check.py`: LINT: bare decimals in expressions: [] ; undeclared/out-of-order: [] ; reserved names: [] ; bare e/E/I/N/O/Q/S: [] ; one equation and one back map per field: True ; sources used: ['S085', 'S087', 'S091'] (jsonschema not installed, so the schema was not validated by tool)

### S2. Saturation vapor density with consistent units

Fix (1) of the work order. $P_{vs}$ follows the parameters.json form, with $P_u=1$ Pa outside and $T_K/T_u$ inside the logarithm, so every exp and log argument is dimensionless. $\rho_{vs}$ is then defined once as a vapor density by the ideal-gas relation, and it alone is used wherever $\rho_v$ is compared or combined with the saturation state ($U$, $\tau^{S041}_\phi$, $G_{lim}$, $\bar s$, $\rho_{fl}$).

$$
\rho_{vs}=\frac{m_w}{k_BT_K}P_u\exp\Big(\frac{k_{p0}}{T_K}+k_{p1}+k_{p2}T_K+k_{p3}T_K^2+k_{p4}T_K^3+k_{p5}\ln\frac{T_K}{T_u}\Big)
$$

*Uses:* given. *Operation:* substitute $T_K=T+T_{C0}$ into the parameters.json law; ideal gas $\rho=m_wP/(k_BT)$. *Checked by:* `check_laws` in `scratch/check.py`: LAWS: T=193.15 K: P_vs=5.4851e-02 Pa rho_vs=6.1531e-07 kg/m3 ; T=273.15 K: P_vs=6.1140e+02 Pa rho_vs=4.8498e-03 kg/m3 ; S085 reference rho_vs(193.15)=6.1531e-07, rho_vs(273.15)=4.8498e-03

### S3. Material laws and derived constants

These are the S078/S087/S091 closures written as functions of the parameters: $D_v$ and $\beta_{sub}$ from parameters.json, $d_0$ at the local $T_K$, $C_g$ from the ideal gas at $T_0$ (S091 S11), $\epsilon_\rho$ with $R_{ref}=L_y/2$ (S087 S4), and $a_e=\hat F-\hat K-\tfrac{\pi}{4}\delta_a$ with the closed form $\hat F=\ln2/\sqrt2$.

$$
D_v=D_{wa0}\Big(\frac{T_K}{T_{wa0}}\Big)^{n_{wa}},\ d_0=\frac{\gamma_{iv}m_w}{\rho_ik_BT_K},\ C_g=\frac{p\,M_ac_a}{k_BN_AT_0},\ \epsilon_\rho=\frac{d_0(T_0)}{n_\rho L_y/2},\ a_e=\frac{\ln2}{\sqrt2}-\hat K-\frac{\pi}{4}\delta_a
$$

*Uses:* S2, given. *Operation:* transcribe the closures as model functions. *Checked by:* `check_laws` in `scratch/check.py`: LAWS: C_g=1907.9 (193.15 K), 1349.1 (273.15 K) as S091 S11; eps_rho=5.5438e-07 (193.15 K), 3.9202e-07 (273.15 K) as S087 S4; D_v=1.1632e-05 at 193.15 K as S085

### S4. Equation of the smoothed indicator

S049 S7 / S078 give $\psi_s-P_m-\nabla\cdot(\ell_s^2\nabla\psi_s)=0$. In the format this is $F_0=\psi_s-P_m$ and $F_1=\ell_s^2\nabla\psi_s$.

$$
F_0^{\psi_s}=\psi_s-P_m,\qquad F_1^{\psi_s}=\ell_s^2\nabla\psi_s
$$

*Uses:* given, S1. *Operation:* match $F_0-\nabla\cdot F_1$. *Checked by:* `check_equivalence` in `scratch/check.py`: EQUIV: max relative |model - derivation|: psi_s 0.0e+00

### S5. Phase-field equation

This is S078 S12's $R_\phi$ with S087's wetting term, $g'=30\phi^2(1-\phi)^2$ and $\tau_\phi=\tau^{S041}_\phi/Q(\bar s)$. The divergence term goes to $F_1$, and everything else, including $\partial_t\phi$ inside $G_{lim}$, stays in $F_0$.

$$
F_0^{\phi}=w\tau_\phi(\partial_t\phi+G_{lim})+\psi f'(\phi)-\psi\lambda_cg'(\phi)U-F_{wet},\quad F_1^{\phi}=\psi W^2\nabla\phi
$$

*Uses:* given, S2, S3. *Operation:* split S078 $R_\phi$ into $F_0$ and $F_1$. *Checked by:* `check_equivalence` in `scratch/check.py`: EQUIV: phi 3.2e-08 (from the rounded constants 0.7853982 and 0.4901291 in the reference against pi/4 and ln2/sqrt2 in the model)

### S6. Water balance in conservation form

S078 S3 gives $R_m=-\partial_tm_t-\nabla\cdot(\psi\mathbf J)$, and S091 S4 writes $\partial_tm_t$ with the fields' time derivatives, with $H_g=1$ (S091 S3). So $F_0=-\dot m$ is per unit volume and $F_1=\psi\mathbf J$ is the physical water flux.

$$
F_0^{\rho_v}=-\Big[\dot w(\rho_i\phi+a_g\rho_v)+w\big(\rho_i\partial_t\phi-(1-\delta_a)H_g\rho_v\partial_t\phi+a_g\partial_t\rho_v\big)\Big],\quad F_1^{\rho_v}=\psi\mathbf J
$$

*Uses:* given, S3. *Operation:* substitute S091 S4 into S078 $R_m$. *Checked by:* `check_equivalence` in `scratch/check.py`: EQUIV: rho_v 2.8e-12 (reference storage rate = exact central difference of m_t along a time path)

### S7. Energy balance in conservation form

S078 S3 gives $R_e=-\partial_te_t-\nabla\cdot(-k\nabla T+L_{sub}\psi\mathbf J)$, with $\dot e$ from S091 S6. Because both $T$ and $T_{run}$ are in degrees C, $T-T_{run}$ equals $T_K-T_0$. S091 S8's identity $\dot e-L_{sub}\dot m=\dot C_t-L_{sub}\rho_i\partial_t(w\phi)$ holds pointwise.

$$
F_0^{T}=-\Big[\dot C_t+L_{sub}\big(\dot wa_g\rho_v-w(1-\delta_a)H_g\rho_v\partial_t\phi+wa_g\partial_t\rho_v\big)\Big],\quad F_1^{T}=-k\nabla T+L_{sub}\psi\mathbf J
$$

*Uses:* given, S3, S6. *Operation:* substitute S091 S5-S6 into S078 $R_e$. *Checked by:* `check_storage_identity` in `scratch/check.py`: STORAGE: max |(de_dt - L dm_dt) - (dC_dt - L rho_i d_t(w phi))| / |L dm_dt| = 3.0e-16 ; EQUIV: T 9.3e-11

### S8. Units of every term

I evaluate each function, equation, bound, test range and contract map with pint, and I require every exp, log and power argument to be dimensionless and every Max/Min argument to have matching units. Each $F_0$ must have the units of $F_1/\mathrm m$.

$$
[F_0^{\rho_v}]=\mathrm{kg\,m^{-3}s^{-1}},\ [F_0^{T}]=\mathrm{W\,m^{-3}},\ [F_0^{\phi}]=[F_0^{\psi_s}]=1,\ [\rho_{fl}]=[\rho_v]=[\rho_{vs}]=\mathrm{kg\,m^{-3}}
$$

*Uses:* S2, S3, S4, S5, S6, S7. *Operation:* pint evaluation of every node. *Checked by:* `check_units` in `scratch/check.py`: UNITS: psi_s div F1 ok=True ; phi ok=True ; rho_v: kg/m^3/s ok=True ; T: kg/m/s^3 ok=True ; failures: [] ; P_vs: pascal ; rho_vs: kg/m^3 ; U_s: dimensionless ; tau_S041: second ; G_lim: 1/second ; s_bar: dimensionless ; rho_fl: kg/m^3

### S9. Output contract and its exact inverse

Fix (2) of the work order. Forward: $f_i=w\phi$, $f_g=w(1-\phi)$, $T$, $\rho_v$. Back: $p_w=(f_i+f_g-\delta_w)/(1-\delta_w)=S_m(\psi_s)$, then the branch inverse of $S_m$, and $\phi=f_i/(f_i+f_g)$. On the test ranges $p_w\in[0.799,0.9993]$, so the safety clamp of $p_w$ to $[0,1]$ is inactive. The $\min(\cdot,\tfrac12)$ and $\max(\cdot,\tfrac12)$ select the upper branch exactly, as in $S_m$ itself. Only $\phi$ needs a grain_value (0), because $f_i/(f_i+f_g)$ is $0/0$ in grain data.

$$
\psi_s=\tfrac12\big(2\min(p_w,\tfrac12)\big)^{1/m}+\tfrac12-\tfrac12\big(2-2\max(p_w,\tfrac12)\big)^{1/m},\quad\phi=\frac{f_i}{f_i+f_g}
$$

*Uses:* S1, given. *Operation:* evaluate the fractions; invert pointwise. *Checked by:* `check_roundtrip` in `scratch/check.py`: ROUNDTRIP: 207 pore states ; max relative error: psi_s 5.1e-15, phi 1.9e-16, rho_v 0, T 0 ; floors inactive: True ; upper branch: True ; 50-digit: 9.4e-51 ; GRAINS: all maps finite where pore_mask = 0: True

### S10. Resolution lengths, bounds and value rules

$W$, $\xi_g$ and $\ell_s$ are the model's numerical lengths. Each value rule and bound comes from S085/S087/S091: $W=\xi_g=h$, and $\ell_s=\sqrt{2\delta_g/\kappa_{g,max}}$ with $\delta_g=h/2$ and $\kappa_{g,max}=1/R_{g,min}$. The closed forms $G_g$, $m_{ra}$, $c_{ex}$ and $\hat F$ are written inline. The two failing $\xi_g$ bounds (grain radius 3.0 $\mu$m, contact length 7.35 $\mu$m) are noted as test-geometry minimums.

$$
h\le W\le\min\Big(\sqrt{\epsilon_\chi}R_{min},\tfrac{6s_{cap}d_0(T_{hi})}{\sqrt2U_{i,max}},\tfrac{\epsilon_q\ell_T}{2J_k(1-k_a/k_i)},\tfrac{\epsilon_q\ell_T}{2G_g}\Big),\ \ h\le\ell_s=\sqrt{hR_{g,min}}\le\min(\cdot,\ell_{st},\ell_{sl})
$$

*Uses:* given, A1. *Operation:* evaluate the bounds over $T$, $\alpha_c$ and $\theta$. *Checked by:* `check_resolution` in `scratch/check.py`: RESOLUTION: W [0.1500, 0.1859] um choice 0.1500 ; xi_g [0.1500, 0.1665] um choice 0.1500 ; ell_s [0.1500, 0.6124] um choice 0.6124 ; m_sh = 4.0825 ; choice inside bounds for T0 in {-80, 0} C, alpha_c in {1e-4, 1}, theta 20-160 deg: True

### S11. Test ranges away from every kink

The test ranges are those of the work order. In them, the $\bar s$ clip, both Max functions of $G_{lim}$, the $\rho_{fl}$ floor and the $a_g$ clamp are all inactive, and $S_m$ stays on one branch, so the generated Jacobian is tested on smooth expressions.

$$
|\lambda_cU|<s_{cap},\ \frac{\epsilon_v\rho_{vs}}{\max(\rho_v,\rho_{fl})}-1<0,\ \rho_v>\rho_{fl},\ 0<1-\phi<1
$$

*Uses:* S5, S9. *Operation:* evaluate each kink argument at random states. *Checked by:* `check_kinks` in `scratch/check.py`: KINKS inactive over the test ranges: {'sbar': True, 'glim': True, 'rfl': True, 'ag': True}

## Result

$$
\text{model.json: } F_0-\nabla\cdot F_1=0\ \text{for}\ (\psi_s,\phi,\rho_v,T),\quad \rho_{vs}=\frac{m_w P_{vs}(T_K)}{k_BT_K},\ P_{vs}=P_u\exp\!\Big(\tfrac{k_{p0}}{T_K}+k_{p1}+k_{p2}T_K+k_{p3}T_K^2+k_{p4}T_K^3+k_{p5}\ln\tfrac{T_K}{T_u}\Big)
$$

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Rounding of $a_k$ in the reference (0.4901291, 0.7853982) against the model's closed forms $\ln2/\sqrt2$ and $\pi/4$ | This gives a relative difference of $3\times10^{-8}$ in $F_0^\phi$; the model uses the exact closed forms. |
| The $\|\cos\theta\|$ floor of 1/1000 in the $\xi_g$ foot bound | It is active only within $0.06^\circ$ of $90^\circ$. There the bound exceeds 0.1 mm, so it never binds; the floor only avoids division by zero. |
| The $0.747h$ area-fraction tilt lower bound on $\ell_s$ | It is not binding, because the mesh rule $\ell_s\ge h$ is stronger (S087 S15). It is left out to avoid a bare decimal. |

## Questions

- {'to': 'foreman', 'text': 'S092, S093 and the answer to S093.Q2 were not in my inputs, so I rebuilt the model from S078, S085, S087 and S091. The xi_g note states the two failing S049 bounds (grain radius >= 3.0 um; contact length >= 7.35 um at 20 and 160 deg) as test-geometry minimums and leaves them out of the xi_g bounds. Please confirm that this matches the S093.Q2 answer.'}
- {'to': 'foreman', 'text': "Field bounds I chose: phi [0, 1], which also makes H_g = 1 exact on every accepted state; rho_v [0, m_w p_a/(k_B (T_min - dT_s))]; T [T_min_C - dT_s, T_m + dT_s] in degrees C; no bounds on psi_s, a numerical field that S_sh clamps. S078 S11 estimates a rho_v undershoot of up to 9.6e-6 rho_vs, so the lower bound 0 may make the line search back off. Keep these, or restore S092's bounds if they differ?"}
- {'to': 'foreman', 'text': 'The psi_s back map keeps Min(p_w, 1/2) and Max(p_w, 1/2). They select the branch of the piecewise S_m and are not floors: on the test ranges the upper branch is selected and the inverse is exact (50-digit error 9e-51). The added clamp of p_w to [0, 1] is inactive there and keeps the map finite in grains. Please confirm that the round-trip grader treats branch selectors this way.'}

