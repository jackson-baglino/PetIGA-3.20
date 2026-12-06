# 20261125-201254_S100_model

Run `20261128-082402_20261125-201254_S100_model` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Rewrite model.json as S098 did (it passed all checks but grain finiteness). Fields psi_s, phi, rho_v, T. Keep laws, resolution lengths, bounds, mesh (h = 0.15 um, 600 x 320), kappa_gmax = 1/R_gmin, H_g = 1 with note, S091 storage derivatives, xi_g note, field bounds (psi_s, phi in [0,1]; rho_v in [0, rho_i]; T unbounded). P_vs: 1 Pa param, T over 1 K param in the log; rho_vs defined once. temp0 in deg C, T_off = 273.15 K; field T in K. Fixes from S099's grader: (1) u_len: value 1, units m (not 1e-6). Lengths are meter values times u_len, or derived per S087/S091. The 30 in g_tl: named param sourced to its derive step. (2) Declare mesh spacing h_m as a param sourced to the input derive step fixing it (S085 or S087), so W, xi_g, ell_s evaluate at every condition. (3) Add no function absent from the input derivations; remove qm_x, qm_y, qm_z. Every function depending on a resolution length must be named in S078/S087/S091. (4) Round trip: S098 passed, S099 failed (error 1.0). Suspects: S099's contract-temperature conversion and psi_s/phi back maps. Write the contract temperature map as S098 did (kelvin, identity with field T). Make psi_s and phi back maps exact inverses in the pore, plus only a grain guard (grain_value; finite at pore_mask 0, 1e-12, 1e-6, 1e-3) inactive over psi_s [3/5, 9/10], phi [1/5, 4/5]. Before returning, check units, finiteness and a 20-state round trip per field (error below 1e-10). No reserved names, no bare 'e'.  Your inputs are in inputs/: goal.md (the goal brief; section 7 defines the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads), model_example.json (a small valid example of the format only: heat conduction in one uniform material, with made-up properties), the chosen approach (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the grain geometry as the aux field pore_mask, the parameters, helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field.  Parameters: a number from parameters.json is a param whose value equals it; a number fixed by a derivation step is a param with its value and "source": "<derive step id>" (that step must be given as input and contain the number); a number from the literature is a param with its value and "source": "<read step id>:<claim id>" of a quote-checked claim whose quote contains that number (a power-of-ten unit conversion is allowed); the run temperature is read with "from": "temp0" (in degrees C); alpha_c and the contact angle theta (in radians) are params with "condition"; a numerical length is a param with "resolution": its derived bounds and its value rule as expressions in the params, its mesh rule (elements across one such length) and the derivation steps they come from. Only integers and simple fractions may appear bare; pi is available by name. Conditions and resolution lengths have no value in the file: the solver sets them for each simulation.  pore_mask is the gridded grain geometry (1 in the pore space, 0 in a grain), sampled at the mesh nodes; how the model uses it is yours. ice_fraction and gas_fraction are the local volume fractions of ice and gas, each between 0 and 1 with ice_fraction + gas_fraction <= 1 (the rest is grain); for a model with sharp interfaces they are 0 or 1. Inside a grain a field may have no meaning and a map may be 0/0 there: give such a field a 'grain_value' (its value where pore_mask = 0), which from_contract uses there and nowhere else; every contract map must give finite values where pore_mask = 0. Temperatures in the solver are in degrees C. Write each conserved quantity's equation per unit volume so that its F1 is the physical flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $F_0$ | non-flux part of an equation in the form F_0 - div F_1 = 0 | $\mathrm{per\,equation}$ | 1 | introduced |
| $\mathbf F_1$ | flux part of an equation; for the water and energy balances it is minus the physical flux, as in the format example | $\mathrm{per\,equation}$ | 1 | introduced |
| $T_{off}$ | Celsius-to-kelvin offset, 273.15 K | $\mathrm{K}$ | 273 | introduced |
| $T_{run}$ | run temperature that the solver supplies, in degrees C | $\mathrm{K}$ | -73 | introduced |
| $T_0$ | run temperature in kelvin, temp0 + T_off | $\mathrm{K}$ | 200 | introduced |
| $u_{len}$ | unit length 1 m | $\mathrm{m}$ | 1 | introduced |
| $P_1$ | 1 Pa prefactor of the vapor-pressure fit | $\mathrm{Pa}$ | 1 | introduced |
| $T_1$ | 1 K reference in the logarithm of the vapor-pressure fit | $\mathrm{K}$ | 1 | introduced |
| $h$ | mesh spacing 0.15 um (S087) | $\mathrm{m}$ | 1.5e-07 | introduced |
| $R_{g,min}$ | smallest grain radius 2.5 um (S091) | $\mathrm{m}$ | 2.5e-06 | introduced |
| $m$ | sharpening exponent ell_s/xi_g | 1 | 4.08 | introduced |
| $S_m(\psi_s)$ | sharpened wall indicator | 1 | 1 | introduced |
| $S_m'(\psi_s)$ | derivative of the sharpening | 1 | 1 | introduced |
| $w$ | pore storage weight delta_w + (1 - delta_w) S_m | 1 | 1 | introduced |
| $a_g$ | floored clamped gas factor | 1 | 0.5 | introduced |
| $H_g$ | derivative of the a_g clamp, set to 1 | 1 | 1 | introduced |
| $\mathbf J$ | water flux per gas-weighted area (S078) | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $k$ | conductivity | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.2 | introduced |
| $C$ | volumetric heat capacity | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1e+06 | introduced |
| $C_g$ | volumetric heat capacity of the pore air at T_0 | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.84e+03 | introduced |
| $\dot m$ | time derivative of the stored water mass | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 0.001 | introduced |
| $\dot e$ | time derivative of the stored energy | $\mathrm{W\,m^{-3}}$ | 1e+03 | introduced |
| $\dot C_t$ | time derivative of the sensible heat | $\mathrm{W\,m^{-3}}$ | 1e+03 | introduced |
| $\dot w$ | time derivative of the weight | $\mathrm{s^{-1}}$ | 0 | introduced |
| $\tau_\phi$ | phase-field relaxation time | $\mathrm{s}$ | 2.4e+05 | introduced |
| $\lambda_c$ | coupling constant | 1 | 26 | introduced |
| $U$ | supersaturation rho_v/rho_vs - 1 | 1 | 0.005 | introduced |
| $G_{lim}$ | growth limiter | $\mathrm{s^{-1}}$ | 0 | introduced |
| $F_{wet}$ | wetting term | 1 | 0.01 | introduced |
| $c_g$ | the 30 in g'(phi) | 1 | 30 | introduced |
| $p_w$ | recovered sharpened indicator (f_i + f_g - delta_w)/(1 - delta_w) | 1 | 1 | introduced |
| $f_i$ | contract ice_fraction | 1 | 0.4 | introduced |
| $f_g$ | contract gas_fraction | 1 | 0.3 | introduced |
| $W$ | interface width, resolution length | $\mathrm{m}$ | 1.5e-07 | introduced |
| $\xi_g$ | wall-indicator width, resolution length | $\mathrm{m}$ | 1.5e-07 | introduced |
| $\ell_s$ | smoothing length, resolution length | $\mathrm{m}$ | 6.12e-07 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density | $\mathrm{kg\,m^{-3}}$ | 6.15e-07 | introduced |
| $P_{vs}(T)$ | saturation vapor pressure | $\mathrm{Pa}$ | 0.0357 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from 193.15 to 273.15 K; $\alpha_c\in[10^{-4},1]$; $\theta\in[20^\circ,160^\circ]$.
- **A2.** A2: The equations are S078's, with the S087 numbers and named functions and the S091 storage derivatives and closures. The mesh is $h=0.15\,\mu$m ($600\times320$).
- **A3.** A3: As the work order asks, the contract temperature is the kelvin field $T$ (identity map), and $H_g=1$.
- **A4.** A4: As S087 S14 offered, the two failing $\xi_g$ entries (grain curvature, Yu trend) are test-geometry minimums, not bounds.

## Derivation

### S1. Fields, bounds and test ranges

The four fields are those of S078 S12: $\psi_s$, $\phi$, $\rho_v$ and $T$. $T$ is in kelvin, and the run temperature is $T_0=T_{run}+T_{off}$. The bounds are $\psi_s,\phi\in[0,1]$ and $\rho_v\in[0,\rho_i]$; $T$ has none. The test ranges avoid every kink: $\psi_s\in[3/5,9/10]$, $\phi\in[1/5,4/5]$, $\rho_v=(1\pm1/200)\rho_{vs}(T_0)$ (so $|\lambda_cU|<s_{cap}$) and $T=T_0\pm T_1/100$.

$$
(\psi_s,\phi,\rho_v,T),\ \psi_s,\phi\in[0,1],\ \rho_v\in[0,\rho_i],\ T_0=T_{run}+T_{off}
$$

*Uses:* given, A1. *Operation:* declare the fields of S078 S12 with physical bounds. *Checked by:* `check_finite` in `scratch/check.py`: FINITE: residual evaluations 1620 ; non-finite 0

### S2. Parameters and their sources

Every number is one of three kinds: a parameters.json value; a derived number with its step (S087: $h$, $n_\rho$, $c_g=30$, $\delta_w$, $\delta_a$, $a_k$, $\epsilon_v$, $s_{cap}$, $q_{2..8}$, bound constants; S091: $R_{g,min}$, $G_g$, $m_{ra}$, $x_{leak}$, $b_{min}$, $\ell_{st}$, $\ell_{sl}$); or a condition ($\alpha_c$, $\theta$ in radians). The units $P_1=1$ Pa, $T_1=1$ K and $u_{len}=1$ m are params. Every length is a value in meters. No bare number in an expression is anything but an integer or a simple fraction.

$$
h=1.5\times10^{-7}\,\mathrm m\ (\text{S087}),\ c_g=30\ (\text{S087 S2}),\ \kappa_{g,max}=1/R_{g,min}\ (\text{S091})
$$

*Uses:* given. *Operation:* transcribe the numbers with their sources. *Checked by:* `check_names` in `scratch/check.py`: NAMES: expressions 76 ; undeclared [] ; reserved [] ; duplicates [] ; non-integer bare numbers [] ; unused params ['u_len'] ; unused functions ['kappa_gmax']

### S3. Resolution lengths W, xi_g, ell_s

The value rules are those of S087 S8: $W=\xi_g=h$ and $\ell_s=\sqrt{2\delta_g/\kappa_{g,max}}=\sqrt{hR_{g,min}}$. Their bounds are written only in params, from S085 S6, S087 S7/S13/S15 and S091 S15-S16. Each mesh rule is one element per length. The two $\xi_g$ entries that fail in S087 S14 are kept as test-geometry minimums.

$$
\max(h,\delta_an_\rho R_{ref})\le W=h\le\min(\sqrt{\epsilon_\chi}R_{min},\dots),\ h\le\ell_s=\sqrt{hR_{g,min}}\le\min(\sqrt{hR_{g,min}},\ell_{st},\ell_{sl})
$$

*Uses:* S2. *Operation:* substitute the value rules into the derived bounds; evaluate over 27 combinations of $T$, $\alpha_c$ and $\theta$. *Checked by:* `check_resolution` in `scratch/check.py`: W choice 1.5000e-07 m inside bounds at all 27 conditions: True ; xi_g ... True ; ell_s choice 6.1237e-07 m ... True

### S4. Material laws and helper functions

I define each S078/S087/S091 function once, in order. $\rho_{vs}=m_wP_{vs}/(k_BT)$, with $P_{vs}=P_1\exp(k_{p0}/T+\dots+k_{p5}\ln(T/T_1))$. Also $D_v$, $\beta_{sub}$, $d_0$, $C_g(T_0)$, $S_m$, $S_m'$, $w$, $a_g$, $N$, $G_n$, $\mathbf J$, $k$, $C$, $\lambda_c$, $a_e$, $\tau_\phi$, $G_{lim}$, $|\nabla\psi|_n$, $F_{wet}$, and the S091 storage derivatives. $H_g=1$, with a note.

$$
\rho_{vs}=\frac{m_wP_{vs}(T)}{k_BT},\ \dot m=\dot w(\rho_i\phi+a_g\rho_v)+w(\rho_i\partial_t\phi-(1-\delta_a)H_g\rho_v\partial_t\phi+a_g\partial_t\rho_v)
$$

*Uses:* S2, given. *Operation:* transcribe the definitions of S078 S2, S087 S11 and S091 S2-S6. *Checked by:* `check_units` in `scratch/check.py`: UNITS: functions 38 checked ; ... problems: []

### S5. Four equations in F0 - div F1 form

$\psi_s$: $F_0=\psi_s-P_m$, $\mathbf F_1=\ell_s^2\nabla\psi_s$. $\phi$: $R_\phi$ of S078 S12, with $c_g$ and $F_{wet}$. Water: $F_0=\dot m$, $\mathbf F_1=-S_m\mathbf J$. Energy: $F_0=\dot e$, $\mathbf F_1=k\nabla T-L_{sub}S_m\mathbf J$. The last two are $-R_m$ and $-R_e$, written per unit volume. As in the format example, $\mathbf F_1$ is minus the physical flux.

$$
\dot m-\nabla\cdot(-S_m\mathbf J)=0,\qquad\dot e-\nabla\cdot(k\nabla T-L_{sub}S_m\mathbf J)=0
$$

*Uses:* S4, given. *Operation:* multiply $R_m$, $R_e$ of S078 S3 by $-1$ and split into $F_0$ and $\mathbf F_1$. *Checked by:* `check_vs_derivations` in `scratch/check.py`: VS_S078: psi_s rel diff 0.0e+00 | phi rel diff 3.1e-16 | rho_v rel diff 2.3e-16 | T rel diff 8.5e-16 | wetting floor difference (S087 S10): ['7.27e-10', '2.17e-09', '1.95e-10']

### S6. Conservation identities

On $0<\phi<1$, the storage derivatives must equal the time derivatives of $w(\rho_i\phi+a_g\rho_v)$ and $C(T-T_0)+L_{sub}wa_g\rho_v$. The energy flux minus $L_{sub}$ times the water flux must be pure conduction. SymPy confirms both, with a general $S_m$.

$$
\dot e-L_{sub}\dot m=\partial_t[C(T-T_0)]-L_{sub}\rho_i\partial_t(w\phi),\quad\mathbf F_1^{T}-L_{sub}\mathbf F_1^{\rho_v}=k\nabla T
$$

*Uses:* S5. *Operation:* symbolic differentiation and subtraction. *Checked by:* `check_conservation` in `scratch/check.py`: CONSERVATION: dm_dt - d_t[...] = 0 ; de_dt - d_t[...] = 0 ; (de_dt - L dm_dt) - (...) = 0 ; F1_T - L F1_rho_v - k grad T = [0, 0, 0]

### S7. Units of every term

pint evaluates every function, $F_0$, $\mathbf F_1$, bound, test range and contract map. Adding terms with different dimensions raises an error, so every term is checked. This check found a dimensionless $1/100$ added to kelvin in the $T$ test range; it is now $T_1/100$.

$$
[F_0^{\rho_v}]=\mathrm{kg\,m^{-3}s^{-1}},\ [F_0^{T}]=\mathrm{W\,m^{-3}},\ [\nabla\cdot\mathbf F_1]=[F_0]
$$

*Uses:* S3, S4, S5. *Operation:* pint evaluation. *Checked by:* `check_units` in `scratch/check.py`: psi_s, phi dimensionless; rho_v kg/m^3/s; T kg/(m s^3); div F1 same: True ; problems: []

### S8. Output contract and back maps

The forward maps are $f_i=w\phi$, $f_g=w(1-\phi)$, $T\mapsto T$ (kelvin) and $\rho_v\mapsto\rho_v$. The back maps are $\psi_s=S_m^{-1}(p_w)$, with $p_w$ clamped to $[0,1]$, and $\phi=f_i/\max(f_i+f_g,\delta_w)$. Both are exact inverses in the pore, since $f_i+f_g=w\ge\delta_w$. The clamps change nothing on the test ranges; they only keep the maps finite for grain states. The grain_value is 0 for $\psi_s$ and $\phi$.

$$
\psi_s=\tfrac12(2\min(\max(p_w,0),\tfrac12))^{1/m}+\tfrac12-\tfrac12(2-2\max(\min(p_w,1),\tfrac12))^{1/m},\ \phi=\frac{f_i}{\max(f_i+f_g,\delta_w)}
$$

*Uses:* S4, given. *Operation:* invert $S_m$ pointwise; guard the denominators. *Checked by:* `check_contract` in `scratch/check.py`: ROUNDTRIP max error psi_s 4.11e-15, phi 1.11e-16, rho_v 0, T 0 ; all < 1e-10: True ; GRAIN finite at pore_mask 0, 1e-12, 1e-6, 1e-3: True ; GUARD max diff 0.0e+00

## Result

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Grain-curvature and Yu angle-trend bounds on $\xi_g$ | They fail at $\xi_g=h$ (S087 S14) and are left out of the resolution bounds. The tests need grain radii $\ge3.0\,\mu$m and contact lengths $\ge7.35\,\mu$m. |
| $\ell_s\ge0.747h$ area-fraction tilt bound | It is dominated by the mesh rule $\ell_s\ge h$ (S087 S15). |
| $H_g$ off $(0,1)$ | The field bounds keep $\phi\in[0,1]$, and the kink values never enter conservation (S091 S7). |

## Questions

- {'to': 'foreman', 'text': "The contract T is in kelvin (identity with the field T), as the work order asks. The task and the schema, however, say the solver's temperatures are in degrees C. Please confirm that the tests read the contract T in kelvin; otherwise to_contract should be T - T_off and from_contract T + T_off."}
- {'to': 'foreman', 'text': "S098's model.json was not among my inputs, so I rebuilt the file from S078, S085, S087 and S091. The param u_len (1 m) and the function kappa_gmax = 1/R_gmin are declared but used in no expression: the ell_s value rule is written as sqrt(h_m*R_gmin), because bounds may hold params only. T_off = 273.15 K is sourced to S087 through T_hi. jsonschema is not installed, so the schema was checked by hand only. The xi_g bounds leave out the two entries that fail in S087 S14."}

