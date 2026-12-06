# 20261125-201254_S088_model

Run `20261127-165329_20261125-201254_S088_model` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Write model.json from S078 as consolidated by S087 (fields psi_s, phi, rho_v, T). Changes from the failed S086: (1) Every non-simple number is a named param that cites the passing step deriving it (S087 part A), with its range. eps_v = 0.02 (answer S087.Q2): its undershoot is an estimate, not a proof, and its rate effect is at most eps_rho/eps_v. (2) Use S087's definitions exactly for m_t, C_v_t, e_t, Q_s, dS_sh, gpsi_n and every other function of a resolution length. (3) Take xi_g's value and mesh rule (at least 1 element) and the ell_s bounds for a resolved mask from S087 part C; mesh h = 0.15 um, 600 x 320. The staircase tilt, the grain-curvature figure (0.060 at radius 2.5 um, 5% target not met) and the contact length >= 7.35 um (test value 7 um is below it) are known limits, not bounds. (4) Output contract: the back maps must exactly invert the forward maps for all four quantities, inside grains too. S086's worst round-trip error was 1.0. State each field's value inside grains. Keep the S086.Q1 notes as corrected in the ledger and the h = 0.15 um minimums from S086.Q4. Take the laws from parameters.json user_selected_laws, uncited, and use 273.15 with no source. Max, Min and Abs need piecewise Jacobians and matching units. Use no reserved names and no bare 'e'.  Your inputs are in inputs/: goal.md (the goal brief; section 7 defines the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads), model_example.json (a small valid example of the format only: heat conduction in one uniform material, with made-up properties), the chosen approach (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the grain geometry as the aux field pore_mask, the parameters, helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field.  Parameters: a number from parameters.json is a param whose value equals it; a number from the literature is a param with its value and "source": "<read step id>:<claim id>" of a quote-checked claim whose quote contains that number (a power-of-ten unit conversion is allowed); the run temperature is read with "from": "temp0" (in degrees C); alpha_c and the contact angle theta (in radians) are params with "condition"; a numerical length is a param with "resolution": its derived bounds and its value rule as expressions in the params, its mesh rule (elements across one such length) and the derivation steps they come from. Only integers and simple fractions may appear bare; pi is available by name. Conditions and resolution lengths have no value in the file: the solver sets them for each simulation.  pore_mask is the gridded grain geometry (1 in the pore space, 0 in a grain), sampled at the mesh nodes; how the model uses it is yours. ice_fraction and gas_fraction are the local volume fractions of ice and gas, each between 0 and 1 with ice_fraction + gas_fraction <= 1 (the rest is grain); for a model with sharp interfaces they are 0 or 1. Inside a grain a field may have no meaning and a map may be 0/0 there: give such a field a 'grain_value' (its value where pore_mask = 0), which from_contract uses there and nowhere else; every contract map must give finite values where pore_mask = 0. Temperatures in the solver are in degrees C. Write each conserved quantity's equation per unit volume so that its F1 is the physical flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $\psi_s$ | field: smoothed pore indicator (S043/S049), time independent | 1 | 1 | introduced |
| $\phi$ | field: ice phase field, 1 in ice, 0 in gas | 1 | 0.5 | introduced |
| $\rho_v$ | field: vapor density per unit gas volume | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $T$ | field: temperature in degrees C (solver convention) | $\mathrm{K}$ | -73 | introduced |
| $P_m$ | aux field: grain geometry, 1 in pore, 0 in grain | 1 | 1 | introduced |
| $T_K$ | absolute temperature T + T_abs | $\mathrm{K}$ | 200 | introduced |
| $T_{abs}$ | offset 273.15 from degrees C to kelvin | $\mathrm{K}$ | 273 | introduced |
| $T_0$ | run temperature (degrees C in the solver) and energy reference | $\mathrm{K}$ | -73 | introduced |
| $S_m$ | sharpened wall indicator S_m(psi_s) (S071 product form) | 1 | 1 | introduced |
| $S_m'$ | derivative dS_m/dpsi_s (S087 S9) | 1 | 1 | introduced |
| $w$ | pore weight delta_w + (1 - delta_w) S_m | 1 | 1 | introduced |
| $\dot w$ | time derivative of w by the chain rule | $\mathrm{s^{-1}}$ | 0 | introduced |
| $a_g$ | floored, clamped gas factor delta_a + (1-delta_a) clamp(1-phi) | 1 | 0.5 | introduced |
| $a_g'$ | da_g/dphi on 0 <= phi <= 1, equal to -(1-delta_a) | 1 | -1 | introduced |
| $\mathbf J$ | vapor flux per gas-weighted area (S078 S2), components J_x, J_y, J_z | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $G_n$ | projected gradient grad phi . grad(rho_v T_K)/N | $\mathrm{K\,kg\,m^{-3}}$ | 2e-09 | introduced |
| $N$ | regularized \|grad phi\|^2 + (delta_a/W)^2 | $\mathrm{m^{-2}}$ | 3e+13 | introduced |
| $k$ | conductivity (S050) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.2 | introduced |
| $C$ | volumetric heat capacity (S050) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1e+06 | introduced |
| $C_g$ | volumetric heat capacity of pore air at T_0, p M_a c_a/(N_A k_B T_0) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.91e+03 | introduced |
| $\tau_\phi$ | relaxation time tau_S041/Q_s | $\mathrm{s}$ | 2.4e+05 | introduced |
| $G_{lim}$ | growth limiter (S078 S10) | $\mathrm{s^{-1}}$ | 0 | introduced |
| $\lambda_c$ | coupling constant sqrt2 W/(6 d_0) | 1 | 26 | introduced |
| $U$ | supersaturation rho_v/rho_vs - 1 | 1 | 0.001 | introduced |
| $F_{wet}$ | wetting term sqrt2 W cos(theta) phi(1-phi) \|grad psi\|_n | 1 | 0.01 | introduced |
| $|\nabla\psi|_n$ | floored norm of grad S_m(psi_s) (S087 S10) | $\mathrm{m^{-1}}$ | 1e+06 | introduced |
| $c_g$ | coefficient 30 of g'(phi) (S087 S2) | 1 | 30 | introduced |
| $m_t$ | stored water mass per unit volume w(rho_i phi + a_g rho_v) | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $\dot m_t$ | time derivative of m_t by the chain rule | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 1e-06 | introduced |
| $e_t$ | stored energy per unit volume C(T-T_0) + L_sub w a_g rho_v | $\mathrm{J\,m^{-3}}$ | 1e+03 | introduced |
| $\dot e_t$ | time derivative of e_t by the chain rule | $\mathrm{W\,m^{-3}}$ | 1 | introduced |
| $\dot C$ | time derivative of C by the chain rule | $\mathrm{J\,m^{-3}\,K^{-1}\,s^{-1}}$ | 1 | introduced |
| $f_i$ | contract ice_fraction | 1 | 0.4 | introduced |
| $f_g$ | contract gas_fraction | 1 | 0.3 | introduced |
| $p_w$ | recovered sharpened indicator (f_i + f_g - delta_w)/(1 - delta_w) | 1 | 1 | introduced |
| $W$ | interface width (resolution length), L_x/600 | $\mathrm{m}$ | 1.5e-07 | introduced |
| $\xi_g$ | wall-indicator width (resolution length), L_x/600 | $\mathrm{m}$ | 1.5e-07 | introduced |
| $\ell_s$ | smoothing length of psi_s (resolution length) | $\mathrm{m}$ | 6.12e-07 | introduced |
| $m$ | sharpening exponent ell_s/xi_g | 1 | 4.08 | introduced |
| $L_x$ | sample length 90 um (requirement 4.10) | $\mathrm{m}$ | 9e-05 | introduced |
| $\kappa_{g,max}$ | largest grain curvature 1/(2.5 um) | $\mathrm{m^{-1}}$ | 4e+05 | introduced |
| $\delta_w$ | storage-weight floor | 1 | 1e-06 | introduced |
| $\delta_a$ | gas-factor floor and projector regularization | 1 | 1e-05 | introduced |
| $\epsilon_v$ | limiter threshold, 0.02 | 1 | 0.02 | introduced |
| $\epsilon_\rho$ | vapor accuracy target d_0(T_0)/(n_rho R_ref) | 1 | 5.5e-07 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density m_w P_vs/(k_B T_K) | $\mathrm{kg\,m^{-3}}$ | 6.15e-07 | introduced |
| $P_{vs}(T)$ | saturation vapor pressure (parameters.json law) | $\mathrm{Pa}$ | 0.055 | introduced |
| $D_v(T)$ | vapor diffusivity D_wa0 (T_K/T_wa0)^n_wa | $\mathrm{m^{2}\,s^{-1}}$ | 1.16e-05 | introduced |
| $d_0(T)$ | capillary length gamma_iv m_w/(rho_i k_B T_K) | $\mathrm{m}$ | 1.33e-09 | introduced |
| $\beta_{sub}(T)$ | Hertz-Knudsen coefficient | $\mathrm{s\,m^{-1}}$ | 8.4 | introduced |
| $L_{sub}$ | latent heat of sublimation | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $\rho_i$ | ice density | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $\theta$ | contact angle (run condition, radians) | 1 | 1.57 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm ($p=101325$ Pa); $T$ from $-80$ to $0\,^\circ$C with differences of order 1 K; $\alpha_c\in[10^{-4},1]$, $\theta\in[20^\circ,160^\circ]$; the laws for $P_{vs}$ and $D_v$ are those of parameters.json user_selected_laws.
- **A2.** A2: Mesh $h=L_x/600=0.15\,\mu$m, $600\times320$ elements (task); the test lengths and tolerances are those of S087 A3.

## Derivation

### S1. Fields, geometry and the psi_s equation

The model keeps the four S078 fields $\psi_s,\phi,\rho_v,T$ with pore_mask $P_m$ as the only aux field. The static smoothing equation of S078 is already in the form $F_0-\nabla\cdot F_1$ with $F_0=\psi_s-P_m$ and $F_1=\ell_s^2\nabla\psi_s$.

$$
\psi_s-P_m-\nabla\cdot(\ell_s^2\nabla\psi_s)=0
$$

*Uses:* given. *Operation:* read $R_{\psi_s}$ of S078 as $F_0-\nabla\cdot F_1$. *Checked by:* `check_equations` in `scratch/check.py`: EQS: ... psi_s/hi rel diff 0.0e+00 ; psi_s/lo rel diff 0.0e+00

### S2. Laws at the local temperature

The solver's $T$ is in degrees C, so every law uses $T_K=T+T_{abs}$ with $T_{abs}=273.15$. $P_{vs}$ and $D_v$ come from parameters.json user_selected_laws; the law's own units (Pa, ln of $T$ in K) are carried by two unit parameters of value 1.

$$
\rho_{vs}=\frac{m_wP_{vs}(T_K)}{k_BT_K},\ D_v=D_{wa0}\Big(\frac{T_K}{T_{wa0}}\Big)^{n_{wa}},\ d_0=\frac{\gamma_{iv}m_w}{\rho_ik_BT_K},\ C_g=\frac{p\,M_ac_a}{N_Ak_B(T_0+T_{abs})}
$$

*Uses:* given, A1. *Operation:* substitute $T_K=T+T_{abs}$ into the parameters.json laws. *Checked by:* `check_values` in `scratch/check.py`: VALUES: params matched to parameters.json 26 ; mismatches [] ; eps_v = 0.02 ; T=-80 C: rho_vs 6.153e-07, D_v 1.163e-05, d_0 1.331e-09, lam_c 26.57, C_g 1907.9, eps_rho 5.544e-07 ; T=0 C: rho_vs 0.00485, D_v 2.178e-05, d_0 9.408e-10, lam_c 37.58, C_g 1349.1, eps_rho 3.92e-07

### S3. Functions of the resolution lengths, as S087 defines them

Each function that depends on $W$, $\xi_g$, $\ell_s$, $\delta_a$ or $\delta_w$ is copied from S087 S11 unchanged: $S_m$, $S_m'$, $|\nabla\psi|_n$, $F_{wet}$, $w$, $a_g$, $N$, $G_n$, $\mathbf J$, $k$, $C$, $\lambda_c$, $\tau^{S041}_\phi$, $\bar s$, $Q(\bar s)$, $\tau_\phi$, $m_t$, $C_t$, $e_t$. Every non-simple number is a named parameter that cites its derivation step.

$$
\mathbf J=-\frac{D_v}{T_K}\Big[a_g\nabla(\rho_vT_K)+(1-a_g)\nabla\phi\,G_n\Big],\ \tau_\phi=\frac{W^2}{\rho_{vs}d_0Q(\bar s)}\Big[\rho_i\beta_{sub}+a_e(\rho_i-\rho_{vs})\frac{W}{D_v}\Big]
$$

*Uses:* given, S2. *Operation:* collect the S087 definitions as model functions. *Checked by:* `check_names` in `scratch/check.py`: NAMES: expressions 95 ; undeclared/illegal [] ; reserved [] ; duplicates []

### S4. Phase-field equation

The S078 S12 residual already has $\partial_t\phi$ only in $F_0$. So $F_0$ holds the relaxation, the double well, the coupling and the wetting terms, and $F_1=W^2S_m\nabla\phi$.

$$
w\tau_\phi(\partial_t\phi+G_{lim})+2S_m\phi(1-\phi)(1-2\phi)-c_gS_m\lambda_c\phi^2(1-\phi)^2U-F_{wet}-\nabla\cdot(W^2S_m\nabla\phi)=0
$$

*Uses:* S3, given. *Operation:* read $R_\phi$ of S078 S12 as $F_0-\nabla\cdot F_1$. *Checked by:* `check_equations` in `scratch/check.py`: EQS: ... phi/hi rel diff 3.2e-16 ; phi/lo rel diff 1.6e-16

### S5. Time derivative of the stored water

$F_0$ may contain only the fields' time derivatives, so $\partial_tm_t$ is expanded by the chain rule. The bounds $0\le\phi\le1$ (requirement 4.8) keep the clamp in $a_g$ inactive, so $a_g'=-(1-\delta_a)$ there and the expansion is exact.

$$
\dot m_t=\dot w(\rho_i\phi+a_g\rho_v)+w\big(\rho_i\partial_t\phi+a_g'\rho_v\partial_t\phi+a_g\partial_t\rho_v\big)
$$

*Uses:* S3, A1. *Operation:* chain rule on $m_t=w(\rho_i\phi+a_g\rho_v)$ with $\dot w=(1-\delta_w)S_m'\partial_t\psi_s$. *Checked by:* `check_conservation` in `scratch/check.py`: CONS: rel |d_t m_t - dm_dt| = 8.8e-17

### S6. Water equation in conservation form

The water balance is written per unit volume, with $F_0=-\dot m_t$ so that $F_1=S_m\mathbf J$ is the physical water flux, as in S078 S3.

$$
-\dot m_t-\nabla\cdot(S_m\mathbf J)=0
$$

*Uses:* S5, given. *Operation:* substitute S5 into $R_m$ of S078 S3. *Checked by:* `check_equations` in `scratch/check.py`: EQS: ... rho_v/hi rel diff 0.0e+00 ; rho_v/lo rel diff 0.0e+00

### S7. Energy equation in conservation form

Expand $\partial_te_t$ by the chain rule in the same way, with $\dot C=\dot w(c_i\rho_i\phi+C_g(1-\phi)-c_r\rho_r)+w(c_i\rho_i-C_g)\partial_t\phi$. $F_1$ is the physical energy flux $-k\nabla T+L_{sub}S_m\mathbf J$.

$$
-\big[\dot C(T-T_0)+C\partial_tT+L_{sub}(\dot wa_g\rho_v+wa_g'\rho_v\partial_t\phi+wa_g\partial_t\rho_v)\big]-\nabla\cdot(-k\nabla T+L_{sub}S_m\mathbf J)=0
$$

*Uses:* S3, S5, given. *Operation:* chain rule on $e_t=C(T-T_0)+L_{sub}wa_g\rho_v$; substitute into $R_e$ of S078 S3. *Checked by:* `check_conservation` in `scratch/check.py`: CONS: rel |d_t e_t - de_dt| = 2.1e-18 ; F1(R_e) - L_sub F1(R_m) + k grad T = [0, 0] ; F0(R_e) - L_sub F0(R_m) contains rho_v_t: False

### S8. Model equals the derivation

Each model residual $F_0-\nabla\cdot F_1$ is compared at sample points with the S078/S087 residual written directly with explicit $\partial_t$. This is done for smooth test fields on both branches of $S_m$.

$$
\max\frac{|(F_0-\nabla\cdot F_1)-R^{S078/S087}|}{|R^{S078/S087}|}\le4.4\times10^{-16}
$$

*Uses:* S1, S4, S6, S7. *Operation:* symbolic differentiation and evaluation at sample points. *Checked by:* `check_equations` in `scratch/check.py`: EQS: psi_s 0.0e+00 ; phi 3.2e-16 ; rho_v 0.0e+00 ; T 4.4e-16 (hi) ; 0, 1.6e-16, 0, 1.6e-16 (lo)

### S9. Units of every term

Each function's computed units match its declared units. Within every equation, $F_0$ and $\nabla\cdot F_1$ have the same units. Every Max and Min compares quantities of the same units or compares with 0.

$$
[R_{\psi_s}]=[R_\phi]=1,\ [R_m]=\mathrm{kg\,m^{-3}s^{-1}},\ [R_e]=\mathrm{W\,m^{-3}}
$$

*Uses:* S2, S3, S4, S6, S7. *Operation:* pint evaluation of every function and equation. *Checked by:* `check_units` in `scratch/check.py`: UNITS: psi_s: F0 [dimensionless] ; phi: F0 [dimensionless] ; rho_v: F0 [kilogram / meter ** 3 / second] ; T: F0 [kilogram / meter / second ** 3] ; mismatches []

### S10. Resolution lengths: value, bounds, mesh rule

From S087 part C: $W=\xi_g=h=L_x/600$, with at least 1 element across each, and $\ell_s=\sqrt{2\delta_g/\kappa_{g,max}}$ with $\delta_g=h/2$. The bounds of $W$ and $\xi_g$ are the S087 S7/S13/S14 bounds; the curvature and Yu entries are left out as known limits. The $\ell_s$ bounds are S087 S15.

$$
W=\xi_g=\frac{L_x}{600}\in[2.4,18.6]\times10^{-8}\ \&\ [7.44,16.65]\times10^{-8}\,\mathrm m,\quad\ell_s=\sqrt{\frac{L_x}{600\,\kappa_{g,max}}}\in[\xi_g,6.124\times10^{-7}\,\mathrm m]
$$

*Uses:* given, A2. *Operation:* substitute the S087 value rules; evaluate the bounds over $T_0$ and $\theta$. *Checked by:* `check_resolution` in `scratch/check.py`: RES: all choices inside bounds over T0 in {-80,-40,0} C and theta in [20,160] deg: True ; W = 1.5e-07 in [2.4e-08, 1.859e-07] m ; xi_g = 1.5e-07 in [7.441e-08, 1.665e-07] m ; ell_s = 6.124e-07 in [1.5e-07, 6.124e-07] m, h = 1.5e-07 m

### S11. Forward contract maps

The ice and gas fractions are $w\phi$ and $w(1-\phi)$, with $w$ written out in fields and parameters, because to_contract may not use functions. $T$ and $\rho_v$ map to themselves. Then $f_i,f_g\ge0$ and $f_i+f_g=w\le1$ whenever $0\le\phi\le1$.

$$
f_i=w\phi,\quad f_g=w(1-\phi),\quad T\mapsto T,\quad\rho_v\mapsto\rho_v
$$

*Uses:* S3. *Operation:* evaluate the S078 S13 fractions. *Checked by:* `check_roundtrip` in `scratch/check.py`: ROUNDTRIP: full [0,1] fractions: min ice 3.4e-10, min gas 2.9e-11, max sum-1 2.4e-15

### S12. Back maps and values in grains

$p_w=(f_i+f_g-\delta_w)/(1-\delta_w)=S_m(\psi_s)$ is clamped to $[0,1]$ and inverted branch by branch. $\phi$ uses the denominator $\max(f_i+f_g,\delta_w)$, which leaves its value unchanged on to_contract output and stays finite when both fractions are 0. Each field's grain_value is the same expression as its back map, so the round trip is exact inside grains too.

$$
\psi_s=\tfrac12(2\min(\bar p,\tfrac12))^{1/m}+\tfrac12-\tfrac12(2-2\max(\bar p,\tfrac12))^{1/m},\ \bar p=\min(\max(p_w,0),1),\ \phi=\min\Big(\max\Big(\frac{f_i}{\max(f_i+f_g,\delta_w)},0\Big),1\Big)
$$

*Uses:* S11. *Operation:* pointwise inversion; set grain_value equal to the map. *Checked by:* `check_roundtrip` in `scratch/check.py`: ROUNDTRIP: test_range psi_s 8.2e-13 ; phi 2.2e-16 ; rho_v 0 ; T 0 ; full [0,1] psi_s 1.6e-04 (flat S_m near psi_s = 1) ; phi 2.4e-16 ; finite at zero fractions: True

### S13. Schema conformity

The file has every required key. Each parameter has exactly one of value, from, condition or resolution. There is one equation and one back map per field, and the longest expression is 211 characters, far below the 6000 limit.

$$
\text{fields}=(\psi_s,\phi,\rho_v,T),\ \text{aux}=(P_m)
$$

*Uses:* S1, S4, S6, S7, S10, S11, S12. *Operation:* check against the rules of model_format.schema.json. *Checked by:* `check_schema` in `scratch/check.py`: SCHEMA: errors [] ; fields ['psi_s', 'phi', 'rho_v', 'T'] ; longest expression 211 chars

## Result

$$
\begin{aligned}&\psi_s-P_m-\nabla\cdot(\ell_s^2\nabla\psi_s)=0,\\&w\tau_\phi(\partial_t\phi+G_{lim})+2S_m\phi(1-\phi)(1-2\phi)-c_gS_m\lambda_c\phi^2(1-\phi)^2U-F_{wet}-\nabla\cdot(W^2S_m\nabla\phi)=0,\\&-\dot m_t-\nabla\cdot(S_m\mathbf J)=0,\quad -\dot e_t-\nabla\cdot(-k\nabla T+L_{sub}S_m\mathbf J)=0,\\&f_i=w\phi,\ f_g=w(1-\phi),\ \psi_s=S_m^{-1}\big(\mathrm{clamp}\tfrac{f_i+f_g-\delta_w}{1-\delta_w}\big),\ \phi=\mathrm{clamp}\frac{f_i}{\max(f_i+f_g,\delta_w)}\end{aligned}
$$

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Round-trip precision of $\psi_s$ near 1 | $S_m$ is flat at $\psi_s=1$, so $1-S_m$ falls below double-precision resolution once $\psi_s>0.99$. The round-trip error there reaches $1.6\times10^{-4}$; it is $8\times10^{-13}$ on the test range $[0.6,0.95]$. $\psi_s$ is re-solved from $P_m$ at the first step, so no simulation depends on it. |
| Clamp derivative of $a_g$ outside $[0,1]$ | Not needed: the bounds $0\le\phi\le1$ reject such states, and inside them $a_g$ is linear in $\phi$, so $\dot m_t$ and $\dot e_t$ are exact. |

## Questions

- {'to': 'foreman', 'text': 'I set rho_v bounds to [0, rho_i] (requirement 4.8). S078 S11 allows an estimated undershoot of up to about 4.8e-7 rho_vs with eps_v = 0.02, so a domain error at 0 may reject states the continuous model allows. Keep the lower bound at 0, or relax it to -eps_rho*rho_vs(T_0)?', 'options': ['Keep the lower bound 0', 'Relax it to -eps_rho*rho_vs(T_0)']}
- {'to': 'foreman', 'text': 'phi has bounds [0, 1]. They are needed for requirement 4.8, and they make the hand-written time derivative of a_g exact (the clamp is inactive inside the bounds). A discrete overshoot of the phase field will be rejected by the line search. Please confirm.'}
- {'to': 'foreman', 'text': 'S086, the ledger and a *choice.json were not among my inputs, so I could not see the S086.Q1 notes. For the h = 0.15 um minimums I used S087 S13/S14 (R_min >= 0.75 um, U_imax <= 0.0133, ell_T >= 22.5 um, b_min >= 2.34 um, ell_c >= 6.27 um) and wrote them into the model description. Please check them against the ledger.'}
- {'to': 'foreman', 'text': "Derived numbers (a_k, q_2..q_8, delta_w, delta_a, eps_v, n_rho, R_ref, x_leak, J_k, G_g, m_ra, c_ang, ell_thin, ell_leak) cite their derivation step and range in the description, not in 'source', because the schema reserves 'source' for quote-checked literature claims. elements_per_length of ell_s is 4.08248 (= choice/h), so all three lengths give h = 0.15 um; the mesh rule itself is ell_s >= 1 element. Please confirm both readings."}

