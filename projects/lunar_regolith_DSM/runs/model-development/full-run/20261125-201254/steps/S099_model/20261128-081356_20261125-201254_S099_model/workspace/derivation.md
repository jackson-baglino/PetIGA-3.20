# 20261125-201254_S099_model

Run `20261128-081356_20261125-201254_S099_model` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Rewrite model.json as S098 did, with one change. S098 failed, so its content is restated. Fields: psi_s, phi, rho_v, T. Keep the laws, resolution lengths, bounds and mesh (h = 0.15 um, 600 x 320). Keep kappa_gmax = 1/R_gmin, H_g = 1 with its note, the S091 storage derivatives and the xi_g note (S098.Q1). Field bounds: psi_s and phi in [0,1], rho_v in [0, rho_i], T unbounded. Units: P_vs gets a 1 Pa param and T over a 1 K param in the log. Define rho_vs once and use it everywhere. Max/Min/Abs arguments share units. Field T is in K; the contract temperature is in deg C (output T - T_off, back map + T_off, T_off = 273.15 K). temp0 is in deg C. Provenance: the 30 in g_tl gets a named param with a source derive step; ell_st and ell_sl are derived functions; dimensional numbers use u_len. Each back map is written in full under its field's name, with no floor or clip active in the test ranges. THE CHANGE: S098's back maps for psi_s and phi gave NaN at pore_mask = 0 and 1e-12. rho_v and T were finite. Give psi_s and phi a 'grain_value' per the schema. Make their maps finite at pore_mask = 0, 1e-12, 1e-6 and 1e-3, for ice shares 0, 0.5 and 1. Suspect: a division by pore_mask or by a fraction that vanishes in a grain. Any guard must stay inactive in the test ranges. Check finiteness and a 20-state round trip yourself. No reserved names, no bare 'e'.  Your inputs are in inputs/: goal.md (the goal brief; section 7 defines the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads), model_example.json (a small valid example of the format only: heat conduction in one uniform material, with made-up properties), the chosen approach (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the grain geometry as the aux field pore_mask, the parameters, helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field.  Parameters: a number from parameters.json is a param whose value equals it; a number fixed by a derivation step is a param with its value and "source": "<derive step id>" (that step must be given as input and contain the number); a number from the literature is a param with its value and "source": "<read step id>:<claim id>" of a quote-checked claim whose quote contains that number (a power-of-ten unit conversion is allowed); the run temperature is read with "from": "temp0" (in degrees C); alpha_c and the contact angle theta (in radians) are params with "condition"; a numerical length is a param with "resolution": its derived bounds and its value rule as expressions in the params, its mesh rule (elements across one such length) and the derivation steps they come from. Only integers and simple fractions may appear bare; pi is available by name. Conditions and resolution lengths have no value in the file: the solver sets them for each simulation.  pore_mask is the gridded grain geometry (1 in the pore space, 0 in a grain), sampled at the mesh nodes; how the model uses it is yours. ice_fraction and gas_fraction are the local volume fractions of ice and gas, each between 0 and 1 with ice_fraction + gas_fraction <= 1 (the rest is grain); for a model with sharp interfaces they are 0 or 1. Inside a grain a field may have no meaning and a map may be 0/0 there: give such a field a 'grain_value' (its value where pore_mask = 0), which from_contract uses there and nowhere else; every contract map must give finite values where pore_mask = 0. Temperatures in the solver are in degrees C. Write each conserved quantity's equation per unit volume so that its F1 is the physical flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $u_{len}$ | length unit, one micrometer; every dimensional length is its stated micrometer number times u_len | $\mathrm{m}$ | 1e-06 | introduced |
| $P_u$ | pressure unit 1 Pa of the vapor-pressure fit | $\mathrm{Pa}$ | 1 | introduced |
| $T_u$ | temperature unit 1 K inside the logarithm of the vapor-pressure fit | $\mathrm{K}$ | 1 | introduced |
| $T_{off}$ | offset between the kelvin and Celsius scales, 273.15 K | $\mathrm{K}$ | 273 | introduced |
| $T_0$ | run temperature in K, temp0 + T_off | $\mathrm{K}$ | 200 | introduced |
| $P_{vs}(T)$ | saturation vapor pressure over flat ice (parameters.json law) | $\mathrm{Pa}$ | 0.055 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density m_w P_vs/(k_B T), defined once | $\mathrm{kg\,m^{-3}}$ | 6.2e-07 | introduced |
| $c_g$ | coefficient 30 of the tilt function g_tl (S087 S2) | 1 | 30 | introduced |
| $g'(\phi)$ | tilt function c_g phi^2 (1-phi)^2 | 1 | 1.9 | introduced |
| $f'(\phi)$ | double-well derivative 2 phi (1-phi)(1-2 phi) | 1 | 0.1 | introduced |
| $H_g$ | derivative of the a_g clamp, set to 1 (exact for 0 <= phi <= 1) | 1 | 1 | introduced |
| $\mathbf q_m$ | physical water flux psi J | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $p_w$ | clamped recovered sharpened indicator min(max((f_i+f_g-delta_w)/(1-delta_w),0),1) | 1 | 0.9 | introduced |
| $f_i$ | contract ice volume fraction | 1 | 0.4 | introduced |
| $f_g$ | contract gas volume fraction | 1 | 0.3 | introduced |
| $m_t$ | stored water per unit volume w(rho_i phi + a_g rho_v) | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $e_t$ | stored energy per unit volume C(T-T_0) + L_sub w a_g rho_v | $\mathrm{J\,m^{-3}}$ | 1e+03 | introduced |
| $h$ | mesh spacing 0.15 um | $\mathrm{m}$ | 1.5e-07 | introduced |
| $\ell_{st}$ | thin-feature upper bound of ell_s, 1.5978356 um (S091 S16) | $\mathrm{m}$ | 1.6e-06 | introduced |
| $\ell_{sl}$ | leak upper bound of ell_s, m_l xi_g (S091 S15) | $\mathrm{m}$ | 2.51e-06 | introduced |
| $\kappa_{g,max}$ | largest grain curvature 1/R_gmin | $\mathrm{m^{-1}}$ | 4e+05 | introduced |
| $R_m$ | water-mass residual | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 0.001 | introduced |
| $R_e$ | energy residual | $\mathrm{W\,m^{-3}}$ | 1e+03 | introduced |
| $R_\phi$ | phase-field residual | 1 | 0.01 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; the temperature range and conditions of the brief ($T$ from $-80$ to $0$ degC, $\alpha_c\in[10^{-4},1]$, $\theta\in[20^\circ,160^\circ]$).

## Derivation

### S1. Parameters with their provenance

Every number is a param. Values from parameters.json carry no source. Numbers fixed by S085, S087 or S091 carry that step as their source. Dimensional lengths are micrometer numbers times $u_{len}$. The 30 of $g'(\phi)$ is $c_g$ (S087 S2). $\alpha_c$ and $\theta$ are conditions, temp0 is read from the solver, and $W$, $\xi_g$, $\ell_s$ are resolution lengths. Expressions contain only integers, simple fractions and $\pi$.

$$
g'(\phi)=c_g\phi^2(1-\phi)^2,\ c_g=30\ (\text{S087}),\quad T_0=\mathrm{temp0}+T_{off},\quad \ell_{st}=1.5978356\,u_{len},\ \ell_{sl}=m_l\xi_g
$$

*Uses:* given, A1. *Operation:* declare each number as a param with value and source. *Checked by:* `check_names` in `scratch/check.py`: NAMES: manual structural check errors: [] ; expressions 96 ; undeclared [] ; function order violations [] ; non-integer bare numbers [] ; reserved [] ; duplicates [] ; bare e []

### S2. Material laws, rho_vs defined once

$P_{vs}$ uses the 1 Pa unit $P_u$ and $T/T_u$ in the logarithm. $\rho_{vs}$ is defined once and used in $U$, $\tau_\phi$, $\rho_{fl}$ and $G_{lim}$. The values reproduce S085 at 193.15 K and 611 Pa at 0 degC.

$$
P_{vs}=P_u\exp\Big(\frac{k_{p0}}{T}+k_{p1}+k_{p2}T+k_{p3}T^2+k_{p4}T^3+k_{p5}\ln\frac{T}{T_u}\Big),\ \rho_{vs}=\frac{m_wP_{vs}}{k_BT},\ D_v=D_{wa0}\Big(\frac{T}{T_{wa0}}\Big)^{n_{wa}}
$$

*Uses:* given. *Operation:* write the parameters.json laws as functions of the field $T$ in K. *Checked by:* `check_values` in `scratch/check.py`: VALUES T0=-80 C: P_vs=5.4851e-02 Pa rho_vs=6.1531e-07 D_v=1.1632e-05 d_0=1.3305e-09 ... ; T0=0 C: P_vs=6.1140e+02 Pa rho_vs=4.8498e-03

### S3. Field equations in the form F0 - div F1

I write the S078 residuals with the S087 functions. For water and energy, $F_0$ is minus the storage rate and $F_1$ is the physical flux, as in S078 S3. Expanding $F_0-\partial_xF_1$ in 1D gives exactly the S078 residuals.

$$
R_\phi=w\tau_\phi(\partial_t\phi+G_{lim})+\psi f'-\psi\lambda_cg'U-F_{wet}-\nabla\cdot(W^2\psi\nabla\phi),\ R_m=-\dot m-\nabla\cdot(\psi\mathbf J),\ R_e=-\dot e-\nabla\cdot(-k\nabla T+L_{sub}\psi\mathbf J)
$$

*Uses:* given, S1, S2. *Operation:* split each S078 residual into $F_0$ and $F_1$; compare symbolically in 1D. *Checked by:* `check_equations` in `scratch/check.py`: EQUATIONS: (F0 - d_x F1) - S078 residual, 1D: {'psi_s': 0, 'phi': 0, 'rho_v': 0, 'T': 0}

### S4. S091 storage derivatives

$F_0$ may contain only field time derivatives, so the storage rates use the chain-rule forms of S091 with $H_g=1$. On both branches of $S_m$ and for $0<\phi<1$ they equal the exact time derivatives, and energy minus latent heat reduces to sensible heat minus the ice latent term.

$$
\dot m-\partial_tm_t=0,\quad\dot e-\partial_te_t=0,\quad\dot e-L_{sub}\dot m=\dot C_t-L_{sub}\rho_i\partial_t(w\phi)
$$

*Uses:* given, S3. *Operation:* product and chain rule; symbolic comparison with $\partial_t m_t$, $\partial_t e_t$. *Checked by:* `check_storage` in `scratch/check.py`: STORAGE psi<1/2 and psi>1/2: dm_dt - d_t m_t = 0 ; dC_dt - d_t C_t = 0 ; de_dt - d_t e_t = 0 ; (de - L dm) - (...) = 0 ; dS_sh vs FD of S_sh: max error 1.3e-05

### S5. Units of every term

pint evaluates all 58 functions against their declared units. In each equation, $F_1/\mathrm m$ has the units of $F_0$. The arguments of Max, Min and Abs share units, with a literal 0 allowed. The contract maps, bounds, choices and test ranges all have the right units.

$$
[R_\psi]=[R_\phi]=1,\ [R_m]=\mathrm{kg\,m^{-3}s^{-1}},\ [R_e]=\mathrm{W\,m^{-3}}
$$

*Uses:* S2, S3, S4. *Operation:* pint evaluation of each expression tree. *Checked by:* `check_units` in `scratch/check.py`: UNITS: functions 58 ; equations F0 units, F1/m == F0: psi_s dimensionless True, phi dimensionless True, rho_v kg/m^3/s True, T kg/m/s^3 True ; mismatches: []

### S6. Back maps finite at small pore fractions

S098's $\psi_s$ map raised a negative $p_w$ to the power $1/m$ whenever $f_i+f_g<\delta_w$, which gives NaN. Its $\phi$ map was $0/0$ at $f_i+f_g=0$. Clamping $p_w$ to $[0,1]$ and using $\max(f_i+f_g,\delta_w)$ as the denominator makes both maps finite. Both guards are exact on every admissible state, because $w\ge\delta_w$ and $\psi_s\in[0,1]$.

$$
p_w=\min\Big(\max\Big(\frac{f_i+f_g-\delta_w}{1-\delta_w},0\Big),1\Big),\ \psi_s=\tfrac12(2\min(p_w,\tfrac12))^{\xi_g/\ell_s}+\tfrac12-\tfrac12(2-2\max(p_w,\tfrac12))^{\xi_g/\ell_s},\ \phi=\frac{f_i}{\max(f_i+f_g,\delta_w)}
$$

*Uses:* S3, A1. *Operation:* clamp the argument of the inverse sharpening; floor the denominator at $\delta_w$. *Checked by:* `check_contract` in `scratch/check.py`: CONTRACT finiteness: pore_mask 0, 1e-12, 1e-6, 1e-3 x ice share 0, 0.5, 1 (both as fractions of pore_mask and of w): non-finite: [] ; grain_value vs map at ice=gas=0: psi_s (0, 0.0), phi (0, 0.0) ; on psi_s in [0,1]: min of (p_w, 1 - p_w, w - delta_w) = 0.00e+00

### S7. 20-state round trip

I draw 20 random states from the test ranges and pass each through to_contract and then from_contract. Every field comes back to round-off, and no guard is active. $T$ goes to degC as $T-T_{off}$ and comes back as $T+T_{off}$.

$$
\max\frac{|\psi_s'-\psi_s|}{\psi_s}=3.1\times10^{-14},\ \max\frac{|\phi'-\phi|}{\phi}=2.1\times10^{-16},\ T'=T,\ \rho_v'=\rho_v
$$

*Uses:* S6. *Operation:* numerical composition of the forward and back maps. *Checked by:* `check_contract` in `scratch/check.py`: CONTRACT round trip (20 states): psi_s 3.1e-14, phi 2.1e-16, rho_v 0, T 0 ; guards inactive in all states: True

### S8. Resolution lengths and test ranges

$W=\xi_g=h$ and $\ell_s=\sqrt{2\delta_g/\kappa_{g,max}}$, each with one element per length. I write the bounds from S085, S087 and S091 using the derived functions $G_g$, $m_{ra}$, $\ell_{st}$ and $\ell_{sl}$. Each choice lies inside its bounds for all $T$, $\theta$ and $\alpha_c$. In the test ranges the tilt clip and the limiter are inactive.

$$
h\le W\le0.186\,\mu\mathrm m,\ h\le\xi_g\le0.1665\,\mu\mathrm m,\ h\le\ell_s=0.6124\,\mu\mathrm m\le\min(0.6124,\ell_{st},\ell_{sl}),\ |\lambda_cU|\le0.218<s_{cap}
$$

*Uses:* S1, S2, given. *Operation:* evaluate bounds and choices over the grid of conditions. *Checked by:* `check_resolution` in `scratch/check.py`: RESOLUTION: [lo, choice, hi] um: W [0.1500, 0.1500, 0.1859], xi_g [0.1500, 0.1500, 0.1665], ell_s [0.1500, 0.6124, 0.6124] ; m_sh = 4.0825 ; violations: [] ; G_g = 3.361208, m_ra = 3.753183

## Result

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Foot, angle-lower, Yu and grain-curvature bounds on $\xi_g$ | Recorded in the $\xi_g$ note, not written as bounds. The foot bound is singular at $\theta=\pi/2$; it is 0.177 µm at 20 degrees. The angle bound, 0.074 µm, is below $h$. The Yu and curvature bounds fail at $\xi_g=h$ (S087.Q1) and are test-geometry minimums. |
| The $\phi$ guard at pore fractions below $\delta_w$ | Below $\delta_w$ the map returns $f_i/\delta_w$; for example $10^{-6}$ instead of 1 at pore_mask $10^{-12}$. The model never produces such states, because $f_i+f_g=w\ge\delta_w$. |

## Questions

- {'to': 'foreman', 'text': 'The S098 model file and the text of S098.Q1 were not among my inputs, so I rebuilt the model from S078, S085, S087 and S091. Please confirm that these reconstruction choices match S098: (1) u_len = 1 um, so lengths are written as their micrometer numbers from the steps times u_len; (2) for the conserved equations, F0 = minus the storage rate and F1 = the physical flux (S078 S3; this is the opposite sign from the example file); (3) temp0 and T_off have units K; (4) ell_s has elements_per_length 1 (mesh rule ell_s >= h); (5) the xi_g bounds are heat, leak and xi_g <= ell_s only, with the foot, angle, Yu and curvature conditions in its note.'}
- {'to': 'foreman', 'text': 'The phi back map uses Max(ice_fraction + gas_fraction, delta_w). It is exact on every state the model can produce, but at pore_mask 1e-12 with an ice share of 1 it returns 1e-6, not 1. If the tests expect ice_fraction/(ice_fraction + gas_fraction) exactly at pore fractions below 1e-6, the guard needs a different form.'}

