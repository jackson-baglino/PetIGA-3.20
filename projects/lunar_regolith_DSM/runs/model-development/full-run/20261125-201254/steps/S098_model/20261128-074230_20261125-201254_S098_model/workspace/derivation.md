# 20261125-201254_S098_model

Run `20261128-074230_20261125-201254_S098_model` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Write model.json from S078, S085, S087, S091 (S092-S097 failed; do not reproduce them). Fields psi_s, phi, rho_v, T. Keep laws, resolution lengths, bounds, mesh (h = 0.15 um, 600 x 320), R_gmin and kappa_gmax = 1/R_gmin, H_g = 1 with its note, S091 storage derivatives, xi_g notes (answer S095.Q1), field bounds (answer S095.Q2). Fixes from past grader messages: (1) Units: P_vs from user_selected_laws with a 1 Pa param and T over a 1 K param in the log. Define rho_vs once as a vapor density; use it wherever rho_v is compared or combined (U_s, tau_S041, G_lim, s_bar). Max/Min/Abs arguments share units. temp0 is in deg C; convert with a param T_off = 273.15 K. T and contract temperature in kelvin. (2) Provenance: the 30 in g_tl is a named param whose source is the input derive step containing it. Write ell_st and ell_sl as derived functions of declared quantities, per S091, not bare numbers. Give dimensional constants units via a 1 m param (u_len), or derived expressions where a definition exists. Change no value. (3) Round trip (worst error 1.0: a back map evaluated to 0): write each field's back map in full, in outputs and pore_mask, under the field's own name. No undeclared intermediate names. No floor or clip active in the test ranges: psi_s [3/5, 9/10], phi [1/5, 4/5], T = (temp0 in K) +- dT_s/20, rho_v = rho_vs(temp0 in K)(1 +- 1e-3). Check units and a 20-state round trip yourself before returning. No reserved names, no bare 'e'.  Your inputs are in inputs/: goal.md (the goal brief; section 7 defines the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads), model_example.json (a small valid example of the format only: heat conduction in one uniform material, with made-up properties), the chosen approach (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the grain geometry as the aux field pore_mask, the parameters, helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field.  Parameters: a number from parameters.json is a param whose value equals it; a number fixed by a derivation step is a param with its value and "source": "<derive step id>" (that step must be given as input and contain the number); a number from the literature is a param with its value and "source": "<read step id>:<claim id>" of a quote-checked claim whose quote contains that number (a power-of-ten unit conversion is allowed); the run temperature is read with "from": "temp0" (in degrees C); alpha_c and the contact angle theta (in radians) are params with "condition"; a numerical length is a param with "resolution": its derived bounds and its value rule as expressions in the params, its mesh rule (elements across one such length) and the derivation steps they come from. Only integers and simple fractions may appear bare; pi is available by name. Conditions and resolution lengths have no value in the file: the solver sets them for each simulation.  pore_mask is the gridded grain geometry (1 in the pore space, 0 in a grain), sampled at the mesh nodes; how the model uses it is yours. ice_fraction and gas_fraction are the local volume fractions of ice and gas, each between 0 and 1 with ice_fraction + gas_fraction <= 1 (the rest is grain); for a model with sharp interfaces they are 0 or 1. Inside a grain a field may have no meaning and a map may be 0/0 there: give such a field a 'grain_value' (its value where pore_mask = 0), which from_contract uses there and nowhere else; every contract map must give finite values where pore_mask = 0. Temperatures in the solver are in degrees C. Write each conserved quantity's equation per unit volume so that its F1 is the physical flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $T_0$ | run temperature in kelvin, temp0 + T_off; energy reference | $\mathrm{K}$ | 200 | introduced |
| $T_{off}$ | offset from degrees C to kelvin (273.15 K) | $\mathrm{K}$ | 273 | introduced |
| $P_{vs}(T)$ | saturation vapor pressure over flat ice (parameters.json law) | $\mathrm{Pa}$ | 0.16 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density m_w P_vs/(k_B T) | $\mathrm{kg\,m^{-3}}$ | 1.8e-06 | introduced |
| $P_{ref}$ | the 1 Pa prefactor of the vapor-pressure law | $\mathrm{Pa}$ | 1 | introduced |
| $T_u$ | the 1 K unit inside the logarithm of the vapor-pressure law | $\mathrm{K}$ | 1 | introduced |
| $\Delta T_s$ | largest temperature difference in one sample, 1 K (test_range only) | $\mathrm{K}$ | 1 | introduced |
| $h$ | mesh spacing, 0.15 um (600 x 320 elements) | $\mathrm{m}$ | 1.5e-07 | introduced |
| $R_{g,min}$ | smallest grain radius; kappa_gmax = 1/R_gmin | $\mathrm{m}$ | 2.5e-06 | introduced |
| $v_k$ | Newton iterates for v = b_min/ell_st | 1 | 3.13 | introduced |
| $r$ | delta_g/b_min, parameter of the thin-feature equation | 1 | 0.015 | introduced |
| $A(v)$ | wall shift over ell, v/2 - arccosh(e^{v/2}/2) | 1 | 0.047 | introduced |
| $\ell_{st}$ | thin-feature upper bound on ell_s (S091 S16) | $\mathrm{m}$ | 1.6e-06 | introduced |
| $\ell_{sl}$ | leak upper bound on ell_s, m_l xi_g | $\mathrm{m}$ | 2.51e-06 | introduced |
| $m_l$ | largest sharpening exponent passing the leak law (S091) | 1 | 16.7 | introduced |
| $\nabla(\rho_vT)$ | gradient of rho_v T, components gq_x, gq_y, gq_z | $\mathrm{K\,kg\,m^{-4}}$ | 0.001 | introduced |
| $H_g$ | derivative of the a_g clamp, set to 1 (S091) | 1 | 1 | introduced |
| $\dot w$ | chain-rule time derivative of the storage weight | $\mathrm{s^{-1}}$ | 0 | introduced |
| $\dot m$ | time derivative of stored water mass | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 0.001 | introduced |
| $\dot C_t$ | time derivative of sensible heat | $\mathrm{W\,m^{-3}}$ | 1e+03 | introduced |
| $\dot e$ | time derivative of stored energy | $\mathrm{W\,m^{-3}}$ | 1e+03 | introduced |
| $f'(\phi)$ | double-well derivative 2 phi(1-phi)(1-2phi) | 1 | 0.1 | introduced |
| $g'(\phi)$ | tilt derivative c_g phi^2(1-phi)^2 | 1 | 1.5 | introduced |
| $c_g$ | the 30 in g'(phi) (S087 S2) | 1 | 30 | introduced |
| $G_g$ | gas-gradient coefficient, closed form in k_i/k_a (S091 S12) | 1 | 3.36 | introduced |
| $m_{ra}$ | grain-air resistance coefficient, closed form (S091 S13) | 1 | 3.75 | introduced |
| $c_{ex}$ | angle-error coefficient (pi^2-6) ln2/12 (S091 S14) | 1 | 0.224 | introduced |
| $\epsilon_\theta$ | allowed contact-angle error, 2 deg = pi/90 | 1 | 0.0349 | introduced |
| $\psi_s(f_i,f_g)$ | back map of psi_s from the contract fractions | 1 | 0.8 | introduced |
| $p_w$ | recovered sharpened indicator (f_i+f_g-delta_w)/(1-delta_w) | 1 | 0.9 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from 193.15 to 273.15 K with differences up to 1 K; $\alpha_c\in[10^{-4},1]$; $\theta\in[20^\circ,160^\circ]$.
- **A2.** A2: The field $T$ and the contract temperature are in kelvin (work-order fix 1); temp0 is in degrees C and $T_0=\mathrm{temp0}+T_{off}$.
- **A3.** A3: Answer to S095.Q1 (its text was not passed): the failing $\xi_g$ entries and the foot bound are stated as test-geometry minimums in the $\xi_g$ note, not in `bounds`; no value is changed.
- **A4.** A4: Answer to S095.Q2 (its text was not passed): bounds $\psi_s,\phi\in[0,1]$, $\rho_v\in[0,\rho_i]$; no bound on $T$.
- **A5.** A5: The mesh is $h=0.15\,\mu$m with $600\times320$ elements; $W=\xi_g=h$ and $\ell_s=\sqrt{2(h/2)R_{g,min}}$, with one element per length.

## Derivation

### S1. Parameters and their provenance

Every number in model.json is a param. Values from parameters.json are copied unchanged, including the 1 Pa prefactor $P_{ref}$ and the 1 K unit $T_u$ of the vapor-pressure law, and $T_{off}=273.15$ K. Numbers fixed by derivation steps carry `source` S085, S087 or S091; each step contains its number. That includes $c_g=30$, $h=0.15\,\mu$m, $R_{g,min}=2.5\,\mu$m, $m_l=16.721$ and $x_{leak}=15.614$. $\alpha_c$ and $\theta$ are conditions, and temp0 is read with `from`.

$$
T_0=\mathrm{temp0}+T_{off},\quad c_g=30\ (\mathrm{S087}),\quad h=0.15\,\mu\mathrm m,\quad \kappa_{g,max}=1/R_{g,min}
$$

*Uses:* given. *Operation:* copy values; attach sources. *Checked by:* `check_values` in `scratch/check.py`: VALUES: m_sh 4.08248, a_e 0.553892, kappa_gmax 400000.0, delta_g 7.5e-08, eps_rho 5.35396e-07, W 1.5e-07, xi_g 1.5e-07, ell_s 6.12372e-07 ; G_g = 3.36120802 (S091 3.36120802) ; m_ra = 3.75318304 (S091 3.75318304) ; c_ex = 0.2235171 (S091 0.2235171)

### S2. Material laws with explicit units

$P_{vs}$ follows the parameters.json law, with $P_{ref}$ in front and $T/T_u$ inside the logarithm, so every argument is dimensionless. $\rho_{vs}$ is defined once as a vapor density and used in $U_s$, $\tau^{S041}_\phi$, $\rho_{fl}$, $G_{lim}$ and $\bar s$.

$$
P_{vs}=P_{ref}\exp\Big(\tfrac{k_{p0}}{T}+k_{p1}+k_{p2}T+k_{p3}T^2+k_{p4}T^3+k_{p5}\ln\tfrac{T}{T_u}\Big),\ \rho_{vs}=\frac{m_wP_{vs}}{k_BT},\ D_v=D_{wa0}\Big(\frac{T}{T_{wa0}}\Big)^{n_{wa}}
$$

*Uses:* S1, given. *Operation:* write the laws as functions of the field T. *Checked by:* `check_units` in `scratch/check.py`: UNITS: problems: none ; typical rho_vs = 1.7666e-06 kg/m^3 (200 K)

### S3. Resolution lengths with derived bounds

$W$, $\xi_g$ and $\ell_s$ are resolution params. Their value rules are $W=\xi_g=h$ and $\ell_s=\sqrt{2(h/2)R_{g,min}}$, with one element per length. Their bounds are the S085/S087/S091 entries, written in params with the S091 closed forms of $G_g$, $m_{ra}$ and $c_{ex}$. The $\xi_g$ entries that fail or divide by $|\cos\theta|$ are stated in the param note.

$$
h\le W\le\min\Big(\sqrt{\epsilon_\chi}R_{min},\tfrac{6s_{cap}d_0(T_{hi})}{\sqrt2U_{i,max}},\tfrac{\epsilon_q\ell_T}{2J_k(1-k_a/k_i)},\tfrac{\epsilon_q\ell_T}{2G_g}\Big),\ \max(h,\tfrac{c_{ex}\cos^2\theta W^2\chi_c}{\epsilon_\theta\sin\theta})\le\xi_g\le\min(\tfrac{\epsilon_q\ell_T}{2m_{ra}},\tfrac{b_{min}}{x_{leak}},\ell_s),\ \max(h,\xi_g)\le\ell_s\le\min(\sqrt{2\delta_g/\kappa_{g,max}},m_l\xi_g)
$$

*Uses:* S1. *Operation:* collect the bounds as Max/Min expressions in the params. *Checked by:* `check_resolution` in `scratch/check.py`: RES: W lo=1.5000e-07 choice=1.5000e-07 hi=1.8595e-07 ; xi_g lo=1.5000e-07 hi=1.6653e-07 ; ell_s lo=1.5000e-07 choice=6.1237e-07 hi=6.1237e-07 ; every choice within its bounds for T in {-80,-40,0} C, theta 20-160 deg, alpha_c 1e-4..1

### S4. ell_st as a derived function

The thin-feature bound is the root of the S091 S16 slab-shift equation, which has no closed form. With $v=b_{min}/\ell$ and $r=\delta_g/b_{min}$, the equation becomes $A(v)=rv$. Five Newton steps from $v_0=\ln(1/r)$ are written as named functions, so $\ell_{st}=b_{min}/v_5$; also $\ell_{sl}=m_l\xi_g$.

$$
A(v)=\frac v2-\mathrm{arccosh}\Big(\frac{e^{v/2}}2\Big)=rv,\quad v_{k+1}=v_k-\frac{\ln A(v_k)-\ln(rv_k)}{A'(v_k)/A(v_k)-1/v_k},\quad \ell_{st}=\frac{b_{min}}{v_5}
$$

*Uses:* S1, given. *Operation:* change of variable; Newton's method. *Checked by:* `check_ellst` in `scratch/check.py`: ELLST: v_k = 4.1997, 3.0805, 3.12907, 3.129233071, 3.129233072881, 3.129233072881 ; ell_st = 1.5978355985e-06 m ; bisection rel diff 2.7e-16 ; S091 1.5978356 um ; ell_sl = 2.5081e-06 m

### S5. Storage derivatives of S091

The $F_0$ terms of the water and energy equations are S091's chain-rule derivatives, with $\dot w=(1-\delta_w)S_m'\partial_t\psi_s$. $H_g=1$ is exact on the admitted states $0\le\phi\le1$ (S091 S3, S7); the note is in its description.

$$
\dot m=\dot w(\rho_i\phi+a_g\rho_v)+w(\rho_i\partial_t\phi-(1-\delta_a)H_g\rho_v\partial_t\phi+a_g\partial_t\rho_v),\ \dot e=\dot C_t+L_{sub}[\dot wa_g\rho_v-w(1-\delta_a)H_g\rho_v\partial_t\phi+wa_g\partial_t\rho_v]
$$

*Uses:* given, S1. *Operation:* product and chain rule (S091 S4-S6). *Checked by:* `check_equations` in `scratch/check.py`: EQS: F0(rho_v) vs d_t m_t 3.5e-18 ; F0(T) vs d_t e_t 1.9e-16 ; (de_dt - L_sub dm_dt) - (dC_dt - L_sub rho_i d_t(w phi)) = 0

### S6. Four equations in F0 - div F1 form

The S078 residuals are written per unit volume, with F1 equal to minus the physical flux, as in the format example. The phase-field equation keeps S078 S12 with S087's floored wetting term.

$$
\psi_s-P_m-\nabla\cdot(\ell_s^2\nabla\psi_s)=0,\ w\tau_\phi(\partial_t\phi+G_{lim})+\psi f'-\psi\lambda_cg'U-F_{wet}-\nabla\cdot(W^2\psi\nabla\phi)=0,\ \dot m-\nabla\cdot(-\psi\mathbf J)=0,\ \dot e-\nabla\cdot(k\nabla T-L_{sub}\psi\mathbf J)=0
$$

*Uses:* S2, S5, given. *Operation:* rewrite S078 R_psi, R_phi, R_m, R_e. *Checked by:* `check_equations` in `scratch/check.py`: EQS: F0(psi_s) 0 ; F1(psi_s) 0 ; F0(phi) vs S078 R_phi 9.6e-25 ; F1(phi) 0 ; F1(rho_v) vs -S_sh J [0,0,0] ; F1(T) vs k grad T - L S_sh J [0,0,0]

### S7. Units of every term

pint evaluates every function, $F_0$, $\nabla\cdot F_1$, bound, test range and contract map. Max/Min arguments share units, and every exp, log and cos argument is dimensionless.

$$
[R_{\psi_s}]=[R_\phi]=1,\ [R_m]=\mathrm{kg\,m^{-3}s^{-1}},\ [R_e]=\mathrm{W\,m^{-3}},\ [W]=[\xi_g]=[\ell_s]=\mathrm m
$$

*Uses:* S2, S3, S6. *Operation:* pint evaluation term by term. *Checked by:* `check_units` in `scratch/check.py`: UNITS: psi_s dimensionless True ; phi dimensionless True ; rho_v kg/m^3/s True ; T Pa/s (= W/m^3) True ; problems: none

### S8. Output contract and round trip

Forward maps are $f_i=w\phi$ and $f_g=w(1-\phi)$, with $T$ and $\rho_v$ unchanged. Back maps are written in full under each field's own name. Both stay finite in grains because $f_i+f_g=w\ge\delta_w$.

$$
\psi_s=\tfrac12(2\min(p_w,\tfrac12))^{1/m}+\tfrac12-\tfrac12(2-2\max(p_w,\tfrac12))^{1/m},\ p_w=\frac{f_i+f_g-\delta_w}{1-\delta_w},\ \phi=\frac{f_i}{f_i+f_g}
$$

*Uses:* S6, given. *Operation:* invert pointwise (S078 S13). *Checked by:* `check_roundtrip` in `scratch/check.py`: ROUNDTRIP: 20 states, worst relative error 1.32e-15 (psi_s) ; back maps equal to 0: [] ; grain point back maps finite

### S9. Field bounds and test ranges

The bounds are $\psi_s,\phi\in[0,1]$ and $\rho_v\in[0,\rho_i]$, from requirement 4.8; $T$ has none. Test ranges follow the work order, written in params. In them no floor or clip of the equations is active.

$$
\max|\lambda_cU|=0.21<s_{cap},\quad\min\rho_v/\rho_{fl}=1.8\times10^6>1,\quad \epsilon_v\rho_{vs}/\rho_v-1\le-0.999<0
$$

*Uses:* S6, S8. *Operation:* evaluate every kink at 200 random test states. *Checked by:* `check_kinks` in `scratch/check.py`: KINKS: max |lam_c U| 0.2115 ; min rho_v/rho_fl 1.799e6 ; max limiter argument -0.999 ; a_g clamp inactive

## Result

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Thin-feature bound $\ell_{st}$ in the $\ell_s$ bounds | It is implicit, so it is given as the function ell_st (1.598 µm), not in the bounds. It doesn't bind: the curved-wall bound, 0.612 µm, is smaller. |
| Contact-foot $\xi_g$ bound | It divides by $\|\cos\theta\|$, which is 0 at 90°. It holds for $\ell_c\ge6.27\,\mu$m, as stated in the note. |
| $\ell_s\ge0.747h$ area-fraction tilt bound | Not binding: the mesh rule $\ell_s\ge h$ is stronger (S087 S15). |

## Questions

- {'to': 'foreman', 'text': 'S095 was not passed, so I answered its questions from my own reading. Q1: the xi_g note gives xi_g kappa_gmax <= 0.05 (needs grain radius >= 3.0 um) and the Yu trend (needs ell_c >= 7.35 um) as test-geometry minimums. The foot bound is in the note too. No value changed. Q2: bounds are psi_s, phi in [0,1] and rho_v in [0, rho_i]; T has no bound. Please confirm that these match S095.'}
- {'to': 'foreman', 'text': 'Fix (1) puts T and the contract temperature in kelvin, but the schema says T is in degrees C in this solver. If the solver passes boundary or initial temperatures in degrees C, they will be wrong by 273.15 K. Please confirm that kelvin is right.'}
- {'to': 'foreman', 'text': 'The rho_v lower bound of 0 makes any negative trial value a SNES domain error. S078 S11 estimates that the G_lim floor can push rho_v about 1e-5 rho_vs below zero, so the line search may back off there. Keep the bound at 0?'}

