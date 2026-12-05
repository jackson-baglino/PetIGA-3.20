# 20261125-201254_S201_model

Run `20261201-184118_20261125-201254_S201_model` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Write model.json from the S180 model plus exactly the edits derived in S200 and listed in S200.Q3. Change nothing else. Away from grains, the equations stay identical to S180. Edits: (1) add the counted-ice field q_c with bounds [0,1] and the S200 algebraic (index-1) equation, with no flux; (2) replace w_wt by w_b as derived in S200; (3) write the stored water, stored energy, vapor storage, heat capacity and conductivity terms in q_c, with the water and energy rates from S200 step S5, using only the dependencies the format allows (no gradient of a time derivative); (4) remove the grain vapor storage term from the vapor storage, and keep the grain conductance flux as S200 specifies; (5) from_contract sets q_c from the gridded ice fraction clipped to [0,1]. Following S200, phi inside the grains and in the grain-surface band comes from the model's own conversion or equations. Treat the gridded ice fraction as nodal control values, the same as pore_mask (S200.Q2 answer). to_contract gives the ice fraction as q_c and the gas fraction as the pore indicator minus q_c; (6) delete the one-time initialization. If any computation is still unavoidable, state it exactly in the model description. Keep phi itself in the double-well and wetting terms. Record the first-step band exchange transient (S200.Q5 answer) in the model description. Every parameter cites its source (parameters.json, a checked claim, or a derive step among the inputs). Declare every name, including vector components.  Your inputs are in inputs/: goal.md (the goal brief; section 7 defines the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads), model_example.json (a small valid example of the format only: heat conduction in one uniform material, with made-up properties), the chosen approach (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the grain geometry as the aux field pore_mask, the parameters, helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field.  Parameters: a number from parameters.json is a param whose value equals it; a number fixed by a derivation step is a param with its value and "source": "<derive step id>" (that step must be given as input and contain the number); a number from the literature is a param with its value and "source": "<read step id>:<claim id>" of a quote-checked claim whose quote contains that number (a power-of-ten unit conversion is allowed); the run temperature is read with "from": "temp0" (in degrees C); alpha_c and the contact angle theta (in radians) are params with "condition"; a numerical length is a param with "resolution": its derived bounds and its value rule as expressions in the params, its mesh rule (elements across one such length) and the derivation steps they come from. Only integers and simple fractions may appear bare; pi is available by name. Conditions and resolution lengths have no value in the file: the solver sets them for each simulation.  pore_mask is the gridded grain geometry (1 in the pore space, 0 in a grain), sampled at the mesh nodes; how the model uses it is yours. ice_fraction and gas_fraction are the local volume fractions of ice and gas, each between 0 and 1 with ice_fraction + gas_fraction <= 1 (the rest is grain); for a model with sharp interfaces they are 0 or 1. Inside a grain a field may have no meaning and a map may be 0/0 there: give such a field a 'grain_value' (its value where pore_mask = 0), which from_contract uses there and nowhere else; every contract map must give finite values where pore_mask = 0. Temperatures in the solver are in degrees C. Write each conserved quantity's equation per unit volume so that its F1 is the physical flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $q_c$ | counted ice: ice volume per total volume, a new field fixed by the algebraic constraint $q_c=S_g\phi$ (S200 S2) | 1 | 0.5 | introduced |
| $w_b$ | phi relaxation weight that replaces the S180 $w_{wt}$ (S200 S6) | 1 | 1 | introduced |
| $B_c$ | C1 bend $g_c-(1-\phi)$ of S177 S3; 0 on the physical branch | 1 | 0 | introduced |
| $B_c'$ | $dB_c/d\phi$ | 1 | 0 | introduced |
| $A_v$ | vapor storage weight $S_g-(1-\delta_a)(q_c-S_gB_c)$ | 1 | 0.5 | introduced |
| $C_v$ | volumetric heat capacity in $q_c$ | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.8e+06 | introduced |
| $k_v$ | thermal conductivity in $q_c$ | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1 | introduced |
| $m_t$ | stored water per unit volume $\rho_iq_c+\rho_vA_v$ | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $e_t$ | stored energy per unit volume $C_v(T_K-T_0)+L_{sub}\rho_vA_v$ | $\mathrm{J\,m^{-3}}$ | 1e+03 | introduced |
| $\mathbf J_w$ | physical water flux $S_g\mathbf J+\mathbf J_c$ (S180, unchanged) | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-09 | introduced |
| $\mathbf J_e$ | physical energy flux $-k_v\nabla T_K+L_{sub}\mathbf J_w$ | $\mathrm{W\,m^{-2}}$ | 1e+03 | introduced |
| $\mathbf K_\phi$ | grain-side phi flux of S174/S179 (unchanged) | $\mathrm{m}$ | 1e-07 | introduced |
| $S_g$ | clamped pore indicator $\min(\max(P_m,0),1)$ | 1 | 1 | introduced |
| $f_{ice}$ | contract ice fraction | 1 | 0.5 | introduced |
| $f_{gas}$ | contract gas fraction | 1 | 0.5 | introduced |
| $I_c$ | gridded input ice fraction (contract) | 1 | 0.5 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; the temperature range and conditions of the brief (given).
- **A2.** A2: The gridded ice fraction is used as nodal control values of the $p=2$ basis, the same as pore_mask (S200 A2, S200.Q2 answer).

## Derivation

### S1. New field q_c with its algebraic equation

Edit (1): I add the field $q_c$ with bounds $[0,1]$, placed after $\phi$, and give it the S200 S2 equation with $F_0=q_c-S_g\phi$ and no $F_1$. Its residual has derivative 1 with respect to $q_c$ and none with respect to $\partial_tq_c$, so the equation is index 1.

$$
F_0^{(q)}=q_c-S_g\phi,\qquad \mathbf F_1^{(q)}=0
$$

*Uses:* given. *Operation:* transcription of S200 S2 into the format. *Checked by:* `check_s2_qc_equation` in `scratch/check.py`: R_q = -phi*Min(1, Max(0, pore_mask)) + q_c ; dR/dq_c = 1 ; dR/dq_c_t = 0 ; F1: none

### S2. Weight w_b replaces w_wt

Edit (2): the function $w_{wt}$ becomes $w_b$ from S200 S6. In the $\phi$ equation, $F_0$ changes only in that factor. $w_b$ is 1 at $S_g=1$, equals $\delta_w$ for $S_g\le1-\delta_w$, and never exceeds $w_{wt}$.

$$
w_b=\delta_w+(1-\delta_w)\max\Big(0,1-\frac{1-S_g}{\delta_w}\Big)
$$

*Uses:* given, S1. *Operation:* substitution $w_{wt}\to w_b$ in $F_0^{(\phi)}$. *Checked by:* `check_wb` in `scratch/check.py`: w_b at pore_mask [-0.1, 0, 0.5, 0.999999, 0.9999995, 1, 1.1] : [1e-06, 1e-06, 1e-06, 1e-06, 0.5000005, 1.0, 1.0] ; max(w_b - w_wt): 0.0

### S3. Storages in q_c, without grain vapor storage

Edits (3) and (4): $A_v$, $C_v$ and $k_v$ are rewritten in $q_c$ as in S200 S4. The S177 bend now enters through $B_c$, and the grain term $\epsilon_c(1-S_g)$ is removed from $A_v$. With $q_c=S_g\phi$, each function equals its S180 form minus exactly the removed grain storage. $\mathbf J_c$ is unchanged.

$$
A_v=S_g-(1-\delta_a)(q_c-S_gB_c),\ C_v=c_i\rho_iq_c+C_g(S_g-q_c)+c_r\rho_r(1-S_g),\ k_v=k_iq_c+k_a(S_g-q_c)+k_r(1-S_g)
$$

*Uses:* S1, given. *Operation:* substitution $S_g\phi\to q_c$; removal of $\epsilon_c(1-S_g)$ from $A_v$. *Checked by:* `check_s4_vs_S180` in `scratch/check.py`: max rel diff new(q_c=S_g phi) - [S180 - removed grain storage]: {'A_v': '4.4e-11', 'C_v': '0.0e+00', 'k_v': '4.3e-16', 'dm_dt': '1.6e-14', 'de_dt': '5.4e-15'} (A_v: round-off where A_v is near its floor)

### S4. Exact water and energy rates

Edit (3): dm_dt and de_dt are the chain-rule time derivatives of $m_t$ and $e_t$ (S200 S5). They use only $\partial_tq_c$, $\partial_t\phi$, $\partial_t\rho_v$ and $\partial_tT_K$, so no gradient of a time derivative appears. The fluxes $F_1$ are unchanged from S180, so the conservation form is kept.

$$
\partial_tm_t=\rho_i\partial_tq_c+A_v\partial_t\rho_v-(1-\delta_a)\rho_v(\partial_tq_c-S_gB_c'\partial_t\phi)
$$

*Uses:* S3. *Operation:* chain rule. *Checked by:* `check_s5_rates` in `scratch/check.py`: max rel |d m_t/dt - dm_dt| over 300 random points (3 branches): 3.2e-15 ; |d e_t/dt - de_dt|: 8.2e-12

### S5. Contract maps; initialization deleted

Edits (5) and (6): from_contract sets $q_c=\min(\max(I_c,0),1)$, and $\phi$, $\rho_v$ and $T_K$ keep the S180 maps. to_contract gives $f_{ice}=q_c$ and $f_{gas}=S_g-q_c$. Every map is finite at a grain point, so no grain_value is needed. The one-time initialization is removed. The model description now records the nodal-control-value convention and the first-step band exchange.

$$
q_c^0=\min(\max(I_c,0),1),\quad f_{ice}=q_c,\quad f_{gas}=S_g-q_c
$$

*Uses:* S1, given. *Operation:* transcription of S200 S3. *Checked by:* `check_contract` in `scratch/check.py`: (pore_mask, ice in) -> (ice out, gas out): [(1, 0.3, 0.3, 0.7), (1, 1, 1.0, 0.0), (0, 0, 0.0, 0.0), (0.5, 0.5, 0.5, 0.0), (1, 1.2, 1.0, 0.0), (1, -0.1, 0.0, 1.0)] ; from_contract at a grain point: [0.0, 0.0, 0.0001, 253.15]

### S6. Unchanged away from grains

At $P_m=1$ with zero gradient and $q_c=\phi$, I compare every $F_0$ and $F_1$ with S180, term by term at random states. The $q_c$ equation reduces to $q_c=\phi$ there.

$$
R|_{S_g=1,\,q_c=\phi}=R_{S180}|_{S_g=1}
$$

*Uses:* S2, S3, S4. *Operation:* substitution $S_g=1$, $\nabla P_m=0$, $q_c=\phi$. *Checked by:* `check_away_from_grains` in `scratch/check.py`: max rel diff to S180 at S_g = 1, q_c = phi: {'phi': '0.0e+00', 'rho_v': '0.0e+00', 'T_K': '0.0e+00'} ; q_c residual there: -phi + q_c

### S7. Names and units of the file

Every name is declared before it is used. Each field has one equation and one from_contract map, and no $F_1$ contains a time derivative. pint gives consistent units for every function. Each equation has the same units in $F_0$ and $\nabla\cdot\mathbf F_1$: 1, 1, kg m$^{-3}$ s$^{-1}$, and W m$^{-3}$.

$$
[\partial_tm_t]=[\nabla\cdot\mathbf J_w]=\mathrm{kg\,m^{-3}s^{-1}},\ [\partial_te_t]=[\nabla\cdot\mathbf J_e]=\mathrm{W\,m^{-3}}
$$

*Uses:* S1, S2, S3, S4, S5. *Operation:* dimensional evaluation of each term; name scan. *Checked by:* `check_units` in `scratch/check.py`: function unit mismatches: [] ; equation F0 units and F0 ~ div F1: {'phi': ('dimensionless', True), 'q_c': ('dimensionless', True), 'rho_v': ('kilogram / meter ** 3 / second', True), 'T_K': ('kilogram / meter / second ** 3', True)}; check_names: undeclared: [] ; equations == fields: True ; from_contract keys == fields: True ; time derivatives in F1: []

## Result

$$
\Big(w_b\tau_\phi(\partial_t\phi+G_{lim})+S_gf'-S_g\lambda_cg'U_s-F_{wet}-\nabla\cdot(S_gW^2\nabla\phi+\mathbf K_\phi),\ q_c-S_g\phi,\ \partial_tm_t+\nabla\cdot\mathbf J_w,\ \partial_te_t+\nabla\cdot\mathbf J_e\Big)=0
$$

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| First-step band water exchange (kept; recorded in the description) | At most $1.9\times10^{-4}h$ per unit wall area at $\Delta t=0.01\tau_\phi$ (S200 S9), and about $2.2\times10^{-4}h$ on oblique walls (S200 S14). |
| Discrete overshoot of the $\phi$ and $q_c$ controls | At most $2.0\times10^{-5}$ and $2.3\times10^{-5}$ in the 1D runs of S200 S12. The continuous bounds are exact. |

## Questions

- {'to': 'foreman', 'text': '$q_c$ has bounds $[0,1]$, as the work order asks, and the bounds are a SNES domain error. In S200 S12, the discrete $q_c$ controls overshoot by up to $2.3\\times10^{-5}$ (the $\\phi$ controls by $2.0\\times10^{-5}$, and $\\phi$ already had the same bounds in S180). If the line search backs off repeatedly near grain walls, should the $q_c$ bounds be widened slightly, for example to $[-10^{-4},1+10^{-4}]$?'}
- {'to': 'foreman', 'text': 'jsonschema is not installed in my environment, so I could not validate model.json against the schema here. I checked names, units and algebra only. Please run the schema check in the code-generation step.'}

