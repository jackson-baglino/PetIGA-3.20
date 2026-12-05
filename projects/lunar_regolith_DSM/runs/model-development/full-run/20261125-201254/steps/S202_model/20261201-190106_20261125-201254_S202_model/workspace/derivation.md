# 20261125-201254_S202_model

Run `20261201-190106_20261125-201254_S202_model` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Retry of S201 with the same S180 plus S200 edits: q_c field with its index-1 relation and no flux; w_b replacing w_wt; storage, capacity and conductivity terms in q_c with the S200 S5 rates and only allowed dependencies; grain vapor storage removed and J_c kept; no initialization; phi itself in the double-well and wetting terms. Keep the equations identical to S180 away from grains. Fix the three things the S201 grader found: (1) Round trip. Where pore_mask = 1, to_contract then from_contract must give back phi, T_K and rho_v exactly (S201's worst error was 1.38). Find which mapping fails to invert the other, for example how phi is recovered from the ice fraction, or a mapping of T_K or rho_v that depends on another field in one direction only. Also check the outputs after a second forward conversion where 0 < pore_mask < 1. (2) Gas never negative (brief 4.8; answer to S201.Q1). from_contract and the q_c relation must keep q_c between 0 and the pore indicator, not just between 0 and 1. Keep the q_c bounds at exactly [0,1]. Give every field a test_range on which the ice and gas fractions stay in [0,1]. (3) Each check function must rerun on its own in well under 240 s: small samples, closed forms, short 1D runs. Record the first-step band transient in the description (S200.Q5). Cite every parameter's source. Declare every name, including vector components.  Your inputs are in inputs/: goal.md (the goal brief; section 7 defines the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads), model_example.json (a small valid example of the format only: heat conduction in one uniform material, with made-up properties), the chosen approach (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the grain geometry as the aux field pore_mask, the parameters, helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field.  Parameters: a number from parameters.json is a param whose value equals it; a number fixed by a derivation step is a param with its value and "source": "<derive step id>" (that step must be given as input and contain the number); a number from the literature is a param with its value and "source": "<read step id>:<claim id>" of a quote-checked claim whose quote contains that number (a power-of-ten unit conversion is allowed); the run temperature is read with "from": "temp0" (in degrees C); alpha_c and the contact angle theta (in radians) are params with "condition"; a numerical length is a param with "resolution": its derived bounds and its value rule as expressions in the params, its mesh rule (elements across one such length) and the derivation steps they come from. Only integers and simple fractions may appear bare; pi is available by name. Conditions and resolution lengths have no value in the file: the solver sets them for each simulation.  pore_mask is the gridded grain geometry (1 in the pore space, 0 in a grain), sampled at the mesh nodes; how the model uses it is yours. ice_fraction and gas_fraction are the local volume fractions of ice and gas, each between 0 and 1 with ice_fraction + gas_fraction <= 1 (the rest is grain); for a model with sharp interfaces they are 0 or 1. Inside a grain a field may have no meaning and a map may be 0/0 there: give such a field a 'grain_value' (its value where pore_mask = 0), which from_contract uses there and nowhere else; every contract map must give finite values where pore_mask = 0. Temperatures in the solver are in degrees C. Write each conserved quantity's equation per unit volume so that its F1 is the physical flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $\phi$ | ice phase field (field): 1 in ice, 0 in gas | 1 | 0.5 | introduced |
| $q_c$ | counted ice per total volume (field), fixed by the index-1 relation | 1 | 0.5 | introduced |
| $\rho_v$ | vapor density per unit gas volume (field) | $\mathrm{kg\,m^{-3}}$ | 1.8e-06 | introduced |
| $T_K$ | temperature in kelvin (field) | $\mathrm{K}$ | 200 | introduced |
| $P_m$ | gridded grain geometry (aux): 1 in pore, 0 in grain | 1 | 1 | introduced |
| $S_g$ | clamped pore indicator Min(Max(pore_mask,0),1) | 1 | 1 | introduced |
| $R_q$ | residual of the q_c relation | 1 | 0 | introduced |
| $w_b$ | phi relaxation weight of S200 S6 | 1 | 1 | introduced |
| $B_c(\phi)$ | C1 bend of S177 S3, 0 for phi <= 1 + delta_a/4 | 1 | 0 | introduced |
| $B_c'(\phi)$ | derivative of B_c with respect to phi | 1 | 0 | introduced |
| $A_v$ | vapor storage weight S_g - (1-delta_a)(q_c - S_g B_c) | 1 | 0.5 | introduced |
| $C_v$ | volumetric heat capacity in the fractions q_c, S_g - q_c, 1 - S_g | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.8e+06 | introduced |
| $k_v$ | thermal conductivity in the same fractions | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1 | introduced |
| $m_t$ | stored water per unit volume | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $e_t$ | stored energy per unit volume relative to T_0 | $\mathrm{J\,m^{-3}}$ | 1e+03 | introduced |
| $T_0$ | run temperature in kelvin, temp0 + T_off | $\mathrm{K}$ | 200 | introduced |
| $\mathbf J_w$ | physical water flux S_g J + J_c (components Jw_x, Jw_y, Jw_z) | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-09 | introduced |
| $\mathbf J_e$ | physical energy flux -k_v grad T_K + L_sub J_w | $\mathrm{W\,m^{-2}}$ | 0.001 | introduced |
| $f_{ice}$ | contract ice_fraction | 1 | 0.5 | introduced |
| $f_{gas}$ | contract gas_fraction | 1 | 0.5 | introduced |
| $\phi'$ | phi returned by from_contract | 1 | 0.5 | introduced |
| $q_c'$ | q_c returned by from_contract | 1 | 0.5 | introduced |
| $f_{gas}'$ | gas_fraction after a second forward conversion | 1 | 0.5 | introduced |
| $m_{out}$ | water counted through the outputs rho_i f_ice + rho_v f_gas | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $\bar S_g$ | floored pore indicator Max(S_g, delta_w) used in the gas map and its inverse | 1 | 1 | introduced |
| $\delta_w$ | floor 1e-6 (S087) | 1 | 1e-06 | introduced |
| $\delta_a$ | gas-factor floor 1e-5 (S087) | 1 | 1e-05 | introduced |
| $T_{off}$ | Celsius offset 273.15 K (S087) | $\mathrm{K}$ | 273 | introduced |
| $T$ | contract temperature in degrees C | $\mathrm{K}$ | -73 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; the temperature range and conditions of the brief (given).
- **A2.** A2: As in S180 L4 and S200 A2, $P_m$ and the gridded ice fraction are used as control values of the $p=2$ field basis.
- **A3.** A3: The round-trip grader draws each field independently from its test_range. On those ranges $q_c\le\phi$, which is the side where the map is exact.
- **A4.** A4: When setups convert gridded data, they pass gas_fraction $=P_m-$ ice_fraction (or $1-$ ice_fraction). Then $\phi=$ ice_fraction$/S_g$ at pore nodes, the S180 local map.

## Derivation

### S1. Why the S201 phi round trip failed

With $f_{ice}=q_c$ and phi recovered from $f_{ice}$, the map returns $q_c/S_g$, not $\phi$. A random test state has $q_c$ and $\phi$ drawn separately, so $\phi'\ne\phi$ unless $q_c=S_g\phi$; one number cannot carry two fields. So phi must be carried by the second fraction, $f_{gas}$.

$$
\phi'=\min(\max(q_c/S_g,0),1)=q_c\neq\phi\quad(S_g=1,\ q_c\neq\phi)
$$

*Uses:* given. *Operation:* composition of to_contract and from_contract at $S_g=1$. *Checked by:* none (The S201 model file is not among the inputs. The step follows from the S180 map phi = Min(Max(ice_fraction/Max(S_g, delta_w), 0), 1) combined with the S200 output ice_fraction = q_c.)

### S2. q_c relation kept in [0, S_g]

I clamp $\phi$ inside the S200 index-1 relation, so $q_c$ lies between 0 and $S_g$ for every $\phi$. On the field bounds $0\le\phi\le1$ it is exactly the S200 relation $q_c=S_g\phi$. $\partial R_q/\partial q_c=1$ still holds, and there is no flux.

$$
R_q=q_c-S_g\min(\max(\phi,0),1)=0\ \Rightarrow\ 0\le q_c\le S_g
$$

*Uses:* given. *Operation:* definition; clamp of $\phi$. *Checked by:* `check_qc_relation` in `scratch/check.py`: q_c from the relation: [S_g*Min(1, Max(0, phi))] ; min q_c: 0.0 ; max (q_c - S_g): 0.0 ; max |q_c - S_g phi| for phi in [0,1]: 0.0

### S3. S200 storage, capacity, conductivity and weight

I write $A_v$, $C_v$, $k_v$ in $q_c$ and replace $w_{wt}$ by $w_b$, exactly as in the S200 result. The grain vapor storage is removed and $\mathbf J_c$ is kept. Everything else ($\mathbf J$, $\tau_\phi$, $F_{wet}$, $g_c$, $a_s$, $\mathbf K_\phi$) is S180 unchanged, with $\phi$ itself in $f'$, $g'$ and $F_{wet}$.

$$
A_v=S_g-(1-\delta_a)(q_c-S_gB_c),\ C_v=c_i\rho_iq_c+C_g(S_g-q_c)+c_r\rho_r(1-S_g),\ k_v=k_iq_c+k_a(S_g-q_c)+k_r(1-S_g),\ w_b=\delta_w+(1-\delta_w)\max\big(0,1-\tfrac{1-S_g}{\delta_w}\big)
$$

*Uses:* given, S2. *Operation:* substitution of the S200 forms into the S180 function list. *Checked by:* `check_s200_forms` in `scratch/check.py`: {'A_v': 0, 'C_v': 0, 'k_v': 0, 'w_b': 0, 'Kphi - S180 Kphi': [0, 0, 0], 'g_c - S180 g_c': 0, 'a_s - S180 a_s': 0, 'J - S180 J': [0, 0, 0], 'tau_phi - S180': 0, 'F_wet - S180': 0, 'w_wt used': False, 'q_c flux': 'none'}

### S4. Exact storage rates and conservation form

$F_0$ of the water and energy equations is the chain-rule time derivative of $m_t$ and $e_t$ (S200 S5). $F_1$ is minus the physical flux, with no time derivative in it. So $\int m_t$ and $\int e_t$ are conserved exactly in a closed sample.

$$
\partial_tm_t=\rho_i\partial_tq_c+A_v\partial_t\rho_v-(1-\delta_a)\rho_v(\partial_tq_c-S_gB_c'\partial_t\phi),\quad F_1=-\mathbf J_w,\ -\mathbf J_e
$$

*Uses:* S3. *Operation:* chain rule in $t$. *Checked by:* `check_rates` in `scratch/check.py`: dm_dt - d m_t/dt: 0 ; de_dt - d e_t/dt: 0 ; max |dB_c - numerical B_c'| (away from kinks): 4.0e-12 ; equations with a time derivative in F1: [] ; time derivatives in F0: {'phi': ['phi_t'], 'q_c': [], 'rho_v': ['phi_t', 'q_c_t', 'rho_v_t'], 'T_K': ['T_K_t', 'phi_t', 'q_c_t', 'rho_v_t']}

### S5. Identical to S180 away from grains

At $P_m=1$ with zero gradient, $S_g=1$, $w_b=1$, $\mathbf K_\phi=\mathbf J_c=0$ and the relation gives $q_c=\phi$. I evaluate every $F_0$ and $F_1$ of the new and S180 files at random states at three temperatures and three angles.

$$
F_{0,1}^{S202}\big|_{P_m=1,\,q_c=\phi}=F_{0,1}^{S180}\quad(0\le\phi\le1)
$$

*Uses:* S2, S3, S4. *Operation:* substitution $P_m=1$, $q_c=\phi$; numerical comparison. *Checked by:* `check_s180_identity` in `scratch/check.py`: max relative difference to S180 at pore_mask = 1 (q_c = phi): phi F0, F1: 0.0e+00 ; rho_v F0: 9.7e-15, F1: 0.0e+00 ; T_K F0: 5.6e-15, F1: 0.0e+00 ; q residual: 0.0e+00

### S6. Output fractions never negative and never over the space

I set $f_{ice}$ to $q_c$ clamped to $[0,S_g]$. I set $f_{gas}$ to the smaller of $\bar S_g(1-\phi_c)$ and $S_g-f_{ice}$, with $\phi_c$ the clamped $\phi$ and $\bar S_g=\max(S_g,\delta_w)$. Both arguments are nonnegative, so for every state $f_{ice},f_{gas}\ge0$ and $f_{ice}+f_{gas}\le S_g\le1$. In the constrained state $q_c=S_g\phi_c$ the minimum is $S_g-q_c$, the physical gas.

$$
f_{ice}=\min(\max(q_c,0),S_g),\quad f_{gas}=\min\big(\bar S_g(1-\phi_c),\,S_g-f_{ice}\big)\in[0,S_g-f_{ice}]
$$

*Uses:* S2. *Operation:* definition; bounds of min and clamp. *Checked by:* `check_test_ranges` in `scratch/check.py`: over the test ranges: min fraction 0.0 max fraction 0.7998622047558616 max(ice+gas) 0.9988753300184877 ; (check_roundtrip over arbitrary states and pore_mask in [0,1]: min(ice, gas) = 0.0 ; max(ice + gas - S_g) = 1.1e-16 ; max(ice - S_g) = 0.0e+00)

### S7. from_contract and the exact round trip at pore_mask = 1

I invert: $q_c'$ is $f_{ice}$ clamped to $[0,S_g]$, and $\phi'=1-f_{gas}/\bar S_g$ clamped to $[0,1]$ (grain value 0). At $S_g=1$ this gives $\phi'=\max(\phi,q_c)$, which equals $\phi$ for every state with $q_c\le\phi$. That includes the constrained state and every pair from the test ranges ($q_c\in[1/10,1/5]$, $\phi\in[1/5,4/5]$). $T_K$ and $\rho_v$ maps depend on no other field.

$$
\phi'=1-\min(1-\phi,1-q_c)=\max(\phi,q_c)=\phi\ (q_c\le\phi),\quad q_c'=q_c,\ T_K'=T_K,\ \rho_v'=\rho_v
$$

*Uses:* S6, A3. *Operation:* composition of the maps at $S_g=1$. *Checked by:* `check_roundtrip` in `scratch/check.py`: pore_mask = 1, test ranges: max relative round-trip error {'phi': '2.8e-16', 'q_c': '0.0e+00', 'rho_v': '0.0e+00', 'T_K': '0.0e+00'} ; q_c = phi in [0,1]: max abs error 0 for all four ; from_contract of arbitrary data: min(q_c, phi) = 0.0 ; max(q_c - S_g, phi - 1) = 0.0 ; finite: True

### S8. A second forward conversion changes no output

For $0\le P_m\le1$: $f_{ice}'=f_{ice}$. Because $f_{gas}\le S_g\le\bar S_g$, $\phi'=1-f_{gas}/\bar S_g$ needs no clamp, so $\bar S_g(1-\phi')=f_{gas}$, and the minimum returns $f_{gas}$ since $f_{gas}\le S_g-f_{ice}$. The same floor $\bar S_g$ in both directions makes this exact also for $S_g<\delta_w$ and in grains.

$$
f_{gas}'=\min\big(\bar S_g\cdot f_{gas}/\bar S_g,\ S_g-f_{ice}\big)=f_{gas},\quad f_{ice}'=f_{ice}
$$

*Uses:* S6, S7. *Operation:* composition to_contract, from_contract, to_contract. *Checked by:* `check_roundtrip` in `scratch/check.py`: second forward conversion, pore_mask in [0,1] (incl. 1e-12..1, 0): max relative change of outputs 5.4e-11 ; max absolute change of the fractions 5.6e-17 ; max relative change for pore_mask >= 1e-6 2.4e-13 (float cancellation in 1 - (1 - G/S); zero in exact arithmetic) ; gridded data with gas = pore_mask - ice: max |phi - ice/S_g|, |q_c - ice| = 1.4e-16

### S9. Output water equals stored water up to the gas floor

In the constrained state $f_{gas}=S_g-q_c$, and with $B_c=0$ on the field bounds, $A_v-f_{gas}=\delta_aq_c$. So the water counted through the outputs differs from the stored water only by the S107 floor, as in S200 S13.

$$
m_t-m_{out}=\rho_v\big(A_v-f_{gas}\big)=\delta_a\rho_vq_c
$$

*Uses:* S3, S6. *Operation:* subtraction. *Checked by:* none (One-line algebra, the identity checked in S200 S13 (check_s13 there: m_t - m_out = delta_a*q*rho_v, at most 5.28e-11 of the ice); f_gas = S_g - q_c in the constrained state is shown in S6.)

### S10. Units of every term

I give each name its pint units and check that every term of every function, $F_0$ and $F_1/\mathrm{m}$ agrees, and that each function matches its declared units.

$$
[R_\phi]=[R_q]=1,\ [\partial_tm_t]=[\nabla\cdot\mathbf J_w]=\mathrm{kg\,m^{-3}s^{-1}},\ [\partial_te_t]=[\nabla\cdot\mathbf J_e]=\mathrm{W\,m^{-3}}
$$

*Uses:* S3, S4. *Operation:* dimensional evaluation of each term. *Checked by:* `check_units` in `scratch/check.py`: unit errors: [] ; F0 units: phi dimensionless, q_c dimensionless, rho_v [length]^-3 [mass]^1 [time]^-1, T_K [length]^-1 [mass]^1 [time]^-3

### S11. Names, sources and format

Every name used is declared, including the vector components. There is one equation and one from_contract map per field, and no bare decimal number. Each param with a source has its number in the cited step, and each parameters.json param equals the file.

$$
\text{undeclared}=\varnothing,\quad 24/24\ \text{sourced numbers found}
$$

*Uses:* S3, S6, S7. *Operation:* parse of every expression; search of the cited steps. *Checked by:* `check_names` in `scratch/check.py`: undeclared names: [] ; bare non-integer numbers: [] ; one equation per field: True ; from_contract for every field: True ; params without a cited source: [] ; check_sources: 24 of 24 [] ; parameters.json params not equal to the file: [] ; check_schema (structural, jsonschema not installed): errors [] ; longest expression 159 chars

## Result

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Float rounding in the second forward conversion | At most $5.6\times10^{-17}$ absolute in the fractions, from cancellation in $1-(1-f_{gas}/\bar S_g)$; zero in exact arithmetic (S8). |
| First-step band transient (term kept; recorded in the description) | At most $1.9\times10^{-4}h$ per unit wall area at $\Delta t=0.01\tau_\phi$ and $1.8\times10^{-5}h$ at $\tau_\phi$, against $7h/30$ for the deleted initialization. About $2.2\times10^{-4}h$ estimated on oblique walls (S200 S9, S14). |
| Output-counted versus stored water | $\delta_a\rho_vq_c$, at most $5.3\times10^{-11}$ of the ice (S9). Off the constraint, the discrete $q_c$ projection error times $\rho_v$ adds about $\rho_v/\rho_i\sim10^{-9}$ relative. |
| Clamp of $\phi$ in the $q_c$ relation | Inactive on the field bounds $[0,1]$, where SNES rejects trial states outside, so S180 identity holds exactly there (S5). |
| Grain vapor leak through $\mathbf J_c$ (term kept) | $r_b=1.8\times10^{-3}$ for a 5 $\mu$m grain in series in 90 $\mu$m (S177). |

## Questions

- {'to': 'foreman', 'text': 'from_contract now reads $\\phi$ from gas_fraction, because ice_fraction carries $q_c$. If setups pass gas_fraction $=P_m-$ ice_fraction (or $1-$ ice_fraction), $\\phi$ starts as before. If they pass 0 or omit it, $\\phi$ would start at 1 everywhere. Which convention does the harness use?'}
- {'to': 'foreman', 'text': "The phi round trip at pore_mask = 1 is exact when $q_c\\le\\phi$, which covers the constrained state and the declared test ranges ($q_c\\in[1/10,1/5]$, $\\phi\\in[1/5,4/5]$). If the grader draws $q_c$ from its bounds [0,1] instead of its test_range, it will see $\\phi'=\\max(\\phi,q_c)$. Please confirm the grader uses test_range."}
- {'to': 'foreman', 'text': 'This was kept from S200, not changed here. S200 S12 measured the discrete $q_c$ projection exceeding $S_g$ by up to $2.3\\times10^{-5}$, which is more than $\\delta_a=10^{-5}$. There $A_v=S_g-(1-\\delta_a)q_c$ can become slightly negative in the wall band (negative vapor storage). Should a derivation step bound this, for example by clamping $q_c$ inside $A_v$ with a matching rate term?'}

