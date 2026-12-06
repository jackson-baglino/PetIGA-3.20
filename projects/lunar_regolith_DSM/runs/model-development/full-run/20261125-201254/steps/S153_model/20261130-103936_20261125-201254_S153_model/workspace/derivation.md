# 20261125-201254_S153_model

Run `20261130-103936_20261125-201254_S153_model` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Rebuild model.json from the S142 model plus exactly the S152 changes, and nothing else. (1) Apply every S152 change: each non-smooth term S152 replaced with a smooth form, and the grain-side vapor transport term that keeps every unknown determined inside grains. (2) Set eps_g to the S152 value, 1.7e-3. Declare it as a resolution coefficient with its derived bound (eps_g >= 1.02e-3), its value rule and its mesh rule, as S152 states them. (3) In the description, state the vapor leak through grains as a known departure from brief section 3.4: 3.1% of the pore flux scale for a 5 um grain in series in a 90 um sample, and 0.31% for 50 um grains (answer to S152.Q1). (4) Keep the kink of a_s at phi = 1 unchanged. In the description, list it as the next candidate for a smooth form if Newton stalls near phi = 1 (answer to S152.Q3). (5) The no-grain equations must stay identical to S142. Before you return, verify this term by term. (6) Keep every departure and bound that S142's description lists, and add each new one with its derived size from S152. (7) Use only names that S142, S152, S139 or S135 define. Do not introduce a new helper name unless an input defines it. Declare every name, and never write a bare 'e'. (8) Keep from_contract and the output contract as in S142, except where S152 explicitly changes them. Make sure the round trip from contract to fields and back still holds.  Your inputs are in inputs/: goal.md (the goal brief; section 7 defines the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads), model_example.json (a small valid example of the format only: heat conduction in one uniform material, with made-up properties), the chosen approach (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the grain geometry as the aux field pore_mask, the parameters, helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field.  Parameters: a number from parameters.json is a param whose value equals it; a number fixed by a derivation step is a param with its value and "source": "<derive step id>" (that step must be given as input and contain the number); a number from the literature is a param with its value and "source": "<read step id>:<claim id>" of a quote-checked claim whose quote contains that number (a power-of-ten unit conversion is allowed); the run temperature is read with "from": "temp0" (in degrees C); alpha_c and the contact angle theta (in radians) are params with "condition"; a numerical length is a param with "resolution": its derived bounds and its value rule as expressions in the params, its mesh rule (elements across one such length) and the derivation steps they come from. Only integers and simple fractions may appear bare; pi is available by name. Conditions and resolution lengths have no value in the file: the solver sets them for each simulation.  pore_mask is the gridded grain geometry (1 in the pore space, 0 in a grain), sampled at the mesh nodes; how the model uses it is yours. ice_fraction and gas_fraction are the local volume fractions of ice and gas, each between 0 and 1 with ice_fraction + gas_fraction <= 1 (the rest is grain); for a model with sharp interfaces they are 0 or 1. Inside a grain a field may have no meaning and a map may be 0/0 there: give such a field a 'grain_value' (its value where pore_mask = 0), which from_contract uses there and nowhere else; every contract map must give finite values where pore_mask = 0. Temperatures in the solver are in degrees C. Write each conserved quantity's equation per unit volume so that its F1 is the physical flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $P_m$ | aux field: gridded grain geometry, 1 in pore and 0 in grain (S142) | 1 | 1 | introduced |
| $S_g$ | clamped pore indicator min(max(P_m,0),1) (S142) | 1 | 1 | introduced |
| $F_{wet}$ | wetting term of the phi equation (S142, changed by S152 C1) | 1 | 1e-05 | introduced |
| $\mathbf J$ | S142 water flux per gas-weighted area (functions J_x, J_y, J_z) | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 3e-09 | introduced |
| $\mathbf J_g$ | grain vapor-conductance flux of S152 C2 (functions J_gx, J_gy, J_gz) | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-12 | introduced |
| $\epsilon_g$ | grain vapor conductance relative to D_v, resolution coefficient (S152) | 1 | 0.0017 | introduced |
| $\epsilon_{lo}$ | lower bound of eps_g, mesh-independent supremum 1.02e-3 (S152 S17) | 1 | 0.00102 | introduced |
| $\ell_g$ | smallest grain size, 5 um (S152) | $\mathrm{m}$ | 5e-06 | introduced |
| $L_s$ | largest sample length along a flux, 90 um (S152) | $\mathrm{m}$ | 9e-05 | introduced |
| $D_v$ | vapor diffusivity in air (S142) | $\mathrm{m^{2}\,s^{-1}}$ | 1.1e-05 | introduced |
| $k_v$ | thermal conductivity (S142) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1 | introduced |
| $\dot m$ | F0 of the water equation (S142) | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 1e-06 | introduced |
| $\dot e$ | F0 of the energy equation (S142) | $\mathrm{W\,m^{-3}}$ | 1 | introduced |
| $\phi_b$ | phi recovered by from_contract (S142) | 1 | 0.5 | introduced |
| $f_{ice}$ | contract ice fraction (S142) | 1 | 0.5 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; the temperature range and conditions of the brief (given).
- **A2.** A2: As in S142 A2 and S3: $P_m$ is the $p=2$ B-spline of control values in $\{0,1\}$, and the storage rates use the clamp-inactive chain rule, which is exact for $\phi\in[0,1]$.
- **A3.** A3: The S152 assumptions A4 to A6 (local-term rate bound, allowed depression $U_{imax}\rho_{vs}$, leak tolerance $\epsilon_q$) are carried into the description unchanged.

## Derivation

### S1. Base file and diff

I start from the S142 model file and change only what S152 changes. A scan of the result against S142 shows that only $F_{wet}$ changed, that $J_{g,x}, J_{g,y}, J_{g,z}$ and the parameters $\epsilon_g, \epsilon_{lo}, \ell_g, L_s$ were added, and that only $F_1$ of the water and energy equations changed. Fields, aux, the contract maps, all S142 parameters and the function order are untouched. Every new name is defined in S152.

$$
\text{model}=\text{S142}+\{F_{wet}\to F_{wet}^{C1},\ \mathbf J_g,\ \epsilon_g,\epsilon_{lo},\ell_g,L_s\}
$$

*Uses:* given. *Operation:* transcription of S142 plus the S152 changes; token scan and diff. *Checked by:* `check_structure` in `scratch/check.py`: STRUCT: undeclared [] ; bare e 0 ; unused params [] ; DIFF vs S142: functions changed ['F_wet'] ; added ['J_gx','J_gy','J_gz'] ; removed [] ; params changed [] ; added ['L_s','eps_g','eps_lo','l_g'] ; equations changed ['rho_v.F1','T_K.F1'] ; fields/aux same True ; contract maps same True ; function order kept True ; new names defined in S152 True

### S2. Change C1: wetting floor weighted by S_g

S152 S9 weights the regularizing floor of $|\nabla P_m|$ by $S_g$. In the pore this is the S142 term, and deep in a grain it is exactly 0. S152 replaced no Min, Max or Abs with a smooth form; C1 and C2 are its only changes.

$$
F_{wet}=\sqrt2W\cos\theta\,\phi(1-\phi)\sqrt{|\nabla P_m|^2+S_g^2\delta_a^2/W^2}
$$

*Uses:* S1. *Operation:* replace $\delta_a^2/W^2$ by $S_g^2\delta_a^2/W^2$ (S152 S9). *Checked by:* `check_c1` in `scratch/check.py`: C1: model F_wet - S152 entry 1 = 0 ; at S_g=1 minus S142 F_wet = 0 ; deep grain F_wet = 0

### S3. Change C2: grain vapor conductance in both fluxes

S152 S11 adds $\mathbf J_g$ to the water flux and $L_{sub}\mathbf J_g$ to the energy flux. This keeps $\rho_v$ determined inside grains. In the grain the water flux has slope $\epsilon_gD_v$ in $\nabla\rho_v$. $F_0$ of both equations is unchanged.

$$
\mathbf J_g=-\epsilon_g(1-S_g)D_v\nabla\rho_v,\quad \dot m-\nabla\cdot\big(-(S_g\mathbf J+\mathbf J_g)\big)=0,\quad \dot e-\nabla\cdot\big(k_v\nabla T_K-L_{sub}(S_g\mathbf J+\mathbf J_g)\big)=0
$$

*Uses:* S1. *Operation:* add $\mathbf J_g$ to $F_1$ of the water and energy equations (S152 S11). *Checked by:* `check_c2` in `scratch/check.py`: C2: J_g components minus S152 entries 2-4: [0,0,0] ; rho_v F1(x,y,z), F0 and T_K F1(x,y,z), F0 minus S152 entries 5, 6: [0,0,0,0,0,0,0,0] ; J_gx at S_g=1: 0 ; slope at S_g=0: D_v*eps_g

### S4. Units of every term

pint evaluates every function and equation. Each $F_0$ has the same units as $F_1$ per meter. The new flux terms have the units of the S142 terms they are added to.

$$
[S_g\mathbf J]=[\mathbf J_g]=\mathrm{kg\,m^{-2}s^{-1}},\quad [k_v\nabla T_K]=[L_{sub}\mathbf J_g]=\mathrm{W\,m^{-2}}
$$

*Uses:* S2, S3. *Operation:* dimensional evaluation with pint. *Checked by:* `check_units` in `scratch/check.py`: UNITS: functions with wrong units [] ; equations: phi dimensionless, rho_v kg m^-3 s^-1, T_K kg m^-1 s^-3 (all consistent) ; S_g J_x ~ J_gx True ; k_v grad T ~ L_sub J_gx True ; div J_g ~ dm_dt True ; resolution bounds/choice units ok for W and eps_g

### S5. No-grain equations identical to S142

With $P_m\equiv1$ and $\nabla P_m=0$, I evaluate every $F_0$ and $F_1$ term by term against the S142 file at 162 random states. The states span $-80$ to $0\,^\circ$C, $\alpha_c$ from $10^{-4}$ to 1 and $\theta$ from $20^\circ$ to $160^\circ$. The results agree exactly.

$$
P_m\equiv1:\ S_g=1,\ \mathbf J_g=\mathbf0,\ (F_0,F_1)=(F_0,F_1)^{S142}
$$

*Uses:* S2, S3. *Operation:* substitution $P_m=1$; numeric term-by-term comparison. *Checked by:* `check_no_grain` in `scratch/check.py`: NOGRAIN: 162 random states; max relative |S153 - S142| per [F0, F1x, F1y, F1z]: phi [0,0,0,0], rho_v [0,0,0,0], T_K [0,0,0,0]

### S6. With grains, only the S152 terms differ

At 40 states with $P_m\in[0,1]$, the difference from S142 is exactly the C1 change in the $\phi$ $F_0$ and $-\mathbf J_g$ or $-L_{sub}\mathbf J_g$ in the water and energy $F_1$. Every other entry is identical.

$$
F^{S153}-F^{S142}=\big(F_{wet}^{S142}-F_{wet},\ -\mathbf J_g,\ -L_{sub}\mathbf J_g\big)
$$

*Uses:* S2, S3. *Operation:* numeric comparison against the S152 terms. *Checked by:* `check_grain_states` in `scratch/check.py`: GRAIN: max relative residual: phiF0 2.2e-16, rhoF1 0.0, TF1 4.2e-16, others 0.0

### S7. Conservation kept

$\mathbf J_g$ enters only the fluxes, with factor $-1$ in the water $F_1$ and $-L_{sub}$ in the energy $F_1$. The totals therefore change only through boundary fluxes, which vanish in a closed sample (S152 S12).

$$
\int_0^L\partial_Xq\,dX=q(L)-q(0),\quad \partial F_1^{\rho_v}/\partial J_{g,x}=-1,\ \partial F_1^{T_K}/\partial J_{g,x}=-L_{sub}
$$

*Uses:* S3. *Operation:* divergence theorem in 1-D; coefficient of $J_{g,x}$ in each $F_1$. *Checked by:* `check_conservation` in `scratch/check.py`: CONS: int_0^L d(flux)/dX dX = -q(0) + q(L) ; factors [-1, -L_sub]

### S8. eps_g as a resolution coefficient

$\epsilon_g$ is declared with the S152 bounds: the lower bound $\epsilon_{lo}=1.02\times10^{-3}$ (S17) and the upper bound $\epsilon_q\ell_g/L_s$ (S18). Its value rule is the geometric mean rounded to $1.7\times10^{-3}$ (S19). There is no mesh rule beyond $W=h_m$. The series leak is 3.1% for 5 $\mu$m grains and 0.31% for 50 $\mu$m grains.

$$
\epsilon_{lo}=1.02\times10^{-3}\le\epsilon_g=\tfrac{17}{10000}\le\tfrac{\epsilon_q\ell_g}{L_s}=2.78\times10^{-3},\quad \tfrac{\epsilon_gL_s}{\ell_g}=3.06\times10^{-2}
$$

*Uses:* S3. *Operation:* evaluation of bounds and choice from the params. *Checked by:* `check_eps_g` in `scratch/check.py`: EPS_G: bounds [1.020e-03, 2.778e-03] ; choice 1.70e-03 inside True ; geometric mean 1.6833e-03 -> 1.7e-3 ; series leak 3.060e-02 (5 um), 3.060e-03 (50 um) ; SOURCE eps_lo, l_g, L_s found in S152: True ; S142 params kept: True

### S9. Contract round trip

to_contract and from_contract are unchanged from S142, because S152 does not change them. The round trip still holds at 40 states with $P_m$ at 0, at 1, random, near 0 and near 1.

$$
|\phi_b-\phi|\le8\times10^{-11},\quad |f_{ice}(\phi_b)-f_{ice}(\phi)|\le1.0\times10^{-16}
$$

*Uses:* S1. *Operation:* composition of the forward and back maps. *Checked by:* `check_roundtrip` in `scratch/check.py`: ROUNDTRIP: max |phi_b - phi| = 7.99e-11 ; max |f_ice(phi_b) - f_ice| = 1.0e-16 ; T_K and rho_v exact ; all finite True ; maps identical to S142 True ; from_contract covers every field True

## Result

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Vapor leak through grains (known departure from brief 3.4) | Series leak $\epsilon_gL_s/\ell_g=3.1\%$ for 5 $\mu$m grains and 0.31% for 50 $\mu$m grains. Stated in the description as L10; the latent heat it carries is conserved exactly. |
| Kink of $a_s$ at $\phi=1$ | Kept unchanged, as instructed. Outside $[0,1]$ the error is at most $\rho_v/\rho_i\le5\times10^{-6}$, during Newton overshoot only. Listed as L13, the next candidate for a smooth form. |
| C1 change of $F_{wet}$ | At most $\tfrac{\sqrt2}{4}\|\cos\theta\|\delta_a(1-S_g)\le3.5\times10^{-6}$ and zero in the pore (L11). |

## Questions

- {'to': 'foreman', 'text': 'The schema requires an elements_per_length number for every resolution param, and it reads mesh spacing = choice/elements_per_length. eps_g is dimensionless, not a length, and S152 S19 gives it no mesh rule beyond W = h_m. I set elements_per_length = 1 and say in the description that it sets no mesh spacing. A test harness that takes the smallest choice/elements_per_length over the resolution params still gets h_m from W, but a harness that uses each resolution param separately would be wrong. Please confirm the harness takes the mesh from W only.'}
- {'to': 'foreman', 'text': "The work order says to apply 'each non-smooth term S152 replaced with a smooth form'. S152 replaced no Min, Max or Abs: its changes are C1 (the F_wet floor weighted by S_g) and C2 (J_g). I applied exactly those two and said so in the description. Please confirm that no other S152 change was meant."}
- {'to': 'foreman', 'text': 'The lower bound of eps_g is a param eps_lo = 1.02e-3 with source S152. S152 computed 1.018e-3 and states 1.02e-3, so the bound is rounded up. The geometric mean with 1.02e-3 is 1.683e-3, and it still rounds to the chosen 1.7e-3.'}

