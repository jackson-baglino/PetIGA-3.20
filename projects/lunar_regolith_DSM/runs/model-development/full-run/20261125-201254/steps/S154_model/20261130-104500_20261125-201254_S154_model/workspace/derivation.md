# 20261125-201254_S154_model

Run `20261130-104500_20261125-201254_S154_model` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Retry of S153 with one change: more inputs. S153 failed only because of sourcing. Several params (delta_w, delta_a, a_k, eps_v, c_g, q_2 and others) cite S087, which was not an input. The functions N_pr and Q_s depend on a resolution length but were not named in any input derivation. S087 and the earlier derivations that define these names (S048, S085, S091, S103, S120) are now inputs. Cite each param from the input derivation that actually contains its value. Point N_pr and Q_s to the input derivation that defines them. If no input defines N_pr or Q_s, say so in a question rather than inventing a source. Everything else stays as in the S153 order: base S142 plus exactly S152's C1 (the F_wet floor weighted by S_g) and C2 (the grain-side vapor flux J_g). Set eps_g = 1.7e-3 with lower bound eps_lo = 1.02e-3 (source S152) and elements_per_length = 1. Say in eps_g's description that it sets no mesh spacing. Describe the vapor leak through grains as a known departure from brief section 3.4: 3.1% of the pore flux scale for a 5 um grain in series in a 90 um sample, and 0.31% for 50 um grains. Keep the kink of a_s at phi = 1, listed as the next candidate for a smooth form. Verify term by term that the no-grain equations are identical to S142. Keep from_contract and the output contract as in S142, and check the round trip. Declare every name, and never write a bare 'e'.  Your inputs are in inputs/: goal.md (the goal brief; section 7 defines the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads), model_example.json (a small valid example of the format only: heat conduction in one uniform material, with made-up properties), the chosen approach (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the grain geometry as the aux field pore_mask, the parameters, helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field.  Parameters: a number from parameters.json is a param whose value equals it; a number fixed by a derivation step is a param with its value and "source": "<derive step id>" (that step must be given as input and contain the number); a number from the literature is a param with its value and "source": "<read step id>:<claim id>" of a quote-checked claim whose quote contains that number (a power-of-ten unit conversion is allowed); the run temperature is read with "from": "temp0" (in degrees C); alpha_c and the contact angle theta (in radians) are params with "condition"; a numerical length is a param with "resolution": its derived bounds and its value rule as expressions in the params, its mesh rule (elements across one such length) and the derivation steps they come from. Only integers and simple fractions may appear bare; pi is available by name. Conditions and resolution lengths have no value in the file: the solver sets them for each simulation.  pore_mask is the gridded grain geometry (1 in the pore space, 0 in a grain), sampled at the mesh nodes; how the model uses it is yours. ice_fraction and gas_fraction are the local volume fractions of ice and gas, each between 0 and 1 with ice_fraction + gas_fraction <= 1 (the rest is grain); for a model with sharp interfaces they are 0 or 1. Inside a grain a field may have no meaning and a map may be 0/0 there: give such a field a 'grain_value' (its value where pore_mask = 0), which from_contract uses there and nowhere else; every contract map must give finite values where pore_mask = 0. Temperatures in the solver are in degrees C. Write each conserved quantity's equation per unit volume so that its F1 is the physical flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $P_m$ | aux field: gridded grain geometry, 1 in the pore and 0 in a grain, at the mesh nodes | 1 | 1 | introduced |
| $S_g$ | clamped pore indicator min(max(P_m,0),1) (S135 S1) | 1 | 1 | introduced |
| $F_{wet}$ | wetting term of the phi equation, with the floor weighted by S_g (C1) | 1 | 1e-05 | introduced |
| $\mathbf J$ | S142 water flux per gas-weighted area (functions J_x, J_y, J_z); physical pore flux S_g J | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 3e-09 | introduced |
| $\mathbf J_g$ | grain-side vapor flux (C2), functions J_gx, J_gy, J_gz | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-12 | introduced |
| $\epsilon_g$ | grain vapor conductance relative to D_v; a coefficient declared in resolution form that sets no mesh spacing | 1 | 0.0017 | introduced |
| $\epsilon_{g,c}$ | chosen value of eps_g, 1.7e-3 (S152 S19) | 1 | 0.0017 | introduced |
| $\epsilon_{lo}$ | lower bound on eps_g, 1.02e-3 (S152 S17) | 1 | 0.00102 | introduced |
| $\ell_g$ | smallest grain size, 5 um (S152 S18) | $\mathrm{m}$ | 5e-06 | introduced |
| $L_s$ | longest sample length along a flux, 90 um (S152 S18) | $\mathrm{m}$ | 9e-05 | introduced |
| $D_v(T_K)$ | vapor diffusivity in air | $\mathrm{m^{2}\,s^{-1}}$ | 1.1e-05 | introduced |
| $k_v$ | thermal conductivity (S142) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1 | introduced |
| $\dot m$ | F0 of the water equation, time derivative of m_t (S142) | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 1e-06 | introduced |
| $\dot e$ | F0 of the energy equation, time derivative of e_t (S142) | $\mathrm{W\,m^{-3}}$ | 1 | introduced |
| $m_t$ | stored water per unit volume (S142) | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $e_t$ | stored energy per unit volume relative to T_0 (S142) | $\mathrm{J\,m^{-3}}$ | 1e+03 | introduced |
| $a_s$ | gas share of the pore weight with the delta_a floor (S142) | 1 | 0.5 | introduced |
| $\phi_e$ | stored ice content (S142) | 1 | 0.5 | introduced |
| $w$ | pore storage weight (S142) | 1 | 1 | introduced |
| $\phi_b$ | phi recovered by from_contract | 1 | 0.5 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; the temperature range and conditions of the brief (given).
- **A2.** A2: As in S142 A2, $P_m$ is evaluated with the field B-spline basis ($p=2$) from control values in $\{0,1\}$, at the same points in to_contract and from_contract.
- **A3.** A3: As in S142 A3, the storage rates use the chain rule with the clamps inactive, which is exact for $\phi\in[0,1]$.

## Derivation

### S1. Base file and parameter sources

I start from S142_model.json unchanged. Every sourced value in it is searched for in the input derivation it cites. All of them, including $\delta_w$, $\delta_a$, $a_k$, $\epsilon_v$, $c_g$ and $q_2$ to $q_8$, appear in S087, which is now an input; $G_g$ appears in S048. So the S087 sources are kept as they are.

$$
\text{model}_0=\text{S142},\qquad \{\delta_w,\delta_a,a_k,\epsilon_v,c_g,q_{2..8},s_{cap},n_\rho,R_{ref},h_m,\epsilon_\chi,R_{min},\epsilon_q,\ell_T,J_k,U_{imax},T_{off}\}\subset\text{S087},\ G_g\in\text{S048}
$$

*Uses:* given. *Operation:* transcription of S142; string search of the input derivations. *Checked by:* `check_sources` in `scratch/check.py`: SOURCES: sourced params whose value is not in the cited input [] ; resolution-dependent functions without a naming citation [] ; citing inputs that name them {'N_pr': ['S087'], 'Q_s': ['S087', 'S152'], 'F_wet': ['S152', 'S135'], 'J_gx': ['S152']}

### S2. Change C1: wetting floor weighted by S_g

I replace the floor $\delta_a^2/W^2$ under the root of $F_{wet}$ by $S_g^2\delta_a^2/W^2$, exactly as in S152 S9. This makes $F_{wet}=0$ deep in a grain, so deep-grain $\phi$ is frozen there.

$$
F_{wet}=\sqrt2\,W\cos\theta\,\phi(1-\phi)\sqrt{|\nabla P_m|^2+S_g^2\delta_a^2/W^2}
$$

*Uses:* S1. *Operation:* substitution of the S152 S9 form into the function F_wet. *Checked by:* `check_c1_c2` in `scratch/check.py`: C1/C2 vs S152 result: residuals [0, 0, 0, 0, 0, 0, 0, 0, 0, 0] (first entry is F_wet)

### S3. Change C2: grain-side vapor flux

I add the functions $J_{g,x},J_{g,y},J_{g,z}$ of S152 S11. They are zero where $S_g=1$ and carry vapor with conductance $\epsilon_gD_v$ inside grains, so $\rho_v$ stays determined there.

$$
\mathbf J_g=-\epsilon_g(1-S_g)D_v(T_K)\nabla\rho_v
$$

*Uses:* S1. *Operation:* definition (transcription of S152 S11). *Checked by:* `check_c1_c2` in `scratch/check.py`: entries 2 to 4 of the residual list: 0, 0, 0

### S4. Water and energy equations with J_g

$\mathbf J_g$ is added to the physical water flux, and $L_{sub}\mathbf J_g$ to the energy flux. Each $F_1$ is minus the physical flux, so each equation stays in conservation form per unit volume.

$$
\dot m+\nabla\cdot(S_g\mathbf J+\mathbf J_g)=0,\qquad \dot e-\nabla\cdot\big(k_v\nabla T_K-L_{sub}(S_g\mathbf J+\mathbf J_g)\big)=0
$$

*Uses:* S3. *Operation:* add $\mathbf J_g$ to $F_1$ of the $\rho_v$ and $T_K$ equations. *Checked by:* `check_c1_c2` in `scratch/check.py`: entries 5 to 10 of the residual list (water F1 + (S_g J + J_g), energy F1 - k_v grad T + L_sub (S_g J + J_g)): all 0

### S5. Units of every term

With pint, every function is evaluated with unit-carrying values. In each equation, $F_0$ and $\nabla\cdot F_1$ have the same units, and so do the new terms.

$$
[\mathbf J_g]=[S_g\mathbf J]=\mathrm{kg\,m^{-2}\,s^{-1}},\quad [L_{sub}\mathbf J_g]=[k_v\nabla T_K]=\mathrm{W\,m^{-2}},\quad [\nabla\cdot\mathbf J_g]=[\dot m]
$$

*Uses:* S2, S4. *Operation:* dimensional evaluation with pint. *Checked by:* `check_units` in `scratch/check.py`: UNITS: functions with wrong units [] ; phi: F0 [dimensionless], div F1 same True ; rho_v: F0 [kilogram / meter ** 3 / second], div F1 same True ; T_K: F0 [watt / meter ** 3], div F1 same True ; J_g vs S_g J, L_sub J_g vs k grad T, div J_g vs dm_dt: [True, True, True]

### S6. Exact conservation

The energy flux is $k_v\nabla T_K$ plus $L_{sub}$ times the water $F_1$, so the latent heat moves with the water. $F_0$ is the time derivative of the stored quantities for $\phi\in[0,1]$. Integrating over a closed sample therefore conserves $\int m_t$ and $\int e_t$ exactly.

$$
F_{1,T}=k_v\nabla T_K+L_{sub}F_{1,\rho_v},\qquad \frac{d}{dt}\int m_t\,dV=\frac{d}{dt}\int e_t\,dV=0
$$

*Uses:* S4. *Operation:* symbolic comparison of fluxes; numeric chain-rule comparison of $F_0$ with $d/dt$ of $m_t$, $e_t$. *Checked by:* `check_conservation` in `scratch/check.py`: CONSERVATION: energy F1 - (k_v grad T + L_sub water F1) = [0, 0, 0] ; max rel |F0 - d(stored)/dt| over 30 states = 9.4e-11 (floating-point evaluation; S142 found it exact)

### S7. No-grain equations identical to S142

With $P_m\equiv1$ and $\nabla P_m=0$, the expanded $F_0$ and each $F_1$ component of all three equations are subtracted symbolically from the S142 ones. Every difference is zero. Only the six water and energy $F_1$ strings and the functions $F_{wet}$ and $\mathbf J_g$ changed.

$$
P_m\equiv1:\ (F_0,F_1)_{\phi,\rho_v,T_K}-(F_0,F_1)^{S142}_{\phi,\rho_v,T_K}=0
$$

*Uses:* S2, S4. *Operation:* substitution $P_m=1$, $\nabla P_m=0$; symbolic subtraction term by term. *Checked by:* `check_no_grain` in `scratch/check.py`: NOGRAIN: phi.F0:0, phi.F1x/y/z:0, rho_v.F0:0, rho_v.F1x/y/z:0, T_K.F0:0, T_K.F1x/y/z:0 ; functions changed or new ['F_wet','J_gx','J_gy','J_gz']

### S8. eps_g declared with its bounds

Following the order, $\epsilon_g$ is a param in resolution form. Its bounds are $\epsilon_{lo}=1.02\times10^{-3}$ (S152 S17) and $\epsilon_q\ell_g/L_s$ (S152 S18), its choice is $\epsilon_{g,c}=1.7\times10^{-3}$, elements_per_length is 1, and its description says that it sets no mesh spacing. The series leak is 3.1% (5 $\mu$m grains) and 0.31% (50 $\mu$m grains), as stated in the model description as a departure from brief section 3.4.

$$
\epsilon_{lo}=1.02\times10^{-3}\le\epsilon_g=1.7\times10^{-3}\le\frac{\epsilon_q\ell_g}{L_s}=2.78\times10^{-3},\qquad \frac{\epsilon_gL_s}{\ell_g}=0.031
$$

*Uses:* S3. *Operation:* numeric evaluation of the S152 bounds and value. *Checked by:* `check_numbers` in `scratch/check.py`: NUMBERS: eps_hi = 2.7778e-03 ; eps_lo = 1.020e-03 <= eps_gc = 1.7e-03 <= eps_hi: True ; sqrt(eps_lo eps_hi) = 1.6833e-03 ; leak 5 um = 0.0306, 50 um = 0.00306

### S9. Names, numbers and structure

Every name used in every expression is declared before use, no bare $e$ appears, no expression holds a decimal or exponent number, and every param is used. The schema library is not installed, so the required keys and the oneOf rule were checked by reading the file.

$$
\text{undeclared}=\varnothing,\quad \text{bare }e=0,\quad \text{unused params}=\varnothing
$$

*Uses:* S2, S3, S4, S8. *Operation:* token scan of all expressions. *Checked by:* `check_struct` in `scratch/check.py`: STRUCT: jsonschema not installed ; undeclared [] ; bare e 0 ; sci-notation numbers in exprs 0 ; decimal numbers in exprs 0 ; unused params []

### S10. Contract maps and round trip

to_contract and from_contract are the S142 maps, unchanged. A composition of the maps at 45 states, including deep-grain and pore points, recovers $\phi$ to round-off amplified by $1/(0.75\delta_w)$, and every value is finite at $P_m=0$.

$$
|\phi_b-\phi|\le9.5\times10^{-11},\quad T_K,\rho_v\ \text{exact}
$$

*Uses:* S1. *Operation:* composition of forward and back maps at random states. *Checked by:* `check_roundtrip` in `scratch/check.py`: ROUNDTRIP: 45 states: max |phi_b - phi| = 9.49e-11 ; max rel T_K 0.0e+00 ; max rel rho_v 0.0e+00 ; all finite True ; contract maps identical to S142: True

## Result

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Vapor leak through grains (C2) | Relative series leak $\epsilon_gL_s/\ell_g=3.1\times10^{-2}$ for 5 $\mu$m grains and $3.1\times10^{-3}$ for 50 $\mu$m grains. It is kept in the model and stated as a departure from brief 3.4; it conserves water and energy exactly. |
| Kink of $a_s$ at $\phi=1$ | Kept unchanged so the no-grain equations stay identical to S142. It is listed in the description as the next candidate for a smooth form. |
| Change of $F_{wet}$ by C1 | At most $\tfrac{\sqrt2}{4}\|\cos\theta\|\delta_a(1-S_g)\le3.5\times10^{-6}$ (S152 S9), and zero in the pore. Kept in the model. |

## Questions

- {'to': 'foreman', 'text': "As ordered, eps_g is declared in 'resolution' form (bounds [eps_lo, eps_q*l_g/L_s], choice eps_gc = 1.7e-3, elements_per_length = 1, derived_in S152), but it is dimensionless, not a length. If the test harness computes a mesh spacing as choice/elements_per_length for every resolution param, it would get 1.7e-3 'm' from eps_g. The description says eps_g sets no mesh spacing. Please confirm that the harness takes the mesh from W only, or allow eps_g to become a plain value param (value 0.0017, source S152)."}
- {'to': 'foreman', 'text': 'The lower bound eps_lo is the single number 1.02e-3 from S152 (the supremum over h -> 0 and over the ranges), not the condition-dependent S152 S17 expression. Is the constant acceptable as the resolution lower bound?'}
- {'to': 'foreman', 'text': 'N_pr and Q_s are both defined in S087 (an input now), and their descriptions cite it. Every other S087 value was confirmed in S087, so no source changed. jsonschema is not installed in the sandbox, so the schema was checked by reading the file, not by a validator.'}

