# 20261125-201254_S140_model

Run `20261130-021500_20261125-201254_S140_model` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Write model.json: the S123 model plus exactly the S135 and S139 changes, nothing else. No-grain equations identical to S107. (1) Replace the unknown psi_s with S135's local closed-form grain indicator, clamped to [0, 1]. Remove psi_s's field and equation. (2) Use S139's definition and storage of phi near and inside grains, its gas fraction (air volume, w - phi_e) and stored water, energy and ice. Use S139's local from_contract and to_contract, with no initialize entry. Leave out the S120 extension term. Output ice_fraction stays 0 inside grains. (3) Remove each name in the S138.Q1 and S139.Q2 lists only if no expression references it (S139.Q2 answer). A resolution length that stays keeps its derived bounds, value rule and mesh rule. (4) Description, known limits (S139.Q1 and Q3 answers): states outside the image get no guarantee; contact angle guaranteed from 30 to 150 degrees, about 3 degrees of error at 20 and 160; A2 and A3, with dependent bounds marked conditional; the S136.Q1 departures; the grain-side relaxation bound of S139.Q3. (5) Every parameter, and every function that uses a resolution length (e.g. N_pr, Q_s, gP_n, s_bar, tau_S041), cites an input step that names it. The inputs include S087, S041 and the read steps. (6) Checks: self-contained, each under 30 s, no symbolic simplification of the full system. Include a numeric round trip over 20 random states with pore_mask in [0, 1] for T_K, phi and rho_v. If a field fails it, return blocked with the reason.  Your inputs are in inputs/: goal.md (the goal brief; section 7 defines the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads), model_example.json (a small valid example of the format only: heat conduction in one uniform material, with made-up properties), the chosen approach (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the grain geometry as the aux field pore_mask, the parameters, helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field.  Parameters: a number from parameters.json is a param whose value equals it; a number fixed by a derivation step is a param with its value and "source": "<derive step id>" (that step must be given as input and contain the number); a number from the literature is a param with its value and "source": "<read step id>:<claim id>" of a quote-checked claim whose quote contains that number (a power-of-ten unit conversion is allowed); the run temperature is read with "from": "temp0" (in degrees C); alpha_c and the contact angle theta (in radians) are params with "condition"; a numerical length is a param with "resolution": its derived bounds and its value rule as expressions in the params, its mesh rule (elements across one such length) and the derivation steps they come from. Only integers and simple fractions may appear bare; pi is available by name. Conditions and resolution lengths have no value in the file: the solver sets them for each simulation.  pore_mask is the gridded grain geometry (1 in the pore space, 0 in a grain), sampled at the mesh nodes; how the model uses it is yours. ice_fraction and gas_fraction are the local volume fractions of ice and gas, each between 0 and 1 with ice_fraction + gas_fraction <= 1 (the rest is grain); for a model with sharp interfaces they are 0 or 1. Inside a grain a field may have no meaning and a map may be 0/0 there: give such a field a 'grain_value' (its value where pore_mask = 0), which from_contract uses there and nowhere else; every contract map must give finite values where pore_mask = 0. Temperatures in the solver are in degrees C. Write each conserved quantity's equation per unit volume so that its F1 is the physical flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $S_g$ | local pore indicator, clamp of pore_mask to [0,1] (S135 S1) | 1 | 1 | introduced |
| $w$ | pore weight delta_w + (1 - delta_w) S_g, fixed in time | 1 | 1 | introduced |
| $\sigma$ | floored indicator max(S_g, delta_w) (S139 S3) | 1 | 1 | introduced |
| $a$ | start of the ice-cap ramp, sigma - delta_w | 1 | 1 | introduced |
| $\lambda$ | scale w/(delta_w + (1 - delta_w) sigma) | 1 | 1 | introduced |
| $\kappa$ | ramp strength (1 - delta_w)(1 - sigma)/(1 - sigma + delta_w/2) | 1 | 0 | introduced |
| $R_\delta$ | C^1 ramp R_delta(phi - a) | 1 | 0 | introduced |
| $r_\delta$ | ramp slope r_delta(phi - a) | 1 | 0 | introduced |
| $\phi_e$ | stored ice content (S139 S4) | 1 | 0.5 | introduced |
| $\phi_e'$ | d phi_e / d phi | 1 | 1 | introduced |
| $a_s$ | gas share of the pore weight with the delta_a floor (S135 S5) | 1 | 0.5 | introduced |
| $g_P$ | floored norm sqrt(\|grad pore_mask\|^2 + delta_a^2/W^2) in the wetting term | $\mathrm{m^{-1}}$ | 6.67e+04 | introduced |
| $f_{ice}$ | contract ice fraction, clamp of phi_e to [0, w] | 1 | 0.5 | introduced |
| $f_{gas}$ | contract gas fraction w - f_ice | 1 | 0.5 | introduced |
| $m_t$ | stored water per unit volume | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $e_t$ | stored energy per unit volume relative to T_0 | $\mathrm{J\,m^{-3}}$ | 1e+03 | introduced |
| $\dot m$ | time derivative of m_t, F0 of the water equation | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 1e-06 | introduced |
| $\dot e$ | time derivative of e_t, F0 of the energy equation | $\mathrm{W\,m^{-3}}$ | 1 | introduced |
| $\mathbf J$ | water flux per gas-weighted area; physical flux S_g J | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 3e-09 | introduced |
| $k_v$ | thermal conductivity | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1 | introduced |
| $C_v$ | volumetric heat capacity | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1e+06 | introduced |
| $F_{wet}$ | wetting term of the phi equation | 1 | 1e-05 | introduced |
| $g_b$ | back-map intermediate min(max(I_c,0),w)/lambda | 1 | 0.5 | introduced |
| $u_c$ | back-map intermediate, part of g_b in the quadratic piece | 1 | 0 | introduced |
| $\phi_b$ | phi recovered by from_contract | 1 | 0.5 | introduced |
| $I_c$ | contract ice_fraction given to from_contract | 1 | 0.5 | introduced |
| $P_m$ | aux field pore_mask | 1 | 1 | introduced |
| $R_\phi$ | residual of the phi equation | 1 | 0 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from $-80$ to $0\,^\circ$C (given).
- **A2.** A2: As in S135 A2: $P_m=\sum_AN_AP_A$ with the field B-spline basis ($p=2$) and $P_A\in\{0,1\}$. The bounds that depend on it are marked conditional in the description.
- **A3.** A3: As in S139 A3: to_contract and from_contract evaluate pore_mask at the same points. Contract states outside the image get no guarantee.
- **A4.** A4: As in S139 A4: the storage rates are written with the clamps inactive, which is exact for $\phi\in[0,1]$.

## Derivation

### S1. Local grain indicator replaces psi_s

Per S135 S1, the unknown $\psi_s$, its screened-Poisson equation and $S_m(\psi_s)$ are removed. The clamped geometry input $S_g$ replaces them everywhere, and $|\nabla S_m|$ is replaced by $|\nabla P_m|$ in the wetting term. The model keeps three fields: $\phi$, $\rho_v$ and $T_K$.

$$
S_g=\min(\max(P_m,0),1),\qquad w=\delta_w+(1-\delta_w)S_g,\qquad \partial_tw=0
$$

*Uses:* given. *Operation:* substitution $S_m(\psi_s)\to S_g$; deletion of the $\psi_s$ field and equation (S135 S1, S139 S1). *Checked by:* `check_schema` in `scratch/check.py`: SCHEMA: manual check of the schema rules: errors [] ; fields ['phi', 'rho_v', 'T_K'] ; equations ['phi', 'rho_v', 'T_K'] ; from_contract keys ['T_K', 'phi', 'rho_v'] ; initialize entry: False

### S2. Phase-field equation without F_ex

The $\phi$ equation is S135 S9: the S123 $R_\phi$ with $S_m\to S_g$, the wetting norm $g_P$ built from $\nabla P_m$, and the S120 extension flux left out. $F_1$ is $S_gW^2\nabla\phi$.

$$
R_\phi=w\tau_\phi(\partial_t\phi+G_{lim})+S_gf'-S_g\lambda_cg'U-F_{wet}-\nabla\cdot(S_gW^2\nabla\phi),\quad F_{wet}=\sqrt2W\cos\theta\,\phi(1-\phi)g_P,\quad g_P=\sqrt{|\nabla P_m|^2+\delta_a^2/W^2}
$$

*Uses:* S1. *Operation:* transcription of S135 S9 into F0 and F1. *Checked by:* `check_s139` in `scratch/check.py`: S139: 400 states (pore_mask in [0,1], ramp, grain-side phi, S_g < delta_w): max relative |model - S139 transcription|: phi 0.0e+00

### S3. Stored ice content phi_e near and inside grains

S139 S3 and S4 define the ramp quantities and the strictly increasing map $\phi_e(\phi,S_g)$ with its slope. I write them as helper functions in this order, so the storage terms and the storage rates can use them.

$$
\sigma=\max(S_g,\delta_w),\ a=\sigma-\delta_w,\ \kappa=\tfrac{(1-\delta_w)(1-\sigma)}{1-\sigma+\delta_w/2},\ \lambda=\tfrac{w}{\delta_w+(1-\delta_w)\sigma},\ \phi_e=\lambda(\phi-\kappa R_\delta(\phi-a)),\ \phi_e'=\lambda(1-\kappa r_\delta(\phi-a))
$$

*Uses:* S1. *Operation:* transcription of S139 S3, S4. *Checked by:* `check_s139` in `scratch/check.py`: S139: max relative |model - S139 transcription|: m_t 0.0e+00, e_t 0.0e+00 ; to_contract fractions max abs diff 0.0e+00

### S4. Storage, transport and output fractions in phi_e

Per S135 S5 and S6 and S139 S1 and S5, gas is counted by $a_s$ (which replaces $a_g$), and ice by $\phi_e$ in $m_t$, $e_t$, $C_v$ and $k_v$. The flux keeps the S107 projector with $a_s$. The contract gas is the air volume $w-f_{ice}$.

$$
a_s=\delta_a+(1-\delta_a)\min(\max(1-\tfrac{\phi_e}{w},0),1),\ m_t=\rho_i\phi_e+\rho_vwa_s,\ e_t=C_v(T_K-T_0)+L_{sub}\rho_vwa_s,\ f_{ice}=\min(\max(\phi_e,0),w),\ f_{gas}=w-f_{ice}
$$

*Uses:* S3. *Operation:* substitution of S3 into the S107 storage and flux forms. *Checked by:* `check_s139` in `scratch/check.py`: S139: max relative |model - S139 transcription|: phi 0.0e+00, rho_v 0.0e+00, T_K 0.0e+00, m_t 0.0e+00, e_t 0.0e+00

### S5. Storage rates (F0 of water and energy)

S139 S8 gives $\dot m$ and $\dot e$ by the chain rule, with $\partial_tw=0$ and $dC_{dt}$ folded in. I check them against a 70-digit central difference of $m_t$ and $e_t$, including states inside the ramp and states with grain-side $\phi$.

$$
\dot m=(\rho_i-(1-\delta_a)\rho_v)\phi_e'\partial_t\phi+wa_s\partial_t\rho_v,\quad \dot e=C_v\partial_tT_K+(T_K-T_0)(c_i\rho_i-C_g)\phi_e'\partial_t\phi+L_{sub}(wa_s\partial_t\rho_v-(1-\delta_a)\rho_v\phi_e'\partial_t\phi)
$$

*Uses:* S4. *Operation:* product and chain rule in $t$ (S139 S8); numerical differentiation. *Checked by:* `check_rates` in `scratch/check.py`: RATES: 60 states (70 digits, central difference, ramp and grain-side cases): max rel |dm_dt - d_t m_t| = 5.6e-42 ; max rel |de_dt - d_t e_t| = 4.5e-41

### S6. Conservation-form equations

Water and energy are written per unit volume, with $F_1$ minus the physical flux, as in S123. Every term of each equation has the same units.

$$
\dot m+\nabla\cdot(S_g\mathbf J)=0,\qquad \dot e-\nabla\cdot(k_v\nabla T_K-L_{sub}S_g\mathbf J)=0,\qquad R_\phi=0
$$

*Uses:* S2, S5. *Operation:* collection into $F_0-\nabla\cdot F_1=0$; pint evaluation of each term. *Checked by:* `check_units` in `scratch/check.py`: UNITS: function unit mismatches [] ; phi: F0 terms ['dimensionless'], div F1 terms ['dimensionless'], consistent=True ; rho_v: F0 and div F1 terms ['kilogram / meter ** 3 / second'], consistent=True ; T_K: F0 and div F1 terms ['kilogram / meter / second ** 3'] (= W m^-3), consistent=True ; contract fractions dimensionless

### S7. Local contract maps and back map

to_contract inlines $f_{ice}$ and $f_{gas}$ from S4, because functions may not be used there. from_contract is the S139 S7 piecewise inverse, with no initialize entry. I add only a $[0,1]$ clamp as a round-off guard: in double precision the S139 expression exceeds 1 by up to $7.5\times10^{-11}$, which would put $\phi$ outside its field bounds. The field $\phi$ has grain value 0, so ice_fraction is 0 at grain points.

$$
\phi_b=\min\!\Big(\max\!\Big(\min(g_b,a)+\tfrac{2u_c}{1+\sqrt{1-2\kappa u_c/\delta_w}}+\tfrac{\max(g_b-a-\delta_w(1-\kappa/2),0)}{1-\kappa},0\Big),1\Big),\ g_b=\tfrac{\min(\max(I_c,0),w)}{\lambda}
$$

*Uses:* S3, S4. *Operation:* transcription of S139 S5 and S7; numeric round trip. *Checked by:* `check_roundtrip` in `scratch/check.py`: ROUNDTRIP: 20 random states, pore_mask in [0,1]: max error phi (abs) 5.4e-11, rho_v (rel) 0.0e+00, T_K (rel) 0.0e+00 ; failures (> 1e-8): 0 ; 20000 sweep states: phi_b in [0, 1 + 0.0e+00] ; grain point: ice_fraction 0.000e+00, gas_fraction 1.000e-06, back maps finite: True

### S8. Names removed only when unreferenced

I remove the S139.Q2 and S135.Q5 names, plus $\psi_s$ and $a_g$, which the derivations replaced. The scan shows that no expression references any of them, and that every name used is declared. $W$ is the only resolution length left, and it keeps its bounds, value rule and mesh rule.

$$
\{\chi_c,m_{ra},b_{min},x_{leak},\ell_{st},\ell_{sl},R_{gmin},c_{ext},\xi_g,\ell_s,m_{sh},dC_{dt},C_{v,t},S_{sh},\ldots,\psi_s,a_g\}\cap\text{referenced}=\varnothing
$$

*Uses:* S1, S2, S3, S4. *Operation:* token scan of every expression, bound and test range. *Checked by:* `check_names` in `scratch/check.py`: NAMES: undeclared [] ; removed names still present [] ; unreferenced params [] ; unreferenced functions ['m_t', 'e_t', 'f_gas'] (diagnostics) ; W kept with bounds/choice/mesh rule: [('h_m', 1, ['S085', 'S087'])]

### S9. No-grain equations identical to S107

With $P_m\equiv1$ and $\nabla P_m=0$, I evaluate the new model and the S107 model file, the latter at $\psi_s=1$, at 200 random states. Half of them have $\phi$ outside $[0,1]$. All three residuals agree to round-off.

$$
P_m\equiv1:\ (F_0,F_1)_{\phi,\rho_v,T_K}=(F_0,F_1)^{S107}_{\phi,\rho_v,T_K}
$$

*Uses:* S6. *Operation:* numerical term-by-term comparison with inputs/S107_model.json. *Checked by:* `check_s107` in `scratch/check.py`: S107: pore_mask = 1, 200 states: max relative |new - S107| per equation: phi 0.0e+00, rho_v 2.2e-16, T_K 2.1e-16 ; psi_s equation absent: True

### S10. Citations of parameters and W-dependent functions

Each sourced parameter value appears in its cited input step. Parameters with a value equal the parameters.json values. Every function that depends on $W$ cites an input step in its description.

$$
\forall p\ \text{with source}:\ \text{value}(p)\in\text{step}(p);\quad \forall f\ni W:\ \text{cites an input step}
$$

*Uses:* S8. *Operation:* text search of the cited input files. *Checked by:* `check_sources` in `scratch/check.py`: SOURCES: 21 sourced params; value not found in cited step: [] ; parameters.json mismatches: [] ; without source and not a parameters.json value: ['p_a', 'P_1', 'T_1'] (conditions.pressure and the 1 Pa, 1 K of the P_vs law) ; W-dependent functions all cite input steps (gP_n S135, N_pr S078/S087, Q_s S087, s_bar S087/S050, tau_S041 S041/S087, ...)

## Result

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Round-off of the back map | The slope of $\phi_e$ can be as small as $0.75\delta_w$, so round-off in ice_fraction grows to about $10^{-10}$ in the recovered $\phi$ (measured $5.4\times10^{-11}$). The added $[0,1]$ clamp changes $\phi_b$ by at most $7.5\times10^{-11}$. |
| Output-vs-stored gap and floor gas | $\delta_a\rho_vf_{ice}\le5.3\times10^{-11}$ of the ice mass, and $f_{gas}\le\tfrac32\delta_w$ under ice touching a grain (S139 S6, S10). Both are kept in the model and stated in the description. |

## Questions

- {'to': 'foreman', 'text': "The S136 answer is not in inputs/. For the 'S136.Q1 departures' I listed the bounded departures that S135 and S139 derive: the output-vs-stored gap, the floor gas, the forward departures on harness states, contact-line grain-node values and back-map round-off. Is this the intended list?"}
- {'to': 'foreman', 'text': 'The S138.Q1 list is not in inputs/. I removed the S139.Q2 and S135.Q5 names (none is referenced) and psi_s and a_g, which the derivations replaced. Do any other S138.Q1 names need the same scan?'}
- {'to': 'foreman', 'text': "I wrapped S139's back map in Min(Max(...,0),1) as a round-off guard. Unclamped, it gave phi up to 1 + 7.5e-11 in double precision, which is outside the phi field bounds. Is this guard acceptable as part of 'exactly the S139 changes'?"}
- {'to': 'foreman', 'text': "I read 'ice_fraction stays 0 inside grains' as: phi has grain value 0, and phi = 0 is a fixed point of its equation where S_g = 0 and grad pore_mask = 0, so ice_fraction is exactly 0 there. In the wall band, grain-side phi can still store up to 3/2 delta_w (S139 S6). Is that the intended meaning?"}

