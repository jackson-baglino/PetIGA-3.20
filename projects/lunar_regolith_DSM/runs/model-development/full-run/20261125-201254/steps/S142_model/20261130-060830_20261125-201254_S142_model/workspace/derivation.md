# 20261125-201254_S142_model

Run `20261130-060830_20261125-201254_S142_model` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Rebuild model.json from S123 plus exactly the S135 and S139 changes. S140's file is unavailable; do not reproduce it. No-grain equations identical to S107. (1) Replace psi_s with S135's local grain indicator, clamped to [0,1]; remove its field and equation. (2) Use S139's phi near and in grains, gas fraction w - phi_e, stored water, energy and ice, and its local from/to_contract; no initialize entry. Guard the phi back map with Min(Max(...,0),1) for round-off only. Leave out the S120 extension term. (3) Remove each S138.Q1, S139.Q2 and S135.Q5 name (see S140.Q2 and S141.Q2 answers) only if nothing references it. A resolution length that stays keeps its bounds, value rule and mesh rule. (4) Introduce no helper that depends on a resolution length (e.g. gP_n) unless an input derivation names it; write it inline or use S123/S135/S139 names. If impossible, return blocked and name the expression. (5) Every parameter, and every function using a resolution length, cites an input step that names it. (6) Description: state the known limits of the S139.Q1/Q3 and S140.Q1/Q4 answers, each with its derived size; totals stay exactly conserved. (7) Checks: self-contained, each under 30 s, no symbolic simplification of the full system; numeric round trip over 20 random states (pore_mask in [0,1]) for T_K, phi and rho_v. If a field fails it, return blocked with the reason.  Your inputs are in inputs/: goal.md (the goal brief; section 7 defines the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads), model_example.json (a small valid example of the format only: heat conduction in one uniform material, with made-up properties), the chosen approach (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the grain geometry as the aux field pore_mask, the parameters, helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field.  Parameters: a number from parameters.json is a param whose value equals it; a number fixed by a derivation step is a param with its value and "source": "<derive step id>" (that step must be given as input and contain the number); a number from the literature is a param with its value and "source": "<read step id>:<claim id>" of a quote-checked claim whose quote contains that number (a power-of-ten unit conversion is allowed); the run temperature is read with "from": "temp0" (in degrees C); alpha_c and the contact angle theta (in radians) are params with "condition"; a numerical length is a param with "resolution": its derived bounds and its value rule as expressions in the params, its mesh rule (elements across one such length) and the derivation steps they come from. Only integers and simple fractions may appear bare; pi is available by name. Conditions and resolution lengths have no value in the file: the solver sets them for each simulation.  pore_mask is the gridded grain geometry (1 in the pore space, 0 in a grain), sampled at the mesh nodes; how the model uses it is yours. ice_fraction and gas_fraction are the local volume fractions of ice and gas, each between 0 and 1 with ice_fraction + gas_fraction <= 1 (the rest is grain); for a model with sharp interfaces they are 0 or 1. Inside a grain a field may have no meaning and a map may be 0/0 there: give such a field a 'grain_value' (its value where pore_mask = 0), which from_contract uses there and nowhere else; every contract map must give finite values where pore_mask = 0. Temperatures in the solver are in degrees C. Write each conserved quantity's equation per unit volume so that its F1 is the physical flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $P_m$ | aux field: gridded grain geometry, 1 in pore and 0 in grain at the mesh nodes | 1 | 1 | introduced |
| $S_g$ | local pore indicator, clamped pore_mask (S135 S1) | 1 | 1 | introduced |
| $w$ | pore (storage) weight, fixed in time | 1 | 1 | introduced |
| $\sigma$ | floored indicator max(S_g, delta_w) (S139 S3) | 1 | 1 | introduced |
| $a$ | start of the ice-cap ramp, sigma - delta_w | 1 | 1 | introduced |
| $\lambda$ | scale of the stored-ice map (S139 S3) | 1 | 1 | introduced |
| $\kappa$ | ramp strength in [0,1) (S139 S3) | 1 | 0 | introduced |
| $R_\delta$ | C^1 ramp min(max(X,0),delta_w)^2/(2 delta_w) + max(X - delta_w, 0), written inline | 1 | 0 | introduced |
| $r_\delta$ | ramp slope min(max(X,0),delta_w)/delta_w, written inline | 1 | 0 | introduced |
| $\phi_e$ | stored ice content (S139 S4) | 1 | 0.5 | introduced |
| $\phi_e'$ | d phi_e / d phi | 1 | 1 | introduced |
| $a_s$ | gas share of the pore weight with the delta_a floor | 1 | 0.5 | introduced |
| $f_{ice}$ | contract ice fraction | 1 | 0.5 | introduced |
| $f_{gas}$ | contract gas fraction | 1 | 0.5 | introduced |
| $m_t$ | stored water per unit volume | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $e_t$ | stored energy per unit volume relative to T_0 | $\mathrm{J\,m^{-3}}$ | 1e+03 | introduced |
| $C_v$ | volumetric heat capacity | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1e+06 | introduced |
| $k_v$ | thermal conductivity | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1 | introduced |
| $\mathbf J$ | water flux per gas-weighted area (functions J_x, J_y, J_z); physical flux S_g J | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 3e-09 | introduced |
| $G_n$ | projected gradient (S107) | $\mathrm{K\,kg\,m^{-3}}$ | 0.0001 | introduced |
| $\dot m$ | F0 of the water equation, time derivative of m_t | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 1e-06 | introduced |
| $\dot e$ | F0 of the energy equation, time derivative of e_t | $\mathrm{W\,m^{-3}}$ | 1 | introduced |
| $F_{wet}$ | wetting term of the phi equation | 1 | 1e-05 | introduced |
| $R_\phi$ | residual of the phi equation | 1 | 0 | introduced |
| $g_b$ | back-map intermediate min(max(I_c,0),w)/lambda, written inline | 1 | 0.5 | introduced |
| $u_c$ | back-map intermediate, part of g_b in the quadratic piece, written inline | 1 | 0 | introduced |
| $\phi_b$ | phi recovered by from_contract | 1 | 0.5 | introduced |
| $I_c$ | contract ice_fraction given to from_contract | 1 | 0.5 | introduced |
| $T_c$ | contract temperature in degrees C | $\mathrm{K}$ | -73 | introduced |
| $\xi_{eq}$ | equivalent width of the mesh-fixed wall band (S135 S15) | $\mathrm{m}$ | 4.3e-08 | introduced |
| $\Delta M$ | water per wall area stored by grain-side relaxation (S139 S12) | $\mathrm{kg\,m^{-2}}$ | 4.5e-10 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; the temperature range and conditions of the brief (given).
- **A2.** A2: As in S135 A2 and S139 A3, pore_mask is evaluated with the field B-spline basis ($p=2$) from control values in $\{0,1\}$, and at the same points in to_contract and from_contract.
- **A3.** A3: As in S139 A4, the storage rates are written with the clamps inactive; this is exact for $\phi\in[0,1]$, which the $\phi$ equation keeps invariant (S135 S10).
- **A4.** A4: The S138.Q1, S140 and S141 files are not in inputs/. Names are removed only from the S135.Q5 and S139.Q2 lists, and only when the scan shows them unreferenced.

## Derivation

### S1. Base file and removals

I start from S123_model.json and remove the field $\psi_s$ with its equation (S135 S1). I also remove each name on the S135.Q5 and S139.Q2 lists, but only after a scan shows that nothing references it. $W$ is now the only resolution length; its bounds, value rule and mesh rule are kept unchanged.

$$
\text{model}=\text{S123}-\{\psi_s,\xi_g,\ell_s,c_{ext},\chi_c,m_{ra},b_{min},x_{leak},\ell_{st},\ell_{sl},R_{gmin},S_{sh},dS_{sh},w_{dt},\mathbf F_{ex},D_e,C_{v,t},dC_{dt}\}
$$

*Uses:* given. *Operation:* transcription of S123; deletion of unreferenced listed names; token scan. *Checked by:* `check_diff_s123` in `scratch/check.py`: DIFF vs S123: functions removed ['C_v_t','D_e','F_ex_x','F_ex_y','F_ex_z','G_e','N_psi','S_sh','a_g','chi_e','dC_dt','dS_sh','gpsi_n','m_sh','w_dt'] ; params removed ['R_gmin','b_min','c_ext','chi_c','ell_s','ell_sl','ell_st','m_ra','x_leak','xi_g'] ; W bounds/choice/mesh rule unchanged True ; STRUCT: undeclared [] ; removed names still present [] ; unused params []

### S2. Local grain indicator and fixed pore weight

I replace $S_m(\psi_s)$ by the clamped geometry input, as in S135 S1 and S3. The pore weight then depends only on fixed input, so $\partial_tw=0$, and the former $w_{dt}$ terms drop out.

$$
S_g=\min(\max(P_m,0),1),\qquad w=\delta_w+(1-\delta_w)S_g,\qquad \partial_tw=0
$$

*Uses:* S1. *Operation:* substitution $S_m\to S_g$, $|\nabla S_m|\to|\nabla P_m|$. *Checked by:* `check_s139` in `scratch/check.py`: S139: definitions checked 22, max relative residual over 40 states 1.6e-15

### S3. Stored ice map of S139

I transcribe the S139 S3 and S4 map. It is strictly increasing in $\phi$, takes the value 0 at $\phi=0$ and $w$ at $\phi=1$, and equals $\phi$ where $S_g=1$. The ramps are written inline with Min and Max, so no new helper depends on $W$.

$$
\phi_e=\lambda\big(\phi-\kappa R_\delta(\phi-a)\big),\quad \phi_e'=\lambda\big(1-\kappa r_\delta(\phi-a)\big),\quad \sigma=\max(S_g,\delta_w),\ a=\sigma-\delta_w,\ \kappa=\tfrac{(1-\delta_w)(1-\sigma)}{1-\sigma+\delta_w/2},\ \lambda=\tfrac{w}{\delta_w+(1-\delta_w)\sigma}
$$

*Uses:* S2. *Operation:* definition (transcription of S139 S3, S4). *Checked by:* `check_s139` in `scratch/check.py`: S139: 31 tuple entries; definitions checked 22 (including sig_g, a_r, lam_s, kap, phi_e, dphi_e), max relative residual 1.6e-15

### S4. Fractions, storage and transport in phi_e

The gas share, the output fractions, the stored water and energy, the conductivity, the heat capacity and the flux are written in $\phi_e$, as in S139. The clamp on $f_{ice}$ is a round-off guard only.

$$
a_s=\delta_a+(1-\delta_a)\min(\max(1-\tfrac{\phi_e}{w},0),1),\ f_{ice}=\min(\max(\phi_e,0),w),\ f_{gas}=w-f_{ice},\ m_t=\rho_i\phi_e+\rho_vwa_s,\ e_t=C_v(T_K-T_0)+L_{sub}\rho_vwa_s
$$

*Uses:* S3. *Operation:* substitution of S3 into the S135 S6 forms. *Checked by:* `check_units` in `scratch/check.py`: UNITS: functions with wrong units [] ; equations: phi dimensionless, rho_v kilogram / meter ** 3 / second, T_K kilogram / meter / second ** 3 (= W m^-3)

### S5. Storage rates as F0

Because $\partial_tw=0$ and the clamps are inactive for $\phi\in[0,1]$, the chain rule gives $F_0$ of the water and energy equations as the exact time derivatives of $m_t$ and $e_t$. The continuous equations therefore conserve the totals exactly.

$$
\dot m=(\rho_i-(1-\delta_a)\rho_v)\phi_e'\partial_t\phi+wa_s\partial_t\rho_v,\quad \dot e=C_v\partial_tT_K+(T_K-T_0)(c_i\rho_i-C_g)\phi_e'\partial_t\phi+L_{sub}(wa_s\partial_t\rho_v-(1-\delta_a)\rho_v\phi_e'\partial_t\phi)
$$

*Uses:* S4. *Operation:* product and chain rule in $t$ (S139 S8). *Checked by:* `check_rates` in `scratch/check.py`: RATES: 60 states (20 in each piece of phi_e): max rel |dm_dt - d m_t/dt| = 1.4e-21 ; max rel |de_dt - d e_t/dt| = 1.2e-18

### S6. Field equations in F0 - div F1 form

The three equations are those of S139 S14 with $R_\phi$ from S135 S9, and without the S120 extension term. $F_1$ of the water and energy equations is minus the physical flux.

$$
\dot m+\nabla\cdot(S_g\mathbf J)=0,\quad \dot e-\nabla\cdot(k_v\nabla T_K-L_{sub}S_g\mathbf J)=0,\quad w\tau_\phi(\partial_t\phi+G_{lim})+S_gf'-S_g\lambda_cg'U-F_{wet}-\nabla\cdot(S_gW^2\nabla\phi)=0
$$

*Uses:* S4, S5. *Operation:* collect into $F_0-\nabla\cdot F_1$. *Checked by:* `check_s139` in `scratch/check.py`: field equations equal S139 term by term [phiF0, phiF1, rhoF0, rhoF1, TF0, TF1]: [True, True, True, True, True, True]

### S7. No-grain equations equal S107

With $P_m\equiv1$ and $\nabla P_m=0$, every $F_0$ and $F_1$ is compared numerically with S107 evaluated at $\psi_s=1$, $\nabla\psi_s=0$ and $\partial_t\psi_s=0$.

$$
P_m\equiv1:\ (F_0,F_1)_{\phi,\rho_v,T_K}=(F_0,F_1)^{S107}_{\phi,\rho_v,T_K}
$$

*Uses:* S6. *Operation:* substitution $P_m=1$; numeric comparison at 50 random states. *Checked by:* `check_no_grain` in `scratch/check.py`: NOGRAIN: max relative |model - S107|: phi F0 0.0, F1 0.0 ; rho_v F0 2.0e-16, F1 0.0 ; T_K F0 3.4e-16, F1 0.0

### S8. Contract maps and numeric round trip

to_contract writes $f_{ice}$ and $f_{gas}$ inline in fields and params. from_contract is the S139 S7 piecewise inverse, guarded by $\min(\max(\cdot,0),1)$. Every map is finite at $P_m=0$, so $\phi$ needs no grain value. The round trip is exact up to round-off amplified by $1/(0.75\delta_w)$.

$$
\phi_b=\min\!\Big(\max\!\Big(\min(g_b,a)+\tfrac{2u_c}{1+\sqrt{1-2\kappa u_c/\delta_w}}+\tfrac{\max(g_b-a-\delta_w(1-\kappa/2),0)}{1-\kappa},0\Big),1\Big),\ g_b=\tfrac{\min(\max(I_c,0),w)}{\lambda}
$$

*Uses:* S3, S4. *Operation:* composition of the forward and back maps at 20 random states with pore_mask in [0,1]. *Checked by:* `check_roundtrip` in `scratch/check.py`: ROUNDTRIP: 20 random states: max |phi_b - phi| = 9.85e-11 (tol 1e-9) ; max rel T_K 0.0 ; max rel rho_v 0.0 ; pass all ; max |f_ice(phi_b) - f_ice| = 1.1e-16 ; max |f_ice + f_gas - w| = 0.0 ; extremes 8.2e-11 ; all finite True ; harness [0.0, 0.3, 1.0, 0.0]

### S9. Parameters and sources

Every sourced value appears in the input step it cites. $G_g$ now cites S048 with 3.361208, the number S048 contains. $W$'s derived_in is S048 and S087, both inputs. Every function that depends on $W$ cites an input step that names it.

$$
W\in\Big[h_m,\ \min\big(\sqrt{\epsilon_\chi}R_{min},\tfrac{\epsilon_q\ell_T}{2J_k(1-k_a/k_i)},\tfrac{\epsilon_q\ell_T}{2G_g},\tfrac{6s_{cap}\gamma_{iv}m_w}{\sqrt2\rho_ik_BT_{off}U_{imax}}\big)\Big],\ W=h_m
$$

*Uses:* S1. *Operation:* string search of the input steps. *Checked by:* `check_sources` in `scratch/check.py`: SOURCES: sourced params whose value is not in the cited input: [] ; derived_in W S048 True, S087 True ; functions depending on W not citing an input step that names them: [] ; NUMBERS: W upper bound 1.859451e-07 with either G_g ; h_m inside: True

### S10. Known limits in the description

The description states the S139.Q1 and Q3 limits with their derived sizes: the back-map image, the 30 to 150 degree contact-angle range, the pore_mask evaluation assumption and $\Delta M$. It also states every other S139 limit, because the S140.Q1/Q4 texts are not available. Totals stay exactly conserved.

$$
\tfrac{\delta_a\rho_{vs}(T_{off})}{\rho_i}=5.3\times10^{-11},\ \xi_{eq}=\sqrt{p/24}\,h=4.3\times10^{-8}\,\mathrm m<7.4\times10^{-8}\,\mathrm m\ (20^\circ,160^\circ),\ L_{sub}\Delta M=1.3\times10^{-3}\,\mathrm{J\,m^{-2}}
$$

*Uses:* S5, S8. *Operation:* numeric re-evaluation of the quoted sizes. *Checked by:* `check_numbers` in `scratch/check.py`: NUMBERS: delta_a rho_vs/rho_i = 5.28e-11 ; contact bound at 20,30,150,160 deg = 7.44e-08, 4.32e-08, 4.32e-08, 7.44e-08 ; xi_eq = 4.33e-08 ; p h/2 = 1.50e-07 ; curved shift 7.5e-10 ; L_sub dM = 1.27e-03 ; 1.5 delta_w = 1.5e-06

## Result

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Change of $G_g$ from 3.36120802 to 3.361208 | Required so that the value appears in an input step (S048). The relative change is 6e-9, and $G_g$ enters only the $W$ upper bound, which is unchanged to 7 digits. |
| Round-off amplification in the back map | The smallest slope of $\phi_e$ is $0.75\delta_w$, so the recovered $\phi$ departs by up to $10^{-10}$ (9.85e-11 measured). $f_{ice}$ is recovered to 1.1e-16. |
| Output-vs-stored gap | $m_t-(\rho_if_{ice}+\rho_vf_{gas})=\delta_a\rho_vf_{ice}$, at most 5.3e-11 of the ice mass. It is stated in the description; the stored totals are exactly conserved. |

## Questions

- {'to': 'foreman', 'text': 'The S140.Q1/Q4 and S141.Q2 answers are not in inputs/. The description states the S139.Q1/Q3 limits (L1 to L4) and every other derived limit of S139 and S135 (L5 to L9), each with its size. Please confirm that this covers the S140.Q1/Q4 answers, or supply their text.'}
- {'to': 'foreman', 'text': 'The S138.Q1 list is not in inputs/. I removed the S135.Q5 and S139.Q2 names (xi_g, ell_s, c_ext, chi_c, m_ra, b_min, x_leak, ell_st, ell_sl, R_gmin and the psi_s/F_ex helpers) after a scan showed them unreferenced. a_g, C_v_t and dC_dt are replaced by S135/S139 definitions. Should any other S138.Q1 name be scanned?'}
- {'to': 'foreman', 'text': 'S123 cited S091 for G_g = 3.36120802, but S091 is not an input. I set G_g = 3.361208 with source S048, which contains that number; the W bound is unchanged to 7 digits. Is that acceptable?'}

