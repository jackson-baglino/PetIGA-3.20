# 20261125-201254_S136_model

Run `20261130-012801_20261125-201254_S136_model` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Write model.json: S123 plus exactly the S135 changes, nothing else. (1) Replace the unknown psi_s with S135's local closed-form grain indicator from pore_mask and grad pore_mask, keeping its clamp to [0, 1]. Remove psi_s's field and equation. (2) Use S135's forms for gas fraction and stored water, energy and ice, so that grain-point ice stores nothing. Use S135's local from_contract with no initialize entry. Leave out the S120 extension term if S135 removed it. (3) to_contract (S135.Q4): f_gas is the physical air volume, so 1 - f_ice - f_gas is the grain. State the forward departure bound (about 1e-5, S134.Q3) and the conservation in time of water and energy counted through the output fractions. (4) S135.Q5: remove xi_g, ell_s, c_ext, S_sh, dS_sh, gpsi_n, w_dt, chi_e, N_psi, G_e, F_ex_* and D_e, with their bounds and mesh rules, where they are unused. Keep every other resolution length with its bounds, value rule and mesh rule. (5) In the description, state as known limits: the mesh-set wall-band width; a contact-angle error of about 3 degrees at 20 and 160 degrees, within the S087 bound from 30 to 150 degrees, with the moment equivalence assumed (S135.Q1); the restart-from-contract effects (S135.Q2); and assumption A2, with any bound that depends on it marked conditional (S135.Q3). The no-grain equations stay identical to S107. Every parameter cites its source, as in S123.  Your inputs are in inputs/: goal.md (the goal brief; section 7 defines the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads), model_example.json (a small valid example of the format only: heat conduction in one uniform material, with made-up properties), the chosen approach (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the grain geometry as the aux field pore_mask, the parameters, helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field.  Parameters: a number from parameters.json is a param whose value equals it; a number fixed by a derivation step is a param with its value and "source": "<derive step id>" (that step must be given as input and contain the number); a number from the literature is a param with its value and "source": "<read step id>:<claim id>" of a quote-checked claim whose quote contains that number (a power-of-ten unit conversion is allowed); the run temperature is read with "from": "temp0" (in degrees C); alpha_c and the contact angle theta (in radians) are params with "condition"; a numerical length is a param with "resolution": its derived bounds and its value rule as expressions in the params, its mesh rule (elements across one such length) and the derivation steps they come from. Only integers and simple fractions may appear bare; pi is available by name. Conditions and resolution lengths have no value in the file: the solver sets them for each simulation.  pore_mask is the gridded grain geometry (1 in the pore space, 0 in a grain), sampled at the mesh nodes; how the model uses it is yours. ice_fraction and gas_fraction are the local volume fractions of ice and gas, each between 0 and 1 with ice_fraction + gas_fraction <= 1 (the rest is grain); for a model with sharp interfaces they are 0 or 1. Inside a grain a field may have no meaning and a map may be 0/0 there: give such a field a 'grain_value' (its value where pore_mask = 0), which from_contract uses there and nowhere else; every contract map must give finite values where pore_mask = 0. Temperatures in the solver are in degrees C. Write each conserved quantity's equation per unit volume so that its F1 is the physical flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $S_g$ | local pore indicator min(max(pore_mask,0),1), replacing S_m(psi_s) (S135 S1) | 1 | 1 | introduced |
| $P_m$ | aux field pore_mask: 1 in pore, 0 in grain | 1 | 1 | introduced |
| $w$ | storage (pore) weight delta_w + (1 - delta_w) S_g, fixed in time | 1 | 1 | introduced |
| $\phi_e$ | stored ice content: phi capped at S_g by C^1 ramps of width delta_w (S135 S4) | 1 | 0.5 | introduced |
| $R_\delta$ | ramp R_delta(X) = min(max(X,0),delta_w)^2/(2 delta_w) + max(X - delta_w, 0); the model's R_1, R_2, R_3 at X_1, X_2, X_3 | 1 | 0 | introduced |
| $X_k$ | ramp arguments X_1 = phi - S_g + delta_w, X_2 = phi - 1 + delta_w S_g, X_3 = delta_w - S_g | 1 | -0.5 | introduced |
| $\phi_e'$ | d phi_e/d phi = 1 - r_delta(X_1) + r_delta(X_2), r_delta(X) = min(max(X,0),delta_w)/delta_w | 1 | 1 | introduced |
| $a_s$ | gas share of the pore weight, delta_a + (1 - delta_a) clamp(1 - phi_e/w) | 1 | 0.5 | introduced |
| $|\nabla P_m|_n$ | floored norm sqrt(\|grad pore_mask\|^2 + delta_a^2/W^2) | $\mathrm{m^{-1}}$ | 70 | introduced |
| $f_{ice}$ | contract ice_fraction, phi_e clamped to [0, w] against round-off | 1 | 0.5 | introduced |
| $f_{gas}$ | contract gas_fraction w - f_ice, the physical air volume | 1 | 0.5 | introduced |
| $m_t$ | stored water per volume rho_i phi_e + rho_v w a_s | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $e_t$ | stored energy per volume C_v (T_K - T_0) + L_sub rho_v w a_s | $\mathrm{J\,m^{-3}}$ | 1e+03 | introduced |
| $C_v$ | volumetric heat capacity c_i rho_i phi_e + C_g (w - phi_e) + c_r rho_r (1 - w) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1e+06 | introduced |
| $k_v$ | conductivity k_i phi_e + k_a (w - phi_e) + k_r (1 - w) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1 | introduced |
| $\mathbf J$ | water flux per gas-weighted area with a_s; physical flux S_g J | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 3e-09 | introduced |
| $E_{out}$ | energy per volume counted through the output fractions | $\mathrm{J\,m^{-3}}$ | 1e+03 | introduced |
| $I_h$ | input ice fraction interpolated with the field basis | 1 | 0.5 | introduced |
| $G_h$ | input gas fraction interpolated with the field basis | 1 | 0.5 | introduced |
| $\rho_{vs}(T_{hi})$ | saturation vapor density at 273.15 K | $\mathrm{kg\,m^{-3}}$ | 0.00485 | introduced |
| $T_0$ | run temperature in kelvin, energy reference | $\mathrm{K}$ | 200 | introduced |
| $\delta_w$ | storage-weight floor and ramp width (S087) | 1 | 1e-06 | introduced |
| $\delta_a$ | gas-factor floor (S087) | 1 | 1e-05 | introduced |
| $h$ | mesh spacing 0.15 um | $\mathrm{m}$ | 1.5e-07 | introduced |
| $p$ | B-spline degree (2) | 1 | 2 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; the temperature range and conditions of the brief (given).
- **A2.** A2: As in S135: $P_m$ reaches quadrature points as $\sum_AN_AP_A$ with the field B-spline basis (degree $p=2$), and $P_A\in\{0,1\}$; harness states have $I+G=1$ at pore points and $0$ at grain points. Unconfirmed (S135.Q3); bounds that depend on it are marked conditional in the description.

## Derivation

### S1. Base file and removals

I start from S123_model.json and apply only the S135 changes with a script (scratch/build.py). The field $\psi_s$ and its equation go, as do $\xi_g$, $\ell_s$, $c_{ext}$ and the unused functions $S_{sh}$, $dS_{sh}$, $gpsi_n$, $w_{dt}$, $\chi_e$, $N_\psi$, $G_e$, $F_{ex,*}$, $D_e$. I also remove $m_{sh}=\ell_s/\xi_g$, which referred to the removed lengths. $W$ keeps its bounds, choice and mesh rule.

$$
\text{fields}=(\phi,\rho_v,T_K),\qquad \text{resolution lengths}=\{W\},\ W\in[h,\min(\dots)],\ W=h
$$

*Uses:* given. *Operation:* transcription of S123; deletion of the S135.Q5 names. *Checked by:* `check_names` in `scratch/check.py`: NAMES: undeclared [] ; time derivatives in F1 [] ; equations = fields: True ; removed names still present [] ; PARAMS: value params without a source [] ; resolution lengths [('W', 'h_m', 1)]

### S2. Local indicator, weight and stored ice

I declare S135's local indicator $S_g$ and the time-independent weight $w$. Then I declare $\phi_e$ through three ramp functions, its derivative $\phi_e'$, and the gas share $a_s$, exactly as in S135 S1, S3, S4 and S5.

$$
S_g=\min(\max(P_m,0),1),\ w=\delta_w+(1-\delta_w)S_g,\ \phi_e=\phi-R_\delta(X_1)+R_\delta(X_2)+R_\delta(X_3),\ a_s=\delta_a+(1-\delta_a)\min(\max(1-\phi_e/w,0),1)
$$

*Uses:* S1, given. *Operation:* substitution of S135 S1, S3, S4, S5 into the function list. *Checked by:* `check_s135` in `scratch/check.py`: S135 EQUALITY: S_g True ; w_wt True ; phi_e True ; a_s True

### S3. Stored water, energy, transport

S135 S6's forms replace S123's $w\phi$, $w(1-\phi)$ and $wa_g$ weights. Ice at grain points stores nothing, and the flux uses $a_s$.

$$
m_t=\rho_i\phi_e+\rho_vwa_s,\ C_v=c_i\rho_i\phi_e+C_g(w-\phi_e)+c_r\rho_r(1-w),\ k_v=k_i\phi_e+k_a(w-\phi_e)+k_r(1-w),\ e_t=C_v(T_K-T_0)+L_{sub}\rho_vwa_s
$$

*Uses:* S2. *Operation:* substitution of S135 S6. *Checked by:* `check_s135` in `scratch/check.py`: S135 EQUALITY: m_t True ; C_v True ; e_t True ; k_v True ; J True

### S4. Storage rates

$F_0$ of the water and energy equations must be $\partial_tm_t$ and $\partial_te_t$. With $\partial_tw=0$ and the $a_s$ clamp inactive, the chain rule gives the S135 S8 forms. I compare them with 50-digit central differences, including states inside the ramps and on the grain side.

$$
\partial_tm_t=(\rho_i-(1-\delta_a)\rho_v)\phi_e'\partial_t\phi+wa_s\partial_t\rho_v,\quad \partial_te_t=C_v\partial_tT_K+(T_K-T_0)(c_i\rho_i-C_g)\phi_e'\partial_t\phi+L_{sub}(wa_s\partial_t\rho_v-(1-\delta_a)\rho_v\phi_e'\partial_t\phi)
$$

*Uses:* S3. *Operation:* chain rule (S135 S8); numerical differentiation. *Checked by:* `check_rates` in `scratch/check.py`: RATES: 40 random states (incl. ramps, grain side): max rel |dm_dt - d m_t/dt| = 2.7e-13 ; max rel |de_dt - d e_t/dt| = 4.9e-14

### S5. The three equations

The $\phi$ equation is S123's with $S_m\to S_g$, $|\nabla S_m|\to|\nabla P_m|$, and without $\mathbf F_{ex}$ (S135 S9). The water and energy equations are per unit volume, and their $F_1$ are minus the physical fluxes. Every term has consistent units.

$$
w\tau_\phi(\partial_t\phi+G_{lim})+S_gf'-S_g\lambda_cg'U-F_{wet}-\nabla\cdot(S_gW^2\nabla\phi)=0,\ \partial_tm_t+\nabla\cdot(S_g\mathbf J)=0,\ \partial_te_t-\nabla\cdot(k_v\nabla T_K-L_{sub}S_g\mathbf J)=0
$$

*Uses:* S2, S3, S4. *Operation:* substitution into $F_0-\nabla\cdot F_1=0$; pint evaluation. *Checked by:* `check_units` in `scratch/check.py`: UNITS: functions mismatched [] ; phi: F0 dimensionless, div F1 same: True | rho_v: F0 kg m^-3 s^-1, div F1 same: True | T_K: F0 kg m^-1 s^-3 (W m^-3), div F1 same: True ; check_s135: phi F0 True ; phi F1 True ; water F1 True ; energy F1 True

### S6. No-grain equations identical to S107

With $P_m\equiv1$, $\nabla P_m=0$, every $F_0$ and $F_1$ component evaluates exactly as S123 does at $\psi_s=1$, $\nabla\psi_s=0$, $\partial_t\psi_s=0$. There $\mathbf F_{ex}=0$ and S123 reduces to S107.

$$
P_m\equiv1:\ (F_0,F_1)_{\phi,\rho_v,T_K}=(F_0,F_1)_{S107}
$$

*Uses:* S5. *Operation:* evaluation at 30 random states in 50-digit arithmetic. *Checked by:* `check_nograin` in `scratch/check.py`: NO GRAIN (pore_mask = 1) vs S123 at psi_s = 1 (= S107): all 12 F0/F1 entries 0e+00

### S7. Output contract and forward departure

Per S135.Q4, gas_fraction is the physical air volume $w-f_{ice}$, so $1-f_{ice}-f_{gas}=1-w$ is the grain. $f_{ice}$ is $\phi_e$ clamped to $[0,w]$ only to remove round-off of order $10^{-16}$. The back map is local: $\phi=\min(\max(I,0),1)$, with grain_value 0 and no initialize entry. On 100 harness states on a quadratic B-spline wall (A2), the departures stay within the 1e-5 bound.

$$
|f_{ice}-I_h|\le\tfrac12\delta_w,\quad |f_{gas}-G_h|\le\tfrac32\delta_w,\quad f_{ice}+f_{gas}=w\le1
$$

*Uses:* S2, A2. *Operation:* evaluate forward and back maps on a 1D quadratic B-spline wall. *Checked by:* `check_contract` in `scratch/check.py`: CONTRACT: max |f_ice - I_h| = 5.00e-07 (0.50 delta_w) ; max |f_gas - G_h| = 1.50e-06 (1.50 delta_w) ; max |f_ice + f_gas - w| = 1.1e-16 ; min fraction = 0.0e+00 ; max sum = 1.000000 ; non-finite 0 ; round trip at S_g = 1: 0.0e+00 ; grain points: |f_ice| <= 0, |f_gas - delta_w| <= 0

### S8. Water and energy counted through the outputs

Water and energy counted from the output fractions equal the conserved $m_t$ and $e_t$, minus the vapor floor under ice $\delta_a\rho_vf_{ice}$. This is a bounded offset, not a drift: at most $5.3\times10^{-11}$ of the ice water and $0.14$ J m$^{-3}$ per unit ice fraction.

$$
\rho_if_{ice}+\rho_vf_{gas}=m_t-\delta_a\rho_vf_{ice},\quad E_{out}=e_t-L_{sub}\delta_a\rho_vf_{ice},\quad \frac{\delta_a\rho_{vs}(T_{hi})}{\rho_i}=5.3\times10^{-11}
$$

*Uses:* S3, S7. *Operation:* substitute $f_{gas}=w-f_{ice}$ into the counts; 50-digit evaluation. *Checked by:* `check_counts` in `scratch/check.py`: COUNTS: identity residuals 1.5e-58 (water/rho_i), 2.8e-55 (energy/1e6) ; rho_vs(T_hi) = 4.850e-03 ; water offset 5.28e-11 ; energy offset L_sub delta_a rho_vs(T_hi) = 1.37e-01 J m^-3

### S9. Description: known limits

The description states the S135 changes, the contract, the departure bound and the counts of S8. It also lists the known limits L1 to L4: the mesh-set wall band $ph/2$, the contact-angle error of about 3 degrees at 20 and 160 degrees (with moment equivalence assumed), the restart effects, and A2, with the bounds that depend on A2 marked conditional. Test ranges and bounds are unchanged and avoid kinks.

$$
\text{band half-width}=\tfrac{p\,h}{2}=0.15\,\mu\mathrm m,\quad \xi_{eq}=4.3\text{–}5.0\times10^{-8}\,\mathrm m<7.4\times10^{-8}\,\mathrm m\ (\theta=20^\circ,160^\circ)
$$

*Uses:* S7, S8, A2. *Operation:* text transcription of S135 S2, S7, S12, S14, S15 and Q1 to Q4. *Checked by:* `check_ranges` in `scratch/check.py`: RANGES: test_range and bounds unchanged from S123: True ; distance of phi corners to the nearest kink at pore_mask = 1: 0.20 ; grain_value phi = 0 (the description numbers are quoted from S135, not recomputed)

## Result

$$
\text{model.json}=\text{S123}-\{\psi_s,\mathbf F_{ex},\xi_g,\ell_s,c_{ext}\}+\{S_g=\min(\max(P_m,0),1),\ \phi_e,\ a_s\},\quad f_{ice}=\min(\max(\phi_e,0),w),\ f_{gas}=w-f_{ice}
$$

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Round-off clamp on ice_fraction | $\phi_e\in[0,w]$ for $\phi\in[0,1]$ (S135 S4); the clamp only removes values of order $10^{-16}$ (seen: $-2.2\times10^{-16}$ before the clamp). |
| Vapor floor under ice in the output counts | $\delta_a\rho_vf_{ice}$: $\le5.3\times10^{-11}$ of ice water, $\le0.14$ J m$^{-3}$ per unit ice fraction; it is a bounded offset, not a drift. |
| Unused params kept (chi_c, m_ra, b_min, x_leak, ell_st, ell_sl, R_gmin) | These were inputs to the removed $\xi_g$/$\ell_s$ bounds. The work order said to remove only the listed names, so I kept them. They have no effect on any equation. |

## Questions

- {'to': 'foreman', 'text': "I read S135.Q4 ('f_gas is the physical air volume') as gas_fraction = w - phi_e instead of S135's w a_s. They differ by delta_a f_ice. As a result the water and energy counted through the outputs differ from the conserved m_t and e_t by delta_a rho_v f_ice (relative 5.3e-11), and the forward gas departure is 1.5 delta_w instead of about delta_a. Please confirm."}
- {'to': 'foreman', 'text': 'I clamped ice_fraction to [0, w] against round-off of order 1e-16. That is a guard not in S135. I also removed m_sh (it referenced the removed xi_g and ell_s) and folded dC_dt into de_dt. I kept the now-unused params chi_c, m_ra, b_min, x_leak, ell_st, ell_sl and R_gmin. Remove them?'}
- {'to': 'foreman', 'text': 'jsonschema is not installed, so I did not validate the file against the schema. The checks for names, units, equations, contract and ranges all pass.'}

