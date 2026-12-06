# 20261125-201254_S228_model

Run `20261205-094637_20261125-201254_S228_model` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Retry of S227 with one change: the source derivations are now inputs. S227 failed only on sourcing: (A) params delta_w, delta_a, a_k, eps_v, c_g, q_2 and others cite S087 or S091, and those steps were not inputs; (B) functions.lam_c depends on a resolution length but no input derivation named it. Now S087, S091, S174, S177, S179 and S200 are inputs. Every param must cite one input step that derives its value. lam_c must cite the input derivation that defines it; name that step in answer.json. If no input derives lam_c, say so and do not invent a source. Keep the S227 content: model.json from S202 plus exactly the S221, S223 and S224 changes, with the corrected conductance floor from S226 (S226.Q4: delta_a(1+delta_a)/2 above the stated phi threshold). Keep the S223 wall change. S224 and S225 change no equation (S227.Q1). Declare as derived outputs only: R_lim, tau_phi, the time derivative of the stored-water integral of g_w, lambda_t, lambda_n (S226 S10, S227.Q2), Theta_w, T_K and the wall phi profile. For g_w, its time derivative and phi_w, use the model's existing regularized gradient magnitude, so that every expression is finite and differentiable (S227.Q5). Mark them diagnostic-only. Keep the S202 contract maps and the S202 conversion that carries the ice field into the grain along the wall normal (S227.Q3). Each parameter keeps its source, derived bound, value rule and mesh rule. In answer.json, list each edit against S202 with its source step.  Your inputs are in inputs/: goal.md (the goal brief; section 7 defines the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads), model_example.json (a small valid example of the format only: heat conduction in one uniform material, with made-up properties), the chosen approach (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the grain geometry as the aux field pore_mask, the parameters, helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field.  Parameters: a number from parameters.json is a param whose value equals it; a number fixed by a derivation step is a param with its value and "source": "<derive step id>" (that step must be given as input and contain the number); a number from the literature is a param with its value and "source": "<read step id>:<claim id>" of a quote-checked claim whose quote contains that number (a power-of-ten unit conversion is allowed); the run temperature is read with "from": "temp0" (in degrees C); alpha_c and the contact angle theta (in radians) are params with "condition"; a numerical length is a param with "resolution": its derived bounds and its value rule as expressions in the params, its mesh rule (elements across one such length) and the derivation steps they come from. Only integers and simple fractions may appear bare; pi is available by name. Conditions and resolution lengths have no value in the file: the solver sets them for each simulation.  pore_mask is the gridded grain geometry (1 in the pore space, 0 in a grain), sampled at the mesh nodes; how the model uses it is yours. ice_fraction and gas_fraction are the local volume fractions of ice and gas, each between 0 and 1 with ice_fraction + gas_fraction <= 1 (the rest is grain); for a model with sharp interfaces they are 0 or 1. Inside a grain a field may have no meaning and a map may be 0/0 there: give such a field a 'grain_value' (its value where pore_mask = 0), which from_contract uses there and nowhere else; every contract map must give finite values where pore_mask = 0. Temperatures in the solver are in degrees C. Write each conserved quantity's equation per unit volume so that its F1 is the physical flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $\phi$ | ice phase field (S202 field), 1 in ice, 0 in gas | 1 | 0.5 | introduced |
| $q_c$ | counted ice volume per total volume (S202 field), q_c = S_g Min(Max(phi,0),1) | 1 | 0.15 | introduced |
| $\rho_v$ | vapor density per unit gas volume (S202 field) | $\mathrm{kg\,m^{-3}}$ | 1e-06 | introduced |
| $T_K$ | temperature in kelvin (S202 field) | $\mathrm{K}$ | 200 | introduced |
| $P_m$ | gridded grain geometry (aux field), 1 in pore, 0 in grain | 1 | 1 | introduced |
| $S_g$ | clamped pore indicator Min(Max(P_m,0),1) | 1 | 1 | introduced |
| $W$ | ice-gas interface width, the only resolution length, W = h_m | $\mathrm{m}$ | 1.5e-07 | introduced |
| $h_m$ | mesh spacing (S087 S8) | $\mathrm{m}$ | 1.5e-07 | introduced |
| $\delta_w$ | floor of w_b, contract denominator floor, threshold of chi_b (S087) | 1 | 1e-06 | introduced |
| $\delta_a$ | gas-factor floor and regularization (S087) | 1 | 1e-05 | introduced |
| $\epsilon_d$ | isotropic grain-side stiffness ratio (S174) | 1 | 0.00025 | introduced |
| $\epsilon_c$ | numerical grain vapor conductance weight in J_c (S221) | 1 | 1e-05 | introduced |
| $\chi_b$ | core-indicator complement min(1, S_g/delta_w) (S223 S10) | 1 | 1 | introduced |
| $\mathbf K_\phi$ | grain-side extension flux of the phi equation (components Kphi_x, Kphi_y, Kphi_z) | $\mathrm{m}$ | 1e-07 | introduced |
| $P_n$ | normal projection coefficient (grad P_m . grad phi)/N_g | 1 | 1 | introduced |
| $N_g$ | regularized squared grain-surface gradient \|grad P_m\|^2 + delta_a^2/W^2 (S179 S6) | $\mathrm{m^{-2}}$ | 4.4e+13 | introduced |
| $N_{pr}$ | regularized squared phase-field gradient \|grad phi\|^2 + delta_a^2/W^2 | $\mathrm{m^{-2}}$ | 1e+13 | introduced |
| $w_b$ | phi relaxation weight of S200 S6 | 1 | 1 | introduced |
| $\tau_\phi$ | phase-field relaxation time tau_S041/Q_s | $\mathrm{s}$ | 100 | introduced |
| $G_{lim}$ | growth limiter (S202 function) | $\mathrm{s^{-1}}$ | 0 | introduced |
| $f'$ | double-well derivative 2 phi (1-phi)(1-2 phi) | 1 | 0.1 | introduced |
| $g'$ | tilt derivative c_g phi^2 (1-phi)^2 | 1 | 1 | introduced |
| $\lambda_c$ | coupling constant sqrt(2) W/(6 d_0) (S087 S2) | 1 | 27 | introduced |
| $d_0$ | capillary length gamma_iv m_w/(rho_i k_B T_K) | $\mathrm{m}$ | 1.3e-09 | introduced |
| $U_s$ | supersaturation rho_v/rho_vs - 1 | 1 | 0.001 | introduced |
| $F_{wet}$ | wetting term of the phi equation (S202) | 1 | 0.1 | introduced |
| $a_s$ | gas share in the pore flux delta_a + (1-delta_a) g_c | 1 | 1 | introduced |
| $B_c$ | C1 bend of the gas share (S177 S3), B_c' its derivative dB_c | 1 | 0 | introduced |
| $A_v$ | vapor storage weight S_g - (1-delta_a)(q_c - S_g B_c) | 1 | 0.85 | introduced |
| $m_t$ | stored water per volume rho_i q_c + rho_v A_v | $\mathrm{kg\,m^{-3}}$ | 140 | introduced |
| $e_t$ | stored energy per volume C_v (T_K - T_0) + L_sub rho_v A_v | $\mathrm{J\,m^{-3}}$ | 1e+03 | introduced |
| $C_v$ | volumetric heat capacity from the volume fractions | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 3e+05 | introduced |
| $k_v$ | thermal conductivity from the volume fractions | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 0.4 | introduced |
| $T_0$ | run temperature in kelvin, energy reference | $\mathrm{K}$ | 200 | introduced |
| $\mathbf J_w$ | physical water flux S_g J + J_c | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-09 | introduced |
| $\mathbf J_e$ | physical energy flux -k_v grad T_K + L_sub J_w | $\mathrm{W\,m^{-2}}$ | 0.01 | introduced |
| $D_v$ | vapor diffusivity in air at 1 atm | $\mathrm{m^{2}\,s^{-1}}$ | 1.2e-05 | introduced |
| $\mathbf M_w$ | water conductance tensor over D_v: J_w = -(D_v/T_K) M_w grad(rho_v T_K) | 1 | 1 | introduced |
| $r_n$ | normal weight \|grad phi\|^2/N_pr | 1 | 0.9 | introduced |
| $\lambda_t$ | diagnostic: tangential eigenvalue of M_w | 1 | 1 | introduced |
| $\lambda_n$ | diagnostic: normal eigenvalue of M_w (along grad phi) | 1 | 1 | introduced |
| $|\nabla P_m|_r$ | diagnostic: regularized grain-surface gradient magnitude sqrt(N_g) | $\mathrm{m^{-1}}$ | 3e+06 | introduced |
| $g_w$ | diagnostic: gas-covered wall density (1-phi) \|grad P_m\|_r | $\mathrm{m^{-1}}$ | 3e+06 | introduced |
| $\partial_tg_w$ | diagnostic: time derivative of g_w, -phi_t \|grad P_m\|_r | $\mathrm{m^{-1}\,s^{-1}}$ | 1 | introduced |
| $\phi_w$ | diagnostic: wall phi profile, ice-covered wall density phi \|grad P_m\|_r | $\mathrm{m^{-1}}$ | 3e+06 | introduced |
| $R_{lim}$ | diagnostic: limiter share of the phi residual w_b tau_phi G_lim | 1 | 0 | introduced |
| $\tau_{\phi,out}$ | diagnostic: copy of tau_phi as an output | $\mathrm{s}$ | 100 | introduced |
| $\Theta_w$ | diagnostic: water transport potential rho_v T_K | $\mathrm{K\,kg\,m^{-3}}$ | 0.0002 | introduced |
| $T_{K,out}$ | diagnostic: copy of T_K as an output | $\mathrm{K}$ | 200 | introduced |
| $L_{sub}$ | latent heat of sublimation (parameters.json) | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $\rho_i$ | density of ice (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $r_b$ | grain leak ratio of S221 | 1 | 0.0002 | introduced |
| $r_{max}$ | allowed leak ratio (S221 work order) | 1 | 0.001 | introduced |
| $l_g$ | grain thickness on the S_g = 1/2 level set (S221) | $\mathrm{m}$ | 5e-06 | introduced |
| $L_c$ | leak test column length (S221) | $\mathrm{m}$ | 0.0001 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; the temperature range and conditions of the brief (given).
- **A2.** A2: The S202 model file is the base. Its contract maps, fields, q_c relation and water and energy equations are kept as written. Only the S221 value of $\epsilon_c$, the S223 prefactor of $\mathbf K_\phi$ and new diagnostic functions change the file.
- **A3.** A3: The model's existing regularized gradient magnitude is $\sqrt{N_g}$ (S179 S6). It is the only existing regularized $\|\nabla P_m\|$ that is differentiable everywhere: the $F_{wet}$ form $\sqrt{\|\nabla P_m\|^2+S_g^2\delta_a^2/W^2}$ is not differentiable in the grain core.
- **A4.** A4: Derived outputs are declared as functions marked DIAGNOSTIC ONLY that enter no equation and no contract map; the schema has no separate output section.
- **A5.** A5: A number that a cited input step states (including tolerances that S087 carries from earlier steps) counts as fixed by that step for the source rule.

## Derivation

### S1. Base: the S202 model, fields and contract kept

The work order keeps the S202 model and allows only the S221, S223 and S226 edits plus diagnostics. I copy S202 and then compare the result with it item by item. The fields, the to_contract and from_contract maps, and the q_c, $\rho_v$ and $T_K$ equation texts come out identical, so the S202 conversion of gridded data (S200 S3, S227.Q3) is kept.

$$
\text{fields},\ \text{to\_contract},\ \text{from\_contract},\ R_q,\ R_m,\ R_e\ \equiv\ \text{S202}
$$

*Uses:* given. *Operation:* transcription of inputs/S202_model.json; item-by-item comparison. *Checked by:* `check_diff` in `scratch/check.py`: to_contract identical to S202: True ; from_contract identical to S202: True ; fields identical to S202: True ; changes: new chi_b; changed Kphi_x/y/z; new rgm_w, g_w, g_w_t, phi_w, R_lim, tau_phi_out, lambda_t, lambda_n, Theta_w, T_K_out; eps_c 1e-4 -> 1e-5, source S177 -> S221; W derived_in [S085, S087] -> [S087]

### S2. Edit M1: grain conductance eps_c = delta_a

S221 S10 sets $\epsilon_c=\delta_a=10^{-5}$, below its bound $r_{max}(l_g-2h_m)/L_c=4.65\times10^{-5}$. The leak ratio is $r_b=2.15\times10^{-4}$ for a 5 $\mu$m grain at every temperature. Only the value changes; the form of $\mathbf J_c$ stays.

$$
\epsilon_c=\delta_a=10^{-5}\le\frac{r_{max}(l_g-2h_m)}{L_c}=4.65\times10^{-5},\qquad r_b=2.15\times10^{-4}
$$

*Uses:* S1, given. *Operation:* substitution of the S221 S10 value into the param eps_c. *Checked by:* `check_sources` in `scratch/check.py`: eps_c = 1e-05 source S221: found as ['1e-05', ...]

### S3. Edit M2a: the core indicator chi_b

S223 S10 introduces $\chi_b=\min(1,S_g/\delta_w)$, 1 in band and pore and 0 in the grain core. I write it with Min, which the format allows. It equals the S223 form $(1+S_g/\delta_w-\sqrt{(1-S_g/\delta_w)^2})/2$ without its infinite derivative at the kink.

$$
\chi_b=\min\!\Big(1,\frac{S_g}{\delta_w}\Big)=\tfrac12\Big(1+\frac{S_g}{\delta_w}-\sqrt{(1-S_g/\delta_w)^2}\Big)
$$

*Uses:* given. *Operation:* definition (S223 S10). *Checked by:* `check_kphi` in `scratch/check.py`: chi_b(model) - chi_b(S223 sqrt form) at S_g in [0, 1e-07, 5e-07, 1e-06, 2e-06, 0.3, 1]: [0.0, 1.4e-17, 0.0, 0.0, 0.0, 0.0, 0.0]

### S4. Edit M2b: extension flux weighted by 1 - chi_b

The S223 wall change replaces the prefactor $1-S_g$ of $\mathbf K_\phi$ with $1-\chi_b$. Everything else in $\mathbf K_\phi$ stays. The difference from S202 is $(S_g-\chi_b)$ times a term linear in $\nabla\phi$, so it is nonzero only for $0<S_g<1$.

$$
\mathbf K_\phi=W^2(1-\chi_b)\big[(1-\epsilon_d)\nabla P_m\,P_n+\epsilon_d\nabla\phi\big],\quad \mathbf K_\phi-\mathbf K_\phi^{S202}=W^2(S_g-\chi_b)\big[(1-\epsilon_d)\nabla P_m\,P_n+\epsilon_d\nabla\phi\big]
$$

*Uses:* S3, given. *Operation:* replacement of the prefactor in Kphi_x, Kphi_y, Kphi_z. *Checked by:* `check_kphi` in `scratch/check.py`: Kphi_x, Kphi_y, Kphi_z - S223 S10 form: 0, 0, 0 ; Kphi_x(new) - Kphi_x(S202) = -W**2*(S_g - chi_b)*(P_n*epsilon_d*grad_pore_mask_x - P_n*grad_pore_mask_x - epsilon_d*grad_phi_x)

### S5. The phi equation of S223

I insert S4 into the S202 phase-field equation. $F_0$ is unchanged. $F_1$ is $S_gW^2\nabla\phi+\mathbf K_\phi$, the S223 result.

$$
w_b\tau_\phi(\partial_t\phi+G_{lim})+S_gf'-S_g\lambda_cg'U_s-F_{wet}-\nabla\cdot\big(S_gW^2\nabla\phi+\mathbf K_\phi\big)=0
$$

*Uses:* S4, given. *Operation:* substitution of S4 into F1 of the phi equation. *Checked by:* `check_eqs` in `scratch/check.py`: phi F0 - S223 result F0: 0 ; phi F1_x, F1_y, F1_z - (S_g W^2 grad_phi + Kphi): 0, 0, 0 ; q_c, rho_v, T_K equation text identical to S202: True

### S6. Water and energy: exact conservation kept

The water and energy $F_0$ are the exact time derivatives of $m_t$ and $e_t$, and $F_1$ is minus the physical flux. None of these functions depends on $\chi_b$, $\mathbf K_\phi$ or any diagnostic. So the divergence theorem still conserves $\int m_t\,dV$ and $\int e_t\,dV$ exactly in a closed sample.

$$
F_0^{\rho_v}=\partial_t(\rho_iq_c+\rho_vA_v),\quad F_0^{T_K}=\partial_t\big(C_v(T_K-T_0)+L_{sub}\rho_vA_v\big),\quad \frac{d}{dt}\int m_t\,dV=-\oint\mathbf J_w\cdot\mathbf n\,dA=0
$$

*Uses:* S1, S2, S4. *Operation:* differentiation of m_t and e_t (chain rule through B_c(phi)); dependency trace; divergence theorem. *Checked by:* `check_conservation` in `scratch/check.py`: dm_dt - d/dt m_t: 0 ; de_dt - d/dt e_t: 0 ; rho_v F1 = -Jw: True ; T_K F1 = k_v grad T_K - L_sub Jw: True ; water/energy functions depending on chi_b, K_phi or any diagnostic: all False

### S7. Edit M3: corrected conductance floor (descriptions only)

S226 S3 shows that for $\phi\ge1+3\delta_a/4$ the bend makes $a_s=\delta_a(1+\delta_a)/2$, not $\delta_a$ as S221 S11 said. The floor of the water conductance is therefore $\min(\delta_a(1+\delta_a)/2,\epsilon_c)=5.0\times10^{-6}$. I correct the descriptions of $a_s$, $\epsilon_c$ and the model; no expression changes (S226.Q4).

$$
\lambda_{min}(\mathbf M_w)\ge S_g\min(a_s,1)+\epsilon_c(1-S_g)\ge\min\Big(\frac{\delta_a(1+\delta_a)}{2},\epsilon_c\Big)=5.0\times10^{-6}
$$

*Uses:* S2, given. *Operation:* evaluation of a_s(phi) and of the eigenvalue floor; edit of descriptions. *Checked by:* `check_floor` in `scratch/check.py`: a_s(phi = 1) = 1.0e-05; a_s(1 + 7.5e-06) = 5.00005e-06; a_s(1 + 0.25) = 5.00005e-06 ; delta_a(1+delta_a)/2 = 5.00005e-06 ; min over 2e5 random states of min(lambda_t, lambda_n): 5.00009e-06

### S8. Diagnostics lambda_t and lambda_n

S226 S1 writes $\mathbf J_w=-(D_v/T_K)\mathbf M_w\nabla(\rho_vT_K)$. Its eigenvalues are $\lambda_t$ for directions tangential to the $\phi$ isolines and $\lambda_n$ along $\nabla\phi$ (S226 S2, S10). I declare both as diagnostic-only functions and check them against the model's own $\mathbf J$ and $\mathbf J_c$.

$$
\lambda_t=S_ga_s+\epsilon_c(1-S_g),\qquad \lambda_n=S_g\big[a_s+(1-a_s)r_n\big]+\epsilon_c(1-S_g),\quad r_n=\frac{|\nabla\phi|^2}{N_{pr}}
$$

*Uses:* S2, given. *Operation:* apply M_w to grad phi and to a vector normal to it. *Checked by:* `check_diag` in `scratch/check.py`: M_w grad phi - lambda_n grad phi: [0, 0, 0] ; M_w t - lambda_t t: [0, 0, 0] ; model J_w - (-(D_v/T_K) M_w grad Theta): [0, 0, 0]

### S9. Regularized wall-gradient magnitude

$g_w$, its time derivative and $\phi_w$ need $|\nabla P_m|$, which is not differentiable where $\nabla P_m=0$. I use the model's existing regularized $N_g$ (S179 S6), whose square root is at least $\delta_a/W$. So every diagnostic is finite and differentiable (S227.Q5).

$$
|\nabla P_m|_r=\sqrt{N_g}=\sqrt{|\nabla P_m|^2+\delta_a^2/W^2}\ \ge\ \frac{\delta_a}{W}=66.7\ \mathrm{m^{-1}}
$$

*Uses:* given. *Operation:* definition (square root of the existing N_g). *Checked by:* `check_diag` in `scratch/check.py`: rgm_w at grad P_m = 0: 66.67 1/m (= delta_a/W); d rgm_w/d grad_pore_mask_x there: 0

### S10. Diagnostics g_w, its time derivative and phi_w

$g_w$ is the S223 S22 gas-covered wall density, written with S9. $|\nabla P_m|_r$ does not change in time, so $\partial_tg_w=-\partial_t\phi\,|\nabla P_m|_r$, and its volume integral is $d/dt\int g_w\,dV$. The wall $\phi$ profile is $\phi_w=\phi|\nabla P_m|_r$, so $\phi_w+g_w=|\nabla P_m|_r$. The regularization adds $\delta_a/W$ per unit volume of $1-\phi$ to $g_w$: $1.7\times10^{-3}$ per unit wall area for a 25 $\mu$m gas layer.

$$
g_w=(1-\phi)|\nabla P_m|_r,\quad \partial_tg_w=-\partial_t\phi\,|\nabla P_m|_r,\quad \phi_w=\phi\,|\nabla P_m|_r
$$

*Uses:* S9, given. *Operation:* definition; time differentiation at fixed geometry. *Checked by:* `check_diag` in `scratch/check.py`: g_w_t - d/dt g_w: 0 ; phi_w + g_w - rgm_w: 0 ; offset delta_a L/W for L = 25 um: 0.00167

### S11. Diagnostics R_lim, tau_phi, Theta_w and T_K

I declare the remaining outputs the work order lists: $R_{lim}=w_b\tau_\phi G_{lim}$ (S224 S8, S225 S11), $\tau_\phi$ (S225 S11), $\Theta_w=\rho_vT_K$ (S226 S10) and $T_K$ (S226.Q1). Each is a function of existing quantities, marked diagnostic-only, and enters no equation and no contract map.

$$
R_{lim}=w_b\tau_\phi G_{lim},\quad \tau_{\phi,out}=\tau_\phi,\quad \Theta_w=\rho_vT_K,\quad T_{K,out}=T_K
$$

*Uses:* given. *Operation:* definition. *Checked by:* `check_units` in `scratch/check.py`: functions with unit mismatch or error: [] (R_lim 1, tau_phi_out s, Theta_w K kg/m^3, T_K_out K)

### S12. Sources of params, lam_c and W

Every value param cites parameters.json or an input step that contains its number. $\lambda_c=\sqrt2W/(6d_0)$ is defined and derived in S087 S2, which its description now cites. The W bounds and mesh rule are in the S087 result (S13 and S8), so derived_in lists only S087; S085 is not an input.

$$
\lambda_c=\frac{IW}{d_0}=\frac{\sqrt2W}{6d_0},\ I=\int_0^1\sqrt2p(1-p)\,dp=\frac{\sqrt2}{6}\ \ (\text{S087 S2})
$$

*Uses:* S2, given. *Operation:* search of each cited input file for the param value; edit of descriptions and derived_in. *Checked by:* `check_sources` in `scratch/check.py`: 24 sourced params all found in their cited input (S087, S091, S174, S179, S221); params whose source check failed: [] ; W derived_in: ['S087'] all inputs: True ; S087 S2 defines lambda_c = sqrt2 W/(6 d_0): True

### S13. Units of every term

With pint, every function evaluates to its declared units. In each equation, $F_0$ and $\nabla\cdot F_1$ have the same units: 1 for $\phi$, kg m$^{-3}$ s$^{-1}$ for water, W m$^{-3}$ for energy.

$$
[F_0^\phi]=[\nabla\cdot F_1^\phi]=1,\quad [F_0^{\rho_v}]=[\nabla\cdot\mathbf J_w]=\mathrm{kg\,m^{-3}\,s^{-1}},\quad [F_0^{T_K}]=[\nabla\cdot\mathbf J_e]=\mathrm{W\,m^{-3}}
$$

*Uses:* S5, S6, S8, S10, S11. *Operation:* dimensional evaluation of each function and each equation term. *Checked by:* `check_units` in `scratch/check.py`: functions with unit mismatch or error: [] ; phi: F0 [] div F1 [] ; rho_v: F0 [kg/m^3/s] div F1 [kg/m^3/s] ; T_K: F0 [kg/m/s^3 = W/m^3] div F1 [W/m^3] ; to_contract: ice [] gas [] T [K] rho_v [kg/m^3]

### S14. Format and contract

The file follows the schema rules: required keys, one kind per param, names, no time derivative reachable from any $F_1$, and from_contract for every field. The S202 contract maps are finite where $P_m=0$, keep $0\le$ ice $\le S_g$ and $0\le$ gas $\le S_g-$ ice, and return $\phi$ and $q_c$ in the pore.

$$
0\le f_{ice}\le S_g,\quad 0\le f_{gas}\le S_g-f_{ice},\quad \big|\phi-\phi(\text{from}(\text{to}(\phi,q_c)))\big|\le6\times10^{-17}
$$

*Uses:* S1, S13. *Operation:* structural check against the schema; evaluation of the maps on random states. *Checked by:* `check_schema` in `scratch/check.py`: jsonschema not installed: manual structural check ; structural errors: [] ; duplicate names: none ; time derivatives reachable from F1: none ; check_contract: 8000 states incl. pore_mask = 0 finite and in bounds; round-trip max error 5.6e-17

### S15. Edit list against S202

This collects each edit with its source step, as the work order asks. M1: $\epsilon_c$ (S221 S10). M2: $\chi_b$ and $\mathbf K_\phi$ (S223 S10). M3: the floor, in descriptions only (S226 S3, S4, Q4). M4: the diagnostics (S223 S22, S224 S8, S225 S11, S226 S10, S227.Q2, Q5). M5: the lam_c citation and W derived_in (S087 S2, S13). S224 and S225 change no equation (S227.Q1).

$$
\text{M1: }\epsilon_c\ (\text{S221});\ \text{M2: }\chi_b,\mathbf K_\phi\ (\text{S223});\ \text{M3: floor}\ (\text{S226});\ \text{M4: diagnostics};\ \text{M5: }\lambda_c,W\ (\text{S087})
$$

*Uses:* S2, S4, S7, S8, S10, S11, S12. *Operation:* collection of S2 to S12. *Checked by:* `check_diff` in `scratch/check.py`: listed differences against S202 are exactly M1, M2, M4 and the W derived_in of M5; M3 and the lam_c citation are description-only

## Result

$$
w_b\tau_\phi(\partial_t\phi+G_{lim})+S_gf'-S_g\lambda_cg'U_s-F_{wet}-\nabla\cdot\big(S_gW^2\nabla\phi+\mathbf K_\phi\big)=0,\ \ \mathbf K_\phi=W^2(1-\chi_b)\big[(1-\epsilon_d)\nabla P_m\,P_n+\epsilon_d\nabla\phi\big],\ \ \chi_b=\min(1,S_g/\delta_w);\ \ \partial_tm_t+\nabla\cdot\mathbf J_w=0,\ \ \partial_te_t+\nabla\cdot\mathbf J_e=0,\ \ \epsilon_c=\delta_a=10^{-5}
$$

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Regularization offset in g_w and phi_w | $\sqrt{N_g}\ge\delta_a/W=66.7$ m$^{-1}$ adds $\delta_a L/W$ per unit wall area for a region of thickness $L$: $1.7\times10^{-3}$ for $L=25\,\mu$m. It is constant in time where $\phi$ is, so $\partial_t\int g_w\,dV$ is affected only through $\partial_t\phi$ away from walls. |
| Discrete contact-angle shift from the S223 band change | The Young tensions stay exact (S223 S20); the about 3 degree mesh-band error was derived for the S202 stiffness and is not rederived here (S223.Q2). |
| Lower phi stiffness floor $\delta_wW^2$ in the sliver $0<S_g<\delta_w$ | The sliver is $1.4\times10^{-3}h_m$ wide and the phi rows stay uniformly elliptic (S223 S17); its effect on solver iterations is not measured. |

## Questions

- {'to': 'foreman', 'text': "Sourcing: every param's number appears in the input step it cites (check_sources). But 13 of the S087 values are stated in S087, not derived there: tolerances and test lengths carried from S042, S048, S049 and S071. These are $\\epsilon_\\chi$, $\\epsilon_q$, $J_k$, $U_{imax}$, $R_{min}$, $\\ell_T$, $s_{cap}$, $q_2$-$q_8$ (S087 S3 does recompute these) and $T_{off}$ (S087's $T_{hi}$). If the grader needs a step that derives each value rather than one that contains it, the steps S042, S048, S049 and S071 would have to be inputs. Is citing S087 acceptable?"}
- {'to': 'foreman', 'text': "I removed S085 from W's derived_in because S085 is not an input; the bounds and mesh rule are all in the S087 result (S13, S8). Please confirm this does not break the rule to keep each parameter's derived bound and mesh rule."}
- {'to': 'foreman', 'text': 'The work order says to list the edits in answer.json. I put the list in step S15 and in the model description (M1 to M5), since I write no answer.json myself. Is that enough, or should a separate file be written?'}

