# 20261125-201254_S178_model

Run `20261201-125955_20261125-201254_S178_model` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Write model.json from the S164 model plus exactly the S174 and S177 changes. Away from grains, keep the S107 equations unchanged. (1) Grain-side phi: use the S174 extension and grain-side phi equation, with the S177 stored-ice map. Grain-side phi stores no water and no latent heat. Put the S174 one-time initialization in the model description and in the from_contract notes, stating exactly what it computes. (2) Vapor in grains: remove eps_g. Use the S177 gas-like grain form: the grain behaves as a gas of weight epsilon_c for both storage and flux, with the same flux form as the pore gas in S107. Declare epsilon_c = 1e-4 as a numerical device. Give its derived bound as a function of the grain-to-sample length ratio, with L_s = 90 um as the design value, and write out its margin and the rule for choosing its value. l_g and L_s, and r_lk and Q_max if used, appear only in that declaration. (3) Replace the s_bar clip with the S177.Q3 C1 smooth form. Choose delta_s small enough that the no-grain results do not change, and declare its value together with the largest change it causes (delta_s/4 at the corner), relative to s_cap. (4) Use to_contract and from_contract as in S177.Q4. (5) Remove eps_g, eps_gc, eps_lo and every param or function that no expression uses. Each value must cite a passing step or checked claim among the inputs. State any doubt as a question.  Your inputs are in inputs/: goal.md (the goal brief; section 7 defines the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads), model_example.json (a small valid example of the format only: heat conduction in one uniform material, with made-up properties), the chosen approach (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the grain geometry as the aux field pore_mask, the parameters, helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field.  Parameters: a number from parameters.json is a param whose value equals it; a number fixed by a derivation step is a param with its value and "source": "<derive step id>" (that step must be given as input and contain the number); a number from the literature is a param with its value and "source": "<read step id>:<claim id>" of a quote-checked claim whose quote contains that number (a power-of-ten unit conversion is allowed); the run temperature is read with "from": "temp0" (in degrees C); alpha_c and the contact angle theta (in radians) are params with "condition"; a numerical length is a param with "resolution": its derived bounds and its value rule as expressions in the params, its mesh rule (elements across one such length) and the derivation steps they come from. Only integers and simple fractions may appear bare; pi is available by name. Conditions and resolution lengths have no value in the file: the solver sets them for each simulation.  pore_mask is the gridded grain geometry (1 in the pore space, 0 in a grain), sampled at the mesh nodes; how the model uses it is yours. ice_fraction and gas_fraction are the local volume fractions of ice and gas, each between 0 and 1 with ice_fraction + gas_fraction <= 1 (the rest is grain); for a model with sharp interfaces they are 0 or 1. Inside a grain a field may have no meaning and a map may be 0/0 there: give such a field a 'grain_value' (its value where pore_mask = 0), which from_contract uses there and nowhere else; every contract map must give finite values where pore_mask = 0. Temperatures in the solver are in degrees C. Write each conserved quantity's equation per unit volume so that its F1 is the physical flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $S_g$ | clamped pore indicator Min(Max(pore_mask,0),1) (S164) | 1 | 1 | introduced |
| $w$ | phi relaxation weight delta_w + (1-delta_w) S_g, now used only in the phi equation | 1 | 1 | introduced |
| $N_g$ | regularized \|grad pore_mask\|^2 + delta_a^2/W^2 | $\mathrm{m^{-2}}$ | 4.4e+13 | introduced |
| $\mathbf g\cdot\nabla\phi$ | grad pore_mask dot grad phi | $\mathrm{m^{-2}}$ | 1e+13 | introduced |
| $\mathsf P$ | regularized wall-normal projector g g^T/N_g, g = grad pore_mask (S174) | 1 | 1 | introduced |
| $\mathsf K$ | phi diffusion tensor W^2 S_g I + W^2 (1-S_g)[P + epsilon_d (I-P)] (S174) | $\mathrm{m^{2}}$ | 2.25e-14 | introduced |
| $\mathsf K\nabla\phi$ | phi flux, functions Kphi_x, Kphi_y, Kphi_z | $\mathrm{m}$ | 1.5e-08 | introduced |
| $\epsilon_d$ | grain-side isotropic phi stiffness, 2.5e-4 (S174 S15) | 1 | 0.00025 | introduced |
| $\epsilon_c$ | weight of the numerical grain gas for vapor storage and flux, 1e-4 (S177) | 1 | 0.0001 | introduced |
| $v$ | offset phi - 1 - delta_a/4 of the bend of g_c | 1 | -0.5 | introduced |
| $g_c(\phi)$ | C1 gas-share profile of S177 S3 | 1 | 0.5 | introduced |
| $g_c'(\phi)$ | derivative of g_c | 1 | -1 | introduced |
| $a_s$ | gas share of pore volume delta_a + (1-delta_a) g_c | 1 | 0.5 | introduced |
| $A$ | vapor storage weight S_g a_s + epsilon_c (1-S_g) | 1 | 0.5 | introduced |
| $\mathbf J$ | S107/S164 water flux per gas-weighted area with the S177 a_s | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-09 | introduced |
| $\mathbf J_c$ | numerical grain-gas vapor flux -epsilon_c (1-S_g) D_v grad(rho_v T_K)/T_K | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-13 | introduced |
| $m_t$ | stored water per unit volume rho_i S_g phi + rho_v A | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $e_t$ | stored energy per unit volume relative to T_0, C_v (T_K - T_0) + L_sub rho_v A | $\mathrm{J\,m^{-3}}$ | 1e+03 | introduced |
| $C_v$ | volumetric heat capacity c_i rho_i S_g phi + C_g S_g (1-phi) + c_r rho_r (1-S_g) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 2e+06 | introduced |
| $k_v$ | thermal conductivity k_i S_g phi + k_a S_g (1-phi) + k_r (1-S_g) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1 | introduced |
| $x_s$ | unbounded tilt lambda_c U_s | 1 | 0.03 | introduced |
| $\delta_s$ | half-width of the C1 corners of s_bar, s_cap/100 | 1 | 0.005 | introduced |
| $\bar s$ | C1 smooth bounded tilt | 1 | 0.03 | introduced |
| $Q_s$ | fitted travelling-wave ratio (S087) | 1 | 1 | introduced |
| $\lambda_c$ | coupling constant sqrt(2) W/(6 d_0) | 1 | 35 | introduced |
| $U_s$ | supersaturation rho_v/rho_vs - 1 | 1 | 0.001 | introduced |
| $\phi_0$ | phi after the one-time grain extension (S174 S13) | 1 | 1 | introduced |
| $N_j$ | quadratic B-spline basis function of control j | 1 | 0.5 | introduced |
| $I_c$ | contract ice fraction (ice_fraction) | 1 | 0.5 | introduced |
| $G_c$ | contract gas fraction (gas_fraction) | 1 | 0.5 | introduced |
| $\ell$ | grain-to-sample length ratio l_g/L_s, capped at 1 | 1 | 0.056 | introduced |
| $\ell_g$ | grain thickness along the flux (only in the epsilon_c declaration) | $\mathrm{m}$ | 5e-06 | introduced |
| $L_s$ | sample length along the flux, design value 90 um (only in the epsilon_c declaration) | $\mathrm{m}$ | 9e-05 | introduced |
| $\epsilon_{hi}(\ell)$ | upper bound on epsilon_c | 1 | 0.0029 | introduced |
| $h$ | mesh spacing, h = W = h_m | $\mathrm{m}$ | 1.5e-07 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; the temperature range and conditions of the brief (given).
- **A2.** A2: As in S164 and S174, $P_m$ is evaluated with the field B-spline basis ($p=2$) from control values in $\{0,1\}$, and grain controls are those whose $P_m$ control value is 0.
- **A3.** A3: The S174 equations, extension and initialization and the S177 storage, flux, $\epsilon_c$ bound and contract maps are taken as derived in those passing steps; this step only writes them and checks the writing.

## Derivation

### S1. Base file and removed names

I start from the S164 model.json and keep its fields, aux field, run conditions, physical params and the resolution length $W$. I remove $\epsilon_g$, $\epsilon_{gc}$, $\epsilon_{lo}$, $\ell_g$, $L_s$, the old ramp map ($\phi_e$, its derivative, $\sigma_g$, $a_r$, $\lambda_s$, $\kappa$), $\mathbf J_g$, and the unused $m_t$, $e_t$, $f_{ice}$, $f_{gas}$ functions. $G_g$ now cites S091 (3.36120802, as in S107), because S048 is not among the inputs, and $W$ cites S085 and S087.

$$
\text{model}=\text{S164}\setminus\{\epsilon_g,\epsilon_{gc},\epsilon_{lo},\ell_g,L_s,\phi_e^{S139},\mathbf J_g\}\cup\{\text{S174},\text{S177 changes}\}
$$

*Uses:* given. *Operation:* transcription of S164 with deletions; token scan for declared and unused names. *Checked by:* `check_struct` in `scratch/check.py`: STRUCT: jsonschema not installed ; params with exactly one kind: True ; undeclared: [] ; unused params: [] ; unused functions: [] ; removed names still present: [] ; bad chars: 0 ; from_contract keys: ['T_K', 'phi', 'rho_v'] ; fields: ['phi', 'rho_v', 'T_K']

### S2. Grain-side phi flux of S174

I replace the S164 flux $S_gW^2\nabla\phi$ by $\mathsf K\nabla\phi$ from S174 S5 and S6, written per component as Kphi_x, Kphi_y and Kphi_z, with $\epsilon_d=2.5\times10^{-4}$ (source S174). The rest of the $\phi$ equation is unchanged. The model's components match $\mathsf K\nabla\phi$ exactly. They reduce to $W^2\nabla\phi$ at $S_g=1$ and to $\epsilon_dW^2\nabla\phi$ deep in a grain.

$$
F_1^{\phi}=\mathsf K\nabla\phi,\quad \mathsf K=W^2S_g\mathsf I+W^2(1-S_g)\big[\mathsf P+\epsilon_d(\mathsf I-\mathsf P)\big],\quad \mathsf P=\frac{\mathbf g\mathbf g^T}{N_g},\ N_g=|\mathbf g|^2+\frac{\delta_a^2}{W^2}
$$

*Uses:* S1, given. *Operation:* substitution of the S174 S5 tensor into the flux of the phi equation. *Checked by:* `check_phi_flux` in `scratch/check.py`: PHI_FLUX: model - S174 K grad phi: [0, 0, 0] ; S_g=1 minus W^2 grad phi: [0, 0, 0] ; deep grain minus eps_d W^2 grad phi: [0, 0, 0]

### S3. Stored-ice map, gas share and vapor storage weight

Following S177 S2 to S4, the stored ice is $S_g\phi$, and the gas share uses the C$^1$ profile $g_c$. The grain is a numerical gas of weight $\epsilon_c$, so the vapor storage weight is $A$. The profile $g_c$ equals $1-\phi$ up to $1+\delta_a/4$, the function dg_c is its derivative, and $a_s$ never falls below $\delta_a(1+\delta_a)/2$.

$$
a_s=\delta_a+(1-\delta_a)g_c(\phi),\quad A=S_ga_s+\epsilon_c(1-S_g),\quad A\ge\min\big(\tfrac{\delta_a(1+\delta_a)}{2},\epsilon_c\big)
$$

*Uses:* S1, given. *Operation:* definition (S177 S2, S3, S4); numeric evaluation. *Checked by:* `check_gc` in `scratch/check.py`: G_C: max |g_c - (1-phi)| on [-0.3, 1+da/4] 0.0e+00; max |FD - dg_c| 5.0e-05; min a_s 5.000050e-06 vs da(1+da)/2 5.000050e-06

### S4. Storage rates F0 of water and energy

I write $F_0$ as the chain-rule time derivatives of $m_t=\rho_iS_g\phi+\rho_vA$ and $e_t=C_v(T_K-T_0)+L_{sub}\rho_vA$. I use $g_c'$ in place of S177's constant $-1$, so the derivative is exact for every $\phi$, and the two forms agree on $[0,1+\delta_a/4]$. Where $S_g=0$, the $\phi$ part vanishes, so grain-side $\phi$ stores no water and no latent or sensible heat.

$$
\partial_tm_t=\big(\rho_i+(1-\delta_a)g_c'\rho_v\big)S_g\partial_t\phi+A\partial_t\rho_v,\quad \partial_te_t=C_v\partial_tT_K+(T_K-T_0)(c_i\rho_i-C_g)S_g\partial_t\phi+L_{sub}\big(A\partial_t\rho_v+(1-\delta_a)g_c'\rho_vS_g\partial_t\phi\big)
$$

*Uses:* S3. *Operation:* chain rule; finite-difference comparison in time. *Checked by:* `check_storage` in `scratch/check.py`: STORAGE: max rel |FD - dm_dt| 3.3e-07, |FD - de_dt| 6.0e-08 (phi from -0.01 to 1+1e-5, S_g in 0, 0.6, 1); at S_g=0 with only phi_t=1: dm_dt = 0.0, de_dt = 0.0

### S5. Water and energy equations in conservation form

The water flux is the S107 pore flux $S_g\mathbf J$ plus the grain-gas flux $\mathbf J_c$, which has the same form as the pore-gas flux (S177 S4, S6). The energy flux adds $L_{sub}$ times the water flux. Each $F_1$ is minus the physical flux, so with S4 the continuous equations conserve $\int m_t$ and $\int e_t$ exactly in a closed sample.

$$
\partial_tm_t+\nabla\cdot(S_g\mathbf J+\mathbf J_c)=0,\quad \partial_te_t-\nabla\cdot\big(k_v\nabla T_K-L_{sub}(S_g\mathbf J+\mathbf J_c)\big)=0,\quad \mathbf J_c=-\epsilon_c(1-S_g)D_v\frac{\nabla(\rho_vT_K)}{T_K}
$$

*Uses:* S3, S4. *Operation:* conservation form (S177 S6). *Checked by:* `check_units` in `scratch/check.py`: UNITS: functions with wrong units: [] ; equations (F0, div F1): {'phi': ('dimensionless', {'dimensionless'}), 'rho_v': ('kilogram / meter ** 3 / second', {'kilogram / meter ** 3 / second'}), 'T_K': ('kilogram / meter / second ** 3', {'kilogram / meter / second ** 3'})}

### S6. Declaration of epsilon_c

$\epsilon_c=10^{-4}$ (source S177) is declared as a numerical device. Its description gives the bound as a function of $\ell=\ell_g/L_s$, with $L_s=90\,\mu$m as the design value, its margins and its value rule. $\ell_g$ and $L_s$ appear only in that text. The numbers reproduce S177 S11 to S13.

$$
\frac{\delta_a(1+\delta_a)}{2}=5.0\times10^{-6}\le\epsilon_c=10^{-4}\le\epsilon_{hi}(\ell)=\frac{\epsilon_q\ell}{1-\epsilon_q(1-\ell)}=2.92\times10^{-3}\ (\ell=5/90)
$$

*Uses:* S3, given. *Operation:* numeric evaluation of the S177 S11 to S13 bounds and rule. *Checked by:* `check_eps_c` in `scratch/check.py`: EPS_C: lo 5.0001e-06; hi(5/90) 2.9155e-03; hi at 10,25,50,100 um: ['5.814e-03', '1.441e-02', '2.841e-02', '5.000e-02']; geo mean 1.2074e-04 -> 0.0001; model value 0.0001; margins 29.2 and 20.0; leak r_b 5um 1.797e-03, 50um 1.800e-04; L_s max with 5 um grains 2.63 mm

### S7. C1 smooth s_bar and choice of delta_s

I replace the clip with the S177.Q3 form and its mirror, using $\delta_s=s_{cap}/100$. The new $\bar s$ changes from the clip only where $||x_s|-s_{cap}|<\delta_s$, by at most $\delta_s/4=s_{cap}/400$ (at the corner); $\tau_\phi$ changes there by at most $6.2\times10^{-4}$. In the $W$ design range, $|x_s|\le\lambda_c(T_{off})U_{imax}=0.30<s_{cap}-\delta_s$, so the no-grain results there do not change at all.

$$
\bar s=x_s-\frac{(x_s-s_{cap}+\delta_s)_+^2-(x_s-s_{cap}-\delta_s)_+^2}{4\delta_s}+\frac{(-x_s-s_{cap}+\delta_s)_+^2-(-x_s-s_{cap}-\delta_s)_+^2}{4\delta_s},\quad \max|\bar s-\bar s^{S164}|=\frac{\delta_s}{4}=\frac{s_{cap}}{400}
$$

*Uses:* S1, given. *Operation:* definition; numeric evaluation of the change and of the design range. *Checked by:* `check_sbar` in `scratch/check.py`: SBAR: delta_s = 0.005; max change 1.250000e-03 at x = -0.5000 (delta_s/4 = 1.250000e-03, /s_cap = 2.5000e-03); change on |x|<=s_cap-delta_s: 0.0e+00; on |x|>=s_cap+delta_s: 1.8e-14; max |s_bar| 0.500000; min slope -6.039e-10, max slope 1.000000; max relative change of Q_s (hence tau_phi) 6.24e-04. check_sbar_design: lam_c(T_off) = 37.579; lam_c U_imax = 0.3006; s_cap - delta_s = 0.4950; unchanged: True

### S8. Output contract

Following S177.Q4, to_contract gives $f_{ice}=S_g\min(\max(\phi,0),1)$ and $f_{gas}=S_g-f_{ice}$. from_contract is the local inverse, which is finite at $P_m=0$, so no grain_value is needed. The round trip is exact wherever $S_g\ge\delta_w$.

$$
I_c=S_g\,\phi_c,\ G_c=S_g(1-\phi_c),\ \phi_c=\min(\max(\phi,0),1);\qquad \phi=\min\Big(\max\Big(\frac{I_c}{\max(S_g,\delta_w)},0\Big),1\Big)
$$

*Uses:* S3, given. *Operation:* evaluation of the maps on a grid of states. *Checked by:* `check_contract` in `scratch/check.py`: CONTRACT: fractions in [0,1] and f_ice+f_gas = S_g: True; round-trip max |dphi| for S_g >= delta_w: 0.0e+00; phi at pore_mask=0 for ice_fraction 0, 1e-7, 0.5: [0.0, 0.1, 1]; T round trip: -20.0

### S9. One-time initialization and its effect under the new map

The S174 S13 initialization is stated in the model description and as the from_contract note in the field description of $\phi$. Pore controls keep their from_contract values. Grain controls solve $\int\nabla N_j\cdot\mathsf K_g\nabla\phi_0\,dV=0$, and the result is clipped to $[0,1]$. With the S177 map, under pore ice the stored ice in the band rises once, from $S_g^2$ to $S_g$: about $0.233h$ of ice per unit wall area, which fills the gas layer of brief 12.2.

$$
\int\nabla N_j\cdot\mathsf K_g\nabla\phi_0\,dV=0\ (j\in\text{grain}),\quad \Delta(S_g\phi)=S_g(1-S_g)\le\tfrac14,\quad \int\Delta(S_g\phi)\,dn=0.233\,h
$$

*Uses:* S2, S8, given. *Operation:* partition of unity of the quadratic B-spline basis across a flat wall. *Checked by:* `check_init_band` in `scratch/check.py`: INIT_BAND: max |phi_h(before) - S_g| 2.2e-16; max |phi_h(after) - 1| 2.2e-16; max rise 0.2500 (S_g(1-S_g) <= 1/4); integral of rise across the wall 0.2333 h; max |rise - S_g(1-S_g)| 2.2e-16

### S10. No-grain equations equal S164 and S107

With $P_m\equiv1$, $\phi\in(0,1)$ and $|x_s|<s_{cap}-\delta_s$, I evaluate every $F_0$ and $F_1$ of the new model, S164 and S107 (with $\psi_s=1$) at 300 random states. They agree to round-off, so the S107 equations are unchanged away from grains.

$$
P_m\equiv1:\ F_0=F_0^{S164}=F_0^{S107},\quad F_1=F_1^{S164}=F_1^{S107}
$$

*Uses:* S2, S4, S5, S7. *Operation:* numeric evaluation of the three model files at random states. *Checked by:* `check_nograin` in `scratch/check.py`: NOGRAIN: max relative difference of F0, F1 over 300 states: vs S164 0.0e+00, vs S107 7.4e-14

### S11. Every sourced value is in its cited input

Each param with a source must have its number in the cited input step. A script searches each cited answer file for the value. $\epsilon_d$ is in S174, $\epsilon_c$ in S177, $G_g$ in S091, and the S087 values in S087. $\delta_s$ is a function $s_{cap}/100$, a simple fraction of a sourced param, not a new number.

$$
\forall\,p\ \text{with source } s:\ \mathrm{value}(p)\in\mathrm{text}(s)
$$

*Uses:* S1, S6, S7. *Operation:* string search of each cited input for its value. *Checked by:* `check_sources` in `scratch/check.py`: SOURCES: [] ; all found: True ; n = 23

## Result

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Change of $\bar s$ from the C1 corners (term kept) | At most $\delta_s/4=1.25\times10^{-3}$ ($s_{cap}/400$), which changes $\tau_\phi$ by at most $6.2\times10^{-4}$, and only for $\|\lambda_cU_s\|$ within $\delta_s$ of $s_{cap}$. That is $\|U_s\|\ge0.0132$ at $0\,^\circ$C, above $U_{imax}=0.008$. |
| Vapor leak through grains via $\mathbf J_c$ (term kept) | $1.8\times10^{-3}$ of the gas-sample flux for a 5 $\mu$m grain in a 90 $\mu$m sample (S177 S13). This departs from brief 3.4; its latent heat is conserved. |
| Difference between the stored and the output-counted water and energy | $\rho_v[\delta_aS_g\phi+\epsilon_c(1-S_g)]$, times $L_{sub}$ for energy (S177 S14): a fixed offset of order $10^{-5}$ of the vapor. |
| Time-discrete conservation error of the chain-rule $F_0$ | $(1-\delta_a)S_g\Delta\phi\Delta\rho_v$ per backward-Euler step, at most $5.3\times10^{-6}$ of the ice change (S177 S15). |
| Contact-angle shift from $\epsilon_d$ | Estimated at most $0.042^\circ$ at $20^\circ$ (S174 S15). |
| Change of $G_g$ from 3.361208 to 3.36120802 | A relative change of $6\times10^{-9}$ in one $W$ upper bound only; $W=h_m$ is unchanged. |

## Questions

- {'to': 'foreman', 'text': "The schema's from_contract has no notes field, and any extra key there would be read as a field map. So I put the S174 one-time initialization in the model description and, labeled 'from_contract note', in the description of the field $\\phi$. Who runs it is still open (S174.Q2): the JSON format cannot express it."}
- {'to': 'foreman', 'text': "S174 S13 bounded the initialization's change of counted ice by $1.5\\delta_w$, but that bound was for the old ramp map. With the S177 map $S_g\\phi$, the initialization raises the stored and counted ice in the wall band under pore ice once, from $S_g^2$ to $S_g$: at most 1/4 locally, and $0.233h$ of ice per unit wall area (check_init_band). It fills the gas layer of brief 12.2, so I think this is intended, but the initial stored water then differs from what the from_contract map alone gives. Please confirm."}
- {'to': 'foreman', 'text': 'No input step gives a value for $\\delta_s$. I declared it as a function, $\\delta_s=s_{cap}/100$ ($5\\times10^{-3}$), not as a sourced param. The largest change is $\\delta_s/4=s_{cap}/400$. It changes nothing for $\|\\lambda_cU_s\|\\le0.495$, which covers the $W$ design range ($\\le0.30$). If a sourced param is required, a derivation step must fix the number.'}
- {'to': 'foreman', 'text': "S048 (the old source of $G_g$ and of $W$'s derived_in) is not among my inputs. I cited S091 for $G_g=3.36120802$, as S107 does, and set $W$'s derived_in to S085 and S087. Also, dm_dt and de_dt use $g_c'$, the exact derivative, where S177 S5 wrote the constant $-1$. The two agree on $[0,1+\\delta_a/4]$, and with $g_c'$ the rates are exact for every $\\phi$, as S177 S6 claims."}
- {'to': 'foreman', 'text': 'from_contract gives $\\phi=\\min(I_c/\\delta_w,1)$ at points with $P_m=0$. So input data with a nonzero ice fraction at a grain node (for example $10^{-7}$ gives 0.1) puts $\\phi>0$ there. This stores nothing where $S_g=0$, but the setups should give $I_c=0$ in grains.'}

