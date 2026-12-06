# 20261125-201254_S180_model

Run `20261201-131046_20261125-201254_S180_model` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Retry of S178, now with S179 as an input. Write model.json from S164 plus exactly the S174, S177 and S179 changes. Keep the S107 equations away from grains. (1) Phi: use the S174 extension and grain-side equation, with the S177 stored-ice map S_g*phi (no water or latent heat stored on the grain side). Write Kphi_x/y/z, N_g and x_s exactly as S179 defines them. Kphi is the grain-side part only, and F1 = S_g W^2 grad phi + Kphi. Match every use of N_g to S179. (2) Describe the S174 one-time initialization in the description and in the from_contract notes. State that it raises the counted wall-band ice once, by at most 1/4 locally and 0.233h per unit wall area, before t = 0. (3) Grain vapor: no eps_g. Use the S177 gas-like form, with epsilon_c = 1e-4 as a numerical device: its bound versus the grain-to-sample length ratio (L_s = 90 um), its margin and its rule. (4) Smooth s_bar: use delta_s as a named param sourced from S179. State the error: at most 6.2e-4 in tau_phi, only for \|x_s\| from 0.495 to 0.505. (5) Use the S177.Q4 contract maps. Note that setups give an ice fraction of 0 at grain nodes. (6) Use g_c' in dm_dt and de_dt (it agrees with S177 S5 on [0, 1+delta_a/4]). G_g cites S091. W's derived_in is S085 and S087. (7) Remove eps_g, eps_gc, eps_lo and any unused param or function. Every number is a named param citing an input step or checked claim. State doubts as questions.  Your inputs are in inputs/: goal.md (the goal brief; section 7 defines the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads), model_example.json (a small valid example of the format only: heat conduction in one uniform material, with made-up properties), the chosen approach (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the grain geometry as the aux field pore_mask, the parameters, helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field.  Parameters: a number from parameters.json is a param whose value equals it; a number fixed by a derivation step is a param with its value and "source": "<derive step id>" (that step must be given as input and contain the number); a number from the literature is a param with its value and "source": "<read step id>:<claim id>" of a quote-checked claim whose quote contains that number (a power-of-ten unit conversion is allowed); the run temperature is read with "from": "temp0" (in degrees C); alpha_c and the contact angle theta (in radians) are params with "condition"; a numerical length is a param with "resolution": its derived bounds and its value rule as expressions in the params, its mesh rule (elements across one such length) and the derivation steps they come from. Only integers and simple fractions may appear bare; pi is available by name. Conditions and resolution lengths have no value in the file: the solver sets them for each simulation.  pore_mask is the gridded grain geometry (1 in the pore space, 0 in a grain), sampled at the mesh nodes; how the model uses it is yours. ice_fraction and gas_fraction are the local volume fractions of ice and gas, each between 0 and 1 with ice_fraction + gas_fraction <= 1 (the rest is grain); for a model with sharp interfaces they are 0 or 1. Inside a grain a field may have no meaning and a map may be 0/0 there: give such a field a 'grain_value' (its value where pore_mask = 0), which from_contract uses there and nowhere else; every contract map must give finite values where pore_mask = 0. Temperatures in the solver are in degrees C. Write each conserved quantity's equation per unit volume so that its F1 is the physical flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $S_g$ | clamped pore indicator Min(Max(pore_mask,0),1) (S164) | 1 | 1 | introduced |
| $P_m$ | the aux field pore_mask, 1 in pore and 0 in grain | 1 | 1 | introduced |
| $w$ | phi relaxation weight delta_w + (1 - delta_w) S_g, used only in the phi equation | 1 | 1 | introduced |
| $g_c(\phi)$ | C1 gas-share profile of S177 S3 | 1 | 0.5 | introduced |
| $a_s$ | gas share delta_a + (1 - delta_a) g_c | 1 | 0.5 | introduced |
| $A_v$ | vapor storage weight S_g a_s + eps_c (1 - S_g) | 1 | 0.5 | introduced |
| $\epsilon_c$ | grain-gas weight for vapor storage and conductance, 1e-4 (S177) | 1 | 0.0001 | introduced |
| $\epsilon_d$ | isotropic grain-side stiffness ratio, 2.5e-4 (S174) | 1 | 0.00025 | introduced |
| $\delta_s$ | half-width of the tilt smoothing band, 5e-3 (S179) | 1 | 0.005 | introduced |
| $N_g$ | \|grad P_m\|^2 + delta_a^2/W^2 (S179 S6) | $\mathrm{m^{-2}}$ | 4.5e+13 | introduced |
| $\mathbf K_\phi$ | grain-side phi flux K_g grad phi, components Kphi_x, Kphi_y, Kphi_z (S179 S7) | $\mathrm{m}$ | 1e-09 | introduced |
| $\mathsf K_g$ | grain-side tensor W^2 (1 - S_g)[P + epsilon_d (I - P)] (S174 S5) | $\mathrm{m^{2}}$ | 2.25e-14 | introduced |
| $\mathbf J$ | pore water flux per gas-weighted area (S164, with the S177 a_s) | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-09 | introduced |
| $\mathbf J_c$ | grain vapor flux -eps_c (1 - S_g) D_v grad(rho_v T_K)/T_K | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-13 | introduced |
| $x_s$ | tilt argument lambda_c U_s | 1 | 0.3 | introduced |
| $\bar s$ | C1 smoothed clipped tilt (S179 S1) | 1 | 0.3 | introduced |
| $m_t$ | stored water per unit volume rho_i S_g phi + rho_v A_v | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $e_t$ | stored energy per unit volume C_v (T_K - T_0) + L_sub rho_v A_v | $\mathrm{J\,m^{-3}}$ | 1e+03 | introduced |
| $k_v$ | thermal conductivity k_i S_g phi + k_a S_g (1-phi) + k_r (1-S_g) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1 | introduced |
| $C_v$ | volumetric heat capacity c_i rho_i S_g phi + C_g S_g (1-phi) + c_r rho_r (1-S_g) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 2e+06 | introduced |
| $\phi_0$ | phi after the one-time grain extension | 1 | 1 | introduced |
| $N_j$ | quadratic B-spline basis function of control j | 1 | 0.5 | introduced |
| $h$ | mesh spacing (h = h_m = W) | $\mathrm{m}$ | 1.5e-07 | introduced |
| $\Delta f_{ice}$ | one-time rise of the counted ice fraction from the initialization | 1 | 0.25 | introduced |
| $I_c$ | contract ice fraction | 1 | 0.5 | introduced |
| $G_c$ | contract gas fraction | 1 | 0.5 | introduced |
| $F_{wet}$ | wetting term of the phi equation (S164, unchanged) | 1 | 0.1 | introduced |
| $\tau_\phi$ | phase-field relaxation time tau_S041/Q_s | $\mathrm{s}$ | 100 | introduced |
| $G_{lim}$ | growth limiter (S164) | $\mathrm{s^{-1}}$ | 0 | introduced |
| $\lambda_c$ | coupling constant sqrt(2) W/(6 d_0) | 1 | 35 | introduced |
| $U_s$ | supersaturation rho_v/rho_vs - 1 | 1 | 0.001 | introduced |
| $\ell$ | grain-to-sample length ratio l_g/L_s along the flux | 1 | 0.056 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; the temperature range and conditions of the brief (given).
- **A2.** A2: As in S164 L3 and S174 A2, $P_m$ and $\phi$ use the same $p=2$ B-spline basis, and $P_m$ control values are in $\{0,1\}$.
- **A3.** A3: The per-area initialization bound $0.233h$ is for a flat wall along a mesh direction; the local bound $1/4$ holds everywhere.
- **A4.** A4: Notes on from_contract go in the phi field description and in the model description, because the schema allows only expressions inside from_contract.

## Derivation

### S1. Starting point and removals

I start from S164 model.json and keep every part not named in the S174, S177 or S179 changes. I remove $\epsilon_g$, eps_gc, eps_lo, l_g, L_s and the functions of the old ramp map and of $\mathbf J_g$. Nothing uses them after the changes. I also drop m_t, e_t, f_ice and f_gas as functions, since no expression uses them; their content is in dm_dt, de_dt and the contract maps.

$$
\{\epsilon_g,\epsilon_{gc},\epsilon_{lo},\ell_g,L_s,\sigma_g,a_r,\lambda_s,\kappa,\phi_e^{S139},\phi_e',\mathbf J_g\}\ \text{removed}
$$

*Uses:* given. *Operation:* transcription of S164 with deletions; name and usage scan. *Checked by:* `check_names` in `scratch/check.py`: undeclared names: [] ; unused params: [] ; unused functions: [] ; removed names still present: [] ; non-integer bare numbers in expressions: []

### S2. phi flux with the grain-side part

Following S174 S6, the $\phi$ flux is the pore part $S_gW^2\nabla\phi$ plus the grain-side part $\mathbf K_\phi=\mathsf K_g\nabla\phi$ only. $N_g$ and $K_{\phi,i}$ are written exactly as S179 S6 and S7 define them, and $N_g$ is used only in $\mathbf K_\phi$. $F_{wet}$ keeps its own floor $S_g^2\delta_a^2/W^2$ (S164).

$$
F_1^\phi=S_gW^2\nabla\phi+\mathbf K_\phi,\quad K_{\phi,i}=W^2(1-S_g)\Big[\frac{\partial_iP_m(\nabla P_m\cdot\nabla\phi)}{N_g}+\epsilon_d\Big(\partial_i\phi-\frac{\partial_iP_m(\nabla P_m\cdot\nabla\phi)}{N_g}\Big)\Big],\ N_g=|\nabla P_m|^2+\frac{\delta_a^2}{W^2}
$$

*Uses:* S1, given. *Operation:* substitution of S179 S6, S7 into the S174 S6 flux. *Checked by:* `check_kphi` in `scratch/check.py`: S179 Kphi - model Kphi (x,y,z): [0, 0, 0] ; S179 N_g - model N_g: 0 ; phi F1 - (S_g W^2 grad phi + Kphi): [0, 0, 0] ; K_g grad phi (S174 S5) - model Kphi: [0, 0, 0]

### S3. Stored water and energy and their exact rates with g_c'

With the S177 map, stored ice is $S_g\phi$, so grain-side $\phi$ stores no water and no latent or sensible heat. I write $F_0$ as the time derivatives of $m_t$ and $e_t$ using $g_c'$. This is exact on every branch of $g_c$, and it equals S177 S5 ($g_c'=-1$) on $[0,1+\delta_a/4]$.

$$
\partial_tm_t=(\rho_i+(1-\delta_a)\rho_vg_c')S_g\partial_t\phi+A_v\partial_t\rho_v,\ \ \partial_te_t=C_v\partial_tT_K+(T_K-T_0)(c_i\rho_i-C_g)S_g\partial_t\phi+L_{sub}\big(A_v\partial_t\rho_v+(1-\delta_a)\rho_vg_c'S_g\partial_t\phi\big)
$$

*Uses:* S1, given. *Operation:* chain rule on $m_t$ and $e_t$. *Checked by:* `check_storage` in `scratch/check.py`: d m_t/dt - dm_dt, d e_t/dt - de_dt per g_c branch: {'phi<=1+da/4': (0, 0), 'bend': (0, 0), 'beyond': (0, 0)} ; max |FD(g_c) - dg_c| around the bend: 8.3e-08 ; dg_c on [0, 1+da/4]: {-1.0} ; max |g_c - (1-phi)| on [0,1]: 0.0

### S4. Grain vapor: gas-like form with eps_c

The grain carries a numerical gas of weight $\epsilon_c$ in both storage $A_v$ and flux $\mathbf J_c$ (S177 S4). I declare $\epsilon_c=10^{-4}$ as a plain value param with its S177 bound in terms of the grain-to-sample length ratio, its rule and its margins. I re-evaluated those numbers.

$$
\tfrac{\delta_a(1+\delta_a)}{2}=5.0\times10^{-6}\le\epsilon_c=10^{\lfloor\log_{10}\sqrt{\epsilon_{lo}\epsilon_{hi}}\rfloor}=10^{-4}\le\epsilon_{hi}(\ell)=\frac{\epsilon_q\ell}{1-\epsilon_q(1-\ell)}=2.92\times10^{-3}\ (\ell=5/90)
$$

*Uses:* S3, given. *Operation:* numeric evaluation of the S177 S11 to S13 bounds and rule. *Checked by:* `check_coefficients` in `scratch/check.py`: eps_c: lo 5.0001e-06 hi(5/90) 2.9155e-03 geo mean 1.2074e-04 -> 1e-4; margins 29.2, 20.0 ; leak r_b 5 um: 1.797e-03, 50 um: 1.800e-04; L_s at which eps_hi = 1e-4 (5 um grains): 2.631e-03 m ; A_v floor 5.00005e-06

### S5. Smooth tilt s_bar with delta_s

I replace the S164 clip with the S179 C$^1$ form in $x_s=\lambda_cU_s$, with $\delta_s=5\times10^{-3}$ as a named param sourced from S179. It equals the clip except for $0.495<|x_s|<0.505$, where $\tau_\phi$ changes by at most $6.2\times10^{-4}$ relative.

$$
\bar s=x_s-\frac{(x_s-s_{cap}+\delta_s)_+^2-(x_s-s_{cap}-\delta_s)_+^2-(-x_s-s_{cap}+\delta_s)_+^2+(-x_s-s_{cap}-\delta_s)_+^2}{4\delta_s},\quad \max\Big|\frac{\Delta\tau_\phi}{\tau_\phi}\Big|=6.2\times10^{-4}
$$

*Uses:* S1, given. *Operation:* transcription of S179 S1; numeric comparison with the clip. *Checked by:* `check_sbar` in `scratch/check.py`: max |S179 s_bar - model s_bar| on [-1, 1]: 0.0 ; max |s_bar - clip|: 0.00125 at x_s = 0.5 ; max outside 0.495<|x_s|<0.505: 1.8e-15 ; max relative change of tau_phi: 6.24e-4

### S6. S177.Q4 contract maps

to_contract gives $I_c=S_g\,\mathrm{clip}(\phi)$ and $G_c=S_g-I_c$, and from_contract is the local inverse with the $\delta_w$ floor. The round trip is exact wherever $S_g\ge\delta_w$. Every map is finite at $P_m=0$, so no grain_value is needed. Setups give $I_c=0$ at grain nodes, which gives $\phi=0$ there before the initialization.

$$
I_c=S_g\min(\max(\phi,0),1),\quad G_c=S_g-I_c,\quad \phi=\min\Big(\max\Big(\frac{I_c}{\max(S_g,\delta_w)},0\Big),1\Big)
$$

*Uses:* S3, given. *Operation:* transcription of S177 Q4; round trip and range evaluation. *Checked by:* `check_contract` in `scratch/check.py`: round trip max |phi back - phi| for S_g >= delta_w: 1.1e-16 ; min of fractions: 0.0 ; max (ice + gas - S_g): 1.1e-16 ; at pore_mask = 0: ice, gas at phi = 1: 0 0 ; back map for ice_fraction 0 and 0.3: 0 1

### S7. Size of the one-time initialization

With $\phi$ and $P_m$ on the same $p=2$ basis, partition of unity gives $1-S_g$ as the sum of the grain-control basis functions. Raising grain controls from 0 to $c\in[0,1]$ then raises $I_c=S_g\phi$ by $cS_g(1-S_g)\le1/4$. Across a flat wall along a mesh direction, $\int S_g(1-S_g)\,dn=7h/30=0.233h$. Deep in a grain ($S_g=0$) and under pore gas ($c=0$) the rise is 0.

$$
\Delta f_{ice}=cS_g(1-S_g)\le\tfrac14,\qquad \int\Delta f_{ice}\,dn\le\int S_g(1-S_g)\,dn=\tfrac{7}{30}h=0.233h
$$

*Uses:* S2, S6. *Operation:* partition of unity; maximization; integration across the wall band. *Checked by:* `check_init` in `scratch/check.py`: max of S(1-S) on [0,1]: 1/4 ; partition of unity on [-1,5]: {1.0} ; int S_g (1 - S_g) dn across the wall, in units of h: 7/30 = 0.2333 ; width of 0<P_m<1 in h: 1.95 ; rise - c S_g (1 - S_g): 0

### S8. S107 equations kept away from grains

At $P_m=1$ I evaluate every $F_0$ and $F_1$ component of the new model and of the S107 model (with $\psi_s=1$) at random states. Outside the $\bar s$ band they agree to round-off. Inside it, only $\tau_\phi$ differs, by at most $6.2\times10^{-4}$.

$$
P_m\equiv1:\ F_0,F_1=F_0^{S107},F_1^{S107}\ \text{for}\ |x_s|\le0.495\ \text{or}\ \ge0.505,\ \phi\in[0,1+\tfrac{\delta_a}{4}]
$$

*Uses:* S2, S3, S4, S5. *Operation:* numeric evaluation of both model files at $P_m=1$. *Checked by:* `check_no_grain` in `scratch/check.py`: pore_mask = 1, |U_s| <= 1e-3, 300 random states: max relative |model - S107| over every F0 and F1 component: 1.05e-15 ; |x_s| in [0.494, 0.506] (169 of 200 inside the band): max relative tau_phi change vs S107: 6.230e-04

### S9. Units, params and resolution length

Every function matches its declared units. All terms of each $F_0$ share one unit, and $F_1$ is that unit times m, so each $F_1$ is the physical flux. Every value param matches parameters.json or appears in its source step. $G_g$ now cites S091, and $W$ is derived in S085 and S087. $W=h_m$ lies inside its bounds, and $\delta_s$ and $\epsilon_d$ lie inside theirs.

$$
[F_0^\phi]=1,\ [F_0^{\rho_v}]=\mathrm{kg\,m^{-3}s^{-1}},\ [F_0^{T_K}]=\mathrm{W\,m^{-3}},\ [F_1]=[F_0]\,\mathrm m
$$

*Uses:* S2, S3, S4, S5, S6. *Operation:* pint dimensional evaluation of each term; parameter lookup. *Checked by:* `check_units` in `scratch/check.py`: function unit mismatches: [] ; F0 units and F1/m same as F0: phi dimensionless, rho_v kg/m^3/s, T_K kg/m/s^3 (all True) ; check_params: mismatches [] , sourced numbers missing [] ; check_coefficients: W in [1.5e-07, 1.8595e-07]: True; delta_s bound 0.1994: True; epsilon_d in [1e-4, 5.97e-4]: True

## Result

$$
\partial_t\big[\rho_iS_g\phi+\rho_vA_v\big]+\nabla\cdot(S_g\mathbf J+\mathbf J_c)=0,\ \ \partial_te_t-\nabla\cdot\big(k_v\nabla T_K-L_{sub}(S_g\mathbf J+\mathbf J_c)\big)=0,\ \ w\tau_\phi(\partial_t\phi+G_{lim})+S_gf'-S_g\lambda_cg'U_s-F_{wet}-\nabla\cdot\big(S_gW^2\nabla\phi+\mathbf K_\phi\big)=0
$$

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Tilt smoothing ($\delta_s$) away from grains (term kept) | It changes $\tau_\phi$ by at most $6.2\times10^{-4}$ relative, and only for $0.495<\|x_s\|<0.505$, outside the W design range $\|x_s\|\le0.30$. |
| Grain vapor leak through $\epsilon_c$ (term kept) | $r_b=1.8\times10^{-3}$ for a 5 $\mu$m grain in series in 90 $\mu$m, and $1.8\times10^{-4}$ for 50 $\mu$m grains (S177 S13). |
| Output-counted versus stored water and energy (term kept) | The two differ by $\rho_v[\delta_aS_g\phi+\epsilon_c(1-S_g)]$. That is at most $5.3\times10^{-11}$ of the ice, plus a fixed grain offset that changes by about $1.5\times10^{-5}$ of the pore vapor (S177 S14). |
| One-time initialization rise of counted ice | At most $1/4$ locally and $0.233h=3.5\times10^{-8}$ m of ice per unit wall area, once, before $t=0$. It is 0 deep in grains and under gas. |

## Questions

- {'to': 'foreman', 'text': 'The JSON format cannot express the one-time initialization of S174 S13: hold the pore controls, solve $\\int\\nabla N_j\\cdot\\mathsf K_g\\nabla\\phi_0\\,dV=0$ on the grain controls, then clip to $[0,1]$. I described it in the model description and in the phi field description, since the schema does not allow notes inside from_contract. Which harness step runs it? This is still open from S174.'}
- {'to': 'foreman', 'text': 'I derived $0.233h=7h/30$ per unit wall area for a flat wall along a mesh direction. For a wall oblique to the mesh (a staircase of $\\{0,1\\}$ controls), the band integral can differ. I have not derived a bound for that case, though the local bound $1/4$ holds everywhere. Is the flat-wall statement enough?'}
- {'to': 'foreman', 'text': 'jsonschema is not installed in my environment, so I checked model.json against the schema by hand only (required keys, oneOf for params, F1 as lists). A script validation should confirm it.'}
- {'to': 'foreman', 'text': 'The work order mentions a chosen approach (*choice.json), but no such file was in inputs/. I used S164, S174, S177 and S179 as the definition of the approach.'}

