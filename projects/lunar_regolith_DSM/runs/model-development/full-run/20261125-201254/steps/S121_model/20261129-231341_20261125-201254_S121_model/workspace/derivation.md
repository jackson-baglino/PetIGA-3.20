# 20261125-201254_S121_model

Run `20261129-231341_20261125-201254_S121_model` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Write model.json by starting from the S107 model.json and applying only the changes derived in S120. (1) Add the divergence-form normal-extension flux in F_1 of the phi equation, which carries the pore-side ice value into grains, driven by pore_mask and its gradient. Remove any S119-style relaxation or signed-distance terms. Declare every new numerical length or rate as a resolution length or derived quantity, with its derived bound, value rule and mesh rule (req. 4.9). (2) Output contract as confirmed in S120.Q1: f_ice = w phi, unclamped; f_gas = w a_g. Also state the bounded excess from the a_g floor (at most about 5.3e-11) and its derivation, as a known departure. Give from_contract maps and the grain values of every field, as derived in S120. (3) Keep the a_g floor and every term the passing energy and Gibbs-Thomson tests depend on unchanged. (4) Record as hypotheses in the file: the starved grain-side fill (S120.Q2), the cause of item 12.3 (S120.Q3) and the 90-degree contact-line cause (S119.Q3). (5) State the grain-side stiffness ratio as a known numerical property (S120.Q4). Every equation must have consistent units. Declare every name you use. Every parameter cites parameters.json, a checked claim or a derivation step.  Your inputs are in inputs/: goal.md (the goal brief; section 7 defines the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads), model_example.json (a small valid example of the format only: heat conduction in one uniform material, with made-up properties), the chosen approach (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the grain geometry as the aux field pore_mask, the parameters, helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field.  Parameters: a number from parameters.json is a param whose value equals it; a number fixed by a derivation step is a param with its value and "source": "<derive step id>" (that step must be given as input and contain the number); a number from the literature is a param with its value and "source": "<read step id>:<claim id>" of a quote-checked claim whose quote contains that number (a power-of-ten unit conversion is allowed); the run temperature is read with "from": "temp0" (in degrees C); alpha_c and the contact angle theta (in radians) are params with "condition"; a numerical length is a param with "resolution": its derived bounds and its value rule as expressions in the params, its mesh rule (elements across one such length) and the derivation steps they come from. Only integers and simple fractions may appear bare; pi is available by name. Conditions and resolution lengths have no value in the file: the solver sets them for each simulation.  pore_mask is the gridded grain geometry (1 in the pore space, 0 in a grain), sampled at the mesh nodes; how the model uses it is yours. ice_fraction and gas_fraction are the local volume fractions of ice and gas, each between 0 and 1 with ice_fraction + gas_fraction <= 1 (the rest is grain); for a model with sharp interfaces they are 0 or 1. Inside a grain a field may have no meaning and a map may be 0/0 there: give such a field a 'grain_value' (its value where pore_mask = 0), which from_contract uses there and nowhere else; every contract map must give finite values where pore_mask = 0. Temperatures in the solver are in degrees C. Write each conserved quantity's equation per unit volume so that its F1 is the physical flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $\psi_s$ | field: smoothed pore indicator (S078, unchanged) | 1 | 0.9 | introduced |
| $\phi$ | field: ice phase field; on the grain side it holds the pore-edge value carried along the grain normal | 1 | 0.5 | introduced |
| $\rho_v$ | field: vapor density per unit gas volume | $\mathrm{kg\,m^{-3}}$ | 1e-06 | introduced |
| $T_K$ | field: temperature in kelvin | $\mathrm{K}$ | 200 | introduced |
| $P_m$ | aux field: grain geometry, 1 in pore and 0 in grain | 1 | 1 | introduced |
| $S_m$ | sharpened wall indicator $S_m(\psi_s)$ (S087) | 1 | 1 | introduced |
| $w$ | storage weight $\delta_w+(1-\delta_w)S_m$ | 1 | 1 | introduced |
| $a_g$ | floored, clamped gas factor $\delta_a+(1-\delta_a)\min(\max(1-\phi,0),1)$ | 1 | 0.5 | introduced |
| $\delta_a$ | gas-factor floor, 1e-5 (S087) | 1 | 1e-05 | introduced |
| $\delta_w$ | storage-weight floor, 1e-6 (S087) | 1 | 1e-06 | introduced |
| $\tau_\phi$ | phase-field relaxation time (S087, unchanged) | $\mathrm{s}$ | 2e+03 | introduced |
| $G_{lim}$ | growth limiter (unchanged) | $\mathrm{s^{-1}}$ | 0 | introduced |
| $f'$ | double-well derivative | 1 | 0.1 | introduced |
| $g'$ | tilt derivative | 1 | 1 | introduced |
| $\lambda_c$ | coupling constant $\sqrt2W/(6d_0)$ | 1 | 29 | introduced |
| $U$ | supersaturation $\rho_v/\rho_{vs}-1$ | 1 | 0.005 | introduced |
| $F_{wet}$ | wetting term of the phi equation (unchanged) | 1 | 0.1 | introduced |
| $W$ | ice-gas interface width, resolution length (S087) | $\mathrm{m}$ | 1.5e-07 | introduced |
| $\xi_g$ | wall-indicator width, resolution length (S087) | $\mathrm{m}$ | 1.5e-07 | introduced |
| $\ell_s$ | smoothing length of $\psi_s$, resolution length (S087) | $\mathrm{m}$ | 6.1e-07 | introduced |
| $D_v$ | vapor diffusivity in air (parameters.json law) | $\mathrm{m^{2}\,s^{-1}}$ | 1.2e-05 | introduced |
| $\rho_{vs}$ | saturation vapor density over flat ice (parameters.json law) | $\mathrm{kg\,m^{-3}}$ | 1e-06 | introduced |
| $\rho_i$ | ice density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $d_0$ | capillary length $\gamma_{iv}m_w/(\rho_ik_BT)$ | $\mathrm{m}$ | 1.3e-09 | introduced |
| $a_e$ | kinetic constant $a_k-\pi\delta_a/4$ (S078) | 1 | 0.554 | introduced |
| $c_v$ | rate factor of the normal extension, value 2 (S120 S12) | 1 | 2 | introduced |
| $k_n$ | vapor-drop constant of a grain-side fill, 0.3161 (S120 S9) | 1 | 0.316 | introduced |
| $\epsilon_n$ | allowed relative vapor drop during a fill, 1/4 (S120 S10) | 1 | 0.25 | introduced |
| $\epsilon_e$ | allowed lag $\tau_e/\tau_\phi$, 0.1 (S120 S11) | 1 | 0.1 | introduced |
| $Q_{max}$ | largest value of the S087 Q fit, 1.26596 (S120 S11) | 1 | 1.27 | introduced |
| $T_{lo}$ | lowest temperature of the brief, 193.15 K (S120 S11) | $\mathrm{K}$ | 193 | introduced |
| $T_{hi}$ | highest temperature of the brief, 273.15 K (= T_off in the file) | $\mathrm{K}$ | 273 | introduced |
| $U_{imax}$ | largest interface supersaturation, 0.008 (S087) | 1 | 0.008 | introduced |
| $D_e$ | extension diffusivity $D_v\rho_{vs}/(c_v\rho_i)$ | $\mathrm{m^{2}\,s^{-1}}$ | 6e-15 | introduced |
| $\tau_e$ | extension time over one wall width $\xi_g^2/D_e$ | $\mathrm{s}$ | 0.02 | introduced |
| $\chi_e$ | grain weight of the extension $wS_m\min(\max(1-P_m,0),1)$ | 1 | 0.1 | introduced |
| $N_\psi$ | regularized $\|\nabla\psi_s\|^2+\delta_a^2/\ell_s^2$ | $\mathrm{m^{-2}}$ | 6e+11 | introduced |
| $G_e$ | normal projection $\nabla\psi_s\cdot\nabla\phi/N_\psi$ | 1 | 0.1 | introduced |
| $\mathbf F_{ex}$ | extension flux vector (functions F_ex_x, F_ex_y, F_ex_z in the file) | $\mathrm{m}$ | 1e-08 | introduced |
| $\rho_{vs}(T_{hi})$ | saturation vapor density at 273.15 K | $\mathrm{kg\,m^{-3}}$ | 0.00485 | introduced |
| $c_{v,lo}$ | lower bound on $c_v$, $k_n/\epsilon_n$ | 1 | 1.26 | introduced |
| $c_{v,hi}$ | upper bound on $c_v$ (S120 S11) | 1 | 4.93 | introduced |
| $f_{ice}$ | contract ice fraction $w\phi$ | 1 | 0.4 | introduced |
| $f_{gas}$ | contract gas fraction $wa_g$ | 1 | 0.4 | introduced |
| $m_t$ | stored water per unit volume $w(\rho_i\phi+a_g\rho_v)$ | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $f_{exc}$ | contract excess over the pore weight, $f_{ice}+f_{gas}-w$ | 1 | 5e-06 | introduced |
| $m_{exc}$ | water held by the excess volume, $\rho_vf_{exc}$ | $\mathrm{kg\,m^{-3}}$ | 5e-12 | introduced |
| $w_b$ | storage weight recovered from the contract fractions | 1 | 1 | introduced |
| $\psi_b$ | back map of $\psi_s$ | 1 | 0.97 | introduced |
| $\phi_b$ | back map of $\phi$ | 1 | 0.5 | introduced |
| $m$ | sharpening exponent $\ell_s/\xi_g$ | 1 | 4.08 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from $-80$ to $0\,^\circ$C with differences of order 1 K; $\alpha_c\in[10^{-4},1]$ (given).
- **A2.** A2: The base is inputs/S107_model.json, and the changes are those of S120 (S2-S4, S9-S14) with the S120.Q1 reading confirmed by the work order: $f_{ice}=w\phi$ unclamped, $f_{gas}=wa_g$.
- **A3.** A3: At ice surfaces, $\rho_v\le\rho_{vs}(T_{hi})(1+U_{imax})$ with $U_{imax}=0.008$ (S087), used to bound the water in the contract excess. The 5.3e-11 is read as this water relative to $\rho_i$.

## Derivation

### S1. Start from S107 and keep everything else

The work order lets me change only what S120 derived. I copy S107_model.json and change only the $\phi$ flux, the contract functions and maps, the description, and the new params. The $\psi_s$, $\rho_v$ and $T_K$ equations, $F_0$ of $R_\phi$, the $a_g$ floor and every energy and Gibbs-Thomson function stay byte-identical.

$$
R_{\psi_s},\ R_{\rho_v},\ R_{T_K},\ F_0[R_\phi],\ a_g,\ w,\ S_m,\ m_t,\ e_t,\ \tau_\phi,\ \lambda_c,\ \rho_{vs},\ d_0\ \text{unchanged}
$$

*Uses:* given, A2. *Operation:* copy S107 model.json; diff against it. *Checked by:* `check_unchanged` in `scratch/check.py`: UNCHANGED: functions with changed expr ['f_ice', 'f_gas'] ; removed ['phi_c'] ; added ['D_e', 'tau_e', 'chi_e', 'N_psi', 'G_e', 'F_ex_x', 'F_ex_y', 'F_ex_z', 'rho_vs_hi', 'c_v_lo', 'c_v_hi', 'f_exc', 'm_exc'] ; params changed [] ; params added ['c_v', 'k_n', 'eps_n', 'eps_e', 'Q_max', 'T_lo'] ; energy/GT/a_g functions identical: True

### S2. Extension flux in F_1 of the phi equation

I transcribe S120 S2-S4 as functions $D_e$, $\chi_e$, $N_\psi$, $G_e$ and $F_{ex,x/y/z}$, and add $\mathbf F_{ex}$ to $F_1$ of $R_\phi$ next to $S_mW^2\nabla\phi$. No S119 relaxation or signed-distance term is present, because S107 had none and none is added. SymPy confirms that each component equals the S120 S4 form.

$$
F_1[R_\phi]=S_mW^2\nabla\phi+\tau_\phi D_e\chi_e\frac{\nabla\psi_s\cdot\nabla\phi}{N_\psi}\nabla\psi_s,\quad D_e=\frac{D_v\rho_{vs}}{c_v\rho_i},\ \chi_e=wS_m\min(\max(1-P_m,0),1)
$$

*Uses:* S1, given. *Operation:* substitution of S120 S4 into F_1 of R_phi. *Checked by:* `check_equations` in `scratch/check.py`: EQUATIONS: phi F1 equals S120 S4 (x,y,z): [True, True, True] ; phi F0 unchanged from S107: True ; psi_s, rho_v, T_K equations unchanged: True

### S3. The extension rate factor and its bounds

The extension adds a rate, not a length. Its factor $c_v=2$ (S120 S12) is a param with source S120. Its derived bounds are written as functions $c_{v,lo}$ and $c_{v,hi}$ in the params. Its value rule is the fixed value 2, which lies inside both bounds for every $T$ and $\alpha_c$. It has no mesh rule of its own because it acts over $\xi_g$, which the $\xi_g$ mesh rule already resolves. With the file's choices $W=\xi_g=h$ the bounds evaluate to the S120 numbers.

$$
c_{v,lo}=\frac{k_n}{\epsilon_n}=1.264\le c_v=2\le c_{v,hi}=\frac{\epsilon_ea_e(1-\rho_{vs}(T_{hi})/\rho_i)W^3\rho_ik_BT_{lo}}{Q_{max}\xi_g^2\gamma_{iv}m_w}=4.933
$$

*Uses:* S2, given. *Operation:* evaluate c_v_lo, c_v_hi and tau_e from model.json with pint. *Checked by:* `check_cv` in `scratch/check.py`: CV: c_v_lo = 1.2644 ; c_v_hi = 4.9326 ; c_v = 2.0 inside: True ; tau_e [s] at temp0 -80,-40,0: {-80.0: '5.78', -40.0: '0.0212', 0.0: '0.000392'}

### S4. Output contract and its water identity

As confirmed in S120.Q1, $f_{ice}=w\phi$ (unclamped) and $f_{gas}=wa_g$. They are written inline in to_contract. With $a_g$ expanded for $\phi\in[0,1]$, which the field bounds enforce, the contract water equals the stored water $m_t$ identically. The fractions sum to $w(1+\delta_a\phi)$.

$$
m_t-(\rho_if_{ice}+\rho_vf_{gas})=0,\qquad f_{ice}+f_{gas}-w=\delta_aw\phi
$$

*Uses:* S1, given. *Operation:* multiply w by phi and by a_g; form rho_i f_ice + rho_v f_gas; subtract m_t. *Checked by:* `check_contract` in `scratch/check.py`: CONTRACT: m_t - (rho_i f_ice + rho_v f_gas) = 0 ; f_ice + f_gas - w - delta_a w phi = 0

### S5. Bounded excess from the a_g floor

The known departure is that $f_{ice}+f_{gas}$ can exceed 1 by $\delta_aw\phi\le\delta_a=10^{-5}$. The water this excess volume holds is $\rho_v\delta_aw\phi$. With $w,\phi\le1$ and $\rho_v\le\rho_{vs}(T_{hi})(1+U_{imax})$ at an ice surface (S087), it is at most $4.9\times10^{-8}$ kg m$^{-3}$, which is $5.3\times10^{-11}$ of $\rho_i$. The file states this and adds the functions $f_{exc}$ and $m_{exc}$.

$$
\frac{m_{exc}}{\rho_i}=\frac{\delta_aw\phi\rho_v}{\rho_i}\le\frac{\delta_a\rho_{vs}(T_{hi})(1+U_{imax})}{\rho_i}=5.3\times10^{-11}
$$

*Uses:* S4, A3. *Operation:* bound each factor of $\rho_v\delta_aw\phi$ by its maximum; divide by $\rho_i$. *Checked by:* `check_excess` in `scratch/check.py`: EXCESS: rho_vs(T_hi) = 4.8498e-03 kg/m3 ; volume excess max delta_a = 1e-05 ; water excess max delta_a rho_vs(T_hi)(1+U_imax) = 4.889e-08 kg/m3 ; / rho_i = 5.320e-11 ; without (1+U): 5.277e-11

### S6. from_contract maps and grain values

These are the S120 S14 back maps: $w_b$ from the fractions with the floor $\delta_w$, then $\psi_b=S_m^{-1}$ and $\phi_b=f_{ice}/w_b$, clamped. $w_b\ge\delta_w$ keeps every map finite at grain points. The grain values are $\psi_s=\phi=0$, equal to the maps at harness grain inputs. The round trip through the file's strings is exact to round-off.

$$
w_b=\min(\max(f_{ice}+f_{gas}-\delta_af_{ice},\delta_w),1),\ \psi_b=S_m^{-1}\Big(\frac{w_b-\delta_w}{1-\delta_w}\Big),\ \phi_b=\min\Big(\max\Big(\frac{f_{ice}}{w_b},0\Big),1\Big)
$$

*Uses:* S4. *Operation:* solve S4 for w, psi_s, phi; evaluate the file strings at model states and harness inputs. *Checked by:* `check_contract` in `scratch/check.py`: CONTRACT: max |S_m(psi_b) - S_m(psi)| = 3.3e-16 ; max |phi_b - phi| = 1.1e-16 ; harness (pore_mask, share) -> (psi_b, phi_b): {(0,0):(0,0),(0,0.5):(0,0),(0,1):(0,0),(1,0):(1,0),(1,0.5):(0.970199,0.500003),(1,1):(0.964685,1.0)} ; non-finite [] ; grain_value psi_s, phi: [0, 0]

### S7. Units of every function and equation

I evaluate every function of model.json with pint quantities and compare it with its declared units. In each equation, $F_0$ has the units of $\nabla\cdot F_1$. $\mathbf F_{ex}$ is in m, like $S_mW^2\nabla\phi$.

$$
[\mathbf F_{ex}]=[S_mW^2\nabla\phi]=\mathrm m,\quad [R_\phi]=[R_{\psi_s}]=1,\ [R_{\rho_v}]=\mathrm{kg\,m^{-3}s^{-1}},\ [R_{T_K}]=\mathrm{W\,m^{-3}}
$$

*Uses:* S2, S3, S4. *Operation:* pint evaluation of every term. *Checked by:* `check_units` in `scratch/check.py`: UNITS: functions mismatched [] ; equations (F0 units, div F1 same): psi_s dimensionless True, phi dimensionless True, rho_v kg/m3/s True, T_K kg/(m s^3) True ; F_ex_x meter ; S_sh W^2 grad phi meter ; same: True ; D_e meter ** 2 / second

### S8. Grain-side stiffness ratio (known numerical property)

S120.Q4 asks the file to state the ratio of the extension to the pore diffusion on the grain side. Evaluated from the file at $\alpha_c=10^{-4}$ and saturation, it is $3.7\times10^5$ at $-80\,^\circ$C and $8.2\times10^5$ at $0\,^\circ$C. S120.Q4 quoted about $3\times10^5$ at $-80\,^\circ$C, and the ratio is larger at $0\,^\circ$C because $\tau_\phi D_e\propto D_v\beta_{sub}/d_0$. The file states both numbers.

$$
\frac{\tau_\phi D_e}{W^2}=\frac{\tau_\phi}{\tau_e}\Big(\frac{\xi_g}{W}\Big)^2\in[3.7\times10^5,\,8.2\times10^5]
$$

*Uses:* S2, S3. *Operation:* evaluate $\tau_\phi D_e/W^2$ from model.json. *Checked by:* `check_stiffness` in `scratch/check.py`: STIFF: tau_phi D_e / W^2 at alpha_c = 1e-4, U = 0, temp0 -80, 0: {-80.0: '3.67e+05', 0.0: '8.17e+05'}

### S9. Names, sources and test ranges

Every name in every expression is a field, field rate or gradient, aux, param or earlier function, and only allowed functions appear. New params cite S120, the step that contains each number. At the test-range corners, the new terms are smooth ($N_\psi>0$) and the tilt clip is inactive. The hypotheses H1 (S120.Q2), H2 (S120.Q3) and H3 (S119.Q3) are recorded in the file description.

$$
\{\text{names}\}\subset\{u,\partial_tu,\nabla u,P_m,\text{params},\text{earlier functions}\}
$$

*Uses:* S2, S3, S4, S6. *Operation:* parse every expression; evaluate guards at test-range corners. *Checked by:* `check_names` in `scratch/check.py`: NAMES: undeclared/illegal [] ; duplicate params [] ; equations/from_contract cover fields: True ; TESTRANGE: corners inside, no kink of the new terms or tilt clip active: True

## Result

$$
R_\phi=w\tau_\phi(\partial_t\phi+G_{lim})+S_mf'-S_m\lambda_cg'U-F_{wet}-\nabla\cdot\big(S_mW^2\nabla\phi+\mathbf F_{ex}\big)=0,\quad \mathbf F_{ex}=\tau_\phi D_e\chi_eG_e\nabla\psi_s,\quad f_{ice}=w\phi,\ f_{gas}=wa_g
$$

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Contract volume excess $f_{ice}+f_{gas}-w=\delta_aw\phi$ | Kept and stated as a known departure, at most $10^{-5}$ in volume fraction. The water it holds is at most $5.3\times10^{-11}\rho_i$ (S5). |
| Dependence of $c_{v,hi}$ on the run-time $W$ and $\xi_g$ | $c_{v,hi}\propto W^3/\xi_g^2$ equals 4.933 at the file's choices $W=\xi_g=h$. If either length is overridden, the file's function c_v_hi gives the new bound. This is stated in the description. |
| Removed helper phi_c | It was used only by the S103 contract, which S120 replaces. No equation used it. |

## Questions

- {'to': 'foreman', 'text': 'The text of S119.Q3 (the cause of the 90-degree contact-line behavior) was not in inputs/; only S103, S107, S120, the brief, parameters.json, the schema and the example were. Hypothesis H3 in the model description therefore records it by reference only. Please supply the S119.Q3 text if it should be written out in full.'}
- {'to': 'foreman', 'text': "I read the 'bounded excess from the a_g floor (at most about 5.3e-11)' as the water held by the excess volume delta_a w phi, relative to rho_i: delta_a rho_vs(T_hi)(1+U_imax)/rho_i = 5.3e-11. The volume-fraction excess itself (f_ice + f_gas - w) is up to delta_a = 1e-5, so ice_fraction + gas_fraction can exceed 1 by 1e-5. Both are stated in the file. Please confirm this is the intended reading."}
- {'to': 'foreman', 'text': 'Finding: the grain-side stiffness ratio tau_phi D_e/W^2 at alpha_c = 1e-4 is 3.7e5 at -80 C (S120.Q4: about 3e5) but 8.2e5 at 0 C, so the worst case is at the warm end. The file states the range 1e5 to 1e6.'}

