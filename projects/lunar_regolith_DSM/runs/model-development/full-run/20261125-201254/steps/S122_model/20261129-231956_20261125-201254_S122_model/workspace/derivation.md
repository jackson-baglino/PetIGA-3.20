# 20261125-201254_S122_model

Run `20261129-231956_20261125-201254_S122_model` · status **blocked** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Retry of S121 with one change: the inputs now include every derivation the S107 file rests on (S047-S050, S078, S085, S087, S091, S103), plus S107 and S120. S121 failed only on provenance. Params (delta_w, delta_a, a_k, eps_v, c_g, q_2, ...) cited S087, which was not an input. Functions C_v, C_v_t, G_n, J_x/y/z (and others) depend on a resolution length but are not named in an input derivation. Cite each param to the input step that derives it. Name each such function exactly as its input derivation does. Change nothing else from S121. Start from the S107 model.json and apply only the S120 changes: (1) the divergence-form normal-extension flux in F_1 of phi, with its lengths or rates declared with bounds, value rule and mesh rule (4.9), and no relaxation or signed-distance terms; (2) f_ice = w phi unclamped; f_gas = w a_g, stating the water excess of about 5.3e-11 and the volume excess <= delta_a = 1e-5 from the a_g floor; from_contract maps and grain values for every field; (3) keep the a_g floor and every term the energy and Gibbs-Thomson tests use; (4) hypotheses H1 (S120.Q2), H2 (S120.Q3) and H3 (S121.Q1 answer text, in full), all unconfirmed; (5) stiffness ratio tau_phi D_e/W^2, about 1e5 to 1e6, worst at 0 C and alpha_c = 1e-4, as a known numerical property. Consistent units; declare every name.  Your inputs are in inputs/: goal.md (the goal brief; section 7 defines the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads), model_example.json (a small valid example of the format only: heat conduction in one uniform material, with made-up properties), the chosen approach (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the grain geometry as the aux field pore_mask, the parameters, helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field.  Parameters: a number from parameters.json is a param whose value equals it; a number fixed by a derivation step is a param with its value and "source": "<derive step id>" (that step must be given as input and contain the number); a number from the literature is a param with its value and "source": "<read step id>:<claim id>" of a quote-checked claim whose quote contains that number (a power-of-ten unit conversion is allowed); the run temperature is read with "from": "temp0" (in degrees C); alpha_c and the contact angle theta (in radians) are params with "condition"; a numerical length is a param with "resolution": its derived bounds and its value rule as expressions in the params, its mesh rule (elements across one such length) and the derivation steps they come from. Only integers and simple fractions may appear bare; pi is available by name. Conditions and resolution lengths have no value in the file: the solver sets them for each simulation.  pore_mask is the gridded grain geometry (1 in the pore space, 0 in a grain), sampled at the mesh nodes; how the model uses it is yours. ice_fraction and gas_fraction are the local volume fractions of ice and gas, each between 0 and 1 with ice_fraction + gas_fraction <= 1 (the rest is grain); for a model with sharp interfaces they are 0 or 1. Inside a grain a field may have no meaning and a map may be 0/0 there: give such a field a 'grain_value' (its value where pore_mask = 0), which from_contract uses there and nowhere else; every contract map must give finite values where pore_mask = 0. Temperatures in the solver are in degrees C. Write each conserved quantity's equation per unit volume so that its F1 is the physical flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $P_m$ | aux field pore_mask: 1 in pore, 0 in grain | 1 | 1 | introduced |
| $S_m$ | sharpened wall indicator $S_m(\psi_s)$ (S087) | 1 | 1 | introduced |
| $w$ | storage weight $\delta_w+(1-\delta_w)S_m$ | 1 | 1 | introduced |
| $a_g$ | floored, clamped gas factor $\delta_a+(1-\delta_a)\min(\max(1-\phi,0),1)$ | 1 | 0.5 | introduced |
| $\tau_\phi$ | phase-field relaxation time (S087) | $\mathrm{s}$ | 2e+03 | introduced |
| $D_e$ | extension diffusivity $D_v\rho_{vs}/(c_v\rho_i)$ (S120) | $\mathrm{m^{2}\,s^{-1}}$ | 6e-15 | introduced |
| $\tau_e$ | extension time over one wall width, $\xi_g^2/D_e$ (S120) | $\mathrm{s}$ | 5 | introduced |
| $\chi_e$ | grain weight of the extension, $wS_m\min(\max(1-P_m,0),1)$ | 1 | 0.1 | introduced |
| $N_\psi$ | regularized $\|\nabla\psi_s\|^2+\delta_a^2/\ell_s^2$ | $\mathrm{m^{-2}}$ | 6e+11 | introduced |
| $G_e$ | normal projection $\nabla\psi_s\cdot\nabla\phi/N_\psi$ | 1 | 0.1 | introduced |
| $\mathbf F_{ex}$ | normal-extension flux in $F_1$ of the $\phi$ equation (components F_ex_x, F_ex_y, F_ex_z) | $\mathrm{m}$ | 1e-08 | introduced |
| $c_v$ | declared rate factor of the extension (S120), value 2, bounds [1.264, 4.933] | 1 | 2 | introduced |
| $f_{ice}$ | contract ice fraction $w\phi$ | 1 | 0.4 | introduced |
| $f_{gas}$ | contract gas fraction $wa_g$ | 1 | 0.4 | introduced |
| $m_t$ | stored water per unit volume $w(\rho_i\phi+a_g\rho_v)$ | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $w_b$ | storage weight recovered from the contract fractions | 1 | 1 | introduced |
| $\psi_b$ | back map of $\psi_s$ | 1 | 0.97 | introduced |
| $\phi_b$ | back map of $\phi$ | 1 | 0.5 | introduced |
| $R_{st}$ | stiffness ratio $\tau_\phi D_e/W^2$ of the grain-side rows of the $\phi$ equation | 1 | 8e+05 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from $-80$ to $0\,^\circ$C; $\alpha_c\in[10^{-4},1]$ (given).
- **A2.** A2: The base is inputs/S107_model.json, with the S120 changes only. The S121 model file was not among the inputs, so 'change nothing else from S121' is applied as 'change nothing else from S107 beyond the listed items'.
- **A3.** A3: $c_v$ is a dimensionless rate factor, not a length, so it is a value param (2, source S120). Its derived bounds and the fact that it has no mesh rule of its own are written in its description. The extension length $\xi_g$ is already a resolution length.

## Derivation

### S1. Start from S107; cite each param to its deriving input

The only S121 failure was provenance, so each sourced param now points to the input step that fixes its number. The step sources are S087 (the $\delta$ floors, $a_k$, $\epsilon_v$, $c_g$, the $q$ fit, $n_\rho$, $R_{ref}$, $h$, $x_{leak}$), S048 ($\epsilon_\chi$, $R_{min}$, $\epsilon_q$, $J_k$, $b_{min}$, $\chi_c$), S049 ($s_{cap}$, $U_{i,max}$), S085 ($\ell_T$), S091 ($R_{gmin}$, $G_g$, $m_{ra}$, $\ell_{st}$, $\ell_{sl}$), S103 ($T_{off}$, $p_{fl}$) and S120 ($c_v$). Every function that depends on a resolution length keeps the name its input derivation uses.

$$
\text{source}(p)\in\{S048,S049,S085,S087,S091,S103,S120\},\quad \text{value}(p)\in\text{text}(\text{source}(p))
$$

*Uses:* given. *Operation:* search each cited input file for the param's number; compare function names with the input symbol lists. *Checked by:* `check_provenance` in `scratch/check.py`: PROV: params with source failing: [] ; value params without source whose number is not in parameters.json: [] ; functions depending on a resolution length: 35 ; not named in an input derivation: []

### S2. Normal-extension flux in F1 of phi

This is S120 change (1). The flux $\mathbf F_{ex}$ is added next to $S_mW^2\nabla\phi$, and $F_0$ is unchanged, so there is no relaxation or signed-distance term. $\mathbf F_{ex}$ vanishes wherever $P_m=1$. Its length is $\xi_g$ (an existing resolution length, 1 element), and its rate factor is $c_v=2$, inside the derived bounds $[1.264,4.933]$ for every $T$ and $\alpha_c$.

$$
R_\phi=w\tau_\phi(\partial_t\phi+G_{lim})+S_mf'-S_m\lambda_cg'U-F_{wet}-\nabla\cdot\big(S_mW^2\nabla\phi+\tau_\phi D_e\chi_eG_e\nabla\psi_s\big),\ D_e=\frac{D_v\rho_{vs}}{c_v\rho_i},\ \chi_e=wS_m\min(\max(1-P_m,0),1)
$$

*Uses:* S1, given. *Operation:* add $\mathbf F_{ex}$ to $F_1$ of $R_\phi$ (S120 S4). *Checked by:* `check_s120` in `scratch/check.py`: D_e, N_psi, G_e, chi_e, tau_e, F_ex_x/y/z, F0_phi, F1_phi x/y/z equal S120: all True ; psi_s, rho_v, T_K equations unchanged from S107: True ; F_ex_x at pore_mask = 1 -> 0 ; F0 of phi identical to S107: True ; CV: bounds [1.264, 4.933], c_v = 2 inside: True

### S3. Contract fractions and stated excesses

This is S120 change (2): $f_{ice}=w\phi$ (unclamped) and $f_{gas}=wa_g$, with the $a_g$ floor kept. The contract water equals $m_t$ identically. The volume excess is $\delta_aw\phi\le\delta_a$, and the vapor water carried by the floored gas under ice is $\delta_a\rho_{vs}(T_{hi})/\rho_i=5.3\times10^{-11}$ of the ice water.

$$
m_t-(\rho_if_{ice}+\rho_vf_{gas})=0,\quad f_{ice}+f_{gas}-w=\delta_aw\phi\le\delta_a,\quad \frac{\delta_a\rho_{vs}(T_{hi})}{\rho_i}=5.3\times10^{-11}
$$

*Uses:* S1, given. *Operation:* substitute $f_{ice}$, $f_{gas}$ into $\rho_if_{ice}+\rho_vf_{gas}$; evaluate excesses. *Checked by:* `check_contract` in `scratch/check.py`: m_t - (rho_i f_ice + rho_v f_gas) = 0 ; to_contract minus f_ice, f_gas = 0 ; max (f_ice+f_gas-1) = 9.771e-06 (<= delta_a) ; EXCESS (check_numbers): 5.28e-11

### S4. Back maps and grain values for every field

Each field gets a from_contract map (S120 S14) and a grain value: $\psi_s=0$, $\phi=0$, and $\rho_v$ and $T_K$ equal their contract values. The round trip is exact to round-off, and the maps are finite at grain nodes.

$$
w_b=\min(\max(f_{ice}+f_{gas}-\delta_af_{ice},\delta_w),1),\ \psi_b=S_m^{-1}\Big(\frac{w_b-\delta_w}{1-\delta_w}\Big),\ \phi_b=\min\Big(\max\Big(\frac{f_{ice}}{w_b},0\Big),1\Big)
$$

*Uses:* S3. *Operation:* invert S3 for $w$, $\psi_s$, $\phi$ with guards. *Checked by:* `check_contract` in `scratch/check.py`: round trip max |S_m(psi_b)-S_m(psi)| = 2.8e-15, max |phi_b - phi| = 2.2e-16 ; harness (0,0) -> psi_s 0, phi 0 ; (1,0) -> 0.964685, 1.0

### S5. Stiffness ratio as a known numerical property

At $W=\xi_g$, $R_{st}=\tau_\phi D_e/W^2=\tau_\phi/\tau_e$. With $Q=1$, it is $3.7\times10^5$ at $-80\,^\circ$C, $5.7\times10^5$ at $-40\,^\circ$C and $8.2\times10^5$ at $0\,^\circ$C for $\alpha_c=10^{-4}$. It is worst at $0\,^\circ$C and falls tenfold per decade of $\alpha_c$. This value is recorded in the model description.

$$
R_{st}=\frac{\tau_\phi D_e}{W^2}\in[3.7\times10^5,8.2\times10^5]\ \text{at}\ \alpha_c=10^{-4}
$$

*Uses:* S2. *Operation:* evaluate $\tau_\phi D_e/W^2$ on a grid of $T$ and $\alpha_c$. *Checked by:* `check_numbers` in `scratch/check.py`: STIFF: worst 8.17e+05 at (T C, alpha_c) = (0, 0.0001); (-80 C, 1e-4) 3.67e+05; (0 C, 1) 1.26e+02

### S6. Units, names, format and diff against S107

Every term of every $F_0$ and $F_1$ has consistent units, every name is declared, and the file follows the schema's structure (checked by hand, because jsonschema is not installed). The only differences from S107 are $c_v$, the eight S120 functions, $f_{ice}$ and $f_{gas}$, and the removal of the now unused $\phi_c$.

$$
[F_0^{(k)}]=[\nabla\cdot F_1^{(k)}]\ \forall k\in\{\psi_s,\phi,\rho_v,T_K\}
$$

*Uses:* S2, S3, S4. *Operation:* pint dimension propagation; name scan; key-by-key diff. *Checked by:* `check_units` in `scratch/check.py`: UNITS: all four equations consistent; problems: [] ; NAMES: undeclared []; SCHEMA (manual): problems: [] ; DIFF: params added ['c_v'], functions added [D_e, tau_e, chi_e, N_psi, G_e, F_ex_x/y/z], removed ['phi_c'], changed ['f_ice','f_gas']

## Result

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Contract volume excess | Kept and stated in the file: $f_{ice}+f_{gas}-w=\delta_aw\phi\le10^{-5}$ (largest found: $9.8\times10^{-6}$). |
| Vapor water in the floored gas under ice | Kept and stated: at most $\delta_a\rho_{vs}(T_{hi})/\rho_i=5.3\times10^{-11}$ of the ice water. The contract water still equals $m_t$ exactly. |

## Questions

- {'to': 'foreman', 'text': "Hypothesis H3 is required as 'the S121.Q1 answer text, in full', but neither the S121 answer nor its Q1 answer is in inputs/ (I searched every input file for 'S121'). I will not paraphrase or invent it. model.json is otherwise complete and passes every check. Its description holds H1 (S120.Q2) and H2 (S120.Q3) verbatim, and H3 is marked 'TEXT NOT AVAILABLE ... to be inserted in full'. Please pass the S121.Q1 answer text (or the S121 answer) as an input so it can be inserted verbatim."}
- {'to': 'foreman', 'text': 'The S121 model file was not an input either, so I started from S107 and applied only the S120 changes. One thing was removed: the unused phi_c (f_ice is now unclamped). Please confirm that S121 differed from S107 only in these items.'}
- {'to': 'foreman', 'text': "I declared c_v (the S120 rate factor, a dimensionless number) as a value param (2, source S120), with its bounds [1.264, 4.933] and value rule in the description, not as a 'resolution' param, because the schema's resolution entry is a length with a mesh rule. Acceptable? Note also that the S120 name c_v differs only in case from the existing heat-capacity function C_v."}
- {'to': 'foreman', 'text': 'S120.Q4 put the worst stiffness at -80 C (about 3e5). My recomputation gives a worst value of 8.2e5 at 0 C with alpha_c = 1e-4, as the work order says. The file uses the recomputed values.'}

