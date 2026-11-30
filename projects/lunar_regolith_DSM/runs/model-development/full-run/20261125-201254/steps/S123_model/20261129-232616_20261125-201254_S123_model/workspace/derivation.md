# 20261125-201254_S123_model

Run `20261129-232616_20261125-201254_S123_model` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Retry of S122 with two changes, both from the answered questions S122.Q1-Q4. Keep everything else in the S122 file the same: base S107 plus only the S120 changes, phi_c removed, f_ice = w phi unclamped, f_gas = w a_g, a_g floor unchanged, recomputed stiffness values. (1) Insert hypothesis H3 in the description exactly as written here, marked unconfirmed: "The 90-degree contact-line overshoot was traced to the jump left by phi = 0 at grain points inside the degenerate band. At 90 degrees the S107 equations have no deep-grain drift (S6), and the continuum maximum principle holds. The 2D case was not run. The cause stays unconfirmed until RP_CA_90 is rerun on code generated from the revised model." (2) Rename the dimensionless rate factor c_v to c_ext. Declare it as a value param with source S120, and put its bounds [1.264, 4.933] and its value rule in the description, noting that it is S120's c_v. Also state: the water excess of about 5.3e-11 and the volume excess of at most delta_a = 1e-5 from the a_g floor, as known bounded departures; and the stiffness ratio tau_phi D_e/W^2, about 1e5 to 1e6, worst at 8.2e5 at 0 C with alpha_c = 1e-4, as a known numerical property. Keep H1 and H2 as in S122. Cite each param to the input step that derives it, and name each function that depends on a resolution length exactly as its input derivation does. Units must be consistent, and every name must be declared.  Your inputs are in inputs/: goal.md (the goal brief; section 7 defines the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads), model_example.json (a small valid example of the format only: heat conduction in one uniform material, with made-up properties), the chosen approach (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the grain geometry as the aux field pore_mask, the parameters, helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field.  Parameters: a number from parameters.json is a param whose value equals it; a number fixed by a derivation step is a param with its value and "source": "<derive step id>" (that step must be given as input and contain the number); a number from the literature is a param with its value and "source": "<read step id>:<claim id>" of a quote-checked claim whose quote contains that number (a power-of-ten unit conversion is allowed); the run temperature is read with "from": "temp0" (in degrees C); alpha_c and the contact angle theta (in radians) are params with "condition"; a numerical length is a param with "resolution": its derived bounds and its value rule as expressions in the params, its mesh rule (elements across one such length) and the derivation steps they come from. Only integers and simple fractions may appear bare; pi is available by name. Conditions and resolution lengths have no value in the file: the solver sets them for each simulation.  pore_mask is the gridded grain geometry (1 in the pore space, 0 in a grain), sampled at the mesh nodes; how the model uses it is yours. ice_fraction and gas_fraction are the local volume fractions of ice and gas, each between 0 and 1 with ice_fraction + gas_fraction <= 1 (the rest is grain); for a model with sharp interfaces they are 0 or 1. Inside a grain a field may have no meaning and a map may be 0/0 there: give such a field a 'grain_value' (its value where pore_mask = 0), which from_contract uses there and nowhere else; every contract map must give finite values where pore_mask = 0. Temperatures in the solver are in degrees C. Write each conserved quantity's equation per unit volume so that its F1 is the physical flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $c_{ext}$ | dimensionless rate factor of the grain-side extension (S120's $c_v$); $D_e=D_v\rho_{vs}/(c_{ext}\rho_i)$; bounds $[1.264,4.933]$, value 2 (S120 S10-S12) | 1 | 2 | introduced |
| $D_e$ | extension diffusivity $D_v\rho_{vs}/(c_{ext}\rho_i)$ (S120 S4) | $\mathrm{m^{2}\,s^{-1}}$ | 6e-15 | introduced |
| $\chi_e$ | grain weight of the extension $wS_m\min(\max(1-P_m,0),1)$ (S120 S3) | 1 | 0.1 | introduced |
| $N_\psi$ | regularized $\|\nabla\psi_s\|^2+\delta_a^2/\ell_s^2$ (S120 S2) | $\mathrm{m^{-2}}$ | 6e+11 | introduced |
| $G_e$ | normal projection $\nabla\psi_s\cdot\nabla\phi/N_\psi$ (S120 S2) | 1 | 0.1 | introduced |
| $F_{ex,i}$ | component $i$ of the extension flux $\tau_\phi D_e\chi_eG_e\partial_i\psi_s$ in $F_1$ of the $\phi$ equation; the model file declares F_ex_x, F_ex_y, F_ex_z | $\mathrm{m}$ | 1e-08 | introduced |
| $f_{ice}$ | contract ice fraction $w\phi$, unclamped $\phi$ | 1 | 0.4 | introduced |
| $f_{gas}$ | contract gas fraction $wa_g$ | 1 | 0.4 | introduced |
| $w_b$ | storage weight recovered from the contract fractions, $\min(\max(f_{ice}+f_{gas}-\delta_af_{ice},\delta_w),1)$; inlined in from_contract | 1 | 1 | introduced |
| $\mathcal R_{st}$ | stiffness ratio $\tau_\phi D_e/W^2$ of the grain-side rows of the $\phi$ equation | 1 | 8e+05 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; the temperature range and conditions of the brief (given).
- **A2.** A2: Because S122's file was not in inputs/, I take it to be what the work order says it is: S107 plus only the S120 changes, with $\phi_c$ removed, $f_{ice}=w\phi$, $f_{gas}=wa_g$ and the $a_g$ floor unchanged.

## Derivation

### S1. Base file: S107 plus the S120 changes

The S122 file is not in inputs/, so I rebuilt it as the work order describes it. I started from S107_model.json and applied only the S120 changes: I removed $\phi_c$ (and $dm_c$, which is now identically 0), and I left the $a_g$ floor, all other functions, the $\psi_s$, $\rho_v$ and $T_K$ equations, the resolution lengths and the test ranges unchanged.

$$
\text{model}=\text{S107}-\{\phi_c,dm_c,p_{fl}\}+\{c_{ext},D_e,\chi_e,N_\psi,G_e,F_{ex,x},F_{ex,y},F_{ex,z}\}
$$

*Uses:* given, A2. *Operation:* transcription of S107; diff against S107. *Checked by:* `check_equations` in `scratch/check.py`: DIFF vs S107: functions changed ['f_gas', 'f_ice'] removed ['dm_c', 'phi_c'] added ['D_e', 'F_ex_x', 'F_ex_y', 'F_ex_z', 'G_e', 'N_psi', 'chi_e'] ; params changed [] removed ['p_fl'] added ['c_ext']; psi_s, rho_v, T_K unchanged from S107: True

### S2. Rate factor renamed c_ext

S120's $c_v$ is renamed $c_{ext}$. It is a value param equal to 2 with source S120, which contains that number. Its bounds and value rule from S120 S10-S12 are written in the description and the param's description.

$$
\frac{k_n}{\epsilon_n}=1.264\le c_{ext}=2\le\frac{\epsilon_ea_e(1-\rho_{vs}(T_{hi})/\rho_i)W^3}{Q_{max}\xi_g^2d_0(T_{lo})}=4.933
$$

*Uses:* given. *Operation:* rename $c_v\to c_{ext}$; value from S120 S12. *Checked by:* `check_numbers` in `scratch/check.py`: NAMES: c_ext 2.0 S120 ; c_v present: False ; S120 result contains 'c_v - 2': True ; NUMBERS: c_ext = 2 inside [1.264, 4.933]: True

### S3. Phase-field equation with the extension flux

$F_0$ of the $\phi$ equation is identical to S107. $F_1$ gains the S120 extension flux. The new functions keep their S120 names, including $N_\psi$, which depends on the resolution length $\ell_s$.

$$
F_1^{\phi}=S_mW^2\nabla\phi+\tau_\phi D_e\chi_e\frac{\nabla\psi_s\cdot\nabla\phi}{N_\psi}\nabla\psi_s,\quad D_e=\frac{D_v\rho_{vs}}{c_{ext}\rho_i}
$$

*Uses:* S2. *Operation:* substitution of the S120 S2-S4 definitions into $F_1$. *Checked by:* `check_equations` in `scratch/check.py`: EQUATIONS vs S120: D_e True, chi_e True, N_psi True, G_e True, F_ex_x True ; phi F0 equal: True (identical to S107: True) ; phi F1 = S W^2 grad phi + F_ex: True

### S4. Units of every function and equation

Using pint, every function evaluates to its declared units. In each equation, $F_0$ has the units of $\nabla\cdot F_1$. $\mathbf F_{ex}$ is in m, the same as $S_mW^2\nabla\phi$.

$$
[\tau_\phi D_e\chi_eG_e\nabla\psi_s]=\mathrm{s\cdot m^2s^{-1}\cdot m^{-1}}=\mathrm m=[S_mW^2\nabla\phi]
$$

*Uses:* S3. *Operation:* pint evaluation of every term. *Checked by:* `check_units` in `scratch/check.py`: UNITS: functions mismatched [] ; psi_s, phi dimensionless; rho_v kg/m3/s; T_K kg/(m s^3); all div F1 same: True ; F_ex_x [meter], S W^2 grad phi [meter], same: True

### S5. Contract maps and back maps of S120

The forward maps are $f_{ice}=w\phi$ and $f_{gas}=wa_g$, written out in fields and params. The back maps are those of S120 S14, with $w_b$ inlined. The contract water equals $m_t$ to round-off. The volume excess is at most $\delta_a$. At grain nodes the maps are finite and match grain_value 0.

$$
m_t-(\rho_if_{ice}+\rho_vf_{gas})=0,\quad f_{ice}+f_{gas}-w=\delta_aw\phi\le\delta_a
$$

*Uses:* S1. *Operation:* evaluate maps on a 41 x 21 grid of $(\psi_s,\phi)$ and at harness inputs; round trip. *Checked by:* `check_contract` in `scratch/check.py`: CONTRACT: max rel |m_t - (rho_i f_ice + rho_v f_gas)| = 3.8e-16 ; max (f_ice+f_gas-w) = 1.000e-05 ; max round-trip error = 3.3e-16 ; harness (0,*)->(0,0), (1,0.5)->(0.970199,0.500003) ; non-finite []

### S6. Numbers stated in the description

The water excess under ice comes from the floor $a_g=\delta_a$: relative to the ice mass it is $\delta_a\rho_{vs}(T_{hi})/\rho_i$. The stiffness ratio is evaluated at $U=0$ with $W=\xi_g=h_m$. Its worst case matches the stated 8.2e5. It scales as $1/\alpha_c$, so the stated range 1e5 to 1e6 holds at $\alpha_c=10^{-4}$, and the description says so.

$$
\frac{\delta_a\rho_{vs}(T_{hi})}{\rho_i}=5.3\times10^{-11},\qquad \max\frac{\tau_\phi D_e}{W^2}=8.2\times10^{5}\ (0\,^\circ\mathrm C,\ \alpha_c=10^{-4})
$$

*Uses:* S3, S5. *Operation:* numerical evaluation on $T\in\{-80,-40,0\}$ C, $\alpha_c\in\{10^{-4},10^{-3},1\}$. *Checked by:* `check_numbers` in `scratch/check.py`: NUMBERS: water excess = 5.277e-11 ; tau_phi D_e/W^2: (-80,1e-4) 3.67e+05 ... (0,1e-4) 8.17e+05, (0,1e-3) 8.18e+04, (-80,1) 6.79e+01 ; worst 8.17e+05 at (0.0, 0.0001)

### S7. Description with H1, H2, H3 and declared names

H3 is inserted verbatim and marked unconfirmed. H1 and H2 are reconstructed from S120's two hypothesis questions (see questions). Every name in every expression is declared, the only bare numbers are small integers, and the test-range corners hit no kink.

$$
\text{undeclared}=\varnothing
$$

*Uses:* S2, S5, S6. *Operation:* string and name checks of model.json. *Checked by:* `check_description` in `scratch/check.py`: DESCRIPTION: H3 verbatim: True ; H1: True ; H2: True ; mentions ...: True ; NAMES: undeclared [] ; bare numbers ['0','1','2','3','4','6','8'] ; TESTRANGE: kinks hit at corners: []

## Result

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Unused param p_fl | S107's floor $p_{fl}$ served only the old back map of $\phi$. The S120 back maps divide by $w_b\ge\delta_w$, so I removed $p_{fl}$. |
| Function tau_e | $\tau_e=\xi_g^2/D_e$ enters no equation. It is given only in the description. |

## Questions

- {'to': 'foreman', 'text': "The S122 model file was not in inputs/; I had only S107_model.json and S120's answer. I rebuilt S122 as the work order describes it and could not diff it against the real file. In particular, I could not copy H1 and H2 'as in S122'. I wrote them from S120's two hypothesis questions: H1 is grain-side fill starvation when ice touches a grain at t = 0, and H2 is that item 12.3 is caused by the conversion gas layer plus the psi_s snap. Please compare them with S122's H1 and H2 and replace the text if it differs."}
- {'to': 'foreman', 'text': 'I removed p_fl because the S120 back maps no longer use it. If S122 kept it, it can go back without any effect.'}
- {'to': 'foreman', 'text': "The stiffness ratio tau_phi D_e/W^2 scales as 1/alpha_c. It is 3.7e5 to 8.2e5 at alpha_c = 1e-4, 4e4 to 8e4 at 1e-3, and 70 to 130 at 1. The description states the '1e5 to 1e6' range with that qualifier."}
- {'to': 'foreman', 'text': 'jsonschema is not installed, so the schema check was not run. The name, unit, equation, contract and test-range checks pass.'}

