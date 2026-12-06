# 20261125-201254_S107_model

Run `20261128-093453_20261125-201254_S107_model` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Resubmit the S106 model.json unchanged. The grader was corrected (commit 0c8eedca), and S106's file now passes all 11 checks. Rebuild it exactly as in S106 from the same inputs, with no change. Keep the fields psi_s, phi, rho_v and T_K (no field named T). The contract temperature is in deg C, with T_off = 273.15 K sourced to S087 via T_hi. Keep the S103 maps with the grain_values for psi_s and phi, and psi_s recovered from the contract ice and gas fractions. No map uses pore_mask where its inverse does not. Keep every function that depends on W, xi_g or ell_s under the name its input derive step gives it. Keep the laws, resolution lengths, bounds and elements_per_length = 1. Mesh: h = 0.15 um (the minimum over the lengths), 600 x 320. Keep the params sourced as in S106 (h_m, u_len, the 30 in g_tl, P_vs with its 1 Pa and 1 K params); rho_vs defined once. Bounds: psi_s and phi in [0,1], rho_v in [0, rho_i]. H_g = 1 in dm_dt and de_dt. T_K test_range T0 +- T_off/5000. Keep all notes: the contract-total gap (delta_w, delta_a); the psi_s snap at t = 0; the left-out xi_g bounds per S087.Q1; H_g = 1 per S091.Q2; h is the minimum over the lengths. No bare 'e', no reserved names. Before returning, check units and that the maps are finite at pore_mask 0, 1e-12, 1e-6 and 1e-3.  Your inputs are in inputs/: goal.md (the goal brief; section 7 defines the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads), model_example.json (a small valid example of the format only: heat conduction in one uniform material, with made-up properties), the chosen approach (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the grain geometry as the aux field pore_mask, the parameters, helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field.  Parameters: a number from parameters.json is a param whose value equals it; a number fixed by a derivation step is a param with its value and "source": "<derive step id>" (that step must be given as input and contain the number); a number from the literature is a param with its value and "source": "<read step id>:<claim id>" of a quote-checked claim whose quote contains that number (a power-of-ten unit conversion is allowed); the run temperature is read with "from": "temp0" (in degrees C); alpha_c and the contact angle theta (in radians) are params with "condition"; a numerical length is a param with "resolution": its derived bounds and its value rule as expressions in the params, its mesh rule (elements across one such length) and the derivation steps they come from. Only integers and simple fractions may appear bare; pi is available by name. Conditions and resolution lengths have no value in the file: the solver sets them for each simulation.  pore_mask is the gridded grain geometry (1 in the pore space, 0 in a grain), sampled at the mesh nodes; how the model uses it is yours. ice_fraction and gas_fraction are the local volume fractions of ice and gas, each between 0 and 1 with ice_fraction + gas_fraction <= 1 (the rest is grain); for a model with sharp interfaces they are 0 or 1. Inside a grain a field may have no meaning and a map may be 0/0 there: give such a field a 'grain_value' (its value where pore_mask = 0), which from_contract uses there and nowhere else; every contract map must give finite values where pore_mask = 0. Temperatures in the solver are in degrees C. Write each conserved quantity's equation per unit volume so that its F1 is the physical flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $T_K$ | field: temperature in kelvin (the contract T is $T_K-T_{off}$, in degrees C) | $\mathrm{K}$ | 200 | introduced |
| $T_{off}$ | Celsius offset 273.15 K, equal to $T_{hi}$ of S087 | $\mathrm{K}$ | 273 | introduced |
| $T_{C,0}$ | run temperature in degrees C, supplied by the solver | $\mathrm{K}$ | -73 | introduced |
| $T_0$ | run temperature in kelvin, $T_{C,0}+T_{off}$; the energy reference | $\mathrm{K}$ | 200 | introduced |
| $h$ | mesh spacing 0.15 um, the minimum over the resolution lengths | $\mathrm{m}$ | 1.5e-07 | introduced |
| $R_{g,min}$ | smallest grain radius (S091), $\kappa_{g,max}=1/R_{g,min}$ | $\mathrm{m}$ | 2.5e-06 | introduced |
| $\partial_x(\rho_vT_K)$ | x component of grad($\rho_v T_K$) (likewise y, z) | $\mathrm{K\,kg\,m^{-4}}$ | 0.001 | introduced |
| $f'(\phi)$ | double-well derivative $2\phi(1-\phi)(1-2\phi)$ | 1 | 0.1 | introduced |
| $g'(\phi)$ | tilt derivative $c_g\phi^2(1-\phi)^2$ | 1 | 1 | introduced |
| $P_1$ | the 1 Pa prefactor of the $P_{vs}$ law | $\mathrm{Pa}$ | 1 | introduced |
| $T_1$ | the 1 K inside the logarithm of the $P_{vs}$ law | $\mathrm{K}$ | 1 | introduced |
| $F_0$ | source part of an equation $F_0-\nabla\cdot F_1=0$ | $\mathrm{varies}$ | 1 | introduced |
| $\mathbf F_1$ | flux part of an equation $F_0-\nabla\cdot F_1=0$ (minus the physical flux, as in the format example) | $\mathrm{varies}$ | 1 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from $-80$ to $0\,^\circ$C with differences of order 1 K (given).
- **A2.** A2: The model is the S078 equation set with the S087 values and functions, the S091 time derivatives with $H_g=1$ (S091.Q2), and the S103 contract.
- **A3.** A3: In the format $F_0-\nabla\cdot F_1=0$, $F_1$ of a conserved quantity is minus its physical flux, with the same sign as $k\nabla T$ in the format example.
- **A4.** A4: Per S087.Q1, the xi_g bounds that only set test-geometry minimums are left out of its resolution bounds: the Yu angle trend, grain curvature and the contact foot.

## Derivation

### S1. Fields, aux and the temperature convention

The work order keeps the fields $\psi_s,\phi,\rho_v,T_K$ of S078. $T_K$ is in kelvin, so that the laws read $T$ in K. The contract temperature is $T_K-T_{off}$, with $T_{off}=273.15$ K sourced to S087's $T_{hi}$ (S103 S1). pore_mask is the only aux field.

$$
u=(\psi_s,\phi,\rho_v,T_K),\quad T_C=T_K-T_{off},\quad T_0=T_{C,0}+T_{off}
$$

*Uses:* given. *Operation:* definition (S078 S12, S103 S1). *Checked by:* `check_names` in `scratch/check.py`: NAMES: undeclared/illegal [] ; reserved [] ; fields ['psi_s', 'phi', 'rho_v', 'T_K']

### S2. Parameters and their sources

Numbers from parameters.json carry their value, and $P_{vs}$ keeps its 1 Pa and 1 K as params $P_1,T_1$. Derived numbers carry source S087, S091 or S103, each a step that contains the number (for example $c_g=30$ is S087 S2, $h=1.5\times10^{-7}$ m is S087 S8, and $p_{fl}=10^{-30}$ is S103 S7). $\alpha_c$ and $\theta$ are conditions, and temp0 is read from the solver.

$$
\rho_{vs}=\frac{m_wP_1}{k_BT_K}\exp\Big(\frac{k_{p0}}{T_K}+k_{p1}+k_{p2}T_K+k_{p3}T_K^2+k_{p4}T_K^3+k_{p5}\ln\frac{T_K}{T_1}\Big)
$$

*Uses:* given. *Operation:* collect the numbers of the input steps. *Checked by:* `check_values` in `scratch/check.py`: VALUES at -40 C: T_0=233.1 K ; m_sh=4.083 ; rho_vs=1.195e-4 kg/m3 ; D_v=1.635e-05 m2/s ; d_0=1.102e-09 m ; C_g=1581 J/(m3 K) ; eps_rho=4.593e-07 ; lam_c=32.08

### S3. Resolution lengths and mesh

$W$, $\xi_g$ and $\ell_s$ are resolution params with elements_per_length = 1. Their bounds come from S087 S13-S15 and S091 S15-S16. Per S087.Q1, the Yu-angle, grain-curvature and contact-foot bounds on $\xi_g$ are left out as test-geometry minimums. The choices are $W=\xi_g=h$ and $\ell_s=\sqrt{hR_{g,min}}$. So $h=\min(\text{choice}/1)=0.15\,\mu$m, which gives 600 x 320 elements.

$$
h\le W\le 0.186\,\mu\mathrm m,\quad h\le\xi_g\le\min\Big(\frac{\epsilon_q\ell_T}{2m_{ra}},\frac{b_{min}}{x_{leak}}\Big),\quad\max(h,\xi_g)\le\ell_s=\sqrt{hR_{g,min}}\le\min(\cdot)
$$

*Uses:* S2, given. *Operation:* evaluate bounds and choices over $T_{C,0}\in\{-80,-40,0\}$, $\theta\in[20^\circ,160^\circ]$, $\alpha_c\in[10^{-4},1]$. *Checked by:* `check_bounds` in `scratch/check.py`: BOUNDS: W 1.5e-07 in [1.5e-07, 1.859e-07] ok ; xi_g 1.5e-07 in [1.5e-07, 1.665e-07] ok ; ell_s 6.124e-07 in [1.5e-07, 6.124e-07] ok over all conditions ; mesh h = 1.5e-07 m -> 600 x 320 elements

### S4. Functions under their derivation names

Each function keeps the name and form of its derive step: $S_m$, $S_m'$, $w$, $a_g$, $|\nabla\psi|_n$, $F_{wet}$, $N$, $G_n$, $\mathbf J$, $k$, $C$, $\lambda_c$, $\tau^{S041}_\phi$, $U$, $\rho_{fl}$, $G_{lim}$, $\bar s$, $Q$ and $\tau_\phi$ (S078, S087), plus $\dot w$, $\dot m$, $\dot C_t$ and $\dot e$ (S091). $\rho_{vs}$ is defined once.

$$
J_i=-\frac{D_v}{T_K}\Big[a_g\partial_i(\rho_vT_K)+(1-a_g)\partial_i\phi\,G_n\Big],\quad\lambda_c=\frac{\sqrt2W}{6d_0},\quad\tau_\phi=\frac{\tau^{S041}_\phi}{Q(\bar s)}
$$

*Uses:* S2, S3. *Operation:* transcription; symbolic comparison with S078 J and S087 $\lambda_c$, $\tau^{S041}_\phi$. *Checked by:* `check_equations` in `scratch/check.py`: EQUATIONS equal S078/S087 forms: J_x True, lam_c True, tau_S041 True

### S5. Storage rates with H_g = 1

Per S091.Q2, $H_g=1$ in $\dot m$ and $\dot e$; this is exact for $\phi\in[0,1]$. I check that the chain-rule forms equal the time derivatives of $m_t$ and $e_t$, including $\partial_t\psi_s\ne0$. I also check the energy-minus-latent identity of S091 S8.

$$
\dot m=\dot w(\rho_i\phi+a_g\rho_v)+w\big(\rho_i\partial_t\phi-(1-\delta_a)\rho_v\partial_t\phi+a_g\partial_t\rho_v\big)=\partial_t m_t
$$

*Uses:* S4. *Operation:* product rule; numerical evaluation at 20 random interior states. *Checked by:* `check_storage` in `scratch/check.py`: STORAGE: max relative residuals over 20 random states: ['0.0e+00', '5.5e-18', '1.2e-16']

### S6. Equations in the form F0 - div F1 = 0

$R_{\psi_s}$ and $R_\phi$ are written as in S078. The water and energy balances are written per unit volume with $F_0=\dot m$ and $F_0=\dot e$. $F_1$ is minus the physical flux ($-S_m\mathbf J$ and $k\nabla T_K-L_{sub}S_m\mathbf J$), the same sign as $k\nabla T$ in the format example. In 1D each $F_0-\partial_xF_1$ equals the S078 residual up to an overall sign.

$$
\dot m-\nabla\cdot(-S_m\mathbf J)=0,\quad\dot e-\nabla\cdot(k\nabla T_K-L_{sub}S_m\mathbf J)=0,\quad w\tau_\phi(\partial_t\phi+G_{lim})+S_mf'-S_m\lambda_cg'U-F_{wet}-\nabla\cdot(S_mW^2\nabla\phi)=0
$$

*Uses:* S4, S5. *Operation:* substitute functions; compare with S078 S3/S12 residuals. *Checked by:* `check_equations` in `scratch/check.py`: EQUATIONS equal S078/S087 forms: rho_v True, T_K True, phi True, psi_s True

### S7. Contract maps and grain values

The S103 maps: $f_i=S_m(\psi_s)\phi_c$, $f_g=S_m(\psi_s)(1-\phi_c)$, $T=T_K-T_{off}$ and $\rho_v=\rho_v$. Back maps: $\psi_s=S_m^{-1}(p_c)$ from the contract ice plus gas fractions, $\phi=f_i/\max(f_i+f_g,p_{fl})$, clamped. Grain values are $\psi_s=\phi=0$. No map uses pore_mask.

$$
\psi_b=\tfrac12(2\min(p_c,\tfrac12))^{1/m}+\tfrac12-\tfrac12(2-2\max(p_c,\tfrac12))^{1/m},\quad p_c=\min(\max(f_i+f_g,0),1)
$$

*Uses:* S1, S4. *Operation:* evaluate maps at pore_mask 0, 1e-12, 1e-6, 1e-3, 0.5, 1 and ice shares 0, 1/2, 1; round trips. *Checked by:* `check_contract` in `scratch/check.py`: CONTRACT: non-finite [] ; max |back(fwd)-id| = 5.11e-15 ; max |fwd(back)-id| = 4.34e-19 ; grain_value vs map at 0: psi_s (0, 0.0), phi (0, 0.0) ; maps using pore_mask: []

### S8. Units

With pint, every function evaluates to its declared units. $F_0$ has the units of $\nabla\cdot F_1$ in each equation: 1, 1, kg m$^{-3}$ s$^{-1}$ and W m$^{-3}$.

$$
[\dot m]=\mathrm{kg\,m^{-3}s^{-1}},\ [\dot e]=\mathrm{W\,m^{-3}},\ [R_\phi]=[R_{\psi_s}]=1
$$

*Uses:* S4, S6. *Operation:* pint evaluation of every term. *Checked by:* `check_units` in `scratch/check.py`: UNITS: functions mismatched [] ; equations: psi_s dimensionless True, phi dimensionless True, rho_v kg/m3/s True, T_K kg/(m s^3) True

### S9. Bounds and test ranges

The bounds are $\psi_s,\phi\in[0,1]$ and $\rho_v\in[0,\rho_i]$. The test ranges are $\psi_s\in[\tfrac35,\tfrac9{10}]$, $\phi\in[\tfrac15,\tfrac45]$, $\rho_v=\rho_{vs}(T_0)(1\pm10^{-3})$ and $T_K=T_0\pm T_{off}/5000$. At all corners, for $T_{C,0}=-80,-40,0$, no clamp, clip or limiter kink is active, and every field lies strictly inside its bounds.

$$
|\lambda_cU|<s_{cap},\quad\rho_v>\epsilon_v\rho_{vs},\quad0<\psi_s,\phi<1,\quad0<\rho_v<\rho_i
$$

*Uses:* S2, S4. *Operation:* evaluate the guards at the test-range corners. *Checked by:* `check_test_ranges` in `scratch/check.py`: TESTRANGE: corners checked over temp0 in -80,-40,0; guards/bounds active: []

## Result

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Contract-total gap | The stored water exceeds the contract total by at most $\delta_w\rho_i+\delta_a\rho_v$ per unit volume, about $10^{-6}$ of the ice mass (S103 S12). It is stated in the model description. |
| $\psi_s$ snap at $t=0$ | The back map gives 0 or 1 for a binary mask, and the first solve replaces it with the elliptic solution. Pore space moves within $\xi_g$, with zero net volume at flat walls (S103 S13). It is stated in the model description. |
| $H_g=1$ outside $\phi\in[0,1]$ | It is exact on physical states. Outside them, the bounds $[0,1]$ on $\phi$ make a trial state a domain error. |
| The $0.747h$ area-fraction lower bound on $\ell_s$ | It is dominated by the mesh rule $\ell_s\ge h$ (S087 S15), so it is not written. |

## Questions

- {'to': 'foreman', 'text': "S106's model.json was not in inputs/; I got only S078, S085, S087, S091, S103, the brief, parameters.json, the schema and the example. So I rebuilt the file from the derivations following the work order. I cannot confirm that it is byte-identical to S106. Please diff it against S106 before grading as 'unchanged'."}
- {'to': 'foreman', 'text': 'The work order says to keep u_len as sourced in S106, but no input defines u_len. I gave h_m directly as 1.5e-7 m (source S087, which contains 1.5e-07) and did not add u_len. If S106 wrote h_m as 90*u_len/600 with u_len = 1e-6 m, please say so and I will restore it.'}
- {'to': 'foreman', 'text': 'jsonschema is not installed in this environment, so the schema check was skipped. Name, unit, equation, contract, bound and test-range checks all passed.'}

