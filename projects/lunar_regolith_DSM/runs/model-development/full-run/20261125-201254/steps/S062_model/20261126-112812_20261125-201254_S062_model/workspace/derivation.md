# 20261125-201254_S062_model

Run `20261126-112812_20261125-201254_S062_model` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Write model.json from the passing derive steps S038-S050 and the passing claims of S052, S053, S055, S060 and S061. First read model_format.schema.json and model_example.json, and match their keys, nesting and types exactly; numbers are JSON numbers. Check the file against them before returning. Apply: (1) rho_vs from Murphy eq. 7, with b0-b3 cited to the S061 claims. (2) D_v anchored on fourteau_2021_70f7-c002/-c003, with A4 (1 atm, from parameters.json). Cite the exponent to the S060 claim and 273.15 K to massman_1998_f7c2-c011. The 1.8% Massman difference is a known limit. Do not use D_M, and cite no claim that failed its quote check. (3) The initial ice map as answered in S057.Q4, with its mass-error bound and its scaling with xi_g and ell_s. (4) r_phi is the ice growth rate; state where it equals the unlimited rate. (5) eps_grad value rule with a basis; its missing lower bound is a known limit. (6) Anti-trapping loss bounded by pi/2. (7) Each resolution length (W, xi_g, ell_s, psi width) with bounds, value rule and mesh rule, including tightening xi_g for thin initial ice and the heat tests' gas-layer or mesh need. (8) The energy condition at a held-vapor boundary; the treatment and error of the 0/1 pore_mask staircase. (9) F1 is the physical flux. Rename phi_t to phidot. Floors have the units of what they regularize. Bound T by the parameters.json range plus ~1 K. Check each term's units; S057 suspects: beta_sub, r_phi clip, q_phi and A_psi floors, ell_s bound.  Your inputs are in inputs/: goal.md (the goal brief; section 7 defines the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads), model_example.json (a small valid example of the format only: heat conduction in one uniform material, with made-up properties), the chosen approach (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the grain geometry as the aux field pore_mask, the parameters, helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field.  Parameters: a number from parameters.json is a param whose value equals it; a number from the literature is a param with its value and "source": "<read step id>:<claim id>" of a quote-checked claim whose quote contains that number (a power-of-ten unit conversion is allowed); the run temperature is read with "from": "temp0" (in degrees C); alpha_c and the contact angle theta (in radians) are params with "condition"; a numerical length is a param with "resolution": its derived bounds and its value rule as expressions in the params, its mesh rule (elements across one such length) and the derivation steps they come from. Only integers and simple fractions may appear bare; pi is available by name. Conditions and resolution lengths have no value in the file: the solver sets them for each simulation.  pore_mask is the gridded grain geometry (1 in the pore space, 0 in a grain), sampled at the mesh nodes; how the model uses it is yours. ice_fraction and gas_fraction are the local volume fractions of ice and gas, each between 0 and 1 with ice_fraction + gas_fraction <= 1 (the rest is grain); for a model with sharp interfaces they are 0 or 1. Inside a grain a field may have no meaning and a map may be 0/0 there: give such a field a 'grain_value' (its value where pore_mask = 0), which from_contract uses there and nowhere else; every contract map must give finite values where pore_mask = 0. Temperatures in the solver are in degrees C. Write each conserved quantity's equation per unit volume so that its F1 is the physical flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $\dot\phi$ | field carrying the time derivative of phi (renamed from phi_t of S039-S050, because phi_t is the format's name for d(phi)/dt) | $\mathrm{s^{-1}}$ | 1e-06 | introduced |
| $\psi_s$ | smoothed pore indicator field, solution of psi_s - div(ell_s^2 grad psi_s) = pore_mask | 1 | 0.8 | introduced |
| $P_m$ | aux field pore_mask (1 pore, 0 grain) | 1 | 1 | introduced |
| $S_m(\psi_s)$ | clamped sharpening 1/2(2 min(max(psi_s,0),1/2))^m - 1/2(2 - 2 max(min(psi_s,1),1/2))^m + 1/2 with m = ell_s/xi_g | 1 | 0.5 | introduced |
| $\psi$ | sharpened wall indicator S_m(psi_s) | 1 | 1 | introduced |
| $m$ | sharpening exponent ell_s/xi_g | 1 | 5.46 | introduced |
| $w$ | storage weight and pore fraction delta_w + (1 - delta_w) psi | 1 | 1 | introduced |
| $f_i$ | contract ice volume fraction w phi | 1 | 0.4 | introduced |
| $f_g$ | contract gas volume fraction w(1 - phi) | 1 | 0.3 | introduced |
| $T_K$ | absolute temperature T + T_{0C} (solver T is in degrees C) | $\mathrm{K}$ | 200 | introduced |
| $T_{0C}$ | 273.15 K, 0 degrees C in kelvin (massman_1998_f7c2-c011) | $\mathrm{K}$ | 273 | introduced |
| $T_0$ | energy reference, the run temperature temp0 | $\mathrm{K}$ | 200 | introduced |
| $T_{lo}$ | lowest run temperature, -80 C (parameters.json) | $\mathrm{K}$ | -80 | introduced |
| $T_{hi}$ | highest run temperature, 0 C (parameters.json) | $\mathrm{K}$ | 0 | introduced |
| $\Delta T_m$ | 1 K margin of the T bounds | $\mathrm{K}$ | 1 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density over flat ice, Murphy-Koop Eq. (7) with the ideal gas law | $\mathrm{kg\,m^{-3}}$ | 6.1e-07 | introduced |
| $b_0$ | Murphy-Koop Eq. (7) constant 9.550426 (S061 c001) | 1 | 9.55 | introduced |
| $b_1$ | Murphy-Koop coefficient -5723.265 K | $\mathrm{K}$ | -5.72e+03 | introduced |
| $b_2$ | Murphy-Koop coefficient 3.53068 of ln(T/K) | 1 | 3.53 | introduced |
| $b_3$ | Murphy-Koop coefficient -0.00728332 K^-1 | $\mathrm{K^{-1}}$ | -0.00728 | introduced |
| $p_{unit}$ | 1 Pa, unit of Eq. (7) | $\mathrm{Pa}$ | 1 | introduced |
| $T_{unit}$ | 1 K, unit inside the logarithm of Eq. (7) | $\mathrm{K}$ | 1 | introduced |
| $D_v(T)$ | vapor diffusivity in air, Fourteau anchor with Massman exponent | $\mathrm{m^{2}\,s^{-1}}$ | 1.18e-05 | introduced |
| $D_F$ | Fourteau et al. 2021 diffusivity 2e-5 m^2/s (fourteau_2021_70f7-c002) | $\mathrm{m^{2}\,s^{-1}}$ | 2e-05 | introduced |
| $T_F$ | 258 K, temperature of the D_F anchor (fourteau_2021_70f7-c003) | $\mathrm{K}$ | 258 | introduced |
| $p_F$ | pressure of the D_F anchor, assumed 1 atm (A4) | $\mathrm{Pa}$ | 1.01e+05 | introduced |
| $n_D$ | Massman exponent 1.81 (S060 massman_1998_f7c2-c005) | 1 | 1.81 | introduced |
| $\tau_\phi(T,\rho_v)$ | relaxation time tau41/Q(s_bar) (S050 S2) | $\mathrm{s}$ | 2.4e+05 | introduced |
| $\lambda_c$ | coupling sqrt2 W/(6 d_0) | 1 | 29 | introduced |
| $U$ | supersaturation rho_v/rho_vs - 1 | 1 | 0.005 | introduced |
| $r_\phi$ | ice growth rate seen by the relaxation term, phidot + max(0, eps_v rho_vs/max(rho_v, rho_fl) - 1) max(phidot, 0); equals phidot where rho_v >= eps_v rho_vs or phidot <= 0 | $\mathrm{s^{-1}}$ | 1e-06 | introduced |
| $\rho_{fl}$ | floor of rho_v in the limiter, eps_fl eps_v rho_vs | $\mathrm{kg\,m^{-3}}$ | 6e-16 | introduced |
| $\epsilon_v$ | limiter threshold 1e-3 (S039) | 1 | 0.001 | introduced |
| $\epsilon_{fl}$ | relative floor of rho_v in the limiter, 1e-6 | 1 | 1e-06 | introduced |
| $\sigma_v$ | vapor-availability factor max(0, min(1, rho_v/(eps_v rho_vs))) | 1 | 1 | introduced |
| $A_\psi$ | regularized \|grad psi\|: sqrt(\|grad psi\|^2 + eps_psi^2) - eps_psi | $\mathrm{m^{-1}}$ | 4e+06 | introduced |
| $\epsilon_\psi$ | floor of \|grad psi\|, e_psi/(2 xi_g) | $\mathrm{m^{-1}}$ | 4.2 | introduced |
| $e_\psi$ | relative floor of \|grad psi\|, 1e-6 | 1 | 1e-06 | introduced |
| $q_\phi$ | regularized \|grad phi\| sqrt(\|grad phi\|^2 + eps_phi^2) in the anti-trapping normal | $\mathrm{m^{-1}}$ | 2e+06 | introduced |
| $\epsilon_\phi$ | floor of \|grad phi\|, e_phi sqrt2/(4W) | $\mathrm{m^{-1}}$ | 2.14e+03 | introduced |
| $e_\phi$ | relative floor of \|grad phi\|, 1e-3 | 1 | 0.001 | introduced |
| $\hat\epsilon$ | eps_phi W = e_phi/(2 sqrt2) | 1 | 0.00035 | introduced |
| $p$ | \|d phi/d eta\| of the equilibrium profile, sqrt2 phi(1-phi) | 1 | 0.3 | introduced |
| $\mathcal L$ | fraction of the integrated anti-trapping current removed by the floor | 1 | 0.0005 | introduced |
| $\mathcal L_\psi$ | integrated wetting drive removed by the A_psi floor (per unit integral of \|grad psi\|) | 1 | 1.4e-05 | introduced |
| $g$ | \|grad psi\| of the flat-wall profile, e^{-\|d\|/xi_g}/(2 xi_g) | $\mathrm{m^{-1}}$ | 4e+06 | introduced |
| $a_{at}$ | anti-trapping coefficient 1/sqrt2 | 1 | 0.707 | introduced |
| $\mathbf J$ | water flux per unit gas-weighted area; physical water flux psi J | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $C$ | volumetric heat capacity w phi rho_i c_i + w(1-phi) C_g + (1-w) rho_r c_r | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1e+06 | introduced |
| $k$ | conductivity w phi k_i + w(1-phi) k_a + (1-w) k_r | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.2 | introduced |
| $\mathbf F_E$ | physical energy flux -k grad T + L_sub psi J | $\mathrm{W\,m^{-2}}$ | 1 | introduced |
| $\boldsymbol\nu$ | outward unit normal of the domain boundary | 1 | 1 | introduced |
| $h$ | mesh spacing of the value rule, 0.16518 um (S048 S12) | $\mathrm{m}$ | 1.65e-07 | introduced |
| $n_\psi$ | 0.015-0.985 width of psi in units of xi_g, 7.0131 | 1 | 7.01 | introduced |
| $\ell_T$ | thinnest gas layer carrying a test's heat or vapor flux | $\mathrm{m}$ | 2.5e-05 | introduced |
| $R_{min}$ | smallest ice radius of curvature | $\mathrm{m}$ | 2.5e-06 | introduced |
| $U_{i,max}$ | largest interface supersaturation | 1 | 0.008 | introduced |
| $s_{cap}$ | tilt clip 0.5 | 1 | 0.5 | introduced |
| $G_g$ | Gibbs-Thomson temperature-offset coefficient 3.361208 (S042) | 1 | 3.36 | introduced |
| $J_k$ | ln(k_i/k_a)/sqrt2 (S042) | 1 | 3.35 | introduced |
| $m_{ra}$ | grain-air resistance coefficient 3.7532 (S043) | 1 | 3.75 | introduced |
| $x_{leak}$ | leak root 17.486 (S049 S9) | 1 | 17.5 | introduced |
| $b_{min}$ | thinnest grain or neck | $\mathrm{m}$ | 5e-06 | introduced |
| $\ell_c$ | smallest ice-grain contact length | $\mathrm{m}$ | 7e-06 | introduced |
| $\chi_c$ | ice curvature at a contact line | $\mathrm{m^{-1}}$ | 2e+05 | introduced |
| $c_{ang}$ | angle-error coefficient 0.2235172 (S048 S7) | 1 | 0.224 | introduced |
| $C_Y$ | Yu-trend coefficient 0.5848 (S048 S8) | 1 | 0.585 | introduced |
| $\kappa_{g,max}$ | largest grain-surface curvature | $\mathrm{m^{-1}}$ | 4e+05 | introduced |
| $\epsilon_\chi$ | allowed (W chi)^2 | 1 | 0.04 | introduced |
| $\epsilon_q$ | allowed flux error | 1 | 0.05 | introduced |
| $\epsilon_c$ | allowed contact-length error | 1 | 0.1 | introduced |
| $\epsilon_\theta$ | allowed angle error, 2 degrees | 1 | 0.0349 | introduced |
| $\epsilon_\kappa$ | allowed xi_g kappa_g | 1 | 0.05 | introduced |
| $\epsilon_m$ | allowed relative error of the initial ice mass | 1 | 0.05 | introduced |
| $\delta_{ice}$ | thinnest initial ice on grains, V_ice/A_ri | $\mathrm{m}$ | 5e-06 | introduced |
| $\phi_\epsilon$ | top clip of the initial phase field, 1e-6 | 1 | 1e-06 | introduced |
| $\Delta\mathcal M_i$ | error of the initial ice mass of the map | $\mathrm{kg}$ | 1e-15 | introduced |
| $\mathcal M_i$ | initial ice mass | $\mathrm{kg}$ | 1e-13 | introduced |
| $A_{ri}$ | ice-grain contact area | $\mathrm{m^{2}}$ | 1e-10 | introduced |
| $d$ | signed distance from a grain wall, positive into the pore | $\mathrm{m}$ | 1e-07 | introduced |
| $\theta_{st}$ | wall tilt from the 0/1 mask staircase | 1 | 0.2 | introduced |
| $h_{vox}$ | step of the mask staircase | $\mathrm{m}$ | 1.65e-07 | introduced |
| $\chi_{ph}$ | phantom curvature d_n ln psi near a grain | $\mathrm{m^{-1}}$ | 100 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at $p_{gas}=101325$ Pa; $T$ from $-80$ to $0\,^\circ$C with differences of order 1 K; $\alpha_c\in[10^{-4},1]$; $\theta\in[20^\circ,160^\circ]$ (task.json, parameters.json).
- **A2.** A2: The S050 equation set, with the S041 coefficients, the S042/S043 interpolations, the S046 wetting term and the S049 changes, is the model to be written; S048/S049 give the bounds and value rules.
- **A3.** A3: Vapor and air are ideal gases, so $\rho_{vs}=m_wp_{ice}/(k_BT_K)$ (S038).
- **A4.** A4: Fourteau's $D_F=2\times10^{-5}$ m$^2$/s holds at their simulation temperature of 258 K and at 1 atm. No pressure is stated (fourteau_2021_70f7-c004), so $p_F=101325$ Pa is taken from parameters.json.
- **A5.** A5: The gridded initial state gives $f_i$ per total volume with $f_i+f_g$ equal to the pore fraction at the nodes. The model's ice share is then $f_i/(f_i+f_g)$.
- **A6.** A6: Tolerances and geometry descriptors of the bounds are those of S048/S049 A5 ($\epsilon_q=0.05$, $\epsilon_\chi=0.04$, $\epsilon_c=0.1$, $\epsilon_\theta=2^\circ$, $\epsilon_\kappa=0.05$, $s_{cap}=0.5$), plus my choices $\ell_T=25\,\mu$m, $\ell_c=7\,\mu$m, $\delta_{ice}=5\,\mu$m, $\epsilon_m=0.05$. All are params a test may override.

## Derivation

### S1. Saturation and diffusivity laws

Murphy-Koop Eq. (7) takes its four coefficients from the S061 claim (c001) and its units from c002. The work order anchors $D_v$ on Fourteau's $2\times10^{-5}$ m$^2$/s at 258 K, at 1 atm (A4), with Massman's exponent 1.81 (S060) and the inverse pressure law. $D_M$ is not used. The law reproduces Murphy's Table C1, and $D_v(273.15\,\mathrm K)$ is 1.8% above Massman's 0.2178 cm$^2$/s; this difference is a known limit.

$$
\rho_{vs}=\frac{m_wp_{unit}}{k_BT_K}\exp\Big(b_0+\frac{b_1}{T_K}+b_2\ln\frac{T_K}{T_{unit}}+b_3T_K\Big),\qquad D_v=D_F\frac{p_F}{p_{gas}}\Big(\frac{T_K}{T_F}\Big)^{n_D}
$$

*Uses:* given, A1, A3, A4. *Operation:* evaluate the cited laws with the ideal gas law. *Checked by:* `check_s1` in `scratch/check.py`: S1: p_ice(210.0)=0.702023 Pa (Murphy Table C1 0.70202) ; p_ice(240.0)=27.2724 Pa (27.272) ; p_ice(273.15)=611.154 Pa (611.154) ; D_v(273.15)=2.21761e-05 vs Massman 2.178e-5: +0.0182 ; D_v(193.15)=1.18432e-05; rho_vs(193.15)=6.1483e-07

### S2. Kelvin conversion and temperature bounds

The solver's $T$ is in degrees C, but every law needs kelvin. So $T_K=T+T_{0C}$ with $T_{0C}=273.15$ K, cited to massman_1998_f7c2-c011. The field is bounded by the parameters.json range plus $\Delta T_m=1$ K. A param carries the margin, so every term has units of K.

$$
T_K=T+T_{0C},\qquad T_{lo}-\Delta T_m\le T\le T_{hi}+\Delta T_m
$$

*Uses:* S1, A1. *Operation:* add the offset; bound by the range plus the margin. *Checked by:* `check_s2` in `scratch/check.py`: S2: T bounds (deg C) = [-81.0, 1.0] ; TK range = [192.15, 274.15] K ; rho_vs at bounds = 5.239e-07, 5.243e-03 kg/m3 (finite, Murphy valid T>110 K)

### S3. Pore indicator, weight and volume fractions

$\psi_s$ filters $P_m$, and the clamped sharpening $S_m$ (S050 S1) gives the wall indicator of width $\xi_g$. The weight $w$ splits into ice and gas with $\phi$ (S043 S3). $S_m'$ is written out because the wetting term needs $|\nabla\psi|=S_m'(\psi_s)|\nabla\psi_s|$.

$$
\psi=S_m(\psi_s),\ S_m'=m\big[(2\psi_{lo})^{m-1}+(2-2\psi_{hi})^{m-1}-1\big],\ w=\delta_w+(1-\delta_w)\psi,\ f_i=w\phi,\ f_g=w(1-\phi)
$$

*Uses:* given, A2. *Operation:* substitute S050 S1 and S043 S3; differentiate $S_m$. *Checked by:* `check_s3` in `scratch/check.py`: S3: max|S_m(psi_s) - xi_g profile| = 1.2e-15 ; max|dpsi - FD| = 3.1e-09 ; clamps psi(-0.2),psi(1.3),dpsi = [0.0, 1.0, 0.0, -1.9e-14] ; monotone True ; fractions sum 1 and in [0,1]: True

### S4. Phase-field equation and the growth rate r_phi

This is S050 $R_\phi$ with $\phi_t\to\dot\phi$ and $G_{lim}$ folded into $r_\phi$. A floor $\rho_{fl}$ (kg m$^{-3}$) guards the division by $\rho_v$. $r_\phi$ equals the unlimited rate $\dot\phi$ wherever $\rho_v\ge\epsilon_v\rho_{vs}$ or $\dot\phi\le0$. At $\rho_v\le\rho_{fl}$, growth is slowed by $\epsilon_{fl}$ instead of stopped. $F_1=\psi W^2\nabla\phi$, and every other term goes in $F_0$.

$$
F_0=w\tau_\phi r_\phi+\psi f'-\psi\lambda_cg'U-\sqrt2W\cos\theta\,\phi(1-\phi)A_\psi,\ F_1=\psi W^2\nabla\phi,\ r_\phi=\dot\phi+\max\Big(0,\frac{\epsilon_v\rho_{vs}}{\max(\rho_v,\rho_{fl})}-1\Big)\max(\dot\phi,0)
$$

*Uses:* S1, S3, given. *Operation:* substitute S050 S3 with the renamed field and the floored limiter. *Checked by:* `check_s4` in `scratch/check.py`: S4: r_phi == phidot where rho_v >= eps_v rho_vs or phidot <= 0: True ; r_phi/phidot at rho_v = 0.1 eps_v rho_vs = 10 (1/sigma_v = 10) ; at rho_v = 0: 1e+06 (= 1/eps_fl) ; F0 - div F1 vs S050 R_phi (floors 0): max rel diff 0.0e+00 ; with floors: 1.2e-05

### S5. Floor of the wetting gradient

$|\nabla\psi|$ has an infinite derivative at zero, so I replace it with $A_\psi$. $A_\psi$ is exactly zero where $\nabla\psi=0$, so no spurious tilt appears away from walls. It stays within $\epsilon_\psi$ of $|\nabla\psi|$, and its slope in $|\nabla\psi|$ is at most 1. For the flat wall profile, the wetting drive lost is at most $\int\min(\epsilon_\psi,g)\,dd$.

$$
0\le|\nabla\psi|-A_\psi\le\epsilon_\psi,\quad \mathcal L_\psi\le2\xi_g\epsilon_\psi\Big(1+\ln\frac{1}{2\xi_g\epsilon_\psi}\Big)=e_\psi\big(1+\ln(1/e_\psi)\big),\ \epsilon_\psi=\frac{e_\psi}{2\xi_g}
$$

*Uses:* S3. *Operation:* bound $g-A_\psi$ by $\min(\epsilon_\psi,g)$ and integrate over the flat profile. *Checked by:* `check_s5` in `scratch/check.py`: S5: max (|grad psi| - A_psi)/eps_psi = 1.0000 (<= 1) ; A_psi(0) = 0.0 ; integrated wetting loss = 1.412e-05 <= e_psi(1 + ln(1/e_psi)) = 1.482e-05: True

### S6. Anti-trapping floor: loss bounded by pi/2

The normal $\nabla\phi/q_\phi$ uses $q_\phi=\sqrt{|\nabla\phi|^2+\epsilon_\phi^2}$. Weighted by $|\partial_\eta\phi|$, the fraction of the anti-trapping current lost is bounded using $1-p/\sqrt{p^2+\hat\epsilon^2}\le\hat\epsilon^2/(p^2+\hat\epsilon^2)$ and $(1-\phi)^2\ge1/4$ on $[0,1/2]$. Value rule: $e_\phi=10^{-3}$, a loss of at most $1.6\times10^{-3}$ in a term that is itself $O(Wv_n/D_v)\le10^{-11}$ (S049 S4). The missing lower bound on $e_\phi$ (the Jacobian grows as $1/\epsilon_\phi$) is a known limit.

$$
\mathcal L=\int_0^1\Big(1-\frac{p}{\sqrt{p^2+\hat\epsilon^2}}\Big)d\phi\le2\int_0^\infty\frac{\hat\epsilon^2\,d\phi}{\phi^2/2+\hat\epsilon^2}=\sqrt2\pi\hat\epsilon=\frac{\pi}{2}e_\phi,\quad p=\sqrt2\phi(1-\phi),\ \hat\epsilon=\epsilon_\phi W=\frac{e_\phi}{2\sqrt2}
$$

*Uses:* S4, given. *Operation:* integrate the relative reduction over the equilibrium profile $\phi_0$ and bound the integrand. *Checked by:* `check_s6` in `scratch/check.py`: S6: e_phi=0.1: loss=5.3463e-02, (pi/2)e=1.5708e-01, ratio=0.340 ; e_phi=0.01: 5.0647e-03 vs 1.5708e-02 ; e_phi=0.001: loss=5.0093e-04, (pi/2)e=1.5708e-03, ratio=0.319 ; e_phi=0.0001: ratio=0.318

### S7. Water equation with the physical flux as F1

$F_0$ is $-\partial_t$ of the water storage, expanded by the chain rule over every field, including $\psi_s$, so it holds exactly even while $\psi_s$ settles at the first step. $F_1=\psi\mathbf J$ is the physical water flux (S050 S4). The diffusive part keeps the $\rho_v\nabla T/T_K$ term.

$$
F_0=-\big[w\big((\rho_i-\rho_v)\partial_t\phi+(1-\phi)\partial_t\rho_v\big)+w'(\psi_s)\partial_t\psi_s\big(\rho_i\phi+(1-\phi)\rho_v\big)\big],\ F_1=\psi\Big[-D_v(1-\phi)\Big(\nabla\rho_v+\frac{\rho_v\nabla T}{T_K}\Big)+\sigma_va_{at}W(\rho_i-\rho_v)\dot\phi\frac{\nabla\phi}{q_\phi}\Big]
$$

*Uses:* S1, S3, S6, given. *Operation:* chain rule on $-\partial_t[w m]$; substitute S050 S4. *Checked by:* `check_s7` in `scratch/check.py`: S7: max |F0 + d_t(storage)|/|d_t(storage)| = 1.9e-16 ; F0 - div F1 vs S050 R_m (floors 0): max rel diff 0.0e+00

### S8. Energy equation and the held-vapor boundary

$F_0=-\partial_te$ by the chain rule and $F_1=\mathbf F_E$, the physical energy flux (S050 S5). Subtracting $L_{sub}$ times S7 leaves conduction with the latent source. At a held-$\rho_v$ boundary, the natural condition gives $\mathbf F_E\cdot\boldsymbol\nu=0$, so conduction would supply the latent heat of the vapor that leaves. The rule is therefore to hold $T$ wherever $\rho_v$ is held (S050 Q2, option a).

$$
F_0=-\partial_t\big[C(T-T_0)+L_{sub}w(1-\phi)\rho_v\big],\ F_1=-k\nabla T+L_{sub}\psi\mathbf J;\quad \rho_v=\rho_{v,b}\text{ on }\Gamma\Rightarrow T=T_b\text{ on }\Gamma
$$

*Uses:* S3, S7, given. *Operation:* chain rule on $-\partial_te$; subtract $L_{sub}\times$S7; weak-form boundary term. *Checked by:* `check_s8` in `scratch/check.py`: S8: max |F0 + d_t(storage)|/|d_t(storage)| = 1.0e-18 ; F0 - div F1 vs S050 R_e (floors 0): max rel diff 1.9e-16 ; (R_e - L_sub R_m) vs reduced conduction form: 7.0e-16

### S9. Indicator equation and exact conservation

$\psi_s$ uses $F_0=\psi_s-P_m$ and $F_1=\ell_s^2\nabla\psi_s$, with a natural or periodic boundary. Since S7 and S8 have $F_0=-\partial_t(\text{storage})$ and $F_1$ the flux, integrating over $\Omega$ leaves only $\oint F_1\cdot\boldsymbol\nu$. That vanishes on closed boundaries and cancels on periodic ones (requirement 4.3), whatever the floors are.

$$
\frac{d}{dt}\int_\Omega w m\,dV=-\oint_{\partial\Omega}\psi\mathbf J\cdot\boldsymbol\nu\,dA,\qquad\frac{d}{dt}\int_\Omega e\,dV=-\oint_{\partial\Omega}\mathbf F_E\cdot\boldsymbol\nu\,dA
$$

*Uses:* S7, S8, given. *Operation:* integrate over $\Omega$, divergence theorem. *Checked by:* `check_s9` in `scratch/check.py`: S9: psi_s residual vs S050 R_psis: 0.0e+00 ; int_0^L d_x F1 dx = -F(0) + F(Lx) -> 0 for closed (F1.nu=0) or periodic (F(0)=F(L)) boundaries

### S10. Resolution length W

The upper bounds collect curvature, coupling with the clipped tilt $s_{cap}$, the Gibbs-Thomson offset and the heat flux across a gas layer (S048 S3-S4, S049 S5). There is no derived lower bound besides the mesh rule. Value rule: $W=h$, with 1 element per $W$. The heat tests need gas layers of at least 22.2 $\mu$m at $h=0.165\,\mu$m, or a finer per-test $h$.

$$
0<W\le\min\Big(\sqrt{\epsilon_\chi}R_{min},\frac{6s_{cap}d_0(T_{hi})}{\sqrt2U_{i,max}},\frac{\epsilon_q\ell_T}{2G_g},\frac{\epsilon_q\ell_T}{2J_k(1-k_a/k_i)}\Big),\quad W=h
$$

*Uses:* given, A6. *Operation:* collect the S048/S049 bounds; evaluate on the condition grid. *Checked by:* `check_s10` in `scratch/check.py`: S10: W choice in bounds over T x alpha_c x theta grid: True ; W = 1.6518e-07 m, upper bound = 1.8595e-07 m ; entries (curv, coupling, GT, heat) = ['5.000e-07', '2.495e-07', '1.859e-07', '1.881e-07'] ; ell_T needed at W = h_mesh: 22.21 um

### S11. Resolution length xi_g (psi width)

The lower bound is the contact-angle error (S048 S7). The upper bounds are grain-air heat, leak, contact foot, the Yu trend and wall curvature (S048-S049), plus two new ones: $\ell_s/2$ (S12) and the thin-initial-ice bound of S13. Value rule: $\xi_g=5h/n_\psi$, with $n_\psi/5=1.4026$ elements per $\xi_g$. The tightest margin is the wall-curvature bound at $20^\circ$, 6%.

$$
\frac{c_{ang}\cos^2\theta W^2\chi_c}{\epsilon_\theta\sin\theta}\le\xi_g\le\min\Big(\frac{\epsilon_q\ell_T}{2m_{ra}},\frac{b_{min}}{x_{leak}},\frac{\epsilon_c\ell_c\sin\theta-\frac{\sqrt2\ln2}{2}W}{|\cos\theta|},\frac{\epsilon_\theta\sin\theta\ell_c}{C_Y},\frac{\epsilon_\kappa}{\kappa_{g,max}},\frac{\ell_s}{2},2\epsilon_m\delta_{ice}-\ell_s^2\kappa_{g,max}\Big)
$$

*Uses:* given, S12, S13, A6. *Operation:* collect the bounds; evaluate on the condition grid. *Checked by:* `check_s11` in `scratch/check.py`: S11: xi_g choice in bounds over grid: True ; xi_g = 1.1777e-07 m ; tightest margin at theta=20, T=-80.0: [9.021e-08, 1.250e-07] ; max lower 9.021e-08, min upper 1.250e-07

### S12. Resolution length ell_s and the staircase

The second derivative of $S_m$ contains $(2\psi_{lo})^{m-2}$, which is infinite at a clamped $\psi_s\le0$ unless $m\ge2$. So the Jacobian needs $\ell_s\ge2\xi_g$, stricter than S049's $m\ge1$. The upper bound is the wall shift $\ell_s^2\kappa_g/2\le h/2$ (S049 S8), and the value rule takes it with equality, with 3.89 elements per $\ell_s$. A 0/1 mask then tilts walls by up to 11.5$^\circ$ (0.36$^\circ$ with area fractions) (S049 S6). This error is not bounded; it is a known limit.

$$
\frac{d^2S_m}{d\psi_s^2}=2m(m-1)(2\psi_{lo})^{m-2}\ \text{finite}\iff m\ge2:\ 2\xi_g\le\ell_s\le\sqrt{h/\kappa_{g,max}},\quad\theta_{st}\approx0.5054\,(h_{vox}/\ell_s)^{0.6801}
$$

*Uses:* S3, given. *Operation:* differentiate $S_m$ twice at $\psi_s\to0^+$; collect S049 S6-S9. *Checked by:* `check_s12` in `scratch/check.py`: S12: ell_s choice in bounds over grid: True ; ell_s = 6.4261e-07 m in [2.355e-07, 6.426e-07] ; m_sh = 5.4567 (>= 2) ; d(dpsi)/dpsi_s as psi_s -> 0+: m=5.46: 1.1e-101, m=1.5: inf ; staircase tilt 0/1 mask at ell_s/h = 3.89: 11.5 deg

### S13. Initial ice map and its mass error

The map inverts the contract: $\phi=f_i/(f_i+f_g)$, 0 in grains. It is clipped only at the top, by $\phi_\epsilon$, so the vapor row is not identically zero in bulk ice. A clip at the bottom would put $\rho_i\phi_\epsilon\gg\rho_{vs}$ of ice into the gas. On a wall, the smoothed weight removes $\int_0^\infty(1-\psi)dd=\xi_g/2$ of ice per unit contact area, and the curved-wall shift adds at most $\ell_s^2\kappa_g/2$. The error is linear in $\xi_g$ and quadratic in $\ell_s$. Requiring it to be at most $\epsilon_m$ tightens $\xi_g$ for thin initial ice. Then $\delta_{ice}\ge10\xi_g$, and the phantom curvature at the film surface is negligible.

$$
\phi_0=\min\Big(\frac{f_i}{f_i+f_g},1-\phi_\epsilon\Big),\quad\frac{|\Delta\mathcal M_i|}{\mathcal M_i}\le\frac{\xi_g+\ell_s^2\kappa_{g,max}}{2\delta_{ice}}+\phi_\epsilon\le\epsilon_m\Rightarrow\xi_g\le2\epsilon_m\delta_{ice}-\ell_s^2\kappa_{g,max}
$$

*Uses:* S3, S11, A5. *Operation:* integrate $w\phi$ across a flat wall and a disk grain; bound by $A_{ri}/V_{ice}=1/\delta_{ice}$. *Checked by:* `check_s13` in `scratch/check.py`: S13: flat wall deficit per area = 5.8883e-08 m (xi_g/2 = 5.8883e-08) ; rel 0.0118 ; bound (xi_g + ell_s^2 kappa)/(2 delta) = 0.0283 ; R=2.5um: rel deficit 0.0025 <= bound 0.0141: True ; R=5.0um: rel deficit 0.0053 <= bound 0.0134: True ; phantom curvature at film surface d=10 xi_g: d0*chi_ph = 2.6e-07

### S14. Output contract, inverse and grain values

to_contract gives $f_i$, $f_g$, $T$ and $\rho_v$, with $w$ written inline. from_contract inverts $w$ and $S_m$ for $\psi_s$, uses S13 for $\phi$ and starts $\dot\phi$ at 0. Grain values are $\phi=0$ and $\rho_v=\rho_{vs}(T)$, the value S050 S12 states for grains. Every map is finite where $P_m=0$.

$$
\psi_s=S_m^{-1}\Big(\frac{f_i+f_g-\delta_w}{1-\delta_w}\Big),\ \phi=\min\Big(\frac{f_i}{f_i+f_g},1-\phi_\epsilon\Big),\ \dot\phi=0;\quad P_m=0:\ \phi=0,\ \rho_v=\rho_{vs}(T)
$$

*Uses:* S3, S13, given. *Operation:* invert the contract pointwise; evaluate at a grain point. *Checked by:* `check_s14` in `scratch/check.py`: S14: round trip max error = 2.4e-10 ; grain values {psi_s: 0, phidot: 0, phi: 0, rho_v: 3.825e-05, T: -50} finite: True ; rho_v grain value / rho_vs(T) = 1.000000

### S15. Units of every term

pint evaluates every function and every term of every sum. It covers each $F_0$ against $\nabla\cdot F_1$, the contract maps, the bounds, test ranges and grain values, and the resolution bounds. This includes the S057 suspects: $\beta_{sub}$ (s/m), the $r_\phi$ clip (s$^{-1}$, with $\rho_{fl}$ in kg m$^{-3}$), the $q_\phi$ and $A_\psi$ floors (m$^{-1}$) and the $\ell_s$ bound (m).

$$
[F_0^{\psi_s}]=[F_0^{\phi}]=1,\ [F_0^{\dot\phi}]=\mathrm s^{-1},\ [F_0^{\rho_v}]=[\nabla\cdot\psi\mathbf J]=\mathrm{kg\,m^{-3}s^{-1}},\ [F_0^{T}]=[\nabla\cdot\mathbf F_E]=\mathrm{W\,m^{-3}}
$$

*Uses:* S4, S5, S6, S7, S8, S10, S11, S12. *Operation:* pint evaluation of each term. *Checked by:* `check_s15` in `scratch/check.py`: S15: psi_s: F0 [dimensionless], div F1 same: True ; phidot: F0 [1/[time]] ; phi: same: True ; rho_v: [mass]/[time]/[length]**3 same: True ; T: [mass]/[length]/[time]**3 same: True ; to ice_fraction, gas_fraction: dimensionless ; T: [temperature] ; rho_v: [mass]/[length]**3 ; functions match declared units, resolution bounds in m ; problems: none

### S16. Format: schema and grammar

jsonschema is not installed, so my own validator checks model.json against model_format.schema.json. It accepts the format example and rejects a broken copy. Every name in every expression is declared, and only integers and simple fractions appear bare. F1 is written as explicit $[x,y,z]$ components so that $\rho_i$, $k_i$ and $c_i$ are not read as component indices.

$$
\text{model.json}\in\text{schema},\quad\text{names}\subset\text{declared},\quad F_1=[F_{1x},F_{1y},F_{1z}]
$$

*Uses:* S14, S15. *Operation:* validate against the schema; scan the expressions. *Checked by:* `check_s16` in `scratch/check.py`: S16: jsonschema not installed; own validator: valid; example validates: True; broken copy rejected: True ; undeclared names: none ; bare decimals in expressions: none ; equations and from_contract cover every field: True ; sourced params: 10

## Result

$$
\begin{aligned}&\psi_s-P_m-\nabla\cdot(\ell_s^2\nabla\psi_s)=0,\quad \dot\phi-\partial_t\phi=0,\\&w\tau_\phi(T,\rho_v)\,r_\phi+\psi f'(\phi)-\psi\lambda_c g'(\phi)U-\sqrt2W\cos\theta\,\phi(1-\phi)A_\psi-\nabla\cdot(\psi W^2\nabla\phi)=0,\\&-\partial_t\big[w(\rho_i\phi+(1-\phi)\rho_v)\big]-\nabla\cdot(\psi\mathbf J)=0,\ \ \mathbf J=-D_v(1-\phi)\Big(\nabla\rho_v+\frac{\rho_v\nabla T}{T_K}\Big)+\sigma_va_{at}W(\rho_i-\rho_v)\dot\phi\frac{\nabla\phi}{q_\phi},\\&-\partial_t\big[C(T-T_0)+L_{sub}w(1-\phi)\rho_v\big]-\nabla\cdot\big(-k\nabla T+L_{sub}\psi\mathbf J\big)=0;\quad f_i=w\phi,\ f_g=w(1-\phi)\end{aligned}
$$

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Floors $\epsilon_\phi$, $\epsilon_\psi$, $\rho_{fl}$ (kept in the model, not dropped) | The anti-trapping loss is at most $(\pi/2)e_\phi=1.6\times10^{-3}$ of a term that is $O(10^{-11})$ (S6). The wetting loss is at most $1.5\times10^{-5}$ (S5). $\rho_{fl}$ changes the limiter only where $\rho_v<10^{-9}\rho_{vs}$. The S050 residuals are recovered exactly with the floors at 0 (S4, S7, S8). |
| Top clip $\phi_\epsilon$ of the initial map | The relative ice-mass error is at most $10^{-6}$ (S13). |
| Massman versus Fourteau anchor | $D_v(273.15\,\mathrm K)$ is 1.8% above Massman's 0.2178 cm$^2$/s (S1); this is a known limit. Below $-20\,^\circ$C the law is an extrapolation (S038). |
| Stefan flow, vapor heat capacity, surface energy in the energy balance, $C_g$ held at $T_0$ | These carry over from S038/S050: at most 0.6%, 0.4% of $C_g$, $8\times10^{-4}$, and $5\times10^{-3}$ of $C_g$. |
| Staircase of a 0/1 pore_mask | This is not small. Walls tilt by up to 11.5$^\circ$ at the value rule (0.36$^\circ$ with area fractions) (S049 S6). It is stated as a known limit in the aux and $\ell_s$ descriptions. |

## Questions

- {'to': 'foreman', 'text': "The S057 answers are not in my inputs. For the initial ice map (S057.Q4) I used the inverse of the contract, phi = Min(ice_fraction/(ice_fraction + gas_fraction), 1 - phi_eps) with phi = 0 in grains. Its relative mass error is at most (xi_g + ell_s^2 kappa_gmax)/(2 delta_ice) + phi_eps: linear in xi_g, quadratic in ell_s. I added this as an upper bound on xi_g. I read the 'psi width' of item (7) as xi_g. Please confirm that both match S057."}
- {'to': 'foreman', 'text': "The quotes of the claims the work order directs me to cite (S061 murphy_2005_322a-c001, S055 fourteau_2021_70f7-c002 and -c003, S053 massman_1998_f7c2-c011) pass their quote checks, but the quotes themselves do not contain the numbers. 9.550426..., 2e-5, 258 and 273.15 appear only in each claim's text, parameter or conditions field. Only S060 massman_1998_f7c2-c005 quotes its number (1.81). Is this acceptable to the source grader?"}
- {'to': 'foreman', 'text': 'Field bounds are SNES domain errors: phi in [0, 1], rho_v in [0, rho_i], T in [T_lo - 1 K, T_hi + 1 K]. Quadratic-spline Galerkin solutions can overshoot slightly near sharp interfaces. A phi of 1 + 1e-12 would then stall the line search. Also, in bulk ice phi relaxes toward 1, and the (1 - phi) factor makes the rho_v row nearly singular; phi_eps protects only at t = 0. Should I keep the bounds as the work order asks, or widen or drop them for phi and rho_v? And should the degeneracy get a derived regularization step?'}
- {'to': 'foreman', 'text': "Energy at a held-vapor boundary: the model file states the rule 'hold T wherever rho_v is held' (S050 Q2, option a). Without it, the natural condition F_E . nu = 0 makes conduction supply the latent heat of the departing vapor. Please make the open-sublimation conservation test hold T on that boundary."}
- {'to': 'foreman', 'text': 'The resolution bounds use test descriptors as params with my default values: ell_T = 25 um, ell_c = 7 um, R_min = 2.5 um, b_min = 5 um, kappa_gmax = 1/2.5 um, U_imax = 0.008, delta_ice = 5 um, and h_mesh = 0.16518 um. Each test should override them (-gen_<name>) with its own geometry. W has no derived lower bound, so its lower bound is 0.'}

