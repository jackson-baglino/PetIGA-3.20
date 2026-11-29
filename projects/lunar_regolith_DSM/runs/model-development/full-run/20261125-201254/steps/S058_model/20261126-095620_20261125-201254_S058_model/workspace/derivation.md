# 20261125-201254_S058_model

Run `20261126-095620_20261125-201254_S058_model` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Write model.json in the section 7 format from the passing derive steps (S038-S050) and the passing claims (S052, S053, S055). Apply the recorded answers to S056.Q3-Q5 and S057.Q1-Q5. (1) rho_vs: Murphy Table C1 fit (murphy_2005_322a-c014). (2) D_v: anchored on the passing Fourteau claim, with A4 (1 atm) and the 1.8% Massman difference as a known limit; 273.15 K from massman_1998_f7c2-c011. (3) Initial ice: phi_0 = Min(1, f_ice0/w), with its mass-error bound and scaling. (4) Output contract: r_phi is the ice growth rate; state where it equals phi_t. (5) eps_grad: a value rule with a stated basis; its missing lower bound is a known limit. (6) Anti-trapping regularization loss bounded by pi/2. (7) Declare every resolution length (W, xi_g, ell_s, psi width) with its bounds, value rule and mesh rule. (8) State the energy condition at a held-vapor boundary, and the treatment and error of the 0/1 pore_mask staircase. (9) F1 is the physical flux, as in the schema. S057 failed on units, so check every term's dimensions. Suspects: beta_sub (time/length) added to dimensionless terms; the limiter r_phi (a rate) against a dimensionless clip; the eps_grad floors in q_phi and A_psi; the ell_s bound from delta_g and kappa_gmax. Give each floor the units of what it regularizes. Use only the section 7 functions and no reserved SymPy names.  Your inputs are in inputs/: goal.md (the goal brief; section 7 defines the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads), model_example.json (a small valid example of the format only: heat conduction in one uniform material, with made-up properties), the chosen approach (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the grain geometry as the aux field pore_mask, the parameters, helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field.  Parameters: a number from parameters.json is a param whose value equals it; a number from the literature is a param with its value and "source": "<read step id>:<claim id>" of a quote-checked claim whose quote contains that number (a power-of-ten unit conversion is allowed); the run temperature is read with "from": "temp0" (in degrees C); alpha_c and the contact angle theta (in radians) are params with "condition"; a numerical length is a param with "resolution": its derived bounds and its value rule as expressions in the params, its mesh rule (elements across one such length) and the derivation steps they come from. Only integers and simple fractions may appear bare; pi is available by name. Conditions and resolution lengths have no value in the file: the solver sets them for each simulation.  pore_mask is the gridded grain geometry (1 in the pore space, 0 in a grain), sampled at the mesh nodes; how the model uses it is yours. ice_fraction and gas_fraction are the local volume fractions of ice and gas, each between 0 and 1 with ice_fraction + gas_fraction <= 1 (the rest is grain); for a model with sharp interfaces they are 0 or 1. Inside a grain a field may have no meaning and a map may be 0/0 there: give such a field a 'grain_value' (its value where pore_mask = 0), which from_contract uses there and nowhere else; every contract map must give finite values where pore_mask = 0. Temperatures in the solver are in degrees C. Write each conserved quantity's equation per unit volume so that its F1 is the physical flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $\psi_s$ | field: smoothed pore indicator, Helmholtz filter of pore_mask | 1 | 1 | introduced |
| $r_\phi$ | field: rate field equal to the time derivative of phi (renamed from S050's phi_t, which is the format's name for the time derivative) | $\mathrm{s^{-1}}$ | 1e-06 | introduced |
| $\phi$ | field: ice phase field (1 ice, 0 gas within the pore) | 1 | 0.5 | introduced |
| $\rho_v$ | field: water vapor density per unit gas volume | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $T$ | field: temperature in degrees C (solver convention); differences in K | $\mathrm{K}$ | -73 | introduced |
| $T_K$ | temperature in kelvin, T + T_K0 | $\mathrm{K}$ | 200 | introduced |
| $T_{K0}$ | 0 degrees C in kelvin, 273.15 K (claim massman_1998_f7c2-c011) | $\mathrm{K}$ | 273 | introduced |
| $T_0$ | run temperature (degrees C) and energy reference | $\mathrm{K}$ | -73 | introduced |
| $P_m$ | aux field: gridded grain geometry, 1 pore, 0 grain | 1 | 1 | introduced |
| $\psi$ | sharpened wall indicator S_m(psi_s) | 1 | 1 | introduced |
| $S_m(\psi_s)$ | clamped pointwise sharpening of psi_s with exponent m | 1 | 0.5 | introduced |
| $S_m'(\psi_s)$ | derivative of S_m with respect to psi_s, zero outside [0,1] | 1 | 2 | introduced |
| $a_{lo}$ | psi_s clamped to [0, 1/2] | 1 | 0.5 | introduced |
| $a_{hi}$ | psi_s clamped to [1/2, 1] | 1 | 0.8 | introduced |
| $m$ | sharpening exponent ell_s/xi_g | 1 | 5.46 | introduced |
| $w$ | storage weight and pore fraction delta_w + (1 - delta_w) psi | 1 | 1 | introduced |
| $\delta_w$ | storage-weight regularization (1e-6) | 1 | 1e-06 | introduced |
| $W$ | ice-gas interface width (resolution length) | $\mathrm{m}$ | 1.65e-07 | introduced |
| $\xi_g$ | width of the wall indicator psi (resolution length; the psi width) | $\mathrm{m}$ | 1.18e-07 | introduced |
| $\ell_s$ | smoothing length of psi_s (resolution length) | $\mathrm{m}$ | 6.43e-07 | introduced |
| $h$ | mesh spacing (choice divided by elements_per_length) | $\mathrm{m}$ | 1.65e-07 | introduced |
| $c_W$ | mesh-rule factor of W (1) | 1 | 1 | introduced |
| $c_\xi$ | mesh-rule factor of xi_g (0.7129) | 1 | 0.713 | introduced |
| $N_f$ | number of unknown fields (5) | 1 | 5 | introduced |
| $N_u$ | unknown budget 8 x 100,000 | 1 | 8e+05 | introduced |
| $L_x$ | reference sample length (90 um) | $\mathrm{m}$ | 9e-05 | introduced |
| $L_y$ | reference sample width (48 um) | $\mathrm{m}$ | 4.8e-05 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density over flat ice | $\mathrm{kg\,m^{-3}}$ | 6.1e-07 | introduced |
| $p_{ice}(T)$ | saturation vapor pressure over ice (Eq. 6 form through Table C1) | $\mathrm{Pa}$ | 0.16 | introduced |
| $b_0$ | fitted constant of the Eq. (6) form | 1 | 9.61 | introduced |
| $b_1$ | fitted coefficient of 1/T | $\mathrm{K}$ | -5.72e+03 | introduced |
| $b_2$ | fitted coefficient of ln T | 1 | 3.52 | introduced |
| $b_3$ | fitted coefficient of T | $\mathrm{K^{-1}}$ | -0.00726 | introduced |
| $T_j$ | Table C1 node temperatures 180, 210, 240, 273.16 K (claim murphy_2005_322a-c014) | $\mathrm{K}$ | 210 | introduced |
| $p_j$ | Table C1 node pressures 0.0053975, 0.70202, 27.272, 611.657 Pa (claim murphy_2005_322a-c014) | $\mathrm{Pa}$ | 0.7 | introduced |
| $p_{unit}$ | unit pressure 1 Pa | $\mathrm{Pa}$ | 1 | introduced |
| $T_{unit}$ | unit temperature 1 K | $\mathrm{K}$ | 1 | introduced |
| $D_v(T)$ | diffusivity of water vapor in air at 1 atm | $\mathrm{m^{2}\,s^{-1}}$ | 1.2e-05 | introduced |
| $D_F$ | Fourteau D0 = 2e-5 m^2/s (claim fourteau_2021_70f7-c002) | $\mathrm{m^{2}\,s^{-1}}$ | 2e-05 | introduced |
| $T_F$ | Fourteau mean simulation temperature 258 K (claim fourteau_2021_70f7-c003) | $\mathrm{K}$ | 258 | introduced |
| $\alpha_D$ | Massman temperature exponent 1.81 (claim massman_1998_f7c2-c006) | 1 | 1.81 | introduced |
| $D_M$ | Massman D(0,1) = 2.178e-5 m^2/s, used only for the comparison | $\mathrm{m^{2}\,s^{-1}}$ | 2.18e-05 | introduced |
| $d_0$ | capillary length at the local temperature | $\mathrm{m}$ | 1.33e-09 | introduced |
| $\beta_{sub}$ | Hertz-Knudsen kinetic coefficient | $\mathrm{s\,m^{-1}}$ | 8.4 | introduced |
| $\lambda_c$ | coupling constant sqrt2 W/(6 d_0) | 1 | 29 | introduced |
| $\tau_\phi$ | U-dependent phase-field relaxation time | $\mathrm{s}$ | 2.4e+05 | introduced |
| $U$ | supersaturation rho_v/rho_vs - 1 | 1 | 0.005 | introduced |
| $\bar s$ | clipped tilt Min(Max(lam_c U, -s_cap), s_cap) | 1 | 0.2 | introduced |
| $s_{cap}$ | clip of the tilt (0.5) | 1 | 0.5 | introduced |
| $Q(\bar s)$ | fitted ratio I(s)/I_W (S049) | 1 | 1.1 | introduced |
| $a_k$ | thin-interface kinetic constant 0.5539003 | 1 | 0.554 | introduced |
| $a_{at}$ | anti-trapping coefficient 1/sqrt2 | 1 | 0.707 | introduced |
| $\sigma_v$ | vapor-availability factor Min(1, rho_v/(eps_v rho_vs)) | 1 | 1 | introduced |
| $G_{lim}$ | growth-limiter term | $\mathrm{s^{-1}}$ | 0 | introduced |
| $\epsilon_v$ | limiter threshold (1e-3) | 1 | 0.001 | introduced |
| $\delta_\rho$ | relative floor of the limiter denominator (1e-6) | 1 | 1e-06 | introduced |
| $\epsilon_{grad}$ | floor of the gradient magnitudes, c_grad/W | $\mathrm{m^{-1}}$ | 60 | introduced |
| $c_{grad}$ | value-rule constant of eps_grad (1e-5) | 1 | 1e-05 | introduced |
| $\mathbf q_\phi$ | regularized unit normal of the ice surface | 1 | 1 | introduced |
| $A_\psi$ | regularized magnitude of grad psi in the wetting term | $\mathrm{m^{-1}}$ | 4e+06 | introduced |
| $s$ | phi(1 - phi), integration variable of the loss bound | 1 | 0.25 | introduced |
| $e$ | c_grad/sqrt2, scaled floor in the loss bound | 1 | 7e-06 | introduced |
| $\mathcal L$ | relative loss of the integrated anti-trapping current from the floor | 1 | 1.4e-05 | introduced |
| $\mathcal L_\psi$ | relative loss of the integrated wetting weight from the floor | 1 | 0.00016 | introduced |
| $\mathbf J$ | water flux per unit gas-weighted area (the physical water flux is psi J) | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $\mathbf F_E$ | physical energy flux | $\mathrm{W\,m^{-2}}$ | 1 | introduced |
| $F_0$ | source part of a residual in the format F0 - div F1 | $\mathrm{varies}$ | 1 | introduced |
| $\mathbf F_1$ | flux part of a residual in the format F0 - div F1 | $\mathrm{varies}$ | 1 | introduced |
| $C$ | volumetric heat capacity w phi rho_i c_i + w(1-phi) C_g + (1-w) rho_r c_r | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.8e+06 | introduced |
| $k$ | conductivity w phi k_i + w(1-phi) k_a + (1-w) k_r | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.2 | introduced |
| $C_g$ | volumetric heat capacity of the pore air at T_0 | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.9e+03 | introduced |
| $f'(\phi)$ | double-well derivative 2 phi(1-phi)(1-2 phi) | 1 | 0.1 | introduced |
| $g'(\phi)$ | tilt derivative 30 phi^2 (1-phi)^2 | 1 | 1.9 | introduced |
| $\rho_i$ | ice density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $c_i$ | ice specific heat (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 1.96e+03 | introduced |
| $k_i$ | ice conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 2.29 | introduced |
| $k_a$ | air conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 0.02 | introduced |
| $k_r$ | grain conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.7 | introduced |
| $\rho_r$ | grain density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 2.9e+03 | introduced |
| $c_r$ | grain specific heat (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 840 | introduced |
| $L_{sub}$ | latent heat of sublimation (parameters.json) | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $\gamma_{iv}$ | ice-vapor surface energy (parameters.json) | $\mathrm{J\,m^{-2}}$ | 0.109 | introduced |
| $m_w$ | mass of a water molecule (parameters.json) | $\mathrm{kg}$ | 2.99e-26 | introduced |
| $k_B$ | Boltzmann constant (parameters.json) | $\mathrm{J\,K^{-1}}$ | 1.38e-23 | introduced |
| $\alpha_c$ | condensation coefficient (run condition) | 1 | 0.001 | introduced |
| $\theta$ | contact angle in radians (run condition) | 1 | 1.57 | introduced |
| $\boldsymbol\nu$ | outward unit normal of the domain boundary | 1 | 1 | introduced |
| $\theta_{st}$ | wall tilt from the 0/1 mask staircase | 1 | 0.2 | introduced |
| $h_{vox}$ | step size of the mask staircase (h for a 0/1 nodal mask) | $\mathrm{m}$ | 1.65e-07 | introduced |
| $\kappa_g$ | grain-surface curvature (kappa_gmax its largest declared value, 4e5 1/m) | $\mathrm{m^{-1}}$ | 4e+05 | introduced |
| $f_i$ | contract ice fraction | 1 | 0.4 | introduced |
| $f_g$ | contract gas fraction | 1 | 0.3 | introduced |
| $f_{ice,0}$ | given initial ice fraction | 1 | 0.4 | introduced |
| $\Delta m$ | mass error of the initial ice per unit ice-grain contact area | $\mathrm{kg\,m^{-2}}$ | 7.6e-05 | introduced |
| $H(d)$ | Heaviside step of the nominal wall, 1 in the pore | 1 | 1 | introduced |
| $d$ | signed distance from a flat grain wall, positive into the pore | $\mathrm{m}$ | 1e-07 | introduced |
| $\epsilon_\chi$ | allowed (W chi)^2 error (0.04) | 1 | 0.04 | introduced |
| $R_{min}$ | smallest declared ice radius of curvature (2.5 um) | $\mathrm{m}$ | 2.5e-06 | introduced |
| $U_{i,max}$ | largest expected interface supersaturation (0.008) | 1 | 0.008 | introduced |
| $\epsilon_q$ | allowed flux error across a gas layer (0.05) | 1 | 0.05 | introduced |
| $\ell_T$ | thinnest declared gas layer carrying a flux (25 um) | $\mathrm{m}$ | 2.5e-05 | introduced |
| $J_k$ | ice-air jump coefficient ln(k_i/k_a)/sqrt2 | 1 | 3.35 | introduced |
| $G_g$ | Gibbs-Thomson temperature-offset coefficient 3.3612 | 1 | 3.36 | introduced |
| $m_{ra}$ | grain-air resistance coefficient 3.7532 | 1 | 3.75 | introduced |
| $b_{min}$ | thinnest declared grain or neck (5 um) | $\mathrm{m}$ | 5e-06 | introduced |
| $x_{leak}$ | leak root at m = 5.46 (17.486) | 1 | 17.5 | introduced |
| $\epsilon_c$ | allowed contact-length error (0.1) | 1 | 0.1 | introduced |
| $\ell_c$ | smallest declared contact length (7 um) | $\mathrm{m}$ | 7e-06 | introduced |
| $c_{foot}$ | foot-bound coefficient 0.4901291 | 1 | 0.49 | introduced |
| $c_{ang}$ | angle-bound coefficient 0.2235172 | 1 | 0.224 | introduced |
| $\chi_c$ | ice curvature at a contact line (2e5 1/m) | $\mathrm{m^{-1}}$ | 2e+05 | introduced |
| $\epsilon_\theta$ | allowed contact-angle error (2 degrees) | 1 | 0.0349 | introduced |
| $C_Y$ | Yu-trend coefficient 0.5848 | 1 | 0.585 | introduced |
| $\epsilon_\kappa$ | allowed xi_g kappa_g (0.05) | 1 | 0.05 | introduced |
| $h_{bud}$ | finest mesh spacing the unknown budget allows for an L_x x L_y sample | $\mathrm{m}$ | 1.65e-07 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from $-80$ to $0\,^\circ$C with differences of order 1 K; $\alpha_c\in[10^{-4},1]$; $\theta\in[20^\circ,160^\circ]$ (task.json, parameters.json).
- **A2.** A2: The S050 equation set and the coefficient relations it collects (S038, S039, S041, S042, S043, S046, S049) are given and are copied term for term; only the floors of S5 to S7 and the product-rule $\partial_t\psi_s$ terms are added.
- **A3.** A3: The recorded answers to S056.Q3-Q5 and S057.Q1-Q5 are as summarized in items (1) to (9) of the work order; those answers themselves are not in my inputs.
- **A4.** A4: The Fourteau diffusivity $D_F=2\times10^{-5}$ m$^2$ s$^{-1}$ holds at 1 atm and at that paper's mean simulation temperature $T_F=258$ K.
- **A5.** A5: The tolerances and design limits of S048/S049 A5 apply ($\epsilon_\chi=0.04$, $\epsilon_q=0.05$, $\epsilon_c=0.1$, $\epsilon_\theta=2^\circ$, $\epsilon_\kappa=0.05$, $\delta_g=h/2$, $s_{cap}=0.5$). The sample is declared for $R_{min}=2.5\,\mu$m, $\ell_T=25\,\mu$m, $\ell_c=7\,\mu$m, $b_{min}=5\,\mu$m, $\chi_c=2\times10^5$ m$^{-1}$, $\kappa_{g,max}=4\times10^5$ m$^{-1}$ and $U_{i,max}=0.008$.

## Derivation

### S1. Fields, names and the rate field

The format reserves $\phi_t$ for the time derivative of $\phi$, so the S050 rate field is renamed $r_\phi$. Its equation $r_\phi-\partial_t\phi=0$ has no flux and holds at every point of $\Omega$, in pore, wall layer and grain alike. Because $w$ does not change in time, the ice-fraction growth rate is $w\,r_\phi$.

$$
(\psi_s,\ r_\phi,\ \phi,\ \rho_v,\ T),\qquad F_0=r_\phi-\partial_t\phi\ \text{in all of }\Omega,\qquad \partial_t f_i=\partial_t(w\phi)=w\,r_\phi
$$

*Uses:* given, A2. *Operation:* map the S050 unknowns onto declared field names; read off the R_phit equation. *Checked by:* `check_schema` in `scratch/check.py`: check_schema: errors [] ; non-integer bare numbers [] ; reserved SymPy names [] ; fields ['psi_s', 'r_phi', 'phi', 'rho_v', 'T'] ; params 70 ; functions 61

### S2. Saturation law fitted to Murphy-Koop Table C1

The Eq. (7) quote failed its check, so, per the recorded answer, the four coefficients of the Eq. (6) form are fitted exactly through the Table C1 values at 180, 210, 240 and 273.16 K (claim murphy_2005_322a-c014). The fit is written in the file as Gaussian elimination in the params, so no derived number is bare. It reproduces Eq. (7) to $1.3\times10^{-5}$ from 193 to 273 K and the 150 K table value to $3.6\times10^{-5}$.

$$
\ln\frac{p_j}{p_{unit}}=b_0+\frac{b_1}{T_j}+b_2\ln\frac{T_j}{T_{unit}}+b_3T_j\ (j=1..4),\quad \rho_{vs}(T)=\frac{m_wp_{unit}}{k_BT_K}\exp\Big(b_0+\frac{b_1}{T_K}+b_2\ln\frac{T_K}{T_{unit}}+b_3T_K\Big),\ T_K=T+T_{K0}
$$

*Uses:* given, A3. *Operation:* solve the 4x4 linear system for $b_0..b_3$ by elimination; ideal gas for $\rho_{vs}$. *Checked by:* `check_murphy_fit` in `scratch/check.py`: b = 9.607771, -5724.395 K, 3.51998, -0.00725840 1/K; function chain vs linear solve rel diff 5.9e-13; max |p_fit/p_Eq7 - 1| on 193-273 K = 1.3e-05; node residuals 2.2e-15, 6.0e-15, -2.1e-15, -5.6e-16; 150 K (not a node) -3.6e-05; rho_vs(193.15) = 6.1483e-07, rho_vs(273.15) = 4.8479e-03 kg/m3; test-range interpolation max error 2.1e-03

### S3. Diffusivity anchored on Fourteau

Per the recorded answer, $D_v$ is anchored on the passing Fourteau value $D_F=2\times10^{-5}$ m$^2$ s$^{-1}$, taken at that paper's mean temperature $T_F=258$ K and, by A4, at 1 atm. The temperature dependence uses the Massman exponent 1.81 (claim massman_1998_f7c2-c006). The result lies 1.82% above Massman's law at every temperature, which is the known limit.

$$
D_v(T)=D_F\Big(\frac{T_K}{T_F}\Big)^{\alpha_D},\qquad\frac{D_v}{D_M(T_K/T_{K0})^{1.81}}-1=0.0182
$$

*Uses:* given, A3, A4. *Operation:* power law through the anchor $(T_F,D_F)$. *Checked by:* `check_dv` in `scratch/check.py`: check_dv: D_v(193.15) = 1.1843e-05, D_v(273.15) = 2.2176e-05 m2/s ; D_v/D_Massman - 1 = 0.0182 (constant in T: 0.0182, 0.0182)

### S4. Coefficients at the local temperature

$d_0$, $\beta_{sub}$, $\lambda_c$ and $\tau_\phi$ are the S041/S049 relations collected in S050, evaluated at $T_K$, so Gibbs-Thomson and kinetics use the local temperature (4.1, 4.2). Inside the bracket of $\tau_\phi$, $\rho_i\beta_{sub}$ and $a_k(\rho_i-\rho_{vs})W/D_v$ both have units kg s m$^{-4}$, so $\beta_{sub}$ is never added to a dimensionless term.

$$
d_0=\frac{\gamma_{iv}m_w}{\rho_ik_BT_K},\ \beta_{sub}=\frac{\sqrt{2\pi m_w/(k_BT_K)}}{\alpha_c},\ \lambda_c=\frac{\sqrt2W}{6d_0},\ \tau_\phi=\frac{W^2}{\rho_{vs}d_0\,Q(\bar s)}\Big[\rho_i\beta_{sub}+a_k(\rho_i-\rho_{vs})\frac{W}{D_v}\Big],\ \bar s=\min(\max(\lambda_cU,-s_{cap}),s_{cap})
$$

*Uses:* given, A2, S2, S3. *Operation:* substitute $T_K$, S2 and S3 into the S050 coefficient relations. *Checked by:* `check_units` in `scratch/check.py`: suspects: rho_i*beta_sub vs a_k(rho_i-rho_vs)W/D_v same units True; Max(r_phi,0) -> 1 / [time]; eps_grad -> 1 / [length]; ell_s bound -> [length]

### S5. Limiter with a floored denominator

The S039 limiter divides by $\rho_v$, so a given state with $\rho_v=0$ (dry boundary, grain node) would give $0\cdot\infty$. I floor only the denominator, at $\delta_\rho\epsilon_v\rho_{vs}$, which has the units of $\rho_v$. The limiter is unchanged wherever $\rho_v\ge\delta_\rho\epsilon_v\rho_{vs}$; below that, growth is still slowed by the factor $\delta_\rho=10^{-6}$, so the positivity argument of S039 S9 holds up to a sink of at most $\delta_\rho$ times the unlimited one.

$$
G_{lim}=\max\Big(0,\frac{\epsilon_v\rho_{vs}}{\max(\rho_v,\delta_\rho\epsilon_v\rho_{vs})}-1\Big)\max(r_\phi,0),\qquad[G_{lim}]=\mathrm s^{-1}
$$

*Uses:* given, A2. *Operation:* replace $\rho_v$ by $\max(\rho_v,\delta_\rho\epsilon_v\rho_{vs})$ in the limiter ratio. *Checked by:* `check_floors` in `scratch/check.py`: G_lim at rho_v = 0, r_phi = 1e-3: 1.000e+03 1/s (finite)

### S6. Gradient floor in the anti-trapping normal and its loss

The normal $\nabla\phi/|\nabla\phi|$ is undefined where $\nabla\phi=0$, so I floor its magnitude with $\epsilon_{grad}=c_{grad}/W$, which has the units of a gradient. On the profile $|\phi'|=\sqrt2\phi(1-\phi)/W$ (with $s=\phi(1-\phi)$, $e=c_{grad}/\sqrt2$), the loss of the integrated current is bounded with $s\ge\phi/2$ and the arctan integral, which gives the factor $\pi/2$. Value rule: $c_{grad}=10^{-5}$, so the loss is at most $4.4\times10^{-5}$ (measured $1.4\times10^{-5}$) while $\max|\nabla\phi|/\epsilon_{grad}=3.5\times10^4$; no lower bound on $c_{grad}$ is derived, which is a known limit.

$$
\mathbf q_\phi=\frac{\nabla\phi}{\sqrt{|\nabla\phi|^2+\epsilon_{grad}^2}},\quad\mathcal L=\int_0^1\Big(1-\frac{s}{\sqrt{s^2+e^2}}\Big)d\phi\le2\int_0^\infty\frac{e^2}{\phi^2/4+e^2}\,d\phi=4e\cdot\frac{\pi}{2}=\sqrt2\,\pi\,c_{grad}
$$

*Uses:* given, S1. *Operation:* regularize the normal; integrate the relative loss across the 1D profile. *Checked by:* `check_floors` in `scratch/check.py`: anti-trapping loss L = 1.414e-05 <= 2 pi e = sqrt(2) pi c_grad = 4.443e-05 (asymptote 2e = 1.414e-05) ; conditioning max|grad phi|/eps_grad = 1/(2 sqrt2 c_grad) = 3.536e+04

### S7. Wetting magnitude with the same floor

The wetting term needs $|\nabla\psi|=S_m'(\psi_s)|\nabla\psi_s|$, whose square root is not differentiable at zero. I write $S_m'$ with the same clamps as $S_m$ and subtract the floor, so $A_\psi=0$ where $\nabla\psi_s=0$ and the bulk is unchanged. On the flat-wall profile of width $\xi_g$ the integrated loss is $1.6\times10^{-4}$, so the contact-angle error is at most $4.5\times10^{-4}$ rad at $20^\circ$.

$$
A_\psi=\sqrt{S_m'(\psi_s)^2|\nabla\psi_s|^2+\epsilon_{grad}^2}-\epsilon_{grad},\quad S_m'=m(2a_{lo})^{m-1}+m(2-2a_{hi})^{m-1}-m,\quad\mathcal L_\psi=\frac{\int(|\nabla\psi|-A_\psi)\,dd}{\int|\nabla\psi|\,dd}=1.6\times10^{-4}
$$

*Uses:* S6, given. *Operation:* differentiate the clamped $S_m$; floor the magnitude; integrate the loss over the wall profile. *Checked by:* `check_floors` in `scratch/check.py`: wetting |grad psi| loss: substitution form 1.635e-04, on the profile 1.635e-04, estimate eps'(ln(1/eps')+1) = 1.734e-04 ; angle error <= loss |cot 20 deg| = 4.49e-04 rad

### S8. Water equation with the physical flux as F1

S050 R_m is written with $F_1=\psi\mathbf J$, the physical water flux. Its storage time derivative is expanded by the product rule, including the $\partial_t\psi_s$ term that S050's full time derivative contains. That keeps $F_0$ exactly $-\partial_t$ of the stored water, so total water is conserved exactly even if $\psi_s$ changes at solver tolerance.

$$
F_0=-\big[(1-\delta_w)S_m'\partial_t\psi_s(\rho_i\phi+(1-\phi)\rho_v)+w(\rho_i-\rho_v)\partial_t\phi+w(1-\phi)\partial_t\rho_v\big],\ \mathbf F_1=\psi\mathbf J,\ \mathbf J=-D_v(1-\phi)\Big(\nabla\rho_v+\frac{\rho_v\nabla T}{T_K}\Big)+\sigma_va_{at}W(\rho_i-\rho_v)r_\phi\mathbf q_\phi
$$

*Uses:* given, S4, S5, S6. *Operation:* product rule on $\partial_t[w(\rho_i\phi+(1-\phi)\rho_v)]$; $\nabla(\rho_vT_K)/T_K=\nabla\rho_v+\rho_v\nabla T/T_K$. *Checked by:* `check_storage` in `scratch/check.py`: check_storage: F0_rho_v + d_t[w(rho_i phi + (1-phi) rho_v)] rel 2.6e-16

### S9. Energy equation with the physical flux as F1

S050 R_e is written the same way, with $F_1=\mathbf F_E$, the physical energy flux, and the product rule applied to the storage. Subtracting $L_{sub}$ times the water flux leaves pure conduction, as in S050 S5.

$$
F_0=-\partial_t\big[C(T-T_0)+L_{sub}w(1-\phi)\rho_v\big],\quad\mathbf F_1=\mathbf F_E=-k\nabla T+L_{sub}\psi\mathbf J,\quad\mathbf F_E-L_{sub}\psi\mathbf J=-k\nabla T
$$

*Uses:* given, S8. *Operation:* product rule on $\partial_t[C(T-T_0)+L_{sub}w(1-\phi)\rho_v]$; subtract $L_{sub}\times$S8 fluxes. *Checked by:* `check_storage` in `scratch/check.py`: F0_T + d_t[C (T - temp0) + L_sub w (1-phi) rho_v] rel 2.6e-16 ; F1_T - L_sub F1_rho_v + k grad T = [0, 0, 0]

### S10. The file reproduces the S050 equations

I build $F_0-\nabla\cdot\mathbf F_1$ from model.json for all five fields and compare it with the S050 residuals. The comparison uses $T_{S050}=T+T_{K0}$, the S038 $C_g$, $c_{grad}=0$ and $\delta_\rho\to0$, at random states with the limiter both active and inactive. The phase-field residual compared is $w\tau_\phi(r_\phi+G_{lim})+\psi f'-\psi\lambda_cg'U-\sqrt2W\cos\theta\,\phi(1-\phi)A_\psi-\nabla\cdot(\psi W^2\nabla\phi)$.

$$
\Big|\big(F_0-\nabla\cdot\mathbf F_1\big)_{model}-R_{S050}\Big|\big/|R_{S050}|\le2.1\times10^{-12}\quad(\epsilon_{grad}=0,\ \delta_\rho\to0)
$$

*Uses:* S1, S4, S5, S6, S7, S8, S9, given. *Operation:* symbolic divergence of F1, then numerical comparison at random field values and derivatives. *Checked by:* `check_s050_equal` in `scratch/check.py`: check_s050_equal: model F0 - div F1 vs S050 residuals (c_grad = 0, delta_rho -> 0, T_S050 = T + T_K0), max relative difference over 4 random states: psi_s 0.0e+00, r_phi 0.0e+00, phi 1.6e-12, rho_v 2.1e-12, T 2.2e-16

### S11. Units of every term

S057 failed on units, so every function, every additive term, every Max/Min argument, every exponent and every log or exp argument in the file is walked with pint dimensions. For each equation, $\nabla\cdot\mathbf F_1$ has the units of $F_0$. Each floor has the units of the quantity it regularizes ($\epsilon_{grad}$ in m$^{-1}$, the $\rho_v$ floor in kg m$^{-3}$).

$$
[F_0^{\psi_s}]=[F_0^{\phi}]=1,\ [F_0^{r_\phi}]=\mathrm s^{-1},\ [F_0^{\rho_v}]=\mathrm{kg\,m^{-3}s^{-1}},\ [F_0^{T}]=\mathrm{W\,m^{-3}},\ [\nabla\cdot\mathbf F_1]=[F_0]
$$

*Uses:* S4, S5, S6, S7, S8, S9. *Operation:* dimension analysis of every parsed expression. *Checked by:* `check_units` in `scratch/check.py`: check_units: every term consistent ; psi_s: F0 [dimensionless] = [div F1] ; r_phi: F0 [1 / [time]] ; phi: F0 [dimensionless] = [div F1] ; rho_v: F0 [[mass] / [time] / [length] ** 3] = [div F1] ; T: F0 [[mass] / [length] / [time] ** 3] = [div F1]

### S12. Resolution lengths: bounds, value rule, mesh rule

$W$, $\xi_g$ (the $\psi$ width) and $\ell_s$ are declared with the S048/S049 bounds written in params. The value rule is $W=c_Wh_{bud}$, with $h_{bud}$ the root of the unknown budget, then $\xi_g=c_\xi W/c_W$ and $\ell_s=\sqrt{2\delta_g/\kappa_{g,max}}$ with $\delta_g=h/2$. The $\ell_s$ bound $\sqrt{2\delta_g/\kappa_{g,max}}$ is a length because $\delta_g$ is in m and $\kappa_{g,max}$ in m$^{-1}$. The three mesh rules (1, 0.7129, 3.8904 elements per length) all give $h=0.1652\,\mu$m, and each choice lies inside its bounds at all 243 points of the $T\times\alpha_c\times\theta$ grid.

$$
h_{bud}=\frac{L_x+L_y+\sqrt{(L_x+L_y)^2+(N_u/N_f-4)L_xL_y}}{N_u/N_f-4},\ W=c_Wh_{bud}\le\min\Big(\sqrt{\epsilon_\chi}R_{min},\frac{6s_{cap}d_0(T_m)}{\sqrt2U_{i,max}},\frac{\epsilon_q\ell_T}{2J_k(1-k_a/k_i)},\frac{\epsilon_q\ell_T}{2G_g}\Big),\ \xi_g\le\ell_s\le\sqrt{\frac{2\delta_g}{\kappa_{g,max}}}
$$

*Uses:* given, A5. *Operation:* solve $N_f(L_x/h+2)(L_y/h+2)=N_u$ for $h$; evaluate the bounds over the condition ranges. *Checked by:* `check_resolution` in `scratch/check.py`: check_resolution: (20 deg, -80 C) W: [1.6518e-07, 1.8595e-07] choice 1.6518e-07 m, h = choice/epl = 1.65184e-07 ; xi_g: [1.1776e-07, 1.2500e-07] choice 1.1776e-07 m, h = 1.65184e-07 ; ell_s: [1.1776e-07, 6.4262e-07] choice 6.4262e-07 m, h = 1.65181e-07 ; choice outside bounds over T x alpha_c x theta grid (243 points): 0 []

### S13. Energy condition at a held-vapor boundary

In the weak form, a natural condition on $T$ sets the whole energy flux $\mathbf F_E\cdot\boldsymbol\nu$ to zero. At a boundary where $\rho_v$ is held, vapor leaving carries $L_{sub}\psi\mathbf J\cdot\boldsymbol\nu$, so conduction must bring the same heat in. The model file cannot add a boundary integral, so a held $\rho_v$ should be paired with a held $T$ when a heat-insulated vapor sink is not intended.

$$
\mathbf F_E\cdot\boldsymbol\nu=0\iff k\,\partial_\nu T=L_{sub}\,\psi\,\mathbf J\cdot\boldsymbol\nu\quad\text{on a held-}\rho_v\text{ boundary with natural }T
$$

*Uses:* S9. *Operation:* natural boundary term $\oint vF_1\cdot\boldsymbol\nu=0$ of the energy equation. *Checked by:* `check_storage` in `scratch/check.py`: F1_T - L_sub F1_rho_v + k grad T = [0, 0, 0] (the flux identity behind the statement; the boundary statement itself is a weak-form reading and has no further tool check)

### S14. Treatment and error of the 0/1 staircase

pore_mask enters only as the source of the $\psi_s$ filter. The sharpening then restores the width $\xi_g$ while keeping the level sets of the filtered field (S049 S7). The remaining wall tilt from a 0/1 nodal mask follows the S049 S6 fit. At the value rule it is $11.5^\circ$, against $0.36^\circ$ for an area-fraction mask; $2^\circ$ would need $\ell_s\approx51h_{vox}$, above the curvature bound, so the staircase error is a known limit.

$$
\theta_{st}\approx0.5054\Big(\frac{h_{vox}}{\ell_s}\Big)^{0.6801}=0.5054\,(3.89)^{-0.6801}=0.20\ \mathrm{rad}\ (11.5^\circ),\quad h_{vox}=h
$$

*Uses:* given, S12. *Operation:* evaluate the S049 S6 fit at the S12 value rule. *Checked by:* none (No new tool check: the fit and its 11.49 deg value at ell_s = 3.89 h are S049 S6/S10 results (printed there: 'R14 staircase 0/1 (deg at ell_s): 11.49'); this step only restates them for the model file.)

### S15. Output contract, initial ice and its mass error

The contract follows S050 S12, with $w$ inlined. The inverse uses $w=f_i+f_g$, so $\phi_0=\min(1,f_{ice,0}/w)$ round-trips exactly, and a grain node with $f_i=f_g=0$ maps to finite values. For gridded input, the stored ice differs from $f_{ice,0}$ only through $w_{model}-w_{input}$. On a flat wall that integrates to zero; on a curved wall it is at most the S049 S8 shift, which gives the bound below, of order $\ell_s^2\kappa_g/L_{ice}$ (about 1.7% for a 5 $\mu$m ice body at $\kappa_{g,max}$).

$$
f_i=w\phi,\ f_g=w(1-\phi),\ \phi_0=\min\Big(1,\frac{f_{ice,0}}{\max(f_i+f_g,\delta_w)}\Big),\quad\int(\psi-H)\,dd=0,\quad\Delta m\le\rho_i\frac{\ell_s^2\kappa_g}{2}
$$

*Uses:* S1, given. *Operation:* evaluate to_contract, invert pointwise, integrate $\psi-H$ across the wall. *Checked by:* `check_contract` in `scratch/check.py`: check_contract: round trip fields -> contract -> fields max error psi_s 1.3e-08, phi 1.1e-16 ; fractions in [0,1] with sum <= 1: True ; grain node (0,0) maps to {psi_s 0.0, r_phi 0.0, phi 0.0, rho_v 0.0, T -30.0} finite True ; check_flat_wall_mass: int (psi - H) dd / xi_g = 6.2e-17 ; curved-wall bound ell_s^2 kappa_gmax/2 = 8.259e-08 m (relative to a 5 um ice body: 0.017)

## Result

$$
\Big\{\psi_s-P_m-\nabla\cdot(\ell_s^2\nabla\psi_s),\ r_\phi-\partial_t\phi,\ w\tau_\phi(r_\phi+G_{lim})+\psi f'(\phi)-\psi\lambda_cg'(\phi)U-\sqrt2W\cos\theta\,\phi(1-\phi)A_\psi-\nabla\cdot(\psi W^2\nabla\phi),\ -\partial_t[w(\rho_i\phi+(1-\phi)\rho_v)]-\nabla\cdot(\psi\mathbf J),\ -\partial_t[C(T-T_0)+L_{sub}w(1-\phi)\rho_v]-\nabla\cdot(-k\nabla T+L_{sub}\psi\mathbf J)\Big\}=0
$$

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Difference between the Table C1 fit and Murphy-Koop Eq. (7) | At most $1.3\times10^{-5}$ relative from 193 to 273 K (S2), and $3.6\times10^{-5}$ at the 150 K table value outside the nodes. |
| Difference between the Fourteau-anchored $D_v$ and Massman's law | $+1.82\%$ at every temperature (S3), inside Massman's own $\pm7\%$; kept as a known limit, not corrected. |
| Gradient floor $\epsilon_{grad}$ in the anti-trapping normal | The integrated current is lost by at most $\sqrt2\pi c_{grad}=4.4\times10^{-5}$, and anti-trapping itself is an $O(Wv_n/D_v)\le2.3\times10^{-11}$ correction here (S049 S4). |
| Gradient floor in the wetting magnitude $A_\psi$ | Integrated loss $1.6\times10^{-4}$ of the wall weight, so the angle error is at most $4.5\times10^{-4}$ rad at $20^\circ$, against the $2^\circ$ tolerance (S7). |
| Floor $\delta_\rho\epsilon_v\rho_{vs}$ in the limiter denominator | It is inactive for $\rho_v\ge10^{-9}\rho_{vs}$. Below that, the ice-growth sink is at most $\delta_\rho=10^{-6}$ times the unlimited one, so a negative undershoot of $\rho_v$ is bounded by that factor; exact continuous positivity holds only as $\delta_\rho\to0$. |
| Piecewise-linear saturation law in the $\rho_v$ test range | Used only to place the random test state away from the kinks; its error is $2.1\times10^{-3}$. Together with the $\pm0.3\%$ range and 0.02 K it keeps $\lambda_c\|U\|\le0.35<s_{cap}$. |
| Staircase of a 0/1 pore_mask | Not small: an $11.5^\circ$ local wall tilt at the value rule (S14). It is a known limit, with the error stated; area-fraction masks reduce it to $0.36^\circ$. |
| Round-off in the inverse sharpening of from_contract | The round trip of $\psi_s$ is exact to $1.3\times10^{-8}$; $\psi_s$ is recomputed by its own elliptic equation anyway. |
| Stefan flow, vapor heat capacity, surface energy in the energy balance, $T$-dependence of $C_g$ and of $L_{sub}$ | Carried over from S038/S050: at most 0.6%, 0.4% of $C_g$, $8\times10^{-4}$, $5\times10^{-3}$ of $C_g$, and 0.12% respectively. |

## Questions

- {'to': 'foreman', 'text': 'Sources: the work order names murphy_2005_322a-c014, fourteau_2021_70f7-c002/-c003, massman_1998_f7c2-c006 and -c011. Their quotes pass the check, but none of them contains its number: the numbers 180/210/240/273.16 K and 0.0053975/0.70202/27.272/611.657 Pa, 2e-5, 258, 1.81 and 273.15 appear only in the claim text, conditions or table cell. I cited them as directed. Please confirm that this satisfies the source rule, or ask a reader for quotes that contain the numbers.'}
- {'to': 'foreman', 'text': "I read 'psi width' in item (7) as xi_g, the width of the sharpened indicator psi, so the file declares three resolution lengths: W, xi_g and ell_s. If a fourth length was meant, please name it."}
- {'to': 'foreman', 'text': 'The bounds hold at the value rule only for the declared design limits (A5): gas layers ell_T >= 25 um, contact lengths ell_c >= 7 um, grains b_min >= 5 um, grain curvature <= 1/(2.5 um), ice radii >= 2.5 um, U_i <= 0.008. Tests with thinner layers or smaller features must override L_x/L_y (a finer budget spacing) or these params with -gen_<name>. Please make sure the test setup does so.'}
- {'to': 'foreman', 'text': 'T is bounded above by T_m = 0 degC as a domain error, since there is no liquid in the model. A test held exactly at 0 degC may then see line-search back-offs from Newton overshoot. Should the upper bound be dropped instead?'}
- {'to': 'foreman', 'text': 'Additions of mine, not in S050: (a) the rho_v floor delta_rho = 1e-6 inside the limiter ratio, needed because a given state can have rho_v = 0; (b) the value rule c_grad = 1e-5, chosen for the wetting angle error (4.5e-4 rad) and the conditioning (3.5e4), with no derived lower bound; (c) the d_t psi_s product-rule terms, which keep conservation exact. Please confirm.'}
- {'to': 'foreman', 'text': 'Still open from S048/S049 for the user: a 0/1 pore_mask leaves an 11.5 degree wall tilt at the value rule (0.36 degrees with area fractions). The model file states this as a known limit. The wetting tests need area-fraction or pre-smoothed masks, or analytic grains.'}
- {'to': 'foreman', 'text': 'The model format has no boundary integral. So at a held-rho_v boundary with a natural T condition, conduction supplies the latent heat the vapor carries out (S13). I recommend that the open-sublimation test hold T at the same boundary.'}

