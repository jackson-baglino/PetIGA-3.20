# 20261125-201254_S072_model

Run `20261126-163829_20261125-201254_S072_model` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Write model.json in the section 7 format from the S031 choice, the S050 equations (built on S038-S050) and the S071 regularization and output contract. (1) Write each conserved quantity per unit volume, with F_1 its physical flux. Use delta_a, eps_rho, f_th, tau_m, f_s and P_def as defined in S071. Run conditions T, alpha_c and theta come from the solver; one file serves every condition. (2) Declare each resolution length with its bounds, value rule and mesh rule. Per F098.Q1, the 90 x 48 um 2D sample at alpha_c >= 1e-3 must fit in 800,000 unknowns; state the added error near alpha_c = 1e-3 as a known limit. If the derivations give no length that fits, return blocked and name the missing bound. (3) State as known limits, with their sizes from S071: the round-off excess below 203 K, the tail leak and its ell_p scaling, the initial-ice loss with its xi_g scaling, and the ill-conditioned psi_s inverse. (4) Output contract: ice and gas fractions, T and rho_v from the fields and back, with each field's value inside grains. (5) Do not declare Max, Min or Abs. Use no reserved SymPy names and no bare 'e'; declare every name you use. (6) Label the S071 derived choices with their bases. Cite only murphy_2005_322a-c001, massman_1998_f7c2-c001 and -c007.  Your inputs are in inputs/: goal.md (the goal brief; section 7 defines the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads), model_example.json (a small valid example of the format only: heat conduction in one uniform material, with made-up properties), the chosen approach (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the grain geometry as the aux field pore_mask, the parameters, helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field.  Parameters: a number from parameters.json is a param whose value equals it; a number from the literature is a param with its value and "source": "<read step id>:<claim id>" of a quote-checked claim whose quote contains that number (a power-of-ten unit conversion is allowed); the run temperature is read with "from": "temp0" (in degrees C); alpha_c and the contact angle theta (in radians) are params with "condition"; a numerical length is a param with "resolution": its derived bounds and its value rule as expressions in the params, its mesh rule (elements across one such length) and the derivation steps they come from. Only integers and simple fractions may appear bare; pi is available by name. Conditions and resolution lengths have no value in the file: the solver sets them for each simulation.  pore_mask is the gridded grain geometry (1 in the pore space, 0 in a grain), sampled at the mesh nodes; how the model uses it is yours. ice_fraction and gas_fraction are the local volume fractions of ice and gas, each between 0 and 1 with ice_fraction + gas_fraction <= 1 (the rest is grain); for a model with sharp interfaces they are 0 or 1. Inside a grain a field may have no meaning and a map may be 0/0 there: give such a field a 'grain_value' (its value where pore_mask = 0), which from_contract uses there and nowhere else; every contract map must give finite values where pore_mask = 0. Temperatures in the solver are in degrees C. Write each conserved quantity's equation per unit volume so that its F1 is the physical flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $\phi_t$ | field equal to the time derivative of phi (named dphi in the file, because the generator reserves phi_t for the time derivative of phi) | $\mathrm{s^{-1}}$ | 1e-05 | introduced |
| $\psi=S_m(\psi_s)$ | sharpened wall indicator, written in product form | 1 | 1 | introduced |
| $S_m'(\psi_s)$ | derivative of the sharpening map, written in product form | 1 | 0.5 | introduced |
| $c_{lo}$ | clamp Min(Max(psi_s,0),1/2) | 1 | 0.5 | introduced |
| $c_{hi}$ | clamp Max(Min(psi_s,1),1/2) | 1 | 0.9 | introduced |
| $m$ | sharpening exponent ell_s/xi_g | 1 | 5.45 | introduced |
| $w$ | pore weight delta_w + (1-delta_w) psi | 1 | 1 | introduced |
| $\eta_a$ | width of the rounded corners of the gas-factor clamp, delta_a/100 | 1 | 1e-07 | introduced |
| $r(\phi)$ | ramp Min(Max(phi/eta_a,0),1) | 1 | 1 | introduced |
| $r(1-\phi)$ | ramp Min(Max((1-phi)/eta_a,0),1) | 1 | 1 | introduced |
| $P(x)$ | integral of the ramp: Min(Max(x,0),eta_a)^2/(2 eta_a) + Max(x-eta_a,0) | 1 | 0.5 | introduced |
| $c(\phi)$ | clamp of 1-phi to [0,1] with corners rounded over eta_a | 1 | 0.5 | introduced |
| $a_g(\phi)$ | floored gas factor delta_a + (1-delta_a) c(phi) | 1 | 0.5 | introduced |
| $a_g'(\phi)$ | exact derivative of a_g: -(1-delta_a)(r(phi)+r(1-phi)-1) | 1 | -1 | introduced |
| $\sigma_{min}$ | floor of sigma_v in the denominator of G_lim | 1 | 1e-06 | introduced |
| $g_n$ | floor of \|grad phi\| in the anti-trapping normal, 1/(1000 W) | $\mathrm{m^{-1}}$ | 6e+03 | introduced |
| $g_s$ | floor of \|grad psi_s\| in the wetting term, 1/(1000 ell_s) | $\mathrm{m^{-1}}$ | 1.5e+03 | introduced |
| $|\nabla\phi|_{g}$ | regularized gradient magnitude sqrt(\|grad phi\|^2 + g_n^2) | $\mathrm{m^{-1}}$ | 2e+06 | introduced |
| $h_b$ | finest whole-element mesh spacing that fits the 4.10 budget | $\mathrm{m}$ | 1.66e-07 | introduced |
| $N_f$ | number of unknown fields per node (5) | 1 | 5 | introduced |
| $N_u$ | unknown budget 8 x 100,000 | 1 | 8e+05 | introduced |
| $L_x$ | length of the 4.10 sample (90 um) | $\mathrm{m}$ | 9e-05 | introduced |
| $L_y$ | width of the 4.10 sample (48 um) | $\mathrm{m}$ | 4.8e-05 | introduced |
| $R_{g,min}$ | smallest grain radius, 2.5 um (1/kappa_gmax) | $\mathrm{m}$ | 2.5e-06 | introduced |
| $T_K$ | temperature in kelvin, T + 273.15 | $\mathrm{K}$ | 200 | introduced |
| $C$ | volumetric heat capacity | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1e+06 | introduced |
| $k$ | thermal conductivity | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.2 | introduced |
| $\mathbf J$ | water flux per unit gas-weighted area; the physical flux is psi J | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $\ell_T$ | thinnest gas layer with heat-flux error below eps_q (22.5 um, a known limit) | $\mathrm{m}$ | 2.25e-05 | introduced |
| $\ell_c$ | shortest contact length meeting the angle and foot tolerances (5.9 um) | $\mathrm{m}$ | 5.9e-06 | introduced |
| $R_{min}$ | smallest ice radius meeting the curvature tolerance (0.85 um) | $\mathrm{m}$ | 8.5e-07 | introduced |
| $b_{min}$ | thinnest grain meeting the grain-leak tolerance (2.1 um) | $\mathrm{m}$ | 2.1e-06 | introduced |
| $U_{i,max}$ | largest interface supersaturation of the 4.10 sample, gamma_T(T_lo) Delta T_p/2 | 1 | 0.0089 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from $-80$ to $0\,^\circ$C with differences of order 1 K; $\alpha_c\in[10^{-4},1]$; $\theta\in[20^\circ,160^\circ]$.
- **A2.** A2: The S050 equations with the S071 changes (the gas factor $a_g$ in vapor storage, vapor flux and latent storage) are the model; the coefficients come from S041 and S049.
- **A3.** A3: $\rho_{vs}$ from Murphy and Koop Eq. (7) (murphy_2005_322a-c001); $D_v$ from Massman 1998 (massman_1998_f7c2-c001 form, -c007 law), with $p=p_0=1$ atm.
- **A4.** A4: $\psi_s$ is time independent (S050 S4), so the storage terms carry no $\partial_t\psi_s$.
- **A5.** A5: 4.10 budget: a 2D 90 x 48 $\mu$m sample, 5 unknowns per node, degree-2 splines with nodes = elements + 2, whole elements per direction.
- **A6.** A6: The tolerances and geometry limits of S048/S049: $\epsilon_\chi=0.04$, $\epsilon_q=0.05$, $\epsilon_c=0.1$, $\epsilon_\theta=2^\circ$, $\epsilon_\kappa=0.05$, $\epsilon_{leak}=0.01$; and $\ell_T$, $\ell_c$, $b_{min}$, $R_{min}$ at the S049 S10 thresholds, rounded up.

## Derivation

### S1. Material laws as helper functions

Every coefficient is a function of the local $T_K=T+273.15$ (the solver's $T$ is in degrees C): $\rho_{vs}$ (Murphy and Koop Eq. 7), $D_v$ (Massman 1998 at $p=p_0$), $d_0$, $\beta_{sub}$, $\lambda_c$, $\tau_\phi^{S041}$, and $C_g$ at $T_0$. Evaluating them reproduces the S050 S10 numbers exactly.

$$
\rho_{vs}=\frac{m_wp_u}{k_BT_K}e^{b_0+b_1/T_K+b_2\ln(T_K/\mathrm K)+b_3T_K},\ D_v=D_{v0}\Big(\frac{T_K}{273.15}\Big)^{n_D}\frac{p_0}{p},\ \tau_\phi^{S041}=\frac{W^2}{\rho_{vs}d_0}\Big[\rho_i\beta_{sub}+a_k(\rho_i-\rho_{vs})\frac{W}{D_v}\Big]
$$

*Uses:* given, A2, A3. *Operation:* transcribe the S038/S041/S050 laws with T_K = T + 273.15. *Checked by:* `check_s1` in `scratch/check.py`: S1: T=193.15 K: rho_vs=6.1483e-07 (S050 6.1483e-07) D_v=1.1632e-05 (S050 1.1632e-05) C_g=1907.9 (S050 1907.9) d_0=1.3305e-09 lam_c=29.34 ; T=273.15 K: rho_vs=4.8479e-03 (S050 4.8479e-03) D_v=2.1780e-05 C_g=1349.1 d_0=9.4084e-10 lam_c=41.49

### S2. Wall indicator and its derivative

$\psi=S_m(\psi_s)$ is written in the S071 product form. The wetting term needs $|\nabla\psi|=S_m'(\psi_s)|\nabla\psi_s|$, so I write $S_m'$ in the same product form: each factor is 1 on the other half, and both vanish where the clamp holds. The round trip through the contract recovers $\psi_s$.

$$
S_m=(2c_{lo})^m\Big(1-\tfrac12(2-2c_{hi})^m\Big),\quad S_m'=m(2c_{lo})^{m-1}(2-2c_{hi})^{m-1},\quad c_{lo}=\min(\max(\psi_s,0),\tfrac12),\ c_{hi}=\max(\min(\psi_s,1),\tfrac12)
$$

*Uses:* given, A2. *Operation:* differentiate the product form of S_m in psi_s. *Checked by:* `check_s2` in `scratch/check.py`: S2: m_sh = 5.4495 ; max|product - S050 sum form| = 1.1e-16 ; max|dpsi - finite difference| = 2.8e-10 ; psi_s round trip on 0.1..0.9: 1.2e-14

### S3. Gas factor with an exact derivative

The generator needs the storage rate written with $\partial_t\phi$, so $a_g'$ must be written out. The S071 clamp has no closed-form derivative without a step function, and a mismatch would break exact conservation (4.3). I round the clamp's corners over $\eta_a=\delta_a/100$, so that $c'(\phi)=-[r(\phi)+r(1-\phi)-1]$ exactly. On $[\eta_a,1-\eta_a]$, $a_g$ equals S071's $a_g$. Elsewhere it differs by at most $\eta_a/2$, which is 0.5% of $\delta_a$.

$$
c(\phi)=\phi-P(\phi)+P(1-\phi),\ P(x)=\frac{\min(\max(x,0),\eta_a)^2}{2\eta_a}+\max(x-\eta_a,0),\ a_g=\delta_a+(1-\delta_a)c,\ a_g'=-(1-\delta_a)\big(r(\phi)+r(1-\phi)-1\big)
$$

*Uses:* given, A2, A4. *Operation:* integrate the ramp $r(\phi)+r(1-\phi)-1$ to build the clamp. *Checked by:* `check_s3` in `scratch/check.py`: S3: eta_a = 1.0e-07 ; max|a_g - S071 a_g| = 5.00e-08 (eta_a/2 = 5.0e-08, relative to delta_a 0.005) ; on [eta_a, 1-eta_a]: 1.1e-16 ; a_g(0) = 0.9999999500, a_g(1) = 1.0050e-05 ; max|da_g - FD| = 1.1e-06

### S4. Floors that keep the residual finite

S050 left three singular points to this step. $G_{lim}$ divides by $\sigma_v$, which is 0 at $\rho_v=0$ (a held-zero boundary), so I floor it with $\sigma_{min}=10^{-6}$. The normal $\nabla\phi/|\nabla\phi|$ and $|\nabla\psi_s|$ are 0/0 where the gradient vanishes, so I add floors $1/(1000W)$ and $1/(1000\ell_s)$. Their effects on a planar wave and on a flat wall are small.

$$
G_{lim}=\Big(\frac{1}{\max(\sigma_v,\sigma_{min})}-1\Big)\max(\phi_t,0),\quad \mathbf n=\frac{\nabla\phi}{\sqrt{|\nabla\phi|^2+g_n^2}},\quad|\nabla\psi|=S_m'\sqrt{|\nabla\psi_s|^2+g_s^2}
$$

*Uses:* given, A2. *Operation:* replace each denominator by a floored one; quadrature on the planar profile and the flat wall. *Checked by:* `check_s4` in `scratch/check.py`: S4: anti-trapping flux error from the |grad phi| floor (planar wave) = 1.42e-03 ; wetting: int|grad psi| exact 1.000000, with floor 1.000003, rel. excess 3.2e-06 ; G_lim(rho_v=0, dphi=1e-6) = 1.000e+00 1/s (finite)

### S5. Resolution lengths: budget, value rules, mesh rules, bounds

S048 set $N_f(L_x/h+2)(L_y/h+2)=N_u$, but whole elements then need 801,355 unknowns. I use $L/h+3$ nodes, which guarantees the fit after rounding up: $h_b=0.16562\,\mu$m, 544 x 290 elements, 797,160 unknowns. The value rules are $W=h_b$ (1 element), $\xi_g=h_b\cdot5/(2\ln(100/3))$ (0.71295 elements) and $\ell_s=\sqrt{h_bR_{g,min}}$ (3.885 elements). I added the lower bound $\ell_s\ge2\xi_g$, which keeps $S_m''$ finite in the Jacobian. Every choice lies inside its S048/S049 bounds for $\theta\in[20^\circ,160^\circ]$. Those bounds rely on the geometry limits $\ell_T=22.5$, $\ell_c=5.9$, $b_{min}=2.1$ and $R_{min}=0.85\,\mu$m.

$$
N_f\Big(\frac{L_x}{h_b}+3\Big)\Big(\frac{L_y}{h_b}+3\Big)=N_u\Rightarrow h_b=\frac{2L_xL_y}{\sqrt{9(L_x+L_y)^2-4L_xL_y(9-N_u/N_f)}-3(L_x+L_y)}=0.16562\,\mu\mathrm m
$$

*Uses:* given, A5, A6. *Operation:* solve the whole-element budget for h; evaluate every bound at the value rule over theta, T and alpha_c. *Checked by:* `check_s5` in `scratch/check.py`: S5: h_b = 1.65620e-07 m ; elements 544 x 290, unknowns 797160 <= 800000: True (S048 h = 0.16518 um with whole elements: 801355) ; mesh spacing consistency 0.0e+00 ; W=1.65620e-07 m [0.000e+00, 1.674e-07] min margin 0.0104 ; xi_g=1.18079e-07 m [7.686e-08, 1.201e-07] min margin 0.0171 at 20 deg ; ell_s=6.43468e-07 m [2.362e-07, 6.435e-07] min margin 0.0000 (value rule at the upper bound)

### S6. Pore-indicator, auxiliary and phase-field equations

These are the S050 equations in the form $F_0-\nabla\cdot F_1$. For $\psi_s$: $F_0=\psi_s-P_m$, $F_1=\ell_s^2\nabla\psi_s$. For $\phi_t$: $F_0=\phi_t-\partial_t\phi$. For $\phi$: $F_1=\psi W^2\nabla\phi$, and every other term goes in $F_0$. With the floors off and $\phi\in(0.01,0.99)$, the file equals S050 $R_\phi$ on random states.

$$
F_0^\phi=w\tau_\phi(\phi_t+G_{lim})+\psi f'(\phi)-\psi\lambda_cg'(\phi)U-\sqrt2W\cos\theta\,\phi(1-\phi)|\nabla\psi|,\quad F_1^\phi=\psi W^2\nabla\phi
$$

*Uses:* S1, S2, S4, given. *Operation:* split S050 R_psi_s, R_phi_t, R_phi into F0 and F1. *Checked by:* `check_s6` in `scratch/check.py`: S6: max relative difference model.json vs S050 R_phi / S071 R_m, R_e (floors off, 400 random states, phi in (0.01,0.99)): R_phi F0 2.7e-15, R_phi F1 2.2e-16, R_m F0 4.2e-16, R_m F1 6.2e-15, R_e F0 4.7e-15, R_e F1 1.7e-15

### S7. Water balance per unit volume

$F_0$ is minus the time derivative of $w(\rho_i\phi+a_g\rho_v)$, expanded by the chain rule with the exact $a_g'$ of S3 and $\partial_t\psi_s=0$ (S050 S4). $F_1=\psi\mathbf J$ is the physical water flux. It uses the field $\phi_t$, because $F_1$ may not contain time derivatives. A finite difference of the stored mass matches $F_0$, including in the rounded corner bands.

$$
F_0^m=-w\big[(\rho_i+a_g'\rho_v)\partial_t\phi+a_g\partial_t\rho_v\big],\quad F_1^m=\psi\Big[-D_va_g\Big(\nabla\rho_v+\frac{\rho_v\nabla T}{T_K}\Big)+\sigma_va_{at}W(\rho_i-\rho_v)\phi_t\mathbf n\Big]
$$

*Uses:* S3, S4, S6, A4. *Operation:* chain rule on the S071 storage; S071 flux. *Checked by:* `check_s7` in `scratch/check.py`: S7: F0_m + d_t S_m (incl. corner bands): max rel 1.8e-07 (finite-difference round-off)

### S8. Energy balance per unit volume

$F_0$ is minus the time derivative of $C(T-T_0)+L_{sub}wa_g\rho_v$, with $T-T_0=T-\mathrm{temp0}$ in degrees C. $F_1$ is the physical energy flux. Subtracting $L_{sub}$ times the water balance leaves conduction and the latent source $L_{sub}\rho_iw\partial_t\phi$, as in S071 S3.

$$
F_0^e=-\big[C\partial_tT+(T-T_0)w(\rho_ic_i-C_g)\partial_t\phi+L_{sub}w(a_g'\rho_v\partial_t\phi+a_g\partial_t\rho_v)\big],\quad F_1^e=-k\nabla T+L_{sub}F_1^m
$$

*Uses:* S3, S7, A4. *Operation:* chain rule on the S071 energy storage; subtract L_sub times S7. *Checked by:* `check_s7` in `scratch/check.py`: S7: F0_e + d_t E: 8.2e-08 ; storage of R_e - L_sub R_m minus [-d_t(C(T-T_0)) + L_sub rho_i w phi_t]: 4.7e-16 ; F1_e - L_sub F1_m + k grad T: 5.4e-17

### S9. Units of every function and term

With pint I evaluate every helper function against its declared units, and every top-level term of each $F_0$ and of $\nabla\cdot F_1$. The pint check also caught a wrong declared unit for the anti-trapping coefficient, which I fixed to kg m$^{-1}$ s$^{-1}$.

$$
[R_{\psi_s}]=[R_\phi]=1,\ [R_{\phi_t}]=\mathrm s^{-1},\ [R_m]=\mathrm{kg\,m^{-3}s^{-1}},\ [R_e]=\mathrm{W\,m^{-3}}
$$

*Uses:* S1, S6, S7, S8. *Operation:* pint evaluation of each term. *Checked by:* `check_s8` in `scratch/check.py`: S8: functions with unit errors: [] ; psi_s, dphi, phi, rho_v (kg/m^3/s), T (kg/m/s^3) consistent True ; contract: ice_fraction [dimensionless], gas_fraction [dimensionless], T [kelvin], rho_v [kg/m^3]

### S10. Output contract and values in grains

The fractions are those of S071 S14, $f_i=w\phi$ and $f_g=w(1-\phi)$, with $\phi$ clamped to [0,1] so that they stay in range. The inverse clamps its argument so that it stays finite for any contract. In grains: $\phi=\phi_t=0$; $\rho_v$, $T$ and $\psi_s$ keep their maps, which are finite there.

$$
f_i=w\,\mathrm{cl}(\phi),\ f_g=w(1-\mathrm{cl}(\phi));\quad\psi_s=S_m^{-1}\Big(\mathrm{cl}\Big(\frac{f_i+f_g-\delta_w}{1-\delta_w}\Big)\Big),\ \phi=\frac{f_i}{\max(f_i+f_g,\delta_w)}
$$

*Uses:* S2, S3, given. *Operation:* evaluate the fractions; invert pointwise. *Checked by:* `check_s9` in `scratch/check.py`: S9: round trip max rel errors psi_s 3.1e-14, phi 1.9e-16, rho_v 0.0e+00, T 0.0e+00 ; fractions out of range: 0 of 500 ; grain maps finite: [True, True, True] ; grain state f_i = 0.0e+00, f_g = 1.0e-06 (= delta_w)

### S11. Known limits with their sizes

Recomputed from the file. Round-off exceeds the vapor budget below 203 K (4.3 times at 193.15 K). Tail leak: $4.2\times10^{-3}$ worst case; ice thinner than 5.78 $\mu$m ($\alpha_c=10^{-4}$) or 3.01 $\mu$m ($\alpha_c=10^{-3}$) leaks more than 1%. Initial-ice loss: $\xi_g/2$ per unit contact area (1.18%). Near $\alpha_c=10^{-3}$ the tilt reaches 0.23 of the 0.5 cap, the speed error stays at most $2.3\times10^{-4}$ (S049 S5), and the fit range ends at $U_{cap}$ = 0.017 to 0.012.

$$
\frac{\epsilon_{mach}\rho_i}{\epsilon_\rho\rho_{vs}f_{th}}=4.32\,(193\,\mathrm K),\ r_{leak}=\delta_a\frac{\ell_p+2\ell_k}{\ell_p-\sqrt2W\ln(1/\delta_a)}=4.2\times10^{-3},\ \frac{V_{loss}}{A_c}\le(1-\delta_w)\frac{\xi_g}{2}
$$

*Uses:* S1, S5, given. *Operation:* evaluate the S071 limit functions at the range extremes. *Checked by:* `check_s11` in `scratch/check.py`: S11: delta_a bounds [3.319e-07, 2.367e-05], r_leak worst = 4.224e-03 ; thinnest ice with <=1% leak: 5.78 um (1e-4), 3.01 um (1e-3) ; ro_excess 4.32 (193.15 K), 1 (203.15 K), 0.0268, 0.000774 ; loss per area 5.904e-08 m, 1.18% of 5 um ; tau_acc 3.333e+05 s, tau_ro 2.220e-05 s, tau_m 3.333e+05 s, f_s 0.363, eps_rho 5.544e-07, f_th 0.1387, eta_ceil 5.38e-06 ; U_cap 0.0170 (193 K), 0.0121 (273 K)

### S12. File format

The file validates against model_format.schema.json, every name used is declared, and no bare decimal, bare e, reserved SymPy name or declared Min/Max/Abs appears. The only sources cited are the two allowed claims.

$$
\texttt{model.json}\models\texttt{model\_format.schema.json}
$$

*Uses:* S6, S7, S8, S10. *Operation:* schema validation and name scan of 102 expressions. *Checked by:* `check_s10` in `scratch/check.py`: S10: schema valid True ; expressions 102 ; undeclared [] ; bare decimals [] ; bare e [] ; reserved names [] ; Min/Max/Abs declared [] ; duplicate names False ; sources ['S060:massman_1998_f7c2-c007', 'S061:murphy_2005_322a-c001']

## Result

$$
\text{model.json: } (\psi_s,\phi_t,\phi,\rho_v,T);\ R_m=-w\big[(\rho_i+a_g'\rho_v)\partial_t\phi+a_g\partial_t\rho_v\big]-\nabla\cdot(\psi\mathbf J)=0,\ R_e=-\big[C\partial_tT+(T-T_0)w(\rho_ic_i-C_g)\partial_t\phi+L_{sub}w(a_g'\rho_v\partial_t\phi+a_g\partial_t\rho_v)\big]-\nabla\cdot(-k\nabla T+L_{sub}\psi\mathbf J)=0
$$

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Rounding of the gas-factor clamp corners (S3) | $a_g$ changes by at most $\eta_a/2=5\times10^{-8}$, which is 0.5% of the floor $\delta_a$ and only within $10^{-7}$ of $\phi=0$ or 1. It is exact on $[\eta_a,1-\eta_a]$. |
| Gradient floors in the anti-trapping normal and the wetting term (S4) | They change the anti-trapping flux by $1.4\times10^{-3}$ of itself, and the anti-trapping flux is itself $O(Wv_n/D_v)\le2\times10^{-11}$ (S049 S4). The integrated wall gradient changes by $3\times10^{-6}$. |
| Floor $\sigma_{min}$ in $G_{lim}$ | It is active only where $\rho_v<10^{-9}\rho_{vs}$. There ice growth is slowed by a factor of $10^{6}$ instead of being stopped; the field bound $\rho_v\ge0$ still rejects negative trial states. |
| Change of $W$ from 0.16518 to 0.16562 $\mu$m (whole-element budget) | 0.27% wider; $\lambda_c$ and the bounds shift by the same amount, and every choice stays inside its bounds (S5). |

## Questions

- {'to': 'foreman', 'text': "Quote rule versus citation rule: the work order lets me cite only murphy_2005_322a-c001 and massman_1998_f7c2-c001/-c007. Their checked quotes do not contain the numbers. The Murphy quote is 'With temperature in K and pressure in Pa the result is:'; the Massman quote is 'Figure 1 summarizes the results ...'. The numbers (9.550426, -5723.265, 3.53068, -0.00728332, 0.2178, 1.81) appear only in the claims' equation fields. massman c005 does quote '1.81'. A grader that requires the number inside the quote will fail b0-b3, D_v0 and n_D. Should c005 be allowed, or the papers be re-read for quotes that contain the equation lines?"}
- {'to': 'foreman', 'text': "The S071 run statistics eps_m, t_r, r_v, P_def, M_0 and V_p, which define f_s, tau_acc and tau_m, are declared as params with S071's typical values as defaults and are meant to be set per run with -gen_<name>. They do not enter the equations. Is a default value acceptable, or should the solver compute f_s and P_def from the state?"}
- {'to': 'foreman', 'text': "Budget: S048's h = 0.16518 um needs 801,355 unknowns once the element counts are rounded up to whole elements. I used L/h + 3 nodes per direction instead: h_b = 0.16562 um, 544 x 290 elements, 797,160 unknowns. Please confirm."}
- {'to': 'foreman', 'text': 'The bounds hold at the value rule only for the geometry limits ell_T >= 22.5 um (heat and temperature-gradient gas layers), ell_c >= 5.9 um, b_min >= 2.1 um and R_min >= 0.85 um. These are stated in the file as known limits. At the pore scale of 10 um gas layers the heat bound on W fails (S049 Q). A 0/1 pore_mask also leaves an 11.5 degree wall tilt (S049 S6). Tests on such geometry need a finer h or an area-fraction mask.'}
- {'to': 'foreman', 'text': 'Choices made here that a reviewer should confirm: the phi bounds [-0.1, 1.1] are a Newton safeguard (the physical bounds [0,1] come from the maximum principle); T is bounded only by T_K > 0; T_K0 = 273.15 K is used as the exact Celsius offset, with no literature source; psi_s is time independent (A4), so the first step after a from_contract state may change the stored mass by the change of w. The S050 question on the energy flux at a held-rho_v boundary is still open.'}

