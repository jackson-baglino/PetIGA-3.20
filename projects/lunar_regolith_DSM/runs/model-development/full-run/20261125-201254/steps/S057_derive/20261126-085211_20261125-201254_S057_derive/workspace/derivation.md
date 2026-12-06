# 20261125-201254_S057_derive

Run `20261126-085211_20261125-201254_S057_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Retry of S056 with one change. S056 failed only because one result_expr was longer than 6000 characters. Keep every result_expr well under 6000 characters (aim for under 3000). Break any long expression into named intermediate quantities. Define each one in symbols, in its own step with its own check function, and build the larger expressions from those names. Do not inline them. This applies especially to the limiter r_phi, the anti-trapping flux, the wetting and wall-tilt terms, and the bound tables over T, alpha_c and theta. Keep large tables of evaluated numbers out of result_expr: put them in the check function's printed output or the step's text. Everything else stays as in S056: the same scope, items (A) to (E), and the answers to S054.Q3-Q5 and S056.Q1-Q5. Those answers are: the Murphy Table C1 fit (c014) for rho_vs; the diffusivity anchored on the passing Fourteau claim, with assumption A4 and the 1.8% difference from Massman recorded as a known limit; 273.15 K cited from massman_1998_f7c2-c011; phi_0 = Min(1, f_ice0/w) with its mass-error bound and scaling; r_phi as the ice growth rate; and no lower bound on eps_grad, recorded as a known limit. Define explicitly every function that depends on W, xi_g or ell_s. Each step names its own check function in the check module. Checks are fast, self-contained, and evaluated at sample points only. Declare in symbols every function you use (Max, Min, Abs, exp, log, sqrt, tanh). No reserved SymPy names. Fit derive_v3.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $T_K$ | dummy temperature argument used to define the point functions p_ice, rho_vs, D_v, d_0, beta_sub, lam_c, tau_S041 for any temperature; in the field equations they are called with T(x,y,z,t) | $\mathrm{K}$ | 200 | introduced |
| $s_K$ | dummy tilt argument of Q_tw | 1 | 0.2 | introduced |
| $p_K$ | dummy argument of the sharpening S_sh | 1 | 0.5 | introduced |
| $b_K$ | dummy thickness argument of D_sl and G_lk | $\mathrm{m}$ | 5e-06 | introduced |
| $p_{ice}(T)$ | vapor pressure over hexagonal ice: the Murphy-Koop form ln p = b0 + b1/T + b2 ln T + b3 T (claim murphy_2005_322a-c006) least-squares fitted to the five Table C1 values (claim murphy_2005_322a-c014), step S1 | $\mathrm{Pa}$ | 0.16 | introduced |
| $b_0$ | fitted coefficient 9.5836747 of the p_ice form (S1); appears in result_expr only as its number | 1 | 9.58 | introduced |
| $b_1$ | fitted coefficient -5723.8997 K of the p_ice form (S1); appears in result_expr only as its number times T_u | $\mathrm{K}$ | -5.72e+03 | introduced |
| $b_2$ | fitted coefficient 3.524435 of the p_ice form (S1); appears in result_expr only as its number | 1 | 3.52 | introduced |
| $b_3$ | fitted coefficient -0.007268286 K^-1 of the p_ice form (S1); appears in result_expr only as its number over T_u | $\mathrm{K^{-1}}$ | -0.00727 | introduced |
| $p_u$ | unit pressure 1 Pa (Murphy's p is in Pa, claim murphy_2005_322a-c002) | $\mathrm{Pa}$ | 1 | introduced |
| $T_u$ | unit temperature 1 K (Murphy's T is in K, claim murphy_2005_322a-c002) | $\mathrm{K}$ | 1 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density over flat ice m_w p_ice/(k_B T) | $\mathrm{kg\,m^{-3}}$ | 6.1e-07 | introduced |
| $D_v(T)$ | diffusivity of water vapor in air D_F (p_0/p_g)(T/T_F)^alpha_D (S2) | $\mathrm{m^{2}\,s^{-1}}$ | 1.18e-05 | introduced |
| $D_F$ | anchor diffusivity 2e-5 m^2/s, claim fourteau_2021_70f7-c002 (Table D1) | $\mathrm{m^{2}\,s^{-1}}$ | 2e-05 | introduced |
| $T_F$ | temperature at which D_F applies, 258 K: Fourteau's mean simulation temperature, claim fourteau_2021_70f7-c003, used under assumption A4 | $\mathrm{K}$ | 258 | introduced |
| $\alpha_D$ | temperature exponent 1.81 of the diffusivity, claim massman_1998_f7c2-c006, in the Eq. (1) form of claims massman_1998_f7c2-c005 and -c011 | 1 | 1.81 | introduced |
| $p_0$ | reference pressure of D_F, 101325 Pa (1 atm), assumption A4 | $\mathrm{Pa}$ | 1.01e+05 | introduced |
| $p_g$ | gas pressure in the pores, 101325 Pa (parameters.json) | $\mathrm{Pa}$ | 1.01e+05 | introduced |
| $T_{K0}$ | 273.15 K, the kelvin value of 0 C, claim massman_1998_f7c2-c011 (T0 = 273.15 K, T in K); the temperature range is [T_K0 - 80 K, T_K0] | $\mathrm{K}$ | 273 | introduced |
| $d_0(T)$ | capillary length gamma_iv m_w/(rho_i k_B T) | $\mathrm{m}$ | 1.33e-09 | introduced |
| $\beta_{sub}(T)$ | Hertz-Knudsen coefficient sqrt(2 pi m_w/(k_B T))/alpha_c | $\mathrm{s\,m^{-1}}$ | 8.4 | introduced |
| $\lambda_c(T)$ | coupling constant sqrt2 W/(6 d_0) (S041 R1) | 1 | 29 | introduced |
| $\tau_\phi^{S041}(T)$ | relaxation time of S041 R2, depends on W | $\mathrm{s}$ | 2.6e+05 | introduced |
| $Q(s)$ | fitted travelling-wave ratio 1 + 1.9582 s^2 - 7.5986 s^4 + 24.7965 s^6 - 34.8477 s^8 for \|s\| <= 0.5 (S049 S5) | 1 | 1.1 | introduced |
| $S_m(p)$ | clamped pointwise sharpening 0.5(2 Min(Max(p,0),1/2))^m - 0.5(2 - 2 Max(Min(p,1),1/2))^m + 0.5, m = m_sh (S049 S7); depends on ell_s and xi_g through m_sh | 1 | 0.5 | introduced |
| $\Delta_{sl}(b)$ | wall shift in a slab of thickness b after smoothing: b/2 - ell_s arccosh(e^{b/(2 ell_s)}/2), written with log and sqrt (explicit form of S049 b_th) | $\mathrm{m}$ | 8e-08 | introduced |
| $G_{lk}(b)$ | upper bound of the leak conductance ratio through a grain of thickness b: (x/m) 2^(m-1) e^(-x/2) sqrt(m/(2 pi)), x = b/xi_g, m = m_sh (S049 S9 with B_m >= sqrt(2 pi/m)) | 1 | 0.001 | introduced |
| $m$ | sharpening exponent ell_s/xi_g (5.457 at the value rule) | 1 | 5.46 | introduced |
| $\ell_s$ | smoothing length of psi_s (numerical length, 3.89 h) | $\mathrm{m}$ | 6.43e-07 | introduced |
| $\xi_g$ | width of the sharpened wall indicator psi_w (numerical length, 0.7129 h) | $\mathrm{m}$ | 1.18e-07 | introduced |
| $W$ | ice-gas interface width (numerical length, value rule W = h) | $\mathrm{m}$ | 1.65e-07 | introduced |
| $h$ | mesh spacing; 0.165184 um at budget equality (entry 18) | $\mathrm{m}$ | 1.65e-07 | introduced |
| $a_{at}$ | anti-trapping coefficient 1/sqrt2 (S041 R3) | 1 | 0.707 | introduced |
| $a_k$ | thin-interface kinetic constant 0.5539003 (S041 R4) | 1 | 0.554 | introduced |
| $s_{cap}$ | clip of the tilt and range of the Q fit, 0.5 (S049); also the allowed tilt in bound entry 2 | 1 | 0.5 | introduced |
| $\epsilon_v$ | vapor limiter threshold (S039), 1e-3 | 1 | 0.001 | introduced |
| $\epsilon_g$ | gradient regularization of the anti-trapping normal and of the wall weight; no lower bound (known limit); upper bounds in entries 19 and 20; value rule 1e-3/W (my choice) | $\mathrm{m^{-1}}$ | 6e+03 | introduced |
| $\delta_w$ | storage-weight regularization (S043), 1e-6 | 1 | 1e-06 | introduced |
| $\cos\theta$ | cosine of the prescribed contact angle (run condition) | 1 | 0 | introduced |
| $\sin\theta$ | sine of the prescribed contact angle (run condition) | 1 | 1 | introduced |
| $\gamma_{iv}$ | ice-vapor surface energy (parameters.json) | $\mathrm{J\,m^{-2}}$ | 0.109 | introduced |
| $m_w$ | mass of a water molecule (parameters.json) | $\mathrm{kg}$ | 2.99e-26 | introduced |
| $\rho_i$ | ice density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $k_B$ | Boltzmann constant (parameters.json) | $\mathrm{J\,K^{-1}}$ | 1.38e-23 | introduced |
| $\alpha_c$ | condensation coefficient (run condition, 1e-4 to 1) | 1 | 0.001 | introduced |
| $k_i$ | ice conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 2.29 | introduced |
| $k_a$ | air conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 0.02 | introduced |
| $k_r$ | grain conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.7 | introduced |
| $c_i$ | ice specific heat (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 1.96e+03 | introduced |
| $\rho_r$ | grain density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 2.9e+03 | introduced |
| $c_r$ | grain specific heat (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 840 | introduced |
| $C_g$ | volumetric heat capacity of pore air p_g M_a c_a/(N_A k_B T_0) (S038) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.91e+03 | introduced |
| $M_a$ | molar mass of dry air (parameters.json) | $\mathrm{kg\,mol^{-1}}$ | 0.029 | introduced |
| $c_a$ | specific heat of air (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 1.04e+03 | introduced |
| $N_A$ | Avogadro constant (parameters.json) | $\mathrm{mol^{-1}}$ | 6.02e+23 | introduced |
| $L_{sub}$ | latent heat of sublimation (parameters.json) | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $T_0$ | energy reference temperature, the run temperature (S038/S039) | $\mathrm{K}$ | 200 | introduced |
| $\psi_s$ | field psi_s(x,y,z,t): smoothed pore indicator, time independent | 1 | 1 | introduced |
| $\phi$ | field phi(x,y,z,t): ice phase field (1 ice, 0 gas); 0 inside grains | 1 | 0.5 | introduced |
| $\phi_t$ | field phi_t(x,y,z,t) = d phi/dt; 0 inside grains | $\mathrm{s^{-1}}$ | 1e-05 | introduced |
| $\rho_v$ | field rho_v(x,y,z,t): vapor density per gas volume; frozen at its initial value inside grains | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $T$ | field T(x,y,z,t): temperature | $\mathrm{K}$ | 200 | introduced |
| $P_m$ | geometry input pore_mask(x,y,z), 1 in pore, 0 in grain | 1 | 1 | introduced |
| $f_{ice,0}$ | gridded initial ice volume fraction per total volume, f_ice0(x,y,z) | 1 | 0.4 | introduced |
| $\phi_0$ | initial phase field phi_0(x,y,z) = Min(1, f_ice0/w) | 1 | 0.4 | introduced |
| $\psi_w$ | sharpened wall indicator S_m(psi_s), function of (x,y,z,t) | 1 | 1 | introduced |
| $w$ | storage weight delta_w + (1 - delta_w) psi_w, function of (x,y,z,t) | 1 | 1 | introduced |
| $U_v$ | supersaturation rho_v/rho_vs(T) - 1, function of (x,y,z,t) | 1 | 0.005 | introduced |
| $\bar s$ | clipped tilt Min(Max(lam_c U_v, -s_cap), s_cap), function of (x,y,z,t) | 1 | 0.2 | introduced |
| $\tau_\phi$ | relaxation time tau_S041(T)/Q(s_bar), function of (x,y,z,t) | $\mathrm{s}$ | 2.4e+05 | introduced |
| $r_\phi$ | ice growth rate Max(0, phi_t), function of (x,y,z,t) | $\mathrm{s^{-1}}$ | 1e-05 | introduced |
| $G_{lim}$ | growth limiter r_phi Max(0, eps_v rho_vs/rho_v - 1), function of (x,y,z,t) | $\mathrm{s^{-1}}$ | 0 | introduced |
| $\sigma_v$ | vapor-availability factor Min(1, rho_v/(eps_v rho_vs)), function of (x,y,z,t) | 1 | 1 | introduced |
| $q_\phi$ | regularized inverse gradient norm 1/sqrt(\|grad phi\|^2 + eps_grad^2), function of (x,y,z,t) | $\mathrm{m}$ | 2.3e-07 | introduced |
| $g_\psi$ | squared gradient \|grad psi_w\|^2, function of (x,y,z,t) | $\mathrm{m^{-2}}$ | 1e+13 | introduced |
| $A_\psi$ | regularized wall weight g_psi/sqrt(g_psi + eps_grad^2), equal to \|grad psi_w\| as eps_grad -> 0, function of (x,y,z,t) | $\mathrm{m^{-1}}$ | 3e+06 | introduced |
| $J_{at}$ | anti-trapping factor sigma_v a_at W (rho_i - rho_v) phi_t q_phi; the anti-trapping flux is J_at grad phi; function of (x,y,z,t) | $\mathrm{kg\,m^{-1}\,s^{-1}}$ | 1e-12 | introduced |
| $D_g$ | gas-weighted diffusion factor D_v(T)(1 - phi)/T, function of (x,y,z,t) | $\mathrm{m^{2}\,s^{-1}\,K^{-1}}$ | 3e-08 | introduced |
| $J_x$ | x component of the water flux per gas-weighted area, -D_g d_x(T rho_v) + J_at d_x phi | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $J_y$ | y component of the water flux, as J_x | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $J_z$ | z component of the water flux, as J_x | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $k_v$ | conductivity w phi k_i + w(1-phi) k_a + (1-w) k_r, function of (x,y,z,t) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.2 | introduced |
| $C_v$ | volumetric heat capacity w phi rho_i c_i + w(1-phi) C_g + (1-w) rho_r c_r, function of (x,y,z,t) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1e+06 | introduced |
| $F_{wet}$ | wetting term sqrt2 W cos_theta phi(1-phi) A_psi, function of (x,y,z,t) | 1 | 0.1 | introduced |
| $F_{tilt}$ | tilt (driving-force) term psi_w lam_c 30 phi^2 (1-phi)^2 U_v, function of (x,y,z,t) | 1 | 0.2 | introduced |
| $T_b$ | run temperature at which bound entry 2 is evaluated; the entry must hold at every run temperature in [T_K0 - 80 K, T_K0] (it binds at 193.15 K, S15) | $\mathrm{K}$ | 193 | introduced |
| $U_{i,max}$ | largest interface supersaturation in a simulation (S14 table) | 1 | 0.008 | introduced |
| $\epsilon_\chi$ | allowed (W chi)^2 error (S048), 0.04 | 1 | 0.04 | introduced |
| $R_{min}$ | smallest ice radius of curvature to represent | $\mathrm{m}$ | 2.5e-06 | introduced |
| $\epsilon_q$ | allowed relative heat or vapor flux error across a gas layer, 0.05 | 1 | 0.05 | introduced |
| $\ell_T$ | thinnest gas layer carrying a heat or vapor flux | $\mathrm{m}$ | 2.5e-05 | introduced |
| $J_k$ | ice-air jump coefficient ln(k_i/k_a)/sqrt2 = 3.352 (S042) | 1 | 3.35 | introduced |
| $G_g$ | gas-gradient coefficient 3.3612 (S042) | 1 | 3.36 | introduced |
| $c_W$ | mesh-rule factor W >= c_W h, 1 (S048) | 1 | 1 | introduced |
| $m_{ra}$ | grain-air interface-resistance coefficient 3.7532 (S043) | 1 | 3.75 | introduced |
| $b_{min}$ | thinnest grain, grain neck or pore throat | $\mathrm{m}$ | 5e-06 | introduced |
| $\epsilon_{leak}$ | allowed leak conductance ratio, 0.01 | 1 | 0.01 | introduced |
| $\epsilon_c$ | allowed relative contact-length error, 0.1 (S047) | 1 | 0.1 | introduced |
| $\ell_c$ | smallest ice-grain contact length to represent | $\mathrm{m}$ | 7e-06 | introduced |
| $\chi_c$ | ice-surface curvature at a contact line | $\mathrm{m^{-1}}$ | 2e+05 | introduced |
| $\epsilon_\theta$ | allowed contact-angle error, 2 degrees = 0.0349 rad | 1 | 0.0349 | introduced |
| $C_Y$ | Yu-trend angle-error coefficient 0.5848 (S048) | 1 | 0.585 | introduced |
| $c_\xi$ | mesh-rule factor xi_g >= c_xi h, 0.7129 (S048) | 1 | 0.713 | introduced |
| $\epsilon_\kappa$ | allowed xi_g kappa_g, 0.05 (S049) | 1 | 0.05 | introduced |
| $\kappa_{g,max}$ | largest grain-surface curvature, 1/(2.5 um) (S049) | $\mathrm{m^{-1}}$ | 4e+05 | introduced |
| $h_{vox}$ | step height of the mask staircase (h for a 0/1 mask, 0 for area fractions) | $\mathrm{m}$ | 1.65e-07 | introduced |
| $A_{st}$ | wall-tilt fit coefficient 0.5054 rad (S049 S6) | 1 | 0.505 | introduced |
| $b_{st}$ | wall-tilt fit exponent 0.6801 (S049 S6) | 1 | 0.68 | introduced |
| $\epsilon_s$ | allowed staircase wall tilt, 2 degrees | 1 | 0.0349 | introduced |
| $\delta_g$ | allowed wall shift from smoothing, h/2 (S049) | $\mathrm{m}$ | 8.26e-08 | introduced |
| $\delta_{max}$ | upper limit 1e-5 of delta_w (S048) | 1 | 1e-05 | introduced |
| $N_f$ | number of unknown fields, 5 | 1 | 5 | introduced |
| $L_x$ | sample length in x, 90 um | $\mathrm{m}$ | 9e-05 | introduced |
| $L_y$ | sample length in y, 48 um | $\mathrm{m}$ | 4.8e-05 | introduced |
| $N_u$ | unknown budget 8 x 100000 | 1 | 8e+05 | introduced |
| $\epsilon_{at}$ | allowed relative error of the integrated anti-trapping flux from eps_grad, 0.01 (my choice) | 1 | 0.01 | introduced |
| $\epsilon_M$ | allowed relative ice-mass error of the initial map, 0.01 (my choice) | 1 | 0.01 | introduced |
| $\ell_{ic}$ | initial ice volume per ice-grain contact area (thickness of ice resting on grains) | $\mathrm{m}$ | 1e-05 | introduced |
| $E_{at}$ | relative loss of the integrated anti-trapping flux across a flat interface caused by eps_grad | 1 | 0.0016 | introduced |
| $E_\psi$ | relative loss of the integrated wall weight across a flat wall caused by eps_grad | 1 | 0.0014 | introduced |
| $\Delta M_0$ | ice mass lost by the clip in phi_0 per unit ice-grain contact area | $\mathrm{kg\,m^{-2}}$ | 5.4e-05 | introduced |
| $d$ | signed distance from a flat grain wall, positive into the pore | $\mathrm{m}$ | 1e-07 | introduced |
| $H(d)$ | Heaviside step, 1 in the pore | 1 | 1 | introduced |
| $U_i$ | interface supersaturation of a kinetics-limited surface in the sample (S049 S1) | 1 | 0.008 | introduced |
| $\gamma_T$ | d ln rho_vs/dT = -b1/T^2 + (b2 - 1)/T + b3 | $\mathrm{K^{-1}}$ | 0.159 | introduced |
| $\ell_k$ | kinetic length beta_sub D_v | $\mathrm{m}$ | 9.9e-05 | introduced |
| $\ell_p$ | pore-scale diffusion distance, 10 um (S048 A5) | $\mathrm{m}$ | 1e-05 | introduced |
| $\Delta T_p$ | temperature difference across one pore, 1 K x ell_p/90 um | $\mathrm{K}$ | 0.111 | introduced |
| $\max$ | maximum function (model-format function) | 1 | 1 | introduced |
| $\min$ | minimum function (model-format function) | 1 | 1 | introduced |
| $|\cdot|$ | absolute value (model-format function) | 1 | 1 | introduced |
| $\exp$ | exponential (model-format function) | 1 | 1 | introduced |
| $\ln$ | natural logarithm (model-format function) | 1 | 1 | introduced |
| $\sqrt{\cdot}$ | square root (model-format function) | 1 | 1 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from $-80$ to $0\,^\circ$C with differences of order 1 K; $\alpha_c\in[10^{-4},1]$; $\theta\in[20^\circ,160^\circ]$ (task.json, parameters.json).
- **A2.** A2: Given: the S050 equations (the S041 coefficients, S046 wetting, the S049 $\tau_\phi(T,U)$ and $\psi_s$ changes) and the S049 bound tuple. The S056 answer is not in my inputs, so its scope is rebuilt from the work order text and S050.
- **A3.** A3: The Murphy-Koop form (claim murphy_2005_322a-c006), least-squares fitted to the Table C1 values (claim murphy_2005_322a-c014), represents $p_{ice}$ on $[193.15,273.15]$ K. Units are K and Pa (claim c002).
- **A4.** A4: Fourteau's $D_F=2\times10^{-5}$ m$^2$/s (claim fourteau_2021_70f7-c002) holds at their mean simulation temperature $T_F=258$ K (claim c003) and at $p_0=1$ atm. It is scaled with Massman's Eq. (1) form (claims massman_1998_f7c2-c005, -c011) and $\alpha_D=1.81$ (claim -c006).
- **A5.** A5: The value rule and tolerances of S048/S049: $W=h$, $\xi_g=0.7129h$, $\ell_s=3.89h$, $h=0.165184\,\mu$m, $s_{cap}=0.5$, $\ell_p=10\,\mu$m, 1 K per 90 $\mu$m. New tolerances, my choice: $\epsilon_{at}=\epsilon_M=0.01$.
- **A6.** A6: The gridded initial ice is consistent with the geometry: $f_{ice,0}\le H(d)$ (no ice in grain voxels), and walls are locally flat on the scale $\xi_g$.
- **A7.** A7: Classical solutions with $\phi_0\in[0,1]$ and $\rho_v(\cdot,0)\ge0$ (S039 A5).

## Derivation

### S1. Saturation density from the Table C1 fit

The answer to S054.Q3 is to take $\rho_{vs}$ from passing claims only. The Eq. (7) coefficients (claim c001) failed their quote check. The functional form (c006) and the Table C1 values (c014) passed. So I fit $b_0..b_3$ of the form to the five Table C1 rows by least squares in $\ln p$, then use the ideal-gas density.

$$
\ln\frac{p_{ice}}{p_u}=b_0+\frac{b_1}{T}+b_2\ln\frac{T}{T_u}+b_3T,\ (b_0,b_1,b_2,b_3)=(9.5836747,-5723.8997\,T_u,3.524435,-0.007268286/T_u),\quad\rho_{vs}(T)=\frac{m_wp_{ice}(T)}{k_BT}
$$

*Uses:* given, A3. *Operation:* least-squares fit of the c006 form to the c014 table; ideal-gas law. *Checked by:* `check_s1` in `scratch/check.py`: S1: b0=9.5836747 b1=-5723.8997 b2=3.524435 b3=-0.007268286 ; rel. residuals at 150,180,210,240,273.16 K = -2.0e-07, +1.0e-06, -1.9e-06, +1.5e-06, -4.1e-07 ; rho_vs(193.15, 233.15, 273.15 K) = 6.1483e-07, 1.1936e-04, 4.8479e-03 kg/m3 ; diagnostic max |fit/Eq7 - 1| on [193.15, 273.15] K = 1.2e-05

### S2. Diffusivity anchored on Fourteau

This is the S054.Q4 answer. $D_F=2\times10^{-5}$ m$^2$/s (fourteau c002) is taken at $T_F=258$ K (c003) and 1 atm (A4). It is scaled with Massman's Eq. (1) form (c005, c011) and $\alpha_D=1.81$ (c006). As a diagnostic, Massman's 0.2178 cm$^2$/s (claims whose quote check failed, not cited) lies 1.8% below this law at every $T$. I record that as a known limit.

$$
D_v(T)=D_F\frac{p_0}{p_g}\Big(\frac{T}{T_F}\Big)^{\alpha_D},\quad D_v(193.15,233.15,273.15\,\mathrm K)=(1.184,1.665,2.218)\times10^{-5}\,\mathrm{m^2s^{-1}}
$$

*Uses:* given, A4. *Operation:* substitute $D(0,1)\to D_F$, $T_0\to T_F$ in Massman Eq. (1). *Checked by:* `check_s2` in `scratch/check.py`: S2: D_v(193.15, 233.15, 258, 273.15 K) = 1.1843e-05, 1.6650e-05, 2.0000e-05, 2.2176e-05 m2/s ; D_v(T_F) = D_F exactly: True ; Massman-form diagnostic: D_F / Massman(258 K) - 1 = +0.0182 (same at every T: +0.0182, +0.0182)

### S3. Temperature range in kelvin

This is the S054.Q5 answer. The kelvin offset 273.15 K is cited from massman_1998_f7c2-c011, which states $T_0=273.15$ K with $T$ in K. The brief's range of $-80$ to $0\,^\circ$C becomes the interval at which every bound table is evaluated.

$$
T\in[T_{K0}-80\,\mathrm K,\ T_{K0}]=[193.15,\ 273.15]\,\mathrm K
$$

*Uses:* given, A1. *Operation:* unit conversion with $T_{K0}$. *Checked by:* `check_s3` in `scratch/check.py`: S3: T_lo = T_K0 - 80 = 193.15 K ; T_hi = T_K0 = 273.15 K ; T_hi - T_m(parameters, 0 C) = 0.00 K

### S4. Coefficient functions of W and T

The S041 coefficients are written as explicit point functions of a dummy temperature $T_K$. Every function that depends on $W$ is then defined in its own entry. $\lambda_c$ is defined through $d_0$, and that equals the S041 form exactly.

$$
d_0=\frac{\gamma_{iv}m_w}{\rho_ik_BT},\ \beta_{sub}=\frac{\sqrt{2\pi m_w/(k_BT)}}{\alpha_c},\ \lambda_c=\frac{\sqrt2W}{6d_0},\ \tau_\phi^{S041}=\frac{W^2}{\rho_{vs}d_0}\Big[\rho_i\beta_{sub}+a_k(\rho_i-\rho_{vs})\frac{W}{D_v}\Big]
$$

*Uses:* S1, S2, given. *Operation:* substitute S1 and S2 into S041 R1 and R2. *Checked by:* `check_s4` in `scratch/check.py`: S4: lam_c - S041 form = 0 ; T=193.15,a=0.0001: lam=29.26 tau41=2.574e+06s | T=193.15,a=0.001: tau41=2.576e+05s | T=193.15,a=1: tau41=4.942e+02s | T=233.15,a=0.001: lam=35.32 tau41=1.457e+03s | T=273.15,a=0.001: lam=41.38 tau41=3.884e+01s | T=273.15,a=1: tau41=6.149e-02s

### S5. U-dependent relaxation time from named parts

The S049 relaxation time is split into named pieces, each in its own entry: $U_v$, the clipped tilt $\bar s$, and $Q$. On $|s|\le\tfrac12$ we have $Q\ge1$, so $\tau_\phi>0$, and $\tau_\phi=\tau_\phi^{S041}$ at $U_v=0$.

$$
U_v=\frac{\rho_v}{\rho_{vs}(T)}-1,\ \bar s=\min(\max(\lambda_cU_v,-s_{cap}),s_{cap}),\ \tau_\phi=\frac{\tau_\phi^{S041}(T)}{Q(\bar s)},\ Q(s)=1+1.9582s^2-7.5986s^4+24.7965s^6-34.8477s^8
$$

*Uses:* S4, given. *Operation:* substitute S4 into S049 S5. *Checked by:* `check_s5` in `scratch/check.py`: S5: min Q on [-0.5,0.5] = 1.000000 ; tau(U=0)/tau41=1.000000 at all six (T, alpha_c) ; tau(U=-1) from 4.858e-02 s to 2.033e+06 s

### S6. Growth limiter with the ice growth rate r_phi

This is the S056 answer that names $r_\phi$ as the ice growth rate. The S039 limiter is rebuilt from it. When $\rho_v<\epsilon_v\rho_{vs}$ and the ice grows, the effective rate is scaled by $\epsilon_v\rho_{vs}/\rho_v$. Otherwise the model is unchanged.

$$
r_\phi=\max(0,\phi_t),\ G_{lim}=r_\phi\max\Big(0,\frac{\epsilon_v\rho_{vs}}{\rho_v}-1\Big),\ \sigma_v=\min\Big(1,\frac{\rho_v}{\epsilon_v\rho_{vs}}\Big)
$$

*Uses:* S1, given. *Operation:* rename $\max(\phi_t,0)$ as $r_\phi$ in the S039 limiter. *Checked by:* `check_s6` in `scratch/check.py`: S6: G_lim = 0 and sigma_v = 1 whenever rho_v >= eps_v rho_vs, and G_lim = 0 whenever phi_t <= 0: True ; growth branch phi_t + G_lim - phi_t eps_v rho_vs/rho_v = 0

### S7. Wall indicator, sharpening and weight

These are the S049 constructions, each as its own entry. $S_m$ depends on $\ell_s$ and $\xi_g$ through $m=\ell_s/\xi_g$. On a flat wall $S_m(\psi_s)$ equals the $\xi_g$ profile, and the clamp keeps $\psi_w\in[0,1]$.

$$
\psi_s-\nabla\cdot(\ell_s^2\nabla\psi_s)=P_m,\ \psi_w=S_m(\psi_s),\ m=\frac{\ell_s}{\xi_g},\ w=\delta_w+(1-\delta_w)\psi_w
$$

*Uses:* given. *Operation:* substitute S049 S7. *Checked by:* `check_s7` in `scratch/check.py`: S7: m_sh = ell_s/xi_g = 5.4566 ; flat wall S_sh(psi_s) - xi_g profile max = 1.1e-16 ; clamped range in [0,1]: True ; w in [delta_w, 1]: True

### S8. Regularized normal and wall weight; their errors

$|\nabla\phi|$ in the anti-trapping normal and $|\nabla\psi_w|$ in the wetting term are regularized so that both vanish at zero gradient. On the flat profiles the integrated losses are $E_{at}\le\frac{\pi}{2}\epsilon_gW$ (numerical supremum 1.567; the leading term $\sqrt2\epsilon_gW$ is not an upper bound, a finding) and exactly $E_\psi=2\xi_g(g_m+\epsilon_g-\sqrt{g_m^2+\epsilon_g^2})\le2\xi_g\epsilon_g$, where $g_m=1/(2\xi_g)$. A loss $E_\psi$ shifts the angle by $E_\psi|\cos\theta|/\sin\theta$ at leading order. There is no lower bound on $\epsilon_g$ (S056 answer). Its value rule is $\epsilon_g=10^{-3}/W$, my choice.

$$
q_\phi=\frac{1}{\sqrt{|\nabla\phi|^2+\epsilon_g^2}},\ A_\psi=\frac{|\nabla\psi_w|^2}{\sqrt{|\nabla\psi_w|^2+\epsilon_g^2}};\ E_{at}=1-\int_0^1\frac{\sqrt2\phi(1-\phi)\,d\phi}{\sqrt{2\phi^2(1-\phi)^2+\epsilon_g^2W^2}}\le\frac{\pi}{2}\epsilon_gW,\ E_\psi\le2\xi_g\epsilon_g
$$

*Uses:* S7, given, A5. *Operation:* integrate the relative loss across the flat-interface and flat-wall profiles. *Checked by:* `check_s8` in `scratch/check.py`: sup E_at/(eps W) on [1e-4, 10] = 1.5670 at eps W = 0.121 ; <= pi/2: True ; S8: eps->0 limits: normal 0, wall weight 0 ; E_at vs sqrt2 eps W: 0.01: 1.455e-02 vs 1.414e-02 (all <=: False, so sqrt2 is only the leading term) ; E_psi - closed form = -1.7e-17, -1.1e-16, 0 ; leading term 2 u (u = eps xi)

### S9. Initial map and its ice-mass error

This is the S056 answer $\phi_0=\min(1,f_{ice,0}/w)$. With $f_{ice,0}\le H(d)$ (A6), mass is lost only where $f_{ice,0}>w$, on the pore side of a wall. There $1-w=(1-\delta_w)e^{-d/\xi_g}/2$. The loss per unit contact area is therefore at most $\rho_i(1-\delta_w)\xi_g/2$, and the relative error scales as $\xi_g/(2\ell_{ic})$: 0.59% at $\ell_{ic}=10\,\mu$m and 1.18% at 5 $\mu$m.

$$
\Delta M_0=\rho_i\int_0^\infty\max(0,f_{ice,0}-w)\,dd\le\rho_i\int_0^\infty(1-w)\,dd=\rho_i\frac{(1-\delta_w)\xi_g}{2},\quad\frac{\Delta M}{M}\le\frac{(1-\delta_w)\xi_g}{2\ell_{ic}}
$$

*Uses:* S7, A6. *Operation:* integrate $\max(0,f_{ice,0}-w)$ over the flat-wall profile. *Checked by:* `check_s9` in `scratch/check.py`: ell_ic=2um: 2.9440e-02 vs bound 2.9440e-02 ; 5um: 1.1776e-02 vs 1.1776e-02 ; 10um: 5.8882e-03 vs 5.8880e-03 (discretization 2e-4 relative) ; phi0 in [0,1]: True ; S9: per unit contact area deficit = xi*(1 - delta_w)/2

### S10. Field equations from the named parts

The five residuals are assembled from the named parts: $\mathbf J$ from $D_g$ and $J_{at}$, the wetting term $F_{wet}$ and the tilt term $F_{tilt}$. At $\epsilon_g=0$ they reproduce the S050 residuals $R_\phi$, $R_m$, $R_e$ at sample points.

$$
R_\phi=w\tau_\phi(\phi_t+G_{lim})-\nabla\cdot(\psi_wW^2\nabla\phi)+2\psi_w\phi(1-\phi)(1-2\phi)-F_{tilt}-F_{wet},\ R_m=-\partial_t[w(\rho_i\phi+(1-\phi)\rho_v)]-\nabla\cdot(\psi_w\mathbf J),\ R_e=-\partial_t[C_v(T-T_0)+L_{sub}w(1-\phi)\rho_v]-\nabla\cdot(-k_v\nabla T+L_{sub}\psi_w\mathbf J)
$$

*Uses:* S4, S5, S6, S7, S8, given. *Operation:* substitute S4-S8 into S050 R_phi, R_m, R_e. *Checked by:* `check_s10` in `scratch/check.py`: S10: (mine at eps_grad = 0) - S050 for R_phi, R_m, R_e at 3 points: -5.6e-17, 0.0e+00, 0.0e+00, 4.2e-17, 0.0e+00, -2.8e-17, 5.6e-17, 5.6e-17, -7.9e-16

### S11. 4.3: conservation with the regularization

$\epsilon_g$ enters only inside fluxes and $R_\phi$, so $R_m$ and $R_e$ remain pure divergence laws. A periodic sample with $\epsilon_g>0$ integrates to roundoff.

$$
\frac{d}{dt}\int_\Omega w(\rho_i\phi+(1-\phi)\rho_v)\,dV=-\oint_{\partial\Omega}\psi_w\mathbf J\cdot\boldsymbol\nu\,dA
$$

*Uses:* S10. *Operation:* integrate over $\Omega$, divergence theorem. *Checked by:* `check_s11` in `scratch/check.py`: S11: periodic sample with eps_grad = 1e3 1/m: sum d_x(psi J) dx = -3.17e-28 (scale 5.5e-12) ; sum d_x F_E dx = -8.72e-17 (scale 4.1e-01)

### S12. 4.8: bounds unchanged

The S050 S7 first-touch arguments need the reaction, tilt and wetting terms to vanish at $\phi\in\{0,1\}$, $\tau_\phi>0$, and $J_{at}=0$ at $\rho_v=0$. All three hold for any $\epsilon_g$, because $\sigma_v(0)=0$.

$$
F_{tilt},F_{wet},\psi_wf'(\phi)\big|_{\phi\in\{0,1\}}=0,\quad J_{at}\big|_{\rho_v=0}=0,\quad\tau_\phi>0
$$

*Uses:* S5, S6, S8, A7. *Operation:* evaluate the terms at the touch states. *Checked by:* `check_s12` in `scratch/check.py`: S12: reaction/tilt/wetting at phi=0,1: [(0, 0), (0, 0), (0, 0)] ; sigma_v(rho_v=0) = 0 ; J_at(rho_v=0) = 0 ; tau_phi > 0: True

### S13. Units of every entry

Every term of every entry is checked recursively: the arguments of $\exp$ and $\log$ must be dimensionless and the arguments of $\max$ and $\min$ must match. This uses SymPy unit symbols kg, m, s and K in place of pint.

$$
[R_{\psi_s}]=[R_\phi]=1,\ [R_{\phi_t}]=\mathrm s^{-1},\ [R_m]=\mathrm{kg\,m^{-3}s^{-1}},\ [R_e]=\mathrm{W\,m^{-3}}
$$

*Uses:* S1, S2, S4, S10. *Operation:* dimensional evaluation of each term. *Checked by:* `check_s13` in `scratch/check.py`: S13: every term of every entry has consistent units: True ; R_psis=[1], R_phit=[1/s], R_phi=[1], R_m=[kg/(m**3*s)], R_e=[kg/(m*s**3)], R_init=[1] ; bound entries: m, m, m, m, m, m, 1, m, m, m, m, m, m, m, m, m, 1, 1, 1/m, 1, m

### S14. Tilt table over T and alpha_c with the new laws

I re-evaluate the S049 interface tilt with the S1 and S2 laws. The tilt is largest at 193.15 K and $\alpha_c=10^{-4}$, with $s=0.256$, below the cap of 0.5.

$$
s=\lambda_cU_i:\ 0.2563,0.2352,0.0025\ (193.15\,\mathrm K;\ \alpha_c=10^{-4},10^{-3},1),\ 0.1798,0.1700,0.0028\ (273.15\,\mathrm K)
$$

*Uses:* S1, S2, S4, A5. *Operation:* evaluate $U_i=\frac{\gamma_T\Delta T_p}{2}\frac{\ell_k}{\ell_k+\ell_p}$, $s=\lambda_cU_i$ on the grid. *Checked by:* `check_s14` in `scratch/check.py`: S14: T=193.15,a=0.0001: gT=0.1592 Ui=8.758e-03 s=0.2563 | a=0.001: s=0.2352 tau=2.365e+05 | a=1: s=0.0025 | T=233.15: s=0.2120, 0.1981, 0.0027 | T=273.15: s=0.1798, 0.1700, 0.0028 ; largest s = 0.2563 at (193.15, 1e-4) (cap 0.5)

### S15. 4.9: bound tuple and tables over T, alpha_c and theta

I make the S049 entries explicit. $b_{th}$ becomes $\Delta_{sl}(b_{min})\le\delta_g$. The leak root uses the lower bound $B_m\ge\sqrt{2\pi/m}$ (because $\mathrm{sech}\,y\ge e^{-y^2/2}$), which is conservative by 4.6%. I add entries 19-21 from S8 and S9. Every entry holds on the grid except entry 18, which sits at equality, the value rule. At $\ell_{ic}=5\,\mu$m, entry 21 fails by 0.018 $\mu$m.

$$
\Big(\dots,G_{lk}(b_{min})-\epsilon_{leak},\dots,\Delta_{sl}(b_{min})-\delta_g,\dots,\epsilon_g-\frac{2\epsilon_{at}}{\pi W},\ 2\xi_g\epsilon_g|\cos\theta|-\epsilon_\theta\sin\theta,\ \xi_g-\frac{2\epsilon_M\ell_{ic}}{1-\delta_w}\Big)\le0
$$

*Uses:* S8, S9, S14, given, A5. *Operation:* evaluate the tuple on $T\times\alpha_c\times\theta$. *Checked by:* `check_s15` in `scratch/check.py`: S15: b_th 1.442 um (S049 1.442) ; x_leak 17.588 (S049 17.486) ; W bound (entry 2): 0.322, 0.351, 32.4 um at 193.15 K (alpha_c 1e-4,1e-3,1); 0.390, 0.417, 30.8 at 233.15; 0.460, 0.486, 29.6 at 273.15 ; only entry 18 > 0 (2.3e-10, roundoff at equality) ; theta 20..160: entries 8,9,10,20 all met ; eps_grad caps 3.854e+04 (anti-trapping), 5.394e+04 1/m (wetting, 20 deg) ; entry 21: +1.776e-08 m at 5 um, -8.224e-08 m at 10 um

### S16. Collected result

The tuple holds 15 coefficient entries, 20 named field parts, the 6 field and initial equations and 21 bounds. The check parses the printed string back, compares it with the built tuple, and looks for undeclared or reserved names. It is 5008 characters long; the longest entry has 431 characters.

$$
(R_{coef,1..15},R_{def,1..20},R_{\psi_s},R_{\phi_t},R_\phi,R_m,R_e,R_{init},B_{1..21})
$$

*Uses:* S1, S2, S4, S5, S6, S7, S8, S9, S10, S15. *Operation:* collect the entries. *Checked by:* `check_result` in `scratch/check.py`: parsed - built: max relative difference over entries = 3.0e-16 ; h = 0.165184 um ; RESULT: entries 62 (coef 15, field defs 20, main 6, bounds 21) ; parsed - built all zero: True ; undeclared [] ; reserved [] ; chars 5008 ; longest entry 431

## Result

$$
\begin{aligned}&\rho_{vs}=\frac{m_wp_{ice}}{k_BT},\ \ln\frac{p_{ice}}{p_u}=9.5836747-\frac{5723.8997\,T_u}{T}+3.524435\ln\frac{T}{T_u}-0.007268286\frac{T}{T_u},\ D_v=D_F\frac{p_0}{p_g}\Big(\frac{T}{T_F}\Big)^{\alpha_D},\ d_0=\frac{\gamma_{iv}m_w}{\rho_ik_BT},\ \lambda_c=\frac{\sqrt2W}{6d_0},\ \tau_\phi=\frac{\tau_\phi^{S041}(T)}{Q(\bar s)},\\&r_\phi=\max(0,\phi_t),\ G_{lim}=r_\phi\max\Big(0,\frac{\epsilon_v\rho_{vs}}{\rho_v}-1\Big),\ \sigma_v=\min\Big(1,\frac{\rho_v}{\epsilon_v\rho_{vs}}\Big),\ q_\phi=\frac{1}{\sqrt{|\nabla\phi|^2+\epsilon_{g}^2}},\ A_\psi=\frac{|\nabla\psi_w|^2}{\sqrt{|\nabla\psi_w|^2+\epsilon_g^2}},\\&J_{at}=\sigma_va_{at}W(\rho_i-\rho_v)\phi_tq_\phi,\ \mathbf J=-D_g\nabla(T\rho_v)+J_{at}\nabla\phi,\ F_{wet}=\sqrt2W\cos\theta\,\phi(1-\phi)A_\psi,\ F_{tilt}=\psi_w\lambda_c\,30\phi^2(1-\phi)^2U_v,\\&R_{\psi_s}=\psi_s-P_m-\nabla\cdot(\ell_s^2\nabla\psi_s)=0,\ R_{\phi_t}=\phi_t-\partial_t\phi=0,\ R_\phi=w\tau_\phi(\phi_t+G_{lim})-\nabla\cdot(\psi_wW^2\nabla\phi)+2\psi_w\phi(1-\phi)(1-2\phi)-F_{tilt}-F_{wet}=0,\\&R_m=-\partial_t[w(\rho_i\phi+(1-\phi)\rho_v)]-\nabla\cdot(\psi_w\mathbf J)=0,\ R_e=-\partial_t[C_v(T-T_0)+L_{sub}w(1-\phi)\rho_v]-\nabla\cdot(-k_v\nabla T+L_{sub}\psi_w\mathbf J)=0,\ \phi_0=\min(1,f_{ice,0}/w),\\&\big(\dots S049\ \text{entries }1\text{–}18\ \text{with explicit }G_{lk},D_{sl}\dots,\ \epsilon_g-\tfrac{2\epsilon_{at}}{\pi W},\ 2\xi_g\epsilon_g|\cos\theta|-\epsilon_\theta\sin\theta,\ \xi_g-\tfrac{2\epsilon_M\ell_{ic}}{1-\delta_w}\big)\le0\end{aligned}
$$

Graded SymPy form:

```
(-14525.698934831*T_K**3.524435*p_u*exp(-0.007268286*T_K/T_u - 5723.8997*T_u/T_K)/T_u**3.524435 + p_ice(T_K), rho_vs(T_K) - m_w*p_ice(T_K)/(T_K*k_B), -D_F*p_0*(T_K/T_F)**alpha_D/p_g + D_v(T_K), d_0(T_K) - gamma_iv*m_w/(T_K*k_B*rho_i), beta_sub(T_K) - 2.506628274631*sqrt(m_w)/(sqrt(T_K)*alpha_c*sqrt(k_B)), -sqrt(2)*W/(6*d_0(T_K)) + lam_c(T_K), -W**2*(W*a_k*(rho_i - rho_vs(T_K))/D_v(T_K) + rho_i*beta_sub(T_K))/(d_0(T_K)*rho_vs(T_K)) + tau_S041(T_K), 34.8477*s_K**8 - 24.7965*s_K**6 + 7.5986*s_K**4 - 1.9582*s_K**2 + Q_tw(s_K) - 1, -(2*Min(1/2, p_K))**m_sh/2 + (2 - 2*Max(1/2, Min(1, p_K)))**m_sh/2 + S_sh(p_K) - 1/2, -b_K/2 + ell_s*log(sqrt(exp(b_K/ell_s)/4 - 1) + exp(b_K/(2*ell_s))/2) + D_sl(b_K), -0.398942280401433*2**(m_sh - 1)*b_K*exp(-b_K/(2*xi_g))/(sqrt(m_sh)*xi_g) + G_lk(b_K), -ell_s/xi_g + m_sh, a_at - sqrt(2)/2, a_k - 0.5539003, C_g - M_a*c_a*p_g/(N_A*T_0*k_B), -S_sh(psi_s(x, y, z, t)) + psi_w(x, y, z, t), -delta_w - (1 - delta_w)*psi_w(x, y, z, t) + w_wt(x, y, z, t), U_v(x, y, z, t) - rho_v(x, y, z, t)/rho_vs(T(x, y, z, t)) + 1, s_bar(x, y, z, t) - Min(s_cap, Max(-s_cap, U_v(x, y, z, t)*lam_c(T(x, y, z, t)))), tau_phi(x, y, z, t) - tau_S041(T(x, y, z, t))/Q_tw(s_bar(x, y, z, t)), r_phi(x, y, z, t) - Max(0, phi_t(x, y, z, t)), G_lim(x, y, z, t) - r_phi(x, y, z, t)*Max(0, eps_v*rho_vs(T(x, y, z, t))/rho_v(x, y, z, t) - 1), sigma_v(x, y, z, t) - Min(1, rho_v(x, y, z, t)/(eps_v*rho_vs(T(x, y, z, t)))), q_phi(x, y, z, t) - 1/sqrt(eps_grad**2 + Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2), g_psi(x, y, z, t) - Derivative(psi_w(x, y, z, t), x)**2 - Derivative(psi_w(x, y, z, t), y)**2 - Derivative(psi_w(x, y, z, t), z)**2, A_psi(x, y, z, t) - g_psi(x, y, z, t)/sqrt(eps_grad**2 + g_psi(x, y, z, t)), -W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*q_phi(x, y, z, t)*sigma_v(x, y, z, t) + J_at(x, y, z, t), -(1 - phi(x, y, z, t))*D_v(T(x, y, z, t))/T(x, y, z, t) + D_g(x, y, z, t), D_g(x, y, z, t)*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), x) - J_at(x, y, z, t)*Derivative(phi(x, y, z, t), x) + J_x(x, y, z, t), D_g(x, y, z, t)*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), y) - J_at(x, y, z, t)*Derivative(phi(x, y, z, t), y) + J_y(x, y, z, t), D_g(x, y, z, t)*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), z) - J_at(x, y, z, t)*Derivative(phi(x, y, z, t), z) + J_z(x, y, z, t), -k_a*(1 - phi(x, y, z, t))*w_wt(x, y, z, t) - k_i*phi(x, y, z, t)*w_wt(x, y, z, t) - k_r*(1 - w_wt(x, y, z, t)) + k_v(x, y, z, t), -C_g*(1 - phi(x, y, z, t))*w_wt(x, y, z, t) - c_i*rho_i*phi(x, y, z, t)*w_wt(x, y, z, t) - c_r*rho_r*(1 - w_wt(x, y, z, t)) + C_v(x, y, z, t), -sqrt(2)*W*cos_theta*(1 - phi(x, y, z, t))*A_psi(x, y, z, t)*phi(x, y, z, t) + F_wet(x, y, z, t), -30*(1 - phi(x, y, z, t))**2*U_v(x, y, z, t)*lam_c(T(x, y, z, t))*phi(x, y, z, t)**2*psi_w(x, y, z, t) + F_tilt(x, y, z, t), -pore_mask(x, y, z) + psi_s(x, y, z, t) - Derivative(ell_s**2*Derivative(psi_s(x, y, z, t), x), x) - Derivative(ell_s**2*Derivative(psi_s(x, y, z, t), y), y) - Derivative(ell_s**2*Derivative(psi_s(x, y, z, t), z), z), phi_t(x, y, z, t) - Derivative(phi(x, y, z, t), t), 2*(1 - 2*phi(x, y, z, t))*(1 - phi(x, y, z, t))*phi(x, y, z, t)*psi_w(x, y, z, t) + (G_lim(x, y, z, t) + phi_t(x, y, z, t))*tau_phi(x, y, z, t)*w_wt(x, y, z, t) - F_tilt(x, y, z, t) - F_wet(x, y, z, t) - Derivative(W**2*psi_w(x, y, z, t)*Derivative(phi(x, y, z, t), x), x) - Derivative(W**2*psi_w(x, y, z, t)*Derivative(phi(x, y, z, t), y), y) - Derivative(W**2*psi_w(x, y, z, t)*Derivative(phi(x, y, z, t), z), z), -Derivative((rho_i*phi(x, y, z, t) + (1 - phi(x, y, z, t))*rho_v(x, y, z, t))*w_wt(x, y, z, t), t) - Derivative(J_x(x, y, z, t)*psi_w(x, y, z, t), x) - Derivative(J_y(x, y, z, t)*psi_w(x, y, z, t), y) - Derivative(J_z(x, y, z, t)*psi_w(x, y, z, t), z), -Derivative(L_sub*J_x(x, y, z, t)*psi_w(x, y, z, t) - k_v(x, y, z, t)*Derivative(T(x, y, z, t), x), x) - Derivative(L_sub*J_y(x, y, z, t)*psi_w(x, y, z, t) - k_v(x, y, z, t)*Derivative(T(x, y, z, t), y), y) - Derivative(L_sub*J_z(x, y, z, t)*psi_w(x, y, z, t) - k_v(x, y, z, t)*Derivative(T(x, y, z, t), z), z) - Derivative(L_sub*(1 - phi(x, y, z, t))*rho_v(x, y, z, t)*w_wt(x, y, z, t) + (-T_0 + T(x, y, z, t))*C_v(x, y, z, t), t), phi_0(x, y, z) - Min(1, f_ice0(x, y, z)/w_wt(x, y, z, 0)), -R_min*sqrt(eps_chi) + W, W - 3*sqrt(2)*s_cap*d_0(T_hi)/U_imax, W - ell_T*eps_q/(2*J_k*(-k_a/k_i + 1)), W - ell_T*eps_q/(2*G_g), -W + c_W*h_m, -ell_T*eps_q/(2*m_ra) + xi_g, -eps_leak + G_lk(b_min), 0.4901291*W - ell_c*eps_c*sin_theta + xi_g*Abs(cos_theta), 0.2235172*W**2*chi_c*cos_theta**2/(eps_th*sin_theta) - xi_g, xi_g - ell_c*eps_th*sin_theta/C_Y, c_xi*h_m - xi_g, -eps_kg/kappa_gmax + xi_g, -ell_s + xi_g, -ell_s + h_vox*(A_st/eps_s)**(1/b_st), -sqrt(2)*sqrt(delta_g)/sqrt(kappa_gmax) + ell_s, -delta_g + D_sl(b_min), -delta_max + delta_w, N_f*(L_x/h_m + 2)*(L_y/h_m + 2) - N_u, eps_grad - 0.636619772367581*eps_at/W, 2*eps_grad*xi_g*Abs(cos_theta) - eps_th*sin_theta, -2*ell_ic*eps_M/(1 - delta_w) + xi_g)
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Stefan flow (factor $1/(1-x_v)$ on the vapor flux) | $x_v$ is at most $6\times10^{-3}$ at 273.15 K and $5\times10^{-7}$ at 193.15 K (S050 S10), so the relative change is at most 0.6%. |
| Temperature dependence of $C_g$ | Over 1 K, $\Delta T/T\le5.2\times10^{-3}$ of $C_g$, and $C_g$ is about $10^{-3}$ of the ice heat capacity. Holding it constant keeps energy conservation exact. |
| Residual of the Table C1 fit and of the $Q(s)$ fit | The $p_{ice}$ fit residual is at most $1.9\times10^{-6}$ at the table points (S1), and the $Q$ fit residual at most $3.8\times10^{-4}$ of the speed (S049). Both are kept inside the model. |
| Diffusivity: unknown reference temperature of Fourteau's value, and extrapolation below $-20\,^\circ$C | Kept, not dropped. This is a known limit: the law sits 1.8% above Massman's (unverified) value at every $T$ (S2). Massman fitted only from $-20$ to $100\,^\circ$C (claim massman_1998_f7c2-c009), so the law is extrapolated below $-20\,^\circ$C. |
| Regularization error of $\epsilon_g$ | Kept in the model. At the value rule $\epsilon_g=10^{-3}/W$: $E_{at}\le1.6\times10^{-3}$, $E_\psi\le1.4\times10^{-3}$, and the angle error is at most 0.22$^\circ$ at 20$^\circ$ (S8). |
| Conservative leak bound ($B_m\ge\sqrt{2\pi/m}$) | It overestimates the leak by 4.6% at $m=5.46$, which moves the thin-grain limit from $17.49\xi_g$ to $17.59\xi_g$ (S15). |
| Initial ice-mass error of the clip in $\phi_0$ | A one-time loss of $\le\xi_g/(2\ell_{ic})$: 0.59% at $\ell_{ic}=10\,\mu$m (S9). Bound entry 21 makes it explicit. After $t=0$, mass is conserved exactly. |
| Linearized Gibbs-Thomson, surface energy and vapor heat capacity in the energy balance, thin-interface kinetic mismatch | These carry over from S050: at most $3.5\times10^{-4}$, $8\times10^{-4}$, 0.4% of $C_g$, and $2\times10^{-10}$ respectively. |

## Questions

- {'to': 'foreman', 'text': 'The S054 and S056 answers are not in my inputs. I rebuilt items (A)-(E) as: (A) rho_vs from the Table C1 fit and D_v from the Fourteau anchor (S1-S3); (B) the limiter with r_phi (S6); (C) the eps_grad regularization of the anti-trapping normal and the wall weight, with its bounds (S8); (D) the initial map phi_0 and its mass bound (S9); (E) the field equations, the 4.3/4.8 rechecks and the bound tables over T, alpha_c and theta (S10-S15). If S056 had a different item list, please pass the S056 answer.'}
- {'to': 'foreman', 'text': "The result_expr is 5008 characters: under 6000, but above the 3000 aim. The longest entry is 431 characters. The repeated '(x, y, z, t)' arguments alone take about 1600 characters. Going below 3000 would mean splitting the answer: field equations in one step, coefficient definitions and the bound tuple in another. Should I split it?"}
- {'to': 'foreman', 'text': 'Finding in S8: the leading-order anti-trapping regularization loss sqrt2 eps W is not an upper bound (the check shows E_at = 1.455e-2 > 1.414e-2 at eps W = 0.01). The numerical supremum of E_at/(eps W) is 1.567, so bound entry 19 uses pi/2. eps_grad still has no lower bound (known limit). Its value rule, 1e-3/W, is my choice.'}
- {'to': 'foreman', 'text': 'Initial-map mass error (S9, entry 21): at the value rule xi_g = 0.1178 um, a 1% tolerance needs ice at least 5.9 um thick per unit contact area. Thinner ice on grains loses more: 2.9% at 2 um. Options: accept and report; renormalize phi_0 near walls to conserve ice mass; or tighten xi_g for such initial states.'}
- {'to': 'foreman', 'text': "Sources: only passing claims are cited: murphy_2005_322a-c002, -c006, -c014; fourteau_2021_70f7-c002, -c003; massman_1998_f7c2-c005, -c006, -c009, -c011. Massman's 0.2178 cm2/s (c001, c002, c014) failed its quote check and appears only as the 1.8% diagnostic. My own parts: the least-squares fit, A4, the regularized wall weight and both regularization bounds, the mass bound, the explicit D_sl and G_lk forms, and the eps_grad value rule. Still open from S050: the F1 sign convention, the energy condition at a held-vapor boundary, and the 0/1 pore_mask staircase."}

