# 20261125-201254_S056_derive

Run `20261126-060128_20261125-201254_S056_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Retry of S054 with these changes. (A) You may use the section 7 functions Max, Min, Abs, exp, log, sqrt and tanh; declare each one you use in symbols. (B) Every step names its own check function, a Python function in the check module (for example check_s1), never a script name. Claim checks are functions too. Keep checks fast, self-contained and limited to sample points. (C) Take rho_vs from the passing murphy_2005_322a claims in S052 and state how closely it agrees with Eq. 7. Take the vapor diffusivity in air only from claims that passed in S053 or S055. Use no placeholder number. Take 273.15 from parameters.json if it is there; otherwise cite it. (D) Apply the answers to S054.Q1-Q5. Q1: keep xi_g = 0.7129 h and declare the psi resolution length as its 1.5-98.5% width, with elements_per_length >= 1. Q3: look for a division-free limiter that keeps positivity exact; otherwise give the O(eps_fl) bound and its value rule. Q4: define explicitly every function that depends on a resolution length. Q5: give the mass-preserving initial-ice mapping if a global scalar can be expressed in the section 7 format; otherwise give the simple mapping with its mass error and its scaling. (E) Otherwise keep the S054 scope: eps_grad; ell_s >= 2 xi_g; feature sizes as named params with sources; the wall-tilt constant as a named param; bounds at T = 193.15, 233.15 and 273.15 K, alpha_c = 1e-4, 1e-3 and 1, theta = 20, 90 and 160 deg; DOF counts against 8 x 100,000. No reserved SymPy names.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\psi_s$ | field psi_s(x,y,z,t): smoothed pore indicator, solution of psi_s - div(ell_s^2 grad psi_s) = pore_mask (S049/S050); time independent; natural or periodic boundary | 1 | 1 | introduced |
| $\phi$ | field phi(x,y,z,t): ice phase field, 1 in ice, 0 in gas; 0 in grains (no meaning there) | 1 | 0.5 | introduced |
| $\phi_t$ | field phi_t(x,y,z,t): unlimited phase-field rate set by R_phi; equals d(phi)/dt wherever rho_v >= eps_v rho_vs (this step changes its role, S7) | $\mathrm{s^{-1}}$ | 1e-05 | introduced |
| $\rho_v$ | field rho_v(x,y,z,t): vapor density per unit gas volume | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $T$ | field T(x,y,z,t): temperature through ice, gas and grain | $\mathrm{K}$ | 200 | introduced |
| $P_m$ | geometry input pore_mask(x,y,z), 1 in pore, 0 in grain | 1 | 1 | introduced |
| $f_{ice,0}$ | input f_ice0(x,y,z): gridded initial ice volume fraction per total volume | 1 | 0.4 | introduced |
| $\phi_0$ | initial phase field phi_0(x,y,z) = phi at t = 0 (S13) | 1 | 0.5 | introduced |
| $\psi$ | sharpened wall indicator S_sh(psi_s) | 1 | 1 | introduced |
| $w$ | pore weight delta_w + (1 - delta_w) psi | 1 | 1 | introduced |
| $S_m(\psi_s)$ | function S_sh(psi_s): clamped pointwise sharpening 0.5(2Min(Max(psi_s,0),0.5))^m - 0.5(2-2Max(Min(psi_s,1),0.5))^m + 0.5 (entry 17) | 1 | 0.5 | introduced |
| $m$ | sharpening exponent ell_s/xi_g (5.457 at the value rule) | 1 | 5.46 | introduced |
| $\rho_{vs}(T)$ | function rho_vs(T): saturation vapor density over flat ice, m_w p_ice/(k_B T) with p_ice in the form of Eq. 6 (murphy_2005_322a-c006), coefficients fitted to Table C1 (c014) and the triple point (c007); agrees with Eq. 7 (c001, quote check failed) within 1.34e-5 on 193.15-273.16 K | $\mathrm{kg\,m^{-3}}$ | 6.1e-07 | introduced |
| $p_{ice}(T)$ | vapor pressure over hexagonal ice, p_u exp(b_0 + b_1 T_u/T + b_2 ln(T/T_u) + b_3 T/T_u) | $\mathrm{Pa}$ | 0.16 | introduced |
| $p_u$ | pressure unit of the Murphy fit, 1 Pa (murphy_2005_322a-c002: pressure in Pa) | $\mathrm{Pa}$ | 1 | introduced |
| $T_u$ | temperature unit of the Murphy fit, 1 K (murphy_2005_322a-c002: temperature in K) | $\mathrm{K}$ | 1 | introduced |
| $b_0$ | coefficient of Eq. 6 form, fitted here through Table C1 at 180, 210, 240 K (murphy_2005_322a-c014) and the triple point 611.657 Pa at 273.16 K (c007): 9.607771 | 1 | 9.61 | introduced |
| $b_1$ | coefficient of Eq. 6 form (fit as b_0): -5724.3946 | 1 | -5.72e+03 | introduced |
| $b_2$ | coefficient of Eq. 6 form (fit as b_0): 3.519982 | 1 | 3.52 | introduced |
| $b_3$ | coefficient of Eq. 6 form (fit as b_0): -0.007258396 | 1 | -0.00726 | introduced |
| $D_v(T)$ | function D_v(T): vapor diffusivity in air, D_F (p_F/p_g)(T/T_F)^alpha_D: form of Massman Eq. 1 (massman_1998_f7c2-c005, -c011), exponent -c006, anchor fourteau_2021_70f7-c001/-c002/-c006 at T_F (-c003) | $\mathrm{m^{2}\,s^{-1}}$ | 1.18e-05 | introduced |
| $D_F$ | diffusivity of water vapor in air 2e-5 m^2/s (fourteau_2021_70f7-c001, -c002, -c006) | $\mathrm{m^{2}\,s^{-1}}$ | 2e-05 | introduced |
| $T_F$ | temperature at which D_F was used, 258 K, the mean simulation temperature (fourteau_2021_70f7-c003; number in the claim text, not in the quoted span) | $\mathrm{K}$ | 258 | introduced |
| $p_F$ | pressure of D_F, taken as 1 atm = 101325 Pa (assumption A4: Fourteau states no pressure, fourteau_2021_70f7-c004) | $\mathrm{Pa}$ | 1.01e+05 | introduced |
| $p_g$ | pore-gas pressure p = 101325 Pa (parameters.json conditions.pressure) | $\mathrm{Pa}$ | 1.01e+05 | introduced |
| $\alpha_D$ | temperature exponent 1.81 of the diffusivity law (massman_1998_f7c2-c006) | 1 | 1.81 | introduced |
| $T_{C0}$ | Celsius offset 273.15 K: T in K = T in degC + 273.15; not in parameters.json; cited from massman_1998_f7c2-c011 (condition: T0 = 273.15 K = 0 degC) | $\mathrm{K}$ | 273 | introduced |
| $\lambda_c(T)$ | function lam_c(T): coupling constant sqrt2 W/(6 d_0) (S041 R1), depends on W | 1 | 29.3 | introduced |
| $\tau_\phi^{S041}(T)$ | function tau_S041(T): S041 relaxation time, depends on W and alpha_c | $\mathrm{s}$ | 2.58e+05 | introduced |
| $\bar s(T,\rho_v)$ | function s_bar(T, rho_v): clipped tilt Min(Max(lam_c U, -s_cap), s_cap) | 1 | 0.2 | introduced |
| $\tau_\phi(T,\rho_v)$ | function tau_phi(T, rho_v): tau_S041/Q(s_bar) (S049 S5) | $\mathrm{s}$ | 2.36e+05 | introduced |
| $Q(s)$ | fit 1 + 1.9582 s^2 - 7.5986 s^4 + 24.7965 s^6 - 34.8477 s^8 (S049 S5) | 1 | 1.1 | introduced |
| $s_{cap}$ | clip of the tilt, 0.5 (S049) | 1 | 0.5 | introduced |
| $U$ | supersaturation rho_v/rho_vs(T) - 1 | 1 | 0.005 | introduced |
| $\sigma_v(\rho_v,T)$ | function sig_v(rho_v, T): vapor-availability factor Max(0, Min(1, rho_v/(eps_v rho_vs))) (S039 factor with a floor at 0) | 1 | 1 | introduced |
| $r_\phi(\phi_t,\rho_v,T)$ | function r_phi(phi_t, rho_v, T): limited phase-field rate Min(phi_t,0) + sig_v Max(phi_t,0) = d(phi)/dt (S7) | $\mathrm{s^{-1}}$ | 1e-05 | introduced |
| $\epsilon_v$ | limiter threshold of S039, 1e-3 | 1 | 0.001 | introduced |
| $F$ | phase-field driving force: div(psi W^2 grad phi) - psi f' + psi lam_c g' U + sqrt2 W cos theta phi(1-phi)\|grad psi\|_eps | 1 | 0.01 | introduced |
| $|\nabla\phi|_\epsilon$ | function ng_phi(x,y,z,t): regularized gradient norm sqrt(\|grad phi\|^2 + (eps_grad/W)^2), depends on W | $\mathrm{m^{-1}}$ | 2e+06 | introduced |
| $|\nabla\psi|_\epsilon$ | function ng_psi(x,y,z,t): regularized wall-gradient norm sqrt(\|grad psi\|^2 + (eps_grad/xi_g)^2) - eps_grad/xi_g, zero where grad psi = 0, depends on xi_g | $\mathrm{m^{-1}}$ | 4e+06 | introduced |
| $\epsilon_g$ | gradient regularization (dimensionless, scaled by 1/W and 1/xi_g); value 3e-5 | 1 | 3e-05 | introduced |
| $E_\psi(\epsilon_g)$ | relative deficit of the integral of \|grad psi\|_eps across a flat wall, 1 - 2S + 2e + 2e ln((e+S)/(2e)), S = sqrt(1/4 + e^2) | 1 | 0.0006 | introduced |
| $E_\phi(\epsilon_g)$ | relative error of the anti-trapping flux integral from the regularized normal | 1 | 4.2e-05 | introduced |
| $c_\phi$ | max of E_phi(e)/e on [1e-6, 0.1], 1.566 (S9, my quadrature) | 1 | 1.57 | introduced |
| $\epsilon_{at}$ | allowed relative anti-trapping flux error, 0.05 (my tolerance) | 1 | 0.05 | introduced |
| $\epsilon_{\theta g}$ | allowed contact-angle error from eps_grad, 0.1 degree = 1.745e-3 rad (my tolerance, 5% of eps_th) | 1 | 0.00175 | introduced |
| $a_{at}$ | anti-trapping coefficient 1/sqrt2 (S041 R3) | 1 | 0.707 | introduced |
| $a_k$ | thin-interface kinetic constant 0.5539003 (S041 R4) | 1 | 0.554 | introduced |
| $\mathbf J$ | water flux per unit gas-weighted area; physical flux psi J | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $W$ | ice-gas interface width (resolution length), value h | $\mathrm{m}$ | 1.65e-07 | introduced |
| $\xi_g$ | width parameter of the sharpened wall indicator psi, 0.7129 h (S054.Q1 answer) | $\mathrm{m}$ | 1.18e-07 | introduced |
| $\ell_s$ | smoothing length of psi_s (resolution length), sqrt(2 delta_g/kappa_gmax) = 3.89 h | $\mathrm{m}$ | 6.43e-07 | introduced |
| $\ell_\phi$ | declared resolution length of phi: its 1.5-98.5% width sqrt2 ln(197/3) W = 5.918 W | $\mathrm{m}$ | 9.78e-07 | introduced |
| $\ell_\psi$ | declared resolution length of psi: its 1.5-98.5% width 2 ln(100/3) xi_g = 7.0131 xi_g (5.00 elements) | $\mathrm{m}$ | 8.26e-07 | introduced |
| $\ell_{\psi_s}$ | 1.5-98.5% width of psi_s on a flat wall, 2 ln(100/3) ell_s (27.3 elements) | $\mathrm{m}$ | 4.51e-06 | introduced |
| $h$ | mesh spacing, 0.16518 um from the 4.10 budget | $\mathrm{m}$ | 1.65e-07 | introduced |
| $c_W$ | mesh-rule factor W >= c_W h, 1 (S048 S2) | 1 | 1 | introduced |
| $c_\xi$ | mesh-rule factor xi_g >= c_xi h, 0.7129 (S048 S2) | 1 | 0.713 | introduced |
| $\delta_w$ | storage-weight regularization (1e-6) | 1 | 1e-06 | introduced |
| $\delta_{max}$ | upper limit 1e-5 of delta_w (S048, Yu c033/c140) | 1 | 1e-05 | introduced |
| $\epsilon_\chi$ | allowed (W chi)^2 error, 0.04 (S048 tolerance) | 1 | 0.04 | introduced |
| $R_{min}$ | feature size: smallest ice radius of curvature, 2.5 um = smallest grain radius (brief section 2, grains from 5 um); test geometry must confirm | $\mathrm{m}$ | 2.5e-06 | introduced |
| $T_{hi}$ | highest temperature of a simulation (273.15 K over the brief's range) | $\mathrm{K}$ | 273 | introduced |
| $U_{i,max}$ | largest interface supersaturation; 8.758e-3 at the sample points (193.15 K, alpha_c = 1e-4, S6) | 1 | 0.00876 | introduced |
| $U_i$ | interface supersaturation of a kinetics-limited surface, gamma_T DeltaT_p/2 ell_k/(ell_k + ell_p) | 1 | 0.008 | introduced |
| $\ell_k$ | kinetic length beta_sub D_v | $\mathrm{m}$ | 9.9e-05 | introduced |
| $\ell_p$ | feature size: pore diffusion distance between ice surfaces, 10 um (S048 A5) | $\mathrm{m}$ | 1e-05 | introduced |
| $\Delta T_p$ | temperature difference across one pore, 1 K x ell_p/90 um (brief: up to 1 K per sample; S048 A5) | $\mathrm{K}$ | 0.111 | introduced |
| $\gamma_T$ | d ln rho_vs/dT from the fitted law (0.1592, 0.1089, 0.0787 1/K) | $\mathrm{K^{-1}}$ | 0.159 | introduced |
| $s$ | interface tilt lam_c U_i | 1 | 0.235 | introduced |
| $d_0(T)$ | capillary length gamma_iv m_w/(rho_i k_B T) | $\mathrm{m}$ | 1.33e-09 | introduced |
| $\beta_{sub}(T)$ | Hertz-Knudsen coefficient sqrt(2 pi m_w/(k_B T))/alpha_c | $\mathrm{s\,m^{-1}}$ | 8.4 | introduced |
| $\epsilon_q$ | allowed relative heat or vapor flux error across a gas layer, 0.05 | 1 | 0.05 | introduced |
| $\ell_T$ | feature size: thinnest gas layer carrying a heat or vapor flux in a test, 25 um (my choice; must be >= 22.2 um at this h) | $\mathrm{m}$ | 2.5e-05 | introduced |
| $J_k$ | ice-air jump coefficient ln(k_i/k_a)/sqrt2 = 3.352092604 (S042) | 1 | 3.35 | introduced |
| $G_g$ | gas-gradient coefficient 3.361208 (S042) | 1 | 3.36 | introduced |
| $m_{ra}$ | grain-air interface-resistance coefficient 3.7532 (S043) | 1 | 3.75 | introduced |
| $b_{min}$ | feature size: thinnest grain, neck or pore throat, 5 um (brief section 2 smallest grain size) | $\mathrm{m}$ | 5e-06 | introduced |
| $x_{leak}$ | leak root at m = 5.457 and eps_leak = 0.01: 17.486 (S049 S9, rechecked in S12) | 1 | 17.5 | introduced |
| $\epsilon_c$ | allowed relative contact-length error, 0.1 | 1 | 0.1 | introduced |
| $\ell_c$ | feature size: smallest ice-grain contact length, 7 um (my choice; must be >= 5.77 um at 20 and 160 deg) | $\mathrm{m}$ | 7e-06 | introduced |
| $\chi_c$ | feature size: ice-surface curvature at a contact line, 2e5 1/m (5 um cap radius, S048) | $\mathrm{m^{-1}}$ | 2e+05 | introduced |
| $\epsilon_\theta$ | allowed contact-angle error, 2 degrees = 0.0349 rad | 1 | 0.0349 | introduced |
| $C_Y$ | Yu-trend angle-error coefficient 0.5848 (S048 S8) | 1 | 0.585 | introduced |
| $\epsilon_\kappa$ | allowed xi_g kappa_g, 0.05 (S049) | 1 | 0.05 | introduced |
| $\kappa_{g,max}$ | feature size: largest grain-surface curvature, 1/(2.5 um) in 2D (brief section 2: grains from 5 um across) | $\mathrm{m^{-1}}$ | 4e+05 | introduced |
| $h_{vox}$ | step height of the 0/1 staircase in pore_mask: h for a 0/1 nodal mask, 0 for area fractions | $\mathrm{m}$ | 0 | introduced |
| $A_{st}$ | wall-tilt constant of the isolated-step fit theta_st = A_st (h_vox/ell)^b_st, 0.5054 rad (S049 S6, my numerics) | 1 | 0.505 | introduced |
| $b_{st}$ | exponent of the wall-tilt fit, 0.6801 (S049 S6) | 1 | 0.68 | introduced |
| $\epsilon_s$ | allowed wall-tilt error, 2 degrees | 1 | 0.0349 | introduced |
| $\delta_g$ | allowed wall shift from smoothing, h/2 (S049) | $\mathrm{m}$ | 8.26e-08 | introduced |
| $b_{th}$ | thinnest grain or pore whose walls shift by at most delta_g, root of entry 26 (1.442 um) | $\mathrm{m}$ | 1.44e-06 | introduced |
| $\delta_M$ | relative ice-mass error of the initial mapping (estimate, S13) | 1 | 0.0283 | introduced |
| $b_{ice}$ | feature size: thinnest initial ice body touching a grain, ice volume per contact area, 5 um (my choice) | $\mathrm{m}$ | 5e-06 | introduced |
| $N_f$ | number of unknown fields (psi_s, phi_t, phi, rho_v, T) | 1 | 5 | introduced |
| $L_x$ | sample length 90 um (brief 4.10) | $\mathrm{m}$ | 9e-05 | introduced |
| $L_y$ | sample length 48 um (brief 4.10) | $\mathrm{m}$ | 4.8e-05 | introduced |
| $N_u$ | unknown budget 8 x 100,000 (brief 4.10) | 1 | 8e+05 | introduced |
| $\rho_i$ | ice density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $c_i$ | ice specific heat (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 1.96e+03 | introduced |
| $k_i$ | ice conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 2.29 | introduced |
| $k_a$ | air conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 0.02 | introduced |
| $k_r$ | grain conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.7 | introduced |
| $C_g$ | volumetric heat capacity of pore air p M_a c_a/(N_A k_B T_0) (S038) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.91e+03 | introduced |
| $\rho_r$ | grain density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 2.9e+03 | introduced |
| $c_r$ | grain specific heat (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 840 | introduced |
| $L_{sub}$ | latent heat of sublimation (parameters.json) | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $T_0$ | energy reference temperature (the run temperature) | $\mathrm{K}$ | 200 | introduced |
| $k_B$ | Boltzmann constant (parameters.json) | $\mathrm{J\,K^{-1}}$ | 1.38e-23 | introduced |
| $\gamma_{iv}$ | ice-vapor surface energy (parameters.json) | $\mathrm{J\,m^{-2}}$ | 0.109 | introduced |
| $m_w$ | mass of a water molecule (parameters.json) | $\mathrm{kg}$ | 2.99e-26 | introduced |
| $\alpha_c$ | condensation coefficient (run condition, 1e-4 to 1) | 1 | 0.001 | introduced |
| $\theta$ | Young contact angle through the ice (run condition, 20 to 160 deg) | 1 | 1.57 | introduced |
| $\cos\theta$ | cosine of the contact angle (run condition) | 1 | 0 | introduced |
| $\sin\theta$ | sine of the contact angle (run condition) | 1 | 1 | introduced |
| $f'(\phi)$ | double-well derivative 2 phi(1-phi)(1-2phi) (S039) | 1 | 0.1 | introduced |
| $g'(\phi)$ | tilt derivative 30 phi^2(1-phi)^2 (S039) | 1 | 1 | introduced |
| $C$ | volumetric heat capacity w phi rho_i c_i + w(1-phi) C_g + (1-w) rho_r c_r | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1e+06 | introduced |
| $k$ | conductivity w phi k_i + w(1-phi) k_a + (1-w) k_r | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.2 | introduced |
| $\Phi(\eta)$ | 1D phase-field profile 1/(1+exp(sqrt2 eta)) (S039) | 1 | 0.5 | introduced |
| $d$ | signed distance from a flat grain wall, positive into the pore | $\mathrm{m}$ | 1e-07 | introduced |
| $\min$ | section 7 function Min | 1 | 0 | introduced |
| $\max$ | section 7 function Max | 1 | 0 | introduced |
| $\exp$ | section 7 function exp | 1 | 1 | introduced |
| $\ln$ | section 7 function log (natural logarithm) | 1 | 1 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm ($p_g=101325$ Pa); $T$ from $-80$ to $0\,^\circ$C with differences of order 1 K; $\alpha_c\in[10^{-4},1]$; $\theta\in[20^\circ,160^\circ]$ (task.json, parameters.json).
- **A2.** A2: Given: the S050 model (S043 equations with the S041 coefficients, S042 conductivity, S046 wetting, the S049 changes), the S048/S049 bound entries and value rule, and the S054 answers stated in the work order.
- **A3.** A3: Water vapor is an ideal gas: $\rho_{vs}=m_wp_{ice}/(k_BT)$. Murphy c015 puts the air enhancement at 1 atm below 1%; it is listed in neglected.
- **A4.** A4: Fourteau's $D_F=2\times10^{-5}$ m$^2$/s refers to air near 1 atm ($p_F=101325$ Pa) at the paper's mean temperature $T_F=258$ K. The paper states neither (claims c003, c004).
- **A5.** A5: Tolerances and feature sizes: $\epsilon_\chi=0.04$, $\epsilon_q=0.05$, $\epsilon_c=0.1$, $\epsilon_\theta=\epsilon_s=2^\circ$, $\epsilon_{\theta g}=0.1^\circ$, $\epsilon_{at}=0.05$, $\epsilon_\kappa=0.05$, $\epsilon_{leak}=0.01$, $\delta_g=h/2$, $s_{cap}=0.5$; $R_{min}=2.5$, $b_{min}=5$, $b_{ice}=5$, $\ell_T=25$, $\ell_c=7$, $\ell_p=10\,\mu$m, $\kappa_{g,max}=1/2.5\,\mu$m, $\chi_c=2\times10^5$ m$^{-1}$; 1 K per 90 $\mu$m. These are S048/S049 choices or mine, to be replaced by the test values.
- **A6.** A6: Flat-wall and flat-interface profiles ($\psi=\tfrac12e^{-\|d\|/\xi_g}$ form, $\Phi=1/(1+e^{\sqrt2\eta})$) for the regularization and mass-error integrals; curvature corrections are $O(\xi_g\kappa_g)$.

## Derivation

### S1. Form of the saturation law

The work order asks for $\rho_{vs}$ from the passing Murphy claims. Claim c006 (passed) gives the form $\ln p=b_0+b_1/T+b_2\ln T+b_3T$ (Eq. 6), and c002 (passed) gives the units K and Pa. With the ideal-gas law for the vapor (A3), the vapor density is $m_wp/(k_BT)$. I write the units explicitly as $p_u=1$ Pa and $T_u=1$ K so that every $b_i$ is dimensionless.

$$
\rho_{vs}(T)=\frac{m_wp_u}{k_BT}\exp\Big(b_0+b_1\frac{T_u}{T}+b_2\ln\frac{T}{T_u}+b_3\frac{T}{T_u}\Big)
$$

*Uses:* given, A3. *Operation:* substitute Eq. 6 (c006) into $\rho_{vs}=m_wp_{ice}/(k_BT)$. *Checked by:* `check_s1` in `scratch/check.py`: S1: ln(rho_vs k_B T/(m_w p_u)) - c006 form = 0 ; units of m_w p_u/(k_B T): kilogram / meter ** 3

### S2. Coefficients from the passing table values

The Eq. 7 claim (c001) failed its quote check, so I do not take its coefficients. Four passing values fix the four $b_i$: Table C1 at 180, 210 and 240 K (c014) and the triple point, 611.657 Pa at 273.16 K (c007). I solve the linear system in $\ln p$. The fifth Table C1 value, at 150 K, is not used in the fit, so it serves as an independent check.

$$
(b_0,b_1,b_2,b_3)=(9.607771,\,-5724.3946,\,3.519982,\,-0.007258396),\quad \frac{p_{fit}(150\,\mathrm K)}{6.106\times10^{-6}\,\mathrm{Pa}}-1=-3.6\times10^{-5}
$$

*Uses:* S1, given. *Operation:* solve the 4x4 linear system $\ln p_k=b_0+b_1/T_k+b_2\ln T_k+b_3T_k$. *Checked by:* `check_s2` in `scratch/check.py`: S2: b0..b3 = 9.607771, -5724.394586, 3.519982, -0.007258 ; node residuals max 6.0e-15 ; at 150 K (not a node) p_fit/p_tab - 1 = -3.58e-05

### S3. Agreement with Murphy Eq. 7

The work order asks how closely this law agrees with Eq. 7. Over the model range, the fitted law differs from Eq. 7 by at most $1.34\times10^{-5}$ (relative). That is below the paper's own fit accuracy of 0.025% (c003, passed). Eq. 7 itself reproduces Table C1 to $1.6\times10^{-5}$. The Eq. 7 coefficients are used here only for this comparison.

$$
\max_{193.15\le T\le273.16}\Big|\frac{p_{fit}}{p_{Eq.7}}-1\Big|=1.34\times10^{-5};\quad\rho_{vs}=6.148\times10^{-7},\,1.194\times10^{-4},\,4.848\times10^{-3}\ \mathrm{kg\,m^{-3}}
$$

*Uses:* S2, given. *Operation:* evaluate $p_{fit}/p_{Eq7}-1$ on 2001 points in [193.15, 273.16] K. *Checked by:* `check_s3` in `scratch/check.py`: S3: max |p_fit/p_Eq7 - 1| on 193.15-273.16 K = 1.34e-05 (at 241.80 K) ; Eq7 vs Table C1: 1.6e-05, 2.3e-08, 4.9e-06, 1.3e-05, 1.1e-07 ; rho_vs(193.15,233.15,273.15) = 6.1483e-07, 1.1936e-04, 4.8479e-03

### S4. Diffusivity law from passing claims only

In S053 the claims carrying Massman's 0.2178 cm$^2$/s all failed their quote checks. The form $D=D_{ref}(p_{ref}/p)(T/T_{ref})^{\alpha}$ (c005, c011) and $\alpha=1.81$ (c006) passed. The form holds for any reference point, so I anchor it at Fourteau's passing value $D_F=2\times10^{-5}$ m$^2$/s (c001, c002, c006), used at 258 K (c003), taken at 1 atm (A4). As a comparison only, Massman's 0.2178 cm$^2$/s law gives 1.8% less at 258 K and at every $T$.

$$
D_v(T)=D_F\frac{p_F}{p_g}\Big(\frac{T}{T_F}\Big)^{\alpha_D}:\ 1.184\times10^{-5},\,1.665\times10^{-5},\,2.218\times10^{-5}\ \mathrm{m^2s^{-1}};\quad\frac{D_F}{D_{M}(258\,\mathrm K)}-1=0.018
$$

*Uses:* given, A4. *Operation:* re-anchor Massman Eq. 1 at $(T_F,p_F,D_F)$. *Checked by:* `check_s4` in `scratch/check.py`: S4: D_v(193.15,233.15,273.15) = 1.1843e-05, 1.6650e-05, 2.2176e-05 ; Massman 0.2178 cm2/s law at 258 K = 1.9643e-05, D_F/that - 1 = 0.0182 ; ratio at 193.15 K: 1.0182

### S5. Sample temperatures in kelvin

parameters.json gives the range as $-80$ to $0\,^\circ$C and $T_m=0\,^\circ$C, but not the offset 273.15. I cite it from massman_1998_f7c2-c011, whose condition states $T_0=273.15$ K $=0\,^\circ$C. It is also the SI definition of the Celsius scale. This gives the three sample temperatures.

$$
T=T_{C0}+t_C:\ 193.15,\ 233.15,\ 273.15\ \mathrm K
$$

*Uses:* given, A1. *Operation:* add $T_{C0}$ to $-80$, $-40$ and $0\,^\circ$C. *Checked by:* `check_s5` in `scratch/check.py`: S5: T samples = [193.14999999999998, 233.14999999999998, 273.15] ; T_m(0 degC) + T_C0 = 273.15

### S6. Coefficients and tilt at the nine (T, alpha_c) points

With the new laws I recompute $\lambda_c$, $\tau_\phi$ and the tilt $s=\lambda_cU_i$ at the value rule ($W=h$). $U_i$ comes from the S048 A5 pore temperature difference, using $\gamma_T$ from the fitted law. The tilt is largest at 193.15 K with $\alpha_c=10^{-4}$: 0.2563, inside $s_{cap}=0.5$. So the $U$-dependent $\tau_\phi$ covers the whole $\alpha_c$ range. $\tau_\phi$ spans $0.061$ s to $2.3\times10^6$ s.

$$
s=\lambda_cU_i,\ U_i=\frac{\gamma_T\Delta T_p}{2}\frac{\ell_k}{\ell_k+\ell_p}:\ \begin{array}{c|ccc}&10^{-4}&10^{-3}&1\\\hline193.15&0.2563&0.2352&0.0025\\233.15&0.2120&0.1981&0.0027\\273.15&0.1798&0.1700&0.0028\end{array}
$$

*Uses:* S3, S4, S5, A5. *Operation:* evaluate S041 R1/R2 and S049 S5 at $T\in\{193.15,233.15,273.15\}$ K, $\alpha_c\in\{10^{-4},10^{-3},1\}$. *Checked by:* `check_s6` in `scratch/check.py`: S6: T=193.15 a=0.0001: lam=29.26 U_i=8.758e-03 s=0.2563 tau41=2.574e+06 tau=2.335e+06 ; T=193.15 a=0.001: s=0.2352 tau=2.365e+05 ; T=193.15 a=1: s=0.0025 tau=4.942e+02 ; T=233.15 a=0.0001: s=0.2120 tau=1.355e+04 ; a=0.001: s=0.1981 tau=1.366e+03 ; a=1: s=0.0027 tau=2.504e+00 ; T=273.15 a=0.0001: s=0.1798 tau=3.675e+02 ; a=0.001: s=0.1700 tau=3.696e+01 ; a=1: s=0.0028 tau=6.149e-02 ; max s = 0.2563 ; gamma_T = 0.1592, 0.1089, 0.0787

### S7. Division-free limiter (S054.Q3)

The S039 limiter $G_{lim}=\max(0,\epsilon_v\rho_{vs}/\rho_v-1)\max(\phi_t,0)$ divides by $\rho_v$. I move the limiter from $R_\phi$ into the auxiliary equation. $R_\phi$ now sets the unlimited rate $w\tau_\phi\phi_t=F$, and $\partial_t\phi=r_\phi=\min(\phi_t,0)+\sigma_v\max(\phi_t,0)$. This divides only by $\rho_{vs}(T)>0$. For $\rho_v>0$ it gives exactly the S039 rate on both branches. At $\rho_v=0$, $\partial_t\phi\le0$ holds exactly. The $\max(0,\cdot)$ keeps $\sigma_v\ge0$ after a discrete undershoot. The anti-trapping flux uses $\sigma_vr_\phi$.

$$
R_{\phi_t}=r_\phi-\partial_t\phi,\ r_\phi=\min(\phi_t,0)+\sigma_v\max(\phi_t,0),\ \sigma_v=\max\Big(0,\min\Big(1,\frac{\rho_v}{\epsilon_v\rho_{vs}}\Big)\Big)\ \Rightarrow\ \partial_t\phi\big|_{S039}=\partial_t\phi\big|_{new}\ (\rho_v>0),\ \partial_t\phi\big|_{\rho_v=0}\le0
$$

*Uses:* given. *Operation:* solve S039 $w\tau(\phi_t+G_{lim})=F$ for $\partial_t\phi$ on each branch and compare with $r_\phi(F/w\tau)$. *Checked by:* `check_s7` in `scratch/check.py`: S7: S039 rate - new rate (F>0, 0<rho_v<eps_v rho_vs) = 0 ; d_t phi at rho_v=0 for phi_t=-2..3: [-2.0, -1e-09, 0.0, 0.0, 0.0] ; all <= 0: True ; equals S039 branchwise: True ; sig_v(rho_v<0) = 0.0

### S8. 4.8 bounds hold exactly with the new limiter

(i) At an interior minimum $\phi=0$ with $\nabla\phi=0$, $F=\psi W^2\nabla^2\phi\ge0$, so $\phi_t\ge0$ and $r_\phi\ge0$. At $\phi=1$ the signs reverse, because $r_\phi$ has the sign of $\phi_t$. (ii) At a first zero of $\rho_v$ ($\nabla\rho_v=0$), $\sigma_v=0$ and $\nabla\sigma_v=0$, so the anti-trapping divergence vanishes. With $r_\phi\le0$ (S7) and the diffusion term reducing to $\psi D_v(1-\phi)\nabla^2\rho_v\ge0$, $\rho_v$ cannot become negative. No $O(\epsilon_{fl})$ floor is needed.

$$
w(1-\phi)\partial_t\rho_v\big|_{\rho_v=0}=-w\rho_ir_\phi+\psi D_v(1-\phi)\nabla^2\rho_v\ge0,\qquad \mathrm{sign}\,r_\phi=\mathrm{sign}\,\phi_t
$$

*Uses:* S7, given. *Operation:* first-touch argument on $R_\phi$ and on the S050 S4 vapor form. *Checked by:* `check_s8` in `scratch/check.py`: S8: div(psi J_d) at rho_v=0, grad rho_v=0 minus -psi D_v (1-phi) rho_v'' = 0 ; sign(r)=sign(phi_t) at phi=0: True at phi=1: True

### S9. Gradient regularization and its errors

The unit normal $\nabla\phi/|\nabla\phi|$ and the wetting factor $|\nabla\psi|$ are not differentiable where the gradient vanishes. I regularize them with one dimensionless $\epsilon_g$, scaled by $1/W$ and $1/\xi_g$. For $|\nabla\psi|_\epsilon$ I subtract $\epsilon_g/\xi_g$, so the wetting term stays exactly zero away from walls. On the flat-wall profile, the deficit of $\int|\nabla\psi|_\epsilon$ has the closed form $E_\psi$ (quadrature agrees to all digits). The anti-trapping error $E_\phi$ is at most $c_\phi\epsilon_g$, with $c_\phi=1.566$.

$$
E_\psi(\epsilon_g)=1-2S+2\epsilon_g+2\epsilon_g\ln\frac{\epsilon_g+S}{2\epsilon_g},\ S=\sqrt{\tfrac14+\epsilon_g^2};\quad E_\phi=\int_0^1\Big(1-\frac{q}{\sqrt{q^2+\epsilon_g^2}}\Big)d\Phi\le c_\phi\epsilon_g,\ q=\sqrt2\Phi(1-\Phi)
$$

*Uses:* given, A6. *Operation:* integrate $|\nabla\psi|-|\nabla\psi|_\epsilon$ over the profile $\tfrac12e^{-|d|/\xi_g}$ (substitution $u=\psi'\xi_g$); quadrature of $E_\phi$. *Checked by:* `check_s9` in `scratch/check.py`: S9: e=1e-05: E_psi closed 2.2253e-04 num 2.2253e-04 ; E_phi 9.6477e-06 | e=3e-05: E_psi 6.0168e-04 num 6.0168e-04 ; E_phi 4.2435e-05 | e=0.0001: 1.7648e-03 / 1.7648e-03 | e=0.001: 1.3045e-02 / 1.3045e-02 | e=0.01: 8.4578e-02 / 8.4578e-02 | e=0.1: 4.0319e-01 / 4.0319e-01 ; E_phi 1.5660e-01 ; c_phi = max E_phi/e on [1e-6,0.1] = 1.5660

### S10. Bounds and value of eps_grad

At leading order the wall energy is $\cos\theta\int|\nabla\psi|_\epsilon$, so $\Delta\cos\theta=-\cos\theta E_\psi$ and $|\Delta\theta|=|\cos\theta|E_\psi/\sin\theta$. With a 0.1$^\circ$ budget this binds at 20$^\circ$ and 160$^\circ$: $\epsilon_g\le3.19\times10^{-5}$. At 90$^\circ$ there is no bound. The anti-trapping bound is $\epsilon_g\le0.032$. One model file serves every angle, so the value is $\epsilon_g=3\times10^{-5}$, which gives 0.095$^\circ$ at most.

$$
E_\psi(\epsilon_g)|\cos\theta|-\epsilon_{\theta g}\sin\theta\le0\Rightarrow\epsilon_g\le3.19\times10^{-5}\ (20^\circ,160^\circ),\ \text{none }(90^\circ);\quad c_\phi\epsilon_g\le\epsilon_{at}\Rightarrow\epsilon_g\le0.032
$$

*Uses:* S9, A5. *Operation:* solve $E_\psi(\epsilon_g)|\cos\theta|/\sin\theta=\epsilon_{\theta g}$ at $\theta=20^\circ,90^\circ,160^\circ$ and $c_\phi\epsilon_g=\epsilon_{at}$. *Checked by:* `check_s10` in `scratch/check.py`: S10: 20 deg: eps_grad <= 3.187e-05, angle error at 3e-5: 0.0947 deg ; 90 deg: no bound ; 160 deg: eps_grad <= 3.187e-05, angle error at 3e-5: 0.0947 deg ; anti-trapping: eps_grad <= 0.05/c_phi = 3.193e-02 ; E_phi(3e-5) = 4.24e-05

### S11. Declared resolution lengths and their mesh rules (S054.Q1)

As S054.Q1 asks, I keep $\xi_g=0.7129h$. I declare as the resolution length of $\psi$ its 1.5-98.5% width $\ell_\psi=2\ln(100/3)\xi_g=7.013\xi_g$, which is 5.00 elements, so elements_per_length $\ge1$ holds. For the other lengths, $W$ has 1 element ($\ell_\phi=5.92$), $\ell_s$ has 3.89 and $\ell_{\psi_s}$ has 27.3. The rule $\ell_s\ge2\xi_g$ means $m\ge2$. That keeps $S_m''$ bounded at $\psi_s\to0$, so the Jacobian of $|\nabla\psi|_\epsilon$ stays finite; for $m<2$ it is infinite.

$$
\ell_\phi=\sqrt2\ln\tfrac{197}3W,\ \ell_\psi=2\ln\tfrac{100}3\xi_g,\ \ell_{\psi_s}=2\ln\tfrac{100}3\ell_s;\quad h\le W,\ h\le\ell_\psi,\ h\le\ell_s;\quad \lim_{\psi_s\to0^+}S_m''=\infty\ (m<2),\ 4\ (m=2),\ 0\ (m>2)
$$

*Uses:* S9, given. *Operation:* solve $\Phi=0.015,0.985$ and $\tfrac12e^{-|x|}=0.015$ for the widths; limit of $S_m''$ at $0^+$. *Checked by:* `check_s11` in `scratch/check.py`: S11: phi width = 5.9179 W (sqrt2 ln(197/3) = 5.9179) ; psi width = 7.0131 xi_g ; elements: W 1.000, ell_psi 5.000, ell_s 3.890, psi_s width 27.28 ; S_m'' at psi_s->0+ for m=1.5,2,3: {3/2: oo, 2: 4, 3: 0} ; ell_s/xi_g = 5.457

### S12. Every function that depends on a resolution length, explicitly (S054.Q4)

These are the functions that depend on $W$, $\xi_g$, $\ell_s$ or $\epsilon_g$: $S_m$ ($m=\ell_s/\xi_g$), $\lambda_c$ and $\tau_\phi^{S041}$ ($W$), $\bar s$ and $\tau_\phi$ (through $\lambda_c$), $|\nabla\phi|_\epsilon$ ($W$), $|\nabla\psi|_\epsilon$ ($\xi_g$), and the thin-feature size $b_{th}$. S049 defined $b_{th}$ only as a root. I write it as an explicit equation, with arccosh in log form, from the slab solution $\psi_s=e^{-b/2\ell_s}\cosh(y/\ell_s)$. The check confirms that $S_m(\psi_s)$ reproduces the $\xi_g$ profile, and recomputes $b_{th}$ and $x_{leak}$.

$$
\frac{b_{th}}2-\ell_s\ln\Big(\tfrac12e^{b_{th}/2\ell_s}+\sqrt{\tfrac14e^{b_{th}/\ell_s}-1}\Big)=\delta_g\Rightarrow b_{th}=1.442\,\mu\mathrm m;\quad m=5.457,\ x_{leak}=17.486
$$

*Uses:* S9, S11, given. *Operation:* write each length-dependent function in closed form; solve the slab contour $\psi_s=\tfrac12$. *Checked by:* `check_s12` in `scratch/check.py`: S12: b_th = 1.4419 um (shift check 8.259e-08 m vs delta_g 8.259e-08 m) ; ell_s ln(ell_s/delta_g) = 1.3184 um ; flat-wall S_m - xi_g profile max 2.2e-16 ; m = 4.4570 -> 5.4570 ; x_leak(m) = 17.4860

### S13. Initial-ice mapping and its mass error (S054.Q5)

A mass-preserving mapping needs a global scalar, the ratio of $\int f_{ice,0}$ to $\int w\phi_0$. Section 7 expressions are pointwise in the fields, the geometry input and declared parameters. They have no integral, and no parameter class holds a sample integral. So the scalar cannot be expressed, and I give the simple mapping. On a flat wall it loses exactly $\xi_g/2$ of ice per unit contact area. On a curved grain the wall shift $\ell_s^2\kappa_g/2$ (S049 S8) adds to that at most. The relative error scales as $O(h/b_{ice})$: 2.8% at $b_{ice}=5\,\mu$m.

$$
\phi_0=\min\Big(1,\frac{f_{ice,0}}{w}\Big),\quad\int_0^\infty(1-w)\,dd=\frac{\xi_g}2,\quad\delta_M\le\frac{\xi_g/2+\ell_s^2\kappa_{g,max}/2}{b_{ice}}=0.028\ (b_{ice}=5\,\mu\mathrm m)
$$

*Uses:* S11, given. *Operation:* integrate $f_{ice,0}-w\phi_0$ across a flat wall with $f_{ice,0}=H(d)$; add the S049 S8 shift. *Checked by:* `check_s13` in `scratch/check.py`: S13: flat-wall ice lost per area = 5.8880e-08 m, xi_g/2 = 5.8880e-08 m, ratio 0.999999 ; curved shift l_s^2 k/2 = 8.2592e-08 m ; delta_M at b_ice=5um: 0.0283

### S14. Bounds at the sample points

I evaluate every condition-dependent bound at the value rule. Coupling: $\lambda_cU_i\le0.256<s_{cap}$ at all nine $(T,\alpha_c)$ points. The allowed $U_{i,max}$ is 0.0171, 0.0142 and 0.0121 at 193, 233 and 273 K. Angle bounds bind at 20$^\circ$/160$^\circ$: contact length $\ell_c\ge5.60\,\mu$m (foot) and $5.77\,\mu$m (Yu trend); at 90$^\circ$, 0.81 and 1.97 $\mu$m. The $W^2$ angle bound needs a contact radius $\ge3.83\,\mu$m at 20$^\circ$/160$^\circ$. $T$-free bounds: $\ell_T\ge22.2\,\mu$m, $b_{min}\ge2.06\,\mu$m, grain radius $\ge2.36\,\mu$m. A 0/1 mask would need $\ell_s\ge8.4\,\mu$m.

$$
\lambda_cU_i\le0.2563\le s_{cap};\ \ell_c\ge5.60,\,0.81,\,5.60\,\mu\mathrm m\ (20^\circ,90^\circ,160^\circ);\ \ell_T\ge22.2\,\mu\mathrm m;\ b_{min}\ge2.06\,\mu\mathrm m;\ 1/\kappa_{g,max}\ge2.36\,\mu\mathrm m;\ \frac{d_0}{\xi_g}=0.0113,\,0.0094,\,0.0080
$$

*Uses:* S6, S10, S11, S12, A5. *Operation:* substitute $h=0.16518\,\mu$m, $W=h$, $\xi_g=0.7129h$, $\ell_s=3.89h$ and the sample conditions into each bound. *Checked by:* `check_s14` in `scratch/check.py`: S14: s and tau as S6 ; theta=20: foot ell_c>=5.603 um, Yu ell_c>=5.768 um, mine dtheta(chi_c=1/3.5um)=2.189 deg, eps_grad dtheta=0.0947 deg ; theta=90: foot ell_c>=0.810 um, Yu ell_c>=1.973 um, mine 0.000 deg ; theta=160 as 20 ; U_i,max allowed (s_cap/lam_c) = 0.0171, 0.0142, 0.0121 ; d0/xi_g = 1.130e-02, 9.360e-03, 7.990e-03 ; heat W ell_T>= 21.95 um, GT W >= 22.21 um, xi heat >= 17.68 um ; kappa: 1/kappa_gmax >= 2.355 um ; leak b_min >= 2.059 um ; staircase 0/1 ell_s needed 8.41 um vs 0.643 um

### S15. Unknown count against 8 x 100,000

The limiter and the regularizations are expressions, not fields, so $N_f=5$ is unchanged. With degree-2 splines on the 90 x 48 $\mu$m sample, the budget gives $h=0.16518\,\mu$m: 546.8 x 292.6 nodes, 800,000 unknowns, 100,000 per process. In 3D at the same $h$ the budget holds a cube of only 8.6 $\mu$m, so 3D tests need a coarser $h$ with the same value rule.

$$
N_f\Big(\frac{L_x}h+2\Big)\Big(\frac{L_y}h+2\Big)=N_u\Rightarrow h=0.16518\,\mu\mathrm m,\ W=0.1652,\ \xi_g=0.1178,\ \ell_s=0.6426\,\mu\mathrm m
$$

*Uses:* S11, A5. *Operation:* solve $N_f(L_x/h+2)(L_y/h+2)=N_u$ for $h$. *Checked by:* `check_s15` in `scratch/check.py`: S15: h = 0.16518 um ; nodes 546.8 x 292.6 ; unknowns 800000.0 (budget 800000) ; per process 100000 ; W 0.1652 um, xi_g 0.1178 um, ell_s 0.6426 um ; 3D cube side at this h: 8.64 um

### S16. Assembled field residuals and their units

These are the S050 residuals with three changes. $R_{\phi_t}$ is now $r_\phi-\partial_t\phi$. $R_\phi$ loses $G_{lim}$ and uses $|\nabla\psi|_\epsilon$. $\mathbf J_{at}$ uses $\sigma_vr_\phi\nabla\phi/|\nabla\phi|_\epsilon$. $R_m$ and $R_e$ remain pure divergence laws, because every change sits inside $F_1$ or in $R_\phi$, so the S050 S6 conservation argument holds unchanged. Every term of each residual has the same units.

$$
[R_\phi]=1,\ [R_{\phi_t}]=\mathrm s^{-1},\ [R_m]=\mathrm{kg\,m^{-3}s^{-1}},\ [R_e]=\mathrm{W\,m^{-3}},\ [\mathbf J_{at}]=\mathrm{kg\,m^{-2}s^{-1}},\ [\rho_{vs}]=\mathrm{kg\,m^{-3}}
$$

*Uses:* S7, S9, given. *Operation:* substitute S7 and S9 into the S050 residuals; pint evaluation of each term. *Checked by:* `check_s16` in `scratch/check.py`: S16: units {'R_m': True, 'R_e': True, 'R_phi': True, 'rho_vs': 'kilogram / meter ** 3', 'J_at': 'kilogram / meter ** 2 / second', 'eps_ratio': '1 / meter', 'sig': 'dimensionless'}

### S17. Collected result

The tuple has 52 entries. Entries 1-5 are the field residuals. Entries 6-29 are definitions ($=0$): the laws, the length-dependent functions, the limiter, the initial mapping, $b_{th}$ and the declared widths. Entries 30-52 are bounds ($\le0$). At the value rule all bounds are $\le0$ for an area-fraction mask; entries 34, 40, 46 and 52 are equalities. The check parses the string and finds no reserved or undeclared names.

$$
(R_1,\dots,R_{29})=0,\qquad(R_{30},\dots,R_{52})\le0,\qquad R_{34}=R_{40}=R_{46}=R_{52}=0\ \text{(value rule)}
$$

*Uses:* S1, S2, S4, S7, S9, S10, S11, S12, S13, S14, S15, S16. *Operation:* collect the equations, definitions and inequalities. *Checked by:* `check_result` in `scratch/check.py`: RESULT: entries 52 (definitions/equations 29, bounds 23) ; reserved used [] ; bound values at value rule (theta=20, h_vox=0, ell_T=25um, ell_c=7um): 30..52 = -3.3e-07, -6.3e-08, -2.3e-08, -2.1e-08, 0, -4.9e-08, -1.7e-07, -4.8e-08, -3.3e-10, -1.5e-08, 0, -6.6e-07, -4.8e-07, -7.2e-09, -4.1e-07, -6.4e-07, 5e-23, -3.6e-06, -9e-06, -3.2e-05, -0.050, 2.9e-11 (estimate at equality), -3.7e-09

## Result

$$
\begin{aligned}&\textbf{Fields }(1\text{-}5):\ R_{\psi_s}=\psi_s-P_m-\nabla\cdot(\ell_s^2\nabla\psi_s)=0,\quad R_{\phi_t}=r_\phi(\phi_t,\rho_v,T)-\partial_t\phi=0,\\&R_\phi=w\,\tau_\phi\,\phi_t-\nabla\cdot(\psi W^2\nabla\phi)+\psi f'(\phi)-\psi\lambda_c g'(\phi)U-\sqrt2W\cos\theta\,\phi(1-\phi)|\nabla\psi|_\epsilon=0,\\&R_m=-\partial_t[w(\rho_i\phi+(1-\phi)\rho_v)]-\nabla\cdot(\psi\mathbf J)=0,\quad\mathbf J=-\tfrac{D_v(1-\phi)}{T}\nabla(T\rho_v)+a_{at}W(\rho_i-\rho_v)\sigma_v r_\phi\frac{\nabla\phi}{|\nabla\phi|_\epsilon},\\&R_e=-\partial_t[C(T-T_0)+L_{sub}w(1-\phi)\rho_v]-\nabla\cdot(-k\nabla T+L_{sub}\psi\mathbf J)=0,\quad\psi=S_m(\psi_s),\ w=\delta_w+(1-\delta_w)\psi;\\&\textbf{Definitions }(6\text{-}29):\ \rho_{vs}=\frac{m_wp_u}{k_BT}e^{b_0+b_1T_u/T+b_2\ln(T/T_u)+b_3T/T_u},\ (b_0,b_1,b_2,b_3)=(9.607771,-5724.3946,3.519982,-0.007258396),\\&D_v=D_F\frac{p_F}{p_g}\Big(\frac{T}{T_F}\Big)^{\alpha_D},\ \alpha_D=1.81,\ \lambda_c=\frac{\sqrt2Wk_B\rho_iT}{6\gamma_{iv}m_w},\ \tau_\phi^{S041}=\frac{W^2k_B\rho_iT}{\gamma_{iv}m_w\rho_{vs}}\Big[\frac{\rho_i\sqrt{2\pi m_w/(k_BT)}}{\alpha_c}+a_k(\rho_i-\rho_{vs})\frac{W}{D_v}\Big],\\&\bar s=\min(\max(\lambda_cU,-s_{cap}),s_{cap}),\ \tau_\phi=\tau_\phi^{S041}/Q(\bar s),\ S_m,\ m=\ell_s/\xi_g,\ \sigma_v=\max(0,\min(1,\tfrac{\rho_v}{\epsilon_v\rho_{vs}})),\ r_\phi=\min(\phi_t,0)+\sigma_v\max(\phi_t,0),\\&|\nabla\phi|_\epsilon=\sqrt{|\nabla\phi|^2+(\epsilon_g/W)^2},\ |\nabla\psi|_\epsilon=\sqrt{|\nabla\psi|^2+(\epsilon_g/\xi_g)^2}-\epsilon_g/\xi_g,\ a_{at}=\tfrac1{\sqrt2},\ a_k=0.5539003,\ \phi_0=\min(1,f_{ice,0}/w),\\&\tfrac{b_{th}}2-\ell_s\,\mathrm{arccosh}(\tfrac12e^{b_{th}/2\ell_s})=\delta_g,\ \ell_\phi=\sqrt2\ln\tfrac{197}{3}W,\ \ell_\psi=2\ln\tfrac{100}{3}\xi_g,\ \ell_{\psi_s}=2\ln\tfrac{100}{3}\ell_s;\\&\textbf{Bounds }(30\text{-}52)\le0:\ W-\sqrt{\epsilon_\chi}R_{min},\ W-\tfrac{6s_{cap}\gamma_{iv}m_w}{\sqrt2\rho_ik_BT_{hi}U_{i,max}},\ W-\tfrac{\epsilon_q\ell_T}{2J_k(1-k_a/k_i)},\ W-\tfrac{\epsilon_q\ell_T}{2G_g},\ c_Wh-W,\ \xi_g-\tfrac{\epsilon_q\ell_T}{2m_{ra}},\ \xi_g-\tfrac{b_{min}}{x_{leak}},\\&\xi_g|\cos\theta|-(\epsilon_c\ell_c\sin\theta-0.4901W),\ 0.2235\cos^2\theta W^2\chi_c-\epsilon_\theta\sin\theta\,\xi_g,\ C_Y\xi_g-\epsilon_\theta\sin\theta\,\ell_c,\ c_\xi h-\xi_g,\ h-\ell_\psi,\ h-\ell_s,\ \xi_g-\tfrac{\epsilon_\kappa}{\kappa_{g,max}},\ 2\xi_g-\ell_s,\\&h_{vox}(A_{st}/\epsilon_s)^{1/b_{st}}-\ell_s,\ \ell_s-\sqrt{2\delta_g/\kappa_{g,max}},\ b_{th}-b_{min},\ \delta_w-\delta_{max},\ E_\psi(\epsilon_g)|\cos\theta|-\epsilon_{\theta g}\sin\theta,\ c_\phi\epsilon_g-\epsilon_{at},\ \delta_Mb_{ice}-\tfrac{\xi_g}2-\tfrac{\ell_s^2\kappa_{g,max}}2,\ N_f(\tfrac{L_x}h+2)(\tfrac{L_y}h+2)-N_u;\\&\text{value rule: }h=0.16518\,\mu\mathrm m,\ W=h,\ \xi_g=0.7129h,\ \ell_s=\sqrt{2\delta_g/\kappa_{g,max}}=3.89h,\ \epsilon_g=3\times10^{-5}\end{aligned}
$$

Graded SymPy form:

```
(psi_s(x, y, z, t) - pore_mask(x, y, z) - Derivative(ell_s**2*Derivative(psi_s(x, y, z, t), x), x) - Derivative(ell_s**2*Derivative(psi_s(x, y, z, t), y), y) - Derivative(ell_s**2*Derivative(psi_s(x, y, z, t), z), z), r_phi(phi_t(x, y, z, t), rho_v(x, y, z, t), T(x, y, z, t)) - Derivative(phi(x, y, z, t), t), (delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*tau_phi(T(x, y, z, t), rho_v(x, y, z, t))*phi_t(x, y, z, t) - Derivative(W**2*S_sh(psi_s(x, y, z, t))*Derivative(phi(x, y, z, t), x), x) - Derivative(W**2*S_sh(psi_s(x, y, z, t))*Derivative(phi(x, y, z, t), y), y) - Derivative(W**2*S_sh(psi_s(x, y, z, t))*Derivative(phi(x, y, z, t), z), z) + 2*S_sh(psi_s(x, y, z, t))*phi(x, y, z, t)*(1 - phi(x, y, z, t))*(1 - 2*phi(x, y, z, t)) - 30*S_sh(psi_s(x, y, z, t))*lam_c(T(x, y, z, t))*phi(x, y, z, t)**2*(1 - phi(x, y, z, t))**2*(rho_v(x, y, z, t)/rho_vs(T(x, y, z, t)) - 1) - 2**(1/2)*W*cos_theta*phi(x, y, z, t)*(1 - phi(x, y, z, t))*ng_psi(x, y, z, t), -Derivative((delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*(rho_i*phi(x, y, z, t) + (1 - phi(x, y, z, t))*rho_v(x, y, z, t)), t) - Derivative(S_sh(psi_s(x, y, z, t))*((phi(x, y, z, t) - 1)*D_v(T(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), x)/T(x, y, z, t) + W*a_at*(rho_i - rho_v(x, y, z, t))*sig_v(rho_v(x, y, z, t), T(x, y, z, t))*r_phi(phi_t(x, y, z, t), rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), x)/ng_phi(x, y, z, t)), x) - Derivative(S_sh(psi_s(x, y, z, t))*((phi(x, y, z, t) - 1)*D_v(T(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), y)/T(x, y, z, t) + W*a_at*(rho_i - rho_v(x, y, z, t))*sig_v(rho_v(x, y, z, t), T(x, y, z, t))*r_phi(phi_t(x, y, z, t), rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), y)/ng_phi(x, y, z, t)), y) - Derivative(S_sh(psi_s(x, y, z, t))*((phi(x, y, z, t) - 1)*D_v(T(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), z)/T(x, y, z, t) + W*a_at*(rho_i - rho_v(x, y, z, t))*sig_v(rho_v(x, y, z, t), T(x, y, z, t))*r_phi(phi_t(x, y, z, t), rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), z)/ng_phi(x, y, z, t)), z), -Derivative(((delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*phi(x, y, z, t)*rho_i*c_i + (delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*(1 - phi(x, y, z, t))*C_g + (1 - (delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t))))*rho_r*c_r)*(T(x, y, z, t) - T_0) + L_sub*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*(1 - phi(x, y, z, t))*rho_v(x, y, z, t), t) - Derivative((-((delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*phi(x, y, z, t)*k_i + (delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*(1 - phi(x, y, z, t))*k_a + (1 - (delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t))))*k_r)*Derivative(T(x, y, z, t), x) + L_sub*S_sh(psi_s(x, y, z, t))*((phi(x, y, z, t) - 1)*D_v(T(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), x)/T(x, y, z, t) + W*a_at*(rho_i - rho_v(x, y, z, t))*sig_v(rho_v(x, y, z, t), T(x, y, z, t))*r_phi(phi_t(x, y, z, t), rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), x)/ng_phi(x, y, z, t))), x) - Derivative((-((delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*phi(x, y, z, t)*k_i + (delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*(1 - phi(x, y, z, t))*k_a + (1 - (delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t))))*k_r)*Derivative(T(x, y, z, t), y) + L_sub*S_sh(psi_s(x, y, z, t))*((phi(x, y, z, t) - 1)*D_v(T(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), y)/T(x, y, z, t) + W*a_at*(rho_i - rho_v(x, y, z, t))*sig_v(rho_v(x, y, z, t), T(x, y, z, t))*r_phi(phi_t(x, y, z, t), rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), y)/ng_phi(x, y, z, t))), y) - Derivative((-((delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*phi(x, y, z, t)*k_i + (delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*(1 - phi(x, y, z, t))*k_a + (1 - (delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t))))*k_r)*Derivative(T(x, y, z, t), z) + L_sub*S_sh(psi_s(x, y, z, t))*((phi(x, y, z, t) - 1)*D_v(T(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), z)/T(x, y, z, t) + W*a_at*(rho_i - rho_v(x, y, z, t))*sig_v(rho_v(x, y, z, t), T(x, y, z, t))*r_phi(phi_t(x, y, z, t), rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), z)/ng_phi(x, y, z, t))), z), rho_vs(T(x, y, z, t)) - m_w*p_u*exp(b_0 + b_1*T_u/T(x, y, z, t) + b_2*log(T(x, y, z, t)/T_u) + b_3*T(x, y, z, t)/T_u)/(k_B*T(x, y, z, t)), b_0 - (9.607771), b_1 - (-5724.3946), b_2 - (3.519982), b_3 - (-0.007258396), D_v(T(x, y, z, t)) - D_F*(p_F/p_g)*(T(x, y, z, t)/T_F)**alpha_D, alpha_D - 1.81, lam_c(T(x, y, z, t)) - 2**(1/2)*W*k_B*rho_i*T(x, y, z, t)/(6*gamma_iv*m_w), tau_S041(T(x, y, z, t)) - W**2*k_B*rho_i*T(x, y, z, t)*(2.506628274631*rho_i*(m_w/(k_B*T(x, y, z, t)))**(1/2)/alpha_c + a_k*(rho_i - rho_vs(T(x, y, z, t)))*W/D_v(T(x, y, z, t)))/(gamma_iv*m_w*rho_vs(T(x, y, z, t))), s_bar(T(x, y, z, t), rho_v(x, y, z, t)) - Min(Max(lam_c(T(x, y, z, t))*(rho_v(x, y, z, t)/rho_vs(T(x, y, z, t)) - 1), -s_cap), s_cap), tau_phi(T(x, y, z, t), rho_v(x, y, z, t)) - tau_S041(T(x, y, z, t))/(1 + 1.9582*s_bar(T(x, y, z, t), rho_v(x, y, z, t))**2 - 7.5986*s_bar(T(x, y, z, t), rho_v(x, y, z, t))**4 + 24.7965*s_bar(T(x, y, z, t), rho_v(x, y, z, t))**6 - 34.8477*s_bar(T(x, y, z, t), rho_v(x, y, z, t))**8), S_sh(psi_s(x, y, z, t)) - (0.5*(2*Min(Max(psi_s(x, y, z, t), 0), 0.5))**m_sh - 0.5*(2 - 2*Max(Min(psi_s(x, y, z, t), 1), 0.5))**m_sh + 0.5), m_sh - ell_s/xi_g, sig_v(rho_v(x, y, z, t), T(x, y, z, t)) - Max(0, Min(1, rho_v(x, y, z, t)/(eps_v*rho_vs(T(x, y, z, t))))), r_phi(phi_t(x, y, z, t), rho_v(x, y, z, t), T(x, y, z, t)) - (Min(phi_t(x, y, z, t), 0) + sig_v(rho_v(x, y, z, t), T(x, y, z, t))*Max(phi_t(x, y, z, t), 0)), ng_phi(x, y, z, t) - (Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2 + (eps_grad/W)**2)**(1/2), ng_psi(x, y, z, t) - ((Derivative(S_sh(psi_s(x, y, z, t)), x)**2 + Derivative(S_sh(psi_s(x, y, z, t)), y)**2 + Derivative(S_sh(psi_s(x, y, z, t)), z)**2 + (eps_grad/xi_g)**2)**(1/2) - eps_grad/xi_g), a_at - 2**(1/2)/2, a_k - 0.5539003, phi_0(x, y, z) - Min(1, f_ice0(x, y, z)/(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))), b_th/2 - ell_s*log(exp(b_th/(2*ell_s))/2 + (exp(b_th/ell_s)/4 - 1)**(1/2)) - delta_g, ell_phi - 2**(1/2)*log(197/3)*W, ell_psi - 2*log(100/3)*xi_g, ell_pss - 2*log(100/3)*ell_s, W - eps_chi**(1/2)*R_min, W - 6*s_cap*gamma_iv*m_w/(2**(1/2)*rho_i*k_B*T_hi*U_imax), W - eps_q*ell_T/(2*J_k*(1 - k_a/k_i)), W - eps_q*ell_T/(2*G_g), c_W*h_m - W, xi_g - eps_q*ell_T/(2*m_ra), xi_g - b_min/x_leak, xi_g*(cos_theta**2)**(1/2) - (eps_c*ell_c*sin_theta - 0.4901291*W), 0.2235172*cos_theta**2*W**2*chi_c - eps_th*sin_theta*xi_g, C_Y*xi_g - eps_th*sin_theta*ell_c, c_xi*h_m - xi_g, h_m - ell_psi, h_m - ell_s, xi_g - eps_kg/kappa_gmax, 2*xi_g - ell_s, h_vox*(A_st/eps_s)**(1/b_st) - ell_s, ell_s - (2*delta_g/kappa_gmax)**(1/2), b_th - b_min, delta_w - delta_max, (1 - 2*(1/4 + eps_grad**2)**(1/2) + 2*eps_grad + 2*eps_grad*log((eps_grad + (1/4 + eps_grad**2)**(1/2))/(2*eps_grad)))*(cos_theta**2)**(1/2) - eps_thg*sin_theta, c_phi*eps_grad - eps_at, delta_M*b_ice - xi_g/2 - ell_s**2*kappa_gmax/2, N_f*(L_x/h_m + 2)*(L_y/h_m + 2) - N_u)
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Difference between the fitted $\rho_{vs}$ and Murphy Eq. 7 | At most $1.34\times10^{-5}$ relative on 193.15-273.16 K (S3), below the 0.025% fit accuracy of Eq. 7 itself (c003). The fitted law is kept. |
| Non-ideal vapor and air enhancement of $p_{ice}$ | Murphy c015 states that at 1 atm of air the increase is below 1%. It is not in the law, so $\rho_{vs}$ may be up to 1% low, uniformly enough that $U$ and $\gamma_T$ change by much less. |
| Uncertainty of the diffusivity anchor | $D_F$ is given to one figure (±2.5% from rounding). It lies 1.8% above Massman's law at all $T$ (S4), which itself carries ±7% and is fitted only above about $-20\,^\circ$C (massman c009). Kept as is; it scales the diffusion-limited rates linearly. |
| Cubic-ice vapor pressure below 200 K | Murphy c011/c012: cubic ice can be 3-11% higher at 200 K and transforms over minutes to days. The model assumes hexagonal ice. |
| Angle error from $\epsilon_g$ | At most 0.095$^\circ$ at 20$^\circ$/160$^\circ$, zero at 90$^\circ$ (S10). Kept in the model; this is its size. |
| Anti-trapping error from $\|\nabla\phi\|_\epsilon$ | $E_\phi=4.2\times10^{-5}$ of a correction that is itself $O(Wv_n/D_v)\le2.3\times10^{-11}$ (S049), so below $10^{-15}$ of the flux. |
| Initial ice-mass error of the simple mapping | $\delta_M\le(\xi_g/2+\ell_s^2\kappa_{g,max}/2)/b_{ice}$: 2.8% at $b_{ice}=5\,\mu$m, 0.7% at 20 $\mu$m, scaling as $O(h/b_{ice})$ (S13). It is a one-time error in the initial state, not in conservation. |
| Relaxation of a sharp $\phi_0$ to the $W$-profile | A 0/1 $f_{ice,0}$ gives a step that relaxes within $W$ in a time of order $\tau_\phi$. The symmetric profile changes ice volume only at $O(W^2\chi)$ per unit area, about $10^{-3}$ relative at a 5 $\mu$m radius. |
| Residual of the $Q(s)$ fit and $O(sW\chi)$ cross terms | At most $3.8\times10^{-4}$ of the speed for $\|s\|\le0.5$ (S049 S5); the largest sample tilt is 0.256 (S6). |
| Stefan flow | Vapor mole fraction at most 0.6% at 273 K (S050 S10). |

## Questions

- {'to': 'foreman', 'text': "S054's answer and its question Q2 are not in my inputs, and the work order states answers only for Q1, Q3, Q4 and Q5. I rebuilt the scope from S048-S050 and the work order's item (E). If S054.Q2 asked for something beyond this, please pass it on."}
- {'to': 'foreman', 'text': "Source flags for the claim review. (1) The number 273.15 is not in parameters.json. I cite massman_1998_f7c2-c011 (passed), but the number sits in its condition text, and c004, whose quote contains it, failed. I suggest adding T_C0 = 273.15 K to parameters.json. (2) The Table C1 values (murphy c014) and Fourteau's 258 K (fourteau c003) are in the claim text, not in the quoted span, though both claims passed. (3) Murphy c001 (Eq. 7) and Massman c001/c002/c014 (0.2178 cm2/s) failed; I used them only for comparison: 1.3e-5 and 1.8%."}
- {'to': 'foreman', 'text': "The diffusivity is anchored on Fourteau's 2e-5 m2/s at 258 K and an assumed 1 atm (A4); Fourteau gives neither the pressure nor the reference temperature. If Massman's 0.2178 cm2/s can be re-quoted so that it passes, the law becomes 0.2178 cm2/s (p0/p)(T/273.15)^1.81 and D_v drops by 1.8% everywhere. Should a re-read of Massman p. 7 or p. 12 be scheduled?"}
- {'to': 'foreman', 'text': 'Initial ice (S054.Q5): a mass-preserving mapping needs the global ratio of the integral of f_ice0 to the integral of w phi_0, and section 7 has no integral or sample-wide parameter. So I give phi_0 = Min(1, f_ice0/w), with relative ice-mass error up to (xi_g/2 + ell_s^2 kappa/2)/b_ice = 2.8% at 5 um. If the solver could supply one scalar computed from the input data as a run condition, phi_0 = Min(1, c_M f_ice0/w) with c_M from that ratio would preserve mass to the clip. Is that allowed?'}
- {'to': 'foreman', 'text': 'The limiter change (S7) changes the meaning of the field phi_t: it is now the unlimited rate, and d(phi)/dt = r_phi(phi_t, rho_v, T). The two are equal wherever rho_v >= eps_v rho_vs, which covers all normal operation. Output and tests should use r_phi, not phi_t, as the ice growth rate. No lower bound on eps_grad (Jacobian conditioning) is derived; the value 3e-5 gives a largest normal-derivative factor of 1/eps_grad, about 3e4, which the solver test should confirm.'}
- {'to': 'foreman', 'text': 'Still open and unchanged: with a 0/1 pore_mask (h_vox = h) the wall-tilt entry fails, because it needs ell_s >= 8.4 um against 0.643 um (S048/S049 user question). Test geometry must also respect ell_T >= 22.2 um, contact lengths >= 5.8 um and contact radii >= 3.8 um at 20 and 160 deg, grains >= 2.06 um thick, and grain radius >= 2.36 um at h = 0.165 um, or else use a finer h per test with the same value rule.'}

