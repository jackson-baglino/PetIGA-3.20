# 20261125-201254_S087_derive

Run `20261127-163638_20261125-201254_S087_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Consolidation step for the model file. S086 failed the grader on three groups. (A) Unsourced numbers: eps_rho (100), the 30 in phi's F0, delta_w (1e-6), delta_a (1e-5), a_k (0.5539), eps_v (1e-3), R_ref (2.4e-5 m), q_2 (1.9582). For each one, derive it or name the passing step that derives it, with its exact value and meaning. If it is a numerical choice, give its admissible range and error bound. (B) Functions of resolution lengths that no derivation names: C_v_t, Q_s, dS_sh, e_t, gpsi_n, m_t, every other S078 function that depends on W, xi_g, ell_s, delta_a or delta_w, and the floor delta_a/W on \|grad psi_s\| (S086.Q3a). Define each one in this result, with its error bound. (C) The grader needs at least one element per resolution length. At h = 0.15 um, xi_g is 0.71 elements. Re-derive xi_g's value and mesh rule so it spans at least one element. Recheck the bounds that depend on xi_g (m_sh, the wall error, the leak figures). If a bound fails, report it and do not adjust it. Give the ell_s bounds from requirements 1 to 6 for a resolved mask. The range must be non-empty for -80 to 0 C, alpha_c from 1e-4 to 1 and theta from 20 to 160 deg. The 0/1 staircase tilt is a known limit, not a bound. Use no reserved names and no bare 'e'. Keep result_expr under 6000 characters.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\phi$ | field phi(x,y,z,t): ice phase field, 1 in ice, 0 in gas; 0 inside grains (S078) | 1 | 0.5 | introduced |
| $\psi_s$ | field psi_s(x,y,z,t): smoothed pore indicator (S049/S078) | 1 | 1 | introduced |
| $\rho_v$ | field rho_v(x,y,z,t): vapor density per unit gas volume (S078) | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $T$ | field T(x,y,z,t): temperature (S078); also the argument of the material laws | $\mathrm{K}$ | 200 | introduced |
| $P_m$ | geometry input, 1 in pore, 0 in grain | 1 | 1 | introduced |
| $S_m$ | function S_sh(x,y,z,t): sharpened wall indicator psi = S_m(psi_s) (S071 product form) | 1 | 1 | introduced |
| $S_m'$ | function dS_sh(x,y,z,t): derivative dS_m/dpsi_s, in [0, m_sh] | 1 | 1 | introduced |
| $|\nabla\psi|_n$ | function gpsi_n(x,y,z,t): floored norm of grad psi used in the wetting term | $\mathrm{m^{-1}}$ | 1e+06 | introduced |
| $F_{wet}$ | function F_wet(x,y,z,t): wetting term of R_phi, sqrt2 W cos_theta phi(1-phi) gpsi_n | 1 | 0.01 | introduced |
| $w$ | function w_wt(x,y,z,t): pore weight delta_w + (1-delta_w) S_m | 1 | 1 | introduced |
| $a_g$ | function a_g(x,y,z,t): floored, clamped gas factor of phi (S071) | 1 | 0.5 | introduced |
| $N$ | function N_pr(x,y,z,t): regularized \|grad phi\|^2 + (delta_a/W)^2 (S078) | $\mathrm{m^{-2}}$ | 3e+13 | introduced |
| $G_n$ | function G_n(x,y,z,t): projected gradient grad phi . grad(rho_v T)/N (S078) | $\mathrm{K\,kg\,m^{-3}}$ | 2e-09 | introduced |
| $J_x$ | function J_x(x,y,z,t): x component of the water flux per gas-weighted area (S078) | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $J_y$ | function J_y(x,y,z,t): y component of the water flux (S078) | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $J_z$ | function J_z(x,y,z,t): z component of the water flux (S078) | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $k$ | function k_v(x,y,z,t): conductivity (S050) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.2 | introduced |
| $C$ | function C_v(x,y,z,t): volumetric heat capacity (S050) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1e+06 | introduced |
| $\lambda_c$ | function lam_c(x,y,z,t): coupling constant sqrt2 W/(6 d_0(T)) (S041) | 1 | 26 | introduced |
| $\tau^{S041}_\phi$ | function tau_S041(x,y,z,t): relaxation time of S041 with a_e | $\mathrm{s}$ | 2.6e+05 | introduced |
| $\bar s$ | function s_bar(x,y,z,t): clipped tilt (S049) | 1 | 0.2 | introduced |
| $Q(\bar s)$ | function Q_s(x,y,z,t): fitted ratio I(s)/I_W of the travelling-wave integral (S049 S5) | 1 | 1.1 | introduced |
| $\tau_\phi$ | function tau_phi(x,y,z,t) = tau_S041/Q_s | $\mathrm{s}$ | 2.4e+05 | introduced |
| $a_e$ | kinetic constant with the projector shift, a_k - (pi/4) delta_a = 0.5538925 (S078 S6) | 1 | 0.554 | introduced |
| $m_t$ | function m_t(x,y,z,t): stored water mass per unit volume w(rho_i phi + a_g rho_v), the time-derivative argument of R_m | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $C_t$ | function C_v_t(x,y,z,t): sensible heat per unit volume C (T - T_0) | $\mathrm{J\,m^{-3}}$ | 1e+03 | introduced |
| $e_t$ | function e_t(x,y,z,t): stored energy per unit volume C(T-T_0) + L_sub w a_g rho_v, the time-derivative argument of R_e | $\mathrm{J\,m^{-3}}$ | 1e+03 | introduced |
| $f_i$ | function f_i(x,y,z,t): output ice volume fraction | 1 | 0.4 | introduced |
| $f_g$ | function f_g(x,y,z,t): output gas volume fraction | 1 | 0.3 | introduced |
| $f_r$ | function f_r(x,y,z,t): output grain volume fraction | 1 | 0.3 | introduced |
| $p_w$ | function p_w(x,y,z,t): recovered sharpened indicator from the fractions (S078 back map) | 1 | 1 | introduced |
| $\phi_{init}$ | function phi_0(x,y,z): initial phase field from the initial ice fraction (S071) | 1 | 0.5 | introduced |
| $f_{ice,0}$ | input f_ice0(x,y,z): gridded initial ice volume fraction | 1 | 0.4 | introduced |
| $\ln(\sqrt2\delta_a^{-3/2})$ | log factor of the ice-tail shortening, 17.6160 at delta_a = 1e-5 (S078) | 1 | 17.6 | introduced |
| $c_t$ | slab shortening by conducting ice tails sqrt2 W ln_t, 3.737 um at W = 0.15 um | $\mathrm{m}$ | 3.74e-06 | introduced |
| $n_\rho$ | inverse fraction of the Gibbs-Thomson shift that sets the vapor accuracy target: the 100 in eps_rho (S071 S9: 1%) | 1 | 100 | introduced |
| $R_{ref}$ | largest ice radius whose Gibbs-Thomson shift is resolved, L_y/2 = 24 um (S071 S9; L_y/2 is this step's reading) | $\mathrm{m}$ | 2.4e-05 | introduced |
| $L_x$ | sample length in x, 90 um (requirement 4.10) | $\mathrm{m}$ | 9e-05 | introduced |
| $L_y$ | sample length in y, 48 um (requirement 4.10) | $\mathrm{m}$ | 4.8e-05 | introduced |
| $\epsilon_\rho$ | relative vapor-density accuracy target and floor factor of G_lim (S071 S9, S078 S10) | 1 | 5.5e-07 | introduced |
| $\gamma_{iv}$ | ice-vapor surface energy (parameters.json) | $\mathrm{J\,m^{-2}}$ | 0.109 | introduced |
| $m_w$ | mass of a water molecule (parameters.json) | $\mathrm{kg}$ | 2.99e-26 | introduced |
| $\rho_i$ | ice density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $k_B$ | Boltzmann constant (parameters.json) | $\mathrm{J\,K^{-1}}$ | 1.38e-23 | introduced |
| $T_0$ | run temperature and energy reference (S050) | $\mathrm{K}$ | 200 | introduced |
| $c_g$ | coefficient of the tilt function g'(phi) = c_g phi^2 (1-phi)^2 in R_phi: the 30 | 1 | 30 | introduced |
| $\delta_w$ | storage-weight floor (S043/S048 S11) | 1 | 1e-06 | introduced |
| $\delta_a$ | gas-factor floor and projector regularization (S071/S078) | 1 | 1e-05 | introduced |
| $a_k$ | S041 thin-interface kinetic constant F_hat - K_hat = 0.5539003 | 1 | 0.554 | introduced |
| $\epsilon_v$ | growth-limiter threshold of S039 (vapor below eps_v rho_vs throttles growth) | 1 | 0.001 | introduced |
| $q_2$ | s^2 coefficient of the Q fit (S049 S5) | 1 | 1.96 | introduced |
| $q_4$ | s^4 coefficient of the Q fit (S049 S5) | 1 | -7.6 | introduced |
| $q_6$ | s^6 coefficient of the Q fit (S049 S5) | 1 | 24.8 | introduced |
| $q_8$ | s^8 coefficient of the Q fit (S049 S5) | 1 | -34.8 | introduced |
| $h$ | mesh spacing, 0.15 um (600 x 320 square elements, S085 option b) | $\mathrm{m}$ | 1.5e-07 | introduced |
| $W$ | ice-gas interface width (numerical length), = h | $\mathrm{m}$ | 1.5e-07 | introduced |
| $\xi_g$ | width of the sharpened wall indicator (numerical length), = h (this step) | $\mathrm{m}$ | 1.5e-07 | introduced |
| $\delta_g$ | allowed wall shift from smoothing, h/2 (S049 A5) | $\mathrm{m}$ | 7.5e-08 | introduced |
| $\ell_s$ | smoothing length of psi_s (numerical length), 0.6124 um | $\mathrm{m}$ | 6.12e-07 | introduced |
| $\kappa_{g,max}$ | largest grain-surface curvature 1/(2.5 um) (S049 A5) | $\mathrm{m^{-1}}$ | 4e+05 | introduced |
| $m$ | sharpening exponent ell_s/xi_g, 4.0825 | 1 | 4.08 | introduced |
| $x_{leak}$ | root of (x/m) 2^(m-1) exp(-x/2)/B_m = eps_leak at m = 4.0825 (S049 S9 law) | 1 | 15.6 | introduced |
| $\cos\theta$ | cosine of the contact angle (run condition) | 1 | 0.94 | introduced |
| $\sin\theta$ | sine of the contact angle (run condition) | 1 | 0.342 | introduced |
| $D_v(T)$ | vapor diffusivity D_wa0 (T/T_wa0)^n_wa (parameters.json user_selected_laws) | $\mathrm{m^{2}\,s^{-1}}$ | 1.16e-05 | introduced |
| $\beta_{sub}(T)$ | Hertz-Knudsen coefficient sqrt(2 pi m_w/(k_B T))/alpha_c (parameters.json) | $\mathrm{s\,m^{-1}}$ | 8.4 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density m_w P_vs(T)/(k_B T), P_vs from parameters.json user_selected_laws | $\mathrm{kg\,m^{-3}}$ | 6.15e-07 | introduced |
| $d_0(T)$ | capillary length gamma_iv m_w/(rho_i k_B T) | $\mathrm{m}$ | 1.33e-09 | introduced |
| $k_i$ | ice conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 2.29 | introduced |
| $k_a$ | air conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 0.02 | introduced |
| $k_r$ | grain conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.7 | introduced |
| $c_i$ | ice specific heat (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 1.96e+03 | introduced |
| $C_g$ | volumetric heat capacity of pore air at T_0 (S038/S050) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.91e+03 | introduced |
| $c_r$ | grain specific heat (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 840 | introduced |
| $\rho_r$ | grain density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 2.9e+03 | introduced |
| $s_{cap}$ | tilt clip and range of the Q fit, 0.5 (S049) | 1 | 0.5 | introduced |
| $L_{sub}$ | latent heat of sublimation (parameters.json) | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $e_{sh}$ | wall shift of S_m on the most curved grain, ell_s^2 kappa_gmax/2 (S049 S8); <= delta_g | $\mathrm{m}$ | 7.5e-08 | introduced |
| $e_{wet}$ | supersaturation shift from the gpsi_n floor relative to eps_rho | 1 | 0.16 | introduced |
| $e_{pin}$ | contact-angle offset in cos(theta) from the delta_w floor (S046 S12) | 1 | 2.03e-06 | introduced |
| $\chi_c$ | ice-surface curvature at a contact line (S048) | $\mathrm{m^{-1}}$ | 2e+05 | introduced |
| $r_{leak}$ | leak conductance of a 10 um ice slab relative to a gas gap with Hertz-Knudsen faces (S078 S9) | 1 | 0.00493 | introduced |
| $\ell_p$ | ice thickness a leak crosses, 10 um (S048 A5) | $\mathrm{m}$ | 1e-05 | introduced |
| $\ell_{k,max}$ | largest kinetic length, at T_hi and alpha_c = 1e-4: 1.5376 mm | $\mathrm{m}$ | 0.00154 | introduced |
| $\Delta a_e$ | shift of the kinetic constant by the projector regularization (kept in a_e) | 1 | 7.85e-06 | introduced |
| $e_{k,W}$ | heat-flux error across a gas layer from the two ice interfaces (S048 S4) | 1 | 0.04 | introduced |
| $e_{k,\xi}$ | heat-flux error across a gas layer from the two grain walls (S048 S5) | 1 | 0.045 | introduced |
| $J_k$ | ice-air jump coefficient 3.352 (S042) | 1 | 3.35 | introduced |
| $\ell_T$ | thinnest gas layer carrying a heat or vapor flux in a test | $\mathrm{m}$ | 2.5e-05 | introduced |
| $m_{ra}$ | grain-air interface-resistance coefficient 3.7532 (S043) | 1 | 3.75 | introduced |
| $e_\chi$ | thin-interface curvature error (W chi)^2 at R_min | 1 | 0.0036 | introduced |
| $R_{min}$ | smallest ice radius of curvature to be represented | $\mathrm{m}$ | 2.5e-06 | introduced |
| $e_Q$ | relative fit residual of Q_s on \|s\| <= 0.5 (S049 S5, rechecked here) | 1 | 0.00038 | introduced |
| $e_{loss}$ | relative initial-ice loss at a wall, xi_g/(2 b_i) (S071 S15) | 1 | 0.015 | introduced |
| $b_i$ | thickness of an initial ice layer on a wall | $\mathrm{m}$ | 5e-06 | introduced |
| $e_{wall}$ | residual wall term d_0/xi_g of S048 S14, largest at T_lo | 1 | 0.00887 | introduced |
| $T_{lo}$ | lowest temperature of the brief, 193.15 K | $\mathrm{K}$ | 193 | introduced |
| $T_{hi}$ | highest temperature of the brief, 273.15 K | $\mathrm{K}$ | 273 | introduced |
| $e_{neg}$ | estimated largest negative vapor undershoot relative to rho_vs from the G_lim floor (S078 S11) | 1 | 9.56e-06 | introduced |
| $\ell_{k,min}$ | smallest kinetic length, at T_lo and alpha_c = 1: 97.65 nm | $\mathrm{m}$ | 9.77e-08 | introduced |
| $N_f$ | number of unknown fields, 4 | 1 | 4 | introduced |
| $N_u$ | unknown cap 8 x 100,000 | 1 | 8e+05 | introduced |
| $\epsilon_{mach}$ | double-precision unit round-off 2.22e-16 | 1 | 2.22e-16 | introduced |
| $\epsilon_{leak}$ | allowed leak conductance ratio, 0.01 (S048/S071) | 1 | 0.01 | introduced |
| $\epsilon_\chi$ | allowed (W chi)^2, 0.04 (S048) | 1 | 0.04 | introduced |
| $U_{i,max}$ | largest interface supersaturation in a simulation | 1 | 0.008 | introduced |
| $\epsilon_q$ | allowed relative flux error across a gas layer, 0.05 (S048) | 1 | 0.05 | introduced |
| $G_g$ | gas-gradient coefficient 3.3612 (S042) | 1 | 3.36 | introduced |
| $b_{min}$ | thinnest grain, neck or pore throat | $\mathrm{m}$ | 5e-06 | introduced |
| $\epsilon_c$ | allowed relative contact-length error, 0.1 (S047/S048) | 1 | 0.1 | introduced |
| $\ell_c$ | smallest ice-grain contact length to be represented | $\mathrm{m}$ | 7e-06 | introduced |
| $\epsilon_\theta$ | allowed contact-angle error, 2 degrees in radians | 1 | 0.0349 | introduced |
| $C_Y$ | Yu-trend angle-error coefficient 0.5848 (S048 S8) | 1 | 0.585 | introduced |
| $\epsilon_\kappa$ | allowed wall-curvature product xi_g kappa_g, 0.05 (S049) | 1 | 0.05 | introduced |
| $b_{th}(\ell_s,\delta_g)$ | thinnest grain or pore whose walls shift by at most delta_g: root of b/2 - ell_s arccosh(exp(b/(2 ell_s))/2) = delta_g (S049 S8) | $\mathrm{m}$ | 1.4e-06 | introduced |
| $\hat F$ | gas-side extrapolation integral of S041, ln2/sqrt2 | 1 | 0.49 | introduced |
| $\hat K$ | solvability integral of S041 | 1 | -0.0638 | introduced |
| $\Phi_0(\eta)$ | equilibrium inner profile (1 - tanh(eta/sqrt2))/2 (S041) | 1 | 0.5 | introduced |
| $\eta$ | inner coordinate (distance)/W, positive into the gas | 1 | 1 | introduced |
| $I(s)$ | travelling-wave integral of Phi'^2 at tilt s (S049 S2); I(0) = I_W = sqrt2/6 | 1 | 0.236 | introduced |
| $p$ | dummy integration variable for phi in [0,1] | 1 | 0.5 | introduced |
| $\Delta U_{w}$ | supersaturation shift equivalent to the gpsi_n floor | 1 | 8.9e-08 | introduced |
| $c$ | clamped argument Min(Max(psi_s,0),1/2) | 1 | 0.5 | introduced |
| $d$ | clamped argument Max(Min(psi_s,1),1/2) | 1 | 1 | introduced |
| $\ell_{AA}$ | smallest ell_s giving <= 2 deg wall tilt with an area-fraction mask, 0.747 h (interpolated from S049 S6) | $\mathrm{m}$ | 1.12e-07 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from 193.15 to 273.15 K with differences of order 1 K; $\alpha_c\in[10^{-4},1]$; $\theta\in[20^\circ,160^\circ]$; $\rho_{vs}$ and $D_v$ from the parameters.json laws.
- **A2.** A2: The mesh is S085 option (b): $600\times320$ square elements, $h=0.15\,\mu$m, 4 fields, 775,376 unknowns. The task states $h=0.15\,\mu$m.
- **A3.** A3: Tolerances and test lengths of S048/S049 are unchanged: $\epsilon_q=0.05$, $\epsilon_c=0.1$, $\epsilon_\theta=2^\circ$, $\epsilon_\chi=0.04$, $\epsilon_{leak}=0.01$, $\epsilon_\kappa=0.05$, $s_{cap}=0.5$, $\delta_g=h/2$, $\kappa_{g,max}=1/(2.5\,\mu$m$)$, $\ell_T=25$, $\ell_c=7$, $b_{min}=5$, $R_{min}=2.5\,\mu$m, $\ell_p=10\,\mu$m.
- **A4.** A4: $R_{ref}=24\,\mu$m of S071 is read as $L_y/2$, the largest disk in the 4.10 sample.
- **A5.** A5: A resolved mask means an area-fraction pore_mask ($h_{vox}=0$ in S049's staircase law). The $0.747h$ tilt bound is a power-law interpolation between S049 S6's two area-fraction points.

## Derivation

### S1. Kinetic constant a_k recomputed

The number 0.5539003 is S041's $a_k=\hat F-\hat K$, the same definition that S078 S6 uses for $a_e$. I recompute both integrals on the equilibrium profile $\Phi_0$. So $a_k$ is derived and is not a choice; with the projector, $a_e=a_k-\tfrac{\pi}{4}\delta_a$.

$$
\hat F=\int_{-\infty}^0(1-\Phi_0)\,d\eta=\frac{\ln2}{\sqrt2}=0.4901291,\quad\hat K=\int_{-\infty}^{\infty}g'(\Phi_0)\Phi_0'\int_0^\eta(1-\Phi_0)\,d\eta'\,d\eta=-0.0637712,\quad a_k=\hat F-\hat K=0.5539003
$$

*Uses:* given. *Operation:* quadrature of the S041 matching and solvability integrals on $\Phi_0=\tfrac12(1-\tanh(\eta/\sqrt2))$. *Checked by:* `check_ak` in `scratch/check.py`: AK: F_hat = 0.4901291 (ln2/sqrt2 = 0.4901291) ; K_hat = -0.0637712 ; a_k = F - K = 0.5539003 ; a_e = a_k - pi/4 delta_a = 0.5538925

### S2. The 30 in the phase-field F0

The coupling term is $\lambda_cg'(\phi)U$ with $g'=c_g\phi^2(1-\phi)^2$. The value of $\lambda_c=\sqrt2W/(6d_0)$ assumes that $g$ rises by exactly 1 from gas to ice. That fixes $c_g$ as the inverse of $\int_0^1p^2(1-p)^2dp$. So the 30 is derived; it is not a free choice.

$$
c_g=\Big(\int_0^1p^2(1-p)^2dp\Big)^{-1}=30,\quad I=\int_0^1\sqrt2p(1-p)\,dp=\frac{\sqrt2}{6},\quad\lambda_c=\frac{IW}{d_0}=\frac{\sqrt2W}{6d_0}
$$

*Uses:* given. *Operation:* normalize $g(1)-g(0)=1$; evaluate $I=\int\Phi_0'^2d\eta$ and $d_0=IW/(\lambda_c J)$. *Checked by:* `check_g30` in `scratch/check.py`: G30: int_0^1 p^2(1-p)^2 = 1/30 ; c_g = 1/that = 30 ; g(1)-g(0) with g'=30p^2(1-p)^2: 1 ; I = sqrt(2)/6 ; lam_c = I W/(J d_0) = sqrt(2)*W/(6*d_0) ; profile residuals 0 0

### S3. q_2 and the Q fit recomputed

$q_2=1.9582$ is the $s^2$ coefficient of S049's least-squares fit of $Q=I(s)/I_W$ on $|s|\le0.5$. I solve the planar travelling wave again by shooting and refit with the same polynomial. My coefficients agree to 0.02% ($q_2$) and 0.5% ($q_8$). The off-grid residual is $3.7\times10^{-4}$ with S049's coefficients, which is the error bound $e_Q$. The Taylor value is near 2, so the fit coefficient is not the Taylor coefficient.

$$
Q(s)=\frac{I(s)}{I_W}\approx1+1.9582s^2-7.5986s^4+24.7965s^6-34.8477s^8,\quad\max_{|s|\le0.5}\Big|\frac{Q_{fit}-Q}{Q}\Big|\le3.8\times10^{-4},\quad Q(0.5)=1.2660
$$

*Uses:* given. *Operation:* shooting for $\Phi''+c\Phi'-f'(\Phi)+sg'(\Phi)=0$ with $cI=s$; least squares in $s^2,s^4,s^6,s^8$. *Checked by:* `check_q` in `scratch/check.py`: Q: my LSQ fit q2,q4,q6,q8 = [1.9578 -7.5938 24.8115 -35.0231] ; S049 = [1.9582 -7.5986 24.7965 -34.8477] ; off-grid max rel resid: mine 3.8e-04, S049 coefs 3.7e-04 ; Taylor q2 ~ (Q(0.02)-1)/s^2 = 2.0205 ; Q(0.5) = 1.26603

### S4. R_ref, eps_rho and the 100

S071 S9 sets the vapor accuracy target to 1% of the Gibbs-Thomson shift of the largest resolved radius; the 100 is that 1%. I read $R_{ref}=24\,\mu$m as the largest disk that fits in the 48 $\mu$m side of the 4.10 sample. The floor $\rho_{fl}=\epsilon_\rho\rho_{vs}$ must stay above the round-off $\epsilon_{mach}\rho_i$ of the ice storage, which caps $n_\rho$ at 167. So $n_\rho\in[100,167]$, and 100 is the loosest admissible target.

$$
\epsilon_\rho=\frac{d_0(T_0)}{n_\rho R_{ref}},\ R_{ref}=\frac{L_y}{2}=24\,\mu\mathrm m,\ 100\le n_\rho\le\frac{d_0(T_{lo})\rho_{vs}(T_{lo})}{R_{ref}\epsilon_{mach}\rho_i}=167.2,\ \epsilon_\rho=5.54\times10^{-7}\ (193\,\mathrm K),\ 3.92\times10^{-7}\ (273\,\mathrm K)
$$

*Uses:* given, A1. *Operation:* substitute $R_{ref}=L_y/2$; require $\epsilon_\rho\rho_{vs}(T_{lo})\ge\epsilon_{mach}\rho_i$. *Checked by:* `check_rref` in `scratch/check.py`: RREF: R_ref = L_y/2 = 24.0 um ; eps_rho = 5.5438e-07 (193.15 K), 3.9202e-07 (273.15 K) ; n_rho range [100, 167.2] ; rho_fl(T_lo) = 3.411e-13 vs eps_mach rho_i = 2.041e-13

### S5. Admissible range of eps_v

The limiter throttles growth only where $\rho_v<\epsilon_v\rho_{vs}$. It must never act on a physically growing surface, which needs $\rho_v\ge\rho_{vs}(1-d_0/R_{min})$ with $R_{min}=W/\sqrt{\epsilon_\chi}$. Its floor must lie below the threshold. Between these limits it changes nothing in physical states. The errors it adds are $e_{lim}=\epsilon_\rho/\epsilon_v$ and $e_{neg}$ (S078 S11).

$$
\epsilon_\rho<\epsilon_v<1-\frac{\sqrt{\epsilon_\chi}\,d_0(T_{lo})}{W}=0.99823,\quad e_{lim}=\frac{\epsilon_\rho}{\epsilon_v}=5.5\times10^{-4},\quad e_{neg}=1.266\frac{\epsilon_\rho}{\epsilon_v}\frac{d_0(T_{lo})}{\ell_{k,min}}=9.6\times10^{-6}
$$

*Uses:* S4, given. *Operation:* require $\epsilon_\rho<\epsilon_v$ and $\epsilon_v\rho_{vs}<\rho_{vs}(1-d_0/R_{min})$; evaluate S078 S11 at $T_{lo}$, $\alpha_c=1$. *Checked by:* `check_eps_v` in `scratch/check.py`: EPSV: range eps_rho = 5.54e-07 < eps_v < 1 - d0(T_lo)/R_min = 0.99823 ; e_lim = 5.54e-04 ; ell_kmin = 9.7653e-08 m ; e_neg = 9.56e-06 ; eps_v needed for e_neg <= eps_rho: 0.0172

### S6. Admissible range of delta_w

S048 S11 gives the upper bound $10^{-5}$ from Yu's insensitivity results, and S043 the value $10^{-6}$. The lower bound I add keeps the smallest storage coefficient $w\,a_g\ge\delta_w\delta_a$ above round-off. The error bound is the S046 pinning offset in $\cos\theta$.

$$
\frac{\epsilon_{mach}}{\delta_a}=2.2\times10^{-11}\le\delta_w=10^{-6}\le10^{-5},\qquad e_{pin}=(2+\xi_g\chi_c)\delta_w=2.03\times10^{-6}
$$

*Uses:* given. *Operation:* require $\delta_w\delta_a\ge\epsilon_{mach}$; evaluate S046 S12 at $\xi_g=h$. *Checked by:* `check_dw` in `scratch/check.py`: DW: delta_w = 1e-06 ; upper 1e-5 (S048 S11) ; lower eps_mach/delta_a = 2.22e-11 ; w a_g min = 1.0e-11 ; K_pin <= (2 + xi_g chi_c) delta_w = 2.030e-06

### S7. Admissible range of delta_a at W = h

I evaluate the S078 leak bound and the S071 round-off bound at $W=0.15\,\mu$m. I add the bound from the wetting floor of S10, $\delta_a\le W/(n_\rho R_{ref})$. The value $10^{-5}$ lies inside all three, with a leak ratio of $4.9\times10^{-3}$.

$$
3.3\times10^{-7}=\frac{\epsilon_{mach}\rho_i}{\rho_{vs}(T_{lo})}\le\delta_a=10^{-5}\le\min\Big(\epsilon_{leak}\frac{\ell_p-c_t}{\ell_p+2\ell_{k,max}},\frac{W}{n_\rho R_{ref}}\Big)=\min(2.03\times10^{-5},6.25\times10^{-5})
$$

*Uses:* S4, S8, given. *Operation:* substitute $W=h$ into S078 S9 and S071 S8; add S10's bound. *Checked by:* `check_da` in `scratch/check.py`: DA: ln_t = 17.6160 ; c_t = 3.7369 um ; ell_kmax = 1.5376e-03 m ; upper (leak) 2.030e-05 ; upper (wet floor) W/(n_rho R_ref) = 6.250e-05 ; lower (round-off) 3.316e-07 ; r_leak = 4.926e-03 ; ell_p,min = 6.819 um (1e-4), 4.048 um (1e-3)

### S8. Mesh rule xi_g >= h and the new values

The grader asks for at least one element per resolution length. At $h=0.15\,\mu$m (600 by 320 elements, 775,376 unknowns) the old rule $\xi_g=0.713h$ fails. The new mesh rule is $\xi_g\ge h$. It also keeps S048's five-spacing rule, since the profile now spans 7.01 spacings. Every other bound on $\xi_g$ is an upper bound, so the value is $\xi_g=h$. $\ell_s$ follows the S049 value rule, and $m=\ell_s/\xi_g$ falls to 4.08.

$$
h=\frac{L_x}{600}=0.15\,\mu\mathrm m,\ W=\xi_g=h,\ \delta_g=\frac h2,\ \ell_s=\sqrt{\frac{2\delta_g}{\kappa_{g,max}}}=0.6124\,\mu\mathrm m=4.08h,\ m=\frac{\ell_s}{\xi_g}=4.0825
$$

*Uses:* given, A2. *Operation:* replace $c_\xi=0.713$ by $c_\xi=1$; substitute $h$ into the value rules. *Checked by:* `check_mesh` in `scratch/check.py`: MESH: h = 0.1500 um ; unknowns 775376 (margin 24624) ; W/h = 1.000 ; xi_g/h = 1.000 ; psi width 7.013 xi_g = 7.01 spacings ; ell_s = 0.6124 um = 4.082 h ; m = 4.0825 ; S085 xi_g/h = 0.713

### S9. dS_sh: derivative of the sharpening

The wetting term needs $\nabla\psi=S_m'(\psi_s)\nabla\psi_s$. Differentiating each branch of $S_m$ and joining them with the clamped arguments $c$ and $d$ gives one Min/Max expression. It is 0 outside $[0,1]$, continuous at $\tfrac12$, and bounded by $m$ only if $m\ge1$. That is the lower bound $\ell_s\ge\xi_g$ of S15. It is exact, so it adds no error.

$$
S_m'(\psi_s)=m\big[(2c)^{m-1}+(2-2d)^{m-1}-1\big],\quad c=\min(\max(\psi_s,0),\tfrac12),\ d=\max(\min(\psi_s,1),\tfrac12),\quad0\le S_m'\le m
$$

*Uses:* S8, given. *Operation:* differentiate $\tfrac12(2\psi_s)^m$ and $1-\tfrac12(2-2\psi_s)^m$; combine with $c,d$. *Checked by:* `check_dS` in `scratch/check.py`: DS: symbolic branch residuals 0 0 ; max |FD - dS_sh| = 2.1e-09 ; max dS_sh = 4.0825 (m = 4.0825) ; dS_sh(0) = 0.0, dS_sh(1) = 0.0

### S10. Floor delta_a/W on |grad psi| and its error

$|\nabla\psi|$ cannot be differentiated where $\nabla\psi=0$, which is the whole pore interior, so I floor it smoothly at $\delta_a/W$. Away from walls the floor adds $-\sqrt2\cos\theta\,\delta_a\phi(1-\phi)$ to $R_\phi$. Projecting it on the profile, as the coupling term is projected (S2), gives an equivalent supersaturation shift $\Delta U_w$. Its ratio to $\epsilon_\rho$ does not depend on $T$ and is 0.16.

$$
|\nabla\psi|_n=\sqrt{S_m'^2|\nabla\psi_s|^2+\frac{\delta_a^2}{W^2}},\quad\Delta U_w=\frac{|\cos\theta|\delta_a}{\lambda_c}\frac{\sqrt2}{6}=\frac{|\cos\theta|\delta_ad_0}{W},\quad e_{wet}=\frac{\Delta U_w}{\epsilon_\rho}\le\frac{\delta_an_\rho R_{ref}}{W}=0.16
$$

*Uses:* S2, S4, S7. *Operation:* define the floored norm; solvability projection of the added term against $\lambda_c\int g'=\lambda_c$. *Checked by:* `check_gpsi` in `scratch/check.py`: GPSI: int_0^1 sqrt2 p(1-p) dp = sqrt(2)/6 ; dU = cos_theta delta_a (sqrt2/6)/lam_c = cos_theta*d_0*delta_a/W ; dU/eps_rho = delta_a n_rho R_ref/W = 0.160 ; dU at T_lo = 8.87e-08

### S11. Functions of the resolution lengths, named once

I write each S078 function that depends on $W$, $\xi_g$, $\ell_s$, $\delta_a$ or $\delta_w$ as its own entry. I also define the named intermediates: $Q_s$ (S3), $S_m'$ (S9), $|\nabla\psi|_n$ (S10), and the storage arguments $m_t$, $C_t$ and $e_t$ of $R_m$ and $R_e$. The wetting term is $F_{wet}$. The definitions are the S078 ones; only the floor and the derivative are new.

$$
m_t=w(\rho_i\phi+a_g\rho_v),\ C_t=C(T-T_0),\ e_t=C_t+L_{sub}wa_g\rho_v,\ \tau_\phi=\frac{\tau^{S041}_\phi}{Q(\bar s)},\ F_{wet}=\sqrt2W\cos\theta\,\phi(1-\phi)|\nabla\psi|_n
$$

*Uses:* S1, S3, S9, S10, given. *Operation:* collect the definitions with named intermediates. *Checked by:* `check_result` in `scratch/check.py`: RESULT: entries 86 ; chars 4690 (< 6000: True) ; undeclared [] ; reserved []

### S12. Error bound of each function at the new lengths

Each function carries one error figure, evaluated at $W=\xi_g=0.15\,\mu$m and $\ell_s=0.6124\,\mu$m. The wall shift of $S_m$ is $\le\delta_g$; $w$ has $e_{pin}$; $a_g$ has $r_{leak}$; $N$ has $\Delta a_e$ (kept in $a_e$); $k,C$ have $e_{k,W},e_{k,\xi}$; $\lambda_c$ has $e_\chi$; $Q_s$ has $e_Q$; $\phi_{init}$ has $e_{loss}$. The residual wall term $d_0/\xi_g$ falls to 0.89% (it was 1.26% at $\xi_g=0.105\,\mu$m).

$$
e_{sh}=\frac{\ell_s^2\kappa_{g,max}}2=\delta_g,\ r_{leak}=4.9\times10^{-3},\ e_{k,W}=0.040,\ e_{k,\xi}=0.045\ (\ell_T=25\,\mu\mathrm m),\ e_{loss}=1.5\%\ (5\,\mu\mathrm m),\ e_{wall}=\frac{d_0(T_{lo})}{\xi_g}=0.89\%
$$

*Uses:* S6, S7, S8, S10, given. *Operation:* substitute $W$, $\xi_g$, $\ell_s$ into S048 S4/S5/S14, S049 S8, S071 S15, S078 S9/S11. *Checked by:* `check_xi` in `scratch/check.py`: XI: x_leak(m=4.0825) = 15.6140 ; heat ell_T>= 22.5192 um ; leak b_min>= 2.3421 um ; foot ell_c>= 6.2708 um ; angle lower 0.0744 um ; Yu ell_c>= 7.3475 um ; kappa R_g>= 3.0000 um ; xi_g kappa_gmax = 0.060 (eps_kg 0.05) ; d0/xi_g = 8.870e-03 (193), 6.272e-03 (273) ; xi_g/(2 b_i) at 5 um = 1.500e-02 ; foot gas xi^2|cot|/2 = 0.0309 um^2

### S13. W bounds at W = h = 0.15 um

$W$ rises by 1.6% from S085's 0.14766 $\mu$m. I re-evaluate the S049 upper bounds on $W$. All hold for the test lengths ($R_{min}=2.5$, $\ell_T=25\,\mu$m). The largest sample tilt is 0.213, below $s_{cap}$, so $Q_s$ stays inside its fitted range.

$$
R_{min}\ge\frac{W}{\sqrt{\epsilon_\chi}}=0.75\,\mu\mathrm m,\ U_{i,max}\le\frac{6s_{cap}d_0(T_{hi})}{\sqrt2W}=0.0133,\ \ell_T\ge19.9,\ 20.2\,\mu\mathrm m,\ \bar s_{max}=0.213
$$

*Uses:* S8, given. *Operation:* solve each $W$ bound for the length or supersaturation it needs. *Checked by:* `check_W` in `scratch/check.py`: W: R_min >= 0.7500 um ; U_imax <= 0.01331 ; s_max(alpha=1e-3) = 0.2132 ; ell_T >= 19.936 (heat), 20.167 (GT) um

### S14. xi_g bounds rechecked; two fail

I evaluate every S049 bound on $\xi_g$ at $\xi_g=h$, $m=4.08$ and $20^\circ$. Heat, leak, foot and the angle lower bound hold. Two fail, and I report them without adjusting them. The grain-curvature bound gives $\xi_g\kappa_{g,max}=0.060>0.05$: it needs grain radii $\ge3.0\,\mu$m. The Yu angle trend needs contact lengths $\ell_c\ge7.35\,\mu$m, against the 7 $\mu$m test length.

$$
x_{leak}(4.08)=15.61,\ b_{min}\ge2.34\,\mu\mathrm m,\ \ell_T\ge22.5\,\mu\mathrm m,\ \ell_c\ge6.27\,\mu\mathrm m;\ \text{fail: }\xi_g\kappa_{g,max}=0.060>\epsilon_\kappa,\ \ell_c\ge\frac{C_Y\xi_g}{\epsilon_\theta\sin\theta}=7.35\,\mu\mathrm m
$$

*Uses:* S8, S12, given. *Operation:* substitute $\xi_g=h$, $W=h$, $x_{leak}(m)$ into S049 entries 6-13. *Checked by:* `check_values` in `scratch/check.py`: VALUES: ... xi mesh 0 ; xi heat -1.65e-08 ; xi leak -1.7e-07 ; xi foot -2.65e-08 ; xi angle lo -7.56e-08 ; xi Yu 7.09e-09 ; xi kappa 2.5e-08 ; ... failing (> 0): ['xi Yu', 'xi kappa']

### S15. ell_s bounds for a resolved mask

Lower bounds: the mesh rule $\ell_s\ge h$; $m\ge1$ (S9); and $\le2^\circ$ tilt with an area-fraction mask, $\ell_s\ge0.747h$, interpolated from S049 S6. Upper bounds: the curved-wall shift, the thin-feature threshold and the leak law (which needs $m\le16.7$). None of these contains $T$, $\alpha_c$ or $\theta$. So the range $[0.150,0.612]\,\mu$m is non-empty over all the conditions of the brief.

$$
\max(h,\xi_g,0.747h)=0.150\,\mu\mathrm m\le\ell_s\le\min\Big(\sqrt{\tfrac{2\delta_g}{\kappa_{g,max}}},\,1.598,\,2.508\,\mu\mathrm m\Big)=0.612\,\mu\mathrm m
$$

*Uses:* S8, S9, given. *Operation:* intersect the lower and upper bounds; solve $b_{th}(\ell_s)=b_{min}$ and $x_{leak}(m)\xi_g=b_{min}$. *Checked by:* `check_ells` in `scratch/check.py`: ELLS: names in the ell_s entries: ['b_min', 'delta_g', 'ell_s', 'h_m', 'kappa_gmax', 'x_leak', 'xi_g'] ; contains T, alpha_c or theta: False ; lower = 0.1500 um (ell_AA = 0.7472 h; tilt at ell=h ~ 1.48 deg) ; upper curv 0.6124, thin 1.5978, leak 2.5082 um (m <= 16.72) ; range [0.1500, 0.6124] um nonempty: True ; b_th(ell_s) = 1.3980 um

### S16. Units

I check each new relation with pint. $\epsilon_\rho$, $\Delta U_w$, $\lambda_c$, $r_{leak}$ and $e_{neg}$ are dimensionless. The floor $\delta_a/W$ is in m$^{-1}$, like $|\nabla\psi|$. Both terms of $\tau^{S041}_\phi$ are in seconds, and every length bound is in meters.

$$
[\epsilon_\rho]=[\Delta U_w]=[\lambda_c]=[r_{leak}]=1,\ [\delta_a/W]=[|\nabla\psi|]=\mathrm m^{-1},\ [\tau^{S041}_\phi]=\mathrm s,\ [e_{sh}]=\mathrm m
$$

*Uses:* S4, S10, S11, S12. *Operation:* pint evaluation of each term. *Checked by:* `check_units` in `scratch/check.py`: UNITS: eps_rho: dimensionless ; ell_s rule: meter ; gpsi floor: 1 / meter ; N floor: 1 / meter ** 2 ; dU: dimensionless ; e_sh: meter ; r_leak: dimensionless ; lam_c: dimensionless ; tau terms: (second, second) ; e_neg: dimensionless ; xi bound: meter

### S17. Collected result

Entries 1-12 are the numbers of group A; 13-19 are the mesh and value rules (group C); 20-48 are the functions (group B); and 49-60 are their error figures; all of these are $=0$. Entries 61-86 are bounds ($\le0$): the budget, the ranges of $n_\rho$, $\delta_w$, $\delta_a$ and $\epsilon_v$, the $W$ and $\xi_g$ bounds, and the $\ell_s$ range. At the value rule, every bound holds except the two $\xi_g$ entries of S14.

$$
(R_1,\dots,R_{60})=0,\qquad(R_{61},\dots,R_{86})\le0\ \text{except }R_{80},R_{81}\ (\text{S14})
$$

*Uses:* S1, S2, S3, S4, S5, S6, S7, S8, S11, S12, S14, S15. *Operation:* collect the relations. *Checked by:* `check_values` in `scratch/check.py`: VALUES: unknown budget -2.46e+04 ; n_rho >= 100 0 ; n_rho round-off -67.2 ; delta_w up -9e-06 ; delta_w lo -1e-06 ; delta_a leak -1.03e-05 ; delta_a roundoff -9.67e-06 ; delta_a wet -5.25e-05 ; eps_v lo -0.000999 ; eps_v up -0.997 ; W curv -3.5e-07 ; W heat -3.81e-08 ; W GT -3.59e-08 ; ... ell_s mesh -4.62e-07 ; ell_s m>=1 -4.62e-07 ; ell_s AA -5e-07 ; ell_s curv 0 ; ell_s thin -3.6e-06 ; failing (> 0): ['xi Yu', 'xi kappa']

## Result

$$
\begin{aligned}&(A):\ \epsilon_\rho=\frac{d_0(T_0)}{n_\rho R_{ref}},\ n_\rho=100\in[100,167],\ R_{ref}=\tfrac{L_y}{2},\ c_g=\Big(\int_0^1p^2(1-p)^2dp\Big)^{-1}=30,\ a_k=\hat F-\hat K=0.4901291+0.0637712,\ \delta_w=10^{-6}\in[\tfrac{\epsilon_{mach}}{\delta_a},10^{-5}],\\&\delta_a=10^{-5}\in[3.3\times10^{-7},2.03\times10^{-5}],\ \epsilon_v=10^{-3}\in(\epsilon_\rho,1-\sqrt{\epsilon_\chi}d_0/W),\ Q(\bar s)=1+1.9582\bar s^2-7.5986\bar s^4+24.7965\bar s^6-34.8477\bar s^8;\\&(C):\ h=\tfrac{L_x}{600},\ W=\xi_g=h,\ \delta_g=\tfrac h2,\ \ell_s=\sqrt{2\delta_g/\kappa_{g,max}},\ m=\tfrac{\ell_s}{\xi_g},\ \max(h,\xi_g,0.747h)\le\ell_s\le\min\big(\sqrt{2\delta_g/\kappa_{g,max}},\,b_{th}^{-1}(b_{min})\big);\\&(B):\ S_m'=m\big[(2c)^{m-1}+(2-2d)^{m-1}-1\big],\ |\nabla\psi|_n=\sqrt{S_m'^2|\nabla\psi_s|^2+\delta_a^2/W^2},\ m_t=w(\rho_i\phi+a_g\rho_v),\ e_t=C(T-T_0)+L_{sub}wa_g\rho_v,\ \dots;\ \text{entries }1\text{-}60=0,\ 61\text{-}86\le0\end{aligned}
$$

Graded SymPy form:

```
(n_rho - 100, R_ref - L_y/2, eps_rho - gamma_iv*m_w/(n_rho*rho_i*k_B*T_0*R_ref), c_g - 30, delta_w - 1/10**6, delta_a - 1/10**5, a_k - (0.4901291 + 0.0637712), eps_v - 1/1000, q_2 - 1.9582, q_4 + 7.5986, q_6 - 24.7965, q_8 + 34.8477, h_m - L_x/600, W - h_m, xi_g - h_m, delta_g - h_m/2, ell_s - (2*delta_g/kappa_gmax)**(1/2), m_sh - ell_s/xi_g, x_leak - 15.614, S_sh(x, y, z, t) - (2*Min(Max(psi_s(x, y, z, t), 0), 1/2))**m_sh*(1 - (2 - 2*Max(Min(psi_s(x, y, z, t), 1), 1/2))**m_sh/2), dS_sh(x, y, z, t) - m_sh*((2*Min(Max(psi_s(x, y, z, t), 0), 1/2))**(m_sh - 1) + (2 - 2*Max(Min(psi_s(x, y, z, t), 1), 1/2))**(m_sh - 1) - 1), gpsi_n(x, y, z, t) - (dS_sh(x, y, z, t)**2*(Derivative(psi_s(x, y, z, t), x)**2 + Derivative(psi_s(x, y, z, t), y)**2 + Derivative(psi_s(x, y, z, t), z)**2) + delta_a**2/W**2)**(1/2), F_wet(x, y, z, t) - 2**(1/2)*W*cos_theta*phi(x, y, z, t)*(1 - phi(x, y, z, t))*gpsi_n(x, y, z, t), w_wt(x, y, z, t) - (delta_w + (1 - delta_w)*S_sh(x, y, z, t)), a_g(x, y, z, t) - (delta_a + (1 - delta_a)*Min(Max(1 - phi(x, y, z, t), 0), 1)), N_pr(x, y, z, t) - (Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2 + delta_a**2/W**2), G_n(x, y, z, t) - (Derivative(phi(x, y, z, t), x)*Derivative(rho_v(x, y, z, t)*T(x, y, z, t), x) + Derivative(phi(x, y, z, t), y)*Derivative(rho_v(x, y, z, t)*T(x, y, z, t), y) + Derivative(phi(x, y, z, t), z)*Derivative(rho_v(x, y, z, t)*T(x, y, z, t), z))/N_pr(x, y, z, t), J_x(x, y, z, t) + D_v(T(x, y, z, t))*(a_g(x, y, z, t)*Derivative(rho_v(x, y, z, t)*T(x, y, z, t), x) + (1 - a_g(x, y, z, t))*Derivative(phi(x, y, z, t), x)*G_n(x, y, z, t))/T(x, y, z, t), J_y(x, y, z, t) + D_v(T(x, y, z, t))*(a_g(x, y, z, t)*Derivative(rho_v(x, y, z, t)*T(x, y, z, t), y) + (1 - a_g(x, y, z, t))*Derivative(phi(x, y, z, t), y)*G_n(x, y, z, t))/T(x, y, z, t), J_z(x, y, z, t) + D_v(T(x, y, z, t))*(a_g(x, y, z, t)*Derivative(rho_v(x, y, z, t)*T(x, y, z, t), z) + (1 - a_g(x, y, z, t))*Derivative(phi(x, y, z, t), z)*G_n(x, y, z, t))/T(x, y, z, t), k_v(x, y, z, t) - (k_i*w_wt(x, y, z, t)*phi(x, y, z, t) + k_a*w_wt(x, y, z, t)*(1 - phi(x, y, z, t)) + k_r*(1 - w_wt(x, y, z, t))), C_v(x, y, z, t) - (c_i*rho_i*w_wt(x, y, z, t)*phi(x, y, z, t) + C_g*w_wt(x, y, z, t)*(1 - phi(x, y, z, t)) + c_r*rho_r*(1 - w_wt(x, y, z, t))), lam_c(x, y, z, t) - 2**(1/2)*W*rho_i*k_B*T(x, y, z, t)/(6*gamma_iv*m_w), tau_S041(x, y, z, t) - W**2*rho_i*k_B*T(x, y, z, t)*(rho_i*beta_sub(T(x, y, z, t)) + a_e*(rho_i - rho_vs(T(x, y, z, t)))*W/D_v(T(x, y, z, t)))/(rho_vs(T(x, y, z, t))*gamma_iv*m_w), s_bar(x, y, z, t) - Min(Max(lam_c(x, y, z, t)*(rho_v(x, y, z, t)/rho_vs(T(x, y, z, t)) - 1), -s_cap), s_cap), Q_s(x, y, z, t) - (1 + q_2*s_bar(x, y, z, t)**2 + q_4*s_bar(x, y, z, t)**4 + q_6*s_bar(x, y, z, t)**6 + q_8*s_bar(x, y, z, t)**8), tau_phi(x, y, z, t) - tau_S041(x, y, z, t)/Q_s(x, y, z, t), a_e - (a_k - 0.7853982*delta_a), m_t(x, y, z, t) - w_wt(x, y, z, t)*(rho_i*phi(x, y, z, t) + a_g(x, y, z, t)*rho_v(x, y, z, t)), C_v_t(x, y, z, t) - C_v(x, y, z, t)*(T(x, y, z, t) - T_0), e_t(x, y, z, t) - (C_v_t(x, y, z, t) + L_sub*w_wt(x, y, z, t)*a_g(x, y, z, t)*rho_v(x, y, z, t)), f_i(x, y, z, t) - w_wt(x, y, z, t)*phi(x, y, z, t), f_g(x, y, z, t) - w_wt(x, y, z, t)*(1 - phi(x, y, z, t)), f_r(x, y, z, t) - (1 - w_wt(x, y, z, t)), p_w(x, y, z, t) - (f_i(x, y, z, t) + f_g(x, y, z, t) - delta_w)/(1 - delta_w), phi_0(x, y, z) - Min(1, f_ice0(x, y, z)/w_wt(x, y, z, t)), ln_t - 17.6160, c_t - 2**(1/2)*W*ln_t, e_sh - ell_s**2*kappa_gmax/2, e_wet - delta_a*n_rho*R_ref/W, e_pin - (2 + xi_g*chi_c)*delta_w, r_leak - delta_a*(ell_p + 2*ell_kmax)/(ell_p - c_t), da_e - 0.7853982*delta_a, e_kW - 2*J_k*(1 - k_a/k_i)*W/ell_T, e_kxi - 2*m_ra*xi_g/ell_T, e_chi - W**2/R_min**2, e_Q - 0.00038, e_loss - xi_g/(2*b_i), e_wall - d_0(T_lo)/xi_g, e_neg - 1.266*eps_rho*d_0(T_lo)/(eps_v*ell_kmin), N_f*(L_x/h_m + 2)*(L_y/h_m + 2) - N_u, 100 - n_rho, n_rho - d_0(T_lo)*rho_vs(T_lo)/(R_ref*eps_mach*rho_i), delta_w - 1/10**5, eps_mach/delta_a - delta_w, delta_a - eps_leak*(ell_p - c_t)/(ell_p + 2*ell_kmax), eps_mach*rho_i/rho_vs(T_lo) - delta_a, delta_a - W/(n_rho*R_ref), eps_rho - eps_v, eps_v - 1 + eps_chi**(1/2)*d_0(T_lo)/W, W - eps_chi**(1/2)*R_min, W - 6*s_cap*d_0(T_hi)/(2**(1/2)*U_imax), W - eps_q*ell_T/(2*J_k*(1 - k_a/k_i)), W - eps_q*ell_T/(2*G_g), h_m - xi_g, xi_g - eps_q*ell_T/(2*m_ra), xi_g - b_min/x_leak, xi_g - (eps_c*ell_c*sin_theta - 0.4901291*W)/(cos_theta**2)**(1/2), 0.2235172*cos_theta**2*W**2*chi_c/(eps_th*sin_theta) - xi_g, xi_g - eps_th*sin_theta*ell_c/C_Y, xi_g - eps_kg/kappa_gmax, h_m - ell_s, xi_g - ell_s, 0.7471*h_m - ell_s, ell_s - (2*delta_g/kappa_gmax)**(1/2), b_th(ell_s, delta_g) - b_min)
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| 0/1 staircase tilt of the wall | A known limit, not a bound (task). At $\ell_s=4.08h$ it is $A_{st}(h/\ell_s)^{b_{st}}=11.1^\circ$; with an area-fraction mask it is below $2^\circ$ for $\ell_s\ge0.747h$. |
| Difference between my Q refit and S049's coefficients | S049's coefficients are kept. They differ from mine by at most 0.5% (in $q_8$), and both fits leave a residual below $3.8\times10^{-4}$ of the speed on $\|s\|\le0.5$. |
| Kinetics gap of the T-only thin-interface term | $(\rho_{vs}/\rho_i)\|U_i\|a_eW/\ell_k\le3\times10^{-6}$ at $W=0.15\,\mu$m (S048 S3 figure scaled linearly in $W$); kept in the model through $\tau^{S041}_\phi$. |
| Vapor stored in ice through $\delta_a$ in $m_t$ and $e_t$ | Kept in the model. It is $\delta_a\rho_v/\rho_i\le5\times10^{-11}$ of the ice mass at 273 K. |
| The $0.747h$ area-fraction tilt bound | An interpolation from two S049 S6 points (2.10° at $0.713h$, 0.36° at $3.89h$). It is not binding: the mesh rule $\ell_s\ge h$ is stronger, and the tilt there is about 1.5°. |
| Wall-shift correction of order $\ell_s\kappa_g$ | The exact disc solution gives about 12% more than $\ell_s^2\kappa_g/2$ at $\ell_s\kappa_g=0.26$ (S049 S8); here $\ell_s\kappa_{g,max}=0.245$, so $e_{sh}$ may exceed $\delta_g$ by about 12%. |

## Questions

- {'to': 'foreman', 'text': 'With the new mesh rule xi_g >= h, two xi_g bounds fail at xi_g = h = 0.15 um. I have reported them and not adjusted them. (1) Grain curvature: xi_g kappa_gmax = 0.060 > eps_kappa = 0.05; it holds only for grain radii >= 3.0 um (S049 assumed 2.5 um). (2) Yu angle trend: contact lengths must be >= 7.35 um (test value 7 um; foot bound 6.27 um). Options: accept both as test-geometry minimums, raise eps_kappa to 0.06, or set kappa_gmax = 1/(3 um).', 'options': ['Accept as test-geometry minimums (grain radius >= 3 um, ell_c >= 7.35 um)', 'Raise eps_kappa to 0.06 and keep 2.5 um grains', 'Set kappa_gmax = 1/(3 um) in the tests']}
- {'to': 'foreman', 'text': 'eps_v = 1e-3 is inside its admissible range (eps_rho < eps_v < 0.998). But the estimated undershoot e_neg = 9.6e-6 rho_vs is 17 times the accuracy target eps_rho = 5.5e-7. Keeping the undershoot below eps_rho would need eps_v >= 0.0172. Keep 1e-3 (S039) or raise eps_v to about 0.02?'}
- {'to': 'foreman', 'text': "S086 was not among my inputs, so I could not see how it defined C_v_t, e_t and m_t. I defined them as m_t = w(rho_i phi + a_g rho_v), C_v_t = C_v (T - T_0) and e_t = C_v_t + L_sub w a_g rho_v (the storage arguments of R_m and R_e). Q_s, dS_sh and gpsi_n are defined from their evident meanings; the floor delta_a/W enters gpsi_n smoothly, as sqrt(dS_sh^2 \|grad psi_s\|^2 + (delta_a/W)^2). Please confirm these match S086's intent. The work order also mentions a *choice.json, but none was passed."}
- {'to': 'foreman', 'text': 'I read R_ref = 24 um (S071) as L_y/2, the largest ice disk in the 90 x 48 um sample. The upper limit n_rho <= 167 comes from keeping the G_lim floor above the round-off of the ice storage at 193 K, so the margin of the chosen 100 is 1.67. Please confirm both readings.'}

