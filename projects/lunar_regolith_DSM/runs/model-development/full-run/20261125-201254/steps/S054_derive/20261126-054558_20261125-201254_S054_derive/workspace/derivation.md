# 20261125-201254_S054_derive

Run `20261126-054558_20261125-201254_S054_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Eleventh derivation step: close the gaps from the S051 grader. Build on S041-S050. Take numbers from the S052 and S053 claims. (1) Derive eps_grad (floor on \|grad phi\| and \|grad psi_s\|) and the floor on rho_v in G_lim (eps_fl, eps_v): the error each adds, its bound, and its value rule. Derive ell_s >= 2 xi_g as a Jacobian and mesh condition. (2) Name every function that depends on W, xi_g or ell_s (C_vol, J_at_c, dpsi_w, gphi_mag, gpsi_mag, gpsis_mag and the rest), and the step that defines each one. (3) Give the mesh rule (elements_per_length >= 1) and the value rule for W, xi_g and ell_s. (4) Write their bounds using only declared parameters. Declare each feature size or limit (R_min, U_imax, ell_T, J_k, G_g, s_cap, eps_chi, eps_q, ...) as a named parameter with its source. Evaluate at T = 193.15, 233.15 and 273.15 K, alpha_c = 1e-4, 1e-3 and 1, and theta = 20, 90 and 160 deg; show that every value is finite and positive. (5) Make the wall-tilt constant (30 in gp_tilt) a named parameter with its derivation. (6) Give the DOF counts of the 90 x 48 um sample and of the largest demonstration at alpha_c >= 1e-3, against the 8 x 100,000 limit; name the rule that binds. (7) Restate the initial-ice mapping and its mass error. Cite only passing claims and state your own parts. Checks must be fast, self-contained and use sample points only; each step names its own check function. Fit derive_v3. No reserved SymPy names.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $|\nabla\phi|_\epsilon$ | regularized magnitude of grad phi, sqrt(\|grad phi\|^2 + eps_grad^2), used as the denominator of the anti-trapping normal (this step S4) | $\mathrm{m^{-1}}$ | 6e+06 | introduced |
| $|\nabla\psi_s|_\epsilon$ | regularized magnitude of grad psi_s, \|grad psi_s\|^2/sqrt(\|grad psi_s\|^2 + eps_grad^2); zero with zero slope at grad psi_s = 0 (this step S3) | $\mathrm{m^{-1}}$ | 8e+05 | introduced |
| $S_m'(\psi_s)$ | clamped derivative of the sharpening S_sh with respect to psi_s (this step S8) | 1 | 3.9 | introduced |
| $|\nabla\psi|_\epsilon$ | regularized \|grad psi\| = dpsi_w * gpsis_mag, used in the wetting term (this step S3) | $\mathrm{m^{-1}}$ | 3e+06 | introduced |
| $J_{at,c}$ | scalar that multiplies grad phi in the anti-trapping flux, a_at W (rho_i - rho_v) sigma_v phi_t / gphi_mag (S039 S4 with this step's floor) | $\mathrm{kg\,m^{-1}\,s^{-1}}$ | 1e-14 | introduced |
| $G_{lim}(\phi_t,\rho_v,T)$ | growth limiter of S039 with the vapor floor of this step: Max(0, eps_v rho_vs/Max(rho_v, eps_fl eps_v rho_vs) - 1) Max(phi_t, 0) | $\mathrm{s^{-1}}$ | 0 | introduced |
| $\sigma_v(\rho_v,T)$ | vapor-availability factor Min(1, rho_v/(eps_v rho_vs)) (S039) | 1 | 1 | introduced |
| $c_g$ | normalization constant of the tilt function g'(phi) = c_g phi^2 (1-phi)^2, set by g(1) - g(0) = 1 (this step S9; the 30 in gp_tilt) | 1 | 30 | introduced |
| $\phi_0$ | initial phase field phi_0(x,y,z) from the gridded ice fraction (S050 S11) | 1 | 0.5 | introduced |
| $f_{ice,0}$ | gridded initial ice volume fraction (input), read per total volume | 1 | 0.4 | introduced |
| $S_m(\psi_s)$ | clamped pointwise sharpening of S049 S7, psi = S_sh(psi_s) | 1 | 0.5 | introduced |
| $\phi$ | ice phase field phi(x,y,z,t) (S039) | 1 | 0.5 | introduced |
| $\psi_s$ | smoothed pore indicator field psi_s(x,y,z,t) (S049 S7) | 1 | 1 | introduced |
| $\rho_v$ | vapor density field rho_v(x,y,z,t) | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $T$ | temperature field T(x,y,z,t) | $\mathrm{K}$ | 200 | introduced |
| $\phi_t$ | auxiliary field equal to d phi/dt (S039) | $\mathrm{s^{-1}}$ | 1e-05 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density m_w p_ice(T)/(k_B T); p_ice of the Eq. 6 form (claim murphy_2005_322a-c006) with b0..b3 fitted in S1 to the Table C1 values of claim murphy_2005_322a-c014 | $\mathrm{kg\,m^{-3}}$ | 6.15e-07 | introduced |
| $D_v(T)$ | vapor diffusivity D_ref (T/273.15 K)^alpha_D at 1 atm (claims massman_1998_f7c2-c005, -c011, -c006) | $\mathrm{m^{2}\,s^{-1}}$ | 1.16e-05 | introduced |
| $D_{ref}$ | diffusivity of water vapor in air at 0 C, 1 atm; placeholder 2.178e-5 m^2/s from massman_1998_f7c2-c001, whose quote check FAILED; every result is also run at 0.5x and 2x | $\mathrm{m^{2}\,s^{-1}}$ | 2.18e-05 | introduced |
| $\alpha_D$ | temperature exponent of D_v, 1.81 (claim massman_1998_f7c2-c006) | 1 | 1.81 | introduced |
| $b_0,\dots,b_3$ | coefficients of ln p_ice = b0 + b1/T + b2 ln T + b3 T fitted to claim murphy_2005_322a-c014: 9.58367, -5723.9 K, 3.52444, -0.00726829 K^-1 | 1 | 9.58 | introduced |
| $\gamma_T(T)$ | d ln rho_vs/dT = -b1/T^2 + b2/T + b3 - 1/T | $\mathrm{K^{-1}}$ | 0.159 | introduced |
| $d_0(T)$ | capillary length gamma_iv m_w/(rho_i k_B T) (parameters.json) | $\mathrm{m}$ | 1.33e-09 | introduced |
| $\beta_{sub}(T)$ | Hertz-Knudsen coefficient sqrt(2 pi m_w/(k_B T))/alpha_c (parameters.json) | $\mathrm{s\,m^{-1}}$ | 8.4 | introduced |
| $\ell_k$ | kinetic length beta_sub D_v | $\mathrm{m}$ | 9.8e-05 | introduced |
| $U_i(T,\alpha_c)$ | interface supersaturation of a kinetics-limited surface in the sample, (gamma_T DeltaT_p/2) ell_k/(ell_k + ell_p) (S048 A5, S049 S1) | 1 | 0.008 | introduced |
| $\epsilon_g$ | floor on \|grad phi\| and \|grad psi_s\| (numerical, not a length); value e_g/ell_s | $\mathrm{m^{-1}}$ | 1.56e+03 | introduced |
| $e_g$ | dimensionless gradient floor eps_grad ell_s; value 1e-3 (my choice inside the bounds of S11) | 1 | 0.001 | introduced |
| $e_{min}$ | lower limit sqrt(eps_mach) = 1.49e-8 of e_g, keeps the Jacobian factor 1/eps_grad within 1/sqrt(eps_mach) of the interface scale (my choice; IEEE 754 double precision) | 1 | 1.49e-08 | introduced |
| $\epsilon_{wg}$ | allowed relative error of the wall weight integral of \|grad psi\| from the floor (my choice 1e-4) | 1 | 0.0001 | introduced |
| $\epsilon_{at}$ | allowed relative error of the anti-trapping flux integral from the floor (my choice 1e-2; the flux itself is at most 2.3e-11 of the speed, S049 S4) | 1 | 0.01 | introduced |
| $c_{at}$ | coefficient of the anti-trapping deficit Delta_at = c_at eps_grad W; 1.455 at e = 1e-2, 1.42 below (S4 numerics) | 1 | 1.46 | introduced |
| $\Delta_\psi$ | relative deficit of the wall weight integral of \|grad psi\| caused by the floor | 1 | 4e-06 | introduced |
| $\Delta_{at}$ | relative deficit of the interface integral of the anti-trapping flux caused by the floor | 1 | 0.0004 | introduced |
| $\Phi'(\eta)$ | magnitude of the slope of the 1D phi profile, (sqrt2/4) sech^2(eta/sqrt2) | 1 | 0.35 | introduced |
| $\eta$ | normal coordinate across the ice interface in units of W | 1 | 1 | introduced |
| $u$ | distance from a flat grain wall in units of ell_s | 1 | 1 | introduced |
| $\epsilon_v$ | limiter threshold of S039, value 1e-3 | 1 | 0.001 | introduced |
| $\epsilon_{fl}$ | floor on rho_v in G_lim, relative to eps_v rho_vs; value eps_G | 1 | 0.001 | introduced |
| $\epsilon_G$ | allowed growth rate at vapor-exhausted points relative to the unlimited rate (my choice 1e-3) | 1 | 0.001 | introduced |
| $K_J$ | largest allowed ratio of the phi_t coefficient from the limiter, 1/eps_fl (my choice 1e6) | 1 | 1e+06 | introduced |
| $\sigma_{eff}$ | effective availability factor with the floor, 1/(1 + G_lim/Max(phi_t,0)) = Max(sigma_v, eps_fl) | 1 | 1 | introduced |
| $A$ | phase-field driving force W^2 lap phi - f'(phi) + lam_c g'(phi) U (S039 S2), with psi = 1 | 1 | 0.1 | introduced |
| $\tau_\phi$ | phase-field relaxation time (S050 S2) | $\mathrm{s}$ | 2.4e+05 | introduced |
| $\lambda_c$ | coupling constant sqrt2 W/(6 d_0) at c_g = 30 (S041 R1) | 1 | 29 | introduced |
| $I_W$ | integral of Phi'^2, sqrt2/6 (S041) | 1 | 0.236 | introduced |
| $\chi$ | ice-surface curvature | $\mathrm{m^{-1}}$ | 2e+05 | introduced |
| $T_{lo}$ | lowest temperature of the brief, 193.15 K (parameters.json) | $\mathrm{K}$ | 193 | introduced |
| $T$ | run temperature at which the coupling bound is evaluated (every T of the run) | $\mathrm{K}$ | 193 | introduced |
| $W$ | ice-gas interface width (numerical length); value h | $\mathrm{m}$ | 1.66e-07 | introduced |
| $\xi_g$ | width of the sharpened wall indicator (numerical length); value h (raised from 0.7129 h for elements_per_length >= 1) | $\mathrm{m}$ | 1.66e-07 | introduced |
| $\ell_s$ | smoothing length of psi_s (numerical length); value sqrt(2 delta_g/kappa_gmax) = sqrt(h R_min) = 0.643 um | $\mathrm{m}$ | 6.43e-07 | introduced |
| $h$ | mesh spacing, 0.16552 um for the 90 x 48 um sample (S13) | $\mathrm{m}$ | 1.66e-07 | introduced |
| $m$ | sharpening exponent ell_s/xi_g, 3.886 at the value rule | 1 | 3.89 | introduced |
| $\delta_g$ | allowed wall shift from smoothing, h/2 (S049 A5) | $\mathrm{m}$ | 8.28e-08 | introduced |
| $\kappa_{g,max}$ | largest grain-surface curvature, 1/R_min in 2D (brief sec. 2) | $\mathrm{m^{-1}}$ | 4e+05 | introduced |
| $R_{min}$ | smallest ice and grain radius of curvature, 2.5 um (brief sec. 2: grains 5 to 100 um across) | $\mathrm{m}$ | 2.5e-06 | introduced |
| $U_{i,max}$ | largest interface supersaturation of a run; at the sample conditions U_i(T, alpha_c) of S12, at most 8.76e-3 (193.15 K, alpha_c = 1e-4) | 1 | 0.008 | introduced |
| $\ell_p$ | pore-scale diffusion distance between ice surfaces, 10 um (S048 A5) | $\mathrm{m}$ | 1e-05 | introduced |
| $\Delta T_p$ | temperature difference across one pore, 1 K x ell_p/90 um (S048 A5) | $\mathrm{K}$ | 0.111 | introduced |
| $\ell_T$ | thinnest gas layer carrying a heat or vapor flux in a test, 25 um (S048/S049 check value) | $\mathrm{m}$ | 2.5e-05 | introduced |
| $\ell_c$ | smallest ice-grain contact (foot) length, 7 um (S048/S049 check value) | $\mathrm{m}$ | 7e-06 | introduced |
| $b_{min}$ | thinnest grain, neck or pore throat, 5 um (brief sec. 2) | $\mathrm{m}$ | 5e-06 | introduced |
| $b_{th}(\ell_s,\delta_g)$ | smallest feature whose walls shift by at most delta_g (S049 S8), 1.443 um at the value rule | $\mathrm{m}$ | 1.44e-06 | introduced |
| $x_{leak}(m)$ | root of (x/m) 2^(m-1) e^(-x/2)/B_m = eps_leak (S049 S9); 15.35 at m = 3.886 | 1 | 15.3 | introduced |
| $\epsilon_{leak}$ | allowed leak conductance through a grain, 0.01 (S048 A5) | 1 | 0.01 | introduced |
| $\epsilon_\chi$ | allowed (W chi)^2 error, 0.04 (S048 A5) | 1 | 0.04 | introduced |
| $s_{cap}$ | tilt clip and Q-fit range, 0.5 (S049 A5) | 1 | 0.5 | introduced |
| $\epsilon_q$ | allowed flux error across a gas layer, 0.05 (S048 A5) | 1 | 0.05 | introduced |
| $J_k$ | jump coefficient ln(k_i/k_a)/sqrt2 = 3.3521 (S042 R3; recomputed from parameters.json) | 1 | 3.35 | introduced |
| $G_g$ | gas-gradient coefficient 3.361208 (S042 R6) | 1 | 3.36 | introduced |
| $m_{ra}$ | grain-air resistance coefficient 3.7532 (S043) | 1 | 3.75 | introduced |
| $a_{ft}$ | foot coefficient 0.4901291 of the S047 contact-foot bound | 1 | 0.49 | introduced |
| $c_{ang}$ | angle-error coefficient 0.2235172 (S048 S7) | 1 | 0.224 | introduced |
| $C_Y$ | Yu-trend angle coefficient 0.5848 (S048 S8) | 1 | 0.585 | introduced |
| $\epsilon_c$ | allowed relative contact-length error, 0.1 (S048 A5) | 1 | 0.1 | introduced |
| $\epsilon_\theta$ | allowed contact-angle error, 2 degrees = 0.0349 rad (S048 A5) | 1 | 0.0349 | introduced |
| $\epsilon_\kappa$ | allowed relative wall-curvature correction xi_g kappa_g, 0.05 (S049 A5) | 1 | 0.05 | introduced |
| $\epsilon_s$ | allowed staircase wall tilt, 2 degrees (S049 A5) | 1 | 0.0349 | introduced |
| $A_{st}$ | staircase tilt fit coefficient 0.5054 (S049 S6) | 1 | 0.505 | introduced |
| $b_{st}$ | staircase tilt fit exponent 0.6801 (S049 S6) | 1 | 0.68 | introduced |
| $h_{vox}$ | step of the 0/1 mask staircase: h for a 0/1 nodal mask, 0 for area fractions | $\mathrm{m}$ | 1.66e-07 | introduced |
| $\chi_c$ | ice curvature at the contact line, 2 sin(theta)/ell_c for a 2D cap of foot length ell_c (my assumption A5) | $\mathrm{m^{-1}}$ | 1e+05 | introduced |
| $\theta$ | Young contact angle (run condition, 20 to 160 degrees) | 1 | 1.57 | introduced |
| $\cos\theta$ | cosine of the contact angle | 1 | 0 | introduced |
| $\sin\theta$ | sine of the contact angle | 1 | 1 | introduced |
| $\delta_w$ | storage-weight regularization, 1e-6 (S043) | 1 | 1e-06 | introduced |
| $\delta_{max}$ | upper limit 1e-5 of delta_w (S048) | 1 | 1e-05 | introduced |
| $w$ | pore weight delta_w + (1 - delta_w) S_sh(psi_s) | 1 | 1 | introduced |
| $a_{at}$ | anti-trapping coefficient 1/sqrt2 (S041 R3) | 1 | 0.707 | introduced |
| $\rho_i$ | ice density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $\gamma_{iv}$ | ice-vapor surface energy (parameters.json) | $\mathrm{J\,m^{-2}}$ | 0.109 | introduced |
| $m_w$ | mass of a water molecule (parameters.json) | $\mathrm{kg}$ | 2.99e-26 | introduced |
| $k_B$ | Boltzmann constant (parameters.json) | $\mathrm{J\,K^{-1}}$ | 1.38e-23 | introduced |
| $k_a$ | air conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 0.02 | introduced |
| $k_i$ | ice conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 2.29 | introduced |
| $N_f$ | unknown fields per node, 5 | 1 | 5 | introduced |
| $n_x$ | elements in x (544 for 90 um) | 1 | 544 | introduced |
| $n_y$ | elements in y (290 for 48 um) | 1 | 290 | introduced |
| $n_{own}$ | largest number of nodes owned by one process, ceil((n_x+2)/p_x) ceil((n_y+2)/p_y) over the best 8-process grid | 1 | 1.99e+04 | introduced |
| $N_p$ | unknowns allowed per process, 100,000 (brief 4.10) | 1 | 1e+05 | introduced |
| $N_u$ | total unknowns allowed, 8 x 100,000 (brief 4.10) | 1 | 8e+05 | introduced |
| $\Delta M_{ice}$ | initial ice mass lost by the mapping per unit ice-grain contact area | $\mathrm{kg\,m^{-2}}$ | 7.6e-05 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from 193.15 to 273.15 K with differences of order 1 K; $\alpha_c\in[10^{-4},1]$; $\theta\in[20^\circ,160^\circ]$ (task.json, parameters.json).
- **A2.** A2: Given: the S050 equation set with the S039 limiter, the S041 coefficients, the S046 wetting term and the S049 $\psi_s$/$S_m$ construction.
- **A3.** A3: Only passing claims are cited: murphy_2005_322a-c006, -c007, -c014; massman_1998_f7c2-c005, -c006, -c011. $D_{ref}$ is a labelled placeholder from a failed claim.
- **A4.** A4: 2D sample on a uniform degree-2 spline mesh, open ends (nodes = elements + 2), 5 unknowns per node; each of 8 processes owns a block of a $p_x\times p_y$ process grid.
- **A5.** A5: Feature sizes and tolerances: $R_{min}=2.5\,\mu$m, $\ell_T=25\,\mu$m, $\ell_c=7\,\mu$m, $b_{min}=5\,\mu$m, $\ell_p=10\,\mu$m, 1 K per 90 $\mu$m, the S048/S049 tolerances, plus mine: $e_g=10^{-3}$, $\epsilon_{wg}=10^{-4}$, $\epsilon_{at}=10^{-2}$, $\epsilon_G=10^{-3}$, $K_J=10^6$; contact curvature $\chi_c=2\sin\theta/\ell_c$ (2D circular cap).

## Derivation

### S1. Saturation law from passing claims only

The Eq. (7) coefficients (claim murphy_2005_322a-c001) failed their quote check, so I cannot cite them. Instead I fit the Eq. 6 form of claim murphy_2005_322a-c006 to the five Table C1 values of claim murphy_2005_322a-c014, which pass. The fit reproduces the table to $2\times10^{-6}$ in $\ln p$ and Eq. (7) to $1.2\times10^{-5}$, so the S050 numbers stand.

$$
\ln p_{ice}=b_0+\frac{b_1}{T}+b_2\ln T+b_3T,\ (b_0,b_1,b_2,b_3)=(9.58367,-5723.9,3.52444,-0.00726829),\ \gamma_T=-\frac{b_1}{T^2}+\frac{b_2}{T}+b_3-\frac1T
$$

*Uses:* given. *Operation:* linear least squares of $\ln p$ in $(1,1/T,\ln T,T)$; $\rho_{vs}=m_wp/(k_BT)$; differentiate for $\gamma_T$. *Checked by:* `claims.py (main)` in `scratch/check.py`: ln-residuals at Table C1 points: -2.00e-07, 1.03e-06, -1.92e-06, 1.49e-06, -4.08e-07 ; T=193.15: rho_vs=6.1483e-07 gamma_T=0.1592 ; 233.15: 1.1936e-04, 0.1089 ; 273.15: 4.8479e-03, 0.0787 ; fit/Eq7-1 = -1.5e-06, -1.2e-05, -5.3e-07

### S2. Diffusivity: form passes, reference value does not

Claims massman_1998_f7c2-c005 and -c011 give the form, and -c006 gives $\alpha_D=1.81$. Every claim that carries $D(0,1)=0.2178$ cm$^2$/s failed its quote check (c001, c002, c014). So $D_{ref}$ is a labelled placeholder: every evaluation below is repeated at $0.5D_{ref}$ and $2D_{ref}$, and no conclusion changes.

$$
D_v(T)=D_{ref}\Big(\frac{T}{273.15\,\mathrm K}\Big)^{\alpha_D},\quad\alpha_D=1.81
$$

*Uses:* given. *Operation:* substitute $p=p_0$ (1 atm, parameters.json) into the c005 form. *Checked by:* `claims.py (main)` in `scratch/check.py`: D_v = 1.1632e-05, 1.6353e-05, 2.1780e-05 m^2/s at 193.15, 233.15, 273.15 K (with the placeholder D_ref)

### S3. Floor on the wall gradient: error, Jacobian, bound

The wetting term uses $|\nabla\psi|=S_m'|\nabla\psi_s|$. Its derivative with respect to $\nabla\psi_s$ is undefined where $\nabla\psi_s=0$. I replace $g=|\nabla\psi_s|$ by $g^2/\sqrt{g^2+\epsilon_g^2}$, which is 0 with slope 0 at $g=0$ and has slope at most 1.089. On a flat wall ($\psi_s=\tfrac12e^{u}$, $u=d/\ell_s$) the relative deficit of the wall weight is exactly $2me^2/(m-2)$ at leading order, with $e=\epsilon_g\ell_s$. This is second order, and it is finite only for $m>2$. The angle then shifts by $|\cot\theta|\Delta_\psi$.

$$
\Delta_\psi=1-2\int_{-\infty}^0me^{(m-1)u}\frac{G^2}{\sqrt{G^2+e_g^2}}du\approx\frac{2m\,e_g^2}{m-2},\ G=\tfrac12e^u\ \Rightarrow\ \frac{2m(\epsilon_g\ell_s)^2}{m-2}\le\epsilon_{wg}
$$

*Uses:* given, A2. *Operation:* integrate $S_m'(\psi_s)\,[g-g^2/\sqrt{g^2+\epsilon_g^2}]$ across a flat wall; expand for $g\gg\epsilon_g$. *Checked by:* `check_s3` in `scratch/check.py`: S3: e=1e-02: deficit=4.104e-04, 2m e^2/(m-2)=4.116e-04 ; e=1e-03: 4.116e-06 vs 4.116e-06 ; e=1e-04: 4.116e-08 vs 4.116e-08 ; d/dg[g^2/sqrt(g^2+eps^2)] = g*(2*eps**2 + g**2)/(eps**2 + g**2)**(3/2), max over g = 1.0887, value at g=0: 0

### S4. Floor on the ice gradient in the anti-trapping flux

The anti-trapping normal $\nabla\phi/|\nabla\phi|$ is replaced by $\nabla\phi/\sqrt{|\nabla\phi|^2+\epsilon_g^2}$. It is bounded by 1 and its derivative by $1/\epsilon_g$. Across the 1D profile the flux integral loses $\Delta_{at}\approx1.42\,\epsilon_gW$, which is first order because the tails where $\Phi'<\epsilon_gW$ are cut. The flux itself is at most $2.3\times10^{-11}$ of the interface speed (S049 S4), so this error is negligible in absolute terms.

$$
\Delta_{at}=1-\int_{-\infty}^{\infty}\frac{\Phi'^2}{\sqrt{\Phi'^2+(\epsilon_gW)^2}}d\eta\le c_{at}\epsilon_gW\le\epsilon_{at},\quad c_{at}=1.455
$$

*Uses:* given. *Operation:* integrate $\Phi'[1-\Phi'/\sqrt{\Phi'^2+e^2}]$ over $\eta$, $e=\epsilon_gW$. *Checked by:* `check_s4` in `scratch/check.py`: S4: e=1.00e-02: deficit=1.455e-02, deficit/e=1.455 ; e=1.00e-03: deficit=1.421e-03, deficit/e=1.421 ; e=2.57e-04: deficit=3.640e-04, deficit/e=1.416

### S5. Floor on rho_v in G_lim: what it changes

$G_{lim}$ divides by $\rho_v$, so I put a floor in the denominator, $\max(\rho_v,\epsilon_{fl}\epsilon_v\rho_{vs})$. Then the effective availability is exactly $\max(\sigma_v,\epsilon_{fl})$. Nothing changes where $\rho_v\ge\epsilon_{fl}\epsilon_v\rho_{vs}$ or $\phi_t\le0$. Below the floor, growth runs at $\epsilon_{fl}A^+/\tau_\phi$ instead of $\sigma_vA^+/\tau_\phi$. So the rate error is at most $\epsilon_{fl}$ of the unlimited rate, and the $\phi_t$ coefficient grows by at most $1/\epsilon_{fl}$. Cost: the S039 S9 positivity proof now holds exactly only where $A\le0$ at $\rho_v=0$ (see questions).

$$
\sigma_{eff}=\max(\sigma_v,\epsilon_{fl}),\quad|\phi_t^{fl}-\phi_t^{S039}|\le\epsilon_{fl}\frac{A^+}{\tau_\phi},\quad\frac1{K_J}\le\epsilon_{fl}\le\epsilon_G,\ \text{value }\epsilon_{fl}=\epsilon_G=10^{-3}
$$

*Uses:* given, A2. *Operation:* evaluate $1/(1+G_{lim}/\max(\phi_t,0))$ for $\rho_v$ below, at and above the floor. *Checked by:* `check_s5` in `scratch/check.py`: S5: rv=0: sigma_v=0 sigma_eff=1.00e-03 ; rv=1e-07: 1.00e-04 vs 1.00e-03 ; rv=1e-06: 1.00e-03 vs 1.00e-03 ; rv=5e-4: 0.5 vs 0.5 ; rv=1e-3 and 0.5: 1 vs 1 ; sigma_eff = max(sigma_v, eps_fl) at every point ; largest phi_t coefficient ratio 1/eps_fl = 1e+03

### S6. Bound on the limiter threshold eps_v

In the sharp model, a surface grows only if $\rho_v>\rho_{vs}(1+d_0\chi)$. The lowest such value is at the most concave surface, $\chi=-1/R_{min}$, where $d_0$ is largest ($T_{lo}$). $U$ is uniform across the interface to $O(Wv_n/D_v)$ (S041). So if $\epsilon_v\le1-d_0(T_{lo})/R_{min}$, the limiter never touches a physically growing surface, and its error on 4.1 and 4.2 is zero. $\epsilon_v>0$ keeps positivity. The S039 value $10^{-3}$ is well inside the bound.

$$
0<\epsilon_v\le1-\frac{\gamma_{iv}m_w}{\rho_ik_BT_{lo}R_{min}}=0.99947
$$

*Uses:* given, A1. *Operation:* set $\epsilon_v\rho_{vs}\le\rho_{vs}(1-d_0/R_{min})$. *Checked by:* `check_s12` in `scratch/check.py`: eps_v <=: min 0.9995, max 0.9996 over the 27 points

### S7. ell_s >= 2 xi_g: Jacobian condition

The wetting term contains $S_m'(\psi_s)$, so the Jacobian of $R_\phi$ with respect to $\psi_s$ contains $S_m''=2m(m-1)(2\psi_s)^{m-2}$. This is bounded as $\psi_s\to0^+$ only for $m\ge2$. It is infinite at $m=3/2$, 4 at $m=2$ and 0 at $m=3.89$. With $m=\ell_s/\xi_g$, a bounded Jacobian needs $\ell_s\ge2\xi_g$. The same $m>2$ makes the floor error of S3 finite.

$$
S_m''(0^+)=\lim_{\psi_s\to0^+}2m(m-1)(2\psi_s)^{m-2}<\infty\iff m\ge2\iff\ell_s\ge2\xi_g
$$

*Uses:* S3, given. *Operation:* differentiate $S_m=\tfrac12(2\psi_s)^m$ twice and take $\psi_s\to0^+$. *Checked by:* `check_s7` in `scratch/check.py`: S7: m=3/2: S''(0+) = oo ; m=2: S''(0+) = 4 ; m=389/100: S''(0+) = 0

### S8. Derivative of the sharpening (dpsi_w)

The model file needs $S_m'$ explicitly. With the same clamps as $S_m$, one formula covers all $\psi_s$. Its slope is $m(2\psi_s)^{m-1}$ below $\tfrac12$ and $m(2-2\psi_s)^{m-1}$ above, and it is 0 outside $[0,1]$. With $\ell_s\ge2\xi_g$ and $\xi_g\ge h$ (S11), $\psi_s$ has at least 2 elements per $\ell_s$ and $\psi$ at least 1 element per $\xi_g$: that is the mesh side of S7.

$$
S_m'(\psi_s)=m\big(2\min(\max(\psi_s,0),\tfrac12)\big)^{m-1}+m\big(2-2\max(\min(\psi_s,1),\tfrac12)\big)^{m-1}-m
$$

*Uses:* S7, given. *Operation:* differentiate the clamped $S_m$ piecewise. *Checked by:* `check_s8` in `scratch/check.py`: S8: max |dpsi_w - central difference of S_sh| over 10 points incl. clamps = 2.5e-09

### S9. The tilt constant 30 as a named parameter

The 30 in $g'(\phi)$ is not a fitted number. It normalizes the tilt so that $g(1)-g(0)=1$: $c_g=1/\int_0^1\phi^2(1-\phi)^2d\phi=30$. The S041 solvability relation is $\lambda_c=WI_W/(d_0[g(1)-g(0)])$. So $\lambda_c=\sqrt2W/(6d_0)$ and the $Q(s)$ fit hold only with $c_g=30$; it is a fixed constant, not a free parameter.

$$
c_g=\Big(\int_0^1\phi^2(1-\phi)^2d\phi\Big)^{-1}=30,\quad g(\phi)=\phi^3(6\phi^2-15\phi+10),\quad\lambda_c=\frac{WI_W}{d_0[g(1)-g(0)]}=\frac{\sqrt2W}{6d_0}
$$

*Uses:* given. *Operation:* integrate $\phi^2(1-\phi)^2$ over $[0,1]$; impose $g(1)-g(0)=1$. *Checked by:* `check_s9` in `scratch/check.py`: S9: int_0^1 phi^2(1-phi)^2 = 1/30 ; c_g = 30 ; g(phi) = ph**3*(6*ph**2 - 15*ph + 10) ; g(1)-g(0) = 1

### S10. Every function that depends on W, xi_g, ell_s or eps_grad

I list each function and the step that defines it. Through $\lambda_c$: $\lambda_c$, $\tau_\phi^{S041}$, $\bar s$, $Q$, $\tau_\phi$ depend on $W$. Through $m=\ell_s/\xi_g$ and $\psi$: $S_m$, $w$, $C$ (C_vol), $k$, the output fractions and $S_m'$ (dpsi_w) depend on $\ell_s$ and $\xi_g$. The floor functions (gphi_mag, gpsis_mag, gpsi_mag), $J_{at,c}$ and the wetting term carry $\epsilon_g$, whose value rule depends on $\ell_s$. The $\psi_s$ equation carries $\ell_s$.

$$
\begin{array}{ll}W:&\lambda_c,\tau_\phi^{S041}\ (\text{S041}),\ \bar s,Q,\tau_\phi\ (\text{S049 S5}),\ J_{at,c}\ (\text{S039 S4, S4}),\ W^2\nabla\phi\ (\text{S039})\\\xi_g,\ell_s:&m,S_m,\psi\ (\text{S049 S7}),\ w,C,k,f_i,f_g,f_r\ (\text{S043 S3, S050 S12}),\ S_m'\ (\text{S8})\\\ell_s:&R_{\psi_s}\ (\text{S049 S7}),\ \epsilon_g=e_g/\ell_s\ (\text{S11})\\\epsilon_g:&|\nabla\phi|_\epsilon\ (\text{S4}),\ |\nabla\psi_s|_\epsilon,|\nabla\psi|_\epsilon\ (\text{S3}),\ \text{wetting term}\ (\text{S046, S050 S3})\end{array}
$$

*Uses:* S3, S4, S8, given. *Operation:* collect the defining relations and read off their free length parameters. *Checked by:* `check_s10` in `scratch/check.py`: S10: lam_c: [W] ; tau_S041: [W] ; s_bar, Q, tau_phi: [W] ; m_sh: [ell_s, xi_g] ; S_sh/psi: [ell_s, xi_g] ; w_wt, C_vol, k_v, f_i, f_g, f_r: [ell_s, xi_g] ; dpsi_w: [ell_s, xi_g] ; gpsis_mag: [eps_grad] ; gpsi_mag: [ell_s, eps_grad, xi_g] ; gphi_mag: [eps_grad] ; J_at_c: [W, eps_grad] ; wetting term: [W, ell_s, eps_grad, xi_g] ; psi_s equation: [ell_s] ; eps_grad value rule: [ell_s]

### S11. Mesh rules and value rules

The format asks for at least 1 element per declared length. $W\ge h$ held already (S048). $\xi_g\ge0.7129h$ did not, so I raise it to $\xi_g\ge h$; the resolution argument of S048 S2 (5 spacings across $\psi$) is then over-met with 7.0. S7 gives $\ell_s\ge2\xi_g\ge2h$. Every other bound is an upper bound, so $W$ and $\xi_g$ sit at their mesh minimum. $\ell_s$ takes its largest allowed value (S049 S9), which minimizes the staircase tilt: $\sqrt{2\delta_g/\kappa_{g,max}}=\sqrt{hR_{min}}=3.886h$. For the floors: $\epsilon_g=e_g/\ell_s$ with $e_g=10^{-3}$, between $e_{min}=1.49\times10^{-8}$ and the S3 and S4 upper limits ($4.9\times10^{-3}$, $2.7\times10^{-2}$). $\epsilon_{fl}=\epsilon_G=10^{-3}$, and $\epsilon_v=10^{-3}$ (S039).

$$
\frac{W}{h}=1,\ \frac{\xi_g}{h}=1,\ \frac{\ell_s}{h}=\sqrt{\frac{R_{min}}{h}}=3.886\ge2,\quad\epsilon_g=\frac{10^{-3}}{\ell_s},\ \epsilon_{fl}=10^{-3},\ \epsilon_v=10^{-3}
$$

*Uses:* S3, S4, S5, S6, S7, given. *Operation:* set each mesh rule to equality; take $\ell_s$ at its upper bound. *Checked by:* `check_s12` in `scratch/check.py`: ell_s/xi_g: 3.886 at every point (>= 2)

### S12. Bounds at 27 sample points: finite and positive

I write every bound as a minimum feature size or a maximum allowed quantity. A bound that would divide by $\cos\theta$ is multiplied out instead. For the angle bound I add the two S048 trends and use $\chi_c=2\sin\theta/\ell_c$ (A5). Then every entry is finite and positive at $T=193.15,233.15,273.15$ K, $\alpha_c=10^{-4},10^{-3},1$ and $\theta=20^\circ,90^\circ,160^\circ$, and also at $0.5D_{ref}$ and $2D_{ref}$. Compared with the declared feature sizes: coupling holds ($U_i\le8.76\times10^{-3}$ against $U_{i,max}\ge1.21\times10^{-2}$), and so do $\ell_T$, the foot and $b_{min}$. Three entries fail: the wall-curvature bound (needs $R\ge3.31\,\mu$m, not 2.5), the $2^\circ$ angle at $20^\circ$ and $160^\circ$ (needs $\ell_c\ge9.98\,\mu$m, not 7), and the 0/1-mask staircase.

$$
\begin{aligned}&R_{min}\ge0.828\,\mu\mathrm m,\ U_{i,max}\le0.0121\text{--}0.0171\ (U_i\le0.00876),\ \ell_T\ge24.85\,\mu\mathrm m,\ b_{min}\ge2.54\,\mu\mathrm m,\ \ell_c\ge6.92\ (\text{foot}),\ 9.98\,\mu\mathrm m\ (\text{angle}),\\&R_g\ge3.31\,\mu\mathrm m,\ b\ge1.44\,\mu\mathrm m,\ \ell_s\ge8.42\,\mu\mathrm m\ (0/1\ \text{mask}),\ \epsilon_v\le0.9995,\ \tau_\phi^{S041}\in[0.062,2.6\times10^6]\,\mathrm s\end{aligned}
$$

*Uses:* S1, S2, S6, S11, A1, A4, A5. *Operation:* evaluate each entry at the value rule and at every sample point. *Checked by:* `check_s12` in `scratch/check.py`: S12: 27 points x 3 D_ref values: every entry finite and > 0: True ; R_min >= 8.276e-07 ; U_imax <= 0.01206..0.01705 ; U_i 6.62e-05..0.008756 ; ell_T >= 2.2e-05, 2.225e-05, 2.485e-05 ; b_min >= 2.541e-06 (leak), 1.443e-06 (thin) ; ell_c >= 8.112e-07..6.919e-06 (foot), 2.773e-06..9.979e-06 (angle) ; R_g >= 3.31e-06 ; ell_s >= 8.425e-06 (0/1 staircase) ; eps_v <= 0.9995..0.9996 ; tau_S041 0.0622..2.584e+06

### S13. DOF counts and the rule that binds

Elements must be whole numbers, and each process may own at most 100,000 unknowns. The finest mesh for 90 x 48 $\mu$m is $544\times290$ elements, $h=0.16552\,\mu$m. It has 797,160 unknowns, at most 99,645 per process on the best 8-process grid. The per-process rule binds; the total-only rule would allow $h=0.16518\,\mu$m. For the largest demonstration at $\alpha_c\ge10^{-3}$, the coupling bound at 193.15 K and $\alpha_c=10^{-3}$ sets the coarsest $h=0.3517\,\mu$m. The budget then allows a $398\times398$-element square, 140 $\mu$m on a side, with exactly 800,000 unknowns and 100,000 per process. Its feature-size limits from S12 scale by $0.3517/0.1655=2.12$.

$$
N_f(n_x+2)(n_y+2)=5\cdot546\cdot292=797{,}160\le8\times10^5,\ N_fn_{own}=99{,}645\le10^5;\quad h_{couple}=\min_T\frac{6s_{cap}d_0(T)}{\sqrt2U_i(T,10^{-3})}=0.3517\,\mu\mathrm m
$$

*Uses:* S11, S12, A4. *Operation:* search integer $(n_x,n_y)$ and the $p_xp_y=8$ process grids for the smallest $h$ within both limits. *Checked by:* `check_s13` in `scratch/check.py`: S13: 90x48 um: n = 544 x 290, h = 0.16552 um, total 797160, max owned 99645 (total-only rule h = 0.16518 um) ; largest demo at alpha_c>=1e-3: h_couple = 0.3517 um, square 398 x 398 elements = 140.0 um side, total 800000, max owned 100000

### S14. Initial-ice mapping and its mass error

$\psi_s$ is solved first (its equation is linear and needs no initial value), then $\phi_0=\min(1,f_{ice,0}/w)$. The ice mass $\rho_iw\phi_0=\rho_i\min(w,f_{ice,0})$ is exact except where $f_{ice,0}>w$, i.e. on the pore side of an ice-grain contact. On a flat wall with ice filling the pore, the loss is $(1-\delta_w)\xi_g/2$ per unit contact area: $0.083\,\mu$m, or 1.7% of a 5 $\mu$m ice layer. Scaling $f_{ice,0}$ by one constant $c\ge1$, chosen so that $\int w\phi_0=\int f_{ice,0}$, would make it exact (see questions).

$$
\phi_0=\min\Big(1,\frac{f_{ice,0}}{w}\Big),\quad\frac{\Delta M_{ice}}{\rho_i}=\int_0^\infty(1-\delta_w)\tfrac12e^{-d/\xi_g}dd=\frac{(1-\delta_w)\xi_g}{2}
$$

*Uses:* S11, given. *Operation:* integrate $(H-w)^+$ across a flat wall with $\psi=1-\tfrac12e^{-d/\xi_g}$. *Checked by:* `check_s14` in `scratch/check.py`: S14: lost ice per unit contact area = 0.08276 um ; (1-delta_w) xi_g/2 = 0.08276 um ; relative to a 5 um ice layer: 1.655%

### S15. Units and the collected result

Every bound has matching units in all its terms: lengths for the $W$, $\xi_g$, $\ell_s$ and feature entries, dimensionless for the floors, $\kappa\xi_g$ and $\epsilon_v$. The result tuple holds the definitions (=0), then the value rules (=0), then the bounds (≤0). It parses with no undeclared or reserved names.

$$
(\text{definitions},\ \text{value rules})=0,\qquad(\text{bounds})\le0
$$

*Uses:* S3, S4, S5, S6, S7, S8, S9, S11, S12, S13, S14. *Operation:* pint evaluation of each term; parse the result string. *Checked by:* `check_result` in `scratch/check.py`: S15: all 12 sampled entries ok (meter or dimensionless) ; RESULT: len 39 ; undeclared [] ; reserved []

## Result

$$
\begin{aligned}&\text{definitions }(=0):\ |\nabla\phi|_\epsilon=\sqrt{|\nabla\phi|^2+\epsilon_g^2},\ |\nabla\psi_s|_\epsilon=\frac{|\nabla\psi_s|^2}{\sqrt{|\nabla\psi_s|^2+\epsilon_g^2}},\ S_m'=m(2\min(\max(\psi_s,0),\tfrac12))^{m-1}+m(2-2\max(\min(\psi_s,1),\tfrac12))^{m-1}-m,\ |\nabla\psi|_\epsilon=S_m'|\nabla\psi_s|_\epsilon,\\&J_{at,c}=\frac{a_{at}W(\rho_i-\rho_v)\sigma_v\phi_t}{|\nabla\phi|_\epsilon},\ G_{lim}=\max\Big(0,\frac{\epsilon_v\rho_{vs}}{\max(\rho_v,\epsilon_{fl}\epsilon_v\rho_{vs})}-1\Big)\max(\phi_t,0),\ c_g=30,\ \phi_0=\min\Big(1,\frac{f_{ice,0}}{w}\Big);\\&\text{value rules }(=0):\ W=h,\ \xi_g=h,\ \ell_s=\sqrt{2\delta_g/\kappa_{g,max}},\ \delta_g=h/2,\ m=\ell_s/\xi_g,\ \epsilon_g=e_g/\ell_s,\ \epsilon_{fl}=\epsilon_G;\\&\text{bounds }(\le0):\ W\le\sqrt{\epsilon_\chi}R_{min},\ W\le\frac{6s_{cap}d_0(T)}{\sqrt2U_{i,max}},\ W\le\frac{\epsilon_q\ell_T}{2J_k(1-k_a/k_i)},\ W\le\frac{\epsilon_q\ell_T}{2G_g},\ W\ge h,\ \xi_g\le\frac{\epsilon_q\ell_T}{2m_{ra}},\ x_{leak}\xi_g\le b_{min},\\&\xi_g|\cos\theta|+a_{ft}W\le\epsilon_c\ell_c\sin\theta,\ C_Y\xi_g+\frac{2c_{ang}\cos^2\theta\sin\theta W^2}{\xi_g}\le\epsilon_\theta\ell_c\sin\theta,\ \kappa_{g,max}\xi_g\le\epsilon_\kappa,\ \xi_g\ge h,\ \ell_s\ge2\xi_g,\ \ell_s\le\sqrt{2\delta_g/\kappa_{g,max}},\ b_{th}\le b_{min},\\&h_{vox}(A_{st}/\epsilon_s)^{1/b_{st}}\le\ell_s,\ \delta_w\le\delta_{max},\ e_{min}\le\epsilon_g\ell_s,\ \frac{2m(\epsilon_g\ell_s)^2}{m-2}\le\epsilon_{wg},\ c_{at}\epsilon_gW\le\epsilon_{at},\ \frac1{K_J}\le\epsilon_{fl}\le\epsilon_G,\ \epsilon_v\le1-\frac{d_0(T_{lo})}{R_{min}},\ N_fn_{own}\le N_p,\ N_f(n_x+2)(n_y+2)\le N_u\end{aligned}
$$

Graded SymPy form:

```
(gphi_mag(x, y, z, t) - (Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2 + eps_grad**2)**(1/2), gpsis_mag(x, y, z, t) - (Derivative(psi_s(x, y, z, t), x)**2 + Derivative(psi_s(x, y, z, t), y)**2 + Derivative(psi_s(x, y, z, t), z)**2)/(Derivative(psi_s(x, y, z, t), x)**2 + Derivative(psi_s(x, y, z, t), y)**2 + Derivative(psi_s(x, y, z, t), z)**2 + eps_grad**2)**(1/2), dpsi_w(x, y, z, t) - m_sh*(2*Min(Max(psi_s(x, y, z, t), 0), 1/2))**(m_sh - 1) - m_sh*(2 - 2*Max(Min(psi_s(x, y, z, t), 1), 1/2))**(m_sh - 1) + m_sh, gpsi_mag(x, y, z, t) - dpsi_w(x, y, z, t)*gpsis_mag(x, y, z, t), J_at_c(x, y, z, t) - a_at*W*(rho_i - rho_v(x, y, z, t))*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*phi_t(x, y, z, t)/gphi_mag(x, y, z, t), G_lim(phi_t(x, y, z, t), rho_v(x, y, z, t), T(x, y, z, t)) - Max(0, eps_v*rho_vs(T(x, y, z, t))/Max(rho_v(x, y, z, t), eps_fl*eps_v*rho_vs(T(x, y, z, t))) - 1)*Max(phi_t(x, y, z, t), 0), c_g - 30, phi_0(x, y, z) - Min(1, f_ice0(x, y, z)/(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, 0)))), W - h_m, xi_g - h_m, ell_s - (2*delta_g/kappa_gmax)**(1/2), delta_g - h_m/2, m_sh - ell_s/xi_g, eps_grad - e_g/ell_s, eps_fl - eps_G, W - eps_chi**(1/2)*R_min, W - 6*s_cap*gamma_iv*m_w/(2**(1/2)*rho_i*k_B*T_run*U_imax), W - eps_q*ell_T/(2*J_k*(1 - k_a/k_i)), W - eps_q*ell_T/(2*G_g), h_m - W, xi_g - eps_q*ell_T/(2*m_ra), x_leak*xi_g - b_min, xi_g*(cos_theta**2)**(1/2) + a_ft*W - eps_c*ell_c*sin_theta, C_Y*xi_g + 2*c_ang*cos_theta**2*sin_theta*W**2/xi_g - eps_th*sin_theta*ell_c, kappa_gmax*xi_g - eps_kg, h_m - xi_g, 2*xi_g - ell_s, ell_s - (2*delta_g/kappa_gmax)**(1/2), b_th - b_min, h_vox*(A_st/eps_s)**(1/b_st) - ell_s, delta_w - delta_max, e_min - eps_grad*ell_s, 2*m_sh*(eps_grad*ell_s)**2/(m_sh - 2) - eps_wg, c_at*eps_grad*W - eps_at, 1 - K_J*eps_fl, eps_fl - eps_G, eps_v - 1 + gamma_iv*m_w/(rho_i*k_B*T_lo*R_min), N_f*n_own - N_p, N_f*(n_x + 2)*(n_y + 2) - N_u)
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Undershoot of $\rho_v$ below 0 allowed by the floor $\epsilon_{fl}$ | Only where $\rho_v<\epsilon_{fl}\epsilon_v\rho_{vs}=10^{-6}\rho_{vs}$ and $A>0$. At $\rho_v\approx0$, $U=-1$, so the tilt term $-\lambda_cg'(\phi)$ (up to about 50) dominates except in the profile tails, and a sublimating front has $\phi_t\le0$ everywhere. The growth rate there is at most $10^{-3}$ of the unlimited rate. Kept in the model; not bounded rigorously (see questions). |
| Anti-trapping floor error $\Delta_{at}$ | $1.42\epsilon_gW=3.6\times10^{-4}$ of a flux that is itself at most $2.3\times10^{-11}$ of the interface speed (S049 S4). |
| Wetting floor error $\Delta_\psi$ | $4.1\times10^{-6}$ of the wall weight, i.e. $\|\cot\theta\|\Delta_\psi\le1.1\times10^{-5}$ rad in angle. |
| Spread of the D(0,1) value | Placeholder from a failed claim, checked at 0.5x and 2x. Every bound stays finite and positive; $U_i$ and $\tau_\phi$ change by at most a factor of 2. |
| Fit error of the saturation law | $\le2\times10^{-6}$ in $\ln p$ at the table points and $\le1.2\times10^{-5}$ relative to Eq. (7) over 193 to 273 K. |
| Discrete mass of the initial-ice map (nodal coefficients against the integral) | Order $(h/W)^0$ quadrature differences of the spline projection. Not computed here; an $L^2$ projection would remove it. |

## Questions

- {'to': 'foreman', 'text': 'Raising xi_g from 0.7129 h to h (to meet elements_per_length >= 1) makes two declared feature sizes fail at the value rule. Wall curvature needs grains with R >= 3.31 um (declared 2.5 um, eps_kappa = 0.05). The 2-degree angle at 20 and 160 degrees needs contact lengths ell_c >= 9.98 um (declared 7 um). Also, ell_T = 25 um passes by only 0.6% and the foot by 1%. Options: (a) keep xi_g = h and raise eps_kappa and ell_c in the tests; (b) declare the psi resolution length as its 1.5-98.5% width (7.0 xi_g, 5 elements) and keep xi_g = 0.7129 h; (c) refine h for these tests only. Which one?'}
- {'to': 'foreman', 'text': 'Quote checks failed for murphy_2005_322a-c001 (the Eq. 7 coefficients) and for every Massman claim that carries D(0,1) = 0.2178 cm^2/s (c001, c002, c014), as well as c003, c004 and c008. S050 and S038 cite c001 and massman c001/c003/c004 as passing. I replaced rho_vs with a fit to the passing Table C1 claim (c014); it agrees with Eq. 7 to 1e-5. D(0,1) has no passing source, so I used it only as a placeholder and checked 0.5x and 2x. Please schedule a re-read of Massman p. 7/12 to get a passing D(0,1) quote.'}
- {'to': 'foreman', 'text': 'The vapor floor eps_fl in G_lim makes the S039 S9 positivity proof hold only where the driving force A <= 0 at rho_v = 0. Any finite floor allows growth at eps_fl times the unlimited rate there, so exact positivity (4.8) needs eps_fl -> 0. Should 4.8 be reported as exact up to O(eps_fl), or should the model-file step look for a division-free limiter?'}
- {'to': 'foreman', 'text': 'The names C_vol, J_at_c, dpsi_w, gphi_mag, gpsi_mag and gpsis_mag come from a model draft that is not in my inputs. I defined them as written in symbols: J_at_c is the scalar that multiplies grad phi in the anti-trapping flux, and gpsi_mag = dpsi_w * gpsis_mag. Please confirm that they match the draft.'}
- {'to': 'foreman', 'text': 'Initial ice: phi_0 = Min(1, f_ice0/w) loses (1 - delta_w) xi_g/2 of ice per unit ice-grain contact area (1.7% for a 5 um layer). An exact alternative is phi_0 = Min(1, c f_ice0/w), with one scalar c >= 1 solved so that the integral of w phi_0 equals the integral of f_ice0. The S043.Q5 question (per total or per pore volume) is still open. Which mapping should the model file use?'}
- {'to': 'foreman', 'text': 'Sources and own parts. Cited (passing only): murphy_2005_322a-c006, -c007, -c014; massman_1998_f7c2-c005, -c006, -c011; plus the S039-S050 steps for the reused results. My own parts: the saturation fit to Table C1, the two gradient floors and their error laws, the G_lim floor and its rate bound, the eps_v bound, the m >= 2 Jacobian condition, dpsi_w, the c_g derivation, the multiplied-out bounds and the cap-curvature assumption, the integer and per-process DOF search, the largest demonstration, and the initial-ice mass error. The check functions are split across scratch/check.py (S3-S9), scratch/check2.py (S12-S14), scratch/check3.py (S10, S15, result) and scratch/claims.py (S1, S2).'}

