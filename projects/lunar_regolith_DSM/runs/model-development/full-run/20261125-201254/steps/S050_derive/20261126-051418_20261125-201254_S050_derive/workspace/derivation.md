# 20261125-201254_S050_derive

Run `20261126-051418_20261125-201254_S050_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Tenth derivation step: consolidation after S049. Start from S043 with the S046 wetting term, S041/S042 coefficients, and the S049.Q1 changes (U-dependent tau_phi; psi_s field, psi = S_m(psi_s)). (a) Final equation set, one per field, in conservation form per unit volume with the physical flux as F1, including psi_s and its boundary condition. (b) With light checks, recheck with the S049 changes: 4.3 conservation; 4.8 bounds, including psi_s and psi in [0,1]; 4.5 (S047); 4.6 (S046). List any new bound conditions. (c) 4.7: every relation holds from 193 to 273 K with differences of about 1 K; name the binding temperature. (d) 4.11: express each boundary type and the initial state with these fields. (e) Output contract: fractions, temperature and vapor density from the fields and back, and the value inside grains of fields with no meaning there. (f) A table for 4.1-4.11: how each is met, its remaining error and scaling, or the step that shows it. Cite only passing claims; say which parts are your own. Checks must be fast: sample points only (T=193,233,273 K; alpha_c=1e-3,1; theta=20,90,160 deg), no open-ended simplify/solve/integrate/series. Each step names its own check function. Fit derive_v3. No reserved SymPy names as bare symbols (Lambda, lambda, beta, gamma, zeta, pi, E, I, N, S, O, Q).  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\psi_s$ | field psi_s(x,y,z,t): smoothed pore indicator, solution of psi_s - div(ell_s^2 grad psi_s) = pore_mask (S049 S7); time independent; natural or periodic boundary condition | 1 | 1 | introduced |
| $\phi$ | field phi(x,y,z,t): ice phase field, 1 in ice, 0 in gas within the pore (S039); value 0 inside grains (no meaning there) | 1 | 0.5 | introduced |
| $\phi_t$ | field phi_t(x,y,z,t): auxiliary field equal to d(phi)/dt (S031, S039); 0 inside grains | $\mathrm{s^{-1}}$ | 1e-05 | introduced |
| $\rho_v$ | field rho_v(x,y,z,t): water vapor density per unit gas volume; inside grains it keeps its initial value (no meaning there) | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $T$ | field T(x,y,z,t): temperature, one continuous field through ice, gas and grain | $\mathrm{K}$ | 200 | introduced |
| $P_m$ | geometry input pore_mask(x,y,z): 1 in pore, 0 in grain, nodal values used as quadratic B-spline coefficients (S049 A4) | 1 | 1 | introduced |
| $\psi$ | sharpened wall indicator S_m(psi_s), used wherever S043/S046 use psi | 1 | 1 | introduced |
| $S_m(\psi_s)$ | pointwise clamped sharpening of S049 S7: 0.5 (2 Min(Max(psi_s,0),0.5))^m - 0.5 (2 - 2 Max(Min(psi_s,1),0.5))^m + 0.5 | 1 | 0.5 | introduced |
| $m$ | sharpening exponent ell_s/xi_g (5.457 at the value rule, S049 S9) | 1 | 5.46 | introduced |
| $\ell_s$ | smoothing length of psi_s (numerical length, S049; value 3.89 h = 0.643 um) | $\mathrm{m}$ | 6.43e-07 | introduced |
| $\xi_g$ | width of the sharpened wall indicator psi (numerical length, S043/S048; value 0.7129 h) | $\mathrm{m}$ | 1.18e-07 | introduced |
| $W$ | ice-gas interface width (numerical length, S039/S048; value h) | $\mathrm{m}$ | 1.65e-07 | introduced |
| $h$ | mesh spacing, 0.16518 um from the 4.10 budget (S048 S12) | $\mathrm{m}$ | 1.65e-07 | introduced |
| $\delta_w$ | storage-weight regularization of S043 (1e-6, at most 1e-5) | 1 | 1e-06 | introduced |
| $w$ | storage weight and pore fraction delta_w + (1 - delta_w) psi | 1 | 1 | introduced |
| $\tau_\phi(T,\rho_v)$ | phase-field relaxation time tau_S041(T)/Q(s_bar) (S049 S5); depends on rho_v through U | $\mathrm{s}$ | 2.4e+05 | introduced |
| $\tau_\phi^{S041}(T)$ | relaxation time of S041 R2 (T only) | $\mathrm{s}$ | 2.6e+05 | introduced |
| $\lambda_c(T)$ | coupling constant sqrt2 W/(6 d_0) (S041 R1) | 1 | 29 | introduced |
| $\bar s(T,\rho_v)$ | clipped tilt Min(Max(lam_c U, -s_cap), s_cap) (S049 S5) | 1 | 0.2 | introduced |
| $s_{cap}$ | clip of the tilt and range of the Q fit, 0.5 (S049) | 1 | 0.5 | introduced |
| $Q(s)$ | fitted ratio I(s)/I_W = 1 + 1.9582 s^2 - 7.5986 s^4 + 24.7965 s^6 - 34.8477 s^8 for \|s\| <= 0.5 (S049 S5) | 1 | 1.1 | introduced |
| $U$ | supersaturation rho_v/rho_vs(T) - 1 | 1 | 0.005 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density over flat ice, m_w p_ice(T)/(k_B T), p_ice from Murphy and Koop 2005 Eq. (7), claim murphy_2005_322a-c001 via S038 S10 | $\mathrm{kg\,m^{-3}}$ | 6.1e-07 | introduced |
| $D_v(T)$ | vapor diffusivity in air, Massman 1998, 2.178e-5 m^2/s (p_M/p)(T/273.15)^1.81, claims massman_1998_f7c2-c001, -c003, -c004, -c006, -c020 via S038 S10 | $\mathrm{m^{2}\,s^{-1}}$ | 1.16e-05 | introduced |
| $G_{lim}(\phi_t,\rho_v,T)$ | growth limiter of S039: Max(0, eps_v rho_vs/rho_v - 1) Max(phi_t, 0) | $\mathrm{s^{-1}}$ | 0 | introduced |
| $\sigma_v(\rho_v,T)$ | vapor-availability factor of S039: Min(1, rho_v/(eps_v rho_vs)) | 1 | 1 | introduced |
| $\epsilon_v$ | limiter threshold of S039 (1e-3) | 1 | 0.001 | introduced |
| $a_{at}$ | anti-trapping coefficient 1/sqrt2 (S041 R3) | 1 | 0.707 | introduced |
| $a_k$ | thin-interface kinetic constant 0.5539003 (S041 R4) | 1 | 0.554 | introduced |
| $\cos\theta$ | cosine of the prescribed contact angle (run condition) | 1 | 0 | introduced |
| $\theta$ | Young contact angle through the ice, 20 to 160 degrees (run condition) | 1 | 1.57 | introduced |
| $\rho_i$ | ice density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $c_i$ | ice specific heat (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 1.96e+03 | introduced |
| $k_i$ | ice conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 2.29 | introduced |
| $k_a$ | air conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 0.02 | introduced |
| $k_r$ | grain conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.7 | introduced |
| $C_g$ | volumetric heat capacity of pore air p M_a c_a/(N_A k_B T_0) (S038) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.91e+03 | introduced |
| $\rho_r$ | grain density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 2.9e+03 | introduced |
| $c_r$ | grain specific heat (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 840 | introduced |
| $L_{sub}$ | latent heat of sublimation (parameters.json) | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $T_0$ | energy reference temperature (ice at T_0 has zero energy), the run temperature (S038/S039) | $\mathrm{K}$ | 200 | introduced |
| $k_B$ | Boltzmann constant (parameters.json) | $\mathrm{J\,K^{-1}}$ | 1.38e-23 | introduced |
| $\gamma_{iv}$ | ice-vapor surface energy (parameters.json) | $\mathrm{J\,m^{-2}}$ | 0.109 | introduced |
| $m_w$ | mass of a water molecule (parameters.json) | $\mathrm{kg}$ | 2.99e-26 | introduced |
| $\alpha_c$ | condensation coefficient (run condition, 1e-4 to 1) | 1 | 0.001 | introduced |
| $\mathbf J$ | water flux per unit gas-weighted area (diffusion plus anti-trapping, S039); the physical water flux is psi J | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $\mathbf F_E$ | physical energy flux -k grad T + L_sub psi J | $\mathrm{W\,m^{-2}}$ | 1 | introduced |
| $m$ | water mass per unit pore volume rho_i phi + (1 - phi) rho_v (in R_m the storage is w m) | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $e$ | energy per unit volume C (T - T_0) + L_sub w (1 - phi) rho_v | $\mathrm{J\,m^{-3}}$ | 1e+03 | introduced |
| $C$ | volumetric heat capacity f_i rho_i c_i + f_g C_g + f_r rho_r c_r | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1e+06 | introduced |
| $k$ | conductivity f_i k_i + f_g k_a + f_r k_r | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.2 | introduced |
| $f'(\phi)$ | double-well derivative 2 phi (1-phi)(1-2 phi) (S039) | 1 | 0.1 | introduced |
| $g'(\phi)$ | tilt derivative 30 phi^2 (1-phi)^2 (S039) | 1 | 1 | introduced |
| $f_i$ | output ice volume fraction w phi | 1 | 0.4 | introduced |
| $f_g$ | output gas volume fraction w (1 - phi) | 1 | 0.3 | introduced |
| $f_r$ | output grain volume fraction 1 - w | 1 | 0.3 | introduced |
| $d_0(T)$ | capillary length gamma_iv m_w/(rho_i k_B T) | $\mathrm{m}$ | 1.33e-09 | introduced |
| $\beta_{sub}(T)$ | Hertz-Knudsen coefficient sqrt(2 pi m_w/(k_B T))/alpha_c | $\mathrm{s\,m^{-1}}$ | 8.4 | introduced |
| $\ell_k$ | kinetic length beta_sub D_v | $\mathrm{m}$ | 9.8e-05 | introduced |
| $\ell_p$ | pore-scale diffusion distance between ice surfaces, 10 um (S048 A5) | $\mathrm{m}$ | 1e-05 | introduced |
| $\Delta T_p$ | temperature difference across one pore, 1 K x ell_p/90 um (S048 A5) | $\mathrm{K}$ | 0.111 | introduced |
| $\gamma_T$ | d ln rho_vs/dT | $\mathrm{K^{-1}}$ | 0.159 | introduced |
| $U_i$ | interface supersaturation of a kinetics-limited surface in the sample (S049 S1) | 1 | 0.008 | introduced |
| $s$ | interface tilt lam_c U_i | 1 | 0.23 | introduced |
| $\Omega$ | computational domain | $\mathrm{m^{3}}$ | 1e-13 | introduced |
| $\boldsymbol\nu$ | outward unit normal of the domain boundary | 1 | 1 | introduced |
| $\mathcal M$ | total water mass in Omega, integral of w m | $\mathrm{kg}$ | 1e-10 | introduced |
| $\mathcal E$ | total energy in Omega relative to ice at T_0 | $\mathrm{J}$ | 1e-07 | introduced |
| $T_b$ | prescribed boundary temperature | $\mathrm{K}$ | 200 | introduced |
| $\rho_{v,b}$ | prescribed boundary vapor density | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $f_{ice,0}$ | gridded initial ice volume fraction (input) | 1 | 0.4 | introduced |
| $T_{init}$ | initial temperature field (input) | $\mathrm{K}$ | 200 | introduced |
| $\rho_{v,0}$ | initial vapor density field (input) | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $d$ | signed distance from a flat grain wall, positive into the pore | $\mathrm{m}$ | 1e-07 | introduced |
| $H(d)$ | Heaviside step, 1 in the pore | 1 | 1 | introduced |
| $\Phi$ | 1D equilibrium profile 1/(1 + exp(sqrt2 s)) of the S039 well | 1 | 0.5 | introduced |
| $\chi$ | curvature of the ice surface, positive where convex | $\mathrm{m^{-1}}$ | 2e+05 | introduced |
| $\chi_c$ | ice-surface curvature at a contact line | $\mathrm{m^{-1}}$ | 2e+05 | introduced |
| $\kappa_g$ | grain-surface curvature | $\mathrm{m^{-1}}$ | 4e+05 | introduced |
| $\ell_T$ | thinnest gas layer carrying a heat or vapor flux | $\mathrm{m}$ | 1e-05 | introduced |
| $b$ | thickness of a grain or grain neck | $\mathrm{m}$ | 5e-06 | introduced |
| $h_{vox}$ | step height of the mask staircase (S049) | $\mathrm{m}$ | 1.65e-07 | introduced |
| $\theta_{st}$ | wall tilt from the mask staircase (S049 S6) | 1 | 0.2 | introduced |
| $\delta_v$ | relative interface-speed error against Hertz-Knudsen | 1 | 0.0002 | introduced |
| $\ell_{foot}$ | gas foot under the ice at a contact line (S047) | $\mathrm{m}$ | 5e-07 | introduced |
| $m_{ra}$ | grain-air interface-resistance coefficient 3.7532 (S043) | 1 | 3.75 | introduced |
| $J_k$ | ice-air jump coefficient 3.352 (S042) | 1 | 3.35 | introduced |
| $G_g$ | gas-gradient coefficient 3.3612 of the Gibbs-Thomson temperature offset (S042) | 1 | 3.36 | introduced |
| $\bar p$ | kernel-averaged log wall gradient (S046 S6) | $\mathrm{m^{-1}}$ | 2e+06 | introduced |
| $c$ | wall-normal component of the ice-surface normal (S046) | 1 | 0 | introduced |
| $K_{pin}$ | pinning offset in cos theta (S046 S12) | 1 | 1e-06 | introduced |
| $x_v$ | mole fraction of water vapor | 1 | 5e-07 | introduced |
| $\nabla^2\phi$ | Laplacian of phi at a touch point (bound argument) | $\mathrm{m^{-2}}$ | 1e+12 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from $-80$ to $0\,^\circ$C with differences of order 1 K; $\alpha_c\in[10^{-4},1]$; $\theta\in[20^\circ,160^\circ]$ (task.json, parameters.json).
- **A2.** A2: Given: the S043 equations with the S041 coefficients, the S042 linear conductivity, the S046 wetting term, and the two S049.Q1 changes ($\tau_\phi(T,U)=\tau_\phi^{S041}/Q(\bar s)$; the field $\psi_s$ with $\psi=S_m(\psi_s)$), as the work order states.
- **A3.** A3: $\rho_{vs}(T)$ is the Murphy-Koop Eq. (7) law (claim murphy_2005_322a-c001) and $D_v(T)$ the Massman law (claims massman_1998_f7c2-c001, -c003, -c004, -c006, -c020), as written in S038 S10, whose quote checks were reported as passing.
- **A4.** A4: $P_m$ is time independent, and its nodal values in $[0,1]$ are quadratic B-spline coefficients, so $P_m\in[0,1]$ (S049 A4).
- **A5.** A5: The value rule and sample conditions of S048/S049: $h=0.16518\,\mu$m, $W=h$, $\xi_g=0.7129h$, $\ell_s=3.89h$, $s_{cap}=0.5$, $\ell_p=10\,\mu$m, 1 K per 90 $\mu$m.
- **A6.** A6: Classical solutions with $\phi_0\in[0,1]$ and $\rho_v(\cdot,0)\ge0$ (S039 A5).

## Derivation

### S1. Pore indicator field and its boundary condition

S049.Q1 replaces the S043 $\psi$ equation. The field $\psi_s$ filters $P_m$ with its own length $\ell_s$. The indicator used everywhere is the clamped pointwise sharpening $\psi=S_m(\psi_s)$ with $m=\ell_s/\xi_g$, which on a flat wall equals the S043 profile of width $\xi_g$. In the form $F_0-\nabla\cdot F_1$ we have $F_0=\psi_s-P_m$ and $F_1=\ell_s^2\nabla\psi_s$. $\psi_s$ is not a conserved quantity. Its boundary condition is natural ($\ell_s^2\partial_\nu\psi_s=0$) or periodic, whatever the conditions on the other fields.

$$
R_{\psi_s}=\psi_s-P_m-\nabla\cdot(\ell_s^2\nabla\psi_s)=0,\quad \ell_s^2\partial_\nu\psi_s=0\ \text{or periodic on }\partial\Omega,\quad \psi=S_m(\psi_s)=\tfrac12\big(2\min(\max(\psi_s,0),\tfrac12)\big)^m-\tfrac12\big(2-2\max(\min(\psi_s,1),\tfrac12)\big)^m+\tfrac12
$$

*Uses:* given, A2, A4. *Operation:* substitute the S049 S7 construction for the S043 $R_\psi$. *Checked by:* `check_s1` in `scratch/check.py`: S1: flat-wall S_m(psi_s) - xi_g profile max = 4.4e-16 ; Helmholtz residual grain 0.0e+00, pore 0.0e+00 ; R_psis(psi_s=1, P_m=1) = 0 ; m = ell_s/xi_g = 5.4566

### S2. Relaxation time that depends on U

The second S049.Q1 change divides the S041 relaxation time by the fitted $Q(\bar s)$, with the tilt $\lambda_cU$ clipped to $\pm s_{cap}$. $\tau_\phi$ now depends on $T$ and on $\rho_v$ (through $U$), but not on $\phi_t$ or on gradients, so it fits $F_0$. On $|s|\le0.5$, $Q\ge1$, so $\tau_\phi>0$ everywhere and $\tau_\phi=\tau_\phi^{S041}$ at $U=0$.

$$
\tau_\phi(T,\rho_v)=\frac{\tau_\phi^{S041}(T)}{Q(\bar s)},\quad\bar s=\min\big(\max(\lambda_cU,-s_{cap}),s_{cap}\big),\quad Q(s)=1+1.9582s^2-7.5986s^4+24.7965s^6-34.8477s^8\ \ge1\ (|s|\le\tfrac12)
$$

*Uses:* given, A2. *Operation:* substitute S049 S5 into S041 R2. *Checked by:* `check_s2` in `scratch/check.py`: S2: min Q on [-0.5,0.5] = 1.000000 at s = 0.000 ; Q(0.5) = 1.2660 ; T=193.15,a=0.001: tau41=2.576e+05s tau(U=0)/tau41=1.000000 tau(U=-1)=2.035e+05s ; T=193.15,a=1: tau41=4.984e+02s ... T=273.15,a=1: tau41=6.190e-02s tau(U=0)/tau41=1.000000 tau(U=-1)=4.890e-02s

### S3. Phase-field equation with wetting

This is the S046 wetted residual with $\psi\to S_m(\psi_s)$ and $\tau_\phi\to\tau_\phi(T,\rho_v)$. It is not a conservation law. $F_1=\psi W^2\nabla\phi$, and every other term goes in $F_0$. The wetting term uses $|\nabla\psi|=S_m'(\psi_s)|\nabla\psi_s|$. With $\psi\equiv1$ it reduces to S039 $R_2$ term for term.

$$
R_\phi=w\tau_\phi(T,\rho_v)(\phi_t+G_{lim})-\nabla\cdot(\psi W^2\nabla\phi)+\psi f'(\phi)-\psi\lambda_c(T)g'(\phi)U-\sqrt2W\cos\theta\,\phi(1-\phi)|\nabla\psi|=0,\quad R_{\phi_t}=\phi_t-\partial_t\phi=0
$$

*Uses:* S1, S2, given. *Operation:* substitute S1 and S2 into S046 $R_2^w$. *Checked by:* `check_s3` in `scratch/check.py`: S3: R_phi(psi=1) - S039 R2 = 0 ; cos_theta left after removing the wetting term: False

### S4. Water balance with the physical flux as F1

The work order asks for $F_1$ to be the physical flux. I multiply the S043 water balance by $-1$, which changes no solution. Then $F_0=-\partial_t(wm)$ and $F_1=\psi\mathbf J$, the physical water flux. With $\partial_t\psi_s=0$, the product rule gives the vapor form used in the bound argument. Neither $\tau_\phi$ nor $\cos\theta$ enters this equation.

$$
R_m=-\partial_t\big[w(\rho_i\phi+(1-\phi)\rho_v)\big]-\nabla\cdot(\psi\mathbf J)=0,\quad\partial_t(wm)=w(1-\phi)\partial_t\rho_v+w(\rho_i-\rho_v)\partial_t\phi
$$

*Uses:* S1, given. *Operation:* multiply S043 $R_3$ by $-1$ with $\psi=S_m(\psi_s)$; product rule with $\partial_t\psi_s=0$. *Checked by:* `check_s4` in `scratch/check.py`: S4: d_t[w m] - [w(1-phi) d_t rho_v + w(rho_i - rho_v) d_t phi] = 0 ; tau_phi in R_m: False ; cos_theta in R_m: False

### S5. Energy balance with the physical flux as F1

I treat the S043 energy balance the same way: $F_0=-\partial_te$ and $F_1=\mathbf F_E=-k\nabla T+L_{sub}\psi\mathbf J$. Subtracting $L_{sub}R_m$ leaves conduction with the latent source $L_{sub}\rho_i\partial_t(w\phi)$, as in S043 S5.

$$
R_e=-\partial_t\big[C(T-T_0)+L_{sub}w(1-\phi)\rho_v\big]-\nabla\cdot\big(-k\nabla T+L_{sub}\psi\mathbf J\big)=0\ \Rightarrow\ R_e-L_{sub}R_m=-\partial_t[C(T-T_0)]+L_{sub}\rho_i\partial_t(w\phi)+\nabla\cdot(k\nabla T)
$$

*Uses:* S4, given, A2. *Operation:* multiply S043 $R_4$ by $-1$; subtract $L_{sub}\times$S4. *Checked by:* `check_s5` in `scratch/check.py`: S5: (R_e - L_sub R_m) - [-d_t(C(T-T_0)) + L_sub rho_i d_t(w phi) + div(k grad T)] = 0 ; tau_phi in R_e: False

### S6. 4.3: conservation rechecked

$R_m$ and $R_e$ are pure divergence laws for any $\psi_s$, any $\tau_\phi(T,\rho_v)$ and any wetting term, because those enter only $R_\phi$. Integrating over $\Omega$ leaves only boundary fluxes, which vanish on closed boundaries and cancel on periodic ones. A periodic 1D sample with random fields, $\psi=S_m(\psi_s)$ and the full fluxes integrates to roundoff.

$$
\frac{d\mathcal M}{dt}=\frac{d}{dt}\int_\Omega wm\,dV=-\oint_{\partial\Omega}\psi\mathbf J\cdot\boldsymbol\nu\,dA=0,\qquad\frac{d\mathcal E}{dt}=\frac{d}{dt}\int_\Omega e\,dV=-\oint_{\partial\Omega}\mathbf F_E\cdot\boldsymbol\nu\,dA=0
$$

*Uses:* S4, S5. *Operation:* integrate over $\Omega$ and apply the divergence theorem. *Checked by:* `check_s6` in `scratch/check.py`: S6: periodic sample: int d_x(psi J) dx = 2.44e-24 (scale 9.8e-13) ; int d_x F_E dx = -1.91e-11 (scale 8.1e+00)

### S7. 4.8: bounds rechecked, including psi_s and psi

(i) $P_m\in[0,1]$ (nonnegative spline basis, partition of unity), so the maximum principle of S1 gives $\psi_s\in[0,1]$. A discrete overshoot is cut off by the clamp in $S_m$, so $\psi\in[0,1]$ for any $\psi_s$ and $w\in[\delta_w,1]$. (ii) At $\phi\in\{0,1\}$ with $\nabla\phi=0$ the reaction and wetting terms vanish, and $\phi_t\mapsto w\tau_\phi(\phi_t+G_{lim})$ stays monotone because $\tau_\phi>0$ does not depend on $\phi_t$. So S039 S8 holds. (iii) At a first zero of $\rho_v$, $\nabla\cdot(\psi\mathbf J_d)=-\psi D_v(1-\phi)\nabla^2\rho_v$, $\sigma_v=0$, and $\tau_\phi(U=-1)>0$, so S039 S9 holds. New conditions: $P_m\in[0,1]$, the clamp, $m\ge1$, $s_{cap}\le0.5$, $\delta_w>0$, $\epsilon_v>0$.

$$
0\le\psi_s\le1,\ 0\le\psi\le1,\ \delta_w\le w\le1;\quad R_\phi\big|_{\phi\in\{0,1\},\nabla\phi=0}=w\tau_\phi(\phi_t+G_{lim})-\psi W^2\nabla^2\phi;\quad w(1-\phi)\partial_t\rho_v\big|_{\rho_v=0}=-\rho_iw\partial_t\phi+\psi D_v(1-\phi)\nabla^2\rho_v\ge0
$$

*Uses:* S1, S2, S3, S4, A4, A6. *Operation:* maximum principle for S1; first-touch arguments of S039 S8/S9 with the S1-S4 equations. *Checked by:* `check_s7` in `scratch/check.py`: S7: psi in [0,1] (incl. psi_s=-0.2,1.3; m=1,5.46,10): True ; monotone: True ; fractions in [0,1], sum 1: True ; R_phi - [w tau (phi_t+G) - psi W^2 lap phi] at phi=0, grad phi=0: 0 ; at phi=1: 0 ; div(psi J_d) at rho_v=0 minus -psi D_v(1-phi) rho_v'': 0 ; tau>0 at rho_v=0: True

### S8. 4.5: no gas layer, rechecked (S047)

The S047 proof needs three things: a monotone flat-wall profile ($\psi_y>0$), the first integral, and $w\tau_\phi>0$. The first integral holds for any $\psi(y)$, as the symbolic identity shows. $S_m$ is monotone, so $\psi_y>0$ across the wall. At the static state $U=0$ we have $\tau_\phi=\tau_\phi^{S041}$, so the S047 gap speed and closing results are unchanged. The foot and ice-in-grain bounds use the flat profile, which is unchanged (S1).

$$
\frac{d}{dy}\Big[\psi\Big(\tfrac{W^2}{2}\phi_y^2-f\Big)\Big]=-\psi_y\Big[\tfrac12\big(W\phi_y+\sqrt2\cos\theta\,\phi(1-\phi)\big)^2+\sin^2\theta f\Big],\quad\psi_y=S_m'(\psi_s)\partial_y\psi_s>0
$$

*Uses:* S1, S2, S3, given. *Operation:* substitute $\psi=S_m(\psi_s(y))$ into the S047 S2 identity and its hypotheses. *Checked by:* `check_s8` in `scratch/check.py`: S8: d psi/dy on flat wall at d/xi=-15..15: min 1.299e+00 m^-1 (all > 0: True) ; S047 first integral d_y E1 + psi_y B - phi_y*(stationary eq) = 0 ; tau(U=0)/tau41 = 1.0

### S9. 4.6: wetting rechecked (S046)

S046 S5 holds for any monotone $\psi(y)$. I evaluate $R_\phi$ for the tilted profile with $\psi=S_m(\psi_s(y))$ at $\theta=20^\circ,90^\circ,160^\circ$, in the grain and in the pore: it is zero to roundoff, and a wrong angle gives $10^{-2}$. The sharpened profile still has zero net excess, so S046 S9 ($\theta_{rec}=\theta$) and the error terms of S046 S10-S12 are unchanged. At rest $\phi_t=0$, so $\tau_\phi(T,\rho_v)$ cannot enter.

$$
R_\phi\Big[\Phi\Big(\tfrac{x\sin\theta+y\cos\theta}{W}\Big),S_m(\psi_s(y))\Big]=0,\qquad\int_{-\infty}^{\infty}\big(S_m(\psi_s(d))-H(d)\big)\,dd=0
$$

*Uses:* S1, S3, given. *Operation:* substitute $\phi=\Phi((x\sin\theta+y\cos\theta)/W)$, $\psi=S_m(\psi_s(y))$, $U=0$, $\phi_t=0$ into $R_\phi$; quadrature of $\psi-H$. *Checked by:* `check_s9` in `scratch/check.py`: S9: max|R_phi| tilted profile (grain, pore, pore 3xi): 20.0: 2.5e-17, 9.2e-18, 2.8e-17 | 90.0: 1.1e-17, 2.1e-17, 4.3e-17 | 160.0: 1.1e-165, 2.1e-17, 2.6e-17 | wrong 30 vs 20: 1.0e-02, 7.4e-03, 4.1e-04 ; int(psi - H) dd / xi_g = -5.6e-17

### S10. 4.7: every relation from 193 to 273 K; binding temperature

I evaluate the S038 laws and every T-dependent coefficient at the value rule ($W=h=0.16518\,\mu$m) for $T=193.15,233.15,273.15$ K and $\alpha_c=10^{-3},1$. All are finite and positive. $\tau_\phi$ spans $0.062$ s to $2.4\times10^5$ s. Over 1 K, $\rho_{vs}$ changes by 17% at 193 K, but it is evaluated locally, so nothing is linearized. The binding temperature is 193.15 K: the tilt $s=\lambda_cU_i$ is largest there (0.235 of the 0.5 cap at $\alpha_c=10^{-3}$). The Massman law is extrapolated furthest there, and $C_g(T_0)$ errs most there ($\Delta T/T\le5.2\times10^{-3}$). For a prescribed $U_{i,max}$ the cap binds at 273.15 K ($U\le0.0121$), as does the neglected Stefan flow ($x_v=0.6\%$).

$$
s=\lambda_cU_i,\ U_i=\frac{\gamma_T\Delta T_p}{2}\frac{\ell_k}{\ell_k+\ell_p}:\ s=0.2348,\,0.1978,\,0.1699\ (\alpha_c=10^{-3}),\ 0.0025,\,0.0026,\,0.0027\ (\alpha_c=1)\ \text{at}\ 193,233,273\,\mathrm K;\quad\max s\ \text{at}\ T=193.15\,\mathrm K
$$

*Uses:* S2, A3, A5. *Operation:* evaluate S038 S10, S041 R1/R2, S049 S1/S5 at the sample points. *Checked by:* `check_s10` in `scratch/check.py`: S10: T=193.15 a=0.001 rho_vs=6.1483e-07 D_v=1.1632e-05 d0=1.3305e-09 gamma_T=0.1592 lam_c=29.26 ell_k=9.765e-05 U_i=8.024e-03 s=0.2348 tau41=2.576e+05 tau=2.366e+05 ; T=233.15 a=0.001: rho_vs=1.1937e-04 D_v=1.6353e-05 s=0.1978 tau=1.367e+03 ; T=273.15 a=0.001: rho_vs=4.8479e-03 D_v=2.1780e-05 lam_c=41.38 s=0.1699 tau=3.696e+01 ; a=1: s=0.0025, 0.0026, 0.0027, tau=4.984e+02, 2.523e+00, 6.190e-02 ; dbeta/beta <= 2.1e-10 ; C_g=1907.9, 1580.6, 1349.1 ; rho_vs(T+1)/rho_vs-1 = 0.1716, 0.1145, 0.0815 ; U_cap = 0.0171, 0.0142, 0.0121 ; d0/xi_g = 1.13e-02, 9.36e-03, 7.99e-03 ; x_v = 5.41e-07, 1.27e-04, 6.03e-03 ; largest tilt s = 0.2348 at T = 193.15 K, alpha_c = 0.001

### S11. 4.11: boundary types and initial state

In the weak form $\int v(F_0-\nabla\cdot F_1)=\int(vF_0+\nabla v\cdot F_1)-\oint vF_1\cdot\boldsymbol\nu$, a natural condition sets $F_1\cdot\boldsymbol\nu=0$. Closed: natural on all fields, which gives no water or heat flux; a domain wall then acts as a $90^\circ$ contact. Held $T$ or held $\rho_v$: Dirichlet on that field, natural on the rest. Periodic: all five fields and $P_m$. $\psi_s$ is always natural or periodic (S1), and $R_{\phi_t}$ has no flux. Initial state: $\psi_s$ needs none (elliptic), $\phi_0$ from the gridded ice fraction, and $\rho_v$, $T$ as given. $\phi_t=0$ is only a starting guess, because $R_\phi$ sets $\phi_t$ at $t=0$. A held $\rho_v$ lying in a grain has weight $\psi$: $3.4\times10^{-3}$ at $5\xi_g$ depth.

$$
\text{closed: }\ell_s^2\partial_\nu\psi_s=\psi W^2\partial_\nu\phi=\psi\mathbf J\cdot\boldsymbol\nu=\mathbf F_E\cdot\boldsymbol\nu=0;\ \text{held: }T=T_b\ \text{or}\ \rho_v=\rho_{v,b};\ t=0:\ \phi=\min\big(1,\tfrac{f_{ice,0}}{w}\big),\ \rho_v=\rho_{v,0},\ T=T_{init},\ \phi_t=0
$$

*Uses:* S1, S3, S4, S5, A6. *Operation:* weak-form boundary terms for each condition type. *Checked by:* `check_s11` in `scratch/check.py`: S11: held-rho_v 1D steady flux spread = 2.6e-20 (J = 1.163e-07 kg m^-2 s^-1) ; flux weight psi at a held boundary 5 xi_g inside a grain = 3.4e-03

### S12. Output contract and its inverse; values in grains

The fractions come from S043 S3 with $\psi=S_m(\psi_s)$. Temperature and vapor density are fields. The map back inverts $w$, $S_m$ and the ice share. $S_m^{-1}(\psi)=\tfrac12(2\psi)^{1/m}$ for $\psi\le\tfrac12$ and $1-\tfrac12(2-2\psi)^{1/m}$ above. Inside grains, where $\psi\ll\delta_w$ (depth beyond about $\xi_g\ln(1/2\delta_w)$), I state $\phi=0$, $\phi_t=0$ and $\rho_v=\rho_{v,0}$, with no meaning; they are frozen by the rate factor $\psi/w$. $\psi_s$ and $T$ are physical everywhere. Tests should read $\rho_v$ only where $f_g>0$.

$$
f_i=w\phi,\ f_g=w(1-\phi),\ f_r=1-w,\ T,\ \rho_v;\qquad w=f_i+f_g,\ \psi_s=S_m^{-1}\Big(\frac{w-\delta_w}{1-\delta_w}\Big),\ \phi=\frac{f_i}{f_i+f_g},\ P_m=\psi_s-\ell_s^2\nabla^2\psi_s
$$

*Uses:* S1, S3, S4, given. *Operation:* evaluate the S043 S3 fractions with S1; invert pointwise. *Checked by:* `check_s12` in `scratch/check.py`: S12: round trip (psi_s, phi) -> (f_i, f_g) -> (psi_s, phi): max error 1.1e-12

### S13. Units of every residual

Every term of each residual has the same units. $R_{\psi_s}$ and $R_\phi$ (including the wetting term $W|\nabla\psi|$) are dimensionless. $R_m$ is in kg m$^{-3}$ s$^{-1}$, $R_e$ in W m$^{-3}$, $R_{\phi_t}$ in s$^{-1}$, and the $\tau_\phi^{S041}$ relation in s.

$$
[R_{\psi_s}]=[R_\phi]=1,\ [R_{\phi_t}]=\mathrm s^{-1},\ [R_m]=\mathrm{kg\,m^{-3}s^{-1}},\ [R_e]=\mathrm{W\,m^{-3}},\ [\tau_\phi^{S041}]=\mathrm s
$$

*Uses:* S1, S3, S4, S5. *Operation:* pint evaluation of each term. *Checked by:* `check_s13` in `scratch/check.py`: S13: R_psis: ok [dimensionless] ; R_phit: ok [1 / second] ; R_phi: ok [dimensionless] ; R_m: ok [kilogram / meter ** 3 / second] ; R_e: ok [kilogram / meter / second ** 3] ; R_lam: ok [dimensionless] ; R_t41: ok [second]

### S14. Table of requirements 4.1 to 4.11

For each requirement: how it is met, the error that remains and how it scales, and the step that shows it. The rechecks of 4.3, 4.5, 4.6 and 4.8 are S6-S9 here; 4.7 is S10 and 4.11 is S11. Errors are at the value rule $h=0.16518\,\mu$m, $W=h$, $\xi_g=0.7129h$, $\ell_s=3.89h$.

$$
\begin{array}{lll}4.1&\lambda_c=\sqrt2W/6d_0(T)\ (\text{S041 S11});\ \text{error }O((W\chi)^2),\ d_0\bar p(c-\cos\theta)\le d_0/\xi_g\approx1.1\%\,e^{-d/\xi_g},\ \delta T_{GT}=O(W\nabla T)&\text{S046 S6, S042 S11, S048 S14}\\4.2&\tau_\phi^{S041}/Q(\bar s);\ |\delta_v|\le2.3\times10^{-4}\ (\alpha_c=10^{-3}),\ 5\times10^{-7}\ (\alpha_c=1)\ \text{if}\ |\lambda_cU_i|\le s_{cap}&\text{S049 S5, S10 here}\\4.3&\text{exact divergence form}&\text{S6}\\4.4&P_m\to\psi_s\to\psi;\ \text{shift }\ell_s^2\kappa_g/2,\ \text{leak}\propto e^{-b/2\xi_g},\ \delta_q=2m_{ra}\xi_g/\ell_T,\ \theta_{st}\propto(h_{vox}/\ell_s)^{0.68}&\text{S049 S6-S9, S048 S5}\\4.5&\text{no stationary gap};\ \ell_{foot}\le(\xi_g|\cos\theta|+0.49W)/\sin\theta,\ \text{ice in grain}\le\xi_g/2+\delta_wb&\text{S8, S047 S8/S9}\\4.6&\text{exact tilted equilibrium};\ |\delta\theta|\le0.2235\cos^2\theta W^2\chi_c/(\xi_g\sin\theta)+\xi_g^2|\chi_m'|+2\delta_w+\theta_{st}&\text{S9, S046 S10-S12, S048 S7}\\4.7&\text{local }T\text{ in every law};\ \text{binding }193.15\,\mathrm K;\ D_v\ \text{extrapolated }\pm7\%&\text{S10, S038}\\4.8&\text{first-touch bounds, clamp}&\text{S7}\\4.9&\text{bounds tuple, value rule}&\text{S048, S049}\\4.10&N_f=5,\ h=0.16518\,\mu\mathrm m;\ \text{open: layers}\ge22\,\mu\mathrm m&\text{S048 S12, S049 S10}\\4.11&\text{natural/Dirichlet/periodic},\ t=0\ \text{map}&\text{S11, S12}\end{array}
$$

*Uses:* S6, S7, S8, S9, S10, S11, given. *Operation:* collect the earlier results per requirement. *Checked by:* none (A collection step: each entry cites a step whose check is listed there (S6-S12 here; S041-S049 in their own answers). No new algebra to check.)

### S15. Collected equation set

These are the five field equations, paired with $(\psi_s,\phi_t,\phi,\rho_v,T)$ in the S043 order, followed by the coefficient relations $\lambda_c$, $\tau_\phi^{S041}$, $\tau_\phi$, $a_{at}$, $a_k$ and $m$. The check builds the tuple symbolically, prints it without sqrt or pi, parses it back, and compares: all differences are zero. It finds no reserved or undeclared names.

$$
(R_{\psi_s},R_{\phi_t},R_\phi,R_m,R_e,R_{\lambda},R_{\tau41},R_\tau,R_{at},R_k,R_m^{sh})=0
$$

*Uses:* S1, S2, S3, S4, S5. *Operation:* collect the equations. *Checked by:* `check_result` in `scratch/check.py`: RESULT: len 11 ; parsed minus built: [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0] ; reserved [] ; undeclared [] ; chars 5335

## Result

$$
\begin{aligned}&R_{\psi_s}=\psi_s-P_m-\nabla\cdot(\ell_s^2\nabla\psi_s)=0,\qquad R_{\phi_t}=\phi_t-\partial_t\phi=0,\\&R_\phi=w\,\tau_\phi(T,\rho_v)\big(\phi_t+G_{lim}\big)-\nabla\cdot(\psi W^2\nabla\phi)+\psi f'(\phi)-\psi\lambda_c(T)g'(\phi)U-\sqrt2\,W\cos\theta\,\phi(1-\phi)|\nabla\psi|=0,\\&R_m=-\partial_t\big[w(\rho_i\phi+(1-\phi)\rho_v)\big]-\nabla\cdot(\psi\mathbf J)=0,\quad\mathbf J=-\frac{D_v(T)(1-\phi)}{T}\nabla(\rho_vT)+\sigma_va_{at}W(\rho_i-\rho_v)\phi_t\frac{\nabla\phi}{|\nabla\phi|},\\&R_e=-\partial_t\big[C(T-T_0)+L_{sub}w(1-\phi)\rho_v\big]-\nabla\cdot\big(-k\nabla T+L_{sub}\psi\mathbf J\big)=0,\\&\psi=S_m(\psi_s),\ w=\delta_w+(1-\delta_w)\psi,\ C=w\phi\rho_ic_i+w(1-\phi)C_g+(1-w)\rho_rc_r,\ k=w\phi k_i+w(1-\phi)k_a+(1-w)k_r,\\&\lambda_c=\frac{\sqrt2W\rho_ik_BT}{6\gamma_{iv}m_w},\ \tau_\phi^{S041}=\frac{W^2\rho_ik_BT}{\rho_{vs}\gamma_{iv}m_w}\Big[\rho_i\frac{\sqrt{2\pi m_w/(k_BT)}}{\alpha_c}+a_k(\rho_i-\rho_{vs})\frac{W}{D_v}\Big],\ \tau_\phi=\frac{\tau_\phi^{S041}}{Q(\bar s)},\ a_{at}=\tfrac{1}{\sqrt2},\ a_k=0.5539003,\ m=\frac{\ell_s}{\xi_g}\end{aligned}
$$

Graded SymPy form:

```
(-pore_mask(x, y, z) + psi_s(x, y, z, t) - Derivative(ell_s**2*Derivative(psi_s(x, y, z, t), x), x) - Derivative(ell_s**2*Derivative(psi_s(x, y, z, t), y), y) - Derivative(ell_s**2*Derivative(psi_s(x, y, z, t), z), z), phi_t(x, y, z, t) - Derivative(phi(x, y, z, t), t), -(2)**(1/2)*W*cos_theta*(1 - phi(x, y, z, t))*(Derivative(S_sh(psi_s(x, y, z, t)), x)**2 + Derivative(S_sh(psi_s(x, y, z, t)), y)**2 + Derivative(S_sh(psi_s(x, y, z, t)), z)**2)**(1/2)*phi(x, y, z, t) + 2*(1 - 2*phi(x, y, z, t))*(1 - phi(x, y, z, t))*S_sh(psi_s(x, y, z, t))*phi(x, y, z, t) - 30*(1 - phi(x, y, z, t))**2*(rho_v(x, y, z, t)/rho_vs(T(x, y, z, t)) - 1)*S_sh(psi_s(x, y, z, t))*lam_c(T(x, y, z, t))*phi(x, y, z, t)**2 + (delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*(G_lim(phi_t(x, y, z, t), rho_v(x, y, z, t), T(x, y, z, t)) + phi_t(x, y, z, t))*tau_phi(T(x, y, z, t), rho_v(x, y, z, t)) - Derivative(W**2*S_sh(psi_s(x, y, z, t))*Derivative(phi(x, y, z, t), x), x) - Derivative(W**2*S_sh(psi_s(x, y, z, t))*Derivative(phi(x, y, z, t), y), y) - Derivative(W**2*S_sh(psi_s(x, y, z, t))*Derivative(phi(x, y, z, t), z), z), -Derivative((delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*(rho_i*phi(x, y, z, t) + (1 - phi(x, y, z, t))*rho_v(x, y, z, t)), t) - Derivative((W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), x)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) + (phi(x, y, z, t) - 1)*D_v(T(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), x)/T(x, y, z, t))*S_sh(psi_s(x, y, z, t)), x) - Derivative((W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), y)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) + (phi(x, y, z, t) - 1)*D_v(T(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), y)/T(x, y, z, t))*S_sh(psi_s(x, y, z, t)), y) - Derivative((W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), z)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) + (phi(x, y, z, t) - 1)*D_v(T(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), z)/T(x, y, z, t))*S_sh(psi_s(x, y, z, t)), z), -Derivative(L_sub*(W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), x)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) + (phi(x, y, z, t) - 1)*D_v(T(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), x)/T(x, y, z, t))*S_sh(psi_s(x, y, z, t)) + (-k_a*(1 - phi(x, y, z, t))*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t))) - k_i*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*phi(x, y, z, t) - k_r*(-delta_w - (1 - delta_w)*S_sh(psi_s(x, y, z, t)) + 1))*Derivative(T(x, y, z, t), x), x) - Derivative(L_sub*(W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), y)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) + (phi(x, y, z, t) - 1)*D_v(T(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), y)/T(x, y, z, t))*S_sh(psi_s(x, y, z, t)) + (-k_a*(1 - phi(x, y, z, t))*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t))) - k_i*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*phi(x, y, z, t) - k_r*(-delta_w - (1 - delta_w)*S_sh(psi_s(x, y, z, t)) + 1))*Derivative(T(x, y, z, t), y), y) - Derivative(L_sub*(W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), z)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) + (phi(x, y, z, t) - 1)*D_v(T(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), z)/T(x, y, z, t))*S_sh(psi_s(x, y, z, t)) + (-k_a*(1 - phi(x, y, z, t))*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t))) - k_i*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*phi(x, y, z, t) - k_r*(-delta_w - (1 - delta_w)*S_sh(psi_s(x, y, z, t)) + 1))*Derivative(T(x, y, z, t), z), z) - Derivative(L_sub*(1 - phi(x, y, z, t))*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*rho_v(x, y, z, t) + (-T_0 + T(x, y, z, t))*(C_g*(1 - phi(x, y, z, t))*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t))) + c_i*rho_i*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*phi(x, y, z, t) + c_r*rho_r*(-delta_w - (1 - delta_w)*S_sh(psi_s(x, y, z, t)) + 1)), t), -(2)**(1/2)*W*k_B*rho_i*T(x, y, z, t)/(6*gamma_iv*m_w) + lam_c(T(x, y, z, t)), -W**2*k_B*rho_i*(W*a_k*(rho_i - rho_vs(T(x, y, z, t)))/D_v(T(x, y, z, t)) + 2.506628274631*(m_w)**(1/2)*rho_i*(1/T(x, y, z, t))**(1/2)/(alpha_c*(k_B)**(1/2)))*T(x, y, z, t)/(gamma_iv*m_w*rho_vs(T(x, y, z, t))) + tau_S041(T(x, y, z, t)), tau_phi(T(x, y, z, t), rho_v(x, y, z, t)) - tau_S041(T(x, y, z, t))/(-34.8477*s_bar(T(x, y, z, t), rho_v(x, y, z, t))**8 + 24.7965*s_bar(T(x, y, z, t), rho_v(x, y, z, t))**6 - 7.5986*s_bar(T(x, y, z, t), rho_v(x, y, z, t))**4 + 1.9582*s_bar(T(x, y, z, t), rho_v(x, y, z, t))**2 + 1), a_at - (2)**(1/2)/2, a_k - 0.5539003, -ell_s/xi_g + m_sh)
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Stefan flow (factor $1/(1-x_v)$ on the vapor flux) | $x_v=5.4\times10^{-7}$ at 193 K and $6.0\times10^{-3}$ at 273 K (S10), so at most a 0.6% relative change, largest at 273.15 K. Carried over from S038. |
| Temperature dependence of $C_g$ (held at $T_0$) | Over 1 K it is $\Delta T/T\le5.2\times10^{-3}$ of $C_g$ at 193 K, and $C_g$ is itself about $10^{-3}$ of the ice heat capacity. Keeping it constant keeps energy conservation exact. |
| Residual of the $Q(s)$ fit | At most $3.8\times10^{-4}$ of the speed for $\|s\|\le0.5$ (S049 S5). It is kept in the model through the fit; the exact $I(s)$ is not used. |
| Thin-interface kinetic mismatch $\rho_{v,i}$ against $\rho_{vs}$ in $\tau_\phi^{S041}$ | $\delta\beta/\beta=(\rho_{vs}/\rho_i)U_ia_kW/\ell_k\le2.1\times10^{-10}$ at the value rule (S10). |
| Surface energy and vapor heat capacity in the energy balance | $\gamma_{iv}\chi/(\rho_iL_{sub})\approx8\times10^{-4}$ at $\chi=2\times10^7$ m$^{-1}$; vapor heat capacity at most 0.4% of $C_g$ (S038). |
| Linearization of Gibbs-Thomson | $(d_0\chi)^2/2\le3.5\times10^{-4}$ at a 0.1 $\mu$m radius at 193 K (S038). The linear form is prescribed by the brief. |
| Regularization of $\|\nabla\phi\|$ in $\mathbf J_{at}$ and of $\|\nabla\psi\|$ in the wetting term | Not in the continuous equations. Both multiply factors that vanish where the gradient vanishes ($\phi_t$ in bulk, $\|\nabla\psi\|$ itself), so a floor $\epsilon\ll1/W$ changes the terms only where they are already near zero. It is left to the model-file step. |
| Massman law below $-20\,^\circ$C | Kept, not dropped. It is an extrapolation with about $\pm7\%$ plus 1-2% from the exponent (S038), worst at 193.15 K. |

## Questions

- {'to': 'foreman', 'text': 'F1 sign convention: to make F1 the physical flux in the format F0 - div F1 = 0, I wrote the water and energy equations as -d_t(storage) - div(flux) = 0, so F0 = -d_t(w m) with F1 = psi J, and F0 = -d_t e with F1 = F_E. S039 used the opposite sign (F1 = -J). Both give the same solutions. Please confirm the sign the code generator expects.'}
- {'to': 'foreman', 'text': "Finding at a held-vapor-density boundary: the natural condition of the energy equation sets the total energy flux F_E . nu = -k dT/dnu + L_sub psi J . nu to zero. If vapor leaves through that boundary, this forces a conductive heat inflow equal to the latent outflow, which is not the 'no heat flux' a user may expect. Options: (a) pair every held-rho_v boundary with a held temperature; this needs no boundary integral and is my recommendation for the open-sublimation test; (b) add the boundary term L_sub psi J . nu to the T weak form, which needs a boundary integral in the model format. Which should the model file and tests use?"}
- {'to': 'foreman', 'text': 'Still open from S043.Q5 and S039.Q3: should the gridded initial ice fraction be read per total volume (phi_0 = Min(1, f_ice0/w), as written in S11) or per pore volume (phi_0 = f_ice0)? Should phi_0 be mapped strictly into (0,1), with a W-wide profile, before the first step? The bounds of S7 need only phi_0 in [0,1], but the vapor equation degenerates where phi = 1 exactly.'}
- {'to': 'foreman', 'text': "Sources and own parts: only passing claims are cited: murphy_2005_322a-c001 and massman_1998_f7c2-c001, -c003, -c004, -c006, -c020 (via S038), plus the claims cited in S041-S049 for the results reused there. My own parts in this step: the sign convention that makes F1 the physical flux, the rechecks S6-S9 with the S049 changes, the list of new bound conditions (P_m in [0,1], clamp in S_m, m >= 1, s_cap <= 0.5, delta_w > 0, eps_v > 0), the 4.7 evaluation from the S038 laws (my tilt at 193.15 K is 0.2348, against S049's 0.2339 from interpolated numbers), the boundary and initial-state mapping, the output inverse, and the table. The S049 question on the 0/1 pore_mask staircase (11.5 deg wall tilt at ell_s) is still open and affects 4.4 and 4.6."}

