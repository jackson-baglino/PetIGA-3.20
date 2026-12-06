# 20261125-201254_S048_derive

Run `20261126-044118_20261125-201254_S048_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Eighth derivation step (req. 4.9): bounds, value rule and mesh rule for W, xi_g and any other numerical length or coefficient (e.g. tau_phi, lam_c). Combine all recorded conditions: thin-interface errors (S041, S042); S043 heat-flux and thin-grain leak limits; S045.Q2 (i)-(iii) as quoted in S046.Q1; S046.Q2 (bound not relying on W<<xi_g, or require W/xi_g small); S046.Q3 (hold angle error under both trends; say what would confirm which); S047.Q2 K1, K3, K4, and K2 (short closing time over the expected range, or show an unclosed gap at rest does not violate 4.5). For each length give the admissible interval with the binding condition named across T, alpha_c, theta; its value rule; its mesh rule. Check 4.10: a 2D 90 um x 48 um sample at alpha_c >= 1e-3 on at most 8 processes, 100,000 unknowns each, 30 min; report any conflict and its size. State the remaining error for 4.1, 4.2, 4.5, 4.6. Cite only passing claims and say which parts are your own. Checks must be self-contained and fast (sample points T=193,233,273 K; alpha_c=1e-3,1; theta=20,90,160 deg), no open-ended simplify/solve/integrate/series, each step naming its own check function. Fit the derive_v3 schema. No reserved SymPy names as bare symbols (Lambda, lambda, beta, gamma, zeta, pi, E, I, N, S, O, Q).  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $W$ | ice-gas interface width (numerical length, S031/S039) | $\mathrm{m}$ | 1.65e-07 | introduced |
| $\xi_g$ | smoothing length of the grain surface in psi (numerical length, S043) | $\mathrm{m}$ | 1.18e-07 | introduced |
| $h$ | mesh spacing (numerical length) | $\mathrm{m}$ | 1.65e-07 | introduced |
| $c_W$ | mesh-rule factor W >= c_W h; 1.0 gives 5.92 spacings across the 0.015-0.985 width of phi (Yu c119/c120) | 1 | 1 | introduced |
| $c_\xi$ | mesh-rule factor xi_g >= c_xi h; 5/7.013 = 0.7129 gives 5 spacings across the 0.015-0.985 width of psi (Yu c063/c139) | 1 | 0.713 | introduced |
| $\epsilon_\chi$ | allowed (W chi)^2 thin-interface error of Gibbs-Thomson (0.04: W/R <= 0.2) | 1 | 0.04 | introduced |
| $R_{min}$ | smallest ice radius of curvature to be represented in a simulation | $\mathrm{m}$ | 2.5e-06 | introduced |
| $\epsilon_\lambda$ | allowed value of the coupling product lam_c \|U_i\| (S041 nonlinear-coupling error) | 1 | 0.05 | introduced |
| $U_{i,max}$ | largest interface supersaturation rho_v/rho_vs - 1 at an ice surface in the simulation | 1 | 0.001 | introduced |
| $T_{hi}$ | highest temperature of the simulation (273.15 K over the brief's range), where d_0 is smallest | $\mathrm{K}$ | 273 | introduced |
| $\gamma_{iv}$ | ice-vapor surface energy (parameters.json) | $\mathrm{J\,m^{-2}}$ | 0.109 | introduced |
| $m_w$ | mass of a water molecule (parameters.json) | $\mathrm{kg}$ | 2.99e-26 | introduced |
| $\rho_i$ | ice density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $k_B$ | Boltzmann constant (parameters.json) | $\mathrm{J\,K^{-1}}$ | 1.38e-23 | introduced |
| $\epsilon_q$ | allowed relative error of a steady heat flux or of the temperature-gradient vapor flux across a gas layer | 1 | 0.05 | introduced |
| $\ell_T$ | thickness of the thinnest gas layer, bounded by two surfaces, that carries the heat or vapor flux of a test | $\mathrm{m}$ | 1e-05 | introduced |
| $J_k$ | jump coefficient ln(k_i/k_a)/sqrt2 = 3.352092604 (S042 R3) | 1 | 3.35 | introduced |
| $k_a$ | thermal conductivity of air (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 0.02 | introduced |
| $k_i$ | thermal conductivity of ice (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 2.29 | introduced |
| $G_g$ | gas-gradient coefficient 3.361208 of the Gibbs-Thomson temperature offset (S042 R6) | 1 | 3.36 | introduced |
| $m_{ra}$ | grain-air interface-resistance coefficient -k_a M_ra/xi_g = 3.7532 (S043) | 1 | 3.75 | introduced |
| $b_{min}$ | thickness of the thinnest grain or grain neck between two pores | $\mathrm{m}$ | 5e-06 | introduced |
| $x_{leak}$ | root of (x/pi) exp(-x/2) = eps_leak; 11.8687 for eps_leak = 0.01 (S043 leak law) | 1 | 11.9 | introduced |
| $\epsilon_{leak}$ | allowed leak conductance through a grain relative to a gas gap | 1 | 0.01 | introduced |
| $\epsilon_c$ | allowed relative error of an ice-grain contact length (S047) | 1 | 0.1 | introduced |
| $\ell_c$ | smallest ice-grain contact length (cap foot, bridge foot) to be represented (S047) | $\mathrm{m}$ | 5e-06 | introduced |
| $\theta$ | prescribed Young contact angle (run condition, 20 to 160 degrees) | 1 | 1.57 | introduced |
| $\sin\theta$ | sine of the prescribed contact angle (run condition) | 1 | 0.342 | introduced |
| $\cos\theta$ | cosine of the prescribed contact angle (run condition) | 1 | 0.94 | introduced |
| $\epsilon_\theta$ | allowed contact-angle error in radians (2 degrees = 0.0349) | 1 | 0.0349 | introduced |
| $\chi_c$ | curvature of the ice surface at the contact line (1/R of a cap) | $\mathrm{m^{-1}}$ | 2e+05 | introduced |
| $C_Y$ | coefficient of the Yu-trend angle error \|dcos\| = C_Y xi_g/ell_c, 0.5848, my calibration from claim yu_chen_thornton_2012-c126 | 1 | 0.585 | introduced |
| $h_{vox}$ | step size of the 0/1 staircase in the supplied pore_mask (h for a 0/1 mask at the nodes, 0 for an area-fraction or pre-smoothed mask) | $\mathrm{m}$ | 1.65e-07 | introduced |
| $\epsilon_s$ | allowed wall-slope error from the mask staircase, in radians | 1 | 0.0349 | introduced |
| $\delta_w$ | storage-weight regularization of S043 (numerical coefficient) | 1 | 1e-06 | introduced |
| $\delta_{max}$ | upper limit 1e-5 of delta_w (claims yu_chen_thornton_2012-c033, -c140) | 1 | 1e-05 | introduced |
| $N_f$ | number of unknown fields (psi, phi_t, phi, rho_v, T) | 1 | 5 | introduced |
| $L_x$ | sample length in x (90 um in 4.10) | $\mathrm{m}$ | 9e-05 | introduced |
| $L_y$ | sample length in y (48 um in 4.10) | $\mathrm{m}$ | 4.8e-05 | introduced |
| $N_u$ | unknown budget: 8 processes times 100,000 unknowns | 1 | 8e+05 | introduced |
| $d_0(T)$ | capillary length gamma_iv m_w/(rho_i k_B T) | $\mathrm{m}$ | 1.33e-09 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density over ice (S038 law; here backed out of S041 S16 outputs) | $\mathrm{kg\,m^{-3}}$ | 6.15e-07 | introduced |
| $D_v(T)$ | vapor diffusivity in air (S038 law; here backed out of S041 S16 outputs) | $\mathrm{m^{2}\,s^{-1}}$ | 1.16e-05 | introduced |
| $\beta_{sub}(T)$ | Hertz-Knudsen coefficient sqrt(2 pi m_w/(k_B T))/alpha_c | $\mathrm{s\,m^{-1}}$ | 8.4 | introduced |
| $\alpha_c$ | condensation coefficient (run condition) | 1 | 0.001 | introduced |
| $a_k$ | thin-interface kinetic constant 0.5539003 (S041) | 1 | 0.554 | introduced |
| $\tau_\phi(T)$ | phase-field relaxation time (S041 R2) | $\mathrm{s}$ | 2.6e+05 | introduced |
| $\lambda_c(T)$ | coupling constant sqrt2 W/(6 d_0) (S041 R1) | 1 | 29 | introduced |
| $U_i$ | interface supersaturation rho_v,i/rho_vs - 1 | 1 | 0.001 | introduced |
| $\ell_k$ | kinetic length beta_sub D_v | $\mathrm{m}$ | 9.8e-05 | introduced |
| $\ell_p$ | pore-scale diffusion distance between ice surfaces (estimate 10 um) | $\mathrm{m}$ | 1e-05 | introduced |
| $\gamma_T$ | d ln rho_vs/dT from the two anchors | $\mathrm{K^{-1}}$ | 0.159 | introduced |
| $B$ | slope of ln rho_vs against 1/T between the anchors at 193.15 and 273.15 K | $\mathrm{K}$ | -5.92e+03 | introduced |
| $n_D$ | exponent of D_v proportional to T^n between the anchors | 1 | 1.81 | introduced |
| $G$ | outer gas temperature gradient in a gas layer between two ice surfaces | $\mathrm{K\,m^{-1}}$ | 1e+04 | introduced |
| $T_{GT}$ | temperature at which the phase field evaluates rho_vs at an ice surface (S042) | $\mathrm{K}$ | 200 | introduced |
| $T_i(0)$ | outer ice-side temperature extrapolated to the interface (S042) | $\mathrm{K}$ | 200 | introduced |
| $T_g(0)$ | outer gas-side temperature extrapolated to the interface (S042) | $\mathrm{K}$ | 200 | introduced |
| $\Delta T$ | temperature difference imposed across a gas layer | $\mathrm{K}$ | 0.1 | introduced |
| $\delta_q$ | relative heat-flux error across a gas layer | 1 | 0.05 | introduced |
| $\delta_{GT}$ | relative error of the effective surface-temperature difference that drives vapor across a gas layer | 1 | 0.05 | introduced |
| $\ell_{foot}$ | contact-line foot length (S047) | $\mathrm{m}$ | 5.6e-07 | introduced |
| $a$ | W\|cos theta\|/xi_g, the interface extent normal to the wall in units of xi_g | 1 | 1.3 | introduced |
| $\ell_{ex}(a)$ | excess length int(psi_tilde - H) dy of the kernel-averaged wall indicator (S046) | $\mathrm{m}$ | -4.5e-08 | introduced |
| $\tilde\psi$ | exp of the kernel average of ln psi across the ice interface (S046) | 1 | 1 | introduced |
| $K(s)$ | normalized interface kernel Phi'^2/int Phi'^2 (S046) | 1 | 0.5 | introduced |
| $\psi$ | smoothed pore indicator (S043) | 1 | 1 | introduced |
| $y$ | distance from the nominal wall in units of xi_g (positive into the pore) | 1 | 1 | introduced |
| $\delta\theta$ | contact-angle error | 1 | 0.03 | introduced |
| $t_c$ | time for the wall drive alone to close a gap of one xi_g at U = 0 (S047 K2) | $\mathrm{s}$ | 2.2e+06 | introduced |
| $\beta_{eff}$ | beta_sub + a_k (1 - rho_vs/rho_i) W/D_v (S047) | $\mathrm{s\,m^{-1}}$ | 8.4 | introduced |
| $k$ | wavenumber of a wall-position perturbation along the wall | $\mathrm{m^{-1}}$ | 1e+07 | introduced |
| $\eta$ | amplitude of a wall-position perturbation of the 0/1 mask | $\mathrm{m}$ | 5e-08 | introduced |
| $q$ | sqrt(1 + xi_g^2 k^2)/xi_g, decay rate of the perturbation mode | $\mathrm{m^{-1}}$ | 1e+07 | introduced |
| $G_k(y)$ | Green's function of the Helmholtz mode equation | $\mathrm{m^{-1}}$ | 1e+06 | introduced |
| $s$ | slope of a grain wall relative to the mesh axes | 1 | 0.5 | introduced |
| $x$ | dummy variable of the leak root equation | 1 | 12 | introduced |
| $p$ | spline degree (2), nodes per direction = elements + p | 1 | 2 | introduced |
| $h_{bud}$ | smallest mesh spacing allowed by the unknown budget | $\mathrm{m}$ | 1.65e-07 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from $-80$ to $0\,^\circ$C with differences of order 1 K; $\alpha_c\in[10^{-4},1]$ (expected $\ge10^{-3}$); $\theta$ from $20^\circ$ to $160^\circ$.
- **A2.** A2: The model of S043 with the S046 wetting term and the S041 and S042 coefficients is given; $W$, $\xi_g$, $h$ and $\delta_w$ are the only free numerical parameters, and $\lambda_c$, $\tau_\phi$ follow from $W$.
- **A3.** A3: The heat and temperature-gradient errors are evaluated for a gas layer bounded by two flat surfaces (ice or grain) at rest, air-dominated ($\ell_T/k_a\gg\ell/k_i$, $\ell/k_r$).
- **A4.** A4: Two-dimensional sample on a uniform degree-2 spline mesh with $N_f=5$ unknowns per node and nodes = elements + 2 per direction.
- **A5.** A5: Expected pore-scale conditions in the 4.10 sample: diffusion distance $\ell_p=10\,\mu$m between ice surfaces and a pore temperature difference of 1 K $\times\,\ell_p/90\,\mu$m, shared equally by two surfaces; tolerances $\epsilon_\lambda=\epsilon_q=0.05$, $\epsilon_c=0.1$, $\epsilon_\theta=2^\circ$, $\epsilon_\chi=0.04$, $\epsilon_{leak}=0.01$ (my choices, to be replaced by the test tolerances).

## Derivation

### S1. Numbers for the sample points

The bounds need $\rho_{vs}(T)$ and $D_v(T)$ at 193, 233 and 273 K. The S038 laws are not in my inputs, so I back them out of the S041 S16 outputs at 193.15 and 273.15 K. Re-predicting the S041 $\tau_\phi$ at $\alpha_c=10^{-4}$ reproduces it to $10^{-4}$. At 233.15 K I interpolate $\ln\rho_{vs}$ linearly in $1/T$ and $\ln D_v$ linearly in $\ln T$; this interpolation is my own approximation.

$$
D_v=\frac{a_k(1-\rho_{vs}/\rho_i)W}{\beta_{sub}\,\mathrm{corr}},\quad\rho_{vs}=\frac{W^2\rho_i\beta_{sub}(1+\mathrm{corr})}{d_0\tau_\phi},\quad \ln\rho_{vs}=\ln\rho_{vs}(T_1)+B\Big(\frac1T-\frac1{T_1}\Big),\ D_v\propto T^{n_D}
$$

*Uses:* given. *Operation:* invert the S041 relations $\tau_\phi$ and corr/HK $=a_k(\rho_i-\rho_{vs})W/(D_v\rho_i\beta_{sub})$ for $\rho_{vs}$ and $D_v$. *Checked by:* `check_s1` in `scratch/check.py`: S1: T=193.15: rho_vs=6.1480e-07, D_v=1.1633e-05; re-predicted tau 4.6236e+07 (S041 4.6230e+07); T=273.15: rho_vs=4.8476e-03, D_v=2.1777e-05; tau 6.9722e+03 (6.9720e+03); B=-5917.4 K, n=1.8092; 233.15 K: rho_vs=1.1787e-04, D_v=1.6352e-05; gamma_T = 0.1586, 0.1089, 0.0793 1/K

### S2. Mesh rules for W and xi_g

Yu et al. report that three to five grid points must span a diffuse interface (claims yu_chen_thornton_2012-c063, -c139), counted between 0.015 and 0.985 (c120). A phase interface of 5.92 spacings was resolved and one of 4.44 was not (c119, c120). Yang asks for more than 4 points (yang_2023_b568-c046). The $\phi$ profile spans $5.918W$ and the S043 $\psi$ profile spans $7.013\xi_g$ between these levels, which gives the two lower bounds.

$$
5.918\,W\ge5.92\,h\Rightarrow W\ge c_Wh,\ c_W=1;\qquad 7.013\,\xi_g\ge5h\Rightarrow\xi_g\ge c_\xi h,\ c_\xi=0.7129
$$

*Uses:* given, A2. *Operation:* evaluate the 0.015-0.985 widths of $\Phi(s)=1/(1+e^{\sqrt2s})$ and of $\psi$, and divide by the required number of spacings. *Checked by:* `check_s2` in `scratch/check.py`: S2: phi width (0.015-0.985) = 5.9179 W ; psi width = 7.0131 xi_g ; c_xi = 0.7129 ; quote_check ok: c063, c139, c119, c120, c121, yang c046, li c048 all True

### S3. Thin-interface upper bounds on W (4.1, 4.2)

S041 recorded two limits. The first is the $O((W\chi)^2)$ curvature correction; I take $\epsilon_\chi=0.04$, i.e. $W\le0.2R_{min}$. The second is the coupling condition $\lambda_c|U_i|\ll1$, with $\lambda_c=\sqrt2W/(6d_0)$. The coupling bound binds at $T_{hi}$, where $d_0$ is smallest. The S041 kinetic gap of the $T$-only $\tau_\phi$ is never binding: at most $3.1\times10^{-6}$ at 273 K, $\alpha_c=1$, $|U_i|=1$.

$$
W\le\sqrt{\epsilon_\chi}R_{min},\qquad W\le\frac{6\epsilon_\lambda d_0(T_{hi})}{\sqrt2\,U_{i,max}}=\frac{6\epsilon_\lambda\gamma_{iv}m_w}{\sqrt2\rho_ik_BT_{hi}U_{i,max}}
$$

*Uses:* given, S1. *Operation:* solve $(W/R_{min})^2\le\epsilon_\chi$ and $\lambda_c(T_{hi})U_{i,max}\le\epsilon_\lambda$ for $W$. *Checked by:* `check_s3` in `scratch/check.py`: S3: sqrt(eps_chi) R_min = 0.500 um ; lam_c(W=0.1652um) = 29.26, 35.32, 41.38 ; U_i,max(eps=0.05) = 1.709e-03, 1.416e-03, 1.208e-03 at 193, 233, 273 K ; W bound at U_i=1e-3: 0.2822, 0.2338, 0.1996 um ; dbeta/beta(|U_i|=1) <= 3.14e-06

### S4. Heat-flux and temperature-offset bounds on W

A gas layer between two ice surfaces has two diffuse interfaces. Each contributes the S042 resistance $WJ_k(1/k_i-1/k_a)$, so the gas-dominated heat-flux error is $2J_k(1-k_a/k_i)W/\ell_T$. The S042 temperature offset nearly cancels the S042 jump ($G_g-J_k=0.0091$). So when $T$ is held in the ice, the vapor-driving temperature difference is wrong only by $\approx0.0018\,W/\ell_T$. When $T$ is held in the gas, the error is $2G_gW/\ell_T$, which I use as the worst case. The two-surface algebra is my own.

$$
\delta_q=\frac{2J_k(1-k_a/k_i)W}{\ell_T}\le\epsilon_q,\quad \delta_{GT}=\frac{T_{GT,B}-T_{GT,A}}{\Delta T}-1=\begin{cases}-2G_gW/\ell_T&T\text{ held in gas}\\ \frac{2(G_g-J_k)W}{2J_kW-\ell_T}&T\text{ held in ice}\end{cases}
$$

*Uses:* given, A3. *Operation:* add the S042 jump and the S042 offset at both surfaces of a gas layer and solve for the relative error. *Checked by:* `check_s4` in `scratch/check.py`: S4: (T_GT - T_i)/(W G) = G_g - J_k = 0.009115 ; ice-held rel. error = 2278849 W/(838023151 W - 125000000 ell_T) -> -0.00137 at W/ell_T=0.05 ; gas-held = -2 G_g W/ell_T ; coefficients 6.6456, 6.7224 ; at W=0.1652 um, ell_T=10 um: 0.1098, 0.1110 ; ell_T for 5%: 21.95, 22.21 um

### S5. Upper bounds on xi_g from heat and leaks (S043)

Each grain-air surface adds the S043 resistance $\xi_gM_{ra}$, with $k_aM_{ra}=-3.7532$. For a gas layer bounded by two grains, this gives $2m_{ra}\xi_g/\ell_T$. The S043 leak through a grain of thickness $b$ is $(b/\pi\xi_g)e^{-b/2\xi_g}$, monotone in $b/\xi_g$, so it is below $\epsilon_{leak}$ exactly when $b_{min}/\xi_g\ge x_{leak}$.

$$
\xi_g\le\frac{\epsilon_q\ell_T}{2m_{ra}},\qquad\xi_g\le\frac{b_{min}}{x_{leak}},\quad\frac{x_{leak}}{\pi}e^{-x_{leak}/2}=\epsilon_{leak}\ (x_{leak}=11.87\text{ at }10^{-2})
$$

*Uses:* given, A3. *Operation:* solve $2m_{ra}\xi_g/\ell_T\le\epsilon_q$ and $(x/\pi)e^{-x/2}=\epsilon_{leak}$ (Newton). *Checked by:* `check_s5` in `scratch/check.py`: S5: x_leak(0.01) = 11.8687 ; x_leak(0.001) = 17.2180 ; b_min=5um -> xi_g <= 0.4213 um ; heat at xi=0.1178 um, ell_T=10 um: 0.0884 ; ell_T for 5%: 17.68 um ; leak at value rule 8.16e-09

### S6. Contact foot bound (S047 K1)

The S047 foot bound, $\ell_{foot}\le(\xi_g|\cos\theta|+0.4901W)/\sin\theta\le\epsilon_c\ell_c$, is solved for $\xi_g$. It binds at $20^\circ$ and $160^\circ$ equally. S047's K3 (ice in grains at most $\xi_g/2+\delta_wb_g$) adds no condition beyond S5. K4 adds no mesh rule beyond S2, because the ice surface crosses the wall layer over at least $\xi_g$ along the wall.

$$
\xi_g\le\frac{\epsilon_c\ell_c\sin\theta-0.4901\,W}{|\cos\theta|}
$$

*Uses:* given. *Operation:* solve the S047 foot inequality for $\xi_g$. *Checked by:* `check_s6` in `scratch/check.py`: S6: theta=20: foot bound = 0.5603 um (ell_c >= 5.60 um at eps_c=0.1) ; theta=90: 0.0810 um ; theta=160: 0.5603 um ; at W=0.7, xi=0.5 um: 2.3769 um (= S047)

### S7. Angle error without assuming W << xi_g

This settles S046.Q2. $(\ln\psi)''$ is 0 in the grain and negative in the pore, with matching slopes at the wall, so $\ln\psi$ is concave. The kernel average of a concave function lies below the function, so $\tilde\psi\le\psi$. With $\int(\psi-H)=0$ (S043), this gives $\ell_{ex}=\int(\tilde\psi-\psi)\le0$ for every $W$. Quadrature for $a$ from 0.05 to 3 shows $|\ell_{ex}|\le0.2235a^2\xi_g$, so the S046 asymptotic form bounds the kernel model for all $W/\xi_g$. The concavity argument and the bound are mine; the kernel model itself is S046's leading-order solvability, unproven at $a\sim1$.

$$
\ln\tilde\psi=\int K\ln\psi\le\ln\psi\Rightarrow-0.2235\,a^2\xi_g\le\ell_{ex}\le0,\quad a=\frac{W|\cos\theta|}{\xi_g}\Rightarrow|\delta\theta|\le\frac{0.2235\cos^2\theta\,W^2\chi_c}{\xi_g\sin\theta}\le\epsilon_\theta
$$

*Uses:* given. *Operation:* Jensen's inequality for the concave $\ln\psi$; quadrature of $\ell_{ex}(a)$. *Checked by:* `check_s7` in `scratch/check.py`: S7: (ln psi)'' grain = 0, pore = -2e^y/(2e^y-1)^2 ; slopes at 0: 1 1 ; ell_ex/xi vs -0.2235a^2 (ratio): 0.05: 1.000, 0.1: 0.998, 0.2: 0.994, 0.5: 0.970, 1.0: 0.916, 1.4: 0.872, 2.0: 0.809, 3.0: 0.719 ; all |kernel| <= asymptotic: True ; all <= 0: True

### S8. Angle error under both trends (S046.Q3)

Yu reports that the $\cos\theta$ error grows with the domain-interface thickness and is insensitive to the phase-interface width (c118, c071, c119). It is about $1\%$ of the measure $(\cos-\cos_B)/2$ (c122) at $\xi_0/L=1/4.17$ (c126), and grows linearly with thickness (c034, c062). Calibrating with $\xi_0=7.013\xi_g$ and $L\to\ell_c$ gives $C_Y$; this calibration is my own and rough. Holding both trends gives a window for $\xi_g$. A cap test decides between them: doubling $\xi_g$ halves my error and doubles Yu's; doubling $W$ multiplies mine by 4 and leaves Yu's unchanged; at $90^\circ$ mine vanishes.

$$
\frac{0.2235\cos^2\theta W^2\chi_c}{\epsilon_\theta\sin\theta}\le\xi_g\le\frac{\epsilon_\theta\sin\theta\,\ell_c}{C_Y},\quad C_Y=\frac{0.02}{16.74/69.8}\cdot7.013=0.585
$$

*Uses:* S7, given. *Operation:* calibrate the Yu trend from c126 and intersect the two inequalities. *Checked by:* `check_s8` in `scratch/check.py`: S8: k_Y = 0.0834; C_Y = 0.5848 ; claims c126, c122, c118, c071, c034, c062 quote ok ; theta=20: mine 1.532 deg, Yu 2.308 deg, window [0.0902, 0.1021] um (2 deg, ell_c=5 um) ; theta=90: 0.000, 0.789 deg, [0, 0.2984] ; theta=160 as 20

### S9. Closing time and the gap at rest (S047 K2)

At $\xi_g=c_\xi h$ the wall-only closing time $t_c$ of S047 is short (at most hours) except at 193 K and $\alpha_c=10^{-3}$, where it is 1.5 days at $90^\circ$ and 25 days at $160^\circ$. So I use the second option of K2. A gap at rest is never stationary (S047 S3), its gas content decreases monotonically (S047 S1), and only gaps of order $\xi_g$ feel the wall drive. The gas it can hold is therefore an $O(\xi_g)$ film inside the smoothed wall layer, the same order as the S043 smear of $\xi_g/2$. It is not a resolved spurious phase. Thicker gaps are physical and stay, as in the sharp model. This argument is mine.

$$
t_c=\frac{\rho_i\beta_{eff}\,\xi_g^2}{\rho_{vs}d_0(1+\cos\theta)},\qquad\int_{gap}w(1-\phi)\,dy=O(\xi_g)\ \text{and decreasing}
$$

*Uses:* given, S1. *Operation:* evaluate $t_c=\rho_i\beta_{eff}\xi_g^2/(\rho_{vs}d_0(1+\cos\theta))$ at the sample points. *Checked by:* `check_s9` in `scratch/check.py`: S9: 193 K, a=1e-3: 1.309e+05 s (90), 2.171e+06 s (160) ; 193 K, a=1: 2.534e+02, 4.201e+03 s ; 233 K: <= 1.244e+04 s ; 273 K: <= 3.273e+02 s ; S047 case reproduced 1.943e+05 s

### S10. Voxel staircase: contour transfer function

S043 used $1/(1+(k\xi_g)^2)$ for the voxel damping. That is the bulk transfer, but the wall position is the $\psi=1/2$ contour. Solving the Helmholtz mode equation with a displaced step gives a contour shift of $\eta/\sqrt{1+k^2\xi_g^2}$. For a wall at slope $s$, the staircase's fundamental slope amplitude is $2s$ at $k=2\pi s/h_{vox}$. The residual slope error is therefore up to about $h_{vox}/(\pi\xi_g)$, which bounds $\xi_g$ from below unless the mask is anti-aliased. The correction and the slope estimate are mine.

$$
\Delta y_{1/2}=\frac{\eta}{\sqrt{1+k^2\xi_g^2}},\quad\max_s\frac{2s}{\sqrt{1+(2\pi s\xi_g/h_{vox})^2}}\approx\frac{h_{vox}}{\pi\xi_g}\le\epsilon_s
$$

*Uses:* given. *Operation:* solve $(1+\xi_g^2k^2)G-\xi_g^2G''=\delta(y)$, divide $\eta G(0)$ by $\psi'(0)=1/(2\xi_g)$, maximize over $s$. *Checked by:* `check_s10` in `scratch/check.py`: S10: mode residual = 0 ; delta strength = 1 ; contour shift = eta/sqrt(k^2 xi^2 + 1) ; xi/h=1: max slope 0.3144 rad (18.0 deg), h/(pi xi)=0.3183 ; xi/h=2: 0.1587 ; xi/h=4: 0.0795 ; S043 factor 0.0920 vs contour factor 0.3033 at xi=h

### S11. Other coefficients: delta_w, tau_phi, lam_c

$\delta_w$ bounds: Yu finds the error insensitive below $10^{-5}$ and smaller values harder on the time step (c033, c104, c140), so $\delta_w\le10^{-5}$ with value $10^{-6}$ (S043). $\tau_\phi$ and $\lambda_c$ have no freedom: their value rules are S041 R1 and R2 at the chosen $W$, both positive for all $T$ and $\alpha_c$, with no mesh rule. $\tau_\phi$ spans $0.06$ s to $2.6\times10^6$ s at $W=0.165\,\mu$m, so time should not be scaled by it.

$$
\delta_w\le\delta_{max}=10^{-5},\quad\lambda_c=\frac{\sqrt2W}{6d_0},\quad\tau_\phi=\frac{W^2}{\rho_{vs}d_0}\Big[\rho_i\beta_{sub}+a_k(\rho_i-\rho_{vs})\frac{W}{D_v}\Big]
$$

*Uses:* given, S1. *Operation:* evaluate S041 R1 and R2 at $W=0.1652\,\mu$m. *Checked by:* `check_s11` in `scratch/check.py`: S11: tau_phi = 2.574e+06 s (193 K, 1e-4) ... 6.192e-02 s (273 K, 1) ; lam_c = 29.26, 35.32, 41.38 ; claims c033, c140, c104 quote ok

### S12. Value rule and the 4.10 budget

Every bound except the mesh rules and the S7 lower bound is an upper bound, so $W$ and $\xi_g$ sit at their mesh minimums on the finest mesh the budget allows. $\xi_g=c_\xi h$ also minimizes the larger of the two angle trends of S8: their equal-error point is $0.618|\cos\theta|\sqrt{\chi_c\ell_c}\,W$, which lies below $c_\xi h$. With 5 fields and degree-2 splines on 90 x 48 $\mu$m, the budget gives $h=0.1652\,\mu$m.

$$
N_f\Big(\frac{L_x}{h}+2\Big)\Big(\frac{L_y}{h}+2\Big)=N_u\Rightarrow h=0.1652\,\mu\mathrm m,\quad W=c_Wh=0.165\,\mu\mathrm m,\quad\xi_g=c_\xi h=0.118\,\mu\mathrm m
$$

*Uses:* S2, S8, A4. *Operation:* solve $N_f(L_x/h+p)(L_y/h+p)=N_u$ for $h$, then set the mesh rules to equality. *Checked by:* `check_s12` in `scratch/check.py`: S12: h_budget = 0.16518 um ; nodes 546.8 x 292.6 = 160000 ; unknowns 800000 (limit 800000) ; W = h, xi_g = c_xi h = 0.1178 um -> phi width 5.92 spacings, psi width 5.00 spacings

### S13. 4.10 check: conflicts and their size

Evaluating every bound at the value rule shows four conflicts. (1) Coupling at $\alpha_c=10^{-3}$: kinetics-limited surfaces carry $U_i\approx$ 0.004 to 0.008, from 0.11 K per 10 $\mu$m pore, so $\lambda_cU_i$ = 0.17 to 0.23. A 5% target needs $W$ of 35 to 48 nm, 3.4 to 4.7 times below $h$. At $\alpha_c=1$ it is 0.003, with no conflict. (2) Heat or temperature-held-in-gas flux across a 10 $\mu$m gas layer: errors of 11% ($W$) and 8.8% ($\xi_g$); 5% needs $\ell_T\ge22$ and $18\,\mu$m. (3) Contact foot at $20^\circ$ and $160^\circ$: 10% needs $\ell_c\ge5.6\,\mu$m. Under the Yu trend, 2$^\circ$ needs $\ell_c\ge5.8\,\mu$m. (4) A 0/1 mask staircase gives up to about 25$^\circ$ local wall slope, so the mask must be anti-aliased. Curvature ($R_{min}\ge0.83\,\mu$m) and leak ($b_{min}\ge1.4\,\mu$m) pass.

$$
\lambda_cU_i\approx\frac{\sqrt2W}{6d_0}\,\frac{\gamma_T\Delta T_p}{2}\,\frac{\ell_k}{\ell_k+\ell_p}=0.17\text{--}0.23\ (\alpha_c=10^{-3}),\quad\delta_q=0.110,\ 0.088\ (\ell_T=10\,\mu\mathrm m),\quad\ell_{foot}=0.56\,\mu\mathrm m
$$

*Uses:* S3, S4, S5, S6, S8, S10, S12, A5. *Operation:* substitute the value rule and the sample conditions into each bound. *Checked by:* `check_s13` in `scratch/check.py`: S13: R1 W - 0.2 R_min = -0.3348 um ; heat W 0.1098, GT 0.1110, heat xi 0.0884 (ell_T=10 um) ; leak xi - b/11.87 = -0.3035 um ; foot 0.5603 um at 20/160 (ell_c >= 5.60 um), a = 1.318 ; lam_c U_i = 0.234, 0.198, 0.171 (a=1e-3) and 0.002-0.003 (a=1) at 193, 233, 273 K

### S14. Remaining errors for 4.1, 4.2, 4.5, 4.6

These are the errors left at the value rule. 4.1: $(W\chi)^2=1.1\times10^{-3}$ at $R=5\,\mu$m (O(1) coefficient unknown); within a few $\xi_g$ of a grain, a residual wall term up to $d_0/\xi_g\approx0.8$-$1.1\%$ of $\rho_{vs}$; and a $\rho_{vs}$ offset of $0.9$-$1.8\times10^{-3}$ at 1 K per 100 $\mu$m when $T$ is held in the gas. 4.2: $\delta\beta/\beta\le3\times10^{-6}$, plus the coupling error of S13. 4.5: ice in grains at most $0.059\,\mu$m per unit wall area, foot gas $\tfrac12\xi_g^2|\cot\theta|=0.019\,\mu$m$^2$ per unit line, and a gap at rest of $O(\xi_g)$ for up to $t_c$. 4.6: 1.3-1.5$^\circ$ by my estimate or 2.3$^\circ$ by the Yu trend at 5 $\mu$m caps and $20^\circ$/$160^\circ$; $K_{pin}\approx2\times10^{-6}$; plus the staircase of S10 if the mask is 0/1.

$$
d_0\chi=1.9\text{--}2.7\times10^{-4},\ \frac{d_0}{\xi_g}=0.8\text{--}1.1\times10^{-2},\ m_{ig}\le\frac{\xi_g}{2}=0.059\,\mu\mathrm m,\ |\delta\theta|\le1.5^\circ\ \text{or}\ 2.3^\circ
$$

*Uses:* S3, S4, S6, S7, S8, S9, S10, S12. *Operation:* evaluate the S041 to S047 error terms at $W=h$, $\xi_g=c_\xi h$. *Checked by:* `check_s14` in `scratch/check.py`: S14: d0/xi_g = 1.130e-02, 9.360e-03, 7.989e-03 ; d0 chi(5um) = 2.661e-04, 2.205e-04, 1.882e-04 ; (W chi)^2 = 1.09e-03 ; GT offset 1.76e-03, 1.21e-03, 8.81e-04 ; ice in grain <= 0.0589 um ; foot gas 0.0191 um^2 ; K_pin <= 2.1e-06

### S15. Units of every bound

Each entry of the result is checked term by term with pint. Entries 1 to 12 are lengths in m; entries 13 and 14 are dimensionless.

$$
[R_1]=\dots=[R_{12}]=\mathrm m,\qquad[R_{13}]=[R_{14}]=1
$$

*Uses:* S3, S4, S5, S6, S7, S8, S10, S11, S12. *Operation:* pint unit evaluation of each term of the parsed result. *Checked by:* `check_s15` in `scratch/check.py`: S15: R1..R12 [2 terms]: meter ; R13, R14 [2 terms]: dimensionless

### S16. Collected result

The tuple collects the upper bounds on $W$ (S3, S4), its mesh rule (S2), the bounds on $\xi_g$ (S5 to S8, S10), its mesh rule (S2), $\delta_w$ (S11) and the unknown budget (S12). All entries are $\le0$; equality in entries 5, 11 and 14 is the value rule. The check parses the string, confirms that every name is declared and no reserved name is used, and evaluates it at the value rule.

$$
(R_1,\dots,R_{14})\le0,\quad R_5=R_{11}=R_{14}=0\ \text{(value rule)}
$$

*Uses:* S2, S3, S4, S5, S6, S7, S8, S10, S11, S12. *Operation:* collect the inequalities. *Checked by:* `check_result` in `scratch/check.py`: RESULT: undeclared [] ; len 14 ; reserved used [] ; values (ell_T=25um, ell_c=7um, U_imax=1e-3, 20 deg, h_vox=h): -3.35e-07, -3.44e-08, -2.29e-08, -2.08e-08, 0, -4.88e-08, -3.04e-07, -5.09e-08, -5.33e-08, -2.51e-08, 0, 1.39e-06, -9e-06, 0 (only the staircase entry fails)

## Result

$$
\Big(W-\sqrt{\epsilon_\chi}R_{min},\ W-\frac{6\epsilon_\lambda\gamma_{iv}m_w}{\sqrt2\rho_ik_BT_{hi}U_{i,max}},\ W-\frac{\epsilon_q\ell_T}{2J_k(1-k_a/k_i)},\ W-\frac{\epsilon_q\ell_T}{2G_g},\ c_Wh-W,\ \xi_g-\frac{\epsilon_q\ell_T}{2m_{ra}},\ \xi_g-\frac{b_{min}}{x_{leak}},\ \xi_g-\frac{\epsilon_c\ell_c\sin\theta-0.4901W}{|\cos\theta|},\ \frac{0.2235\cos^2\theta W^2\chi_c}{\epsilon_\theta\sin\theta}-\xi_g,\ \xi_g-\frac{\epsilon_\theta\sin\theta\,\ell_c}{C_Y},\ c_\xi h-\xi_g,\ \frac{h_{vox}}{\pi\epsilon_s}-\xi_g,\ \delta_w-\delta_{max},\ N_f\Big(\frac{L_x}{h}+2\Big)\Big(\frac{L_y}{h}+2\Big)-N_u\Big)\le0;\ \text{value rule: equality in the 5th, 11th and 14th entries}
$$

Graded SymPy form:

```
(W - eps_chi**(1/2)*R_min, W - 6*eps_lam*gamma_iv*m_w/(2**(1/2)*rho_i*k_B*T_hi*U_imax), W - eps_q*ell_T/(2*J_k*(1 - k_a/k_i)), W - eps_q*ell_T/(2*G_g), c_W*h_m - W, xi_g - eps_q*ell_T/(2*m_ra), xi_g - b_min/x_leak, xi_g - (eps_c*ell_c*sin_theta - 0.4901291*W)/(cos_theta**2)**(1/2), 0.2235172*cos_theta**2*W**2*chi_c/(eps_th*sin_theta) - xi_g, xi_g - eps_th*sin_theta*ell_c/C_Y, c_xi*h_m - xi_g, h_vox/(3.14159265*eps_s) - xi_g, delta_w - delta_max, N_f*(L_x/h_m + 2)*(L_y/h_m + 2) - N_u)
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Interpolation of $\rho_{vs}$ and $D_v$ at 233 K | $\ln\rho_{vs}$ is taken linear in $1/T$ between the two anchors. The curvature of the true law over 80 K changes $\rho_{vs}$ by about 1-2%, and the bounds depend on it only through $t_c$ and $U_i$. |
| Unknown O(1) coefficients of the $(W\chi)^2$ and $\lambda_cU_i$ errors | S041 gives only the scaling, so the bounds treat the coefficient as 1. The kinetics and curvature tests must measure them. |
| Validity of the kernel model for the angle error at $W/\xi_g\approx1.3$ | S7 bounds the kernel model for all $W/\xi_g$. The kernel model itself is S046's leading-order solvability, so its error at $a\sim1$ is unknown, possibly O(1) relative. The cap test is needed. |
| Calibration of the Yu trend | It rests on one reported value (c126) with an approximate error measure, and it maps Yu's box length onto $\ell_c$. It may be off by a factor of 2 either way. |
| Grain-surface curvature $\kappa_g$ in all wall bounds | Relative corrections are of order $\xi_g\kappa_g$, about 1-2% at $\xi_g=0.118\,\mu$m and grain radii of 5-10 $\mu$m (S043, S046). |
| Spline interpolation of the nodal pore_mask in the staircase estimate | The basis smooths at the cell scale and lowers the slope error somewhat, but not below the $O(h/\xi_g)$ order. The estimate in S10 uses only the fundamental harmonic and is an upper-order estimate. |
| Wall-clock time (30 min) of the 4.10 sample | It cannot be estimated without the solver. The implicit step count is set by the process time scales, and $\tau_\phi$ spans 0.06 s to $2.6\times10^6$ s at the value rule. |
| Limiter coefficient $\epsilon_v$ of S039 | Not in my inputs. It does not enter any recorded bound, since S041 assumes the limiter inactive. |
| Three-dimensional samples | The bounds are dimension-free except the budget entry, which is written for the 2D 4.10 sample; in 3D the budget gives a much coarser $h$. |

## Questions

- {'to': 'foreman', 'text': 'The work order asks me to use S045.Q2 (i)-(iii) as quoted in S046.Q1. The S046 answer in my inputs does not quote them; its Q1 says S045.Q2 was not in its inputs either. I combined every condition recorded in S041-S047 instead. Please pass S045.Q2 if it contains a condition not covered here.'}
- {'to': 'user', 'text': 'Wetting accuracy depends on how pore_mask arrives. A 0/1 mask at the mesh nodes leaves a staircase that the grain smoothing removes only as 1/sqrt(1+(k xi_g)^2) (S043 used 1/(1+(k xi_g)^2), which is too optimistic). That can tilt the local grain wall by up to about h/(pi xi_g), roughly 25 degrees at the chosen xi_g, which would ruin the contact-angle and ice-bridge tests. Fixing it with smoothing alone needs xi_g of about 9h, which breaks the heat and contact bounds. Can pore_mask be supplied with sub-voxel values?', 'options': ['Supply pore_mask as area fractions (anti-aliased) at the nodes', 'Supply a pre-smoothed pore_mask (tanh of signed distance)', 'Keep 0/1 and accept larger angle errors on tilted walls', 'Keep 0/1 but use smooth analytic grains in the wetting tests']}
- {'to': 'user', 'text': 'At alpha_c = 1e-3, the expected conditions put the 90 x 48 um sample outside the thin-interface coupling limit (S041). The interface supersaturation of kinetics-limited surfaces (about 0.004-0.008) times lambda_c (29-41 at the affordable W = 0.165 um) is 0.17-0.23, against about 0.05 for a 5% error. Meeting it needs W of 35-48 nm, which the 800,000-unknown budget cannot reach in 2D. How should this be handled?', 'options': ['Accept a larger kinetics error at low alpha_c in the sample and measure it in the kinetics test', 'Look for literature on phase-field kinetics beyond the linear coupling regime', 'Allow more unknowns or a smaller sample for alpha_c near 1e-3']}
- {'to': 'foreman', 'text': 'Heat-layer and temperature-gradient tests need gas layers of at least about 22 um (W) and 18 um (xi_g) for 5% flux accuracy at h = 0.165 um. These tests are small and may use a finer h; the 4.10 budget applies only to the 90 x 48 um sample. Please make sure the test setup chooses h per test with the same value rule (W = h, xi_g = 0.713 h).'}
- {'to': 'foreman', 'text': 'The contact-angle error has two candidate trends. My S046/S7 estimate scales as W^2/xi_g and is zero at 90 degrees. The Yu 2012 trend grows with xi_g and does not depend on W. A cap test at 20 or 160 degrees settles it: double xi_g at fixed W (mine halves, Yu doubles), then double W at fixed xi_g (mine x4, Yu unchanged). Please schedule it before the bounds are frozen; the value rule xi_g = 0.713 h is chosen to keep the worse of the two smallest.'}
- {'to': 'foreman', 'text': 'Sources: Mesh rules cite yu_chen_thornton_2012-c063, -c139, -c119, -c120, -c121 and yang_2023_b568-c046. The Yu trend cites c118, c071, c122, c126, c034 and c062; delta_w cites c033, c104 and c140. All quote checks pass. The rho_vs and D_v numbers come from S041 outputs, not from the S038 claims, which are not in my inputs. My own parts: the two-surface heat and temperature-offset factors and the ice-held cancellation (S4), the leak root (S5), the concavity bound for the angle error at all W/xi_g (S7), the Yu calibration C_Y (S8), the O(xi_g) gap-at-rest argument (S9), the contour transfer correction and slope estimate (S10), the value rule (S12), and the 4.10 estimates (S13).'}

