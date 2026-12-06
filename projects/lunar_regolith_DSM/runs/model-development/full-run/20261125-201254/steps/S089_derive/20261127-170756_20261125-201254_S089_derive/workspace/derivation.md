# 20261125-201254_S089_derive

Run `20261127-170756_20261125-201254_S089_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Consolidation for the model file. S088's model failed the grader on two groups only; everything else passed. (A) Time derivatives of the storage terms. The functions dm_dt, dC_dt, de_dt and w_dt depend on resolution lengths, but no input derivation names them. Derive each one from S087's definitions of m_t, C_v_t, e_t and of the weight w. Give each as the exact time derivative in terms of the fields and their time derivatives, using these names. State where any clamp (for example in a_g) is inactive, so that the derivative is exact inside the field bounds phi in [0,1] and rho_v >= 0. Confirm that the storage terms written this way keep water mass and thermal energy, latent heat included, exactly conserved (requirement 4.3). (B) Provenance of derived numbers. List every non-simple number the model uses that is not in parameters.json: n_rho, R_ref, c_g, a_k, delta_w, delta_a, eps_v (0.02, per S087.Q2), q_2 to q_8, x_leak, J_k, G_g, m_ra, c_ang, ell_thin, ell_leak and any other. For each, restate in this step its exact value, meaning and admissible range (or error bound), and the step it comes from. Where the number is a closed-form result, give it as an expression in parameters.json values and run conditions, so that the model can write it as a derived quantity. Where it is a numerical choice, give its range and the reason for the value chosen. Do not change any bound, mesh rule or law. Use no reserved names and no bare 'e'. Keep result_expr under 6000 characters.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\phi$ | field phi(x,y,z,t): ice phase field, 1 in ice, 0 in gas (S078) | 1 | 0.5 | introduced |
| $\psi_s$ | field psi_s(x,y,z,t): smoothed pore indicator, solves psi_s - pore_mask - ell_s^2 lap psi_s = 0 (S078) | 1 | 1 | introduced |
| $\rho_v$ | field rho_v(x,y,z,t): vapor density per unit gas volume (S078) | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $T$ | field T(x,y,z,t): temperature (S078) | $\mathrm{K}$ | 200 | introduced |
| $w$ | function w_wt(x,y,z,t): pore weight delta_w + (1-delta_w) S_sh (S087) | 1 | 1 | introduced |
| $S_m'$ | function dS_sh(x,y,z,t): derivative of the sharpened wall indicator, m_sh((2c)^(m_sh-1)+(2-2d)^(m_sh-1)-1) (S087 S9) | 1 | 1 | introduced |
| $a_g$ | function a_g(x,y,z,t): gas factor delta_a + (1-delta_a) Min(Max(1-phi,0),1) (S087) | 1 | 0.5 | introduced |
| $C$ | function C_v(x,y,z,t): volumetric heat capacity c_i rho_i w phi + C_g w (1-phi) + c_r rho_r (1-w) (S087) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1e+06 | introduced |
| $m_t$ | function m_t(x,y,z,t): stored water mass w(rho_i phi + a_g rho_v) (S087) | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $C_t$ | function C_v_t(x,y,z,t): sensible heat C_v (T - T_0) (S087) | $\mathrm{J\,m^{-3}}$ | 1e+03 | introduced |
| $e_t$ | function e_t(x,y,z,t): stored energy C_v_t + L_sub w a_g rho_v (S087) | $\mathrm{J\,m^{-3}}$ | 1e+03 | introduced |
| $\dot w$ | function w_dt(x,y,z,t): exact time derivative of w_wt | $\mathrm{s^{-1}}$ | 0 | introduced |
| $\dot m$ | function dm_dt(x,y,z,t): exact time derivative of m_t, the F_0 storage term of the water equation | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 1e-06 | introduced |
| $\dot C$ | function dC_dt(x,y,z,t): exact time derivative of C_v_t | $\mathrm{J\,m^{-3}\,s^{-1}}$ | 1 | introduced |
| $\dot e$ | function de_dt(x,y,z,t): exact time derivative of e_t, the F_0 storage term of the energy equation | $\mathrm{J\,m^{-3}\,s^{-1}}$ | 1 | introduced |
| $\mathbf F_m$ | flux F_1 of the water equation (S078), zero normal component on a closed boundary | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $\mathbf F_e$ | flux F_1 of the energy equation (S078), zero normal component on a closed boundary | $\mathrm{W\,m^{-2}}$ | 1 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density m_w P_vs(T)/(k_B T), P_vs from parameters.json user_selected_laws | $\mathrm{kg\,m^{-3}}$ | 6.15e-07 | introduced |
| $D_v(T)$ | vapor diffusivity D_wa0 (T/T_wa0)^n_wa (parameters.json user_selected_laws) | $\mathrm{m^{2}\,s^{-1}}$ | 1.16e-05 | introduced |
| $\delta_w$ | storage-weight floor, 1e-6 (S043/S048 S11, S087 S6) | 1 | 1e-06 | introduced |
| $\delta_a$ | gas-factor floor and projector regularization, 1e-5 (S071/S078, S087 S7) | 1 | 1e-05 | introduced |
| $\rho_i$ | ice density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $c_i$ | ice specific heat (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 1.96e+03 | introduced |
| $c_r$ | grain specific heat (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 840 | introduced |
| $\rho_r$ | grain density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 2.9e+03 | introduced |
| $C_g$ | volumetric heat capacity of pore air at T_0, p_atm M_a c_a/(N_A k_B T_0) (S038/S050; closed form this step) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.91e+03 | introduced |
| $L_{sub}$ | latent heat of sublimation (parameters.json) | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $T_0$ | run temperature and energy reference (S050) | $\mathrm{K}$ | 200 | introduced |
| $n_\rho$ | inverse fraction of the Gibbs-Thomson shift that sets the vapor accuracy target (S071 S9, S087 S4) | 1 | 100 | introduced |
| $R_{ref}$ | largest ice radius whose Gibbs-Thomson shift is resolved, L_y/2 (S071 S9, S087 S4) | $\mathrm{m}$ | 2.4e-05 | introduced |
| $L_x$ | sample length in x, 90 um (requirement 4.10) | $\mathrm{m}$ | 9e-05 | introduced |
| $L_y$ | sample length in y, 48 um (requirement 4.10) | $\mathrm{m}$ | 4.8e-05 | introduced |
| $\epsilon_\rho$ | relative vapor-density accuracy target d_0(T_0)/(n_rho R_ref) (S071 S9) | 1 | 5.5e-07 | introduced |
| $\gamma_{iv}$ | ice-vapor surface energy (parameters.json) | $\mathrm{J\,m^{-2}}$ | 0.109 | introduced |
| $m_w$ | mass of a water molecule (parameters.json) | $\mathrm{kg}$ | 2.99e-26 | introduced |
| $k_B$ | Boltzmann constant (parameters.json) | $\mathrm{J\,K^{-1}}$ | 1.38e-23 | introduced |
| $N_A$ | Avogadro constant (parameters.json) | $\mathrm{mol^{-1}}$ | 6.02e+23 | introduced |
| $p$ | pore gas pressure, 101325 Pa (parameters.json conditions) | $\mathrm{Pa}$ | 1.01e+05 | introduced |
| $M_a$ | molar mass of dry air (parameters.json) | $\mathrm{kg\,mol^{-1}}$ | 0.029 | introduced |
| $c_a$ | specific heat of pore air (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 1.04e+03 | introduced |
| $k_i$ | ice conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 2.29 | introduced |
| $k_a$ | air conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 0.02 | introduced |
| $c_g$ | coefficient of g'(phi) = c_g phi^2 (1-phi)^2, 1/int_0^1 p^2(1-p)^2 dp (S087 S2) | 1 | 30 | introduced |
| $\hat F$ | gas-side extrapolation integral of S041, ln2/sqrt2 | 1 | 0.49 | introduced |
| $\hat K$ | solvability integral of S041 (quadrature, S087 S1) | 1 | -0.0638 | introduced |
| $a_k$ | S041 thin-interface kinetic constant F_hat - K_hat | 1 | 0.554 | introduced |
| $a_e$ | kinetic constant with projector shift a_k - (pi/4) delta_a (S078 S6) | 1 | 0.554 | introduced |
| $\ln_t$ | log factor ln(sqrt2 delta_a^(-3/2)) of the ice-tail shortening (S078) | 1 | 17.6 | introduced |
| $c_t$ | slab shortening by conducting ice tails sqrt2 W ln_t (S078) | $\mathrm{m}$ | 3.74e-06 | introduced |
| $W$ | ice-gas interface width (numerical length), = h (S087 S8) | $\mathrm{m}$ | 1.5e-07 | introduced |
| $\ell_{k,max}$ | largest kinetic length D_v beta_sub at T_hi and alpha_c = 1e-4 | $\mathrm{m}$ | 0.00154 | introduced |
| $\ell_{k,min}$ | smallest kinetic length D_v beta_sub at T_lo and alpha_c = 1 | $\mathrm{m}$ | 9.77e-08 | introduced |
| $T_{lo}$ | lowest temperature of the brief, 193.15 K | $\mathrm{K}$ | 193 | introduced |
| $T_{hi}$ | highest temperature of the brief, 273.15 K | $\mathrm{K}$ | 273 | introduced |
| $\epsilon_v$ | growth-limiter threshold of S039, 0.02 per S087.Q2 | 1 | 0.02 | introduced |
| $Q(s_{cap})$ | value of the Q fit at the tilt clip, 1.2660 (S087 S3); factor in e_neg (S078 S11) | 1 | 1.27 | introduced |
| $s_{cap}$ | tilt clip and range of the Q fit, 0.5 (S049 S5) | 1 | 0.5 | introduced |
| $q_2$ | s^2 coefficient of the Q fit (S049 S5) | 1 | 1.96 | introduced |
| $q_4$ | s^4 coefficient of the Q fit (S049 S5) | 1 | -7.6 | introduced |
| $q_6$ | s^6 coefficient of the Q fit (S049 S5) | 1 | 24.8 | introduced |
| $q_8$ | s^8 coefficient of the Q fit (S049 S5) | 1 | -34.8 | introduced |
| $e_Q$ | relative residual bound of the Q fit on \|s\| <= 0.5 (S087 S3) | 1 | 0.00038 | introduced |
| $m$ | sharpening exponent ell_s/xi_g (S087 S8) | 1 | 4.08 | introduced |
| $B_m$ | integral of sech^m over the real line, sqrt(pi) Gamma(m/2)/Gamma((m+1)/2), at m = m_sh (S049) | 1 | 1.32 | introduced |
| $x_{leak}$ | root of (x/m) 2^(m-1) exp(-x/2)/B_m = eps_leak (S049 S9 leak law) | 1 | 15.6 | introduced |
| $\ell_{leak}$ | thinnest grain that leaks at most eps_leak, x_leak xi_g (S048 S5/S049 S9); my reading of the name | $\mathrm{m}$ | 2.34e-06 | introduced |
| $\ell_{thin}$ | thin-feature threshold b_th(ell_s, delta_g): root of b/2 - ell_s arccosh(exp(b/(2 ell_s))/2) = delta_g (S049 S8); my reading of the name | $\mathrm{m}$ | 1.4e-06 | introduced |
| $J_k$ | ice-air jump coefficient ln(k_i/k_a)/sqrt2 (S042 R3) | 1 | 3.35 | introduced |
| $G_g$ | gas-gradient coefficient of the Gibbs-Thomson temperature offset (S042 R6, quoted value) | 1 | 3.36 | introduced |
| $m_{ra}$ | grain-air interface-resistance coefficient -k_a M_ra/xi_g (S043, quoted value) | 1 | 3.75 | introduced |
| $c_{ang}$ | angle-error coefficient in \|ell_ex\| <= c_ang a^2 xi_g (S048 S7 quadrature bound); my reading of the name | 1 | 0.224 | introduced |
| $C_Y$ | Yu-trend angle-error coefficient, calibrated from claim yu_chen_thornton_2012-c126 (S048 S8) | 1 | 0.585 | introduced |
| $c_{AA}$ | factor of the area-fraction tilt bound ell_s >= c_AA h, interpolated from S049 S6 (S087 S15) | 1 | 0.747 | introduced |
| $h$ | mesh spacing L_x/600 (S085 option b, S087 S8) | $\mathrm{m}$ | 1.5e-07 | introduced |
| $\xi_g$ | width of the sharpened wall indicator, = h (S087 S8) | $\mathrm{m}$ | 1.5e-07 | introduced |
| $\delta_g$ | allowed wall shift from smoothing, h/2 (S049 A5) | $\mathrm{m}$ | 7.5e-08 | introduced |
| $\kappa_{g,max}$ | largest grain-surface curvature 1/(2.5 um) (S049 A5) | $\mathrm{m^{-1}}$ | 4e+05 | introduced |
| $\ell_s$ | smoothing length of psi_s, sqrt(2 delta_g/kappa_gmax) (S049 value rule) | $\mathrm{m}$ | 6.12e-07 | introduced |
| $\epsilon_{mach}$ | double-precision machine epsilon 2^-52 | 1 | 2.22e-16 | introduced |
| $\epsilon_{leak}$ | allowed leak conductance ratio, 0.01 (S048/S071) | 1 | 0.01 | introduced |
| $\epsilon_\chi$ | allowed (W chi)^2, 0.04 (S048) | 1 | 0.04 | introduced |
| $\ell_p$ | ice thickness a leak crosses, 10 um (S048 A5) | $\mathrm{m}$ | 1e-05 | introduced |
| $b_{min}$ | thinnest grain, neck or pore throat, 5 um (S048) | $\mathrm{m}$ | 5e-06 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from 193.15 to 273.15 K with differences of order 1 K; $\alpha_c\in[10^{-4},1]$; closed or periodic boundaries for the conservation statement.
- **A2.** A2: The S087 definitions of $m_t$, $C_t$, $e_t$, $w$, $a_g$, $S_m$, $S_m'$ and $C$ are the model's, and $C_g$ is constant in time (evaluated at $T_0$).
- **A3.** A3: Tolerances and test lengths of S048/S049/S087 are unchanged; $\epsilon_v=0.02$ per S087.Q2.

## Derivation

### S1. Time derivative of the pore weight

The weight is $w=\delta_w+(1-\delta_w)S_m(\psi_s)$. $S_m$ has continuous first derivatives for $m\ge1$ ($m=4.08$): its slope is 0 at $\psi_s=0$ and at $\psi_s=1$, and $m$ from both sides at $\tfrac12$. So the chain rule holds for every $\psi_s$, clamped or not. Outside $[0,1]$, $S_m$ is constant and $S_m'=0$.

$$
\dot w=\partial_t w=(1-\delta_w)\,S_m'(\psi_s)\,\partial_t\psi_s
$$

*Uses:* given. *Operation:* chain rule on $w(\psi_s)$. *Checked by:* `check_s1` in `scratch/check.py`: S1: branch residuals 0 0 ; dS at 0, 1/2-, 1/2+, 1: [0.0, 4.0825, 4.0825, 0.0] ; w_dt residual 0 0

### S2. The a_g clamp is inactive inside the bounds

For $\phi\in[0,1]$ we have $1-\phi\in[0,1]$, so the Min/Max in $a_g$ returns its argument and $a_g=\delta_a+(1-\delta_a)(1-\phi)$. At $\phi=0$ or $1$, a field that stays inside its bounds has an extremum in time, so $\partial_t\phi=0$ there and both one-sided derivatives agree. The rule $\rho_v\ge0$ needs nothing, because no storage term clamps $\rho_v$.

$$
\partial_t a_g=-(1-\delta_a)\,\partial_t\phi\quad\text{for }\phi\in[0,1]
$$

*Uses:* given. *Operation:* drop the inactive clamp; differentiate in $t$. *Checked by:* `check_s2` in `scratch/check.py`: S2: max |a_g clamped - unclamped| on [0,1] = 1.1e-16 ; d a_g/dt = (delta_a - 1)*Derivative(phi(x, y, z, t), t)

### S3. dm_dt

I differentiate $m_t=w(\rho_i\phi+a_g\rho_v)$ with the product rule. Then I substitute S1 for $\partial_t w$ and S2 for $\partial_t a_g$. The result is exact inside the field bounds.

$$
\dot m=\dot w(\rho_i\phi+a_g\rho_v)+w\big[(\rho_i-(1-\delta_a)\rho_v)\partial_t\phi+a_g\partial_t\rho_v\big]
$$

*Uses:* S1, S2. *Operation:* product rule; substitution of S1 and S2. *Checked by:* `check_s3` in `scratch/check.py`: S3: dm_dt - d(m_t)/dt, branch lo : 0 ; branch hi : 0

### S4. dC_dt

I differentiate $C_t=C(T-T_0)$, where $C=c_i\rho_iw\phi+C_gw(1-\phi)+c_r\rho_r(1-w)$. $C_g$ is a constant evaluated at $T_0$, so $\partial_tC$ comes only from $w$ and $\phi$.

$$
\dot C=C\,\partial_tT+(T-T_0)\big[\dot w(c_i\rho_i\phi+C_g(1-\phi)-c_r\rho_r)+w(c_i\rho_i-C_g)\partial_t\phi\big]
$$

*Uses:* S1. *Operation:* product rule; differentiate $C(w,\phi)$. *Checked by:* `check_s4` in `scratch/check.py`: S4: dC_dt - d(C_t)/dt, branch lo : 0 ; branch hi : 0

### S5. de_dt

I differentiate $e_t=C_t+L_{sub}wa_g\rho_v$, using S4 for the first term and the product rule with S1 and S2 for the latent term.

$$
\dot e=\dot C+L_{sub}\big[\dot w\,a_g\rho_v+w\big(a_g\partial_t\rho_v-(1-\delta_a)\rho_v\partial_t\phi\big)\big]
$$

*Uses:* S1, S2, S4. *Operation:* product rule; substitution of S1, S2 and S4. *Checked by:* `check_s5` in `scratch/check.py`: S5: de_dt - d(e_t)/dt, branch lo : 0 ; branch hi : 0

### S6. Check against the clamped S087 forms

S3 to S5 were checked with the unclamped branches. Here I compare them with a central difference in time of the clamped S087 definitions, written with Min/Max. I use 400 random states with $\phi\in[0,1]$ and $\psi_s$ ranging from $-0.2$ to $1.8$, so the $S_m$ clamps are active in some of them.

$$
\max\frac{|\Delta_t m_t-\dot m|}{|\dot m|}\le9\times10^{-8},\ \ \max\frac{|\Delta_t e_t-\dot e|}{|\dot e|}\le2\times10^{-7}
$$

*Uses:* S3, S4, S5. *Operation:* numerical finite difference of $m_t$, $C_t$, $e_t$. *Checked by:* `check_s6` in `scratch/check.py`: S6: max relative |FD - formula| over 400 random in-bound states (psi_s in [-0.2,1.8]): dm 8.8e-08, de 1.6e-07, dC 1.4e-07

### S7. Exact conservation of water and energy

The equations are $\dot m-\nabla\cdot(-\mathbf F_m)=0$ and $\dot e-\nabla\cdot(-\mathbf F_e)=0$. By S3 and S5 the storage terms are exact time derivatives of $m_t$ and $e_t$, so integrating over a closed or periodic domain gives zero change. Total water includes the ice, the vapor and the $\delta_a$ vapor in ice. Total energy includes the latent heat $L_{sub}wa_g\rho_v$ and the sensible change $(T-T_0)\partial_tC$ from phase change. $\psi_s$ has no time derivative in its equation, so $\dot w=0$ in the continuous model; it is kept for exactness.

$$
\frac{d}{dt}\int_\Omega m_t\,dV=\int_\Omega\dot m\,dV=-\oint_{\partial\Omega}\mathbf F_m\cdot\mathbf n\,dA=0,\qquad\frac{d}{dt}\int_\Omega e_t\,dV=-\oint_{\partial\Omega}\mathbf F_e\cdot\mathbf n\,dA=0
$$

*Uses:* S3, S5, A1. *Operation:* integrate over $\Omega$; divergence theorem with $\mathbf F\cdot\mathbf n=0$. *Checked by:* `check_s7` in `scratch/check.py`: S7: int dm_dt dx = -1.095266e+01 ; d/dt int m_t dx (FD) = -1.095266e+01 ; int de_dt dx = 2.677927e+04 ; d/dt int e_t dx (FD) = 2.677927e+04

### S8. Units of the storage terms

Every term of $\dot m$ must be in kg m$^{-3}$ s$^{-1}$, and every term of $\dot C$ and $\dot e$ in J m$^{-3}$ s$^{-1}$. I check each term with pint.

$$
[\dot w]=\mathrm s^{-1},\ [\dot m]=\mathrm{kg\,m^{-3}s^{-1}},\ [\dot C]=[\dot e]=\mathrm{J\,m^{-3}s^{-1}}
$$

*Uses:* S3, S4, S5. *Operation:* pint evaluation of each term. *Checked by:* `check_units` in `scratch/check.py`: UNITS: w_dt 1 / second ; dm_dt {'kilogram / meter ** 3 / second'} ; dC_dt {'kilogram / meter / second ** 3'} ; de_dt {'kilogram / meter / second ** 3'} ; C_g J m^-3 K^-1 ; ell_k meter ; eps_rho dimensionless

### S9. n_rho, R_ref and eps_rho

$\epsilon_\rho$ is the target from S071 S9: 1% of the Gibbs-Thomson shift of the largest resolved radius, where the 1% is $1/n_\rho$. $R_{ref}=L_y/2$ (S087 A4) depends on the run. $n_\rho$ is a numerical choice: at least 100 for 1% accuracy, and at most the round-off cap of S087 S4. 100 is the loosest admissible value.

$$
\epsilon_\rho=\frac{\gamma_{iv}m_w}{n_\rho\rho_ik_BT_0R_{ref}},\ R_{ref}=\frac{L_y}{2},\ 100\le n_\rho\le\frac{d_0(T_{lo})\rho_{vs}(T_{lo})}{R_{ref}\epsilon_{mach}\rho_i}=167.2
$$

*Uses:* given, A1. *Operation:* restate S087 S4 with $d_0$ written in parameters.json values. *Checked by:* `check_b1` in `scratch/check.py`: B1: R_ref = 24.000 um ; eps_rho(T_lo) = 5.5438e-07, eps_rho(T_hi) = 3.9202e-07 ; n_rho range [100, 167.17] ; rho_vs(T_lo) = 6.1531e-07

### S10. c_g, a_k and a_e

$c_g$ makes $g$ rise by exactly 1 from gas to ice (S087 S2), so it is exact. $\hat F=\ln2/\sqrt2$ is closed form. $\hat K$ is a quadrature over the equilibrium profile, with an error below $10^{-7}$. $a_e$ adds the projector shift of S078 S6.

$$
c_g=\Big(\int_0^1p^2(1-p)^2dp\Big)^{-1}=30,\ a_k=\hat F-\hat K=0.4901291+0.0637712,\ a_e=a_k-\tfrac\pi4\delta_a
$$

*Uses:* given. *Operation:* quadrature of the S041 integrals; restate S087 S1-S2. *Checked by:* `check_b2` in `scratch/check.py`: B2: c_g = 30 ; F_hat = 0.4901291 (ln2/sqrt2 = 0.4901291) ; K_hat = -0.0637712 ; a_k = 0.5539003 ; a_e = 0.5538925

### S11. Interface coefficients J_k, G_g, m_ra

$J_k$ has the closed form $\ln(k_i/k_a)/\sqrt2$. I confirm it as the excess resistance of the diffuse ice-air interface. $G_g$ (S042 R6) and $m_{ra}$ (S043) appear in my inputs only as numbers, so I restate them as quoted. My attempt to rebuild $G_g$ from a guessed definition did not reproduce it (see questions).

$$
J_k=\frac{\ln(k_i/k_a)}{\sqrt2}=3.352093,\quad G_g=3.361208\ (\text{S042}),\quad m_{ra}=3.7532\ (\text{S043})
$$

*Uses:* given. *Operation:* quadrature of $\int(1/k(\Phi_0)-1/k_{sharp})d\eta$. *Checked by:* `check_b3` in `scratch/check.py`: B3: J_k = ln(k_i/k_a)/sqrt2 = 3.352093 ; diffuse excess resistance / (1/k_i - 1/k_a) = 3.352093 ; exploratory reconstruction of G_g - J_k (my guessed definition, not S042): 3.331852 vs 0.009115 -> not reproduced

### S12. x_leak, ell_leak and ell_thin

$x_{leak}$ is the root of the leak law of S049 S9 at $m=\ell_s/\xi_g$. The law decreases for $x>2$, so the root is unique. $\ell_{thin}$ is the thin-feature threshold of S049 S8. I rewrite its arccosh equation as $\cosh((b/2-\delta_g)/\ell_s)=e^{b/2\ell_s}/2$, using only allowed operations. Both are closed-form implicit relations in derived quantities.

$$
\frac{x_{leak}}{m}\frac{2^{m-1}e^{-x_{leak}/2}}{B_m}=\epsilon_{leak}\Rightarrow x_{leak}=15.614,\ \ell_{leak}=x_{leak}\xi_g=2.342\,\mu\mathrm m,\ \ell_{thin}=1.398\,\mu\mathrm m
$$

*Uses:* given. *Operation:* root finding of the S049 laws. *Checked by:* `check_b4` in `scratch/check.py`: B4: m_sh = 4.0825 ; B_m = 1.31818 ; x_leak = 15.6140 ; ell_leak = 2.3421 um ; check m=5.457 -> 17.4859 ; ell_thin = b_th = 1.3980 um (exp form) ; 1.3980 um (arccosh form)

### S13. delta_a, delta_w and their ranges

Both floors are numerical choices. $\delta_a=10^{-5}$ lies between the round-off bound and the smaller of the leak bound (S078 S9) and the wetting-floor bound (S087 S10). $\delta_w=10^{-6}$ lies between the round-off bound and Yu's insensitivity limit $10^{-5}$. $\ln_t$, $c_t$ and the kinetic lengths are closed forms.

$$
\frac{\epsilon_{mach}\rho_i}{\rho_{vs}(T_{lo})}=3.3\times10^{-7}\le\delta_a\le\min(2.03,6.25)\times10^{-5},\ \ 2.2\times10^{-11}\le\delta_w\le10^{-5},\ \ln_t=\ln(\sqrt2\delta_a^{-3/2})
$$

*Uses:* given, A1. *Operation:* evaluate the S087 S6-S7 bounds. *Checked by:* `check_b5` in `scratch/check.py`: B5: ln_t = 17.6160 ; c_t = 3.7369 um ; ell_kmax = 1.5376e-03 m ; ell_kmin = 9.7653e-08 m ; delta_a in [3.316e-07, min(2.030e-05, 6.250e-05)] ; delta_w in [2.22e-11, 1e-5]

### S14. eps_v = 0.02 and the Q fit

Per S087.Q2, $\epsilon_v=0.02$. It must exceed $\epsilon_\rho$, stay below the growing-surface limit, and be at least $Q(s_{cap})d_0(T_{lo})/\ell_{k,min}=0.0173$, so that the undershoot $e_{neg}\le\epsilon_\rho$. 0.02 is the next round value above that. The $q$ coefficients are least-squares fit values (S049 S5) with error bound $e_Q$.

$$
\frac{Q(s_{cap})d_0(T_{lo})}{\ell_{k,min}}=0.0173\le\epsilon_v=0.02<1-\frac{\sqrt{\epsilon_\chi}d_0(T_{lo})}{W}=0.998,\ e_{neg}=4.8\times10^{-7}<\epsilon_\rho
$$

*Uses:* S9, S13, given. *Operation:* evaluate S078 S11 with $\epsilon_v=0.02$. *Checked by:* `check_b6` in `scratch/check.py`: B6: Q(s_cap) = 1.2660 ; eps_v lower = 0.01725 ; upper = 0.99823 ; eps_rho = 5.544e-07 ; at eps_v = 0.02: e_lim = 2.772e-05 ; e_neg = 4.781e-07

### S15. C_g and the remaining numbers

$C_g$ is the ideal-gas air density times $c_a$ at $T_0$, so the model should write it as this formula rather than as 1908, which holds only at 193.15 K. The mesh numbers come from the S087 S8 value rule. $c_{ang}$, $C_Y$ and $c_{AA}$ are coefficients restated from S048 S7, S048 S8 and S087 S15.

$$
C_g=\frac{pM_ac_a}{N_Ak_BT_0},\ h=\frac{L_x}{600},\ W=\xi_g=h,\ \delta_g=\frac h2,\ \ell_s=\sqrt{\frac{2\delta_g}{\kappa_{g,max}}}
$$

*Uses:* given. *Operation:* ideal gas law; restate S087 S8. *Checked by:* `check_b7` in `scratch/check.py`: B7: C_g(193.15) = 1907.9 ; C_g(200) = 1842.5 ; C_g(273.15) = 1349.1 J m^-3 K^-1 ; h = 0.1500 um ; ell_s = 0.6124 um ; m_sh = 4.0825

### S16. Collected result

Entries 1-8 are part A: the four derivatives and their identities with the S087 storage arguments. Entries 9-52 are part B values and closed forms ($=0$). Entries 53-63 are the admissible ranges ($\le0$). None of these bounds, mesh rules or laws differs from S087.

$$
(R_1,\dots,R_{52})=0,\qquad(R_{53},\dots,R_{63})\le0
$$

*Uses:* S1, S3, S4, S5, S9, S10, S11, S12, S13, S14, S15. *Operation:* collect the relations. *Checked by:* none (Collection step. scratch/result.py parsed the tuple: 63 entries, 2657 characters, no bare e, all names declared.)

## Result

$$
\begin{aligned}&(A):\ \dot w=(1-\delta_w)S_m'\partial_t\psi_s,\quad \dot m=\dot w(\rho_i\phi+a_g\rho_v)+w\big[(\rho_i-(1-\delta_a)\rho_v)\partial_t\phi+a_g\partial_t\rho_v\big],\\&\dot C=C\,\partial_tT+(T-T_0)\big[\dot w(c_i\rho_i\phi+C_g(1-\phi)-c_r\rho_r)+w(c_i\rho_i-C_g)\partial_t\phi\big],\quad \dot e=\dot C+L_{sub}\big[\dot wa_g\rho_v+w(a_g\partial_t\rho_v-(1-\delta_a)\rho_v\partial_t\phi)\big];\\&(B):\ n_\rho=100\in[100,167.2],\ R_{ref}=\tfrac{L_y}{2},\ \epsilon_\rho=\tfrac{d_0(T_0)}{n_\rho R_{ref}},\ c_g=30,\ a_k=\hat F-\hat K,\ \delta_w=10^{-6},\ \delta_a=10^{-5},\ \epsilon_v=\tfrac1{50}\ge\tfrac{Q(s_{cap})d_0(T_{lo})}{\ell_{k,min}},\ J_k=\tfrac{\ln(k_i/k_a)}{\sqrt2},\ C_g=\tfrac{pM_ac_a}{N_Ak_BT_0},\dots;\ \text{entries }1\text{-}52=0,\ 53\text{-}63\le0\end{aligned}
$$

Graded SymPy form:

```
(w_dt(x, y, z, t) - (1 - delta_w)*dS_sh(x, y, z, t)*Derivative(psi_s(x, y, z, t), t), dm_dt(x, y, z, t) - (w_dt(x, y, z, t)*(rho_i*phi(x, y, z, t) + a_g(x, y, z, t)*rho_v(x, y, z, t)) + w_wt(x, y, z, t)*((rho_i - (1 - delta_a)*rho_v(x, y, z, t))*Derivative(phi(x, y, z, t), t) + a_g(x, y, z, t)*Derivative(rho_v(x, y, z, t), t))), dC_dt(x, y, z, t) - (C_v(x, y, z, t)*Derivative(T(x, y, z, t), t) + (T(x, y, z, t) - T_0)*(w_dt(x, y, z, t)*(c_i*rho_i*phi(x, y, z, t) + C_g*(1 - phi(x, y, z, t)) - c_r*rho_r) + w_wt(x, y, z, t)*(c_i*rho_i - C_g)*Derivative(phi(x, y, z, t), t))), de_dt(x, y, z, t) - (dC_dt(x, y, z, t) + L_sub*(w_dt(x, y, z, t)*a_g(x, y, z, t)*rho_v(x, y, z, t) + w_wt(x, y, z, t)*(a_g(x, y, z, t)*Derivative(rho_v(x, y, z, t), t) - (1 - delta_a)*rho_v(x, y, z, t)*Derivative(phi(x, y, z, t), t)))), w_dt(x, y, z, t) - Derivative(w_wt(x, y, z, t), t), dm_dt(x, y, z, t) - Derivative(m_t(x, y, z, t), t), dC_dt(x, y, z, t) - Derivative(C_v_t(x, y, z, t), t), de_dt(x, y, z, t) - Derivative(e_t(x, y, z, t), t), n_rho - 100, R_ref - L_y/2, eps_rho - gamma_iv*m_w/(n_rho*rho_i*k_B*T_0*R_ref), c_g - 30, F_hat - 0.4901291, K_hat + 0.0637712, a_k - (F_hat - K_hat), a_e - (a_k - 0.7853982*delta_a), delta_w - 1/10**6, delta_a - 1/10**5, 2.718281828459045**ln_t - 2**(1/2)/delta_a**(3/2), c_t - 2**(1/2)*W*ln_t, ell_kmax - 10**4*D_v(T_hi)*(2*3.141592653589793*m_w/(k_B*T_hi))**(1/2), ell_kmin - D_v(T_lo)*(2*3.141592653589793*m_w/(k_B*T_lo))**(1/2), eps_v - 1/50, Q_cap - (1 + q_2*s_cap**2 + q_4*s_cap**4 + q_6*s_cap**6 + q_8*s_cap**8), s_cap - 1/2, q_2 - 1.9582, q_4 + 7.5986, q_6 - 24.7965, q_8 + 34.8477, e_Q - 0.00038, m_sh - ell_s/xi_g, B_m - 1.31818, x_leak*2**(m_sh - 1)*2.718281828459045**(-x_leak/2)/(m_sh*B_m) - eps_leak, ell_leak - x_leak*xi_g, 2.718281828459045**((ell_thin/2 - delta_g)/ell_s) + 2.718281828459045**((delta_g - ell_thin/2)/ell_s) - 2.718281828459045**(ell_thin/(2*ell_s)), 2.718281828459045**(2**(1/2)*J_k) - k_i/k_a, G_g - 3.361208, m_ra - 3.7532, c_ang - 0.2235172, C_Y - 0.5848, c_AA - 0.7471, C_g - p_atm*M_a*c_a/(N_A*k_B*T_0), h_m - L_x/600, W - h_m, xi_g - h_m, delta_g - h_m/2, kappa_gmax - 400000, ell_s - (2*delta_g/kappa_gmax)**(1/2), eps_mach - 2**(-52), eps_leak - 1/100, eps_chi - 1/25, 100 - n_rho, n_rho - gamma_iv*m_w*rho_vs(T_lo)/(rho_i**2*k_B*T_lo*R_ref*eps_mach), eps_mach/delta_a - delta_w, delta_w - 1/10**5, eps_mach*rho_i/rho_vs(T_lo) - delta_a, delta_a - eps_leak*(ell_p - c_t)/(ell_p + 2*ell_kmax), delta_a - W/(n_rho*R_ref), eps_rho - eps_v, eps_v - 1 + eps_chi**(1/2)*gamma_iv*m_w/(rho_i*k_B*T_lo*W), Q_cap*gamma_iv*m_w/(rho_i*k_B*T_lo*ell_kmin) - eps_v, ell_thin - b_min, xi_g - b_min/x_leak)
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Discrete (backward Euler) conservation of the chain-rule storage terms | The continuous equations conserve exactly (requirement 4.3). Per time step, the chain-rule form differs from $\Delta m_t$ by products of increments: $(1-\delta_a)w\Delta\phi\Delta\rho_v$, relative size $\le\Delta\rho_v/\rho_i\sim10^{-9}$, and in energy $w(c_i\rho_i-C_g)\Delta T\Delta\phi$, relative to the latent term $\approx c_i\Delta T/L_{sub}=7\times10^{-4}\,(\Delta T/1\,\mathrm K)$ per step, with $\Delta T\ll1$ K per step. |
| Temperature dependence of $C_g$ within a run | Kept constant at $T_0$ by the law of S050. A 1 K change alters air density by $1/T_0\approx0.5\%$, on a term that is $\le2\times10^{-3}$ of $C$: about $10^{-5}$ of $C$. |
| $\partial_t\psi_s$ in $\dot w$ | Kept in the result. It is exactly 0 in the continuous model because the $\psi_s$ equation has no time derivative and pore_mask is fixed. |
| Vapor stored in ice through $\delta_a$ | Kept in $m_t$ and $e_t$; it is $\le5\times10^{-11}$ of the ice mass at 273 K (S087). |

## Questions

- {'to': 'foreman', 'text': "The names c_ang, ell_thin and ell_leak do not appear in any of my inputs (S048, S049, S071, S078, S085, S087), and I could not see S088's model file. I read them as: c_ang = 0.2235172 (the angle-error coefficient of S048 S7), ell_thin = b_th(ell_s, delta_g) = 1.398 um (the thin-feature threshold of S049 S8), and ell_leak = x_leak xi_g = 2.342 um (the leak length of S048 S5/S049 S9). Please confirm these match S088's use."}
- {'to': 'foreman', 'text': 'G_g = 3.361208 (S042 R6) and m_ra = 3.7532 (S043) appear in my inputs only as quoted values with no defining integral, so I could not give closed forms or error bounds. A reconstruction from a guessed definition did not reproduce G_g - J_k = 0.009115. Should S042 and S043 be passed to a step that restates their defining quadratures?'}
- {'to': 'foreman', 'text': 'C_g = 1908 J m^-3 K^-1 holds only at T_0 = 193.15 K. The closed form p M_a c_a/(N_A k_B T_0) gives 1349 at 273.15 K. The model should write C_g as this derived quantity of the run temperature, not as the number. Please confirm.'}

