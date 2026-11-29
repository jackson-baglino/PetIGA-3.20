# 20261125-201254_S071_derive

Run `20261126-162448_20261125-201254_S071_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Retry of S070 with one change: S070 failed only in parsing, because the name 'e' was never declared. Declare every name you use; do not use a bare 'e'. Give each step its own small, fast check that reruns alone. Build on S050. Route: (1) delta_a = 1e-5 for all alpha_c and T. It floors the clamped gas factor in vapor storage, vapor flux and latent-energy storage, keeping divergence form. (2) Upper bound from leakage through ice of ell_p = 10 um, with its ell_p scaling; lower bound from round-off. (3) eps_rho is 1% of d_0/R, R = 24 um. Relax it only where the gas factor is below f_th = (eps_chi/15)^(1/3); give the rho_v error there. (4) Mass defect per step under backward Euler with new-time coefficients (state it). Declare tau_m as a derived parameter; do not scale equations. (5) Output contract on S050 S12, f_ice0 per total volume. The initial-ice loss is a known limit with its bound and xi_g scaling. Give the exact inverse and each field's value in grains. Product form of S_m. (6) Max, Min, Abs come from the grader: do not declare them. Answers: Q1, option (b): keep tau_m = Max(tau_acc, tau_ro); declare the looser bound past dt_ro as a known limit with its size. Q2: f_s is confirmed as derived from the initial state; give a conservative fallback. Q3: assume chain-rule storage; P_def stays in the bound. Q4: eps_chi reuse and R = 24 um confirmed. Cite only murphy_2005_322a-c001 and massman_1998_f7c2-c001, -c007.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\phi$ | field phi(x,y,z,t): ice phase field, 1 in ice, 0 in gas (S050); 0 inside grains | 1 | 0.5 | introduced |
| $\phi_t$ | field phi_t(x,y,z,t): auxiliary field equal to the time derivative of phi (S050) | $\mathrm{s^{-1}}$ | 1e-05 | introduced |
| $\rho_v$ | field rho_v(x,y,z,t): vapor density per unit gas volume (S050); frozen at its initial value inside grains | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $T$ | field T(x,y,z,t): temperature | $\mathrm{K}$ | 200 | introduced |
| $\psi_s$ | field psi_s(x,y,z,t): smoothed pore indicator of S050 S1, time independent | 1 | 1 | introduced |
| $P_m$ | geometry input pore_mask(x,y,z), 1 in pore, 0 in grain (S050) | 1 | 1 | introduced |
| $S_m(\psi_s)$ | clamped sharpening of psi_s (S050 S1), here written in product form; psi = S_sh(psi_s) | 1 | 0.5 | introduced |
| $\psi$ | sharpened wall indicator S_m(psi_s) (S050) | 1 | 1 | introduced |
| $w$ | pore weight delta_w + (1 - delta_w) psi (S050) | 1 | 1 | introduced |
| $m$ | sharpening exponent ell_s/xi_g = 5.457 (S050) | 1 | 5.46 | introduced |
| $\ell_s$ | smoothing length of psi_s (S050), 0.643 um | $\mathrm{m}$ | 6.43e-07 | introduced |
| $\xi_g$ | width of the wall indicator psi (S050), 0.7129 h = 0.1178 um | $\mathrm{m}$ | 1.18e-07 | introduced |
| $W$ | ice-gas interface width (S050), h = 0.16518 um | $\mathrm{m}$ | 1.65e-07 | introduced |
| $\delta_w$ | storage-weight floor of S043/S050 (1e-6) | 1 | 1e-06 | introduced |
| $a_g(\phi)$ | floored, clamped gas factor delta_a + (1 - delta_a) Min(Max(1 - phi, 0), 1); replaces (1 - phi) in vapor storage, vapor flux and latent-energy storage | 1 | 0.5 | introduced |
| $\delta_a$ | floor of the gas factor (numerical coefficient), 1e-5 for all alpha_c and T | 1 | 1e-05 | introduced |
| $\ln(1/\delta_a)$ | natural log of 1/delta_a (11.513 at delta_a = 1e-5) | 1 | 11.5 | introduced |
| $\sigma_v(\rho_v,T)$ | vapor-availability factor of S039/S050, Min(1, rho_v/(eps_v rho_vs)) | 1 | 1 | introduced |
| $a_{at}$ | anti-trapping coefficient 1/sqrt2 (S050) | 1 | 0.707 | introduced |
| $D_v(T)$ | vapor diffusivity in air, 0.2178e-4 m^2/s (T/273.15)^1.81 at 1 atm, Massman 1998, claims massman_1998_f7c2-c001 (pressure form) and -c007 (water vapor law) | $\mathrm{m^{2}\,s^{-1}}$ | 1.16e-05 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density over flat ice m_w p_ice(T)/(k_B T), p_ice from Murphy and Koop 2005 Eq. (7), claim murphy_2005_322a-c001 | $\mathrm{kg\,m^{-3}}$ | 6.1e-07 | introduced |
| $\mathbf J$ | water flux per unit gas-weighted area (diffusion plus anti-trapping); the physical flux is psi J | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $C$ | volumetric heat capacity w phi rho_i c_i + w(1-phi) C_g + (1-w) rho_r c_r (S050) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1e+06 | introduced |
| $k$ | conductivity w phi k_i + w(1-phi) k_a + (1-w) k_r (S050) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.2 | introduced |
| $\rho_i$ | ice density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $c_i$ | ice specific heat (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 1.96e+03 | introduced |
| $C_g$ | volumetric heat capacity of pore air at T_0 (S038/S050) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.91e+03 | introduced |
| $c_r$ | grain specific heat (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 840 | introduced |
| $\rho_r$ | grain density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 2.9e+03 | introduced |
| $k_i$ | ice conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 2.29 | introduced |
| $k_a$ | air conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 0.02 | introduced |
| $k_r$ | grain conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.7 | introduced |
| $L_{sub}$ | latent heat of sublimation (parameters.json) | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $T_0$ | run temperature and energy reference (S050) | $\mathrm{K}$ | 200 | introduced |
| $m_w$ | mass of a water molecule (parameters.json) | $\mathrm{kg}$ | 2.99e-26 | introduced |
| $k_B$ | Boltzmann constant (parameters.json) | $\mathrm{J\,K^{-1}}$ | 1.38e-23 | introduced |
| $\gamma_{iv}$ | ice-vapor surface energy (parameters.json) | $\mathrm{J\,m^{-2}}$ | 0.109 | introduced |
| $d_0(T)$ | capillary length gamma_iv m_w/(rho_i k_B T) | $\mathrm{m}$ | 1.33e-09 | introduced |
| $\alpha_c$ | condensation coefficient (run condition, 1e-4 to 1) | 1 | 0.001 | introduced |
| $\beta_{sub}(T)$ | Hertz-Knudsen coefficient sqrt(2 pi m_w/(k_B T))/alpha_c | $\mathrm{s\,m^{-1}}$ | 8.4 | introduced |
| $\ell_k$ | kinetic length beta_sub D_v | $\mathrm{m}$ | 9.8e-05 | introduced |
| $\ell_{k,max}$ | largest kinetic length over the brief's ranges, at T_hi and alpha_cmin: 1.538e-3 m | $\mathrm{m}$ | 0.00154 | introduced |
| $T_{hi}$ | highest temperature of the brief, 273.15 K | $\mathrm{K}$ | 273 | introduced |
| $T_{lo}$ | lowest temperature of the brief, 193.15 K | $\mathrm{K}$ | 193 | introduced |
| $\alpha_{c,min}$ | smallest condensation coefficient of the brief, 1e-4 | 1 | 0.0001 | introduced |
| $\ell_p$ | pore-scale distance between ice surfaces, here the ice thickness a leak crosses, 10 um (S048 A5) | $\mathrm{m}$ | 1e-05 | introduced |
| $\epsilon_{leak}$ | allowed leak conductance through ice relative to a gas gap of the same thickness with Hertz-Knudsen resistance on both faces (0.01, the S048 grain-leak tolerance reused) | 1 | 0.01 | introduced |
| $r_{leak}$ | leak conductance through an ice slab relative to the gas gap | 1 | 0.004 | introduced |
| $G_{ice}$ | vapor conductance per area of an ice slab with the floored gas factor | $\mathrm{m\,s^{-1}}$ | 1.6e-05 | introduced |
| $G_{gas}$ | vapor conductance per area of a gas gap with Hertz-Knudsen resistance on both faces | $\mathrm{m\,s^{-1}}$ | 0.06 | introduced |
| $\epsilon_{mach}$ | double-precision unit round-off 2.22e-16 | 1 | 2.22e-16 | introduced |
| $\epsilon_\rho$ | relative vapor-density accuracy target, 1% of d_0/R_ref | 1 | 5.5e-07 | introduced |
| $R_{ref}$ | largest ice radius whose Gibbs-Thomson shift must be resolved, 24 um (confirmed Q4) | $\mathrm{m}$ | 2.4e-05 | introduced |
| $\epsilon_\chi$ | allowed (W chi)^2 thin-interface error of S048 (0.04), reused (confirmed Q4) | 1 | 0.04 | introduced |
| $f_{th}$ | gas-factor threshold (eps_chi/15)^(1/3) = 0.1387 below which the rho_v target is relaxed | 1 | 0.139 | introduced |
| $e_\rho(\phi)$ | allowed relative rho_v error at gas factor a_g: eps_rho Min(1, f_th/a_g) | 1 | 5.5e-07 | introduced |
| $U$ | supersaturation rho_v/rho_vs - 1 | 1 | 0.005 | introduced |
| $g'(\phi)$ | tilt derivative 30 phi^2 (1-phi)^2 (S039) | 1 | 1 | introduced |
| $u$ | integration variable 1 - phi | 1 | 0.1 | introduced |
| $S$ | water storage per volume w(rho_i phi + a_g rho_v) | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $\Delta\phi$ | change of phi over one time step | 1 | 0.001 | introduced |
| $\Delta\rho_v$ | change of rho_v over one time step | $\mathrm{kg\,m^{-3}}$ | 1e-10 | introduced |
| $\Delta t$ | time step | $\mathrm{s}$ | 10 | introduced |
| $\delta m$ | water-mass defect per unit volume and per step of backward Euler with chain-rule storage | $\mathrm{kg\,m^{-3}}$ | 1e-13 | introduced |
| $\mathcal M$ | total water mass, integral of w(rho_i phi + a_g rho_v) | $\mathrm{kg}$ | 1e-10 | introduced |
| $M_0$ | total water mass of the initial state, integral of w(rho_i phi_0 + a_g(phi_0) rho_v0) | $\mathrm{kg}$ | 1e-10 | introduced |
| $V_p$ | pore volume, integral of w | $\mathrm{m^{3}}$ | 3e-13 | introduced |
| $f_s$ | water mass of the initial state as an ice share of the pore volume, M_0/(rho_i V_p) (confirmed Q2) | 1 | 0.36 | introduced |
| $P_{def}$ | pore-averaged phase-change rate, integral of w \|phi_t\| over V_p (kept in the bound, Q3) | $\mathrm{s^{-1}}$ | 0.0001 | introduced |
| $r_v$ | largest \|d rho_v/dt\| in the run | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 1e-10 | introduced |
| $t_r$ | simulated duration of a run | $\mathrm{s}$ | 1e+05 | introduced |
| $\epsilon_m$ | allowed relative water-mass error over a run | 1 | 1e-06 | introduced |
| $\tau_{acc}$ | largest time step for which the accumulated mass defect stays below eps_m | $\mathrm{s}$ | 3.7e+05 | introduced |
| $\tau_{ro}$ | smallest time step for which accumulated round-off stays below eps_m; the same as dt_ro | $\mathrm{s}$ | 2.2e-05 | introduced |
| $\Delta t_{ro}$ | round-off step, equal to tau_ro | $\mathrm{s}$ | 2.2e-05 | introduced |
| $\tau_m$ | derived parameter: mass time-step scale Max(tau_acc, tau_ro) (Q1, option b) | $\mathrm{s}$ | 3.7e+05 | introduced |
| $E_{past}$ | bound on the relative run mass defect when tau_acc < tau_ro, so the step is tau_ro (known limit) | 1 | 1e-06 | introduced |
| $\rho_{v,max}$ | largest vapor density in the run, about rho_vs(T_max)(1 + U_max) | $\mathrm{kg\,m^{-3}}$ | 6.3e-07 | introduced |
| $\eta_{ceil}$ | Delta t-independent ceiling of the mass defect per unit moved ice mass | 1 | 6.8e-10 | introduced |
| $f_i$ | output field f_i(x,y,z,t): ice volume fraction per total volume | 1 | 0.4 | introduced |
| $f_g$ | output field f_g(x,y,z,t): gas volume fraction per total volume | 1 | 0.3 | introduced |
| $f_r$ | output field f_r(x,y,z,t): grain volume fraction | 1 | 0.3 | introduced |
| $f_{ice,0}$ | gridded initial ice volume fraction per total volume, f_ice0(x,y,z) (input) | 1 | 0.4 | introduced |
| $\phi_0$ | initial phase field phi_0(x,y,z) | 1 | 0.5 | introduced |
| $\rho_{v,0}$ | initial vapor density field (input) | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $V_{loss}$ | initial ice volume lost by the clamp phi_0 = Min(1, f_ice0/w) at ice-grain contacts | $\mathrm{m^{3}}$ | 5.9e-18 | introduced |
| $A_c$ | ice-grain contact area in the initial state | $\mathrm{m^{2}}$ | 1e-10 | introduced |
| $b_i$ | thickness of an ice layer on a wall | $\mathrm{m}$ | 5e-06 | introduced |
| $d$ | signed distance from a flat grain wall, positive into the pore | $\mathrm{m}$ | 1e-07 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from 193.15 to 273.15 K with differences of order 1 K; $\alpha_c\in[10^{-4},1]$ (task.json, parameters.json).
- **A2.** A2: The S050 equation set is the base. $R_{\psi_s}$, $R_{\phi_t}$ and $R_\phi$ are unchanged; only the gas factor in vapor storage, vapor flux and latent storage changes (route item 1).
- **A3.** A3: $\rho_{vs}=m_wp_{ice}/(k_BT)$ with $p_{ice}$ from Murphy and Koop Eq. (7) (claim murphy_2005_322a-c001); $D_v=0.2178\times10^{-4}(T/273.15)^{1.81}$ m$^2$/s at $p=p_0=1$ atm (claims massman_1998_f7c2-c001, -c007).
- **A4.** A4: Backward Euler with chain-rule storage. The generator expands $\partial_tS$ as $S_\phi\phi_t+S_{\rho_v}\partial_t\rho_v$ with coefficients at the new time level (Q3 answer).
- **A5.** A5: Newton converges $R_m$ to round-off, and each step adds at most one unit round-off $\epsilon_{mach}$ of relative water mass.
- **A6.** A6: Leak criterion: the vapor conductance of an ice slab of thickness $\ell_p=10\,\mu$m must be at most $\epsilon_{leak}=0.01$ of that of a gas gap of the same thickness with Hertz-Knudsen resistance on both faces ($\epsilon_{leak}$ reused from the S048 grain-leak criterion). The interface profile is the S039 tanh.
- **A7.** A7: $\epsilon_\rho$ is a relative accuracy target for $\rho_v$. Below $f_{th}$ it is relaxed so that the storage-weighted error $a_g\delta\rho_v$ stays uniform (my reading of route item 3).
- **A8.** A8: The round-off of the storage sum is $\epsilon_{mach}$ times its largest addend $w\rho_i\phi$, taken locally with no credit for diffusive smoothing (conservative).
- **A9.** A9: $f_{ice,0}$ is per total volume and lies only in pore voxels; the loss bound uses the flat-wall profile of $w$ (S050 S1).
- **A10.** A10: S070's answer was not among my inputs. $\tau_{acc}$, $\tau_{ro}$ ($=\Delta t_{ro}$), $f_s$, $P_{def}$, $r_v$ and $\epsilon_m$ are defined here from the mass-defect and round-off budgets of S12-S13, following the Q1-Q3 answers.

## Derivation

### S1. Floored gas factor

Route item (1). S050 uses $1-\phi$ as the gas factor, and the vapor equation degenerates where $\phi=1$ (S050 Q3). I clamp it to $[0,1]$ and floor it at $\delta_a=10^{-5}$ for every $\alpha_c$ and $T$. On $[0,1]$ this changes $1-\phi$ by exactly $\delta_a\phi$.

$$
a_g(\phi)=\delta_a+(1-\delta_a)\min(\max(1-\phi,0),1)\in[\delta_a,1],\qquad a_g-(1-\phi)=\delta_a\phi\ \ (0\le\phi\le1)
$$

*Uses:* given, A2. *Operation:* define the clamped and floored gas factor. *Checked by:* `check_s1` in `scratch/check.py`: S1: a_g range on phi in [-0.3,1.3]: min 1e-05 max 1.0 ; a_g(0)= 1.0 a_g(1)= 1e-05 ; a_g - (1-phi) - delta_a*phi on [0,1] max: 6.6e-17

### S2. Water balance with a_g

I replace $1-\phi$ by $a_g$ in the S050 vapor storage and vapor diffusion flux. The equation keeps the divergence form $F_0-\nabla\cdot F_1$, with $F_1=\psi\mathbf J$ the physical flux. The anti-trapping coefficient $\rho_i-\rho_v$ is kept as in S050; the change it would get, $\delta_a\rho_v/\rho_i$, is listed under neglected effects. With $\delta_a=0$ and $\phi\in[0,1]$ this is S050 $R_m$.

$$
R_m=-\partial_t\big[w(\rho_i\phi+a_g\rho_v)\big]-\nabla\cdot(\psi\mathbf J),\quad\mathbf J=-\frac{D_v(T)a_g}{T}\nabla(\rho_vT)+\sigma_va_{at}W(\rho_i-\rho_v)\phi_t\frac{\nabla\phi}{|\nabla\phi|}
$$

*Uses:* S1, A2. *Operation:* substitute $a_g$ for $1-\phi$ in S050 $R_m$. *Checked by:* `check_s2` in `scratch/check.py`: S2: R_m(a_g -> 1-phi, delta_a=0) - S050 R_m = 0

### S3. Energy balance with the same a_g

The latent-energy storage must use the same $a_g$ as the water storage. Then $R_e-L_{sub}R_m$ is still conduction plus the ice latent source, as in S050 S5, so no spurious latent source appears. $C$ and $k$ keep the S050 fractions.

$$
R_e=-\partial_t\big[C(T-T_0)+L_{sub}wa_g\rho_v\big]-\nabla\cdot\big(-k\nabla T+L_{sub}\psi\mathbf J\big)\ \Rightarrow\ R_e-L_{sub}R_m=-\partial_t[C(T-T_0)]+L_{sub}\rho_i\partial_t(w\phi)+\nabla\cdot(k\nabla T)
$$

*Uses:* S2, A2. *Operation:* substitute $a_g$ in the S050 latent storage; subtract $L_{sub}\times$S2. *Checked by:* `check_s3` in `scratch/check.py`: S3: (R_e - L_sub R_m) - [-d_t(C(T-T_0)) + L_sub rho_i d_t(w phi) + div(k grad T)] = 0

### S4. 4.3: conservation kept

Both balances are still pure divergence laws, for any $a_g$. Integrating over $\Omega$ leaves only boundary fluxes, which vanish on closed boundaries and cancel on periodic ones. The water mass conserved is $\int w(\rho_i\phi+a_g\rho_v)$. Inside ice it differs from S050's by $\delta_a\rho_v$ per unit volume, about $10^{-15}$ of $\rho_i$.

$$
\frac{d}{dt}\int_\Omega w(\rho_i\phi+a_g\rho_v)\,dV=-\oint_{\partial\Omega}\psi\mathbf J\cdot\boldsymbol\nu\,dA,\qquad\frac{d}{dt}\int_\Omega\big[C(T-T_0)+L_{sub}wa_g\rho_v\big]dV=-\oint_{\partial\Omega}\mathbf F_E\cdot\boldsymbol\nu\,dA
$$

*Uses:* S2, S3. *Operation:* integrate over $\Omega$ and apply the divergence theorem. *Checked by:* `check_s4` in `scratch/check.py`: S4: periodic sample: int d_x(psi J) dx = 0.00e+00 (scale 2.5e-07) ; int d_x F_E dx = 0.00e+00 (scale 1.2e+06)

### S5. Nondegenerate vapor storage; positivity kept

The coefficient of $\partial_t\rho_v$ is $wa_g\ge\delta_w\delta_a=10^{-11}>0$ everywhere, so the vapor equation no longer degenerates at $\phi=1$ (this closes the degeneration in S050 Q3). At a first zero of $\rho_v$, the diffusive term is $\psi D_va_g\nabla^2\rho_v\ge0$ and $\sigma_v=0$, so the S050 S7 positivity argument holds with $1-\phi\to a_g$.

$$
\frac{\partial S}{\partial\rho_v}=wa_g\ge\delta_w\delta_a,\qquad wa_g\partial_t\rho_v\big|_{\rho_v=0}=-w\rho_i\phi_t+\psi D_va_g\nabla^2\rho_v
$$

*Uses:* S1, S2. *Operation:* differentiate the storage in $\rho_v$; first-touch argument at $\rho_v=0$, $\nabla\rho_v=0$. *Checked by:* `check_s5` in `scratch/check.py`: S5: dS/drho_v = a_g(x, t)*w(x) ; min w a_g = 1.0e-11 ; -d_x(psi J_d) at rho_v=0, d_x rho_v=0: D_v*r2*a_g(x, t)*psi(x)

### S6. Leak conductance through ice

Vapor inside ice diffuses with coefficient $\delta_aD_v$, so an ice slab leaks. I compare it with a gas gap of the same thickness, which has Hertz-Knudsen resistance $\beta_{sub}$ on both faces. The interface tails conduct like gas wherever $1-\phi>\delta_a$, which shortens the slab by $\sqrt2W\ln(1/\delta_a)=2.69\,\mu$m. A numerical slab confirms this, to $10^{-5}$ at $10\,\mu$m.

$$
r_{leak}=\frac{G_{ice}}{G_{gas}}=\frac{\delta_aD_v/(\ell_p-\sqrt2W\ln(1/\delta_a))}{D_v/(\ell_p+2\ell_k)}=\delta_a\frac{\ell_p+2\ell_k}{\ell_p-\sqrt2W\ln(1/\delta_a)}
$$

*Uses:* S1, A6. *Operation:* series resistances $\int dx/(D_va_g)$ across the slab and across the gas gap. *Checked by:* `check_s6` in `scratch/check.py`: S6: G_ice/G_gas (sharp slab) = delta_a*(2*ell_k + ell_p)/ell_p ; numeric resistance of the 10 um slab * delta_a / ell_p = 0.731061 ; (ell_p - sqrt2 W ln(1/delta_a))/ell_p = 0.731058 ; 5 um: 2.3106e-06 vs 2.3106e-06 m ; 3 um: 3.44e-07 vs 3.11e-07 m

### S7. Upper bound on delta_a and its ell_p scaling

I require $r_{leak}\le\epsilon_{leak}=0.01$. The kinetic length $\ell_k=\beta_{sub}D_v\propto T^{1.31}/\alpha_c$ is largest at $T_{hi}$ and $\alpha_{c,min}$: $\ell_{k,max}=1.538$ mm. The bound is $2.37\times10^{-5}$ there, so $\delta_a=10^{-5}$ holds over all $T$ and $\alpha_c$, with leak ratio $4.2\times10^{-3}$ at $\ell_p=10\,\mu$m. For $\ell_p\ll\ell_k$ the bound scales as $\epsilon_{leak}\ell_p/(2\ell_k)$. Known limit: ice thinner than $5.8\,\mu$m ($\alpha_c=10^{-4}$) or $3.0\,\mu$m ($\alpha_c=10^{-3}$) leaks more than 1%.

$$
\delta_a\le\epsilon_{leak}\frac{\ell_p-\sqrt2W\ln(1/\delta_a)}{\ell_p+2\ell_{k,max}},\quad\ell_{k,max}=\frac{\sqrt{2\pi m_w/(k_BT_{hi})}\,D_v(T_{hi})}{\alpha_{c,min}};\quad\ell_{p,min}=\frac{2\ell_k\delta_a+\epsilon_{leak}\sqrt2W\ln(1/\delta_a)}{\epsilon_{leak}-\delta_a}
$$

*Uses:* S6, A3, A6. *Operation:* solve $r_{leak}\le\epsilon_{leak}$ for $\delta_a$; evaluate at the extremes of $T$ and $\alpha_c$. *Checked by:* `check_s7` in `scratch/check.py`: S7: c_t = 2.6894e-06 m ; bound 3.724e-05 (a=1e-4, 193 K), 2.914e-05 (233 K), 2.370e-05 (273 K); 3.56e-04..2.30e-04 (a=1e-3); ~7.1e-03 (a=1) ; binding: alpha=0.0001 T=273.15 bound=2.370e-05 ; delta_a=1e-5 leak ratio=4.220e-03 ; thinnest ice with <=1% leak: 5.770e-06 m (alpha=1e-4), 3.000e-06 m (alpha=1e-3)

### S8. Lower bound on delta_a from round-off

In ice, the storage sum $w(\rho_i\phi+\delta_a\rho_v)$ is resolved only to $\epsilon_{mach}\rho_i$, which gives a $\rho_v$ resolution of $\epsilon_{mach}\rho_i/\delta_a$. Requirement 4.8 (no negative $\rho_v$ from noise) needs this to stay below $\rho_{vs}$ at the coldest temperature. $\delta_a=10^{-5}$ is 30 times the bound. The round-off $\rho_v$ error in ice is then $3.3\times10^{-2}\rho_{vs}$ at 193.15 K and $4.2\times10^{-6}\rho_{vs}$ at 273.15 K.

$$
\delta\rho_v^{ro}=\frac{\epsilon_{mach}\rho_i}{\delta_a}<\rho_{vs}(T_{lo})\ \Rightarrow\ \delta_a>\frac{\epsilon_{mach}\rho_i}{\rho_{vs}(T_{lo})}=3.3\times10^{-7}
$$

*Uses:* S5, A8. *Operation:* divide the storage round-off by the vapor coefficient; require it below $\rho_{vs}(T_{lo})$. *Checked by:* `check_s8` in `scratch/check.py`: S8: rho_vs(193.15)=6.1483e-07 ; lower bound eps_mach rho_i/rho_vs = 3.319e-07 ; delta_a/lb = 30.1 ; round-off rho_v error in ice at delta_a=1e-5: 3.319e-02 of rho_vs(193.15), 4.209e-06 of rho_vs(273.15)

### S9. Vapor-density accuracy target

Route item (3). The curvature test must resolve the Gibbs-Thomson shift $d_0/R$ of the largest radius $R_{ref}=24\,\mu$m to 1%, so the relative $\rho_v$ target is $\epsilon_\rho=0.01d_0/R_{ref}$, evaluated at the run temperature.

$$
\epsilon_\rho=0.01\frac{\gamma_{iv}m_w}{\rho_ik_BT_0R_{ref}}=5.54\times10^{-7}\ (193.15\,\mathrm K),\ 3.92\times10^{-7}\ (273.15\,\mathrm K)
$$

*Uses:* given, A7. *Operation:* evaluate $0.01\,d_0(T)/R_{ref}$. *Checked by:* `check_s9` in `scratch/check.py`: S9: T=193.15 eps_rho=5.5438e-07 ; T=233.15 eps_rho=4.5927e-07 ; T=273.15 eps_rho=3.9202e-07

### S10. Relaxed target where a_g < f_th and the rho_v error there

I keep the storage-weighted budget $a_g\,\delta\rho_v$ uniform below $f_{th}$, so the relative error is $\epsilon_\rho f_{th}/a_g$ there. Its largest value, at $a_g=\delta_a$, is $7.7\times10^{-3}$ (193.15 K) and $5.4\times10^{-3}$ (273.15 K). Weighted with $g'(\phi)$ in the Gibbs-Thomson coupling, the relaxed zone contributes $15f_{th}^3\epsilon_\rho=\epsilon_\chi\epsilon_\rho$ to leading order ($0.033\epsilon_\rho$ exactly), which is why $f_{th}=(\epsilon_\chi/15)^{1/3}$. Finding: below 203 K the storage round-off $\epsilon_{mach}\rho_i$ exceeds the budget $\epsilon_\rho\rho_{vs}f_{th}$, by a factor of 4.3 at 193.15 K (local estimate, with no credit for diffusion).

$$
e_\rho=\epsilon_\rho\min\Big(1,\frac{f_{th}}{a_g}\Big),\quad\int_0^{f_{th}}g'(1-u)\frac{f_{th}}{u}du=15f_{th}^3-20f_{th}^4+\tfrac{15}{2}f_{th}^5\le15f_{th}^3=\epsilon_\chi
$$

*Uses:* S9, S1, A7, A8. *Operation:* set $e_\rho=\epsilon_\rho\min(1,f_{th}/a_g)$; integrate $g'(1-u)\,f_{th}/u$ over $0<u<f_{th}$. *Checked by:* `check_s10` in `scratch/check.py`: S10: integral = 15*f**5/2 - 20*f**4 + 15*f**3 ; f_th = 0.13867 ; 15 f_th^3 = 0.04 ; exact at f_th: 0.03299 ; with floor: 3.2984e-02 ; max relative rho_v error at a_g=delta_a: 7.688e-03 (193.15 K), 5.436e-03 (273.15 K) ; round-off/budget ratio: 4.32 (193.15 K), 0.027 (233.15 K), 0.0008 (273.15 K); equal at T=203.15 K

### S11. Mass defect per step (backward Euler, new-time coefficients)

Route item (4), under A4. The code generator differentiates the storage by the chain rule and evaluates $\partial S/\partial\phi$ and $\partial S/\partial\rho_v$ at the new time. The discrete divergence sums to zero, so the stored mass changes per step by the true $\Delta S$ minus the chain-rule increment. For the bilinear $S$ this difference is exact: $w(1-\delta_a)\Delta\phi\Delta\rho_v$. It is zero where the clamp holds $a_g$ constant. The same algebra gives the energy defect $w\Delta\phi[(C_g-\rho_ic_i)\Delta T+L_{sub}(1-\delta_a)\Delta\rho_v]$.

$$
\delta m=S(\phi^{n+1},\rho_v^{n+1})-S(\phi^n,\rho_v^n)-\Big[\frac{\partial S}{\partial\phi}\Delta\phi+\frac{\partial S}{\partial\rho_v}\Delta\rho_v\Big]^{n+1}=w(1-\delta_a)\Delta\phi\,\Delta\rho_v
$$

*Uses:* S2, A4. *Operation:* expand $S^{n+1}-S^n-\Delta t\,\dot S_{cr}(u^{n+1})$. *Checked by:* `check_s11` in `scratch/check.py`: S11: S(new) - S(old) - dt * chain-rule rate = -w*(delta_a - 1)*(phi0 - phi1)*(r0 - r1) ; clamped (a_g = delta_a): 0 ; energy: -w*(phi0 - phi1)*(-C_g*T0 + C_g*T1 + L_sub*(1-delta_a)*(r1-r0) + (T0-T1)*c_i*rho_i)

### S12. Defect bounds per step

I integrate S11 and bound $|\Delta\rho_v|$ in two ways. (a) $|\Delta\rho_v|\le\Delta t\,r_v$, which gives a bound of order $\Delta t^2$ with $P_{def}$ in it. (b) $|\Delta\rho_v|\le\rho_{v,max}$, which gives a bound independent of $\Delta t$: the defect is at most $\rho_{v,max}/\rho_i$ of the ice mass moved in the step, $6.8\times10^{-10}$ at 200 K and $5.4\times10^{-6}$ at 273.15 K.

$$
|\delta\mathcal M|\le(1-\delta_a)\max|\Delta\rho_v|\int_\Omega w|\Delta\phi|dV\le\min\Big((1-\delta_a)\Delta t^2r_vV_pP_{def},\ \frac{\rho_{v,max}}{\rho_i}\rho_i\!\int_\Omega w|\Delta\phi|dV\Big)
$$

*Uses:* S11. *Operation:* integrate $|\delta m|$ over $\Omega$; bound $|\Delta\rho_v|$. *Checked by:* `check_s12` in `scratch/check.py`: S12: |dM| = 1.623e-08 <= bound 2.979e-05 : True ; |dM|/(moved ice mass) = 1.186e-13 <= max|drho|/rho_i = 2.175e-10 ; ceiling rho_vs(273.15)*1.02/rho_i = 5.381e-06

### S13. Derived parameter tau_m and the known limit past dt_ro

Over $t_r/\Delta t$ steps, bound (a) relative to $\mathcal M\ge\rho_if_sV_p$ grows like $\Delta t$, and round-off grows like $\epsilon_{mach}t_r/\Delta t$ (A5). Requiring each to stay below $\epsilon_m$ gives $\tau_{acc}$ (largest step) and $\tau_{ro}=\Delta t_{ro}$ (smallest step). Following Q1 option (b), $\tau_m=\max(\tau_{acc},\tau_{ro})$ is declared as a parameter, and no equation is scaled. If $\tau_{acc}<\tau_{ro}$, a step of $\tau_{ro}$ gives the looser bound $E_{past}=\epsilon_m\tau_{ro}/\tau_{acc}$, a known limit, still capped by $\eta_{ceil}$ of the moved ice. $f_s=M_0/(\rho_iV_p)$ is exact from the initial state because $\mathcal M$ is conserved. The conservative fallback when $f_s$ is not available is the ceiling bound of S12(b), which needs no $f_s$.

$$
\tau_{acc}=\frac{\epsilon_m\rho_if_s}{(1-\delta_a)t_rr_vP_{def}},\ \ \tau_{ro}=\Delta t_{ro}=\frac{\epsilon_{mach}t_r}{\epsilon_m},\ \ \tau_m=\max(\tau_{acc},\tau_{ro}),\ \ E_{past}=\epsilon_m\frac{\tau_{ro}}{\tau_{acc}},\ \ f_s=\frac{M_0}{\rho_iV_p}
$$

*Uses:* S12, A5, A10. *Operation:* sum over $t_r/\Delta t$ steps; solve each budget for $\Delta t$. *Checked by:* `check_s13` in `scratch/check.py`: S13: tau_acc = epsilon_m*f_s*rho_i/(P_def*r_v*t_r*(1-delta_a)) ; tau_ro = epsilon_mach*t_r/epsilon_m ; E_def(tau_ro)/eps_m equals tau_ro/tau_acc: True ; typical: tau_acc = 3.676e+05 s, tau_ro = 2.220e-05 s, tau_m = 3.676e+05 s

### S14. Output contract, product form of S_m, exact inverse, values in grains

The fractions are those of S050 S12, per total volume. I write $S_m$ as a product: for $c\le\frac12$ the second factor is $\frac12$, and for $c\ge\frac12$ the first factor is 1, so it equals the S050 sum form. The inverse is exact in exact arithmetic. In double precision it loses accuracy near $\psi_s\to1$ (error $2.8\times10^{-4}$ at $\psi_s=0.9997$, $3\times10^{-14}$ on $0.1<\psi_s<0.9$), and it returns 0 or 1 where $\psi_s$ was clamped. In grains: $\phi=0$, $\phi_t=0$, $\rho_v=\rho_{v,0}$ (frozen, no meaning there), $a_g=1$; $T$ and $\psi_s$ are physical.

$$
S_m=\big(2\min(\max(\psi_s,0),\tfrac12)\big)^m\Big(1-\tfrac12\big(2-2\max(\min(\psi_s,1),\tfrac12)\big)^m\Big);\ f_i=w\phi,\ f_g=w(1-\phi),\ f_r=1-w;\ \psi_s=\tfrac12(2\min(p,\tfrac12))^{1/m}+\tfrac12-\tfrac12(2-2\max(p,\tfrac12))^{1/m},\ p=\frac{f_i+f_g-\delta_w}{1-\delta_w},\ \phi=\frac{f_i}{f_i+f_g}
$$

*Uses:* S1, A2. *Operation:* evaluate the fractions; invert $w$, $S_m$ and the ice share pointwise. *Checked by:* `check_s14` in `scratch/check.py`: S14: max|sum form - product form| = 1.1e-16 ; sum of fractions - 1: 1.1e-16 ; round trip psi_s err 2.8e-04 (worst at psi_s=0.9997; 3.3e-14 on 0.1<psi_s<0.9), phi err 1.1e-16 ; exact-arithmetic round trip at worst point: 1.7e-167 ; S_inv(S(psi_s)) at psi_s=-0.2,1.2: 0.000, 1.000

### S15. Initial ice map and its loss bound

With $f_{ice,0}$ per total volume, $\phi_0=\min(1,f_{ice,0}/w)$ reproduces $f_i=f_{ice,0}$ wherever $f_{ice,0}\le w$. Where ice fills the pore up to a wall, $w<1$ on the pore side and the clamp drops $1-w$. On a flat wall $1-w=(1-\delta_w)\tfrac12e^{-d/\xi_g}$, so at most $(1-\delta_w)\xi_g/2$ of ice per unit contact area is lost. This is a known limit that scales with $\xi_g$: 1.2% for a $5\,\mu$m ice layer on one wall.

$$
\phi_0=\min\Big(1,\frac{f_{ice,0}}{w}\Big),\qquad V_{loss}\le A_c\int_0^\infty(1-w)\,dd=(1-\delta_w)\frac{\xi_g}{2}A_c,\qquad\frac{V_{loss}}{A_cb_i}\le\frac{\xi_g}{2b_i}
$$

*Uses:* S14, A9. *Operation:* integrate $1-w$ over the pore side of a flat wall. *Checked by:* `check_s15` in `scratch/check.py`: S15: int_0^oo (1 - w) dd = xi_g*(1 - delta_w)/2 ; numeric loss / (xi_g/2) = 0.999999 ; relative loss for a 5 um ice layer on one wall: 1.178e-02

### S16. Units

Every term of $R_m$ is in kg m$^{-3}$ s$^{-1}$, and every term of $R_e$ in W m$^{-3}$. $\ell_k$ is a length, the bounds on $\delta_a$ and $\epsilon_\rho$ are dimensionless, $\tau_{acc}$ and $\tau_{ro}$ are in s, and $V_{loss}$ is in m$^3$.

$$
[R_m]=\mathrm{kg\,m^{-3}s^{-1}},\ [R_e]=\mathrm{W\,m^{-3}},\ [\ell_k]=\mathrm m,\ [\epsilon_{mach}\rho_i/\rho_{vs}]=[d_0/R_{ref}]=1,\ [\tau_{acc}]=[\tau_{ro}]=\mathrm s
$$

*Uses:* S2, S3, S7, S8, S9, S13, S15. *Operation:* pint evaluation of each term. *Checked by:* `check_s16` in `scratch/check.py`: S16: R_m terms same units: True kg/m^3/s ; R_e: True kg/m/s^3 ; ell_k: meter ; eps_mach rho_i/rho_vs: dimensionless ; tau_acc: second ; tau_ro: second ; V_loss: meter ** 3 ; d_0/R: dimensionless

### S17. Collected result

The tuple is: the $a_g$ definition; $R_m$ and $R_e$ (the other S050 equations are unchanged); the bounds on $\delta_a$; $\epsilon_\rho$, $f_{th}$ and $e_\rho$; the defect, $\tau_{acc}$, $\tau_{ro}$, $\tau_m$, $E_{past}$, $\eta_{ceil}$ and $f_s$; and the output contract, its inverse, the initial map and the loss bound. The check parses it with every name declared, and no bare e, E or pi appears.

$$
(R_{a},R_m,R_e,R_{\ell_k},R_{\delta_a}^{up},R_{\delta_a}^{lo},R_{\epsilon_\rho},R_{f_{th}},R_{e_\rho},R_{\delta m},R_{\tau_{acc}},R_{\tau_{ro}},R_{\tau_m},R_{E},R_{\eta},R_{f_s},R_{S_m},R_{f_i},R_{f_g},R_{f_r},R_{\psi_s},R_\phi,R_{\phi_0},R_{loss})=0
$$

*Uses:* S1, S2, S3, S7, S8, S9, S10, S11, S13, S14, S15. *Operation:* collect the relations. *Checked by:* `check_result` in `scratch/check.py`: RESULT: len 24 ; undeclared: [] ; E or e or pi used: [] ; chars 5055

## Result

$$
\begin{aligned}&a_g=\delta_a+(1-\delta_a)\min(\max(1-\phi,0),1),\quad R_m=-\partial_t[w(\rho_i\phi+a_g\rho_v)]-\nabla\cdot(\psi\mathbf J)=0,\ \mathbf J=-\tfrac{D_v a_g}{T}\nabla(\rho_vT)+\sigma_va_{at}W(\rho_i-\rho_v)\phi_t\tfrac{\nabla\phi}{|\nabla\phi|},\\&R_e=-\partial_t[C(T-T_0)+L_{sub}wa_g\rho_v]-\nabla\cdot(-k\nabla T+L_{sub}\psi\mathbf J)=0,\quad \frac{\epsilon_{mach}\rho_i}{\rho_{vs}(T_{lo})}\le\delta_a\le\epsilon_{leak}\frac{\ell_p-\sqrt2W\ln(1/\delta_a)}{\ell_p+2\ell_{k,max}},\ \ell_{k,max}=\frac{\sqrt{2\pi m_w/(k_BT_{hi})}D_v(T_{hi})}{\alpha_{c,min}},\\&\epsilon_\rho=0.01\frac{d_0(T_0)}{R_{ref}},\ f_{th}=(\epsilon_\chi/15)^{1/3},\ e_\rho=\epsilon_\rho\min(1,f_{th}/a_g),\quad \delta m=w(1-\delta_a)\Delta\phi\,\Delta\rho_v,\\&\tau_{acc}=\frac{\epsilon_m\rho_if_s}{(1-\delta_a)t_rr_vP_{def}},\ \tau_{ro}=\frac{\epsilon_{mach}t_r}{\epsilon_m},\ \tau_m=\max(\tau_{acc},\tau_{ro}),\ E_{past}=\epsilon_m\frac{\tau_{ro}}{\tau_{acc}},\ \eta_{ceil}=\frac{\rho_{v,max}}{\rho_i},\ f_s=\frac{M_0}{\rho_iV_p},\\&S_m(\psi_s)=(2\min(\max(\psi_s,0),\tfrac12))^m\big(1-\tfrac12(2-2\max(\min(\psi_s,1),\tfrac12))^m\big),\ f_i=w\phi,\ f_g=w(1-\phi),\ f_r=1-w,\\&\psi_s=S_m^{-1}\Big(\frac{f_i+f_g-\delta_w}{1-\delta_w}\Big),\ \phi=\frac{f_i}{f_i+f_g},\ \phi_0=\min(1,f_{ice,0}/w),\ V_{loss}\le(1-\delta_w)\frac{\xi_g}{2}A_c\end{aligned}
$$

Graded SymPy form:

```
(a_g(phi(x, y, z, t)) - (delta_a + (1 - delta_a)*Min(Max(1 - phi(x, y, z, t), 0), 1)), -Derivative((delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*(rho_i*phi(x, y, z, t) + a_g(phi(x, y, z, t))*rho_v(x, y, z, t)), t) - Derivative(S_sh(psi_s(x, y, z, t))*(W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), x)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - a_g(phi(x, y, z, t))*D_v(T(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), x)/T(x, y, z, t)), x) - Derivative(S_sh(psi_s(x, y, z, t))*(W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), y)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - a_g(phi(x, y, z, t))*D_v(T(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), y)/T(x, y, z, t)), y) - Derivative(S_sh(psi_s(x, y, z, t))*(W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), z)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - a_g(phi(x, y, z, t))*D_v(T(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), z)/T(x, y, z, t)), z), -Derivative((c_i*rho_i*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*phi(x, y, z, t) + C_g*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*(1 - phi(x, y, z, t)) + c_r*rho_r*(1 - (delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))))*(T(x, y, z, t) - T_0) + L_sub*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*a_g(phi(x, y, z, t))*rho_v(x, y, z, t), t) - Derivative(-(k_i*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*phi(x, y, z, t) + k_a*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*(1 - phi(x, y, z, t)) + k_r*(1 - (delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))))*Derivative(T(x, y, z, t), x) + L_sub*S_sh(psi_s(x, y, z, t))*(W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), x)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - a_g(phi(x, y, z, t))*D_v(T(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), x)/T(x, y, z, t)), x) - Derivative(-(k_i*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*phi(x, y, z, t) + k_a*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*(1 - phi(x, y, z, t)) + k_r*(1 - (delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))))*Derivative(T(x, y, z, t), y) + L_sub*S_sh(psi_s(x, y, z, t))*(W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), y)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - a_g(phi(x, y, z, t))*D_v(T(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), y)/T(x, y, z, t)), y) - Derivative(-(k_i*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*phi(x, y, z, t) + k_a*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*(1 - phi(x, y, z, t)) + k_r*(1 - (delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))))*Derivative(T(x, y, z, t), z) + L_sub*S_sh(psi_s(x, y, z, t))*(W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), z)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - a_g(phi(x, y, z, t))*D_v(T(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), z)/T(x, y, z, t)), z), ell_kmax - 2.506628274631*(m_w/(k_B*T_hi))**(1/2)*D_v(T_hi)/alpha_cmin, delta_a - eps_leak*(ell_p - 2**(1/2)*W*ln_ida)/(ell_p + 2*ell_kmax), eps_mach*rho_i/rho_vs(T_lo) - delta_a, eps_rho - 0.01*gamma_iv*m_w/(rho_i*k_B*T_0*R_ref), f_th - (eps_chi/15)**(1/3), err_rho(phi(x, y, z, t)) - eps_rho*Min(1, f_th/a_g(phi(x, y, z, t))), dm_def - (delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*(1 - delta_a)*dphi_n*drho_n, tau_acc - eps_m*rho_i*f_s/((1 - delta_a)*t_r*r_v*P_def), tau_ro - eps_mach*t_r/eps_m, tau_m - Max(tau_acc, tau_ro), E_past - eps_m*tau_ro/tau_acc, eta_ceil - rho_vmax/rho_i, f_s - M_0/(rho_i*V_p), S_sh(psi_s(x, y, z, t)) - (2*Min(Max(psi_s(x, y, z, t), 0), 1/2))**m_sh*(1 - (2 - 2*Max(Min(psi_s(x, y, z, t), 1), 1/2))**m_sh/2), f_i(x, y, z, t) - (delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*phi(x, y, z, t), f_g(x, y, z, t) - (delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*(1 - phi(x, y, z, t)), f_r(x, y, z, t) - (1 - (delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))), psi_s(x, y, z, t) - ((2*Min(((f_i(x, y, z, t) + f_g(x, y, z, t) - delta_w)/(1 - delta_w)), 1/2))**(1/m_sh)/2 + 1/2 - (2 - 2*Max(((f_i(x, y, z, t) + f_g(x, y, z, t) - delta_w)/(1 - delta_w)), 1/2))**(1/m_sh)/2), phi(x, y, z, t) - f_i(x, y, z, t)/(f_i(x, y, z, t) + f_g(x, y, z, t)), phi_0(x, y, z) - Min(1, f_ice0(x, y, z)/(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))), V_loss - (1 - delta_w)*xi_g*A_c/2)
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Floor in the anti-trapping coefficient ($\rho_i-\rho_v$ against $\partial S/\partial\phi=\rho_i-(1-\delta_a)\rho_v$) | The relative difference is $\delta_a\rho_v/\rho_i\le10^{-5}\times5.3\times10^{-6}\approx5\times10^{-11}$ at 273.15 K. The S050 form is kept. |
| Change of the gas-side diffusivity by the floor in the gas and interface ($a_g-(1-\phi)=\delta_a\phi$) | Kept in the model. Relative to $1-\phi$ it is at most $\delta_a/f_{th}=7.2\times10^{-5}$ where $a_g\ge f_{th}$, and it acts only on the $\rho_v$ variation $\rho_{vs}U$, so the $\rho_v$ change is $\lesssim7\times10^{-5}U$. |
| Vapor storage inside ice in the conserved mass ($\delta_a\rho_v$ per unit volume) | Kept in the model. It is $\delta_a\rho_v/\rho_i\approx5\times10^{-11}$ of the ice mass at 273.15 K. |
| Diffusive smoothing of storage round-off in ice (S8, S10) | Not credited; the bounds are conservative. With diffusion, the noise response is reduced by about $h^2/(D_v\Delta t)\approx2\times10^{-9}$ s$/\Delta t$. |
| Energy defect of chain-rule storage | Stated in S11 but not bounded further. Per step it is $w\|\Delta\phi\|(\|\rho_ic_i-C_g\|\|\Delta T\|+L_{sub}\|\Delta\rho_v\|)$, compared with the latent change $L_{sub}\rho_iw\|\Delta\phi\|$: relative $\le c_i\|\Delta T\|/L_{sub}\approx7\times10^{-4}$ per kelvin of step change, plus $\rho_{v,max}/\rho_i$. |
| Accuracy of the tail approximation $\sqrt2W\ln(1/\delta_a)$ for thin ice | Exact to $10^{-5}$ at 5 and 10 $\mu$m. At 3 $\mu$m the true resistance is 11% higher, so the leak is lower and the stated limit is conservative. |

## Questions

- {'to': 'foreman', 'text': "S070's answer was not passed to me, so the names tau_acc, tau_ro, dt_ro, f_s and P_def had no definitions in my inputs. I defined them in S12-S13 from a run mass budget: tau_acc = eps_m rho_i f_s/((1-delta_a) t_r r_v P_def), tau_ro = dt_ro = eps_mach t_r/eps_m, tau_m = Max(tau_acc, tau_ro), E_past = eps_m tau_ro/tau_acc. Please check these against S070, or pass S070 to the next step if they differ."}
- {'to': 'foreman', 'text': 'Finding (S10): below 203 K, the local round-off of the storage sum (eps_mach rho_i) is larger than the relaxed rho_v budget eps_rho rho_vs f_th, by 4.3 times at 193.15 K. The estimate gives no credit for diffusion, which in practice smooths this noise by about h^2/(D_v dt). Options: (a) accept it, and have the curvature test at 193 K check rho_v only where a_g >= f_th; (b) loosen eps_rho at low T to eps_mach rho_i/(rho_vs f_th); (c) leave it as a known limit for the tests to measure. Which should the model file state?'}
- {'to': 'foreman', 'text': 'Finding (S6-S7): the diffuse interface tails conduct like gas wherever 1 - phi > delta_a, which shortens an ice slab by sqrt2 W ln(1/delta_a) = 2.69 um. delta_a = 1e-5 meets the 1% leak bound at ell_p = 10 um for every T and alpha_c (worst case 2.37e-5 at 273.15 K, alpha_c = 1e-4). Ice thinner than 5.8 um (alpha_c = 1e-4) or 3.0 um (alpha_c = 1e-3) leaks more than 1%. I declared this a known limit. Please confirm that is acceptable.'}
- {'to': 'foreman', 'text': 'The output inverse psi_s = S_m^{-1}((f_i + f_g - delta_w)/(1 - delta_w)) is exact algebraically, but in double precision it is ill-conditioned near psi_s -> 0 or 1 (2.8e-4 error at psi_s = 0.9997). The fractions and phi round-trip to 1e-16. Tests should not read psi_s back from the fractions near walls.'}
- {'to': 'foreman', 'text': "Sources: I cite only murphy_2005_322a-c001 and massman_1998_f7c2-c001 and -c007, as the work order asks. The parts that are my own: the leak criterion against a gas gap with Hertz-Knudsen faces and the tail correction; the round-off positivity lower bound; my reading of the relaxed budget (which reproduces f_th = (eps_chi/15)^(1/3) as the g'-weighted share of the error); the exact chain-rule defect; the tau_m budgets; and the eps_leak = 0.01 reused from S048."}

