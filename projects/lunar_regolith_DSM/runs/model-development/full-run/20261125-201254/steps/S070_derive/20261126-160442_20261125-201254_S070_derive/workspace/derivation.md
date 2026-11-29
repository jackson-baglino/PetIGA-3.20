# 20261125-201254_S070_derive

Run `20261126-160442_20261125-201254_S070_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Retry of S069 with one change: S069 passed parsing and all units checks, but only 19 of 20 steps were checked by rerun. Give EVERY step its own small, self-contained, fast check that reruns alone; confirm all rerun before returning. Build on S050. (1) delta_a = 1e-5, one value for every alpha_c and T: floor on the clamped gas factor in vapor storage, vapor flux and latent-energy storage, at all times, both balances in divergence form. Note the larger bound for alpha_c >= 1e-3 only as a remark. (2) Upper bound from leakage through ice ell_p = 10 um (show ell_p scaling); lower bound from round-off. (3) eps_rho: 1% of d_0/R, R = 24 um; relaxed only where gas factor < f_th = (eps_chi/15)^(1/3); give the rho_v error there and why no output read there is affected. (4) Mass defect per step, assuming backward Euler with new-time coefficients (state it). Declare tau_m, the absolute tolerance on R_m, as a derived parameter with basis; do not scale equations. Derive R_e and phi-row tolerances only if an output bound needs them. (5) Output contract on S050 S12, f_ice0 per total volume, initial-ice loss a known limit with bound and xi_g scaling; exact inverse within stated round-off; each field's value in grains; product form of S_m. (6) Max, Min, Abs come from the grader: do not declare them; equal units via declared scales. Derived choices: eps_leak=0.01, eps_chi=0.04, f_th, delta_a, S_m form, clamped output gas factor. Cite only murphy_2005_322a-c001, massman_1998_f7c2-c001, -c007.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\psi_s$ | field psi_s(x,y,z,t): smoothed pore indicator of S050 S1 (time independent); physical everywhere | 1 | 1 | introduced |
| $\phi$ | field phi(x,y,z,t): ice phase field (S050); 0 inside grains | 1 | 0.5 | introduced |
| $\phi_t$ | field phi_t(x,y,z,t): auxiliary field equal to d(phi)/dt (S050); 0 inside grains | $\mathrm{s^{-1}}$ | 1e-05 | introduced |
| $\rho_v$ | field rho_v(x,y,z,t): vapor density per unit gas volume; frozen at rho_v0 inside grains (no meaning there); accuracy eps_rho only where w g_a >= f_th | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $T$ | field T(x,y,z,t): temperature, physical everywhere | $\mathrm{K}$ | 200 | introduced |
| $f_i$ | output ice volume fraction per total volume, f_ice(x,y,z,t) | 1 | 0.4 | introduced |
| $f_g$ | output gas volume fraction per total volume (clamped gas factor), f_gas(x,y,z,t) | 1 | 0.3 | introduced |
| $f_r$ | output grain volume fraction 1 - w, f_grain(x,y,z,t) | 1 | 0.3 | introduced |
| $\phi_0$ | initial phase field phi_0(x,y,z) | 1 | 0.5 | introduced |
| $f_{ice,0}$ | gridded initial ice volume fraction per total volume, f_ice0(x,y,z) (input) | 1 | 0.4 | introduced |
| $S_m(\psi_s)$ | clamped sharpening psi = S_m(psi_s), written in product form (S050 S1 equivalent) | 1 | 0.5 | introduced |
| $\psi$ | wall indicator S_m(psi_s) | 1 | 1 | introduced |
| $w$ | pore fraction delta_w + (1 - delta_w) psi (S050) | 1 | 1 | introduced |
| $g_a(\phi)$ | floored clamped gas factor Min(Max(1 - phi, delta_a), 1), used in vapor storage, vapor flux and latent storage | 1 | 0.5 | introduced |
| $g_c$ | clamped gas factor Min(Max(1 - phi, 0), 1) | 1 | 0.5 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density over flat ice m_w p_ice(T)/(k_B T), p_ice = exp(9.550426 - 5723.265/T + 3.53068 ln T - 0.00728332 T) Pa, claim murphy_2005_322a-c001 | $\mathrm{kg\,m^{-3}}$ | 6.1e-07 | introduced |
| $D_v(T)$ | vapor diffusivity in air 2.178e-5 m^2/s (p_0/p)(T/273.15 K)^1.81 at p = p_0 = 1 atm; law form claim massman_1998_f7c2-c001, coefficient 0.2178 cm^2/s and exponent 1.81 claim massman_1998_f7c2-c007 | $\mathrm{m^{2}\,s^{-1}}$ | 1.16e-05 | introduced |
| $d_0(T)$ | capillary length gamma_iv m_w/(rho_i k_B T) | $\mathrm{m}$ | 1.33e-09 | introduced |
| $\sigma_v(\rho_v,T)$ | vapor-availability factor of S039/S050 | 1 | 1 | introduced |
| $\epsilon_\rho(T)$ | allowed relative vapor-density error 0.01 d_0(T)/R_gt (1% of the Gibbs-Thomson signal at R_gt) | 1 | 5.5e-07 | introduced |
| $W$ | interface width (S050, value h) | $\mathrm{m}$ | 1.65e-07 | introduced |
| $a_{at}$ | anti-trapping coefficient 1/sqrt2 (S050) | 1 | 0.707 | introduced |
| $\rho_i$ | ice density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $\delta_w$ | storage-weight regularization of S050 (1e-6) | 1 | 1e-06 | introduced |
| $L_{sub}$ | latent heat of sublimation (parameters.json) | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $T_0$ | energy reference temperature, the run temperature (S050) | $\mathrm{K}$ | 200 | introduced |
| $C_g$ | volumetric heat capacity of pore air (S050) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.91e+03 | introduced |
| $c_i$ | ice specific heat (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 1.96e+03 | introduced |
| $\rho_r$ | grain density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 2.9e+03 | introduced |
| $c_r$ | grain specific heat (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 840 | introduced |
| $k_i$ | ice conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 2.29 | introduced |
| $k_a$ | air conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 0.02 | introduced |
| $k_r$ | grain conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.7 | introduced |
| $C$ | volumetric heat capacity w phi rho_i c_i + w(1-phi) C_g + (1-w) rho_r c_r (S050) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1e+06 | introduced |
| $k$ | conductivity w phi k_i + w(1-phi) k_a + (1-w) k_r (S050) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.2 | introduced |
| $\mathbf J$ | water flux per unit gas-weighted area (diffusion with g_a plus anti-trapping); the physical flux is psi J | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $R_m$ | water-balance residual | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 1e-14 | introduced |
| $R_e$ | energy-balance residual | $\mathrm{W\,m^{-3}}$ | 1e-08 | introduced |
| $\delta_a$ | floor on the clamped gas factor, 1e-5 for every alpha_c and T (derived choice) | 1 | 1e-05 | introduced |
| $\epsilon_{leak}$ | allowed leak flux through ice relative to the physical pore flux, 0.01 (S048 choice) | 1 | 0.01 | introduced |
| $\ell_p$ | pore-scale diffusion distance between ice surfaces and smallest ice thickness considered, 10 um (S048 A5) | $\mathrm{m}$ | 1e-05 | introduced |
| $\ell_k$ | kinetic length beta_sub D_v | $\mathrm{m}$ | 9.8e-05 | introduced |
| $\ell_{k,max}$ | largest kinetic length over the ranges, at T_hi and alpha_min | $\mathrm{m}$ | 0.00154 | introduced |
| $\beta_{sub}$ | Hertz-Knudsen coefficient sqrt(2 pi m_w/(k_B T))/alpha_c | $\mathrm{s\,m^{-1}}$ | 8.4 | introduced |
| $j_g$ | physical vapor flux across a gas pore between two kinetic ice surfaces | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $j_l$ | spurious leak flux through ice carried by the floor | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-10 | introduced |
| $\ell_{ice}$ | thickness of an ice body crossed by the leak | $\mathrm{m}$ | 1e-05 | introduced |
| $\Delta\rho$ | vapor-density difference driving both paths | $\mathrm{kg\,m^{-3}}$ | 1e-08 | introduced |
| $m_w$ | mass of a water molecule (parameters.json) | $\mathrm{kg}$ | 2.99e-26 | introduced |
| $k_B$ | Boltzmann constant (parameters.json) | $\mathrm{J\,K^{-1}}$ | 1.38e-23 | introduced |
| $T_{hi}$ | upper end of the temperature range, 273.15 K | $\mathrm{K}$ | 273 | introduced |
| $T_{lo}$ | lower end of the temperature range, 193.15 K | $\mathrm{K}$ | 193 | introduced |
| $\alpha_{min}$ | smallest condensation coefficient of the range, 1e-4 | 1 | 0.0001 | introduced |
| $\alpha_c$ | condensation coefficient (run condition) | 1 | 0.001 | introduced |
| $\epsilon_{mach}$ | IEEE double machine epsilon 2^-52 | 1 | 2.22e-16 | introduced |
| $R_{gt}$ | largest ice-disk radius read in the curvature test, 24 um (work order) | $\mathrm{m}$ | 2.4e-05 | introduced |
| $f_{th}$ | vapor-storage factor below which the rho_v accuracy is relaxed, (eps_chi/15)^(1/3) = 0.1387 (derived choice) | 1 | 0.139 | introduced |
| $\epsilon_\chi$ | 0.04 (S048 choice); here also the allowed share of eps_rho taken by the relaxed band | 1 | 0.04 | introduced |
| $\tau_m$ | absolute tolerance on the pointwise water residual: stop when \|R_A\| <= tau_m int N_A dV for every basis function A (derived parameter) | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 6.9e-14 | introduced |
| $\tau_{acc}$ | accuracy part of tau_m | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 4.7e-14 | introduced |
| $\tau_{ro}$ | round-off floor of the evaluated water residual | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 6.9e-14 | introduced |
| $\Delta t_{ro}$ | time step above which tau_ro exceeds tau_acc | $\mathrm{s}$ | 0.69 | introduced |
| $f_s$ | vapor-storage volume fraction of the domain V_s/\|Omega\| (evaluated from the initial state) | 1 | 0.3 | introduced |
| $V_s$ | vapor-storage volume, integral of w g_a over Omega | $\mathrm{m^{3}}$ | 3e-14 | introduced |
| $|\Omega|$ | volume of the computational domain | $\mathrm{m^{3}}$ | 1e-13 | introduced |
| $E$ | relative vapor-density error \|delta rho_v\|/rho_vs | 1 | 5e-07 | introduced |
| $\delta\rho_v$ | vapor-density error caused by the unconverged residual | $\mathrm{kg\,m^{-3}}$ | 3e-13 | introduced |
| $u$ | integration variable: gas factor 1 - phi across the interface | 1 | 0.1 | introduced |
| $\delta\bar U$ | error of the solvability-weighted interface supersaturation | 1 | 5e-07 | introduced |
| $\Delta t$ | time step | $\mathrm{s}$ | 1 | introduced |
| $T_{rmin}$ | lowest temperature in the simulated sample | $\mathrm{K}$ | 193 | introduced |
| $T_{rmax}$ | highest temperature in the simulated sample | $\mathrm{K}$ | 194 | introduced |
| $h$ | mesh spacing (0.16518 um, S050) | $\mathrm{m}$ | 1.65e-07 | introduced |
| $D_M$ | water-mass change over one step in a closed or periodic domain (the mass defect) | $\mathrm{kg}$ | 1e-25 | introduced |
| $\Sigma_R$ | sum over basis functions of the water residual R_A at the new time | $\mathrm{kg\,s^{-1}}$ | 1e-27 | introduced |
| $R_A$ | water residual tested with basis function N_A | $\mathrm{kg\,s^{-1}}$ | 1e-33 | introduced |
| $N_A$ | spline basis function (partition of unity) | 1 | 0.5 | introduced |
| $P_{def}$ | product-rule defect of the chain-rule storage, integral of w[Dg_a Drho_v + rho_v^{n+1}(g_a'(phi^{n+1}) Dphi - Dg_a)] | $\mathrm{kg}$ | 1e-22 | introduced |
| $K$ | 1 where phi crosses a kink of g_a (0 or 1 - delta_a) in the step, else 0 | 1 | 0 | introduced |
| $\mathcal M$ | total water mass, integral of w(rho_i phi + g_a rho_v) | $\mathrm{kg}$ | 1e-10 | introduced |
| $V_{loss}$ | initial ice volume lost by phi_0 = Min(1, f_ice0/w) | $\mathrm{m^{3}}$ | 1e-17 | introduced |
| $\xi_g$ | width of the wall indicator (S050, 0.7129 h) | $\mathrm{m}$ | 1.18e-07 | introduced |
| $A_{wet}$ | grain-wall area touched by initial ice | $\mathrm{m^{2}}$ | 1e-09 | introduced |
| $m$ | sharpening exponent ell_s/xi_g (5.457, S050) | 1 | 5.46 | introduced |
| $\rho_{v,0}$ | initial vapor-density field (input) | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $\boldsymbol\nu$ | outward unit normal of the domain boundary | 1 | 1 | introduced |
| $U$ | supersaturation rho_v/rho_vs - 1 | 1 | 0.005 | introduced |
| $\mathbf F_E$ | physical energy flux -k grad T + L_sub psi J | $\mathrm{W\,m^{-2}}$ | 1 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from $-80$ to $0\,^\circ$C with differences of order 1 K; $\alpha_c\in[10^{-4},1]$ (task.json, parameters.json).
- **A2.** A2: The S050 equation set and value rule are the base and are unchanged except where stated: $W=h=0.16518\,\mu$m, $\xi_g=0.7129h$, $\ell_s=3.89h$, $m=5.457$, $\delta_w=10^{-6}$.
- **A3.** A3: $\rho_{vs}=m_wp_{ice}(T)/(k_BT)$ with $p_{ice}$ from Murphy-Koop Eq. (7) (murphy_2005_322a-c001). $D_v=2.178\times10^{-5}\,\mathrm{m^2s^{-1}}\,(p_0/p)(T/273.15)^{1.81}$, with the law form from massman_1998_f7c2-c001 and the coefficient and exponent from -c007, at $p=p_0=1$ atm.
- **A4.** A4: Leak comparison: the leak through ice and the physical flux across a pore have the same driving density difference; ice bodies are at least $\ell_p=10\,\mu$m thick; the flux is isothermal to $O(\Delta T/T)$.
- **A5.** A5: Backward Euler with new-time coefficients: $F_0=-\sum_k\partial S/\partial u_k(u^{n+1})(u_k^{n+1}-u_k^n)/\Delta t$. Stopping rule $\|R_A\|\le\tau_m\int N_A\,dV$ for every basis function. The spline basis is a partition of unity. Closed or periodic boundaries for the defect identity.
- **A6.** A6: The vapor-density response to a residual is bounded by the larger of the local-storage and mass-mode responses (S9). Verified in 1D within a factor 2.01, and within 1.004 in the long-step regime $D_v\Delta t/h^2\gg1$ of this model.
- **A7.** A7: IEEE double precision, $\epsilon_{mach}=2^{-52}$. The $\phi$ dofs change in ulp steps. Residual round-off is dominated by the cancellation in $\nabla\rho_v$, of order $\epsilon_{mach}\rho_v/h$.
- **A8.** A8: $f_{ice,0}$ is per total volume, lies in $[0,1]$, and is 0 where the true pore indicator is 0. The flat-wall profile of S050 S1 is used, with wall curvature neglected.
- **A9.** A9: The Gibbs-Thomson solvability weight is $g'(\phi)\,d\phi$ (S041, S042 A4), with $\psi\approx1$ at the interface. $R_{gt}=24\,\mu$m is the largest disk radius read. $\epsilon_\chi=0.04$ and $\epsilon_{leak}=0.01$ (S048 choices).

## Derivation

### S1. Clamped gas factor with a floor

In S050 the vapor storage, the vapor flux and the latent storage all carry the factor $1-\phi$. This factor vanishes in ice, so the vapor equation degenerates there (S050 question 3), and it turns negative if $\phi$ overshoots 1. I clamp it to $[0,1]$ and then floor it at $\delta_a$. Since $\delta_a>0$, the two operations combine into one expression that equals $1-\phi$ exactly on $[0,1-\delta_a]$. The floor holds at all times.

$$
g_c=\min(\max(1-\phi,0),1),\qquad g_a=\max(g_c,\delta_a)=\min(\max(1-\phi,\delta_a),1)\in[\delta_a,1]
$$

*Uses:* given, A2. *Operation:* define $g_c$ and $g_a=\max(g_c,\delta_a)$; simplify the nested max/min. *Checked by:* `check_s1` in `scratch/check.py`: S1: max|Max(g_c,delta_a) - Min(Max(1-phi,delta_a),1)| = 0.0 ; range g_a = [1.0e-05, 1.000] ; max|g_a-(1-phi)| on [0,1-delta_a] = 0.0

### S2. Water balance with the floored gas factor

I put $g_a$ in place of $1-\phi$ in the vapor storage and in the diffusive flux of the S050 water balance. Everything else stays as in S050, including the anti-trapping flux. The equation is still $-\partial_t(\text{storage})-\nabla\cdot(\text{physical flux})$, so $F_1=\psi\mathbf J$. Where $g_a=1-\phi$, it is identical to S050.

$$
R_m=-\partial_t\big[w(\rho_i\phi+g_a\rho_v)\big]-\nabla\cdot(\psi\mathbf J)=0,\quad\mathbf J=-\frac{D_v(T)\,g_a}{T}\nabla(\rho_vT)+\sigma_va_{at}W(\rho_i-\rho_v)\phi_t\frac{\nabla\phi}{|\nabla\phi|}
$$

*Uses:* S1, given, A2. *Operation:* substitute $g_a$ for $1-\phi$ in S050 $R_m$ (storage and diffusive flux). *Checked by:* `check_s2` in `scratch/check.py`: S2: R_m(g_a -> 1-phi) - S050 R_m = 0 ; R_m = -d_t(storage) - d_x(flux): divergence form by construction

### S3. Energy balance with the same gas factor

The latent storage uses the same $g_a$ as the vapor storage, and the energy flux carries $L_{sub}\psi\mathbf J$ with the new $\mathbf J$. Then $R_e-L_{sub}R_m$ is still conduction plus the ice latent source, for any function $g_a(\phi)$. So the vapor floor stores no spurious heat beyond its own vapor.

$$
R_e=-\partial_t\big[C(T-T_0)+L_{sub}wg_a\rho_v\big]-\nabla\cdot\big(-k\nabla T+L_{sub}\psi\mathbf J\big)=0,\quad R_e-L_{sub}R_m=-\partial_t[C(T-T_0)]+L_{sub}\rho_i\partial_t(w\phi)+\nabla\cdot(k\nabla T)
$$

*Uses:* S2, given, A2. *Operation:* substitute $g_a$ in the S050 latent storage and flux; subtract $L_{sub}\times$S2. *Checked by:* `check_s3` in `scratch/check.py`: S3: (R_e - L_sub R_m) - [-d_t(C(T-T_0)) + L_sub rho_i d_t(w phi) + d_x(k d_x T)] = 0 (g_a an arbitrary function of phi)

### S4. Conservation and a storage that never vanishes

Both balances are pure divergence laws, so integrating over $\Omega$ leaves only boundary fluxes (requirement 4.3), as in S050 S6. The vapor storage coefficient is now bounded below by $\delta_w\delta_a$. The first-touch argument of S050 S7(iii) for $\rho_v\ge0$ still holds: at $\rho_v=0$ the term $w\rho_v\partial_tg_a$ vanishes, and the vapor row no longer degenerates where $\phi=1$.

$$
\frac{d}{dt}\int_\Omega w(\rho_i\phi+g_a\rho_v)\,dV=-\oint_{\partial\Omega}\psi\mathbf J\cdot\boldsymbol\nu\,dA,\qquad wg_a\ge\delta_w\delta_a>0
$$

*Uses:* S2, S3. *Operation:* integrate over $\Omega$ and apply the divergence theorem; bound $wg_a$ below. *Checked by:* `check_s4` in `scratch/check.py`: S4: periodic sample: sum d_x(psi J) dx = 4.1e-26 (scale 3.9e-10); sum d_x F_E dx = 3.5e-16 (scale 2.2e+00); min storage w g_a = 1.60e-02 >= delta_w delta_a = 1e-11

### S5. Leak through ice relative to the physical pore flux

Inside ice the floor leaves a vapor diffusivity $\delta_aD_v$, so vapor leaks through ice, which does not happen physically. Across a gas pore the physical flux passes two Hertz-Knudsen resistances $\beta_{sub}$ in series with diffusion over $\ell_p$. The leak has no kinetic resistance. With the same driving difference on both paths, the ratio follows.

$$
j_g=\frac{D_v\Delta\rho}{\ell_p+2\ell_k},\quad j_l=\frac{\delta_aD_v\Delta\rho}{\ell_{ice}},\quad\frac{j_l}{j_g}=\delta_a\frac{\ell_p+2\ell_k}{\ell_{ice}},\quad\ell_k=\beta_{sub}D_v
$$

*Uses:* S2, A4. *Operation:* series resistances $2\beta_{sub}+\ell_p/D_v$ for the pore; $\ell_{ice}/(\delta_aD_v)$ for the leak; divide. *Checked by:* `check_s5` in `scratch/check.py`: S5: j_gas = D*Delta_rho/(2*ell_k + ell_p) ; j_leak/j_gas - delta_a(ell_p+2 ell_k)/ell_ice = 0

### S6. Upper bound on the floor and its scaling with the pore length

I require $j_l/j_g\le\epsilon_{leak}$ for ice at least $\ell_p$ thick. $\ell_k\propto T^{1.31}/\alpha_c$ grows with $T$, so the worst case is $T_{hi}$ with $\alpha_{min}$. For $\ell_p\ll\ell_k$ the bound is $\epsilon_{leak}\ell_p/(2\ell_{k,max})$, linear in $\ell_p$. Remark only: for $\alpha_c\ge10^{-3}$ the bound is larger, $3.15\times10^{-4}$.

$$
\delta_a\le\epsilon_{leak}\frac{\ell_p}{\ell_p+2\ell_{k,max}},\quad\ell_{k,max}=\frac{\sqrt{2\pi m_w/(k_BT_{hi})}\,D_v(T_{hi})}{\alpha_{min}}=1.538\,\mathrm{mm}\ \Rightarrow\ \delta_a\le3.24\times10^{-5}\approx\frac{\epsilon_{leak}\ell_p}{2\ell_{k,max}}
$$

*Uses:* S5, A3, A4. *Operation:* set $\ell_{ice}=\ell_p$, require ratio $\le\epsilon_{leak}$, maximize $\ell_k$ over $T$ and $\alpha_c$. *Checked by:* `check_s6` in `scratch/check.py`: S6: ell_k increasing in T: True ; ell_k,max(273.15 K, 1e-4) = 1.5376e-03 m ; delta_a upper bound = 3.241e-05 ; at alpha_c>=1e-3: 3.149e-04 ; bound/ell_p for ell_p=1,10,100 um: ['3.251e+00', '3.241e+00', '3.149e+00'] ; leak ratio at delta_a=1e-5: 3.09e-03

### S7. Lower bound from round-off; the value 1e-5

In ice, where $\phi$ moves, its dof changes in ulp steps of at most $\epsilon_{mach}$. Mass conservation puts that ice mass $\rho_i\epsilon_{mach}$ into the floor vapor, so $\rho_v$ jumps by $\rho_i\epsilon_{mach}/\delta_a$. Keeping that jump below $\rho_{vs}$ at the coldest temperature gives the lower bound. One value, $\delta_a=10^{-5}$, lies between both bounds for every $\alpha_c$ and $T$. The jump is then 3.3% of $\rho_{vs}$ at 193 K, inside ice only.

$$
\delta_a\ge\frac{\epsilon_{mach}\rho_i}{\rho_{vs}(T_{lo})}=3.32\times10^{-7};\qquad\delta_a=10^{-5}\in[3.32\times10^{-7},\,3.24\times10^{-5}]
$$

*Uses:* S6, A7, A3. *Operation:* require $\rho_i\epsilon_{mach}/\delta_a\le\rho_{vs}(T_{lo})$; intersect with S6. *Checked by:* `check_s7` in `scratch/check.py`: S7: eps rho_i/rho_vs at 193.15, 233.15, 273.15 K = ['3.319e-07', '1.710e-09', '4.209e-11'] ; ulp below 1 = 1.11e-16 <= eps = 2.22e-16 ; window [3.32e-07, 3.24e-05] contains 1e-5: True ; one-ulp vapor jump in ice at delta_a=1e-5: 3.319e-02 (193 K), 4.21e-06 (273 K) of rho_vs

### S8. Target accuracy of the vapor density

The curvature test reads $\rho_v/\rho_{vs}-1=d_0/R$. Its smallest signal is at the largest disk, $R_{gt}=24\,\mu$m. I allow 1% of that signal as the relative error of $\rho_v$.

$$
\epsilon_\rho(T)=0.01\,\frac{d_0(T)}{R_{gt}}:\quad5.54\times10^{-7}\ (193.15\,\mathrm K),\quad3.92\times10^{-7}\ (273.15\,\mathrm K)
$$

*Uses:* A9, A3. *Operation:* definition; evaluate at the ends of the range. *Checked by:* `check_s8` in `scratch/check.py`: S8: d_0 = 1.3305e-09, 9.4084e-10 m ; eps_rho = 0.01 d_0/R = 5.5438e-07 (193.15 K), 3.9202e-07 (273.15 K)

### S9. How a residual becomes a vapor-density error

Linearized at fixed $\phi$, the vapor row is storage $wg_a/\Delta t$ plus diffusion. A residual of size $\le\tau_m$ is absorbed either by local storage (short steps) or as a uniform mass mode over the storage volume $V_s$ (long steps; summing the rows cancels the diffusion). I take the larger of the two responses as the estimate. A 1D test with interface profiles and adversarial residuals stays within a factor 2.01 of it, and within 1.004 in the long-step limit that applies here ($D_v\Delta t/h^2\sim4\times10^8$ per second).

$$
E(\mathbf x)\equiv\frac{|\delta\rho_v|}{\rho_{vs}}\le\frac{\tau_m\Delta t}{\rho_{vs}}\max\Big(\frac{1}{wg_a},\frac{|\Omega|}{V_s}\Big),\qquad V_s=\int_\Omega wg_a\,dV
$$

*Uses:* S2, A5, A6. *Operation:* local storage balance and the summed (mass-mode) rows; envelope tested numerically. *Checked by:* `check_s9` in `scratch/check.py`: S9: max |delta rho| / [tau dt max(1/(w g_a), |Omega|/V_s)] over residuals |r|<=tau: ice 0.3 dt 1e-03: 1.000, ice 0.3 dt 1e+00: 1.122, ice 0.3 dt 1e+02: 2.013, ice 0.3 dt 1e+06: 1.004, ice 0.7 dt 1e-03: 1.000, ice 0.7 dt 1e+00: 1.081, ice 0.7 dt 1e+02: 1.138, ice 0.7 dt 1e+06: 0.994

### S10. Accuracy tolerance and the relaxed region

I choose $\tau_{acc}$ so that both branches of S9 give $E\le\epsilon_\rho$ wherever $wg_a\ge f_{th}$. Here $f_s=V_s/|\Omega|$. Below $f_{th}$ (the ice side of the interface, and the wall layer) the error grows like $1/(wg_a)$. Its largest value, deep in ice, is $0.77\%$ of $\rho_{vs}$ at 193 K and $0.54\%$ at 273 K.

$$
\tau_{acc}=\frac{\epsilon_\rho\rho_{vs}\min(f_{th},f_s)}{\Delta t}\ \Rightarrow\ E\le\epsilon_\rho\ (wg_a\ge f_{th}),\quad E\le\frac{\epsilon_\rho f_{th}}{wg_a}\le\frac{\epsilon_\rho f_{th}}{\delta_a}=7.7\times10^{-3}\ (\text{ice},\,193\,\mathrm K)
$$

*Uses:* S9, S8. *Operation:* substitute $\tau_m=\tau_{acc}$ into S9. *Checked by:* `check_s10` in `scratch/check.py`: S10: T=193.15: tau_acc*dt = eps_rho f_th rho_vs = 4.727e-14 kg m^-3 (f_s>=f_th) ; E(g_a>=f_th) <= 5.54e-07 ; E(ice, g_a=delta_a) <= 7.688e-03 / T=273.15: 2.635e-10 kg m^-3 ; E <= 3.92e-07 ; E(ice) <= 5.436e-03

### S11. Weight of the relaxed band at the interface

$\rho_v$ acts on the interface only through the tilt $\lambda_cg'(\phi)U$. Its Gibbs-Thomson solvability weight is $g'(\phi)\,d\phi=30\phi^2(1-\phi)^2d\phi$, which integrates to 1. With $u=1-\phi$ and the band error $E\le\epsilon_\rho f/u$ from S10, the band adds at most $15f^3\epsilon_\rho$ to the interface supersaturation.

$$
|\delta\bar U_{band}|\le\int_0^{f}30u^2(1-u)^2\,\frac{\epsilon_\rho f}{u}\,du=\tfrac52\epsilon_\rho f^3(6-8f+3f^2)\le15f^3\epsilon_\rho
$$

*Uses:* S10, A9. *Operation:* integrate the band error against the solvability weight over $u\in(0,f)$; bound $(1-u)^2\le1$. *Checked by:* `check_s11` in `scratch/check.py`: S11: int_0^f 30u^2(1-u)^2 (eps f/u) du = 5*epsilon*f**3*(3*f**2 - 8*f + 6)/2 ; 15 f^3 eps - integral = -5*epsilon*f**4*(3*f - 8)/2 >= 0 on (0,1]: True

### S12. The threshold f_th

I let the band take at most the share $\epsilon_\chi$ of the accuracy budget. Setting $15f_{th}^3=\epsilon_\chi$ gives the threshold. The interface then sees at most $(1+\epsilon_\chi)\epsilon_\rho$: $\epsilon_\rho$ from the region outside the band, where $E\le\epsilon_\rho$, and $\epsilon_\chi\epsilon_\rho$ from the band.

$$
15f_{th}^3=\epsilon_\chi\ \Rightarrow\ f_{th}=\Big(\frac{\epsilon_\chi}{15}\Big)^{1/3}=0.1387,\qquad|\delta\bar U|\le(1+\epsilon_\chi)\,\epsilon_\rho
$$

*Uses:* S11, A9. *Operation:* set $15f^3=\epsilon_\chi$ and solve. *Checked by:* `check_s12` in `scratch/check.py`: S12: f_th = (0.04/15)^(1/3) = 0.13867 ; 15 f_th^3 = 0.0400 = eps_chi ; exact band weight 1-g(1-f_th) = 0.0214

### S13. No output read in the relaxed region is affected

The fractions $f_i,f_g,f_r$ depend only on $\phi$ and $\psi_s$. $T$ sees the band error only through the latent storage $L_{sub}wg_a\delta\rho_v\le L_{sub}\epsilon_\rho f_{th}\rho_{vs}$, a temperature change below $4.1\times10^{-10}$ K. The interface sees at most $\epsilon_\chi\epsilon_\rho$ (S12), so interface speed and the vapor at rest in the gas are unaffected beyond that. The contract reads $\rho_v$ only where $wg_c\ge f_{th}$, where $E\le\epsilon_\rho$. There is no vapor in ice physically.

$$
\frac{L_{sub}\,wg_a|\delta\rho_v|}{\rho_ic_i}\le\frac{L_{sub}\epsilon_\rho f_{th}\rho_{vs}}{\rho_ic_i}\le4.1\times10^{-10}\,\mathrm K;\qquad\frac{\partial(f_i,f_g,f_r)}{\partial\rho_v}=0
$$

*Uses:* S10, S12, S3. *Operation:* bound each output's dependence on $\delta\rho_v$ in the band. *Checked by:* `check_s13` in `scratch/check.py`: S13: T=193.15: latent-storage error 1.34e-07 J m^-3 -> dT 7.4e-14 K ; T=273.15: latent-storage error 7.46e-04 J m^-3 -> dT 4.1e-10 K ; f_i, f_g depend on (phi, psi_s) only: True

### S14. Round-off floor and the tolerance tau_m

The evaluated residual cannot fall below the cancellation error of $\nabla\rho_v$ from spline dofs. That error is about $\epsilon_{mach}\rho_v/h$ (measured at 0.73 of this), which gives a residual floor $\epsilon_{mach}D_v\rho_{vs}/h^2$. The tolerance is the larger of the accuracy value and this floor, with $T_{rmin}$ for the accuracy part (the product $d_0\rho_{vs}$ rises with $T$) and $T_{rmax}$ for the floor. The floor binds for $\Delta t>\Delta t_{ro}$, which is 0.69 s at 193 K and 0.31 s at 273 K. Above that, S10 guarantees only $E\le\epsilon_\rho\Delta t/\Delta t_{ro}$ (open question).

$$
\tau_{ro}=\frac{\epsilon_{mach}D_v(T_{rmax})\rho_{vs}(T_{rmax})}{h^2},\quad\tau_m=\max(\tau_{acc},\tau_{ro}),\quad\Delta t_{ro}=\frac{\epsilon_\rho f_{th}h^2}{\epsilon_{mach}D_v}=0.69\,\mathrm s\ (193\,\mathrm K),\ 0.31\,\mathrm s\ (273\,\mathrm K)
$$

*Uses:* S10, A7. *Operation:* floating-point estimate of the residual; take the max with $\tau_{acc}$. *Checked by:* `check_s14` in `scratch/check.py`: S14: gradient round-off / (eps rho/h) max = 0.73 ; tau_ro = 6.88e-14 kg m^-3 s^-1 ; tau_acc = 4.73e-14/dt ; dt_ro = 0.69 s (193 K) ; dt_ro(273 K) = 0.31 s

### S15. Mass defect per step, backward Euler with new-time coefficients

I assume backward Euler, with the storage differentiated by the chain rule and every coefficient of $\dot\phi$ and $\dot\rho_v$ evaluated at $t^{n+1}$. Summing the tested residuals uses the partition of unity, so the flux terms cancel on closed or periodic boundaries. The bilinear term $g_a\rho_v$ leaves a product defect, and a kink term appears where $\phi$ crosses a kink of $g_a$. The $\rho_i\phi$ term is linear and leaves none. With the storage written as a difference quotient, $P_{def}=0$.

$$
D_M\equiv\mathcal M^{n+1}-\mathcal M^n=-\Delta t\,\Sigma_R-P_{def},\quad P_{def}=\int_\Omega w\big[\Delta g_a\Delta\rho_v+\rho_v^{n+1}\big(g_a'(\phi^{n+1})\Delta\phi-\Delta g_a\big)\big]dV
$$

*Uses:* S2, S1, A5. *Operation:* sum $R_A$ over $A$; compare $\Delta t\,F_0$ with $\Delta\mathcal M$ (identity $g_1\Delta\rho+\rho_1g'\Delta\phi=\Delta(g\rho)+\Delta g\Delta\rho+\rho_1(g'\Delta\phi-\Delta g)$). *Checked by:* `check_s15` in `scratch/check.py`: S15: symbolic identity residual = 0 ; pointwise dS + dt F0 + P_def, max rel = 2.7e-16

### S16. Bound on the per-step mass defect

The stopping rule $|R_A|\le\tau_m\int N_A\,dV$ gives $|\Sigma_R|\le\tau_m|\Omega|$. $g_a$ is 1-Lipschitz with slope 0 or $-1$, so each part of $P_{def}$ is at most $|\Delta\phi|$ times $|\Delta\rho_v|$, or times $\rho_v^{n+1}$ at kink crossings. Relative to the ice mass moved, $\rho_i|\Delta\phi|$, this is at most $1.1\times10^{-5}$ at 273 K. I derive no tolerance on $R_e$ or on the $\phi$ row: no output bound here needs one.

$$
|D_M|\le\Delta t\,\tau_m|\Omega|+\int_\Omega w|\Delta\phi|\big(|\Delta\rho_v|+\rho_v^{n+1}K\big)\,dV
$$

*Uses:* S15, A5. *Operation:* triangle inequality with $|\Delta g_a|\le|\Delta\phi|$ and $|g_a'\Delta\phi-\Delta g_a|\le|\Delta\phi|K$. *Checked by:* `check_s16` in `scratch/check.py`: S16: |P| <= |dphi|(|drho| + rho K) on 20000 random steps: True ; max |P|/bound = 1.000 ; |P|/(rho_i|dphi|) <= 1.1e-05 at 273 K

### S17. Output fractions with the clamped gas factor

Building on S050 S12, I clamp $\phi$ for output only, so the fractions stay in $[0,1]$ and sum to 1 even if $\phi$ overshoots numerically. The output gas factor is the clamped $g_c$, not the floored $g_a$, so ice reports no gas.

$$
f_i=w\min(\max(\phi,0),1),\quad f_g=w\min(\max(1-\phi,0),1),\quad f_r=1-w,\quad f_i+f_g+f_r=1
$$

*Uses:* S1, given. *Operation:* evaluate the S050 S12 fractions with $g_c$. *Checked by:* `check_s17` in `scratch/check.py`: S17: max|f_i+f_g+f_r-1| = 1.1e-16 ; all fractions in [0,1]: True

### S18. Product form of S_m

The S050 sum form $\tfrac12A-\tfrac12B+\tfrac12$ loses all relative accuracy for small $\psi$ through cancellation. The product form is equal on every branch: for $\psi_s\le\tfrac12$ the second factor is $\tfrac12$, and for $\psi_s\ge\tfrac12$ the first factor is 1. It gives $\psi$ to full relative precision in the wall layer, where $\psi$ weights the fluxes, and $S_m(0)=0$ exactly.

$$
S_m(\psi_s)=\big(2\min(\max(\psi_s,0),\tfrac12)\big)^m\Big(1-\tfrac12\big(2-2\max(\min(\psi_s,1),\tfrac12)\big)^m\Big)
$$

*Uses:* given, A2. *Operation:* factor the two branches of S050 $S_m$ into one product. *Checked by:* `check_s18` in `scratch/check.py`: S18: max|sum form - product form| = 1.1e-16 ; rel. error at psi_s=0.2,0.05,0.01: sum ['3.3e-15', '6.4e-12', '1.6e-08'], product ['0.0e+00', '0.0e+00', '0.0e+00'] ; S(0)=0, S(1)=1

### S19. Exact inverse and its round-off

The map back is exact for $\phi,\psi_s\in[0,1]$, and $S_m^{-1}$ has the same product form with exponent $1/m$. In floating point, $\phi$ and $\psi$ come back within $4\epsilon_{mach}$. $\psi_s$ comes back within $4\epsilon_{mach}/(m\min(\psi,1-\psi))$ inside the profile. At the flat ends of $S_m$ (deep pore, deep grain) the error is limited only by the Hölder bound $\tfrac12(8\epsilon_{mach})^{1/m}=9.9\times10^{-4}$. There $\psi$, the fractions and $w$ are still exact to $4\epsilon_{mach}$.

$$
w=f_i+f_g,\ \phi=\frac{f_i}{w},\ \psi=\frac{w-\delta_w}{1-\delta_w},\ \psi_s=(2\min(\psi,\tfrac12))^{1/m}\big(1-\tfrac12(2-2\max(\psi,\tfrac12))^{1/m}\big);\ |\delta\phi|,|\delta\psi|\le4\epsilon_{mach},\ |\delta\psi_s|\le\tfrac12(8\epsilon_{mach})^{1/m}
$$

*Uses:* S17, S18. *Operation:* invert $w$, the ice share and $S_m$; propagate an absolute error $\le4\epsilon_{mach}$ through $\tfrac12(2u)^{1/m}$. *Checked by:* `check_s19` in `scratch/check.py`: S19: max|dpsi|/(4 eps) = 0.125 ; max|dpsi_s| / [0.5 (8 eps)^(1/m) = 9.90e-04] = 0.602 ; on 1e-3<psi<1-1e-3: max|dpsi_s| / [4 eps/(m min(psi,1-psi))] = 0.262 ; max|dphi|/(4 eps) = 0.125 ; samples 30000

### S20. Initial ice per total volume and its known loss

With $f_{ice,0}$ per total volume, $\phi_0=\min(1,f_{ice,0}/w)$ places $wφ_0=\min(w,f_{ice,0})$ of ice. Where $w<f_{ice,0}$ (pore side of a wall), ice is lost. On the flat-wall profile of S050 S1, $1-w=\tfrac12(1-\delta_w)e^{-d/\xi_g}$ in the pore, so the loss per wetted wall area is at most $(1-\delta_w)\xi_g/2$. The bound is reached when ice fills the pore at the wall. It is linear in $\xi_g$ and vanishes as $\xi_g\to0$.

$$
\phi_0=\min\Big(1,\frac{f_{ice,0}}{w}\Big),\qquad V_{loss}=\int_\Omega\max(0,f_{ice,0}-w)\,dV\le(1-\delta_w)\frac{\xi_g}{2}A_{wet}
$$

*Uses:* S17, S18, A8. *Operation:* integrate $\max(0,f_{ice,0}-w)\le H(1-w)$ across a flat wall. *Checked by:* `check_s20` in `scratch/check.py`: S20: initial-ice loss per wall area / ((1-delta_w) xi_g/2) for xi_g = 0.5, 1, 2 x value rule: ['1.000', '1.000', '1.000'] ; phi_0 = Min(1, f/w) <= 1 and in [0,1] for f in [0,1]: True

### S21. Value of each field in grains

Deep in a grain, $\psi\to0$ and $w\to\delta_w$. $\psi_s$ (filtered mask) and $T$ (conduction through $k_r$) are physical. $\phi=0$ (because $f_{ice,0}=0$ there), $\phi_t=0$ and $\rho_v=\rho_{v,0}$ are frozen by the rate factor $\psi/w$, which falls to $\tfrac12$ at $13.1\,\xi_g$ and $10^{-3}$ at $20\,\xi_g$. They have no meaning there. $g_a=1$ because $\phi=0$. Outputs: $f_i=0$, $f_g=w\approx\delta_w$, $f_r=1-w$.

$$
\text{grain: }\psi\to0,\ w\to\delta_w,\ \phi=\phi_t=0,\ \rho_v=\rho_{v,0},\ g_a=1,\ f_i=0,\ f_g=w,\ f_r=1-w;\ T,\psi_s\ \text{physical}
$$

*Uses:* S1, S17, S18, given. *Operation:* evaluate the profile and the fields at depths $1$ to $20\,\xi_g$ inside a grain. *Checked by:* `check_s21` in `scratch/check.py`: S21: d=-1xi: psi=1.84e-01 w=1.84e-01 psi/w=1.00e+00 | d=-5xi: psi=3.37e-03 psi/w=1.00e+00 | d=-13.1xi: psi=1.02e-06 w=2.02e-06 psi/w=5.06e-01 f_g=2.02e-06 | d=-20xi: psi=1.03e-09 w=1.00e-06 psi/w=1.03e-03 f_g=1.00e-06 f_r=0.999999 g_a(phi=0)=1

### S22. Units of every entry

Every term in each entry has the same units. $R_m$ is in kg m$^{-3}$ s$^{-1}$ and $R_e$ in W m$^{-3}$. $\tau_m$ is in kg m$^{-3}$ s$^{-1}$, $\ell_{k,max}$ in m, the defect relation in kg and $V_{loss}$ in m$^3$. The $\delta_a$ bounds, $\epsilon_\rho$, $f_{th}$, $g_a$ and the output relations are dimensionless. Max, Min and Abs compare quantities of equal units only.

$$
[R_m]=\mathrm{kg\,m^{-3}s^{-1}},\ [R_e]=\mathrm{W\,m^{-3}},\ [\tau_m]=\mathrm{kg\,m^{-3}s^{-1}},\ [D_M]=\mathrm{kg},\ [V_{loss}]=\mathrm m^3,\ [\delta_a]=[\epsilon_\rho]=[f_{th}]=1
$$

*Uses:* S2, S3, S6, S7, S14, S15, S20. *Operation:* pint evaluation of each term. *Checked by:* `check_s22` in `scratch/check.py`: S22: R_m: ok kilogram / meter ** 3 / second ; R_e: ok kilogram / meter / second ** 3 ; tau_m: ok kilogram / meter ** 3 / second ; ell_kmax: ok meter ; defect: ok kilogram ; V_loss: ok meter ** 3 ; delta_a bounds, eps_rho: ok dimensionless

### S23. Collected result

I collect the changed balances (S2, S3) and the relations S1, S6, S7, S8, S12, S14, S15 and S17-S20 into one tuple. The other S050 equations ($R_{\psi_s}$, $R_{\phi_t}$, $R_\phi$ and the coefficient relations) are unchanged. The check builds the tuple, prints it without sqrt or pi, parses it back and finds every difference zero, with no undeclared names.

$$
(R_m,R_e,R_{g_a},R_{\delta_a},B_{\delta_a}^{up},R_{\ell_k},B_{\delta_a}^{lo},R_{\epsilon_\rho},R_{f_{th}},R_{\tau_m},R_{D_M},R_{f_i},R_{f_g},R_{f_r},R_{\phi_0},B_{loss},R_{S_m},R_{\psi_s}^{-1},R_\phi^{-1})=0\ \text{(bounds}\le0)
$$

*Uses:* S1, S2, S3, S6, S7, S8, S12, S14, S15, S17, S18, S19, S20. *Operation:* collect. *Checked by:* `check_result` in `scratch/check.py`: RESULT: len 19 ; parsed minus built: [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0] ; undeclared: [] ; sqrt/pi in text: False ; chars 4859

## Result

$$
\begin{aligned}&R_m=-\partial_t\big[w(\rho_i\phi+g_a\rho_v)\big]-\nabla\cdot(\psi\mathbf J)=0,\quad \mathbf J=-\tfrac{D_v(T)g_a}{T}\nabla(\rho_vT)+\sigma_va_{at}W(\rho_i-\rho_v)\phi_t\tfrac{\nabla\phi}{|\nabla\phi|},\\&R_e=-\partial_t\big[C(T-T_0)+L_{sub}wg_a\rho_v\big]-\nabla\cdot(-k\nabla T+L_{sub}\psi\mathbf J)=0,\quad g_a=\min(\max(1-\phi,\delta_a),1),\\&\delta_a=10^{-5},\ \delta_a\le\epsilon_{leak}\tfrac{\ell_p}{\ell_p+2\ell_{k,max}},\ \ell_{k,max}=\tfrac{\sqrt{2\pi m_w/(k_BT_{hi})}D_v(T_{hi})}{\alpha_{min}},\ \delta_a\ge\tfrac{\epsilon_{mach}\rho_i}{\rho_{vs}(T_{lo})},\\&\epsilon_\rho=0.01\tfrac{d_0}{R_{gt}},\ f_{th}^3=\tfrac{\epsilon_\chi}{15},\ \tau_m=\max\Big(\tfrac{\epsilon_\rho\rho_{vs}(T_{rmin})\min(f_{th},f_s)}{\Delta t},\tfrac{\epsilon_{mach}D_v\rho_{vs}(T_{rmax})}{h^2}\Big),\ D_M=-\Delta t\Sigma_R-P_{def},\\&f_i=w\min(\max(\phi,0),1),\ f_g=w\min(\max(1-\phi,0),1),\ f_r=1-w,\ \phi_0=\min(1,f_{ice,0}/w),\ V_{loss}\le(1-\delta_w)\tfrac{\xi_g}{2}A_{wet},\\&S_m=(2\min(\max(\psi_s,0),\tfrac12))^m\big(1-\tfrac12(2-2\max(\min(\psi_s,1),\tfrac12))^m\big),\ \psi_s=S_m^{-1}\Big(\tfrac{f_i+f_g-\delta_w}{1-\delta_w}\Big),\ \phi=\tfrac{f_i}{f_i+f_g}\end{aligned}
$$

Graded SymPy form:

```
(-Derivative((delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*(rho_i*phi(x, y, z, t) + g_a(phi(x, y, z, t))*rho_v(x, y, z, t)), t) - Derivative((W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), x)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - D_v(T(x, y, z, t))*g_a(phi(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), x)/T(x, y, z, t))*S_sh(psi_s(x, y, z, t)), x) - Derivative((W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), y)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - D_v(T(x, y, z, t))*g_a(phi(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), y)/T(x, y, z, t))*S_sh(psi_s(x, y, z, t)), y) - Derivative((W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), z)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - D_v(T(x, y, z, t))*g_a(phi(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), z)/T(x, y, z, t))*S_sh(psi_s(x, y, z, t)), z), -Derivative(L_sub*(W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), x)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - D_v(T(x, y, z, t))*g_a(phi(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), x)/T(x, y, z, t))*S_sh(psi_s(x, y, z, t)) - (k_a*(1 - phi(x, y, z, t))*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t))) + k_i*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*phi(x, y, z, t) + k_r*(-delta_w - (1 - delta_w)*S_sh(psi_s(x, y, z, t)) + 1))*Derivative(T(x, y, z, t), x), x) - Derivative(L_sub*(W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), y)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - D_v(T(x, y, z, t))*g_a(phi(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), y)/T(x, y, z, t))*S_sh(psi_s(x, y, z, t)) - (k_a*(1 - phi(x, y, z, t))*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t))) + k_i*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*phi(x, y, z, t) + k_r*(-delta_w - (1 - delta_w)*S_sh(psi_s(x, y, z, t)) + 1))*Derivative(T(x, y, z, t), y), y) - Derivative(L_sub*(W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), z)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - D_v(T(x, y, z, t))*g_a(phi(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), z)/T(x, y, z, t))*S_sh(psi_s(x, y, z, t)) - (k_a*(1 - phi(x, y, z, t))*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t))) + k_i*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*phi(x, y, z, t) + k_r*(-delta_w - (1 - delta_w)*S_sh(psi_s(x, y, z, t)) + 1))*Derivative(T(x, y, z, t), z), z) - Derivative(L_sub*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*g_a(phi(x, y, z, t))*rho_v(x, y, z, t) + (-T_0 + T(x, y, z, t))*(C_g*(1 - phi(x, y, z, t))*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t))) + c_i*rho_i*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*phi(x, y, z, t) + c_r*rho_r*(-delta_w - (1 - delta_w)*S_sh(psi_s(x, y, z, t)) + 1)), t), g_a(phi(x, y, z, t)) - Min(1, Max(delta_a, 1 - phi(x, y, z, t))), delta_a - 1.0e-5, delta_a - ell_p*eps_leak/(2*ell_kmax + ell_p), ell_kmax - 2.506628274631*(m_w/(T_hi*k_B))**(1/2)*D_v(T_hi)/alpha_min, -delta_a + eps_mach*rho_i/rho_vs(T_lo), eps_rho(T(x, y, z, t)) - 0.01*d_0(T(x, y, z, t))/R_gt, -eps_chi/15 + f_th**3, tau_m - Max(eps_rho(T_rmin)*rho_vs(T_rmin)*Min(f_s, f_th)/Delta_t, eps_mach*D_v(T_rmax)*rho_vs(T_rmax)/h_m**2), D_M + Delta_t*Sigma_R + P_def, -(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*Min(1, Max(0, phi(x, y, z, t))) + f_ice(x, y, z, t), -(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*Min(1, Max(0, 1 - phi(x, y, z, t))) + f_gas(x, y, z, t), delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)) + f_grain(x, y, z, t) - 1, phi_0(x, y, z) - Min(1, f_ice0(x, y, z)/(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, 0)))), -A_wet*xi_g*(1 - delta_w)/2 + V_loss, -(2*Min(1/2, Max(0, psi_s(x, y, z, t))))**m_sh*(1 - (2 - 2*Max(1/2, Min(1, psi_s(x, y, z, t))))**m_sh/2) + S_sh(psi_s(x, y, z, t)), -(2*Min(1/2, (-delta_w + f_gas(x, y, z, t) + f_ice(x, y, z, t))/(1 - delta_w)))**(1/m_sh)*(1 - (2 - 2*Max(1/2, (-delta_w + f_gas(x, y, z, t) + f_ice(x, y, z, t))/(1 - delta_w)))**(1/m_sh)/2) + psi_s(x, y, z, t), phi(x, y, z, t) - f_ice(x, y, z, t)/(f_gas(x, y, z, t) + f_ice(x, y, z, t)))
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Vapor mass stored inside ice by the floor (kept in the model) | $\delta_a\rho_{vs}/\rho_i\le10^{-5}\cdot4.85\times10^{-3}/919=5.3\times10^{-11}$ of the ice mass at 273 K. It is part of the conserved $\mathcal M$, so conservation stays exact. |
| Leak flux through ice (kept) | At $\delta_a=10^{-5}$ it is $3.1\times10^{-3}$ of the pore flux for 10 $\mu$m ice at $\alpha_c=10^{-4}$, 273 K (S6). It scales as $1/\ell_{ice}$ and reaches 1% for ice 3.1 $\mu$m thick. For $\alpha_c\ge10^{-3}$ it is ten times smaller. |
| Temperature dependence of the flux in the leak estimate | The isothermal estimate in S5 drops $\nabla T/T$ terms of relative size $\Delta T/T\le1/193=5\times10^{-3}$. |
| Latent-heat error of the relaxed vapor band | Below $4.1\times10^{-10}$ K (S13). |
| Wall curvature in the initial-ice loss | Relative correction $O(\xi_g\kappa_g)\approx0.05$ at $\kappa_g=1/(2.5\,\mu$m$)$. The bound remains linear in $\xi_g$. |
| Envelope factor in S9 | Up to 2.01 at intermediate $D_v\Delta t/h^2\sim10^2$, and 1.004 for the physical $D_v\Delta t/h^2\ge10^8$. At worst it doubles $E$ where $\Delta t$ is far below $10^{-6}$ s, which does not occur. |
| Product-rule mass defect $P_{def}$ (kept as a formula) | At most $1.1\times10^{-5}$ of the ice mass moved per step at 273 K (S16). It vanishes if the storage is evaluated as a difference quotient. |
| Ulp transfer of ice mass into vapor at moving interfaces | $\rho_i\epsilon_{mach}/(wg_a\rho_{vs})$: at most $2.4\times10^{-6}$ for $wg_a\ge f_{th}$ at 193 K. This is compared with $U\sim10^{-3}$ there, since the curvature test is at rest, where the $\phi$ dofs stop changing. |

## Questions

- {'to': 'foreman', 'text': 'Round-off floor of tau_m (S14): the absolute water-residual tolerance that gives eps_rho accuracy, tau_acc = eps_rho rho_vs min(f_th, f_s)/dt, is below the round-off floor eps_mach D_v rho_vs/h^2 once dt > dt_ro, which is 0.69 s at 193 K and 0.31 s at 273 K at h = 0.165 um. I declared tau_m = Max(tau_acc, tau_ro). Where the floor binds, S10 guarantees only E <= eps_rho dt/dt_ro. Options: (a) end every curvature-test run with steps dt <= dt_ro; (b) accept the looser accuracy for long steps; (c) ask for a statistical bound, since floor noise is uncorrelated between nodes and its mass-mode part shrinks like 1/sqrt(N). Which should the model and tests use?'}
- {'to': 'foreman', 'text': 'tau_m contains f_s = V_s/\|Omega\|, the vapor-storage fraction of the domain, which the work order did not name. Without it, a residual absorbed as a uniform mass mode can exceed eps_rho in the gas by \|Omega\|/V_s (S9, 1D test). f_s is computed from the initial state. Please confirm this addition.'}
- {'to': 'foreman', 'text': 'Mass defect (S15): with new-time coefficients and chain-rule storage, the per-step defect is -dt Sigma_R - P_def. P_def vanishes if the code generator evaluates the storage as (S(u^{n+1}) - S(u^n))/dt. Which form does the generator use? It decides whether P_def enters the conservation-test tolerance.'}
- {'to': 'foreman', 'text': 'Choices to confirm: eps_chi = 0.04 is reused as the share of eps_rho allowed to the relaxed band (S12), which gives f_th = (eps_chi/15)^(1/3); R_gt = 24 um is taken as the largest disk radius read in the curvature test. The S069 answer is not in my inputs, so this retry was rebuilt from the work-order statement and S050; I cannot compare it with S069 step by step.'}

