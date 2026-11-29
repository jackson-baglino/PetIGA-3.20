# 20261125-201254_S069_derive

Run `20261126-155126_20261125-201254_S069_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Self-contained step: S063-S068 failed and left no output; all you need is here. Build on S050's equations. Check each item before use. (1) delta_a: a floor on the clamped gas factor in vapor storage, vapor flux and latent-energy storage, at all times, keeping both balances in divergence form. (2) Upper bound from vapor leaking through ice of thickness ell_p = 10 um (pore scale of 5-100 um grains; show ell_p scaling); lower bound from round-off of the bulk-ice vapor column. (3) eps_rho: required relative rho_v accuracy, 1% of d_0/R, R = 24 um (half the 48 um sample width). Relax it only where the gas factor is below f_th, a derived choice; give the rho_v error there and why no output read there is affected. (4) Mass defect per step under the chain rule with new-time coefficients; bound it against 4.3. Give f_th and delta_a_min under absolute and relative residual tests, pick the route safe under both, and declare the required tolerance, well above round-off. (5) Output contract on S050 S12, f_ice0 per total volume; initial-ice loss a known limit, with bound and xi_g scaling. Exact inverse within stated round-off; each field's value in grains. Use an S_m form whose accuracy does not depend on term order; check the printed form. (6) Max, Min, Abs come from the grader: do not declare them; give their arguments equal units via declared scales. eps_leak=0.01, eps_chi=0.04 are labeled derived choices. Cite only quote-checked claims in your S055, S060, S061 inputs, by listed ids.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\phi$ | field phi(x,y,z,t): ice phase field (S050); 0 inside grains | 1 | 0.5 | introduced |
| $\phi_t$ | field phi_t(x,y,z,t): auxiliary field equal to d(phi)/dt (S050); 0 inside grains | $\mathrm{s^{-1}}$ | 1e-05 | introduced |
| $\rho_v$ | field rho_v(x,y,z,t): vapor density per unit gas volume (S050); in grains it keeps its initial value and has no meaning | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $T$ | field T(x,y,z,t): temperature, physical everywhere (S050) | $\mathrm{K}$ | 200 | introduced |
| $\psi_s$ | field psi_s(x,y,z,t): smoothed pore indicator (S050 S1), physical everywhere, about 0 deep in grains | 1 | 1 | introduced |
| $S_m(\psi_s)$ | sharpened wall indicator psi = S_m(psi_s), written here in a product form whose round-off does not depend on term order | 1 | 0.5 | introduced |
| $g_a(\phi)$ | floored, clamped gas factor delta_a + (1-delta_a) Min(Max(1-phi,0),1) | 1 | 0.5 | introduced |
| $g_c$ | clamped gas factor Min(Max(1-phi,0),1), with no floor (used in the outputs) | 1 | 0.5 | introduced |
| $w$ | pore weight delta_w + (1-delta_w) S_m(psi_s) (S050) | 1 | 1 | introduced |
| $\psi$ | sharpened wall indicator S_m(psi_s) (S050) | 1 | 1 | introduced |
| $\mathbf J$ | water flux per unit gas-weighted area; diffusion part now carries g_a (S050 with the floor) | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $D_v(T)$ | vapor diffusivity in air, 2.178e-5 m^2/s (101325 Pa/p)(T/273.15 K)^1.81, Massman 1998, claims massman_1998_f7c2-c001 and -c007 | $\mathrm{m^{2}\,s^{-1}}$ | 1.16e-05 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density m_w p_ice(T)/(k_B T), p_ice from Murphy and Koop 2005 Eq. (7), claim murphy_2005_322a-c001 | $\mathrm{kg\,m^{-3}}$ | 6.15e-07 | introduced |
| $d_0(T)$ | capillary length gamma_iv m_w/(rho_i k_B T) (parameters.json) | $\mathrm{m}$ | 1.33e-09 | introduced |
| $\sigma_v(\rho_v,T)$ | vapor-availability factor of S039, Min(1, rho_v/(eps_v rho_vs)) | 1 | 1 | introduced |
| $\delta_a$ | floor on the clamped gas factor; chosen value 1e-5 | 1 | 1e-05 | introduced |
| $\delta_{a,max}$ | upper bound on delta_a from vapor leaking through ice of thickness ell_p, 3.24e-5 | 1 | 3.24e-05 | introduced |
| $\delta_{a,min}$ | lower bound on delta_a, the larger of the round-off bound of the bulk-ice vapor column and the absolute-test bound; 3.32e-7 | 1 | 3.32e-07 | introduced |
| $\epsilon_{leak}$ | derived choice: allowed ratio of the leak flux through ice to the physical pore-scale transfer, 0.01 | 1 | 0.01 | introduced |
| $\epsilon_\chi$ | derived choice: allowed fractional increase of the Gibbs-Thomson error budget from the relaxed region, 0.04 | 1 | 0.04 | introduced |
| $\ell_p$ | pore-scale length: ice thickness and gas gap, 10 um (S048 A5; pore scale of 5-100 um grains) | $\mathrm{m}$ | 1e-05 | introduced |
| $\ell_{ice}$ | thickness of an ice layer separating two gas regions | $\mathrm{m}$ | 1e-05 | introduced |
| $\ell_k$ | kinetic length beta_sub D_v | $\mathrm{m}$ | 9.8e-05 | introduced |
| $\ell_{k,max}$ | largest kinetic length over the ranges, at T_hi and alpha_cmin: 1.54e-3 m | $\mathrm{m}$ | 0.00154 | introduced |
| $\alpha_{c,min}$ | smallest condensation coefficient of the range, 1e-4 (parameters.json) | 1 | 0.0001 | introduced |
| $T_{hi}$ | warmest temperature of the range, 273.15 K | $\mathrm{K}$ | 273 | introduced |
| $T_{lo}$ | coldest temperature in the run (193.15 K at the cold end of the range); the tolerance is evaluated there | $\mathrm{K}$ | 193 | introduced |
| $\beta_{sub}$ | Hertz-Knudsen coefficient sqrt(2 pi m_w/(k_B T))/alpha_c (parameters.json) | $\mathrm{s\,m^{-1}}$ | 8.4 | introduced |
| $\Delta\rho$ | vapor density difference driving a transfer (S6), or the change of rho_v over one time step at a point (S15) | $\mathrm{kg\,m^{-3}}$ | 1e-09 | introduced |
| $\Delta\rho$ | change of rho_v at a point over one time step, rho_v^{n+1}-rho_v^n | $\mathrm{kg\,m^{-3}}$ | 1e-09 | introduced |
| $\Delta\phi$ | change of phi at a point over one time step, phi^{n+1}-phi^n | 1 | 0.01 | introduced |
| $q_{leak}$ | vapor flux through ice carried by the floor | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-12 | introduced |
| $q_{phys}$ | physical pore-scale transfer: sublimation, diffusion across a gas gap ell_p, deposition | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-09 | introduced |
| $R$ | largest disk radius whose Gibbs-Thomson signal must be resolved: half the 48 um sample width, 24 um | $\mathrm{m}$ | 2.4e-05 | introduced |
| $\epsilon_\rho$ | required relative accuracy of rho_v: 1% of d_0/R at T_lo, 5.54e-7 | 1 | 5.54e-07 | introduced |
| $f_{th}$ | gas-factor threshold below which the rho_v accuracy is relaxed: (eps_chi/15)^(1/3) = 0.1387 (derived choice) | 1 | 0.139 | introduced |
| $\tau_m$ | required absolute tolerance on the pointwise water residual R_m; 9.54e-10 at 193.15 K | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 9.5e-10 | introduced |
| $e_\rho$ | error of rho_v left by an unconverged residual | $\mathrm{kg\,m^{-3}}$ | 3e-13 | introduced |
| $r_m$ | local value of the water residual R_m at the end of Newton | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 1e-10 | introduced |
| $\tau_r$ | relative tolerance of the relative residual test (route R) | 1 | 1e-12 | introduced |
| $a_s$ | time-integrator shift, about 1/Delta t | $\mathrm{s^{-1}}$ | 0.01 | introduced |
| $K_{ro}$ | factor by which a tolerance exceeds the round-off level | 1 | 5e+03 | introduced |
| $r_{ro}$ | round-off level of a pointwise R_m evaluation | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 1e-13 | introduced |
| $\epsilon_{mach}$ | IEEE 754 binary64 machine epsilon 2^-52 | 1 | 2.22e-16 | introduced |
| $d_m$ | water-mass defect per unit volume in one backward-Euler step under the chain rule with new-time coefficients | $\mathrm{kg\,m^{-3}}$ | 1e-11 | introduced |
| $\eta_m$ | bound on the defect per unit phase-changed mass, rho_vmax/rho_i = 5.3e-6 | 1 | 5.3e-06 | introduced |
| $\rho_{v,max}$ | largest vapor density in a run, at most rho_vs(273.15 K)(1+0.0121) = 4.9e-3 | $\mathrm{kg\,m^{-3}}$ | 0.0049 | introduced |
| $f_{ice,0}$ | gridded initial ice volume fraction per total volume (input), function f_ice0(x,y,z) | 1 | 0.4 | introduced |
| $L_{loss}$ | initial ice volume lost per unit ice-grain contact area by the cap Min(1, f_ice0/w) | $\mathrm{m}$ | 5.9e-08 | introduced |
| $f_i$ | output ice volume fraction per total volume, field f_i(x,y,z,t) | 1 | 0.4 | introduced |
| $f_g$ | output gas volume fraction per total volume, field f_g(x,y,z,t) | 1 | 0.3 | introduced |
| $f_r$ | output grain volume fraction 1 - w, field f_r(x,y,z,t) | 1 | 0.3 | introduced |
| $m$ | sharpening exponent ell_s/xi_g = 5.457 (S050) | 1 | 5.46 | introduced |
| $\xi_g$ | width of the sharpened wall indicator, 0.7129 h = 0.1178 um (S050) | $\mathrm{m}$ | 1.18e-07 | introduced |
| $\ell_s$ | smoothing length of psi_s, 3.89 h (S050) | $\mathrm{m}$ | 6.43e-07 | introduced |
| $h$ | mesh spacing 0.16518 um (S050) | $\mathrm{m}$ | 1.65e-07 | introduced |
| $d$ | signed distance from a flat grain wall, positive into the pore | $\mathrm{m}$ | 1e-07 | introduced |
| $\delta_w$ | storage-weight regularization (S043/S050), 1e-6 | 1 | 1e-06 | introduced |
| $W$ | ice-gas interface width, h (S050) | $\mathrm{m}$ | 1.65e-07 | introduced |
| $a_{at}$ | anti-trapping coefficient 1/sqrt2 (S050) | 1 | 0.707 | introduced |
| $C$ | volumetric heat capacity of S050, unchanged | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1e+06 | introduced |
| $k$ | conductivity of S050, unchanged | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.2 | introduced |
| $C_g$ | volumetric heat capacity of pore air (S038/S050) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.91e+03 | introduced |
| $T_0$ | energy reference temperature (S050) | $\mathrm{K}$ | 200 | introduced |
| $\rho_i$ | ice density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $c_i$ | ice specific heat (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 1.96e+03 | introduced |
| $k_i$ | ice conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 2.29 | introduced |
| $k_a$ | air conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 0.02 | introduced |
| $k_r$ | grain conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.7 | introduced |
| $\rho_r$ | grain density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 2.9e+03 | introduced |
| $c_r$ | grain specific heat (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 840 | introduced |
| $L_{sub}$ | latent heat of sublimation (parameters.json) | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $m_w$ | mass of a water molecule (parameters.json) | $\mathrm{kg}$ | 2.99e-26 | introduced |
| $k_B$ | Boltzmann constant (parameters.json) | $\mathrm{J\,K^{-1}}$ | 1.38e-23 | introduced |
| $\gamma_{iv}$ | ice-vapor surface energy (parameters.json) | $\mathrm{J\,m^{-2}}$ | 0.109 | introduced |
| $U$ | supersaturation rho_v/rho_vs - 1 (S050) | 1 | 0.005 | introduced |
| $\lambda_c$ | coupling constant of the phase-field tilt (S050) | 1 | 29 | introduced |
| $g'(\phi)$ | tilt derivative 30 phi^2 (1-phi)^2 (S039/S050) | 1 | 1 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from $-80$ to $0\,^\circ$C with differences of order 1 K; $\alpha_c\in[10^{-4},1]$ (task.json, parameters.json).
- **A2.** A2: The S050 equation set ($w$, $\psi=S_m(\psi_s)$, $\mathbf J$, $C$, $k$, $R_m$, $R_e$) is the starting point, as the work order states.
- **A3.** A3: $\rho_{vs}(T)=m_wp_{ice}(T)/(k_BT)$ with Murphy and Koop Eq. (7) (claim murphy_2005_322a-c001), and $D_v(T)=2.178\times10^{-5}\,\mathrm{m^2s^{-1}}(p_0/p)(T/273.15)^{1.81}$ (claims massman_1998_f7c2-c001, -c007); both quote checks pass.
- **A4.** A4: The pore scale $\ell_p=10\,\mu$m (S048 A5) is both the ice thickness and the gas gap in the leak comparison. The physical transfer is sublimation, gas diffusion and deposition in series.
- **A5.** A5: The curvature signal to resolve is $d_0/R$ with $R=24\,\mu$m, half the 48 $\mu$m sample width (work order).
- **A6.** A6: Newton residual tests act pointwise on the per-volume water residual $R_m$. Route A is absolute ($\|R_m\|\le\tau_m$). Route R is relative to the stored water column ($\|R_m\|\le\tau_r w m a_s$, with $\tau_r\ge\epsilon_{mach}$). The error left by a residual follows the maximum-principle bound of S9 on a domain of half-width $R$.
- **A7.** A7: Time stepping is backward Euler, with $\partial_t$ of the storage evaluated by the chain rule using coefficients at $t^{n+1}$ (work order item 4).
- **A8.** A8: The gridded $f_{ice,0}$ is per total volume and does not exceed the pore fraction; the S050 flat-wall profile $\psi=1-\tfrac12e^{-d/\xi_g}$ ($d>0$) holds.

## Derivation

### S1. Floored, clamped gas factor

In S050 the vapor storage and diffusion both carry $1-\phi$, so the vapor equation degenerates where $\phi=1$. I clamp the gas factor to $[0,1]$ and give it a floor $\delta_a$. On $0\le\phi\le1$ it is linear, $g_a=1-(1-\delta_a)\phi$, and everywhere $\delta_a\le g_a\le1$. All arguments of Max and Min are dimensionless.

$$
g_a(\phi)=\delta_a+(1-\delta_a)\min\big(\max(1-\phi,0),1\big),\qquad \delta_a\le g_a\le1
$$

*Uses:* given, A2. *Operation:* definition: clamp $1-\phi$ to $[0,1]$, then map $[0,1]\to[\delta_a,1]$ affinely. *Checked by:* `check_s1` in `scratch/check.py`: S1: g_a at phi=-0.3,0,0.2,0.5,0.9,1,1.4: ['1', '1', '0.800002', '0.500005', '0.100009', '1e-05', '1e-05'] ; min = 1e-05 (= delta_a: True ) max = 1.0 ; linear 1-(1-delta_a)phi on [0,1], max dev = 6.9e-17

### S2. Water balance with the floor in storage and flux

I replace $1-\phi$ by $g_a$ in the S050 vapor storage and in the diffusive vapor flux. The anti-trapping part is kept. The equation is still $-\partial_t(\text{storage})-\nabla\cdot(\text{flux})$, so it stays in divergence form. The chain rule shows the storage coefficient of $\partial_t\rho_v$ is $wg_a\ge w\delta_a>0$ even in bulk ice.

$$
R_m=-\partial_t\big[w(\rho_i\phi+g_a\rho_v)\big]-\nabla\cdot(\psi\mathbf J),\ \mathbf J=-\frac{D_vg_a}{T}\nabla(T\rho_v)+\sigma_va_{at}W(\rho_i-\rho_v)\phi_t\frac{\nabla\phi}{|\nabla\phi|},\ \partial_t[w(\rho_i\phi+g_a\rho_v)]=w(\rho_i+\rho_vg_a')\partial_t\phi+wg_a\partial_t\rho_v
$$

*Uses:* S1, given. *Operation:* substitute $g_a$ for $1-\phi$ in the S050 $R_m$ storage and diffusive flux; chain rule on the storage. *Checked by:* `check_s2` in `scratch/check.py`: S2: d_t[w(rho_i phi + g_a rho_v)] - [w(rho_i + rho_v g_a')phi_t + w g_a rho_v,t] = 0 ; g_a' = delta_a - 1 ; storage coefficient of rho_v,t at phi=1: delta_a*w

### S3. Energy balance with the floor in latent storage

The latent energy stored in vapor becomes $L_{sub}wg_a\rho_v$, and the latent flux is $L_{sub}\psi\mathbf J$ with the same $\mathbf J$. Subtracting $L_{sub}R_m$ leaves the S050 conduction equation with the latent source $L_{sub}\rho_i\partial_t(w\phi)$. No $g_a$ is left, so the floor cannot create or destroy energy.

$$
R_e=-\partial_t\big[C(T-T_0)+L_{sub}wg_a\rho_v\big]-\nabla\cdot\big(-k\nabla T+L_{sub}\psi\mathbf J\big),\quad R_e-L_{sub}R_m=-\partial_t[C(T-T_0)]+L_{sub}\rho_i\partial_t(w\phi)+\nabla\cdot(k\nabla T)
$$

*Uses:* S2, given. *Operation:* substitute $g_a$ into the S050 $R_e$ latent storage; subtract $L_{sub}\times$S2. *Checked by:* `check_s3` in `scratch/check.py`: S3: (R_e - L_sub R_m) - [-d_t(C(T-T_0)) + L_sub rho_i d_t(w phi) + div(k grad T)] = 0 ; g_a left in difference: False

### S4. 4.3 holds with the floor

Both balances are pure divergence laws. Integrating over $\Omega$ leaves only boundary fluxes, which vanish on closed boundaries and cancel on periodic ones. A random periodic 1D sample with $g_a$ in the flux integrates to round-off.

$$
\frac{d}{dt}\int_\Omega w(\rho_i\phi+g_a\rho_v)\,dV=-\oint_{\partial\Omega}\psi\mathbf J\cdot\boldsymbol\nu\,dA,\qquad\frac{d}{dt}\int_\Omega e\,dV=-\oint_{\partial\Omega}\mathbf F_E\cdot\boldsymbol\nu\,dA
$$

*Uses:* S2, S3. *Operation:* integrate over $\Omega$; divergence theorem. *Checked by:* `check_s4` in `scratch/check.py`: S4: periodic sample with g_a: int d_x(psi J) dx = -2.08e-23 (scale 7.1e-12) ; int d_x F_E dx = 0.00e+00 (scale 2.9e+00)

### S5. Nondegenerate vapor equation; 4.8 unchanged

The coefficient of $\partial_t\rho_v$ is now at least $\delta_w\delta_a$, and the diffusivity is at least $\delta_aD_v$, so the vapor equation is uniformly parabolic, which answers the S050 Q3 degeneracy. The S050 S7 first-touch argument at $\rho_v=0$ is unchanged: $\sigma_v=0$ there, and $g_a>0$ only removes the division by $1-\phi$.

$$
wg_a\ge\delta_w\delta_a>0,\qquad \psi D_vg_a\ge\psi\delta_aD_v
$$

*Uses:* S2, given. *Operation:* evaluate the storage coefficient and diffusivity at their minimum $g_a=\delta_a$. *Checked by:* `check_s5` in `scratch/check.py`: S5: storage coefficient w g_a >= delta_w delta_a = 1.0000000000000001e-11 ; at phi=1, w=1: 1e-05 ; diffusivity floor delta_a D_v(193.15) = 1.163e-10 m^2/s

### S6. Leak through ice against the physical transfer

The floor opens an unphysical channel: vapor diffuses through an ice layer of thickness $\ell_{ice}$ with diffusivity $\delta_aD_v$. The physical pore-scale transfer between two ice surfaces a gas gap $\ell_p$ apart goes through sublimation, diffusion and deposition in series, with resistance $2\beta_{sub}+\ell_p/D_v$. The ratio of the two fluxes at the same $\Delta\rho$ is below.

$$
\frac{q_{leak}}{q_{phys}}=\frac{\delta_aD_v\Delta\rho/\ell_{ice}}{\Delta\rho/(2\beta_{sub}+\ell_p/D_v)}=\delta_a\frac{\ell_p+2\ell_k}{\ell_{ice}},\qquad\ell_k=\beta_{sub}D_v
$$

*Uses:* S2, given. *Operation:* divide the leak flux by the series-resistance flux. *Checked by:* `check_s6` in `scratch/check.py`: S6: q_leak/q_phys - delta_a(ell_p + 2 ell_k)/ell_ice = 0 ; numeric series flux / formula = 1.000000000000

### S7. Upper bound on delta_a and its ell_p scaling

I require $q_{leak}/q_{phys}\le\epsilon_{leak}$ for $\ell_{ice}=\ell_p=10\,\mu$m. Since $\ell_k\propto T^{1.31}/\alpha_c$, the bound binds at $T_{hi}=273.15$ K and $\alpha_c=10^{-4}$, where $\ell_{k,max}=1.54$ mm. The bound grows linearly in $\ell_p$ while $\ell_p\ll2\ell_k$: $1.62\times10^{-5}$, $3.24\times10^{-5}$ and $3.15\times10^{-4}$ at $\ell_p=5$, 10 and 100 $\mu$m. For $\alpha_c\ge10^{-3}$ it is $3.15\times10^{-4}$.

$$
\delta_a\le\delta_{a,max}=\epsilon_{leak}\frac{\ell_p}{\ell_p+2\ell_{k,max}}=3.24\times10^{-5},\quad\ell_{k,max}=\frac{\sqrt{2\pi m_w/(k_BT_{hi})}}{\alpha_{c,min}}D_v(T_{hi})
$$

*Uses:* S6, A3, A4. *Operation:* impose $q_{leak}/q_{phys}\le\epsilon_{leak}$ with $\ell_{ice}=\ell_p$; maximize $\ell_k$ over the ranges. *Checked by:* `check_s7` in `scratch/check.py`: S7: ell_k(alpha=1e-4) at 193,233,273 K = [0.001  0.0012 0.0015] m (max at 273.15 K: 1.5376e-03) ; delta_a,max(ell_p=10um) = 3.2412e-05 ; alpha_c=1e-3: 3.1494e-04 ; ell_p = 5, 10, 100 um: 1.623e-05, 3.241e-05, 3.149e-04 ; smallest ell_p for delta_a=1e-5: 3.078e-06 m

### S8. Required vapor accuracy

The curvature test resolves the Gibbs-Thomson signal $d_0/R$ of disks up to $R=24\,\mu$m, half the 48 $\mu$m sample width. I require the relative error of $\rho_v$ to be at most 1% of that signal. $d_0\propto1/T$, so $\epsilon_\rho$ is largest at the cold end, but the tolerance built from it in S11 is smallest there.

$$
\epsilon_\rho=0.01\,\frac{d_0(T_{lo})}{R}=5.54\times10^{-7}\ (T_{lo}=193.15\,\mathrm K)
$$

*Uses:* given, A5. *Operation:* definition: 1% of $d_0(T_{lo})/R$. *Checked by:* `check_s8` in `scratch/check.py`: S8: d_0(193.15) = 1.3305e-09 m ; eps_rho at 193.15, 233.15, 273.15 K = 5.5438e-07, 4.5927e-07, 3.9202e-07

### S9. Error left by a residual

Linearizing $R_m$ in $\rho_v$ gives $wg_a(a_s e_\rho)-\nabla\cdot(\psi D_vg_a\nabla e_\rho)=r_m$. Dropping the storage term ($a_s\ge0$) and taking a domain of half-width $R$ gives the bound below. A uniform residual on a slab attains $r_mR^2/(2D_vg)$, half of the bound.

$$
|e_\rho|\le\frac{|r_m|\,R^2}{w\,g_a\,D_v}
$$

*Uses:* S2, A6. *Operation:* maximum-principle estimate of the linearized vapor operator on half-width $R$. *Checked by:* `check_s9` in `scratch/check.py`: S9: slab max error = 8.2533e-14 ; r R^2/(2 D g) = 8.2533e-14 ; bound r R^2/(D g) = 1.6507e-13 ; within bound: True

### S10. Threshold f_th from the curvature budget

With a fixed tolerance, S9 gives $\delta U\le\epsilon_\rho f_{th}/g$ where $g<f_{th}$. The phase field feels $U$ through $g'(\phi)=30\phi^2(1-\phi)^2$, whose integral over the interface is 1. The relaxed region $\phi>1-f_{th}$ therefore adds at most $15f_{th}^3\epsilon_\rho$ to the Gibbs-Thomson error. Requiring $15f_{th}^3\le\epsilon_\chi$ gives $f_{th}=0.1387$, and the exact added share is 0.033.

$$
\int_{1-f_{th}}^1 30\phi^2(1-\phi)^2\frac{\epsilon_\rho f_{th}}{1-\phi}d\phi=\tfrac52f_{th}^3(6-8f_{th}+3f_{th}^2)\epsilon_\rho\le15f_{th}^3\epsilon_\rho\le\epsilon_\chi\epsilon_\rho\Rightarrow f_{th}=\Big(\frac{\epsilon_\chi}{15}\Big)^{1/3}
$$

*Uses:* S9, given. *Operation:* integrate $g'(\phi)\,\epsilon_\rho f_{th}/(1-\phi)$ over $1-f_{th}<\phi<1$ and bound by $15f_{th}^3$. *Checked by:* `check_s10` in `scratch/check.py`: S10: int g'(phi) dphi over (0,1) = 1 ; relaxed-region integral = 5*f**3*(3*f**2 - 8*f + 6)/2 ; bound 15 f^3 - exact = -5*f**4*(3*f - 8)/2 (>= 0 for 0<f<1) ; f_th = (eps_chi/15)^(1/3) = 0.13867 ; exact contribution at f_th = 0.0330

### S11. Absolute test: tolerance and delta_a,min

Route A stops Newton when $|R_m|\le\tau_m$ pointwise. With S9, $e_\rho/\rho_{vs}\le\epsilon_\rho$ wherever $wg_a\ge f_{th}$, and $\le\epsilon_\rho f_{th}/(wg_a)$ below. $\rho_{vs}D_v$ grows with $T$, so $T_{lo}$ binds. Requiring the bulk-ice error ($g_a=\delta_a$) to stay at most 1 gives $\delta_{a,min}^A$.

$$
\tau_m=\epsilon_\rho f_{th}\frac{\rho_{vs}(T_{lo})D_v(T_{lo})}{R^2}=9.54\times10^{-10}\,\mathrm{kg\,m^{-3}s^{-1}},\qquad\delta_{a,min}^A=\epsilon_\rho f_{th}=7.7\times10^{-8}
$$

*Uses:* S8, S9, S10. *Operation:* set $|r_m|=\tau_m$ in S9 and solve for $\tau_m$ at $wg_a=f_{th}$; then set $g_a=\delta_a$. *Checked by:* `check_s11` in `scratch/check.py`: S11: tau_m(193.15) = 9.5449e-10, tau_m(233.15) = 2.1583e-07, tau_m(273.15) = 9.9652e-06 kg m^-3 s^-1 ; relaxed error at g=f_th: 5.5438e-07 (= eps_rho 5.5438e-07) ; delta_a,min^A = eps_rho f_th = 7.6878e-08

### S12. Relative test: f_th and delta_a,min (bulk-ice column)

Route R measures $R_m$ relative to the stored water column, $|R_m|\le\tau_r\,w(\rho_i\phi+g_a\rho_v)a_s$. Then $e_\rho/\rho_{vs}\le\tau_r(\rho_i\phi/(g_a\rho_{vs})+1)$, and $\tau_r$ cannot go below $\epsilon_{mach}$. In bulk ice this gives the round-off bound $\delta_a\ge\epsilon_{mach}\rho_i/\rho_{vs}=3.32\times10^{-7}$. Even at bare round-off, the threshold becomes $f_{th}^R=0.375$, so $15(f_{th}^R)^3=0.79\gg\epsilon_\chi$, and route R cannot meet the curvature budget.

$$
\delta_{a,min}^R=\frac{\epsilon_{mach}\rho_i}{\rho_{vs}(T_{lo})}=3.32\times10^{-7},\qquad f_{th}^R=\Big[1+\Big(\frac{\epsilon_\rho}{\epsilon_{mach}}-1\Big)\frac{\rho_{vs}}{\rho_i}\Big]^{-1}=0.375
$$

*Uses:* S9, S10, A6. *Operation:* substitute the relative test into S9 with $a_s\le a_s+D_v/R^2$; set $\tau_r=K_{ro}\epsilon_{mach}$, $K_{ro}=1$. *Checked by:* `check_s12` in `scratch/check.py`: S12: rho_vs/rho_i at 193.15 K = 6.6902e-10 ; eps_rho/eps_mach = 2.4967e+09 ; K=1: f_th^R=0.3745 (15 f^3=0.788), delta_a,min^R=3.3190e-07 ; K=100: f_th^R=0.9836 (15 f^3=14.273), delta_a,min^R=3.3190e-05

### S13. Route and value safe under both tests

I take $\delta_{a,min}$ as the larger of the two minima, so the bulk-ice vapor is resolved whichever test the solver applies. The value $\delta_a=10^{-5}$ lies 30 times above that minimum and 3.2 times below $\delta_{a,max}$. Route A is adopted for the tolerance, because route R fails $\epsilon_\chi$ (S12). Over $T_{lo}\in[193,272]$ K and $\alpha_c\in[10^{-4},1]$, $\tau_m$ is at least $5.1\times10^3$ times the round-off of an $R_m$ row (diffusion stencil plus the fastest ice storage $\rho_{vs}/(\beta_{sub}W)$).

$$
\delta_{a,min}=\max\Big(\frac{\epsilon_{mach}\rho_i}{\rho_{vs}(T_{lo})},\epsilon_\rho f_{th}\Big)=3.32\times10^{-7}\le\delta_a=10^{-5}\le\delta_{a,max}=3.24\times10^{-5};\quad\frac{\tau_m}{r_{ro}}\ge5.1\times10^3
$$

*Uses:* S7, S11, S12. *Operation:* take $\max$ of the minima; compare $\tau_m$ with $r_{ro}=\epsilon_{mach}(D_v\rho_{v,max}/h^2+\rho_{vs}/(\beta_{sub}W))$. *Checked by:* `check_s13` in `scratch/check.py`: S13: delta_a,min = 3.3190e-07 ; delta_a,max = 3.2412e-05 ; choice delta_a = 1.0e-05 inside: True ; margins 3.2 (upper), 30.1 (lower) ; tau_m / round-off over T_lo in 193..272 K, alpha 1e-4..1: min 5.121e+03 max 1.370e+04

### S14. Relaxed region: rho_v error and why no output is affected

Where $wg_a<f_{th}$, the error is $e_\rho/\rho_{vs}\le\epsilon_\rho f_{th}/g_a$, at most $7.7\times10^{-3}$ in bulk ice. That ice is not read as vapor. Outputs: $\rho_v$ is read only where $g_c\ge f_{th}$. $f_i,f_g$ come from $\phi$, whose drive error there is $g'(\phi)\delta U\le0.43\epsilon_\rho$, below the $1.875\epsilon_\rho$ at the interface center. $T$ changes by at most $8\times10^{-10}$ K through the latent storage.

$$
\frac{e_\rho}{\rho_{vs}}\Big|_{g_a<f_{th}}\le\frac{\epsilon_\rho f_{th}}{g_a}\le7.7\times10^{-3},\quad\max g'(\phi)\delta U\le0.43\,\epsilon_\rho,\quad|\delta T|\le\frac{L_{sub}f_{th}\epsilon_\rho\rho_{vs}}{C}\le8\times10^{-10}\,\mathrm K
$$

*Uses:* S9, S10, S11, given. *Operation:* evaluate S9 with $\tau_m$ for $g_a<f_{th}$; weight by $g'(\phi)$ and by $L_{sub}/C$. *Checked by:* `check_s14` in `scratch/check.py`: S14: bulk-ice rho_v relative error eps_rho f_th/delta_a = 7.6878e-03 ; max pointwise drive error g'(phi) dU in relaxed region = 2.3727e-07 (= 0.428 eps_rho; at interface centre g'=1.875) ; latent-storage temperature error <= 8.11e-10 K

### S15. Mass defect per step under the chain rule

The solver evaluates $\partial_t$ of the storage by the chain rule with coefficients at $t^{n+1}$ and backward-Euler differences. The exact storage change minus that form is $(1-\delta_a)w\Delta\rho\Delta\phi$, second order in $\Delta t$. Because $|\Delta\rho|\le\rho_{v,max}$, it is at most $\eta_m=5.3\times10^{-6}$ of the mass changing phase in the step. It vanishes as $\Delta t\to0$, so 4.3 (exact for the continuous equations, S4) is intact. A step that leaves $[0,1]$ by an overshoot $o$ adds $(1-\delta_a)w\rho_v|o|$, which is zero under S050 S7. The energy analog is $L_{sub}d_m-\Delta(T-T_0)\Delta C$.

$$
d_m=w\big[m(\phi^{n+1},\rho_v^{n+1})-m(\phi^n,\rho_v^n)\big]-w\big[(\rho_i+\rho_v^{n+1}g_a')\Delta\phi+g_a^{n+1}\Delta\rho\big]=(1-\delta_a)w\,\Delta\rho\,\Delta\phi,\quad\frac{|d_m|}{w\rho_i|\Delta\phi|}\le\eta_m=\frac{\rho_{v,max}}{\rho_i}=5.3\times10^{-6}
$$

*Uses:* S2, A7. *Operation:* subtract the chain-rule increment from the exact storage increment (linear $g_a$ on $[0,1]$). *Checked by:* `check_s15` in `scratch/check.py`: S15: exact storage change - chain rule (new-time coefficients) = -w*(delta_a - 1)*(phi0 - phi1)*(rho_v0 - rho_v1) ; target (1-delta_a) w Delta_rho Delta_phi - defect = 0 ; eta_m = rho_v,max/rho_i = 5.339e-06

### S16. Initial ice per total volume and its loss

$f_{ice,0}$ is per total volume, so $\phi_0=\min(1,f_{ice,0}/w)$ and the initial ice fraction is $\min(w,f_{ice,0})$. Ice is lost where $f_{ice,0}>w$, the pore side of the diffuse wall. There, on a flat wall, $\psi=1-\tfrac12e^{-d/\xi_g}$. For ice filling the pore up to the wall, the loss per unit contact area is $(1-\delta_w)\xi_g/2$. This is a known limit that vanishes linearly in $\xi_g$: $5.9\times10^{-3}$ of an ice layer $\ell_p$ thick on one wall.

$$
\phi(\cdot,0)=\min\Big(1,\frac{f_{ice,0}}{w}\Big),\quad L_{loss}=\int_0^\infty\max(0,f_{ice,0}-w)\,dd\le\frac{(1-\delta_w)\,\xi_g}{2}
$$

*Uses:* given, A8. *Operation:* integrate $\max(0,1-w)$ over $d>0$ with the S050 flat-wall profile. *Checked by:* `check_s16` in `scratch/check.py`: S16: int_0^inf Max(0, 1 - w) dd = xi_g*(1 - delta_w)/2 ; numeric with S_m(psi_s): 5.887835e-08 vs (1-delta_w) xi_g/2 = 5.887835e-08 ; relative to ice of thickness ell_p: 5.888e-03

### S17. S_m in a product form independent of term order

In the S050 sum $\tfrac12(2a)^m-\tfrac12(2-2b)^m+\tfrac12$, the grain value $\tfrac12(2\psi_s)^m$ is lost when $-\tfrac12+\tfrac12$ is added after it: one ordering gives 0 at $\psi_s=10^{-4}$. The product form has, in each regime, one factor exactly 1 (computed as $2-1$ or $1^m$), and multiplication is commutative in IEEE arithmetic. SymPy prints it as a product, not an Add, and the print reparses exactly.

$$
S_m(\psi_s)=\tfrac12\big(2\min(\max(\psi_s,0),\tfrac12)\big)^m\Big(2-\big(2-2\max(\min(\psi_s,1),\tfrac12)\big)^m\Big)
$$

*Uses:* given. *Operation:* factor the two branches into one product with clamped arguments. *Checked by:* `check_s17` in `scratch/check.py`: S17: printed form: (2*Min(1/2, Max(0, psi_s)))**m_sh*(2 - (2 - 2*Max(1/2, Min(1, psi_s)))**m_sh)/2 ; top-level Add after reparse: False ; parse round trip diff: 0 ; psi_s=1e-4: exact 3.275087e-21 ; S050 orders 0.000e+00, 3.275e-21, 3.275e-21 ; product form 3.275087e-21 (rel err 0.0e+00), reordered 3.275087e-21

### S18. Output contract, exact inverse, values in grains

The outputs use the clamped gas factor without the floor, so bulk ice has $f_g=0$ exactly and the fractions stay in $[0,1]$. The inverse is exact algebraically. In round-off, $w,\phi,\psi$ return to a few $\epsilon_{mach}$, and $\psi_s$ returns within $4\epsilon_{mach}/S_m'(\psi_s)$. In grains ($\psi\ll\delta_w$): $\psi_s\approx0$ (physical), $w=\delta_w$, $f_i=0$, $f_g=\delta_w$, $f_r=1-\delta_w$, $\phi=0$, $\phi_t=0$, $\rho_v=\rho_{v,0}$ (frozen, no meaning), $g_a=1$, and $T$ is physical.

$$
f_i=w(1-g_c),\ f_g=wg_c,\ f_r=1-w;\quad\psi_s=\tfrac12\big(2\min(\psi,\tfrac12)\big)^{1/m}\big(2-(2-2\max(\psi,\tfrac12))^{1/m}\big),\ \psi=\frac{f_i+f_g-\delta_w}{1-\delta_w},\ \phi=\frac{f_i}{f_i+f_g}
$$

*Uses:* S1, S17, given. *Operation:* evaluate the fractions with $g_c$; invert pointwise. *Checked by:* `check_s18` in `scratch/check.py`: S18: round trip: max rel err w 2.0e-16, phi 1.1e-16, psi 1.1e-16 ; psi_s within 4 eps/S_m' bound violations: 0 of 22001 ; psi_s err <= 1e-10 where S_m' >= 1e-5: True ; grain point psi_s=0: f_i=0.0e+00 f_g=1.0e-06 f_r=0.999999

### S19. Units

Every term of $R_m$ is in kg m$^{-3}$ s$^{-1}$ and every term of $R_e$ in W m$^{-3}$. $\ell_k$ and $L_{loss}$ are lengths, $\tau_m$ has the units of $R_m$, and $\epsilon_\rho$, the leak ratio and the column ratio $\epsilon_{mach}\rho_i/\rho_{vs}$ are dimensionless. All Max/Min arguments are dimensionless.

$$
[R_m]=[\tau_m]=\mathrm{kg\,m^{-3}s^{-1}},\ [R_e]=\mathrm{W\,m^{-3}},\ [\ell_k]=[L_{loss}]=\mathrm m,\ [\epsilon_\rho]=[\delta_a]=1
$$

*Uses:* S2, S3, S7, S11, S12, S16. *Operation:* pint evaluation of each term. *Checked by:* `check_s19` in `scratch/check.py`: S19: R_m terms in kg m^-3 s^-1: True ; R_e terms in W m^-3: True ; ell_k: meter ; leak ratio: dimensionless ; eps_rho: dimensionless ; tau_m: kilogram / meter ** 3 / second ; beta_sub: second / meter ; column ratio: dimensionless ; loss per area: meter

### S20. Collected result

The tuple lists $g_a$, $R_m$, $R_e$, the product $S_m$, $\ell_{k,max}$, $\delta_{a,max}$ and the upper bound, $\epsilon_\rho$, $f_{th}$, $\tau_m$, $\delta_{a,min}$ and the lower bound, the defect $d_m$ and $\eta_m$, the initial map, the loss bound, and the output contract with its inverse. The check (in scratch/result.py) reparses the printed tuple, finds no undeclared or reserved names, and confirms that $R_m$ and $R_e$ are pure $-\partial_t-\nabla\cdot$ forms.

$$
(R_{g_a},R_m,R_e,R_{S_m},R_{\ell_k},R_{\delta max},\delta_a-\delta_{a,max},R_{\epsilon_\rho},R_{f_{th}},R_{\tau},R_{\delta min},\delta_{a,min}-\delta_a,R_{d_m},R_{\eta},R_{\phi_0},L_{bound}-L_{loss},R_{f_i},R_{f_g},R_{f_r},R_{\psi_s},R_\phi)
$$

*Uses:* S1, S2, S3, S7, S8, S10, S11, S13, S15, S16, S17, S18. *Operation:* collect the equations. *Checked by:* `check_result` in `scratch/check.py`: RESULT: len 21 ; reparsed minus built: [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0] ; undeclared [] ; reserved [] ; R_m, R_e pure -d_t - div form: [True, True] ; chars 4930

## Result

$$
\begin{aligned}&g_a=\delta_a+(1-\delta_a)\min(\max(1-\phi,0),1),\quad R_m=-\partial_t\big[w(\rho_i\phi+g_a\rho_v)\big]-\nabla\cdot(\psi\mathbf J)=0,\ \mathbf J=-\tfrac{D_v g_a}{T}\nabla(T\rho_v)+\sigma_v a_{at}W(\rho_i-\rho_v)\phi_t\tfrac{\nabla\phi}{|\nabla\phi|},\\&R_e=-\partial_t\big[C(T-T_0)+L_{sub}wg_a\rho_v\big]-\nabla\cdot(-k\nabla T+L_{sub}\psi\mathbf J)=0,\quad S_m(\psi_s)=\tfrac12\big(2\min(\max(\psi_s,0),\tfrac12)\big)^m\big(2-(2-2\max(\min(\psi_s,1),\tfrac12))^m\big),\\&\delta_a\le\delta_{a,max}=\epsilon_{leak}\frac{\ell_p}{\ell_p+2\ell_{k,max}},\ \ell_{k,max}=\frac{\sqrt{2\pi m_w/(k_BT_{hi})}}{\alpha_{c,min}}D_v(T_{hi});\quad \delta_a\ge\delta_{a,min}=\max\Big(\epsilon_{mach}\frac{\rho_i}{\rho_{vs}(T_{lo})},\epsilon_\rho f_{th}\Big),\\&\epsilon_\rho=0.01\frac{d_0(T_{lo})}{R_d},\ f_{th}=\Big(\frac{\epsilon_\chi}{15}\Big)^{1/3},\ \tau_m=\epsilon_\rho f_{th}\frac{\rho_{vs}(T_{lo})D_v(T_{lo})}{R_d^2},\ d_m=(1-\delta_a)w\Delta\rho\Delta\phi,\ \eta_m=\frac{\rho_{v,max}}{\rho_i},\\&\phi(\cdot,0)=\min\Big(1,\frac{f_{ice,0}}{w}\Big),\ L_{loss}\le\frac{(1-\delta_w)\xi_g}{2},\ f_i=w(1-g_c),\ f_g=wg_c,\ f_r=1-w,\ \psi_s=S_m^{-1}\Big(\frac{f_i+f_g-\delta_w}{1-\delta_w}\Big),\ \phi=\frac{f_i}{f_i+f_g}\end{aligned}
$$

Graded SymPy form:

```
(g_a(phi(x, y, z, t)) - (delta_a + (1 - delta_a)*Min(Max(1 - phi(x, y, z, t), 0), 1)), -Derivative((delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*(rho_i*phi(x, y, z, t) + g_a(phi(x, y, z, t))*rho_v(x, y, z, t)), t) - Derivative(S_sh(psi_s(x, y, z, t))*(-D_v(T(x, y, z, t))*g_a(phi(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), x)/T(x, y, z, t) + W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), x)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2)), x) - Derivative(S_sh(psi_s(x, y, z, t))*(-D_v(T(x, y, z, t))*g_a(phi(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), y)/T(x, y, z, t) + W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), y)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2)), y) - Derivative(S_sh(psi_s(x, y, z, t))*(-D_v(T(x, y, z, t))*g_a(phi(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), z)/T(x, y, z, t) + W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), z)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2)), z), -Derivative((c_i*rho_i*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*phi(x, y, z, t) + C_g*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*(1 - phi(x, y, z, t)) + c_r*rho_r*(1 - (delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))))*(T(x, y, z, t) - T_0) + L_sub*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*g_a(phi(x, y, z, t))*rho_v(x, y, z, t), t) - Derivative(-(k_i*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*phi(x, y, z, t) + k_a*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*(1 - phi(x, y, z, t)) + k_r*(1 - (delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))))*Derivative(T(x, y, z, t), x) + L_sub*S_sh(psi_s(x, y, z, t))*(-D_v(T(x, y, z, t))*g_a(phi(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), x)/T(x, y, z, t) + W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), x)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2)), x) - Derivative(-(k_i*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*phi(x, y, z, t) + k_a*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*(1 - phi(x, y, z, t)) + k_r*(1 - (delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))))*Derivative(T(x, y, z, t), y) + L_sub*S_sh(psi_s(x, y, z, t))*(-D_v(T(x, y, z, t))*g_a(phi(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), y)/T(x, y, z, t) + W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), y)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2)), y) - Derivative(-(k_i*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*phi(x, y, z, t) + k_a*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*(1 - phi(x, y, z, t)) + k_r*(1 - (delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))))*Derivative(T(x, y, z, t), z) + L_sub*S_sh(psi_s(x, y, z, t))*(-D_v(T(x, y, z, t))*g_a(phi(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), z)/T(x, y, z, t) + W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), z)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2)), z), S_sh(psi_s(x, y, z, t)) - (2*Min(Max(psi_s(x, y, z, t), 0), 1/2))**m_sh*(2 - (2 - 2*Max(Min(psi_s(x, y, z, t), 1), 1/2))**m_sh)/2, ell_kmax - 2.506628274631*(m_w/(k_B*T_hi))**(1/2)*D_v(T_hi)/alpha_cmin, delta_amax - eps_leak*ell_p/(ell_p + 2*ell_kmax), delta_a - delta_amax, eps_rho - 0.01*d_0(T_lo)/R_d, f_th - (eps_chi/15)**(1/3), tau_m - eps_rho*f_th*rho_vs(T_lo)*D_v(T_lo)/R_d**2, delta_amin - Max(eps_mach*rho_i/rho_vs(T_lo), eps_rho*f_th), delta_amin - delta_a, d_m - (1 - delta_a)*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*Delta_rho*Delta_phi, eta_m - rho_vmax/rho_i, phi(x, y, z, 0) - Min(1, f_ice0(x, y, z)/(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, 0)))), (1 - delta_w)*xi_g/2 - L_loss, f_i(x, y, z, t) - (delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*(1 - Min(Max(1 - phi(x, y, z, t), 0), 1)), f_g(x, y, z, t) - (delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*Min(Max(1 - phi(x, y, z, t), 0), 1), f_r(x, y, z, t) - (1 - (delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))), psi_s(x, y, z, t) - (2*Min(((f_i(x, y, z, t) + f_g(x, y, z, t) - delta_w)/(1 - delta_w)), 1/2))**(1/m_sh)*(2 - (2 - 2*Max(((f_i(x, y, z, t) + f_g(x, y, z, t) - delta_w)/(1 - delta_w)), 1/2))**(1/m_sh))/2, phi(x, y, z, t) - f_i(x, y, z, t)/(f_i(x, y, z, t) + f_g(x, y, z, t)))
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Jump in the anti-trapping flux: kept as $\rho_i-\rho_v$, while the floored storage jump is $\rho_i-(1-\delta_a)\rho_v$ | Relative difference $\delta_a\rho_v/\rho_i\le10^{-5}\times5.3\times10^{-6}=5\times10^{-11}$. It is kept in the result as written; divergence form is unaffected. |
| Fictitious vapor stored in bulk ice, $w\delta_a\rho_v$ | It is conserved, being part of the storage, and it is at most $\delta_a\rho_{v,max}/\rho_i=5\times10^{-11}$ of the ice mass. It is kept in the model. |
| Leak through ice thinner than $\ell_p$ (necks) | The leak ratio scales as $\delta_a(\ell_p+2\ell_k)/\ell_{ice}$. With $\delta_a=10^{-5}$ it stays below $\epsilon_{leak}$ for $\ell_{ice}\ge3.1\,\mu$m at the worst $\alpha_c=10^{-4}$, and below $0.3\,\mu$m for $\alpha_c\ge10^{-3}$. It is kept in the model, not removed. |
| Storage term $a_s$ in the error-residual estimate of S9 | Dropping it makes the error bound larger (conservative), so the tolerance is safe for any $\Delta t$. |
| Energy defect per step, $L_{sub}d_m-\Delta(T-T_0)\Delta C$ | The latent part has the same relative size as $d_m$ ($\le5.3\times10^{-6}$ of the phase-change energy). The sensible part is second order in $\Delta t$ and $\|\Delta C\|\le\rho_ic_i\|\Delta\phi\|$. Neither changes 4.3 for the continuous equations. |
| Gas fraction $\delta_w$ reported inside grains | $f_g=\delta_w=10^{-6}$ in grains, a regularization artifact of S043, which tests read as at most $10^{-6}$ of the volume. |
| Temperature variation of $\tau_m$ within one run | $\tau_m$ is evaluated at the coldest temperature $T_{lo}$, where $\rho_{vs}D_v$ is smallest (17% per K at 193 K), so it is safe for the whole run. |

## Questions

- {'to': 'foreman', 'text': 'Residual tests (A6): I derived the tolerance for a pointwise absolute test on the water residual R_m (tau_m = eps_rho f_th rho_vs(T_lo) D_v(T_lo)/R^2 = 9.5e-10 kg m^-3 s^-1 at 193.15 K, at least 5.1e3 above round-off). A test relative to the stored water column fails the curvature budget (f_th^R = 0.375). PETSc SNES applies norms to the whole residual vector, mixing units across fields. Should the model file declare per-field residual scales (R_m divided by tau_m, for example) so that an absolute test of 1 on the scaled vector realizes this route? The tolerances for R_e, R_phi and R_phi_t are not derived here.'}
- {'to': 'foreman', 'text': "The mass defect bound (S15) assumes backward Euler with new-time coefficients. If PetIGA's generalized-alpha integrator is used, the defect has the same second-order form but different weights. Please confirm the time integrator."}
- {'to': 'foreman', 'text': "I chose delta_a = 1e-5, which is valid for every alpha_c and T in the brief. The upper bound grows to 3.1e-4 if alpha_c >= 1e-3. Should delta_a instead be set per run from the run's alpha_c (delta_a,max = eps_leak ell_p/(ell_p + 2 beta_sub D_v) at T_hi)?"}
- {'to': 'foreman', 'text': 'Sources: only quote-checked claims are cited, murphy_2005_322a-c001 (S061) and massman_1998_f7c2-c001, -c007 (S060). No S055 (Fourteau 2021) claim was needed. Derived choices made here: eps_leak = 0.01, eps_chi = 0.04, f_th = (eps_chi/15)^(1/3), delta_a = 1e-5, the product form of S_m, and the clamped (unfloored) gas factor in the output fractions.'}

