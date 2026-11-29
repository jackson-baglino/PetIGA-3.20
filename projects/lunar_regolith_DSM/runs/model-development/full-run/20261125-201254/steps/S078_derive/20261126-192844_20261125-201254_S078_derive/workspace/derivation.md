# 20261125-201254_S078_derive

Run `20261126-192844_20261125-201254_S078_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Retry of S077. It failed only in parsing: result_expr was longer than 6000 characters. Main change: keep result_expr under 6000 characters. Define each repeated sub-expression (normal projector, enhanced normal diffusivity, interpolation functions, limiter) once as a named, declared intermediate quantity. Then refer to it by name in the final equations. Do not inline them. If one result_expr still cannot fit, split the result into smaller graded steps, one equation per step. Keep the S077 content: replace the anti-trapping current with the diffusivity enhanced along the interface normal, so that no separate rate field is needed. Every unknown field (psi_s, phi, rho_v, T) must be recoverable exactly from the contract. Keep the F_0 - div F_1 form and conservation form. Keep the thin-interface results of S041, S042 and S050 and the S048/S049/S071 bounds. Give the derived error size over the full T and alpha_c ranges. List each field's forward map, back map and value inside grains. Second change (closes S077.Q1): ledger answer S073.Q3 requires G_lim to stay finite at rho_v = 0. Add a floor to G_lim built from scales already declared in S071. Label it a derived choice, state its basis and the size of the error it adds, and use matching units inside Max and Min. If no bounded floor follows from the inputs, return blocked and name the missing bound. Make every check function self-contained and fast. Do not use reserved SymPy names or a bare 'e'.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\phi$ | field phi(x,y,z,t): ice phase field, 1 in ice, 0 in gas (S050); value 0 inside grains (initial map gives 0 there and the grain equation freezes it) | 1 | 0.5 | introduced |
| $\rho_v$ | field rho_v(x,y,z,t): water vapor density per unit gas volume; inside grains frozen at its initial value rho_v0 (no meaning there) | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $T$ | field T(x,y,z,t): temperature, continuous through ice, gas and grain (physical everywhere) | $\mathrm{K}$ | 200 | introduced |
| $\psi_s$ | field psi_s(x,y,z,t): smoothed pore indicator of S050 S1, time independent, in [0,1] (physical everywhere) | 1 | 1 | introduced |
| $P_m$ | geometry input pore_mask(x,y,z), 1 in pore, 0 in grain | 1 | 1 | introduced |
| $S_m(\psi_s)$ | clamped sharpening of psi_s in product form (S050/S071); psi = S_sh(psi_s) | 1 | 1 | introduced |
| $\psi$ | sharpened wall indicator S_m(psi_s) | 1 | 1 | introduced |
| $w$ | pore weight w_wt(x,y,z,t) = delta_w + (1 - delta_w) S_sh(psi_s) (S050) | 1 | 1 | introduced |
| $m$ | sharpening exponent ell_s/xi_g = 5.457 (S050) | 1 | 5.46 | introduced |
| $\ell_s$ | smoothing length of psi_s (S049/S050), 0.643 um | $\mathrm{m}$ | 6.43e-07 | introduced |
| $\xi_g$ | width of the wall indicator (S050), 0.1178 um | $\mathrm{m}$ | 1.18e-07 | introduced |
| $W$ | ice-gas interface width (S050), 0.16518 um | $\mathrm{m}$ | 1.65e-07 | introduced |
| $\delta_w$ | storage-weight floor (S043/S050), 1e-6 | 1 | 1e-06 | introduced |
| $a_g(\phi)$ | floored clamped gas factor delta_a + (1 - delta_a) Min(Max(1 - phi, 0), 1) (S071) | 1 | 0.5 | introduced |
| $\delta_a$ | gas-factor floor of S071 (1e-5); also the regularization of the normal projector here | 1 | 1e-05 | introduced |
| $N$ | regularized squared phase-field gradient N_pr(x,y,z,t) = \|grad phi\|^2 + (delta_a/W)^2, denominator of the normal projector | $\mathrm{m^{-2}}$ | 3.7e+13 | introduced |
| $\mathsf M$ | dimensionless vapor mobility tensor a_g I + (1 - a_g) grad phi grad phi^T / N (eigenvalues in [a_g, 1]) | 1 | 1 | introduced |
| $G_n$ | projected gradient G_n(x,y,z,t) = grad phi . grad(rho_v T) / N | $\mathrm{K\,kg\,m^{-3}}$ | 2e-09 | introduced |
| $J_x$ | x component J_x(x,y,z,t) of the water flux per unit gas-weighted area; physical flux is psi J | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $J_y$ | y component J_y(x,y,z,t) of the water flux per unit gas-weighted area | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $J_z$ | z component J_z(x,y,z,t) of the water flux per unit gas-weighted area | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $\mathbf J$ | water flux vector (J_x, J_y, J_z) | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $k$ | conductivity k_v(x,y,z,t) = w phi k_i + w (1 - phi) k_a + (1 - w) k_r (S050) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.2 | introduced |
| $C$ | volumetric heat capacity C_v(x,y,z,t) = w phi rho_i c_i + w (1 - phi) C_g + (1 - w) rho_r c_r (S050) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1e+06 | introduced |
| $U$ | supersaturation U_s(x,y,z,t) = rho_v/rho_vs(T) - 1 | 1 | 0.005 | introduced |
| $\rho_{fl}(T)$ | derived floor of the limiter denominator, eps_rho rho_vs(T) (built from S071 scales) | $\mathrm{kg\,m^{-3}}$ | 3.4e-13 | introduced |
| $G_{lim}$ | growth limiter G_lim(x,y,z,t) of S039 with the denominator floored at rho_fl; finite at rho_v = 0 | $\mathrm{s^{-1}}$ | 0 | introduced |
| $\epsilon_v$ | limiter threshold of S039/S050 (1e-3) | 1 | 0.001 | introduced |
| $\epsilon_\rho$ | relative vapor-density accuracy target of S071, 0.01 d_0(T_0)/R_ref | 1 | 5.5e-07 | introduced |
| $R_{ref}$ | largest ice radius whose Gibbs-Thomson shift is resolved, 24 um (S071) | $\mathrm{m}$ | 2.4e-05 | introduced |
| $\bar s$ | clipped tilt s_bar(x,y,z,t) = Min(Max(lam_c U, -s_cap), s_cap) (S049/S050) | 1 | 0.2 | introduced |
| $s_{cap}$ | clip of the tilt, 0.5 (S049) | 1 | 0.5 | introduced |
| $\tau_\phi$ | phase-field relaxation time tau_phi(x,y,z,t) = tau_S041/Q(s_bar) (S050) | $\mathrm{s}$ | 2.4e+05 | introduced |
| $\tau_\phi^{S041}(T)$ | relaxation time of S041 R2 with the kinetic constant a_e | $\mathrm{s}$ | 2.6e+05 | introduced |
| $\lambda_c(T)$ | coupling constant sqrt2 W/(6 d_0) (S041 R1, unchanged) | 1 | 29 | introduced |
| $a_e$ | thin-interface kinetic constant of the normal-enhanced model, a_k - (pi/4) delta_a = 0.5538925 | 1 | 0.554 | introduced |
| $a_k$ | S041 kinetic constant 0.5539003 | 1 | 0.554 | introduced |
| $\Delta a_e$ | shift of the kinetic constant from S041, (pi/4) delta_a | 1 | 7.85e-06 | introduced |
| $D_v(T)$ | vapor diffusivity in air, 0.2178e-4 (T/273.15)^1.81 m^2/s at 1 atm, Massman 1998 (claims massman_1998_f7c2-c001, -c007) | $\mathrm{m^{2}\,s^{-1}}$ | 1.16e-05 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density over flat ice m_w p_ice(T)/(k_B T), p_ice from Murphy and Koop 2005 Eq. (7), claim murphy_2005_322a-c001 | $\mathrm{kg\,m^{-3}}$ | 6.1e-07 | introduced |
| $d_0(T)$ | capillary length gamma_iv m_w/(rho_i k_B T) | $\mathrm{m}$ | 1.33e-09 | introduced |
| $\beta_{sub}$ | Hertz-Knudsen coefficient sqrt(2 pi m_w/(k_B T))/alpha_c | $\mathrm{s\,m^{-1}}$ | 8.4 | introduced |
| $\cos\theta$ | cosine of the contact angle (run condition) | 1 | 0 | introduced |
| $\alpha_c$ | condensation coefficient (run condition, 1e-4 to 1) | 1 | 0.001 | introduced |
| $\rho_i$ | ice density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $c_i$ | ice specific heat (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 1.96e+03 | introduced |
| $k_i$ | ice conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 2.29 | introduced |
| $k_a$ | air conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 0.02 | introduced |
| $k_r$ | grain conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.7 | introduced |
| $C_g$ | volumetric heat capacity of pore air at T_0 (S038) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.91e+03 | introduced |
| $\rho_r$ | grain density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 2.9e+03 | introduced |
| $c_r$ | grain specific heat (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 840 | introduced |
| $L_{sub}$ | latent heat of sublimation (parameters.json) | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $T_0$ | run temperature and energy reference (S050) | $\mathrm{K}$ | 200 | introduced |
| $k_B$ | Boltzmann constant (parameters.json) | $\mathrm{J\,K^{-1}}$ | 1.38e-23 | introduced |
| $\gamma_{iv}$ | ice-vapor surface energy (parameters.json) | $\mathrm{J\,m^{-2}}$ | 0.109 | introduced |
| $m_w$ | mass of a water molecule (parameters.json) | $\mathrm{kg}$ | 2.99e-26 | introduced |
| $f_i$ | output ice volume fraction f_i(x,y,z,t) per total volume | 1 | 0.4 | introduced |
| $f_g$ | output gas volume fraction f_g(x,y,z,t) per total volume | 1 | 0.3 | introduced |
| $f_r$ | output grain volume fraction f_r(x,y,z,t) | 1 | 0.3 | introduced |
| $p_w$ | recovered sharpened indicator p_w(x,y,z,t) = (f_i + f_g - delta_w)/(1 - delta_w), equal to S_sh(psi_s) | 1 | 1 | introduced |
| $T_{out}$ | output temperature T_out(x,y,z,t) | $\mathrm{K}$ | 200 | introduced |
| $\rho_{out}$ | output vapor density per unit gas volume rho_out(x,y,z,t) | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $\phi_0$ | initial phase field phi_0(x,y,z) (S071) | 1 | 0.5 | introduced |
| $f_{ice,0}$ | gridded initial ice volume fraction per total volume f_ice0(x,y,z) (input) | 1 | 0.4 | introduced |
| $\rho_{v,0}$ | initial vapor density field (input) | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $\ln(1/\delta_a)$ | natural log of 1/delta_a, 11.513 (S071) | 1 | 11.5 | introduced |
| $\ln(\sqrt2\,\delta_a^{-3/2})$ | log factor of the ice-tail shortening with the projector, 17.616 | 1 | 17.6 | introduced |
| $c_t$ | shortening of a flat ice slab by its conducting interface tails, sqrt2 W ln_t = 4.115 um | $\mathrm{m}$ | 4.12e-06 | introduced |
| $\ell_{k,max}$ | largest kinetic length over the ranges, at T_hi and alpha_cmin (S071), 1.538 mm | $\mathrm{m}$ | 0.00154 | introduced |
| $\ell_{k,min}$ | smallest kinetic length over the ranges, at T_lo and alpha_c = 1, 97 nm | $\mathrm{m}$ | 9.7e-08 | introduced |
| $T_{hi}$ | highest temperature of the brief, 273.15 K | $\mathrm{K}$ | 273 | introduced |
| $T_{lo}$ | lowest temperature of the brief, 193.15 K | $\mathrm{K}$ | 193 | introduced |
| $\alpha_{c,min}$ | smallest condensation coefficient, 1e-4 | 1 | 0.0001 | introduced |
| $\ell_p$ | ice thickness a leak crosses, 10 um (S048 A5, S071) | $\mathrm{m}$ | 1e-05 | introduced |
| $\epsilon_{leak}$ | allowed leak conductance ratio through ice (0.01, S071) | 1 | 0.01 | introduced |
| $\epsilon_{mach}$ | double-precision unit round-off 2.22e-16 (S071) | 1 | 2.22e-16 | introduced |
| $e_{lim}$ | growth-rate fraction the floored limiter still allows at rho_v < rho_fl, eps_rho/eps_v | 1 | 0.00055 | introduced |
| $e_{neg}$ | estimated largest negative vapor undershoot relative to rho_vs caused by the floor (worst case alpha_c = 1, T_lo) | 1 | 9.6e-06 | introduced |
| $q_e(\phi_0)$ | normal diffusivity factor seen by the inner problem, a_g + (1 - a_g) 2 phi0^2 (1-phi0)^2/(2 phi0^2 (1-phi0)^2 + delta_a^2) | 1 | 1 | introduced |
| $\phi_0(\eta)$ | leading-order inner profile (1 - tanh(eta/sqrt2))/2 (S041) | 1 | 0.5 | introduced |
| $\eta$ | inner coordinate r/W, positive into the gas | 1 | 1 | introduced |
| $r$ | signed distance to the interface along n, positive into the gas | $\mathrm{m}$ | 1e-07 | introduced |
| $\mathbf n$ | unit normal of the ice surface from ice into gas, -grad phi/\|grad phi\| | 1 | 1 | introduced |
| $u$ | rescaled vapor deficit (rho_vs - rho_v)/(rho_i - rho_vs) (S041) | 1 | 1e-12 | introduced |
| $u_0$ | leading-order inner value of u | 1 | 1e-12 | introduced |
| $u_1$ | first-order inner correction of u | 1 | 1e-15 | introduced |
| $v_n$ | normal velocity of the ice surface, positive for growth | $\mathrm{m\,s^{-1}}$ | 1e-09 | introduced |
| $\hat F_e$ | gas-side extrapolation integral with q_e | 1 | 0.49 | introduced |
| $\hat K_e$ | solvability integral with q_e | 1 | -0.0638 | introduced |
| $G_e(\eta)$ | shape of u_1: -int_0^eta (1-phi0)/q_e | 1 | -1 | introduced |
| $Z_e$ | ice-side inner vapor-deficit integral int_{-inf}^0 (1-phi0)/q_e d eta (0.4926; S041: 0.4901; no enhancement: 8.14) | 1 | 0.493 | introduced |
| $\mathsf H$ | Hessian of rho_v at an interior minimum (positive semidefinite) | $\mathrm{kg\,m^{-5}}$ | 1 | introduced |
| $R^+$ | positive part of the non-rate terms of R_phi divided by w (the growth drive) | 1 | 1 | introduced |
| $\boldsymbol\nu$ | outward unit normal of the domain boundary | 1 | 1 | introduced |
| $\mathbf F_E$ | physical energy flux -k grad T + L_sub psi J | $\mathrm{W\,m^{-2}}$ | 1 | introduced |
| $r_{leak}$ | leak conductance of an ice slab relative to a gas gap with Hertz-Knudsen faces | 1 | 0.0052 | introduced |
| $\ell_k$ | kinetic length beta_sub D_v | $\mathrm{m}$ | 9.8e-05 | introduced |
| $U_i$ | interface supersaturation | 1 | 0.008 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from 193.15 to 273.15 K with differences of order 1 K; $\alpha_c\in[10^{-4},1]$ (task.json, parameters.json).
- **A2.** A2: The base is the S050 equation set with the S071 changes ($a_g$ floor, product form of $S_m$, contract, initial map). $R_{\psi_s}$, the wetting term, $\tau_\phi=\tau^{S041}_\phi/Q(\bar s)$, $\lambda_c$, $C$ and $k$ are unchanged. Only the anti-trapping flux (with its $\sigma_v$ and the $\phi_t$ field) is replaced, and $G_{lim}$ is floored.
- **A3.** A3: Thin-interface hypotheses of S041 (A2 to A4): uniform $T$ across the interface at leading order, quasi-static inner region, first order in $Wv_n/D_v$ and $W\chi$, limiter inactive near the interface, leading-order profile $\phi_0=\tfrac12(1-\tanh(\eta/\sqrt2))$.
- **A4.** A4: Leak criterion of S071 A6: an ice slab of thickness $\ell_p=10\,\mu$m may conduct at most $\epsilon_{leak}=0.01$ of a gas gap with Hertz-Knudsen resistance on both faces.
- **A5.** A5: Basis of the $G_{lim}$ floor: vapor densities below $\epsilon_\rho\rho_{vs}$ are below the model's declared vapor accuracy target (S071 S9), so the limiter need not tell them apart.
- **A6.** A6: Undershoot estimate: the positive growth drive satisfies $R^+\le1$ (resolved profile), the sink is balanced by diffusion over a width $W$ with normal factor $q_e\approx1$, and $\tau_\phi\ge\tau^{S041}_\phi/1.266$ ($Q\le1.266$ on $\|\bar s\|\le0.5$).
- **A7.** A7: $\rho_{vs}=m_wp_{ice}/(k_BT)$ with $p_{ice}$ from Murphy and Koop Eq. (7) (claim murphy_2005_322a-c001); $D_v=0.2178\times10^{-4}(T/273.15)^{1.81}$ m$^2$/s at 1 atm (claims massman_1998_f7c2-c001, -c007).

## Derivation

### S1. Vapor mobility tensor enhanced along the normal

The anti-trapping current needs $\partial_t\phi$ in $F_1$, which forced the extra field $\phi_t$. I replace it by a diffusivity that is raised from $a_g$ toward 1 along $\nabla\phi$ only. The projector's denominator is regularized with $(\delta_a/W)^2$, the S071 floor scale, so it is finite where $\nabla\phi=0$. The tensor's eigenvalues lie in $[a_g,1]$.

$$
\mathsf M=a_g\mathbf I+(1-a_g)\frac{\nabla\phi\otimes\nabla\phi}{N},\quad N=|\nabla\phi|^2+\frac{\delta_a^2}{W^2},\quad a_g\le\mathrm{eig}(\mathsf M)\le1
$$

*Uses:* given, A2. *Operation:* define the mobility tensor with a regularized normal projector. *Checked by:* `check_s1` in `scratch/check.py`: S1: min(eig - a_g) = -1.0e-15 ; max(eig - 1) = 0.0e+00 ; N at grad phi = 0: 3.665e+03 m^-2 (finite)

### S2. Flux in components with named intermediates

The flux $-\tfrac{D_v}{T}\mathsf M\nabla(\rho_vT)$ keeps the S050 temperature weighting. Writing it with the scalar $G_n$ lets each component name $N$ and $G_n$ once instead of repeating the projector.

$$
G_n=\frac{\nabla\phi\cdot\nabla(\rho_vT)}{N},\qquad J_i=-\frac{D_v(T)}{T}\Big[a_g\,\partial_i(\rho_vT)+(1-a_g)\,\partial_i\phi\,G_n\Big]
$$

*Uses:* S1. *Operation:* expand $\mathsf M\nabla(\rho_vT)$ by components. *Checked by:* `check_s2` in `scratch/check.py`: S2: tensor flux - component flux = Matrix([[0, 0, 0]])

### S3. Water and energy balances, conservation kept

I put the new $\mathbf J$ into the S071 $R_m$ and $R_e$ in place of diffusion plus anti-trapping. Both stay in the form $F_0-\nabla\cdot F_1$ with $F_1$ the physical flux. $R_e-L_{sub}R_m$ is still conduction plus the ice latent source, so the energy budget is unchanged. Integrating over $\Omega$ leaves only boundary fluxes (requirement 4.3).

$$
R_m=-\partial_t[w(\rho_i\phi+a_g\rho_v)]-\nabla\cdot(\psi\mathbf J),\ R_e=-\partial_t[C(T-T_0)+L_{sub}wa_g\rho_v]-\nabla\cdot(-k\nabla T+L_{sub}\psi\mathbf J),\ R_e-L_{sub}R_m=-\partial_t[C(T-T_0)]+L_{sub}\rho_i\partial_t(w\phi)+\nabla\cdot(k\nabla T)
$$

*Uses:* S2, A2. *Operation:* substitute S2 into S071 $R_m$, $R_e$; subtract $L_{sub}R_m$; integrate over $\Omega$. *Checked by:* `check_s7` in `scratch/check.py`: S7: (R_e - L R_m) - [conduction + ice latent source] = 0 ; periodic int d_x J dx = 0.0e+00 (scale 1.3e+00)

### S4. Projector on the inner profile

In the inner region $\nabla\phi=\partial_r\phi_0\,(-\mathbf n)$ with $W\partial_r\phi_0=-\sqrt2\phi_0(1-\phi_0)$. So the normal diffusivity factor is a known function $q_e(\phi_0)$, and the tangential one stays $a_g$. With $\delta_a\to0$, $q_e=1$ wherever $0<\phi_0<1$.

$$
q_e(\phi_0)=a_g+(1-a_g)\frac{2\phi_0^2(1-\phi_0)^2}{2\phi_0^2(1-\phi_0)^2+\delta_a^2}
$$

*Uses:* S1, A3. *Operation:* evaluate $\mathbf n\cdot\mathsf M\mathbf n$ on $\phi_0(\eta)$. *Checked by:* `check_s3` in `scratch/check.py`: S3: projector factor on the tanh profile - 2 phi0^2(1-phi0)^2/(2 phi0^2(1-phi0)^2+delta^2) = 0

### S5. First-order inner vapor profile

Following S041 S5 without the anti-trapping term, the first-order inner balance is $\partial_r(D_vq_eu_1')=(1+u_0)v_n\partial_r\phi_0$. I integrate it from the ice side, where the flux vanishes. For $q_e=1$ this is exactly S041 S6, the profile the anti-trapping current was built to give.

$$
\partial_ru_1=-(1+u_0)\frac{v_n}{D_v}\frac{1-\phi_0}{q_e(\phi_0)}
$$

*Uses:* S4, A3. *Operation:* integrate the first-order inner mass balance over $(-\infty,r)$. *Checked by:* `check_s4` in `scratch/check.py`: S4: d/dr(D q_e u1') - (1+u0) v phi0' = 0 ; flux at ice side (phi0=1): 0

### S6. Thin-interface constants: S041 kept, kinetic constant shifted by pi delta_a/4

Matching and solvability go as in S041 S7 to S12, with $G_e=-\int_0^\eta(1-\phi_0)/q_e$. $\lambda_c$ is unchanged, and $\tau_\phi$ keeps its form with $a_e=\hat F_e-\hat K_e$. Only $\hat F_e$ moves, by $(\pi/4)\delta_a$ to leading order, so $a_e=0.5538925$. The ice-side vapor integral $Z_e=0.4926$ is close to S041's 0.4901; with no enhancement it would be 8.14.

$$
a_e=\hat F_e-\hat K_e=a_k-\frac{\pi}{4}\delta_a=0.5538925,\ \lambda_c=\frac{\sqrt2W}{6d_0},\ \tau^{S041}_\phi=\frac{W^2}{\rho_{vs}d_0}\Big[\rho_i\beta_{sub}+a_e(\rho_i-\rho_{vs})\frac{W}{D_v}\Big]
$$

*Uses:* S5, A3. *Operation:* asymptotic matching and solvability with $q_e$; numerical quadrature. *Checked by:* `check_s5` in `scratch/check.py`: S5: q=1 (S041): F=0.4901291 K=-0.0637712 a=0.5539003 Z=0.4901 ; q_e (delta=delta_a): F=0.4901212 K=-0.0637712 a_e=0.5538925 Z=0.4926 ; a_k - a_e = 7.855e-06 ; pi/4 delta_a = 7.854e-06 ; (a_k - a(delta))/delta for delta=1e-4,1e-5,1e-6: ['0.7860', '0.7855', '0.7854'] pi/4 = 0.7854 ; no enhancement (q=a_g): a=1.06e-05 Z=8.141

### S7. Stretching and surface-diffusion excesses still vanish

The enhancement acts only along $\mathbf n$, so the tangential diffusivity is still $a_g$, and the storage still uses $\phi$ and $a_g$. Their excesses over sharp steps (gas side 1, ice side $\delta_a$) vanish by the symmetry of $\phi_0$, as in S041 S14. So the Stefan condition has no $O(W)$ correction.

$$
\int_{-\infty}^{\infty}\big[a_g(\phi_0)-(\Theta(\eta)+\delta_a\Theta(-\eta))\big]d\eta=0,\qquad\int_{-\infty}^{\infty}\big[\phi_0-\Theta(-\eta)\big]d\eta=0
$$

*Uses:* S1, S4. *Operation:* evaluate the excess integrals. *Checked by:* `check_s6` in `scratch/check.py`: S6: tangential (surface-diffusion) excess int(a_g - step) = 1.7e-15 ; stretching excess int(phi - step) = -1.8e-15

### S8. Positivity without the vapor factor in the flux

The anti-trapping flux needed $\sigma_v$ to protect positivity; the new flux needs nothing extra. At a first interior zero of $\rho_v$ we have $\nabla\rho_v=0$ and a positive semidefinite Hessian, so the flux divergence is $D_v\psi\,\mathsf M:\mathsf H\ge0$, because $\mathsf M$ is also positive semidefinite (S1). The term in $\rho_v\nabla T$ vanishes there.

$$
wa_g\partial_t\rho_v\big|_{\rho_v=0}=-w\rho_i\partial_t\phi+\psi D_v\,\mathsf M:\mathsf H,\qquad\mathsf M:\mathsf H\ge a_g\,\mathrm{tr}\,\mathsf H\ge0
$$

*Uses:* S1, S3. *Operation:* first-touch argument at $\rho_v=0$, $\nabla\rho_v=0$. *Checked by:* `check_s8` in `scratch/check.py`: S8: min over samples of M:H / tr(H) at a minimum = 2.65e-04 (>= delta_a = 1e-05)

### S9. Leak through ice and the updated delta_a bound

Across a flat ice slab the normal factor is $q_e$. In the ice tail, $q_e\approx(1-\phi)+\delta_a+2(1-\phi)^2/\delta_a^2$, which stays above $\delta_a$ down to $1-\phi=\delta_a^{3/2}/\sqrt2$. This lengthens each conducting tail, so the slab is shortened by $c_t=4.115\,\mu$m instead of S071's 2.689. The S071 bound still holds: $\delta_a=10^{-5}$ is below $1.907\times10^{-5}$ at the worst case, with a leak ratio of $5.24\times10^{-3}$.

$$
c_t=\sqrt2W\ln(\sqrt2\delta_a^{-3/2}),\quad r_{leak}=\delta_a\frac{\ell_p+2\ell_k}{\ell_p-c_t}\le\epsilon_{leak}\Rightarrow\delta_a\le\epsilon_{leak}\frac{\ell_p-c_t}{\ell_p+2\ell_{k,max}}=1.907\times10^{-5}
$$

*Uses:* S4, A4. *Operation:* series resistance $\int dx/q_e$ across the slab; solve $r_{leak}\le\epsilon_{leak}$. *Checked by:* `check_s9` in `scratch/check.py`: S9: ln term = 17.6160 ; c_t = 4.1151e-06 m ; numeric shortening: 10 um: 4.1155e-06 m, 5 um: 4.1147e-06 m ; ell_kmax = 1.5376e-03 m ; delta_a upper bound = 1.907e-05 ; leak ratio at delta_a=1e-5: 5.243e-03 ; thinnest ice with <=1% leak: 7.198e-06 m (alpha=1e-4), 4.427e-06 m (alpha=1e-3)

### S10. Floor of G_lim (derived choice)

S073.Q3 requires $G_{lim}$ to be finite at $\rho_v=0$. I floor its denominator at $\rho_{fl}=\epsilon_\rho\rho_{vs}(T)$, which uses only S071 scales; both arguments of the inner Max are in kg m$^{-3}$. Basis: vapor densities below $\epsilon_\rho\rho_{vs}$ are below the model's declared accuracy target (S071 S9). $\rho_{fl}$ is also far below the limiter threshold $\epsilon_v\rho_{vs}$. The limiter is unchanged wherever $\rho_v\ge\rho_{fl}$, and $G_{lim}\le(\epsilon_v/\epsilon_\rho-1)\max(\partial_t\phi,0)\le2.55\times10^3\max(\partial_t\phi,0)$.

$$
G_{lim}=\max\Big(0,\frac{\epsilon_v\rho_{vs}(T)}{\max(\rho_v,\epsilon_\rho\rho_{vs}(T))}-1\Big)\max(\partial_t\phi,0),\qquad G_{lim}\big|_{\rho_v=0}=\Big(\frac{\epsilon_v}{\epsilon_\rho}-1\Big)\max(\partial_t\phi,0)
$$

*Uses:* A5, given. *Operation:* replace $\rho_v$ in the denominator by $\max(\rho_v,\rho_{fl})$. *Checked by:* `check_s10` in `scratch/check.py`: S10: G_lim(rho_v=0) = phi_t*Max(0, (-epsilon_rho + epsilon_v)/epsilon_rho) ; T_0=193.15: eps_rho/eps_v=5.544e-04, max G_lim/phi_t=1.803e+03, rho_fl=3.409e-13 ; T_0=273.15: eps_rho/eps_v=3.920e-04, max G_lim/phi_t=2.550e+03, rho_fl=1.900e-09 ; floored - unfloored at rho_v/rho_vs = 5e-7,1e-6,1e-4,2e-3: [-2.3e-13, -1.1e-13, 0.0, 0.0]

### S11. Error the floor adds

Below $\rho_{fl}$, growth is no longer stopped: it continues at up to $e_{lim}=\epsilon_\rho/\epsilon_v$ ($5.5\times10^{-4}$ to $3.9\times10^{-4}$) of the unlimited rate. So exact positivity becomes approximate. A quasi-steady balance over $W$ (A6), with $\tau_\phi\ge W^2\rho_i\beta_{sub}/(1.266\rho_{vs}d_0)$, gives an undershoot of order $1.266\,e_{lim}\,d_0/\ell_k$ of $\rho_{vs}$. The worst case is $\alpha_c=1$, $T_{lo}$: $9.6\times10^{-6}$; it is $3.0\times10^{-6}$ at $T_{hi}$, and smaller for $\alpha_c<1$. This is an estimate, not a proof.

$$
\frac{|\rho_v^-|}{\rho_{vs}}\lesssim\frac{\rho_i e_{lim}R^+W^2}{\tau_\phi D_v\rho_{vs}}\le1.266\,e_{lim}\frac{d_0}{\ell_k}\le e_{neg}=1.266\frac{\epsilon_\rho}{\epsilon_v}\frac{d_0(T_{lo})}{\ell_{k,min}}=9.6\times10^{-6}
$$

*Uses:* S10, S8, A6. *Operation:* bound the growth rate at $\rho_v<\rho_{fl}$; balance the sink against diffusion over $W$. *Checked by:* `check_s11` in `scratch/check.py`: S11: worst case alpha_c=1: T=193.15 d0/ell_k=1.362e-02 e_neg=9.56e-06 ; T=233.15 d0/ell_k=8.821e-03 e_neg=5.13e-06 ; T=273.15 d0/ell_k=6.119e-03 e_neg=3.04e-06

### S12. Phase-field equation without the rate field

With anti-trapping gone, $\partial_t\phi$ appears only in $F_0$ (in the relaxation term and in $G_{lim}$), which the format allows. So $R_{\phi_t}$ and the field $\phi_t$ are dropped. The fields are $\psi_s,\phi,\rho_v,T$. $R_\phi$ is otherwise the S050 S3 residual.

$$
R_\phi=w\tau_\phi(\partial_t\phi+G_{lim})-\nabla\cdot(\psi W^2\nabla\phi)+\psi f'(\phi)-\psi\lambda_c(T)g'(\phi)U-\sqrt2W\cos\theta\,\phi(1-\phi)|\nabla\psi|=0
$$

*Uses:* S10, A2. *Operation:* substitute $\phi_t\to\partial_t\phi$ in S050 $R_\phi$ and delete $R_{\phi_t}$. *Checked by:* none (A pure substitution of names. Its parsed form is part of check_result, which confirms that every name is declared.)

### S13. Output contract: forward maps, back maps, values in grains

Forward: $f_i=w\phi$, $f_g=w(1-\phi)$, $f_r=1-w$, $T_{out}=T$, $\rho_{out}=\rho_v$. Back: $p_w=(f_i+f_g-\delta_w)/(1-\delta_w)=S_m(\psi_s)$, $\psi_s=S_m^{-1}(p_w)$, which is exact because $\psi_s\in[0,1]$ by the maximum principle; $\phi=f_i/(f_i+f_g)$ with $f_i+f_g=w\ge\delta_w>0$; $T$ and $\rho_v$ directly. In grains: $\phi=0$ (from $\phi_0=\min(1,f_{ice,0}/w)$ and frozen there); $\rho_v=\rho_{v,0}$ (frozen, no meaning); $T$ and $\psi_s$ are physical.

$$
f_i=w\phi,\ f_g=w(1-\phi),\ f_r=1-w;\quad\psi_s=\tfrac12(2\min(p_w,\tfrac12))^{1/m}+\tfrac12-\tfrac12(2-2\max(p_w,\tfrac12))^{1/m},\ \phi=\frac{f_i}{f_i+f_g}
$$

*Uses:* S12, A2. *Operation:* evaluate the fractions; invert pointwise. *Checked by:* `check_s12` in `scratch/check.py`: S12: round trip on 0.05<=psi_s<=0.95: psi_s err 1.1e-13, phi err 1.1e-16 ; exact inverse branch psi_s<=1/2: 0 ; f_i+f_g+f_r-1 = 1.1e-16

### S14. Units

Every term of $R_m$ is in kg m$^{-3}$ s$^{-1}$, every term of $R_e$ in W m$^{-3}$, and $R_\phi$ is dimensionless. $N$ is in m$^{-2}$, $G_n$ in K kg m$^{-3}$, $\mathbf J$ in kg m$^{-2}$ s$^{-1}$ and $G_{lim}$ in s$^{-1}$. Both arguments of $\max(\rho_v,\rho_{fl})$ are in kg m$^{-3}$.

$$
[N]=\mathrm{m^{-2}},\ [G_n]=\mathrm{K\,kg\,m^{-3}},\ [\mathbf J]=\mathrm{kg\,m^{-2}s^{-1}},\ [R_m]=\mathrm{kg\,m^{-3}s^{-1}},\ [G_{lim}]=\mathrm{s^{-1}},\ [\rho_{fl}]=[\rho_v]
$$

*Uses:* S2, S3, S10, S12. *Operation:* pint evaluation of each term. *Checked by:* `check_s13` in `scratch/check.py`: S13: N: 1 / meter ** 2 ; G_n: kelvin * kilogram / meter ** 3 ; J: kilogram / meter ** 2 / second ; R_m terms equal: True kilogram / meter ** 3 / second ; R_e terms equal: True ; R_phi terms dimensionless: True ; G_lim: 1 / second ; Max(rho_v, rho_fl) units match: True ; c_t: meter

### S15. Collected result

The tuple defines each repeated sub-expression once by name: $S_m$, $w$, $a_g$, $N$, $G_n$, $J_{x,y,z}$, $k$, $C$, $U$, $\rho_{fl}$, $G_{lim}$, $\bar s$, $\tau_\phi$, $\lambda_c$, $\tau^{S041}_\phi$, $a_e$. Then come the four field equations; the contract with its back maps and initial map; the leak and round-off bounds on $\delta_a$; $\epsilon_\rho$; and the error sizes $e_{lim}$, $e_{neg}$, $\Delta a_e$. Entries with $\le0$ meaning are the two $\delta_a$ bounds.

$$
(R_{S_m},R_w,R_{a_g},R_N,R_{G_n},R_{J_x},R_{J_y},R_{J_z},R_k,R_C,R_U,R_{\rho_{fl}},R_{G_{lim}},R_{\bar s},R_{\tau_\phi},R_{\lambda_c},R_{\tau^{S041}},R_{a_e},R_{\psi_s},R_\phi,R_m,R_e,\dots,R_{\Delta a_e})
$$

*Uses:* S2, S3, S6, S9, S10, S11, S12, S13. *Operation:* collect the relations. *Checked by:* `check_result` in `scratch/check.py`: RESULT: entries 41 ; chars 5096 (< 6000: True) ; undeclared: [] ; reserved bare names: []

## Result

$$
\begin{aligned}&\mathsf M=a_g\mathbf I+(1-a_g)\frac{\nabla\phi\otimes\nabla\phi}{N},\ N=|\nabla\phi|^2+\frac{\delta_a^2}{W^2},\ G_n=\frac{\nabla\phi\cdot\nabla(\rho_vT)}{N},\ \mathbf J=-\frac{D_v}{T}\big[a_g\nabla(\rho_vT)+(1-a_g)G_n\nabla\phi\big],\\&R_{\psi_s}=\psi_s-P_m-\nabla\cdot(\ell_s^2\nabla\psi_s)=0,\ R_\phi=w\tau_\phi(\partial_t\phi+G_{lim})-\nabla\cdot(\psi W^2\nabla\phi)+\psi f'-\psi\lambda_cg'U-\sqrt2W\cos\theta\,\phi(1-\phi)|\nabla\psi|=0,\\&R_m=-\partial_t[w(\rho_i\phi+a_g\rho_v)]-\nabla\cdot(\psi\mathbf J)=0,\ R_e=-\partial_t[C(T-T_0)+L_{sub}wa_g\rho_v]-\nabla\cdot(-k\nabla T+L_{sub}\psi\mathbf J)=0,\\&G_{lim}=\max\Big(0,\frac{\epsilon_v\rho_{vs}}{\max(\rho_v,\epsilon_\rho\rho_{vs})}-1\Big)\max(\partial_t\phi,0),\ \lambda_c=\frac{\sqrt2W}{6d_0},\ \tau^{S041}_\phi=\frac{W^2}{\rho_{vs}d_0}\Big[\rho_i\beta_{sub}+a_e(\rho_i-\rho_{vs})\frac{W}{D_v}\Big],\ a_e=0.5539003-\tfrac{\pi}{4}\delta_a,\\&f_i=w\phi,\ f_g=w(1-\phi),\ f_r=1-w,\ \psi_s=S_m^{-1}\Big(\tfrac{f_i+f_g-\delta_w}{1-\delta_w}\Big),\ \phi=\tfrac{f_i}{f_i+f_g},\ c_t=\sqrt2W\ln(\sqrt2\delta_a^{-3/2}),\ \delta_a\le\epsilon_{leak}\frac{\ell_p-c_t}{\ell_p+2\ell_{k,max}},\ e_{neg}=1.266\frac{\epsilon_\rho}{\epsilon_v}\frac{d_0(T_{lo})}{\ell_{k,min}}\end{aligned}
$$

Graded SymPy form:

```
(S_sh(psi_s(x, y, z, t)) - (2*Min(Max(psi_s(x, y, z, t), 0), 1/2))**m_sh*(1 - (2 - 2*Max(Min(psi_s(x, y, z, t), 1), 1/2))**m_sh/2), w_wt(x, y, z, t) - (delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t))), a_g(phi(x, y, z, t)) - (delta_a + (1 - delta_a)*Min(Max(1 - phi(x, y, z, t), 0), 1)), N_pr(x, y, z, t) - (Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2 + delta_a**2/W**2), G_n(x, y, z, t) - (Derivative(phi(x, y, z, t), x)*Derivative(rho_v(x, y, z, t)*T(x, y, z, t), x) + Derivative(phi(x, y, z, t), y)*Derivative(rho_v(x, y, z, t)*T(x, y, z, t), y) + Derivative(phi(x, y, z, t), z)*Derivative(rho_v(x, y, z, t)*T(x, y, z, t), z))/N_pr(x, y, z, t), J_x(x, y, z, t) + D_v(T(x, y, z, t))*(a_g(phi(x, y, z, t))*Derivative(rho_v(x, y, z, t)*T(x, y, z, t), x) + (1 - a_g(phi(x, y, z, t)))*Derivative(phi(x, y, z, t), x)*G_n(x, y, z, t))/T(x, y, z, t), J_y(x, y, z, t) + D_v(T(x, y, z, t))*(a_g(phi(x, y, z, t))*Derivative(rho_v(x, y, z, t)*T(x, y, z, t), y) + (1 - a_g(phi(x, y, z, t)))*Derivative(phi(x, y, z, t), y)*G_n(x, y, z, t))/T(x, y, z, t), J_z(x, y, z, t) + D_v(T(x, y, z, t))*(a_g(phi(x, y, z, t))*Derivative(rho_v(x, y, z, t)*T(x, y, z, t), z) + (1 - a_g(phi(x, y, z, t)))*Derivative(phi(x, y, z, t), z)*G_n(x, y, z, t))/T(x, y, z, t), k_v(x, y, z, t) - (k_i*w_wt(x, y, z, t)*phi(x, y, z, t) + k_a*w_wt(x, y, z, t)*(1 - phi(x, y, z, t)) + k_r*(1 - w_wt(x, y, z, t))), C_v(x, y, z, t) - (c_i*rho_i*w_wt(x, y, z, t)*phi(x, y, z, t) + C_g*w_wt(x, y, z, t)*(1 - phi(x, y, z, t)) + c_r*rho_r*(1 - w_wt(x, y, z, t))), U_s(x, y, z, t) - (rho_v(x, y, z, t)/rho_vs(T(x, y, z, t)) - 1), rho_fl(T(x, y, z, t)) - eps_rho*rho_vs(T(x, y, z, t)), G_lim(x, y, z, t) - Max(0, eps_v*rho_vs(T(x, y, z, t))/Max(rho_v(x, y, z, t), rho_fl(T(x, y, z, t))) - 1)*Max(Derivative(phi(x, y, z, t), t), 0), s_bar(x, y, z, t) - Min(Max(lam_c(T(x, y, z, t))*U_s(x, y, z, t), -s_cap), s_cap), tau_phi(x, y, z, t) - tau_S041(T(x, y, z, t))/(1 + 1.9582*s_bar(x, y, z, t)**2 - 7.5986*s_bar(x, y, z, t)**4 + 24.7965*s_bar(x, y, z, t)**6 - 34.8477*s_bar(x, y, z, t)**8), lam_c(T(x, y, z, t)) - 2**(1/2)*W*rho_i*k_B*T(x, y, z, t)/(6*gamma_iv*m_w), tau_S041(T(x, y, z, t)) - W**2*rho_i*k_B*T(x, y, z, t)*(rho_i*(6.283185307179586*m_w/(k_B*T(x, y, z, t)))**(1/2)/alpha_c + a_e*(rho_i - rho_vs(T(x, y, z, t)))*W/D_v(T(x, y, z, t)))/(rho_vs(T(x, y, z, t))*gamma_iv*m_w), a_e - (0.5539003 - 0.7853982*delta_a), psi_s(x, y, z, t) - pore_mask(x, y, z) - Derivative(ell_s**2*Derivative(psi_s(x, y, z, t), x), x) - Derivative(ell_s**2*Derivative(psi_s(x, y, z, t), y), y) - Derivative(ell_s**2*Derivative(psi_s(x, y, z, t), z), z), w_wt(x, y, z, t)*tau_phi(x, y, z, t)*(Derivative(phi(x, y, z, t), t) + G_lim(x, y, z, t)) - Derivative(W**2*S_sh(psi_s(x, y, z, t))*Derivative(phi(x, y, z, t), x), x) - Derivative(W**2*S_sh(psi_s(x, y, z, t))*Derivative(phi(x, y, z, t), y), y) - Derivative(W**2*S_sh(psi_s(x, y, z, t))*Derivative(phi(x, y, z, t), z), z) + 2*S_sh(psi_s(x, y, z, t))*phi(x, y, z, t)*(1 - phi(x, y, z, t))*(1 - 2*phi(x, y, z, t)) - 30*S_sh(psi_s(x, y, z, t))*lam_c(T(x, y, z, t))*phi(x, y, z, t)**2*(1 - phi(x, y, z, t))**2*U_s(x, y, z, t) - 2**(1/2)*W*cos_theta*phi(x, y, z, t)*(1 - phi(x, y, z, t))*(Derivative(S_sh(psi_s(x, y, z, t)), x)**2 + Derivative(S_sh(psi_s(x, y, z, t)), y)**2 + Derivative(S_sh(psi_s(x, y, z, t)), z)**2)**(1/2), -Derivative(w_wt(x, y, z, t)*(rho_i*phi(x, y, z, t) + a_g(phi(x, y, z, t))*rho_v(x, y, z, t)), t) - Derivative(S_sh(psi_s(x, y, z, t))*J_x(x, y, z, t), x) - Derivative(S_sh(psi_s(x, y, z, t))*J_y(x, y, z, t), y) - Derivative(S_sh(psi_s(x, y, z, t))*J_z(x, y, z, t), z), -Derivative(C_v(x, y, z, t)*(T(x, y, z, t) - T_0) + L_sub*w_wt(x, y, z, t)*a_g(phi(x, y, z, t))*rho_v(x, y, z, t), t) - Derivative(-k_v(x, y, z, t)*Derivative(T(x, y, z, t), x) + L_sub*S_sh(psi_s(x, y, z, t))*J_x(x, y, z, t), x) - Derivative(-k_v(x, y, z, t)*Derivative(T(x, y, z, t), y) + L_sub*S_sh(psi_s(x, y, z, t))*J_y(x, y, z, t), y) - Derivative(-k_v(x, y, z, t)*Derivative(T(x, y, z, t), z) + L_sub*S_sh(psi_s(x, y, z, t))*J_z(x, y, z, t), z), f_i(x, y, z, t) - w_wt(x, y, z, t)*phi(x, y, z, t), f_g(x, y, z, t) - w_wt(x, y, z, t)*(1 - phi(x, y, z, t)), f_r(x, y, z, t) - (1 - w_wt(x, y, z, t)), p_w(x, y, z, t) - (f_i(x, y, z, t) + f_g(x, y, z, t) - delta_w)/(1 - delta_w), psi_s(x, y, z, t) - ((2*Min(p_w(x, y, z, t), 1/2))**(1/m_sh)/2 + 1/2 - (2 - 2*Max(p_w(x, y, z, t), 1/2))**(1/m_sh)/2), phi(x, y, z, t) - f_i(x, y, z, t)/(f_i(x, y, z, t) + f_g(x, y, z, t)), T_out(x, y, z, t) - T(x, y, z, t), rho_out(x, y, z, t) - rho_v(x, y, z, t), phi_0(x, y, z) - Min(1, f_ice0(x, y, z)/w_wt(x, y, z, t)), ln_t - (1.5*ln_ida + 0.34657359), c_t - 2**(1/2)*W*ln_t, ell_kmax - 2.506628274631*(m_w/(k_B*T_hi))**(1/2)*D_v(T_hi)/alpha_cmin, delta_a - eps_leak*(ell_p - c_t)/(ell_p + 2*ell_kmax), eps_mach*rho_i/rho_vs(T_lo) - delta_a, eps_rho - 0.01*gamma_iv*m_w/(rho_i*k_B*T_0*R_ref), e_lim - eps_rho/eps_v, ell_kmin - 2.506628274631*(m_w/(k_B*T_lo))**(1/2)*D_v(T_lo), e_neg - 1.266*e_lim*gamma_iv*m_w/(rho_i*k_B*T_lo*ell_kmin), da_e - 0.7853982*delta_a)
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Shift of the kinetic constant by the projector regularization ($a_k-a_e=(\pi/4)\delta_a$) | Kept in the model through $a_e$. Using S041's $a_k$ instead would err by $1.4\times10^{-5}$ of the thin-interface term, which is itself $2.5\times10^{-4}$ to 4 times the Hertz-Knudsen term over the $T$ and $\alpha_c$ ranges (S041 S16), so at most $6\times10^{-5}$ of $\beta_{sub}$. |
| Kinetics gap of the $T$-only thin-interface term (S041 S13) with $a_e$ | $\delta\beta/\beta_{sub}=(\rho_{vs}/\rho_i)\|U_i\|a_eW/\ell_k$. It is linear in $W$: $1.9\times10^{-5}$ at $W=1\,\mu$m (S041) becomes about $3\times10^{-6}$ at $W=0.165\,\mu$m, in the worst case $273.15$ K, $\alpha_c=1$, $\|U_i\|=1$. |
| Interface profiles away from the equilibrium tanh (initial or strongly driven states) | Then $W\|\nabla\phi\|\ne\sqrt2\phi(1-\phi)$ and $q_e$ differs from S4. This enters only through second-order thin-interface terms, $O((W\chi)^2)$ and $O((\lambda_cU)^2)$. Those are already bounded by S048/S049 (for example $\epsilon_\chi=0.04$), not by this step. |
| Residual growth below the $G_{lim}$ floor | Kept in the model. Growth fraction $e_{lim}=\epsilon_\rho/\epsilon_v\le5.5\times10^{-4}$, and estimated undershoot $\|\rho_v^-\|/\rho_{vs}\le9.6\times10^{-6}$ (worst case $\alpha_c=1$, 193 K). It acts only where $\rho_v<\epsilon_\rho\rho_{vs}$, far from physical states. |
| Unchanged S042 heat-jump results and S048/S049 bound list | Not repeated in the tuple: $J_k=3.352$, $G_g=3.3612$, the $W$ and $\xi_g$ bounds, and the value rules depend on $\lambda_c$, the form of $\tau_\phi$, the conductivity interpolation and the wetting term. None of these changes here beyond $a_e/a_k-1=-1.4\times10^{-5}$, so they hold as stated in S042, S048 and S049. |
| Grain-side terms of the enhancement | The flux is multiplied by $\psi$, so the enhancement does not act inside grains. Where $\nabla\phi$ is parallel to a wall in the $\xi_g$ layer, the extra normal flux is still cut by $\psi$, as for the S050 diffusion term. |

## Questions

- {'to': 'foreman', 'text': "Neither the S077 answer nor the text of S073.Q3 was in my inputs. So I derived the normal enhancement myself: the mobility a_g I + (1 - a_g) grad(phi) grad(phi)^T / (\|grad phi\|^2 + (delta_a/W)^2). The projector regularization alone keeps it inside the interface. It reproduces the S041 inner profile, with a_e = a_k - (pi/4) delta_a = 0.5538925. Please compare it with S077's design before the model file is written."}
- {'to': 'foreman', 'text': 'The G_lim floor (rho_fl = eps_rho rho_vs) makes positivity approximate, not exact. Growth below rho_fl is allowed at up to eps_rho/eps_v (at most 5.5e-4) of the unlimited rate. I estimate the undershoot at most 9.6e-6 rho_vs (alpha_c = 1, 193 K), but that is an estimate, not a proof. Requirement 4.8 says rho_v is never negative. Accept this as a known limit, or should the tests clip outputs at 0? Note: eps_v comes from S050/S039, not S071; the floor itself uses only S071 scales (eps_rho, rho_vs).'}
- {'to': 'foreman', 'text': 'The projector lengthens the conducting ice tails. The slab shortening rises from 2.69 to 4.12 um. delta_a = 1e-5 still meets the 1% leak bound at ell_p = 10 um for every T and alpha_c (bound 1.907e-5, ratio 5.2e-3). But the known limit moves: ice thinner than 7.2 um (alpha_c = 1e-4) or 4.4 um (alpha_c = 1e-3) now leaks more than 1% (S071: 5.8 and 3.0 um). Please confirm this is acceptable.'}
- {'to': 'foreman', 'text': 'Model-file note: Derivative(phi, t) now appears inside Max in F_0 (in G_lim). The generator must differentiate Max(phi_t, 0) and Max(rho_v, rho_fl) piecewise for the Jacobian.'}

