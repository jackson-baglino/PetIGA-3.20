# 20261125-201254_S067_derive

Run `20261126-153644_20261125-201254_S067_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Fresh rerun of S066, which was interrupted before any check. Inputs: S031, S038-S050, reads S055, S060, S061. Follow your accepted S066.Q2 route, items 1-6. Check each item before using it, and write each check small, self-contained, fast and in one piece. (A) Derive delta_a, the floor on the gas factor of vapor storage, vapor flux and latent energy storage, at all times. Give its upper bound from leakage and its lower bound from round-off. Relax eps_rho only where the gas fraction is negligible. Declare that threshold as a derived choice. State the rho_v error there and why no output read there is affected. Keep the solver tolerance well above round-off under the chain rule with new-time coefficients. Bound the effect on water mass (4.3) and on the rho_v output over the T and alpha_c ranges. Show by construction that fractions stay physical (4.8). (B) Write the psi-based contract and its exact inverse within a stated round-off tolerance, with each field's value inside grains. Use the cancellation-free S_m. (C) In each Max, Min or Abs, all arguments carry the same units. Use declared scales as derived choices, and declare Max, Min and Abs as functions. The initial-ice mass error is a known limit: give its bound and its scaling with xi_g. Per S066.Q3, take R = 24 um and ell_p = 10 um with their stated bases, and show the scaling with ell_p. Cite only S061 Murphy and massman_1998_f7c2-c001 and -c007. No reserved SymPy names. Check units.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $g_a(\phi)$ | floored gas factor delta_a + (1 - delta_a)(1 - Pi_c(phi)); multiplies vapor storage, vapor diffusive flux and latent energy storage | 1 | 0.5 | introduced |
| $\Pi(\phi)$ | phase field clamped to [0,1]: Min(Max(phi,0),1) | 1 | 0.5 | introduced |
| $\delta_a$ | floor on the gas factor (regularization, derived window 1.08e-8 to 2.69e-6; chosen value 1e-6) | 1 | 1e-06 | introduced |
| $\mathbf J_a$ | water flux per unit pore-weighted area with the floored gas factor; the physical flux is psi J_a | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $\psi_s$ | field psi_s(x,y,z,t): smoothed pore indicator (S050); physical everywhere, about 0.5 exp(d/ell_s) inside grains | 1 | 1 | introduced |
| $\phi$ | field phi(x,y,z,t): ice phase field in the pore; value 0 inside grains (no meaning there) | 1 | 0.5 | introduced |
| $\phi_t$ | field phi_t(x,y,z,t): auxiliary field equal to d(phi)/dt; 0 inside grains | $\mathrm{s^{-1}}$ | 1e-05 | introduced |
| $\rho_v$ | field rho_v(x,y,z,t): vapor density per unit gas volume; inside grains it keeps its initial value (no meaning there) | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $T$ | field T(x,y,z,t): temperature, physical in ice, gas and grain | $\mathrm{K}$ | 200 | introduced |
| $S_m(\psi_s)$ | cancellation-free sharpening 0.5(2Min(Max(psi_s,0),0.5))^m + 0.5(1 - (2 - 2Max(Min(psi_s,1),0.5))^m); equals psi | 1 | 0.5 | introduced |
| $S_m^{-1}(\psi)$ | cancellation-free inverse 0.5(2Min(Max(psi,0),0.5))^(1/m) + 0.5(1 - (2 - 2Max(Min(psi,1),0.5))^(1/m)) | 1 | 0.5 | introduced |
| $w$ | storage weight and pore fraction delta_w + (1 - delta_w) psi | 1 | 1 | introduced |
| $\psi_r$ | psi recovered from the output fractions, (f_i + f_g - delta_w)/(1 - delta_w) | 1 | 1 | introduced |
| $f_i$ | output ice volume fraction w Pi(phi) | 1 | 0.4 | introduced |
| $f_g$ | output gas volume fraction w (1 - Pi(phi)) | 1 | 0.3 | introduced |
| $f_r$ | output grain volume fraction 1 - w | 1 | 0.3 | introduced |
| $m$ | sharpening exponent ell_s/xi_g (S050), 5.4566 | 1 | 5.46 | introduced |
| $\delta_w$ | storage-weight floor of S043/S050, 1e-6 | 1 | 1e-06 | introduced |
| $G_{lim}(\phi_t,\rho_v,T)$ | growth limiter of S039 written with the declared time scale: Max(0, eps_v rho_vs/rho_v - 1) Max(t_sc phi_t, 0)/t_sc | $\mathrm{s^{-1}}$ | 0 | introduced |
| $t_{sc}$ | declared time scale that makes both arguments of Max dimensionless (derived choice; any positive value gives the same G_lim; 1 s) | $\mathrm{s}$ | 1 | introduced |
| $\sigma_v(\rho_v,T)$ | vapor-availability factor of S039, Min(1, rho_v/(eps_v rho_vs)) | 1 | 1 | introduced |
| $\epsilon_v$ | limiter threshold of S039, 1e-3 | 1 | 0.001 | introduced |
| $D_v(T)$ | vapor diffusivity in air, 2.178e-5 m^2/s (p_0/p)(T/273.15)^1.81 (claims massman_1998_f7c2-c001 for the law form, massman_1998_f7c2-c007 for 0.2178 cm^2/s and 1.81) | $\mathrm{m^{2}\,s^{-1}}$ | 1.2e-05 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density over ice m_w p_ice(T)/(k_B T), p_ice from Murphy and Koop 2005 Eq. (7) (claim murphy_2005_322a-c001) | $\mathrm{kg\,m^{-3}}$ | 1.6e-06 | introduced |
| $\tau_\phi(T,\rho_v)$ | phase-field relaxation time of S050 (unchanged here) | $\mathrm{s}$ | 2.4e+05 | introduced |
| $\lambda_c(T)$ | coupling constant of S050 (unchanged here) | 1 | 29 | introduced |
| $W$ | ice-gas interface width (numerical length, S050 value rule W = h = 0.16518 um) | $\mathrm{m}$ | 1.65e-07 | introduced |
| $a_{at}$ | anti-trapping coefficient 1/sqrt2 (S050) | 1 | 0.707 | introduced |
| $\rho_i$ | ice density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $L_{sub}$ | latent heat of sublimation (parameters.json) | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $T_0$ | run temperature, also the energy reference temperature (S050) | $\mathrm{K}$ | 200 | introduced |
| $C_g$ | volumetric heat capacity of pore air (S038/S050) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.91e+03 | introduced |
| $c_i$ | ice specific heat (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 1.96e+03 | introduced |
| $c_r$ | grain specific heat (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 840 | introduced |
| $\rho_r$ | grain density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 2.9e+03 | introduced |
| $k_i$ | ice conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 2.29 | introduced |
| $k_a$ | air conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 0.02 | introduced |
| $k_r$ | grain conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.7 | introduced |
| $C$ | volumetric heat capacity w phi rho_i c_i + w(1-phi)C_g + (1-w) rho_r c_r (S050, unchanged) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1e+06 | introduced |
| $k$ | conductivity w phi k_i + w(1-phi)k_a + (1-w)k_r (S050, unchanged) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.2 | introduced |
| $k_B$ | Boltzmann constant (parameters.json) | $\mathrm{J\,K^{-1}}$ | 1.38e-23 | introduced |
| $m_w$ | mass of a water molecule (parameters.json) | $\mathrm{kg}$ | 2.99e-26 | introduced |
| $\gamma_{iv}$ | ice-vapor surface energy (parameters.json) | $\mathrm{J\,m^{-2}}$ | 0.109 | introduced |
| $\alpha_c$ | condensation coefficient (run condition, 1e-4 to 1) | 1 | 0.001 | introduced |
| $\alpha_{min}$ | smallest condensation coefficient of the brief, 1e-4 | 1 | 0.0001 | introduced |
| $T_{hi}$ | highest temperature of the brief, 273.15 K (largest ell_k) | $\mathrm{K}$ | 273 | introduced |
| $\ell_k$ | kinetic length beta_sub D_v at the run conditions | $\mathrm{m}$ | 9.8e-05 | introduced |
| $\ell_{k,max}$ | largest kinetic length over the ranges, at T_hi and alpha_min: 1.538e-3 m | $\mathrm{m}$ | 0.00154 | introduced |
| $\ell_p$ | pore-scale diffusion distance between ice surfaces, 10 um (S048 A5, estimate) | $\mathrm{m}$ | 1e-05 | introduced |
| $R$ | ice half-size: half-thickness of an ice slab in the leakage model and the largest ice radius whose curvature must be resolved; 24 um per S066.Q3 (basis not in my inputs; read here as half the 48 um sample side) | $\mathrm{m}$ | 2.4e-05 | introduced |
| $\Gamma$ | gradient of the saturation density rho_vs gamma_T G in the leakage column | $\mathrm{kg\,m^{-4}}$ | 0.0011 | introduced |
| $G$ | temperature gradient, 1 K per 90 um | $\mathrm{K\,m^{-1}}$ | 1.11e+04 | introduced |
| $\gamma_T$ | d ln rho_vs/dT | $\mathrm{K^{-1}}$ | 0.159 | introduced |
| $J$ | vapor flux through a gas gap in the leakage column | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-09 | introduced |
| $J_l$ | vapor flux through an ice slab carried by the floor | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-15 | introduced |
| $X$ | water flux carried by ice motion, rho_i times the slab speed, J - J_l | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-09 | introduced |
| $c_X$ | leak coefficient of the slab speed: 1 + ell_k ell_p/(R(ell_p + 2 ell_k)) | 1 | 1.2 | introduced |
| $c_J$ | leak coefficient of the gas vapor flux: 2 ell_k/ell_p + ell_k/R - ell_k ell_p/(R(ell_p + 2 ell_k)) | 1 | 24 | introduced |
| $\epsilon_{leak}$ | allowed relative error of slab speed and gas vapor flux from the floor (derived choice, 1e-3) | 1 | 0.001 | introduced |
| $\epsilon_{mach}$ | double-precision machine epsilon 2.22e-16 | 1 | 2.22e-16 | introduced |
| $K_{tol}$ | factor by which the mass-residual tolerance exceeds its round-off (derived choice, 100) | 1 | 100 | introduced |
| $v_{max}$ | rate scale of the interface: rho_vs D_v/(rho_i(ell_p + ell_k)), sublimation into a sink ell_p away | $\mathrm{m\,s^{-1}}$ | 7e-11 | introduced |
| $\dot\phi_{max}$ | largest phi_t, (sqrt2/4) v_max/W | $\mathrm{s^{-1}}$ | 0.00015 | introduced |
| $\mathrm{tol}_m$ | absolute Newton tolerance on the water residual R_m, K_tol eps_mach rho_i phit_max | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 3e-15 | introduced |
| $\epsilon_{rho}$ | required relative accuracy of rho_v where gas is present, c_rho d_0(T_0)/R (1 percent of the Gibbs-Thomson shift of the largest ice; my reading of eps_rho) | 1 | 5.5e-07 | introduced |
| $c_\rho$ | fraction of the Gibbs-Thomson shift to be resolved (derived choice, 0.01) | 1 | 0.01 | introduced |
| $d_0(T)$ | capillary length gamma_iv m_w/(rho_i k_B T) | $\mathrm{m}$ | 1.33e-09 | introduced |
| $f_{th}$ | gas-factor threshold below which the rho_v accuracy eps_rho is relaxed (derived choice; at most 2.75e-5 over the ranges) | 1 | 2e-06 | introduced |
| $\rho_{v,max}$ | largest vapor density, rho_vs(T_hi)(1 + U_max) = 4.95e-3 kg m^-3 | $\mathrm{kg\,m^{-3}}$ | 0.00495 | introduced |
| $\Delta\mathcal M_a/\mathcal M$ | relative difference between the conserved floored water mass and the physical water mass | 1 | 5e-12 | introduced |
| $\mathcal M_a$ | conserved water mass with the floor, integral of w(rho_i phi + g_a rho_v) | $\mathrm{kg}$ | 1e-10 | introduced |
| $\mathcal M$ | physical water mass, integral of w(rho_i phi + (1 - phi) rho_v) | $\mathrm{kg}$ | 1e-10 | introduced |
| $m_a$ | water mass per unit volume with the floor, w(rho_i phi + g_a rho_v) | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $\Delta\mathcal M_0/\mathcal M_0$ | relative initial-ice mass lost by the mapping phi_0 = Min(1, f_ice0/w) | 1 | 0.005 | introduced |
| $S_c$ | ice-grain contact area per ice volume (2/R for a 2D disk on a wall, 4/ell_p for 2D pore-filling ice) | $\mathrm{m^{-1}}$ | 8.3e+04 | introduced |
| $\xi_g$ | width of the sharpened wall indicator (numerical length, 0.7129 h = 0.1178 um) | $\mathrm{m}$ | 1.18e-07 | introduced |
| $\ell_s$ | smoothing length of psi_s (S050) | $\mathrm{m}$ | 6.43e-07 | introduced |
| $f_{ice,0}$ | gridded initial ice volume fraction (input) | 1 | 0.4 | introduced |
| $d$ | signed distance from a flat grain wall, positive into the pore | $\mathrm{m}$ | 1e-07 | introduced |
| $U$ | supersaturation rho_v/rho_vs - 1 | 1 | 0.005 | introduced |
| $\beta_{sub}$ | Hertz-Knudsen coefficient sqrt(2 pi m_w/(k_B T))/alpha_c | $\mathrm{s\,m^{-1}}$ | 8.4 | introduced |
| $\mathrm{Max}$ | function: larger of its arguments (all arguments in one expression carry the same units) | 1 | 1 | introduced |
| $\mathrm{Min}$ | function: smaller of its arguments (all arguments in one expression carry the same units) | 1 | 1 | introduced |
| $\mathrm{Abs}$ | function: absolute value (not used in the residuals here; declared as required) | 1 | 1 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from $-80$ to $0\,^\circ$C with differences of order 1 K; $\alpha_c\in[10^{-4},1]$ (task.json, parameters.json).
- **A2.** A2: The S050 equation set is the starting point: fields $(\psi_s,\phi_t,\phi,\rho_v,T)$, $\psi=S_m(\psi_s)$, $w=\delta_w+(1-\delta_w)\psi$, the S039 limiter, and the value rule $W=h=0.16518\,\mu$m, $\xi_g=0.7129h$, $m=5.4566$, $\delta_w=10^{-6}$, $\epsilon_v=10^{-3}$.
- **A3.** A3: $\rho_{vs}(T)=m_wp_{ice}(T)/(k_BT)$ with $p_{ice}$ from Murphy and Koop Eq. (7) (claim murphy_2005_322a-c001). $D_v(T)=2.178\times10^{-5}\,\mathrm{m^2\,s^{-1}}(p_0/p)(T/273.15)^{1.81}$ with $p=p_0$ (claims massman_1998_f7c2-c001 and massman_1998_f7c2-c007).
- **A4.** A4: $\delta_a$ is an affine floor of the clamped gas factor, $g_a=\delta_a+(1-\delta_a)(1-\Pi(\phi))$. It is applied to vapor storage, the vapor diffusive flux and the latent energy storage at all times; the anti-trapping jump follows from the storage. This is my reading of the work order; S066.Q2 is not in my inputs.
- **A5.** A5: $\epsilon_{rho}$ is the required relative accuracy of $\rho_v$ where gas is present, taken as $c_\rho d_0(T_0)/R$ with $c_\rho=0.01$ (1% of the Gibbs-Thomson shift of the largest ice). This is my reading; the work order does not define $\epsilon_{rho}$ in my inputs.
- **A6.** A6: $R=24\,\mu$m is the ice half-size: the slab half-thickness in S6 and the largest ice radius in S8 and S15. I read its basis as half the 48 $\mu$m sample side; the S066.Q3 basis is not in my inputs. $\ell_p=10\,\mu$m comes from S048 A5.
- **A7.** A7: Leakage model: a one-dimensional quasi-steady column of gas gaps $\ell_p$ and ice slabs $2R$ in a uniform gradient $G$. Both faces follow Hertz-Knudsen, $\rho_{vs}$ is linearized over a period, and the floored diffusivity in ice is $\delta_aD_v$.
- **A8.** A8: Round-off scales. The interface rate scale is $v_{max}=\rho_{vs}D_v/(\rho_i(\ell_p+\ell_k))$ (sublimation into a sink $\ell_p$ away), and $\dot\phi_{max}=(\sqrt2/4)v_{max}/W$. The round-off of the water residual is $\epsilon_{mach}\rho_i\dot\phi_{max}$ with new-time coefficients. The slowest error mode inside ice has length $2R$.
- **A9.** A9: Derived choices: $\epsilon_{leak}=10^{-3}$, $K_{tol}=100$, $t_{sc}=1$ s, $c_\rho=0.01$, and the chosen $\delta_a=10^{-6}$ inside the window $[1.08\times10^{-8},\,2.69\times10^{-6}]$.

## Derivation

### S1. Floored gas factor

The vapor equation degenerates where $\phi=1$ because the gas factor $1-\phi$ multiplies both vapor storage and vapor flux. I replace it everywhere it multiplies vapor storage, the vapor diffusive flux and the latent energy storage. The replacement is a gas factor that never falls below $\delta_a$, even if $\phi$ overshoots 1. Clamping $\phi$ first makes the floor hold at all times, by construction.

$$
g_a(\phi)=\delta_a+(1-\delta_a)\big(1-\Pi(\phi)\big),\quad \Pi(\phi)=\mathrm{Min}(\mathrm{Max}(\phi,0),1),\quad \delta_a\le g_a\le1
$$

*Uses:* given, A2, A4. *Operation:* define $g_a$ as an affine floor of the clamped gas factor. *Checked by:* `check_s1` in `scratch/check.py`: S1: g_a at phi=-0.3,0,0.5,1,1.4 (delta_a=1e-6): [1.0, 1.0, 0.5000005, 1e-06, 1e-06] ; min = 1e-06 ; max = 1.0 ; g_a(delta_a=0) - (1-phi) = 0

### S2. Water balance with the floor

I substitute $g_a$ for $1-\phi$ in the S050 water balance, both in the storage and in the diffusive flux. The product rule with $\partial_t\psi_s=0$ shows the storage coefficient of $\partial_t\rho_v$ is now $wg_a\ge\delta_w\delta_a>0$, so the degeneracy is gone. The storage jump between ice and gas is now $\rho_i-(1-\delta_a)\rho_v$, so I use this jump in the anti-trapping flux for consistency.

$$
R_m=-\partial_t\big[w(\rho_i\phi+g_a\rho_v)\big]-\nabla\cdot(\psi\mathbf J_a),\ \mathbf J_a=-\tfrac{D_vg_a}{T}\nabla(T\rho_v)+a_{at}W(\rho_i-(1-\delta_a)\rho_v)\phi_t\sigma_v\tfrac{\nabla\phi}{|\nabla\phi|},\ \partial_t[w(\rho_i\phi+g_a\rho_v)]=w(\rho_i-(1-\delta_a)\rho_v)\partial_t\phi+wg_a\partial_t\rho_v
$$

*Uses:* S1, given, A2. *Operation:* substitute S1 into S050 S4; product rule with $\partial_t\psi_s=0$. *Checked by:* `check_s2` in `scratch/check.py`: S2: d_t[w(rho_i phi + g_a rho_v)] - [w(rho_i-(1-delta_a)rho_v) phi_t + w g_a rho_v_t] = 0 ; storage jump ice-gas per w = delta_a*rho_v + rho_i - rho_v

### S3. Energy balance with the floor

The latent energy storage is $L_{sub}$ times the vapor storage of S2, so it uses the same $g_a$, and the latent flux is $L_{sub}\psi\mathbf J_a$. Subtracting $L_{sub}R_m$ leaves exactly the S050 conduction form, with latent source $L_{sub}\rho_i\partial_t(w\phi)$. So the floor does not create or destroy heat.

$$
R_e=-\partial_t\big[C(T-T_0)+L_{sub}wg_a\rho_v\big]-\nabla\cdot\big(L_{sub}\psi\mathbf J_a-k\nabla T\big),\quad R_e-L_{sub}R_m=-\partial_t[C(T-T_0)]+L_{sub}\rho_i\partial_t(w\phi)+\nabla\cdot(k\nabla T)
$$

*Uses:* S2, given. *Operation:* substitute S1 into S050 S5; subtract $L_{sub}\times$S2. *Checked by:* `check_s3` in `scratch/check.py`: S3: (R_e - L_sub R_m) - [-d_t(C(T-T_0)) + L_sub rho_i d_t(w phi) + d_x(k d_x T)] = 0

### S4. 4.3: conservation stays exact

$R_m$ and $R_e$ are still pure divergence laws, so integrating over $\Omega$ leaves only boundary fluxes. These vanish on closed boundaries and cancel on periodic ones. The conserved water mass is now $\mathcal M_a$, which includes the floored vapor term. The check integrates random periodic fields with the full fluxes.

$$
\frac{d\mathcal M_a}{dt}=\frac{d}{dt}\int_\Omega w(\rho_i\phi+g_a\rho_v)\,dV=-\oint_{\partial\Omega}\psi\mathbf J_a\cdot\boldsymbol\nu\,dA=0,\qquad \frac{d\mathcal E}{dt}=-\oint_{\partial\Omega}(L_{sub}\psi\mathbf J_a-k\nabla T)\cdot\boldsymbol\nu\,dA=0
$$

*Uses:* S2, S3. *Operation:* integrate over $\Omega$ and apply the divergence theorem. *Checked by:* `check_s4` in `scratch/check.py`: S4: periodic: int d_x(psi J_a) dx = 0.00e+00 (scale 9.1e-08) ; int d_x F_E dx = -3.81e-11 (scale 2.9e+05)

### S5. Effect of the floor on the water mass

The conserved mass $\mathcal M_a$ differs from the physical mass $\mathcal M$ by the vapor that the floor stores inside ice. Pointwise the difference is $w\delta_a\phi\rho_v$. Since $\mathcal M\ge\rho_i\int w\phi$, the relative difference is at most $\delta_a\rho_{v,max}/\rho_i$. That is $5.4\times10^{-12}$ at $\delta_a=10^{-6}$ and 273.15 K, and smaller at lower $T$.

$$
m_a-m=w\delta_a\Pi\rho_v\ \Rightarrow\ \frac{|\mathcal M_a-\mathcal M|}{\mathcal M}\le\delta_a\frac{\rho_{v,max}}{\rho_i}=5.4\times10^{-12}\ (\delta_a=10^{-6})
$$

*Uses:* S4, A3. *Operation:* subtract the physical mass density; bound with $\phi\le1$, $\rho_v\le\rho_{v,max}$. *Checked by:* `check_s5` in `scratch/check.py`: S5: m_a - m - w delta_a phi rho_v = 0 ; bound delta_a rho_v,max/rho_i at delta_a=1e-6, 273.15 K, U=0.02: 5.38e-12

### S6. Leakage through an ice slab

The floor lets vapor diffuse through ice with flux factor $\delta_a$. I model this as a column of gas gaps $\ell_p$ and ice slabs $2R$ in a gradient $G$. The gap carries $J$ between two Hertz-Knudsen faces, the slab leaks $J_l$, and the ice moves with $X=J-J_l$. Solving the three linear equations, with $\Gamma=\rho_{vs}\gamma_TG$ and $\beta=\ell_k/D_v$, and expanding to first order in $\delta_a$ gives the relative errors of the slab speed and of the gas vapor flux. The exact solution agrees with the linear one at the worst case.

$$
J=\tfrac{D_v(\Gamma\ell_p-2\beta X)}{\ell_p},\ J_l=\tfrac{\delta_aD_v(2R\Gamma+2\beta X)}{2R},\ X=J-J_l\ \Rightarrow\ \frac{\delta X}{X_0}=-\delta_a c_X,\ \frac{\delta J}{J_0}=\delta_a c_J,\ c_X=1+\frac{\ell_k\ell_p}{R(\ell_p+2\ell_k)},\ c_J=\frac{2\ell_k}{\ell_p}+\frac{\ell_k}{R}-\frac{\ell_k\ell_p}{R(\ell_p+2\ell_k)}
$$

*Uses:* S2, A7, A3. *Operation:* solve the linear column equations; differentiate with respect to $\delta_a$ at $\delta_a=0$. *Checked by:* `check_s6` in `scratch/check.py`: S6: X0 = D_v*Gamma*ell_p/(2*ell_k + ell_p) ; dX/X0 per delta_a minus claim = 0 ; dJ/J0 per delta_a minus claim = 0 ; limit ell_k->oo of dX/X0 per delta_a: (-2*R - ell_p)/(2*R) ; exact at 273.15 K, alpha_c=1e-4, delta_a=1e-6: dX/X0 = -1.2077e-06 (lin -1.2077e-06) ; dJ/J0 = 3.7138e-04 (lin 3.7138e-04)

### S7. Upper bound on delta_a from leakage; scaling with ell_p

Requiring both relative errors to stay below $\epsilon_{leak}$ gives the upper bound. $c_J$ grows with $\ell_k$, so it binds at $T_{hi}=273.15$ K and $\alpha_c=10^{-4}$, where $\ell_k=1.54$ mm. With $R=24\,\mu$m, $\ell_p=10\,\mu$m and $\epsilon_{leak}=10^{-3}$, $\delta_a\le2.69\times10^{-6}$; for $\alpha_c\ge10^{-3}$, $\delta_a\le2.7\times10^{-5}$. For $\ell_k\gg\ell_p$, $c_J\approx2\ell_k/\ell_p$, so the bound grows about in proportion to $\ell_p$. At $\delta_a=10^{-6}$ the $\rho_v$ output changes by at most $2\times10^{-8}\rho_{vs}$ across a gap.

$$
\delta_a\le\frac{\epsilon_{leak}}{\mathrm{Max}(c_X,c_J)|_{\ell_{k,max}}}=2.69\times10^{-6},\quad \delta_{a,max}(\ell_p)=1.47,\,2.69,\,4.60,\,7.14\times10^{-6}\ \text{at}\ \ell_p=5,10,20,40\,\mu\mathrm m
$$

*Uses:* S6, A6, A9. *Operation:* impose $\delta_a\,\mathrm{Max}(c_X,c_J)\le\epsilon_{leak}$; evaluate over $T$, $\alpha_c$ and $\ell_p$. *Checked by:* `check_s7` in `scratch/check.py`: S7: worst coefficient 371.38 (T=273.15, a=1e-4) -> delta_a <= 2.693e-06 ; ell_p=5,10,20,40 um: delta_a_max 1.473e-06, 2.693e-06, 4.599e-06, 7.136e-06 ; alpha_c>=1e-3: delta_a_max 2.706e-05 ; at delta_a=1e-6 worst flux error 3.71e-04 ; max |d rho_v|/rho_vs = 2.13e-08

### S8. Round-off: tolerance, threshold, lower bound on delta_a

With new-time coefficients, the water residual contains $w\rho_i\phi_t$, so its round-off is about $\epsilon_{mach}\rho_i\dot\phi_{max}$. I take $\mathrm{tol}_m$ a factor $K_{tol}=100$ above that. Inside ice the $\rho_v$ rows scale with $g_a$, so a residual of size $\mathrm{tol}_m$ allows an error of up to $\mathrm{tol}_m(2R)^2/(g_aD_v)$ in the slowest mode. Two conditions follow. Where $g_a\ge f_{th}$, $\rho_v$ meets $\epsilon_{rho}$, so $f_{th}$ is the threshold below which $\epsilon_{rho}$ is relaxed. Requiring the error at $g_a=\delta_a$ to stay below the limiter threshold $\epsilon_v\rho_{vs}$ gives the round-off lower bound on $\delta_a$.

$$
\mathrm{tol}_m=K_{tol}\epsilon_{mach}\rho_i\dot\phi_{max},\ \dot\phi_{max}=\tfrac{\sqrt2}{4}\tfrac{\rho_{vs}D_v}{\rho_i(\ell_p+\ell_k)W},\ \frac{|\delta\rho_v|}{\rho_{vs}}\le\frac{4R^2\mathrm{tol}_m}{g_aD_v\rho_{vs}},\ f_{th}=\frac{4R^2\mathrm{tol}_m}{\epsilon_{rho}D_v\rho_{vs}}\le2.75\times10^{-5},\ \delta_a\ge\frac{4R^2\mathrm{tol}_m}{\epsilon_vD_v\rho_{vs}}=1.08\times10^{-8}
$$

*Uses:* S2, A5, A8. *Operation:* bound the $\rho_v$ error by residual tolerance over the smallest stiffness; evaluate over $T$, $\alpha_c$. *Checked by:* `check_s8` in `scratch/check.py`: S8: max|dPhi/ds| = sqrt(2)/4 ; T=273.15 a=1: phit_max=2.42e+01 tol_m=4.94e-10 eps_rho=3.92e-07 f_th=2.75e-05 delta_a_min=1.08e-08 ; T=193.15 a=0.001: tol_m=3.16e-15 f_th=1.83e-06 ; max f_th = 2.751e-05 ; max delta_a_min = 1.084e-08 ; rho_v error in ice at g_a=1e-6 <= 1.08e-05 (x rho_vs)

### S9. Relaxed region: rho_v error and why no output reads it

Where $g_a<f_{th}$ (gas factor below $2.75\times10^{-5}$, deep in ice), the $\rho_v$ error is at most $\epsilon_{rho}f_{th}/\delta_a$, which is $1.1\times10^{-5}$ at $\delta_a=10^{-6}$. That is below $\epsilon_v=10^{-3}$, so $\sigma_v=1$ and $G_{lim}=0$ are not triggered by the error. The outputs are safe for four reasons. Tests read $\rho_v$ only where $f_g\ge wf_{th}$. The mass carried there is $\le f_{th}\cdot1.1\times10^{-5}\rho_{vs}$. The phase-field coupling $g'(\phi)U$ there is $\le30f_{th}^2$ times the error. And the $\tau_\phi$ term multiplies $\phi_t\approx0$ in ice. With new-time coefficients, the per-step storage defect is a second-order product of increments, which is a time-discretization error, not round-off.

$$
\frac{|\delta\rho_v|}{\rho_{vs}}\Big|_{g_a<f_{th}}\le\frac{\epsilon_{rho}f_{th}}{\delta_a}\le1.1\times10^{-5}<\epsilon_v,\qquad S^{n+1}-S^n-\big[w(\rho_i-(1-\delta_a)\rho_v^{n+1})\Delta\phi+wg_a^{n+1}\Delta\rho_v\big]=w(1-\delta_a)\Delta\phi\,\Delta\rho_v
$$

*Uses:* S8, S2. *Operation:* evaluate the S8 error bound at $g_a=\delta_a$; difference of storage and its chain-rule form. *Checked by:* `check_s9` in `scratch/check.py`: S9: S(n+1) - S(n) - chain(new-time coefficients) = -w*(delta_a - 1)*(phi_0 - phi_1)*(r_0 - r_1) ; storage difference with |S|~276 computed to +-6.1e-14

### S10. Rest states unaffected

At rest $T$ and $\rho_v$ are uniform, so the floored diffusive flux vanishes for any $\phi$, and $\phi_t=0$ removes the anti-trapping flux. So the Gibbs-Thomson equilibrium (4.1) and the wetting equilibrium (4.6) of S050 are unchanged by $\delta_a$ exactly.

$$
\mathbf J_a\big|_{T=c_1,\,\rho_v=c_2,\,\phi_t=0}=-\frac{D_vg_a(\phi)}{c_1}\nabla(c_1c_2)=\mathbf 0
$$

*Uses:* S2. *Operation:* substitute uniform $T=c_1$, $\rho_v=c_2$ into $\mathbf J_a$. *Checked by:* `check_s14` in `scratch/check.py`: S14: diffusive J_a for uniform T, rho_v with any phi(x,y,z): [0, 0, 0]

### S11. 4.8: fractions physical by construction

The outputs use the clamped $\Pi(\phi)$ and $w=\delta_w+(1-\delta_w)S_m(\psi_s)$, where the clamps inside $S_m$ keep $\psi\in[0,1]$. So $f_i,f_g\in[0,w]$, $f_r\in[0,1-\delta_w]$ and the three sum to 1. This holds for any value of the fields, including discrete overshoot, and $g_a\in[\delta_a,1]$ likewise. Positivity of $\rho_v$ follows from S050 S7, now with the nondegenerate storage coefficient $wg_a$.

$$
f_i=w\Pi(\phi),\ f_g=w(1-\Pi(\phi)),\ f_r=1-w;\quad 0\le f_i,f_g\le w\le1,\ 0\le f_r\le1-\delta_w,\ f_i+f_g+f_r=1
$$

*Uses:* S1, S12. *Operation:* evaluate the outputs with the clamps for arbitrary field values. *Checked by:* `check_s10` in `scratch/check.py`: S10: random psi_s, phi in [-0.5,1.5], m=1,5.4566,10: fractions in [0,1], f_r<=1-delta_w, sum=1 within 2 eps, g_a in [delta_a,1]: True

### S12. Cancellation-free S_m

The S050 form adds $-\tfrac12+\tfrac12$ to the small branch $\tfrac12(2\psi_s)^m$, so in floating point it returns 0 for $\psi_s=10^{-4}$, where the exact value is $3.3\times10^{-21}$. Grouping the second branch as $\tfrac12(1-(\cdot)^m)$ makes each branch exact: one term is exactly zero on each side. The two forms agree to $3\times10^{-17}$ where both are accurate.

$$
S_m(\psi_s)=\tfrac12\big(2\,\mathrm{Min}(\mathrm{Max}(\psi_s,0),\tfrac12)\big)^m+\tfrac12\Big(1-\big(2-2\,\mathrm{Max}(\mathrm{Min}(\psi_s,1),\tfrac12)\big)^m\Big)
$$

*Uses:* given. *Operation:* regroup the S050 S1 expression. *Checked by:* `check_s11` in `scratch/check.py`: S11: max |S_new - S_old| on [-0.2,1.2] = 2.8e-17 ; psi_s=0.0001: exact 3.2747e-21 new 3.2747e-21 old 0.0000e+00 ; branch identities: 0 0

### S13. psi-based output contract and its inverse

The contract is the forward map of S11 plus $T$ and $\rho_v$. The inverse recovers $\psi$ and $\phi$ to within $4\epsilon_{mach}$, because $w\ge\delta_w$ never vanishes. $\psi_s=S_m^{-1}(\psi)$ is exact in exact arithmetic, but its round-off error is $4\epsilon_{mach}/S_m'(\psi_s)$, which grows deep in grains where $S_m'\to0$. So the contract is stated in $\psi$. Values inside grains: $\psi_s$ and $T$ are physical, with $\psi_s$ set there by its own filter equation from $P_m$. $\phi=0$ and $\phi_t=0$. $\rho_v$ keeps its initial value and has no meaning. $\phi_t$ is not an output; its starting value is 0.

$$
\psi_r=\frac{f_i+f_g-\delta_w}{1-\delta_w},\ \phi=\frac{f_i}{f_i+f_g},\ \psi_s=S_m^{-1}(\psi_r)=\tfrac12(2\,\mathrm{Min}(\mathrm{Max}(\psi_r,0),\tfrac12))^{1/m}+\tfrac12\big(1-(2-2\,\mathrm{Max}(\mathrm{Min}(\psi_r,1),\tfrac12))^{1/m}\big);\ |\delta\psi|,|\delta\phi|\le4\epsilon_{mach},\ |\delta\psi_s|\le\frac{4\epsilon_{mach}}{S_m'(\psi_s)}
$$

*Uses:* S11, S12. *Operation:* invert the forward map pointwise; propagate round-off. *Checked by:* `check_s12` in `scratch/check.py`: S12: |psi_r - psi| max 1.1e-16 (4 eps = 8.9e-16) ; |phi_r - phi| max 1.1e-16 ; |psi_s_r - psi_s| max 1.6e-10 where S_m'>1e-6 (predicted <= 8.9e-10) ; symbolic S^-1(S(psi_s)) - psi_s, low branch: 0 ; grain values: w = 1e-06, phi_r = 0

### S14. Same units in every Max, Min and Abs

All arguments of $\mathrm{Max}$ and $\mathrm{Min}$ in $S_m$, $S_m^{-1}$, $\Pi$, $\sigma_v$ and $\bar s$ are dimensionless. The only mixed case was $\mathrm{Max}(\phi_t,0)$ in $G_{lim}$. I write it with a declared time scale $t_{sc}$, which is an exact identity for any $t_{sc}>0$; I choose 1 s. $\mathrm{Max}(c_X,c_J)$ in the bound is dimensionless. No Abs appears.

$$
G_{lim}=\mathrm{Max}\Big(0,\frac{\epsilon_v\rho_{vs}}{\rho_v}-1\Big)\frac{\mathrm{Max}(t_{sc}\phi_t,0)}{t_{sc}}
$$

*Uses:* S8, given. *Operation:* identity $\mathrm{Max}(a,0)=\mathrm{Max}(t_{sc}a,0)/t_{sc}$ for $t_{sc}>0$; pint units of each argument. *Checked by:* `check_s15` in `scratch/check.py`: S15: Max args (t_sc phi_t, eps_v rho_vs/rho_v): ['dimensionless', 'dimensionless']

### S15. Initial-ice mass error and its scaling with xi_g

The known limit: $\phi_0=\mathrm{Min}(1,f_{ice,0}/w)$ drops the gridded ice that lies where $w<f_{ice,0}$, on the pore side of each wall. On a flat wall, $\psi=1-\tfrac12e^{-d/\xi_g}$, so the loss per unit ice-grain contact area is $\rho_i(1-\delta_w)\xi_g/2$. Dividing by the ice mass gives a bound linear in $\xi_g$ and in the contact area per volume $S_c$. That is $4.9\times10^{-3}$ for a disk of radius $R=24\,\mu$m. For ice that fills a pore of size $\ell_p=10\,\mu$m it is $2.4\times10^{-2}$, which scales as $\xi_g/\ell_p$.

$$
\int_0^\infty\big(1-w(d)\big)\,dd=(1-\delta_w)\frac{\xi_g}{2}\ \Rightarrow\ \frac{\Delta\mathcal M_0}{\mathcal M_0}\le(1-\delta_w)\frac{\xi_g}{2}S_c,\ S_c=\frac2R:\ 4.9\times10^{-3},\ S_c=\frac4{\ell_p}:\ 2.4\times10^{-2}
$$

*Uses:* S12, given, A6. *Operation:* integrate $f_{ice,0}-w\phi_0$ across a flat wall; divide by the ice mass. *Checked by:* `check_s13` in `scratch/check.py`: S13: psi on pore side = 1 - exp(-d/xi_g)/2 ; integral = xi_g*(1 - delta_w)/2 ; disk R=24um: 4.907e-03 ; pore-filling ice ell_p: 2.355e-02 ; sphere R=24um: 7.360e-03 ; 1D grid: lost/xi_g = 0.499999 (claim 0.499999)

### S16. Units of every term

Every term of $R_m$ is in kg m$^{-3}$ s$^{-1}$, and every term of $R_e$ is in W m$^{-3}$. $\mathrm{tol}_m$ has the units of $R_m$. $f_{th}$, both $\delta_a$ bounds, $\epsilon_{rho}$ and the mass bounds are dimensionless, and $\dot\phi_{max}$ is in s$^{-1}$.

$$
[R_m]=\mathrm{kg\,m^{-3}s^{-1}},\ [R_e]=\mathrm{W\,m^{-3}},\ [\mathrm{tol}_m]=\mathrm{kg\,m^{-3}s^{-1}},\ [f_{th}]=[\delta_a]=[\epsilon_{rho}]=[\Delta\mathcal M_0/\mathcal M_0]=1,\ [\dot\phi_{max}]=\mathrm s^{-1}
$$

*Uses:* S2, S3, S7, S8, S15. *Operation:* pint evaluation of each term. *Checked by:* `check_s15` in `scratch/check.py`: S15: R_m: ok kilogram / meter ** 3 / second ; R_e: ok kilogram / meter / second ** 3 ; tol_m: kilogram / meter ** 3 / second ; f_th: dimensionless ; delta_a_max: dimensionless ; phit_max: 1 / second ; eps_rho: dimensionless ; dM0/M0: dimensionless

### S17. Collected result

The tuple holds $R_m$ and $R_e$ with the floor and the defining relations of $g_a$, $\Pi$, $S_m$, $w$ and $G_{lim}$. It then holds the output contract and its inverse, the definition of $\ell_{k,max}$, the upper and lower bounds on $\delta_a$, the relations for $\dot\phi_{max}$, $\mathrm{tol}_m$, $\epsilon_{rho}$ and $f_{th}$, and the two mass bounds. Bounds are written as quantity minus bound $\le0$. The check builds the tuple, prints it, parses it back and compares; it finds no reserved names.

$$
(R_m,R_e,R_{g_a},R_\Pi,R_{S},R_w,R_{G},R_{f_i},R_{f_g},R_{f_r},R_{\psi_r},R_{\phi},R_{\psi_s},R_{S^{-1}},R_{\ell_k},B_{up},R_{\dot\phi},R_{tol},R_{\epsilon_\rho},R_{f_{th}},B_{lo},B_{M_a},B_{M_0})
$$

*Uses:* S2, S3, S1, S12, S13, S14, S7, S8, S5, S15. *Operation:* collect the equations. *Checked by:* `check_result` in `scratch/check.py`: RESULT: len 23 ; parsed minus built: [0 x 23] ; reserved [] ; chars 4940

## Result

$$
\begin{aligned}&R_m=-\partial_t\big[w(\rho_i\phi+g_a\rho_v)\big]-\nabla\cdot(\psi\mathbf J_a)=0,\quad \mathbf J_a=-\tfrac{D_v(T)g_a}{T}\nabla(T\rho_v)+a_{at}W\big(\rho_i-(1-\delta_a)\rho_v\big)\phi_t\sigma_v\tfrac{\nabla\phi}{|\nabla\phi|},\\&R_e=-\partial_t\big[C(T-T_0)+L_{sub}wg_a\rho_v\big]-\nabla\cdot\big(L_{sub}\psi\mathbf J_a-k\nabla T\big)=0,\quad g_a=\delta_a+(1-\delta_a)(1-\Pi(\phi)),\ \Pi=\mathrm{Min}(\mathrm{Max}(\phi,0),1),\\&\psi=S_m(\psi_s)=\tfrac12(2\,\mathrm{Min}(\mathrm{Max}(\psi_s,0),\tfrac12))^m+\tfrac12\big(1-(2-2\,\mathrm{Max}(\mathrm{Min}(\psi_s,1),\tfrac12))^m\big),\ w=\delta_w+(1-\delta_w)\psi,\ G_{lim}=\mathrm{Max}(0,\tfrac{\epsilon_v\rho_{vs}}{\rho_v}-1)\tfrac{\mathrm{Max}(t_{sc}\phi_t,0)}{t_{sc}},\\&f_i=w\Pi,\ f_g=w(1-\Pi),\ f_r=1-w;\quad \psi_r=\tfrac{f_i+f_g-\delta_w}{1-\delta_w},\ \phi=\tfrac{f_i}{f_i+f_g},\ \psi_s=S_m^{-1}(\psi_r),\\&\frac{\epsilon_{rho}\,4R^2\,\mathrm{tol}_m}{\epsilon_{rho}\epsilon_vD_v\rho_{vs}}\le\delta_a\le\frac{\epsilon_{leak}}{\mathrm{Max}\big(1+\frac{\ell_k\ell_p}{R(\ell_p+2\ell_k)},\ \frac{2\ell_k}{\ell_p}+\frac{\ell_k}{R}-\frac{\ell_k\ell_p}{R(\ell_p+2\ell_k)}\big)},\ \mathrm{tol}_m=K_{tol}\epsilon_{mach}\rho_i\dot\phi_{max},\ f_{th}=\frac{4R^2\mathrm{tol}_m}{\epsilon_{rho}D_v\rho_{vs}},\ \epsilon_{rho}=c_\rho\frac{d_0(T_0)}{R},\\&\frac{\Delta\mathcal M_a}{\mathcal M}\le\delta_a\frac{\rho_{v,max}}{\rho_i},\qquad\frac{\Delta\mathcal M_0}{\mathcal M_0}\le(1-\delta_w)\frac{\xi_g}{2}S_c\end{aligned}
$$

Graded SymPy form:

```
(-Derivative((rho_i*phi(x, y, z, t) + g_a(phi(x, y, z, t))*rho_v(x, y, z, t))*w_wt(psi_s(x, y, z, t)), t) - Derivative((W*a_at*(rho_i - (1 - delta_a)*rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), x)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - D_v(T(x, y, z, t))*g_a(phi(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), x)/T(x, y, z, t))*S_sh(psi_s(x, y, z, t)), x) - Derivative((W*a_at*(rho_i - (1 - delta_a)*rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), y)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - D_v(T(x, y, z, t))*g_a(phi(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), y)/T(x, y, z, t))*S_sh(psi_s(x, y, z, t)), y) - Derivative((W*a_at*(rho_i - (1 - delta_a)*rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), z)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - D_v(T(x, y, z, t))*g_a(phi(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), z)/T(x, y, z, t))*S_sh(psi_s(x, y, z, t)), z), -Derivative(L_sub*(W*a_at*(rho_i - (1 - delta_a)*rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), x)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - D_v(T(x, y, z, t))*g_a(phi(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), x)/T(x, y, z, t))*S_sh(psi_s(x, y, z, t)) - (k_a*(1 - phi(x, y, z, t))*w_wt(psi_s(x, y, z, t)) + k_i*phi(x, y, z, t)*w_wt(psi_s(x, y, z, t)) + k_r*(1 - w_wt(psi_s(x, y, z, t))))*Derivative(T(x, y, z, t), x), x) - Derivative(L_sub*(W*a_at*(rho_i - (1 - delta_a)*rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), y)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - D_v(T(x, y, z, t))*g_a(phi(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), y)/T(x, y, z, t))*S_sh(psi_s(x, y, z, t)) - (k_a*(1 - phi(x, y, z, t))*w_wt(psi_s(x, y, z, t)) + k_i*phi(x, y, z, t)*w_wt(psi_s(x, y, z, t)) + k_r*(1 - w_wt(psi_s(x, y, z, t))))*Derivative(T(x, y, z, t), y), y) - Derivative(L_sub*(W*a_at*(rho_i - (1 - delta_a)*rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), z)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - D_v(T(x, y, z, t))*g_a(phi(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), z)/T(x, y, z, t))*S_sh(psi_s(x, y, z, t)) - (k_a*(1 - phi(x, y, z, t))*w_wt(psi_s(x, y, z, t)) + k_i*phi(x, y, z, t)*w_wt(psi_s(x, y, z, t)) + k_r*(1 - w_wt(psi_s(x, y, z, t))))*Derivative(T(x, y, z, t), z), z) - Derivative(L_sub*g_a(phi(x, y, z, t))*rho_v(x, y, z, t)*w_wt(psi_s(x, y, z, t)) + (-T_0 + T(x, y, z, t))*(C_g*(1 - phi(x, y, z, t))*w_wt(psi_s(x, y, z, t)) + c_i*rho_i*phi(x, y, z, t)*w_wt(psi_s(x, y, z, t)) + c_r*rho_r*(1 - w_wt(psi_s(x, y, z, t)))), t), -delta_a - (1 - delta_a)*(1 - Pi_c(phi(x, y, z, t))) + g_a(phi(x, y, z, t)), Pi_c(phi(x, y, z, t)) - Min(1, Max(0, phi(x, y, z, t))), -(2*Min(1/2, Max(0, psi_s(x, y, z, t))))**m_sh/2 + (2 - 2*Max(1/2, Min(1, psi_s(x, y, z, t))))**m_sh/2 + S_sh(psi_s(x, y, z, t)) - 1/2, -delta_w - (1 - delta_w)*S_sh(psi_s(x, y, z, t)) + w_wt(psi_s(x, y, z, t)), G_lim(phi_t(x, y, z, t), rho_v(x, y, z, t), T(x, y, z, t)) - Max(0, t_sc*phi_t(x, y, z, t))*Max(0, eps_v*rho_vs(T(x, y, z, t))/rho_v(x, y, z, t) - 1)/t_sc, -Pi_c(phi(x, y, z, t))*w_wt(psi_s(x, y, z, t)) + f_i(x, y, z, t), -(1 - Pi_c(phi(x, y, z, t)))*w_wt(psi_s(x, y, z, t)) + f_g(x, y, z, t), f_r(x, y, z, t) + w_wt(psi_s(x, y, z, t)) - 1, psi_r(x, y, z, t) - (-delta_w + f_g(x, y, z, t) + f_i(x, y, z, t))/(1 - delta_w), phi(x, y, z, t) - f_i(x, y, z, t)/(f_g(x, y, z, t) + f_i(x, y, z, t)), -S_inv(psi_r(x, y, z, t)) + psi_s(x, y, z, t), -(2*Min(1/2, Max(0, psi_r(x, y, z, t))))**(1/m_sh)/2 + (2 - 2*Max(1/2, Min(1, psi_r(x, y, z, t))))**(1/m_sh)/2 + S_inv(psi_r(x, y, z, t)) - 1/2, ell_kmax - 2.506628274631*(m_w/(T_hi*k_B))**(1/2)*D_v(T_hi)/alpha_min, delta_a - eps_leak/Max(1 + ell_kmax*ell_p/(R_ice*(2*ell_kmax + ell_p)), 2*ell_kmax/ell_p - ell_kmax*ell_p/(R_ice*(2*ell_kmax + ell_p)) + ell_kmax/R_ice), phit_max - 0.3535533905933*D_v(T_0)*rho_vs(T_0)/(W*rho_i*(ell_p + 2.506628274631*(m_w/(T_0*k_B))**(1/2)*D_v(T_0)/alpha_c)), -K_tol*eps_mach*phit_max*rho_i + tol_m, eps_rho - c_rho*gamma_iv*m_w/(R_ice*T_0*k_B*rho_i), -4*R_ice**2*tol_m/(eps_rho*D_v(T_0)*rho_vs(T_0)) + f_th, 4*R_ice**2*tol_m/(eps_v*D_v(T_0)*rho_vs(T_0)) - delta_a, dMa_rel - delta_a*rho_vmax/rho_i, -S_c*xi_g*(1 - delta_w)/2 + dM0_rel)
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Discrete storage defect of the chain rule with new-time coefficients | Per step it is $w(1-\delta_a)\Delta\phi\,\Delta\rho_v$ (S9), second order in the time step. Relative to the ice storage change $w\rho_i\Delta\phi$ it is $\|\Delta\rho_v\|/\rho_i\le\rho_{vs}/\rho_i\le5.3\times10^{-6}$ per step at 273 K. This is a time-discretization error, not part of the continuous equations, which conserve exactly (S4). |
| Transient vapor storage inside ice | The floored storage and flux have the same factor $g_a$, so vapor in ice relaxes on $(2R)^2/D_v\approx2\times10^{-4}$ s, far below the time scales of hours to months. The stored mass is at most $\delta_a\rho_{v,max}/\rho_i=5\times10^{-12}$ of the ice mass (S5). |
| Change of the anti-trapping jump from $\rho_i-\rho_v$ to $\rho_i-(1-\delta_a)\rho_v$ | Kept in the result for consistency with the storage. It is a relative change of $\delta_a\rho_v/\rho_i\le5\times10^{-12}$. |
| Kinetic offsets $U$ inside the slab leak and second order in $\delta_a$ | Both are kept in the exact column solution. The exact and linearized errors agree to 4 digits at the worst case (S6: $3.7138\times10^{-4}$ both). |
| Interface rates faster than $v_{max}$ (for example sharper curvature or a sink closer than $\ell_p$) | They raise $\mathrm{tol}_m$, and with it $f_{th}$ and $\delta_{a,min}$, in proportion. There is a factor 250 of margin between $\delta_{a,min}=1.08\times10^{-8}$ and the chosen $10^{-6}$. |
| Gridded voxel shape of $f_{ice,0}$ in the initial-ice loss | The bound uses the flat-wall profile; wall curvature corrects it by relative order $\xi_g\kappa_g\approx1$-$5\%$ (S043/S047). |

## Questions

- {'to': 'foreman', 'text': 'S066 (its answer, the accepted Q2 route items 1-6 and the Q3 bases) is not in my inputs, and no input defines eps_rho or delta_a. I rebuilt the route from the work-order text. delta_a: an affine floor on the clamped gas factor (A4). eps_rho: the required relative rho_v accuracy, 1% of d_0/R (A5). R = 24 um: the ice half-size, read as half the 48 um sample side (A6). Please confirm these readings, or pass S066 so I can check against items 1-6.'}
- {'to': 'foreman', 'text': 'SymPy reorders the cancellation-free S_m when it prints: the term 0.5*(1 - (2-2b)^m) becomes -0.5*(2-2b)^m + 0.5 in result_expr. The model file and the code generator must keep the grouping 0.5*(2a)^m + 0.5*(1 - (2-2b)^m) (and the same for S_m^-1), or the small branch is lost again (S12: 3.3e-21 becomes 0). Can the model file pass the expression through unevaluated?'}
- {'to': 'foreman', 'text': "Relaxing eps_rho only where g_a < f_th assumes the solver's convergence test is the absolute residual tolerance tol_m = K_tol eps_mach rho_i phit_max on R_m, which grows with alpha_c and T (3e-16 to 5e-10 kg m^-3 s^-1). Does the PetIGA setup allow an absolute tolerance per run condition? If it uses a relative tolerance, the f_th and delta_a_min numbers must be redone."}
- {'to': 'foreman', 'text': 'Still open from S050: is f_ice0 per total volume (phi_0 = Min(1, f_ice0/w), used for the S15 loss bound xi_g S_c/2) or per pore volume? Should the tests accept the initial-ice loss of up to 2.4% for pore-filling ice of size 10 um, or should the mapping redistribute the clipped ice?'}

