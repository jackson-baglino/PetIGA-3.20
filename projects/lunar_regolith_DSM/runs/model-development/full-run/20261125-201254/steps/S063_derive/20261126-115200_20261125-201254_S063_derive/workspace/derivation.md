# 20261125-201254_S063_derive

Run `20261126-115200_20261125-201254_S063_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Eleventh derivation step, starting from the S050 consolidated equations, in two parts. (A) Regularize the vapor-density equation where ice fills the pore space. As the ice phase field relaxes to its bulk value, the gas-fraction factor on the vapor storage and flux terms drives the vapor row toward singularity. The initial-state guard (phi_eps) only acts at t = 0. Derive a regularization that stays in force at all times. Bound its effect on total water mass (req. 4.3) and on the vapor-density output, both over the temperature and alpha_c ranges. Show that the fractions stay physical (req. 4.8) by construction and do not depend on hard solver bounds. If a round-off tolerance is needed, state it and justify it. Any new numerical constant or length gets its bounds and its basis. (B) Make the output contract and its inverse exactly consistent. The S062 grader found a worst relative round-trip error of 1.0 over 20 random states (ice fraction, gas fraction, temperature and vapor density mapped to the fields and back). Derive the forward map and its exact inverse, including the regularization from (A). State the value of every field inside grains (pore_mask = 0) and how the round trip behaves there. Give the initial-ice mass-error bound, its scaling with xi_g and ell_s, and the rule for tightening xi_g for thin initial ice (S057.Q4). Use no reserved SymPy names, keep every check function self-contained and fast, and check every term's units.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $g_a$ | field g_a(x,y,z,t): regularized gas fraction of the pore, delta_a + (1 - delta_a)(1 - phi_c); replaces (1 - phi) in the vapor storage, the diffusive vapor flux and the latent energy storage | 1 | 0.5 | introduced |
| $\delta_a$ | gas-fraction floor (new numerical constant); bounds in S7, value 1e-4 | 1 | 0.0001 | introduced |
| $\phi_c$ | clamped ice phase field Min(Max(phi,0),1) | 1 | 0.5 | introduced |
| $\phi$ | field phi(x,y,z,t): ice phase field (S050) | 1 | 0.5 | introduced |
| $\phi_t$ | field phi_t(x,y,z,t): auxiliary d(phi)/dt (S050) | $\mathrm{s^{-1}}$ | 1e-05 | introduced |
| $\rho_v$ | field rho_v(x,y,z,t): vapor density per unit gas volume (S050) | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $T$ | field T(x,y,z,t): temperature (S050) | $\mathrm{K}$ | 200 | introduced |
| $\psi_s$ | field psi_s(x,y,z,t): smoothed pore indicator of S050 S1 (time independent) | 1 | 1 | introduced |
| $\psi$ | sharpened wall indicator S_sh(psi_s); the pore fraction of the output contract | 1 | 1 | introduced |
| $S_m$ | sharpening S_m(s) = Min(0.5 (2 s_c)^m, 0.5) + Max(0.5 - 0.5 (2 - 2 s_c)^m, 0), s_c = Min(Max(s,0),1); equal to the S050 form on all reals but without its cancellation for small psi (S10) | 1 | 0.5 | introduced |
| $s_c$ | clamped argument Min(Max(s,0),1) of S_m | 1 | 0.5 | introduced |
| $S_{1/m}$ | inverse sharpening: S_m with exponent 1/m | 1 | 0.5 | introduced |
| $m$ | sharpening exponent ell_s/xi_g (S050), 5.4566 at the value rule | 1 | 5.46 | introduced |
| $w$ | storage weight delta_w + (1 - delta_w) psi (S050) | 1 | 1 | introduced |
| $\delta_w$ | storage-weight regularization of S043 (1e-6) | 1 | 1e-06 | introduced |
| $\mathbf J$ | water flux per unit pore-weighted area, now with g_a in the diffusive part | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $D_v(T)$ | vapor diffusivity in air, Massman 1998 (claims massman_1998_f7c2-c001, -c003, -c004, -c006, -c020 via S038) | $\mathrm{m^{2}\,s^{-1}}$ | 1.16e-05 | introduced |
| $\sigma_v(\rho_v,T)$ | vapor-availability factor of S039 | 1 | 1 | introduced |
| $\rho_i$ | ice density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $L_{sub}$ | latent heat of sublimation (parameters.json) | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $T_0$ | energy reference temperature (S050) | $\mathrm{K}$ | 200 | introduced |
| $a_{at}$ | anti-trapping coefficient 1/sqrt2 (S041) | 1 | 0.707 | introduced |
| $W$ | ice-gas interface width (S048) | $\mathrm{m}$ | 1.65e-07 | introduced |
| $c_i$ | ice specific heat (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 1.96e+03 | introduced |
| $C_g$ | volumetric heat capacity of pore air (S038) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.91e+03 | introduced |
| $\rho_r$ | grain density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 2.9e+03 | introduced |
| $c_r$ | grain specific heat (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 840 | introduced |
| $k_i$ | ice conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 2.29 | introduced |
| $k_a$ | air conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 0.02 | introduced |
| $k_r$ | grain conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.7 | introduced |
| $C$ | volumetric heat capacity of S050 (unchanged) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1e+06 | introduced |
| $k$ | conductivity of S050 (unchanged) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.2 | introduced |
| $f_i$ | field f_i(x,y,z,t): output ice volume fraction psi phi_c | 1 | 0.4 | introduced |
| $f_g$ | field f_g(x,y,z,t): output gas volume fraction psi (1 - phi_c) | 1 | 0.3 | introduced |
| $f_r$ | field f_r(x,y,z,t): output grain volume fraction 1 - psi | 1 | 0.3 | introduced |
| $\rho_{v,o}$ | field rho_vo(x,y,z,t): output vapor density Max(rho_v, 0) | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $T_o$ | field T_o(x,y,z,t): output temperature | $\mathrm{K}$ | 200 | introduced |
| $\epsilon_\psi$ | round-off floor of the pore fraction in divisions, 1e-300 (IEEE double: above the smallest normal 2.2e-308; f_i/eps_psi <= 1 cannot overflow) | 1 | 1e-300 | introduced |
| $\varepsilon$ | IEEE double unit round-off ulp(1) = 2.22e-16 | 1 | 2.22e-16 | introduced |
| $\phi_0$ | function phi_0(x,y,z): initial ice phase field | 1 | 0.5 | introduced |
| $f_{ice,0}$ | function f_ice0(x,y,z): gridded initial ice volume fraction per total volume (input) | 1 | 0.4 | introduced |
| $\Delta M_0$ | initial ice mass lost by the initial map, rho_i times the integral of (f_ice0 - psi)_+ | $\mathrm{kg}$ | 1e-17 | introduced |
| $A_c$ | area of grain wall covered by initial ice (contact area) | $\mathrm{m^{2}}$ | 1e-10 | introduced |
| $\kappa_-$ | largest concave grain-wall curvature under initial ice, max(0, -kappa_g) (kappa_g > 0 for a convex grain) | $\mathrm{m^{-1}}$ | 4e+05 | introduced |
| $\kappa_g$ | grain-wall curvature, positive for a convex grain (S049) | $\mathrm{m^{-1}}$ | 4e+05 | introduced |
| $\Delta$ | shift of the psi profile toward the grain center, ell_s^2 kappa_g/2 at leading order (S049 S8) | $\mathrm{m}$ | 8.26e-08 | introduced |
| $d$ | signed distance from the mask wall, positive into the pore | $\mathrm{m}$ | 1e-07 | introduced |
| $\xi_g$ | width of the sharpened wall indicator (S048, value 0.7129 h) | $\mathrm{m}$ | 1.18e-07 | introduced |
| $\ell_s$ | smoothing length of psi_s (S049, 3.89 h) | $\mathrm{m}$ | 6.43e-07 | introduced |
| $\epsilon_{M0}$ | tolerated relative initial-ice mass error (user or test choice) | 1 | 0.01 | introduced |
| $b_{ice}$ | thinnest initial ice layer touching a grain wall, measured along the wall normal | $\mathrm{m}$ | 5e-06 | introduced |
| $\epsilon_\rho$ | tolerated relative vapor-density error from the gas-fraction floor (0.01) | 1 | 0.01 | introduced |
| $\gamma_T$ | d ln rho_vs/dT at the binding point 193.15 K: 0.1592 (Murphy-Koop Eq. 7, claim murphy_2005_322a-c001 via S038) | $\mathrm{K^{-1}}$ | 0.159 | introduced |
| $G_T$ | largest temperature gradient in a sample, 1 K per 90 um (S048 A5) | $\mathrm{K\,m^{-1}}$ | 1.11e+04 | introduced |
| $\ell_k$ | kinetic length beta_sub D_v at the binding point (193.15 K, alpha_c = 1e-4): 9.77e-4 m | $\mathrm{m}$ | 0.000977 | introduced |
| $\ell_p$ | pore-scale diffusion distance, 10 um (S048 A5) | $\mathrm{m}$ | 1e-05 | introduced |
| $u_\phi$ | absolute error the solver leaves in phi where phi is near 1; floor ulp(1) = 2.22e-16 | 1 | 2.22e-16 | introduced |
| $h$ | mesh spacing (S048, 0.16518 um) | $\mathrm{m}$ | 1.65e-07 | introduced |
| $\Delta t$ | time step | $\mathrm{s}$ | 0.001 | introduced |
| $D_{v,0}$ | D_v at the binding temperature 193.15 K, 1.163e-5 m^2/s (Massman, via S038) | $\mathrm{m^{2}\,s^{-1}}$ | 1.16e-05 | introduced |
| $\rho_{vs,0}$ | rho_vs at 193.15 K, 6.148e-7 kg/m^3 (Murphy-Koop, via S038) | $\mathrm{kg\,m^{-3}}$ | 6.15e-07 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density over flat ice (S038/S050) | $\mathrm{kg\,m^{-3}}$ | 6.1e-07 | introduced |
| $\rho_{v,max}$ | largest vapor density in a run, about 1.02 rho_vs(T_max) | $\mathrm{kg\,m^{-3}}$ | 0.00495 | introduced |
| $|\Omega|$ | volume of the computational domain | $\mathrm{m^{3}}$ | 1e-13 | introduced |
| $V_{wl}$ | integral of (1 - psi) phi over Omega (ice inside the wall layer); at most A_wall (xi_g + delta_w b) by S047 K3 | $\mathrm{m^{3}}$ | 1e-17 | introduced |
| $|\mathcal M-\mathcal M_{out}|$ | difference between the conserved water mass and the water mass computed from the outputs | $\mathrm{kg}$ | 1e-20 | introduced |
| $\mathcal M$ | conserved water mass, integral of w (rho_i phi + g_a rho_v) | $\mathrm{kg}$ | 1e-10 | introduced |
| $\mathcal M_{out}$ | water mass from the outputs, integral of rho_i f_i + rho_vo f_g | $\mathrm{kg}$ | 1e-10 | introduced |
| $q_{leak}$ | spurious vapor flux through bulk ice per unit area | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-12 | introduced |
| $\delta\rho_v$ | change of the vapor density at an ice surface caused by the leak | $\mathrm{kg\,m^{-3}}$ | 1e-10 | introduced |
| $\beta_{sub}$ | Hertz-Knudsen coefficient sqrt(2 pi m_w/(k_B T))/alpha_c | $\mathrm{s\,m^{-1}}$ | 8.4 | introduced |
| $\tau_k$ | round-trip tolerance on each output fraction | 1 | 3e-15 | introduced |
| $\Omega$ | computational domain | $\mathrm{m^{3}}$ | 1e-13 | introduced |
| $\boldsymbol\nu$ | outward unit normal of the domain boundary | 1 | 1 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from $193.15$ to $273.15$ K with differences up to about 1 K; $\alpha_c\in[10^{-4},1]$ (task.json, parameters.json).
- **A2.** A2: The S050 consolidated equations, the S043 weights and the S049 construction $\psi=S_m(\psi_s)$ are given as the starting point.
- **A3.** A3: Classical solutions with $\phi_0\in[0,1]$ and $\rho_v(\cdot,0)\ge0$ (S039 A5, S050 A6), so the clamps in $g_a$ and the outputs are inactive in the continuous model.
- **A4.** A4: $\rho_{vs}(T)$ from Murphy and Koop 2005 Eq. (7) (claim murphy_2005_322a-c001) and $D_v(T)$ from Massman 1998 (claims massman_1998_f7c2-c001, -c003, -c004, -c006, -c020), as in S038 S10 and S050.
- **A5.** A5: Sample conditions of S048 A5: $G_T=1$ K per 90 $\mu$m, pore diffusion distance $\ell_p=10\,\mu$m, value rule $h=0.16518\,\mu$m, $\xi_g=0.7129h$, $\ell_s=3.89h$.
- **A6.** A6: Ice inside grains is at most $\xi_g/2+\delta_wb$ per unit wall area (S047 K3), so $V_{wl}\le A_{wall}(\xi_g+\delta_wb)$.
- **A7.** A7: Near a wall, $\psi$ is the S049 flat-wall profile $1-\tfrac12e^{-(d+\Delta)/\xi_g}$, translated by $\Delta=\ell_s^2\kappa_g/2$ (S049 S8, leading order in $\ell_s\kappa_g$). The gridded $f_{ice,0}$ is at most $P_m$.

## Derivation

### S1. A regularized gas fraction that holds at all times

In S050, the vapor storage and the diffusive flux both carry $1-\phi$, so the vapor row vanishes wherever $\phi\to1$. The $t=0$ guard does not stop this once $\phi$ relaxes. I replace $1-\phi$ in those terms by $g_a$. It equals $1-\phi$ at $\phi=0$ and is never below $\delta_a$, for any value of $\phi$, including discrete overshoots. It has the same form as $w=\delta_w+(1-\delta_w)\psi$.

$$
g_a=\delta_a+(1-\delta_a)(1-\phi_c),\quad\phi_c=\min(\max(\phi,0),1)\ \Rightarrow\ \delta_a\le g_a\le1\ \ \forall\phi
$$

*Uses:* given, A2. *Operation:* definition: floor of the clamped gas fraction. *Checked by:* `check_s1` in `scratch/check.py`: S1: min g = 0.0001 (delta_a = 0.0001 ) ; max g = 1.0 ; g(0) = 1.0 ; g(1) = 0.0001 ; all g >= delta_a: True

### S2. Regularized water balance and its vapor form

I put $g_a$ into the S050 water storage and diffusive flux. The ice storage keeps $\phi$, and the anti-trapping flux is unchanged. The product rule (with $\partial_t\psi_s=0$) gives the vapor form. The coefficient of $\partial_t\rho_v$ is now $wg_a\ge\delta_w\delta_a>0$ everywhere, so the vapor row is never singular.

$$
R_m=-\partial_t\big[w(\rho_i\phi+g_a\rho_v)\big]-\nabla\cdot(\psi\mathbf J),\ \mathbf J=-\frac{D_vg_a}{T}\nabla(\rho_vT)+\sigma_va_{at}W(\rho_i-\rho_v)\phi_t\frac{\nabla\phi}{|\nabla\phi|};\ \partial_t[w(\rho_i\phi+g_a\rho_v)]=wg_a\partial_t\rho_v+w\big(\rho_i-(1-\delta_a)\rho_v\big)\partial_t\phi\ (0<\phi<1)
$$

*Uses:* S1, given. *Operation:* substitute S1 into S050 $R_m$; product rule in time. *Checked by:* `check_s2` in `scratch/check.py`: S2: d_t[w(rho_i phi + g rho_v)] - [w g d_t rho_v + w(rho_i - (1-delta_a) rho_v) d_t phi] = 0 ; clamped branch difference = 0

### S3. Energy balance kept consistent with S2

The latent storage must carry the same $g_a$ as the vapor storage, or else subtracting $L_{sub}R_m$ would leave a spurious source. With $L_{sub}wg_a\rho_v$ in the energy storage, $R_e-L_{sub}R_m$ is exactly conduction plus the latent source of S050 S5. $C$ and $k$ are unchanged.

$$
R_e=-\partial_t\big[C(T-T_0)+L_{sub}wg_a\rho_v\big]-\nabla\cdot\big(-k\nabla T+L_{sub}\psi\mathbf J\big),\quad R_e-L_{sub}R_m=-\partial_t[C(T-T_0)]+L_{sub}\rho_i\partial_t(w\phi)+\nabla\cdot(k\nabla T)
$$

*Uses:* S2, given. *Operation:* substitute $g_a$ into the S050 $R_e$ latent storage; subtract $L_{sub}R_m$. *Checked by:* `check_s3` in `scratch/check.py`: S3: (R_e - L_sub R_m) - [-d_t(C(T-T_0)) + L_sub rho_i d_t(w phi) + d_x(k d_x T)] = 0

### S4. 4.3 and 4.8 still hold with the floor

$R_m$ and $R_e$ are still pure divergence laws, so total water and energy are conserved exactly (S050 S6). At a first zero of $\rho_v$ (where $\nabla\rho_v=0$), the diffusive divergence is $-\psi g_aD_v\nabla^2\rho_v$. $\sigma_v=0$ forbids growth, so $wg_a\partial_t\rho_v\ge0$. Because $g_a\ge\delta_a$, this argument now also holds where $\phi=1$, which closes the gap S050.Q3 left open.

$$
\frac{d\mathcal M}{dt}=-\oint_{\partial\Omega}\psi\mathbf J\cdot\boldsymbol\nu\,dA,\qquad wg_a\partial_t\rho_v\big|_{\rho_v=0}=-w\rho_i\partial_t\phi+\psi g_aD_v\nabla^2\rho_v\ge0
$$

*Uses:* S2, S3, A3. *Operation:* integrate over $\Omega$ with the divergence theorem; first-touch argument at $\rho_v=0$. *Checked by:* `check_s4` in `scratch/check.py`: S4: periodic int d_x(psi J) dx = 6.51e-24 (scale 3.70e-07) ; div(psi J_d) at rho_v = 0, d_x rho_v = 0: D_v*rpp*(-delta_a*phi(x) + phi(x) - 1)*psi(x) ; equals -psi g D_v rho_v'': True

### S5. No new stiffness

Storage and flux carry the same $g_a$, so the vapor field diffuses with $D_v\psi/w$ in gas and in ice alike. The floor therefore adds no time scale. Inside ice, $\rho_v$ is a smooth continuation of its gas values, and the row is only scaled by $g_a$.

$$
\frac{\psi g_aD_v}{wg_a}=\frac{\psi D_v}{w}
$$

*Uses:* S2. *Operation:* ratio of the flux coefficient to the storage coefficient of $\rho_v$. *Checked by:* `check_s5` in `scratch/check.py`: S5: (flux coefficient)/(storage coefficient) of rho_v = D_v*psi/w ; depends on g: False

### S6. Effect on the vapor-density output, over T and alpha_c

The only physical change is a vapor path through bulk ice, with weight $\delta_a$. In the same gradient it carries $\delta_a$ times the gas flux. Across ice in a gradient $G_T$, the leak is $q_{leak}=\delta_aD_v\rho_{vs}\gamma_TG_T$. Feeding it through the surface kinetics and the pore gas in series is an upper bound on the change of $\rho_v$ at the surface. The factor $\gamma_TG_T(\ell_k+\ell_p)$ is largest at 193.15 K and $\alpha_c=10^{-4}$ (1.745), and smallest at 273.15 K and $\alpha_c=1$ (0.0089).

$$
\frac{\delta\rho_v}{\rho_{vs}}\le\frac{q_{leak}(\beta_{sub}+\ell_p/D_v)}{\rho_{vs}}=\delta_a\gamma_TG_T(\ell_k+\ell_p)\le1.745\,\delta_a
$$

*Uses:* S2, A4, A5. *Operation:* series resistance of the leak path; evaluate over $T\in\{193,233,273\}$ K, $\alpha_c\in\{10^{-4},10^{-3},1\}$. *Checked by:* `check_s6` in `scratch/check.py`: S6: factor 1.7454 (193.15 K, a=1e-4), 0.1905 (193.15, 1e-3), 0.0179 (193.15, 1), 1.5235/0.1632/0.0122 (233.15), 1.3531/0.1432/0.0089 (273.15) ; largest factor 1.7454 at T=193.15 K, alpha_c=0.0001 ; at delta_a=1e-4 the vapor error <= 1.75e-04 of rho_vs ; same-gradient flux ratio ice/gas = 0.0001

### S7. Bounds on delta_a, with the round-off floor

Upper bound: S6 must stay below $\epsilon_\rho$. Lower bound: an error $u_\phi$ in $\phi$ near 1 becomes vapor $\rho_iu_\phi$ stored in the gas fraction $\delta_a$. Implicit diffusion over a patch of size $h$ cuts it by $h^2/(D_v\Delta t)$. Keeping the result below $\epsilon_\rho\rho_{vs,0}$ at the binding 193.15 K gives the bound. At the round-off floor $u_\phi=\mathrm{ulp}(1)$ and $\epsilon_\rho=10^{-2}$, the bound is $\delta_a\ge3.3\times10^{-5}$ in the worst case $\Delta t\le h^2/D_v$. The value $\delta_a=10^{-4}$ lies inside $[3.3\times10^{-5},5.7\times10^{-3}]$. A one-step implicit solve gives $7.7\times10^{-4}\rho_{vs}$ at $\Delta t=10^{-6}$ s. $\delta_a$ is a dimensionless constant, not a length, so it needs no mesh rule.

$$
\frac{\rho_iu_\phi\min\big(1,\tfrac{h^2}{D_{v,0}\Delta t}\big)}{\epsilon_\rho\rho_{vs,0}}\le\delta_a\le\frac{\epsilon_\rho}{\gamma_TG_T(\ell_k+\ell_p)}:\ 3.3\times10^{-5}\le\delta_a\le5.7\times10^{-3},\ \delta_a=10^{-4}
$$

*Uses:* S5, S6, A4. *Operation:* solve each error estimate for $\delta_a$. *Checked by:* `check_s7` in `scratch/check.py`: S7: ulp(1) = 2.220e-16 ; rho_vs(193.15) = 6.1483e-07 ; lower bound (dt <= h^2/D_v) = 3.319e-05 ; h^2/D_v = 2.35e-09 s ; dt=1e-3 s: 7.8e-11 ; upper bound 5.743e-03 ; value delta_a = 1e-4 inside: True ; implicit step dt=1e-6 s: max |delta rho_v| in ice = 7.66e-04 rho_vs ; sum check 3.6e-27

### S8. Effect on total water mass (4.3)

The model conserves $\mathcal M=\int w(\rho_i\phi+g_a\rho_v)$ exactly. The tests read $\mathcal M_{out}=\int(\rho_if_i+\rho_{v,o}f_g)$ with the output fractions of S9. The pointwise difference is an identity, with $\phi\in[0,1]$ and $\rho_v\ge0$ by S4. Relative to the ice mass, the $\delta_a$ term is at most $\delta_a\rho_{v,max}/\rho_i$: $6.8\times10^{-14}$ at 193 K and $5.4\times10^{-10}$ at 273 K. The $\delta_w$ term is at most $\delta_w(\xi_g+\delta_wb)$ per wall area, or $1.2\times10^{-7}$ of a 1 $\mu$m ice layer. A drift in a mass test is at most twice this bound.

$$
w(\rho_i\phi+g_a\rho_v)-\psi\big(\rho_i\phi+(1-\phi)\rho_v\big)=\delta_w(1-\psi)\big(\rho_i\phi+(1-\phi)\rho_v\big)+w\delta_a\phi\rho_v\ \Rightarrow\ |\mathcal M-\mathcal M_{out}|\le\delta_w\rho_iV_{wl}+(\delta_w+\delta_a)\rho_{v,max}|\Omega|
$$

*Uses:* S2, S9, A6. *Operation:* subtract the output mass density from the conserved density; bound each term. *Checked by:* `check_s8` in `scratch/check.py`: S8: identity difference = 0 ; T=193.15: delta_a-term relative to ice mass <= 6.82e-14 ; T=273.15: <= 5.38e-10 ; delta_w ice term per wall area 1.18e-13 m, relative to a 1 um layer 1.18e-07

### S9. Forward output map, physical by construction (4.8)

I write the fractions with the pore fraction $\psi$ (not $w$), the clamped $\phi_c$, and $\max(\rho_v,0)$. Then $f_i,f_g,f_r\in[0,1]$ and they sum to 1 for any field values, including discrete overshoots and $\psi_s$ outside $[0,1]$. No solver bounds are needed. In grains $\psi\to0$, so $f_i,f_g\to0$ and $f_r\to1$ exactly, which $w\ge\delta_w$ could not give. In the continuous model the clamps are inactive (S4, S050 S7). Discretely they act only where a solver overshoots.

$$
f_i=\psi\phi_c,\quad f_g=\psi(1-\phi_c),\quad f_r=1-\psi,\quad\rho_{v,o}=\max(\rho_v,0),\quad T_o=T,\quad\psi=S_m(\psi_s)
$$

*Uses:* S1, given. *Operation:* definition of the output contract with clamps. *Checked by:* `check_s9` in `scratch/check.py`: S9: min f_i 0.0e+00, max f_i 1.000 ; min f_g 0.0e+00, max f_g 1.000 ; min f_r 0.0e+00, max f_r 1.000 ; max|f_i+f_g+f_r-1| 1.1e-16 ; min rho_v_out 0.0e+00

### S10. Cancellation-free sharpening and its exact inverse

Just as I suspected: the S050 form $\tfrac12a-\tfrac12b+\tfrac12$ subtracts $\tfrac12$ and adds it back, so a small $\psi$ is lost. The round trip errs by 1.0 for $\psi<10^{-17}$ and by $8\times10^{-4}$ at $10^{-14}$. That is a likely source of the S062 worst error of 1.0. Splitting the two branches with Min and Max gives the same function on all reals without the cancellation. On each branch, the inverse is the same formula with exponent $1/m$.

$$
S_m(s)=\min\big(\tfrac12(2s_c)^m,\tfrac12\big)+\max\big(\tfrac12-\tfrac12(2-2s_c)^m,0\big),\quad S_m^{-1}=S_{1/m}:\ S_m(S_{1/m}(p))=p\ \ (0\le p\le1)
$$

*Uses:* S9, given. *Operation:* rewrite $S_m$ branchwise; invert each branch. *Checked by:* `check_s10b` in `scratch/check.py`: S10: S_m(S_m^-1(p)) - p, lower branch: 0 ; upper branch: 0 ; S10b: max|S_new - S_050| = 2.78e-17 ; psi=1e-14: S050 rel err 7.99e-04, new 1.10e-15 ; psi=1e-17: S050 1.00e+00, new 1.23e-15 ; psi=1e-200: S050 1.00e+00, new 1.57e-14

### S11. Inverse map and round-trip tolerance

The inverse is defined on every physical state: $f_i,f_g\ge0$, $f_i+f_g\le1$, $\rho_{v,o}\ge0$, $T_o>0$. Real arithmetic gives an exact identity. In double precision, the tolerance comes from the two powers ($m\varepsilon$ each, plus $\varepsilon|\ln\psi|$ from $\exp(b\ln a)$) and from the round-off of $\phi$ near 1. My first two estimates, $(m+4)\varepsilon f_k+2\varepsilon\psi$ and $(2m+4)\varepsilon\psi$, failed by factors 6.2 and 4.7 because they left out the $|\ln\psi|$ term. With it, the bound holds with margin 0.32 for $m=1$, 5.46 and 20. Relative errors are at most $5\times10^{-14}$ where $f_k\ge10^{-3}(f_i+f_g)$. $T$ and $\rho_v$ are exact, and $(0,0)$ maps back to $(0,0)$. The floor $\epsilon_\psi=10^{-300}$ matters only for $f_i+f_g<10^{-300}$, where the error is below $10^{-300}$.

$$
\psi_s=S_{1/m}(f_i+f_g),\ \phi=\min\Big(1,\frac{f_i}{\max(f_i+f_g,\epsilon_\psi)}\Big),\ \rho_v=\rho_{v,o},\ T=T_o;\quad|\Delta f_k|\le\tau_k=\big(2m+4+2|\ln(f_i+f_g)|\big)\varepsilon\,(f_i+f_g)
$$

*Uses:* S9, S10. *Operation:* solve S9 for the fields; floating-point error propagation. *Checked by:* `check_s11` in `scratch/check.py`: S11: m=5.457: first estimate error/tolerance 6.16 ; second (2m+4) eps: 4.73 ; within (2m+4+2|ln|) eps (f_i+f_g): True ; max error/tolerance 0.25 ; max rel error where f_k >= 1e-3 (f_i+f_g): 4.96e-14 ; T, rho_v exact: True ; zeros kept ; m=1: 0.11 ; m=20: 0.32 ; worst error/tolerance 0.32

### S12. Fields to state to fields; values inside grains

On the canonical domain ($\psi_s,\phi\in[0,1]$), the reverse round trip recovers $\psi$ to $3\times10^{-15}$ relative and $\phi$ to $10^{-16}$. $\psi_s$ is recovered wherever $\psi<1$ in double precision. Where $\psi$ rounds to 1, $\psi_s$ is not recoverable, but no output depends on it. Values outside $[0,1]$ map to their clamps. Inside grains ($P_m=0$): $\psi_s$ (Helmholtz) and $T$ are physical. $\phi=\phi_0$ (0 where $f_{ice,0}=0$), $\phi_t=0$ and $\rho_v=\rho_{v,0}$ are frozen by the rate factor $\psi/w$ and carry no meaning. There $f_i,f_g\le\psi$, and both vanish where $\psi=0$. The round trip at a grain point is exact by S11 down to $\psi=\epsilon_\psi$. For the model run, $\psi_s$ comes from $P_m$ (S050 S1), not from the state.

$$
(\psi_s,\phi)\in[0,1]^2\mapsto(f_i,f_g)\mapsto(\psi_s',\phi'):\ \psi'=\psi,\ \phi'=\phi\ (\psi\ge\epsilon_\psi);\quad P_m=0:\ \phi=\phi_0,\ \phi_t=0,\ \rho_v=\rho_{v,0},\ f_i,f_g\le\psi
$$

*Uses:* S9, S11, given. *Operation:* compose forward after inverse and inverse after forward. *Checked by:* `check_s12` in `scratch/check.py`: S12: fields in [0,1]: max|psi' - psi|/psi = 2.94e-15 ; max|phi' - phi| = 1.11e-16 ; max|psi_s' - psi_s| where psi < 1: 1.07e-04 ; points with psi rounded to 1: 97 (psi_s there not recoverable, psi is) ; psi_s=-0.1 -> 0 ; 1.2 -> 1 ; phi=1.3 -> 1 ; -0.2 -> 0

### S13. Initial map and the initial-ice mass error

The initial map is the inverse of S11 with the model's own $\psi$ from $P_m$. Ice is lost only where $f_{ice,0}>\psi$, i.e. in the pore-side wall layer. For the S049 flat profile shifted by $\Delta=\ell_s^2\kappa_g/2$ toward the grain, the deficit $\int_0^\infty(1-\psi)\,dd$ is $\tfrac{\xi_g}{2}e^{-\Delta/\xi_g}$ for $\Delta\ge0$ and $|\Delta|+\tfrac{\xi_g}{2}e^{-|\Delta|/\xi_g}$ for $\Delta<0$. Both are below $\xi_g/2+\max(0,-\Delta)$. So the loss scales linearly with $\xi_g$, and with $\ell_s^2$ only at concave walls. The model's conserved mass adds a further $\delta_w\rho_i\int(1-\psi)\phi_0$ (S8).

$$
\phi_0=\min\Big(1,\frac{f_{ice,0}}{\max(\psi,\epsilon_\psi)}\Big),\quad\Delta M_0=\rho_i\int_\Omega(f_{ice,0}-\psi)_+dV\le\rho_iA_c\Big(\frac{\xi_g}{2}+\frac{\ell_s^2\kappa_-}{2}\Big)
$$

*Uses:* S11, A7. *Operation:* integrate $(f_{ice,0}-\psi)_+\le(1-\psi)$ over the pore-side wall layer. *Checked by:* `check_s13` in `scratch/check.py`: S13: int_0^inf (1 - psi) dd / xi_g: D=-3: 3.0249 (formula 3.0249, bound 3.5) ; D=-1: 1.1839 (1.5) ; D=0: 0.5000 (0.5) ; D=+1: 0.1839 (0.5) ; D=+3: 0.0249 (0.5) ; all <= bound: True

### S14. Tightening xi_g for thin initial ice (S057.Q4)

For an ice layer of thickness $b_{ice}$ on a wall, the relative loss is $(\xi_g/2+\ell_s^2\kappa_-/2)/b_{ice}$. Keeping it below $\epsilon_{M0}$ gives the rule. At the value rule, $\xi_g/2=0.059\,\mu$m and $\ell_s^2\kappa_{max}/2=h/2=0.083\,\mu$m. For $\epsilon_{M0}=1\%$ that means $b_{ice}\ge5.9\,\mu$m on flat walls and $14.2\,\mu$m at the most concave walls. If the rule's $\xi_g$ is below the mesh minimum $c_\xi h$, refine $h$ to $\xi_g/c_\xi$. If $\ell_s^2\kappa_-\ge2\epsilon_{M0}b_{ice}$, no $\xi_g$ works: $\ell_s$ must shrink, which raises the staircase tilt (S049).

$$
\xi_g\le2\epsilon_{M0}b_{ice}-\ell_s^2\kappa_-,\qquad\xi_g\ge c_\xi h\ \Rightarrow\ h\le\frac{2\epsilon_{M0}b_{ice}-\ell_s^2\kappa_-}{c_\xi}
$$

*Uses:* S13, A7. *Operation:* divide S13 by $\rho_iA_cb_{ice}$; solve for $\xi_g$. *Checked by:* `check_s14` in `scratch/check.py`: S14: xi_g/2 = 0.0589 um ; ell_s^2 kappa_max/2 = 0.0826 um ; eps=0.01 b=10 um: flat 0.0059, concave 0.0141, xi_g bound 0.0349 um -> refine h to 0.0489 um ; eps=0.05 b=5 um: ok ; eps=0.01 b<=5 um: curvature term alone exceeds eps ; thinnest layer meeting eps=0.01: flat 5.89 um, concave 14.15 um

### S15. Units of every term

With pint: every term of $R_m$ is in kg m$^{-3}$ s$^{-1}$ (both storages, the $g_a$ diffusion and the anti-trapping flux), and every term of $R_e$ is in W m$^{-3}$. Both $\delta_a$ bounds are dimensionless, the $\xi_g$ rule is in m, $\Delta M_0$ is in kg, $\delta\rho_v$ is in kg m$^{-3}$, and the fractions are dimensionless.

$$
[R_m]=\mathrm{kg\,m^{-3}s^{-1}},\ [R_e]=\mathrm{W\,m^{-3}},\ [\delta_a]=[f_k]=1,\ [\xi_g]=\mathrm m,\ [\Delta M_0]=\mathrm{kg}
$$

*Uses:* S2, S3, S6, S7, S13, S14. *Operation:* pint evaluation of each term. *Checked by:* `check_units` in `scratch/check.py`: UNITS: R_m: True ; R_e: True ; delta_a lower: dimensionless ; delta_a upper: dimensionless ; xi_g rule: meter ; dM_0: kilogram ; drho_v: kilogram / meter ** 3 ; f_i: dimensionless

### S16. Collected result

The tuple holds $g_a$, the regularized $R_m$ and $R_e$, the stable $S_m$, the forward map $(f_i,f_g,f_r,\rho_{v,o},T_o)$, the inverse $(\psi_s,\phi,\rho_v,T)$, the initial map, the initial-mass bound, the $\xi_g$ rule, the two $\delta_a$ bounds and the conserved-versus-output mass bound. Bounds are written so that each is $\le0$. The check prints the tuple without sqrt, parses it back and compares: all differences are zero, and there are no reserved or undeclared names.

$$
(R_g,R_m,R_e,R_S,R_{f_i},R_{f_g},R_{f_r},R_{\rho o},R_{To},R_{\psi_s}^{-1},R_\phi^{-1},R_{\rho_v}^{-1},R_T^{-1},R_{\phi_0})=0,\ (B_{M0},B_{\xi},B_{\delta}^{up},B_{\delta}^{lo},B_{\mathcal M})\le0
$$

*Uses:* S1, S2, S3, S7, S8, S9, S10, S11, S13, S14. *Operation:* collect the equations. *Checked by:* `check_result` in `scratch/check.py`: RESULT: len 19 ; parsed minus built: [0 x 19] ; undeclared [] ; reserved [] ; chars 4738

## Result

$$
\begin{aligned}&g_a=\delta_a+(1-\delta_a)(1-\phi_c),\ \phi_c=\min(\max(\phi,0),1);\quad R_m=-\partial_t\big[w(\rho_i\phi+g_a\rho_v)\big]-\nabla\cdot(\psi\mathbf J)=0,\ \mathbf J=-\frac{D_v g_a}{T}\nabla(\rho_vT)+\sigma_va_{at}W(\rho_i-\rho_v)\phi_t\frac{\nabla\phi}{|\nabla\phi|};\\&R_e=-\partial_t\big[C(T-T_0)+L_{sub}wg_a\rho_v\big]-\nabla\cdot\big(-k\nabla T+L_{sub}\psi\mathbf J\big)=0;\quad S_m(s)=\min\big(\tfrac12(2s_c)^m,\tfrac12\big)+\max\big(\tfrac12-\tfrac12(2-2s_c)^m,0\big);\\&f_i=\psi\phi_c,\ f_g=\psi(1-\phi_c),\ f_r=1-\psi,\ \rho_{v,o}=\max(\rho_v,0),\ T_o=T;\quad\psi_s=S_{1/m}(f_i+f_g),\ \phi=\min\Big(1,\frac{f_i}{\max(f_i+f_g,\epsilon_\psi)}\Big),\ \rho_v=\rho_{v,o},\ T=T_o;\\&\phi_0=\min\Big(1,\frac{f_{ice,0}}{\max(\psi,\epsilon_\psi)}\Big);\ \Delta M_0\le\rho_iA_c\Big(\frac{\xi_g}{2}+\frac{\ell_s^2\kappa_-}{2}\Big);\ \xi_g\le2\epsilon_{M0}b_{ice}-\ell_s^2\kappa_-;\ \frac{\rho_iu_\phi\min(1,h^2/(D_v\Delta t))}{\epsilon_\rho\rho_{vs,0}}\le\delta_a\le\frac{\epsilon_\rho}{\gamma_TG_T(\ell_k+\ell_p)};\ |\mathcal M-\mathcal M_{out}|\le\delta_w\rho_iV_{wl}+(\delta_w+\delta_a)\rho_{v,max}|\Omega|\end{aligned}
$$

Graded SymPy form:

```
(-delta_a - (1 - delta_a)*(1 - Min(1, Max(0, phi(x, y, z, t)))) + g_a(x, y, z, t), -Derivative((delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*(rho_i*phi(x, y, z, t) + g_a(x, y, z, t)*rho_v(x, y, z, t)), t) - Derivative((W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), x)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - D_v(T(x, y, z, t))*g_a(x, y, z, t)*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), x)/T(x, y, z, t))*S_sh(psi_s(x, y, z, t)), x) - Derivative((W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), y)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - D_v(T(x, y, z, t))*g_a(x, y, z, t)*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), y)/T(x, y, z, t))*S_sh(psi_s(x, y, z, t)), y) - Derivative((W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), z)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - D_v(T(x, y, z, t))*g_a(x, y, z, t)*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), z)/T(x, y, z, t))*S_sh(psi_s(x, y, z, t)), z), -Derivative(L_sub*(W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), x)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - D_v(T(x, y, z, t))*g_a(x, y, z, t)*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), x)/T(x, y, z, t))*S_sh(psi_s(x, y, z, t)) + (-k_a*(1 - phi(x, y, z, t))*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t))) - k_i*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*phi(x, y, z, t) - k_r*(-delta_w - (1 - delta_w)*S_sh(psi_s(x, y, z, t)) + 1))*Derivative(T(x, y, z, t), x), x) - Derivative(L_sub*(W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), y)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - D_v(T(x, y, z, t))*g_a(x, y, z, t)*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), y)/T(x, y, z, t))*S_sh(psi_s(x, y, z, t)) + (-k_a*(1 - phi(x, y, z, t))*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t))) - k_i*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*phi(x, y, z, t) - k_r*(-delta_w - (1 - delta_w)*S_sh(psi_s(x, y, z, t)) + 1))*Derivative(T(x, y, z, t), y), y) - Derivative(L_sub*(W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), z)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - D_v(T(x, y, z, t))*g_a(x, y, z, t)*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), z)/T(x, y, z, t))*S_sh(psi_s(x, y, z, t)) + (-k_a*(1 - phi(x, y, z, t))*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t))) - k_i*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*phi(x, y, z, t) - k_r*(-delta_w - (1 - delta_w)*S_sh(psi_s(x, y, z, t)) + 1))*Derivative(T(x, y, z, t), z), z) - Derivative(L_sub*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*g_a(x, y, z, t)*rho_v(x, y, z, t) + (-T_0 + T(x, y, z, t))*(C_g*(1 - phi(x, y, z, t))*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t))) + c_i*rho_i*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*phi(x, y, z, t) + c_r*rho_r*(-delta_w - (1 - delta_w)*S_sh(psi_s(x, y, z, t)) + 1)), t), S_sh(psi_s(x, y, z, t)) - Max(0, 1/2 - (2 - 2*Min(1, Max(0, psi_s(x, y, z, t))))**m_sh/2) - Min(1/2, (2*Min(1, Max(0, psi_s(x, y, z, t))))**m_sh/2), -S_sh(psi_s(x, y, z, t))*Min(1, Max(0, phi(x, y, z, t))) + f_i(x, y, z, t), -(1 - Min(1, Max(0, phi(x, y, z, t))))*S_sh(psi_s(x, y, z, t)) + f_g(x, y, z, t), S_sh(psi_s(x, y, z, t)) + f_r(x, y, z, t) - 1, rho_vo(x, y, z, t) - Max(0, rho_v(x, y, z, t)), -T(x, y, z, t) + T_o(x, y, z, t), psi_s(x, y, z, t) - Max(0, 1/2 - (2 - 2*Min(1, Max(0, f_g(x, y, z, t) + f_i(x, y, z, t))))**(1/m_sh)/2) - Min(1/2, (2*Min(1, Max(0, f_g(x, y, z, t) + f_i(x, y, z, t))))**(1/m_sh)/2), phi(x, y, z, t) - Min(1, f_i(x, y, z, t)/Max(eps_psi, f_g(x, y, z, t) + f_i(x, y, z, t))), rho_v(x, y, z, t) - rho_vo(x, y, z, t), T(x, y, z, t) - T_o(x, y, z, t), phi_0(x, y, z) - Min(1, f_ice0(x, y, z)/Max(eps_psi, S_sh(psi_s(x, y, z, 0)))), -A_c*rho_i*(ell_s**2*kappa_m/2 + xi_g/2) + dM_0, -2*b_ice*eps_M0 + ell_s**2*kappa_m + xi_g, delta_a - eps_rho/(G_T*gamma_T*(ell_k + ell_p)), -delta_a + rho_i*u_phi*Min(1, h_m**2/(D_v0*dt))/(eps_rho*rho_vs0), -V_om*rho_vmax*(delta_a + delta_w) - V_wl*delta_w*rho_i + dM_c)
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Change of the phase-change coefficient from $\rho_i-\rho_v$ to $\rho_i-(1-\delta_a)\rho_v$ (S2) | Kept in the result. Relative size $\delta_a\rho_v/\rho_i\le10^{-4}\times5.3\times10^{-6}=5.3\times10^{-10}$ at 273 K, and $6.7\times10^{-14}$ at 193 K. |
| Two-sided correction to the thin-interface kinetics from vapor diffusivity $\delta_aD_v$ on the ice side | Kept in the equations. It is O($\delta_a$)$=10^{-4}$ relative to the interface speed, and smaller for a moving flat surface, where the ice-side vapor is uniform at steady state and only the storage $\delta_a\rho_vv_n$ remains ($\sim5\times10^{-10}$ of $\rho_iv_n$). |
| Vapor leak through bulk ice (S6) | Kept in the equations. At most $1.75\times10^{-4}$ of $\rho_{vs}$ (193.15 K, $\alpha_c=10^{-4}$), $1.9\times10^{-5}$ at $\alpha_c=10^{-3}$, and $\le1.8\times10^{-6}$ at $\alpha_c=1$, all at $\delta_a=10^{-4}$. It is zero with no temperature gradient, so the curvature test is untouched. |
| Higher-order curvature terms in the wall shift $\ell_s^2\kappa_g/2$ (S13) | O($\ell_s\kappa_g$) relative to the shift: S049 S8 found +12% at $\ell_s\kappa_g=0.26$. That changes the concave-wall part of the initial-mass bound by at most about 12%. |
| Clamped $\phi$ not used in $C$ and $k$ | Not needed for the continuous model (A3). A discrete overshoot $\delta\phi$ changes $C$ by $w\delta\phi(\rho_ic_i-C_g)$, which stays positive for $\|\delta\phi\|<1$. Left as in S050. |
| Staircase tilt of a 0/1 pore mask in the initial-mass bound | Not included: S049.Q on the mask form is still open. With area fractions the wall is resolved and S13 holds as stated. |

## Questions

- {'to': 'foreman', 'text': "S057 (the phi_eps initial guard and Q4) and the S062 grader's 20 test states are not in my inputs. My diagnosis of the round-trip error of 1.0 is therefore a hypothesis. Two causes reproduce exactly 1.0: (i) the S050 form of S_m, 0.5a - 0.5b + 0.5, loses any psi below about 1e-16 (S10b: relative error 1.0 at psi = 1e-17); (ii) the S050 w-based inverse is undefined for f_i + f_g < delta_w. Both are removed here. If the S062 failure persists, please pass the failing states."}
- {'to': 'foreman', 'text': "The output contract changes from S050's w-based fractions (f_i = w phi) to psi-based ones (f_i = psi phi_c, f_g = psi (1 - phi_c), f_r = 1 - psi, rho_v_out = Max(rho_v, 0)). This makes the inverse exact on every physical state and gives f_r = 1 in grains. The conserved mass integral of w(rho_i phi + g_a rho_v) then differs from the output mass by the S8 bound (at most delta_w = 1e-6 relative for ice in the wall layer, and below 1e-9 for vapor). Please confirm that the model step adopts this contract, the stable S_m form, the g_a floor with delta_a = 1e-4, and the matching L_sub w g_a rho_v energy storage. With g_a, the phi_eps guard is no longer needed: phi_0 may be exactly 1."}
- {'to': 'foreman', 'text': 'The initial-ice mass loss is large for thin initial ice at the value rule. A 1 um layer loses 5.9% on a flat wall and up to 14% at concave walls (pore necks), where pendular ice often sits. At eps_M0 = 1%, layers thinner than about 6 um (flat) or 14 um (concave) cannot meet the rule without refining h. And at concave walls with b_ice <= 5 um, the ell_s^2 kappa term alone exceeds the tolerance. Options: (a) tighten xi_g and refine h per S14; (b) add a mass-exact preprocessing script that moves the excess (f_ice0 - psi)_+ into the nearest pore cells (non-local, so not part of the pointwise contract); (c) accept the error and report it. Which should be used?'}
- {'to': 'foreman', 'text': 'The lower bound on delta_a assumes that the nonlinear solver leaves phi near 1 accurate to u_phi. At the round-off floor u_phi = 2.2e-16, delta_a >= 3.3e-5 in the worst case dt <= h^2/D_v. If the solver tolerance on phi is looser (say 1e-8) and dt is tiny, the bound becomes rho_i u_phi min(1, h^2/(D_v dt))/(eps_rho rho_vs0). It is 3.4e-3 at dt = 1e-6 s but only 3.5e-6 at dt = 1e-3 s. Please make the solver step use an absolute phi tolerance (or a mass-residual tolerance) consistent with this rule.'}
- {'to': 'foreman', 'text': 'Sources and own parts: the S6/S7 numbers use the Murphy-Koop Eq. (7) law (claim murphy_2005_322a-c001) and the Massman law (claims massman_1998_f7c2-c001, -c003, -c004, -c006, -c020), as written in S038 S10, and they match S050 S10. My own parts: the g_a floor and its bounds, the leak estimate, the round-off lower bound, the psi-based contract, the cancellation-free S_m, the round-trip tolerance, the translated-profile deficit and the xi_g rule.'}

