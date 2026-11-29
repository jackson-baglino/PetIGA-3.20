# 20261125-201254_S037_derive

Run `20261125-233311_20261125-201254_S037_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> First derivation step: state the sharp-interface free-boundary problem the chosen model must reproduce in the pore space, from brief sections 3.1 to 3.8 and parameters.json. Cover vapor diffusion in the pore air, heat conduction in ice, air and grains, the conditions at the ice-vapor surface (Hertz-Knudsen with Gibbs-Thomson, the mass balance including the density jump, and the latent-heat balance), no-flux of vapor at grain surfaces, and Young's contact-angle condition where ice meets a grain. Choose and cite the law for saturation vapor density over flat ice (from the checked claims of S021, S022 or S025) and the law for vapor diffusivity versus temperature and pressure (from S034). For each, state the range of validity against -80 to 0 C. Then write the problem in nondimensional form. Evaluate the capillary length, the kinetic length (the diffusivity times beta_sub) and the diffusion and thermal time scales at -80 C and at 0 C, at both ends of alpha_c (1e-4 and 1). These are the reference scales for the thin-interface analysis and for the bounds of requirement 4.9 in later steps. Do not yet introduce the phase field.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\rho_v(x,y,z,t)$ | water vapor mass density in the pore gas | $\mathrm{kg\,m^{-3}}$ | 1e-06 | introduced |
| $T_g(x,y,z,t)$ | temperature in the pore gas (absolute) | $\mathrm{K}$ | 200 | introduced |
| $T_i(x,y,z,t)$ | temperature in the ice (absolute) | $\mathrm{K}$ | 200 | introduced |
| $T_r(x,y,z,t)$ | temperature in the regolith grains (absolute) | $\mathrm{K}$ | 200 | introduced |
| $T$ | temperature argument of the property functions; on an interface it is the common interface temperature | $\mathrm{K}$ | 200 | introduced |
| $v_n(x,y,z,t)$ | normal velocity of the ice-vapor surface, positive for growth (defined on Gamma_iv) | $\mathrm{m\,s^{-1}}$ | 1e-09 | introduced |
| $\chi(x,y,z,t)$ | curvature of the ice-vapor surface, positive where the ice is convex (sum of principal curvatures) | $\mathrm{m^{-1}}$ | 1e+05 | introduced |
| $n_x(x,y,z,t)$ | x component of the unit normal n of the ice surface, pointing from ice into gas (extended smoothly off Gamma_iv, e.g. as the gradient of a signed distance) | 1 | 0.6 | introduced |
| $n_y(x,y,z,t)$ | y component of n | 1 | 0.6 | introduced |
| $n_z(x,y,z,t)$ | z component of n | 1 | 0.5 | introduced |
| $m_x(x,y,z,t)$ | x component of the unit normal m of the grain surface, pointing out of the grain into the pore (gas or ice) | 1 | 0.6 | introduced |
| $m_y(x,y,z,t)$ | y component of m | 1 | 0.6 | introduced |
| $m_z(x,y,z,t)$ | z component of m | 1 | 0.5 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density over flat hexagonal ice, from Murphy and Koop 2005 Eq. (7) (claims murphy_2005_322a-c001, -c025) and the ideal-gas law | $\mathrm{kg\,m^{-3}}$ | 1.6e-06 | introduced |
| $D_v(T)$ | diffusivity of water vapor in air, Massman 1998 Eq. (1) (claims massman_1998_f7c2-c002, -c004) | $\mathrm{m^{2}\,s^{-1}}$ | 1.2e-05 | introduced |
| $d_0(T)$ | capillary length gamma_iv a^3/(k_B T) with a^3 = m_w/rho_i (parameters.json interface_relations) | $\mathrm{m}$ | 1.3e-09 | introduced |
| $\beta_{sub}(T)$ | kinetic attachment coefficient sqrt(2 pi m_w/(k_B T))/alpha_c (parameters.json interface_relations) | $\mathrm{s\,m^{-1}}$ | 0.0083 | introduced |
| $\rho_a(T)$ | density of the pore air from the ideal-gas law at pressure p | $\mathrm{kg\,m^{-3}}$ | 1.8 | introduced |
| $\rho_i$ | density of ice (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $c_i$ | specific heat of ice (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 1.96e+03 | introduced |
| $k_i$ | thermal conductivity of ice (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 2.29 | introduced |
| $k_a$ | thermal conductivity of pore air (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 0.02 | introduced |
| $c_a$ | specific heat of pore air at constant pressure (parameters.json, flagged value) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 1.04e+03 | introduced |
| $\rho_r$ | density of the basalt grains (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 2.9e+03 | introduced |
| $c_r$ | specific heat of the grains (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 840 | introduced |
| $k_r$ | thermal conductivity of the grains (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.7 | introduced |
| $L_{sub}$ | latent heat of sublimation (parameters.json) | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $\gamma_{iv}$ | ice-vapor surface energy (parameters.json) | $\mathrm{J\,m^{-2}}$ | 0.109 | introduced |
| $\gamma_{rv}$ | regolith-vapor surface energy; only gamma_rv - gamma_ri = gamma_iv cos(theta) enters, set by the run's contact angle | $\mathrm{J\,m^{-2}}$ | 0.1 | introduced |
| $\gamma_{ri}$ | regolith-ice surface energy; only the difference with gamma_rv enters | $\mathrm{J\,m^{-2}}$ | 0.1 | introduced |
| $m_w$ | mass of a water molecule (parameters.json) | $\mathrm{kg}$ | 2.99e-26 | introduced |
| $k_B$ | Boltzmann constant (parameters.json) | $\mathrm{J\,K^{-1}}$ | 1.38e-23 | introduced |
| $N_A$ | Avogadro constant (parameters.json) | $\mathrm{mol^{-1}}$ | 6.02e+23 | introduced |
| $M_a$ | molar mass of dry air (parameters.json) | $\mathrm{kg\,mol^{-1}}$ | 0.029 | introduced |
| $p$ | gas pressure in the pores, 1 atm (parameters.json) | $\mathrm{Pa}$ | 1.01e+05 | introduced |
| $T_0$ | reference temperature of a run (the run temperature supplied by the solver); energy reference and nondimensionalization temperature | $\mathrm{K}$ | 200 | introduced |
| $\alpha_c$ | condensation coefficient, 1e-4 to 1 (parameters.json) | 1 | 0.01 | introduced |
| $b_0$ | coefficient of Murphy-Koop Eq. (7), 9.550426 (claim murphy_2005_322a-c001) | 1 | 9.55 | introduced |
| $b_1$ | coefficient of Murphy-Koop Eq. (7), -5723.265 K (claim murphy_2005_322a-c001) | $\mathrm{K}$ | -5.72e+03 | introduced |
| $b_2$ | coefficient of ln(T/1 K) in Murphy-Koop Eq. (7), 3.53068 (claim murphy_2005_322a-c001) | 1 | 3.53 | introduced |
| $b_3$ | coefficient of Murphy-Koop Eq. (7), -0.00728332 K^-1 (claim murphy_2005_322a-c001) | $\mathrm{K^{-1}}$ | -0.00728 | introduced |
| $p_u$ | unit pressure 1 Pa in which Murphy-Koop Eq. (7) is written (claim murphy_2005_322a-c001) | $\mathrm{Pa}$ | 1 | introduced |
| $T_u$ | unit temperature 1 K in which Murphy-Koop Eq. (7) is written (claim murphy_2005_322a-c001) | $\mathrm{K}$ | 1 | introduced |
| $D_M$ | recommended diffusivity of water vapor in air at 0 C and 1 atm, 0.2178 cm^2/s = 2.178e-5 m^2/s (claims massman_1998_f7c2-c001, -c002) | $\mathrm{m^{2}\,s^{-1}}$ | 2.18e-05 | introduced |
| $T_M$ | Massman reference temperature 273.15 K (claim massman_1998_f7c2-c003) | $\mathrm{K}$ | 273 | introduced |
| $p_M$ | Massman reference pressure 1 atm = 101325 Pa (claim massman_1998_f7c2-c003) | $\mathrm{Pa}$ | 1.01e+05 | introduced |
| $\alpha_D$ | temperature exponent of the diffusivity law, 1.81 (claims massman_1998_f7c2-c006, -c017) | 1 | 1.81 | introduced |
| $p_{ice}(T)$ | saturation vapor pressure over flat hexagonal ice (Murphy-Koop Eq. 7) | $\mathrm{Pa}$ | 0.16 | introduced |
| $\mathbf j_v$ | diffusive mass flux of vapor in the gas | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-09 | introduced |
| $x_v$ | mole fraction of water vapor in the pore gas | 1 | 1e-06 | introduced |
| $M_w(t)$ | total water mass (ice plus vapor) in a sample | $\mathrm{kg}$ | 1e-12 | introduced |
| $E(t)$ | total thermal energy of a sample, sensible heat referred to T_0 minus the latent heat held by the ice | $\mathrm{J}$ | 1e-06 | introduced |
| $L$ | reference length for the nondimensional form (pore or sample size); evaluated at 100 micrometers | $\mathrm{m}$ | 0.0001 | introduced |
| $\Delta T$ | reference temperature difference, the 1 K scale of the brief | $\mathrm{K}$ | 1 | introduced |
| $\rho_0$ | reference vapor density rho_vs(T_0) | $\mathrm{kg\,m^{-3}}$ | 1.6e-06 | introduced |
| $D_0$ | reference diffusivity D_v(T_0) | $\mathrm{m^{2}\,s^{-1}}$ | 1.2e-05 | introduced |
| $\tau_D$ | vapor diffusion time L^2/D_0 | $\mathrm{s}$ | 0.00086 | introduced |
| $v_0$ | diffusion-limited interface speed scale rho_0 D_0/(rho_i L) | $\mathrm{m\,s^{-1}}$ | 1e-10 | introduced |
| $\tilde{\mathbf x}$ | nondimensional position x/L | 1 | 1 | introduced |
| $\tilde t$ | nondimensional time t/tau_D | 1 | 1 | introduced |
| $U$ | nondimensional vapor density rho_v/rho_0 | 1 | 1 | introduced |
| $\Theta_k$ | nondimensional temperature (T_k - T_0)/Delta_T in phase k = g, i, r | 1 | 0.5 | introduced |
| $V$ | nondimensional normal velocity v_n/v_0 | 1 | 1 | introduced |
| $K$ | nondimensional curvature chi L | 1 | 10 | introduced |
| $\varepsilon_T$ | Delta_T/T_0 | 1 | 0.005 | introduced |
| $\varepsilon_\rho$ | density ratio rho_0/rho_i | 1 | 1e-09 | introduced |
| $\delta$ | nondimensional capillary length d_0(T_0)/L | 1 | 1.3e-05 | introduced |
| $\kappa$ | nondimensional kinetic length ell_k(T_0)/L | 1 | 0.001 | introduced |
| $\ell_k$ | kinetic length beta_sub(T_0) D_0 | $\mathrm{m}$ | 1e-07 | introduced |
| $r_k$ | ratio of thermal to vapor-diffusion time in phase k, D_0 rho_k c_k/k_k (rho_a(T_0) for gas) | 1 | 1 | introduced |
| $\tau_k$ | thermal diffusion time L^2 rho_k c_k/k_k of phase k = g, i, r | $\mathrm{s}$ | 0.001 | introduced |
| $\tau_I$ | interface time L/v_0 | $\mathrm{s}$ | 1e+06 | introduced |
| $\Lambda$ | latent-heat number L_sub rho_0 D_0/(k_a Delta_T) | 1 | 0.001 | introduced |
| $s_i$ | sensible-to-latent ratio c_i Delta_T/L_sub | 1 | 0.0007 | introduced |
| $s_a$ | sensible-to-latent ratio of displaced air rho_a(T_0) c_a Delta_T/(rho_i L_sub) | 1 | 7e-07 | introduced |
| $f_D(\Theta)$ | D_v(T)/D_0 = (1+eps_T Theta)^alpha_D | 1 | 1 | introduced |
| $f_s(\Theta)$ | rho_vs(T)/rho_0 | 1 | 1 | introduced |
| $\Gamma_s$ | d ln rho_vs/dT, logarithmic slope of the saturation density | $\mathrm{K^{-1}}$ | 0.16 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at $p=101325$ Pa, uniform in the pores; temperature $-80$ to $0\,^\circ$C with differences of order 1 K within a sample; no liquid water (work order and brief sections 2-3).
- **A2.** A2: The pore gas is an ideal mixture at rest with dilute vapor ($x_v\le6.0\times10^{-3}$); vapor moves by molecular diffusion only, driven by the mole-fraction gradient (Fick's law), and the ideal-gas law converts $p_{ice}$ to $\rho_{vs}$ and gives $\rho_a$.
- **A3.** A3: The total energy is referred to the run temperature $T_0$, with the vapor's sensible enthalpy and the displacement of air by moving ice left out of the energy balance; the latent heat is held by the ice as $-\rho_iL_{sub}$ per volume.
- **A4.** A4: Grains are fixed, rigid and impermeable to vapor; temperature and normal heat flux are continuous at every interface (no contact resistance); no gas layer forms between ice and grain.

## Derivation

### S1. Domains, interfaces and normals

The free-boundary problem lives on three subdomains of the sample, the pore gas $\Omega_g$, the ice $\Omega_i$ and the grains $\Omega_r$, separated by the ice-vapor surface $\Gamma_{iv}$, the grain-gas surface $\Gamma_{rv}$, the grain-ice surface $\Gamma_{ri}$ and the contact line $\mathcal C$. I fix the unit normal $\mathbf n$ of the ice (from ice into gas) and $\mathbf m$ of the grain (out of the grain), so that every later sign is defined.

$$
\Omega=\Omega_g\cup\Omega_i\cup\Omega_r,\quad \Gamma_{iv}=\partial\Omega_i\cap\partial\Omega_g,\ \Gamma_{rv}=\partial\Omega_r\cap\partial\Omega_g,\ \Gamma_{ri}=\partial\Omega_r\cap\partial\Omega_i,\ \mathcal C=\Gamma_{iv}\cap\Gamma_{rv}\cap\Gamma_{ri},\quad \mathbf n:\Omega_i\to\Omega_g,\ \mathbf m:\Omega_r\to\Omega_g\cup\Omega_i
$$

*Uses:* given, A1. *Operation:* definition of the geometry (brief sections 2 and 3). *Checked by:* none (A definition; nothing to compute.)

### S2. Saturation vapor pressure over flat ice

I choose Murphy and Koop (2005) Eq. (7) (claims murphy_2005_322a-c001, -c025): it is a fit to a numerical Clapeyron solution with full heat capacities, stated for $T>110$ K, so it covers $-80$ to $0\,^\circ$C (193.15 to 273.15 K, claim -c006) with fit error under 0.025% (-c004) and agrees within 1% with the other common formulas over 170-273 K (-c016). I write $\exp(b_2\ln T)$ as $(T/T_u)^{b_2}$ and units $p_u=1$ Pa, $T_u=1$ K so the law is dimensionally clean.

$$
p_{ice}(T)=p_u\,e^{\,b_0+b_1/T+b_3T}\,(T/T_u)^{b_2},\quad b_0=9.550426,\ b_1=-5723.265\,\mathrm K,\ b_2=3.53068,\ b_3=-0.00728332\,\mathrm K^{-1},\quad T>110\,\mathrm K
$$

*Uses:* given. *Operation:* choice of law from checked claims; rewrite exp(b_2 ln T) as a power. *Checked by:* `check_s2_murphy` in `scratch/check.py`: p_ice(210) = 0.702023 Pa vs table 0.70202; p_ice(240) = 27.2724 vs 27.272; p_ice(273.15) = 611.154 vs 611.154; p_ice(273.16) = 611.657 vs 611.657 (Table C1, claim c023); max rel diff 1.3e-5; exp(b2 ln T) == T**b2: ok

### S3. Saturation vapor density

The interface condition needs a density, so I convert the pressure with the ideal-gas law for the vapor, $\rho=m_wp/(k_BT)$. At $p_{ice}\le 611$ Pa the vapor is very dilute, mole fraction $x_v\le 6.0\times10^{-3}$.

$$
\rho_{vs}(T)=\frac{m_w\,p_{ice}(T)}{k_BT}=\frac{m_wp_u}{k_BT}e^{\,b_0+b_1/T+b_3T}(T/T_u)^{b_2}
$$

*Uses:* S2. *Operation:* substitution of S2 into the ideal-gas law. *Checked by:* `check_s3_rho_vs` in `scratch/check.py`: 193.15 K: p_ice = 0.05481 Pa, rho_vs = 6.148e-07 kg/m^3, x_v = 5.41e-07; 273.15 K: p_ice = 611.2 Pa, rho_vs = 4.848e-03 kg/m^3, x_v = 6.03e-03; units kg/m^3

### S4. Vapor diffusivity in air

I choose Massman (1998) Eq. (1) with the recommended $D_M=0.2178\,\mathrm{cm^2\,s^{-1}}$ at 273.15 K and 1 atm and exponent $\alpha_D=1.81$ (claims massman_1998_f7c2-c001, -c002, -c004, -c006), uncertainty $\pm7\%$ (-c020). Its stated data range is about $-20$ to $100\,^\circ$C (-c012, -c013), so $-80$ to $-20\,^\circ$C is an extrapolation; at $-80\,^\circ$C the theoretical exponent range 1.5-2.0 (-c004) changes $D_v$ by $+11\%$ to $-6\%$.

$$
D_v(T)=D_M\frac{p_M}{p}\Big(\frac{T}{T_M}\Big)^{\alpha_D},\quad D_v(193.15\,\mathrm K)=1.163\times10^{-5},\ D_v(273.15\,\mathrm K)=2.178\times10^{-5}\ \mathrm{m^2\,s^{-1}}
$$

*Uses:* given, A1. *Operation:* choice of law from checked claims, evaluated at p = 1 atm. *Checked by:* `check_s4_D` in `scratch/check.py`: D_v(193.15) = 1.163e-05, D_v(273.15) = 2.178e-05 m^2/s; ratio to alpha=1.81 at 193.15 K: 1.113 (alpha 1.5), 1.012 (alpha 1.7768), 0.936 (alpha 2.0)

### S5. Diffusive vapor flux at constant pressure

At uniform pressure, molecular diffusion of a dilute species is driven by the gradient of its mole fraction $x_v=\rho_vk_BT/(m_wp)$, not of its density. Expanding the gradient gives the density gradient plus a term $\rho_v\nabla T/T$, which is 3.3% ($-80\,^\circ$C) to 4.7% ($0\,^\circ$C) of the first in a temperature gradient, so I keep it.

$$
\mathbf j_v=-m_w\frac{p}{k_BT}D_v\nabla\Big(\frac{\rho_vk_BT}{m_wp}\Big)=-D_v(T)\Big(\nabla\rho_v+\rho_v\frac{\nabla T}{T}\Big)
$$

*Uses:* S4, A1. *Operation:* Fick's law in mole fraction, j = -m_w c D grad x_v, with c = p/(k_B T); product rule. *Checked by:* `check_s5_flux` in `scratch/check.py`: difference: 0; relative size of rho_v grad T/T vs grad rho_v: 1/(T Gamma_s) = 0.0325 (193.15 K), 0.0465 (273.15 K) from check_s15_scales

### S6. Vapor conservation in the pore gas

Mass conservation of vapor in $\Omega_g$ with the flux of S5 and no source in the bulk gives the transport equation (R1). The gas is taken at rest; the Stefan flow is listed in neglected.

$$
\partial_t\rho_v-\nabla\cdot\Big[D_v(T_g)\Big(\nabla\rho_v+\rho_v\frac{\nabla T_g}{T_g}\Big)\Big]=0\quad\text{in }\Omega_g
$$

*Uses:* S5. *Operation:* divergence of the flux: d_t rho_v + div j_v = 0. *Checked by:* `check_units` in `scratch/check.py`: R1 vapor: all terms in kilogram / meter ** 3 / second

### S7. Heat conduction in gas, ice and grains

Energy conservation with Fourier's law in each phase gives three heat equations (R2-R4). The gas heat capacity per volume uses the air density from the ideal-gas law at $p$ (R20), as the brief asks, $\rho_a=1.83$ kg m$^{-3}$ at $-80\,^\circ$C and $1.29$ at $0\,^\circ$C.

$$
\rho_a(T_g)c_a\partial_tT_g-\nabla\cdot(k_a\nabla T_g)=0,\ \ \rho_ic_i\partial_tT_i-\nabla\cdot(k_i\nabla T_i)=0,\ \ \rho_rc_r\partial_tT_r-\nabla\cdot(k_r\nabla T_r)=0,\ \ \rho_a(T)=\frac{pM_a}{N_Ak_BT}
$$

*Uses:* given, A1. *Operation:* d_t(rho c T) + div(-k grad T) = 0 in each phase, rho_a from the ideal-gas law. *Checked by:* `check_units` in `scratch/check.py`: R2, R3, R4 heat: all terms in kilogram / meter / second ** 3; R20 rho_a: kilogram / meter ** 3; rho_a = 1.8275 (193.15 K), 1.2922 (273.15 K) kg/m^3

### S8. Hertz-Knudsen with Gibbs-Thomson at the ice surface

This is the brief's interface condition 3.3 (R5), with $d_0$ and $\beta_{sub}$ from the defining relations of parameters.json after substituting $a^3=m_w/\rho_i$ (R18, R19), all evaluated at the local interface temperature as requirement 4.1 asks.

$$
\rho_v-\rho_{vs}(T)\big(1+d_0(T)\chi\big)-\rho_i\beta_{sub}(T)v_n=0,\quad d_0(T)=\frac{\gamma_{iv}m_w}{\rho_ik_BT},\ \beta_{sub}(T)=\frac{1}{\alpha_c}\sqrt{\frac{2\pi m_w}{k_BT}}\quad\text{on }\Gamma_{iv}
$$

*Uses:* given, S3. *Operation:* statement of brief 3.1 and 3.3; substitution a^3 = m_w/rho_i. *Checked by:* `check_units` in `scratch/check.py`: R5 HK-GT: all terms in kilogram / meter ** 3; R18 d_0: meter; R19 beta: second / meter

### S9. Water mass balance at the moving surface

A pillbox moving with $\Gamma_{iv}$ gains ice at rate $\rho_iv_n$, loses the swept vapor $\rho_vv_n$, and receives the diffusive flux $-\mathbf j_v\cdot\mathbf n$ from the gas, which gives the jump condition with the density jump (R6). In 1D it makes total water $M_w$ in a closed box exactly constant.

$$
(\rho_i-\rho_v)v_n-D_v(T)\Big(\nabla\rho_v+\rho_v\frac{\nabla T_g}{T_g}\Big)\cdot\mathbf n=0\quad\text{on }\Gamma_{iv}
$$

*Uses:* S5, S1. *Operation:* pillbox (Reynolds transport) balance across Gamma_iv. *Checked by:* `check_s7_mass_1d` in `scratch/check.py`: dM/dt after jump condition: 0 (units check R6: kilogram / meter ** 2 / second)

### S10. Energy balance and temperature continuity at the ice surface

A pillbox balance of the energy $E$ (sensible heat referred to $T_0$, ice holding $-\rho_iL_{sub}$, vapor sensible enthalpy and air displacement left out) gives the latent heat release balanced by the jump in conducted flux, plus the sensible term $(\rho_ic_i-\rho_ac_a)(T-T_0)v_n$ (R7), which I keep because it makes $E$ exactly conserved; it is $7\times10^{-4}$ of the latent term per kelvin. Temperature is continuous across the surface (R8).

$$
\big[\rho_iL_{sub}-(\rho_ic_i-\rho_a(T)c_a)(T-T_0)\big]v_n-k_i\nabla T_i\cdot\mathbf n+k_a\nabla T_g\cdot\mathbf n=0,\quad T_i-T_g=0\quad\text{on }\Gamma_{iv}
$$

*Uses:* S7, S1. *Operation:* pillbox energy balance across Gamma_iv with q = -k grad T. *Checked by:* `check_s8_energy_1d` in `scratch/check.py`: dE/dt + R7: 0; relative size of sensible term for |T-T0| = 1 K: 6.93e-04 (units check R7: kilogram / second ** 3)

### S11. Curvature of the ice surface

With $\mathbf n$ pointing from ice into gas, the divergence of $\mathbf n$ is the sum of principal curvatures with the brief's sign, positive for convex ice (R9).

$$
\chi-\nabla\cdot\mathbf n=0\quad\text{on }\Gamma_{iv}
$$

*Uses:* S1, given. *Operation:* definition chi = div n, checked on a sphere and a disk. *Checked by:* `check_s10_curvature` in `scratch/check.py`: div n sphere: 2/sqrt(x**2 + y**2 + z**2) | div n disk: 1/sqrt(x**2 + y**2)

### S12. Grain surfaces: no vapor flux, continuity of heat

Grains are impermeable to vapor, so the normal vapor flux vanishes on $\Gamma_{rv}$ (R10). Grains conduct heat, so temperature and normal heat flux are continuous on $\Gamma_{rv}$ and $\Gamma_{ri}$ (R11-R14). Ice does not enter grains because grains are fixed and $\Gamma_{ri}$ only moves along the grain surface.

$$
D_v\Big(\nabla\rho_v+\rho_v\frac{\nabla T_g}{T_g}\Big)\cdot\mathbf m=0,\ T_r-T_g=0,\ (k_r\nabla T_r-k_a\nabla T_g)\cdot\mathbf m=0\ \text{on }\Gamma_{rv};\quad T_r-T_i=0,\ (k_r\nabla T_r-k_i\nabla T_i)\cdot\mathbf m=0\ \text{on }\Gamma_{ri}
$$

*Uses:* S5, S7, given. *Operation:* statement of brief 2 and 3.4-3.5 as boundary conditions. *Checked by:* `check_units` in `scratch/check.py`: R10 no-flux: kilogram / meter ** 2 / second; R11/R13: kelvin; R12/R14: kilogram / second ** 3

### S13. Young's condition at the contact line

The contact angle $\theta$, measured through the ice, satisfies $\mathbf n\cdot\mathbf m=\cos\theta$ at $\mathcal C$, so Young's law becomes a condition on the two normals (R15); a 2D ice cap on a flat grain confirms the sign for $\theta$ near 0, 90 and 180 degrees.

$$
\gamma_{iv}\,\mathbf n\cdot\mathbf m-(\gamma_{rv}-\gamma_{ri})=0\quad\text{on }\mathcal C
$$

*Uses:* S1, given. *Operation:* substitution of cos(theta) = n.m into Young's law. *Checked by:* `check_s12_young` in `scratch/check.py`: n.m = h/R, cos(theta) = h/R; h/R = 0: 0.000; 0.999: 0.999; -0.999: -0.999 (units R15: kilogram / second ** 2)

### S14. Scales and nondimensional groups

To write the problem without units I scale length by $L$, time by the vapor diffusion time, vapor density by $\rho_0=\rho_{vs}(T_0)$, temperature deviations by $\Delta T$, and the interface speed by the diffusion-limited speed $v_0$. This defines the groups that appear in S15.

$$
\tilde{\mathbf x}=\frac{\mathbf x}{L},\ \tilde t=\frac{t}{\tau_D},\ \tau_D=\frac{L^2}{D_0},\ U=\frac{\rho_v}{\rho_0},\ \Theta_k=\frac{T_k-T_0}{\Delta T},\ V=\frac{v_n}{v_0},\ v_0=\frac{\rho_0D_0}{\rho_iL},\ K=\chi L;\ \varepsilon_T=\frac{\Delta T}{T_0},\ \varepsilon_\rho=\frac{\rho_0}{\rho_i},\ \delta=\frac{d_0(T_0)}{L},\ \kappa=\frac{\beta_{sub}(T_0)D_0}{L},\ r_k=\frac{D_0\rho_kc_k}{k_k},\ \Lambda=\frac{L_{sub}\rho_0D_0}{k_a\Delta T},\ s_i=\frac{c_i\Delta T}{L_{sub}},\ s_a=\frac{\rho_a(T_0)c_a\Delta T}{\rho_iL_{sub}}
$$

*Uses:* S6, S7, S8, S9, S10. *Operation:* definition of scaled variables and groups. *Checked by:* none (Definitions; they are used and checked in S15.)

### S15. Nondimensional free-boundary problem

Substituting S14 into R1-R15 and dividing each by its scale gives the nondimensional problem; $f_D=(1+\varepsilon_T\Theta)^{\alpha_D}$ and $f_s=\rho_{vs}(T)/\rho_0$ carry the temperature dependence exactly, $d_0\propto1/T$ and $\beta_{sub}\propto T^{-1/2}$ give the factors in the kinetic condition. The conditions of S12-S13 keep their form with $\nabla$ replaced by $\tilde\nabla$ and $k$ by $k/k_a$.

$$
\begin{aligned}&\partial_{\tilde t}U-\tilde\nabla\cdot\big[f_D(\tilde\nabla U+\tfrac{\varepsilon_TU\tilde\nabla\Theta_g}{1+\varepsilon_T\Theta_g})\big]=0,\ \tfrac{r_g}{1+\varepsilon_T\Theta_g}\partial_{\tilde t}\Theta_g-\tilde\nabla^2\Theta_g=0,\ r_i\partial_{\tilde t}\Theta_i-\tilde\nabla^2\Theta_i=0,\ r_r\partial_{\tilde t}\Theta_r-\tilde\nabla^2\Theta_r=0;\\&\Gamma_{iv}:\ U-f_s\big(1+\tfrac{\delta K}{1+\varepsilon_T\Theta}\big)-\tfrac{\kappa V}{\sqrt{1+\varepsilon_T\Theta}}=0,\ (1-\varepsilon_\rho U)V-f_D(\tilde\nabla U+\tfrac{\varepsilon_TU\tilde\nabla\Theta_g}{1+\varepsilon_T\Theta_g})\cdot\mathbf n=0,\ \Lambda V\big[1-\Theta(s_i-\tfrac{s_a}{1+\varepsilon_T\Theta})\big]-\tfrac{k_i}{k_a}\tilde\nabla\Theta_i\cdot\mathbf n+\tilde\nabla\Theta_g\cdot\mathbf n=0,\ K=\tilde\nabla\cdot\mathbf n\end{aligned}
$$

*Uses:* S14. *Operation:* substitution of S14 into S6-S13, division by the scale of each equation. *Checked by:* `check_s14_nondim` in `scratch/check.py`: R1-scale*N1: 0 | R2: 0 | R5: 0 (symbolic with positive Theta and numeric test at random points, difference < 1e-9) | R6: 0 | R7: 0

### S16. Reference scales at -80 C and 0 C

Evaluating S3, S4, S8 and S14 at both ends of the temperature range and of $\alpha_c$ gives the reference scales for the thin-interface analysis and for requirement 4.9. $d_0$ and the times do not depend on $\alpha_c$; the kinetic length $\ell_k=\beta_{sub}D_v$ is proportional to $1/\alpha_c$. Times are given for $L=100\,\mu$m and scale as $L^2$ (the interface time $\tau_I=L/v_0$ also as $L^2$).

$$
\begin{array}{l|cc} & -80\,^\circ\mathrm C & 0\,^\circ\mathrm C\\\hline d_0 & 1.33\times10^{-9}\,\mathrm m & 9.41\times10^{-10}\,\mathrm m\\ \ell_k\ (\alpha_c=1) & 9.77\times10^{-8}\,\mathrm m & 1.54\times10^{-7}\,\mathrm m\\ \ell_k\ (\alpha_c=10^{-4}) & 9.77\times10^{-4}\,\mathrm m & 1.54\times10^{-3}\,\mathrm m\\ \tau_D=L^2/D_v & 8.60\times10^{-4}\,\mathrm s & 4.59\times10^{-4}\,\mathrm s\\ \tau_g,\ \tau_i,\ \tau_r & 9.54\times10^{-4},\ 7.87\times10^{-3},\ 1.43\times10^{-2}\,\mathrm s & 6.75\times10^{-4},\ 7.87\times10^{-3},\ 1.43\times10^{-2}\,\mathrm s\\ \tau_I=L/v_0 & 1.29\times10^{6}\,\mathrm s & 87\,\mathrm s\\ \varepsilon_\rho,\ \Lambda(\Delta T=1\,\mathrm K) & 6.7\times10^{-10},\ 1.0\times10^{-3} & 5.3\times10^{-6},\ 14.9\end{array}
$$

*Uses:* S3, S4, S8, S14. *Operation:* numerical evaluation at T = 193.15 K and 273.15 K, alpha_c = 1e-4 and 1. *Checked by:* `check_s15_scales` in `scratch/check.py`: 193.15 K: d_0 = 1.331e-09 m, D_v = 1.163e-05, rho_vs = 6.148e-07; alpha_c=1e-4: beta = 83.95 s/m, ell_k = 9.765e-04 m; alpha_c=1: beta = 8.395e-03, ell_k = 9.765e-08 m; L=100um: tau_D = 8.597e-04, tau_g = 9.539e-04, tau_i = 7.866e-03, tau_r = 1.433e-02, tau_I = 1.285e+06 s; eps_rho = 6.690e-10, Lambda = 1.012e-03. 273.15 K: d_0 = 9.408e-10, D_v = 2.178e-05, rho_vs = 4.848e-03; ell_k = 1.538e-03 (1e-4), 1.538e-07 m (1); tau_D = 4.591e-04, tau_g = 6.746e-04, tau_i = 7.866e-03, tau_r = 1.433e-02, tau_I = 87.04 s; eps_rho = 5.275e-06, Lambda = 14.94

## Result

$$
\begin{aligned}&\Omega_g:\ \partial_t\rho_v-\nabla\cdot[D_v(T_g)(\nabla\rho_v+\rho_v\nabla T_g/T_g)]=0,\quad \rho_a(T_g)c_a\partial_tT_g-\nabla\cdot(k_a\nabla T_g)=0;\quad \Omega_i:\ \rho_ic_i\partial_tT_i-\nabla\cdot(k_i\nabla T_i)=0;\quad \Omega_r:\ \rho_rc_r\partial_tT_r-\nabla\cdot(k_r\nabla T_r)=0;\\ &\Gamma_{iv}:\ \rho_v-\rho_{vs}(T)(1+d_0(T)\chi)-\rho_i\beta_{sub}(T)v_n=0,\ (\rho_i-\rho_v)v_n-D_v(T)(\nabla\rho_v+\rho_v\nabla T_g/T_g)\cdot\mathbf n=0,\ [\rho_iL_{sub}-(\rho_ic_i-\rho_a c_a)(T-T_0)]v_n-k_i\nabla T_i\cdot\mathbf n+k_a\nabla T_g\cdot\mathbf n=0,\ T_i-T_g=0,\ \chi-\nabla\cdot\mathbf n=0;\\ &\Gamma_{rv}:\ D_v(\nabla\rho_v+\rho_v\nabla T_g/T_g)\cdot\mathbf m=0,\ T_r-T_g=0,\ (k_r\nabla T_r-k_a\nabla T_g)\cdot\mathbf m=0;\quad \Gamma_{ri}:\ T_r-T_i=0,\ (k_r\nabla T_r-k_i\nabla T_i)\cdot\mathbf m=0;\quad \mathcal C:\ \gamma_{iv}\,\mathbf n\cdot\mathbf m-(\gamma_{rv}-\gamma_{ri})=0;\\ &\rho_{vs}(T)=\frac{m_w p_u}{k_BT}e^{b_0+b_1/T+b_3T}(T/T_u)^{b_2},\ D_v(T)=D_M\frac{p_M}{p}\Big(\frac{T}{T_M}\Big)^{\alpha_D},\ d_0=\frac{\gamma_{iv}m_w}{\rho_ik_BT},\ \beta_{sub}=\frac{\sqrt{2\pi m_w/(k_BT)}}{\alpha_c},\ \rho_a=\frac{pM_a}{N_Ak_BT}\end{aligned}
$$

Graded SymPy form:

```
(Derivative(rho_v(x, y, z, t), t) - Derivative(D_v(T_g(x, y, z, t))*(Derivative(rho_v(x, y, z, t), x) + rho_v(x, y, z, t)*Derivative(T_g(x, y, z, t), x)/T_g(x, y, z, t)), x) - Derivative(D_v(T_g(x, y, z, t))*(Derivative(rho_v(x, y, z, t), y) + rho_v(x, y, z, t)*Derivative(T_g(x, y, z, t), y)/T_g(x, y, z, t)), y) - Derivative(D_v(T_g(x, y, z, t))*(Derivative(rho_v(x, y, z, t), z) + rho_v(x, y, z, t)*Derivative(T_g(x, y, z, t), z)/T_g(x, y, z, t)), z), rho_a(T_g(x, y, z, t))*c_a*Derivative(T_g(x, y, z, t), t) - Derivative(k_a*Derivative(T_g(x, y, z, t), x), x) - Derivative(k_a*Derivative(T_g(x, y, z, t), y), y) - Derivative(k_a*Derivative(T_g(x, y, z, t), z), z), rho_i*c_i*Derivative(T_i(x, y, z, t), t) - Derivative(k_i*Derivative(T_i(x, y, z, t), x), x) - Derivative(k_i*Derivative(T_i(x, y, z, t), y), y) - Derivative(k_i*Derivative(T_i(x, y, z, t), z), z), rho_r*c_r*Derivative(T_r(x, y, z, t), t) - Derivative(k_r*Derivative(T_r(x, y, z, t), x), x) - Derivative(k_r*Derivative(T_r(x, y, z, t), y), y) - Derivative(k_r*Derivative(T_r(x, y, z, t), z), z), rho_v(x, y, z, t) - rho_vs(T_g(x, y, z, t))*(1 + d_0(T_g(x, y, z, t))*chi(x, y, z, t)) - rho_i*beta_sub(T_g(x, y, z, t))*v_n(x, y, z, t), (rho_i - rho_v(x, y, z, t))*v_n(x, y, z, t) - D_v(T_g(x, y, z, t))*((Derivative(rho_v(x, y, z, t), x) + rho_v(x, y, z, t)*Derivative(T_g(x, y, z, t), x)/T_g(x, y, z, t))*n_x(x, y, z, t) + (Derivative(rho_v(x, y, z, t), y) + rho_v(x, y, z, t)*Derivative(T_g(x, y, z, t), y)/T_g(x, y, z, t))*n_y(x, y, z, t) + (Derivative(rho_v(x, y, z, t), z) + rho_v(x, y, z, t)*Derivative(T_g(x, y, z, t), z)/T_g(x, y, z, t))*n_z(x, y, z, t)), (rho_i*L_sub - (rho_i*c_i - rho_a(T_g(x, y, z, t))*c_a)*(T_g(x, y, z, t) - T_0))*v_n(x, y, z, t) - k_i*(Derivative(T_i(x, y, z, t), x)*n_x(x, y, z, t) + Derivative(T_i(x, y, z, t), y)*n_y(x, y, z, t) + Derivative(T_i(x, y, z, t), z)*n_z(x, y, z, t)) + k_a*(Derivative(T_g(x, y, z, t), x)*n_x(x, y, z, t) + Derivative(T_g(x, y, z, t), y)*n_y(x, y, z, t) + Derivative(T_g(x, y, z, t), z)*n_z(x, y, z, t)), T_i(x, y, z, t) - T_g(x, y, z, t), chi(x, y, z, t) - (Derivative(n_x(x, y, z, t), x) + Derivative(n_y(x, y, z, t), y) + Derivative(n_z(x, y, z, t), z)), D_v(T_g(x, y, z, t))*((Derivative(rho_v(x, y, z, t), x) + rho_v(x, y, z, t)*Derivative(T_g(x, y, z, t), x)/T_g(x, y, z, t))*m_x(x, y, z, t) + (Derivative(rho_v(x, y, z, t), y) + rho_v(x, y, z, t)*Derivative(T_g(x, y, z, t), y)/T_g(x, y, z, t))*m_y(x, y, z, t) + (Derivative(rho_v(x, y, z, t), z) + rho_v(x, y, z, t)*Derivative(T_g(x, y, z, t), z)/T_g(x, y, z, t))*m_z(x, y, z, t)), T_r(x, y, z, t) - T_g(x, y, z, t), k_r*(Derivative(T_r(x, y, z, t), x)*m_x(x, y, z, t) + Derivative(T_r(x, y, z, t), y)*m_y(x, y, z, t) + Derivative(T_r(x, y, z, t), z)*m_z(x, y, z, t)) - k_a*(Derivative(T_g(x, y, z, t), x)*m_x(x, y, z, t) + Derivative(T_g(x, y, z, t), y)*m_y(x, y, z, t) + Derivative(T_g(x, y, z, t), z)*m_z(x, y, z, t)), T_r(x, y, z, t) - T_i(x, y, z, t), k_r*(Derivative(T_r(x, y, z, t), x)*m_x(x, y, z, t) + Derivative(T_r(x, y, z, t), y)*m_y(x, y, z, t) + Derivative(T_r(x, y, z, t), z)*m_z(x, y, z, t)) - k_i*(Derivative(T_i(x, y, z, t), x)*m_x(x, y, z, t) + Derivative(T_i(x, y, z, t), y)*m_y(x, y, z, t) + Derivative(T_i(x, y, z, t), z)*m_z(x, y, z, t)), gamma_iv*(n_x(x, y, z, t)*m_x(x, y, z, t) + n_y(x, y, z, t)*m_y(x, y, z, t) + n_z(x, y, z, t)*m_z(x, y, z, t)) - (gamma_rv - gamma_ri), rho_vs(T) - m_w*p_u*2.718281828459045**(b_0 + b_1/T + b_3*T)*(T/T_u)**b_2/(k_B*T), D_v(T) - D_M*(p_M/p)*(T/T_M)**alpha_D, d_0(T) - gamma_iv*m_w/(rho_i*k_B*T), beta_sub(T) - (2*3.141592653589793*m_w/(k_B*T))**(1/2)/alpha_c, rho_a(T) - p*M_a/(N_A*k_B*T))
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Stefan flow and displacement of air by moving ice (advection of vapor by a gas velocity) | The induced gas velocity is of order $x_v$ times the diffusive velocity, with $x_v=p_{ice}/p\le6.0\times10^{-3}$ at $0\,^\circ$C and $5\times10^{-7}$ at $-80\,^\circ$C (check_s3_rho_vs); the air swept by the interface carries sensible heat $s_a\approx7\times10^{-7}$ of the latent heat per kelvin. |
| Thermal diffusion (Soret effect) of vapor in air | Not quantified by any checked claim in the inputs; it is a second-order cross effect added to the $\rho_v\nabla T/T$ term that is kept. Raised as a question. |
| Enhancement of the vapor pressure of ice by 1 atm of air | Below 1% (0.1% to 0.4% in typical atmospheric profiles), claim murphy_2005_322a-c021. |
| Cubic or metastable ice below about 200 K | Eq. (7) is for hexagonal ice; cubic ice would have a vapor pressure 3% to 11% higher at 200 K (claims murphy_2005_322a-c019, -c041). This is a matter of which ice is present, not a small term; it is noted as a validity limit near $-80\,^\circ$C. |
| Sensible enthalpy of the vapor and its transport by diffusion; vapor heat capacity in the gas | Of order $\rho_v/\rho_a\le3.8\times10^{-3}$ at $0\,^\circ$C and $3.4\times10^{-7}$ at $-80\,^\circ$C (check_s15_scales), times a ratio of specific heats of order one. |
| Temperature dependence of the latent heat | Murphy-Koop $L_{ice}(T)$ (claim murphy_2005_322a-c013) gives $2.8307\times10^6$ to $2.8342\times10^6$ J/kg over the range, within $1.5\times10^{-3}$ of $L_{sub}$, and varies by $1.4\times10^{-4}$ per kelvin, so over the 1 K differences in a sample it is below $2\times10^{-4}$. |
| Nonlinear part of Gibbs-Thomson, $e^{d_0\chi}-(1+d_0\chi)$ | $(d_0\chi)^2/2\le(1.33\times10^{-9}\,\mathrm m/1\,\mu\mathrm m)^2/2\approx10^{-6}$ for ice radii above 1 micrometer; the brief prescribes the linear form. |
| Non-ideal behavior of the vapor in the conversion $\rho_{vs}=m_wp_{ice}/(k_BT)$ | The vapor partial pressure is at most 611 Pa; no checked claim gives the second virial coefficient, but at such low pressure the correction is far below the 0.1% thermodynamic uncertainty of $p_{ice}$ (claim murphy_2005_322a-c017). |
| Uncertainty and extrapolation of the diffusivity law below $-20\,^\circ$C | Absolute uncertainty $\pm7\%$ (claim massman_1998_f7c2-c020); with the theoretical exponent range 1.5-2.0 (claim -c004) $D_v$ at $-80\,^\circ$C changes by $+11\%$ to $-6\%$ (check_s4_D). Kept as the law; flagged as a question. |
| Radiation, gravity-driven convection, anisotropy of $\gamma_{iv}$ and $\alpha_c$, surface diffusion, vapor adsorption on grains, contact thermal resistance, elastic stress in ice | Not part of the physics of brief section 3; at micrometer pore sizes and 1 K differences buoyant convection and radiation are negligible against conduction. No checked claim quantifies them. |

## Questions

- {'to': 'foreman', 'text': 'Massman (1998) states its diffusivity law only for about -20 to 100 C (claims massman_1998_f7c2-c012, -c013); from -80 to -20 C I extrapolate it, with a spread of +11% to -6% at -80 C from the theoretical exponent range 1.5-2.0. Do we accept this, or should the reader look for low-temperature data on water vapor diffusivity in air (search terms: diffusion coefficient water vapor air low temperature, Chapman-Enskog water air)?'}
- {'to': 'foreman', 'text': "I used the mole-fraction form of Fick's law, flux = -D_v (grad rho_v + rho_v grad T / T). The extra term is 3 to 5% of the temperature-gradient-driven flux. The laboratory's reference code probably uses plain -D_v grad rho_v. Keep the full form, as here, or match the reference code for the no-grain comparison tests?"}
- {'to': 'foreman', 'text': 'The interface energy balance keeps the term (rho_i c_i - rho_a c_a)(T - T_0) v_n, so the energy E (with sensible heat referred to the run temperature T_0) is conserved exactly. It is 7e-4 of the latent term per kelvin. The later model step should define its energy variable with the same reference. Please confirm this choice.'}
- {'to': 'foreman', 'text': 'No checked claim gives the size of thermal diffusion (the Soret effect) for water vapor in air. I left it out. Should the reader find a source to bound it?'}

