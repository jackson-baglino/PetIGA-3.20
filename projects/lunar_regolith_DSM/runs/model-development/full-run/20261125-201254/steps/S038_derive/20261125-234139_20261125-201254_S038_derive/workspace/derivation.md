# 20261125-201254_S038_derive

Run `20261125-234139_20261125-201254_S038_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Retry of S037, which failed only because the symbol name 'Lambda' is reserved. Use no reserved or SymPy built-in names as bare symbols (Lambda, lambda, beta, gamma, zeta, pi, E, I, N, S, O, Q). Use descriptive names instead, e.g. lam_th or beta_sub. State the sharp-interface free-boundary problem the model must reproduce in the pore space, from brief sections 3.1 to 3.8 and parameters.json. Cover: vapor diffusion in pore air; heat conduction in ice, air and grains; the ice-vapor surface conditions (Hertz-Knudsen with Gibbs-Thomson, the mass balance with the density jump, the latent-heat balance); no vapor flux at grain surfaces; and Young's contact angle where ice meets a grain. Apply the recorded answers: keep the full mole-fraction form of Fick's law and state its extra term as a derived error (S037.Q2); keep the T_0-referenced interface energy term so energy is conserved exactly (S037.Q3). Choose and cite the law for saturation vapor density over ice (S021, S022 or S025) and the diffusivity law (S034), each with its validity range against -80 to 0 C. Then nondimensionalize. Evaluate the capillary length, the kinetic length (diffusivity times beta_sub), and the diffusion and thermal time scales at -80 C and 0 C, for alpha_c = 1e-4 and 1. Do not introduce the phase field yet.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\rho_v$ | water vapor mass density in the pore gas, field rho_v(x,y,z,t); defined in the gas only | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $T_g$ | temperature of the pore gas, field T_g(x,y,z,t) | $\mathrm{K}$ | 200 | introduced |
| $T_i$ | temperature in the ice, field T_i(x,y,z,t) | $\mathrm{K}$ | 200 | introduced |
| $T_r$ | temperature in the regolith grains, field T_r(x,y,z,t) | $\mathrm{K}$ | 200 | introduced |
| $v_n$ | normal velocity of the ice-gas interface, positive for growth (parameters.json interface_relations), v_n(x,y,z,t), defined on the ice-gas interface | $\mathrm{m\,s^{-1}}$ | 1e-09 | introduced |
| $\chi$ | curvature of the ice-gas interface, sum of principal curvatures, positive where ice is convex, chi(x,y,z,t) | $\mathrm{m^{-1}}$ | 1e+06 | introduced |
| $n_x$ | x component of the unit normal of the ice-gas interface pointing from ice into gas, n_x(x,y,z,t); n_y, n_z likewise | 1 | 0.5 | introduced |
| $n_y$ | y component of the ice-gas unit normal (ice to gas) | 1 | 0.5 | introduced |
| $n_z$ | z component of the ice-gas unit normal (ice to gas) | 1 | 0.5 | introduced |
| $m_x$ | x component of the unit normal of the grain surface pointing out of the grain into the pore, m_x(x,y,z,t); m_y, m_z likewise | 1 | 0.5 | introduced |
| $m_y$ | y component of the grain-surface unit normal (grain to pore) | 1 | 0.5 | introduced |
| $m_z$ | z component of the grain-surface unit normal (grain to pore) | 1 | 0.5 | introduced |
| $D_v(T)$ | binary diffusivity of water vapor in air, Massman 1998 Eq. (1) with alpha = 1.81 (claims massman_1998_f7c2-c001, -c004, -c006, -c020) | $\mathrm{m^{2}\,s^{-1}}$ | 1.2e-05 | introduced |
| $D_M$ | diffusivity of water vapor in air at 273.15 K and 1 atm, 0.2178 cm^2 s^-1 = 2.178e-5 m^2 s^-1 (claim massman_1998_f7c2-c001, -c020) | $\mathrm{m^{2}\,s^{-1}}$ | 2.18e-05 | introduced |
| $T_M$ | reference temperature of the Massman law, 273.15 K (claim massman_1998_f7c2-c003) | $\mathrm{K}$ | 273 | introduced |
| $p_M$ | reference pressure of the Massman law, 1 atm = 101325 Pa (claim massman_1998_f7c2-c003) | $\mathrm{Pa}$ | 1.01e+05 | introduced |
| $p_{gas}$ | pore gas pressure, parameters.json conditions.pressure | $\mathrm{Pa}$ | 1.01e+05 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density over flat hexagonal ice, rho_vs = m_w p_ice(T)/(k_B T) with p_ice from Murphy and Koop 2005 Eq. (7) (claim murphy_2005_322a-c001), valid T > 110 K | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $p_{ice}(T)$ | saturation vapor pressure over ice, Murphy and Koop 2005 Eq. (7) (claim murphy_2005_322a-c001) | $\mathrm{Pa}$ | 0.055 | introduced |
| $b_0$ | coefficient of Murphy-Koop Eq. (7), 9.550426 (claim murphy_2005_322a-c001) | 1 | 9.55 | introduced |
| $b_1$ | coefficient of Murphy-Koop Eq. (7), -5723.265 K (claim murphy_2005_322a-c001) | $\mathrm{K}$ | -5.72e+03 | introduced |
| $b_2$ | coefficient of Murphy-Koop Eq. (7), 3.53068, multiplying ln of T in kelvin (claim murphy_2005_322a-c001) | 1 | 3.53 | introduced |
| $b_3$ | coefficient of Murphy-Koop Eq. (7), -0.00728332 K^-1 (claim murphy_2005_322a-c001) | $\mathrm{K^{-1}}$ | -0.00728 | introduced |
| $p_{unit}$ | unit pressure 1 Pa that makes Murphy-Koop Eq. (7) dimensionally explicit | $\mathrm{Pa}$ | 1 | introduced |
| $T_{unit}$ | unit temperature 1 K inside the logarithm of Murphy-Koop Eq. (7) | $\mathrm{K}$ | 1 | introduced |
| $C_g$ | volumetric heat capacity of the pore air, rho_a(T_ref, p) c_a, held constant within a run | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.9e+03 | introduced |
| $T_{ref}$ | reference temperature of the energy density (the run temperature supplied by the solver) | $\mathrm{K}$ | 200 | introduced |
| $\rho_i$ | ice density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $c_i$ | specific heat of ice (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 1.96e+03 | introduced |
| $k_i$ | thermal conductivity of ice (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 2.29 | introduced |
| $k_a$ | thermal conductivity of pore air (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 0.02 | introduced |
| $c_a$ | specific heat of air at constant pressure (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 1.04e+03 | introduced |
| $M_a$ | molar mass of dry air (parameters.json) | $\mathrm{kg\,mol^{-1}}$ | 0.029 | introduced |
| $\rho_r$ | grain density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 2.9e+03 | introduced |
| $c_r$ | grain specific heat (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 840 | introduced |
| $k_r$ | grain thermal conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.7 | introduced |
| $L_{sub}$ | latent heat of sublimation (parameters.json) | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $\gamma_{iv}$ | ice-vapor surface energy (parameters.json) | $\mathrm{J\,m^{-2}}$ | 0.109 | introduced |
| $\gamma_{rv}$ | regolith-vapor surface energy (enters only through Young's law) | $\mathrm{J\,m^{-2}}$ | 0.1 | introduced |
| $\gamma_{ri}$ | regolith-ice surface energy (enters only through Young's law) | $\mathrm{J\,m^{-2}}$ | 0.1 | introduced |
| $\theta$ | Young contact angle measured through the ice (run condition, 20 to 160 degrees) | 1 | 1.57 | introduced |
| $m_w$ | mass of one water molecule (parameters.json) | $\mathrm{kg}$ | 2.99e-26 | introduced |
| $k_B$ | Boltzmann constant (parameters.json) | $\mathrm{J\,K^{-1}}$ | 1.38e-23 | introduced |
| $N_A$ | Avogadro constant (parameters.json) | $\mathrm{mol^{-1}}$ | 6.02e+23 | introduced |
| $\alpha_c$ | condensation coefficient (run condition, 1e-4 to 1) | 1 | 0.01 | introduced |
| $d_0(T)$ | capillary length gamma_iv m_w/(rho_i k_B T) | $\mathrm{m}$ | 1.3e-09 | introduced |
| $\beta_{sub}(T)$ | kinetic coefficient sqrt(2 pi m_w/(k_B T))/alpha_c | $\mathrm{s\,m^{-1}}$ | 0.84 | introduced |
| $\ell_k$ | kinetic length beta_sub D_v | $\mathrm{m}$ | 1e-05 | introduced |
| $\mathbf{j}_v$ | mass flux of water vapor in the gas (vector) | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $x_v$ | mole fraction of water vapor in the pore gas | 1 | 5e-07 | introduced |
| $c_n$ | total number density of the pore gas p/(k_B T) | $\mathrm{m^{-3}}$ | 3.8e+25 | introduced |
| $\rho_a$ | density of the pore air p M_a/(N_A k_B T) | $\mathrm{kg\,m^{-3}}$ | 1.8 | introduced |
| $e_g$ | energy density of the gas relative to ice at T_ref | $\mathrm{J\,m^{-3}}$ | 2e+03 | introduced |
| $\mathbf{F}_E$ | energy flux (vector) | $\mathrm{W\,m^{-2}}$ | 1 | introduced |
| $\mathcal{M}$ | total water mass of a closed sample (per unit area in 1D checks) | $\mathrm{kg}$ | 1e-12 | introduced |
| $\mathcal{E}$ | total thermal energy of a closed sample relative to ice at T_ref | $\mathrm{J}$ | 1e-09 | introduced |
| $s(t)$ | position of a planar ice-gas interface in the 1D conservation checks | $\mathrm{m}$ | 1e-05 | introduced |
| $\ell$ | length scale of the nondimensionalization (pore size; 10 um and 100 um evaluated) | $\mathrm{m}$ | 1e-05 | introduced |
| $D_r$ | diffusivity scale D_v(T_ref) | $\mathrm{m^{2}\,s^{-1}}$ | 1.2e-05 | introduced |
| $\rho_s$ | vapor density scale rho_vs(T_ref) | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $\Delta T$ | temperature-difference scale, 1 K (brief) | $\mathrm{K}$ | 1 | introduced |
| $\epsilon_T$ | Delta_T/T_ref | 1 | 0.005 | introduced |
| $u$ | dimensionless vapor density rho_v/rho_s | 1 | 1 | introduced |
| $\vartheta$ | dimensionless temperature (T - T_ref)/Delta_T | 1 | 0.5 | introduced |
| $\mathrm{St}$ | latent-heat group L_sub D_r rho_s/(k_i Delta_T) | 1 | 1e-05 | introduced |
| $\Pi_C$ | heat-capacity-jump group (rho_i c_i - C_g) D_r rho_s/(rho_i k_i) | 1 | 6e-12 | introduced |
| $\tau_D$ | vapor diffusion time ell^2/D_v | $\mathrm{s}$ | 9e-06 | introduced |
| $\tau_{th,k}$ | thermal diffusion time ell^2 rho_k c_k/k_k of phase k (ice, air, grain) | $\mathrm{s}$ | 8e-05 | introduced |
| $\tau_{ice}$ | diffusion-limited ice growth time ell^2 rho_i/(D_v rho_vs) | $\mathrm{s}$ | 1.3e+04 | introduced |
| $\tilde{\mathbf{x}}$ | dimensionless position x/ell | 1 | 1 | introduced |
| $\tilde t$ | dimensionless time t D_r/ell^2 | 1 | 1 | introduced |
| $\tilde v$ | dimensionless interface velocity v_n rho_i ell/(D_r rho_s) | 1 | 1 | introduced |
| $\tilde\chi$ | dimensionless curvature ell chi | 1 | 1 | introduced |
| $\tilde D$ | dimensionless diffusivity D_v/D_r | 1 | 1 | introduced |
| $\tilde{\mathbf{j}}$ | dimensionless vapor flux j_v ell/(D_r rho_s) | 1 | 1 | introduced |
| $u_s(\vartheta)$ | dimensionless saturation density rho_vs(T)/rho_s | 1 | 1 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at $p_{gas}=101325$ Pa, uniform in the pores; $T$ from $-80$ to $0\,^{\circ}$C with differences of order 1 K within a sample; $\alpha_c\in[10^{-4},1]$, $\theta\in[20^{\circ},160^{\circ}]$ (task.json, parameters.json).
- **A2.** A2: The pore air is at rest (no advection, no Stefan flow); vapor moves only by molecular diffusion (brief 3.4).
- **A3.** A3: Vapor and air are ideal gases, so $\rho_{vs}=m_wp_{ice}/(k_BT)$ and $\rho_a=p_{gas}M_a/(N_Ak_BT)$.
- **A4.** A4: The energy reference is ice at $T_{ref}$; $L_{sub}$, $c_i$, $c_a$, $c_r$ and the conductivities are constant; $C_g$ is evaluated at $T_{ref}$; the heat capacity of the vapor and the sensible heat it carries are not included.
- **A5.** A5: Temperature is continuous across every interface, and no surface energy is stored in the energy balance.

## Derivation

### S1. Vapor flux: full mole-fraction Fick law

Massman's diffusivity is defined for a flux driven by the mole-fraction gradient, so I write the vapor mass flux in that form and convert it to $\rho_v$ and $T_g$ at uniform $p_{gas}$. As the recorded answer S037.Q2 requires, I keep the full form, with $x_v=\rho_v k_B T_g/(m_w p_{gas})$ and $c_n=p_{gas}/(k_B T_g)$.

$$
\mathbf{j}_v=-m_w c_n D_v(T_g)\nabla x_v=-\frac{D_v(T_g)}{T_g}\nabla(\rho_vT_g)=-D_v\nabla\rho_v-D_v\rho_v\frac{\nabla T_g}{T_g}
$$

*Uses:* given, A1. *Operation:* substitute the ideal-gas $x_v$ and $c_n$ into $\mathbf{j}_v=-m_w c_n D_v\nabla x_v$ and expand the gradient of a product. *Checked by:* `check_s1` in `scratch/check.py`: S1: full mole-fraction flux = -(D/T) grad(rho_v T) = -D grad rho_v - D rho_v grad T/T: OK; x_v units dimensionless ; j units kilogram / meter ** 2 / second

### S2. Error of dropping the extra term

The extra term $-D_v\rho_v\nabla T_g/T_g$ is kept. To state the derived error, I compare it with the Fick term in a temperature gradient at saturation, where $\nabla\rho_v=(d\rho_{vs}/dT)\nabla T$. Dropping it would shift the thermally driven flux by 3.3% at $-80$ °C and 4.7% at 0 °C.

$$
\frac{|D_v\rho_v\nabla T_g/T_g|}{|D_v\nabla\rho_v|}=\frac{k_BT}{L_{sub}m_w-k_BT}=0.0325\ (193.15\,\mathrm{K}),\ 0.0466\ (273.15\,\mathrm{K})
$$

*Uses:* S1, S10. *Operation:* ratio of the two terms with $\nabla\rho_v=\rho_{vs}'\nabla T$, Clausius-Clapeyron for $d\ln\rho_{vs}/dT$, checked against Murphy-Koop. *Checked by:* `check_s2` in `scratch/check.py`: T=193.15: Clausius-Clapeyron ratio 0.0325; Murphy-Koop ratio 0.0325; T=273.15: Clausius-Clapeyron ratio 0.0466; Murphy-Koop ratio 0.0465

### S3. Vapor mass balance in the pore gas

Vapor moves only by diffusion in the gas (brief 3.4), so its density obeys a conservation law with the flux of S1. This is the bulk equation in the gas region.

$$
\partial_t\rho_v-\nabla\cdot\Big(\frac{D_v(T_g)}{T_g}\nabla(\rho_vT_g)\Big)=0
$$

*Uses:* S1. *Operation:* local mass balance $\partial_t\rho_v+\nabla\cdot\mathbf{j}_v=0$ with S1 substituted. *Checked by:* `check_s3` in `scratch/check.py`: S3: R1 printed; terms in kilogram / meter ** 3 / second

### S4. Energy balances in gas, ice and grain

I take ice at $T_{ref}$ as the zero of energy. The gas then holds $e_g=C_g(T_g-T_{ref})+L_{sub}\rho_v$, and its energy flux is $-k_a\nabla T_g+L_{sub}\mathbf{j}_v$. Ice and grain hold $\rho_kc_k(T_k-T_{ref})$. Subtracting $L_{sub}$ times S3 reduces the gas equation to $C_g\partial_tT_g=\nabla\cdot(k_a\nabla T_g)$.

$$
C_g\partial_tT_g+L_{sub}\partial_t\rho_v=\nabla\cdot(k_a\nabla T_g)-L_{sub}\nabla\cdot\mathbf{j}_v,\quad\rho_ic_i\partial_tT_i=\nabla\cdot(k_i\nabla T_i),\quad\rho_rc_r\partial_tT_r=\nabla\cdot(k_r\nabla T_r)
$$

*Uses:* S3, given. *Operation:* local energy balance $\partial_te+\nabla\cdot\mathbf{F}_E=0$ in each phase. *Checked by:* `check_s4` in `scratch/check.py`: S4: R2 - L*R1 = C_g T_t - div(k_a grad T): reduction OK; all terms in watt / meter ** 3

### S5. Gibbs-Thomson and Hertz-Knudsen at the ice surface

This is the brief's interface condition (3.1, 3.3), written with $d_0$ and $\beta_{sub}$ from parameters.json and evaluated at the local surface temperature (requirement 4.1).

$$
\rho_v=\rho_{vs}(T_g)\Big(1+\frac{\gamma_{iv}m_w}{\rho_ik_BT_g}\chi\Big)+\rho_i\frac{\sqrt{2\pi m_w/(k_BT_g)}}{\alpha_c}v_n
$$

*Uses:* given. *Operation:* substitute $d_0=\gamma_{iv}m_w/(\rho_ik_BT)$ and $\beta_{sub}=\sqrt{2\pi m_w/(k_BT)}/\alpha_c$ into the generalized Gibbs-Thomson condition. *Checked by:* `check_s5` in `scratch/check.py`: S5: d_0 = 1.33e-09 meter ; beta_sub(alpha=1) = 0.008395 second / meter ; all GT/HK terms in kg/m^3

### S6. Mass balance with the density jump

Water mass is conserved across the moving ice surface: ice of density $\rho_i$ turns into vapor of density $\rho_v$, and the diffusive flux carries the difference away. A 1D Leibniz check shows the total water mass of a closed sample is then constant.

$$
(\rho_i-\rho_v)v_n+\mathbf{j}_v\cdot\mathbf{n}=0\ \Rightarrow\ \frac{d\mathcal{M}}{dt}=0
$$

*Uses:* S3. *Operation:* Rankine-Hugoniot jump of the water mass balance across a surface moving at $v_n$ along $\mathbf{n}$ (ice to gas). *Checked by:* `check_s6` in `scratch/check.py`: S6: dM/dt = 0 (water mass conserved with (rho_i - rho_v) v_n + j.n = 0)

### S7. Latent-heat balance with the $T_{ref}$ term

The energy jump across the moving surface, combined with S6, gives the Stefan condition plus the heat-capacity-jump term $(\rho_ic_i-C_g)(T-T_{ref})v_n$. As S037.Q3 requires, I keep that term, so total energy is conserved exactly. The 1D Leibniz check gives $d\mathcal{E}/dt=-R_7$ identically. Temperature is continuous across the surface.

$$
\rho_iL_{sub}v_n=k_i\partial_nT_i-k_a\partial_nT_g+(\rho_ic_i-C_g)(T_i-T_{ref})v_n,\qquad T_i=T_g
$$

*Uses:* S4, S6. *Operation:* Rankine-Hugoniot jump $[e]v_n=[\mathbf{F}_E\cdot\mathbf{n}]$, then substitution of S6. *Checked by:* `check_s7` in `scratch/check.py`: S7: dE/dt = -(R7) exactly; dE/dt = 0 when R7 = 0: True; terms in watt / meter ** 2

### S8. Curvature from the normal

The brief's curvature is positive where ice is convex. With $\mathbf{n}$ pointing out of the ice, $\nabla\cdot\mathbf{n}$ gives $2/R$ for an ice sphere and $1/R$ for a disk, so it has the brief's sign and size.

$$
\chi=\nabla\cdot\mathbf{n}
$$

*Uses:* given. *Operation:* divergence of the outward unit normal. *Checked by:* `check_s8` in `scratch/check.py`: S8: div n on sphere of radius R = 2/R; 2D disk: div n = 1/sqrt(x**2 + y**2) (=1/R)

### S9. Grain surfaces and Young's law

Grains are impermeable to vapor, so there is no vapor flux through a grain-gas surface. Temperature and heat flux are continuous across grain-gas and grain-ice surfaces. At the contact line, Young's law fixes $\mathbf{n}\cdot\mathbf{m}=\cos\theta$, which the spherical-cap check confirms for $\theta$ measured through the ice. There is no gas layer, because the grain-ice surface is a direct contact.

$$
\mathbf{j}_v\cdot\mathbf{m}=0,\ T_r=T_g,\ k_r\partial_mT_r=k_a\partial_mT_g\ (\Gamma_{rg});\ T_r=T_i,\ k_r\partial_mT_r=k_i\partial_mT_i\ (\Gamma_{ri});\ \gamma_{iv}\mathbf{n}\cdot\mathbf{m}=\gamma_{rv}-\gamma_{ri}
$$

*Uses:* given. *Operation:* interface conditions on $\Gamma_{rg}$ and $\Gamma_{ri}$; Young's law written with the normals. *Checked by:* `check_s9` in `scratch/check.py`: S9: n.m = -h/R = cos(theta) = -h/R; Young terms in joule / meter ** 2

### S10. Saturation law (Murphy and Koop 2005) and diffusivity law (Massman 1998)

I choose Murphy-Koop Eq. (7) (S021), which is stated for $T>110$ K and fitted from 111 K to the triple point, so it covers 193.15 to 273.15 K. It reproduces the paper's Table C1 check values. With the ideal gas law it gives $\rho_{vs}$. For diffusivity I use Massman Eq. (1) with exponent 1.81 and $D_M=0.2178$ cm$^2$ s$^{-1}$. Massman analysed only about $-20$ to 100 °C, so its use from $-80$ to $-20$ °C is an extrapolation.

$$
\rho_{vs}(T)=\frac{m_wp_{unit}}{k_BT}\exp\Big(b_0+\frac{b_1}{T}+b_2\ln\frac{T}{T_{unit}}+b_3T\Big),\quad D_v(T)=D_M\frac{p_M}{p_{gas}}\Big(\frac{T}{T_M}\Big)^{1.81},\quad C_g=\frac{p_{gas}M_ac_a}{N_Ak_BT_{ref}}
$$

*Uses:* given, A1. *Operation:* evaluate the cited laws. *Checked by:* `check_s10` in `scratch/check.py`: p_ice(210)=0.702023 Pa (Table C1 0.70202); p_ice(240)=27.2724 (27.272); p_ice(273.15)=611.154 (611.154); T=193.15: rho_vs=6.148e-07 kg/m3, D_v=1.163e-05 m2/s; T=273.15: rho_vs=0.004848 kg/m3, D_v=2.178e-05 m2/s

### S11. Collected free-boundary problem

This collects S3, S4, S5, S6, S7, S8, S9 and S10 into one set of residuals $R_1$ to $R_{17}$, which is the result. I parsed the hand-written result string and compared it with the symbolic build. They agree, except for a $4\times10^{-17}$ float rounding of $2\pi$ in $R_5$.

$$
(R_1,\dots,R_{17})=0
$$

*Uses:* S3, S4, S5, S6, S7, S8, S9, S10. *Operation:* collect the equations. *Checked by:* `check_result` in `scratch/check.py`: R1..R17: hand string minus symbolic zero; R5 numeric 4.0e-17 (float 2*pi)

### S12. Nondimensional bulk equations

I scale with $\tilde{\mathbf{x}}=\mathbf{x}/\ell$, $\tilde t=tD_r/\ell^2$, $u=\rho_v/\rho_s$, $\vartheta=(T-T_{ref})/\Delta T$ and $\tilde D=D_v/D_r$, where $D_r=D_v(T_{ref})$ and $\rho_s=\rho_{vs}(T_{ref})$. The vapor equation then has a single group, $\epsilon_T=\Delta T/T_{ref}$. Each heat equation gets the ratio $\tau_{th,k}/\tau_D$ in front of its time derivative.

$$
\partial_{\tilde t}u=\tilde\nabla\cdot\Big[\frac{\tilde D}{1+\epsilon_T\vartheta}\tilde\nabla\big(u(1+\epsilon_T\vartheta)\big)\Big],\quad\frac{\tau_{th,k}}{\tau_D}\partial_{\tilde t}\vartheta_k=\tilde\nabla\cdot\Big(\frac{k_k}{k_k}\tilde\nabla\vartheta_k\Big)
$$

*Uses:* S3, S4. *Operation:* change of variables. *Checked by:* `check_s11` in `scratch/check.py`: S11: scaled R1 minus nondimensional form = 0

### S13. Nondimensional interface conditions

With $\tilde v=v_n\rho_i\ell/(D_r\rho_s)$, $\tilde\chi=\ell\chi$ and $\tilde{\mathbf{j}}=\mathbf{j}_v\ell/(D_r\rho_s)$, the interface groups are $d_0/\ell$, $\ell_k/\ell$ with $\ell_k=\beta_{sub}D_r$, $\rho_s/\rho_i$, $\mathrm{St}$, $k_a/k_i$ and $\Pi_C$.

$$
u=u_s(\vartheta)\Big(1+\frac{d_0}{\ell}\tilde\chi\Big)+\frac{\ell_k}{\ell}\tilde v,\ \Big(1-\frac{\rho_s}{\rho_i}u\Big)\tilde v+\tilde{\mathbf{j}}\cdot\mathbf{n}=0,\ \mathrm{St}\,\tilde v=\partial_{\tilde n}\vartheta_i-\frac{k_a}{k_i}\partial_{\tilde n}\vartheta_g+\Pi_C\vartheta\tilde v
$$

*Uses:* S5, S6, S7. *Operation:* change of variables. *Checked by:* `check_s12` in `scratch/check.py`: S12: GT/HK, mass-jump and energy-jump scalings verified

### S14. Capillary and kinetic lengths at -80 C and 0 C

I evaluate $d_0$ and $\ell_k=\beta_{sub}D_v$ from S5 and S10 at both ends of the temperature range and both ends of the $\alpha_c$ range. At $\alpha_c=10^{-4}$, $\ell_k$ is 1 to 1.5 mm, far larger than a sample, so the surface kinetics limit growth. At $\alpha_c=1$, $\ell_k$ is about 0.1 to 0.15 µm.

$$
d_0=1.331\,\mathrm{nm}\,(193\,\mathrm{K}),\ 0.941\,\mathrm{nm}\,(273\,\mathrm{K});\ \ell_k=9.77\times10^{-8},\,9.77\times10^{-4}\,\mathrm{m}\,(193\,\mathrm{K};\ \alpha_c=1,10^{-4}),\ 1.54\times10^{-7},\,1.54\times10^{-3}\,\mathrm{m}\,(273\,\mathrm{K})
$$

*Uses:* S5, S10. *Operation:* numerical evaluation. *Checked by:* `check_s13` in `scratch/check.py`: T=193.15: d_0=1.331e-09 m; beta_sub=83.95/0.008395 s/m; ell_k=9.765e-4/9.765e-8 m. T=273.15: d_0=9.408e-10 m; beta_sub=70.6/0.00706 s/m; ell_k=1.538e-3/1.538e-7 m

### S15. Diffusion and thermal time scales

I evaluate $\tau_D=\ell^2/D_v$, $\tau_{th,k}=\ell^2\rho_kc_k/k_k$ and the growth time $\tau_{ice}=\ell^2\rho_i/(D_v\rho_{vs})$ at $\ell=10$ µm (all scale as $\ell^2$). Diffusion and heat conduction relax in microseconds to a fraction of a millisecond, while ice evolves over 1 s to hours. So the vapor and heat fields are quasi-steady relative to the ice shape. The time scales are independent of $\alpha_c$.

$$
\ell=10\,\mu\mathrm{m}:\ \tau_D=8.6\,\mu\mathrm{s}\,(193\,\mathrm{K}),\,4.6\,\mu\mathrm{s}\,(273\,\mathrm{K});\ \tau_{th,i}=79\,\mu\mathrm{s},\ \tau_{th,r}=143\,\mu\mathrm{s},\ \tau_{th,a}=9.5,\,6.8\,\mu\mathrm{s};\ \tau_{ice}=1.3\times10^4\,\mathrm{s},\,0.87\,\mathrm{s}
$$

*Uses:* S10, S12. *Operation:* numerical evaluation. *Checked by:* `check_s13` in `scratch/check.py`: ell=1e-5: tau_D=8.6e-06/4.59e-06 s; tau_th ice 7.87e-05, grain 1.43e-04, air 9.54e-06/6.75e-06 s; tau_ice 1.29e4/0.87 s; St=8.84e-06/0.13; rho_vs/rho_i=6.69e-10/5.28e-06

## Result

$$
\begin{aligned}&\text{gas: }\partial_t\rho_v+\nabla\cdot\mathbf{j}_v=0,\ \mathbf{j}_v=-\tfrac{D_v(T_g)}{T_g}\nabla(\rho_vT_g);\quad C_g\partial_tT_g+L_{sub}\partial_t\rho_v=\nabla\cdot(k_a\nabla T_g)-L_{sub}\nabla\cdot\mathbf{j}_v\\&\text{ice: }\rho_ic_i\partial_tT_i=\nabla\cdot(k_i\nabla T_i);\quad\text{grain: }\rho_rc_r\partial_tT_r=\nabla\cdot(k_r\nabla T_r)\\&\Gamma_{iv}:\ \rho_v=\rho_{vs}(T_g)\Big(1+\tfrac{\gamma_{iv}m_w}{\rho_ik_BT_g}\chi\Big)+\rho_i\tfrac{\sqrt{2\pi m_w/(k_BT_g)}}{\alpha_c}v_n,\ (\rho_i-\rho_v)v_n+\mathbf{j}_v\cdot\mathbf{n}=0,\\&\qquad\rho_iL_{sub}v_n=k_i\partial_nT_i-k_a\partial_nT_g+(\rho_ic_i-C_g)(T_i-T_{ref})v_n,\ T_i=T_g,\ \chi=\nabla\cdot\mathbf{n}\\&\Gamma_{rg}:\ \mathbf{j}_v\cdot\mathbf{m}=0,\ T_r=T_g,\ k_r\partial_mT_r=k_a\partial_mT_g;\quad\Gamma_{ri}:\ T_r=T_i,\ k_r\partial_mT_r=k_i\partial_mT_i\\&\text{contact line: }\gamma_{iv}\,\mathbf{n}\cdot\mathbf{m}=\gamma_{rv}-\gamma_{ri};\quad D_v(T)=D_M\tfrac{p_M}{p_{gas}}\Big(\tfrac{T}{T_M}\Big)^{1.81};\quad C_g=\tfrac{p_{gas}M_ac_a}{N_Ak_BT_{ref}}\end{aligned}
$$

Graded SymPy form:

```
(Derivative(rho_v(x, y, z, t), t) + Derivative((-D_v(T_g(x, y, z, t))/T_g(x, y, z, t)*Derivative(rho_v(x, y, z, t)*T_g(x, y, z, t), x)), x) + Derivative((-D_v(T_g(x, y, z, t))/T_g(x, y, z, t)*Derivative(rho_v(x, y, z, t)*T_g(x, y, z, t), y)), y) + Derivative((-D_v(T_g(x, y, z, t))/T_g(x, y, z, t)*Derivative(rho_v(x, y, z, t)*T_g(x, y, z, t), z)), z), C_g*Derivative(T_g(x, y, z, t), t) + L_sub*Derivative(rho_v(x, y, z, t), t) - (Derivative(k_a*Derivative(T_g(x, y, z, t), x), x) + Derivative(k_a*Derivative(T_g(x, y, z, t), y), y) + Derivative(k_a*Derivative(T_g(x, y, z, t), z), z)) + L_sub*(Derivative((-D_v(T_g(x, y, z, t))/T_g(x, y, z, t)*Derivative(rho_v(x, y, z, t)*T_g(x, y, z, t), x)), x) + Derivative((-D_v(T_g(x, y, z, t))/T_g(x, y, z, t)*Derivative(rho_v(x, y, z, t)*T_g(x, y, z, t), y)), y) + Derivative((-D_v(T_g(x, y, z, t))/T_g(x, y, z, t)*Derivative(rho_v(x, y, z, t)*T_g(x, y, z, t), z)), z)), rho_i*c_i*Derivative(T_i(x, y, z, t), t) - (Derivative(k_i*Derivative(T_i(x, y, z, t), x), x) + Derivative(k_i*Derivative(T_i(x, y, z, t), y), y) + Derivative(k_i*Derivative(T_i(x, y, z, t), z), z)), rho_r*c_r*Derivative(T_r(x, y, z, t), t) - (Derivative(k_r*Derivative(T_r(x, y, z, t), x), x) + Derivative(k_r*Derivative(T_r(x, y, z, t), y), y) + Derivative(k_r*Derivative(T_r(x, y, z, t), z), z)), rho_v(x, y, z, t) - rho_vs(T_g(x, y, z, t))*(1 + gamma_iv*m_w/(rho_i*k_B*T_g(x, y, z, t))*chi(x, y, z, t)) - rho_i*(6.283185307179586*m_w/(k_B*T_g(x, y, z, t)))**0.5/alpha_c*v_n(x, y, z, t), (rho_i - rho_v(x, y, z, t))*v_n(x, y, z, t) + n_x(x, y, z, t)*(-D_v(T_g(x, y, z, t))/T_g(x, y, z, t)*Derivative(rho_v(x, y, z, t)*T_g(x, y, z, t), x)) + n_y(x, y, z, t)*(-D_v(T_g(x, y, z, t))/T_g(x, y, z, t)*Derivative(rho_v(x, y, z, t)*T_g(x, y, z, t), y)) + n_z(x, y, z, t)*(-D_v(T_g(x, y, z, t))/T_g(x, y, z, t)*Derivative(rho_v(x, y, z, t)*T_g(x, y, z, t), z)), rho_i*L_sub*v_n(x, y, z, t) - (k_i*(n_x(x, y, z, t)*Derivative(T_i(x, y, z, t), x) + n_y(x, y, z, t)*Derivative(T_i(x, y, z, t), y) + n_z(x, y, z, t)*Derivative(T_i(x, y, z, t), z)) - k_a*(n_x(x, y, z, t)*Derivative(T_g(x, y, z, t), x) + n_y(x, y, z, t)*Derivative(T_g(x, y, z, t), y) + n_z(x, y, z, t)*Derivative(T_g(x, y, z, t), z))) - (rho_i*c_i - C_g)*(T_i(x, y, z, t) - T_ref)*v_n(x, y, z, t), T_i(x, y, z, t) - T_g(x, y, z, t), chi(x, y, z, t) - (Derivative(n_x(x, y, z, t), x) + Derivative(n_y(x, y, z, t), y) + Derivative(n_z(x, y, z, t), z)), m_x(x, y, z, t)*(-D_v(T_g(x, y, z, t))/T_g(x, y, z, t)*Derivative(rho_v(x, y, z, t)*T_g(x, y, z, t), x)) + m_y(x, y, z, t)*(-D_v(T_g(x, y, z, t))/T_g(x, y, z, t)*Derivative(rho_v(x, y, z, t)*T_g(x, y, z, t), y)) + m_z(x, y, z, t)*(-D_v(T_g(x, y, z, t))/T_g(x, y, z, t)*Derivative(rho_v(x, y, z, t)*T_g(x, y, z, t), z)), T_r(x, y, z, t) - T_g(x, y, z, t), k_r*(m_x(x, y, z, t)*Derivative(T_r(x, y, z, t), x) + m_y(x, y, z, t)*Derivative(T_r(x, y, z, t), y) + m_z(x, y, z, t)*Derivative(T_r(x, y, z, t), z)) - k_a*(m_x(x, y, z, t)*Derivative(T_g(x, y, z, t), x) + m_y(x, y, z, t)*Derivative(T_g(x, y, z, t), y) + m_z(x, y, z, t)*Derivative(T_g(x, y, z, t), z)), T_r(x, y, z, t) - T_i(x, y, z, t), k_r*(m_x(x, y, z, t)*Derivative(T_r(x, y, z, t), x) + m_y(x, y, z, t)*Derivative(T_r(x, y, z, t), y) + m_z(x, y, z, t)*Derivative(T_r(x, y, z, t), z)) - k_i*(m_x(x, y, z, t)*Derivative(T_i(x, y, z, t), x) + m_y(x, y, z, t)*Derivative(T_i(x, y, z, t), y) + m_z(x, y, z, t)*Derivative(T_i(x, y, z, t), z)), gamma_iv*(n_x(x, y, z, t)*m_x(x, y, z, t) + n_y(x, y, z, t)*m_y(x, y, z, t) + n_z(x, y, z, t)*m_z(x, y, z, t)) - (gamma_rv - gamma_ri), D_v(T_g(x, y, z, t)) - D_M*(p_M/p_gas)*(T_g(x, y, z, t)/T_M)**1.81, C_g - p_gas*M_a*c_a/(N_A*k_B*T_ref))
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Stefan flow (factor $1/(1-x_v)$ on the vapor flux) | $x_v=p_{ice}/p_{gas}$ is $5.4\times10^{-7}$ at $-80$ °C and $6.0\times10^{-3}$ at 0 °C, so the relative correction is at most 0.6%. Including it would also need a model for the air flow (A2). |
| Enhancement of the saturation vapor pressure by air at 1 atm | Murphy and Koop (claim murphy_2005_322a-c021) give less than 1% (about 0.1 to 0.4%). |
| Cubic or metastable ice near $-80$ °C | Its vapor pressure is estimated at 3 to 11% above hexagonal ice at 200 K (claim murphy_2005_322a-c019). Murphy-Koop Eq. (7) covers hexagonal ice only. This is a scope choice, not a small term. |
| Temperature dependence of $L_{sub}$ | Murphy-Koop Eq. (5) gives 50997 J/mol at 193 K and 51059 J/mol at 273 K, a 0.12% change. The parameters.json value is 0.15% below the 273 K value. |
| Temperature dependence of the air density inside $C_g$ | Over $\Delta T\le1$ K, $\rho_a$ varies by $\Delta T/T\le5\times10^{-3}$. Keeping $C_g$ constant keeps the energy conservation of S7 exact. |
| Heat capacity and sensible enthalpy of the vapor | $\rho_v\le4.8\times10^{-3}$ kg m$^{-3}$ against $\rho_a\approx1.3$ to 1.8 kg m$^{-3}$. If the vapor specific heat is comparable to $c_a$ (it is not in parameters.json), this is at most about 0.4% of $C_g$, and $C_g$ is itself $10^{-3}$ of the ice heat capacity. |
| Linearization of Gibbs-Thomson ($\exp(d_0\chi)\to1+d_0\chi$) | The error is $(d_0\chi)^2/2$: $3.5\times10^{-4}$ at a 0.1 µm sphere radius at $-80$ °C, and smaller for larger ice. The form is prescribed by the brief. |
| Surface energy in the energy balance ($\gamma_{iv}\chi v_n$) | Relative to $\rho_iL_{sub}v_n$ it is $\gamma_{iv}\chi/(\rho_iL_{sub})\approx8\times10^{-4}$ at $\chi=2\times10^7$ m$^{-1}$. |
| Soret and Dufour cross effects and pressure gradients | No cited coefficient is available. The pressure is uniform by A1, so the $\nabla p$ term of the mole-fraction law vanishes. |
| Extrapolation of the Massman law below $-20$ °C | This is kept, not neglected, but its uncertainty is not small. The fit holds within ±7% from about $-20$ to 100 °C. Changing the exponent from 1.81 to the two-parameter 1.7768 changes $D_v(193\,\mathrm{K})$ by 1.1%, and to 1.75 by 2%. |

## Questions

- {'to': 'foreman', 'text': 'Massman (1998) analysed water-vapor diffusivity only from about -20 to 100 C (claims massman_1998_f7c2-c012, -c014). I use its law from -80 to -20 C by extrapolation, with about ±7% plus 1-2% from the exponent. Is that acceptable, or should a low-temperature diffusivity source be requested?'}
- {'to': 'foreman', 'text': 'Murphy-Koop Eq. (7) is for hexagonal ice. Near -80 C, vapor-deposited ice may be cubic, with a vapor pressure 3-11% higher (claim murphy_2005_322a-c019). I assume hexagonal ice throughout. Please confirm.'}
- {'to': 'foreman', 'text': 'The result_expr grammar has no exp, so rho_vs(T) is a declared function. Its Murphy-Koop law is given in step S10 for the model file. Is that acceptable?'}

