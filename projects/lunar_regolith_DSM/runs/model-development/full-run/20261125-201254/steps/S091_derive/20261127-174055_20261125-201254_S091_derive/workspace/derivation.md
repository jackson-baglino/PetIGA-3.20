# 20261125-201254_S091_derive

Run `20261127-174055_20261125-201254_S091_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Retry of S090 with one change: you may use the functions exp, log, sqrt, tanh, sin, cos, Max, Min, Abs and the constant pi (named here in the work order). Declare every other name you use. Do not use a bare 'e' or any reserved name. (A) From S087's m_t, C_v_t, e_t and weight w, derive the exact time derivatives dm_dt, dC_dt, de_dt and w_dt. Write them in terms of the fields and their time derivatives. Use the chain-rule form and keep H_g (closes S090.Q1). State where the a_g clamp is inactive (phi in [0,1], rho_v >= 0). Confirm that water mass and thermal energy, latent heat included, are conserved exactly (req. 4.3). kappa_gmax carries units of 1/length, taken from the 2.5 um grain radius (S049). (B) Closes S089.Q1: confirm or correct c_ang, ell_thin and ell_leak against S048 and S049, with values. Closes S089.Q2: restate the defining quadratures of G_g (S042) and m_ra (S043) and their error bounds. If one cannot be reproduced, say so and do not guess. Closes S089.Q3: write C_g as a derived quantity of the run temperature, using the pressure and the molar mass of air from parameters.json. Closes S090.Q2: keep the closed forms with exp, log and pi. Do not change any bound, mesh rule or law. Keep result_expr under 6000 characters.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\phi$ | field phi(x,y,z,t): ice phase field, 1 in ice, 0 in gas, stated 0 inside grains (S078/S087) | 1 | 0.5 | introduced |
| $\rho_v$ | field rho_v(x,y,z,t): vapor density per unit gas volume (S078) | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $T$ | field T(x,y,z,t): temperature | $\mathrm{K}$ | 200 | introduced |
| $\psi_s$ | field psi_s(x,y,z,t): smoothed pore indicator, solution of psi_s - div(ell_s^2 grad psi_s) = pore_mask (S049 S7) | 1 | 1 | introduced |
| $S_m'$ | function dS_sh(x,y,z,t): derivative dS_m/dpsi_s of the sharpening (S087 S9) | 1 | 1 | introduced |
| $w$ | function w_wt(x,y,z,t): storage weight delta_w + (1-delta_w) S_m(psi_s) (S087) | 1 | 1 | introduced |
| $a_g$ | function a_g(x,y,z,t): gas factor delta_a + (1-delta_a) Min(Max(1-phi,0),1) (S071/S087) | 1 | 0.5 | introduced |
| $C$ | function C_v(x,y,z,t): volumetric heat capacity c_i rho_i w phi + C_g w (1-phi) + c_r rho_r (1-w) (S087) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1e+06 | introduced |
| $\dot w$ | function w_dt(x,y,z,t): time derivative of the storage weight w | $\mathrm{s^{-1}}$ | 0 | introduced |
| $H_g$ | function H_g(x,y,z,t): derivative of the clamp Min(Max(u,0),1) at u = 1-phi; 1 for 0<phi<1, 0 for phi<0 or phi>1 (kink at phi = 0, 1) | 1 | 1 | introduced |
| $\dot m$ | function dm_dt(x,y,z,t): time derivative of the stored water mass m_t = w(rho_i phi + a_g rho_v) | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 0.001 | introduced |
| $\dot C_t$ | function dC_dt(x,y,z,t): time derivative of the sensible heat C_v_t = C (T - T_0) | $\mathrm{W\,m^{-3}}$ | 1e+03 | introduced |
| $\dot e$ | function de_dt(x,y,z,t): time derivative of the stored energy e_t = C (T-T_0) + L_sub w a_g rho_v | $\mathrm{W\,m^{-3}}$ | 1e+03 | introduced |
| $\rho_i$ | ice density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $c_i$ | ice specific heat (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 1.96e+03 | introduced |
| $C_g$ | volumetric heat capacity of the pore air at the run temperature T_0, rho_a(T_0) c_a | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.84e+03 | introduced |
| $c_r$ | grain specific heat (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 840 | introduced |
| $\rho_r$ | grain density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 2.9e+03 | introduced |
| $L_{sub}$ | latent heat of sublimation (parameters.json) | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $T_0$ | run temperature and energy reference (S050) | $\mathrm{K}$ | 200 | introduced |
| $\delta_w$ | storage-weight floor (S087) | 1 | 1e-06 | introduced |
| $\delta_a$ | gas-factor floor (S087) | 1 | 1e-05 | introduced |
| $\kappa_{g,max}$ | largest grain-surface curvature, 1/R_gmin (S049 A5) | $\mathrm{m^{-1}}$ | 4e+05 | introduced |
| $R_{g,min}$ | smallest grain radius, 2.5 um: half of the smallest grain size of the brief (S049 A5) | $\mathrm{m}$ | 2.5e-06 | introduced |
| $p$ | pore gas pressure, 101325 Pa (parameters.json conditions.pressure) | $\mathrm{Pa}$ | 1.01e+05 | introduced |
| $M_a$ | molar mass of dry air (parameters.json) | $\mathrm{kg\,mol^{-1}}$ | 0.029 | introduced |
| $c_a$ | specific heat of air at constant pressure (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 1.04e+03 | introduced |
| $k_B$ | Boltzmann constant (parameters.json) | $\mathrm{J\,K^{-1}}$ | 1.38e-23 | introduced |
| $N_A$ | Avogadro constant (parameters.json) | $\mathrm{mol^{-1}}$ | 6.02e+23 | introduced |
| $s$ | conductivity ratio k_i/k_a = 114.5 (S042) | 1 | 114 | introduced |
| $k_i$ | ice conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 2.29 | introduced |
| $k_a$ | air conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 0.02 | introduced |
| $k_r$ | grain conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.7 | introduced |
| $G_g$ | gas-gradient coefficient of the Gibbs-Thomson temperature offset (S042 S11), 3.36120802 | 1 | 3.36 | introduced |
| $m_{ra}$ | grain-air interface-resistance coefficient -k_a M_ra (S043 S13), 3.75318304 | 1 | 3.75 | introduced |
| $\hat F$ | foot coefficient ln2/sqrt2 = 0.4901291 in the S047/S048 foot bound (S041 extrapolation integral) | 1 | 0.49 | introduced |
| $c_{ex}$ | angle-error coefficient of S048 S7: \|ell_ex\| <= c_ex a^2 xi_g, small-a limit, 0.2235171 | 1 | 0.224 | introduced |
| $w_\psi$ | 0.015-0.985 width of the flat-wall psi profile in units of xi_g, 2 ln(100/3) = 7.0131 (S048 S2) | 1 | 7.01 | introduced |
| $\delta_{cos}$ | Yu cos-theta error, about 1% of (cos - cos_B)/2, i.e. 0.02 (claim yu_chen_thornton_2012-c122, via S048 S8) | 1 | 0.02 | introduced |
| $r_Y$ | Yu ratio of domain-interface thickness to box length, 16.74/69.8 (claim yu_chen_thornton_2012-c126, via S048 S8) | 1 | 0.24 | introduced |
| $C_Y$ | Yu-trend angle-error coefficient (S048 S8), 0.584845 | 1 | 0.585 | introduced |
| $B_m$ | integral of sech^m over the real line at m = m_sh = 4.0825: sqrt(pi) Gamma(m/2)/Gamma((m+1)/2) = 1.3181756 | 1 | 1.32 | introduced |
| $x_{leak}$ | root of the S049 S9 leak law at m = m_sh, 15.614 | 1 | 15.6 | introduced |
| $m$ | sharpening exponent ell_s/xi_g = 4.0825 (S087) | 1 | 4.08 | introduced |
| $\epsilon_{leak}$ | allowed leak conductance ratio, 0.01 (S048 A5) | 1 | 0.01 | introduced |
| $b_{lk}$ | thinnest grain whose leak stays below eps_leak, x_leak xi_g = 2.342 um | $\mathrm{m}$ | 2.34e-06 | introduced |
| $\xi_g$ | width of the sharpened wall indicator, = h = 0.15 um (S087) | $\mathrm{m}$ | 1.5e-07 | introduced |
| $b_{th}$ | thinnest grain or pore whose walls shift by at most delta_g at the chosen ell_s, 1.398 um (S049 S8) | $\mathrm{m}$ | 1.4e-06 | introduced |
| $\ell_s$ | smoothing length of psi_s, sqrt(2 delta_g/kappa_gmax) = 0.6124 um (S087) | $\mathrm{m}$ | 6.12e-07 | introduced |
| $\delta_g$ | allowed wall shift from smoothing, h/2 (S049 A5) | $\mathrm{m}$ | 7.5e-08 | introduced |
| $b_{min}$ | thinnest grain, neck or pore throat, 5 um (S048/S049 test length) | $\mathrm{m}$ | 5e-06 | introduced |
| $\ell_{st}$ | largest ell_s for which b_th = b_min (thin-feature upper bound on ell_s), 1.598 um | $\mathrm{m}$ | 1.6e-06 | introduced |
| $B_{m_l}$ | integral of sech^m at m = m_l = 16.721, 0.6222207 | 1 | 0.622 | introduced |
| $m_l$ | largest sharpening exponent with x_leak(m) xi_g = b_min, 16.721 | 1 | 16.7 | introduced |
| $\ell_{sl}$ | leak upper bound on ell_s, m_l xi_g = 2.508 um | $\mathrm{m}$ | 2.51e-06 | introduced |
| $m_t$ | stored water mass per unit volume w(rho_i phi + a_g rho_v) (S087) | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $C_t$ | sensible heat per unit volume C (T - T_0) (S087) | $\mathrm{J\,m^{-3}}$ | 1e+03 | introduced |
| $e_t$ | stored energy per unit volume C_t + L_sub w a_g rho_v (S087) | $\mathrm{J\,m^{-3}}$ | 1e+03 | introduced |
| $S_m$ | sharpened wall indicator S_m(psi_s) (S049 S7) | 1 | 1 | introduced |
| $\psi\mathbf J$ | physical water flux (S078) | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $\mathbf F_E$ | physical energy flux -k grad T + L_sub psi J (S078) | $\mathrm{W\,m^{-2}}$ | 1 | introduced |
| $\tau_g(p)$ | inner temperature shape driven by the gas gradient (S042 S11) | 1 | 0.1 | introduced |
| $\kappa(p)$ | k(p)/k_a = 1 + (s-1) p, linear conductivity across the ice interface | 1 | 50 | introduced |
| $p$ | integration variable phi_0 in [0,1] | 1 | 0.5 | introduced |
| $y$ | distance from the nominal grain wall in units of xi_g | 1 | 1 | introduced |
| $\psi(y)$ | flat-wall profile of the sharpened indicator: e^y/2 (y<0), 1 - e^{-y}/2 (y>0) | 1 | 0.5 | introduced |
| $\mu_2$ | second moment of the interface kernel Phi_0'^2/int Phi_0'^2 in the inner coordinate, (pi^2-6)/6 | 1 | 0.645 | introduced |
| $\Omega$ | computational domain with boundary dOmega and outward normal nu | $\mathrm{m^{3}}$ | 4.3e-15 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from 193.15 to 273.15 K with differences of order 1 K; $\alpha_c\in[10^{-4},1]$; $\theta\in[20^\circ,160^\circ]$ (task.json, parameters.json).
- **A2.** A2: The S087 definitions are given: $m_t=w(\rho_i\phi+a_g\rho_v)$, $C_t=C(T-T_0)$, $e_t=C_t+L_{sub}wa_g\rho_v$, $w=\delta_w+(1-\delta_w)S_m(\psi_s)$, $a_g=\delta_a+(1-\delta_a)\min(\max(1-\phi,0),1)$, and $C$ linear in the fractions. $P_m$ and the boundary condition of $\psi_s$ do not depend on time (S043 A3, S049 S7). The residuals $R_m$ and $R_e$ are those of S078 S3.
- **A3.** A3: The fields are absolutely continuous in time (strong solutions). Conservation is stated for closed (no flux of heat or water) or periodic boundaries.
- **A4.** A4: The pore air is an ideal gas, $\rho_a=pM_a/(k_BN_AT)$. As in S038/S050, $C_g$ is evaluated once at the run temperature $T_0$.
- **A5.** A5: The S048/S049/S087 test lengths and tolerances: $h=\xi_g=0.15\,\mu$m, $\delta_g=h/2$, $R_{g,min}=2.5\,\mu$m, $b_{min}=5\,\mu$m, $\epsilon_{leak}=0.01$.
- **A6.** A6: S042's inner profile $\phi_0=\tfrac12(1-\tanh(\eta/\sqrt2))$, its solvability weight $30p^2(1-p)^2$, and the linear $k(\phi)$ with $s=k_i/k_a=114.5$.

## Derivation

### S1. The smoothed indicator does not change in time

$w$ depends on time only through $\psi_s$. $\psi_s$ solves the linear elliptic problem $\psi_s-\nabla\cdot(\ell_s^2\nabla\psi_s)=P_m$ with a natural or periodic boundary condition. $P_m$ and the boundary condition do not depend on time, and the solution is unique, so $\psi_s$ is the same at every time.

$$
\psi_s-\nabla\cdot(\ell_s^2\nabla\psi_s)=P_m,\ \partial_tP_m=0\ \Rightarrow\ \partial_t\psi_s=0
$$

*Uses:* given, A2. *Operation:* uniqueness of the solution of the time-independent screened Poisson problem (S049 S7, S043 A3). *Checked by:* none (No tool check: it follows from the uniqueness of the solution of a linear coercive elliptic problem with time-independent data.)

### S2. Time derivative of the weight

I differentiate $w=\delta_w+(1-\delta_w)S_m(\psi_s)$ by the chain rule. $S_m$ is $C^1$ for $m>1$, with derivative $S_m'$ (S087 S9), which is zero outside $[0,1]$. I keep the chain-rule form, as the work order asks; by S1 it is zero.

$$
\dot w=\partial_tw=(1-\delta_w)\,S_m'(\psi_s)\,\partial_t\psi_s\ (=0\ \text{by S1})
$$

*Uses:* S1, given. *Operation:* chain rule on $w(\psi_s)$, branch by branch of $S_m$. *Checked by:* `check_s1` in `scratch/check.py`: S1: branch residuals 0 0 ; dS outside [0,1]: 0 0 ; d_t w - (1-delta_w) dS d_t psi_s (lower branch) = 0

### S3. Where the a_g clamp is inactive; H_g

$a_g=\delta_a+(1-\delta_a)\min(\max(1-\phi,0),1)$. On the physical states of requirement 4.8 ($0\le\phi\le1$, $\rho_v\ge0$) the clamp returns $1-\phi$ unchanged, so there $a_g=\delta_a+(1-\delta_a)(1-\phi)\in[\delta_a,1]$; the clamp involves only $\phi$, and $\rho_v\ge0$ makes the storages $m_t$ and $e_t$ non-negative. The clamp's derivative is $-H_g$, with $H_g=1$ on $(0,1)$ and 0 outside $[0,1]$. With the allowed functions it can only be written with $|\cdot|$ ratios, which are $0/0$ at the kinks $\phi=0,1$.

$$
\partial_ta_g=-(1-\delta_a)H_g\,\partial_t\phi,\qquad H_g=\frac12\Big(\frac{\phi}{|\phi|}+\frac{1-\phi}{|1-\phi|}\Big)=\begin{cases}1&0<\phi<1\\0&\phi<0\ \text{or}\ \phi>1\end{cases}
$$

*Uses:* given, A2. *Operation:* differentiate $\min(\max(u,0),1)$ at $u=1-\phi$. *Checked by:* `check_s2` in `scratch/check.py`: S2: clamp == 1-phi on [0,1]: True ; H_g at [-0.3, -1e-09, 1e-09, 0.25, 0.5, 0.9, 0.999999999, 1.000000001, 1.4] = [0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.0, 0.0] ; FD d clamp/d(-phi) at -0.3,0.25,0.5,0.9,1.4: [-0.0, 1.0, 1.0, 1.0, -0.0]

### S4. Time derivative of the stored water mass

I apply the product rule to $m_t=w(\rho_i\phi+a_g\rho_v)$ and substitute S2 and S3. This is the $F_0$ of $R_m$, written in the fields and their time derivatives only.

$$
\dot m=\dot w(\rho_i\phi+a_g\rho_v)+w\big(\rho_i\partial_t\phi-(1-\delta_a)H_g\rho_v\partial_t\phi+a_g\partial_t\rho_v\big)
$$

*Uses:* S2, S3, given. *Operation:* product rule on $m_t$; substitute $\dot w$ (S2) and $\partial_ta_g$ (S3). *Checked by:* `check_s3` in `scratch/check.py`: S3: d_t m_t - dm_dt = 0

### S5. Time derivative of the sensible heat

$C_t=C(T-T_0)$, with $C$ linear in $w\phi$, $w(1-\phi)$ and $1-w$. $C_g$ and $T_0$ are run constants (S11), so only $\phi$, $w$ and $T$ change in time.

$$
\dot C_t=C\,\partial_tT+(T-T_0)\big[w(\rho_ic_i-C_g)\partial_t\phi+(\rho_ic_i\phi+C_g(1-\phi)-\rho_rc_r)\dot w\big]
$$

*Uses:* S2, given. *Operation:* product rule on $C(T-T_0)$; differentiate $C(\phi,w)$. *Checked by:* `check_s4` in `scratch/check.py`: S4: d_t C_t - dC_dt = 0

### S6. Time derivative of the stored energy

$e_t=C_t+L_{sub}wa_g\rho_v$. I add S5 to $L_{sub}$ times the product-rule derivative of $wa_g\rho_v$, using S3 for $\partial_ta_g$.

$$
\dot e=\dot C_t+L_{sub}\big[\dot wa_g\rho_v-w(1-\delta_a)H_g\rho_v\partial_t\phi+wa_g\partial_t\rho_v\big]
$$

*Uses:* S3, S5, given. *Operation:* product rule on $L_{sub}wa_g\rho_v$; add S5. *Checked by:* `check_s5` in `scratch/check.py`: S5: d_t e_t - de_dt = 0

### S7. The chain-rule forms are exact, kinks included

$\min$, $\max$ and $S_m$ are Lipschitz, so for fields that are absolutely continuous in time, $m_t$ and $e_t$ are absolutely continuous too, and $m_t(t_2)-m_t(t_1)=\int_{t_1}^{t_2}\dot m\,dt$. On the kink set $\{\phi=0\}\cup\{\phi=1\}$, $\partial_t\phi=0$ for almost every $t$, so the value given to $H_g$ there never enters. In the clamped branches ($a_g=\delta_a$) the same identity holds with $H_g=0$.

$$
m_t(t_2)-m_t(t_1)=\int_{t_1}^{t_2}\dot m\,dt,\quad e_t(t_2)-e_t(t_1)=\int_{t_1}^{t_2}\dot e\,dt,\quad\partial_t\phi=0\ \text{a.e. on}\ \{\phi\in\{0,1\}\}
$$

*Uses:* S3, S4, S6, A3. *Operation:* fundamental theorem of calculus for absolutely continuous compositions; $\partial_t\phi=0$ a.e. on a level set. *Checked by:* `check_s6` in `scratch/check.py`: S6: ... clamped branch residual = 0 (the a.e. argument itself is a real-analysis lemma, not tool-checked)

### S8. Exact conservation of water and energy

$R_m=-\dot m-\nabla\cdot(\psi\mathbf J)$ and $R_e=-\dot e-\nabla\cdot\mathbf F_E$ (S078 S3). With S7, integrating over $\Omega$ and using the divergence theorem leaves only boundary fluxes, which vanish on closed or periodic boundaries. The water mass and the energy, including the latent heat $L_{sub}wa_g\rho_v$ carried by the vapor, are therefore conserved exactly (requirement 4.3). Their difference, the sensible heat minus the latent heat of the ice, is conserved as well, and for any $H_g$.

$$
\frac{d}{dt}\int_\Omega m_t\,dV=-\oint_{\partial\Omega}\psi\mathbf J\cdot\boldsymbol\nu\,dA=0,\ \frac{d}{dt}\int_\Omega e_t\,dV=-\oint_{\partial\Omega}\mathbf F_E\cdot\boldsymbol\nu\,dA=0,\ \dot e-L_{sub}\dot m=\dot C_t-L_{sub}\rho_i\partial_t(w\phi)
$$

*Uses:* S4, S6, S7, A3, given. *Operation:* integrate $R_m$, $R_e$ over $\Omega$; divergence theorem; subtract $L_{sub}\dot m$ from $\dot e$. *Checked by:* `check_s6` in `scratch/check.py`: S6: (de_dt - L dm_dt) - (dC_dt - L rho_i d_t(w phi)) = 0 ; clamped branch residual = 0 ; periodic sum div F dx = -2.842170943040401e-16

### S9. Units of part A

Every term of $\dot m$ is in kg m$^{-3}$ s$^{-1}$, and every term of $\dot C_t$ and $\dot e$ is in W m$^{-3}$. $\dot w$ is in s$^{-1}$.

$$
[\dot m]=\mathrm{kg\,m^{-3}s^{-1}},\ [\dot C_t]=[\dot e]=\mathrm{W\,m^{-3}},\ [\dot w]=\mathrm{s^{-1}}
$$

*Uses:* S2, S4, S5, S6. *Operation:* pint evaluation of every term. *Checked by:* `check_s7` in `scratch/check.py`: S7: dm_dt terms: ['kilogram / meter ** 3 / second'] ; dC_dt terms: ['kilogram / meter / second ** 3'] ; de_dt terms: ['kilogram / meter / second ** 3'] ; w_dt: ['1 / second'] ; C_g: joule / kelvin / meter ** 3 ; kappa_gmax: 1 / meter

### S10. kappa_gmax as an inverse length

S049 A5 takes the largest grain curvature from the smallest grains of the brief (5 $\mu$m across, so a 2.5 $\mu$m radius). In 2D the curvature is $1/R$, which gives $4\times10^5$ m$^{-1}$; for a sphere in 3D it would be $2/R$, as S049 notes.

$$
\kappa_{g,max}=\frac{1}{R_{g,min}}=\frac{1}{2.5\,\mu\mathrm m}=4.0\times10^5\ \mathrm{m^{-1}}
$$

*Uses:* given, A5. *Operation:* substitute $R_{g,min}=2.5\,\mu$m. *Checked by:* `check_s8` in `scratch/check.py`: S8: kappa_gmax = 1/2.5um = 399999.99999999994 m^-1

### S11. C_g from the run temperature

The pore air is an ideal gas at pressure $p$, so $\rho_a=pM_a/(RT)$ with $R=k_BN_A$. Its volumetric heat capacity at constant pressure is $\rho_ac_a$. S038/S050 evaluate it once at the run temperature $T_0$, so it is constant in a run and has no time derivative (S5).

$$
C_g=\rho_a(T_0)c_a=\frac{p\,M_a\,c_a}{k_BN_AT_0}=1907.9,\ 1842.5,\ 1580.6,\ 1349.1\ \mathrm{J\,m^{-3}K^{-1}}\ (T_0=193.15,200,233.15,273.15\,\mathrm K)
$$

*Uses:* given, A1, A4. *Operation:* ideal-gas density times $c_a$, evaluated at $T_0$. *Checked by:* `check_s8` in `scratch/check.py`: S8: T_0=193.15: rho_a=1.8275 kg/m3, C_g=1907.9 ; T_0=200.00: rho_a=1.7649 kg/m3, C_g=1842.5 ; T_0=233.15: rho_a=1.5140 kg/m3, C_g=1580.6 ; T_0=273.15: rho_a=1.2922 kg/m3, C_g=1349.1 ; rel. change of C_g per 1 K at 193 K: 0.00518

### S12. G_g: defining quadrature and closed form

S042 S11 defines $G_g$ as the solvability-weighted inner temperature shape minus its gas-side extrapolation. Here $\tau_g$ is the integral of the gas part of the inner flux, $d\tau_g/dp=-1/(\sqrt2p\kappa(p))$. The $\ln(s+1)$ terms cancel against $g_g$, and integrating by parts with $g=10p^3-15p^4+6p^5$ gives a closed form in $\ln s$. It matches mpmath quadrature to $2.7\times10^{-16}$, so the quadrature error is zero, and it confirms S042's 3.361208. The bounds that use $G_g$ (S042 S10, S048 S4) are first order, dropping terms of $O((W/\ell_T)^2)$.

$$
G_g=\int_0^130p^2(1-p)^2\tau_g\,dp-g_g=\frac{1}{\sqrt2}\Big[\frac{s^3(s^2-5s+10)\ln s}{(s-1)^5}+\frac{3s(s^2-6s+1)}{2(s-1)^4}\Big]=3.36120802,\quad\tau_g=-\tfrac{1}{\sqrt2}\ln\frac{(s+1)p}{\kappa(p)},\ g_g=-\tfrac{\ln(s+1)}{\sqrt2}
$$

*Uses:* given, A6. *Operation:* substitute $\tau_g$; integration by parts; polynomial division. *Checked by:* `check_s9` in `scratch/check.py`: S9c: G_g compact - (47/60 + I_k)/sqrt2 = 0 ; compact value 3.36120802372164 ; S9: int 30p^2(1-p)^2 ln p = -47/60 ; G_g quad = 3.36120802372164 ; G_i quad = -3.36120802372164 ; |closed - quad| = 2.66e-16 ; dtau_g/dp residual = 0 ; S042 value 3.361208, diff = 2.37e-8

### S13. m_ra: defining quadrature and closed form

S043 defines $M_{ra}$ as the excess of $1/k$ across a flat grain-air wall over the sharp step, with $k=k_a\psi+k_r(1-\psi)$ on the flat-wall profile. S049 S7 shows that the sharpened $S_m(\psi_s)$ reproduces this profile exactly. Substituting $u=\tfrac12e^{\mp y}$ on each side makes the integrals elementary. The closed form matches quadrature exactly and confirms S043's 3.7532. Including $\delta_w$ in $w$ changes it by $2.6\times10^{-7}$ relative. The bound that uses $m_{ra}$ is first order in $\xi_g/\ell_T$, with $O(\xi_g\kappa_g)$ corrections.

$$
m_{ra}=-k_a\!\int\!\Big[\frac1{k(y)}-\frac{H(y)}{k_a}-\frac{H(-y)}{k_r}\Big]dy=\ln\frac{k_r+k_a}{2k_a}-\frac{k_a}{k_r}\ln\frac{2k_r}{k_r+k_a}=3.75318304
$$

*Uses:* given, A2. *Operation:* substitute $u=\tfrac12e^{y}$ (grain side) and $u=\tfrac12e^{-y}$ (pore side); integrate. *Checked by:* `check_s10` in `scratch/check.py`: S10: m_ra quad = 3.75318304345 ; closed = 3.75318304345 ; diff = 0.0 ; antiderivative residuals 0 0 ; S043 3.7532 diff = -1.7e-5 ; with delta_w weight (grain-side reference k_r):  3.753182059

### S14. Angle coefficients of S048/S049, reproduced

I give closed forms for the three angle coefficients of S048/S049. The foot coefficient is $\hat F=\ln2/\sqrt2$. The S048 S7 coefficient is the small-$a$ limit $\mu_2\ln2/2$: $\mu_2=(\pi^2-6)/6$ is the kernel's second moment, and $\ln2$ is $-\int\psi(\ln\psi)''dy$. $C_Y$ is S048 S8's arithmetic; with the exact width $w_\psi=2\ln(100/3)$ it is 0.584845 (S048 printed 0.5848, from $w_\psi=7.013$).

$$
\hat F=\frac{\ln2}{\sqrt2}=0.4901291,\quad c_{ex}=\frac{\mu_2\ln2}{2}=\frac{(\pi^2-6)\ln2}{12}=0.2235171,\quad C_Y=\frac{\delta_{cos}w_\psi}{r_Y}=0.584845
$$

*Uses:* given. *Operation:* evaluate the moments; recompute the S048 S8 calibration. *Checked by:* `check_s11` in `scratch/check.py`: S11: F_hat = ln2/sqrt2 = 0.49012907 ; C_Y = 0.5848356 (with w_psi = 7.013; 0.5848452 with w_psi = 7.0131158 in check_result) ; kernel mu2 = 0.64493407 ((pi^2-6)/6 = 0.64493407), int psi (ln psi)'' = -0.69314718 (ln2), small-a coefficient mu2 ln2/2 = 0.22351712 vs S048 0.2235172

### S15. Leak root and leak lengths at h = 0.15 um

I solve the S049 S9 leak law at $m=4.0825$, with $B_m$ checked against $\int\mathrm{sech}^m$. This gives $x_{leak}=15.614$, the same as S087. The thinnest grain that passes is $b_{lk}=x_{leak}\xi_g=2.342\,\mu$m, and the $\xi_g$ bound is $b_{min}/x_{leak}=0.320\,\mu$m. The $\ell_s$ bound is $m_l=16.72$, $\ell_{sl}=2.508\,\mu$m. The law extends the sech integral to infinity; a direct slab integral at $b_{lk}$ gives 0.010024 instead of 0.01.

$$
\frac{x_{leak}}{m}\frac{2^{m-1}e^{-x_{leak}/2}}{B_m}=\epsilon_{leak}:\ x_{leak}=15.614,\ b_{lk}=2.342\,\mu\mathrm m,\ \frac{b_{min}}{x_{leak}}=0.3202\,\mu\mathrm m,\ \ell_{sl}=m_l\xi_g=2.508\,\mu\mathrm m
$$

*Uses:* given, A5. *Operation:* bisection on the S049 S9 law in $x$, then in $m$. *Checked by:* `check_s11` in `scratch/check.py`: S11: ell_s = 0.61237244 um, m = 4.0824829 ; B_m = 1.3181756 (quad 1.3181756) ; x_leak(m) = 15.613996 ; x_leak xi_g = 2.3420995 um ; b_min/x_leak = 0.32022551 um ; slab leak at b = x_leak xi_g: 0.010024206 ; ell_s leak bound: m <= 16.721279, ell_s <= 2.5081919 um ; B_m at m_up = 0.62222073

### S16. Thin-feature lengths

In a slab of thickness $b$, $\psi_s=e^{-b/2\ell_s}\cosh(y/\ell_s)$ inside, so the $\tfrac12$ contour moves by $b/2-\ell_s\,\mathrm{arccosh}(\tfrac12e^{b/2\ell_s})$. I write arccosh as $\ln(z+\sqrt{z^2-1})$. At $\ell_s=0.6124\,\mu$m this gives $b_{th}=1.398\,\mu$m. Setting $b_{th}=b_{min}$ gives the upper bound $\ell_{st}=1.598\,\mu$m; both match S087.

$$
\frac{b_{th}}{2}-\ell_s\ln\Big(\tfrac12e^{b_{th}/2\ell_s}+\sqrt{\tfrac14e^{b_{th}/\ell_s}-1}\Big)=\delta_g:\ b_{th}=1.398\,\mu\mathrm m,\quad\ell_{st}=1.598\,\mu\mathrm m
$$

*Uses:* given, A5. *Operation:* bisection on the S049 S8 slab-shift equation, in $b$ and then in $\ell_s$. *Checked by:* `check_s11` in `scratch/check.py`: S11: b_th(ell_s, delta_g) = 1.3980091 um ; ell_s thin bound = 1.5978356 um

### S17. Collected result

Entries 1-7 are part A: $\partial_t\psi_s=0$, $\dot w$, $H_g$, $\dot m$, $\dot C_t$, $\dot e$, and the energy-minus-latent identity. Entries 8-26 are the part-B closures, all $=0$. Entries 27-29 are the restated bounds $\xi_g\le b_{min}/x_{leak}$, $\ell_s\le\ell_{st}$ and $\ell_s\le\ell_{sl}$, all $\le0$. The check parses the string, confirms that entries 4-6 equal the direct time derivatives, and evaluates entries 8-29 numerically.

$$
(R_1,\dots,R_{26})=0,\qquad(R_{27},R_{28},R_{29})\le0
$$

*Uses:* S1, S2, S3, S4, S5, S6, S8, S10, S11, S12, S13, S14, S15, S16. *Operation:* collect the relations. *Checked by:* `check_result` in `scratch/check.py`: RESULT: entries 29 ; chars 2011 (< 6000: True ) ; undeclared [] ; reserved [] ; RESULT(A): parsed dm_dt - d_t m_t = 0 ; dC_dt - d_t C_t = 0 ; de_dt - d_t e_t = 0 ; RESULT(B) values 8-26 all |.| <= 6e-8 (rounding of the stated values); 27:-1.70e-07 28:-9.85e-07 29:-1.90e-06

## Result

$$
\begin{aligned}&(A):\ \partial_t\psi_s=0,\ \dot w=(1-\delta_w)S_m'\partial_t\psi_s,\ H_g=\tfrac12\Big(\tfrac{\phi}{|\phi|}+\tfrac{1-\phi}{|1-\phi|}\Big),\ \dot m=\dot w(\rho_i\phi+a_g\rho_v)+w\big(\rho_i\partial_t\phi-(1-\delta_a)H_g\rho_v\partial_t\phi+a_g\partial_t\rho_v\big),\\&\dot C_t=C\partial_tT+(T-T_0)\big[w(\rho_ic_i-C_g)\partial_t\phi+(\rho_ic_i\phi+C_g(1-\phi)-\rho_rc_r)\dot w\big],\ \dot e=\dot C_t+L_{sub}\big[\dot wa_g\rho_v-w(1-\delta_a)H_g\rho_v\partial_t\phi+wa_g\partial_t\rho_v\big],\ \dot e-L_{sub}\dot m=\dot C_t-L_{sub}\rho_i\partial_t(w\phi);\\&(B):\ \kappa_{g,max}=\tfrac1{R_{g,min}},\ C_g=\tfrac{p\,M_ac_a}{k_BN_AT_0},\ G_g=\tfrac1{\sqrt2}\Big[\tfrac{s^3(s^2-5s+10)\ln s}{(s-1)^5}+\tfrac{3s(s^2-6s+1)}{2(s-1)^4}\Big],\ m_{ra}=\ln\tfrac{k_r+k_a}{2k_a}-\tfrac{k_a}{k_r}\ln\tfrac{2k_r}{k_r+k_a},\ \hat F=\tfrac{\ln2}{\sqrt2},\ c_{ex}=\tfrac{(\pi^2-6)\ln2}{12},\ C_Y=\tfrac{\delta_{cos}w_\psi}{r_Y},\\&\tfrac{x_{leak}2^{m-1}e^{-x_{leak}/2}}{mB_m}=\epsilon_{leak},\ b_{lk}=x_{leak}\xi_g,\ \tfrac{b_{th}}2-\ell_s\,\mathrm{arccosh}\big(\tfrac12e^{b_{th}/2\ell_s}\big)=\delta_g,\ \ell_{s}\le\ell_{st}=1.598\,\mu\mathrm m,\ \ell_s\le\ell_{sl}=2.508\,\mu\mathrm m,\ \xi_g\le\tfrac{b_{min}}{x_{leak}}\end{aligned}
$$

Graded SymPy form:

```
(Derivative(psi_s(x, y, z, t), t), w_dt(x, y, z, t) - (1 - delta_w)*dS_sh(x, y, z, t)*Derivative(psi_s(x, y, z, t), t), H_g(x, y, z, t) - (phi(x, y, z, t)/Abs(phi(x, y, z, t)) + (1 - phi(x, y, z, t))/Abs(1 - phi(x, y, z, t)))/2, dm_dt(x, y, z, t) - (w_dt(x, y, z, t)*(rho_i*phi(x, y, z, t) + a_g(x, y, z, t)*rho_v(x, y, z, t)) + w_wt(x, y, z, t)*(rho_i*Derivative(phi(x, y, z, t), t) - (1 - delta_a)*H_g(x, y, z, t)*rho_v(x, y, z, t)*Derivative(phi(x, y, z, t), t) + a_g(x, y, z, t)*Derivative(rho_v(x, y, z, t), t))), dC_dt(x, y, z, t) - (C_v(x, y, z, t)*Derivative(T(x, y, z, t), t) + (T(x, y, z, t) - T_0)*(w_wt(x, y, z, t)*(c_i*rho_i - C_g)*Derivative(phi(x, y, z, t), t) + (c_i*rho_i*phi(x, y, z, t) + C_g*(1 - phi(x, y, z, t)) - c_r*rho_r)*w_dt(x, y, z, t))), de_dt(x, y, z, t) - (dC_dt(x, y, z, t) + L_sub*(w_dt(x, y, z, t)*a_g(x, y, z, t)*rho_v(x, y, z, t) - w_wt(x, y, z, t)*(1 - delta_a)*H_g(x, y, z, t)*rho_v(x, y, z, t)*Derivative(phi(x, y, z, t), t) + w_wt(x, y, z, t)*a_g(x, y, z, t)*Derivative(rho_v(x, y, z, t), t))), de_dt(x, y, z, t) - L_sub*dm_dt(x, y, z, t) - (dC_dt(x, y, z, t) - L_sub*rho_i*(w_dt(x, y, z, t)*phi(x, y, z, t) + w_wt(x, y, z, t)*Derivative(phi(x, y, z, t), t))), kappa_gmax - 1/R_gmin, C_g - p_a*M_a*c_a/(k_B*N_A*T_0), s_k - k_i/k_a, G_g - (s_k**3*(s_k**2 - 5*s_k + 10)*log(s_k)/(s_k - 1)**5 + 3*s_k*(s_k**2 - 6*s_k + 1)/(2*(s_k - 1)**4))/sqrt(2), m_ra - (log((k_r + k_a)/(2*k_a)) - k_a*log(2*k_r/(k_r + k_a))/k_r), F_hat - log(2)/sqrt(2), c_ex - (pi**2 - 6)*log(2)/12, w_psi - 2*log(100/3), dcos_Y - 1/50, r_Y - 16.74/69.8, C_Y - dcos_Y*w_psi/r_Y, B_m - 1.3181756, x_leak*2**(m_sh - 1)*exp(-x_leak/2)/(m_sh*B_m) - eps_leak, b_lk - x_leak*xi_g, b_th/2 - ell_s*log(exp(b_th/(2*ell_s))/2 + sqrt(exp(b_th/ell_s)/4 - 1)) - delta_g, b_min/2 - ell_st*log(exp(b_min/(2*ell_st))/2 + sqrt(exp(b_min/ell_st)/4 - 1)) - delta_g, B_ml - 0.6222207, b_min*2**(m_l - 1)*exp(-b_min/(2*xi_g))/(xi_g*m_l*B_ml) - eps_leak, ell_sl - m_l*xi_g, xi_g - b_min/x_leak, ell_s - ell_st, ell_s - ell_sl)
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Temperature dependence of the air density in $C_g$ | Kept as the law of S038/S050 (constant at $T_0$). $C_g$ changes by $0.52\%$ per K at 193 K, and within one sample $\Delta T\le1$ K. $C_g/(\rho_ic_i)\approx10^{-3}$, so the effect on the stored energy is $\le5\times10^{-6}$ relative where ice is present, and $\le0.5\%$ of the gas-only sensible heat. |
| $\delta_w$ in the conductivity across a grain-air wall when computing $m_{ra}$ | It changes $m_{ra}$ from 3.7531830 to 3.7531821, a relative $2.6\times10^{-7}$ (check_s10). |
| Truncation of the sech integral in the S049 leak law | A direct slab integral at $b=x_{leak}\xi_g$ gives a leak ratio of 0.010024 instead of 0.01: $0.24\%$ relative, which moves $x_{leak}$ by about 0.005. |
| Larger-$a$ behavior of the angle coefficient $c_{ex}$ | $c_{ex}$ is the small-$a$ limit. S048 S7's quadrature shows that the ratio $\|\ell_{ex}\|/(c_{ex}a^2\xi_g)$ falls from 1 to 0.72 at $a=3$, so $c_{ex}$ is an upper bound. |
| 3D grain curvature | For a sphere, $\kappa_g=2/R$, which doubles $\kappa_{g,max}$ to $8\times10^5$ m$^{-1}$ in 3D. The value $1/R$ is S049's 2D choice and is kept, not changed. |
| Time-discretization defect of the chain-rule storage (S071 S11) | This is not part of the continuous equations, which conserve exactly (S8). Per step, it is $w(1-\delta_a)\Delta\phi\Delta\rho_v$ for water. |

## Questions

- {'to': 'foreman', 'text': 'S089 and S090 were not passed to me, so I could not see how they define c_ang, ell_thin, ell_leak or H_g; no choice.json was passed either. I matched them to S048/S049 quantities and recomputed each: c_ang as the angle coefficients (foot F_hat = ln2/sqrt2 = 0.4901291; kernel coefficient c_ex = (pi^2-6) ln2/12 = 0.2235171, confirming 0.2235172; Yu C_Y = 0.584845, which S048 rounded to 0.5848); ell_thin as b_th = 1.398 um at ell_s = 0.6124 um, with the ell_s thin-feature bound 1.598 um; ell_leak as b_min/x_leak = 0.3202 um (xi_g bound), x_leak xi_g = 2.342 um (thinnest grain), or the ell_s leak bound 2.508 um (m <= 16.72). All of these agree with S048/S049/S087. Please confirm which of these quantities each S089 name means.', 'options': ['c_ang = c_ex (0.2235), ell_thin = b_th, ell_leak = b_min/x_leak', 'c_ang = C_Y, ell_thin = ell_st (1.598 um), ell_leak = ell_sl (2.508 um)', 'Pass S089/S090 so the names can be matched exactly']}
- {'to': 'foreman', 'text': 'H_g, the derivative of the a_g clamp, is 1 on 0 < phi < 1 and 0 outside [0,1]. With the allowed functions it can only be written with Abs ratios, which give 0/0 at phi = 0 and phi = 1. phi = 0 holds exactly inside grains, so generated code would produce NaN there. Its value at the kinks never affects conservation (S7). Which form should the model file use?', 'options': ['H_g = 1 (exact on the physical states phi in [0,1] that requirement 4.8 guarantees)', 'Abs-ratio form, with phi kept off exactly 0 and 1 in grains', 'Let the code generator differentiate Min/Max itself']}

