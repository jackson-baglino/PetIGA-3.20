# 20261125-201254_S090_derive

Run `20261127-171556_20261125-201254_S090_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Retry of S089 with one change. S089 failed only on the units of equation 47: a dimensionless number (-400000) was combined with kappa_gmax (1/length). Write kappa_gmax with its units. Derive it from the smallest grain radius in metres (S049, 2.5 um), or give the number with matching units; never use a bare number in a term with units. Keep everything else from S089: (A) the exact time derivatives dm_dt, dC_dt, de_dt and w_dt from S087's m_t, C_v_t, e_t and w. State where the clamps are inactive, and confirm that water mass and thermal energy, latent heat included, are conserved exactly (req. 4.3). (B) For every derived number (n_rho, R_ref, c_g, a_k, delta_w, delta_a, eps_v=0.02, q_2..q_8, x_leak, J_k, G_g, m_ra, c_ang, ell_thin, ell_leak), give its value, meaning, range and source step. Write each as a closed form in parameters.json values and run conditions where one exists. Closes S089.Q1: define c_ang (S048 S7), ell_thin (S049 S8) and ell_leak (S048 S5/S049 S9) in this step from their source derivations. Closes S089.Q2: S042 and S043 are now inputs; restate the defining quadratures of G_g and m_ra and give their error bounds. If a quadrature cannot be reproduced, say so and do not guess. Closes S089.Q3: C_g is a derived quantity of the run temperature, using the pressure and the molar mass of air from parameters.json; it is not a fixed number. Do not change any bound, mesh rule or law. Use no reserved names and no bare 'e'. Keep result_expr under 6000 characters.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\phi$ | field phi(x,y,z,t): ice phase field (S078) | 1 | 0.5 | introduced |
| $\rho_v$ | field rho_v(x,y,z,t): vapor density per unit gas volume | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $T$ | field T(x,y,z,t): temperature | $\mathrm{K}$ | 200 | introduced |
| $\psi_s$ | field psi_s(x,y,z,t): smoothed pore indicator, time independent | 1 | 1 | introduced |
| $S_m$ | function S_sh(x,y,z,t): sharpened wall indicator (S087) | 1 | 1 | introduced |
| $S_m'$ | function dS_sh(x,y,z,t): dS_m/dpsi_s (S087 S9) | 1 | 1 | introduced |
| $w$ | function w_wt(x,y,z,t): pore weight | 1 | 1 | introduced |
| $a_g$ | function a_g(x,y,z,t): floored clamped gas factor | 1 | 0.5 | introduced |
| $C$ | function C_v(x,y,z,t): volumetric heat capacity | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1e+06 | introduced |
| $m_t$ | function m_t(x,y,z,t): stored water mass per unit volume | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $C_t$ | function C_v_t(x,y,z,t): sensible heat C(T-T_0) | $\mathrm{J\,m^{-3}}$ | 1e+03 | introduced |
| $e_t$ | function e_t(x,y,z,t): stored thermal energy, latent heat of vapor included | $\mathrm{J\,m^{-3}}$ | 1e+03 | introduced |
| $\dot w$ | function w_dt(x,y,z,t): exact time derivative of w (zero) | $\mathrm{s^{-1}}$ | 0 | introduced |
| $\dot a_g$ | function da_g(x,y,z,t): exact time derivative of a_g | $\mathrm{s^{-1}}$ | 1e-05 | introduced |
| $H_g$ | function H_g(x,y,z,t): clamp slope, 1 where 0<phi<1 (clamp inactive), 0 where phi<0 or phi>1 | 1 | 1 | introduced |
| $\dot m$ | function dm_dt(x,y,z,t): exact time derivative of m_t | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 0.001 | introduced |
| $\dot C_t$ | function dC_dt(x,y,z,t): exact time derivative of C_v_t | $\mathrm{W\,m^{-3}}$ | 10 | introduced |
| $\dot e$ | function de_dt(x,y,z,t): exact time derivative of e_t | $\mathrm{W\,m^{-3}}$ | 10 | introduced |
| $k$ | function k_v(x,y,z,t): thermal conductivity (S078) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.2 | introduced |
| $J_x$ | function J_x(x,y,z,t): water flux x component (S078) | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $J_y$ | function J_y(x,y,z,t): water flux y component | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $J_z$ | function J_z(x,y,z,t): water flux z component | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $D_v(T)$ | vapor diffusivity D_wa0 (T/T_wa0)^n_wa (parameters.json) | $\mathrm{m^{2}\,s^{-1}}$ | 1.16e-05 | introduced |
| $d_0(T)$ | capillary length gamma_iv m_w/(rho_i k_B T) | $\mathrm{m}$ | 1.33e-09 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density m_w P_vs(T)/(k_B T) (parameters.json law) | $\mathrm{kg\,m^{-3}}$ | 6.15e-07 | introduced |
| $\delta_w$ | storage-weight floor (S043) | 1 | 1e-06 | introduced |
| $\delta_a$ | gas-factor floor (S071/S078) | 1 | 1e-05 | introduced |
| $c_i$ | ice specific heat (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 1.96e+03 | introduced |
| $\rho_i$ | ice density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $C_g$ | volumetric heat capacity of pore air c_a p M_a/(N_A k_B T_0) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.84e+03 | introduced |
| $c_r$ | grain specific heat (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 840 | introduced |
| $\rho_r$ | grain density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 2.9e+03 | introduced |
| $T_0$ | run temperature and energy reference | $\mathrm{K}$ | 200 | introduced |
| $L_{sub}$ | latent heat of sublimation (parameters.json) | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $c_a$ | specific heat of air (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 1.04e+03 | introduced |
| $p$ | pore gas pressure (parameters.json) | $\mathrm{Pa}$ | 1.01e+05 | introduced |
| $M_a$ | molar mass of dry air (parameters.json) | $\mathrm{kg\,mol^{-1}}$ | 0.029 | introduced |
| $N_A$ | Avogadro constant (parameters.json) | $\mathrm{mol^{-1}}$ | 6.02e+23 | introduced |
| $k_B$ | Boltzmann constant (parameters.json) | $\mathrm{J\,K^{-1}}$ | 1.38e-23 | introduced |
| $R_{ref}$ | largest resolved ice radius, L_y/2 (S071 S9) | $\mathrm{m}$ | 2.4e-05 | introduced |
| $L_y$ | sample length in y, 48 um | $\mathrm{m}$ | 4.8e-05 | introduced |
| $L_x$ | sample length in x, 90 um | $\mathrm{m}$ | 9e-05 | introduced |
| $n_\rho$ | inverse accuracy fraction (1%, S071 S9) | 1 | 100 | introduced |
| $\epsilon_\rho$ | relative vapor accuracy target | 1 | 5.5e-07 | introduced |
| $\gamma_{iv}$ | ice-vapor surface energy (parameters.json) | $\mathrm{J\,m^{-2}}$ | 0.109 | introduced |
| $m_w$ | water molecule mass (parameters.json) | $\mathrm{kg}$ | 2.99e-26 | introduced |
| $c_g$ | tilt-function coefficient | 1 | 30 | introduced |
| $\hat F$ | S041 extrapolation integral ln2/sqrt2 | 1 | 0.49 | introduced |
| $\hat K$ | S041 solvability integral (ln2-47/60)/sqrt2 | 1 | -0.0638 | introduced |
| $a_k$ | S041 kinetic constant 47/(60 sqrt2) | 1 | 0.554 | introduced |
| $a_e$ | kinetic constant with projector shift (S078 S6) | 1 | 0.554 | introduced |
| $\epsilon_v$ | growth-limiter threshold, 0.02 (work order) | 1 | 0.02 | introduced |
| $q_2$ | Q fit coefficient (S049 S5) | 1 | 1.96 | introduced |
| $q_4$ | Q fit coefficient (S049 S5) | 1 | -7.6 | introduced |
| $q_6$ | Q fit coefficient (S049 S5) | 1 | 24.8 | introduced |
| $q_8$ | Q fit coefficient (S049 S5) | 1 | -34.8 | introduced |
| $s_{cap}$ | tilt clip (S049) | 1 | 0.5 | introduced |
| $Q_{cap}$ | Q(s_cap) | 1 | 1.27 | introduced |
| $h$ | mesh spacing L_x/600 | $\mathrm{m}$ | 1.5e-07 | introduced |
| $W$ | interface width (numerical length) = h | $\mathrm{m}$ | 1.5e-07 | introduced |
| $\xi_g$ | wall indicator width (numerical length) = h | $\mathrm{m}$ | 1.5e-07 | introduced |
| $\kappa_{g,max}$ | largest grain curvature 1/R_gmin (2D) | $\mathrm{m^{-1}}$ | 4e+05 | introduced |
| $R_{g,min}$ | smallest grain radius, 2.5 um (S049 A5) | $\mathrm{m}$ | 2.5e-06 | introduced |
| $\delta_g$ | allowed wall shift h/2 | $\mathrm{m}$ | 7.5e-08 | introduced |
| $\ell_s$ | smoothing length of psi_s | $\mathrm{m}$ | 6.12e-07 | introduced |
| $m$ | sharpening exponent ell_s/xi_g | 1 | 4.08 | introduced |
| $B_m$ | sqrt(pi) Gamma(m/2)/Gamma((m+1)/2) at m_sh | 1 | 1.32 | introduced |
| $x_{leak}$ | leak-law root (S049 S9) | 1 | 15.6 | introduced |
| $\epsilon_{leak}$ | allowed leak ratio 0.01 | 1 | 0.01 | introduced |
| $\ell_{leak}$ | thinnest grain with leak <= eps_leak, x_leak xi_g | $\mathrm{m}$ | 2.34e-06 | introduced |
| $\ell_{thin}$ | thinnest feature with wall shift <= delta_g (S049 S8) | $\mathrm{m}$ | 1.4e-06 | introduced |
| $J_k$ | ice-air jump coefficient (S042) | 1 | 3.35 | introduced |
| $k_i$ | ice conductivity | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 2.29 | introduced |
| $k_a$ | air conductivity | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 0.02 | introduced |
| $k_r$ | grain conductivity | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.7 | introduced |
| $G_g$ | Gibbs-Thomson temperature-offset coefficient (S042 S11) | 1 | 3.36 | introduced |
| $I_\kappa$ | quadrature int_0^1 30p^2(1-p)^2 ln(1+(k_i/k_a-1)p) dp | 1 | 3.97 | introduced |
| $m_{ra}$ | grain-air resistance coefficient (S043) | 1 | 3.75 | introduced |
| $c_{ang}$ | angle excess-length coefficient (S048 S7) | 1 | 0.224 | introduced |
| $\epsilon_{mach}$ | machine epsilon 2^-52 | 1 | 2.22e-16 | introduced |
| $\ln_t$ | ln(sqrt2 delta_a^-1.5) (S078) | 1 | 17.6 | introduced |
| $c_t$ | slab shortening sqrt2 W ln_t | $\mathrm{m}$ | 3.74e-06 | introduced |
| $\ell_{k,max}$ | largest kinetic length | $\mathrm{m}$ | 0.00154 | introduced |
| $\ell_{k,min}$ | smallest kinetic length | $\mathrm{m}$ | 9.77e-08 | introduced |
| $T_{hi}$ | 273.15 K | $\mathrm{K}$ | 273 | introduced |
| $T_{lo}$ | 193.15 K | $\mathrm{K}$ | 193 | introduced |
| $\alpha_{c,min}$ | smallest condensation coefficient 1e-4 | 1 | 0.0001 | introduced |
| $\ell_p$ | leak ice thickness 10 um | $\mathrm{m}$ | 1e-05 | introduced |
| $\epsilon_\chi$ | allowed (W chi)^2 | 1 | 0.04 | introduced |
| $b_{min}$ | thinnest test feature 5 um | $\mathrm{m}$ | 5e-06 | introduced |
| $\epsilon_q$ | allowed flux error 0.05 | 1 | 0.05 | introduced |
| $\ell_T$ | thinnest gas layer in a test, 25 um | $\mathrm{m}$ | 2.5e-05 | introduced |
| $\cos\theta$ | cosine of contact angle | 1 | 0.94 | introduced |
| $\sin\theta$ | sine of contact angle | 1 | 0.342 | introduced |
| $\chi_c$ | contact-line ice curvature | $\mathrm{m^{-1}}$ | 2e+05 | introduced |
| $\epsilon_\theta$ | allowed angle error 2 deg | 1 | 0.0349 | introduced |
| $\Phi_0$ | equilibrium profile | 1 | 0.5 | introduced |
| $\eta$ | inner coordinate | 1 | 1 | introduced |
| $u$ | eta/sqrt2 | 1 | 1 | introduced |
| $s_k$ | k_i/k_a | 1 | 114 | introduced |
| $\kappa(p)$ | 1+(s_k-1)p | 1 | 57 | introduced |
| $p$ | integration variable | 1 | 0.5 | introduced |
| $\tau_g$ | gas-driven inner temperature shape | 1 | 0.1 | introduced |
| $a$ | W\|cos theta\|/xi_g | 1 | 1 | introduced |
| $\ell_{ex}$ | wall excess length | $\mathrm{m}$ | -4.5e-08 | introduced |
| $u_b$ | b/(2 ell_s) | 1 | 1.14 | introduced |
| $c$ | delta_g/ell_s | 1 | 0.122 | introduced |
| $\mathbf F_E$ | energy flux | $\mathrm{W\,m^{-2}}$ | 1 | introduced |
| $\mathcal M$ | total water mass | $\mathrm{kg}$ | 1e-10 | introduced |
| $\mathcal E$ | total thermal energy | $\mathrm{J}$ | 1e-07 | introduced |
| $\boldsymbol\nu$ | outward boundary normal | 1 | 1 | introduced |
| $\Omega$ | domain | $\mathrm{m^{3}}$ | 1e-13 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; temperature range and conditions of the brief.
- **A2.** A2: S078/S087 equations unchanged; pore_mask time independent; natural or periodic boundary for $\psi_s$; classical solutions keep $0\le\phi\le1$.
- **A3.** A3: Tolerances and test lengths of S087 A3, $R_{g,min}=2.5\,\mu$m with $\kappa_{g,max}=1/R_{g,min}$.
- **A4.** A4: Mesh $h=L_x/600$, $W=\xi_g=h$.
- **A5.** A5: $\epsilon_v=0.02$ per the work order.
- **A6.** A6: Closed or periodic boundaries.

## Derivation

### S1. Storage arguments

The derivatives act on the S087 storage arguments of $R_m$, $R_e$, which I restate unchanged.

$$
m_t=w(\rho_i\phi+a_g\rho_v),\ C_t=C(T-T_0),\ e_t=C_t+L_{sub}wa_g\rho_v
$$

*Uses:* given, A2. *Operation:* restate S087. *Checked by:* none (Restatement; parsed in check_result and check_units.)

### S2. w does not change in time

$R_{\psi_s}$ has no time derivative and a time-independent source, so $\partial_t\psi_s$ solves a homogeneous screened-Poisson problem and vanishes; hence $\dot w=0$.

$$
\partial_t\psi_s=0,\quad\dot w=(1-\delta_w)S_m'\partial_t\psi_s=0
$$

*Uses:* S1, A2. *Operation:* differentiate $R_{\psi_s}$ and $w$ in $t$. *Checked by:* `check_wdt` in `scratch/check.py`: WDT: d_t w - (1-delta_w) S'(psi_s) d_t psi_s = 0 ; max|FD - dS_sh| = 2.8e-09

### S3. Clamped gas factor rate

The clamp has slope $H_g$ (1 for $0<\phi<1$, else 0), so the chain rule is exact on both sides of the kinks.

$$
\dot a_g=-(1-\delta_a)H_g\partial_t\phi
$$

*Uses:* S1. *Operation:* chain rule. *Checked by:* `check_dag` in `scratch/check.py`: DAG: max error 2.8e-09 over 2000 times, 1001 with active clamp

### S4. Water storage rate

Product rule on $m_t$, exact for any $\phi$.

$$
\dot m=\dot w(\rho_i\phi+a_g\rho_v)+w(\rho_i\partial_t\phi+a_g\partial_t\rho_v+\rho_v\dot a_g)
$$

*Uses:* S2, S3. *Operation:* product rule. *Checked by:* `check_dm` in `scratch/check.py`: DM: d_t m_t - dm_dt formula = 0

### S5. Sensible heat rate

$C$ is linear in $w,\phi$ and $C_g$ depends on $T_0$ only.

$$
\dot C_t=C\partial_tT+(T-T_0)[\dot w(\rho_ic_i\phi+C_g(1-\phi)-\rho_rc_r)+w(\rho_ic_i-C_g)\partial_t\phi]
$$

*Uses:* S2, S10. *Operation:* product rule. *Checked by:* `check_dC` in `scratch/check.py`: DC: d_t C_t - dC_dt formula = 0

### S6. Energy storage rate

Add the product-rule derivative of the latent part.

$$
\dot e=\dot C_t+L_{sub}(\dot wa_g\rho_v+w\rho_v\dot a_g+wa_g\partial_t\rho_v)
$$

*Uses:* S3, S5. *Operation:* product rule. *Checked by:* `check_de` in `scratch/check.py`: DE: d_t e_t - de_dt formula = 0

### S7. Where clamps are inactive

$\psi_s\in[0,1]$ by the maximum principle, and $0\le\phi\le1$ for classical solutions (S043 S9), so $H_g=1$; only discrete overshoots activate the $a_g$ clamp.

$$
\dot m=w[(\rho_i-(1-\delta_a)\rho_v)\partial_t\phi+a_g\partial_t\rho_v]
$$

*Uses:* S2, S3, A2. *Operation:* substitute $\dot w=0$, $H_g=1$. *Checked by:* `check_dm` in `scratch/check.py`: DM: d_t a_g + (1-delta_a) d_t phi (0<phi<1) = 0

### S8. Exact conservation

The balances are divergence laws in $\dot m=\partial_tm_t$ and $\dot e=\partial_te_t$; integrating over $\Omega$ leaves vanishing boundary fluxes, with clamps active or not. Dropping $H_g$ would break it (0.2 $w\rho_v$ in a test path).

$$
\frac{d\mathcal M}{dt}=-\oint\psi\mathbf J\cdot\boldsymbol\nu=0,\ \frac{d\mathcal E}{dt}=-\oint\mathbf F_E\cdot\boldsymbol\nu=0
$$

*Uses:* S4, S6, A6. *Operation:* divergence theorem. *Checked by:* `check_cons` in `scratch/check.py`: CONS: closed 1D int d_x F = 0 ; mismatch of unclamped rate -0.2000

### S9. Latent heat identity

Subtracting $L_{sub}\dot m$ leaves sensible heat with the ice latent source, so $\mathcal E$ includes latent heat.

$$
\dot e-L_{sub}\dot m=\dot C_t-L_{sub}\rho_i(w\partial_t\phi+\phi\dot w)
$$

*Uses:* S4, S6. *Operation:* subtract. *Checked by:* `check_cons` in `scratch/check.py`: CONS: identity residual = 0

### S10. C_g from T_0

Ideal gas at $p$, $M_a$ times $c_a$; range 1907.9 to 1349.1 J m$^{-3}$K$^{-1}$.

$$
C_g=\frac{c_apM_a}{N_Ak_BT_0}
$$

*Uses:* given, A1. *Operation:* ideal-gas law. *Checked by:* `check_cg` in `scratch/check.py`: CG: 193.15 K: 1907.9, 200.0 K: 1842.5, 273.15 K: 1349.1

### S11. R_ref, n_rho, eps_rho

S071 S9 target; $n_\rho=100\in[100,167.2]$.

$$
\epsilon_\rho=\frac{d_0(T_0)}{n_\rho R_{ref}},\ R_{ref}=L_y/2
$$

*Uses:* given, A3. *Operation:* substitute. *Checked by:* `check_rref` in `scratch/check.py`: RREF: eps_rho 5.54e-07..3.92e-07 ; n_rho in [100, 167.2]

### S12. c_g = 30

Normalization $g(1)-g(0)=1$.

$$
c_g=30,\ \int_0^130p^2(1-p)^2\ln p\,dp=-47/60
$$

*Uses:* given. *Operation:* integrate. *Checked by:* `check_g30` in `scratch/check.py`: G30: c_g = 30 ; int ln p = -47/60

### S13. a_k closed form

$\int\mathrm{sech}^6\ln\cosh=188/225-(16/15)\ln2$ gives $\hat K$ exactly.

$$
a_k=\frac{\ln2}{\sqrt2}-\frac{\ln2-47/60}{\sqrt2}=\frac{47}{60\sqrt2}
$$

*Uses:* S12. *Operation:* parity and $dB_n/dn$. *Checked by:* `check_ak` in `scratch/check.py`: AK: a_k = 0.5539003119 vs 47/(60 sqrt2) = 0.5539003119

### S14. delta_w, delta_a ranges

S087 S6/S7 bounds re-evaluated.

$$
2.2\times10^{-11}\le\delta_w\le10^{-5},\ 3.3\times10^{-7}\le\delta_a\le2.03\times10^{-5}
$$

*Uses:* A3, A4. *Operation:* substitute. *Checked by:* `check_dwda` in `scratch/check.py`: DWDA: delta_a in [3.316e-07, 2.030e-05]

### S15. eps_v range

Undershoot below $\epsilon_\rho$ needs $\epsilon_v\ge Q_{cap}d_0/\ell_{k,min}$.

$$
0.0172\le\epsilon_v=0.02\le0.9982
$$

*Uses:* S11, A5. *Operation:* solve inequality. *Checked by:* `check_epsv` in `scratch/check.py`: EPSV: eps_v in [0.0172, 0.99823] ; e_neg = 4.781e-07

### S16. Q fit coefficients

Fitted in S049 S5; no closed form; residual 3.8e-4; not recomputed.

$$
Q_{cap}=Q(0.5)=1.2660
$$

*Uses:* given. *Operation:* restate. *Checked by:* `check_epsv` in `scratch/check.py`: Q(s_cap) = 1.26596

### S17. kappa_gmax with units

$\kappa_{g,max}=1/R_{g,min}$ as a symbol in m$^{-1}$.

$$
\kappa_{g,max}=1/R_{g,min},\ \ell_s=\sqrt{2\delta_g/\kappa_{g,max}}=0.6124\,\mu m
$$

*Uses:* A3, A4. *Operation:* substitute. *Checked by:* `check_ells` in `scratch/check.py`: ELLS: kappa = 400000 m^-1 ; ell_s = 0.6124 um ; m = 4.0825

### S18. x_leak, ell_leak

Root of the S049 S9 leak law; $\ell_{leak}=x_{leak}\xi_g\le b_{min}$.

$$
\ell_{leak}=15.614\,\xi_g=2.342\,\mu m
$$

*Uses:* S17. *Operation:* root. *Checked by:* `check_xleak` in `scratch/check.py`: XLEAK: x_leak = 15.6140 ; ell_leak = 2.3421 um

### S19. ell_thin closed form

Solving $e^{u}/2=\cosh(u-c)$ exactly.

$$
\ell_{thin}=2\delta_g-\ell_s\ln(e^{\delta_g/\ell_s}-1)=1.398\,\mu m
$$

*Uses:* S17. *Operation:* solve. *Checked by:* `check_thin` in `scratch/check.py`: THIN: root 1.39801 um ; closed form 1.39801 um

### S20. J_k

S042 jump integrals are elementary.

$$
J_k=\ln(k_i/k_a)/\sqrt2
$$

*Uses:* given. *Operation:* partial fractions. *Checked by:* `check_jk` in `scratch/check.py`: JK: 3.35209260406 ; eta-quad matches

### S21. G_g quadrature

S042 S11 reduces to one quadrature $I_\kappa$, error below 1e-30.

$$
G_g=(47/60+I_\kappa)/\sqrt2=3.36120802
$$

*Uses:* S12. *Operation:* quadrature. *Checked by:* `check_gg` in `scratch/check.py`: GG: G_g = 3.36120802372 ; G_g + G_i = 7.89e-31

### S22. m_ra closed form

S043 S13 integral is elementary; $\delta_w$ changes it by 2.6e-7.

$$
m_{ra}=\ln\frac{k_a+k_r}{2k_a}+\frac{k_a}{k_r}\ln\frac{k_a+k_r}{2k_r}
$$

*Uses:* given. *Operation:* integrate. *Checked by:* `check_mra` in `scratch/check.py`: MRA: quadrature 3.75318304345 = closed form

### S23. c_ang closed form

Second-moment expansion of the S048 S7 kernel average.

$$
c_{ang}=(\pi^2-6)\ln2/12=0.2235171
$$

*Uses:* given. *Operation:* expansion. *Checked by:* `check_cang` in `scratch/check.py`: CANG: a=0.02: 0.22350 ; a=1: 0.20485

### S24. Units

pint check of every term; no dimensional symbol equals a bare number.

$$
[\kappa_{g,max}]=\mathrm m^{-1},\ [\dot m]=\mathrm{kg\,m^{-3}s^{-1}}
$$

*Uses:* S1, S17. *Operation:* pint. *Checked by:* `check_units` in `scratch/check.py`: UNITS: all entries consistent, no FAIL

### S25. Collected result

Entries 1-58 equal zero, 59-74 are ranges and all hold.

$$
(R_1..R_{58})=0,\ (R_{59}..R_{74})\le0
$$

*Uses:* S8, S9, S10, S23. *Operation:* collect. *Checked by:* `check_result` in `scratch/check.py`: RESULT: entries 74 ; chars 3990 ; undeclared [] ; failing []

## Result

$$
\begin{aligned}&(A):\ \partial_t\psi_s=0,\ \dot w=(1-\delta_w)S_m'\partial_t\psi_s=0,\ \dot a_g=-(1-\delta_a)H_g\partial_t\phi,\ \dot m=\dot w(\rho_i\phi+a_g\rho_v)+w(\rho_i\partial_t\phi+a_g\partial_t\rho_v+\rho_v\dot a_g)=\partial_tm_t,\\&\dot C_t=C\partial_tT+(T-T_0)\big[\dot w(\rho_ic_i\phi+C_g(1-\phi)-\rho_rc_r)+w(\rho_ic_i-C_g)\partial_t\phi\big],\ \dot e=\dot C_t+L_{sub}(\dot wa_g\rho_v+w\rho_v\dot a_g+wa_g\partial_t\rho_v)=\partial_te_t,\\&\dot m+\nabla\cdot(\psi\mathbf J)=0,\ \dot e+\nabla\cdot(-k\nabla T+L_{sub}\psi\mathbf J)=0,\ \dot e-L_{sub}\dot m=\dot C_t-L_{sub}\rho_i\partial_t(w\phi);\\&(B):\ C_g=\frac{c_ap M_a}{N_Ak_BT_0},\ R_{ref}=\tfrac{L_y}2,\ n_\rho=100,\ c_g=30,\ a_k=\tfrac{47}{60\sqrt2},\ \epsilon_v=0.02,\ \kappa_{g,max}=\tfrac1{R_{g,min}},\ \ell_{thin}=2\delta_g-\ell_s\ln(e^{\delta_g/\ell_s}-1),\\&\ell_{leak}=x_{leak}\xi_g,\ J_k=\tfrac{\ln(k_i/k_a)}{\sqrt2},\ G_g=\tfrac{47/60+I_\kappa}{\sqrt2},\ m_{ra}=\ln\tfrac{k_a+k_r}{2k_a}+\tfrac{k_a}{k_r}\ln\tfrac{k_a+k_r}{2k_r},\ c_{ang}=\tfrac{(\pi^2-6)\ln2}{12};\ 1\text{-}58=0,\ 59\text{-}74\le0\end{aligned}
$$

Graded SymPy form:

```
(w_wt(x, y, z, t) - (delta_w + (1 - delta_w)*S_sh(x, y, z, t)), a_g(x, y, z, t) - (delta_a + (1 - delta_a)*Min(Max(1 - phi(x, y, z, t), 0), 1)), C_v(x, y, z, t) - (c_i*rho_i*w_wt(x, y, z, t)*phi(x, y, z, t) + C_g*w_wt(x, y, z, t)*(1 - phi(x, y, z, t)) + c_r*rho_r*(1 - w_wt(x, y, z, t))), m_t(x, y, z, t) - w_wt(x, y, z, t)*(rho_i*phi(x, y, z, t) + a_g(x, y, z, t)*rho_v(x, y, z, t)), C_v_t(x, y, z, t) - C_v(x, y, z, t)*(T(x, y, z, t) - T_0), e_t(x, y, z, t) - (C_v_t(x, y, z, t) + L_sub*w_wt(x, y, z, t)*a_g(x, y, z, t)*rho_v(x, y, z, t)), Derivative(psi_s(x, y, z, t), t), w_dt(x, y, z, t) - (1 - delta_w)*dS_sh(x, y, z, t)*Derivative(psi_s(x, y, z, t), t), H_g(x, y, z, t)*Derivative(phi(x, y, z, t), t) + Derivative(Min(Max(1 - phi(x, y, z, t), 0), 1), t), da_g(x, y, z, t) + (1 - delta_a)*H_g(x, y, z, t)*Derivative(phi(x, y, z, t), t), dm_dt(x, y, z, t) - (w_dt(x, y, z, t)*(rho_i*phi(x, y, z, t) + a_g(x, y, z, t)*rho_v(x, y, z, t)) + w_wt(x, y, z, t)*(rho_i*Derivative(phi(x, y, z, t), t) + a_g(x, y, z, t)*Derivative(rho_v(x, y, z, t), t) + rho_v(x, y, z, t)*da_g(x, y, z, t))), dC_dt(x, y, z, t) - (C_v(x, y, z, t)*Derivative(T(x, y, z, t), t) + (T(x, y, z, t) - T_0)*(w_dt(x, y, z, t)*(c_i*rho_i*phi(x, y, z, t) + C_g*(1 - phi(x, y, z, t)) - c_r*rho_r) + w_wt(x, y, z, t)*(c_i*rho_i - C_g)*Derivative(phi(x, y, z, t), t))), de_dt(x, y, z, t) - (dC_dt(x, y, z, t) + L_sub*(w_dt(x, y, z, t)*a_g(x, y, z, t)*rho_v(x, y, z, t) + w_wt(x, y, z, t)*rho_v(x, y, z, t)*da_g(x, y, z, t) + w_wt(x, y, z, t)*a_g(x, y, z, t)*Derivative(rho_v(x, y, z, t), t))), dm_dt(x, y, z, t) - Derivative(m_t(x, y, z, t), t), dC_dt(x, y, z, t) - Derivative(C_v_t(x, y, z, t), t), de_dt(x, y, z, t) - Derivative(e_t(x, y, z, t), t), dm_dt(x, y, z, t) + Derivative(S_sh(x, y, z, t)*J_x(x, y, z, t), x) + Derivative(S_sh(x, y, z, t)*J_y(x, y, z, t), y) + Derivative(S_sh(x, y, z, t)*J_z(x, y, z, t), z), de_dt(x, y, z, t) + Derivative(L_sub*S_sh(x, y, z, t)*J_x(x, y, z, t) - k_v(x, y, z, t)*Derivative(T(x, y, z, t), x), x) + Derivative(L_sub*S_sh(x, y, z, t)*J_y(x, y, z, t) - k_v(x, y, z, t)*Derivative(T(x, y, z, t), y), y) + Derivative(L_sub*S_sh(x, y, z, t)*J_z(x, y, z, t) - k_v(x, y, z, t)*Derivative(T(x, y, z, t), z), z), de_dt(x, y, z, t) - L_sub*dm_dt(x, y, z, t) - (dC_dt(x, y, z, t) - L_sub*rho_i*(w_wt(x, y, z, t)*Derivative(phi(x, y, z, t), t) + phi(x, y, z, t)*w_dt(x, y, z, t))), C_g - c_a*p_a*M_a/(N_A*k_B*T_0), R_ref - L_y/2, n_rho - 100, eps_rho - gamma_iv*m_w/(rho_i*k_B*T_0*n_rho*R_ref), c_g - 30, F_hat - log(2)/2**(1/2), K_hat - (log(2) - 47/60)/2**(1/2), a_k - (F_hat - K_hat), a_e - (a_k - pi*delta_a/4), delta_w - 1/10**6, delta_a - 1/10**5, eps_v - 1/50, q_2 - 1.9582, q_4 + 7.5986, q_6 - 24.7965, q_8 + 34.8477, s_cap - 1/2, Q_cap - (1 + q_2*s_cap**2 + q_4*s_cap**4 + q_6*s_cap**6 + q_8*s_cap**8), h_m - L_x/600, W - h_m, xi_g - h_m, kappa_gmax - 1/R_gmin, delta_g - h_m/2, ell_s - (2*delta_g/kappa_gmax)**(1/2), m_sh - ell_s/xi_g, B_m - 1.31818, x_leak*2**(m_sh - 1)*exp(-x_leak/2)/(m_sh*B_m) - eps_leak, ell_leak - x_leak*xi_g, ell_thin - (2*delta_g - ell_s*log(exp(delta_g/ell_s) - 1)), J_k - log(k_i/k_a)/2**(1/2), G_g - (47/60 + I_kap)/2**(1/2), I_kap - 3.97013264, m_ra - (log((k_a + k_r)/(2*k_a)) + k_a*log((k_a + k_r)/(2*k_r))/k_r), c_ang - (pi**2 - 6)*log(2)/12, eps_mach - 2**(-52), ln_t - log(2**(1/2)/delta_a**(3/2)), c_t - 2**(1/2)*W*ln_t, ell_kmax - (2*pi*m_w/(k_B*T_hi))**(1/2)*D_v(T_hi)/alpha_cmin, ell_kmin - (2*pi*m_w/(k_B*T_lo))**(1/2)*D_v(T_lo), 100 - n_rho, n_rho - d_0(T_lo)*rho_vs(T_lo)/(R_ref*eps_mach*rho_i), delta_w - 1/10**5, eps_mach/delta_a - delta_w, delta_a - eps_leak*(ell_p - c_t)/(ell_p + 2*ell_kmax), delta_a - W/(n_rho*R_ref), eps_mach*rho_i/rho_vs(T_lo) - delta_a, Q_cap*d_0(T_lo)/ell_kmin - eps_v, eps_v - (1 - eps_chi**(1/2)*d_0(T_lo)/W), xi_g - ell_s, ell_leak - b_min, ell_thin - b_min, W - eps_q*ell_T/(2*J_k*(1 - k_a/k_i)), W - eps_q*ell_T/(2*G_g), xi_g - eps_q*ell_T/(2*m_ra), c_ang*cos_theta**2*W**2*chi_c/(eps_th*sin_theta) - xi_g)
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Discrete-time conservation | The continuous equations conserve exactly. The chain-rule form conserves only to $O(\Delta t)$ in discrete time, so the generator should form the difference of $m_t$ and $e_t$ between steps. |
| $T$-dependence of $C_g$ within a run | At most 0.5% of the gas sensible heat over 1 K. |
| $\delta_w$ floor in $m_{ra}$ | Relative change of $2.6\times10^{-7}$. |
| Rounding of $I_\kappa$, $B_m$ and the $q$'s | Below $10^{-5}$ relative, plus the $3.8\times10^{-4}$ fit residual of $Q$. |

## Questions

- {'to': 'foreman', 'text': 'The model generator should form the storage terms as the difference of m_t and e_t between time steps, which conserves exactly in discrete time. If it uses the chain-rule forms instead, it must keep H_g; dropping it breaks conservation where the a_g clamp is active. Which form will it use?'}
- {'to': 'foreman', 'text': "The result uses log, exp and pi, which are on the brief's model-format function list. If the grader accepts only Min, Max and Derivative, I can replace those closed forms with their numbers."}

