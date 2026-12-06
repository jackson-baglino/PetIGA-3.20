# 20261125-201254_S049_derive

Run `20261126-045559_20261125-201254_S049_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Ninth derivation step: revise the bounds of S048 on three points. (1) S048.Q3: at alpha_c = 1e-3 the interface supersaturation times lambda_c (0.17-0.23) exceeds the about 0.05 needed for a 5% thin-interface error at the affordable W = 0.165 um. Before accepting a conflict, examine routes inside the model. The suspects: the choice of lambda_c and tau_phi in the kinetics-limited regime; whether the anti-trapping or grand-potential forms in the checked claims (S008, S011, S028, S035) reduce the error that scales with supersaturation times lambda_c; whether a higher-order thin-interface estimate shows the S041 limit is too conservative. For each route, give the error at T = 193, 233, 273 K and alpha_c = 1e-3 and 1, and say whether the 90 x 48 um sample then fits 4.10. If no route works, state the remaining error and its size. (2) S048.Q2: the binary pore_mask staircase. Revise the grain-smoothing attenuation (S043's is too optimistic). Find a way the model can smooth the mask itself, for example in one of its own fields, and give the wall-tilt error and the conditions on xi_g and h. (3) S048.Q1: add the S045.Q2 conditions (i)-(iii) where missing. For every condition, name the binding bound and check it against 4.10. Cite only claims whose quote checks passed; say which parts are your own. Checks must be fast and self-contained, use sample points only, and each step must name its own check function. Fit the derive_v3 schema. Use no reserved SymPy names.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $W$ | ice-gas interface width (numerical length, S031/S039) | $\mathrm{m}$ | 1.65e-07 | introduced |
| $h$ | mesh spacing (numerical length); 0.16518 um from the 4.10 budget (S048 S12) | $\mathrm{m}$ | 1.65e-07 | introduced |
| $\xi_g$ | width of the sharpened grain-wall indicator psi (numerical length, S043) | $\mathrm{m}$ | 1.18e-07 | introduced |
| $\ell_s$ | smoothing length of the field psi_s that filters pore_mask (new numerical length, this step) | $\mathrm{m}$ | 6.43e-07 | introduced |
| $c_W$ | mesh-rule factor W >= c_W h (S048 S2) | 1 | 1 | introduced |
| $c_\xi$ | mesh-rule factor xi_g >= c_xi h, 0.7129 (S048 S2) | 1 | 0.713 | introduced |
| $\epsilon_\chi$ | allowed (W chi)^2 thin-interface error (S048) | 1 | 0.04 | introduced |
| $R_{min}$ | smallest ice radius of curvature to be represented | $\mathrm{m}$ | 2.5e-06 | introduced |
| $s_\lambda$ | largest allowed interface tilt lam_c U_i: 0.1730 for a 5% speed error without the U-dependent tau_phi (S3), s_cap = 0.5 with it (S5) | 1 | 0.5 | introduced |
| $s_{cap}$ | clip of the tilt in the U-dependent tau_phi factor and range of the Q fit | 1 | 0.5 | introduced |
| $\gamma_{iv}$ | ice-vapor surface energy (parameters.json) | $\mathrm{J\,m^{-2}}$ | 0.109 | introduced |
| $m_w$ | mass of a water molecule (parameters.json) | $\mathrm{kg}$ | 2.99e-26 | introduced |
| $\rho_i$ | ice density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $k_B$ | Boltzmann constant (parameters.json) | $\mathrm{J\,K^{-1}}$ | 1.38e-23 | introduced |
| $T_{hi}$ | highest temperature of a simulation, where d_0 is smallest | $\mathrm{K}$ | 273 | introduced |
| $U_{i,max}$ | largest interface supersaturation in a simulation (0.0080 expected in the 4.10 sample at alpha_c = 1e-3) | 1 | 0.008 | introduced |
| $\epsilon_q$ | allowed relative heat or vapor flux error across a gas layer | 1 | 0.05 | introduced |
| $\ell_T$ | thinnest gas layer carrying the heat or vapor flux of a test | $\mathrm{m}$ | 1e-05 | introduced |
| $J_k$ | jump coefficient ln(k_i/k_a)/sqrt2 = 3.352 (S042) | 1 | 3.35 | introduced |
| $k_a$ | thermal conductivity of air (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 0.02 | introduced |
| $k_i$ | thermal conductivity of ice (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 2.29 | introduced |
| $G_g$ | gas-gradient coefficient 3.3612 of the Gibbs-Thomson temperature offset (S042) | 1 | 3.36 | introduced |
| $m_{ra}$ | grain-air interface-resistance coefficient 3.7532 (S043), unchanged for a flat wall after sharpening | 1 | 3.75 | introduced |
| $b_{min}$ | thickness of the thinnest grain, grain neck or pore throat | $\mathrm{m}$ | 5e-06 | introduced |
| $x_{leak}$ | root x of (x/m) 2^(m-1) e^(-x/2)/B_m = eps_leak; 11.8687 at m = 1 (S043/S048), 17.486 at m = 5.457 | 1 | 17.5 | introduced |
| $\epsilon_{leak}$ | allowed leak conductance through a grain relative to a gas gap | 1 | 0.01 | introduced |
| $\epsilon_c$ | allowed relative error of an ice-grain contact length (S047) | 1 | 0.1 | introduced |
| $\ell_c$ | smallest ice-grain contact length to be represented | $\mathrm{m}$ | 7e-06 | introduced |
| $\theta$ | prescribed Young contact angle (run condition) | 1 | 0.349 | introduced |
| $\sin\theta$ | sine of the contact angle | 1 | 0.342 | introduced |
| $\cos\theta$ | cosine of the contact angle | 1 | 0.94 | introduced |
| $\chi_c$ | curvature of the ice surface at the contact line | $\mathrm{m^{-1}}$ | 2e+05 | introduced |
| $\epsilon_\theta$ | allowed contact-angle error (2 degrees) | 1 | 0.0349 | introduced |
| $C_Y$ | Yu-trend angle-error coefficient 0.5848 (S048 S8) | 1 | 0.585 | introduced |
| $\epsilon_\kappa$ | allowed relative wall-curvature correction xi_g kappa_g (S046 A3 condition) | 1 | 0.05 | introduced |
| $\kappa_{g,max}$ | largest grain-surface curvature (sum of principal curvatures; 1/R in 2D, 2/R for a sphere) | $\mathrm{m^{-1}}$ | 4e+05 | introduced |
| $\kappa_g$ | local grain-surface curvature (sum of principal curvatures) | $\mathrm{m^{-1}}$ | 4e+05 | introduced |
| $h_{vox}$ | step height of the 0/1 staircase in pore_mask (h for a 0/1 nodal mask; 0 for an area-fraction or pre-smoothed mask) | $\mathrm{m}$ | 1.65e-07 | introduced |
| $A_{st}$ | coefficient of the isolated-step wall-tilt fit theta_st = A_st (h_vox/ell)^b_st, 0.5054 rad (S6, my numerics) | 1 | 0.505 | introduced |
| $b_{st}$ | exponent of the wall-tilt fit, 0.6801 (S6, my numerics) | 1 | 0.68 | introduced |
| $\epsilon_s$ | allowed wall-tilt error from the mask staircase (2 degrees) | 1 | 0.0349 | introduced |
| $\theta_{st}$ | largest tilt of the psi = 1/2 wall contour caused by the mask staircase | 1 | 0.2 | introduced |
| $\delta_g$ | allowed shift of the grain wall from smoothing (my choice h_vox/2: below the input resolution) | $\mathrm{m}$ | 8.26e-08 | introduced |
| $b_{th}(\ell_s,\delta_g)$ | smallest grain or pore thickness whose walls shift by at most delta_g: root of b/2 - ell_s arccosh(e^(b/(2 ell_s))/2) = delta_g, about ell_s ln(ell_s/delta_g) | $\mathrm{m}$ | 1.44e-06 | introduced |
| $\delta_w$ | storage-weight regularization of S043 | 1 | 1e-06 | introduced |
| $\delta_{max}$ | upper limit 1e-5 of delta_w (S048) | 1 | 1e-05 | introduced |
| $N_f$ | number of unknown fields (psi_s, phi_t, phi, rho_v, T); unchanged by this step | 1 | 5 | introduced |
| $L_x$ | sample length in x (90 um) | $\mathrm{m}$ | 9e-05 | introduced |
| $L_y$ | sample length in y (48 um) | $\mathrm{m}$ | 4.8e-05 | introduced |
| $N_u$ | unknown budget 8 x 100,000 | 1 | 8e+05 | introduced |
| $\phi$ | ice phase field phi(x,y,z,t) (S039) | 1 | 0.5 | introduced |
| $\rho_v$ | vapor density field rho_v(x,y,z,t) | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $T$ | temperature field T(x,y,z,t) | $\mathrm{K}$ | 200 | introduced |
| $\Phi(\eta)$ | travelling-wave profile of phi in the inner coordinate | 1 | 0.5 | introduced |
| $\eta$ | inner coordinate (x - v_n t)/W | 1 | 1 | introduced |
| $c$ | dimensionless interface speed tau_phi v_n / W | 1 | 0.9 | introduced |
| $s$ | interface tilt lam_c U_i | 1 | 0.2 | introduced |
| $I(s)$ | integral of Phi'^2 over eta for tilt s | 1 | 0.256 | introduced |
| $I_W$ | sqrt2/6, I(0) (S041) | 1 | 0.236 | introduced |
| $\delta_v$ | relative error of the interface speed against Hertz-Knudsen | 1 | -0.05 | introduced |
| $Q(s)$ | I(s)/I_W, fitted as 1 + 1.9582 s^2 - 7.5986 s^4 + 24.7965 s^6 - 34.8477 s^8 for \|s\| <= 0.5 | 1 | 1.09 | introduced |
| $\bar s$ | tilt lam_c U clipped to [-s_cap, s_cap] | 1 | 0.2 | introduced |
| $v_n$ | normal velocity of the ice surface | $\mathrm{m\,s^{-1}}$ | 1e-09 | introduced |
| $\tau_\phi(T,U)$ | phase-field relaxation time; S041 R2 value divided by Q(s_bar) | $\mathrm{s}$ | 2.6e+05 | introduced |
| $\tau_\phi^{S041}(T)$ | relaxation time of S041 R2 | $\mathrm{s}$ | 2.6e+05 | introduced |
| $\lambda_c(T)$ | coupling constant sqrt2 W/(6 d_0) (S041 R1) | 1 | 35 | introduced |
| $U$ | supersaturation rho_v/rho_vs(T) - 1 | 1 | 0.005 | introduced |
| $U_i$ | interface supersaturation | 1 | 0.005 | introduced |
| $d_0(T)$ | capillary length gamma_iv m_w/(rho_i k_B T) | $\mathrm{m}$ | 1.33e-09 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density over ice (S038 law; values from S048 S1) | $\mathrm{kg\,m^{-3}}$ | 0.00012 | introduced |
| $D_v(T)$ | vapor diffusivity in air (S038 law; values from S048 S1) | $\mathrm{m^{2}\,s^{-1}}$ | 1.6e-05 | introduced |
| $\beta_{sub}(T)$ | Hertz-Knudsen coefficient sqrt(2 pi m_w/(k_B T))/alpha_c | $\mathrm{s\,m^{-1}}$ | 8.4 | introduced |
| $\alpha_c$ | condensation coefficient (run condition) | 1 | 0.001 | introduced |
| $\ell_k$ | kinetic length beta_sub D_v | $\mathrm{m}$ | 0.00012 | introduced |
| $\ell_p$ | pore-scale diffusion distance between ice surfaces (S048 A5, 10 um) | $\mathrm{m}$ | 1e-05 | introduced |
| $\gamma_T$ | d ln rho_vs/dT (S048 S1) | $\mathrm{K^{-1}}$ | 0.109 | introduced |
| $\Delta T_p$ | temperature difference across one pore, 1 K x ell_p/90 um (S048 A5) | $\mathrm{K}$ | 0.111 | introduced |
| $f(\phi)$ | double well phi^2(1-phi)^2 (S039) | 1 | 0.06 | introduced |
| $g(\phi)$ | tilting function phi^3(10-15phi+6phi^2), g' = 30 phi^2(1-phi)^2 (S039) | 1 | 0.5 | introduced |
| $\mathbf J_{at}$ | anti-trapping water flux (S039) | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $P_m$ | supplied pore indicator pore_mask(x,y,z): nodal values used as quadratic B-spline coefficients | 1 | 1 | introduced |
| $\psi_s$ | smoothed pore indicator field psi_s(x,y,z,t), solution of psi_s - div(ell_s^2 grad psi_s) = P_m (replaces the S043 psi equation) | 1 | 1 | introduced |
| $\psi$ | sharpened wall indicator S_m(psi_s) used wherever S043/S046 use psi | 1 | 1 | introduced |
| $S_m(\psi_s)$ | pointwise sharpening 1/2(2min(psi_s,1/2))^m - 1/2(2-2max(psi_s,1/2))^m + 1/2 | 1 | 0.5 | introduced |
| $m$ | sharpening exponent ell_s/xi_g | 1 | 5.46 | introduced |
| $B_m$ | integral of sech^m over the real line, sqrt(pi) Gamma(m/2)/Gamma((m+1)/2) | 1 | 1.12 | introduced |
| $\Delta_g$ | shift of the psi_s = 1/2 contour on a curved grain wall | $\mathrm{m}$ | 9e-08 | introduced |
| $G_{leak}/G_{gap}$ | leak conductance through a grain relative to a gas gap of the same thickness | 1 | 1e-07 | introduced |
| $x$ | grain thickness in units of xi_g, b/xi_g | 1 | 17.5 | introduced |
| $b$ | thickness of a grain slab or pore slab | $\mathrm{m}$ | 5e-06 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from $-80$ to $0\,^\circ$C with differences of order 1 K; $\alpha_c\in[10^{-4},1]$ (expected $\ge10^{-3}$); $\theta$ from $20^\circ$ to $160^\circ$ (task.json, parameters.json).
- **A2.** A2: The S043 model, with the S041 coefficients, the S046 wetting term and the S048 bounds and value rule, is given. $\rho_{vs}$, $D_v$ and $\gamma_T$ at 193, 233 and 273 K are the S048 S1 numbers, because the S038 laws are not in my inputs.
- **A3.** A3: Planar, quasi-static, kinetics-limited ice surface away from grains: $U$ uniform across the interface to $O(Wv_n/D_v)$ (S041 S5-S6), with $T$ uniform across $W$ (S041 A2).
- **A4.** A4: The nodal values of pore_mask serve as coefficients of the quadratic B-spline basis. The staircase numerics are two-dimensional and periodic.
- **A5.** A5: Sample conditions of S048 A5 ($\ell_p=10\,\mu$m, 1 K per 90 $\mu$m). Tolerances, all my choices to be replaced by the test tolerances: $\epsilon_\lambda=\epsilon_q=0.05$, $\epsilon_c=0.1$, $\epsilon_\theta=\epsilon_s=2^\circ$, $\epsilon_\chi=0.04$, $\epsilon_{leak}=0.01$, $\epsilon_\kappa=0.05$, $\delta_g=h_{vox}/2$, $s_{cap}=0.5$, $\kappa_{g,max}=1/(2.5\,\mu\mathrm m)$ (2D, smallest grains 5 $\mu$m).

## Derivation

### S1. Interface tilt at the sample points

The coupling error depends on the tilt $s=\lambda_cU_i$ that the phase field feels at the ice surface. I evaluate it as S048 did: $\lambda_c$ from S041 R1 at $W=h$, and $U_i$ from the pore temperature difference of S048 A5, shared by kinetics and diffusion. $\rho_{vs}$, $D_v$ and $\gamma_T$ are the S048 S1 numbers.

$$
s=\lambda_cU_i,\ \lambda_c=\frac{\sqrt2W}{6d_0},\ U_i=\frac{\gamma_T\Delta T_p}{2}\frac{\ell_k}{\ell_k+\ell_p}\ \Rightarrow\ s=0.2339,\,0.1979,\,0.1712\ (\alpha_c=10^{-3}),\quad s=0.0025,\,0.0026,\,0.0028\ (\alpha_c=1)
$$

*Uses:* given, A2, A5. *Operation:* substitute S041 R1, S048 S1 and S048 A5 at $T=193,233,273$ K and $\alpha_c=10^{-3},1$. *Checked by:* `check_s1` in `scratch/check.py`: S1: T=193.15, a=0.001: ell_k=9.766e-05 m, U_i=7.993e-03, lam_c=29.26, s=0.2339 ; T=193.15, a=1: U_i=8.522e-05, s=0.0025 ; T=233.15, a=0.001: U_i=5.602e-03, lam_c=35.32, s=0.1979 ; a=1: s=0.0026 ; T=273.15, a=0.001: U_i=4.136e-03, lam_c=41.38, s=0.1712 ; a=1: s=0.0028

### S2. Exact planar kinetics-limited inner problem

Away from grains ($\psi=w=1$) the S043 phase-field equation is that of S039. When the surface is kinetics-limited, $U$ is uniform across the interface to $O(Wv_n/D_v)$ (S041 S5-S6), at most $2.3\times10^{-11}$ here. A flat surface moving at $v_n$ is then an exact travelling wave with a constant tilt. Multiplying by $\Phi'$ and integrating gives the speed exactly, and the symmetry $f'(1-\phi)=-f'(\phi)$, $g'(1-\phi)=g'(\phi)$ makes $I$ even in $s$. This is my own reduction.

$$
\Phi''+c\,\Phi'-f'(\Phi)+s\,g'(\Phi)=0,\quad c=\frac{\tau_\phi v_n}{W}\ \Rightarrow\ c\,I(s)=s,\quad I(s)=\int_{-\infty}^{\infty}\Phi'^2d\eta,\quad I(-s)=I(s)
$$

*Uses:* given, A3. *Operation:* substitute $\phi=\Phi((x-v_nt)/W)$ into S039 $R_2$; multiply by $\Phi'$ and integrate over $\eta$; map $\Phi\to1-\Phi(-\eta)$. *Checked by:* `check_s2` in `scratch/check.py`: S2: reduction residual = 0 ; d/deta E - Phi'(ODE) = 0 ; [-f+sg](0)-[-f+sg](1) = -s (=> c I = s) ; f'(1-p)+f'(p) = 0, g'(1-p)-g'(p) = 0 (=> I(-s) = I(s))

### S3. Route: higher-order estimate of the coupling error

S041 calibrated $\tau_\phi$ with $I=I_W$, so the speed error is $I_W/I(s)-1$. Solving the S2 boundary-value problem shows the error is $\approx-2s^2$, second order, not the first-order $\lambda_c|U_i|$ that S041 and S048 used. So the S041 limit is too conservative by about $1/(2s)$. Still, 5% allows only $s\le0.173$, so with the S041 $\tau_\phi$ the 4.10 sample at $\alpha_c=10^{-3}$ fits only at 273 K. Echebarria reports breakdown near $\tau V_n/W\sim0.2$ (claims echebarria_2004_5e35-c095, -c156), but that is the diffusion-coupled case with vanishing kinetics; here the planar relation is exact.

$$
\delta_v(s)=\frac{I_W}{I(s)}-1\approx-2s^2:\ -0.0808,\,-0.0623,\,-0.0491\ (193,233,273\,\mathrm K,\ \alpha_c=10^{-3}),\quad |\delta_v|\le1.5\times10^{-5}\ (\alpha_c=1),\quad s_\lambda(5\%)=0.1730
$$

*Uses:* S1, S2. *Operation:* solve the S2 travelling-wave problem (solve_bvp) and evaluate $\delta_v=I_W/I(s)-1$. *Checked by:* `check_s3` in `scratch/check.py`: S3: s=0.05: cI-s=-3.5e-15, dv/v=-0.0050, (dv/v)/s^2=-1.987 ; s=0.1: dv/v=-0.0189 ; s=0.171: dv/v=-0.0490 ; s=0.198: dv/v=-0.0624 ; s=0.234: dv/v=-0.0808 ; s=0.5: dv/v=-0.2101 ; s_lam(5%) = 0.1730

### S4. Route: anti-trapping and grand-potential forms

The anti-trapping current counteracts the trapping that a wide interface causes, an $O(Wv_n/D_v)$ effect (claims echebarria_2004_5e35-c001, karma_2001_01ba-c001). It enters only the vapor equation, and here $Wv_n/D_v\le2.3\times10^{-11}$, so it cannot change S2. In the grand-potential form the driving force is the difference of grand potentials (claims plapp_2011-c039, -c022). For dilute vapor this replaces $U$ by $\ln(1+U)$. S2 depends on the driving force only through $s$ at the interface, so the error changes by less than 0.5% of itself. Neither route reduces the error.

$$
s_{GP}=\lambda_c\ln(1+U_i):\ \delta_v=-0.0803,\,-0.0620,\,-0.0489;\qquad \frac{Wv_n}{D_v}=9\times10^{-15},\,9.5\times10^{-13},\,2.3\times10^{-11}
$$

*Uses:* S2, S3. *Operation:* evaluate S3 with $s_{GP}=\lambda_c\ln(1+U_i)$; compare $Wv_n/D_v$. *Checked by:* `check_s5` in `scratch/check.py`: S5: 193K: err(U)=-0.0808 err(ln(1+U))=-0.0803 Wv/D=9.0e-15 ; 233K: err(U)=-0.0623 err(ln(1+U))=-0.0620 Wv/D=9.5e-13 ; 273K: err(U)=-0.0491 err(ln(1+U))=-0.0489 Wv/D=2.3e-11

### S5. Route: a U-dependent relaxation time

$\lambda_c$ has no freedom: Gibbs-Thomson fixes it (S041 S11). $\tau_\phi$ can depend on $U$, as in Echebarria's $\tau=\tau_0[1+(1-k)U]$, used there for another purpose (claims echebarria_2004_5e35-c152, -c089). From S2, $v_n=Ws/(\tau_\phi I(s))$, so dividing the S041 $\tau_\phi$ by $Q=I/I_W$ gives exactly the linear Hertz-Knudsen law. $\tau_\phi$ stays positive, so the bounds of S039 S8 and the conservation of 4.3 are unaffected. The fit and the clip are my own. With this route the 4.10 sample fits at $W=h$ for $U_{i,max}\le0.0121$; the expected value is 0.0080.

$$
\tau_\phi(T,U)=\frac{\tau_\phi^{S041}(T)}{Q(\bar s)},\ \bar s=\min(\max(\lambda_cU,-s_{cap}),s_{cap}),\ Q(s)=1+1.9582s^2-7.5986s^4+24.7965s^6-34.8477s^8\ \Rightarrow\ |\delta_v|\le2.3\times10^{-4}\ (\alpha_c=10^{-3}),\ 5\times10^{-7}\ (\alpha_c=1)
$$

*Uses:* S2, S3, given. *Operation:* set $\tau_\phi=\tau_\phi^{S041}I_W/I(\bar s)$, least-squares fit of $Q$ in $s^2$, evaluate the residual error. *Checked by:* `check_s4` in `scratch/check.py`: S4: Q fit coef q2,q4,q6,q8 = 1.9582, -7.5986, 24.7965, -34.8477 ; max fit resid (off-grid) = 3.8e-04 ; 193K a=0.001: s=0.2339 errC=-8.08e-02 errB=+2.3e-04 ; 193K a=1: errB=-4.2e-07 ; 233K a=0.001: errC=-6.23e-02 errB=+3.9e-06 ; 233K a=1: errB=-4.6e-07 ; 273K a=0.001: errC=-4.91e-02 errB=-1.9e-04 ; 273K a=1: errB=-5.1e-07

### S6. Revised staircase attenuation: the isolated-step worst case

S048 kept only the fundamental harmonic of a tilted staircase. The contour kernel of $1/\sqrt{1+k^2\ell^2}$ is $K_0(|x|/\ell)/(\pi\ell)$, which is log-singular, so the worst case is a single one-voxel step on an almost mesh-aligned wall. The singularity is cut off only by the spline basis. I compute the exact screened-Poisson solution of the quadratic-spline field of a 0/1 nodal mask by FFT. At $\xi_g=0.713h$ the wall tilts by $31.5^\circ$, more than S048's $25.6^\circ$. With area fractions it tilts by only $2.1^\circ$. A 0/1 mask needs $\ell\approx51h_{vox}$ for $2^\circ$.

$$
\theta_{st}=31.5^\circ,26.6^\circ,17.8^\circ,11.4^\circ,7.0^\circ,5.3^\circ\ (\ell/h_{vox}=0.713,1,2,4,8,12),\quad\theta_{st}\approx A_{st}\Big(\frac{h_{vox}}{\ell}\Big)^{b_{st}},\ A_{st}=0.5054,\ b_{st}=0.6801
$$

*Uses:* given, A4. *Operation:* FFT solution of $\psi-\ell^2\nabla^2\psi=P_m$ for a stepped wall, tilted stripes and area-fraction stripes; power-law fit for $\ell\ge2h$. *Checked by:* `check_s6` in `scratch/check.py`: S6: area-fraction mask max tilt: l/h=0.7129:2.10 deg, l/h=3.89:0.36 deg ; 0/1 step at l=3.89h: 11.61 deg ; isolated-step tilt (deg) l/h=0.7129:31.46, 1:26.55, 2:17.83, 3:13.79, 4:11.40, 6:8.63, 8:7.04, 12:5.29 ; stripes max at l=0.713h: 26.70 ; fit tilt = 0.5054(h/l)^0.6801 (max dev 0.014) ; l/h for 2 deg: 50.9

### S7. Model-side smoothing in its own field, then sharpening

I replace the S043 $\psi$ equation: the field $\psi_s$ filters the mask with its own length $\ell_s$, and the indicator $\psi$ used everywhere is a pointwise, monotone sharpening of it. Level sets and gradient directions are preserved, so the staircase tilt is that of S6 at $\ell=\ell_s$. For a flat wall $S_m(\psi_s)$ is exactly the S043 profile of width $\xi_g$. So the S043-S048 flat-wall results (heat resistance, foot, angle, closing time) still hold, and no field is added. The wetting term uses $\nabla\psi=S_m'(\psi_s)\nabla\psi_s$. This construction is my own.

$$
\psi_s-\nabla\cdot(\ell_s^2\nabla\psi_s)=P_m,\quad\psi=S_m(\psi_s)=\tfrac12\big(2\min(\psi_s,\tfrac12)\big)^m-\tfrac12\big(2-2\max(\psi_s,\tfrac12)\big)^m+\tfrac12\ \Rightarrow\ \psi=\tfrac12e^{d/\xi_g}\ (d<0),\ 1-\tfrac12e^{-d/\xi_g}\ (d>0)
$$

*Uses:* S6, given. *Operation:* substitute $\psi_s=\tfrac12e^{d/\ell_s}$ and $1-\tfrac12e^{-d/\ell_s}$ into $S_m$ with $m=\ell_s/\xi_g$. *Checked by:* `check_s7` in `scratch/check.py`: S7: S(psi_s(d)) - xi_g profile: grain 0, pore 0 ; jump at 1/2: 0, slope jump: 0 ; Min/Max form max diff 1.1e-16 ; monotone True ; S(0)=0.0, S(1)=1.0

### S8. Costs of the smoothing length: curved walls and thin features

Smoothing moves the wall: on a curved grain the $\psi_s=\tfrac12$ contour moves toward the grain center by $\ell_s^2\kappa_g/2$ at leading order, the S043 surface shift with $\xi_g\to\ell_s$. The 2D-disc and 3D-sphere solutions confirm this, 12% higher at $\ell_s\kappa_g=0.26$. In a slab of thickness $b$ the walls move by about $\ell_se^{-b/\ell_s}$. Asking both shifts to stay below $\delta_g$ gives an upper bound on $\ell_s$ and a lower bound on the thickness of grains and pores.

$$
\Delta_g=\frac{\ell_s^2\kappa_g}{2}\big[1+O(\ell_s\kappa_g)\big]\le\delta_g\Rightarrow\ell_s\le\sqrt{2\delta_g/\kappa_{g,max}},\qquad b\ge b_{th}(\ell_s,\delta_g)\approx\ell_s\ln(\ell_s/\delta_g)
$$

*Uses:* S7, A5. *Operation:* exact modified-Bessel and slab solutions of the $\psi_s$ equation, solved for the contour. *Checked by:* `check_s8` in `scratch/check.py`: S8: R/l=4: 2D shift -0.1407 (k/2 = 0.1250), 3D -0.3007 (k/2 = 0.2500) ; R/l=8: 2D -0.0652 (0.0625), 3D -0.1348 (0.1250) ; R/l=16: 2D -0.0318 (0.0312), 3D -0.0647 (0.0625) ; slab: b/l=2: shift 0.1760 vs e^-b/l 0.1353 ; b/l=3: 0.0540 vs 0.0498 ; b/l=4: 0.0188 vs 0.0183

### S9. Leak through thin grains after sharpening; value of the smoothing length

Inside a grain slab $\psi_s=e^{-b/2\ell_s}\cosh(y/\ell_s)$, so $S_m=2^{m-1}e^{-b/2\xi_g}\cosh^m(y/\ell_s)$. The leak conductance $b/\int dy/\psi$ then gives the law below, which reduces to S043's $(x/\pi)e^{-x/2}$ at $m=1$. I take $\ell_s$ as large as S8 allows, which minimizes the tilt of S6. With $\delta_g=h/2$ and $\kappa_{g,max}=1/2.5\,\mu$m this gives $\ell_s=0.643\,\mu$m.

$$
\frac{G_{leak}}{G_{gap}}=\frac{x}{m}\frac{2^{m-1}e^{-x/2}}{B_m},\ x=\frac{b}{\xi_g},\ B_m=\frac{\sqrt\pi\,\Gamma(m/2)}{\Gamma((m+1)/2)};\quad\ell_s=\sqrt{\frac{2\delta_g}{\kappa_{g,max}}}=0.643\,\mu\mathrm m=3.89h,\ m=5.46,\ x_{leak}=17.49
$$

*Uses:* S7, S8, A5. *Operation:* integrate $1/S_m$ across the slab; set the S8 bound to equality; root of the leak law. *Checked by:* `check_s9` in `scratch/check.py`: S9: ell_s = 0.6426 um = 3.890 h ; m = 5.457 ; B_1 = 3.14159 (pi) ; B_m = 1.1231 ; x_leak(m=1) = 11.8687 (S048 11.8687) ; x_leak(m) = 17.4860 ; b_min >= 2.059 um ; b_th = 1.442 um

### S10. Every condition, its binding bound and the 4.10 check

S045.Q2 is not in my inputs, so I add the conditions that S046 recorded in its A3/A4. $W\chi\ll1$ is entry 1. $\kappa_g\xi_g\ll1$ is the new entry 12. $W\ll\xi_g$ is not needed, because S048 S7 bounds the angle for every $W$. $\delta_w\ll1$ is entry 17. The other entries are those of S048, with $s_\lambda$, the leak root and the new $\ell_s$ conditions revised here. I evaluate each at the value rule ($h=0.16518\,\mu$m, $W=h$, $\xi_g=0.7129h$, $\ell_s=3.89h$).

$$
\begin{aligned}&R_1:R_{min}\ge0.83\,\mu\mathrm m;\ R_2:U_{i,max}\le0.0042\ (\text{S3}),\ 0.0121\ (\text{S5})\ \text{vs}\ 0.0080;\ R_{3,4}:\ell_T\ge22.2\,\mu\mathrm m;\ R_6:\ell_T\ge17.7\,\mu\mathrm m;\ R_7:b_{min}\ge2.06\,\mu\mathrm m;\\&R_8:\ell_c\ge5.60\,\mu\mathrm m;\ R_{10}:\ell_c\ge5.77\,\mu\mathrm m;\ R_{12}:1/\kappa_{g,max}\ge2.36\,\mu\mathrm m;\ R_{14}:\theta_{st}=11.5^\circ\ (0/1),\ 0.36^\circ\ (\text{area fractions});\ R_{16}:b\ge1.44\,\mu\mathrm m\end{aligned}
$$

*Uses:* S3, S5, S6, S8, S9, given, A5. *Operation:* substitute the value rule and the 4.10 sample conditions into each entry. *Checked by:* `check_s10` in `scratch/check.py`: S10: U_i,max(a=1e-3) = 7.9927e-03 ; R1 curv (R_min>=): 0.826 um ; R2 coupling C (U_imax<=): 0.004168 ; R2 coupling B (U_imax<=): 0.01208 ; R3 heat W (ell_T>=): 21.955 um ; R4 GT W (ell_T>=): 22.209 um ; R6 heat xi (ell_T>=): 17.679 um ; R7 leak (b_min>=): 2.059 um ; R8 foot 20deg (ell_c>=): 5.603e-06 ; R10 Yu 20deg (ell_c>=): 5.768e-06 ; R12 kappa_g (R_gmin>=): 2.355 um ; R14 staircase 0/1 (deg at ell_s): 11.49 ; R16 thin feature (b_min>=): 1.442 um

### S11. Units of every entry

I check each side of each inequality with pint. Entries 1 to 16 are lengths in meters; $b_{th}$ is a length because it is built from $\ell_s$ and $\delta_g$. Entries 17 and 18 are dimensionless.

$$
[R_1]=\dots=[R_{16}]=\mathrm m,\qquad[R_{17}]=[R_{18}]=1
$$

*Uses:* S3, S5, S6, S8, S9, S10. *Operation:* pint unit evaluation of both terms of each entry. *Checked by:* `check_s11` in `scratch/check.py`: S11: R1:ok(m) R2:ok(m) R3:ok(m) R4:ok(m) R5:ok(m) R6:ok(m) R7:ok(m) R8:ok(m) R9:ok(m) R10:ok(m) R11:ok(m) R12:ok(m) R13:ok(m) R14:ok(m) R15:ok(m) R16:ok(m) R17:ok() R18:ok()

### S12. Collected bounds

The tuple collects every bound. Entries 1 to 4 bound $W$ from above and entry 5 is its mesh rule. Entries 6 to 13 bound $\xi_g$. Entries 14 to 16 bound $\ell_s$ and the thinnest feature. Entry 17 is $\delta_w$ and entry 18 the unknown budget. The check parses the string, confirms that every name is declared and none is reserved, and evaluates it with an area-fraction mask; all entries are then $\le0$. With a 0/1 mask ($h_{vox}=h$), only entry 14 fails, by $47h$.

$$
(R_1,\dots,R_{18})\le0,\qquad R_5=R_{11}=R_{15}=R_{18}=0\ \text{(value rule)}
$$

*Uses:* S5, S7, S8, S9, S10, S11. *Operation:* collect the inequalities. *Checked by:* `check_result` in `scratch/check.py`: RESULT: len 18 ; undeclared [] ; reserved [] ; values (AA mask h_vox=0, ell_T=25um, ell_c=7um, s_lam=0.5, 20 deg): -3.35e-07, -8.45e-08, -2.29e-08, -2.08e-08, 0, -4.88e-08, -1.68e-07, -5.09e-08, -2.75e-08, -2.51e-08, 0, -7.24e-09, -5.25e-07, -6.43e-07, -4.64e-24, -3.56e-06, -9e-06, 0.00121 ; lengths all <= 1e-12 m: True ; delta_w <= 0: True ; budget/N_u = 1.5e-09 (root-solver roundoff)

## Result

$$
\Big(W-\sqrt{\epsilon_\chi}R_{min},\ W-\frac{6s_\lambda\gamma_{iv}m_w}{\sqrt2\rho_ik_BT_{hi}U_{i,max}},\ W-\frac{\epsilon_q\ell_T}{2J_k(1-k_a/k_i)},\ W-\frac{\epsilon_q\ell_T}{2G_g},\ c_Wh-W,\ \xi_g-\frac{\epsilon_q\ell_T}{2m_{ra}},\ \xi_g-\frac{b_{min}}{x_{leak}},\ \xi_g-\frac{\epsilon_c\ell_c\sin\theta-0.4901W}{|\cos\theta|},\ \frac{0.2235\cos^2\theta\,W^2\chi_c}{\epsilon_\theta\sin\theta}-\xi_g,\ \xi_g-\frac{\epsilon_\theta\sin\theta\,\ell_c}{C_Y},\ c_\xi h-\xi_g,\ \xi_g-\frac{\epsilon_\kappa}{\kappa_{g,max}},\ \xi_g-\ell_s,\ h_{vox}\Big(\frac{A_{st}}{\epsilon_s}\Big)^{1/b_{st}}-\ell_s,\ \ell_s-\sqrt{\frac{2\delta_g}{\kappa_{g,max}}},\ b_{th}(\ell_s,\delta_g)-b_{min},\ \delta_w-\delta_{max},\ N_f\Big(\frac{L_x}{h}+2\Big)\Big(\frac{L_y}{h}+2\Big)-N_u\Big)\le0;\ \text{value rule: equality in entries 5, 11, 15, 18}
$$

Graded SymPy form:

```
(W - eps_chi**(1/2)*R_min, W - 6*s_lam*gamma_iv*m_w/(2**(1/2)*rho_i*k_B*T_hi*U_imax), W - eps_q*ell_T/(2*J_k*(1 - k_a/k_i)), W - eps_q*ell_T/(2*G_g), c_W*h_m - W, xi_g - eps_q*ell_T/(2*m_ra), xi_g - b_min/x_leak, xi_g - (eps_c*ell_c*sin_theta - 0.4901291*W)/(cos_theta**2)**(1/2), 0.2235172*cos_theta**2*W**2*chi_c/(eps_th*sin_theta) - xi_g, xi_g - eps_th*sin_theta*ell_c/C_Y, c_xi*h_m - xi_g, xi_g - eps_kg/kappa_gmax, xi_g - ell_s, h_vox*(A_st/eps_s)**(1/b_st) - ell_s, ell_s - (2*delta_g/kappa_gmax)**(1/2), b_th(ell_s, delta_g) - b_min, delta_w - delta_max, N_f*(L_x/h_m + 2)*(L_y/h_m + 2) - N_u)
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Curvature and diffusion cross-terms of the coupling error, $O(s\,W\chi)$ and $O(s\,Wv_n/D_v)$ | S2 is exact only for a flat, kinetics-limited surface. Cross terms are smaller than the S3 error by about $W\chi\le0.2$ (entry 1) and $Wv_n/D_v\le2\times10^{-11}$. At $\alpha_c=1$, $s\le0.003$, so all coupling corrections are $\le10^{-5}$. The kinetics test should confirm this. |
| Residual of the $Q(s)$ fit | At most $3.8\times10^{-4}$ relative to the speed for $\|s\|\le0.5$ (S5). |
| $O(\ell_s\kappa_g)$ correction of the wall shift | The exact disc solution gives a shift 12% above $\ell_s^2\kappa_g/2$ at $\ell_s\kappa_g=0.26$, i.e. 0.093 against 0.083 $\mu$m. For spheres in 3D, $\kappa_g=2/R$ doubles the shift; this is already in $\kappa_{g,max}$. |
| Three-dimensional staircases and slopes outside the sampled set | S6 uses 2D steps and nine tilted stripes. A 3D voxel corner has steps in two directions and may tilt the wall more, by a factor of order 1. |
| Averaging of the wall tilt by the ice interface | The tilt peak at a single step is narrower than $h$, and the ice interface ($W=h$) and the contact foot average over it. Averaging over a window of length $h$ lowered the tilt only by about 10-15% in my exploratory runs, so I take no credit for it. |
| Interpolation of $\rho_{vs}$, $D_v$ at 233 K | Taken from S048 S1, about 1-2%. $s$ scales with $U_i$, so $\delta_v$ changes by about 2-4% of itself. |
| Wall-clock limit of 4.10 | Cannot be estimated without the solver. The $U$-dependent $\tau_\phi$ adds one rational function per quadrature point. |

## Questions

- {'to': 'foreman', 'text': "Model-file changes from this step, for the model step to adopt or reject: (1) tau_phi(T, U) = tau_phi_S041(T) / Q(s_bar), with s_bar = Min(Max(lam_c (rho_v/rho_vs - 1), -0.5), 0.5) and Q(s) = 1 + 1.9582 s^2 - 7.5986 s^4 + 24.7965 s^6 - 34.8477 s^8. This removes the coupling error (8.1%, 6.2%, 4.9% at 193, 233, 273 K and alpha_c = 1e-3) down to the fit residual. (2) Replace the S043 psi equation by psi_s - div(ell_s^2 grad psi_s) = pore_mask, and use psi = S_m(psi_s) = 0.5 (2 Min(Max(psi_s,0), 0.5))^m - 0.5 (2 - 2 Max(Min(psi_s,1), 0.5))^m + 0.5, with m = ell_s/xi_g, wherever S043/S046 use psi. Use grad psi = S_m'(psi_s) grad psi_s in the wetting term. The number of fields stays 5. Value rule: ell_s = sqrt(2 delta_g / kappa_gmax) = 0.643 um."}
- {'to': 'foreman', 'text': 'S045.Q2 (i)-(iii) is still not in my inputs. As a stand-in I used the conditions S046 recorded in its A3/A4: W chi << 1 (entry 1), kappa_g xi_g << 1 (new entry 12, binding with a 6% margin for 5 um grains), W << xi_g (not needed, since S048 S7 holds for all W) and delta_w << 1 (entry 17). If S045.Q2 holds a different condition, please pass it to the bounds step.'}
- {'to': 'foreman', 'text': "Updated numbers for S048's open user question on pore_mask; please forward them with it if it is still unanswered. A 0/1 nodal mask tilts the grain wall by up to 31.5 deg at the current xi_g, not the 25 deg S048 gave. The worst case is a single voxel step on a nearly mesh-aligned wall. Smoothing inside the model (S7) brings this to about 11.5 deg at 5 um grains. Reaching 2 deg would need ell_s of about 51 h, which would erase small grains. An area-fraction (anti-aliased) mask gives 2.1 deg without the new smoothing and 0.36 deg with it. So contact-angle and ice-bridge tests on voxel geometry need area fractions or a pre-smoothed mask, or else analytic grains."}
- {'to': 'foreman', 'text': 'These still conflict with 4.10 at the value rule and need test geometry or a per-test h: heat and temperature-gradient layers must be at least 22.2 um (W) and 17.7 um (xi_g); contact lengths at least 5.8 um at 20 and 160 deg; grains at least 2.06 um thick (leak with m = 5.46); grains and pores at least 1.44 um wide. The coupling conflict of S048.Q3 is gone with the U-dependent tau_phi; without it the sample fits only at 273 K.'}
- {'to': 'foreman', 'text': 'Sources (all quote checks passed): echebarria_2004_5e35-c001, -c089, -c095, -c152, -c156; karma_2001_01ba-c001; plapp_2011-c022, -c039; plus the Yu claims carried over from S048. My own parts: the exact travelling-wave reduction and the even-in-s error (S2, S3), the U-dependent tau_phi and its fit (S5), the isolated-step staircase numerics and fit (S6), the smooth-then-sharpen construction (S7), the curvature, thin-feature and leak laws for it (S8, S9), and the tolerance choices delta_g = h/2, eps_kappa = 0.05, s_cap = 0.5.'}

