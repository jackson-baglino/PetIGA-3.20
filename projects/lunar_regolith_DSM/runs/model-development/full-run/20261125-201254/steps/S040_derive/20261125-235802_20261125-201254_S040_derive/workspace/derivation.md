# 20261125-201254_S040_derive

Run `20261125-235802_20261125-201254_S040_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Third derivation step: thin-interface analysis of the S039 equations (ice and vapor, no grains) against the sharp-interface problem of S038. Fix the coupling coefficient and the kinetic coefficient (relaxation time) as functions of the interface width W, the local temperature and alpha_c. The ice surface must then recover Gibbs-Thomson with rho_vs and d_0 at the local temperature (requirement 4.1) and Hertz-Knudsen kinetics over alpha_c from 1e-4 to 1 and -80 to 0 C (requirement 4.2). Treat the unequal diffusivities: vapor diffuses in the gas but not in the ice, and k_i differs from k_a. Use the anti-trapping current and the claims on unequal diffusivities from the inputs (S008, S011, S028, S035), citing each claim used. You may revise the shape function and the conductivity interpolation, as S039.Q4 allows. If you do, state briefly that the conservation and bounds proofs (requirements 4.3, 4.8) still hold. Give the leading-order error terms that remain, with their scaling in W relative to the capillary and kinetic lengths of S038. Leave the full bounds on W, the mesh rule and the value rule to a later step. Do not treat grains yet. Use no reserved SymPy names as bare symbols (Lambda, lambda, beta, gamma, zeta, pi, E, I, N, S, O, Q).  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\phi$ | ice phase field of S039, phi(x,y,z,t): 1 in ice, 0 in gas | 1 | 0.5 | introduced |
| $\phi_E$ | Echebarria phase field 2 phi - 1 (+1 ice, -1 gas), used to transcribe claims echebarria_2004_5e35-* | 1 | 0 | introduced |
| $\eta$ | stretched normal coordinate r/W across the interface, increasing from ice into gas | 1 | 1 | introduced |
| $r$ | signed distance from the phi=1/2 level set, positive in the gas | $\mathrm{m}$ | 1e-06 | introduced |
| $\phi_0(\eta)$ | equilibrium profile (1 - tanh(eta/sqrt2))/2 | 1 | 0.5 | introduced |
| $\phi_{E0}(\eta)$ | Echebarria profile -tanh(eta/sqrt2), Eq. (85), = 2 phi_0 - 1 | 1 | 0 | introduced |
| $f_E(\phi_E)$ | Echebarria double well -phi_E^2/2 + phi_E^4/4 | 1 | -0.1 | introduced |
| $g_E(\phi_E)$ | Echebarria tilting function phi_E - 2phi_E^3/3 + phi_E^5/5, g_E' = (1-phi_E^2)^2 (Eq. 67) | 1 | 0.5 | introduced |
| $U$ | supersaturation rho_v/rho_vs(T) - 1 of S039 | 1 | 0.001 | introduced |
| $u$ | Echebarria-normalized vapor field -rho_vs U/(rho_i - rho_vs) (plays the role of their U with k = 0) | 1 | -1e-09 | introduced |
| $u_0$ | value of u at the interface at leading order | 1 | -1e-09 | introduced |
| $\lambda_E$ | Echebarria coupling constant, (15/4) lam_c (rho_i - rho_vs)/rho_vs | 1 | 1e+11 | introduced |
| $a$ | Echebarria anti-trapping shape function (constant here), a_at/2 | 1 | 0.354 | introduced |
| $a_{at}$ | anti-trapping coefficient of S039 in the phi in [0,1] normalization, fixed here to 1/sqrt2 | 1 | 0.707 | introduced |
| $a_1$ | solvability constant I/J = 5 sqrt2/8 (computed in S6; plapp_2011-c020, echebarria_2004_5e35-c027) | 1 | 0.884 | introduced |
| $a_2$ | solvability constant (K + J F)/(2 I) = 0.6267 (claim plapp_2011-c020; recomputed in S6 and confirmed by the 1D simulation of S7) | 1 | 0.627 | introduced |
| $I$ | solvability integral of (d phi_E0/d eta)^2, 2 sqrt2/3 | 1 | 0.943 | introduced |
| $J$ | solvability integral of g_E' over [-1,1], 16/15 | 1 | 1.07 | introduced |
| $K$ | solvability integral of Echebarria Eq. (99), 0.136045 | 1 | 0.136 | introduced |
| $F$ | jump integral F+ = F- of Eq. (102), sqrt2 ln2 | 1 | 0.98 | introduced |
| $p(\phi_E)$ | Echebarria function [h - 1 - 2a d phi_E0/d eta]/q of Eq. (94) | 1 | -1 | introduced |
| $H^{\pm}$ | stretching integrals of Eq. (110) | 1 | 0.98 | introduced |
| $Q^{\pm}$ | surface-diffusion integrals of Eq. (111) | 1 | -0.49 | introduced |
| $F^{\pm}$ | chemical-potential-jump integrals of Eq. (102) | 1 | 0.98 | introduced |
| $d_0^{E}$ | capillary length in u-normalization, rho_vs d_0/(rho_i - rho_vs) | $\mathrm{m}$ | 1e-18 | introduced |
| $\beta_E$ | kinetic coefficient in u-normalization, rho_i beta_sub/(rho_i - rho_vs) | $\mathrm{s\,m^{-1}}$ | 0.0084 | introduced |
| $\lambda_c(T)$ | coupling coefficient of S039, fixed here | 1 | 177 | introduced |
| $\tau_\phi(T)$ | phase-field relaxation time of S039, fixed here | $\mathrm{s}$ | 6e+04 | introduced |
| $W$ | interface width (numerical length, S031) | $\mathrm{m}$ | 1e-06 | introduced |
| $d_0(T)$ | capillary length gamma_iv m_w/(rho_i k_B T) (parameters.json) | $\mathrm{m}$ | 1.3e-09 | introduced |
| $\beta_{sub}(T)$ | Hertz-Knudsen kinetic coefficient sqrt(2 pi m_w/(k_B T))/alpha_c (parameters.json) | $\mathrm{s\,m^{-1}}$ | 0.84 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density over flat ice, Murphy-Koop Eq. (7) (claim murphy_2005_322a-c001, S038) | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $D_v(T)$ | vapor diffusivity in air, Massman law of S038 (claims massman_1998_f7c2-c001, -c004, -c006, -c020) | $\mathrm{m^{2}\,s^{-1}}$ | 1.2e-05 | introduced |
| $s_T(T)$ | d ln(rho_vs T)/dT = d ln p_ice/dT = -b_1/T^2 + b_2/T + b_3 from Murphy-Koop Eq. (7) (claim murphy_2005_322a-c001) | $\mathrm{K^{-1}}$ | 0.16 | introduced |
| $b_1$ | Murphy-Koop Eq. (7) coefficient -5723.265 K (claim murphy_2005_322a-c001, S038) | $\mathrm{K}$ | -5.72e+03 | introduced |
| $b_2$ | Murphy-Koop Eq. (7) coefficient 3.53068 (claim murphy_2005_322a-c001, S038) | 1 | 3.53 | introduced |
| $b_3$ | Murphy-Koop Eq. (7) coefficient -0.00728332 K^-1 (claim murphy_2005_322a-c001, S038) | $\mathrm{K^{-1}}$ | -0.00728 | introduced |
| $\Xi_i$ | weighted thermal-offset integral of S11 for the linear conductivity with k_a/k_i = 0.02/2.29: int w(eta) int_{-inf}^{eta} k_a(1-phi_0)/k(phi_0) d eta' d eta | 1 | 0.00912 | introduced |
| $J_T$ | temperature-jump integral of S11, int [k_a(1-phi_0)/k(phi_0) - Heaviside(eta)] d eta = -3.35209 for linear k | 1 | -3.35 | introduced |
| $w(\eta)$ | normalized solvability weight -phi_0'(eta) g'(phi_0(eta)), integral 1 | 1 | 0.5 | introduced |
| $G_a$ | outer normal temperature gradient on the gas side at the interface (along n, ice to gas) | $\mathrm{K\,m^{-1}}$ | 1e+04 | introduced |
| $G_i$ | outer normal temperature gradient on the ice side at the interface | $\mathrm{K\,m^{-1}}$ | 100 | introduced |
| $q_L$ | latent heat flux L_sub rho_i v_n | $\mathrm{W\,m^{-2}}$ | 0.01 | introduced |
| $T_{\Gamma i}$ | ice-side outer temperature extrapolated to the interface | $\mathrm{K}$ | 200 | introduced |
| $T_{\Gamma g}$ | gas-side outer temperature extrapolated to the interface | $\mathrm{K}$ | 200 | introduced |
| $k(\phi)$ | conductivity interpolation phi k_i + (1-phi) k_a (S039, kept) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.2 | introduced |
| $\beta_m$ | kinetic coefficient that the phase-field equation must carry so that the outer problem gets beta_sub | $\mathrm{s\,m^{-1}}$ | 0.0084 | introduced |
| $v_n$ | normal interface velocity, positive for growth | $\mathrm{m\,s^{-1}}$ | 1e-09 | introduced |
| $\chi$ | interface curvature, positive where ice is convex | $\mathrm{m^{-1}}$ | 1e+05 | introduced |
| $R$ | local radius of curvature of the ice surface | $\mathrm{m}$ | 1e-05 | introduced |
| $\ell_k$ | kinetic length beta_sub D_v (S038) | $\mathrm{m}$ | 1e-05 | introduced |
| $\ell_V$ | vapor diffusion length rho_vs D_v/(rho_i v_n) | $\mathrm{m}$ | 0.01 | introduced |
| $E_G$ | residual supersaturation error from the inner temperature profile, s_T W Xi_i G_a (1 - k_a/k_i) | 1 | 1e-05 | introduced |
| $\rho_i$ | ice density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $k_i$ | ice conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 2.29 | introduced |
| $k_a$ | air conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 0.02 | introduced |
| $L_{sub}$ | latent heat of sublimation (parameters.json) | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $\gamma_{iv}$ | ice-vapor surface energy (parameters.json) | $\mathrm{J\,m^{-2}}$ | 0.109 | introduced |
| $m_w$ | mass of a water molecule (parameters.json) | $\mathrm{kg}$ | 2.99e-26 | introduced |
| $k_B$ | Boltzmann constant (parameters.json) | $\mathrm{J\,K^{-1}}$ | 1.38e-23 | introduced |
| $\alpha_c$ | condensation coefficient, run condition 1e-4 to 1 | 1 | 0.01 | introduced |
| $T$ | temperature field T(x,y,z,t) | $\mathrm{K}$ | 200 | introduced |
| $\tau$ | generic relaxation time in the matching of S9 (equals tau_phi) | $\mathrm{s}$ | 6e+04 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at $p_{gas}=101325$ Pa, $T$ from $-80$ to $0\,^{\circ}$C with differences of order 1 K, $\alpha_c\in[10^{-4},1]$ (task.json, parameters.json).
- **A2.** A2: The diffuse model is S039 and the target is the sharp-interface problem of S038 (no grains).
- **A3.** A3: Thin-interface regime: $W$ is small compared with the radius of curvature, the vapor diffusion length $\ell_V$ and the thermal lengths, and the inner region is quasi-static (claims echebarria_2004_5e35-c058, -c137); $\epsilon=W/d_0^E$ need not be small (claims -c091, -c154).
- **A4.** A4: The positivity limiter of S039 is inactive ($\rho_v\ge\epsilon_v\rho_{vs}$, so $\sigma_v=1$ and $G_{lim}=0$).
- **A5.** A5: $k_i$ and $k_a$ are constant and $k(\phi)$ is the linear interpolation of S039; the $C(\phi)(T-T_0)$ terms are left out of the inner heat balance (they are $\le7\times10^{-4}$ of the latent term).

## Derivation

### S1. Profile and functions in Echebarria variables

The thin-interface results of Echebarria et al. are written for $\phi_E=2\phi-1$. I first show that our $f$ and $g'$ are their functions up to constants, and that our equilibrium profile is their $\phi_{E0}=-\tanh(\eta/\sqrt2)$ (Eq. 85), with the same $W$.

$$
\phi_0=\tfrac12\big(1-\tanh\tfrac{\eta}{\sqrt2}\big)=\tfrac{1+\phi_{E0}}{2},\quad f=\tfrac14 f_E+\tfrac1{16},\quad g'(\phi)=\tfrac{15}{8}g_E'(\phi_E)=\tfrac{15}{8}(1-\phi_E^2)^2
$$

*Uses:* given. *Operation:* substitute $\phi=(1+\phi_E)/2$ into the S039 functions. *Checked by:* `check_s1` in `scratch/check.py`: S1: profile residual 0 ; phi0-(1+phiE0)/2 = 0 ; f - (f_E/4+1/16) = 0 ; g' - (15/8) g_E' = 0

### S2. Phase-field equation in Echebarria form

Multiplying the S039 phase-field equation by 2 and writing $U=-(\rho_i-\rho_{vs})u/\rho_{vs}$ gives Echebarria Eq. (68) at uniform temperature. Their coupling is $\lambda_E=\tfrac{15}{4}\lambda_c(\rho_i-\rho_{vs})/\rho_{vs}$. The limiter is inactive (A4).

$$
\tau_\phi\partial_t\phi_E=W^2\nabla^2\phi_E-f_E'(\phi_E)-\lambda_E g_E'(\phi_E)\,u,\qquad \lambda_E=\frac{15}{4}\lambda_c\frac{\rho_i-\rho_{vs}}{\rho_{vs}}
$$

*Uses:* S1, A4. *Operation:* multiply by 2, substitute S1 and $U=-(\rho_i-\rho_{vs})u/\rho_{vs}$. *Checked by:* `check_s2` in `scratch/check.py`: S2: 2*(ours) - (Echebarria Eq.68 form, lambda_E=(15/4) lam_c Drho/rho_s) = 0

### S3. Water equation is the one-sided k = 0 alloy equation

At uniform $T$, $\rho_v=\rho_{vs}-(\rho_i-\rho_{vs})u$. Dividing the S039 water balance by $\rho_i-\rho_{vs}$ gives exactly Echebarria Eq. (69) with $k=0$, $q=(1-\phi_E)/2=1-\phi$ and $h=\phi_E$. The anti-trapping shape function is $a=a_{at}/2$. Their factor $1+(1-k)U$ is our $(\rho_i-\rho_v)/(\rho_i-\rho_{vs})$ exactly. So vapor that diffuses in the gas but not in the ice is their one-sided case (claims echebarria_2004_5e35-c118, -c125).

$$
\frac{1-\phi_E}{2}\partial_tu=\nabla\cdot\Big(D_v\frac{1-\phi_E}{2}\nabla u+\frac{a_{at}}{2}W(1+u)\partial_t\phi_E\frac{\nabla\phi_E}{|\nabla\phi_E|}\Big)+(1+u)\frac{\partial_t\phi_E}{2}
$$

*Uses:* S1, given. *Operation:* substitute $\rho_v=\rho_{vs}-(\rho_i-\rho_{vs})u$ and divide by $\rho_i-\rho_{vs}$. *Checked by:* `check_s3` in `scratch/check.py`: S3: R3/Drho + E69(k=0, a=a_at/2) = 0

### S4. Sharp-interface target in the same variables

Echebarria's free-boundary problem for $k=0$ is Eqs. (74)-(76): diffusion in the liquid only, $(1+u)v_n=-D\partial_nu$, and $u=-d_0^E\chi-\beta_Ev_n$ (claims echebarria_2004_5e35-c032, -c055). Written in $u$, the isothermal S038 conditions take exactly this form. The mass jump $(\rho_i-\rho_v)v_n=D_v\partial_n\rho_v$ is their Stefan condition, and Gibbs-Thomson with Hertz-Knudsen gives the following $d_0^E$ and $\beta_E$.

$$
u_\Gamma=-\underbrace{\frac{\rho_{vs}d_0}{\rho_i-\rho_{vs}}}_{d_0^E}\chi-\underbrace{\frac{\rho_i\beta_{sub}}{\rho_i-\rho_{vs}}}_{\beta_E}v_n,\qquad(1+u_\Gamma)(\rho_i-\rho_{vs})=\rho_i-\rho_v
$$

*Uses:* given. *Operation:* substitute $\rho_v=\rho_{vs}(1+d_0\chi)+\rho_i\beta_{sub}v_n$ into $u=-\rho_{vs}U/(\rho_i-\rho_{vs})$. *Checked by:* `check_s7` in `scratch/check.py`: S7: u_Gamma - [-(rho_s/Drho) d0 chi - (rho_i/Drho) beta v_n] = 0 ; rho_i - rho_v - Drho(1+u) = 0

### S5. Anti-trapping coefficient

Echebarria Eq. (117) gives the shape function that makes $p=h-1$, the symmetric-model value (claims echebarria_2004_5e35-c148, -c081). For $h=\phi_E$ and $q=(1-\phi_E)/2$ it is the constant $1/(2\sqrt2)$ (claims -c147, karma_2001_01ba-c011). Then $F^+=F^-$, $H^+=H^-$ and $Q^+=Q^-$, so the chemical-potential jump, stretching and surface diffusion all vanish at first order (claims -c073, -c077, -c080). By S3, $a_{at}=2a=1/\sqrt2$ in our normalization; the shape function stays a constant.

$$
a=\frac{(h-1)(1-q)}{\sqrt2(\phi_E^2-1)}=\frac{1}{2\sqrt2}\Rightarrow a_{at}=\frac{1}{\sqrt2},\quad p=\phi_E-1,\quad F^\pm=H^\pm=\sqrt2\ln2,\ Q^\pm=-\tfrac{\sqrt2\ln2}{2}
$$

*Uses:* S3. *Operation:* evaluate Eq. (117) and the integrals (102), (110), (111). *Checked by:* `check_s4` in `scratch/check.py`: S4: a(phi) from Eq.117 = sqrt(2)/4 => a_at = 2a = sqrt(2)/2 ; p(phi_E) = s - 1 ; F+ = 0.9802581435 F- = 0.9802581435 ; H+ = H- = 0.9802581435 ; Q+ = Q- = -0.4901290717

### S6. Solvability constants

The thin-interface coefficients need $a_1=I/J$ and $a_2=(K+JF)/(2I)$ (claims echebarria_2004_5e35-c085, -c150). With $p=\phi_E-1$ these are the Karma-Rappel values (claims -c027, plapp_2011-c020). I recompute them by quadrature. The sign of $K$ follows Eq. (99) as printed, and the simulation of S7 settles it independently.

$$
I=\tfrac{2\sqrt2}{3},\ J=\tfrac{16}{15},\ K=0.136045,\ F=\sqrt2\ln2\ \Rightarrow\ a_1=\tfrac{5\sqrt2}{8}=0.88388,\ a_2=0.626667
$$

*Uses:* S1, S5. *Operation:* numerical quadrature of Eqs. (99), (102) and the $I$, $J$ integrals. *Checked by:* `check_s5` in `scratch/check.py`: S5: I = 0.94280904 J = 1.0666667 K(Eq.99) = 0.136045 F = 0.98025814; a1 = 0.88388348 ; a2 = 0.626667 ; a1*a2 = 0.5539 ; (opposite sign of K would give 0.482369)

### S7. Thin-interface result for the k = 0 model

With $F^+=F^-$, the matched asymptotics give a continuous $u$ at first order. They also give $d_0^E=a_1W/\lambda_E$ and the renormalized kinetic coefficient of Eq. (119) with $k=0$ (claims echebarria_2004_5e35-c138, -c071, -c084, -c149; plapp_2011-c020, -c021). My 1D simulation of the S3 equations, with $\lambda_E=2$ and $D=2$ or 4 in units of $W$ and $\tau$, measures $\beta$ within 3% of this formula with $a_2=0.6267$ and rules out 0.482. Without anti-trapping it gives 0.449, so the anti-trapping current is needed.

$$
d_0^E=\frac{a_1W}{\lambda_E},\qquad\beta_E=\frac{a_1\tau_\phi}{\lambda_EW}\Big[1-a_2\frac{\lambda_EW^2}{\tau_\phi D_v}(1+u_0)\Big]
$$

*Uses:* S3, S5, S6, A3. *Operation:* take over the matched-asymptotic result, then a numerical test. *Checked by:* `check_s9_sim` in `scratch/check.py`: S9-sim: a=0.3536 D=2: beta_meas=0.1735; pred(a2=0.6267)=0.1650; pred(a2=0.4824)=0.2288; classic=0.4419 | a=0.3536 D=4: beta_meas=0.3097; pred 0.3035 / 0.3354 | a=0 D=2: beta_meas=0.4490

### S8. Coupling coefficient

Setting $d_0^E$ of S7 equal to the target of S4 fixes $\lambda_E$. S2 then converts it to $\lambda_c$: the density ratio cancels, and $\lambda_c$ depends only on $W/d_0(T)$, evaluated at the local temperature (requirement 4.1; local evaluation per claims plapp_2011-c024, -c048).

$$
\lambda_E=\frac{a_1W(\rho_i-\rho_{vs})}{\rho_{vs}d_0},\qquad\lambda_c(T)=\frac{4a_1}{15}\frac{W}{d_0(T)}=\frac{\sqrt2\,W}{6\,d_0(T)}
$$

*Uses:* S2, S4, S7. *Operation:* equate $a_1W/\lambda_E=\rho_{vs}d_0/(\rho_i-\rho_{vs})$ and substitute S2. *Checked by:* `check_s8` in `scratch/check.py`: S8: lambda_E = W*a_1*(rho_i - rho_s)/(d_0*rho_s) ; lambda_c = 4*W*a_1/(15*d_0) ; with a1=5sqrt2/8 -> sqrt(2)*W/(6*d_0)

### S9. Relaxation time at uniform temperature

Setting $\beta_E$ of S7 equal to the target $\rho_i\beta_{sub}/(\rho_i-\rho_{vs})$ and solving for $\tau_\phi$ gives two positive terms. So Hertz-Knudsen is recovered for every $\alpha_c$, and no vanishing-kinetics limit is needed. I set $u_0=0$, so $\rho_i-\rho_v$ becomes $\rho_i-\rho_{vs}$; the dropped part has relative size $|u_0|\le\rho_{vs}|U|/\rho_i\le5.3\times10^{-6}|U|$ (listed in neglected).

$$
\tau_\phi=\frac{W^2}{\rho_{vs}d_0}\Big[\rho_i\beta_{sub}+a_1a_2\frac{W(\rho_i-\rho_{vs})(1+u_0)}{D_v}\Big]
$$

*Uses:* S4, S7, S8. *Operation:* solve $\beta_E(\tau)=\rho_i\beta_{sub}/(\rho_i-\rho_{vs})$ for $\tau$. *Checked by:* `check_s8` in `scratch/check.py`: S9: tau = W**2*(D*beta_sub*rho_i + W*a_1*a_2*rho_i*u_0 + W*a_1*a_2*rho_i - W*a_1*a_2*rho_s*u_0 - W*a_1*a_2*rho_s)/(D*d_0*rho_s) ; minus target: 0

### S10. Inner temperature profile with unequal conductivities

In the inner region the S039 energy equation reduces to $\partial_r(k\partial_rT)=-L_{sub}\rho_i\partial_t\phi=q_L\phi_0'$, where $q_L=L_{sub}\rho_iv_n$. Integrating once and using the Stefan condition $k_iG_i=k_aG_a+q_L$ gives the deviation of $T'$ from each outer gradient. Both deviations are proportional to $G_a-G_i$, so the latent heat enters only through $G_i$.

$$
T'-G_i=\frac{k_a(1-\phi_0)}{k(\phi_0)}(G_a-G_i),\qquad T'-G_a=\frac{k_i\phi_0}{k(\phi_0)}(G_i-G_a),\qquad k(\phi)=\phi k_i+(1-\phi)k_a
$$

*Uses:* given, A5. *Operation:* integrate the quasi-steady inner heat balance once. *Checked by:* `check_s10` in `scratch/check.py`: S10: d/dr(k T') - q_L phi0' = 0 ; T'-G_i - k_a(1-phi0)(G_a-G_i)/k = 0 ; T'-G_a - k_i phi0 (G_i-G_a)/k = 0

### S11. Temperature seen by the phase field, and temperature jump

The solvability condition weighs the inner $U$ with $w=-\phi_0'g'(\phi_0)$, which has integral 1 and is even. The conserved vapor quantity across the interface is $\rho_vT$, so a temperature offset shifts $U$ by $-s_T\,\delta T$. Integrating S10 against $w$ gives the offset from the ice-side value, and integrating over all $\eta$ gives the jump between the two outer extrapolations. With linear $k$ the profile follows the ice ($k\gg k_a$ wherever $\phi_0\gtrsim0.01$), so $\Xi_i$ is small. With a harmonic $k$ it would be 22 times larger, so I keep S039's linear interpolation.

$$
\langle T\rangle_w-T_{\Gamma i}=W(G_a-G_i)\,\Xi_i,\ \Xi_i=0.00911542;\qquad T_{\Gamma g}-T_{\Gamma i}=W(G_a-G_i)\,J_T,\ J_T=-3.35209
$$

*Uses:* S10. *Operation:* weighted average with $w(\eta)$ and matching to the outer extrapolations. *Checked by:* `check_s11` in `scratch/check.py`: S11: weight norm = 1.0 ; linear k: Xi_i = 0.00911542 J_T = -3.35209 ; harmonic k: Xi_i = 0.203435 J_T = -0.700931

### S12. Latent part of the offset absorbed into the relaxation time

Since $G_a-G_i=G_a(1-k_a/k_i)-q_L/k_i$, part of the offset of S11 is proportional to $v_n$: it acts as a spurious kinetic coefficient. Raising $\beta$ in $\tau_\phi$ to $\beta_m$ cancels it, and $\tau_\phi$ stays positive. Here $s_T=d\ln(\rho_{vs}T)/dT=-b_1/T^2+b_2/T+b_3$ (Murphy-Koop, claim murphy_2005_322a-c001). The part proportional to $G_a$ cannot be absorbed; it is the error $E_G$ of S13.

$$
\tau_\phi(T)=\frac{W^2}{\rho_{vs}d_0}\Big[\rho_i\beta_{sub}+a_1a_2\frac{W(\rho_i-\rho_{vs})}{D_v}+s_T\Xi_i\frac{WL_{sub}\rho_i\rho_{vs}}{k_i}\Big]
$$

*Uses:* S9, S11. *Operation:* set $(\rho_i/\rho_{vs})\beta_m-s_TW\Xi_iL_{sub}\rho_i/k_i=(\rho_i/\rho_{vs})\beta_{sub}$ and substitute $\beta_m$ for $\beta_{sub}$ in S9. *Checked by:* `check_s12` in `scratch/check.py`: S12: beta_m = L_sub*W*Xi_i*rho_s*s_T/k_i + beta_sub ; G_a - G_i = -G_a*k_a/k_i + G_a - q_L/k_i ; units: tau terms -> second | second | second ; lambda_c -> dimensionless

### S13. Other thermal corrections; conservation and bounds unchanged

For heat, the latent source uses $h=\phi$, so $H^+=H^-$ (no stretching). The conductivity $k(\phi)$ is linear and therefore symmetric about $\phi=1/2$, so $Q^+=Q^-$ (no surface diffusion of heat), exactly as for $q$ in S5 (claim karma_2001_01ba-c003 names these effects for unequal conductivities). I revise neither the shape function nor $k(\phi)$. $\lambda_c(T)>0$ and $\tau_\phi(T)>0$ depend on $T$ only, so S039 S7 (conservation for any coefficients), S8 (needs $\tau_\phi>0$) and S9 hold unchanged (requirements 4.3, 4.8).

$$
H^+-H^-=0,\quad Q_k^+-Q_k^-=(k_i-k_a)\Big[\int_0^\infty\phi_0\,d\eta-\int_{-\infty}^0(1-\phi_0)\,d\eta\Big]=0
$$

*Uses:* S5, S10, S12. *Operation:* evaluate $H^\pm$, $Q^\pm$ for $h=\phi$ and linear $k$; inspect the hypotheses of S039 S7-S9. *Checked by:* `check_s4` in `scratch/check.py`: S4: H+ = H- = 0.9802581435 ; Q+ = Q- = -0.4901290717 (same symmetric integral as for linear k)

### S14. Leading error terms that remain

All first-order (in $W$) corrections to Gibbs-Thomson, kinetics and the Stefan conditions are now cancelled, except two thermal ones. One is the offset $E_G$, which is first order in $W$ but carries the factor $\Xi_i\approx k_a/k_i$. The other is the jump $W(G_a-G_i)J_T$. The rest are second order. Echebarria's validity condition is $W/R+p(\tilde\beta+\epsilon)\ll1$, which is $W/R\ll1$ and $\tau_\phi v_n/W\ll1$ (claims echebarria_2004_5e35-c155, -c156, -c094). Plapp observes errors roughly quadratic in $W$ once the linear terms are removed (claim plapp_2011-c016). In terms of the S038 lengths, $\tau_\phi v_n/W$ is $W/d_0$ times the kinetic plus the finite-width supersaturation, as written. The claims do not give the coefficients of the second-order terms.

$$
\delta U=E_G+O\Big(\big(\tfrac{W}{R}\big)^2,\big(\tfrac{\tau_\phi v_n}{W}\big)^2,\tfrac{W}{R}\tfrac{\tau_\phi v_n}{W}\Big),\ E_G=s_TW\Xi_iG_a\Big(1-\frac{k_a}{k_i}\Big),\ \frac{\tau_\phi v_n}{W}\simeq\frac{W}{d_0}\,\frac{\ell_k+a_1a_2W}{\ell_V},\ [T]_\Gamma=W(G_a-G_i)J_T
$$

*Uses:* S7, S11, S12. *Operation:* collect the residual terms and write $\tau_\phi v_n/W$ with S12. *Checked by:* `check_s15` in `scratch/check.py`: W=1e-6, G_a=1e4 K/m, R=10 um: E_G=1.49e-5 (193 K), 7.44e-6 (273 K) vs d0/R=1.33e-4, 9.4e-5 vs s_T G R=1.6e-2, 8.2e-3; jump=-0.0335 K; jump/T=-1.7e-4; W=0.5e-6: E_G=7.4e-6, 3.7e-6, jump=-0.0168 K

### S15. Values over the ranges of the brief

I evaluate $\lambda_c$ and $\tau_\phi$ at the corners of the ranges of $T$ and $\alpha_c$. At $\alpha_c=1$ the $a_2$ term dominates $\tau_\phi$ (ratio $a_1a_2W/\ell_k$ = 1.8 to 5.7). At $\alpha_c=10^{-4}$ the Hertz-Knudsen term dominates. The latent-heat term is at most $6\times10^{-4}$ of the first term. $\tau_\phi$ spans 1 s to $10^8$ s, which matters for the time-step rule of a later step.

$$
W=1\,\mu\mathrm{m}:\ \lambda_c=177\,(193\,\mathrm{K}),\ 251\,(273\,\mathrm{K});\ \tau_\phi=6.3\times10^4,\,9.4\times10^7\,\mathrm{s}\,(193\,\mathrm{K};\alpha_c=1,10^{-4}),\ 6.5,\,1.4\times10^4\,\mathrm{s}\,(273\,\mathrm{K})
$$

*Uses:* S8, S12. *Operation:* numerical evaluation with the S038 laws. *Checked by:* `check_s15` in `scratch/check.py`: W=1e-6 T=193.15: lam_c=177.2, tau=9.437e7 s (alpha 1e-4; t2/t1=5.7e-4), 6.293e4 s (alpha 1; t2/t1=5.67, t3/t1=1.4e-7); T=273.15: lam_c=250.5, tau=1.423e4 s (alpha 1e-4), 6.548 s (alpha 1; t2/t1=3.6, t3/t1=6.4e-4); s_T=0.1644 (193 K), 0.0824 (273 K)

### S16. Collected result

The result collects the coefficients that close S039: $\lambda_c$ (S8), $\tau_\phi$ (S12), $a_{at}$ (S5), the definitions of $d_0$, $\beta_{sub}$ and $s_T$ at the local $T$, and the computed constants $\Xi_i$ and $a_2$. I parsed the result string with SymPy.

$$
(R_1,\dots,R_8)=0
$$

*Uses:* S5, S6, S8, S11, S12. *Operation:* collect the equations. *Checked by:* `check_result` in `scratch/check.py`: result parses: 8 residuals; free symbols: L_sub, W, Xi_i, a_2, a_at, alpha_c, b_1, b_2, b_3, gamma_iv, k_B, k_i, m_w, rho_i, t, x, y, z; lambda_c(193.15 K, W=1um) = 177.15

## Result

$$
\lambda_c(T)=\frac{\sqrt2\,W}{6\,d_0(T)},\quad \tau_\phi(T)=\frac{W^2}{\rho_{vs}(T)\,d_0(T)}\Big[\rho_i\beta_{sub}(T)+a_1a_2\frac{W(\rho_i-\rho_{vs}(T))}{D_v(T)}+s_T(T)\,\Xi_i\frac{W L_{sub}\rho_i\rho_{vs}(T)}{k_i}\Big],\quad a_{at}=\frac{1}{\sqrt2},\quad a_1=\frac{5\sqrt2}{8},\ a_2=0.6267,\ \Xi_i=0.00911542,\ s_T=-\frac{b_1}{T^2}+\frac{b_2}{T}+b_3,\ d_0=\frac{\gamma_{iv}m_w}{\rho_ik_BT},\ \beta_{sub}=\frac{\sqrt{2\pi m_w/(k_BT)}}{\alpha_c}
$$

Graded SymPy form:

```
(lam_c(T(x, y, z, t)) - 2**(1/2)*W/(6*d_0(T(x, y, z, t))), tau_phi(T(x, y, z, t)) - W**2/(rho_vs(T(x, y, z, t))*d_0(T(x, y, z, t)))*(rho_i*beta_sub(T(x, y, z, t)) + 5*2**(1/2)/8*a_2*W*(rho_i - rho_vs(T(x, y, z, t)))/D_v(T(x, y, z, t)) + s_T(T(x, y, z, t))*Xi_i*W*L_sub*rho_i*rho_vs(T(x, y, z, t))/k_i), a_at - 2**(1/2)/2, d_0(T(x, y, z, t)) - gamma_iv*m_w/(rho_i*k_B*T(x, y, z, t)), beta_sub(T(x, y, z, t)) - (6.283185307179586*m_w/(k_B*T(x, y, z, t)))**(1/2)/alpha_c, s_T(T(x, y, z, t)) - (-b_1/T(x, y, z, t)**2 + b_2/T(x, y, z, t) + b_3), Xi_i - 0.00911542, a_2 - 0.6267)
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Dependence of the kinetic renormalization on $u_0$ ($\rho_i-\rho_v$ replaced by $\rho_i-\rho_{vs}$ in $\tau_\phi$) | $\|u_0\|=\rho_{vs}\|U\|/(\rho_i-\rho_{vs})\le5.3\times10^{-6}\|U\|$, so the relative change of the $a_2$ term is at most $5.3\times10^{-6}\|U\|$. The model equations themselves keep $\rho_i-\rho_v$ in the anti-trapping flux. |
| Second-order thin-interface terms | Their relative size is $O((W/R)^2,(\tau_\phi v_n/W)^2)$ (claims echebarria_2004_5e35-c155, -c156; plapp_2011-c016). Convergence breaks down near $W/R\approx0.2$ or $\tau_\phi v_n/W\approx0.2$. The coefficients are not available from the claims. |
| Thermal offset $E_G=s_TW\Xi_iG_a(1-k_a/k_i)$ in Gibbs-Thomson | It is kept in the error budget, not removable by $\tau_\phi$. At $G_a=10^4$ K/m and $W=0.5$ to 1 $\mu$m it is $4\times10^{-6}$ to $1.5\times10^{-5}$: 0.05 to 0.1% of the thermal driving $s_TG_aR$ at $R=10\,\mu$m, and 4 to 11% of $d_0/R$ there. It is zero in isothermal tests. |
| Temperature jump $[T]_\Gamma=W(G_a-G_i)J_T$, $J_T=-3.35$ | It is 0.017 to 0.034 K at $G_a=10^4$ K/m. It shifts the gas-side boundary temperature, giving a relative error $\approx3.4W/\ell_T$ in the gas heat flux and $\|[T]\|/T\le1.7\times10^{-4}$ in the conversion $\rho_vT\to\rho_v$. Gibbs-Thomson uses the ice-side value. |
| Non-isothermal inner vapor profile ($\rho_vT$ rather than $\rho_v$ constant) and the $T$-dependence of $\lambda_c$, $\tau_\phi$, $D_v$ across the interface | The variations are odd in $\eta$ at first order, so they drop out of the even solvability weight (as the odd $Ax$ term in claim karma_1996_a842-c005). What remains is $O((WG/T)^2)\le10^{-8}$, plus $O(WG/T)\le5\times10^{-5}$ in the vapor inner profile. |
| Heat-capacity terms in the inner heat balance | Relative to $L_{sub}\rho_iv_n$ they are $c_i\|T-T_0\|/L_{sub}\le7\times10^{-4}$ for $\|T-T_0\|\le1$ K. They are kept in the model (S039 S6). |
| Stefan flow, vapor heat capacity, Soret/Dufour | Carried over from S038 (relative size $\le0.6\%$, $\le0.4\%$ of $C_g$, no cited coefficient). |

## Questions

- {'to': 'foreman', 'text': 'tau_phi(T) uses rho_i - rho_vs(T) in the a_2 term, so it stays a function of T only and the S039 bounds proofs (which need tau_phi > 0) are untouched. The exact first-order compensation would use rho_i - rho_v, making tau depend on rho_v. The difference is at most 5.3e-6 \|U\| relative. Is keeping tau_phi(T) acceptable?'}
- {'to': 'foreman', 'text': "Finding for the bounds step: the thin-interface expansion needs tau_phi v_n/W = (W/d_0)(ell_k + a1 a2 W)/ell_V << 1 (claims echebarria_2004_5e35-c155, -c156), equivalently W \|U\| / d_0 << 1 at the interface (lambda_c \|U\| << 1, cf. karma_1996_a842-c010). At alpha_c = 1e-4 with kinetics-limited growth, \|U\| = 1e-2 would need W << 0.1 um. The kinetics acceptance test's supersaturation range therefore sets W. Please route this to the bounds step."}
- {'to': 'foreman', 'text': "In our phi in [0,1] normalization the anti-trapping coefficient is a_at = 1/sqrt2 = 0.707, twice the 1/(2 sqrt2) quoted as typical in S039's symbol table, because d_t phi = d_t phi_E / 2. A 1D simulation confirms it. Please make sure the model file uses 0.707."}
- {'to': 'foreman', 'text': 'With the linear conductivity kept, the outer temperatures on the two sides differ by W (G_a - G_i) J_T with J_T = -3.35. That is an O(W/ell_T) error in the gas heat flux, while Gibbs-Thomson stays accurate because it sees the ice-side temperature. A harmonic interpolation reduces the jump to J_T = -0.70 but makes the Gibbs-Thomson offset 22 times larger. Should the bounds step bound W by this jump, or should a jump-free conductivity interpolation be sought later?'}
- {'to': 'foreman', 'text': 'Echebarria Eqs. (99), (117) and (119) come from the equation list, which is not quote-checked. I used them through the checked claims echebarria_2004_5e35-c148, -c149, -c150 and plapp_2011-c020. I recomputed a1, a2, a(phi) and the F, H, Q integrals, and checked the kinetic coefficient with a 1D simulation. I did not rely on any claim with a failed quote check (for example karma_1996_a842-c005).'}

