# 20261125-201254_S041_derive

Run `20261126-001717_20261125-201254_S041_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Retry of S040, made smaller. S040 failed because 2 of its 16 steps failed when rerun. Make every step's check function self-contained and confirm that each one reruns cleanly. Scope: the thin-interface analysis of the S039 equations (ice and vapor, no grains) against S038, for the vapor and phase-field coupling only. Fix the coupling coefficient and the kinetic coefficient (relaxation time) as functions of W, the local temperature and alpha_c. Gibbs-Thomson must then be recovered with rho_vs and d_0 at the local T (requirement 4.1), and Hertz-Knudsen kinetics over alpha_c from 1e-4 to 1 and -80 to 0 C (requirement 4.2). Include the anti-trapping current for vapor that diffuses in the gas but not in the ice, citing the checked claims used (S008, S011, S028, S035). Apply the recorded answers: tau_phi depends on T only, with its gap carried as a derived kinetics error (S040.Q1); state the anti-trapping coefficient explicitly in the phi in [0,1] normalization (S040.Q3); recompute a1, a2, the shape function and the F, H, Q integrals in rerun-checked steps, and use no claim whose quote check failed (S040.Q5). Keep the linear conductivity. Leave the heat-flux jump (S040.Q4) and the bounds on W (S040.Q2) to later steps, and only list the leading error terms with their scaling in W. No grains. Use no reserved SymPy names as bare symbols (Lambda, lambda, beta, gamma, zeta, pi, E, I, N, S, O, Q).  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\phi$ | ice phase field of S039, 1 in ice, 0 in gas, field phi(x,y,z,t) | 1 | 0.5 | introduced |
| $\rho_v$ | water vapor mass density, field rho_v(x,y,z,t) (S039) | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $T$ | temperature field T(x,y,z,t) (S039) | $\mathrm{K}$ | 200 | introduced |
| $W$ | diffuse-interface width (numerical length, S031/S039); bounds left to a later step | $\mathrm{m}$ | 7e-07 | introduced |
| $\lambda_c(T)$ | coupling constant of the S039 phase-field equation, fixed here as a function of the local T | 1 | 124 | introduced |
| $\tau_\phi(T)$ | phase-field relaxation time of S039, fixed here as a function of the local T only (S040.Q1) | $\mathrm{s}$ | 2e+04 | introduced |
| $a_{at}$ | anti-trapping coefficient in the phi in [0,1] normalization of S039 (S040.Q3); equals 2 times the 1/(2 sqrt2) of Karma 2001 and Echebarria 2004 (claims karma_2001_01ba-c011, echebarria_2004_5e35-c147) | 1 | 0.707 | introduced |
| $a_k$ | thin-interface kinetic constant F_hat - K_hat, recomputed here (step S9); equals a1*a2 of claims plapp_2011-c020 and echebarria_2004_5e35-c053 to 5e-5 | 1 | 0.554 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density over flat ice, Murphy-Koop 2005 Eq. (7) via S038 (claim murphy_2005_322a-c001) | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $D_v(T)$ | diffusivity of water vapor in air, Massman 1998 law of S038 | $\mathrm{m^{2}\,s^{-1}}$ | 1.2e-05 | introduced |
| $\rho_i$ | ice density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $k_B$ | Boltzmann constant (parameters.json) | $\mathrm{J\,K^{-1}}$ | 1.38e-23 | introduced |
| $\gamma_{iv}$ | ice-vapor surface energy (parameters.json) | $\mathrm{J\,m^{-2}}$ | 0.109 | introduced |
| $m_w$ | mass of a water molecule (parameters.json) | $\mathrm{kg}$ | 2.99e-26 | introduced |
| $\alpha_c$ | condensation coefficient, run condition 1e-4 to 1 | 1 | 0.01 | introduced |
| $d_0(T)$ | capillary length gamma_iv m_w/(rho_i k_B T) (parameters.json relation), at the local T | $\mathrm{m}$ | 1.3e-09 | introduced |
| $\beta_{sub}(T)$ | Hertz-Knudsen kinetic coefficient sqrt(2 pi m_w/(k_B T))/alpha_c (parameters.json relation) | $\mathrm{s\,m^{-1}}$ | 0.84 | introduced |
| $\ell_k$ | kinetic length beta_sub D_v (S038) | $\mathrm{m}$ | 1e-05 | introduced |
| $U$ | supersaturation rho_v/rho_vs(T) - 1 (S039) | 1 | 0.001 | introduced |
| $\Delta\rho$ | density gap rho_i - rho_vs(T) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $u$ | rescaled vapor deficit (rho_vs - rho_v)/Drho, the analog of the alloy field U of Echebarria 2004 with k = 0 | 1 | 1e-12 | introduced |
| $\Lambda$ | coupling to u: lam_c Drho/rho_vs | 1 | 2e+11 | introduced |
| $\lambda_E$ | coupling constant of Karma/Echebarria written in phi_E = 2 phi - 1, used only to compare | 1 | 7e+11 | introduced |
| $r$ | signed distance to the interface along n, positive into the gas | $\mathrm{m}$ | 1e-07 | introduced |
| $\eta$ | inner coordinate r/W | 1 | 1 | introduced |
| $\mathbf{n}$ | unit normal of the ice surface pointing from ice into gas, equal to -grad(phi)/\|grad(phi)\| | 1 | 1 | introduced |
| $v_n$ | normal velocity of the ice surface, positive for growth | $\mathrm{m\,s^{-1}}$ | 1e-09 | introduced |
| $\chi$ | curvature of the ice surface, div n, positive where the ice is convex | $\mathrm{m^{-1}}$ | 1e+06 | introduced |
| $\phi_0(\eta)$ | leading-order inner profile (1 - tanh(eta/sqrt2))/2 | 1 | 0.5 | introduced |
| $u_0$ | leading-order inner value of u (constant across the interface) | 1 | 1e-12 | introduced |
| $u_1(r)$ | first-order inner correction of u, of order W v_n/D_v | 1 | 1e-15 | introduced |
| $\bar u_1$ | value of u_1 at r = 0 | 1 | 1e-15 | introduced |
| $u_i$ | gas-side outer value of u extrapolated to the interface | 1 | 1e-12 | introduced |
| $\rho_{v,i}$ | gas-side outer vapor density extrapolated to the interface, rho_vs - Drho u_i | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $G(\eta)$ | -int_0^eta (1 - phi0) d eta', shape of u_1 | 1 | -1 | introduced |
| $\hat F$ | extrapolation integral int_0^inf phi0 d eta = (sqrt2/2) ln 2 | 1 | 0.49 | introduced |
| $\hat K$ | solvability integral -int g'(phi0) phi0' G d eta | 1 | -0.0638 | introduced |
| $I_W$ | int (d phi0/d eta)^2 d eta = sqrt2/6 | 1 | 0.236 | introduced |
| $\phi_1$ | first-order inner correction of the phase field | 1 | 0.001 | introduced |
| $g'(\phi)$ | tilting derivative 30 phi^2 (1-phi)^2 (S039) | 1 | 1 | introduced |
| $f'(\phi)$ | double-well derivative 2 phi (1-phi)(1-2phi) (S039) | 1 | 0.1 | introduced |
| $H_\pm$ | one-sided excess integrals of the ice fraction h = phi (stretching) | 1 | 0.49 | introduced |
| $Q_\pm$ | one-sided excess integrals of the gas fraction q = 1 - phi (surface diffusion) | 1 | 0.49 | introduced |
| $\mathbf{J}_{at}$ | anti-trapping water flux of S039 | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $\delta\beta$ | kinetic-coefficient error from the T-only tau_phi | $\mathrm{s\,m^{-1}}$ | 1e-06 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from $-80$ to $0\,^\circ$C with differences of order 1 K; $\alpha_c\in[10^{-4},1]$ (task.json, parameters.json).
- **A2.** A2: Within the interface region $T$ is taken as uniform at leading order, so $\rho_{vs}$, $\lambda_c$, $\tau_\phi$, $D_v$ are constants in the inner problem; their linear variation is shown in S15 not to enter at first order.
- **A3.** A3: The positivity limiter of S039 is inactive ($\sigma_v=1$, $G_{lim}=0$), i.e. $\rho_v\ge\epsilon_v\rho_{vs}$ near the interface.
- **A4.** A4: Standard thin-interface hypotheses of Karma-Rappel and Echebarria et al.: $W\ll$ radius of curvature and diffusion length, quasi-static inner region (claims echebarria_2004_5e35-c058, -c137, -c155), expansion to first order in $Wv_n/D_v$ and $W\chi$.
- **A5.** A5: The S038 sharp-interface problem (Gibbs-Thomson with Hertz-Knudsen, mass jump $(\rho_i-\rho_v)v_n+\mathbf j_v\cdot\mathbf n=0$) is the target; the S039 functions $f$, $g$, $h=\phi$, $q=1-\phi$ and linear conductivity are kept.

## Derivation

### S1. Vapor equation in the rescaled deficit u

To use the one-sided alloy analysis, I write the S039 water balance in the variable $u=(\rho_{vs}-\rho_v)/\Delta\rho$ with $\Delta\rho=\rho_i-\rho_{vs}$, holding $T$ fixed across the interface (A2) and taking the limiter as inactive (A3). The S039 factor $\rho_i-\rho_v$ becomes exactly $\Delta\rho(1+u)$. With $k=0$ this is the form of Echebarria Eq. (69), with $[1+(1-k)U]\to1+u$ and diffusivity $(1-\phi)D_v$ (claim echebarria_2004_5e35-c048).

$$
(1-\phi)\partial_tu=\nabla\cdot\big(D_v(1-\phi)\nabla u\big)+(1+u)\partial_t\phi+\nabla\cdot\Big(a_{at}W(1+u)\,\partial_t\phi\,\frac{\nabla\phi}{|\nabla\phi|}\Big)
$$

*Uses:* given, A2, A3. *Operation:* substitute $\rho_v=\rho_{vs}-\Delta\rho\,u$ into S039 $R_3$ and divide by $-\Delta\rho$. *Checked by:* `check_s1` in `scratch/check.py`: S1: R3 - (-Drho)*[u-form] = 0 ; rho_i - rho_v == Drho(1+u): True

### S2. Phase-field equation in u

The S039 tilt $\lambda_cg'(\phi)U$ becomes $-\Lambda g'(\phi)u$ with $\Lambda=\lambda_c\Delta\rho/\rho_{vs}$. Under $\phi_E=2\phi-1$, half of Karma's equation is identical to mine with $\lambda_E=\tfrac{15}{4}\Lambda$, so the published structure applies.

$$
\tau_\phi\partial_t\phi=W^2\nabla^2\phi-f'(\phi)-\Lambda\,g'(\phi)\,u,\qquad\Lambda=\frac{\lambda_c\Delta\rho}{\rho_{vs}},\quad\lambda_E=\tfrac{15}{4}\Lambda
$$

*Uses:* given, S1. *Operation:* substitute $U=-\Delta\rho\,u/\rho_{vs}$ into S039 $R_2$. *Checked by:* `check_s2` in `scratch/check.py`: S2: lam_c g' U == -Lam g' u: True ; Karma lambda_E = 15*lambda_c*(rho_i - rho_vs)/(4*rho_vs) (= 15/4 Lam) True

### S3. Zeroth-order inner profile

At leading inner order the phase field solves $W^2\phi''=f'(\phi)$ with ice at $r\to-\infty$ (claim echebarria_2004_5e35-c061). With $\eta=r/W$, this gives the tanh kink and the identity for $\phi_0'$ that the later integrals use.

$$
\phi_0(\eta)=\tfrac12\big(1-\tanh(\eta/\sqrt2)\big),\qquad\frac{d\phi_0}{d\eta}=-\sqrt2\,\phi_0(1-\phi_0)
$$

*Uses:* S2. *Operation:* solve the stationary 1D equation. *Checked by:* `check_s3` in `scratch/check.py`: S3: phi0'' - f'(phi0) = 0 ; phi0' + sqrt2 phi0(1-phi0) = 0 ; limits 1 0

### S4. Inner operators

In a frame moving with the interface, quasi-statically and without tangential terms (claims echebarria_2004_5e35-c058, -c137), $\partial_t\to-v_n\partial_r$ and $\nabla^2\to\partial_{rr}+\chi\partial_r$. Here $r$ runs along $\mathbf{n}$, from ice into gas.

$$
\partial_t\phi=-v_n\partial_r\phi,\qquad\nabla^2\phi=\partial_{rr}\phi+\chi\,\partial_r\phi+O(W^2\chi^2/W^2)
$$

*Uses:* S1, S2, A4. *Operation:* change to the normal coordinate $r$ of a moving curved interface. *Checked by:* `check_s4` in `scratch/check.py`: S4: d_t F = -v F': True ; lap F = F'' + chi F' (chi = 1/radius, disk): True

### S5. First-order inner vapor profile

At first order in $Wv_n/D_v$, S1 in the inner frame is $\partial_r[D_v(1-\phi_0)u_1'+a_{at}W(1+u_0)v_n\partial_r\phi_0]=(1+u_0)v_n\partial_r\phi_0$. I integrate it from the ice side, where both fluxes vanish. Because $\nabla\phi/|\nabla\phi|=-\mathbf{n}$, the anti-trapping flux enters as $+a_{at}W(1+u_0)v_n\partial_r\phi_0$.

$$
\partial_ru_1=-(1+u_0)\frac{v_n}{D_v}\big(1-\sqrt2\,a_{at}\,\phi_0\big)
$$

*Uses:* S1, S3, S4. *Operation:* integrate the first-order inner mass balance over $(-\infty,r)$. *Checked by:* `check_s5` in `scratch/check.py`: S5: bracket - (1+u0) v (phi0-1) = 0 ; bracket at ice side (eta->-inf) = 0

### S6. Anti-trapping shape function and coefficient

The one-sided analysis needs $p\to0$ on the solid side to avoid the $p\ln p$ kinetics (claims echebarria_2004_5e35-c067, -c068), and equivalence with the symmetric model needs $p=h-1$ (claims echebarria_2004_5e35-c082, -c148). Requiring $\partial_ru_1=-(1+u_0)(v_n/D_v)(1-\phi_0)$ pointwise gives a constant shape function. In the $\phi\in[0,1]$ normalization it is $1/\sqrt2$, twice Karma's $1/(2\sqrt2)$ (claims karma_2001_01ba-c011, echebarria_2004_5e35-c147), because $\partial_t\phi=\tfrac12\partial_t\phi_E$ (S040.Q3).

$$
a_{at}=\frac{1}{\sqrt2}=2\cdot\frac{1}{2\sqrt2},\qquad\partial_ru_1=-(1+u_0)\frac{v_n}{D_v}(1-\phi_0)
$$

*Uses:* S5. *Operation:* set $1-\sqrt2a(\phi)\phi=1-\phi$ and solve for $a(\phi)$. *Checked by:* `check_s6` in `scratch/check.py`: S6: a(phi) = [sqrt(2)/2] ; equals 2*(1/(2 sqrt2)) (Karma/Echebarria a in phi_E): True ; numeric 0.7071067811865476

### S7. Matching: interface value of the outer field

As $\eta\to\infty$, $u_1\to\bar u_1-(1+u_0)(v_n/D_v)(r-W\hat F)$. Matching to the outer gas field $u_i+r\partial_ru$ gives the gas-side interface value (claim echebarria_2004_5e35-c060). The ice-side extrapolation integral is the same, so $F_+=F_-$ and there is no jump (claims karma_2001_01ba-c006, -c008).

$$
u_i=u_0+\bar u_1+(1+u_0)\frac{v_n}{D_v}W\hat F,\qquad\hat F=\int_0^\infty\phi_0\,d\eta=\int_{-\infty}^0(1-\phi_0)\,d\eta=\frac{\sqrt2}{2}\ln2
$$

*Uses:* S6, S3. *Operation:* asymptotic matching of $u_0+u_1$ to the outer field on the gas side. *Checked by:* `check_s7` in `scratch/check.py`: S7: F+ = sqrt(2)*log(2)/2 = 0.4901290717342736 ; F- = 0.4901290717342736 ; (sqrt2/2) ln2 = 0.4901290717342736 ; F+ - F- = 0.0

### S8. Solvability integrals

The first-order phase-field equation $W^2\phi_1''-f''(\phi_0)\phi_1=-\tau_\phi v_n\phi_0'-W^2\chi\phi_0'+\Lambda g'(\phi_0)(u_0+u_1)$ has $\phi_0'$ in its kernel (claim echebarria_2004_5e35-c062). Its solvability needs three integrals, which I recompute here (S040.Q5). By the symmetry of $f$ and the oddness of $g-\tfrac12$, $\phi_1$ adds nothing at this order (claims echebarria_2004_5e35-c069, -c141).

$$
I_W=\int\Big(\frac{d\phi_0}{d\eta}\Big)^2d\eta=\frac{\sqrt2}{6},\quad\int g'(\phi_0)\frac{d\phi_0}{d\eta}d\eta=-1,\quad\hat K=-\int g'(\phi_0)\frac{d\phi_0}{d\eta}G\,d\eta=-0.0637712
$$

*Uses:* S3, S6. *Operation:* evaluate the integrals with $G(\eta)=-\int_0^\eta(1-\phi_0)=-\eta/2-(\sqrt2/2)\ln\cosh(\eta/\sqrt2)$. *Checked by:* `check_s8` in `scratch/check.py`: S8: G(3.7) closed -3.21363660501 quad -3.21363660501 ; I_W = 0.235702260396 (sqrt2/6 = 0.235702260396 ) ; int g' phi0' = -1.0 ; K = -0.0637712401952

### S9. Solvability condition: interface value of u

I multiply the first-order equation by $\partial_r\phi_0$, integrate over $r$, and eliminate $u_0+\bar u_1$ with S7. This gives the velocity-dependent Gibbs-Thomson condition in the form of claim karma_2001_01ba-c012. My $a_k=\hat F-\hat K=0.5539003$ reproduces $a_1a_2=(5\sqrt2/8)(0.6267)$ of claims plapp_2011-c020 and echebarria_2004_5e35-c053 (implied $a_2=0.626667$), and my $a_1=\tfrac{\sqrt2}{6}\cdot\tfrac{15}{4}=5\sqrt2/8$.

$$
u_i=-\frac{\sqrt2}{6\Lambda}\Big(W\chi+\frac{\tau_\phi v_n}{W}\Big)+(1+u_0)\frac{v_n}{D_v}W\,a_k,\qquad a_k=\hat F-\hat K=0.5539003
$$

*Uses:* S7, S8. *Operation:* solvability (integrate against $\partial_r\phi_0$), then substitute S7. *Checked by:* `check_s9` in `scratch/check.py`: S9: u_i formula: True ; a_k = F - K = 0.5539003119 ; a1*a2 (claims, a2=0.6267) = 0.5539297747 ; implied a2 = a_k/a1 = 0.62666667 ; my a1 = (sqrt2/6)(15/4) = 0.8838834765 vs 5sqrt2/8 = 0.8838834765

### S10. Interface condition in the vapor density

I return to $\rho_v=\rho_{vs}-\Delta\rho\,u$ and $\Lambda=\lambda_c\Delta\rho/\rho_{vs}$, using $\Delta\rho(1+u_0)=\rho_i-\rho_{v,i}$ at leading order. This is the sharp-interface condition the phase-field model produces at a moving, curved ice surface.

$$
\rho_{v,i}=\rho_{vs}+\frac{\sqrt2\rho_{vs}}{6\lambda_c}\Big(W\chi+\frac{\tau_\phi v_n}{W}\Big)-(\rho_i-\rho_{v,i})\,a_k\frac{Wv_n}{D_v}
$$

*Uses:* S9, S1, S2. *Operation:* substitute $u_i=(\rho_{vs}-\rho_{v,i})/\Delta\rho$ and $\Lambda$. *Checked by:* `check_s10` in `scratch/check.py`: S10: rho_v,i - target = 0

### S11. Coupling constant from Gibbs-Thomson

Equating the curvature term of S10 to $\rho_{vs}d_0\chi$ of S038 gives $\lambda_c$. It is the published $d_0=a_1W/\lambda$ (claims karma_2001_01ba-c012, plapp_2011-c021) rewritten in the $[0,1]$ normalization. With $d_0$ and $\rho_{vs}$ taken at the local $T$, Gibbs-Thomson is recovered at the local temperature (requirement 4.1). The $W\chi$ and $\rho_{vs}$ factors cancel identically.

$$
\lambda_c(T)=\frac{\sqrt2\,W}{6\,d_0(T)}=\frac{\sqrt2\,W\rho_ik_BT}{6\gamma_{iv}m_w}
$$

*Uses:* S10, given. *Operation:* match the $\chi$ terms of S10 and S038 $R_5$. *Checked by:* `check_s11` in `scratch/check.py`: S11: lambda_c = [sqrt(2)*W/(6*d_0)] ; equals 4/15 * a1 W/d0 with a1 = 5 sqrt2/8: True

### S12. Relaxation time from Hertz-Knudsen

Equating the $v_n$ terms of S10 to $\rho_i\beta_{sub}v_n$ of S038, with S11 and $\rho_{v,i}\to\rho_{vs}(T)$ in the thin-interface term, gives $\tau_\phi$ as a function of the local $T$ only (S040.Q1). This is the published $\beta=a_1[\tau/(W\lambda)-a_2W/D]$ (claims karma_2001_01ba-c012, echebarria_2004_5e35-c084) solved for $\tau$. Both terms are positive, so $\tau_\phi>0$ for every $\alpha_c\in[10^{-4},1]$ and $T$ in range; no vanishing-kinetics limit is needed (requirement 4.2).

$$
\tau_\phi(T)=\frac{W^2}{\rho_{vs}(T)d_0(T)}\Big[\rho_i\beta_{sub}(T)+a_k\big(\rho_i-\rho_{vs}(T)\big)\frac{W}{D_v(T)}\Big]
$$

*Uses:* S10, S11, given. *Operation:* match the $v_n$ terms of S10 and S038 $R_5$, solve for $\tau_\phi$. *Checked by:* `check_s12` in `scratch/check.py`: S12: tau_phi = W**2*(D*beta_sub*rho_i + W*a_k*rho_i - W*a_k*rho_vs)/(D*d_0*rho_vs) ; equals target: True

### S13. Kinetics error of the T-only relaxation time

The exact thin-interface term carries $\rho_i-\rho_{v,i}$, not $\rho_i-\rho_{vs}$. This is the $[1+(1-k)U_0]$ dependence that a $U$-dependent $\tau$ would remove (claims echebarria_2004_5e35-c086, -c088). Substituting S12 into S10 leaves the residual below. Relative to $\rho_i\beta_{sub}v_n$ it is $(\rho_{vs}/\rho_i)|U_i|\,a_kW/\ell_k$, at most $1.9\times10^{-5}$ even at 0 °C, $\alpha_c=1$, $|U_i|=1$, $W=1\,\mu$m.

$$
\rho_i\,\delta\beta\,v_n=(\rho_{v,i}-\rho_{vs})\,a_k\frac{Wv_n}{D_v},\qquad\frac{\delta\beta}{\beta_{sub}}=\frac{\rho_{vs}}{\rho_i}U_i\frac{a_kW}{\ell_k}\le1.9\times10^{-5}
$$

*Uses:* S10, S12. *Operation:* substitute S12 into S10 and subtract $\rho_i\beta_{sub}v_n$. *Checked by:* `check_s13` in `scratch/check.py`: S13: kinetic term - rho_i beta v = W*a_k*v*(rho_vi - rho_vs)/D ; worst case (T=273.15 K, alpha_c=1, |U_i|=1, W=1e-6 m, ell_k=1.54e-7 m): rel err = 1.90e-05

### S14. Stretching and surface-diffusion excesses vanish

The first-order Stefan condition carries corrections proportional to $H_+-H_-$ (stretching) and $Q_+-Q_-$ (surface diffusion) (claims karma_2001_01ba-c007, -c008; echebarria_2004_5e35-c073, -c077). I compute the excess of the ice fraction $h=\phi$ and of the gas fraction $q=1-\phi$ relative to a sharp step at $r=0$. Both vanish by the symmetry $\phi_0(-\eta)=1-\phi_0(\eta)$, so the mass balance $(\rho_i-\rho_v)v_n=D_v\partial_n\rho_v$ of S038 is recovered without $O(W)$ corrections.

$$
H_+=\int_0^\infty\phi_0d\eta=H_-=\int_{-\infty}^0(1-\phi_0)d\eta=0.4901,\qquad\int_{-\infty}^{\infty}\big[(1-\phi_0)-\Theta(\eta)\big]d\eta=Q_++Q_-=0
$$

*Uses:* S3, S7. *Operation:* evaluate the one-sided excess integrals. *Checked by:* `check_s14` in `scratch/check.py`: S14: H+ = 0.4901290717342736 H- = 0.4901290717342736 H+ - H- = 0.0 ; Q+ = -0.4901290717342736 Q- = 0.4901290717342736 Q+ + Q- (net excess) = 0.0

### S15. Temperature varying across the interface

With small gradients present (brief 2), $\rho_{vs}(T)$, $\lambda_c(T)$ and $\tau_\phi(T)$ vary linearly across the width $W$. The solvability weight $g'(\phi_0)\phi_0'$ is even, so a linear variation does not shift the recovered condition, and $\rho_{vs}$ and $d_0$ are effectively evaluated at the interface $T$. The nonzero second moment makes the first surviving error $O(W^2)$.

$$
\int g'(\phi_0)\frac{d\phi_0}{d\eta}\,\eta\,d\eta=0,\qquad\int g'(\phi_0)\frac{d\phi_0}{d\eta}\,\eta^2d\eta=-0.3949
$$

*Uses:* S8, S11, S12. *Operation:* first and second moments of the solvability weight. *Checked by:* `check_s15` in `scratch/check.py`: S15: int g' phi0' eta = 0.0 ; int g' phi0' eta^2 = -0.39493407 (second moment nonzero: O(W^2) error)

### S16. Values over the temperature and alpha_c ranges

I evaluate S11 and S12 with the S038 laws at the ends of the ranges, taking $W=0.7\,\mu$m only as an illustration (bounds on $W$ come later, S040.Q2). The thin-interface term is $3\times10^{-4}$ of the Hertz-Knudsen term at $\alpha_c=10^{-4}$ and about 4 times it at $\alpha_c=1$. $\tau_\phi$ stays positive and finite everywhere.

$$
\lambda_c=124\,(193\,\mathrm K),\ 175\,(273\,\mathrm K);\quad\tau_\phi=4.6\times10^{7},\,2.3\times10^{4}\,\mathrm s\ (193\,\mathrm K;\alpha_c=10^{-4},1),\ 7.0\times10^{3},\,2.5\,\mathrm s\ (273\,\mathrm K)
$$

*Uses:* S11, S12. *Operation:* numerical evaluation. *Checked by:* `check_s16` in `scratch/check.py`: S16: T=193.15 a=0.0001: lam_c=124.0 tau=4.623e+07 s corr/HK=3.970e-04 ; T=193.15 a=1: lam_c=124.0 tau=2.297e+04 s corr/HK=3.970e+00 ; T=273.15 a=0.0001: lam_c=175.4 tau=6.972e+03 s corr/HK=2.522e-04 ; T=273.15 a=1: lam_c=175.4 tau=2.455e+00 s corr/HK=2.522e+00

### S17. Units

Every term of $R_1$ is dimensionless, and both terms of the bracket in $R_2$, multiplied by the prefactor, are in seconds. $d_0$ is in meters and $\beta_{sub}$ in s/m.

$$
[\lambda_c]=1,\quad\Big[\frac{W^2\rho_i\beta_{sub}}{\rho_{vs}d_0}\Big]=\Big[\frac{W^3a_k(\rho_i-\rho_{vs})}{\rho_{vs}d_0D_v}\Big]=\mathrm s
$$

*Uses:* S11, S12. *Operation:* pint unit evaluation of every term. *Checked by:* `check_s17` in `scratch/check.py`: S17: d0 -> meter ; lam_c -> dimensionless ; tau terms -> second , second ; beta -> second / meter

### S18. Collected parameter relations

This collects S6, S9, S11 and S12 as residuals: the coupling, the relaxation time, the anti-trapping coefficient (constant shape function) and the recomputed kinetic constant. I parsed the result string and compared it with a symbolic build. The $2\pi$ is written as a float, giving a relative difference of $6\times10^{-16}$.

$$
(R_1,R_2,R_3,R_4)=0
$$

*Uses:* S6, S9, S11, S12. *Operation:* collect the equations. *Checked by:* `check_result` in `scratch/check.py`: RESULT: len 4 ; R1,R3,R4 diffs: 0 0 0 ; R2 relative diff at T=200: 5.8e-16

## Result

$$
R_1=\lambda_c(T)-\frac{\sqrt2\,W}{6\,d_0(T)}=0,\quad R_2=\tau_\phi(T)-\frac{W^2}{\rho_{vs}(T)\,d_0(T)}\Big[\rho_i\beta_{sub}(T)+a_k\,\big(\rho_i-\rho_{vs}(T)\big)\frac{W}{D_v(T)}\Big]=0,\quad R_3=a_{at}-\frac{1}{\sqrt2}=0,\quad R_4=a_k-0.5539003=0,\quad d_0=\frac{\gamma_{iv}m_w}{\rho_ik_BT},\ \beta_{sub}=\frac{\sqrt{2\pi m_w/(k_BT)}}{\alpha_c}
$$

Graded SymPy form:

```
(lam_c(T(x, y, z, t)) - 2**(1/2)*W*rho_i*k_B*T(x, y, z, t)/(6*gamma_iv*m_w), tau_phi(T(x, y, z, t)) - W**2*rho_i*k_B*T(x, y, z, t)/(rho_vs(T(x, y, z, t))*gamma_iv*m_w)*(rho_i*(6.283185307179586*m_w/(k_B*T(x, y, z, t)))**(1/2)/alpha_c + a_k*(rho_i - rho_vs(T(x, y, z, t)))*W/D_v(T(x, y, z, t))), a_at - 2**(-1/2), a_k - 0.5539003)
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Second-order thin-interface terms in curvature, $O((W\chi)^2)$ | The first-order terms are recovered exactly (S9, S14). The next corrections scale as $W^2\chi^2$ (claims echebarria_2004_5e35-c155, -c156: convergence broke down near $W/R\approx0.2$). For $W=0.7\,\mu$m and $R=5\,\mu$m this is about 2%. The bound on $W$ is left to a later step (S040.Q2). |
| Interface Peclet terms, $O((Wv_n/D_v)^2)$ | For diffusion-limited growth $v_n\lesssim D_v\rho_{vs}/(\rho_i\ell)$, so $Wv_n/D_v\lesssim(W/\ell)\rho_{vs}/\rho_i\le5\times10^{-6}$. Negligible. |
| Nonlinear coupling, $\lambda_c\|U\|\ll1$ and $\tau_\phi v_n/W\ll1$ (claim karma_1996_a842-c010) | Not small in general. Since $\lambda_c=\sqrt2W/(6d_0)$, the condition is $\|U_i\|\ll6d_0/(\sqrt2W)$: about $8\times10^{-3}$ at $W=0.7\,\mu$m and $-80\,^\circ$C. The relative error grows linearly in $W\|U_i\|/d_0$. This is the leading constraint for kinetics tests at large supersaturation, and it must enter the bound on $W$ (S040.Q2). |
| Kinetics gap of the T-only $\tau_\phi$ (S040.Q1) | Derived in S13: $\delta\beta/\beta_{sub}=(\rho_{vs}/\rho_i)U_ia_kW/\ell_k\le1.9\times10^{-5}$ over the ranges, and linear in $W$. |
| Temperature variation across the interface | Linear variation cancels (S15). The remaining relative error is $O\big((W\,d\ln\rho_{vs}/dT\,\|\nabla T\|)^2\big)\approx(0.165\cdot0.7\times10^{-6}\cdot10^4)^2\approx10^{-6}$ for 1 K per 100 µm. It scales as $W^2$. |
| Inner time derivatives (quasi-static inner region) | Claim echebarria_2004_5e35-c137 gives these terms as order $v_n\kappa(\kappa+\beta v_n)$. Their relative size is $W^2/(D_v t_{ice})$ with $t_{ice}\ge1$ s, so they are $<10^{-7}$. |
| Heat-flux jump and thermal thin-interface corrections with unequal $k_i$, $k_a$ | Out of scope by the work order (S040.Q4). Linear conductivity is kept unchanged. |
| Grains | Out of scope by the work order (no grains). |

## Questions

- {'to': 'foreman', 'text': "S039 lists a_at with typical value 0.35, but the analysis gives a_at = 1/sqrt(2) = 0.7071 in the phi in [0,1] normalization (twice Karma's 1/(2 sqrt2), because d_t phi = d_t phi_E / 2). The model-file step should use 0.7071 and keep the constant shape function."}
- {'to': 'foreman', 'text': 'The coupling condition lambda_c \|U\| << 1 (equivalently tau_phi v_n / W << 1, claim karma_1996_a842-c010) gives an error linear in W \|U_i\| / d_0: \|U_i\| must stay well below about 8e-3 at W = 0.7 um and -80 C. The kinetics acceptance tests with large supersaturation will be limited by this, so the W-bound step (S040.Q2) should include it alongside W chi << 1.'}
- {'to': 'foreman', 'text': 'tau_phi spans about 2.5 s to 4.6e7 s over the ranges (it is proportional to rho_i/rho_vs). Implicit time stepping handles this, but the model-file step should not non-dimensionalize time by tau_phi.'}

