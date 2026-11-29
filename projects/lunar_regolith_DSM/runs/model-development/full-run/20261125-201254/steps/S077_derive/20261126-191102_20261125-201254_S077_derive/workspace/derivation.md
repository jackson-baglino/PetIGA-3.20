# 20261125-201254_S077_derive

Run `20261126-191102_20261125-201254_S077_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Reformulation step (closes the S074.Q3 blocker, option a). In the S050 equations, as regularized in S071, the anti-trapping flux depends on the time derivative of phi. That makes phidot (phi_t) a separate unknown, and the output contract (ice fraction, gas fraction, T, rho_v) cannot recover it. Reformulate the anti-trapping term so that no separate rate field is needed. Every unknown field must then be recoverable exactly from the contract quantities. Each equation must stay in the form F_0 - div F_1 = 0: time derivatives may appear only in F_0, and F_1 may hold only fields and their first gradients. Keep conservation form for water mass and thermal energy, with F_1 the physical flux. Keep the thin-interface results of S041, S042 and S050 (Gibbs-Thomson, Hertz-Knudsen kinetics, no spurious interface jumps) and the S048/S049/S071 bounds on the resolution lengths. Where the change adds an error, derive its size over the full ranges of T and alpha_c, including alpha_c = 1e-3. State which S071 items (G_lim floor, delta_a, eps_rho, f_th, tau_m, f_s, P_def) change, if any. Give the full list of unknown fields and, for each, its forward and back contract map and its value inside grains. Make every check function self-contained and fast. Do not use reserved SymPy names or a bare 'e'; declare every name you use. If no reformulation keeps these results, return blocked and name the term and the result that fails.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\phi$ | field phi(x,y,z,t): ice phase field, 1 in ice, 0 in gas (S050); 0 inside grains | 1 | 0.5 | introduced |
| $\rho_v$ | field rho_v(x,y,z,t): vapor density per unit gas volume (S050); frozen at its initial value inside grains | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $T$ | field T(x,y,z,t): temperature | $\mathrm{K}$ | 200 | introduced |
| $\psi_s$ | field psi_s(x,y,z,t): smoothed pore indicator of S050 S1, time independent | 1 | 1 | introduced |
| $P_m$ | geometry input pore_mask(x,y,z): 1 in pore, 0 in grain | 1 | 1 | introduced |
| $S_m(\psi_s)$ | clamped sharpening of psi_s (S050 S1, product form S071 S14); psi = S_sh(psi_s) | 1 | 0.5 | introduced |
| $S_m^{-1}$ | inverse of S_sh on [0,1]: 0.5 (2 Min(q,1/2))^(1/m) + 1/2 - 0.5 (2 - 2 Max(q,1/2))^(1/m) (S071 S14) | 1 | 0.5 | introduced |
| $\psi$ | sharpened wall indicator S_m(psi_s) (S050) | 1 | 1 | introduced |
| $w$ | pore weight delta_w + (1 - delta_w) psi (S050) | 1 | 1 | introduced |
| $\delta_w$ | storage-weight floor (S050), 1e-6 | 1 | 1e-06 | introduced |
| $\ell_s$ | smoothing length of psi_s (S050), 0.643 um | $\mathrm{m}$ | 6.43e-07 | introduced |
| $W$ | ice-gas interface width (S050 value rule W = h = 0.16518 um) | $\mathrm{m}$ | 1.65e-07 | introduced |
| $a_g(\phi)$ | floored, clamped gas factor delta_a + (1 - delta_a) Min(Max(1 - phi, 0), 1) (S071 S1) | 1 | 0.5 | introduced |
| $\delta_a$ | floor of the gas factor (S071), 1e-5 | 1 | 1e-05 | introduced |
| $D_v(T)$ | vapor diffusivity in air, 0.2178e-4 m^2/s (T/273.15)^1.81 at 1 atm, Massman 1998, claims massman_1998_f7c2-c001 and -c007 (via S071) | $\mathrm{m^{2}\,s^{-1}}$ | 1.16e-05 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density over flat ice, Murphy and Koop 2005 Eq. (7), claim murphy_2005_322a-c001 (via S071) | $\mathrm{kg\,m^{-3}}$ | 6.1e-07 | introduced |
| $\tau_\phi(T,\rho_v)$ | phase-field relaxation time tau_S041(T)/Q(s_bar) (S050 S2), unchanged | $\mathrm{s}$ | 2.4e+05 | introduced |
| $G_{lim}(\partial_t\phi,\rho_v,T)$ | growth limiter of S039/S050, Max(0, eps_v rho_vs(T)/rho_v - 1) Max(d_t phi, 0); its argument is now the time derivative of phi itself (in F_0) | $\mathrm{s^{-1}}$ | 0 | introduced |
| $\epsilon_v$ | limiter threshold of S039 (1e-3) | 1 | 0.001 | introduced |
| $\lambda_c(T)$ | coupling constant sqrt2 W/(6 d_0(T)) (S041 S11) | 1 | 29 | introduced |
| $\cos\theta$ | cosine of the prescribed contact angle (run condition) | 1 | 0 | introduced |
| $\rho_i$ | ice density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $c_i$ | ice specific heat (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 1.96e+03 | introduced |
| $C_g$ | volumetric heat capacity of pore air at T_0 (S038/S050) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.91e+03 | introduced |
| $c_r$ | grain specific heat (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 840 | introduced |
| $\rho_r$ | grain density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 2.9e+03 | introduced |
| $k_i$ | ice conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 2.29 | introduced |
| $k_a$ | air conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 0.02 | introduced |
| $k_r$ | grain conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.7 | introduced |
| $C$ | volumetric heat capacity w phi rho_i c_i + w(1-phi) C_g + (1-w) rho_r c_r (S050) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1e+06 | introduced |
| $k$ | conductivity w phi k_i + w(1-phi) k_a + (1-w) k_r (S050) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.2 | introduced |
| $T_0$ | run temperature and energy reference (S050) | $\mathrm{K}$ | 200 | introduced |
| $L_{sub}$ | latent heat of sublimation (parameters.json) | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $m_w$ | mass of a water molecule (parameters.json) | $\mathrm{kg}$ | 2.99e-26 | introduced |
| $k_B$ | Boltzmann constant (parameters.json) | $\mathrm{J\,K^{-1}}$ | 1.38e-23 | introduced |
| $\mathbf J$ | water flux per unit gas-weighted area, new form -(D_v/T) M grad(rho_v T); the physical flux is psi J | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $\mathbf J_{at}$ | S050/S071 anti-trapping flux sigma_v a_at W (rho_i - rho_v) phi_t grad phi/\|grad phi\| (removed here) | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $\mathbf F_E$ | physical energy flux -k grad T + L_sub psi J | $\mathrm{W\,m^{-2}}$ | 1 | introduced |
| $\mathbf M$ | dimensionless vapor mobility tensor a_g I + (1 - a_g) grad phi grad phi/(\|grad phi\|^2 + eps_n^2) | 1 | 1 | introduced |
| $M_n$ | eigenvalue of M along grad phi: a_g + (1 - a_g) r_n | 1 | 1 | introduced |
| $r_n$ | gradient factor \|grad phi\|^2/(\|grad phi\|^2 + eps_n^2) | 1 | 1 | introduced |
| $\mathbf t$ | any unit vector perpendicular to grad phi (tangent to the interface) | 1 | 1 | introduced |
| $\mathbf g$ | driving gradient grad(rho_v T) | $\mathrm{kg\,m^{-4}\,K}$ | 0.001 | introduced |
| $\nabla\nabla\rho_v$ | Hessian of rho_v at a first zero of rho_v | $\mathrm{kg\,m^{-5}}$ | 1 | introduced |
| $c_n$ | dimensionless regularization of the normal projector, eps_n W; value rule c_n = delta_a = 1e-5 | 1 | 1e-05 | introduced |
| $\epsilon_n$ | gradient floor of the normal projector, c_n/W (60.5 m^-1 at the value rule) | $\mathrm{m^{-1}}$ | 60.5 | introduced |
| $\epsilon_F$ | allowed relative change of the ice-side integral F_- (interface jump), 0.01 (A4) | 1 | 0.01 | introduced |
| $\hat F$ | S041 S7 integral (sqrt2/2) ln 2 = 0.4901 | 1 | 0.49 | introduced |
| $F_+$ | gas-side matching integral of the shape function s, int_0^inf (1 - s) d eta | 1 | 0.49 | introduced |
| $F_-$ | ice-side matching integral int_-inf^0 s d eta | 1 | 0.493 | introduced |
| $s(\eta)$ | shape of the first-order inner vapor gradient, (1 - phi_0)/M_n; S041 target 1 - phi_0 | 1 | 0.5 | introduced |
| $G(\eta)$ | integral of s from 0 to eta | 1 | 0.5 | introduced |
| $\eta$ | inner coordinate r/W, from ice into gas | 1 | 1 | introduced |
| $r$ | signed distance along the interface normal, from ice into gas | $\mathrm{m}$ | 1e-07 | introduced |
| $\phi_0$ | leading-order inner profile 1/(1 + exp(sqrt2 eta)) (S041 S3) | 1 | 0.5 | introduced |
| $J_r$ | normal component of the total water flux in the inner region | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $J_{at,r}$ | normal component of the S071 anti-trapping flux in the inner region | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $v_n$ | normal velocity of the ice surface, positive for growth | $\mathrm{m\,s^{-1}}$ | 1e-09 | introduced |
| $g'(\phi)$ | tilt derivative 30 phi^2 (1-phi)^2 (S039) | 1 | 1 | introduced |
| $f'(\phi)$ | double-well derivative 2 phi (1-phi)(1-2 phi) (S039) | 1 | 0.1 | introduced |
| $U$ | supersaturation rho_v/rho_vs - 1 | 1 | 0.005 | introduced |
| $a_{at}$ | S050 anti-trapping coefficient 1/sqrt2 (no longer used in the model) | 1 | 0.707 | introduced |
| $\sigma_v$ | S050 vapor-availability factor of the anti-trapping flux (no longer used) | 1 | 1 | introduced |
| $a_k$ | thin-interface kinetic constant 0.5539003 (S041 S9), kept in tau_phi | 1 | 0.554 | introduced |
| $a_k'$ | kinetic constant the new flux actually produces, a_k - pi c_n/4 | 1 | 0.554 | introduced |
| $\delta a_k$ | change of the kinetic constant, -pi c_n/4 (-7.85e-6) | 1 | -7.85e-06 | introduced |
| $\delta F_-$ | change of the ice-side integral F_-, pi c_n/(4 sqrt delta_a) (2.48e-3) | 1 | 0.00248 | introduced |
| $e_{kin}$ | bound on the relative Hertz-Knudsen coefficient error, pi c_n W/(4 ell_k) | 1 | 1.3e-08 | introduced |
| $\beta_{sub}$ | Hertz-Knudsen coefficient sqrt(2 pi m_w/(k_B T))/alpha_c | $\mathrm{s\,m^{-1}}$ | 8.4 | introduced |
| $\delta\beta$ | error of the recovered Hertz-Knudsen coefficient | $\mathrm{s\,m^{-1}}$ | 1e-07 | introduced |
| $\ell_k$ | local kinetic length beta_sub D_v | $\mathrm{m}$ | 9.8e-05 | introduced |
| $\ell_{k,max}$ | largest kinetic length over the ranges, at 273.15 K and alpha_c = 1e-4: 1.538e-3 m (S071) | $\mathrm{m}$ | 0.00154 | introduced |
| $\alpha_c$ | condensation coefficient (run condition, 1e-4 to 1) | 1 | 0.001 | introduced |
| $\ell_p$ | ice thickness a leak crosses, 10 um (S071 A6) | $\mathrm{m}$ | 1e-05 | introduced |
| $\epsilon_{leak}$ | allowed leak conductance ratio, 0.01 (S071 A6) | 1 | 0.01 | introduced |
| $\ln\frac{\sqrt2}{c_n\sqrt{\delta_a}}$ | natural log of sqrt2/(c_n sqrt(delta_a)); 17.62 at c_n = delta_a = 1e-5 | 1 | 17.6 | introduced |
| $\Delta_n$ | shortening of an ice slab's leak-resisting core by the two tails, sqrt2 W ln_n (4.115 um) | $\mathrm{m}$ | 4.12e-06 | introduced |
| $d^*$ | depth into ice where M_n falls to delta_a, (W/sqrt2) ln_n (2.06 um = 12.5 W) | $\mathrm{m}$ | 2.06e-06 | introduced |
| $u$ | ice-tail variable 1 - phi_0 | 1 | 0.001 | introduced |
| $L_{eff}$ | effective leak-resisting length of an ice slab | $\mathrm{m}$ | 5.9e-06 | introduced |
| $r_{leak}$ | leak conductance of an ice slab relative to a gas gap with Hertz-Knudsen faces | 1 | 0.005 | introduced |
| $\ell_{p,min}$ | thinnest ice whose leak is at most eps_leak | $\mathrm{m}$ | 7.2e-06 | introduced |
| $P_{def}$ | pore-averaged phase-change rate (1/V_p) int w \|d_t phi\| dV (S071), now evaluated from d_t phi | $\mathrm{s^{-1}}$ | 0.0001 | introduced |
| $V_p$ | pore volume, integral of w (S071) | $\mathrm{m^{3}}$ | 3e-13 | introduced |
| $f_i$ | output field f_i(x,y,z,t): ice volume fraction per total volume | 1 | 0.4 | introduced |
| $f_g$ | output field f_g(x,y,z,t): gas volume fraction per total volume | 1 | 0.3 | introduced |
| $f_r$ | output field f_r(x,y,z,t): grain volume fraction | 1 | 0.3 | introduced |
| $\rho_{v,0}$ | initial vapor density field (input) | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $\boldsymbol\nu$ | outward unit normal of the domain boundary | 1 | 1 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from 193.15 to 273.15 K with differences of order 1 K; $\alpha_c\in[10^{-4},1]$ (task.json, parameters.json).
- **A2.** A2: The base is the S050 equation set as regularized in S071 ($a_g$ in storage, flux and latent storage). $R_{\psi_s}$ is unchanged, and $R_\phi$ is unchanged except that $\phi_t$ becomes $\partial_t\phi$. Only the anti-trapping part of $\mathbf J$ is replaced.
- **A3.** A3: The S041 thin-interface hypotheses: a quasi-static inner region, expansion to first order in $Wv_n/D_v$ and $W\chi$, $T$ uniform across the interface at leading order, the limiter inactive ($\sigma_v=1$, $G_{lim}=0$), and the inner profile $\phi_0=1/(1+e^{\sqrt2\eta})$.
- **A4.** A4: The tolerance on the relative change of the ice-side matching integral $F_-$ (the interface jump) is $\epsilon_F=0.01$. This is my choice, the same 1% as $\epsilon_{leak}$.
- **A5.** A5: The S071 leak criterion and values: $\epsilon_{leak}=0.01$, $\ell_p=10\,\mu$m, $\delta_a=10^{-5}$, and the value rule $W=h=0.16518\,\mu$m.
- **A6.** A6: $D_v=0.2178\times10^{-4}(T/273.15)^{1.81}$ m$^2$/s (claims massman_1998_f7c2-c001, -c007, via S071), $\ell_k=\beta_{sub}D_v$, and $m_w$, $k_B$, $\rho_i$ from parameters.json.
- **A7.** A7: The code generator accepts an $F_0$ that is nonlinear in the time derivative (the $G_{lim}$ term), as brief section 7 allows $F_0$ to depend on time derivatives.

## Derivation

### S1. Why the rate field cannot simply be eliminated

In the S071 water flux, the anti-trapping term carries $\partial_t\phi$, which may not appear in $F_1$. Solving $R_\phi$ for $\partial_t\phi$ (limiter inactive) brings in $\nabla\cdot(\psi W^2\nabla\phi)$, a second derivative, which $F_1$ may not hold either. So the anti-trapping term itself has to be replaced by a flux built from fields and first gradients.

$$
\mathbf J_{at}=\sigma_va_{at}W(\rho_i-\rho_v)\,\partial_t\phi\,\frac{\nabla\phi}{|\nabla\phi|},\qquad\partial_t\phi=\frac{\nabla\cdot(\psi W^2\nabla\phi)-\psi f'(\phi)+\psi\lambda_cg'(\phi)U+\sqrt2W\cos\theta\,\phi(1-\phi)|\nabla\psi|}{w\tau_\phi}
$$

*Uses:* given, A2. *Operation:* solve $R_\phi=0$ for $\partial_t\phi$ with $G_{lim}=0$. *Checked by:* `check_s1` in `scratch/check.py`: S1: d_t phi from R_phi = (-G*tau*w + 30*U*lam*psi*(phi(x, t) - 1)**2*phi(x, t)**2 + W**2*psi*Derivative(phi(x, t), (x, 2)) - 4*psi*phi(x, t)**3 + 6*psi*phi(x, t)**2 - 2*psi*phi(x, t))/(tau*w) ; contains d_xx phi: True

### S2. Total normal flux in the inner region

In the moving inner frame of S041 ($\partial_t\to-v_n\partial_r$), I integrate the water balance from the ice side, where the flux vanishes. The total normal flux is then fixed by the storage alone, whatever way it is split between diffusion and anti-trapping. This is the quantity both formulations must share.

$$
J_r=v_n\big(S-S_{ice}\big)=-v_n(1-\phi_0)\big(\rho_i-(1-\delta_a)\rho_v\big)
$$

*Uses:* given, A2, A3. *Operation:* integrate $-\partial_tS-\partial_rJ_r=0$ from $r=-\infty$ for a traveling profile. *Checked by:* `check_s2` in `scratch/check.py`: S2: -d_t S - d_r J = 0 ; J - target = 0

### S3. Target vapor profile set by anti-trapping

With $a_{at}=1/\sqrt2$, $\partial_t\phi=\sqrt2v_n\phi_0(1-\phi_0)/W$ and $\nabla\phi/|\nabla\phi|=-\mathbf e_r$, the anti-trapping part of $J_r$ is computed explicitly. The rest is the diffusive part, which fixes the inner vapor gradient. This gradient is the S041 S5/S6 profile that gives $a_k$ and $F_+=F_-$.

$$
J_{at,r}=-(\rho_i-\rho_v)v_n\phi_0(1-\phi_0),\qquad\frac1T\partial_r(\rho_vT)=\frac{v_n(\rho_i-\rho_v)}{D_v}(1-\phi_0)
$$

*Uses:* S2, given, A3. *Operation:* subtract $J_{at,r}$ from S2 and divide by $-D_va_g$ ($\delta_a\to0$, $T$ uniform across the interface). *Checked by:* `check_s3` in `scratch/check.py`: S3: J_at = p*v*(p - 1)*(rho_i - rho_v) ; J_d(delta_a=0) = -v*(p - 1)**2*(rho_i - rho_v) ; d_r rho_v - v(rho_i-rho_v)(1-phi0)/D = 0

### S4. New flux: diffusion enhanced along the interface normal

S3 says the anti-trapping term acts exactly like raising the normal vapor mobility from $a_g$ to 1 inside the interface. I write that directly: the mobility tensor $\mathbf M$ keeps $a_g$ along the interface and raises it toward 1 across it. The normal projector is regularized with $\epsilon_n=c_n/W$, so the enhancement switches off in bulk ice and gas. It uses only fields and first gradients, and it needs no $\phi_t$, $\sigma_v$ or $a_{at}$.

$$
\mathbf J=-\frac{D_v(T)}{T}\mathbf M\nabla(\rho_vT),\quad\mathbf M=a_g\mathbf I+(1-a_g)\frac{\nabla\phi\otimes\nabla\phi}{|\nabla\phi|^2+\epsilon_n^2},\quad\mathbf M\mathbf t=a_g\mathbf t,\ M_n=a_g+(1-a_g)r_n,\ r_n=\frac{|\nabla\phi|^2}{|\nabla\phi|^2+\epsilon_n^2}
$$

*Uses:* S3, A2. *Operation:* replace $\mathbf J_{at}$ by a normal mobility; compute the eigenvalues of $\mathbf M$. *Checked by:* `check_s4` in `scratch/check.py`: S4: eigenvalues [a, (a*epsilon_n**2 + g_x**2 + g_y**2)/(epsilon_n**2 + g_x**2 + g_y**2)] ; M t - a t = [0, 0] ; normal eigenvalue (a*epsilon_n**2 + g_x**2 + g_y**2)/(epsilon_n**2 + g_x**2 + g_y**2) ; M(a_g=1) - I = [0, 0, 0, 0]

### S5. Inner profile with the new flux equals the S041 profile

Dividing the total flux of S2 by $-D_vM_n$ gives the inner gradient of the new model. Where $r_n=1$ we have $M_n=1$, and it is the S3 profile times $1+\delta_a\rho_v/(\rho_i-\rho_v)$, a factor within $5\times10^{-11}$ of 1. So at first order in $Wv_n/D_v$ the new flux reproduces anti-trapping.

$$
\frac1T\partial_r(\rho_vT)=\frac{v_n(1-\phi_0)\big(\rho_i-(1-\delta_a)\rho_v\big)}{D_vM_n}\ \overset{M_n=1}{=}\ \frac{v_n(\rho_i-\rho_v)(1-\phi_0)}{D_v}\Big(1+\frac{\delta_a\rho_v}{\rho_i-\rho_v}\Big)
$$

*Uses:* S2, S4, A3. *Operation:* divide S2 by $-D_vM_n$; set $M_n=1$. *Checked by:* `check_s5` in `scratch/check.py`: S5: d_r rho_v = -v*(p - 1)*(rho_i + rho_v*(delta_a - 1))/(D*M_n) ; (M_n=1, delta_a=0) minus S3 target = 0 ; relative change from delta_a with M_n=1 = delta_a*rho_v/(rho_i - rho_v)

### S6. Thin-interface integrals with the regularization

With $r_n<1$ the shape is $s=(1-\phi_0)/M_n$. I recompute the S041 matching integrals and the solvability integral. On the gas tail $1-r_n\approx c_n^2/(2\phi_0^2+c_n^2)$ gives $\int\phi_0(1-r_n)d\eta=\pi c_n/4$. On the ice tail $M_n\approx\delta_a+2u^2/c_n^2$ gives $\tfrac{1}{\sqrt2}\int du/(\delta_a+2u^2/c_n^2)=\pi c_n/(4\sqrt{\delta_a})$. The solvability integral does not change ($10^{-15}$).

$$
F_+=\hat F-\frac{\pi c_n}{4},\quad F_-=\hat F+\frac{\pi c_n}{4\sqrt{\delta_a}},\quad a_k'=F_+-\int g'(\phi_0)\phi_0'G\,d\eta=a_k-\frac{\pi c_n}{4}
$$

*Uses:* S5, A3. *Operation:* numerical quadrature of $F_+$, $F_-$ and $\int g'\phi_0'G\,d\eta$; leading-order tail integrals. *Checked by:* `check_s6` in `scratch/check.py`: S6: target (S041) Fp=0.49012907 Fm=0.49012907 IG=-0.06377124 a_k=0.55390031 ; S071 anti-trapping with delta_a: Fp=0.49013397 Fm=0.49005256 a_k=0.55390585 ; c_n=1e-05: Fp-F=-7.854e-06 (-pi c/4=-7.854e-06) Fm-F=2.4819e-03 (pi c/(4 sqrt da)=2.4836e-03) IG-IG0=4.9e-16 a_k-0.5539003=-7.842e-06 ; c_n=1e-06: Fp-F=-7.842e-07, Fm-F=2.4835e-04 (2.4836e-04) ; c_n=1e-04: Fm-F=2.4661e-02 (2.4836e-02)

### S7. Surface diffusion, stretching and heat results unchanged

Along the interface the mobility is still $a_g$, and the storage is unchanged. So the S041 S14 excesses (surface diffusion, stretching) are still zero. The energy residual minus $L_{sub}$ times the water residual contains no $\mathbf J$ at all, so the S042 heat results (latent balance, $\Delta T_W$, $\delta T_{GT}$) hold for the new flux unchanged.

$$
\mathbf M\mathbf t=a_g\mathbf t,\ \int\big[(1-\phi_0)-\Theta(\eta)\big]d\eta=0;\qquad R_e-L_{sub}R_m=-\partial_t[C(T-T_0)]+L_{sub}\rho_i\partial_t(w\phi)+\nabla\cdot(k\nabla T)
$$

*Uses:* S4, given. *Operation:* evaluate the tangential excess; subtract $L_{sub}R_m$ from $R_e$ with an arbitrary flux. *Checked by:* `check_s7` in `scratch/check.py`: S7: (R_e - L_sub R_m) - [conduction + latent source] = 0 ; J present: False ; tangential excess Q+ + Q- = -1.6653345369377348e-16

### S8. 4.8: vapor positivity without a sigma_v factor

At a first zero of $\rho_v$ ($\rho_v=0$, $\nabla\rho_v=0$), the divergence of the new flux reduces to $-\psi D_v\mathbf M:\nabla\nabla\rho_v$. $\mathbf M$ is positive semidefinite (S4) and the Hessian is too, so this term is non-positive and the vapor storage rate is non-negative. $G_{lim}$ forces $\partial_t\phi\le0$ there (S050 S7). So the S050/S071 positivity argument holds without $\sigma_v$.

$$
wa_g\partial_t\rho_v\big|_{\rho_v=0,\nabla\rho_v=0}=-w\rho_i\partial_t\phi+\psi D_v\,\mathbf M:\nabla\nabla\rho_v\ge0
$$

*Uses:* S4, given. *Operation:* evaluate $\nabla\cdot(\psi\mathbf J)$ at a first zero; trace inequality for PSD matrices. *Checked by:* `check_s8` in `scratch/check.py`: S8: div(psi J) at a first zero minus -psi D_v (M:H) = 0 ; min over 20000 random PSD H of (M:H)/tr H = 1.703e-05 (>= 0: True)

### S9. 4.3: conservation form kept

$R_m$ and $R_e$ are still pure divergence laws. $F_1=\psi\mathbf J$ and $F_1=\mathbf F_E$ are the physical fluxes, and $F_0$ holds only the time derivatives of the storages, which are unchanged. Integrating over $\Omega$ leaves only boundary fluxes.

$$
\frac{d}{dt}\int_\Omega w(\rho_i\phi+a_g\rho_v)dV=-\oint_{\partial\Omega}\psi\mathbf J\cdot\boldsymbol\nu\,dA,\qquad\frac{d}{dt}\int_\Omega\big[C(T-T_0)+L_{sub}wa_g\rho_v\big]dV=-\oint_{\partial\Omega}\mathbf F_E\cdot\boldsymbol\nu\,dA
$$

*Uses:* S4, S7. *Operation:* integrate over $\Omega$ and apply the divergence theorem. *Checked by:* `check_s9` in `scratch/check.py`: S9: periodic sample: int d_x(psi J) = 0.00e+00 (scale 2.7e-09) ; int d_x F_E = 1.37e-11 (scale 6.1e+04)

### S10. Rest states, and so Gibbs-Thomson, unchanged

The mobility bounds the quadratic form from below by $a_g|\mathbf g|^2$. For a closed sample at rest, multiplying $\nabla\cdot(\psi\mathbf J)=0$ by $\rho_vT$ and integrating gives $\mathbf g=0$ wherever $\psi>0$. That is the same rest state as S071, where $\phi_t=0$ removes the anti-trapping term. So the curvature (Gibbs-Thomson) result is unchanged exactly.

$$
\int_\Omega\psi\frac{D_v}{T}\,\mathbf g\cdot\mathbf M\mathbf g\,dV=0,\quad\mathbf g\cdot\mathbf M\mathbf g\ge a_g|\mathbf g|^2\ \Rightarrow\ \mathbf g=\nabla(\rho_vT)=0
$$

*Uses:* S4, S9. *Operation:* multiply by $\rho_vT$, integrate by parts, use $\mathbf g\cdot\mathbf M\mathbf g\ge a_g|\mathbf g|^2$. *Checked by:* `check_s10` in `scratch/check.py`: S10: min of g.M.g / (a_g |g|^2) over 20000 random cases = 1.000000 (>= 1: True)

### S11. 4.2: kinetic error over the full ranges of T and alpha_c

$\tau_\phi$ keeps $a_k=0.5539003$, while the new flux produces $a_k'=a_k-\pi c_n/4$ (S6). Inserting this in S041 S10 gives an extra kinetic term. Relative to $\rho_i\beta_{sub}v_n$ it is at most $e_{kin}$. At $c_n=10^{-5}$ it is $1.3\times10^{-5}$ at $\alpha_c=1$, 193.15 K (the worst case), $1.3\times10^{-8}$ at $\alpha_c=10^{-3}$, and $1.3\times10^{-9}$ at $\alpha_c=10^{-4}$.

$$
\frac{\delta\beta}{\beta_{sub}}=\frac{\pi c_n}{4}\Big(1-\frac{\rho_v}{\rho_i}\Big)\frac{W}{\ell_k}\le e_{kin}=\frac{\pi c_nW}{4\ell_k}\le1.33\times10^{-5}
$$

*Uses:* S6, A1, A6. *Operation:* substitute $a_k'$ into S041 S10 and divide by $\rho_i\beta_{sub}v_n$; evaluate at 193.15, 233.15, 273.15 K and $\alpha_c=10^{-4},10^{-3},1$. *Checked by:* `check_s11` in `scratch/check.py`: S11: T=193.15 a=1e-04 W/ell_k=1.691e-04 e_kin<=1.33e-09 ; T=193.15 a=1e-03 e_kin<=1.33e-08 ; T=193.15 a=1e+00 W/ell_k=1.691e+00 e_kin<=1.33e-05 ; T=233.15 a=1e-03 e_kin<=1.04e-08 ; a=1e+00 1.04e-05 ; T=273.15 a=1e-04 8.44e-10 ; a=1e-03 8.44e-09 ; a=1e+00 8.44e-06 ; max 1.33e-05

### S12. Ice-side interface jump over the ranges

The jump between the ice-side and gas-side extrapolated vapor densities is $(\rho_i-\rho_v)(v_nW/D_v)(F_--F_+)$. Relative to the kinetic departure $\rho_i\beta_{sub}v_n$, it equals $(F_--F_+)W/\ell_k$. At $c_n=\delta_a$, $\delta F_-/\hat F=5.1\times10^{-3}$. The jump is $4.2\times10^{-3}$ of the kinetic departure at $\alpha_c=1$ (193.15 K), $4.2\times10^{-6}$ at $\alpha_c=10^{-3}$, and $4\times10^{-7}$ at $\alpha_c=10^{-4}$. It lies on the ice side, where vapor has no physical meaning, and the gas-side condition (S11) is not affected.

$$
\frac{|\rho_v^{ice}(0)-\rho_v^{gas}(0)|}{\rho_i\beta_{sub}v_n}=(F_--F_+)\Big(1-\frac{\rho_v}{\rho_i}\Big)\frac{W}{\ell_k}\approx\frac{\pi c_n}{4\sqrt{\delta_a}}\frac{W}{\ell_k}\le4.2\times10^{-3}
$$

*Uses:* S6, A1, A6. *Operation:* match the inner solution on both sides (S041 S7) and divide by $\rho_i\beta_{sub}v_n$. *Checked by:* `check_s12` in `scratch/check.py`: S12: dF_-/F_hat = 5.067e-03 ; T=193.15 a=1e-04 jump/(rho_i beta v)=4.20e-07 ; a=1e-03 4.20e-06 ; a=1e+00 4.20e-03 ; T=233.15: 3.28e-07, 3.28e-06, 3.28e-03 ; T=273.15: 2.67e-07, 2.67e-06, 2.67e-03

### S13. Leak through ice with the enhanced tails

In the ice tail $u=1-\phi_0\approx e^{-\sqrt2d/W}$, so $M_n\approx\delta_a+2u^2/c_n^2$ for $c_n\ll\sqrt{2\delta_a}$. The core stays at $\delta_a$ only beyond the depth $d^*$ where $2u^2/c_n^2=\delta_a$. So each tail shortens the S071 slab by $d^*$ instead of $(W/\sqrt2)\ln(1/\delta_a)$. A numerical slab confirms $\Delta_n$ to $10^{-4}$ relative for $c_n\le10^{-5}$. At $c_n=\delta_a=10^{-5}$, $\Delta_n=4.12\,\mu$m (S071: 2.69 $\mu$m), and the worst leak at $\ell_p=10\,\mu$m is $5.2\times10^{-3}<\epsilon_{leak}$.

$$
L_{eff}=\ell_p-\Delta_n,\quad\Delta_n=2d^*=\sqrt2W\ln\frac{\sqrt2}{c_n\sqrt{\delta_a}},\quad r_{leak}=\delta_a\frac{\ell_p+2\ell_k}{\ell_p-\Delta_n}\le5.24\times10^{-3}
$$

*Uses:* S4, A5, A6. *Operation:* integrate $\delta_a\int dx/M_n$ across a slab; dominant balance in the tails. *Checked by:* `check_s13` in `scratch/check.py`: S13: S071 (a_g only): shortening 2.6894e-06 vs sqrt2 W ln(1/da) 2.6894e-06 ; c_n=1e-03: shortening 3.0776e-06 formula 3.0393e-06 ; c_n=1e-05: shortening 4.1155e-06 formula 4.1151e-06 ; c_n=1e-07: 5.1908e-06 vs 5.1909e-06 ; c_n=1e-09: 6.2666e-06 vs 6.2666e-06 ; ln_n = 17.616, Delta_n = 4.1151e-06 m ; T=273.15 a=1e-04 r_leak=5.24e-03 da_bound=1.91e-05 lp_min=7.20e-06 ; T=193.15 a=1e-04 r_leak=3.34e-03 lp_min=6.07e-06 ; T=273.15 a=1e-03 r_leak=5.40e-04 lp_min=4.43e-06 ; a=1: r_leak=1.75e-05 lp_min=4.12e-06

### S14. Bounds and value rule for c_n; no new length

The upper bound comes from $\delta F_-\le\epsilon_F\hat F$ (S6, A4). The lower bound comes from $r_{leak}\le\epsilon_{leak}$ at $\ell_{k,max}$ (S13). Together they give $6.2\times10^{-11}\le c_n\le1.97\times10^{-5}$. I take $c_n=\delta_a=10^{-5}$, a factor 2 inside the upper bound. $\epsilon_n=c_n/W$ scales with $W$, so there is no new numerical length: the mesh rule $h=W$ resolves it, and the S048/S049 bounds on $W$, $\xi_g$, $\ell_s$ are unchanged, because $a_k$ moves by only $7.9\times10^{-6}$.

$$
\sqrt{\frac{2}{\delta_a}}\exp\Big(-\frac{\ell_p-\delta_a(\ell_p+2\ell_{k,max})/\epsilon_{leak}}{\sqrt2W}\Big)=6.2\times10^{-11}\le c_n\le\frac{4\epsilon_F\hat F\sqrt{\delta_a}}{\pi}=1.97\times10^{-5},\quad c_n=\delta_a,\ \epsilon_n=\frac{c_n}{W}
$$

*Uses:* S6, S13, A4, A5. *Operation:* solve $\delta F_-\le\epsilon_F\hat F$ and $r_{leak}(\ell_{k,max})\le\epsilon_{leak}$ for $c_n$. *Checked by:* `check_s14` in `scratch/check.py`: S14: ell_kmax=1.5376e-03 ; c_n upper = 1.973e-05 (numeric dF_-/F_hat there = 0.0100) ; c_n lower = 6.24e-11 ; value c_n = 1e-05 within: True

### S15. Which S071 items change

The storages are identical, so the S071 chain-rule defect, and with it $\tau_{acc}$, $\tau_{ro}$, $\tau_m$, $f_s$, $E_{past}$ and $\eta_{ceil}$, are unchanged. $\epsilon_\rho$ and $f_{th}$ do not involve the flux, so they are unchanged. $\delta_a=10^{-5}$ is kept; its upper bound now uses $\Delta_n$ (1.91e-5 at the worst case, was 2.37e-5), and its lower bound is unchanged. $P_{def}$ keeps its definition, with $\phi_t$ read as $\partial_t\phi$. $G_{lim}$ keeps its form with $\partial_t\phi$ in $F_0$, which the format allows, and $w\tau_\phi(\partial_t\phi+G_{lim})$ stays nondecreasing in $\partial_t\phi$.

$$
\delta m=w(1-\delta_a)\Delta\phi\,\Delta\rho_v\ (\text{unchanged}),\quad\delta_a\le\epsilon_{leak}\frac{\ell_p-\Delta_n}{\ell_p+2\ell_{k,max}}=1.91\times10^{-5},\quad P_{def}=\frac1{V_p}\int_\Omega w|\partial_t\phi|\,dV
$$

*Uses:* S4, S13, A2, A7. *Operation:* compare the new storage with S071's; recompute the chain-rule defect; test the monotonicity of the $\phi$ rate term. *Checked by:* `check_s15` in `scratch/check.py`: S15: storage new - S071 = 0 ; chain-rule defect = -w*(delta_a - 1)*(phi0 - phi1)*(r0 - r1) ; w tau (p + G_lim(p)) nondecreasing in p over 2000 cases: True

### S16. Unknown fields, contract maps, values in grains

The fields are $(\psi_s,\phi,\rho_v,T)$, with the four equations $R_{\psi_s},R_\phi,R_m,R_e$; $\phi_t$ and $R_{\phi_t}$ are gone. Each field follows from the contract pointwise. $\psi_s$ is exact on $[0,1]$, where the maximum principle (S050 S7) keeps it. A discrete overshoot maps to the clamp value, which gives the same $\psi$ and $w$ in every other equation, and $R_{\psi_s}$ re-solves $\psi_s$ from $P_m$. Inside grains: $\phi=0$, $\rho_v=\rho_{v,0}$ (frozen, no meaning there), and $\psi_s$ and $T$ are physical.

$$
u=(\psi_s,\phi,\rho_v,T);\ f_i=w\phi,\ f_g=w(1-\phi),\ f_r=1-w;\ \psi_s=S_m^{-1}\Big(\frac{f_i+f_g-\delta_w}{1-\delta_w}\Big),\ \phi=\frac{f_i}{f_i+f_g};\ \text{grains: }\phi=0,\ \rho_v=\rho_{v,0}
$$

*Uses:* S4, given. *Operation:* evaluate the fractions; invert $w$, $S_m$ and the ice share pointwise. *Checked by:* `check_s16` in `scratch/check.py`: S16: round trip on 0.1<=psi_s<=0.9: max|psi_s err| = 3.9e-14, max|phi err| = 1.1e-16 ; fields: psi_s, phi, rho_v, T (no phi_t) ; S_m(-0.2) = 0.0 = S_m(0); S_m(1.2) = 1.0 = S_m(1)

### S17. Units

Both terms of $\mathbf J$ are in kg m$^{-2}$ s$^{-1}$, because $\epsilon_n$ is in m$^{-1}$ and $\mathbf M$ is dimensionless. The terms of $R_m$ are in kg m$^{-3}$ s$^{-1}$, and the two parts of $\mathbf F_E$ are in W m$^{-2}$. $e_{kin}$, $c_n$, $\delta a_k$ and $\delta F_-$ are dimensionless, and $\Delta_n$ is a length.

$$
[\mathbf J]=\mathrm{kg\,m^{-2}s^{-1}},\ [\epsilon_n]=\mathrm m^{-1},\ [R_m]=\mathrm{kg\,m^{-3}s^{-1}},\ [\mathbf F_E]=\mathrm{W\,m^{-2}},\ [e_{kin}]=1,\ [\Delta_n]=\mathrm m
$$

*Uses:* S4, S11, S13. *Operation:* pint evaluation of each term. *Checked by:* `check_s17` in `scratch/check.py`: S17: J terms kg m^-2 s^-1: True ; R_m terms equal: True ; F_E terms W m^-2: True ; eps_n = 1 / meter ; e_kin dimensionless ; Delta_n meter

### S18. Collected result

The tuple holds the four field equations ($R_{\psi_s}$ unchanged; $R_\phi$ with $\partial_t\phi$; $R_m$ and $R_e$ with the new $\mathbf J$), then $\epsilon_n$, the value rule, the upper bound on $c_n$, the new $\delta_a$ bound, $\Delta_n$, the three error sizes, and the forward and back contract. The check parses it. Every name is declared, and no $\phi_t$, E, e, pi, sqrt, exp, log, Max or Min appears.

$$
(R_{\psi_s},R_\phi,R_m,R_e,R_{\epsilon_n},R_{c_n},R_{c_n}^{up},R_{\delta_a}^{up},R_{\Delta_n},R_{\delta a_k},R_{\delta F},R_{e_{kin}},R_{f_i},R_{f_g},R_{f_r},R_{\psi_s}^{back},R_\phi^{back})=0
$$

*Uses:* S4, S6, S11, S12, S13, S14, S15, S16. *Operation:* collect the relations. *Checked by:* `check_result` in `scratch/check.py`: RESULT: len 17 ; undeclared [] ; reserved/forbidden used [] ; chars 6432 ; phi_t-free: True

## Result

$$
\begin{aligned}&R_{\psi_s}=\psi_s-P_m-\nabla\cdot(\ell_s^2\nabla\psi_s)=0,\\&R_\phi=w\tau_\phi(T,\rho_v)\big(\partial_t\phi+G_{lim}(\partial_t\phi,\rho_v,T)\big)-\nabla\cdot(\psi W^2\nabla\phi)+\psi f'(\phi)-\psi\lambda_cg'(\phi)U-\sqrt2W\cos\theta\,\phi(1-\phi)|\nabla\psi|=0,\\&R_m=-\partial_t\big[w(\rho_i\phi+a_g\rho_v)\big]-\nabla\cdot(\psi\mathbf J)=0,\quad R_e=-\partial_t\big[C(T-T_0)+L_{sub}wa_g\rho_v\big]-\nabla\cdot\big(-k\nabla T+L_{sub}\psi\mathbf J\big)=0,\\&\mathbf J=-\frac{D_v(T)}{T}\Big[a_g\mathbf I+(1-a_g)\frac{\nabla\phi\otimes\nabla\phi}{|\nabla\phi|^2+\epsilon_n^2}\Big]\nabla(\rho_vT),\quad\epsilon_n=\frac{c_n}{W},\ c_n=\delta_a,\\&\sqrt{\tfrac{2}{\delta_a}}e^{-(\ell_p-\delta_a(\ell_p+2\ell_{k,max})/\epsilon_{leak})/(\sqrt2W)}\le c_n\le\frac{4\epsilon_F\hat F\sqrt{\delta_a}}{\pi},\quad\delta_a\le\epsilon_{leak}\frac{\ell_p-\Delta_n}{\ell_p+2\ell_{k,max}},\ \Delta_n=\sqrt2W\ln\frac{\sqrt2}{c_n\sqrt{\delta_a}},\\&\delta a_k=-\frac{\pi c_n}{4},\ \delta F_-=\frac{\pi c_n}{4\sqrt{\delta_a}},\ e_{kin}=\frac{\pi c_nW}{4\ell_k},\quad f_i=w\phi,\ f_g=w(1-\phi),\ f_r=1-w,\ \psi_s=S_m^{-1}\Big(\frac{f_i+f_g-\delta_w}{1-\delta_w}\Big),\ \phi=\frac{f_i}{f_i+f_g}\end{aligned}
$$

Graded SymPy form:

```
(psi_s(x, y, z, t) - pore_mask(x, y, z) - Derivative(ell_s**2*Derivative(psi_s(x, y, z, t), x), x) - Derivative(ell_s**2*Derivative(psi_s(x, y, z, t), y), y) - Derivative(ell_s**2*Derivative(psi_s(x, y, z, t), z), z), (delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*tau_phi(T(x, y, z, t), rho_v(x, y, z, t))*(Derivative(phi(x, y, z, t), t) + G_lim(Derivative(phi(x, y, z, t), t), rho_v(x, y, z, t), T(x, y, z, t))) - Derivative(W**2*S_sh(psi_s(x, y, z, t))*Derivative(phi(x, y, z, t), x), x) - Derivative(W**2*S_sh(psi_s(x, y, z, t))*Derivative(phi(x, y, z, t), y), y) - Derivative(W**2*S_sh(psi_s(x, y, z, t))*Derivative(phi(x, y, z, t), z), z) + 2*S_sh(psi_s(x, y, z, t))*phi(x, y, z, t)*(1 - phi(x, y, z, t))*(1 - 2*phi(x, y, z, t)) - 30*S_sh(psi_s(x, y, z, t))*lam_c(T(x, y, z, t))*phi(x, y, z, t)**2*(1 - phi(x, y, z, t))**2*(rho_v(x, y, z, t)/rho_vs(T(x, y, z, t)) - 1) - 2**(1/2)*W*cos_theta*phi(x, y, z, t)*(1 - phi(x, y, z, t))*(Derivative(S_sh(psi_s(x, y, z, t)), x)**2 + Derivative(S_sh(psi_s(x, y, z, t)), y)**2 + Derivative(S_sh(psi_s(x, y, z, t)), z)**2)**(1/2), -Derivative((delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*(rho_i*phi(x, y, z, t) + a_g(phi(x, y, z, t))*rho_v(x, y, z, t)), t) - Derivative(S_sh(psi_s(x, y, z, t))*(-D_v(T(x, y, z, t))/T(x, y, z, t)*(a_g(phi(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), x) + (1 - a_g(phi(x, y, z, t)))*(Derivative(phi(x, y, z, t), x)*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), x) + Derivative(phi(x, y, z, t), y)*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), y) + Derivative(phi(x, y, z, t), z)*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), z))*Derivative(phi(x, y, z, t), x)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2 + c_n**2/W**2))), x) - Derivative(S_sh(psi_s(x, y, z, t))*(-D_v(T(x, y, z, t))/T(x, y, z, t)*(a_g(phi(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), y) + (1 - a_g(phi(x, y, z, t)))*(Derivative(phi(x, y, z, t), x)*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), x) + Derivative(phi(x, y, z, t), y)*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), y) + Derivative(phi(x, y, z, t), z)*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), z))*Derivative(phi(x, y, z, t), y)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2 + c_n**2/W**2))), y) - Derivative(S_sh(psi_s(x, y, z, t))*(-D_v(T(x, y, z, t))/T(x, y, z, t)*(a_g(phi(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), z) + (1 - a_g(phi(x, y, z, t)))*(Derivative(phi(x, y, z, t), x)*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), x) + Derivative(phi(x, y, z, t), y)*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), y) + Derivative(phi(x, y, z, t), z)*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), z))*Derivative(phi(x, y, z, t), z)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2 + c_n**2/W**2))), z), -Derivative((c_i*rho_i*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*phi(x, y, z, t) + C_g*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*(1 - phi(x, y, z, t)) + c_r*rho_r*(1 - (delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))))*(T(x, y, z, t) - T_0) + L_sub*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*a_g(phi(x, y, z, t))*rho_v(x, y, z, t), t) - Derivative(-(k_i*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*phi(x, y, z, t) + k_a*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*(1 - phi(x, y, z, t)) + k_r*(1 - (delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))))*Derivative(T(x, y, z, t), x) + L_sub*S_sh(psi_s(x, y, z, t))*(-D_v(T(x, y, z, t))/T(x, y, z, t)*(a_g(phi(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), x) + (1 - a_g(phi(x, y, z, t)))*(Derivative(phi(x, y, z, t), x)*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), x) + Derivative(phi(x, y, z, t), y)*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), y) + Derivative(phi(x, y, z, t), z)*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), z))*Derivative(phi(x, y, z, t), x)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2 + c_n**2/W**2))), x) - Derivative(-(k_i*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*phi(x, y, z, t) + k_a*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*(1 - phi(x, y, z, t)) + k_r*(1 - (delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))))*Derivative(T(x, y, z, t), y) + L_sub*S_sh(psi_s(x, y, z, t))*(-D_v(T(x, y, z, t))/T(x, y, z, t)*(a_g(phi(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), y) + (1 - a_g(phi(x, y, z, t)))*(Derivative(phi(x, y, z, t), x)*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), x) + Derivative(phi(x, y, z, t), y)*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), y) + Derivative(phi(x, y, z, t), z)*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), z))*Derivative(phi(x, y, z, t), y)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2 + c_n**2/W**2))), y) - Derivative(-(k_i*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*phi(x, y, z, t) + k_a*(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*(1 - phi(x, y, z, t)) + k_r*(1 - (delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))))*Derivative(T(x, y, z, t), z) + L_sub*S_sh(psi_s(x, y, z, t))*(-D_v(T(x, y, z, t))/T(x, y, z, t)*(a_g(phi(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), z) + (1 - a_g(phi(x, y, z, t)))*(Derivative(phi(x, y, z, t), x)*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), x) + Derivative(phi(x, y, z, t), y)*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), y) + Derivative(phi(x, y, z, t), z)*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), z))*Derivative(phi(x, y, z, t), z)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2 + c_n**2/W**2))), z), eps_n - c_n/W, c_n - delta_a, c_n - eps_F*F_hat*delta_a**(1/2)/0.785398163397448, delta_a - eps_leak*(ell_p - 2**(1/2)*W*ln_n)/(ell_p + 2*ell_kmax), Delta_n - 2**(1/2)*W*ln_n, dak + 0.785398163397448*c_n, dFm - 0.785398163397448*c_n/delta_a**(1/2), e_kin - 0.785398163397448*c_n*W/ell_k, f_i(x, y, z, t) - (delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*phi(x, y, z, t), f_g(x, y, z, t) - (delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))*(1 - phi(x, y, z, t)), f_r(x, y, z, t) - (1 - (delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, t)))), psi_s(x, y, z, t) - S_inv((f_i(x, y, z, t) + f_g(x, y, z, t) - delta_w)/(1 - delta_w)), phi(x, y, z, t) - f_i(x, y, z, t)/(f_i(x, y, z, t) + f_g(x, y, z, t)))
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Second-order inner terms where anti-trapping and normal-enhanced diffusion differ | They agree exactly at first order in $Wv_n/D_v$ and $W\chi$ (S5). The difference is $O((Wv_n/D_v)^2,(W\chi)^2)$, the same order S041 already neglects: $Wv_n/D_v\le5\times10^{-6}$, and $(W\chi)^2$ is covered by the S048 bound. |
| Factor $1+\delta_a\rho_v/(\rho_i-\rho_v)$ in the inner profile | At most $10^{-5}\times5.3\times10^{-6}\approx5\times10^{-11}$ at 273.15 K (S5). Kept in the model. |
| Shift $\delta a_k=-\pi c_n/4$ of the kinetic constant | Kept in the model (it is not absorbed into $\tau_\phi$). Its relative effect on $\beta_{sub}$ is at most $1.3\times10^{-5}$ at $\alpha_c=1$ and 193.15 K, and $1.3\times10^{-8}$ at $\alpha_c=10^{-3}$ (S11). |
| Ice-side jump from $\delta F_-$ | Kept in the model. It is $4.2\times10^{-3}$ of the kinetic departure at $\alpha_c=1$ and $4.2\times10^{-6}$ at $\alpha_c=10^{-3}$. It lies in ice, where vapor storage is $\delta_a$-weighted (S12). |
| Discrete resolution of the ice tail down to depth $d^*\approx12.5W$ | $\Delta_n$ assumes the continuous tanh tail. With quadratic splines at $h=W$, the deep-tail error shifts $d^*$ by $O(W)$, about $0.17\,\mu$m against $L_{eff}=5.9\,\mu$m: about a 3% change in $r_{leak}$, which still leaves a margin of 1.9 below $\epsilon_{leak}$. |
| Solver noise in $\phi$ inside bulk ice | The projector stays off in bulk ice only if $\|\nabla\phi\|W\ll c_n\sqrt{\delta_a}\approx3\times10^{-8}$. Round-off ($\sim10^{-16}$) meets this. A loose Newton tolerance on $\phi$ might not; this is flagged as a question. |
| Normal enhancement at ice-grain contacts and in non-equilibrium $\phi$ profiles | There $\nabla\phi$ follows the wall normal, and the flux into the grain is still cut by $\psi$. The tangential mobility along the wall stays $a_g$, so the S048 wall-film paths are unchanged. At rest the term is zero ($\mathbf g=0$, S10). Not estimated further. |

## Questions

- {'to': 'foreman', 'text': "The work order lists a 'G_lim floor' among the S071 items, but neither S071 nor any input defines a G_lim floor (S070 and S074 were not passed to me). I kept G_lim in its S050 form, Max(0, eps_v rho_vs/rho_v - 1) Max(d_t phi, 0), with d_t phi now a time derivative in F_0. Please check this against the S074.Q3 decision, or pass S074 to the model-file step."}
- {'to': 'foreman', 'text': "The replacement of the anti-trapping current by a diffusivity enhanced along the interface normal is my own derivation. No checked claim supports it, though S5-S6 show that it reproduces the S041 inner profile, a_k and F_+ = F_- at first order. A reader step could look for support: search terms 'anisotropic diffusivity anti-trapping phase field', 'normal diffusion interface tensor mobility one-sided model'."}
- {'to': 'foreman', 'text': 'Changed known limit: the ice tails now conduct like gas to a depth of 12.5 W instead of 8.1 W. The thinnest ice that leaks at most 1% grows from 5.8 to 7.2 um at alpha_c = 1e-4 and from 3.0 to 4.4 um at alpha_c = 1e-3. The delta_a upper bound drops from 2.37e-5 to 1.91e-5, and delta_a = 1e-5 still meets it. Please confirm this is acceptable. A smaller penalty is not possible: c_n is already within a factor 2 of its accuracy bound (eps_F = 0.01, my choice).'}
- {'to': 'foreman', 'text': 'Recoverability is exact for the model fields (psi_s, phi, rho_v, T). If the code uses a generalized-alpha integrator, PetIGA stores the time-derivative vector as integrator state; backward Euler does not. Restart from contract quantities then needs either backward Euler, or a first step that re-initializes the rate vector.'}
- {'to': 'foreman', 'text': 'Solver condition for the model-file step: in bulk ice, the Newton tolerance on phi must keep \|grad phi\| W well below c_n sqrt(delta_a) = 3e-8. Otherwise the normal projector switches on inside the ice and raises the leak.'}

