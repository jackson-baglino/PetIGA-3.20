# 20261124-110337_S015_derive

Run `20261124-114925_20261124-110337_S015_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Derive the phase-field (phi) equation of chosen candidate C, with the fixed grain field psi, and settle open question S014.Q3. Show in small graded steps: (1) the phi equation in the conservation form of brief section 6, with the wetting or contact-angle contribution at the grain surface taken from the smoothed-boundary, diffuse-solid or energy-based contact-angle claims; (2) how phi is determined at every point inside the grain (psi=0), so that the phi row of the Jacobian is not singular there, while the equation in the pore is unchanged; (3) that the moving ice surface recovers Gibbs-Thomson with the known capillary length d0 and the Kaempfer & Plapp interface kinetics, with the Moure & Fu time scaling; (4) every phase-field parameter that is not a physical constant (relaxation time, coupling, any regularization parameter) derived as a named formula in the solver's eps and constants from parameters.json, combining only constants whose defining equations are in the same form (brief section 4); (5) the reduction at psi=1 to the current model, with differences stated. Cite claim IDs and equation numbers and pages, marked 'equation, not quote-checked'. Invent no values. Record every doubt as a question.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen model (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...). Declare every symbol and function you use in symbols, with units and a typical SI value at -20 C; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example phi(x, y, z, t).

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\phi$ | ice fraction of the pore space, phi(x,y,z,t) (1 ice, 0 gas); ice volume fraction is psi*phi | 1 | 0.5 | introduced |
| $\psi$ | given fixed grain field psi(x,y,z), 1 in pore, 0 in grain (written without t so that d_t psi = 0, as in S013/S014) | 1 | 1 | introduced |
| $\rho_v$ | vapor density field rho_v(x,y,z,t) | $\mathrm{kg\,m^{-3}}$ | 0.000849 | introduced |
| $T$ | temperature T(x,y,z,t), degrees C as in the solver | $\mathrm{degC}$ | -20 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density over flat ice, rho_a b p_vs(T+T_abs0)/(p_atm - p_vs(T+T_abs0)) with the ASHRAE p_vs (parameters.json b_vs, ashrae_K0..K5, rho_a, p_atm, T_abs0); argument T in degrees C | $\mathrm{kg\,m^{-3}}$ | 0.000849 | introduced |
| $\rho_{vs}(T_0)$ | saturation vapor density at T_0 (parameters.json rho_vs) | $\mathrm{kg\,m^{-3}}$ | 0.000849 | introduced |
| $\rho_i$ | density of ice (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $\epsilon$ | interface width read from the solver (from: eps); decay length of the logistic profile | $\mathrm{m}$ | 8.58e-07 | introduced |
| $\tau_\phi$ | phase-field relaxation time, eps*lambda_phi*(beta/a1 + a2*eps*(1/D_heat + 1/D_v(T0))) (step S11) | $\mathrm{s}$ | 5.86e+03 | introduced |
| $\lambda_\phi$ | phase-field coupling constant, a1*eps*rho_i/(d0*rho_vs(T0)) = a1*eps/d0' (step S11) | 1 | 4.58e+09 | introduced |
| $\cos\theta$ | cosine of the Young contact angle theta of ice on grain, measured through the ice (parameters.json theta = 90 deg gives 0) | 1 | 0 | introduced |
| $\theta$ | Young contact angle of ice on grain, through the ice (parameters.json) | $\mathrm{degree}$ | 90 | introduced |
| $d_0$ | capillary length, supersaturation form (parameters.json) | $\mathrm{m}$ | 1.01e-09 | introduced |
| $d_0'$ | capillary length in density form, d0 rho_vs(T0)/rho_i (K&P Eq. 25) | $\mathrm{m}$ | 9.37e-16 | introduced |
| $\beta$ | Hertz-Knudsen kinetic coefficient in density form, K&P beta' (parameters.json beta) | $\mathrm{s\,m^{-1}}$ | 7.33 | introduced |
| $\beta_\sigma$ | kinetic coefficient in supersaturation form (parameters.json) | $\mathrm{s\,m^{-1}}$ | 7.94e+06 | introduced |
| $a_1$ | thin-interface constant of the current code's phi form (parameters.json) | 1 | 5 | introduced |
| $a_2$ | thin-interface constant of the current code's phi form (parameters.json) | 1 | 0.158 | introduced |
| $D_{heat}$ | mean thermal diffusivity of ice and air, (k_i/C_i + k_a/C_a)/2, as in the current code | $\mathrm{m^{2}\,s^{-1}}$ | 7.78e-06 | introduced |
| $D_v(T_0)$ | vapor diffusivity in air at T0 (parameters.json D_v) | $\mathrm{m^{2}\,s^{-1}}$ | 1.9e-05 | introduced |
| $k_i$ | thermal conductivity of ice (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 2.29 | introduced |
| $k_a$ | thermal conductivity of air (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 0.02 | introduced |
| $C_i$ | volumetric heat capacity of ice (parameters.json) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.8e+06 | introduced |
| $C_a$ | volumetric heat capacity of air (parameters.json) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.4e+03 | introduced |
| $\gamma$ | ice-vapor surface energy (parameters.json) | $\mathrm{J\,m^{-2}}$ | 0.109 | introduced |
| $\gamma_{gv}$ | grain-vapor surface energy (enters only through cos theta; no value needed) | $\mathrm{J\,m^{-2}}$ | 0.1 | introduced |
| $\gamma_{gi}$ | grain-ice surface energy (enters only through cos theta; no value needed) | $\mathrm{J\,m^{-2}}$ | 0.1 | introduced |
| $f(\phi)$ | double-well potential phi^2(1-phi)^2/2; f'(phi) = phi(1-phi)(1-2phi) | 1 | 0.03 | introduced |
| $g(\phi)$ | coupling function phi^2(1-phi)^2 | 1 | 0.06 | introduced |
| $h(\phi)$ | wall interpolation 3phi^2 - 2phi^3, h(0)=0, h(1)=1, h'(phi)=6phi(1-phi) | 1 | 0.5 | introduced |
| $\tilde F$ | nondimensional free energy of the phi equation, bulk plus wall (physical energy = (6 gamma/eps) F_tilde) | $\mathrm{m^{3}}$ | 1e-18 | introduced |
| $\tilde F_b$ | bulk part of F_tilde, int psi (eps^2/2 \|grad phi\|^2 + f(phi)) dV | $\mathrm{m^{3}}$ | 1e-18 | introduced |
| $\tilde F_w$ | wall part of F_tilde, int \|grad psi\| (eps/6)(gamma_gv/gamma - cos theta h(phi)) dV | $\mathrm{m^{3}}$ | 1e-18 | introduced |
| $\tilde\sigma$ | excess of F_b per unit area of a flat ice-vapor interface (= eps/6) | $\mathrm{m}$ | 1.43e-07 | introduced |
| $s$ | coordinate normal to an interface or wall (from grain into pore for the wall) | $\mathrm{m}$ | 1e-06 | introduced |
| $w$ | width of the psi profile across the grain surface | $\mathrm{m}$ | 8.6e-07 | introduced |
| $\phi_w$ | value of phi at the grain surface | 1 | 0.5 | introduced |
| $\hat{\mathbf n}_w$ | unit normal of the grain surface pointing from pore into grain, -grad psi/\|grad psi\| | 1 | 1 | introduced |
| $R_{pore}$ | phi residual before regularization, psi-weighted storage | 1 | 0 | introduced |
| $R_\phi$ | regularized phi residual (result) | 1 | 0 | introduced |
| $F_0^{\phi}$ | non-flux part of the phi residual in the solver form | 1 | 0 | introduced |
| $F_1^{\phi}$ | flux part of the phi residual, psi eps^2 grad phi | $\mathrm{m}$ | 0.5 | introduced |
| $\mu$ | variational derivative delta F_tilde/delta phi | 1 | 0.01 | introduced |
| $a_s$ | time-integrator shift, d(d_t u)/du, order 1/Delta t | $\mathrm{s^{-1}}$ | 1 | introduced |
| $J_{\phi\phi}$ | phi-phi block of the discrete Jacobian | 1 | 1 | introduced |
| $M_{w}$ | mass matrix weighted by the storage coefficient of d_t phi | 1 | 1 | introduced |
| $K_{\psi}$ | stiffness matrix of the flux psi eps^2 grad phi | 1 | 1 | introduced |
| $\Phi$ | Kaempfer & Plapp phase field (+1 ice, -1 air), 2phi - 1 | 1 | 0 | introduced |
| $W$ | Kaempfer & Plapp interface width | $\mathrm{m}$ | 1.21e-06 | introduced |
| $\tau_{KP}$ | Kaempfer & Plapp relaxation time | $\mathrm{s}$ | 1.17e+04 | introduced |
| $\lambda_{KP}$ | Kaempfer & Plapp coupling constant | 1 | 1.14e+09 | introduced |
| $a_1^{KP}$ | thin-interface constant in the K&P form (Eqs. 37-39) | 1 | 0.884 | introduced |
| $a_2^{KP}$ | thin-interface constant in the K&P form (Eq. 39) | 1 | 0.632 | introduced |
| $D$ | a diffusivity in K&P Eq. 39 (one diffusing field) | $\mathrm{m^{2}\,s^{-1}}$ | 1e-05 | introduced |
| $u$ | K&P dimensionless water field (Eq. 22) | 1 | 1e-07 | introduced |
| $u_{eq}(T)$ | K&P equilibrium value of u, (rho_vs(T) - rho_vs(T0))/rho_i | 1 | 0 | introduced |
| $\mathcal K$ | curvature of the ice surface | $\mathrm{m^{-1}}$ | 1e+05 | introduced |
| $v_n$ | normal velocity of the ice surface, positive for growth | $\mathrm{m\,s^{-1}}$ | 1e-09 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm, around $-20\,^\circ$C (work order).
- **A2.** A2: Candidate C (S012 choice.json), with the volume fractions $\psi\phi$, $\psi(1-\phi)$, $1-\psi$ and $\partial_t\psi=0$; the water equation is that of S014, with storage $\psi\rho_i\partial_t\phi$.
- **A3.** A3: The grain-surface energy is $\gamma_{gv}+(\gamma_{gi}-\gamma_{gv})h(\phi)$ per unit wall area, with $h=3\phi^2-2\phi^3$ so that $h'(0)=h'(1)=0$, and the surface integral is represented by $\int\|\nabla\psi\|\,dV$ (smoothed boundary). Frank's interpolation $g(C)$ is not printed in the claims, so this choice of $h$ is mine.
- **A4.** A4: The initial $\phi$ inside the grain is set by the initial-state script (0 is proposed, matching the round-trip rule $\phi=0$ where $\psi=0$); it has no physical meaning there because the ice fraction is $\psi\phi$.
- **A5.** A5: The solver integrates implicitly in time with a shift $a_s>0$.
- **A6.** A6: The Moure & Fu time-scaling factors are $\xi_T=\xi_v=1$, as in S013, so the diffusivities in $\tau_\phi$ are the physical ones at $T_0$; $d_0$, $\beta$ and $\rho_{vs}(T_0)$ in $\lambda_\phi$ and $\tau_\phi$ are taken at $T_0$ as in parameters.json.

## Derivation

### S1. Current profile and surface-energy scale

The current $\phi$ equation has the double well $f=\phi^2(1-\phi)^2/2$ and the gradient coefficient $\epsilon^2$ (parameters.json a1, defined_by). Its 1D equilibrium is the logistic profile that defines $\epsilon$. The excess $\tilde\sigma$ of the nondimensional energy per unit area is $\epsilon/6$. Physical energies therefore equal $6\gamma/\epsilon$ times nondimensional ones, which is the scale needed to put a wall energy into the same equation.

$$
\epsilon^2\phi''-f'(\phi)=0\ \text{for}\ \phi=\frac{1}{1+e^{-s/\epsilon}},\qquad \tilde\sigma=\int_{-\infty}^{\infty}\Big(\tfrac{\epsilon^2}{2}\phi'^2+f\Big)ds=\frac{\epsilon}{6},\qquad \frac{6\gamma}{\epsilon}\tilde\sigma=\gamma
$$

*Uses:* given. *Operation:* substitute the logistic profile; integrate the energy density over s. *Checked by:* `check_s1` in `scratch/check.py`: S1: eps^2 phi'' - f'(phi) for logistic profile = 0 ; sigma_tilde = eps/6 ; physical scale 6 gamma/eps * sigma_tilde = gamma

### S2. Bulk energy restricted to the pore

In the smoothed-boundary method, a pore-only integral is written as $\int\psi(\cdot)\,dV$ (Chadwick et al. 2018 Eq. 16, p. 5, chadwick_2018_c8fb-c003, equation, not quote-checked). The grain is a fixed field (oktasendra_2025_acc8-c002). Taking the variation of the $\psi$-weighted bulk energy puts $\psi$ inside the divergence of the gradient flux, so the flux vanishes in the grain.

$$
\tilde F_b=\int\psi\Big(\tfrac{\epsilon^2}{2}|\nabla\phi|^2+f(\phi)\Big)dV,\qquad \frac{\delta\tilde F_b}{\delta\phi}=\psi f'(\phi)-\nabla\cdot(\psi\epsilon^2\nabla\phi)
$$

*Uses:* S1, A2. *Operation:* variation of F_b with respect to phi (Euler-Lagrange). *Checked by:* `check_s2` in `scratch/check.py`: S2: dF_b/dphi - [psi f'(phi) - d_s(psi eps^2 phi_s)] = 0

### S3. Wall energy from Young's law

Frank et al. 2017 write the wall energy as a surface integral that interpolates between the two solid-fluid energies (Eq. 6, p. 3; Young Eq. 5, p. 3; equations, not quote-checked). The surface integral becomes $\int|\nabla\psi|\,dV$, since $\int|\nabla\psi|ds=1$ across the wall for any monotone $\psi$. With $h=3\phi^2-2\phi^3$ and Young's $\cos\theta=(\gamma_{gv}-\gamma_{gi})/\gamma$ (parameters.json theta), the ice-covered wall has energy $-\gamma\cos\theta$ per unit area relative to the gas-covered wall, as Young requires. Scaled by S1, the variation is $-\epsilon\cos\theta|\nabla\psi|\phi(1-\phi)$.

$$
\tilde F_w=\int|\nabla\psi|\,\frac{\epsilon}{6}\Big(\frac{\gamma_{gv}}{\gamma}-\cos\theta\,h(\phi)\Big)dV,\qquad \frac{\delta\tilde F_w}{\delta\phi}=-\epsilon\cos\theta\,|\nabla\psi|\,\phi(1-\phi),\qquad \frac{6\gamma}{\epsilon}\Delta\tilde F_w\big|_{\phi=1}^{\phi=0}=-\gamma\cos\theta=\gamma_{gi}-\gamma_{gv}
$$

*Uses:* S1, A3, given. *Operation:* replace the surface integral by int |grad psi| dV, divide by 6 gamma/eps, take the variation. *Checked by:* `check_s3` in `scratch/check.py`: S3: dF_w/dphi - [-eps cos(theta) |grad psi| phi(1-phi)] = 0 ; int |grad psi| ds = 1 ; wall energy ice minus gas per area = -cos_theta*gamma ; h'(phi) = -6*p*(p - 1) h(0),h(1) = 0 1

### S4. Contact-angle condition at the grain surface

Integrate the steady equation $\nabla\cdot(\psi\epsilon^2\nabla\phi)-\psi f'+\epsilon\cos\theta|\nabla\psi|\phi(1-\phi)=0$ across a $\psi$ layer of width $w$, with $\phi\approx\phi_w$ in the layer. As $w\to0$ this gives the natural boundary condition. In physical units it is Frank's Eq. 7 form, gradient coefficient times normal derivative equal to $\gamma\cos\theta\,h'(\phi)$, whose energy minimizers obey Young's law. Frank (frank_2017_c434-c009) states that this condition does not affect the mass balance. At $\theta=90^\circ$ it reduces to $\nabla\phi\cdot\hat{\mathbf n}_w=0$.

$$
\epsilon^2\,\partial_s\phi\big|_{pore}=-\epsilon\cos\theta\,\phi_w(1-\phi_w)+O(w)\ \Longleftrightarrow\ 6\gamma\epsilon\,\nabla\phi\cdot\hat{\mathbf n}_w=\gamma\cos\theta\,h'(\phi_w)
$$

*Uses:* S2, S3. *Operation:* integrate the steady 1D equation across the psi layer (pillbox), limit w -> 0. *Checked by:* `check_s4` in `scratch/check.py`: S4: eps^2 d_s phi|pore = cos_theta*eps*phi_w*(phi_w - 1) ; times 6 gamma/eps (physical): 6*cos_theta*gamma*phi_w*(phi_w - 1) ; compare Frank Eq.7 form  kappa grad C.n = gamma cos(theta) g'(C) with kappa = 6 gamma eps, g' = 6 phi(1-phi) for n into grain

### S5. Pore phi equation in the solver form

Multiply the current $\phi$ equation by $\psi$, which gives relaxation $\psi\tau_\phi\partial_t\phi=-\delta\tilde F/\delta\phi$ plus the $\psi$-weighted Kaempfer & Plapp driving term (K&P Eq. 33, p. 7, equation, not quote-checked). Then insert S2 and S3. The residual has the form $F_0-\nabla\cdot F_1$ of brief section 6, with $F_1^\phi=\psi\epsilon^2\nabla\phi$. Every term is dimensionless.

$$
R_{pore}=\psi\tau_\phi\partial_t\phi+\psi f'(\phi)-\psi\lambda_\phi g(\phi)\frac{\rho_v-\rho_{vs}(T)}{\rho_i}-\epsilon\cos\theta|\nabla\psi|\phi(1-\phi)-\nabla\cdot(\psi\epsilon^2\nabla\phi)
$$

*Uses:* S2, S3, given. *Operation:* substitute S2 and S3 into psi tau d_t phi = -dF/dphi + psi lambda g (rho_v - rho_vs)/rho_i. *Checked by:* `check_s5` in `scratch/check.py`: S5: F0 contains no second derivatives: True; units of all five terms -> dimensionless

### S6. Regularization in the grain (settles S014.Q3)

$R_{pore}$ vanishes identically where $\psi=0$, so $\phi$ is undetermined in the grain. Add $(1-\psi)\tau_\phi\partial_t\phi$. This is zero where $\psi=1$, so the pore equation is unchanged. It makes the storage weight $\tau_\phi$ everywhere, and in the grain $\phi$ keeps its initial value. It needs no new parameter. It is preferred to relaxation toward $\phi=0$ (which adds a wall energy of order $\gamma$ and changes $\theta$) and to unweighted diffusion of $\phi$ (which lets $\epsilon^2\nabla\phi$ cross the wall and destroys S4). The equilibrium $\partial_t\phi=0$, and with it the contact angle, is unchanged. It is the same unit-weight storage as the ghost vapor of S014.

$$
R_\phi=R_{pore}+(1-\psi)\tau_\phi\partial_t\phi,\qquad R_\phi\big|_{\psi=0}=\tau_\phi\partial_t\phi,\qquad (R_\phi-R_{pore})\big|_{\psi=1}=0
$$

*Uses:* S5, A4. *Operation:* add (1-psi) tau_phi d_t phi; evaluate at psi = 0 and psi = 1. *Checked by:* `check_s6` in `scratch/check.py`: S6: R_reg at psi=0: tau_phi*Derivative(phi(x, y, z, t), t) ; R_reg - R_pore at psi=1: 0 ; storage coefficient: tau_phi

### S7. The phi row of the Jacobian is regular

The implicit Jacobian of $R_\phi$ is $a_s$ times the storage-weighted mass matrix, plus the positive semidefinite matrix of $\psi\epsilon^2\nabla\phi$, plus $\psi f''(\phi)$. In the grain, only $a_s\tau_\phi$ remains, which is positive. In a 1D sample (gas, ice, pore and grain, $\psi$ down to $10^{-13}$), the smallest singular value goes from $4.6\times10^{-13}$ to $1.0$, and the condition number from $3.9\times10^{14}$ to $1.8\times10^{2}$.

$$
J_{\phi\phi}=a_s\tau_\phi M_w+K_\psi+\mathrm{diag}(\psi f''(\phi)),\qquad J_{\phi\phi}\big|_{\psi=0}=a_s\tau_\phi M_w\succ0
$$

*Uses:* S6, A5. *Operation:* Jacobian of R_phi with respect to phi; singular values of a 1D finite-difference sample. *Checked by:* `check_s7` in `scratch/check.py`: S7: unregularized: min singular value = 4.618e-13, cond = 3.872e+14; regularized: min singular value = 9.997e-01, cond = 1.789e+02; min psi in sample = 9.36e-14

### S8. Free-energy decrease

Without the vapor driving term, $R_\phi=0$ reads $\tau_\phi\partial_t\phi=-\mu$ with $\mu=\delta(\tilde F_b+\tilde F_w)/\delta\phi$. So $d\tilde F/dt=\int\mu\,\partial_t\phi\,dV=-\int\tau_\phi(\partial_t\phi)^2dV\le0$. The mobility $1/\tau_\phi$ is bounded everywhere. Without S6 it would be $1/(\psi\tau_\phi)$, which is unbounded in the grain.

$$
\frac{d\tilde F}{dt}=\int\mu\,\partial_t\phi\,dV=-\int\tau_\phi(\partial_t\phi)^2\,dV\le0
$$

*Uses:* S6, S2, S3. *Operation:* multiply by d_t phi and integrate (the boundary term vanishes by the psi factor in F_1). *Checked by:* `check_s8` in `scratch/check.py`: S8: integrand (dF/dphi) phi_t = -mu**2/tau_phi = -tau phi_t^2 = -mu**2/tau_phi

### S9. Map to the Kaempfer & Plapp form at psi = 1

To use K&P's thin-interface results, write their Eq. 33 (p. 7, equation, not quote-checked) in $\phi$. Substitute $\Phi=2\phi-1$ and $u-u_{eq}(T)=(\rho_v-\rho_{vs}(T))/\rho_i$ (Eqs. 21, 22, 24, p. 6). K&P Eq. 33 is then exactly 4 times the $\psi=1$ equation, with $W=\sqrt2\epsilon$, $\tau_{KP}=2\tau_\phi$ and $\lambda_{KP}=\lambda_\phi/4$.

$$
\tau_{KP}\partial_t\Phi-W^2\nabla^2\Phi-(\Phi-\Phi^3)-\lambda_{KP}(u-u_{eq})(1-\Phi^2)^2=4R_\phi\big|_{\psi=1},\quad W=\sqrt2\epsilon,\ \tau_{KP}=2\tau_\phi,\ \lambda_{KP}=\tfrac{\lambda_\phi}{4}
$$

*Uses:* S6, given. *Operation:* substitute Phi = 2 phi - 1 and the parameter map; subtract 4 times the current equation. *Checked by:* `check_s9` in `scratch/check.py`: S9: K&P33(Phi=2phi-1) - 4*current = 0

### S10. Thin-interface relations in the solver's form

Substitute the map of S9 into K&P Eqs. 37 and 39 (p. 8, kaempfer_plapp_2009-c017, c018, equations, not quote-checked). They become the current code's relations, with $a_1=4\sqrt2\,a_1^{KP}$ and $a_2=a_2^{KP}/4$. So parameters.json a1 and a2 are the constants of exactly this way of writing the equation, and they may be used unconverted (brief section 4). The implied K&P-form values are $0.8839$ and $0.6324$. The code sums the $a_2$ correction over heat and vapor diffusion, as in the form of K&P Eq. 41.

$$
d_0'=a_1\frac{\epsilon}{\lambda_\phi},\qquad \beta=a_1\Big(\frac{\tau_\phi}{\epsilon\lambda_\phi}-a_2\,\epsilon\Big(\frac{1}{D_{heat}}+\frac{1}{D_v(T_0)}\Big)\Big),\qquad d_0'=d_0\frac{\rho_{vs}(T_0)}{\rho_i}
$$

*Uses:* S9, given. *Operation:* substitute W, tau_KP, lambda_KP into K&P Eqs. 37 and 39; rename the constants. *Checked by:* `check_s10` in `scratch/check.py`: S10: d0'(K&P 37) - a1 eps/lambda = 0 ; beta'(K&P 39) - a1(tau/(eps lambda) - a2 eps/D) = 0 ; implied K&P-form constants a1/(4 sqrt2) = 0.8839, 4 a2 = 0.6324; lambda = a_1*eps/d0p ; tau = eps**2*(Dinv*a_1*a_2*eps + betap)/d0p

### S11. Named formulas for lambda_phi and tau_phi

Solve S10 for the two phase-field parameters. Both are combined only in density form: $d_0'$ is $d_0$ converted by $\rho_{vs}(T_0)/\rho_i$ (K&P Eq. 25), and $\beta$ is in density form. Equivalently, $\epsilon^2\beta/d_0'=\epsilon^2\beta_\sigma/d_0$, both in supersaturation form, which agree to $10^{-16}$. $D_{heat}=(k_i/C_i+k_a/C_a)/2$ combines two Fourier-law diffusivities. Values at $-20\,^\circ$C with the parameters.json eps: $\lambda_\phi=4.578\times10^{9}$ and $\tau_\phi=5.860\times10^{3}$ s. The $\tau_\phi$ relation is the one parameters.json attributes to Moure & Fu 2024 SI Eq. 9 (p. 3, equation, not quote-checked), with time scaling $\xi_T=\xi_v=1$ (see questions).

$$
\lambda_\phi=\frac{a_1\epsilon\rho_i}{d_0\rho_{vs}(T_0)},\qquad \tau_\phi=\epsilon\lambda_\phi\Big[\frac{\beta}{a_1}+a_2\epsilon\Big(\frac{1}{D_{heat}}+\frac{1}{D_v(T_0)}\Big)\Big],\qquad D_{heat}=\tfrac12\Big(\frac{k_i}{C_i}+\frac{k_a}{C_a}\Big)
$$

*Uses:* S10, A6. *Operation:* solve S10 for lambda_phi and tau_phi; evaluate with parameters.json. *Checked by:* `check_s11` in `scratch/check.py`: S11: d0' = 9.3750e-16 m; lambda_phi = 4.5781e+09; D_heat = 7.7785e-06 m2/s; tau_phi = 5.8604e+03 s; eps^2 beta/d0' = 5.763768e+03 s, eps^2 beta_sigma/d0 = 5.763768e+03 s, rel diff 1.6e-16; parts: beta/a1 = 1.4667e+00, a2 eps/D_heat = 1.7447e-02, a2 eps/D_v = 7.1505e-03 s/m; K&P Eq.42 ratios eps/(D beta): ice 0.092, air 0.008, vapor 0.006; units lambda: dimensionless ; tau: second

### S12. Gibbs-Thomson and interface kinetics recovered

With S10 satisfied, the thin-interface limit gives K&P Eq. 24 (p. 6, kaempfer_plapp_2009-c008, equation, not quote-checked), $u-u_{eq}(T)=d_0'\mathcal K+\beta v_n$. Multiplying by $\rho_i$ gives the density form $\rho_iv_n=(\rho_v-\rho_{vs}(T)-\rho_{vs}(T_0)d_0\mathcal K)/\beta$, the parameters.json definition of $\beta$ (K&P Eq. 11 with $\beta_\sigma$). At $v_n=0$ it differs from the brief's $\rho_{vs}(T)(1+d_0\mathcal K)$ only by $d_0\mathcal K(\rho_{vs}(T_0)-\rho_{vs}(T))$, which is zero at $T_0$. Finding: $\beta$ recomputed from its defining formula ($\sqrt{2\pi m_w/(k_BT_0)}/\alpha_c$) differs from parameters.json by $1.6\times10^{-5}$ relative.

$$
\rho_v=\rho_{vs}(T)+\rho_{vs}(T_0)\big(d_0\mathcal K+\beta_\sigma v_n\big)\ \xrightarrow{T=T_0}\ \rho_v=\rho_{vs}(T_0)\big(1+d_0\mathcal K+\beta_\sigma v_n\big)
$$

*Uses:* S10, S11, given. *Operation:* multiply K&P Eq. 24 by rho_i and substitute u, d0', beta. *Checked by:* `check_s12` in `scratch/check.py`: S12: beta from Eq.26 formula = 7.333374e+00, parameters.json beta = 7.333259e+00; beta*rho_i/rho_vs = 7.940954e+06 vs beta_sigma = 7.940829e+06; rho_v at v_n=0: d_0*kappa*rho_vs0 + rho_vsT ; minus brief form rho_vs(T)(1+d0 kappa): d_0*kappa*(rho_vs0 - rho_vsT); FINDING: relative difference beta(formula) vs parameters.json = 1.57e-05 (not < 1e-6)

### S13. Reduction at psi = 1

Set $\psi=1$, so $\nabla\psi=0$. The wetting term and both $\psi$ weights drop out, and $R_\phi$ equals the current code's $\phi$ equation exactly (parameters.json a1, defined_by), with the same $\lambda_\phi$ and $\tau_\phi$. The $\phi$ equation has no difference. The differences of the coupled system at $\psi=1$ lie in the other equations: the volume-fraction heat capacity (brief section 4), and the S014 water storage with $D_v(T)$.

$$
R_\phi\big|_{\psi=1}=\tau_\phi\partial_t\phi-\epsilon^2\nabla^2\phi+\phi(1-\phi)(1-2\phi)-\lambda_\phi\phi^2(1-\phi)^2\frac{\rho_v-\rho_{vs}(T)}{\rho_i}
$$

*Uses:* S6, S11. *Operation:* substitute psi = 1 and subtract the current residual. *Checked by:* `check_s13` in `scratch/check.py`: S13: R_reg(psi=1) - current code residual = 0

## Result

$$
R_\phi=\tau_\phi\,\partial_t\phi+\psi\,\phi(1-\phi)(1-2\phi)-\psi\,\lambda_\phi\,\phi^2(1-\phi)^2\,\frac{\rho_v-\rho_{vs}(T)}{\rho_i}-\epsilon\cos\theta\,|\nabla\psi|\,\phi(1-\phi)-\nabla\cdot\big(\psi\,\epsilon^2\nabla\phi\big)=0,\quad \lambda_\phi=\frac{a_1\epsilon\rho_i}{d_0\rho_{vs}(T_0)},\ \tau_\phi=\epsilon\lambda_\phi\Big[\frac{\beta}{a_1}+a_2\epsilon\Big(\frac{1}{D_{heat}}+\frac{1}{D_v(T_0)}\Big)\Big]
$$

Graded SymPy form:

```
tau_phi*Derivative(phi(x, y, z, t), t) + psi(x, y, z)*phi(x, y, z, t)*(1 - phi(x, y, z, t))*(1 - 2*phi(x, y, z, t)) - psi(x, y, z)*lambda_phi*phi(x, y, z, t)**2*(1 - phi(x, y, z, t))**2*(rho_v(x, y, z, t) - rho_vs(T(x, y, z, t)))/rho_i - eps*cos_theta*(Derivative(psi(x, y, z), x)**2 + Derivative(psi(x, y, z), y)**2 + Derivative(psi(x, y, z), z)**2)**(1/2)*phi(x, y, z, t)*(1 - phi(x, y, z, t)) - Derivative(psi(x, y, z)*eps**2*Derivative(phi(x, y, z, t), x), x) - Derivative(psi(x, y, z)*eps**2*Derivative(phi(x, y, z, t), y), y) - Derivative(psi(x, y, z)*eps**2*Derivative(phi(x, y, z, t), z), z)
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Temperature dependence of the Gibbs-Thomson term, $d_0\mathcal K(\rho_{vs}(T_0)-\rho_{vs}(T))$ | Kept in the equation; it is not dropped. It is zero in isothermal cases at $T_0$. For a few K of variation, $\Delta\rho_{vs}/\rho_{vs}\approx0.1\,\Delta T/$K, so it is about $10\%$ of the capillary term per K, and the capillary term is itself $d_0\mathcal K\sim10^{-4}$ of $\rho_{vs}$ for $\mathcal K\sim10^5$ m$^{-1}$. |
| Slower phi kinetics inside the grain-surface layer ($0<\psi<1$) caused by the regularization | Kept in the equation. The relaxation rate there is $\psi/\tau_\phi$ instead of $1/\tau_\phi$. It acts only within the $\psi$ layer, a few $\epsilon$ thick, and does not change any equilibrium, so the contact angle and Gibbs-Thomson are unaffected. Contact-line mobility in that layer is 'consistent, not validated'. |
| Second-order thin-interface errors (K&P Eq. 42 conditions) | $\epsilon/(D\beta)$ is 0.092 for ice heat diffusion, 0.008 for air and 0.006 for vapor (check_s11). These are small but not negligible for ice; they are the current model's errors, kept as they are. |
| Separate $a_2$ and $a_3$ constants for heat and vapor (K&P Eq. 41), and the use of the averaged $D_{heat}$ | The current code uses one $a_2$ and $D_{heat}=(k_i/C_i+k_a/C_a)/2$; I kept them so that the reduction is exact. Together the $a_2$ terms are $1.7\%$ of $\beta/a_1$ in $\tau_\phi$ (check_s11). |
| Thin-interface error near the contact line and the SBM distortion there | No paper read gives an asymptotic analysis there. Oktasendra reports a small, localized distortion at the contact line (oktasendra_2025_acc8-c044) and angle errors typically below about 2 degrees (c046). |
| Anisotropy of the ice surface energy and of the kinetic coefficient | Not in parameters.json or the brief; the current model is isotropic. |

## Questions

- {'text': 'S014.Q3 is settled here by the storage regularization $(1-\\psi)\\tau_\\phi\\partial_t\\phi$ (S6, S7). It needs no new parameter, leaves the pore equation and all equilibria unchanged, and slows $\\phi$ only inside the grain-surface layer. Do you accept it, and the initial value $\\phi=0$ in the grain (A4, which also closes S012.Q2)?', 'to': 'foreman'}
- {'text': 'Finding (S12): $\\beta$ recomputed from its parameters.json definition $\\sqrt{2\\pi m_w/(k_BT_0)}/\\alpha_c$ gives 7.333374 s/m, while the tabulated value is 7.333259 s/m, a relative difference of $1.6\\times10^{-5}$. $\\beta_\\sigma$ shows the same difference. The code probably uses a slightly different $m_w$ or $T_0$. model.json should use the tabulated values; should the source of the difference be recorded?', 'to': 'foreman'}
- {'text': 'Moure & Fu time scaling: I set $\\xi_T=\\xi_v=1$ (A6, as in S013), so $\\tau_\\phi$ uses the physical $D_{heat}$ and $D_v(T_0)$. If the current code uses $\\xi\\neq1$, its effective diffusivities in the $a_2$ term would be $\\xi D$. Does the current code use $\\xi\\neq1$? It matters for the reduction and for the kinetics test at two widths.', 'to': 'foreman'}
- {'text': "$\\lambda_\\phi$ and $\\tau_\\phi$ use $d_0$, $\\beta$ and $\\rho_{vs}$ at $T_0$, as parameters.json and the current code do. With gradients of a few K/mm, these vary by about $10\\%$ per K. Is the constant-$T_0$ choice acceptable, given the brief's stated scope?", 'to': 'foreman'}
- {'text': "The wetting term uses $\|\\nabla\\psi\|=(\\psi_x^2+\\psi_y^2+\\psi_z^2)^{1/2}$ and is zero at $\\theta=90^\\circ$, so no test exercises it. Should it go into model.json with the parameter cos_theta (computed from parameters.json theta), labeled 'consistent, not validated' (S012.Q5)?", 'to': 'foreman'}
- {'text': "S3 and S4 need only $\\int\|\\nabla\\psi\|ds=1$, which holds for any width of $\\psi$. The accuracy of the smoothed-boundary method, however, needs the $\\psi$ layer to be no wider than a few $\\epsilon$. Is the geometry's $\\psi$ made with the same $\\epsilon$, and does it stay fixed when the tests change $\\epsilon$?", 'to': 'foreman'}
- {'text': "The implied K&P-form constants are $a_1/(4\\sqrt2)=0.8839$ and $4a_2=0.6324$. I cannot compare them with K&P's printed values: the numbers in Eqs. 37 to 41 (p. 8) are not in the claims, and I may not use values from memory. Should a reading step confirm them?", 'to': 'foreman'}
- {'text': 'No instructions were found in the input files.', 'to': 'foreman'}

