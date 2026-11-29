# 20261125-201254_S045_derive

Run `20261126-035216_20261125-201254_S045_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Retry of S044, made smaller. S044 failed at the schema check: answer.json did not conform to the derive_v3 template schema. Before finishing, check that answer.json has every required field with the right type, and no empty required fields. Scope: wetting only. Starting from the S043 equations (with grains, using the coefficients fixed in S041 and S042), add a wetting term that recovers a prescribed contact angle theta (a run condition, 20 to 160 degrees) where the ice surface meets a grain surface, consistent with Young's law of brief section 3.7 (requirement 4.6). Use the checked claims on contact-angle conditions for smoothed-boundary and diffuse-domain methods (S017, S018, S030, S036), and cite every claim used. Use no claim whose quote check failed. Derive the leading-order contact angle the model recovers, and check it over the full range 20 to 160 degrees, not only near 90 degrees. Account for the interaction with the phantom curvature from the grain weight psi (recorded answer S043.Q4). Name the leading contact-angle errors and give their scaling in W and xi_g. Leave out of this step: the no-gas-layer proof (4.5), the conservation and bounds statements (4.3, 4.8), and the full bounds, value rules and mesh rules. Each comes later. Check each step with a self-contained rerun. Use no reserved SymPy names as bare symbols (Lambda, lambda, beta, gamma, zeta, pi, E, I, N, S, O, Q).  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\cos\theta$ | cosine of the prescribed Young contact angle theta (run condition, theta from 20 to 160 degrees, measured through the ice; parameters.json contact_angle). The model file writes it as cos(theta) | 1 | 0.1 | introduced |
| $\theta$ | prescribed Young contact angle of ice on the grain, measured through the ice (run condition) | $\mathrm{rad}$ | 1.57 | introduced |
| $\cos\theta_{app}$ | cosine of the apparent contact angle the model recovers at equilibrium: the angle at which the outer circular ice surface, extrapolated, meets the zero-excess grain surface d = 0 of S043 S2 | 1 | 0.1 | introduced |
| $f_w(\phi)$ | wall energy per unit \|grad psi\| (nondimensional energy times length): -sigma cos(theta) (3 phi^2 - 2 phi^3) | $\mathrm{m}$ | 1.6e-08 | introduced |
| $\sigma$ | nondimensional ice-gas interface energy of the phase field: integral of W^2 phi0'^2 = sqrt(2) W/6 | $\mathrm{m}$ | 1.65e-07 | introduced |
| $\mathcal{F}$ | weighted free-energy functional whose variation gives the static part of R_2 | $\mathrm{m^{3}}$ | 1e-18 | introduced |
| $\mathcal{L}$ | density of the functional F (integrand) | 1 | 0.1 | introduced |
| $K$ | equilibrium curvature set by the uniform supersaturation, K = lam_c U/sigma = U/d_0 (Gibbs-Thomson). Positive for convex ice | $\mathrm{m^{-1}}$ | 1e+05 | introduced |
| $U$ | supersaturation rho_v/rho_vs(T) - 1 (S039), uniform at equilibrium | 1 | 0.0001 | introduced |
| $q(y)$ | sine of the angle between the sharp ice surface and the wall normal, X'/sqrt(1+X'^2), in the sharp-ice analysis | 1 | 0.3 | introduced |
| $X(y)$ | position of a sharp ice surface (ice at x < X) as a function of height y above a flat grain surface | $\mathrm{m}$ | 1e-05 | introduced |
| $\Psi(y)$ | cumulative weight: the integral of psi from -infinity to y across a flat grain surface | $\mathrm{m}$ | 1e-06 | introduced |
| $H$ | Heaviside step, 1 in the pore (d > 0) | 1 | 1 | introduced |
| $d$ | signed distance from a flat grain surface, positive into the pore | $\mathrm{m}$ | 1e-07 | introduced |
| $\mathbf{n}_w$ | unit normal of the diffuse grain surface into the pore, grad psi/\|grad psi\| | 1 | 1 | introduced |
| $\mathbf{n}_s$ | unit normal of the ice surface from ice into gas, -grad phi/\|grad phi\| | 1 | 1 | introduced |
| $\mathbf{m}$ | unit normal of the ice surface into the ice, grad phi/\|grad phi\| = -n_s | 1 | 1 | introduced |
| $\mathbf{e}$ | unit vector along the ice surface from the contact line into the pore (2D) | 1 | 1 | introduced |
| $\alpha$ | angle at which a straight diffuse ice surface crosses the grain level sets, measured through the ice | $\mathrm{rad}$ | 1.57 | introduced |
| $\chi$ | curvature of the ice surface, positive where the ice is convex | $\mathrm{m^{-1}}$ | 1e+05 | introduced |
| $\chi_{ph}$ | phantom curvature that the grain weight and the wetting term add to the ice-surface curvature near a grain: \|grad ln psi\| (n_s . n_w - cos theta) | $\mathrm{m^{-1}}$ | 2e+05 | introduced |
| $r$ | inner coordinate normal to the ice surface, along n_s | $\mathrm{m}$ | 1e-07 | introduced |
| $\phi_0$ | 1D equilibrium profile 1/(1 + exp(sqrt2 r/W)) | 1 | 0.5 | introduced |
| $T_{xx}$ | x-x component of the phase-field stress (Noether current for x-translation): L - psi W^2 phi_x^2 | 1 | 0.1 | introduced |
| $T_{xy}$ | x-y component of the phase-field stress: -psi W^2 phi_x phi_y | 1 | 0.1 | introduced |
| $h_c$ | height of an ice cap above the grain surface d = 0, on its symmetry axis | $\mathrm{m}$ | 5e-06 | introduced |
| $a_c$ | contact half-width (2D) or contact radius (3D) of an ice cap on a grain | $\mathrm{m}$ | 5e-06 | introduced |
| $R$ | radius of curvature of the outer (circular or spherical) ice-cap surface | $\mathrm{m}$ | 1e-05 | introduced |
| $A_{sec}$ | area of the cap cross-section in its symmetry plane | $\mathrm{m^{2}}$ | 1e-10 | introduced |
| $\sigma_{top}$ | weighted 1D interface energy integral of psi (W^2 phi_y^2/2 + f) along the cap axis, across its top surface | $\mathrm{m}$ | 1.65e-07 | introduced |
| $\kappa_g$ | curvature of the grain surface | $\mathrm{m^{-1}}$ | 1e+05 | introduced |
| $h$ | mesh spacing | $\mathrm{m}$ | 1.6e-07 | introduced |
| $\rho_{v,i}$ | gas-side vapor density extrapolated to the ice surface (S041) | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $v_n$ | normal velocity of the ice surface, positive for growth | $\mathrm{m\,s^{-1}}$ | 1e-09 | introduced |
| $d_0(T)$ | capillary length gamma_iv m_w/(rho_i k_B T) (parameters.json relation) | $\mathrm{m}$ | 1.3e-09 | introduced |
| $\beta_{sub}(T)$ | Hertz-Knudsen coefficient sqrt(2 pi m_w/(k_B T))/alpha_c | $\mathrm{s\,m^{-1}}$ | 0.84 | introduced |
| $f(\phi)$ | double well phi^2 (1-phi)^2 (S039); f'(phi) = 2 phi(1-phi)(1-2phi) | 1 | 0.06 | introduced |
| $g(\phi)$ | tilt function 6phi^5 - 15phi^4 + 10phi^3 (S039); g'(phi) = 30 phi^2(1-phi)^2 | 1 | 0.5 | introduced |
| $\phi$ | ice phase field (S043): 1 in ice, 0 in gas, in the pore space | 1 | 0.5 | introduced |
| $\phi_t$ | auxiliary field equal to d(phi)/dt (S043) | $\mathrm{s^{-1}}$ | 1e-05 | introduced |
| $\psi$ | smoothed pore indicator field of S043 (1 in pore, 0 in grains, 1/2 at a flat grain surface) | 1 | 1 | introduced |
| $P_m$ | geometry input pore_mask(x,y,z), 1 in pore, 0 in grain (S043) | 1 | 1 | introduced |
| $\xi_g$ | smoothing length of the grain surface (numerical length, S043) | $\mathrm{m}$ | 5e-07 | introduced |
| $W$ | ice-gas interface width (numerical length, S031/S039) | $\mathrm{m}$ | 7e-07 | introduced |
| $\delta_w$ | regularization of the storage weight in grains (S043) | 1 | 1e-06 | introduced |
| $w$ | storage weight delta_w + (1 - delta_w) psi (S043) | 1 | 1 | introduced |
| $\rho_v$ | water vapor density field (S043) | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $T$ | temperature field (S043) | $\mathrm{K}$ | 200 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density over flat ice, Murphy and Koop 2005 via S038 (claim murphy_2005_322a-c001) | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $\lambda_c(T)$ | coupling constant sqrt2 W/(6 d_0), S041 (residual R_5) | 1 | 124 | introduced |
| $\tau_\phi(T)$ | phase-field relaxation time, S041 (residual R_6) | $\mathrm{s}$ | 2e+04 | introduced |
| $G_{lim}(\phi_t,\rho_v,T)$ | growth limiter of S039 | $\mathrm{s^{-1}}$ | 0 | introduced |
| $\sigma_v(\rho_v,T)$ | vapor-availability factor of S039 | 1 | 1 | introduced |
| $D_v(T)$ | diffusivity of water vapor in air, Massman 1998 via S038 (claims massman_1998_f7c2-c001, -c003, -c004, -c006, -c020) | $\mathrm{m^{2}\,s^{-1}}$ | 1.2e-05 | introduced |
| $a_{at}$ | anti-trapping coefficient 1/sqrt2 (S041) | 1 | 0.707 | introduced |
| $a_k$ | thin-interface kinetic constant 0.5539003 (S041) | 1 | 0.554 | introduced |
| $\rho_i$ | ice density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $\rho_r$ | grain density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 2.9e+03 | introduced |
| $c_i$ | specific heat of ice (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 1.96e+03 | introduced |
| $c_r$ | grain specific heat (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 840 | introduced |
| $k_i$ | ice thermal conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 2.29 | introduced |
| $k_a$ | pore-air thermal conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 0.02 | introduced |
| $k_r$ | grain thermal conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.7 | introduced |
| $C_g$ | volumetric heat capacity of pore air at T_0 (S038, S043) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.84e+03 | introduced |
| $L_{sub}$ | latent heat of sublimation (parameters.json) | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $T_0$ | energy reference temperature (S043) | $\mathrm{K}$ | 200 | introduced |
| $k_B$ | Boltzmann constant (parameters.json) | $\mathrm{J\,K^{-1}}$ | 1.38e-23 | introduced |
| $\gamma_{iv}$ | ice-vapor surface energy (parameters.json) | $\mathrm{J\,m^{-2}}$ | 0.109 | introduced |
| $m_w$ | mass of a water molecule (parameters.json) | $\mathrm{kg}$ | 2.99e-26 | introduced |
| $\alpha_c$ | condensation coefficient, run condition 1e-4 to 1 | 1 | 0.01 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from $-80$ to $0\,^\circ$C with differences of order 1 K; $\theta$ from $20^\circ$ to $160^\circ$ (task.json, parameters.json).
- **A2.** A2: The S043 equations, with the S041 coefficients ($\lambda_c=\sqrt2W/(6d_0)$, $\tau_\phi$, $a_{at}$, $a_k$) and the S042 conductivity, are taken as given; the contact angle is the equilibrium (Young) angle, measured through the ice.
- **A3.** A3: The contact-angle analysis is static: $T$ uniform and $\rho_v$ uniform (so $U$ uniform) at rest, $\phi_t=0$; flat grain surface with the Helmholtz profile $\psi$ of S043 S1, except where curvature $\kappa_g$ is named.
- **A4.** A4: The wall energy is a function of $\phi$ only, weighted by $\|\nabla\psi\|$ (claims junseokkim_2012_2527-c003, -c026; yu_chen_thornton_2012-c021); its shape $3\phi^2-2\phi^3$ is my choice, fixed only by Young's jump.

## Derivation

### S1. Wall energy consistent with Young's law

A wall free energy that depends only on $\phi$ at the solid and on $\theta$ sets the contact angle (claims junseokkim_2012_2527-c003, -c026). In the smoothed-boundary method it enters with $|\nabla\psi|$ in place of a surface delta (claim yu_chen_thornton_2012-c021). I choose $f_w$ so that $f_w'\propto\sqrt{2f}$, the same form as the Kim wall energy mapped from $[-1,1]$ to $[0,1]$. Its jump from gas to ice is $-\sigma\cos\theta$, which is Young's law $\gamma_{rv}-\gamma_{ri}=\gamma_{iv}\cos\theta$ scaled by $\sigma$ (brief 3.7; claims zhang_2016_4685-c004, junseokkim_2012_2527-c001).

$$
\sigma=\int W^2\phi_0'^2\,dr=\frac{\sqrt2W}{6},\qquad f_w(\phi)=-\sigma\cos\theta\,(3\phi^2-2\phi^3),\qquad f_w(1)-f_w(0)=-\sigma\cos\theta
$$

*Uses:* given, A2. *Operation:* define $f_w$; integrate the 1D profile energy. *Checked by:* `check_s1` in `scratch/check.py`: S1: W^2 phi0'' - f'(phi0) = 0 ; phi0' + sqrt2 phi0(1-phi0)/W = 0 ; sigma = int W^2 phi0'^2 = sqrt(2)*W/6 ; f_w(1)-f_w(0) = -sqrt(2)*W*cth/6 ; f_w'(phi) = sqrt(2)*W*cth*phi*(phi - 1)

### S2. Wetting term in the phase-field equation

The static part of the S043 $R_2$ is the variation of $\int\psi(W^2|\nabla\phi|^2/2+f-\lambda_cUg)\,dV$. I add the wall energy $\int|\nabla\psi|f_w(\phi)\,dV$ and take the variation again. This is the smoothed-boundary Allen-Cahn form with the contact-angle condition in the chemical potential (claims yu_chen_thornton_2012-c022, -c083). It is also the penalty-term route of Yang (claims yang_2023_b568-c007, -c009, -c032). The new term vanishes at $\phi=0$ and $\phi=1$, and also where there are no grains ($|\nabla\psi|=0$).

$$
R_2^{wet}=R_2^{S043}-\sqrt2\,W\cos\theta\,\phi(1-\phi)\,|\nabla\psi|,\qquad \frac{\delta\mathcal F}{\delta\phi}=-\nabla\cdot(\psi W^2\nabla\phi)+\psi f'-\psi\lambda_cUg'+|\nabla\psi|f_w'(\phi)
$$

*Uses:* S1, given. *Operation:* variational derivative of $\mathcal{F}$ with respect to $\phi$; add to $R_2$. *Checked by:* `check_s2` in `scratch/check.py`: S2: (dF/dphi) - (static R2 with wetting term) = 0 ; wetting term = -sqrt2 W cth phi(1-phi)|grad psi|; at phi=0 and 1: 0 0 ; with |grad psi|=0 (no grains) it vanishes: 0

### S3. Boundary condition and the angle it sets

Integrating the static $R_2^{wet}$ across a wall layer thin compared with $W$ uses $\int|\nabla\psi|\,dn=1$. It gives Kim's wall condition $W^2\partial_n\phi=-f_w'$ (claim junseokkim_2012_2527-c025). With $|\nabla\phi|=\sqrt2\phi(1-\phi)/W$ this becomes $\mathbf n_w\cdot\mathbf m=-\cos\theta$. For an ice wedge between the wall and a ray at angle $\alpha$, $\mathbf n_w\cdot\mathbf m=-\cos\alpha$, so $\alpha=\theta$ measured through the ice. This is the geometric condition of claims junseokkim_2012_2527-c005 and -c007 and zhang_2016_4685-c011.

$$
\partial_n\phi=-\cos\theta\,|\nabla\phi|\iff\mathbf n_w\cdot\mathbf m=-\cos\theta,\quad \mathbf m=(\sin\alpha,-\cos\alpha),\ \mathbf n_w=(0,1)\Rightarrow\alpha=\theta
$$

*Uses:* S2. *Operation:* integrate across the wall layer; geometry of the wedge. *Checked by:* `check_s4` in `scratch/check.py`: S4: m.e = 0 ; |m| = 1 ; n_w.m = -cos(a) ; BC ... gives d_n phi = -cth |grad phi| = |grad phi| n_w.m => cos a = cth ; a=20, 90, 160 deg: bisector point on the ice side (m.p>0): True

### S4. Exact straight contact for any wall width

S3 assumed a wall layer thinner than $W$, but $\xi_g$ and $W$ are comparable. So I substitute a straight diffuse ice surface at angle $\alpha$, $\phi=\phi_0(x\sin\alpha-y\cos\alpha)$, into the static $R_2^{wet}$ with $U=0$ and an arbitrary wall profile $\psi(y)$. The residual reduces to one factor, $\cos\alpha-\cos\theta$. So the straight contact at $\theta$ is an exact equilibrium for every $\psi$ profile, every $W/\xi_g$ and every $\theta$.

$$
R_2^{wet}\big|_{\phi=\phi_0(x\sin\alpha-y\cos\alpha),\,U=0}=\sqrt2\,W\phi(1-\phi)\,\psi'(y)\,(\cos\alpha-\cos\theta)
$$

*Uses:* S2, given. *Operation:* substitution of the straight profile into the static $R_2^{wet}$. *Checked by:* `check_s3` in `scratch/check.py`: S3: R2(straight profile at angle a)/(sqrt2 W phi(1-phi) psi') = -cth + cos(a) ; zero iff cos a = cth, for any psi(y) and any W/xi_g ; Helmholtz psi (xi_g=0.5), W=0.7, angles 20..160 deg: max |R2| on a 13x12 grid = 3.3e-16

### S5. Phantom curvature with the wetting term

S043 S10 found that, near a grain, the weight adds $\partial_n\ln\psi$ to the ice-surface curvature (S043.Q4). In the same inner expansion, after dividing $R_2^{wet}$ by $\psi$, the wetting term equals $-|\nabla\ln\psi|\cos\theta\,W^2\phi_0'$. So it adds to the same coefficient of $W^2\phi_0'$. The phantom curvature becomes $|\nabla\ln\psi|(\mathbf n_s\cdot\mathbf n_w-\cos\theta)$, which vanishes wherever the ice surface crosses the grain level sets at $\theta$. It still closes gas gaps ($\mathbf n_s\cdot\mathbf n_w=-1$) and removes ice films ($+1$), now with strengths $1+\cos\theta$ and $1-\cos\theta$.

$$
\rho_{v,i}=\rho_{vs}(T)\big[1+d_0(\chi+\chi_{ph})\big]+\rho_i\beta_{sub}\frac{w}{\psi}v_n,\qquad \chi_{ph}=|\nabla\ln\psi|\,(\mathbf n_s\cdot\mathbf n_w-\cos\theta)
$$

*Uses:* S2, given. *Operation:* inner expansion of $R_2^{wet}/\psi$ in the frame of S041 S4 and S043 S10. *Checked by:* `check_s5` in `scratch/check.py`: S5: wet term as W^2 phi0' coefficient check: 0 ; total curvature coefficient = -G*cth + G*nsnw + chi => chi_ph = |grad ln psi| (n_s.n_w - cth) ; gas gap: -cth - 1 ; ice film: 1 - cth ; at 20 deg: -1.9397 0.0603 ; at 160 deg: -0.0603 1.9397

### S6. Exact force balance for an ice cap (diffuse)

On a flat grain the density $\mathcal L$ does not depend on $x$, so equilibrium has the conservation law $\partial_xT_{xx}+\partial_yT_{xy}=\phi_x\,\delta\mathcal F/\delta\phi=0$. I integrate it over the half-plane from the cap axis (where $\phi_x=0$) to the gas, with $U$ uniform at rest. Combining S1 with the zero net excess $\int(\psi-H)\,dd=0$ of S043 S2, the cap obeys $\cos\theta_{app}=1-Kh_c$, the circular-cap relation at angle $\theta$. It holds for every $W/\xi_g$ and every $\theta$, up to the pore thin-interface terms. The sharp 2D cap and the symmetry plane of a 3D spherical cap satisfy the same balance.

$$
f_w(1)-f_w(0)+\sigma_{top}-\lambda_cU\!\int\!\psi g\,dy=0\ \Rightarrow\ \cos\theta_{app}\equiv1-Kh_c=\cos\theta+O\big((WK)^2\big),\quad K=\frac{\lambda_cU}{\sigma}=\frac{U}{d_0}
$$

*Uses:* S2, S1, given. *Operation:* Noether identity for $x$-translation, integrated over the half-plane $x\ge0$. *Checked by:* `check_s6` in `scratch/check.py`: S6: d_x(L - phi_x dL/dphi_x) + d_y(-phi_x dL/dphi_y) - phi_x*(dF/dphi) = 0 ; sharp 2D cap: -cos(theta) + 1 - h/R = 0 ; sharp 3D spherical cap, symmetry-plane balance -2a cos + arc - (2/R) A_sec = 0 ; Helmholtz wall: int(psi - H) = 0 ; int(psi - H) d = -xi_g**2

### S7. Shape across the wall layer (sharp ice)

To see the local structure, I take $W\ll\xi_g$. Then $\mathcal F$ reduces to $\sigma\int[\psi\sqrt{1+X'^2}-\cos\theta\,\psi'X-K\psi X]dy$, whose Euler-Lagrange equation has the first integral $(\psi q)'=-\cos\theta\psi'-K\psi$. Boundedness where $\psi\to0$ fixes the constant to zero. Far from the wall the outer circle is $q=-\cos\theta-Ky$ exactly, so the extrapolated angle is $\theta$. The local angle at $d=0$ is shifted by $K\xi_g$, and so is the angle inside the grain layer.

$$
q(y)=-\cos\theta-K\frac{\Psi(y)}{\psi(y)},\quad \Psi=y+\tfrac{\xi_g}{2}e^{-y/\xi_g}\ (y>0):\ q\to-\cos\theta-Ky,\quad q(0)=-\cos\theta-K\xi_g
$$

*Uses:* S2, S1, A3. *Operation:* Euler-Lagrange equation of the sharp-ice functional, first integral, Helmholtz profile of S043 S1. *Checked by:* `check_s7` in `scratch/check.py`: S7: EL - [-(psi q)' - cth psi' - K psi] = 0 ; q = -cth - K Psi/psi solves it: 0 ; q(y) - (-cth - K y) as y->oo: 0 ; local q at wall y=0: -K*xi_g - cth ; q deep in grain: -K*xi_g - cth ; K xi_g = 0.004, linear fit over y > 6 xi_g: cos_app-cos = 3.4e-05 (20), 2.9e-06 (45), 1.1e-06 (70), 7.3e-07 (90), 5.6e-06 (110, 135, 160), q valid=True for all

### S8. Range of validity: no spurious film in the wall layer

For a solution of S7 we need $|q|\le1$ in the grain layer, where $\Psi/\psi=\xi_g$. This gives $|\cos\theta+K\xi_g|\le1$. Equivalently, an ice film along the grain layer (or a gas film, for $K<0$ and $\theta>90^\circ$) must cost energy. In 2D the condition means a cap taller than $\xi_g$ (in 3D, $2\xi_g$). It binds only near the ends of the range, where $1-|\cos\theta|=0.060$ at $20^\circ$ and $160^\circ$.

$$
\xi_g|K|<1-|\cos\theta|\quad\text{when }K\cos\theta>0,\qquad \frac{\partial}{\partial\psi}\Big[\psi(1-\cos\theta)-K\xi_g\psi\Big]=1-\cos\theta-K\xi_g
$$

*Uses:* S7, S5. *Operation:* evaluate $q$ in the grain tail; sign of the film-edge energy. *Checked by:* `check_s8` in `scratch/check.py`: S8: d/dpsi[film energy/sigma] in grain tail = -K*xi_g - cth + 1 (>0: no spurious film) ; max xi_g|K| with K cth>0: 0.0603 (20), 0.2929 (45), 1.0 (90), 0.2929 (135), 0.0603 (160) ; 2D: K xi_g < 1-cos(theta) <=> cap height R(1-cos theta) > xi_g; 3D (K=2/R): height > 2 xi_g

### S9. Full-range check with the diffuse equations

I relax $R_2^{wet}$ numerically for 2D ice caps on a flat Helmholtz wall, keeping the volume $\int\psi g$ fixed with $U$ as the multiplier. Each run starts $10^\circ$ from the target angle, with $W=\xi_g$ and $h=0.4W$. I measure the angle two ways: a circle fit to the $\phi=1/2$ contour above $4\xi_g$, and the S6 relation from $h_c$ and $K$. Over $20^\circ$ to $160^\circ$ the error in Yu's measure, $\Delta\cos/2$ (claim yu_chen_thornton_2012-c122), stays at or below $2.1\times10^{-3}$, at most $0.7^\circ$. That is the size Yu reports (claims -c123, -c126).

$$
\Big|\frac{\cos\theta_{app}-\cos\theta}{2}\Big|\le2.1\times10^{-3}\quad(\theta=20^\circ\ldots160^\circ,\ W=\xi_g,\ h=0.4W)
$$

*Uses:* S2, S6. *Operation:* numerical relaxation of the static $R_2^{wet}$ and measurement of the angle. *Checked by:* `check_s9` in `scratch/check.py`: S9: 20 deg: theta_fit=20.52, (cos_fit-cos)/2=-1.6e-03, (cos_id-cos)/2=-1.8e-03; 45: 45.04, -2.7e-04, -1.1e-03; 70: 69.90, +8.1e-04, +8.5e-05; 90: 89.84, +1.4e-03, +1.1e-03; 110: 109.89, +9.2e-04, +2.2e-03; 135: 134.75, +1.5e-03, +3.7e-03; 160: 159.32, +2.1e-03, +3.6e-03; K_mu/K_fit = 0.998..1.008; identity/sigma = -8e-03 (-3.1e-02 at 160)

### S10. Error scaling with W, xi_g and the mesh

I vary $\xi_g/W$ and the mesh to separate the errors. At $\xi_g=W/2$ and $45^\circ$, halving $h$ cuts the error from $7.5\times10^{-3}$ to $2.0\times10^{-3}$: it is discretization, scaling as $(h/\xi_g)^2$, and the identity residual also falls as $h^2$. At $160^\circ$ with $\xi_g=2W$ the error is set by the gas feet that continue under the cap at angle $\theta$ and meet at depth $a_c|\tan\theta|$. The measured residual $0.15$ matches $e^{-a_c|\tan\theta|/\xi_g}=0.16$.

$$
\frac{\cos\theta_{app}-\cos\theta}{2}=O\big((WK)^2\big)+O\big((h/\xi_g)^2\big)+O\big(e^{-a_c|\tan\theta|/\xi_g}\big)
$$

*Uses:* S9, S7. *Operation:* repeat S9 with $\xi_g/W\in\{0.5,2\}$ and $h/W\in\{0.4,0.25,0.2\}$. *Checked by:* `check_s9b` in `scratch/check.py`: S9b: xi_g/W=0.5 20 deg: -1.1e-02; 160 deg: +1.2e-02 ; xi_g/W=2.0 20 deg: +1.5e-03; 160 deg: -7.0e-03, identity -1.5e-01, exp(-a|tan|/xi_g)=0.162 ; xi_g/W=1 90 deg: h=0.40 +1.4e-03 (identity -7.7e-03), h=0.25 +9.0e-04 (identity -3.0e-03) ; xi_g/W=0.5 45 deg: h=0.40 -7.5e-03, h=0.20 -2.0e-03 (identity -8.0e-03 -> -2.0e-03)

### S11. Units of the new term

$W|\nabla\psi|$ is dimensionless, so the wetting term has the units of every other term of $R_2$. $\chi_{ph}$ is in m$^{-1}$, so $d_0\chi_{ph}$ and $\xi_gK$ are dimensionless.

$$
[\sqrt2W\cos\theta\,\phi(1-\phi)|\nabla\psi|]=[w\tau_\phi\phi_t]=[\nabla\cdot(\psi W^2\nabla\phi)]=1,\quad[d_0\chi_{ph}]=[\xi_gK]=1
$$

*Uses:* S2, S5. *Operation:* pint unit evaluation. *Checked by:* `check_s10` in `scratch/check.py`: S10: units of R2 terms: all dimensionless ; d0 = 1.285e-09 meter ; d0*chi_ph units: dimensionless ; xi_g K units: dimensionless

### S12. Collected result

This is the S043 system with $R_2$ replaced by $R_2^{wet}$, plus the recovered angle of S6 and S7 as the residual $\cos\theta_{app}-\cos\theta$. I parsed the string and subtracted S043 residual by residual: only $R_2$ changes, by exactly the wetting term. With no grains ($\psi=1$) it equals S043, and so S039.

$$
(R_\psi,R_1,R_2^{wet},R_3,\dots,R_8,\ \cos\theta_{app}-\cos\theta)=0
$$

*Uses:* S2, S6, S7. *Operation:* collect the equations. *Checked by:* `check_result` in `scratch/check.py`: RESULT: len 10 ; new minus S043 per residual (R2 entry plus wet term): [0, 0, 0, 0, 0, 0, 0, 0, 0] ; last = -cth + cth_app ; tokens not allowed: [] ; reserved used: [] ; chars 4768 ; no grains (psi = 1): new R2 - S043 R2 = 0

## Result

$$
R_2^{wet}=w\,\tau_\phi(T)\big(\phi_t+G_{lim}\big)-\nabla\cdot(\psi W^2\nabla\phi)+\psi f'(\phi)-\psi\,\lambda_c(T)\,g'(\phi)\Big(\frac{\rho_v}{\rho_{vs}(T)}-1\Big)-\sqrt{2}\,W\cos\theta\,\phi(1-\phi)\,|\nabla\psi|=0,\qquad \cos\theta_{app}-\cos\theta=0\quad(\text{other residuals }R_\psi,R_1,R_3,\dots,R_8\text{ as in S043})
$$

Graded SymPy form:

```
(-pore_mask(x, y, z) + psi(x, y, z, t) - Derivative(xi_g**2*Derivative(psi(x, y, z, t), x), x) - Derivative(xi_g**2*Derivative(psi(x, y, z, t), y), y) - Derivative(xi_g**2*Derivative(psi(x, y, z, t), z), z), phi_t(x, y, z, t) - Derivative(phi(x, y, z, t), t), 2*(1 - 2*phi(x, y, z, t))*(1 - phi(x, y, z, t))*phi(x, y, z, t)*psi(x, y, z, t) - 30*(1 - phi(x, y, z, t))**2*(rho_v(x, y, z, t)/rho_vs(T(x, y, z, t)) - 1)*lam_c(T(x, y, z, t))*phi(x, y, z, t)**2*psi(x, y, z, t) + (delta_w + (1 - delta_w)*psi(x, y, z, t))*(G_lim(phi_t(x, y, z, t), rho_v(x, y, z, t), T(x, y, z, t)) + phi_t(x, y, z, t))*tau_phi(T(x, y, z, t)) - Derivative(W**2*psi(x, y, z, t)*Derivative(phi(x, y, z, t), x), x) - Derivative(W**2*psi(x, y, z, t)*Derivative(phi(x, y, z, t), y), y) - Derivative(W**2*psi(x, y, z, t)*Derivative(phi(x, y, z, t), z), z) - 2**(1/2)*W*cth*(1 - phi(x, y, z, t))*phi(x, y, z, t)*(Derivative(psi(x, y, z, t), x)**2 + Derivative(psi(x, y, z, t), y)**2 + Derivative(psi(x, y, z, t), z)**2)**(1/2), Derivative((delta_w + (1 - delta_w)*psi(x, y, z, t))*(rho_i*phi(x, y, z, t) + (1 - phi(x, y, z, t))*rho_v(x, y, z, t)), t) + Derivative((W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), x)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - (1 - phi(x, y, z, t))*D_v(T(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), x)/T(x, y, z, t))*psi(x, y, z, t), x) + Derivative((W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), y)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - (1 - phi(x, y, z, t))*D_v(T(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), y)/T(x, y, z, t))*psi(x, y, z, t), y) + Derivative((W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), z)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - (1 - phi(x, y, z, t))*D_v(T(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), z)/T(x, y, z, t))*psi(x, y, z, t), z), Derivative(L_sub*(W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), x)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - (1 - phi(x, y, z, t))*D_v(T(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), x)/T(x, y, z, t))*psi(x, y, z, t) + (-k_a*(1 - phi(x, y, z, t))*(delta_w + (1 - delta_w)*psi(x, y, z, t)) - k_i*(delta_w + (1 - delta_w)*psi(x, y, z, t))*phi(x, y, z, t) - k_r*(-delta_w - (1 - delta_w)*psi(x, y, z, t) + 1))*Derivative(T(x, y, z, t), x), x) + Derivative(L_sub*(W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), y)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - (1 - phi(x, y, z, t))*D_v(T(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), y)/T(x, y, z, t))*psi(x, y, z, t) + (-k_a*(1 - phi(x, y, z, t))*(delta_w + (1 - delta_w)*psi(x, y, z, t)) - k_i*(delta_w + (1 - delta_w)*psi(x, y, z, t))*phi(x, y, z, t) - k_r*(-delta_w - (1 - delta_w)*psi(x, y, z, t) + 1))*Derivative(T(x, y, z, t), y), y) + Derivative(L_sub*(W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), z)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - (1 - phi(x, y, z, t))*D_v(T(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), z)/T(x, y, z, t))*psi(x, y, z, t) + (-k_a*(1 - phi(x, y, z, t))*(delta_w + (1 - delta_w)*psi(x, y, z, t)) - k_i*(delta_w + (1 - delta_w)*psi(x, y, z, t))*phi(x, y, z, t) - k_r*(-delta_w - (1 - delta_w)*psi(x, y, z, t) + 1))*Derivative(T(x, y, z, t), z), z) + Derivative(L_sub*(1 - phi(x, y, z, t))*(delta_w + (1 - delta_w)*psi(x, y, z, t))*rho_v(x, y, z, t) + (-T_0 + T(x, y, z, t))*(C_g*(1 - phi(x, y, z, t))*(delta_w + (1 - delta_w)*psi(x, y, z, t)) + c_i*rho_i*(delta_w + (1 - delta_w)*psi(x, y, z, t))*phi(x, y, z, t) + c_r*rho_r*(-delta_w - (1 - delta_w)*psi(x, y, z, t) + 1)), t), -2**(1/2)*W*k_B*rho_i*T(x, y, z, t)/(6*gamma_iv*m_w) + lam_c(T(x, y, z, t)), -W**2*k_B*rho_i*(W*a_k*(rho_i - rho_vs(T(x, y, z, t)))/D_v(T(x, y, z, t)) + 2.506628274631*m_w**(1/2)*rho_i*(T(x, y, z, t)**(-1))**(1/2)/(alpha_c*k_B**(1/2)))*T(x, y, z, t)/(gamma_iv*m_w*rho_vs(T(x, y, z, t))) + tau_phi(T(x, y, z, t)), a_at - 2**(1/2)/2, a_k - 0.5539003, cth_app - cth)
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Kept: pore thin-interface error at the cap top | $\sigma_{top}/\sigma-1$ and the offset of $\int\psi g$ are $O((WK)^2)$, the same error S041 already carries in the pore: about $2.5\times10^{-3}$ at $W=0.7\,\mu$m, $R=10\,\mu$m. |
| Kept: local angle inside the wall layer | Within about $\xi_g$ of the grain the local slope differs from the apparent one by $\delta\cos=K\xi_g$ (S7): 0.05 at $\xi_g=0.5\,\mu$m, $R=10\,\mu$m. The apparent angle, extrapolated from beyond a few $\xi_g$, is exact. An angle measured within $\xi_g$ of the wall sees this offset. |
| Grain curvature and 3D contact lines (estimate, not derived) | The second moment $\int(\psi-H)d\,dd=-\xi_g^2$ is not zero. On a curved grain or along a curved 3D contact line, it should give $\delta\cos\theta\sim\xi_g^2\kappa_gK$ and $\xi_g^2K/a_c$: about $2.5\times10^{-3}$ at $\xi_g=0.5\,\mu$m and $R_g=R=a_c=10\,\mu$m. These scalings are estimates from the moment, not derived here. |
| Kept: merging of the feet under small contacts | The diffuse surface continues into the grain layer at angle $\theta$. Under a contact of half-width $a_c$ the feet meet at depth $a_c\|\tan\theta\|$, giving an error of $O(e^{-a_c\|\tan\theta\|/\xi_g})$ (S10: 0.15 measured, 0.16 predicted). At $160^\circ$ this needs $a_c\gtrsim8\xi_g$ for $e^{-3}$. |
| Discretization of the wall layer | Observed $O((h/\xi_g)^2)$: $7.5\times10^{-3}$ at $h=0.8\xi_g$, $2.0\times10^{-3}$ at $h=0.4\xi_g$. It belongs in the mesh rules of a later step. |
| Dynamic contact angle (moving contact line) | Not derived. The static result holds when $K_{eff}=(U-\rho_i\beta_{sub}v_n/\rho_{vs})/d_0$ is uniform across $\xi_g$. By the same moment argument as S7, a gradient gives $\delta\cos\sim\xi_g^2\partial_nK_{eff}$. Changes are slow over hours to months, so this is expected to be second order (claims yang_2023_b568-c028, -c049; zhang_2016_4685-c017: contact-line dynamics are not validated there either). |
| Frozen phase field deep in grains | Where $\psi\lesssim\delta_w$, $\phi$ keeps its initial value (S043 S12). Its weight in the force balance is $O(\psi)\le O(\delta_w)=10^{-6}$. |
| Rough grain surfaces | Young's law is not meant to hold on rough surfaces; Yang finds small deviations there (claims yang_2023_b568-c020, -c021). Roughness below $\xi_g$ is smoothed out by $\psi$. |

## Questions

- {'to': 'foreman', 'text': "The wall energy shape $f_w\\propto3\\phi^2-2\\phi^3$ (so $f_w'\\propto\\phi(1-\\phi)$) is my choice. It matches Kim's form mapped to $[0,1]$ (claim junseokkim_2012_2527-c003) and Yang's term (claim yang_2023_b568-c009). It makes the straight contact exact for any $\\xi_g/W$ (S4) and keeps $\\phi\\in\\{0,1\\}$ untouched, which matters for the later bounds proof. The alternative is the geometric (ghost-cell) condition of Ding-Spelt, Kim and Zhang, which does not fit the $F_0-\\nabla\\cdot F_1$ format. Please confirm."}
- {'to': 'foreman', 'text': 'For the bounds step: the wetting term holds only while $\\xi_g\|K\|<1-\|\\cos\\theta\|$ whenever $K\\cos\\theta>0$ (S8). At $20^\\circ$ and $160^\\circ$ that is $\\xi_g\|K\|<0.060$: ice caps (or gas pockets) taller than $\\xi_g$ in 2D and $2\\xi_g$ in 3D. Contacts also need $a_c\\gtrsim3\\xi_g/\|\\tan\\theta\|$ (S10). The mesh error scales as $(h/\\xi_g)^2$. These should enter the $\\xi_g$ bounds and mesh rules.'}
- {'to': 'foreman', 'text': 'For the no-gas-layer step (requirement 4.5): with wetting, the drive that closes a gas gap between ice and grain is $\|\\nabla\\ln\\psi\|(1+\\cos\\theta)$ (S5), only 6% of the S043 value at $\\theta=160^\\circ$. The gas foot under ice also reaches $\\xi_g\|\\cot\\theta\|$ per unit depth into the grain layer. That step should check gap closure at $160^\\circ$ specifically.'}

