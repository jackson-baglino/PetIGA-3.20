# 20261125-201254_S046_derive

Run `20261126-042105_20261125-201254_S046_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Retry of S045 with one change: check functions must rerun fast. S045 failed only because all 12 reruns timed out after 240 s. Keep each check self-contained and light: no open-ended simplify, solve, integrate or series on large expressions; use numbers substituted at a few sample points (theta = 20, 90, 160 degrees), small identities, or fixed-sample numerical quadrature. Each step must name its own check function (S045 swapped check_s3 and check_s4). Confirm each reruns in seconds and that answer.json fits the derive_v3 schema. Scope, unchanged from S045: wetting only. From the S043 equations (coefficients from S041 and S042), add the wall-energy wetting term accepted in S045.Q1, recovering a prescribed contact angle theta (20 to 160 degrees) consistent with Young's law (brief 3.7, req. 4.6). Derive the leading-order recovered angle over the full range. Account for the phantom curvature from psi (S043.Q4). Name the leading angle errors with their scaling in W and xi_g, including the conditions recorded in S045.Q2. Cite only claims whose quote checks passed, and say which parts are your own. Leave out: the no-gas-layer proof (4.5), the conservation and bounds statements (4.3, 4.8), and the full bounds and mesh rules. Use no reserved SymPy names as bare symbols (Lambda, lambda, beta, gamma, zeta, pi, E, I, N, S, O, Q).  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\phi$ | ice phase field phi(x,y,z,t), 1 in ice, 0 in gas (S039, S043) | 1 | 0.5 | introduced |
| $\phi_t$ | auxiliary field equal to d(phi)/dt (S043) | $\mathrm{s^{-1}}$ | 1e-05 | introduced |
| $\psi$ | smoothed pore indicator of S043 R_psi, psi(x,y,z,t): 1 in pore, 0 in grain, 1/2 at a flat wall | 1 | 1 | introduced |
| $\rho_v$ | vapor density field (S043) | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $T$ | temperature field (S043) | $\mathrm{K}$ | 200 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density over flat ice, S038 (claim murphy_2005_322a-c001) | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $\tau_\phi(T)$ | phase-field relaxation time, S041 R2 / S043 R_6 | $\mathrm{s}$ | 2e+04 | introduced |
| $\lambda_c(T)$ | coupling constant sqrt(2) W/(6 d_0), S041 R1 / S043 R_5 | 1 | 124 | introduced |
| $G_{lim}(\phi_t,\rho_v,T)$ | growth limiter of S039/S043 | $\mathrm{s^{-1}}$ | 0 | introduced |
| $W$ | ice-gas interface width (numerical length, S031/S039) | $\mathrm{m}$ | 7e-07 | introduced |
| $\xi_g$ | smoothing length of the grain surface in psi (numerical length, S043) | $\mathrm{m}$ | 5e-07 | introduced |
| $\delta_w$ | storage-weight regularization of S043 (w = delta_w + (1 - delta_w) psi) | 1 | 1e-06 | introduced |
| $w$ | storage weight delta_w + (1 - delta_w) psi (S043) | 1 | 1 | introduced |
| $\theta$ | prescribed Young contact angle measured through the ice, run condition 20 to 160 degrees (parameters.json) | 1 | 1.57 | introduced |
| $\cos\theta$ | cosine of the prescribed contact angle, a run condition supplied by the solver (written as one symbol because cos is not an allowed name in result_expr) | 1 | 0 | introduced |
| $\cos\theta_{rec}$ | cosine of the recovered macroscopic contact angle: the angle at which the outer (sharp) ice surface, extrapolated to the nominal wall psi = 1/2, meets the wall | 1 | 0 | introduced |
| $\chi_c$ | meridional curvature of the ice surface at the contact line (in 2D, the curvature of the ice surface; for a cap, 1/R) | $\mathrm{m^{-1}}$ | 1e+05 | introduced |
| $\frac{d\chi_m}{dy}$ | wall-normal derivative of the meridional curvature of the ice surface at the contact line (zero for a circular or spherical cap) | $\mathrm{m^{-2}}$ | 0 | introduced |
| $K_{pin}$ | pinning offset in cos(theta) from the frozen phase-field tail inside the grain where psi is of order delta_w; \|K_pin\| <~ 2 delta_w | 1 | 1e-06 | introduced |
| $\gamma_{iv}$ | ice-vapor surface energy (parameters.json) | $\mathrm{J\,m^{-2}}$ | 0.109 | introduced |
| $\gamma_{rv}$ | regolith-vapor surface energy (brief 3.7), enters only through Young's law | $\mathrm{J\,m^{-2}}$ | 0.1 | introduced |
| $\gamma_{ri}$ | regolith-ice surface energy (brief 3.7), enters only through Young's law | $\mathrm{J\,m^{-2}}$ | 0.1 | introduced |
| $f(\phi)$ | double-well potential phi^2 (1 - phi)^2 of S039 (f' = 2 phi (1 - phi)(1 - 2 phi)) | 1 | 0.06 | introduced |
| $g'(\phi)$ | tilting derivative 30 phi^2 (1 - phi)^2 of S039 | 1 | 1 | introduced |
| $\sigma$ | surface energy of the dimensionless functional, int W^2 \|phi'\|^2 dn = sqrt(2) W/6 | $\mathrm{m}$ | 1.65e-07 | introduced |
| $H$ | energy density scale converting the dimensionless functional to J m^-3, gamma_iv/sigma = 3 sqrt(2) gamma_iv/W | $\mathrm{J\,m^{-3}}$ | 6.6e+05 | introduced |
| $f_w(\phi)$ | dimensionless wall energy per unit diffuse wall area, -sqrt(2) W cos(theta)(phi^2/2 - phi^3/3) | $\mathrm{m}$ | 5e-08 | introduced |
| $\mathcal{F}$ | total interfacial free energy including the wall energy | $\mathrm{J}$ | 1e-12 | introduced |
| $U$ | supersaturation rho_v/rho_vs(T) - 1 (S039) | 1 | 0.001 | introduced |
| $d_0(T)$ | capillary length gamma_iv m_w/(rho_i k_B T) | $\mathrm{m}$ | 1.3e-09 | introduced |
| $\mathbf{n}$ | unit normal of the ice surface, from ice into gas, -grad phi/\|grad phi\| | 1 | 1 | introduced |
| $\mathbf{n}_w$ | unit wall normal into the pore, grad psi/\|grad psi\| | 1 | 1 | introduced |
| $c$ | wall-normal component n . n_w of the ice-surface normal (cosine of the local angle with the wall) | 1 | 0 | introduced |
| $y$ | here: distance from a flat nominal wall (psi = 1/2), positive into the pore | $\mathrm{m}$ | 1e-07 | introduced |
| $\Phi(s)$ | 1D equilibrium profile 1/(1 + exp(sqrt(2) s)) of the S039 well, s = rho/W | 1 | 0.5 | introduced |
| $\rho$ | signed distance along n from the ice surface (positive into gas) | $\mathrm{m}$ | 1e-07 | introduced |
| $s$ | scaled normal coordinate rho/W | 1 | 1 | introduced |
| $p(y)$ | logarithmic wall gradient d(ln psi)/dy | $\mathrm{m^{-1}}$ | 2e+06 | introduced |
| $\bar p(y)$ | p averaged across the ice interface with kernel K(s): int p(y + s W c) K(s) ds | $\mathrm{m^{-1}}$ | 2e+06 | introduced |
| $K(s)$ | normalized interface kernel Phi'(s)^2 / int Phi'^2 ds | 1 | 0.5 | introduced |
| $\tilde\psi(y)$ | exp of the kernel-averaged ln psi, exp(int K(s) ln psi(y + s W c) ds) | 1 | 1 | introduced |
| $\tilde\Psi(y)$ | int_{-inf}^{y} psi_tilde dy' | $\mathrm{m}$ | 1e-06 | introduced |
| $\chi$ | total curvature of the ice surface, positive where the ice is convex | $\mathrm{m^{-1}}$ | 2e+05 | introduced |
| $\chi_m(y)$ | meridional curvature of the ice surface (in the plane spanned by n and n_w) | $\mathrm{m^{-1}}$ | 2e+05 | introduced |
| $\kappa_p(y)$ | second principal curvature of the ice surface in 3D (zero in 2D) | $\mathrm{m^{-1}}$ | 1e+05 | introduced |
| $\chi_0$ | curvature set by the far-field supersaturation, U/d_0 | $\mathrm{m^{-1}}$ | 2e+05 | introduced |
| $\ell_{ex}$ | excess length int (psi_tilde - H) dy of the kernel-averaged wall indicator | $\mathrm{m}$ | -2e-07 | introduced |
| $\mu_2$ | second moment of K(s), pi^2/6 - 1 = 0.644934 | 1 | 0.645 | introduced |
| $H(y)$ | Heaviside step, 1 in the pore | 1 | 1 | introduced |
| $\chi_{ph}^{w}$ | phantom curvature left after the wetting term: p_bar (c - cos(theta)) | $\mathrm{m^{-1}}$ | 0 | introduced |
| $R$ | radius of an ice cap or bridge surface | $\mathrm{m}$ | 1e-05 | introduced |
| $\delta\theta$ | angle error theta_rec - theta | 1 | 0.02 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from $-80$ to $0\,^\circ$C with differences of order 1 K; $\theta$ from $20^\circ$ to $160^\circ$ (task.json, parameters.json).
- **A2.** A2: The S043 equations (with S041 coefficients $\lambda_c=\sqrt2W/(6d_0)$, $\tau_\phi$ and the S039 well $f=\phi^2(1-\phi)^2$) are given; the wetting term is a wall free energy on the diffuse wall (my reading of S045.Q1, which is not in my inputs).
- **A3.** A3: Thin-interface regime of S041: $W\chi\ll1$; locally flat wall ($\psi=\psi(y)$, wall curvature $\kappa_g\xi_g\ll1$); static or quasi-static ice surface; the asymptotic form of S10 further needs $W\ll\xi_g$.
- **A4.** A4: $\delta_w\ll1$ (S043: $10^{-6}$ to $10^{-5}$); $\phi$ is frozen where $\psi\lesssim\delta_w$ (S043 S12).

## Derivation

### S1. Energy scale of the phase-field functional

The wall energy must be measured in the same units as the ice-vapor energy. The S039 functional $\int[\tfrac{W^2}{2}|\nabla\phi|^2+f(\phi)]$ has the 1D equilibrium $W\Phi'=-\sqrt{2f}$. Its surface energy is $\sigma=\sqrt2W/6$, which is the same calibration as $\lambda_c=\sqrt2W/(6d_0)$ of S041. Setting $H\sigma=\gamma_{iv}$ fixes the scale.

$$
\sigma=\int_0^1W\sqrt{2f(\phi)}\,d\phi=\frac{\sqrt2}{6}W,\qquad H=\frac{\gamma_{iv}}{\sigma}=\frac{3\sqrt2\,\gamma_{iv}}{W}
$$

*Uses:* given. *Operation:* integrate $W\sqrt{2f}$ over $\phi\in(0,1)$. *Checked by:* `check_s1` in `scratch/check.py`: S1: int sqrt(2f) dphi = sqrt(2)/6 ; H = gamma_iv/(sigma W) = 6.6064e+05 ; 3 sqrt2 gamma_iv/W = 6.6064e+05

### S2. Wall energy consistent with Young's law

A wall free energy that depends only on the phase-field value at the solid enters as a surface integral (claims junseokkim_2012_2527-c003, -c004, -c026). In the diffuse-domain form, the surface delta is replaced by $|\nabla\psi|$ (claim yu_chen_thornton_2012-c021). I chose the cubic $f_w$ so that (i) its jump from gas to ice is $(\gamma_{ri}-\gamma_{rv})/H$, Young's law (brief 3.7; claims zhang_2016_4685-c004, junseokkim_2012_2527-c001), and (ii) $f_w'=-W\cos\theta\sqrt{2f}$. The $[0,1]$ normalization is my own.

$$
\mathcal{F}=H\!\int_\Omega\Big[\psi\Big(\tfrac{W^2}{2}|\nabla\phi|^2+f\Big)+|\nabla\psi|f_w(\phi)\Big]dV,\quad f_w=-\sqrt2W\cos\theta\Big(\tfrac{\phi^2}{2}-\tfrac{\phi^3}{3}\Big),\quad H[f_w(1)-f_w(0)]=-\gamma_{iv}\cos\theta=\gamma_{ri}-\gamma_{rv}
$$

*Uses:* S1, given, A2. *Operation:* define $f_w$ and evaluate $H[f_w(1)-f_w(0)]$. *Checked by:* `check_s2` in `scratch/check.py`: S2: f_w'(phi) = sqrt(2)*W*c*p*(p - 1) ; f_w(1)-f_w(0) = -sqrt(2)*W*c/6 ; H*(f_w(1)-f_w(0)) / gamma_iv = -c ; f_w' + W c sqrt(2f) = 0

### S3. Variation of the wall energy

The wall term contains no gradient of $\phi$, so its variational derivative is local. A finite-difference functional derivative on a 1D grid ($\theta=20^\circ$) confirms it.

$$
\frac{\delta}{\delta\phi}\int_\Omega|\nabla\psi|f_w(\phi)\,dV=|\nabla\psi|f_w'(\phi)=-\sqrt2\,W\cos\theta\,\phi(1-\phi)\,|\nabla\psi|
$$

*Uses:* S2. *Operation:* variational derivative $\delta/\delta\phi$ of $\int|\nabla\psi|f_w(\phi)\,dV$. *Checked by:* `check_s3` in `scratch/check.py`: S3: functional derivative FD = -0.2314031147, |grad psi| f_w' = -0.2314031146

### S4. Wetted phase-field residual

The S043 residual $R_2$ is the variational derivative of the $\psi$-weighted functional plus relaxation and tilt. The contact-angle term is added to the Allen-Cahn driving force, as in the smoothed-boundary method (claims yu_chen_thornton_2012-c022, -c083). All terms are dimensionless. Where there are no grains, $|\nabla\psi|=0$ and $R_2$ of S043 is recovered exactly, so the S041/S042 thin-interface results are unchanged. The wetting term does not enter the mass or energy balances, so S043 conservation is untouched.

$$
R_2^{w}=w\tau_\phi(\phi_t+G_{lim})-\nabla\cdot(\psi W^2\nabla\phi)+\psi f'(\phi)-\psi\lambda_cg'(\phi)U-\sqrt2\,W\cos\theta\,\phi(1-\phi)|\nabla\psi|
$$

*Uses:* S3, given. *Operation:* add $|\nabla\psi|f_w'(\phi)$ to $R_2$ of S043. *Checked by:* `check_s4` in `scratch/check.py`: S4: units of R_2 terms: all 'dimensionless' (relaxation, gradient, f', tilt, wetting); grain-free limit |grad psi| = 0 removes the wetting term: 0.0. check_result: R_2(new) - R_2(S043) at psi=1: 0

### S5. Exact equilibrium at the prescribed angle

Take a flat wall ($\psi=\psi(y)$), a flat ice surface and $U=0$. The tilted profile whose normal satisfies $\mathbf n\cdot\mathbf n_w=\cos\theta$ makes $R_2^w$ vanish identically, for any $\psi(y)$ and any $W$, $\xi_g$. The S043 phantom curvature $\psi'\partial_y\phi$ is cancelled pointwise by the wall term. Tilting by $10^\circ$ breaks it. This is my own result.

$$
R_2^{w}\Big[\phi=\Phi\Big(\tfrac{x\sin\theta+y\cos\theta}{W}\Big),\psi=\psi(y)\Big]=0,\qquad \mathbf n\cdot\mathbf n_w=\cos\theta
$$

*Uses:* S4, A3. *Operation:* substitute $\phi=\Phi((x\sin\theta+y\cos\theta)/W)$ into $R_2^w$ with $\phi_t=0$, $U=0$. *Checked by:* `check_s5` in `scratch/check.py`: S5: max |R_2| of tilted profile at theta = 20, 90, 160 deg (pore, grain, arbitrary psi): 4.0e-16, 2.8e-17, 2.5e-16 | 4.4e-16, 5.6e-17, 1.7e-16 | 3.9e-16, 6.9e-18, 2.8e-17; wrong angle (theta+10 deg): 0.0119, 0.0288, 0.0072

### S6. Interface balance with curvature: phantom curvature removed

For a curved ice surface, divide by $\psi$, use the inner profile $\phi=\Phi(\rho/W)$, and project on $\Phi'$ (S041 solvability). The two $p$-terms combine into $Wp\Phi'(c-\cos\theta)$. The S043 phantom curvature $\chi_{ph}=p\,c$ (S043.Q4) is replaced by $\bar p(c-\cos\theta)$, which vanishes where the surface meets the wall at $\theta$. The calibration $\int\Phi'^2=\sqrt2/6$, $\int g'\Phi'=-1$ gives $\chi_0=U/d_0$.

$$
\chi+\bar p(y)\,(c-\cos\theta)=\chi_0\equiv\frac{U}{d_0},\qquad \bar p(y)=\int K(s)\,p(y+sWc)\,ds,\quad p=\frac{d\ln\psi}{dy},\quad K=\frac{\Phi'^2}{\int\Phi'^2ds}
$$

*Uses:* S4, S5, given, A3. *Operation:* inner expansion of $R_2^w/\psi$ and projection on $\Phi'$. *Checked by:* `check_s6` in `scratch/check.py`: S6: p-terms minus W p Phi'(c - cos theta): 0 ; int Phi'^2 ds = 0.23570226 (sqrt2/6 = 0.23570226); int g'(Phi) Phi' ds = -1.00000000 ; chi from solvability lam U/(W I0) = 7.692308e+05 ; U/d0 = 7.692308e+05

### S7. Geometry: normal component versus curvature

To turn S6 into an equation for the angle along the surface, I need how $c=n_y$ changes with height. For any plane curve, with ice on the side opposite $\mathbf n$, $dc/dy$ equals the curvature in that plane. Here this is the meridional curvature $\chi_m$, which is $\chi$ in 2D.

$$
\frac{dc}{dy}=\chi_m,\qquad \chi=\chi_m+\kappa_p
$$

*Uses:* A3. *Operation:* differentiate $n_y=-X'/\sqrt{1+X'^2}$ of a curve $x=X(y)$. *Checked by:* `check_s7` in `scratch/check.py`: S7: d(n_y)/dy - kappa on a sample curve: 1.4e-17, 0.0e+00, 6.4e-19 ; circle R=5: n_y at wall = 0.939693, 0, -0.939693 for theta = 20, 90, 160 and dn_y/dy = 0.2 = 1/R

### S8. Angle along the surface: a linear ODE

Substituting S7 into S6 gives a first-order linear ODE for $c(y)$. Its integrating factor is $\tilde\psi=\exp\int\bar p$. The constant $K_{pin}$ is set deep in the grain (S12). The check uses $\tilde\psi=\psi$ and $\chi_m=\chi_0$.

$$
\frac{dc}{dy}+\bar p\,(c-\cos\theta)=\chi_0-\kappa_p\ \Rightarrow\ c(y)=\cos\theta+\frac{1}{\tilde\psi(y)}\Big[\int_{-\infty}^{y}\tilde\psi\,\chi_m\,dy'+K_{pin}\Big]
$$

*Uses:* S6, S7. *Operation:* substitute S7 into S6 and integrate with integrating factor $\tilde\psi$. *Checked by:* `check_s8` in `scratch/check.py`: S8: max |c' + p (c - cos) - chi0| over y in (-15 xi, 15 xi) at theta=20,90,160: 8.3e-08, 8.3e-08, 8.3e-08

### S9. Sharp-interface limit: angle recovered exactly

As $W\to0$, $\tilde\psi=\psi$. Far in the pore, $c\to\cos\theta+\chi_0(y+\int(\psi-H)dy)$, and the S043 Helmholtz profile has zero net excess (S043 S2). The outer circle therefore meets the nominal wall at exactly $\theta$, at every angle from $20^\circ$ to $160^\circ$, and to all orders in $\xi_g\chi_0$ for constant $\chi_m$.

$$
\cos\theta_{rec}-\cos\theta=\chi_0\int_{-\infty}^{\infty}(\psi-H)\,dy=0
$$

*Uses:* S8, given. *Operation:* take $y\gg\xi_g$ in S8 with $\tilde\psi=\psi$, $K_{pin}=0$, and compare with the sharp circle $c=\cos\theta_{rec}+\chi_0y$. *Checked by:* `check_s9` in `scratch/check.py`: S9: int (psi - H) dy = 2.78e-17 (xi = 0.50); Psi(y)-y at y = 20 xi: 5.15e-10 ; cos(theta_rec) - cos(theta) from far-field extrapolation at theta=20,90,160: 2.164e-09 (all three)

### S10. Finite interface width: leading error

For $W\ll\xi_g$, expand the kernel average: $\ln\tilde\psi=\ln\psi+\tfrac12\mu_2W^2c^2(\ln\psi)''$. Then $\ell_{ex}=\tfrac12\mu_2W^2\cos^2\theta\int\psi(\ln\psi)''dy$, with $\int\psi(\ln\psi)''=-\ln2/\xi_g$ for the Helmholtz profile and $\mu_2=\pi^2/6-1$. Full kernel quadrature agrees at $W/\xi_g=0.05$ to $0.2$. The error vanishes at $90^\circ$, where the interface has no extent normal to the wall. Derivation mine.

$$
\cos\theta_{rec}-\cos\theta=\chi_c\,\ell_{ex},\qquad \ell_{ex}=-\frac{\ln2}{2}\Big(\frac{\pi^2}{6}-1\Big)\cos^2\theta\,\frac{W^2}{\xi_g}+O\Big(\frac{W^4}{\xi_g^3}\Big)
$$

*Uses:* S8, S6. *Operation:* Taylor expansion of the kernel average to $O(W^2)$; quadrature of $\int\psi(\ln\psi)''$. *Checked by:* `check_s10` in `scratch/check.py`: S10: int psi (ln psi)'' dy = -0.693147 ; -ln2/xi = -0.693147 ; mu2 = 0.644934 ; pi^2/6 - 1 = 0.644934 ; (ln2/2) mu2 = 0.2235171 ; full vs asym ell_ex/xi: W/xi=0.05: -4.932e-04 vs -4.934e-04 (20,160 deg), 2.5e-14 vs 0 (90); W/xi=0.10: -1.971e-03 vs -1.974e-03; W/xi=0.20: -7.850e-03 vs -7.895e-03

### S11. Varying meridional curvature: second-order term

If $\chi_m$ varies across the wall layer (3D caps that are not spheres, or bridges), expand $\chi_m=\chi_c+y\,d\chi_m/dy$ in S8. The first moment of the excess is $-\xi_g^2$ (S043 S2), and the second moment is zero because $\psi-H$ is odd. For a circular or spherical cap this term is zero.

$$
\cos\theta_{rec}-\cos\theta=\int(\psi-H)\chi_m\,dy=-\xi_g^2\frac{d\chi_m}{dy}+O\Big(\xi_g^4\frac{d^3\chi_m}{dy^3}\Big)
$$

*Uses:* S8, given. *Operation:* substitute linear $\chi_m(y)$ into S8 and take moments of $\psi-H$. *Checked by:* `check_s11` in `scratch/check.py`: S11: int (psi-H) y dy = -0.250000 (-xi^2 = -0.250000); int (psi-H) y^2 dy = 6.5e-15 ; offset for chi_m = a + b y: -7.500000e-03 (-b xi^2 = -7.500000e-03)

### S12. Pinning by the frozen tail in the grain

S043 S12: where $\psi\lesssim\delta_w$ the rate factor $\psi/w$ freezes $\phi$. So $K_{pin}$ in S8 is set where $\psi_f\approx\delta_w$ rather than at $-\infty$. Since $|c|\le1$ there, $|K_{pin}|\lesssim(2+\chi_0\xi_g)\delta_w$. This is an estimate, not a proof; it also bounds the contact-angle hysteresis.

$$
|K_{pin}|\lesssim\big(2+\chi_0\xi_g\big)\,\delta_w,\qquad y_f=\xi_g\ln(2\delta_w)
$$

*Uses:* S8, given, A4. *Operation:* evaluate S8 at the freezing depth $\psi(y_f)=\delta_w$. *Checked by:* `check_s12` in `scratch/check.py`: S12: delta_w=1e-06: psi=delta_w at y=-13.12 xi; |K| <= 2.10e-06 ; delta_w=1e-05: y=-10.82 xi; |K| <= 2.10e-05

### S13. Size of the leading angle error

From S10, $\delta\theta=-\delta(\cos\theta)/\sin\theta$ grows as $\cos^2\theta/\sin\theta$ toward $20^\circ$ and $160^\circ$. At $W=0.7$, $\xi_g=0.5\,\mu$m we have $W/\xi_g=1.4$, outside the asymptotic range, so I also give the kernel-averaged value. It is still only an estimate there.

$$
\delta\theta\approx0.2235\,\frac{\cos^2\theta}{\sin\theta}\,\frac{W^2\chi_c}{\xi_g}:\ 5.7^\circ\ (R=5\,\mu\mathrm m),\ 1.4^\circ\ (R=20\,\mu\mathrm m)\ \text{at }\theta=20^\circ,160^\circ;\ 0\ \text{at }90^\circ
$$

*Uses:* S10. *Operation:* evaluate S10 and the full kernel average at sample $\theta$ and $R$. *Checked by:* `check_s13` in `scratch/check.py`: S13: R=5um th=20: dcos asym -3.868e-02, kernel-avg -3.409e-02, dtheta 5.71 deg; th=90: 0; th=160: same as 20; R=20um th=20: dcos asym -9.671e-03, kernel-avg -8.522e-03, dtheta 1.43 deg; th=90: 0

### S14. Collected result

The model change is the single wetted residual $R_2^w$; the other S043 residuals are unchanged. The recovered-angle statement collects S9 to S12 as a residual in $\cos\theta_{rec}$. The check parses the string, finds no undeclared or reserved names, and shows that it differs from S043 $R_2$ only by the wetting term.

$$
\big(R_2^{w},\ R_\theta\big)=0,\quad R_\theta=\cos\theta_{rec}-\cos\theta+0.2235\cos^2\theta\frac{W^2\chi_c}{\xi_g}+\xi_g^2\frac{d\chi_m}{dy}-K_{pin}
$$

*Uses:* S4, S9, S10, S11, S12. *Operation:* collect the equations. *Checked by:* `check_result` in `scratch/check.py`: RESULT: len 2 ; unknown names [] ; reserved [] ; R_2(new) - R_2(S043) at psi=1: 0 ; R_2(new) - R_2(S043) = -sqrt(2)*W*cos_theta*(1 - phi)*sqrt(|grad psi|^2)*phi

## Result

$$
\begin{aligned}&R_2^{w}=w\,\tau_\phi(T)\big(\phi_t+G_{lim}\big)-\nabla\cdot(\psi W^2\nabla\phi)+\psi f'(\phi)-\psi\lambda_c(T)g'(\phi)\Big(\frac{\rho_v}{\rho_{vs}(T)}-1\Big)-\sqrt2\,W\cos\theta\,\phi(1-\phi)\,|\nabla\psi|=0,\\&R_\theta=\cos\theta_{rec}-\cos\theta+\tfrac{\ln2}{2}\Big(\tfrac{\pi^2}{6}-1\Big)\cos^2\theta\,\frac{W^2\chi_c}{\xi_g}+\xi_g^2\frac{d\chi_m}{dy}-K_{pin}=0\end{aligned}
$$

Graded SymPy form:

```
(2*(1 - 2*phi(x, y, z, t))*(1 - phi(x, y, z, t))*phi(x, y, z, t)*psi(x, y, z, t) - 30*(1 - phi(x, y, z, t))**2*(rho_v(x, y, z, t)/rho_vs(T(x, y, z, t)) - 1)*lam_c(T(x, y, z, t))*phi(x, y, z, t)**2*psi(x, y, z, t) + (delta_w + (1 - delta_w)*psi(x, y, z, t))*(G_lim(phi_t(x, y, z, t), rho_v(x, y, z, t), T(x, y, z, t)) + phi_t(x, y, z, t))*tau_phi(T(x, y, z, t)) - Derivative(W**2*psi(x, y, z, t)*Derivative(phi(x, y, z, t), x), x) - Derivative(W**2*psi(x, y, z, t)*Derivative(phi(x, y, z, t), y), y) - Derivative(W**2*psi(x, y, z, t)*Derivative(phi(x, y, z, t), z), z) - 2**(1/2)*W*cos_theta*phi(x, y, z, t)*(1 - phi(x, y, z, t))*(Derivative(psi(x, y, z, t), x)**2 + Derivative(psi(x, y, z, t), y)**2 + Derivative(psi(x, y, z, t), z)**2)**(1/2), cos_theta_rec - cos_theta + 0.2235172*cos_theta**2*W**2*chi_c/xi_g + xi_g**2*dchim_dy - K_pin)
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Wall (grain-surface) curvature $\kappa_g$ | Not derived. By the structure of S8, it enters through the S043 surface shift $\xi_g^2\kappa_g/2$ and the rotation of $\mathbf n_w$, giving an estimated $\delta\cos\theta=O(\xi_g^2\kappa_g(\chi+\kappa_g))$: about $2.5\times10^{-3}\cdot(1+\chi/\kappa_g)$ for $\xi_g=0.5\,\mu$m and a $10\,\mu$m grain radius. |
| Higher orders in $W/\xi_g$ beyond S10 | $O(W^4\chi/\xi_g^3)$. At $W/\xi_g=0.2$ the kernel average differs from the asymptotic form by 0.6%. At $W/\xi_g=1.4$ the difference is 12%, and the kernel average itself is unproven there. |
| Moving contact line (dynamic angle) | In the bulk, the relaxation term only adds a uniform kinetic shift to $\chi_0$ (S041). The wall layer adds the $w/\psi$ factor, which differs from 1 by $O(\delta_w/\psi)$, below $10^{-4}$ where $\psi>10^{-2}$. Not derived for fast motion, which is not expected (hours to months). |
| Residual phantom curvature on ice surfaces near but not touching a grain | Kept in the model: $\chi_{ph}^w=\bar p(c-\cos\theta)$, decaying as $e^{-d/\xi_g}/\xi_g$. For a film parallel to the wall, $d_0\chi_{ph}^w\le(1-\cos\theta)\,d_0/\xi_g\le5.3\times10^{-3}$ at the wall (193 K, $\xi_g=0.5\,\mu$m). It is the physical driving force for dewetting or spreading of a film thinner than a few $\xi_g$. |
| Wall energy in the energy balance | Wetting energy changes are of order $\gamma_{iv}$ per unit area, against $\rho_iL_{sub}$ per unit volume. Their ratio is $\gamma_{iv}/(\rho_iL_{sub}\cdot1\,\mu\mathrm m)\approx4\times10^{-5}$, the same order already neglected in S039. |
| Non-smoothness of $\|\nabla\psi\|$ where $\nabla\psi=0$ | $\psi$ from S043 has $\|\nabla\psi\|>0$ almost everywhere. Where it vanishes (pore centers, symmetry lines), the term is multiplied by $\|\nabla\psi\|\approx0$, so the kink affects only the Jacobian. A floor such as $\sqrt{\|\nabla\psi\|^2+\epsilon^2}$ may be needed numerically; that is not part of this derivation. |

## Questions

- {'to': 'foreman', 'text': "S045's answer and the foreman's decisions S045.Q1 and S045.Q2 are not in my inputs. I took S045.Q1 to mean a wall free energy on the diffuse wall, H int \|grad psi\| f_w(phi), with f_w' = -W cos(theta) sqrt(2 f), as in Yu 2012 c021/c022 and Kim 2012 c003/c004. I did not have the conditions recorded in S045.Q2; the conditions I used are A3 and A4. Please confirm that this matches S045.Q1, or pass me S045.Q2."}
- {'to': 'foreman', 'text': 'Leading angle error: delta(cos theta) = -0.2235 cos^2(theta) W^2 chi/xi_g. It is zero at 90 deg, and at 20 and 160 deg it is about 5.7 deg for a 5 um cap and 1.4 deg for a 20 um cap at W = 0.7 um, xi_g = 0.5 um. It falls as xi_g grows, which pulls against the S043 bounds that want xi_g small (heat-flux error 3.75 xi_g/ell_T, leaks through thin grains). The bounds step must weigh both. The formula is asymptotic for W << xi_g; at W/xi_g = 1.4 it is only an estimate.'}
- {'to': 'foreman', 'text': 'Yu 2012 (claims c071, c118, c119) reports the cos(theta) error growing with the domain-interface thickness and insensitive to the phase-interface width. My analysis predicts the opposite trend for the leading term (it scales as W^2/xi_g). Their substrate profile (tanh with a 1e-5 floor) and their angle measurement differ from mine, and their error may come from discretization. A numerical cap test at two values of xi_g and W should decide this before the bounds are fixed.'}
- {'to': 'foreman', 'text': "Which parts are my own: the [0,1] cubic f_w and its Young normalization (S2), the exact tilted-profile solution (S5), the ODE for the angle and its integrating factor (S6 to S8), the zero-excess result (S9), the W^2/xi_g correction (S10), the xi_g^2 dchi_m/dy term (S11) and the pinning estimate (S12). From checked claims: the wall-energy surface integral (junseokkim_2012_2527-c003, -c004, -c026), the \|grad psi\| diffuse form and its Allen-Cahn use (yu_chen_thornton_2012-c021, -c022, -c083), and Young's law (zhang_2016_4685-c004, junseokkim_2012_2527-c001)."}

