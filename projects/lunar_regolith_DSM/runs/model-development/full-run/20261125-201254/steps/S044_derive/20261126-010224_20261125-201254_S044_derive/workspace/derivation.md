# 20261125-201254_S044_derive

Run `20261126-010224_20261125-201254_S044_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Sixth derivation step: add wetting at ice-grain contacts to the S043 equations (with grains, using the coefficients fixed in S041 and S042). Recover a prescribed contact angle theta (a run condition, 20 to 160 degrees) where the ice surface meets a grain surface, consistent with Young's law of brief section 3.7 (requirement 4.6). Use the checked claims on contact-angle or wetting conditions for diffuse-domain and smoothed-boundary methods (S017, S018, S030, S036), citing every claim used and no claim whose quote check failed. Following the recorded answer to S043.Q4: (a) derive the leading-order contact angle the model recovers. Check it over the full range 20 to 160 degrees, not only near 90 degrees. Account for the interaction between the wetting term and the extra curvature from the grain weight psi near grains. (b) Show that no gas layer or spurious phase forms where ice meets or grows against a grain, and that ice does not enter grains (requirement 4.5). (c) State briefly that exact conservation of water mass and energy (4.3) and the bounds of 4.8 still hold with the wetting term. Name the leading contact-angle errors and give their scaling in W and xi_g. Leave the full bounds, value rules and mesh rules to the next step. Check each step with a self-contained rerun. Use no reserved SymPy names as bare symbols (Lambda, lambda, beta, gamma, zeta, pi, E, I, N, S, O, Q).  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\cos\theta$ | cosine of the prescribed ice-grain contact angle theta (run condition, 20 to 160 deg), measured through the ice; Young: gamma_rv - gamma_ri = gamma_iv cos(theta) (brief 3.7) | 1 | 0 | introduced |
| $\theta$ | prescribed contact angle, measured through the ice (run condition) | 1 | 1.57 | introduced |
| $h_w(\phi)$ | wall-energy density per unit \|grad psi\|, -sqrt2 W cos(theta)(phi^2/2 - phi^3/3), in units of the phase-field energy | $\mathrm{m}$ | 1e-07 | introduced |
| $\sigma_{pf}$ | ice-gas surface energy of the phase-field functional, sqrt2 W/6, scaled to gamma_iv | $\mathrm{m}$ | 1.6e-07 | introduced |
| $\mathcal{F}$ | static phase-field functional int[psi(W^2\|grad phi\|^2/2+f) + \|grad psi\| h_w(phi)] dV, scaled | $\mathrm{m^{3}}$ | 1e-15 | introduced |
| $f(\phi)$ | double well phi^2(1-phi)^2 (S039); sqrt(2f)=sqrt2 phi(1-phi) on [0,1] | 1 | 0.06 | introduced |
| $f'(\phi)$ | 2 phi(1-phi)(1-2phi) | 1 | 0.1 | introduced |
| $g'(\phi)$ | 30 phi^2(1-phi)^2 | 1 | 1 | introduced |
| $U$ | supersaturation rho_v/rho_vs(T) - 1 | 1 | 0.001 | introduced |
| $\mathbf{n}_i$ | unit normal of the ice surface from ice into gas | 1 | 1 | introduced |
| $\mathbf{n}_w$ | unit normal of the grain surface from grain into pore, grad psi/\|grad psi\| | 1 | 1 | introduced |
| $\phi_0(\eta)$ | 1D equilibrium profile (1 - tanh(eta/(sqrt2 W)))/2 | 1 | 0.5 | introduced |
| $\eta$ | distance along n_i | $\mathrm{m}$ | 1e-07 | introduced |
| $\chi_{ph,\theta}$ | phantom curvature with wetting, (\|grad psi\|/psi)(n_i.n_w - cos theta) | $\mathrm{m^{-1}}$ | 1e+06 | introduced |
| $\chi$ | curvature of the ice surface | $\mathrm{m^{-1}}$ | 1e+05 | introduced |
| $d_0(T)$ | capillary length | $\mathrm{m}$ | 1.3e-09 | introduced |
| $\beta_{sub}(T)$ | Hertz-Knudsen coefficient | $\mathrm{s\,m^{-1}}$ | 0.84 | introduced |
| $v_n$ | normal velocity of the ice surface | $\mathrm{m\,s^{-1}}$ | 1e-09 | introduced |
| $\rho_{v,i}$ | vapor density at the ice surface | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $R_c$ | radius of curvature of an ice cap (test geometry) | $\mathrm{m}$ | 1e-05 | introduced |
| $b$ | contact-patch half-width R_c sin(theta) | $\mathrm{m}$ | 5e-06 | introduced |
| $\Pi_\theta$ | contact-patch resolution number b\|tan theta\|/max(xi_g, W) | 1 | 10 | introduced |
| $\kappa_g$ | curvature of the grain surface | $\mathrm{m^{-1}}$ | 1e+05 | introduced |
| $h$ | mesh spacing | $\mathrm{m}$ | 1.6e-07 | introduced |
| $\phi$ | ice phase field (S043) | 1 | 0.5 | introduced |
| $\phi_t$ | auxiliary field d(phi)/dt | $\mathrm{s^{-1}}$ | 1e-05 | introduced |
| $\psi$ | smoothed pore indicator (S043) | 1 | 1 | introduced |
| $P_m$ | geometry input | 1 | 1 | introduced |
| $\xi_g$ | grain smoothing length (numerical) | $\mathrm{m}$ | 5e-07 | introduced |
| $W$ | ice-gas interface width (numerical) | $\mathrm{m}$ | 7e-07 | introduced |
| $\delta_w$ | storage-weight regularization | 1 | 1e-06 | introduced |
| $w$ | delta_w + (1 - delta_w) psi | 1 | 1 | introduced |
| $f_i$ | ice fraction w phi | 1 | 0.4 | introduced |
| $f_r$ | grain fraction 1-w | 1 | 0.3 | introduced |
| $\rho_v$ | vapor density | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $T$ | temperature | $\mathrm{K}$ | 200 | introduced |
| $\tau_\phi(T)$ | relaxation time (S041) | $\mathrm{s}$ | 2e+04 | introduced |
| $\lambda_c(T)$ | coupling constant (S041) | 1 | 124 | introduced |
| $G_{lim}(\phi_t,\rho_v,T)$ | growth limiter (S039) | $\mathrm{s^{-1}}$ | 0 | introduced |
| $\sigma_v(\rho_v,T)$ | vapor-availability factor (S039) | 1 | 1 | introduced |
| $a_{at}$ | anti-trapping coefficient | 1 | 0.707 | introduced |
| $a_k$ | kinetic constant | 1 | 0.554 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density, Murphy and Koop 2005 (claim murphy_2005_322a-c001 via S038) | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $D_v(T)$ | vapor diffusivity, Massman 1998 (claims massman_1998_f7c2-c001 etc. via S038) | $\mathrm{m^{2}\,s^{-1}}$ | 1.2e-05 | introduced |
| $\rho_i$ | ice density | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $c_i$ | ice specific heat | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 1.96e+03 | introduced |
| $k_i$ | ice conductivity | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 2.29 | introduced |
| $k_a$ | air conductivity | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 0.02 | introduced |
| $k_r$ | grain conductivity | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.7 | introduced |
| $C_g$ | air volumetric heat capacity | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.84e+03 | introduced |
| $\rho_r$ | grain density | $\mathrm{kg\,m^{-3}}$ | 2.9e+03 | introduced |
| $c_r$ | grain specific heat | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 840 | introduced |
| $L_{sub}$ | latent heat of sublimation | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $T_0$ | energy reference temperature | $\mathrm{K}$ | 200 | introduced |
| $k_B$ | Boltzmann constant | $\mathrm{J\,K^{-1}}$ | 1.38e-23 | introduced |
| $\gamma_{iv}$ | ice-vapor surface energy | $\mathrm{J\,m^{-2}}$ | 0.109 | introduced |
| $\gamma_{rv}$ | regolith-vapor surface energy (only via cos theta) | $\mathrm{J\,m^{-2}}$ | 0.1 | introduced |
| $\gamma_{ri}$ | regolith-ice surface energy (only via cos theta) | $\mathrm{J\,m^{-2}}$ | 0.1 | introduced |
| $m_w$ | mass of a water molecule | $\mathrm{kg}$ | 2.99e-26 | introduced |
| $\alpha_c$ | condensation coefficient | 1 | 0.01 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from $-80$ to $0\,^\circ$C; $\theta\in[20^\circ,160^\circ]$.
- **A2.** A2: The S043 equations hold in the pore; the phase-field ice-gas energy is scaled to $\gamma_{iv}$.
- **A3.** A3: The contact angle is a static equilibrium property (claims yang_2023_b568-c049, zhang_2016_4685-c017).

## Derivation

### S1. Wall energy consistent with Young's law

Young's law (claims junseokkim_2012_2527-c001, zhang_2016_4685-c004, yang_2023_b568-c005) needs a wall energy that depends only on the local $\phi$ and $\theta$ (claim junseokkim_2012_2527-c026). The jump of $h_w$ from gas to ice is $-\sigma_{pf}\cos\theta$, so, once scaled by $\gamma_{iv}/\sigma_{pf}$, it is $\gamma_{ri}-\gamma_{rv}=-\gamma_{iv}\cos\theta$.

$$
h_w(\phi)=-\sqrt2W\cos\theta\Big(\frac{\phi^2}{2}-\frac{\phi^3}{3}\Big),\ \sigma_{pf}=\frac{\sqrt2W}{6},\ \frac{h_w(1)-h_w(0)}{\sigma_{pf}}=-\cos\theta=\frac{\gamma_{ri}-\gamma_{rv}}{\gamma_{iv}}
$$

*Uses:* given, A2. *Operation:* define $h_w$; integrate over $\phi\in[0,1]$. *Checked by:* `check_s1` in `scratch/check.py`: S1: dh_w/dphi - target = 0 ; sigma_pf = sqrt(2)*W/6 (profile integral at W=1: 0.23570226) ; [h_w]_0^1 = -sqrt(2)*W*cos_th/6 ; [h_w]/sigma_pf = -cos_th ; delta F/delta phi - R2_static = 0

### S2. Wetting term in the phase-field equation

The variational derivative of $\int|\nabla\psi|h_w\,dV$ adds $-\sqrt2W\cos\theta|\nabla\psi|\phi(1-\phi)$ to $R_2$. This equals Yu's Eq. (22) times $\psi\tau_\phi$, with $\epsilon\to W$ (claims yu_chen_thornton_2012-c022, -c083, -c021), and has the form of Yang's term (claim yang_2023_b568-c009).

$$
R_2=w\tau_\phi(\phi_t+G_{lim})-\nabla\cdot(\psi W^2\nabla\phi)+\psi f'-\psi\lambda_cg'U-\sqrt2W\cos\theta|\nabla\psi|\phi(1-\phi)
$$

*Uses:* S1, given. *Operation:* variational derivative; comparison with Yu Eq. (22). *Checked by:* `check_s2` in `scratch/check.py`: S2: psi tau x Yu(22) residual - (S043 R2 + wetting term) = 0 ; R2/psi - divided form = 0

### S3. Leading order: exact angle on a flat grain, all angles

A straight ice surface with $\mathbf{n}_i\cdot\mathbf{n}_w=\cos\theta$ and the equilibrium profile, next to a flat grain with any $\psi(y)$, makes the static $R_2$ vanish identically. So $\theta$ is recovered exactly at leading order for all $\theta$, $\xi_g$, $W$. Without the wetting term only $90^\circ$ works.

$$
-\nabla\cdot(\psi W^2\nabla\phi_0)+\psi f'(\phi_0)-\sqrt2W\cos\theta\,\psi'(y)\phi_0(1-\phi_0)=0\ \forall\psi(y)
$$

*Uses:* S2. *Operation:* substitution of the planar profile. *Checked by:* `check_s3` in `scratch/check.py`: S3: profile ODEs 0, 0 ; symbolic residual: 0 ; n_i.n_w = cos(theta_c) ; without wetting: -sqrt(2)*W*dpsi_y*p*(p - 1)*cos(theta_c) ; FD max|R2| with/without wetting: 20deg 1.7e-03/2.4e-01, 90deg 1.7e-05/1.7e-05, 160deg 1.7e-03/2.4e-01

### S4. Interaction with the phantom curvature

Dividing by $\psi$, the grain terms and the wetting term combine into $\chi_{ph,\theta}$, which replaces the S043 $\chi_{ph}$ in Gibbs-Thomson and vanishes at the prescribed angle. A gas gap gives $-(1+\cos\theta)|\nabla\psi|/\psi<0$, so gaps close for $\theta<180^\circ$. A film gives $(1-\cos\theta)|\nabla\psi|/\psi\ge0$, so thin films dewet, as Young's law implies.

$$
W^2\nabla\ln\psi\cdot\nabla\phi+W\frac{|\nabla\psi|}{\psi}\sqrt{2f}\cos\theta=-W\sqrt{2f}\chi_{ph,\theta},\ \chi_{ph,\theta}=\frac{|\nabla\psi|}{\psi}(\mathbf{n}_i\cdot\mathbf{n}_w-\cos\theta)
$$

*Uses:* S2, S3. *Operation:* divide by $\psi$; planar profile at angle $\alpha$. *Checked by:* `check_s4` in `scratch/check.py`: S4: grain terms + W sqrt(2f) chi_ph_theta = 0 ; gap: -dpsi_y*(cos_th + 1)/psi_y ; film: dpsi_y*(1 - cos_th)/psi_y

### S5. Ice-gas symmetry

The map $\phi\to1-\phi$, $\theta\to\pi-\theta$, $U\to-U$ sends the static $R_2$ to $-R_2$. So results at $\theta$ carry over to $180^\circ-\theta$ for the mirrored geometry.

$$
R_2^{static}(1-\phi,\pi-\theta,-U)=-R_2^{static}(\phi,\theta,U)
$$

*Uses:* S2. *Operation:* substitution. *Checked by:* `check_s5` in `scratch/check.py`: S5: R2s(1-phi, -cos, -U) + R2s(phi, cos, U) = 0

### S6. Contact angle of 2D ice caps and lenses

These runs are 2D caps on a flat grain at fixed volume, with $W=1$ and $h=W/4$, and the angle from a circle fit. At $45^\circ$ (thin lens, $R_c=30W$, $\xi_g=W$) the error is $-0.01^\circ$; from $90^\circ$ to $135^\circ$ it is $\le0.1^\circ$ for $\xi_g\le W=R_c/15$, and it falls with $h$. At $160^\circ$ the error is governed by $\Pi_\theta$: $0.06^\circ$ at 3.6, $1.4^\circ$ at 2.4, $4^\circ$ at 1.8; at $\le1.2$ the cap partly lifts off.

$$
\Pi_\theta=\frac{R_c\sin\theta|\tan\theta|}{\max(\xi_g,W)}\gtrsim3.6\Rightarrow|\delta\theta|<0.1^\circ
$$

*Uses:* S2, S5. *Operation:* numerical relaxation with a volume multiplier; circle fit. *Checked by:* `check_s6` in `scratch/check.py`: From scratch/sweep.py and sweep2.py (same code as check_s6): 45deg xi=1 R=30: 44.987; 45deg xi=0.5: 45.477 (xi = 2h, under-resolved); 90deg xi=1 R=15: 89.923; 135deg xi=1 R=15: 134.899 (h=0.125: 134.959); 160deg xi=1 R=15: 163.971, gas 8.0e-02; R=20: 161.384; R=30: 160.055, gas 9.0e-03; 160deg xi=2 R=15: lift-off, gas 0.23

### S7. No gas layer at a grain; ice stays in the pore fraction

This is a 1D 1.5 $\mu$m gas gap between a grain and ice ($W=0.7\,\mu$m, $\xi_g=0.5\,\mu$m). The gap closes at $20^\circ$, $90^\circ$ and $160^\circ$, at rest and with growth. In the grain, $f_i=w\phi\le w$, so ice never exceeds the pore fraction (requirement 4.5).

$$
\int w(1-\phi)dy:1.56\,\mu\mathrm{m}\to\le3.3\times10^{-6}\,\mu\mathrm{m},\quad f_i\le w
$$

*Uses:* S2, S4. *Operation:* 1D numerical relaxation. *Checked by:* `check_s7` in `scratch/check.py`: S7: theta=20: 1.560 um -> 1.90e-06 um ; 90: -> 2.11e-06 ; 160: -> 3.29e-06 ; 160 with lamU=0.124: -> 2.45e-06 ; max(f_i - w) <= 0 ; ice in grain 0.2300 um = int psi 0.2300 um

### S8. Conservation and bounds still hold

Only $R_2$ changes, so the exact conservation of S043 S8 holds. The term vanishes at $\phi\in\{0,1\}$, so the S043 S9 bounds hold.

$$
R_k-R_k^{S043}=0\ (k\ne2),\quad \phi(1-\phi)|_{\phi\in\{0,1\}}=0
$$

*Uses:* S2. *Operation:* difference with the S043 residuals. *Checked by:* `check_s8` in `scratch/check.py`: S8: ['0','0','wetting term','0','0','0','0','0','0'] ; at phi=0: 0 ; at phi=1: 0 ; R_m, R_e unchanged: True

### S9. Units

$W|\nabla\psi|$ is dimensionless, as is every other term of $R_2$.

$$
[\sqrt2W\cos\theta|\nabla\psi|\phi(1-\phi)]=1
$$

*Uses:* S2. *Operation:* pint units. *Checked by:* `check_s9` in `scratch/check.py`: S9: all dimensionless: True

### S10. Leading contact-angle errors

This collects the error terms. (i) Ice-surface curvature over the layer, in $\xi_g/R_c$ and $W/R_c$: $\le0.1^\circ$ at 1/15. (ii) Contact-patch resolution, $\Pi_\theta\gtrsim3.6$. (iii) Grain curvature, estimated $O(\kappa_g\xi_g)$, untested. (iv) Mesh: $\xi_g\ge4h$ (claims yu_chen_thornton_2012-c071, -c119, -c118, -c126).

$$
\delta\theta=\delta\theta\Big(\frac{\xi_g}{R_c},\frac{W}{R_c},\Pi_\theta,\kappa_g\xi_g,\frac{h}{\xi_g}\Big)
$$

*Uses:* S3, S6, S7. *Operation:* collect. *Checked by:* none (A summary of S6 and S7; (iii) is an estimate.)

### S11. Collected equations

The S043 set with the wetting term in $R_2$, parsed back and compared with the build.

$$
(R_\psi,R_1,\dots,R_8)=0
$$

*Uses:* S2, S8. *Operation:* collect. *Checked by:* `check_result` in `scratch/check.py`: RESULT: len 9 ; names outside allowed: [] ; reparsed minus built: all 0 ; chars 4761

## Result

$$
\begin{aligned}&R_\psi=\psi-P_m-\nabla\cdot(\xi_g^2\nabla\psi)=0,\quad R_1=\phi_t-\partial_t\phi=0,\\&R_2=w\,\tau_\phi(\phi_t+G_{lim})-\nabla\cdot(\psi W^2\nabla\phi)+\psi f'(\phi)-\psi\lambda_c g'(\phi)\Big(\frac{\rho_v}{\rho_{vs}}-1\Big)-\sqrt2\,W\cos\theta\,|\nabla\psi|\,\phi(1-\phi)=0,\\&R_3,\dots,R_8\ \text{unchanged from S043}\end{aligned}
$$

Graded SymPy form:

```
(-pore_mask(x, y, z) + psi(x, y, z, t) - Derivative(xi_g**2*Derivative(psi(x, y, z, t), x), x) - Derivative(xi_g**2*Derivative(psi(x, y, z, t), y), y) - Derivative(xi_g**2*Derivative(psi(x, y, z, t), z), z), phi_t(x, y, z, t) - Derivative(phi(x, y, z, t), t), 2*(1 - 2*phi(x, y, z, t))*(1 - phi(x, y, z, t))*phi(x, y, z, t)*psi(x, y, z, t) - 2**(1/2)*W*cos_th*phi(x, y, z, t)*(1 - phi(x, y, z, t))*(Derivative(psi(x, y, z, t), x)**2 + Derivative(psi(x, y, z, t), y)**2 + Derivative(psi(x, y, z, t), z)**2)**(1/2) - 30*(1 - phi(x, y, z, t))**2*(rho_v(x, y, z, t)/rho_vs(T(x, y, z, t)) - 1)*lam_c(T(x, y, z, t))*phi(x, y, z, t)**2*psi(x, y, z, t) + (delta_w + (1 - delta_w)*psi(x, y, z, t))*(G_lim(phi_t(x, y, z, t), rho_v(x, y, z, t), T(x, y, z, t)) + phi_t(x, y, z, t))*tau_phi(T(x, y, z, t)) - Derivative(W**2*psi(x, y, z, t)*Derivative(phi(x, y, z, t), x), x) - Derivative(W**2*psi(x, y, z, t)*Derivative(phi(x, y, z, t), y), y) - Derivative(W**2*psi(x, y, z, t)*Derivative(phi(x, y, z, t), z), z), Derivative((delta_w + (1 - delta_w)*psi(x, y, z, t))*(rho_i*phi(x, y, z, t) + (1 - phi(x, y, z, t))*rho_v(x, y, z, t)), t) + Derivative((W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), x)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - (1 - phi(x, y, z, t))*D_v(T(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), x)/T(x, y, z, t))*psi(x, y, z, t), x) + Derivative((W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), y)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - (1 - phi(x, y, z, t))*D_v(T(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), y)/T(x, y, z, t))*psi(x, y, z, t), y) + Derivative((W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), z)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - (1 - phi(x, y, z, t))*D_v(T(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), z)/T(x, y, z, t))*psi(x, y, z, t), z), Derivative(L_sub*(W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), x)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - (1 - phi(x, y, z, t))*D_v(T(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), x)/T(x, y, z, t))*psi(x, y, z, t) + (-k_a*(1 - phi(x, y, z, t))*(delta_w + (1 - delta_w)*psi(x, y, z, t)) - k_i*(delta_w + (1 - delta_w)*psi(x, y, z, t))*phi(x, y, z, t) - k_r*(-delta_w - (1 - delta_w)*psi(x, y, z, t) + 1))*Derivative(T(x, y, z, t), x), x) + Derivative(L_sub*(W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), y)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - (1 - phi(x, y, z, t))*D_v(T(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), y)/T(x, y, z, t))*psi(x, y, z, t) + (-k_a*(1 - phi(x, y, z, t))*(delta_w + (1 - delta_w)*psi(x, y, z, t)) - k_i*(delta_w + (1 - delta_w)*psi(x, y, z, t))*phi(x, y, z, t) - k_r*(-delta_w - (1 - delta_w)*psi(x, y, z, t) + 1))*Derivative(T(x, y, z, t), y), y) + Derivative(L_sub*(W*a_at*(rho_i - rho_v(x, y, z, t))*phi_t(x, y, z, t)*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*Derivative(phi(x, y, z, t), z)/(Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2)**(1/2) - (1 - phi(x, y, z, t))*D_v(T(x, y, z, t))*Derivative(T(x, y, z, t)*rho_v(x, y, z, t), z)/T(x, y, z, t))*psi(x, y, z, t) + (-k_a*(1 - phi(x, y, z, t))*(delta_w + (1 - delta_w)*psi(x, y, z, t)) - k_i*(delta_w + (1 - delta_w)*psi(x, y, z, t))*phi(x, y, z, t) - k_r*(-delta_w - (1 - delta_w)*psi(x, y, z, t) + 1))*Derivative(T(x, y, z, t), z), z) + Derivative(L_sub*(1 - phi(x, y, z, t))*(delta_w + (1 - delta_w)*psi(x, y, z, t))*rho_v(x, y, z, t) + (-T_0 + T(x, y, z, t))*(C_g*(1 - phi(x, y, z, t))*(delta_w + (1 - delta_w)*psi(x, y, z, t)) + c_i*rho_i*(delta_w + (1 - delta_w)*psi(x, y, z, t))*phi(x, y, z, t) + c_r*rho_r*(-delta_w - (1 - delta_w)*psi(x, y, z, t) + 1)), t), -2**(1/2)*W*k_B*rho_i*T(x, y, z, t)/(6*gamma_iv*m_w) + lam_c(T(x, y, z, t)), -W**2*k_B*rho_i*(W*a_k*(rho_i - rho_vs(T(x, y, z, t)))/D_v(T(x, y, z, t)) + 2.506628274631*m_w**(1/2)*rho_i*(T(x, y, z, t)**(-1))**(1/2)/(alpha_c*k_B**(1/2)))*T(x, y, z, t)/(gamma_iv*m_w*rho_vs(T(x, y, z, t))) + tau_phi(T(x, y, z, t)), a_at - 2**(1/2)/2, a_k - 0.5539003)
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Kept: ice-surface curvature across the wall layer | $\|\delta\theta\|\le0.1^\circ$ for $\xi_g,W\le R_c/15$ from $45^\circ$ to $135^\circ$. |
| Kept: contact-patch resolution far from $90^\circ$ | At $160^\circ$: $4^\circ$ at $\Pi_\theta=1.8$; lift-off with gas fraction up to 0.23 at $\Pi_\theta\le1.2$. This must enter the bounds. |
| Ice lens below $45^\circ$ and caps on curved grains | Not run. $20^\circ$ is covered only for the mirrored bubble (S5). The grain-curvature error is estimated $O(\kappa_g\xi_g)\sim0.05$ in $\cos\theta$. |
| Dynamic contact angle | The term uses the equilibrium profile; departures are of the S041 thin-interface order. |
| Singular Jacobian of $\|\nabla\psi\|$ at $\nabla\psi=0$ | The term itself is continuous; see questions. |

## Questions

- {'to': 'foreman', 'text': 'Contact-patch rule: Pi_theta = b\|tan theta\|/max(xi_g, W) must be at least about 3.6 for a 0.1 deg error; at or below about 1.2 a 160 deg cap partly lifts off on a gas film (requirement 4.5). Should the bounds step turn this into a limit on xi_g and W?'}
- {'to': 'foreman', 'text': '\|grad psi\| has a singular derivative where grad psi = 0. May the model step hold psi fixed in the Jacobian of R2, or should \|grad psi\| be regularized, which adds an error that must be bounded?'}
- {'to': 'foreman', 'text': 'Ice lenses below 45 deg and caps on curved grains are untested. Should the next step run them, or should the acceptance wetting test cover them?'}

