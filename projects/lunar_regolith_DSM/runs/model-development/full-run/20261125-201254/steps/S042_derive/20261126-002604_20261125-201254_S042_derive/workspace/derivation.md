# 20261125-201254_S042_derive

Run `20261126-002604_20261125-201254_S042_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Fourth derivation step: thin-interface analysis of the energy equation of S039, with ice and vapor only and no grains. Compare it with the sharp-interface latent-heat balance and heat conduction of S038, using the coupling and kinetic coefficients fixed in S041. Show that the latent heat released or absorbed at the moving surface is recovered, with the local temperature, and that total energy is still conserved exactly (requirement 4.3). Following the recorded answer to S040.Q4: (a) derive the O(W/ell_T) jump in the gas-side heat flux caused by the linear conductivity interpolation, and state its scaling relative to the thermal length; (b) check whether a checked claim in the inputs supports a jump-free conductivity interpolation or a heat counterpart of the anti-trapping correction that keeps Gibbs-Thomson accuracy. Adopt it only if such a claim exists and the S041 Gibbs-Thomson offset does not grow. Otherwise keep the linear interpolation and carry the jump as a named error for the later bounds step. If you change the interpolation, state briefly that the conservation and bounds proofs still hold (requirements 4.3, 4.8). Check every step's function with a self-contained rerun. Do not treat grains yet. Do not derive the full bounds on W yet. Use no reserved SymPy names as bare symbols (Lambda, lambda, beta, gamma, zeta, pi, E, I, N, S, O, Q).  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\phi$ | ice phase field of S039 (1 ice, 0 gas), field phi(x,y,z,t) | 1 | 0.5 | introduced |
| $T$ | temperature field of S039, one field through ice and gas, T(x,y,z,t) | $\mathrm{K}$ | 200 | introduced |
| $\rho_v$ | water vapor density field of S039, rho_v(x,y,z,t) | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $\mathbf{J}$ | total water mass flux of S039 (diffusive plus anti-trapping) | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $\mathbf{F}_E$ | energy flux of S039, -k(phi) grad T + L_sub J | $\mathrm{W\,m^{-2}}$ | 1 | introduced |
| $e$ | energy per unit volume of S039, C(phi)(T-T_0) + L_sub (1-phi) rho_v | $\mathrm{J\,m^{-3}}$ | 1e+03 | introduced |
| $C(\phi)$ | interpolated volumetric heat capacity phi rho_i c_i + (1-phi) C_g (S039) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 9e+05 | introduced |
| $k(\phi)$ | linear conductivity interpolation phi k_i + (1-phi) k_a (S039, kept) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.2 | introduced |
| $\rho_i$ | ice density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $L_{sub}$ | latent heat of sublimation (parameters.json) | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $c_i$ | specific heat of ice (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 1.96e+03 | introduced |
| $C_g$ | volumetric heat capacity of the pore air at T_0 (S038, S039) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.84e+03 | introduced |
| $k_i$ | thermal conductivity of ice (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 2.29 | introduced |
| $k_a$ | thermal conductivity of pore air (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 0.02 | introduced |
| $T_0$ | energy reference temperature (ice at T_0 has zero energy), equal to T_ref of S038 | $\mathrm{K}$ | 200 | introduced |
| $W$ | diffuse-interface width (numerical length, S031/S039) | $\mathrm{m}$ | 7e-07 | introduced |
| $v_n$ | normal velocity of the ice surface, positive for growth, field on the interface v_n(x,y,z,t) | $\mathrm{m\,s^{-1}}$ | 1e-09 | introduced |
| $T_I$ | local interface temperature: leading-order inner temperature T_* at the ice surface, T_I(x,y,z,t) | $\mathrm{K}$ | 200 | introduced |
| $\partial_nT_i$ | normal derivative n.grad T of the outer ice-side temperature extrapolated to the interface (n from ice into gas), dTn_i(x,y,z,t) | $\mathrm{K\,m^{-1}}$ | 100 | introduced |
| $\partial_nT_g$ | normal derivative n.grad T of the outer gas-side temperature extrapolated to the interface, dTn_g(x,y,z,t) | $\mathrm{K\,m^{-1}}$ | 1e+04 | introduced |
| $\Delta T_W$ | temperature jump T_g(0) - T_i(0) between the gas-side and ice-side outer temperatures extrapolated to the interface, dT_jump(x,y,z,t); a numerical error of the diffuse interface | $\mathrm{K}$ | 0.02 | introduced |
| $J_k$ | jump coefficient of the linear conductivity interpolation, ln(k_i/k_a)/sqrt2, derived here (S9) | 1 | 3.35 | introduced |
| $\delta_q$ | relative error of the steady heat flux through an ice layer and a gas layer in series caused by the diffuse-interface resistance (positive: diffuse model conducts more) | 1 | 0.02 | introduced |
| $\ell_T$ | thermal length: thickness of the gas region over which the outer gas temperature varies | $\mathrm{m}$ | 0.0001 | introduced |
| $\ell_i$ | thickness of the ice layer in the series-conduction example | $\mathrm{m}$ | 1e-05 | introduced |
| $\delta T_{GT}$ | Gibbs-Thomson temperature offset T_GT - T_g(0): solvability-weighted inner temperature at which the phase field evaluates rho_vs, minus the gas-side outer temperature at the interface, dT_GT(x,y,z,t) | $\mathrm{K}$ | 0.02 | introduced |
| $G_g$ | gas-gradient coefficient of the Gibbs-Thomson temperature offset for k_i/k_a = 114.5, derived here (S11) | 1 | 3.36 | introduced |
| $G_i$ | ice-gradient coefficient of the Gibbs-Thomson temperature offset for k_i/k_a = 114.5, derived here (S11) | 1 | -3.36 | introduced |
| $r$ | signed distance to the interface (phi = 1/2) along n, positive into the gas | $\mathrm{m}$ | 1e-07 | introduced |
| $\eta$ | inner coordinate r/W | 1 | 1 | introduced |
| $\phi_0(\eta)$ | leading-order inner profile (1 - tanh(eta/sqrt2))/2 (S041 S3) | 1 | 0.5 | introduced |
| $T_*$ | leading-order inner temperature, constant across the interface; equals T_I | $\mathrm{K}$ | 200 | introduced |
| $\Phi(\eta)$ | inner conductive flux variable k(phi0) dT/dr | $\mathrm{W\,m^{-2}}$ | 100 | introduced |
| $q_i$ | k_i dTn_i, outer ice-side value of Phi | $\mathrm{W\,m^{-2}}$ | 200 | introduced |
| $q_g$ | k_a dTn_g, outer gas-side value of Phi | $\mathrm{W\,m^{-2}}$ | 200 | introduced |
| $L_{eff}$ | effective latent heat per unit ice volume, rho_i L_sub - (rho_i c_i - C_g)(T_* - T_0) | $\mathrm{J\,m^{-3}}$ | 2.6e+09 | introduced |
| $s$ | conductivity ratio k_i/k_a | 1 | 114 | introduced |
| $\kappa(p)$ | normalized conductivity k(p)/k_a = 1 + (s-1)p | 1 | 57 | introduced |
| $p$ | integration variable equal to phi0 | 1 | 0.5 | introduced |
| $\chi$ | interface curvature, positive where the ice is convex | $\mathrm{m^{-1}}$ | 2e+05 | introduced |
| $\Theta(\eta)$ | Heaviside step, 1 for eta > 0 (gas side) | 1 | 1 | introduced |
| $\tau_g(p)$ | inner temperature shape driven by the gas gradient, part of (T(eta)-T_*)/(W dTn_g) | 1 | 0.1 | introduced |
| $\tau_i(p)$ | inner temperature shape driven by the ice gradient, part of (T(eta)-T_*)/(W dTn_i) | 1 | 1 | introduced |
| $R_W$ | interface thermal resistance per unit area of the diffuse interface at rest | $\mathrm{m^{2}\,K\,W^{-1}}$ | -0.0001 | introduced |
| $q$ | uniform steady heat flux in the series example | $\mathrm{W\,m^{-2}}$ | 100 | introduced |
| $\Delta T_0$ | imposed temperature difference across the series example | $\mathrm{K}$ | 0.1 | introduced |
| $M_g$ | gas-gradient jump coefficient int[(1-phi0)/k - Theta/k_a] d eta for a general interpolation | $\mathrm{m\,K\,W^{-1}}$ | -170 | introduced |
| $M_i$ | ice-gradient jump coefficient int[phi0/k - Theta(-eta)/k_i] d eta for a general interpolation | $\mathrm{m\,K\,W^{-1}}$ | 1.5 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from $-80$ to $0\,^\circ$C with differences of order 1 K (task.json).
- **A2.** A2: The S039 equations are taken as given; the reduced energy equation S1 holds for any water flux $\mathbf{J}$, so the positivity limiter and the anti-trapping flux do not enter the heat analysis.
- **A3.** A3: Thin-interface hypotheses as in S041: $W\ll\ell_T$ and $W\ll1/\|\chi\|$, quasi-static inner region, expansion to first order in $W/\ell_T$ and $W\chi$.
- **A4.** A4: Inner profile $\phi_0=\tfrac12(1-\tanh(\eta/\sqrt2))$ with the sharp interface at $\phi=1/2$ (S041 S3); the Gibbs-Thomson solvability weight is $g'(\phi_0)\phi_0'$ (S041 S8, S15).
- **A5.** A5: The S038 sharp-interface heat problem (bulk conduction, $T_i=T_g$, the latent-heat balance) is the target, with $T_0=T_{ref}$.
- **A6.** A6: Constant conductivities $k_i=2.29$ and $k_a=0.02$ W m$^{-1}$K$^{-1}$ (parameters.json), so $s=k_i/k_a=114.5$; the linear $k(\phi)$ of S039 is kept.

## Derivation

### S1. Reduced energy equation

Subtracting $L_{sub}$ times the water balance $R_3$ of S039 from the energy balance $R_4$ removes the vapor terms and the whole water flux $\mathbf{J}$, including anti-trapping and limiter. What remains is conduction with the latent-heat source $L_{sub}\rho_i\partial_t\phi$, which is what the inner analysis needs.

$$
\partial_t\big[C(\phi)(T-T_0)\big]-L_{sub}\rho_i\,\partial_t\phi=\nabla\cdot\big(k(\phi)\nabla T\big)
$$

*Uses:* given, A2. *Operation:* $R_4-L_{sub}R_3$ of S039. *Checked by:* `check_s1` in `scratch/check.py`: S1: R4 - L_sub*R3 - reduced = 0

### S2. Bulk limits equal the S038 heat equations

In bulk ice ($\phi=1$) and bulk gas ($\phi=0$), $\partial_t\phi=0$, and S1 becomes the S038 ice equation and the S038 gas equation (gas energy minus $L_{sub}$ times its vapor equation). The outer problem is therefore the S038 problem.

$$
\phi=1:\ \rho_ic_i\partial_tT=\nabla\cdot(k_i\nabla T),\qquad\phi=0:\ C_g\partial_tT=\nabla\cdot(k_a\nabla T)
$$

*Uses:* S1, A5. *Operation:* substitute $\phi=1$ and $\phi=0$. *Checked by:* `check_s2` in `scratch/check.py`: S2: ice bulk minus S038 ice eq: 0 ; gas bulk minus S038 reduced gas eq: 0

### S3. Inner equation in the moving frame

Near the interface, $\partial_t\to-v_n\partial_r$ and $\nabla\cdot(k\nabla T)\to\partial_r(k\partial_rT)+\chi k\partial_rT$ (S041 S4). At order $W^{-2}$, $\partial_\eta(k\partial_\eta T)=0$ with bounded matching forces $T=T_*\equiv T_I$, constant across the interface. At the next order, with $\Phi=k(\phi_0)\partial_rT$, the equation below holds; the $\chi\Phi$ term is $O(W\chi)$ and is treated in S6.

$$
\partial_r\Phi=-v_n\,\partial_r\big[C(\phi_0)(T_*-T_0)\big]+L_{sub}\rho_iv_n\,\partial_r\phi_0,\qquad\Phi=k(\phi_0)\,\partial_rT
$$

*Uses:* S1, A3, A4. *Operation:* change to the inner normal coordinate of a moving interface and expand in $W$. *Checked by:* `check_s3` in `scratch/check.py`: S3: d_t F(r - v t) + v d_r F = 0 ; gas-side growth of T0 with flux c: Y*c/k_a -> bounded as Y->oo only if c = 0

### S4. Inner flux profile

Integrating S3 from the ice side, where $\Phi\to q_i=k_i\partial_nT_i$, gives $\Phi$ inside the interface. Because $C$ is linear in $\phi$, $\Phi$ is the $\phi_0$-weighted mean of the two outer fluxes, and its gas-side limit is $q_g=q_i-v_nL_{eff}$.

$$
\Phi(\eta)=\phi_0q_i+(1-\phi_0)q_g,\qquad q_i-q_g=v_nL_{eff},\quad L_{eff}=\rho_iL_{sub}-(\rho_ic_i-C_g)(T_*-T_0)
$$

*Uses:* S3. *Operation:* integrate S3 over $(-\infty,r)$. *Checked by:* `check_s4` in `scratch/check.py`: S4: Phi - [p q_i + (1-p) q_g] = 0 ; Phi(p=0) - q_g = 0

### S5. Latent-heat balance recovered at the local temperature

Inserting $q_i=k_i\partial_nT_i$ and $q_g=k_a\partial_nT_g$ into S4 gives exactly the S038 interface heat balance. The latent heat $\rho_iL_{sub}v_n$ and the sensible-heat term are both evaluated at the local interface temperature $T_I=T_*$. This is $R_1$.

$$
\rho_iL_{sub}v_n=k_i\partial_nT_i-k_a\partial_nT_g+(\rho_ic_i-C_g)(T_I-T_0)v_n
$$

*Uses:* S4, A5. *Operation:* substitute the outer fluxes into $q_i-q_g=v_nL_{eff}$. *Checked by:* `check_s5` in `scratch/check.py`: S5: L_eff v_n - (q_i - q_g) minus S038 R7 = 0

### S6. No O(W) correction to the heat balance

At first order, the heat balance carries a stretching term ($\chi v_nW$ times the excess of $C(\phi_0)(T_*-T_0)-L_{sub}\rho_i\phi_0$) and a surface-conduction term ($\chi W$ times the excess of $\Phi$). Both excesses are multiples of $\int(\phi_0-\Theta(-\eta))d\eta$, which vanishes by the symmetry of $\phi_0$ (as in S041 S14). So S5 holds without $O(W)$ corrections.

$$
\int_{-\infty}^{\infty}\big(\phi_0-\Theta(-\eta)\big)d\eta=0,\qquad\int_{-\infty}^{\infty}\big(\Phi-q_g\Theta(\eta)-q_i\Theta(-\eta)\big)d\eta=0
$$

*Uses:* S3, S4, A4. *Operation:* evaluate the excess integrals. *Checked by:* `check_s6` in `scratch/check.py`: S6: int (phi0 - Theta(-eta)) d eta = 0.0 ; flux excess / (q_i - q_g) = int_0^inf phi0 - int_-inf^0 (1-phi0) = 0.0

### S7. Total energy still conserved exactly

$R_4$ of S039 is unchanged because the linear interpolation is kept, so it remains a pure divergence law. Its integral over a closed or periodic domain is zero (requirement 4.3). The bounds of S039 S8 and S9 do not involve $k$ or $C$ and are unchanged (requirement 4.8).

$$
\frac{d\mathcal{E}}{dt}=\frac{d}{dt}\int_\Omega e\,dV=-\oint_{\partial\Omega}\mathbf{F}_E\cdot\boldsymbol{\nu}\,dA=0
$$

*Uses:* given, S1. *Operation:* integrate $R_4$ over $\Omega$ and apply the divergence theorem. *Checked by:* `check_s7` in `scratch/check.py`: S7: F_E(ell) - F_E(0) = 0 ; numeric int_0^1 d_x F_E dx = -6.78e-21

### S8. Temperature jump from matching

The first-order inner temperature is $T=T_*+W\int_0^\eta\Phi/k\,d\eta'$. Matching it to the outer fields, extrapolated linearly to $r=0$ on each side, gives a jump equal to the excess of $\Phi/k$ over the sharp profile. This is Almgren's temperature jump (claim karma_2001_01ba-c003), here for linear $k$.

$$
\Delta T_W=T_g(0)-T_i(0)=W\big(q_gM_g+q_iM_i\big),\ M_g=\int\Big[\frac{1-\phi_0}{k(\phi_0)}-\frac{\Theta(\eta)}{k_a}\Big]d\eta,\ M_i=\int\Big[\frac{\phi_0}{k(\phi_0)}-\frac{\Theta(-\eta)}{k_i}\Big]d\eta
$$

*Uses:* S4, A3. *Operation:* asymptotic matching of the inner $T$ to the outer extrapolations on both sides. *Checked by:* `check_s8` in `scratch/check.py`: S8: (T_g(0)-T_i(0))/W direct = -3.016883344 ; J_g g_g + J_i g_i = -3.016883344

### S9. Closed form of the jump for linear conductivity

With $p=\phi_0$, $d\eta=-dp/(\sqrt2p(1-p))$ and $k=k_a\kappa(p)$, the integrals of S8 are elementary: $k_aM_g=-\ln s/\sqrt2$ and $k_iM_i=+\ln s/\sqrt2$. The jump is therefore $J_kW(\partial_nT_i-\partial_nT_g)$, which vanishes only for $k_i=k_a$. This is $R_2$ and $R_3$.

$$
\Delta T_W=WJ_k\big(\partial_nT_i-\partial_nT_g\big),\qquad J_k=\frac{1}{\sqrt2}\ln\frac{k_i}{k_a}=3.352092604
$$

*Uses:* S8, A6. *Operation:* substitute $p=\phi_0$ and integrate by partial fractions. *Checked by:* `check_s9` in `scratch/check.py`: S9: s=2.00 J_g=-0.4901290717 (-ln s/sqrt2=-0.4901290717) J_i=0.4901290717 ; s=10.00 J_g=-1.628173534 ; s=114.50 J_g=-3.352092604 (-ln s/sqrt2=-3.352092604) J_i=3.352092604 ; J_k = 3.352092604

### S10. O(W/ell_T) error of the gas-side heat flux

At rest, $q$ is uniform, so S9 acts as an interface resistance $R_W=WJ_k(1/k_i-1/k_a)<0$: the diffuse interface conducts better than the sharp one. Adding it to an ice layer $\ell_i$ and a gas layer $\ell_T$ in series gives the relative flux error $R_4$. When the gas dominates, it is $J_k(1-k_a/k_i)W/\ell_T\approx3.32W/\ell_T$: 23% at $W=0.7\,\mu$m and $\ell_T=10\,\mu$m, and 2.3% at $\ell_T=100\,\mu$m.

$$
\delta_q=\frac{q-q_{sharp}}{q_{sharp}}=J_kW\frac{1/k_a-1/k_i}{\ell_i/k_i+\ell_T/k_a}+O\big((W/\ell_T)^2\big)\approx3.32\frac{W}{\ell_T}
$$

*Uses:* S9. *Operation:* solve series conduction $\Delta T_0=q(\ell_i/k_i+\ell_T/k_a+R_W)$ and expand to first order in $W$. *Checked by:* `check_s10` in `scratch/check.py`: S10: first-order rel. flux error - target = 0 ; W=7.0e-07 ell_T=1e-05: dq/q = 0.2326 ; W=7.0e-07 ell_T=1e-04: dq/q = 0.0233 ; W=2.0e-07 ell_T=1e-05: dq/q = 0.0665

### S11. Gibbs-Thomson temperature offset

The phase field evaluates $\rho_{vs}(T)$ at the weighted inner temperature $T_{GT}=T_*+W\int_0^130p^2(1-p)^2\tau(p)dp$, with the even weight $g'(\phi_0)\phi_0'$ of S041 S15. The inner $T$ has a kink (flat in ice, steep in gas), so the offset from $T_g(0)$ is $O(W)$, not the $O(W^2)$ of S041 S15. The coefficients give $G_g=-G_i=3.3612$, so $T_{GT}\approx T_i(0)$. For $\partial_nT_g=10^4$ K/m at rest and $W=0.7\,\mu$m, the offset is 0.023 K, a relative $\rho_{vs}$ error of $3.8\times10^{-3}$; it vanishes without a gradient.

$$
\delta T_{GT}=W\big(G_g\partial_nT_g+G_i\partial_nT_i\big),\ \tau_g=-\tfrac{1}{\sqrt2}\ln\frac{(s+1)p}{\kappa(p)},\ \tau_i=-\tfrac{1}{\sqrt2}\ln\frac{\kappa(p)}{(1-p)(s+1)},\ G_g=3.361208,\ G_i=-3.361208
$$

*Uses:* S4, S9, A4. *Operation:* integrate the inner $T$ against the solvability weight and subtract the gas-side extrapolation. *Checked by:* `check_s11` in `scratch/check.py`: S11: tau_g(0.2) closed 0.01813193657 quad 0.01813193657 ; tau_i closed 0.9621262069 quad 0.9621262069 ; (T_g(0)-T_*)/W: g_g coeff -3.3582414 (-ln(s+1)/sqrt2 = -3.3582414) g_i coeff 3.3582414 ; G_g = 3.361208 ; G_i = -3.361208 ; rest example dT_GT = 2.332e-02 K ; relative rho_vs offset = 3.833e-03 ; d0 chi at R=5um = 2.661e-04

### S12. No jump-free interpolation is adopted

No checked claim in the inputs gives a jump-free conductivity interpolation or a heat anti-trapping current. Claims echebarria_2004_5e35-c079 and -c145 say that, without anti-trapping, all conditions can be met only for weak contrast, while here $k_i/k_a=114.5$. My test of the harmonic interpolation removes the jump at rest but leaves $M_g=-M_i\ne0$ for $v_n\ne0$. So the linear $k(\phi)$ is kept, and $\Delta T_W$, $\delta_q$ and $\delta T_{GT}$ are carried as named errors for the bounds step.

$$
\frac1k=\frac{\phi}{k_i}+\frac{1-\phi}{k_a}:\ \int\Big(\frac1k-\frac{\Theta(\eta)}{k_a}-\frac{\Theta(-\eta)}{k_i}\Big)d\eta=0,\ \ M_g=-M_i=\Big(\frac1{k_i}-\frac1{k_a}\Big)\int\phi_0(1-\phi_0)d\eta\ne0
$$

*Uses:* S8, S9. *Operation:* evaluate $M_g$ and $M_i$ of S8 for the harmonic interpolation; review of the claims. *Checked by:* `check_s12` in `scratch/check.py`: S12: harmonic k: rest-state excess int(1/k - step) = -4.2661e-14 ; M_g = -35.046559 ; M_i = 35.046559 ; int phi0(1-phi0)(1/k_i-1/k_a) = -35.046559

### S13. Units

Every term of $R_1$ is a heat flux, the terms of $R_2$ and $R_5$ are temperatures, $\delta_q$ is dimensionless, and both parts of $L_{eff}$ are in J/m$^3$.

$$
[\rho_iL_{sub}v_n]=[k_i\partial_nT_i]=[(\rho_ic_i-C_g)(T_I-T_0)v_n]=\mathrm{W\,m^{-2}},\ [W\partial_nT]=\mathrm K,\ [\delta_q]=1
$$

*Uses:* S5, S9, S10, S11. *Operation:* pint unit evaluation of every term. *Checked by:* `check_s13` in `scratch/check.py`: S13: R1 terms: 4 x kilogram / second ** 3 ; R2/R5 terms: kelvin kelvin ; R4 term: dimensionless ; L_eff: kilogram / meter / second ** 2 (both)

### S14. Collected result

This collects S5, S9, S10 and S11 as residuals $R_1$ to $R_7$. I parsed the result string and compared it with a symbolic build. The only difference is $6\times10^{-11}$ in $R_3$, from rounding $J_k$ to ten digits.

$$
(R_1,\dots,R_7)=0
$$

*Uses:* S5, S9, S10, S11. *Operation:* collect the equations. *Checked by:* `check_result` in `scratch/check.py`: RESULT: len 7 ; diffs: [0, 0, 6.14824e-11, 0, 0, 0, 0]

## Result

$$
R_1=\rho_iL_{sub}v_n-k_i\partial_nT_i+k_a\partial_nT_g-(\rho_ic_i-C_g)(T_I-T_0)v_n=0,\ R_2=\Delta T_W-WJ_k(\partial_nT_i-\partial_nT_g)=0,\ R_3=J_k-\tfrac{1}{\sqrt2}\ln\tfrac{k_i}{k_a}=J_k-3.352092604=0,\ R_4=\delta_q-J_kW\frac{1/k_a-1/k_i}{\ell_i/k_i+\ell_T/k_a}=0,\ R_5=\delta T_{GT}-W(G_g\partial_nT_g+G_i\partial_nT_i)=0,\ R_6=G_g-3.361208=0,\ R_7=G_i+3.361208=0
$$

Graded SymPy form:

```
(rho_i*L_sub*v_n(x, y, z, t) - k_i*dTn_i(x, y, z, t) + k_a*dTn_g(x, y, z, t) - (rho_i*c_i - C_g)*(T_I(x, y, z, t) - T_0)*v_n(x, y, z, t), dT_jump(x, y, z, t) - W*J_k*(dTn_i(x, y, z, t) - dTn_g(x, y, z, t)), J_k - 3.352092604, dq_rel - J_k*W*(1/k_a - 1/k_i)/(ell_i/k_i + ell_T/k_a), dT_GT(x, y, z, t) - W*(G_g*dTn_g(x, y, z, t) + G_i*dTn_i(x, y, z, t)), G_g - 3.361208, G_i + 3.361208)
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Second-order thin-interface terms, $O((W/\ell_T)^2)$ and $O((W\chi)^2)$, in the heat problem | S10 is exact to first order. The next term is about $(3.3W/\ell_T)^2$: 5% at $W/\ell_T=0.07$ and $5\times10^{-5}$ at $W/\ell_T=0.002$. It scales as $W^2$ and belongs to the bounds step. |
| Temperature variation across the interface inside the sensible-heat term $C(\phi)(T-T_0)$ | It adds a stretching excess of order $\chi v_nW\rho_ic_i\Delta T_W$. Relative to $\rho_iL_{sub}v_n$ this is $(c_i\Delta T_W/L_{sub})W\chi\approx10^{-6}$. |
| Inner time derivatives (non-quasi-static inner region) | Relative size $W^2/(\kappa_{th}t)$, with $\kappa_{th}\ge1.3\times10^{-6}$ m$^2$/s and $t\ge1$ s, which is below $10^{-6}$. |
| Temperature dependence of $k_i$, $k_a$ and $L_{sub}$ | parameters.json gives constants; across 1 K the change is below 1% and does not enter the jump at first order. |
| Stefan flow, vapor heat capacity, surface energy in the energy balance | Carried over from S038 and S039 (relative sizes $\le0.6\%$, $\le0.4\%$ of $C_g$, and about $8\times10^{-4}$). |
| Kept on purpose, not dropped: temperature jump $\Delta T_W$, flux error $\delta_q$ and Gibbs-Thomson offset $\delta T_{GT}$ | They are in the result as named errors. $\delta_q\approx3.3W/\ell_T$, which is 2 to 23% at $W=0.7\,\mu$m for $\ell_T$ from 100 down to 10 $\mu$m. $\delta T_{GT}\approx3.36W(\partial_nT_g-\partial_nT_i)$, a relative $\rho_{vs}$ error of about $4\times10^{-3}$ at 1 K per 100 $\mu$m. Both must enter the bounds on $W$. |

## Questions

- {'to': 'foreman', 'text': 'S041 S15 states that the Gibbs-Thomson temperature error is O(W^2), but that assumed a linear temperature profile across the interface. With k_i/k_a = 114.5 the inner temperature has a kink (flat in ice, steep in gas). The offset is then O(W): dT_GT = 3.36 W (dTn_g - dTn_i), so the phase field effectively evaluates rho_vs at the ice-side temperature. At 1 K per 100 um and W = 0.7 um this is a relative rho_vs error of about 4e-3, larger than d0*chi for R = 5 um. It vanishes without a gradient, so the curvature test at uniform T is unaffected, but the temperature-gradient test is not. Should the bounds step treat this as a W/ell_T error, together with the flux error delta_q = 3.3 W/ell_T?'}
- {'to': 'foreman', 'text': "No checked claim supports a jump-free heat interpolation or a heat anti-trapping current, so linear k(phi) is kept, as instructed. A harmonic interpolation (1/k linear in phi) removes the jump only at rest. If the bounds on W from delta_q = 3.3 W/ell_T turn out too strict for requirement 4.10, should a reader step look for the thermal analog? Search terms: 'phase-field unequal thermal conductivity thin-interface', 'Almgren 1999 second-order phase field asymptotics', 'Ohno Matsumoto quantitative phase-field unequal diffusivities'."}

