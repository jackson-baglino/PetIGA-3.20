# 20261125-201254_S047_derive

Run `20261126-043029_20261125-201254_S047_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Seventh derivation step: requirement 4.5 with wetting, and a short check of 4.3 and 4.8. Start from the S043 equations with the wetting term of S046 (coefficients from S041 and S042). (a) Show that a gas gap between growing ice and a grain closes over the full range of 20 to 160 degrees. Check 160 degrees explicitly, where the closing drive is weakest (recorded answer S045.Q3). (b) Bound the depth of the gas foot under ice, of order xi_g\|cot theta\| per S045.Q3, and state the error that remains, with its scaling in W and xi_g. (c) Show that the ice phase field does not enter grains. (d) State briefly, with a light check, that exact conservation of water mass and energy (4.3) and the bounds of 4.8 still hold with the wetting term. Leave the full bounds, value rules and mesh rules for W and xi_g to the next step, but list each condition this step adds for them. Cite only claims whose quote checks passed, and say which parts are your own. Keep every check function self-contained and fast: numbers substituted at a few sample points (theta = 20, 90, 160 degrees), small identities, or fixed-sample quadrature. No open-ended simplify, solve, integrate or series. Each step must name its own check function. Confirm that answer.json fits the derive_v3 schema. Use no reserved SymPy names as bare symbols (Lambda, lambda, beta, gamma, zeta, pi, E, I, N, S, O, Q).  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\phi$ | ice phase field phi(x,y,z,t), 1 in ice, 0 in gas (S039, S043, S046) | 1 | 0.5 | introduced |
| $\psi$ | smoothed pore indicator psi(x,y,z,t) of S043 R_psi; flat wall: 1/2 e^{y/xi_g} in the grain (y<0), 1 - 1/2 e^{-y/xi_g} in the pore | 1 | 1 | introduced |
| $T$ | temperature field (S043) | $\mathrm{K}$ | 200 | introduced |
| $W$ | ice-gas interface width (numerical length, S031/S039) | $\mathrm{m}$ | 7e-07 | introduced |
| $\xi_g$ | smoothing length of the grain surface in psi (numerical length, S043) | $\mathrm{m}$ | 5e-07 | introduced |
| $\delta_w$ | storage-weight regularization of S043, w = delta_w + (1 - delta_w) psi | 1 | 1e-06 | introduced |
| $w$ | storage weight delta_w + (1 - delta_w) psi (S043) | 1 | 1 | introduced |
| $\theta$ | prescribed Young contact angle through the ice, run condition 20 to 160 degrees (parameters.json) | 1 | 1.57 | introduced |
| $\cos\theta$ | cosine of the prescribed contact angle (run condition, one symbol) | 1 | 0 | introduced |
| $\sin\theta$ | sine of the prescribed contact angle (run condition, one symbol; positive for 20 to 160 degrees) | 1 | 1 | introduced |
| $\rho_i$ | ice density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $\gamma_{iv}$ | ice-vapor surface energy (parameters.json) | $\mathrm{J\,m^{-2}}$ | 0.109 | introduced |
| $\beta_{sub}(T)$ | Hertz-Knudsen coefficient sqrt(2 pi m_w/(k_B T))/alpha_c (parameters.json interface_relations) | $\mathrm{s\,m^{-1}}$ | 0.84 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density over flat ice, S038 (claim murphy_2005_322a-c001) | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $d_0(T)$ | capillary length gamma_iv m_w/(rho_i k_B T) (parameters.json) | $\mathrm{m}$ | 1.3e-09 | introduced |
| $\tau_\phi(T)$ | phase-field relaxation time, S041 R2 / S043 R_6 | $\mathrm{s}$ | 2e+04 | introduced |
| $a_k$ | thin-interface kinetic constant 0.5539003 (S041 R4) | 1 | 0.554 | introduced |
| $D_v(T)$ | diffusivity of water vapor in air, S038 (Massman 1998 claims) | $\mathrm{m^{2}\,s^{-1}}$ | 1.2e-05 | introduced |
| $\beta_{eff}$ | effective phase-field kinetic coefficient beta_sub + a_k (1 - rho_vs/rho_i) W/D_v implied by tau_phi of S041 | $\mathrm{s\,m^{-1}}$ | 0.87 | introduced |
| $U_s$ | gas-side supersaturation rho_v/rho_vs - 1 next to the ice surface that faces the grain | 1 | 0.001 | introduced |
| $\chi$ | curvature of the ice surface, positive where the ice is convex | $\mathrm{m^{-1}}$ | 1e+05 | introduced |
| $\bar p$ | kernel-averaged wall gradient of ln psi across the ice interface (S046 S6); about 1/(xi_g(2e^{d/xi_g}-1)) at distance d from the wall for W << xi_g, 1/xi_g inside the grain tail | $\mathrm{m^{-1}}$ | 2e+06 | introduced |
| $c$ | wall-normal component n . n_w of the ice-surface normal (S046); c = -1 on a surface that faces the grain across a gap | 1 | -1 | introduced |
| $v_{gap}$ | normal velocity of the ice surface that faces the grain across a gas gap, positive for growth (toward the grain) | $\mathrm{m\,s^{-1}}$ | 1e-12 | introduced |
| $\psi_s$ | value of psi at the ice surface that faces the grain | 1 | 0.5 | introduced |
| $w_s$ | value of w at that surface, delta_w + (1 - delta_w) psi_s | 1 | 0.5 | introduced |
| $\chi_{ph}^{w}$ | phantom curvature left after the wetting term, p_bar (c - cos theta) (S046) | $\mathrm{m^{-1}}$ | -1e+05 | introduced |
| $f$ | double-well potential phi^2 (1 - phi)^2 of S039 | 1 | 0.06 | introduced |
| $f_w(\phi)$ | dimensionless wall energy -sqrt(2) W cos(theta)(phi^2/2 - phi^3/3) of S046 | $\mathrm{m}$ | 5e-08 | introduced |
| $\mathcal{F}$ | total interfacial free energy of S046 S2 (functional of phi) | $\mathrm{J}$ | 1e-12 | introduced |
| $H$ | energy density scale 3 sqrt(2) gamma_iv/W of S046 S1 | $\mathrm{J\,m^{-3}}$ | 6.6e+05 | introduced |
| $\sigma$ | surface energy of the dimensionless functional, sqrt(2) W/6 | $\mathrm{m}$ | 1.65e-07 | introduced |
| $\Phi(s)$ | 1D equilibrium profile 1/(1+exp(sqrt(2) s)) of S039/S046, 1 in ice | 1 | 0.5 | introduced |
| $E_1(y)$ | first-integral quantity psi (W^2 phi_y^2/2 - f) of a stationary 1D state | 1 | 0.01 | introduced |
| $B$ | dissipation bracket (W phi_y + sqrt(2) cos(theta) phi(1-phi))^2/2 + sin^2(theta) f, >= 0 | 1 | 0.01 | introduced |
| $h$ | position of the ice surface above the nominal wall psi = 1/2 (gap thickness when h > 0) | $\mathrm{m}$ | 1e-06 | introduced |
| $\psi_h$ | psi at the ice-surface position h, psi(h) | 1 | 0.9 | introduced |
| $E_{gap}$ | interfacial energy per unit wall area of a flat ice slab whose surface faces the grain at height h (sharp-ice limit), relative to bare gas on the wall | $\mathrm{J\,m^{-2}}$ | 0.1 | introduced |
| $\ell_{foot}$ | foot length: 2/xi_g times the gas volume per unit contact-line length that lies in the grain tail (y<0) under the ice-covered wall, i.e. the wall length of a fully gas-filled tail with the same gas | $\mathrm{m}$ | 1.4e-06 | introduced |
| $V_{foot}$ | gas volume per unit contact-line length in the grain tail under the ice-covered wall, xi_g ell_foot/2 | $\mathrm{m^{2}}$ | 3.5e-13 | introduced |
| $g(X)$ | gas volume per unit wall area in the grain tail at distance X from the contact line, under the ice | $\mathrm{m}$ | 1e-07 | introduced |
| $X$ | distance along the wall from the contact line into the ice-covered side | $\mathrm{m}$ | 1e-06 | introduced |
| $k_b$ | inverse decay length sqrt(2)\|cos(theta)\|/W of the ice profile along the wall normal | $\mathrm{m^{-1}}$ | 2.7e+06 | introduced |
| $I(k_b)$ | integral int_0^inf e^{-Y/xi_g} ln(1+e^{-k_b Y}) dY, between 0 and min(xi_g ln2, pi^2/(12 k_b)) | $\mathrm{m}$ | 3e-07 | introduced |
| $Y$ | depth below the nominal wall, -y | $\mathrm{m}$ | 1e-07 | introduced |
| $m_{ig}$ | ice volume per unit wall area inside a grain region of thickness b_g, int w phi dy over the grain | $\mathrm{m}$ | 2.5e-07 | introduced |
| $b_g$ | thickness of the grain (or of the grain side considered) along the wall normal | $\mathrm{m}$ | 5e-06 | introduced |
| $y_f$ | freezing depth xi_g ln(2 delta_w) below which psi < delta_w and phi no longer changes (S043 S12) | $\mathrm{m}$ | -6.6e-06 | introduced |
| $t_c$ | time for the wall drive alone (U = 0) to move a surface at the wall by one xi_g | $\mathrm{s}$ | 2e+05 | introduced |
| $\ell_c$ | smallest ice-grain contact length the simulation must represent (contact patch, bridge foot) | $\mathrm{m}$ | 5e-06 | introduced |
| $\epsilon_c$ | allowed relative error of an ice-grain contact length | 1 | 0.1 | introduced |
| $\mathcal{M}$ | total water mass in the domain (S043 S8) | $\mathrm{kg}$ | 1e-10 | introduced |
| $\mathcal{E}$ | total energy in the domain relative to ice at T_0 (S043 S8) | $\mathrm{J}$ | 1e-07 | introduced |
| $\mathbf{J}$ | water flux of S043 (physical flux psi J) | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $\mathbf{F}_E$ | energy flux of S043, -k grad T + L_sub psi J | $\mathrm{W\,m^{-2}}$ | 1 | introduced |
| $\boldsymbol{\nu}$ | outward unit normal of the domain boundary | 1 | 1 | introduced |
| $m$ | water mass per unit pore volume rho_i phi + (1-phi) rho_v (S043) | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $e$ | energy per unit volume of S043 | $\mathrm{J\,m^{-3}}$ | 1e+03 | introduced |
| $f_i$ | ice volume fraction w phi (S043 output contract) | 1 | 0.4 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from $-80$ to $0\,^\circ$C with differences of order 1 K; $\theta$ from $20^\circ$ to $160^\circ$, $\alpha_c\in[10^{-4},1]$ (task.json, parameters.json).
- **A2.** A2: The S043 equations with the S046 wetting term $-\sqrt2W\cos\theta\,\phi(1-\phi)\|\nabla\psi\|$ in $R_2$, the S041 coefficients $\lambda_c$, $\tau_\phi$, $a_k$ and the S042 conductivity are given.
- **A3.** A3: Locally flat wall with the S043 Helmholtz profile $\psi(y)$, $\psi_y>0$; for S2 to S4 also a flat ice surface parallel to the wall, with bulk ice far into the pore ($\phi\to1$, $\phi_y\to0$).
- **A4.** A4: Vapor supply at the gap: the gap is open to the pore gas at its edges, so $U$ near the gap is set by the pore (held at $U=0$ in S6, as in S043 S11).
- **A5.** A5: Thin-interface regime of S041/S046 ($W\chi\ll1$) for S5; flat ice surface and flat wall near the contact line for S7 and S8 (the exact S046 S5 solution).
- **A6.** A6: $\delta_w\ll1$ ($10^{-6}$ to $10^{-5}$); $\phi$ is frozen where $\psi\lesssim\delta_w$ (S043 S12).

## Derivation

### S1. Gradient-flow form of the wetted equation

With $U=0$ and $G_{lim}=0$, the wetted residual $R_2^w$ of S046 is the variational derivative of the S046 functional $\mathcal F$, relaxed with the weight $w\tau_\phi$. So $\mathcal F$ never increases. Every later energy argument rests on this. The wetting term $\propto\phi(1-\phi)$ vanishes at $\phi=0$ and $\phi=1$.

$$
w\tau_\phi\,\partial_t\phi=-\frac{1}{H}\frac{\delta\mathcal F}{\delta\phi}\ \Rightarrow\ \frac{d\mathcal F}{dt}=-H\int_\Omega w\tau_\phi(\partial_t\phi)^2\,dV\le0
$$

*Uses:* given, A2. *Operation:* Euler-Lagrange derivative of the 1D integrand $\psi(\tfrac{W^2}{2}\phi_y^2+f)+\psi_yf_w(\phi)$, compared with $R_2^w-w\tau_\phi\phi_t$. *Checked by:* `check_s1` in `scratch/check.py`: S1: dF/dphi - (R_2^w - w tau phi_t) at U=0 = 0 ; wetting term at phi=0, phi=1: [0, 0]

### S2. First integral of a stationary flat state

Take a flat wall ($\psi=\psi(y)$, $\psi_y>0$) and a flat ice surface parallel to it, so $\phi=\phi(y)$. Multiply the stationary 1D equation by $\phi_y$ and complete the square. Because $\cos^2\theta+\sin^2\theta=1$, the source of $E_1=\psi(\tfrac{W^2}{2}\phi_y^2-f)$ is a negative-definite form times $\psi_y$. This identity and the proof built on it (S3) are my own.

$$
\frac{d}{dy}\Big[\psi\Big(\frac{W^2}{2}\phi_y^2-f\Big)\Big]=-\psi_y\Big[\tfrac12\big(W\phi_y+\sqrt2\cos\theta\,\phi(1-\phi)\big)^2+\sin^2\theta\,f\Big]
$$

*Uses:* S1, A3. *Operation:* multiply $R_2^w=0$ (1D, $U=0$) by $\phi_y$, use the chain rule, complete the square. *Checked by:* `check_s2` in `scratch/check.py`: S2: dE1/dy - (-psi'[(Wq + c sqrt(2f))^2/2 + sin^2 f]) = 0

### S3. No stationary gas gap at any angle

Integrate S2 over the line. $E_1\to0$ deep in the grain ($\psi\to0$) and in bulk ice ($\phi\to1$, $\phi_y\to0$), so $\int\psi_yB\,dy=0$ with $B\ge0$ and $\psi_y>0$ everywhere. Then $\sin^2\theta f\equiv0$, so $\phi\equiv1$. No flat gas film of any thickness, and no partial contact, is stationary for any $\theta\in(0^\circ,180^\circ)$, including $160^\circ$, and for any $W$ and $\xi_g$. Gap profiles at $20^\circ$, $90^\circ$ and $160^\circ$ give $\int\psi_yB>0$; $160^\circ$ gives the smallest value.

$$
0=E_1(\infty)-E_1(-\infty)=-\int_{-\infty}^{\infty}\psi_y\,B\,dy,\quad B\ge0,\ \psi_y>0\ \Rightarrow\ \sin^2\theta\,f(\phi)\equiv0\ \Rightarrow\ \phi\equiv1
$$

*Uses:* S2, A3. *Operation:* integrate S2 over $(-\infty,\infty)$ and use the end values of $E_1$. *Checked by:* `check_s3` in `scratch/check.py`: S3: min int psi' B dy over W/xi in (0.2,1.4), h/xi in (-2,0,2): theta=20: 6.268e-03 ; theta=90: 3.231e-03 ; theta=160: 1.949e-04 ; E1 at the ends ~ 0.0e+00

### S4. Gap energy decreases as the gap closes

S3 says a gap cannot stay; this step gives the direction. In the sharp-ice limit, the S046 functional of a slab whose surface sits at height $h$ is $\sigma\psi(h)$ for the ice surface plus $f_w(1)(1-\psi(h))$ for the wetted wall. Its slope $\gamma_{iv}(1+\cos\theta)\psi'(h)$ is positive for every $\theta<180^\circ$, and the total drop is the Young spreading coefficient $\gamma_{rv}+\gamma_{iv}-\gamma_{ri}=\gamma_{iv}(1+\cos\theta)$ (claims zhang_2016_4685-c004, junseokkim_2012_2527-c001). At $160^\circ$ this is $0.0603\gamma_{iv}$: the weakest drive, but still positive. Quadrature with the diffuse profile at $W/\xi_g=0.2$ and $1.4$ gives $dE/dh>0$ at every sampled $h$.

$$
E_{gap}(h)=\gamma_{iv}\big[\psi_h(1+\cos\theta)-\cos\theta\big],\qquad\frac{dE_{gap}}{dh}=\gamma_{iv}(1+\cos\theta)\,\psi'(h)>0
$$

*Uses:* S1, given, A3. *Operation:* evaluate $\mathcal F$ per unit area on $\phi=\Phi((h-y)/W)$ and take $W/\xi_g\to0$. *Checked by:* `check_s4` in `scratch/check.py`: S4: E/sigma - [psi(h)(1+cos)-cos] at W/xi=0.05: max 8.3e-04 (20), 6.9e-04 (90), 6.5e-04 (160) ; min dE/dh/(sigma(1+cos)) > 0: 1.43e-03 (W/xi=0.2), 2.76e-03 (W/xi=1.4) at all three angles ; E(+inf)-E(-inf) per sigma = 1.9397, 1.0, 0.0603

### S5. Speed of the surface that faces the grain

Combine the S046 interface balance (curvature $\chi+\bar p(c-\cos\theta)$) with the S043 S10 kinetics (factor $w/\psi$). Across a gap, $\mathbf n$ points toward the grain, so $c=-1$ and $\chi_{ph}^w=-\bar p(1+\cos\theta)\le0$. The wall term therefore adds a growth drive $d_0\bar p(1+\cos\theta)\ge0$ and never opposes closing. Growing ice ($U_s>d_0\chi$) closes the gap at its growth speed, helped by this term. At $U_s=0$ the wall term alone moves the surface: at $193$ K, $\xi_g=0.5\,\mu$m and $160^\circ$ it is slow, $\xi_g/v$ from $1.9\times10^5$ s ($\alpha_c=1$) to $4\times10^7$ s ($\alpha_c=10^{-3}$).

$$
\rho_i\beta_{sub}\frac{w_s}{\psi_s}v_{gap}=\rho_{vs}\big[U_s-d_0\chi+d_0\bar p\,(1+\cos\theta)\big]
$$

*Uses:* given, S4, A5. *Operation:* substitute $c=-1$ into S046 S6 and add the S043 S10 kinetic term. *Checked by:* `check_s5` in `scratch/check.py`: S5: chi_ph^w = -3.88e6, -2.00e6, -1.21e5 1/m at 20, 90, 160 (all <0); d0 p(1+cos) = 5.16e-3, 2.66e-3, 1.61e-4; at 160: alpha_c=1e-3 v_wall=1.24e-14 m/s, xi/v=4.02e7 s; alpha_c=1 v_wall=2.57e-12 m/s, xi/v=1.94e5 s

### S6. Dynamic check: a 2 xi_g gap closes at 20, 90 and 160 degrees

S3 to S5 are static or asymptotic, so I relax the full 1D wetted equation with $U=0$ (vapor held at saturation, as in S043 S11). The setup is grain, a gas gap of $2\xi_g$, then ice. The gas in the pore side ($\psi\ge1/2$) drops to rounding level at all three angles and both widths. The ice front then moves on into the grain tail, as S9 allows.

$$
\int_{y>0}w(1-\phi)\,dy:\ 1.6\text{--}1.8\,\xi_g\ \longrightarrow\ <3\times10^{-16}\,\xi_g\quad(\theta=20^\circ,90^\circ,160^\circ;\ W/\xi_g=0.5,1.4)
$$

*Uses:* S1, S3, S5, A4. *Operation:* implicit (BDF) time integration of $w\phi_t=\partial_y(\psi W^2\phi_y)-\psi f'+\sqrt2W\cos\theta\,\phi(1-\phi)\psi_y$ on $y/\xi_g\in[-8,10]$. *Checked by:* `check_s6` in `scratch/check.py`: S6: W/xi=0.5: pore gas 1.584 -> 1.46e-16 (20), 1.32e-16 (90), 2.00e-16 (160) xi; front y/xi 2.0 -> -7.60, -3.80, -7.85 ; W/xi=1.4: pore gas 1.766 -> 2.1e-17, 2.1e-16, 1.6e-17 xi; front -> -8.00, -7.95, -7.60

### S7. Gas foot under the ice at a contact line

Near a contact line on a flat wall, the equilibrium is the tilted profile $\phi=\Phi((x\sin\theta+y\cos\theta)/W)$, exact for any $\psi(y)$ (S046 S5). The ice covers the wall at $x<0$. For $\theta>90^\circ$ its surface continues into the grain tail at depth $X|\tan\theta|$, leaving gas below it. I integrate the gas $w(1-\phi)$ over the grain tail under the ice. Integrating in closed form over $x$ leaves a single integral; the formula is mine.

$$
\ell_{foot}=\frac{2V_{foot}}{\xi_g}=\xi_g\max(0,-\cot\theta)+\frac{W}{\sqrt2\,\xi_g\sin\theta}I(k_b),\quad I=\int_0^\infty e^{-Y/\xi_g}\ln(1+e^{-k_bY})dY,\quad g(X)\simeq\frac{\xi_g}{2}e^{-X|\tan\theta|/\xi_g}
$$

*Uses:* given, A3, A5. *Operation:* integrate $\tfrac12e^{y/\xi_g}(1-\Phi)$ over $x<0$, $y<0$, with $\int_{-\infty}^{a}(1-\Phi)=\ln(1+e^{\sqrt2a})/\sqrt2$. *Checked by:* `check_s7` in `scratch/check.py`: S7: ell_foot/xi quad vs formula: 20 deg 0.04395/0.04389 (W/xi=0.2), 1.14490/1.14479 (1.4); 90 deg 0.09809/0.09803, 0.68621/0.68618; 160 deg 2.79134/2.79137, 3.89229/3.89227 ; theta=160 g(X)/(xi/2) at X/xi=1, 2.75, 5: 0.695, 0.368, 0.162

### S8. Bound on the foot and the remaining error

Since $\ln(1+e^{-k_bY})\le\ln2$, $I\le\xi_g\ln2$, which gives an upper bound valid for all $W$, $\xi_g$ and $\theta$. Equality holds at $90^\circ$. At $160^\circ$ the bound is $2.75\xi_g+1.43W$ (2.38 $\mu$m at $W=0.7$, $\xi_g=0.5\,\mu$m; the actual value is 1.95 $\mu$m). Remaining error: a gas volume $V_{foot}\approx\tfrac12\xi_g^2|\cot\theta|$ per unit contact-line length, all below the nominal wall ($\psi<1/2$). It is $O(\xi_g^2)$ in volume and $O(\xi_g)$ in contact length, plus a $W$ part that is $\pi^2W^2/(24\xi_g\sin\theta|\cos\theta|)$ for $W\ll\xi_g|\cos\theta|$ and at most $0.49W/\sin\theta$.

$$
\ell_{foot}\le\frac{\xi_g|\cos\theta|+\frac{\ln2}{\sqrt2}W}{\sin\theta},\qquad \ell_{foot}=\xi_g\max(0,-\cot\theta)+\frac{\pi^2W^2}{24\,\xi_g\sin\theta|\cos\theta|}+O\Big(\frac{W^4}{\xi_g^3}\Big)
$$

*Uses:* S7. *Operation:* bound $I\le\xi_g\ln2$, and $I\approx\pi^2/(12k_b)$ for $k_b\xi_g\gg1$. *Checked by:* `check_s8` in `scratch/check.py`: S8: theta=160: bound 2.7475 xi + 1.4330 W; ell - bound = -6.9e-2, -2.4e-1, -8.6e-1, -1.1 at W/xi=0.05, 0.2, 1.4, 3.0; asym 2.7507 vs 2.7505 (0.05), 2.7987 vs 2.7914 (0.2), poor at 1.4 and 3.0 ; theta=20: ell - bound < -2.8 ; theta=90: ell - bound = +2e-9 to +1.2e-7 (equality; the excess is quadrature error)

### S9. Ice stays out of grains

$\phi\in[0,1]$ is kept with the wetting term (S10), so $f_i=w\phi\le w$. Ice per unit wall area inside a grain is then at most $\int_{grain}w\,dy\le\xi_g/2+\delta_wb_g$. That is exactly the pore volume the smoothing moves into the grain, $\int_{y<0}\psi=\int_{y>0}(1-\psi)=\xi_g/2$. So ice never takes up grain volume beyond the smeared pore volume, and that volume vanishes as $\xi_g\to0$. Below $y_f=\xi_g\ln(2\delta_w)$, $\phi$ is frozen (S043 S12). This holds for every $\theta$, including the ice foot below gas at $\theta<90^\circ$ (volume $\tfrac12\xi_g^2\cot\theta$ per unit line, from S7 with ice and gas swapped).

$$
m_{ig}=\int_{-b_g}^{0}w\phi\,dy\le\int_{-b_g}^{0}w\,dy\le\frac{\xi_g}{2}+\delta_wb_g,\qquad y_f=\xi_g\ln(2\delta_w)
$$

*Uses:* S10, given, A6. *Operation:* bound $\int w\phi\,dy$ by $\int w\,dy$ over the grain. *Checked by:* `check_s9` in `scratch/check.py`: S9: int_grain w dy / xi = 0.4999868 <= 0.50001 (dw=1e-6, b=10 xi); 0.5000395 <= 0.50004 (1e-6, 40); 0.5000723 <= 0.5001 (1e-5, 10); 0.500395 <= 0.5004 (1e-5, 40) ; pore deficit 0.5 = grain-side 0.5 ; y_f/xi = -13.12, -10.82

### S10. Conservation (4.3) and bounds (4.8) unchanged

Light check. The wetting term appears only in $R_2$; the water and energy residuals of S043 contain no $\cos\theta$. They remain divergence laws for any evolution of $\phi$, so S043 S8 still gives exact conservation. The new term is $\propto\phi(1-\phi)$ and vanishes where $\phi$ first touches 0 or 1, so the first-touch arguments of S043 S9 for $\phi\in[0,1]$ hold unchanged. $\rho_v\ge0$ is untouched because $R_3$ did not change. The fractions $f_i$, $f_g$, $f_r$ stay in $[0,1]$.

$$
\frac{d\mathcal M}{dt}=-\oint_{\partial\Omega}\psi\mathbf J\cdot\boldsymbol\nu\,dA=0,\quad\frac{d\mathcal E}{dt}=-\oint_{\partial\Omega}\mathbf F_E\cdot\boldsymbol\nu\,dA=0,\quad R_2^w-R_2=-\sqrt2W\cos\theta\,\phi(1-\phi)|\nabla\psi|\overset{\phi\in\{0,1\}}{=}0
$$

*Uses:* S1, given. *Operation:* compare the S046 and S043 residual strings; evaluate the difference at $\phi\in\{0,1\}$; divergence theorem. *Checked by:* `check_s10` in `scratch/check.py`: S10: cos_theta appears in S043 residuals: all False ; S046 R_2^w - S043 R_2 = sqrt(2) W cos_theta |grad psi| (phi^2 - phi) ; at phi=0, 1: [0, 0] ; closed-box sum of d/dt(w m) dx = -1.3e-15

### S11. Units

Every term of the speed relation is in kg m$^{-3}$. $E_{gap}$ is in J m$^{-2}$, and $\ell_{foot}$ and $m_{ig}$ are lengths. $E_1$ and $B$ are dimensionless.

$$
[\rho_i\beta_{sub}v]=[\rho_{vs}U]=[\rho_{vs}d_0\chi]=[\rho_{vs}d_0\bar p]=\mathrm{kg\,m^{-3}},\ [E_{gap}]=\mathrm{J\,m^{-2}},\ [\ell_{foot}]=[m_{ig}]=\mathrm m
$$

*Uses:* S2, S4, S5, S8, S9. *Operation:* pint unit evaluation of every term. *Checked by:* `check_s11` in `scratch/check.py`: S11: velocity relation: all 'kilogram / meter ** 3' ; E_gap terms: joule / meter ** 2 ; ell_foot terms: meter meter ; ice in grain: meter meter ; E1 dimensionless

### S12. Collected result

This collects the gap-surface speed (S5), the first integral behind the no-film proof (S2/S3), the gap energy (S4), the foot bound (S8) and the ice-in-grain bound (S9). The last two are upper bounds (residual $\le0$). The check parses the tuple and confirms that it uses no reserved names.

$$
\big(R_v,\ R_{E_1},\ R_E,\ R_{foot},\ R_{ig}\big)=(0,0,0,\le0,\le0)
$$

*Uses:* S2, S4, S5, S8, S9. *Operation:* collect the equations. *Checked by:* `check_result` in `scratch/check.py`: RESULT: len 5 ; functions [T, beta_sub, d_0, phi, psi, rho_vs] ; reserved used [] ; foot bound at 160 deg, W=0.7, xi=0.5 um: 2.3769 um

## Result

$$
\Big(\ \rho_i\beta_{sub}\tfrac{w_s}{\psi_s}v_{gap}-\rho_{vs}\big[U_s-d_0\chi+d_0\bar p(1+\cos\theta)\big],\ \ \partial_y\big[\psi(\tfrac{W^2}{2}\phi_y^2-f)\big]+\psi_y\big[\tfrac12(W\phi_y+\sqrt2\cos\theta\,\phi(1-\phi))^2+\sin^2\theta\,f\big],\ \ E_{gap}-\gamma_{iv}\big[\psi_h(1+\cos\theta)-\cos\theta\big],\ \ \ell_{foot}-\frac{\xi_g|\cos\theta|+\frac{\ln2}{\sqrt2}W}{\sin\theta},\ \ m_{ig}-\frac{\xi_g}{2}-\delta_wb_g\ \Big)=(0,\,0,\,0,\,\le0,\,\le0)
$$

Graded SymPy form:

```
(rho_i*beta_sub(T(x, y, z, t))*(delta_w + (1 - delta_w)*psi_s)*v_gap/psi_s - rho_vs(T(x, y, z, t))*(U_s - d_0(T(x, y, z, t))*chi + d_0(T(x, y, z, t))*p_bar*(1 + cos_theta)), Derivative(psi(x, y, z, t)*(W**2*Derivative(phi(x, y, z, t), y)**2/2 - phi(x, y, z, t)**2*(1 - phi(x, y, z, t))**2), y) + Derivative(psi(x, y, z, t), y)*((W*Derivative(phi(x, y, z, t), y) + 2**(1/2)*cos_theta*phi(x, y, z, t)*(1 - phi(x, y, z, t)))**2/2 + sin_theta**2*phi(x, y, z, t)**2*(1 - phi(x, y, z, t))**2), E_gap - gamma_iv*(psi_h*(1 + cos_theta) - cos_theta), ell_foot - (xi_g*(cos_theta**2)**(1/2) + 0.4901291*W)/sin_theta, m_ig - xi_g/2 - delta_w*b_g)
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Sealed gaps (no lateral vapor supply) | Not neglected in the model, only outside this derivation. A gas pocket fully enclosed by ice and grain cannot fill: the water balance $R_3$ allows only $\Delta\phi\sim\rho_v/\rho_i\approx10^{-9}$ from local vapor, and $\sigma_v$ then stops growth. This is physical (trapped gas), but S6 does not cover it. |
| Motion of the ice front inside the grain tail with limited vapor supply | In S6 vapor is held at saturation, so the front moves down to the domain end at $-8\xi_g$. In the full model, once ice covers the wall the front below it gets vapor only through the tail gas. Either way $m_{ig}\le\xi_g/2+\delta_wb_g$ (S9), so the bound holds; only the depth depends on this. |
| Grain-surface curvature $\kappa_g$ in S3, S4 and S7 | All three use a flat wall. Corrections are of relative order $\xi_g\kappa_g$ (S043 S13: surface shift $\xi_g^2\kappa_g/2$), about 5% at $\xi_g=0.5\,\mu$m and a $10\,\mu$m grain radius. |
| Curvature of the ice surface in the foot (S7) | The foot uses the flat tilted solution. A cap of curvature $\chi$ bends over the foot length, giving a relative change $O(\chi\ell_{foot})$, about 0.3 for a $5\,\mu$m cap at $160^\circ$. The bound is therefore an estimate for small caps. |
| $\delta_w$ part of the gas below the frozen depth | Excluded from $V_{foot}$. Gas content there is at most $\delta_w$ per unit volume, a storage regularization rather than a phase (S043 S12, S046 $K_{pin}$). |
| Higher orders in $W/\xi_g$ of the asymptotic foot formula | $O(W^4/\xi_g^3)$. The asymptotic form is within 0.3% at $W/\xi_g=0.2$, but it overestimates by 35% at $1.4$. There use the exact $I(k_b)$ or the bound, which holds for all $W$. |

## Questions

- {'to': 'foreman', 'text': "S045's answer, including S045.Q3, is not in my inputs. I used the work order's wording: a foot of order $\\xi_g\|\\cot\\theta\|$, with $160^\\circ$ as the weakest closing case. I defined the foot depth as $\\ell_{foot}=2V_{foot}/\\xi_g$, the wall length of a fully gas-filled grain tail holding the same gas, measured under the ice-covered wall. Please confirm that this matches S045.Q3."}
- {'to': 'foreman', 'text': 'Conditions this step adds for the bounds step on W and xi_g: (K1, foot) $\\ell_{foot}\\le(\\xi_g\|\\cos\\theta\|+0.49W)/\\sin\\theta\\le\\epsilon_c\\ell_c$, which at $160^\\circ$ is $2.75\\xi_g+1.43W\\le\\epsilon_c\\ell_c$, with $\\ell_c$ the smallest ice-grain contact length to represent. (K2, closing time at $U\\approx0$) $t_c\\approx\\rho_i\\beta_{eff}\\xi_g^2/(\\rho_{vs}d_0(1+\\cos\\theta))$ must be short compared with the test time. It scales as $\\xi_g^2$, is 16.6 times longer at $160^\\circ$ than at $90^\\circ$, and at 193 K with $\\xi_g=0.5\\,\\mu$m it runs from $1.9\\times10^5$ s ($\\alpha_c=1$) to $4\\times10^7$ s ($\\alpha_c=10^{-3}$). Growing ice ($U>d_0\\chi$) does not depend on it. (K3, ice in grains) at most $\\xi_g/2+\\delta_wb_g$ per unit wall area, the S043 smear; there is no new condition beyond $\\xi_g/2\\ll$ pore size. (K4, mesh) no new rule: the ice surface crosses the wall layer over $\\xi_g\|\\cot\\theta\|\\ge\\xi_g$ along the wall, so resolving $\\xi_g$ (S043) and $W$ (S039) suffices. This is my argument, not checked numerically on a mesh. No condition on the sign of the closing drive is needed: it holds for every $W$, $\\xi_g$ and $\\theta<180^\\circ$ (S3, S5).'}
- {'to': 'foreman', 'text': "Which parts are mine and which are cited: The first integral and the proof that no flat gas film is stationary (S2, S3), the sharp-limit gap energy (S4), the combined gap speed (S5), the foot formula and its bounds (S7, S8), and the ice-in-grain bound (S9) are my own. From checked claims (all quote checks ok): the wall free energy as a surface integral (junseokkim_2012_2527-c003, -c004), the diffuse contact-angle term in the Allen-Cahn form (yu_chen_thornton_2012-c021, -c022, -c083), Young's law (zhang_2016_4685-c004, junseokkim_2012_2527-c001), and the no-flux smoothed-boundary form (yu_chen_thornton_2012-c013)."}
- {'to': 'foreman', 'text': 'I do not have the derive_v3 schema file. The answer was returned through the structured-output tool, which validates it against its schema. If derive_v3 differs from that schema, please check it separately.'}

