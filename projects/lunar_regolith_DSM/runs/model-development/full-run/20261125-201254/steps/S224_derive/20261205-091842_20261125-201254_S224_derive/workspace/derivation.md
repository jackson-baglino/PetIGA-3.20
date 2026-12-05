# 20261125-201254_S224_derive

Run `20261205-091842_20261125-201254_S224_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> One operation, from S202 plus the S221 and S223 changes: find the term that holds the 90 deg undercut wedge stationary, and remove it. Evidence (ledger, user decision 2026-12-05): the stalled state is a converged discrete stationary state with no change over about 12 closure times. U_s is about -1.65e-4 at the cap's free surface and -2e-4 in the wedge, while Gibbs-Thomson needs +2.03e-4, which RP_CA_90 reaches. The wedge stays open. So the under-saturated cap does not sublimate: its contact line is pinned where gas lies against the wall. This refutes S223's slow-closure prediction. Suspects, each to be confirmed or ruled out: (a) the ice field carried into the grain, undriven, forms a second ice-gas interface under the wedge that anchors the line; (b) the stiffness floor or mobility in the grain-edge sliver (S223 S17) degenerates; (c) the wetting term with gas against the wall; (d) the vapor storage or flux weights in the band decouple the wedge's vapor from phi. Derive one change. Show: the no-gas contact is the only stable state from 20 to 160 deg (keep S223); a lifted line re-wets under the kinetic law with Gibbs-Thomson; stored water is exactly conserved; the S221 bound holds; the contact angle is recovered; fields stay in bounds; passing tests are undisturbed; the 0.8M unknown cap holds. Declare diagnostics as model outputs. If none works, name the term at fault.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\phi$ | ice phase field (S202 field), 1 in ice, 0 in gas | 1 | 0.5 | introduced |
| $U_s$ | supersaturation rho_v/rho_vs(T_K) - 1 (S202) | 1 | -0.000165 | introduced |
| $d_0$ | capillary length gamma_iv a^3/(k_B T) at the local temperature (S202) | $\mathrm{m}$ | 1.3e-09 | introduced |
| $\chi$ | curvature of the ice surface, positive where ice is convex (brief 3.3) | $\mathrm{m^{-1}}$ | 1.5e+05 | introduced |
| $c_g$ | prefactor of the tilt derivative g' = c_g phi^2 (1-phi)^2 (S202); the S202 calibration with lambda_c = sqrt2 W/(6 d_0) needs c_g = 30 | 1 | 30 | introduced |
| $\lambda_c$ | coupling constant sqrt(2) W/(6 d_0) (S202) | 1 | 27 | introduced |
| $W$ | ice-gas interface width, W = h_m (S202) | $\mathrm{m}$ | 1.5e-07 | introduced |
| $\sigma_m$ | ice-gas interface energy in the units of the phi residual times length, W^2 int phi'^2 dn = sqrt(2) W/6 (S223) | $\mathrm{m}$ | 3.5e-08 | introduced |
| $\delta_a$ | gas-factor floor and regularization 1e-5 (S087), in \|grad P_m\|_reg of F_wet | 1 | 1e-05 | introduced |
| $\cos\theta$ | cosine of the Young contact angle (run condition); 0 in the 90 degree undercut test | 1 | 0 | introduced |
| $w_b$ | phi relaxation weight of S200 S6; 1 where S_g = 1 | 1 | 1 | introduced |
| $\tau_\phi$ | phase-field relaxation time tau_S041/Q_s(s_bar) (S202 function; definition not in my inputs) | $\mathrm{s}$ | 100 | introduced |
| $G_{lim}$ | growth limiter (S202 function; definition not in my inputs) | $\mathrm{s^{-1}}$ | 0.0001 | introduced |
| $I_\tau$ | interface integral of the relaxation term weighted by the profile slope, int w_b tau_phi (d_t phi + G_lim) d_n phi dn, taken along the local normal through the free surface | 1 | -0.0099 | introduced |
| $n$ | distance along the local normal of the ice-gas interface, increasing into the ice | $\mathrm{m}$ | 1.5e-07 | introduced |
| $f'$ | double-well derivative 2 phi (1-phi)(1-2 phi) (S202) | 1 | 0.1 | introduced |
| $g'$ | tilt derivative c_g phi^2 (1-phi)^2 (S202) | 1 | 1 | introduced |
| $F_{wet}$ | wetting term sqrt2 W cos(theta) phi(1-phi) sqrt(\|grad P_m\|^2 + S_g^2 delta_a^2/W^2) (S202) | 1 | 0 | introduced |
| $S_g$ | clamped pore indicator (S202), 1 in the pore | 1 | 1 | introduced |
| $\chi_b$ | core indicator complement min(1, S_g/delta_w) (S223) | 1 | 1 | introduced |
| $\mathbf K_\phi$ | grain-side extension flux W^2 (1-chi_b)[...] (S223) | $\mathrm{m}$ | 0 | introduced |
| $P_m$ | gridded grain geometry (aux input) | 1 | 1 | introduced |
| $\phi_0$ | equilibrium interface profile (1 + tanh(n/(sqrt2 W)))/2 | 1 | 0.5 | introduced |
| $F_p$ | largest grid-pinning force of a flat interface on the p=2, W = h_m mesh, times W/sigma_m (S223 S8) | 1 | 0.000589 | introduced |
| $R_{lim}$ | diagnostic model output: the limiter share of the phi residual, w_b tau_phi G_lim | 1 | 0.01 | introduced |
| $g_w$ | diagnostic model output kept from S223: gas-covered wall density (1-phi)\|grad P_m\| | $\mathrm{m^{-1}}$ | 3e+06 | introduced |
| $T_K$ | temperature in kelvin (S202 field) | $\mathrm{K}$ | 230 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; the temperature range and conditions of the brief (given).
- **A2.** A2: The point where $U_s=-1.65\times10^{-4}$ is measured on the cap's free surface lies in the pore: $S_g=1$, $\nabla P_m=0$, at least a few $W$ from the grain band.
- **A3.** A3: Locally the free surface is a 1D equilibrium profile $\phi_0$ with $W\chi\ll1$, and $U_s$, $d_0$ are uniform across it. Corrections of relative order $W\chi$ and $\lambda_c\|U_s\|$ are dropped.
- **A4.** A4: S202 forms as given in the S200 and S223 answers: $f'=2\phi(1-\phi)(1-2\phi)$, $g'=c_g\phi^2(1-\phi)^2$, $\lambda_c=\sqrt2W/(6d_0)$, $F_{wet}=\sqrt2W\cos\theta\,\phi(1-\phi)\sqrt{\|\nabla P_m\|^2+S_g^2\delta_a^2/W^2}$, $w_b=1$ at $S_g=1$. In the numbers $c_g=30$, which is what RP_CA_90 reaching Gibbs-Thomson at rest implies.
- **A5.** A5: As in the user decision of 2026-12-05: the stalled state is stationary ($\partial_t\phi=0$), with $U_s\approx-1.65\times10^{-4}$ at the cap's free surface and $d_0\chi=2.03\times10^{-4}$ there.

## Derivation

### S1. The phi residual at the cap's free surface

The stall shows at the cap's free surface, which lies in the pore (A2). I write the S223 $\phi$ residual there. With $S_g=1$, the factor $1-\chi_b$ vanishes, so $\mathbf K_\phi=0$, and $w_b=1$. $F_{wet}$ reduces to its $\delta_a$ floor, which is zero at $90^\circ$.

$$
R_\phi=w_b\tau_\phi(\partial_t\phi+G_{lim})+f'(\phi)-\lambda_cg'(\phi)U_s-\sqrt2\,\delta_a\cos\theta\,\phi(1-\phi)-W^2\nabla^2\phi
$$

*Uses:* given, A2, A4. *Operation:* substitution $S_g=1$, $\nabla P_m=0$ into the S223 residual. *Checked by:* `check_s1` in `scratch/check.py`: 1 - chi_b at S_g=1: 0 ; F_wet in pore: sqrt(2)*da*p*(1 - p)*cos(theta) ; at theta=pi/2: 0

### S2. Laplacian across a curved interface

To get the balance of a curved surface, I split $\nabla^2\phi$ into a normal part and a curvature part. With $n$ increasing into the ice, the unit normal has divergence $-\chi$ for convex ice.

$$
\nabla^2\phi=\partial_n^2\phi-\chi\,\partial_n\phi
$$

*Uses:* A3. *Operation:* Laplacian in polar (2D) and spherical (3D) coordinates with $n=R-r$. *Checked by:* `check_s2` in `scratch/check.py`: 2D: lap phi - (phi_nn - chi phi_n) with chi = 1/r: 0 ; 3D (chi = 2/r): 0

### S3. Interface integrals of the profile

The solvability condition needs four integrals over the equilibrium profile $\phi_0$. I use $W\phi_0'=\sqrt2\phi_0(1-\phi_0)$ to change the variable from $n$ to $\phi$.

$$
\int f'\phi_0'dn=0,\quad \int g'\phi_0'dn=\frac{c_g}{30},\quad \int\phi_0(1-\phi_0)\phi_0'dn=\frac16,\quad W^2\int\phi_0'^2dn=\frac{\sqrt2W}{6}=\sigma_m
$$

*Uses:* A3, A4. *Operation:* substitution $d\phi=\phi_0'\,dn$; integration over $(0,1)$. *Checked by:* `check_s3` in `scratch/check.py`: max |W phi0' - sqrt2 phi0(1-phi0)|: 5.6e-17 ; int f' phi' = 0 ; int g' phi' = c_g/30 ; int phi(1-phi) phi' = 1/6 ; W^2 int phi'^2 = sqrt(2)*W/6 ; numeric 0.2357022604 vs sqrt2/6 = 0.2357022604

### S4. Solvability condition of the free surface

I multiply the residual of S1, with S2 inserted, by $\partial_n\phi$ and integrate across the interface. $R_\phi=0$ pointwise, so the integral is zero. The relaxation term stays as the integral $I_\tau$ because $G_{lim}$ and $\tau_\phi$ are opaque S202 functions.

$$
\lambda_c\frac{c_g}{30}U_s=\sigma_m\chi-\frac{\sqrt2}{6}\delta_a\cos\theta+I_\tau,\qquad I_\tau=\int w_b\tau_\phi(\partial_t\phi+G_{lim})\partial_n\phi\,dn
$$

*Uses:* S1, S2, S3. *Operation:* multiply by $\partial_n\phi$, integrate over $n\in(-\infty,\infty)$. *Checked by:* `check_s4` in `scratch/check.py`: solved for U_s from the integrated balance; used in S5

### S5. Gibbs-Thomson form of the balance

I divide by $\sigma_m/d_0$ and use $\lambda_c=\sqrt2W/(6d_0)$, so $\lambda_cd_0/\sigma_m=1$. With $c_g=30$ and $I_\tau=0$, this is Gibbs-Thomson, which RP_CA_90 reaches. A resting surface can depart from Gibbs-Thomson only through $I_\tau$ or the $\delta_a$ floor.

$$
R_{GT}=\frac{c_g}{30}U_s-d_0\chi+\frac{d_0\delta_a\cos\theta}{W}-\frac{d_0}{\sigma_m}I_\tau=0
$$

*Uses:* S4, A4. *Operation:* division by $\sigma_m/d_0$; substitution $\lambda_c=\sqrt2W/(6d_0)$. *Checked by:* `check_s4` in `scratch/check.py`: (c_g/30) U_s - [d0 chi - d0 da cos(th)/W + (d0/sigma_m) I_tau] = 0 ; lambda_c * d0 / sigma_m = 1

### S6. Measured offset against the known terms

I insert the measured values (A5) at $\cos\theta=0$ and $c_g=30$. The $\delta_a$ floor is zero. Grid pinning can hold at most $(d_0/W)F_p=5.1\times10^{-6}$, 72 times too little, so $I_\tau$ must carry the whole offset.

$$
\frac{d_0}{\sigma_m}I_\tau=U_s-d_0\chi=-3.68\times10^{-4},\qquad \frac{d_0}{W}F_p=5.1\times10^{-6}
$$

*Uses:* S5, A5. *Operation:* substitution of the measured values; comparison with the S223 S8 pinning bound. *Checked by:* `check_s5` in `scratch/check.py`: U_s - d0 chi = -3.680e-04 ; d0/W = 8.730e-03 ; pinning bound 5.14e-06 ; ratio 72 ; wall-floor term <= 8.73e-08 (0 at 90 deg)

### S7. Suspects (a) to (d) ruled out; the relaxation term is at fault

Suspects (a) to (c) are absent from the free-surface residual: $\mathbf K_\phi$ and the sliver carry $1-\chi_b=0$, and $F_{wet}\propto\cos\theta=0$ (S1). Suspect (d) acts only through $U_s$, which S6 takes at its measured value. With $\partial_t\phi=0$ (A5), only $w_b\tau_\phi G_{lim}$ remains, with slope-weighted mean $\approx-9.9\times10^{-3}$. A creeping state would instead need $\tau_\phi$ far above its kinetic value.

$$
\overline{w_b\tau_\phi G_{lim}}=\lambda_c(U_s-d_0\chi)\approx-9.9\times10^{-3}
$$

*Uses:* S1, S6, A5. *Operation:* elimination of the terms that vanish at $S_g=1$; division by $\int\partial_n\phi\,dn=1$. *Checked by:* `check_s5` in `scratch/check.py`: required interface-average tau_phi G_lim = lambda_c * mismatch = -9.936e-03 ; elimination logical (zeros in check_s1)

### S8. Diagnostics declared and units

I declare two model outputs computed from the fields: $R_{lim}=w_b\tau_\phi G_{lim}$, and $g_w$ kept from S223. A static ice surface off Gibbs-Thomson shows as nonzero $R_{lim}$ across it. Every term of $R_{GT}$ is dimensionless.

$$
R_{lim}=w_b\tau_\phi G_{lim},\quad g_w=(1-\phi)|\nabla P_m|;\qquad [U_s]=[d_0\chi]=[d_0\delta_a/W]=[d_0I_\tau/\sigma_m]=1
$$

*Uses:* S5, S7. *Operation:* definition; dimensional evaluation of each term. *Checked by:* `check_units` in `scratch/check.py`: units of terms: ['dimensionless', 'dimensionless', 'dimensionless', 'dimensionless']

## Result

$$
R_{GT}=\frac{c_g}{30}U_s-d_0\chi+\frac{d_0\delta_a\cos\theta}{W}-\frac{d_0}{\sigma_m}I_\tau=0,\qquad I_\tau=\int w_b\tau_\phi(\partial_t\phi+G_{lim})\,\partial_n\phi\,dn
$$

Graded SymPy form:

```
c_g*U_s(x, y, z, t)/30 - d_0(x, y, z, t)*chi(x, y, z, t) + d_0(x, y, z, t)*delta_a*cos_theta/W - d_0(x, y, z, t)*I_tau(x, y, z, t)/sigma_m
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Thin-interface corrections to the solvability condition | Relative order $\lambda_c\|U_s\|\approx10^{-2}$ and $W\chi\approx2\times10^{-2}$ of the kept terms. They cannot produce an offset of 180% of $d_0\chi$. |
| Grid (Peierls) pinning on the $p=2$, $W=h_m$ mesh | It holds at most $U_s$ offsets of $5.1\times10^{-6}$, which is $1/72$ of the measured $3.68\times10^{-4}$ (S6). |
| $\delta_a$ floor of $F_{wet}$ in the pore (term kept) | $d_0\delta_a\|\cos\theta\|/W\le8.7\times10^{-8}$; exactly 0 at $90^\circ$. |
| Temperature differences between measurement points | The test is isothermal; latent-heat transients have decayed in a stationary state. |

## Questions

- {'to': 'foreman', 'text': "No change could be derived because the S202 answer is not among my inputs. Its definitions of $G_{lim}$, $\\tau_\\phi=\\tau_{S041}/Q_s(\\bar s)$ and $G_n$ are needed. The solvability condition (S4 to S7) shows that suspects (a) to (d) cannot hold the cap's free surface off Gibbs-Thomson; only the relaxation term $w_b\\tau_\\phi(\\partial_t\\phi+G_{lim})$ can. Please pass S202, so the next step can derive the change and show the listed requirements."}
- {'to': 'foreman', 'text': "To confirm: in the stalled RP_CA_90_undercut state, output $R_{lim}=w_b\\tau_\\phi G_{lim}$ and $\\tau_\\phi$ across the cap's free surface. S7 predicts a slope-weighted mean of $R_{lim}$ near $-10^{-2}$. If it is zero, the stall comes from $\\tau_\\phi$ (a creeping state). Can the main session run this?"}
- {'to': 'foreman', 'text': 'The measured $U_s$ differs between the free surface ($-1.65\\times10^{-4}$) and the wedge ($-2\\times10^{-4}$). That is impossible at a strictly stationary state in a closed isothermal sample with positive-definite conductance (S223 S2). Either the state is creeping, or the test holds vapor at a boundary. Which boundary conditions does the test use?'}

