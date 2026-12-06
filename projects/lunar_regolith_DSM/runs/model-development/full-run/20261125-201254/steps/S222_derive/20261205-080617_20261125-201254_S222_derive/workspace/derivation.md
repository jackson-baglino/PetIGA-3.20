# 20261125-201254_S222_derive

Run `20261205-080617_20261125-201254_S222_derive` · status **blocked** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> One operation, from the S202 model plus the S221 change: find why a gas wedge under an ice cap's edge on a grain is stationary, and remove it. Evidence: locked test RP_CA_90_undercut failed. A 90 deg cap with gas pushed 2.5 um under each edge, open to outside gas, closes the pocket only part of the way and stops. Requirement 4.5 says the no-gas contact must be the exact, stable solution. Tests that start with no gas pass (RP_CA_60/90/120, RP_FILM, RP_CORE, RP_CL). Suspected terms: (a) the interaction between the ice-gas interface and the diffuse grain band, which can hold a thin gas film between two diffuse interfaces as a metastable state (Wang, Spatschek, Karma 2010; S196); (b) a wall-energy or contact-angle term whose form allows a wall film or an extra stationary state (Sibley et al. 2013; S197); (c) water reaching the band under ice only through the small non-physical vapor paths (S221), so nothing can carry water there. Decide which holds the wedge and what evidence settles it. Derive one change that makes the no-gas contact the only stable state from 20 to 160 deg. Show that stored water stays exactly conserved, the S221 leak bound and the contact angle hold, fields stay in bounds, and the passing tests are undisturbed. If the design cannot do this, say so and name the term at fault.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\phi$ | ice phase field of S202 (field phi(x, y, z, t)); 1 in ice, 0 in gas | 1 | 0.5 | introduced |
| $U_s$ | supersaturation rho_v/rho_vs(T_K) - 1 (S202 function); uniform in a stationary state (S1), written U | 1 | 0.0001 | introduced |
| $\lambda_c$ | coupling constant sqrt(2) W/(6 d_0) of S202 | 1 | 27 | introduced |
| $f(\phi)$ | double-well potential phi^2 (1-phi)^2, with f' = f_dw of S202 | 1 | 0.06 | introduced |
| $g(\phi)$ | tilt function 6 phi^5 - 15 phi^4 + 10 phi^3, with g' = g_tl of S202 (c_g = 30); g(0) = 0, g(1) = 1 | 1 | 0.5 | introduced |
| $V(\phi)$ | local potential at uniform U: f(phi) - lambda_c U g(phi) | 1 | 0.06 | introduced |
| $n$ | coordinate normal to a flat grain wall, pointing from the grain into the pore | $\mathrm{m}$ | 1.5e-07 | introduced |
| $S_g(n)$ | clamped pore indicator of S202 across a flat wall: 0 in the grain core, s^2/2 and 1-(2-s)^2/2 in the two band elements (s = n/h_m from the core edge), 1 in the pore | 1 | 0.5 | introduced |
| $P_m'(n)$ | normal derivative of pore_mask across the wall | $\mathrm{m^{-1}}$ | 6.7e+06 | introduced |
| $k(n)$ | normal flux coefficient of the phi equation in 1D: S_g + (1 - S_g)((1 - epsilon_d) r + epsilon_d), r = P_m'^2/(P_m'^2 + delta_a^2/W^2) | 1 | 1 | introduced |
| $F_{wet}$ | wetting term of the S202 phi equation, sqrt(2) W cos(theta) phi (1-phi) sqrt(\|grad P_m\|^2 + S_g^2 delta_a^2/W^2) | 1 | 0.1 | introduced |
| $\bar E(n)$ | first-integral quantity W^2 (k phi')^2/2 - k S_g V of the 1D stationary phi equation | 1 | 0.01 | introduced |
| $\phi_w$ | value of phi at the wall in the sharp-wall (natural boundary condition) analysis | 1 | 0.03 | introduced |
| $\theta$ | Young contact angle (S202 run condition), 20 to 160 degrees | 1 | 1.57 | introduced |
| $W$ | ice-gas interface width of S202, W = h_m = 1.5e-7 m | $\mathrm{m}$ | 1.5e-07 | introduced |
| $h_m$ | mesh spacing of S202; the wall band of the p = 2 pore_mask spline is 2 h_m wide | $\mathrm{m}$ | 1.5e-07 | introduced |
| $W_{max}$ | smallest of the S202 upper bounds on W (1.859e-7 m, S202 resolution bounds) | $\mathrm{m}$ | 1.86e-07 | introduced |
| $\delta_a$ | gas-factor floor and projector regularization of S202, 1e-5 | 1 | 1e-05 | introduced |
| $\epsilon_d$ | isotropic grain-side stiffness ratio of S202, 2.5e-4 | 1 | 0.00025 | introduced |
| $\epsilon_c$ | grain vapor conductance weight (S221: 1e-5) | 1 | 1e-05 | introduced |
| $a_s$ | gas share in the pore water flux of S202, delta_a + (1 - delta_a) g_c | 1 | 1 | introduced |
| $c_n$ | \|grad phi\|^2/N_pr in the S202 flux tensor, in [0, 1) | 1 | 0.9 | introduced |
| $\tau_\phi$ | phase-field relaxation time of S202; the time unit of the 1D runs | $\mathrm{s}$ | 80 | introduced |
| $\rho_v$ | vapor density per unit gas volume (S202 field) | $\mathrm{kg\,m^{-3}}$ | 1.8e-06 | introduced |
| $T_K$ | temperature in kelvin (S202 field) | $\mathrm{K}$ | 200 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; the temperature range and conditions of the brief (given).
- **A2.** A2: The grain wall is flat on the scale of the wedge, and $P_m$ across it is the $p=2$ B-spline of 0/1 controls (S221 S4): $S_g=s^2/2$ and $1-(2-s)^2/2$ on the two band elements, with $s=n/h_m$.
- **A3.** A3: A stationary state has no water or heat flux; the test's boundaries hold no imposed gradient across the wedge.
- **A4.** A4: The 1D runs (S8 to S10) solve the continuous S202 $\phi$ equation at fixed uniform $U$ with explicit time steps on a grid of $W/20$ ($W/40$ for the band-width runs) and weight 1 in place of $w_b\tau_\phi$. This does not change stationary states, which do not depend on that weight. The water and energy equations are not solved in them.
- **A5.** A5: In the stalled test the cap's free surface is convex and at rest, so the uniform $U$ of a true stationary state is $\ge0$ (Gibbs-Thomson, verified by the passing curvature tests).

## Derivation

### S1. A stationary state has uniform supersaturation

In the S202 water flux the conductance tensor over $D_v/T_K$ is $S_g[a_sI+(1-a_s)c_n\mathbf n\mathbf n^T]+\epsilon_c(1-S_g)I$. Its eigenvalues are at least $S_g\delta_a+\epsilon_c(1-S_g)>0$. A stationary state has zero water flux, so $\nabla(\rho_vT_K)=0$ everywhere, through gas, ice and grain. With $k_v>0$ the temperature is uniform too, so $U_s$ is one number $U$ over the whole sample.

$$
\mathbf J_w=0,\ \lambda_{min}\ge S_g\delta_a+\epsilon_c(1-S_g)>0\ \Rightarrow\ \nabla(\rho_vT_K)=0,\ \nabla T_K=0\ \Rightarrow\ U_s\equiv U
$$

*Uses:* given, A1, A3. *Operation:* eigenvalues of $aI+(1-a)c_n\mathbf n\mathbf n^T$; zero flux of a positive-definite conductance. *Checked by:* `check_s3` in `scratch/check.py`: eigenvalues of a I + (1-a) c n n^T: [a, -a*c + a + c] ; floor S_g delta_a + eps_c (1-S_g) at S_g=0,1: 1.00000000000000e-5 1.00000000000000e-5

### S2. The stationary phase-field equation across a flat wall

At uniform $U$, $\partial_t\phi=0$ and $G_{lim}=0$, the S202 $\phi$ equation across a flat wall depends only on $n$. With $\nabla P_m=P_m'\mathbf e_n$, the grain-side flux $\mathbf K_\phi$ and $S_gW^2\phi'$ combine into one coefficient $k(n)$. The local terms are $S_gV'(\phi)$ with $V=f-\lambda_cUg$, because $f_{dw}=f'$ and $g_{tl}=g'$. The weights $w_b$ and $\tau_\phi$ multiply only $\partial_t\phi$, so they do not enter.

$$
W^2\big(k\phi'\big)'=S_gV'(\phi)-F_{wet},\quad k=S_g+(1-S_g)\Big[(1-\epsilon_d)\frac{P_m'^2}{P_m'^2+\delta_a^2/W^2}+\epsilon_d\Big],\quad V=f-\lambda_cUg
$$

*Uses:* S1, given, A2. *Operation:* substitution of $\partial_t\phi=0$, uniform $U$ and 1D gradients into the S202 $\phi$ residual. *Checked by:* `check_s4` in `scratch/check.py`: F1 - W^2 k phi': 0 ; (check_s1) f_dw - df/dphi: 0 ; g_tl - dg/dphi: 0 ; g(0), g(1): 0 1

### S3. At 90 degrees the wall-energy term is identically zero

$F_{wet}$ carries the factor $\cos\theta$. The failing test RP_CA_90_undercut runs at $\theta=90^\circ$, so suspect (b), the wall-energy term, contributes nothing to that test.

$$
F_{wet}\big|_{\theta=\pi/2}=\sqrt2W\cos\tfrac{\pi}{2}\,\phi(1-\phi)\sqrt{|\nabla P_m|^2+S_g^2\delta_a^2/W^2}=0
$$

*Uses:* given. *Operation:* substitution $\theta=\pi/2$. *Checked by:* `check_s2` in `scratch/check.py`: F_wet at theta = pi/2: 0

### S4. First integral of the stationary equation

I multiply the equation of S2 by $k\phi'$ and collect exact derivatives. This gives the diffuse-wall version of the mechanical analog of Wang, Spatschek and Karma (wang_2010_612c-c011, c088). The quantity $\bar E$ changes only through $(kS_g)'$ and the wall term.

$$
\frac{d}{dn}\Big[\frac{W^2(k\phi')^2}{2}-kS_gV(\phi)\Big]=-(kS_g)'\,V(\phi)-k\,F_{wet}\,\phi'
$$

*Uses:* S2. *Operation:* multiply by $k\phi'$; chain rule. *Checked by:* `check_s5` in `scratch/check.py`: dE/dn - [-(kS)'V - k F_wet phi']: 0

### S5. Balance from the grain core to bulk ice

I integrate S4 from the grain core ($S_g=0$, and $\phi'=0$ under the normal extension) to bulk ice far into the pore ($k=S_g=1$, $\phi\to1$, $\phi'\to0$, $V(1)=-\lambda_cU$). Both sides are dimensionless. Along the way $kS_g$ rises monotonically from 0 to 1.

$$
\lambda_cU=-\int(kS_g)'\,V(\phi)\,dn-\int k\,F_{wet}\,\phi'\,dn,\qquad (kS_g)'\ge0,\ \int(kS_g)'\,dn=1
$$

*Uses:* S4, A2. *Operation:* integrate over $n$ from the grain core to bulk ice. *Checked by:* `check_s6` in `scratch/check.py`: min increment of k S_g along n: 0.0 ; k S_g at ends: 0.0 1.0 (check_units: W^2 (k phi')^2/2, k S_g V, lambda_c U_s, k F_wet phi' dn all dimensionless)

### S6. At 90 degrees and U >= 0 the no-gas contact is the only stationary state

For $U\ge0$, $V+\lambda_cU=\phi^2(1-\phi)^2+\lambda_cU(1-g)\ge0$ on $[0,1]$. Its zero is only at $\phi=1$ for $U>0$, and at $\phi\in\{0,1\}$ for $U=0$. With $F_{wet}=0$ (S3), S5 forces $V=-\lambda_cU$ wherever $(kS_g)'>0$, so $\phi$ is 1 across the band, and by ODE uniqueness also in the pore. The other root, $\phi=0$ in the band, gives $\phi\equiv0$, which is not under ice. So no gas film, of any thickness, is stationary at $90^\circ$ when $U\ge0$.

$$
V+\lambda_cU=\phi^2(1-\phi)^2+\lambda_cU(1-\phi)^3(6\phi^2+3\phi+1)\ge0\ \Rightarrow\ \phi\equiv1\ \text{in band and pore}
$$

*Uses:* S3, S5, A5. *Operation:* sign argument on the integral of S5; uniqueness of the ODE initial-value problem at a fixed point. *Checked by:* `check_s7` in `scratch/check.py`: 1 - g factor: -(phi - 1)**3*(6*phi**2 + 3*phi + 1) ; lambda U = 0: min V + lambda U = 0, zeros at phi in [0. 1.] ; lambda U = 1e-4, 2.7e-3, 0.1, 1: min 0, zeros at phi in [1.]

### S7. A held film needs local subsaturation (U < 0)

For $U<0$, $V(\phi_w)=V(1)$ has a root near $\phi_w=0$. That root is a stationary film, whose width grows logarithmically as $U\to0^-$: the analog of Wang's overheated film, which exists only on the side that favors the film phase and is unstable at fixed driving force (wang_2010_612c-c011, c012, c033). So at $90^\circ$ a held gas wedge needs $U_s<0$ in the wedge. By S1 that cannot hold in a true stationary state, so it can last only while water is not delivered there.

$$
\phi_w^2(1-\phi_w)^2-\lambda_cU\big(g(\phi_w)-1\big)=0:\ \ \lambda_cU=-10^{-3}\Rightarrow\phi_w=0.033,\ \text{half-width }2.9W;\ \ \lambda_cU=-10^{-6}\Rightarrow5.3W
$$

*Uses:* S5, S6. *Operation:* root of $V(\phi_w)-V(1)$; quadrature of $W\phi'=\sqrt{2(V-V(\phi_w))}$. *Checked by:* `check_s8` in `scratch/check.py`: lambda U = -0.01: phi_w = 1.119e-01, wall-to-midpoint 2.11 W ; -0.001: 3.269e-02, 2.93 W ; -0.0001: 1.010e-02, 3.73 W ; -1e-06: 1.001e-03, 5.33 W

### S8. Numerical check: films close at 20 to 145 degrees

I relax the 1D S202 $\phi$ equation (S2 with $\tau_\phi=W=1$) on a fine grid ($h=W/20$) from gas films 1 and 3 $W$ thick, at fixed $\lambda_cU=0$. At $20^\circ$, $90^\circ$, $120^\circ$, $140^\circ$, $142^\circ$ and $145^\circ$ every film closes; the gas left is below $10^{-3}W$. This agrees with S6. At $90^\circ$ a 3 $W$ film takes about 150 $\tau_\phi$, because the attraction falls off like $e^{-\sqrt2 d/W}$ (wang_2010_612c-c013).

$$
\theta\in\{20^\circ,90^\circ,120^\circ,140^\circ,145^\circ\},\ \lambda_cU=0:\ \int S_g(1-\phi)\,dn<10^{-3}W\ \text{after }\le300\tau_\phi
$$

*Uses:* S2, A4. *Operation:* explicit gradient-flow relaxation of the 1D stationary residual. *Checked by:* `check_s9` in `scratch/check.py`: theta 20: phi(wall) 0.9997 (1 W and 3 W) ; theta 90: 1 W gas 4.4e-04 W, 3 W phi(wall) 0.70 after 100 tau, gas 4e-04 W after 200 tau (scan.py) ; theta 120, 140: gas 4e-4, 6e-4 W after 400 tau ; theta 142, 145: gas 7e-4, 8e-4 W after 300 tau

### S9. At 148 to 160 degrees the design holds a gas film

The same relaxation at $148^\circ$, $150^\circ$ and $160^\circ$ with $\lambda_cU=0$ does not close the film: it thickens slowly, to 2.5 to 2.9 $W$ of gas after 300 to 400 $\tau_\phi$. At $160^\circ$ with $\lambda_cU=2.7\times10^{-3}$ (a convex cap) the film settles at $1.9W$ with $|\partial_t\phi|\le10^{-6}/\tau_\phi$, a stationary film. The S200 S8 linear stability of the no-gas state still holds, so these angles are bistable. The no-gas contact is therefore not the only stable state over the full 20 to 160 degree range.

$$
\theta=160^\circ,\ \lambda_cU=2.7\times10^{-3}:\ \int S_g(1-\phi)\,dn\to1.90W,\ \ \max|\partial_t\phi|\tau_\phi=1.0\times10^{-6}
$$

*Uses:* S2, S5, A4. *Operation:* explicit gradient-flow relaxation of the 1D stationary residual. *Checked by:* `check_s10` in `scratch/check.py`: theta 150 lambdaU 0: gas 2.70 W at 400 tau (growing) ; theta 150 lambdaU 2.7e-3: closes (8e-4 W) ; theta 160 lambdaU 0: gas 2.89 W at 400 tau (growing) ; theta 160 lambdaU 2.7e-3: gas 1.9009 W, max|phi_t| 1.0e-06 ; theta 148 lambdaU 0: gas 2.46 W after 300 tau ; unit-weight double well at 160: still holds 2.39 W

### S10. The term at fault: the wall energy spread over a band as wide as W

I narrow the wall band of $P_m$ relative to $W$ and keep everything else fixed. At $h_m=W$ films hold at $150^\circ$ and $160^\circ$. At $h_m=W/2$ only $160^\circ$ holds one. At $h_m=W/4$ none holds. Replacing the $S_g$ weight of the double well by 1 still holds the film (S9). So the film comes from $F_{wet}$ acting across a band of width $2h_m$ comparable to $W$, where the ice-gas interface can sit inside the band. It is not caused by the $S_g$ weight of the double well. The no-film property of a wall energy with zero slope at both bulk values (sibley_2013_331a-c007, c024), cited in S200 S7, holds only for a sharp wall.

$$
\int S_g(1-\phi)\,dn\Big|_{200\tau_\phi,\,\lambda_cU=0}:\ h_m=W:\ 2.37W\,(150^\circ),\,2.60W\,(160^\circ);\ h_m=\tfrac W2:\ 0.0014W,\,2.05W;\ h_m=\tfrac W4:\ 0.0016W,\,0.0031W
$$

*Uses:* S9, A4. *Operation:* repeat of S9 with the band width $2h_m$ varied at fixed $W$. *Checked by:* `check_s11` in `scratch/check.py`: h_m = 1.00 W: 150 -> 2.3665 W, 160 -> 2.5988 W ; h_m = 0.50 W: 150 -> 0.0014 W, 160 -> 2.0494 W ; h_m = 0.25 W: 150 -> 0.0016 W, 160 -> 0.0031 W

### S11. The mesh cure does not fit the budget

$W$ cannot grow past $W_{max}=1.859\times10^{-7}$ m (S202 bounds). On the 90 by 48 $\mu$m sample, $h_m=W_{max}/4$ gives $8.0\times10^6$ unknowns, ten times the limit of $8\times10^5$ in requirement 4.10. Even $h_m=W_{max}/2$ gives $2.0\times10^6$. So within the brief's budget, narrowing the band cannot remove the films at 148 to 160 degrees. A change to the form of the wall term would be needed, and I have not derived one.

$$
W_{max}=1.859\times10^{-7}\,\mathrm m,\quad h_m=\tfrac{W_{max}}{4}:\ 4\cdot\frac{90\,\mu\mathrm m\cdot48\,\mu\mathrm m}{h_m^2}=8.0\times10^6>8\times10^5
$$

*Uses:* S10, given. *Operation:* evaluation of the S202 $W$ bounds and of the element count $(90\,\mu\mathrm m/h_m)(48\,\mu\mathrm m/h_m)$ times 4 fields. *Checked by:* `check_s12` in `scratch/check.py`: W upper bounds (m): 5.000e-07, 1.881e-07, 1.859e-07, 2.495e-07 ; W_max = 1.859e-07 ; h_m = W_max/2: unknowns 1.999e+06 ; h_m = W_max/4: unknowns 7.996e+06 vs limit 8e5 ; S202 mesh unknowns 7.680e+05

### S12. What holds the 90-degree wedge, and the evidence that settles it

At $90^\circ$, (b) is absent (S3), and (a) cannot hold a film at $U\ge0$ (S6, S8). A held wedge therefore needs $U_s<0$ in the wedge (S7). That is a transient that lasts only while water does not reach the wedge: suspect (c), or a sealed pocket, or a discrete effect of the $p=2$, $h_m=W$ mesh that the continuous analysis does not see. The test record settles it: the sign of $U_s$ in the stalled wedge, whether its gas still connects to the outside gas, and the water flux into it. I cannot choose the one change without that record.

$$
\theta=90^\circ:\ \text{held wedge}\ \Rightarrow\ U_s|_{wedge}<0\ \Rightarrow\ \mathbf J_w\ \text{into the wedge limited (c) or discrete pinning}
$$

*Uses:* S3, S6, S7, S8. *Operation:* elimination among suspects (a), (b), (c) using S3, S6 and S7. *Checked by:* none (Elimination step: it combines S3, S6 and S7; the record of RP_CA_90_undercut (U_s in the wedge, gas connectivity) is not among my inputs, so the last implication cannot be tested here.)

## Result

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Discretization of S202 ($p=2$ splines, $h_m=W$) in the 1D film runs | My runs resolve the continuous equations ($W/20$). The real mesh has one element per $W$, which can pin under-resolved interfaces when the drive is small ($\lambda_cU\sim3\times10^{-3}$). Its size is not estimated here; this is one of the open alternatives in S12. |
| Two-dimensional wedge geometry (tip curvature, inclined underside) | S6 is exact only for flat film regions. At the wedge tip the ice is concave, with curvature about $-1/d$, which adds drive toward closure at $90^\circ$, so it cannot hold the wedge either. Not computed. |
| Coupling to water and energy in the 1D runs | Left out on purpose, to isolate (a) and (b). With water coupled, a closing film lowers the local $U$ (S7), which is exactly mechanism (c). Its strength depends on the test geometry, which is not in my inputs. |
| Growth limiter $G_{lim}$ | It is zero unless $\rho_v<\epsilon_v\rho_{vs}$ ($U<-0.999$) and multiplies $\max(\partial_t\phi,0)$, so it does not change stationary states. |
| Temperature differences of up to 1 K | In a stationary state $\nabla T_K=0$ (S1). During transients, $\rho_{vs}$ varies about 10% per K at $-80\,^\circ$C, which shifts $U$ locally but does not change the sign arguments of S6 and S7. |

## Questions

- {'to': 'foreman', 'text': "To settle what holds the 90 degree wedge (S12), I need from the RP_CA_90_undercut record, at the stalled state: (1) the sign and size of $U_s$ inside the wedge gas and at the cap's free surface; (2) whether the wedge gas ($\\phi<1/2$) still connects to the outside gas, or whether the mouth has sealed; (3) the water flux into the wedge region; (4) the simulated time in units of $\\tau_\\phi$. If $U_s<0$ in the wedge, the water supply is at fault (c). If $U_s\\ge0$ there, the continuous equations cannot hold it (S6), and the cause is the $h_m=W$ discretization. Can these be pulled from the test record, or the test rerun with these outputs?"}
- {'to': 'user', 'text': 'I found a second defect, independent of the failing 90 degree test. For contact angles of about 148 to 160 degrees the model holds a thin gas film (about 2 interface widths) between ice and grain as a stable state, next to the no-gas contact (S9). The cause is the wetting term acting across a wall band about as wide as the ice interface (S10). It goes away only with a mesh 4 times finer than the interface width, which costs about 8 million unknowns against the limit of 0.8 million (S11). The passing tests at 150 degrees start with no gas, so they do not see it. How should this be handled?', 'options': ['Limit requirement 4.5 (no gas at a contact) to 20 to 145 degrees', 'Authorize a redesign of the wetting term (for example, imposed at the pore-side edge of the wall band), derived in a separate step', 'Allow a finer mesh near grains for runs above 145 degrees, beyond the affordability limit', 'Other (please describe)']}
- {'to': 'foreman', 'text': 'S200 S7 states that the wetting term, whose wall energy has zero slope at both bulk values, excludes a wall film (sibley_2013_331a-c007, c011). S10 shows that this holds only for a sharp wall: with the S202 band ($2h_m=2W$) films are stationary at 148 to 160 degrees. The record of S200 S7 should be corrected.'}
- {'to': 'foreman', 'text': 'The work order says inputs/ holds the chosen approach (a *choice.json). No such file was in inputs/, so I worked from the S202 model file and the S200, S202 and S221 answers. Please confirm that nothing in the choice file bears on the grain or wall treatment.'}

