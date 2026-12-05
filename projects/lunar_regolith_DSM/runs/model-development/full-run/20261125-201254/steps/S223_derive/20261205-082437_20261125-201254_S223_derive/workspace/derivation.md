# 20261125-201254_S223_derive

Run `20261205-082437_20261125-201254_S223_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Retry of S222, now with S222.Q1-Q4 answered (ledger); no test data is available. Work from S202 plus the S221 change. RP_CA_90_undercut fails: a 90 deg cap starts with gas 2.5 um under each edge, open to outside gas; the wedge closes partway, then stops. By derivation alone, for each candidate say whether it predicts that stationary open wedge: (a) short-range interaction between the ice-gas interface and the grain band (S196); (b) the wall term over a band about as wide as the interface (S222 S10, which also found a stable film at 148-160 deg); (c) too little water reaching the band under ice (S221 paths). Derive one change to the wall treatment that removes every cause not ruled out, the 148-160 deg film included, within the 0.8M unknown cap (no finer mesh). Weigh the band-to-interface width ratio, the wall term's form, and a third-phase suppression term (S195-S197). Show: no-gas contact is exact and the only stable state from 20 to 160 deg; stored water is exactly conserved; the S221 leak bound holds at the coarsest declared mesh; the contact angle is recovered; fields stay in bounds; passing tests are undisturbed. Declare any diagnostic as a derived model output. If no design within the cap works, say so and name the term at fault.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\phi$ | ice phase field (S202 field), 1 in ice, 0 in gas | 1 | 0.5 | introduced |
| $w_b$ | phi relaxation weight of S200 S6 (unchanged) | 1 | 1 | introduced |
| $\tau_\phi$ | phase-field relaxation time (S202 function, unchanged) | $\mathrm{s}$ | 100 | introduced |
| $G_{lim}$ | growth limiter (S202 function, unchanged) | $\mathrm{s^{-1}}$ | 0 | introduced |
| $S_g$ | clamped pore indicator Min(Max(pore_mask,0),1); equals pore_mask for the p=2 spline of {0,1} controls | 1 | 1 | introduced |
| $P_m$ | gridded grain geometry (aux input), 1 in pore, 0 in grain | 1 | 1 | introduced |
| $f'$ | double-well derivative 2 phi (1-phi)(1-2 phi) (S202) | 1 | 0.1 | introduced |
| $f(\phi)$ | double well phi^2 (1-phi)^2, f' its derivative | 1 | 0.06 | introduced |
| $H(\phi)$ | cubic wall function phi^2/2 - phi^3/3, H' = phi(1-phi); sqrt(2) H' = sqrt(2 f) on [0,1] | 1 | 0.1 | introduced |
| $g'$ | tilt derivative c_g phi^2 (1-phi)^2 (S202) | 1 | 1 | introduced |
| $\lambda_c$ | coupling constant sqrt(2) W/(6 d_0) (S202) | 1 | 27 | introduced |
| $U_s$ | supersaturation rho_v/rho_vs - 1 (S202) | 1 | 0.001 | introduced |
| $F_{wet}$ | wetting term sqrt(2) W cos(theta) phi(1-phi) \|grad P_m\|_reg (S202, unchanged) | 1 | 0.1 | introduced |
| $W$ | ice-gas interface width, the resolution length, W = h_m (S202) | $\mathrm{m}$ | 1.5e-07 | introduced |
| $K_{\phi,x}$ | x component of the grain-side extension flux, now weighted by (1 - chi_b) | $\mathrm{m}$ | 1e-07 | introduced |
| $K_{\phi,y}$ | y component of the grain-side extension flux | $\mathrm{m}$ | 1e-07 | introduced |
| $K_{\phi,z}$ | z component of the grain-side extension flux | $\mathrm{m}$ | 1e-07 | introduced |
| $\mathbf K_\phi$ | grain-side extension flux vector (components Kphi_x, Kphi_y, Kphi_z) | $\mathrm{m}$ | 1e-07 | introduced |
| $\hat{\mathbf K}$ | symmetric tensor with K_phi = K_hat grad phi: W^2 (1-chi_b)[(1-eps_d) grad P_m grad P_m^T/N_g + eps_d I] | $\mathrm{m^{2}}$ | 2e-14 | introduced |
| $\chi_b$ | core indicator complement: Min(1, S_g/delta_w); 1 in the band and pore (S_g >= delta_w), 0 in the grain core; written without Min as (1 + S_g/delta_w - sqrt((1 - S_g/delta_w)^2))/2 | 1 | 1 | introduced |
| $\delta_w$ | existing S202 floor 1e-6 (S087), here also the threshold of chi_b | 1 | 1e-06 | introduced |
| $\epsilon_d$ | isotropic grain-side stiffness ratio 2.5e-4 (S174, unchanged) | 1 | 0.00025 | introduced |
| $P_n$ | normal projection coefficient (grad P_m . grad phi)/N_g (S202) | 1 | 1 | introduced |
| $N_g$ | \|grad P_m\|^2 + delta_a^2/W^2 (S202) | $\mathrm{m^{-2}}$ | 4.4e+13 | introduced |
| $g_w$ | derived model output (diagnostic): gas-covered wall density (1 - phi)\|grad P_m\|; its volume integral is the grain-wall area (length in 2D) covered by gas, 0 for every no-gas contact | $\mathrm{m^{-1}}$ | 3e+06 | introduced |
| $\theta$ | Young contact angle (run condition), 20 to 160 degrees | 1 | 1.57 | introduced |
| $n$ | distance along the wall normal from the edge of the grain core (where S_g first leaves 0) into the pore; the band is 0 < n < 2 h_m | $\mathrm{m}$ | 1.5e-07 | introduced |
| $h_m$ | mesh spacing 1.5e-7 m (S202), equal to W | $\mathrm{m}$ | 1.5e-07 | introduced |
| $a(n)$ | normal stiffness of the phi equation divided by W^2: S_g + (1 - S_g) k_nn in S202 (= 1), S_g + (1 - chi_b) after the change | 1 | 1 | introduced |
| $w_f(n)$ | weight of the double well in the band (S_g in S202 and in the change; 1 in the rejected third-phase design) | 1 | 1 | introduced |
| $\rho_w(n)$ | wall measure \|grad P_m\| = dS_g/dn across a flat wall; integrates to 1 over the band | $\mathrm{m^{-1}}$ | 6.7e+06 | introduced |
| $E$ | free-energy functional of the phi equation (units of the phi residual times volume) | $\mathrm{m^{3}}$ | 1e-20 | introduced |
| $E_b$ | 1D band energy per unit wall area, int [W^2 a phi'^2/2 + w_f f - sqrt(2) W cos(theta) rho_w H] dn | $\mathrm{m}$ | 3.5e-08 | introduced |
| $E_{wet}$ | band energy of the wet state phi = 1: -sigma_m cos(theta) | $\mathrm{m}$ | 0 | introduced |
| $\sigma_m$ | ice-gas interface energy in the units of E_b, sqrt(2) W/6; physical gamma_iv = (gamma_iv/sigma_m) sigma_m | $\mathrm{m}$ | 3.5e-08 | introduced |
| $V(e)$ | film energy: minimum of E_b - E_wet with phi = 1/2 at n = e (gas film of thickness e between wall and ice) | $\mathrm{m}$ | 2e-09 | introduced |
| $e$ | gas film thickness: position of phi = 1/2 measured from the grain-core edge | $\mathrm{m}$ | 3e-07 | introduced |
| $r(n)$ | slope ratio W phi'/sqrt(2 f(phi)); +1 on an ice-ward tanh profile, -1 on a gas-ward one | 1 | 0.5 | introduced |
| $\phi_0$ | isolated tanh profile (1 + tanh(n/(sqrt(2) W)))/2 | 1 | 0.5 | introduced |
| $w(n)$ | weight of the tanh-path energy, a + w_f + 2 cos(theta) S_g | 1 | 1 | introduced |
| $\kappa$ | local curvature of the ice-gas interface driving a wedge | $\mathrm{m^{-1}}$ | 1e+06 | introduced |
| $F_p$ | largest grid-pinning force of a flat interface on the p=2 mesh with W = h_m, times W/sigma_m | 1 | 0.00059 | introduced |
| $\mu_{min}$ | lowest decay rate of a perturbation of the wet or dry wall state | $\mathrm{s^{-1}}$ | 0.02 | introduced |
| $\rho_v$ | vapor density per gas volume (S202 field) | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $D_v$ | vapor diffusivity in air (S202 function) | $\mathrm{m^{2}\,s^{-1}}$ | 1.2e-05 | introduced |
| $\mathbf M$ | water conductance tensor divided by D_v (S221 S11), smallest eigenvalue at least delta_a S_g + eps_c (1 - S_g) | 1 | 1 | introduced |
| $\delta_a$ | gas-factor floor 1e-5 (S087) | 1 | 1e-05 | introduced |
| $\epsilon_c$ | grain vapor conductance weight, 1e-5 (S221) | 1 | 1e-05 | introduced |
| $r_b$ | grain leak ratio of S221 | 1 | 0.0002 | introduced |
| $r_{max}$ | allowed leak ratio 1e-3 (S221 work order) | 1 | 0.001 | introduced |
| $l_g$ | grain thickness on the S_g = 1/2 level set, n_c h (S221) | $\mathrm{m}$ | 5e-06 | introduced |
| $L_c$ | leak test column length 100 um (S221) | $\mathrm{m}$ | 0.0001 | introduced |
| $h$ | mesh spacing of a given mesh (h_m or coarser) | $\mathrm{m}$ | 1.5e-07 | introduced |
| $I_g$ | grain-side band resistance integral of S221 S6 | 1 | 700 | introduced |
| $I_p$ | pore-side band resistance integral of S221 S6 | 1 | 1.25 | introduced |
| $\gamma_{ri}-\gamma_{rv}$ | model wall-tension difference (wet minus dry wall), in the units of E_b | $\mathrm{m}$ | 0 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; the temperature range and conditions of the brief (given).
- **A2.** A2: The lifted-contact-line test (RP_CA_90_undercut) and the film analysis are isothermal, and the sample boundaries are closed or held at a uniform vapor density.
- **A3.** A3: Near a flat, mesh-aligned grain wall, a gas wedge whose thickness varies slowly along the wall is analyzed locally as a 1D film along the wall normal. The S202 $p=2$ band is $2h_m$ wide with $h_m=W$, $U_s=0$ in the statics, and the S202 values $\delta_w=10^{-6}$, $\delta_a=10^{-5}$, $\epsilon_d=2.5\times10^{-4}$.
- **A4.** A4: As in S202 L4, pore_mask is the $p=2$ B-spline of control values in $\{0,1\}$, so $S_g=P_m$ and $\|\nabla P_m\|=dS_g/dn$ across a flat wall.
- **A5.** A5: Only the prefactor of $\mathbf K_\phi$ changes. Every other S202 term, with the S221 value $\epsilon_c=\delta_a$, stays as it is.
- **A6.** A6: In the analytic steps (S5, S9, S11 to S13), the $\delta_a$ regularizations in $N_g$ and in $\|\nabla P_m\|_{reg}$ of $F_{wet}$ are set to zero. They are kept in the model and in the Galerkin checks (S14, S15).

## Derivation

### S1. The phi equation is a gradient flow of one energy

To ask whether a gas wedge or film can be stationary, I need the energy whose critical points are the steady states of the $\phi$ equation. In 1D along the wall normal, the Euler-Lagrange operator of $E$ equals the S202 steady residual term by term. The normal part of $\hat{\mathbf K}$ is $W^2(1-S_g)$ up to $O(\delta_a^2)$, so in S202 the total normal stiffness is $a=S_g+(1-S_g)=1$.

$$
R_\phi\big|_{\partial_t\phi=0}=\frac{\delta E}{\delta\phi},\quad E=\int\Big[\tfrac12\nabla\phi\cdot(S_gW^2\mathbf I+\hat{\mathbf K})\nabla\phi+S_gf-S_g\lambda_cU_sg-\sqrt2W\cos\theta\,|\nabla P_m|H\Big]dV
$$

*Uses:* given. *Operation:* first variation of $E$; comparison with $F_0-\nabla\cdot F_1$ of S202 at $\partial_t\phi=0$. *Checked by:* `check_s1` in `scratch/check.py`: EL(E) - R_phi(steady) = 0 ; normal K factor - 1 = delta_a**2*(epsilon_d - 1)/(Pp**2*W**2 + delta_a**2) ; at Pp*W = 1, da = 1e-5: -1.0e-10

### S2. Any steady state has uniform vapor

At a steady state $\partial_tq_c=\partial_t\phi=\partial_t\rho_v=0$, so the water equation becomes $\nabla\cdot(D_v\mathbf M\nabla\rho_v)=0$ (isothermal, A2). I multiply by $\rho_v$ and integrate by parts over a closed sample (a held uniform vapor density gives the same result). $\mathbf M$ is positive definite, with floor $\delta_aS_g+\epsilon_c(1-S_g)>0$ (S221 S11), so $\nabla\rho_v=0$.

$$
0=\int\rho_v\nabla\cdot(D_v\mathbf M\nabla\rho_v)\,dV=-\int D_v\nabla\rho_v\cdot\mathbf M\nabla\rho_v\,dV\ \Rightarrow\ \nabla\rho_v=0
$$

*Uses:* given, A2. *Operation:* multiply by $\rho_v$, integrate over the sample, integration by parts. *Checked by:* `check_s2` in `scratch/check.py`: rho*J' - [(rho J)' - rho' J] = 0 ; -rho' J = M(x)*Derivative(rho(x), x)**2 ; closed 1D conductance operator: null space dim = 1 , null vector spread (max-min)/mean = 1.6e-13

### S3. Candidate (c) cannot hold a stationary wedge

From S2, $U_s$ is uniform at any steady state, so a stationary wedge must be a critical point of $E$ (S1) with uniform $U_s$. Water delivery to the band (the S221 paths) then enters nothing: it sets only how fast the wedge closes, never where it stops. So (c) can slow the closure but does not predict a stationary open wedge.

$$
\partial_t\phi=0,\ \nabla\rho_v=0\ \Rightarrow\ \frac{\delta E}{\delta\phi}=0\ \text{with uniform }U_s;\quad \mathbf J_w\equiv0
$$

*Uses:* S1, S2. *Operation:* substitution of $\nabla\rho_v=0$ into the steady $\phi$ equation. *Checked by:* none (Logical consequence of S1 and S2 (both checked); no new algebra.)

### S4. Local film problem along the wall normal

Along a flat wall, a wedge whose thickness varies slowly is locally a gas film of thickness $e$ under ice (A3). $V(e)$ is its energy above the wet wall; a static film needs $V'(e)=0$ up to the small curvature term. So (a) and (b) can hold a wedge only if $V$ has a non-monotone stretch (a barrier or a local minimum). Here $\rho_w=dS_g/dn$ (A4).

$$
E_b=\int_0^\infty\Big[\tfrac12W^2a\,\phi'^2+w_ff-\sqrt2W\cos\theta\,\rho_wH\Big]dn,\quad V(e)=\min_{\phi(e)=1/2}E_b-E_{wet},\quad E_{wet}=-\sigma_m\cos\theta
$$

*Uses:* S1, A3, A4. *Operation:* restriction of $E$ to profiles $\phi(n)$; definition of $V(e)$. *Checked by:* `check_s1` in `scratch/check.py`: normal K factor = 1 - O(delta_a^2) (-1.0e-10), so a = 1 in S202; w_f = S_g in S202

### S5. (a) alone holds no film: the sharp-wall Cahn condition

For a sharp wall, the cubic wall energy gives the condition $W\phi'(0)=-\cos\theta\sqrt{2f(\phi_s)}$. A film needs the bulk profile $W\phi'=\pm\sqrt{2f}$. The two agree only for $\cos\theta=\mp1$ or $\phi_s\in\{0,1\}$. So at a sharp wall the short-range interaction is purely attractive, as for a single double-well field (wang_2010_612c-c011, c012, c013), and it closes films. Candidate (a) is ruled out as a holding cause.

$$
-\cos\theta\sqrt{2f(\phi_s)}=\pm\sqrt{2f(\phi_s)}\ \Rightarrow\ \cos\theta=\mp1\ \text{or}\ \phi_s\in\{0,1\}
$$

*Uses:* S4. *Operation:* intersection of the wall condition with the bulk first integral. *Checked by:* `check_s4` in `scratch/check.py`: H'(phi)*sqrt(2) - sqrt(2 f): 0 ; interior surface states need theta in [[pi], [0, 2*pi]] (i.e. cos theta = -1 or +1)

### S6. (b) is the cause of the large-angle film

For the S202 band ($a=1$, $w_f=S_g$, band $2h_m=2W$) I compute $V(e)$ with fine finite differences. It is monotone at 90 and 120 degrees (the $\approx2\times10^{-5}W$ offset at $e=6W$ is domain truncation, since $dV/de>0$ everywhere). A barrier appears from 140 degrees: $1.9\times10^{-4}W$, $2.9\times10^{-3}W$ and $7.8\times10^{-3}W$ at 140, 150 and 160 degrees, against $\sigma_m=0.236W$. A thick gas film is therefore held at 148 to 160 degrees, which matches S222 S10. The barrier vanishes as the band narrows, so it comes from the band width (b), not from (a).

$$
\max_e V-V(\infty)=\{1.9\times10^{-4},2.9\times10^{-3},7.8\times10^{-3}\}W\ (140^\circ,150^\circ,160^\circ),\quad \to0\ \text{as}\ h_m/W\to0
$$

*Uses:* S4, S5, A3. *Operation:* constrained minimization of $E_b$ (L-BFGS-B, 500 cells on 10W), sweep of $\theta$ and of the band scale. *Checked by:* `check_s5` in `scratch/check.py`: 90: min dV/de +2.6e-05; 120: +1.2e-05; 140: barrier 1.86e-04 at e=2.8W; 150: 2.85e-03 at 1.8W; 160: 7.83e-03 at 1.4W ; barrier at 160 deg vs h/W: 1.000: 7.83e-03; 0.806: 5.46e-03; 0.500: 2.00e-03; 0.250: 1.04e-04; 0.100: 2.01e-05

### S7. Width ratio cannot fix it within the cap

The band is $2h$, and the cap fixes $h=h_m$. $W$ may grow only to its S202 upper bound $1.8595\times10^{-7}$ m, which is $W/h_m=1.24$. At that ratio the 160 degree barrier is still $5.5\times10^{-3}W$. So the band-to-interface ratio is not a usable control without a finer mesh.

$$
W\le\min(\ldots)=1.8595\times10^{-7}\,\mathrm m\Rightarrow h_m/W\ge0.806:\ \max V-V(\infty)=5.46\times10^{-3}W\ (160^\circ)
$$

*Uses:* S6. *Operation:* evaluation of the S202 W bounds; substitution $h_m/W=0.806$. *Checked by:* `check_s17` in `scratch/check.py`: W upper bound (S202 resolution) = 1.8595e-07 m ; check_s5: h/W=0.806: 5.46e-03

### S8. At 90 degrees no candidate predicts a stationary wedge

At 90 degrees $F_{wet}\propto\cos\theta=0$, so the wall term (b) is absent, and $V'(e)>0$ (S6): the film is attracted and closes. The grid pins a flat interface on the $p=2$, $W=h_m$ mesh only when $W\kappa<5.9\times10^{-4}$ (radius above $255\,\mu$m), far above wedge curvatures. With (c) excluded by S3, none of (a), (b), (c) predicts a stationary open wedge at 90 degrees. The fast closure of the part with $e\lesssim3W$ is the attractive short-range force; the rest closes only by Gibbs-Thomson transport, which is slow.

$$
F_{wet}|_{\theta=\pi/2}=0,\quad \frac{dV}{de}>0,\quad \text{grid pinning only if }W\kappa<F_p=5.9\times10^{-4}
$$

*Uses:* S3, S5, S6. *Operation:* substitution $\theta=\pi/2$; discrete energy of a translated interface (Peierls amplitude). *Checked by:* `check_s6` in `scratch/check.py`: p=2, W=h: Peierls amplitude/sigma = 1.93e-04 ; max pinning force W/sigma = 5.89e-04 ; pinned only if W*kappa < 5.9e-04, i.e. radius > 1697 W = 255 um ; F_wet factor cos(theta) at 90 deg: 0

### S9. Tanh-path energy names the term at fault

I insert a translated tanh profile into $E_b$. Equipartition and an exchange of the order of integration give $V$ as a convolution of a weight $w$ with $f(\phi_0)$. $V$ is monotone for every angle when $w'\ge0$. In S202, $w'=S_g'(1+2\cos\theta)<0$ for $\theta>120^\circ$: the normal stiffness $a=1$, which the grain-side extension $\hat{\mathbf K}$ supplies inside the band, makes an interface in the band cost too much against the wall measure. A third-phase suppression term ($w_f=1$ in the band, the Folch-Plapp/Boyer-Lapuerta idea, wang_2010_612c-c021) gives $w'=2\cos\theta S_g'<0$ for all $\theta>90^\circ$ and is rejected (barrier $2.0\times10^{-2}W$ at 120 degrees). With $a=S_g$, $w'=2(1+\cos\theta)S_g'\ge0$.

$$
V_{tanh}(e)=\int\big[a+w_f+2\cos\theta\,S_g\big]f\big(\phi_0(n-e)\big)\,dn,\quad w'=\begin{cases}S_g'(1+2\cos\theta)&\text{S202}\\2\cos\theta\,S_g'&w_f=1\\2(1+\cos\theta)S_g'&a=S_g\end{cases}
$$

*Uses:* S4, S6. *Operation:* substitution $\tfrac12W^2\phi_0'^2=f$; Fubini $\int\rho_w\int_n^\infty=\int S_g$. *Checked by:* `check_s7` in `scratch/check.py`: direct = formula to 5 digits for S202, SBM, w_f=1 at 60, 130, 160 deg (e.g. S202 160: [0.08849 0.04358 0.01574] both); signs of w' at cos=-0.94: S202 -1, SBM +1, w_f=1 -1 ; check_s13: rejected w_f = 1 (continuous, 120 deg): barrier 1.96e-02

### S10. The change: grain-side extension only in the grain core

I keep the wall term in its form ($F_{wet}$, cubic $H$ with zero slope at both phases, sibley_2013_331a-c007) and change only the weight of the grain-side extension flux, from $1-S_g$ to $1-\chi_b$. In the band and pore ($S_g\ge\delta_w$), $\mathbf K_\phi=0$, so the band is a pure smoothed-boundary operator with $a=S_g$. In the grain core ($S_g=0$), $\mathbf K_\phi$ is the S202 extension, so $\phi$ there is still defined and quasi-static (shahmardi_2021_6c1a-c007). The two differ only in a sliver $n<\sqrt{2\delta_w}h_m=1.4\times10^{-3}h_m$.

$$
\mathbf K_\phi=W^2(1-\chi_b)\big[(1-\epsilon_d)\nabla P_m\,P_n+\epsilon_d\nabla\phi\big],\qquad \chi_b=\min(1,S_g/\delta_w)
$$

*Uses:* S9, given. *Operation:* definition (replacement of the prefactor of $\mathbf K_\phi$). *Checked by:* `check_s19` in `scratch/check.py`: K prefactor at S_g = 1: new 0, S202 0 ; in core S_g = 0: new 1, S202 1 ; difference S_g - chi_b nonzero only for 0 < S_g < 1

### S11. Band equation in the slope ratio r

With $a=S_g$, $w_f=S_g$, $\rho_w=S_g'$, I write $W\phi'=r\sqrt{2f}$ and divide the steady band equation by $S_g\sqrt{2f}$. On a film's ice side, $r=1$ in the pore; at $r=\pm1$ the band term has a fixed sign wherever $S_g'>0$.

$$
Wr'=\sqrt2(1-r^2)(1-2\phi)-\frac{WS_g'}{S_g}(r+\cos\theta),\quad Wr'|_{r=1}=-\frac{WS_g'}{S_g}(1+\cos\theta),\ Wr'|_{r=-1}=\frac{WS_g'}{S_g}(1-\cos\theta)
$$

*Uses:* S10, S4. *Operation:* substitution $W\phi'=r\sqrt{2f(\phi)}$ into $(S_gW^2\phi')'=S_gf'-\sqrt2W\cos\theta\,S_g'\phi(1-\phi)$. *Checked by:* `check_s9` in `scratch/check.py`: r' - [(1-r^2) sqrt2 (1-2 phi) - (S'/S)(r + cos th)] = 0 ; r' at r = 1: -(cos(theta) + 1)*S'/S ; at r = -1: (1 - cos(theta))*S'/S

### S12. No stationary film for any band width

At the band entry $r=-\cos\theta$ (the Cahn condition of S5, which the singular $S_g'/S_g$ term enforces), so $-0.94\le r<1$. By S11, $r$ cannot cross $+1$ upward or $-1$ downward where $S_g'>0$. Near $n=2h_m$, $r\to1$ could only come from above. A film needs $r(2h_m)=1$ and an ice layer under gas needs $-1$, so neither exists for $|\cos\theta|<1$, whatever the band-to-interface ratio. Shooting through the actual sliver confirms this: $|r(2h_m)|\le0.991$ for $\phi_0\in[0.01,0.99]$, and the sliver moves the entry value by at most $7\times10^{-4}$, against a margin $1-|\cos\theta|\ge0.06$.

$$
r(0^+)=-\cos\theta+O(7\times10^{-4}),\quad -0.991\le r(2h_m)\le0.991<1\ \ (20^\circ\le\theta\le160^\circ)
$$

*Uses:* S11, S5. *Operation:* sign argument on $r'$ at $r=\pm1$; shooting from the core edge over $\phi_0$ (Radau). *Checked by:* `check_s10` in `scratch/check.py`: theta 20: r(2h) in [-0.9909, -0.0727], entry [-0.9403, -0.9390] ; 90: [-0.8408, 0.8408], entry [-0.0007, 0.0007] ; 140: [-0.4817, 0.9654], entry [0.7654, 0.7667] ; 160: [0.0727, 0.9909], entry [0.9390, 0.9403]

### S13. The wet wall is the unique global minimum

$\tfrac12W^2\phi'^2+f\ge W\sqrt{2f}|\phi'|=\sqrt2W|dH/dn|$. Integrating the wall term by parts with $S_g(0)=0$ and $H(1)=1/6$ gives the bound below. Equality needs $H$ constant wherever $S_g>0$, which is the wet state. The extension in the sliver and core adds only $\tfrac12W^2(1-\chi_b)\phi'^2\ge0$. With gas far, the same argument makes the dry wall the unique minimum.

$$
E_b-E_{wet}\ge\sqrt2W(1-|\cos\theta|)\int_0^\infty S_g\Big|\frac{dH(\phi)}{dn}\Big|dn\ge0
$$

*Uses:* S10, S4. *Operation:* completing the square; integration by parts of $\int\rho_wH\,dn$. *Checked by:* `check_s11` in `scratch/check.py`: H(1) = 1/6 ; (1/2 p^2 + f) - sqrt(2f)|p| = (|p| - sqrt(2f))^2/2 : 0 ; min over 900 random smooth states of E - E_wet (SBM band): 1.455e-03 (>= 0)

### S14. Linear stability of the no-gas wall, 20 to 160 degrees

I linearize about $\phi=1$ (ice on wall) and $\phi=0$ (gas on wall) in the 1D $p=2$ Galerkin model at $h=W$, with $w_b$ and $\delta_a$ as in S202, and solve $A u=\mu\tau_\phi w_bMu$. The lowest decay rate is at least $2.022/\tau_\phi$ at every angle, against $2.015$ for S202 (S200 S8).

$$
\mu_{min}\tau_\phi\ge2.022\quad(20^\circ\le\theta\le160^\circ,\ \text{ice and gas on the wall})
$$

*Uses:* S10, S13. *Operation:* generalized eigenvalue problem of the linearized band operator. *Checked by:* `check_s12` in `scratch/check.py`: 20: ice 2.0282 gas 2.0220; 60: 2.0281/2.0274; 90: 2.0279/2.0279; 120: 2.0274/2.0281; 140: 2.0264/2.0282; 150: 2.0251/2.0282; 160: ice 2.0220 gas 2.0282

### S15. Film energy now monotone, also on the cap mesh

The continuous $V(e)$ of the changed band rises at every angle. On the $p=2$, $h=W$ mesh (the 0.8M-unknown cap), the largest rise of $V$ above its far value is $4.7$ to $4.9\times10^{-5}W$. That is the grid ripple $1.93\times10^{-4}\sigma_m=4.55\times10^{-5}W$ of S8, not a wall barrier. S202 shows $2.2\times10^{-4}$, $3.4\times10^{-3}$ and $8.9\times10^{-3}W$ there. The 148 to 160 degree film is removed without a finer mesh.

$$
\min_e\frac{dV}{de}>0\ (\text{continuous}),\qquad \max_eV-V(6W)\le4.9\times10^{-5}W\approx\text{grid ripple}\ (p=2,\ h=W)
$$

*Uses:* S10, S12, S8. *Operation:* constrained minimization of continuous and Galerkin $E_b$. *Checked by:* `check_s13` in `scratch/check.py`: SBM continuous min dV/de: 20 +1.2e-04; 60 +4.1e-05; 90 +2.8e-05; 120 +1.8e-05; 140 +1.2e-05; 150 +8.6e-06; 160 +5.8e-06 ; discrete: S202 140/150/160: 2.22e-04, 3.35e-03, 8.87e-03; SBM: 4.72e-05, 4.80e-05, 4.86e-05; Peierls amplitude 4.55e-05

### S16. No gas at a contact is still exact

$f'$, $g'$ and $F_{wet}$ vanish at $\phi\in\{0,1\}$. Both fluxes are linear in $\nabla\phi$, so they vanish for constant $\phi$. $\phi\equiv1$ under ice and $\phi\equiv0$ under gas therefore remain exact solutions at every angle, with $q_c=S_g$ and zero output gas (S200 S7). With S12 to S14 they are the only stationary and the stable wall states.

$$
\big(S_gf'-S_g\lambda_cg'U_s-F_{wet}\big)|_{\phi\in\{0,1\}}=0,\quad \mathbf K_\phi|_{\nabla\phi=0}=0
$$

*Uses:* S10, given. *Operation:* substitution $\phi=0$, $\phi=1$. *Checked by:* `check_s14` in `scratch/check.py`: local terms at phi=0: 0 at phi=1: 0 ; K and S_g W^2 grad phi vanish for grad phi = 0

### S17. Fields stay in bounds; equation stays elliptic

The smallest eigenvalue of $S_gW^2\mathbf I+\hat{\mathbf K}$ is at least $W^2[S_g+\epsilon_d(1-\chi_b)]$, whose minimum is $\delta_wW^2$ (at $S_g=\delta_w$); S202 had $\epsilon_dW^2$. It stays positive and positive semidefinite, and the local terms vanish at 0 and 1 and restore outside, so the S200 S12 maximum principle still gives $0\le\phi\le1$, $0\le q_c\le S_g$, $A_v\ge\delta_aS_g$.

$$
\lambda_{min}\big(S_gW^2\mathbf I+\hat{\mathbf K}\big)\ge\delta_wW^2>0,\quad f'(\phi<0)<0,\ f'(\phi>1)>0
$$

*Uses:* S10, given. *Operation:* eigenvalue lower bound; sign of $f'$ outside $[0,1]$. *Checked by:* `check_s15` in `scratch/check.py`: min eigen/W^2: new 1.000e-06 (at S_g = 1.0e-06), S202 2.500e-04 ; f'(phi) sign below 0: -1, above 1: 1 (restoring)

### S18. Stored water and energy are still exactly conserved

The change is in the $\phi$ flux only. No water or energy function ($\partial_tm_t$, $\partial_te_t$, $\mathbf J$, $\mathbf J_c$, $A_v$, $k_v$, $C_v$) contains $\mathbf K_\phi$ or $\chi_b$. Both equations keep $F_0=$ exact time derivative and $F_1=-$ physical flux, so the divergence theorem conserves $\int m_t$ and $\int e_t$ exactly in a closed sample.

$$
\frac{d}{dt}\int m_t\,dV=-\oint\mathbf J_w\cdot\mathbf n\,dA=0,\qquad \frac{d}{dt}\int e_t\,dV=-\oint\mathbf J_e\cdot\mathbf n\,dA=0
$$

*Uses:* S10, given. *Operation:* inspection of the S202 function list; divergence theorem. *Checked by:* `check_s16` in `scratch/check.py`: water/energy functions depending on K or chi_b: all False ; int_0^L dJ_w/dx dx = -J_w(0) + J_w(L) (boundary terms only)

### S19. The S221 leak bound holds at the coarsest declared mesh

In the vapor-through-grain column $\phi\equiv0$ is exact (S16), so the leak is the S221 formula, which the change does not touch. The coarsest mesh the S202 rule $W=h$ allows is $h=1.8595\times10^{-7}$ m (a 5 $\mu$m grain is then 26 controls). There the bound is $4.46\times10^{-5}>\epsilon_c=10^{-5}$ and $r_b=2.24\times10^{-4}$. At $h_m$: $4.65\times10^{-5}$, $r_b=2.15\times10^{-4}$. At $1\,\mu$m: $3.0\times10^{-5}$, $r_b=3.3\times10^{-4}$.

$$
\epsilon_c-\frac{r_{max}(l_g-2h)}{L_c}=-3.46\times10^{-5}<0,\quad r_b=2.24\times10^{-4}\quad(h=1.8595\times10^{-7}\,\mathrm m)
$$

*Uses:* S16, S7, given. *Operation:* substitution of $h$ into the S221 bound and $r_b$. *Checked by:* `check_s17` in `scratch/check.py`: h=1.500e-07: n=33, bound 4.650e-05 (eps_c - bound = -3.65e-05), r_b=2.149e-04 ; h=1.859e-07: n=26, bound 4.463e-05 (-3.46e-05), r_b=2.239e-04 ; h=1.0e-06: n=5, bound 3.000e-05 (-2.00e-05), r_b=3.317e-04

### S20. The contact angle is recovered

Young's angle follows from the three semi-infinite tensions. The wet and dry walls are the exact constant states (S16), whose energies do not involve the stiffness, so the change leaves them as they were. The wall-tension difference is exactly $-\sigma_m\cos\theta$ for the $p=2$ band, and the pore interface tension $\sigma_m$ is unchanged ($S_g=1$ there). So $\gamma_{rv}-\gamma_{ri}=\gamma_{iv}\cos\theta$ holds exactly. The change alters only the core of the contact line inside the band, a point energy in 2D that is the same at every position along a flat wall.

$$
\gamma_{ri}-\gamma_{rv}=-\sqrt2W\cos\theta\,H(1)\int\rho_w\,dn=-\sigma_m\cos\theta
$$

*Uses:* S16, S10. *Operation:* integration of the wall energy of the wet and dry states across the band. *Checked by:* `check_s18` in `scratch/check.py`: gamma_ri - gamma_rv = -sqrt(2)*W*cos(theta)/6 ; + sigma cos(theta) = 0

### S21. Passing tests are undisturbed

Where $S_g=1$, $1-\chi_b=1-S_g=0$; in the grain core both prefactors are 1. The residual differs only in the band, and only through $\nabla\phi$. So every grain-free test is unchanged term by term. Every state with constant $\phi$ across the band is unchanged too: transport through grains, the leak column, the no-gas contacts at 90 and 150 degrees, and the conservation tests. Wetting at 60 and 120 degrees keeps exact Young tensions (S20).

$$
(1-\chi_b)-(1-S_g)=S_g-\chi_b\neq0\ \text{only for }0<S_g<1,\ \ \text{and there it multiplies }\nabla\phi
$$

*Uses:* S10, S16, S20. *Operation:* pointwise comparison of the two prefactors. *Checked by:* `check_s19` in `scratch/check.py`: K prefactor at S_g = 1: new 0, S202 0 ; in core: new 1, S202 1 ; difference nonzero only for 0 < S_g < 1

### S22. Diagnostic and assembled result, with units

I declare one derived model output, $g_w=(1-\phi)|\nabla P_m|$, computed from the fields and the geometry input only. Its volume integral is the grain-wall area covered by gas, which is 0 for every no-gas contact, so a stalled wedge or film shows up as a value that stays positive. Every term of $R_\phi$ is dimensionless, $K_{\phi,i}$ is in m, $\chi_b$ is dimensionless, and $g_w$ is in m$^{-1}$.

$$
g_w=(1-\phi)|\nabla P_m|,\quad \int g_w\,dV=\text{gas-covered wall area};\quad [w_b\tau_\phi\partial_t\phi]=[S_gf']=[F_{wet}]=[\nabla\cdot\mathbf K_\phi]=1
$$

*Uses:* S10, S16. *Operation:* definition; dimensional evaluation of each term. *Checked by:* `check_units` in `scratch/check.py`: w_b tau phi_t, S_g f', F_wet, chi_b, div(S_g W^2 grad phi), div K: dimensionless ; K_x: meter ; g_w: 1 / meter

## Result

$$
R_\phi=w_b\tau_\phi(\partial_t\phi+G_{lim})+S_gf'-S_g\lambda_cg'U_s-F_{wet}-\nabla\cdot\big(S_gW^2\nabla\phi+\mathbf K_\phi\big)=0,\quad \mathbf K_\phi=W^2(1-\chi_b)\big[(1-\epsilon_d)\nabla P_m\,P_n+\epsilon_d\nabla\phi\big],\quad \chi_b=\min\!\big(1,S_g/\delta_w\big),\quad g_w=(1-\phi)|\nabla P_m|
$$

Graded SymPy form:

```
(w_b(x, y, z)*tau_phi(x, y, z, t)*(Derivative(phi(x, y, z, t), t) + G_lim(x, y, z, t)) + S_g(x, y, z)*f_dw(x, y, z, t) - S_g(x, y, z)*lambda_c(x, y, z, t)*g_tl(x, y, z, t)*U_s(x, y, z, t) - F_wet(x, y, z, t) - Derivative(S_g(x, y, z)*W**2*Derivative(phi(x, y, z, t), x) + Kphi_x(x, y, z, t), x) - Derivative(S_g(x, y, z)*W**2*Derivative(phi(x, y, z, t), y) + Kphi_y(x, y, z, t), y) - Derivative(S_g(x, y, z)*W**2*Derivative(phi(x, y, z, t), z) + Kphi_z(x, y, z, t), z), Kphi_x(x, y, z, t) - W**2*(1 - chi_b(x, y, z))*((1 - epsilon_d)*Derivative(pore_mask(x, y, z), x)*P_n(x, y, z, t) + epsilon_d*Derivative(phi(x, y, z, t), x)), Kphi_y(x, y, z, t) - W**2*(1 - chi_b(x, y, z))*((1 - epsilon_d)*Derivative(pore_mask(x, y, z), y)*P_n(x, y, z, t) + epsilon_d*Derivative(phi(x, y, z, t), y)), Kphi_z(x, y, z, t) - W**2*(1 - chi_b(x, y, z))*((1 - epsilon_d)*Derivative(pore_mask(x, y, z), z)*P_n(x, y, z, t) + epsilon_d*Derivative(phi(x, y, z, t), z)), chi_b(x, y, z) - (1 + S_g(x, y, z)/delta_w - ((1 - S_g(x, y, z)/delta_w)**2)**(1/2))/2, g_w(x, y, z, t) - (1 - phi(x, y, z, t))*(Derivative(pore_mask(x, y, z), x)**2 + Derivative(pore_mask(x, y, z), y)**2 + Derivative(pore_mask(x, y, z), z)**2)**(1/2))
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| $\delta_a$ regularization of $\|\nabla P_m\|$ in $F_{wet}$ (term kept in the model) | In the pore it acts as a bulk term $\sqrt2\delta_a\cos\theta\,\phi(1-\phi)$, equivalent to a supersaturation offset $\sqrt2\|\cos\theta\|\delta_a/(6\lambda_c)\le8.9\times10^{-8}$. That is at most $1.6\times10^{-3}$ of the smallest Gibbs-Thomson shift $d_0/R_{ref}\approx5.5\times10^{-5}$. It enters S13 only at $O(\delta_a)$, and it already exists in S202. |
| Sliver $0<S_g<\delta_w$ where $\mathbf K_\phi$ blends between core and band (term kept) | Its width is $\sqrt{2\delta_w}h_m=1.4\times10^{-3}h_m$. It moves the band-entry slope ratio by at most $7\times10^{-4}$ (S12), against the margin $1-\|\cos\theta\|\ge0.060$ at 20 and 160 degrees. |
| Grid (Peierls) pinning of interfaces on the $p=2$, $W=h_m$ mesh | The ripple amplitude is $1.93\times10^{-4}\sigma_m$, and it pins an interface only for $W\kappa<5.9\times10^{-4}$ (radius above $255\,\mu$m). It sets the residual $\le4.9\times10^{-5}W$ in the discrete $V(e)$ of S15. |
| Tilt $S_g\lambda_cg'U_s$ in the static film analysis | At rest $\lambda_cU_s=\sigma_mW\kappa/W$ is about $3.5\times10^{-3}$ for a 10 $\mu$m cap. It cannot create a barrier where $dV/de>0$; in S202 it is about half the 160 degree barrier slope $6.8\times10^{-3}$, so it did not remove that film. |
| Two-dimensional structure of the contact-line core inside the band (tangential stiffness now $S_gW^2$ there) | In 2D it is a point energy that is the same at every position along a flat wall, so it does not shift Young's angle (S20). On curved grains it adds a term of order $h_m/R_{grain}\le3\times10^{-2}$ of $\sigma_m$. Not computed in 2D here; see questions. |
| Lower stiffness floor in the sliver ($\delta_wW^2$ instead of $\epsilon_dW^2$) | The $\phi$ rows stay uniformly elliptic (S17). The floor matches the existing $\delta_w$ mass weight of $w_b$, so it adds no new contrast to the $\phi$ block beyond what S202 already has in time. Its effect on linear-solver iterations has not been measured. |

## Questions

- {'to': 'foreman', 'text': 'At 90 degrees, none of (a), (b), (c) predicts a truly stationary open wedge (S3, S5, S8). The wall term is zero at $\\cos\\theta=0$, the film force is attractive ($dV/de>0$), grid pinning needs $W\\kappa<5.9\\times10^{-4}$, and any steady state has uniform $\\rho_v$. So the change removes the 140 to 160 degree film but should not change the 90 degree statics. The derivation predicts that the 90 degree wedge is still closing slowly: fast collapse where $e\\lesssim3W$, then Gibbs-Thomson transport. To decide, the stalled RP_CA_90_undercut state should be checked for $\\partial_t\\int g_w\\,dV$, for $\\nabla\\rho_v$ along the wedge, and for whether the run time exceeds the sharp-interface closure time ($\\sim\\rho_i\\ell^3/(D_v\\rho_{vs}d_0)$ when diffusion limits, longer when $\\alpha_c$ limits). How should this be settled?', 'options': ['Rerun RP_CA_90_undercut with this change and report g_w(t), grad rho_v and phi_t in the wedge', 'Compare the test duration with the sharp-interface closure time first', 'Treat a strictly stationary wedge with uniform rho_v as a 2D cause outside (a)-(c) and open a new derivation']}
- {'to': 'foreman', 'text': 'The contact-angle error of about 3 degrees from the mesh band (S164 L3, S200 S11) was derived for the S202 band stiffness. The Young tensions stay exact (S20), but the discrete angle measured in 2D could shift. Please rerun the wetting tests (60, 90 and 120 degrees, the growing and shrinking caps, ice around a sediment grain at 90 and 150 degrees) with the change before writing the model file.'}
- {'to': 'foreman', 'text': 'The S222 answer (its S10 film result) and the ledger answers to S222.Q1 to Q4 were not among my inputs. I rederived the 148 to 160 degree film independently (S6: onset between 120 and 140 degrees, barrier $7.8\\times10^{-3}W$ at 160 degrees). If S222 Q1 to Q4 fixed something I did not use, for example the test temperature, the wedge thickness, or a preferred design, please pass them.'}
- {'to': 'foreman', 'text': 'The change lowers the $\\phi$ stiffness floor in the grain-edge sliver from $\\epsilon_dW^2$ to $\\delta_wW^2$ (S17). If Newton or linear solves degrade near grains, a separate threshold $\\delta_\\chi>\\delta_w$ in $\\chi_b$ would raise the floor to $\\min(\\epsilon_d,\\delta_\\chi)$. Its allowed size, from the margin $1-\|\\cos\\theta\|=0.06$ of S12, has not been derived. Should a later step derive it?'}

