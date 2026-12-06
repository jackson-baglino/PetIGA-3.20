# 20261125-201254_S119_derive

Run `20261129-224227_20261125-201254_S119_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Derivation step for the acceptance-test failures. The tests show three problems: a gas film between ice and a flat grain wall at 90 and 150 deg; no convergence near the contact lines of a 90 deg ice half-disk; and, in a closed box with a grain, output-fraction water that is not conserved. Brief section 12 (items 2 and 3) traces this to the state conversion, which sets the ice field to zero at grain points. The grain side of the diffuse grain surface then counts as gas. Extending the ice field into the grain along the normal removed the film. Derive in small checked steps: (1) The map from gridded ice fraction and pore_mask to the model's fields, including each field's value inside grains and across the diffuse grain surface, with no gas layer at ice-grain contact and no ice in grains (req. 4.5). (2) Whether the S107 equations keep that extended field in place inside grains over long times. If not, find the smallest change inside grains that does, keeping exact conservation (4.3), the contact angle (4.6), the bounds (4.8) and the Gibbs-Thomson behavior in the pores. (3) Output-contract ice and gas fractions whose water equals the model's stored water. Name each changed term and why. Change nothing the passing energy and Gibbs-Thomson tests depend on unless you show it is required.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\phi$ | field phi(x,y,z,t): ice phase field (S107); in grains the value carried by the normal extension, frozen where $S_m\ll\delta_w$ | 1 | 0.5 | introduced |
| $\psi_s$ | field psi_s(x,y,z,t): smoothed pore indicator, solution of $\psi_s-\ell_s^2\nabla^2\psi_s=P_m$ (S107) | 1 | 0.9 | introduced |
| $\rho_v$ | field rho_v(x,y,z,t): vapor density per unit gas volume (S107) | $\mathrm{kg\,m^{-3}}$ | 1e-06 | introduced |
| $T_K$ | field T_K(x,y,z,t): temperature in kelvin (S107) | $\mathrm{K}$ | 200 | introduced |
| $P_m$ | geometry input pore_mask(x,y,z): 1 in pore, 0 in grain (area fractions allowed at wall voxels) | 1 | 1 | introduced |
| $\chi_p$ | pore-side indicator chi_p(x,y,z): 1 where $P_m\ge 1/2$, 0 elsewhere (equal to $P_m$ for a binary mask) | 1 | 1 | introduced |
| $f_{i0}$ | gridded initial ice volume fraction f_i0(x,y,z) (input; equals share times $P_m$) | 1 | 0.3 | introduced |
| $d_g$ | signed distance d_g(x,y,z) to the grain surface (the $P_m=1/2$ contour), positive in the pore; $\|\nabla d_g\|=1$ | $\mathrm{m}$ | 1e-06 | introduced |
| $\phi_0$ | initial phase field phi_0(x,y,z) = phi at t = 0: pore-side ice share, extended into grains along the wall normal | 1 | 0.5 | introduced |
| $\rho_{v,in}$ | gridded initial vapor density rho_vin(x,y,z) (input) | $\mathrm{kg\,m^{-3}}$ | 1e-06 | introduced |
| $\rho_{v0}$ | initial model vapor density rho_v0(x,y,z): input on the pore side, extended along the normal into grains | $\mathrm{kg\,m^{-3}}$ | 1e-06 | introduced |
| $\psi_0$ | initial psi_s(x,y,z): the elliptic solution itself (no $S_m^{-1}$ snap) | 1 | 0.9 | introduced |
| $T_{in}$ | gridded initial temperature T_in(x,y,z) in degrees C, written as a value in K (contract convention, S103) | $\mathrm{K}$ | -73 | introduced |
| $T_{K0}$ | initial model temperature T_K0(x,y,z) in kelvin | $\mathrm{K}$ | 200 | introduced |
| $T_{off}$ | Celsius offset 273.15 K (S103 S1, S107) | $\mathrm{K}$ | 273 | introduced |
| $\ell_s$ | smoothing length of psi_s, $\sqrt{hR_{g,min}}$ = 0.6124 um (S107) | $\mathrm{m}$ | 6.12e-07 | introduced |
| $\xi_g$ | width of the sharpened wall indicator, 0.15 um (S107) | $\mathrm{m}$ | 1.5e-07 | introduced |
| $W$ | ice-gas interface width, 0.15 um (S107) | $\mathrm{m}$ | 1.5e-07 | introduced |
| $\delta_a$ | gas-factor floor and gradient-norm floor, 1e-5 (S087, S107) | 1 | 1e-05 | introduced |
| $\delta_w$ | storage-weight floor, 1e-6 (S087, S107) | 1 | 1e-06 | introduced |
| $\rho_i$ | ice density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $\cos\theta$ | cosine of the Young contact angle (run condition, S107) | 1 | 0 | introduced |
| $S_m$ | S_sh(x,y,z,t): sharpened wall indicator $S_m(\psi_s)$ (S087, S107) | 1 | 1 | introduced |
| $S_m'$ | dS_sh(x,y,z,t): $dS_m/d\psi_s$ (S087 S9, S107) | 1 | 2 | introduced |
| $|\nabla\psi|_n$ | gpsi_n(x,y,z,t): floored norm of $\nabla S_m$, CHANGED here: floor $\delta_aS_m/W$ instead of $\delta_a/W$ | $\mathrm{m^{-1}}$ | 1e+06 | introduced |
| $F_{wet}$ | F_wet(x,y,z,t): wetting term of the phi equation (S107), unchanged form | 1 | 0.1 | introduced |
| $w$ | w_wt(x,y,z,t): storage weight $\delta_w+(1-\delta_w)S_m$ (S107) | 1 | 1 | introduced |
| $a_g$ | a_g(x,y,z,t): floored, clamped gas factor $\delta_a+(1-\delta_a)\min(\max(1-\phi,0),1)$ (S107) | 1 | 0.5 | introduced |
| $\phi_c$ | phi_c(x,y,z,t): $\phi$ clamped to [0,1] (S107) | 1 | 0.5 | introduced |
| $m_t$ | m_t(x,y,z,t): stored water per unit volume (S107) | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $f_i$ | f_ice(x,y,z,t): contract ice volume fraction, CHANGED here | 1 | 0.4 | introduced |
| $f_g$ | f_gas(x,y,z,t): contract gas volume fraction, CHANGED here | 1 | 0.3 | introduced |
| $\tau_\phi$ | phase-field relaxation time (S107 function tau_phi) | $\mathrm{s}$ | 400 | introduced |
| $r_g$ | drift rate of phi deep inside a grain under the S107 floor, $\sqrt2\|\cos\theta\|\delta_a/(\delta_w\tau_\phi)$ | $\mathrm{s^{-1}}$ | 0.03 | introduced |
| $n$ | depth into a grain measured from the wall along its normal (flat-wall profiles) | $\mathrm{m}$ | 1e-07 | introduced |
| $s$ | pore-side ice share next to the wall, $f_{i0}/P_m$ | 1 | 1 | introduced |
| $\varepsilon$ | $\delta_a\rho_v/\rho_i$, the vapor-in-ice correction of the contract | 1 | 1e-14 | introduced |
| $K$ | bound on the bracket of the deep-grain phi equation after the change (order 5, an estimate) | 1 | 5 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from $-80$ to $0\,^\circ$C with differences of order 1 K; $\theta\in[20^\circ,160^\circ]$, $\alpha_c\in[10^{-4},1]$ (given).
- **A2.** A2: The baseline is the S107 model file (S078 equations, S087 values, S091 rates, S103 contract), with $W=\xi_g=0.15\,\mu$m, $\ell_s=0.6124\,\mu$m, $\delta_a=10^{-5}$, $\delta_w=10^{-6}$.
- **A3.** A3: Locally flat wall with the elliptic profile of $\psi_s$ for S1, S2, S5, S10 and S13; grains thicker than a few $\ell_s$.
- **A4.** A4: Deep grain means $S_m\ll\delta_w$, where the flux $S_m\mathbf J$ and all $S_m$-weighted terms are negligible.
- **A5.** A5: The extension is the closest-point (normal) extension of brief 12.2, written with the signed distance $d_g$ to the $P_m=1/2$ contour; $\chi_p=1$ where $P_m\ge1/2$.

## Derivation

### S1. Flat-wall profiles of psi_s and S_m

All later grain-side arguments need the elliptic $\psi_s$ and $S_m(\psi_s)$ across a flat wall. With $m=\ell_s/\xi_g$, $S_m$ falls as $\tfrac12e^{-n/\xi_g}$ into the grain, and its gradient there is $S_m/\xi_g$.

$$
\psi_s=\tfrac12e^{-n/\ell_s},\quad S_m=\tfrac12e^{-n/\xi_g},\quad |\nabla S_m|=S_m/\xi_g\ (\text{grain side});\qquad S_m=1-\tfrac12e^{-d/\xi_g}\ (\text{pore side})
$$

*Uses:* given, A2, A3. *Operation:* solve $\psi_s-\ell_s^2\psi_s''=P_m$ on each side; substitute into $S_m$. *Checked by:* `check_s1` in `scratch/check.py`: S1: S_m pore side = 1 - exp(-d/xi)/2 ; grain side = exp(-d/xi)/2 ; elliptic residuals 0 0 ; dS/d(depth) + S/xi = 0

### S2. The S107 conversion makes a gas layer of xi_g/2

With $\phi=0$ at grain points, the contract gas $S_m(1-\phi)$ on the grain side integrates to $\xi_g/2$ per wall area under ice: that is the film of brief 12.2. If $\phi$ instead keeps the pore-side share $s$ into the grain, the gas there is $\xi_g(1-s)/2$, which is 0 under ice. The ice volume then equals the gridded volume exactly at a flat wall; with $\phi=0$ it is short by $s\xi_g/2$.

$$
\int_0^\infty S_m(1-0)\,dn=\frac{\xi_g}{2},\qquad\int_0^\infty S_m(1-s)\,dn=\frac{\xi_g(1-s)}{2},\qquad\int_{-\infty}^{\infty}(S_m\phi_0-P_ms)\,dn=0
$$

*Uses:* S1. *Operation:* integrate $S_m(1-\phi)$ and $S_m\phi-P_ms$ over the depth. *Checked by:* `check_s2` in `scratch/check.py`: S2: grain-side gas old = xi/2 ; new = xi*(1 - s)/2 (0 at s=1: 0 ) ; net ice change vs gridded: new = 0 , old = -s*xi/2

### S3. Map for phi: share on the pore side, normal extension in grains

This is the extension the brief found to work: each grain point takes the value at the pore-side edge along the wall normal. As an equation, $\phi_0$ is constant along the normal rays $\nabla d_g$ of the signed distance, and it equals the share $f_{i0}/P_m$ where $\chi_p=1$. The check confirms that the closest-point value satisfies it for a flat wall and for a disk grain.

$$
\chi_p\,(P_m\phi_0-f_{i0})+(1-\chi_p)\,\nabla d_g\cdot\nabla\phi_0=0
$$

*Uses:* S2, A5. *Operation:* definition of the closest-point extension as $\nabla d_g\cdot\nabla\phi_0=0$. *Checked by:* `check_s3` in `scratch/check.py`: S3: grad d.grad phi_0, flat wall = 0 ; disk grain = 0

### S4. Maps for psi_s, rho_v and T

$\psi_s$ has no time derivative, so its initial value is the elliptic solution (S103 S13); setting it there directly avoids the $S_m^{-1}$ snap. $\rho_v$ has no meaning in grains, but a jump there would sit in the degenerate band, so it is extended like $\phi$. $T$ is physical in grains and is mapped directly.

$$
\psi_0-\ell_s^2\nabla^2\psi_0=P_m,\quad\chi_p(\rho_{v0}-\rho_{v,in})+(1-\chi_p)\nabla d_g\cdot\nabla\rho_{v0}=0,\quad T_{K0}=T_{in}+T_{off}
$$

*Uses:* S3, given. *Operation:* definition. *Checked by:* `check_s1` in `scratch/check.py`: elliptic residuals 0 0 (psi_s profile); the rho_v and T maps are definitions

### S5. Deep-grain limit of the S107 phi equation

This tests whether S107 keeps the extended field. For a normal-constant $\phi$ and $S_m\to0$, every $S_m$-weighted term vanishes. The floor $\delta_a/W$ in $|\nabla\psi|_n$ does not vanish, and the weight is only $\delta_w$, so $\phi$ moves at the rate $r_g$ toward 1 ($\theta<90^\circ$) or 0 ($\theta>90^\circ$). Here $r_g\tau_\phi=\sqrt2|\cos\theta|\delta_a/\delta_w=14.1|\cos\theta|$.

$$
\lim_{S_m\to0}\partial_t\phi=\frac{\sqrt2\cos\theta\,\delta_a}{\delta_w\tau_\phi}\,\phi(1-\phi),\qquad r_g\tau_\phi=14.1|\cos\theta|
$$

*Uses:* S1, A2. *Operation:* limit $S_m\to0$ of $w\tau_\phi\partial_t\phi=-S_mf'+S_m\lambda_cg'U+F_{wet}+\nabla\cdot(S_mW^2\nabla\phi)$. *Checked by:* `check_s4` in `scratch/check.py`: S4: lim_{S->0} phi_t = sqrt(2)*c*delta_a*phi*(1 - phi)/(delta_w*tau) ; minus target: 0 ; r_g tau_phi/|cos theta| = 14.142 ; at 150 deg: 12.247

### S6. At 90 degrees the extended field is stationary

At $90^\circ$, $\cos\theta=0$, so $F_{wet}=0$, and S5 gives no drift. The extended contact-line profile $\Phi(x/W)$, constant along the normal $y$, solves the full $\phi$ equation for any wall profile $S_m(y)$. So the brief's $90^\circ$ failures come from the jump made by setting $\phi=0$ at grain points, which S3 removes.

$$
\nabla\cdot(S_mW^2\nabla\Phi)-S_mf'(\Phi)=S_m(W^2\Phi_{xx}-f'(\Phi))+W^2S_{m,y}\Phi_y=0
$$

*Uses:* S5. *Operation:* substitute $\phi=\tfrac12(1+\tanh(x/\sqrt2W))$ into the stationary equation. *Checked by:* `check_s4b` in `scratch/check.py`: S4b: 90-deg extended profile residual = 0 ; F_wet factor cos(90 deg) = 0

### S7. Local water balance drives rho_v out of bounds

Deep in a grain the flux $S_m\mathbf J$ vanishes, so $m_t/w=\rho_i\phi+a_g\rho_v$ is conserved pointwise. At $150^\circ$ the extended $\phi=1$ is an unstable fixed point. A $10^{-16}$ seed reaches $\phi=1/2$ in $3\tau_\phi$, and $\phi\to0$ forces $\rho_v\to\rho_i+\delta_a\rho_{v0}$. That is above the bound $\rho_i$ (req. 4.8) and $5\times10^8\rho_{vs}$.

$$
\rho_i\phi+a_g\rho_v=\rho_i+\delta_a\rho_{v0}\ \Rightarrow\ \rho_v\big|_{\phi=0}=\rho_i+\delta_a\rho_{v0}>\rho_i
$$

*Uses:* S5, A2. *Operation:* integrate the $\phi$ ODE of S5 with the water balance $\partial_t(\rho_i\phi+a_g\rho_v)=0$. *Checked by:* `check_s5` in `scratch/check.py`: S5: theta=150, start phi=1-1e-12 at 200 K: after 20 tau_phi phi = -1.887e-22, rho_v = 919 kg/m3 (rho_i = 919, rho_vs = 1.76e-06); invariant drift 3.21e-12 ; logistic time from 1-phi=1e-16 to 1/2: 3.01 tau_phi

### S8. Drift time against run lengths

$\tau_\phi$ ranges from 0.05 s (273 K, $\alpha_c=1$) to $2\times10^6$ s (193 K, $\alpha_c=10^{-4}$). A 3-hour test therefore spans 0.06 to $2.7\times10^6$ drift times at $150^\circ$, and 90 days spans 45 to $2\times10^9$. The S107 equations do not keep the extended field over long times, except at exactly $90^\circ$.

$$
0.0493\,\mathrm s\le\tau_\phi\le2.12\times10^6\,\mathrm s,\qquad r_g\,t_{90\,d}\ge45\ (150^\circ)
$$

*Uses:* S5, S7. *Operation:* evaluate $\tau_\phi$ (S107) over $T$, $\alpha_c$; multiply by $r_g$. *Checked by:* `check_s6` in `scratch/check.py`: S6: tau_phi: T=193 a=1: 392 s; ... T=193 a=0.0001: 2.12e+06 s; ... T=273 a=1: 0.0493 s ; 3-hour run = 0.0624 to 2.68e+06 drift times (1/r_g) at 150 deg; 90 days = 44.9 to 1.93e+09

### S9. Smallest change: scale the floor with S_m

The only term that survives in grains is the floor, so I scale it with $S_m$. In the pore, $S_m=1$, and the term is identical to S107. That covers the Gibbs-Thomson, kinetics and energy tests without grains. Deep in a grain the wetting rate now tends to 0.

$$
|\nabla\psi|_n=\sqrt{S_m'^2|\nabla\psi_s|^2+\delta_a^2S_m^2/W^2},\qquad F_{wet}=\sqrt2W\cos\theta\,\phi(1-\phi)|\nabla\psi|_n
$$

*Uses:* S5, S8. *Operation:* replace $\delta_a/W$ by $\delta_aS_m/W$ inside $|\nabla\psi|_n$. *Checked by:* `check_s7` in `scratch/check.py`: S7: new - old at S=1: 0 ; deep grain new F_wet/(w tau) as S->0: 0

### S10. Contact angle and pore-side error unchanged

On the grain side, the new norm differs from the exact $|\nabla S_m|$ that the S046 contact-angle solution uses by a relative $\delta_a^2\xi_g^2/(2W^2)=5\times10^{-11}$. On the pore side, the change is at most $\delta_a(1-S_m)/W$. It never exceeds the S107 floor itself, whose error S087 S10 already bounds (0.16 $\epsilon_\rho$). So 4.6 and the S087 error budget hold.

$$
\frac{|\nabla\psi|_n}{|\nabla S_m|}-1=\frac{\delta_a^2\xi_g^2}{2W^2}\ (\text{grain}),\qquad 0\le|\nabla\psi|_n^{S107}-|\nabla\psi|_n\le\frac{\delta_a(1-S_m)}{W}\ (\text{pore})
$$

*Uses:* S9, S1. *Operation:* series in $\delta_a$; bound the difference of the two norms. *Checked by:* `check_s7` in `scratch/check.py`: grain side: new/|grad S| - 1 = delta_a**2*xi**2/(2*W**2) -> 5.0e-11 ; pore side: max[(old-new) - delta_a(1-S)/W] = 0.0 (<= 0 expected)

### S11. Gradient flow, bounds and conservation kept

$|\nabla\psi|_n$ does not depend on $\phi$, so $F_{wet}$ is still the $\phi$-derivative of a wetting energy, and S047 S1's energy decrease holds. $F_{wet}$ still vanishes at $\phi=0,1$, so the first-touch arguments for $\phi\in[0,1]$ (4.8) hold. The water and energy equations are untouched, so 4.3 holds exactly.

$$
\frac{\partial}{\partial\phi}\Big[\sqrt2W\cos\theta\big(\tfrac{\phi^2}{2}-\tfrac{\phi^3}{3}\big)|\nabla\psi|_n\Big]=F_{wet},\qquad F_{wet}|_{\phi\in\{0,1\}}=0
$$

*Uses:* S9. *Operation:* differentiate the wetting energy density; evaluate at $\phi=0,1$. *Checked by:* `check_s8` in `scratch/check.py`: S8: d f_w/d phi - F_wet = 0 ; F_wet at phi=0,1: 0 0

### S12. After the change the deep field is frozen

With the new floor, every term on the right of the $\phi$ equation carries a factor $S_m$. So $|\partial_t\phi|\le S_mK/(\delta_w\tau_\phi)$, with $K\approx5$ (an estimate of the bracket). Over 90 days, $|\Delta\phi|\le10^{-3}$ below 4.7 to 6.1 $\mu$m ($31$ to $41\xi_g$). Above that, in the band, $\phi$ follows the S046 equilibria, which are the extended states (S6).

$$
|\partial_t\phi|\le\frac{S_mK}{\delta_w\tau_\phi},\qquad n_f=\xi_g\ln\frac{Kt}{2\delta_w\tau_\phi\,10^{-3}}
$$

*Uses:* S9, S1. *Operation:* bound the right side by $S_mK$; solve $S_mKt/(\delta_w\tau_\phi)=10^{-3}$ for the depth. *Checked by:* `check_s9` in `scratch/check.py`: S9: T=193 alpha=1: |dphi|<=1e-3 over 90 days below depth 4.73 um (31.5 xi_g) ; T=273 alpha=1: below 6.07 um (40.5 xi_g)

### S13. 1D dynamic check across a wall at 150 degrees

S5 and S12 are asymptotic, so I relax the full 1D $\phi$ equation across a flat wall ($U=0$, lengths in $\xi_g$, times in $\tau_\phi$, seed $1-\phi=10^{-6}$) for $50\tau_\phi$. With the S107 floor, deep-grain $\phi$ falls from 1 to 0, leaving a front with gas $3.4\times10^{-5}\xi_g$. With the new floor, $\phi$ stays at 1 and the gas is at round-off. A first run with a $10^{-12}$ seed hid the drift below the solver tolerance $10^{-12}$; the seed was raised, not the check.

$$
\text{S107: }\phi_{deep}:1\to3\times10^{-43};\qquad\text{new: }\phi_{deep}=1,\ \int S_m(1-\phi)\,dn\approx0
$$

*Uses:* S9, S5. *Operation:* method of lines, 400 nodes, BDF. *Checked by:* `check_s10` in `scratch/check.py`: S10: old floor, theta=150, t=50 tau: deep-grain phi in [-3.13e-43, -3.05e-43]; gas per area 3.42e-05 xi_g ; new floor: deep-grain phi in [1, 1]; gas per area -6.33e-14 xi_g; phi range [0.999999, 1.000000]

### S14. Contract fractions with exactly the stored water

The S107 contract uses $S_m$ and $\phi_c$, while $m_t$ uses $w$, the unclamped $\rho_i\phi$ and the vapor $\delta_a\phi\rho_v$ held in ice. So the two differ wherever $\phi$ leaves $[0,1]$ (brief 12.3) or $\phi$ changes in grains. I match each term of $m_t$: $f_g=w(1-\phi_c)$ and $f_i=w(\phi+\delta_a\phi_c\rho_v/\rho_i)$. The identity holds for every $\phi$, $\rho_v$ and $\psi_s$.

$$
\rho_if_i+\rho_vf_g=w\big(\rho_i\phi+\delta_a\phi_c\rho_v+(1-\phi_c)\rho_v\big)=w(\rho_i\phi+a_g\rho_v)=m_t
$$

*Uses:* A2. *Operation:* expand $a_g=(1-\phi_c)+\delta_a\phi_c$ in $m_t$ and split by $\rho_i$ and $\rho_v$. *Checked by:* `check_s11` in `scratch/check.py`: S11: symbolic rho_i f_i + rho_v f_g - m_t (phi in [0,1]) = 0 ; max relative error over 20000 random states incl. phi outside [0,1]: 4.42e-16

### S15. Space used by the new fractions; inverse

For $\phi\in[0,1]$, $f_i+f_g=w(1+\varepsilon\phi)$ with $\varepsilon=\delta_a\rho_v/\rho_i$. In bulk ice ($w=\phi=1$), $m_t=\rho_i+\delta_a\rho_v>\rho_i$, so no fractions summing to at most 1 can hold that water. The excess $\le5.3\times10^{-11}$ is the least possible. Inverse: $\phi=f_i/(f_i+(1+\varepsilon)f_g)$, $w=(f_i+(1+\varepsilon)f_g)/(1+\varepsilon)$, $\psi_s=S_m^{-1}((w-\delta_w)/(1-\delta_w))$.

$$
f_i+f_g-1\le\frac{\delta_a\rho_v}{\rho_i}\le5.3\times10^{-11},\qquad\phi=\frac{f_i}{f_i+(1+\varepsilon)f_g}
$$

*Uses:* S14. *Operation:* add the fractions; evaluate at $w=\phi=1$; solve for $\phi$ and $w$. *Checked by:* `check_s12` in `scratch/check.py`: S12: f_i + f_g - w(1 + delta_a phi rho_v/rho_i) = 0 ; m_t - rho_i at w=phi=1 = delta_a*rho_v ; max excess at 273 K, U=0.008: 5.32e-11 ; S13: back-map residuals phi: 0 ; w: 0

### S16. Units

With pint: the three terms under the root of $|\nabla\psi|_n$ are in m$^{-2}$, and $F_{wet}$ and both terms of $f_i$ are dimensionless. Every water term is in kg m$^{-3}$, the extension term is in m$^{-1}$, and $r_g\tau_\phi$ is dimensionless.

$$
[S_m'^2|\nabla\psi_s|^2]=[\delta_a^2S_m^2/W^2]=\mathrm m^{-2},\ [F_{wet}]=[f_i]=1,\ [\rho_if_i]=[m_t]=\mathrm{kg\,m^{-3}},\ [\nabla d_g\cdot\nabla\phi_0]=\mathrm m^{-1}
$$

*Uses:* S3, S9, S14. *Operation:* pint evaluation of each term. *Checked by:* `check_units` in `scratch/check.py`: UNITS: gpsi_n terms same units: True (1/m) ; F_wet: dimensionless ; f_ice terms: ['dimensionless', 'dimensionless'] ; water terms: {'kilogram / meter ** 3'} ; extension term: 1 / meter ; r_g tau_phi: dimensionless

### S17. Collected result

Entries 1 to 4 are the conversion (S3, S4). Entries 5 and 6 are the changed floor and the unchanged wetting term (S9). Entries 7 and 8 restate $w$ and $m_t$ from S107. Entries 9 to 11 are the new contract and its water identity (S14). Changed terms: (a) the $\phi$, $\rho_v$ and $\psi_s$ conversion; (b) the floor in $|\nabla\psi|_n$; (c) $f_i$ and $f_g$. Nothing else changes.

$$
(R_1,\dots,R_{11})=0
$$

*Uses:* S3, S4, S9, S14. *Operation:* collect the relations. *Checked by:* none (Collection of earlier checked entries; no new algebra.)

## Result

$$
\Big(\chi_p(P_m\phi_0-f_{i0})+(1-\chi_p)\,\nabla d_g\cdot\nabla\phi_0,\ \chi_p(\rho_{v0}-\rho_{v,in})+(1-\chi_p)\,\nabla d_g\cdot\nabla\rho_{v0},\ \psi_0-\ell_s^2\nabla^2\psi_0-P_m,\ T_{K0}-(T_{in}+T_{off}),\ |\nabla\psi|_n-\sqrt{S_m'^2|\nabla\psi_s|^2+\delta_a^2S_m^2/W^2},\ F_{wet}-\sqrt2W\cos\theta\,\phi(1-\phi)|\nabla\psi|_n,\ w-(\delta_w+(1-\delta_w)S_m),\ m_t-w(\rho_i\phi+a_g\rho_v),\ f_i-w\big(\phi+\delta_a\phi_c\rho_v/\rho_i\big),\ f_g-w(1-\phi_c),\ \rho_if_i+\rho_vf_g-m_t\Big)=0
$$

Graded SymPy form:

```
(chi_p(x, y, z)*(pore_mask(x, y, z)*phi_0(x, y, z) - f_i0(x, y, z)) + (1 - chi_p(x, y, z))*(Derivative(d_g(x, y, z), x)*Derivative(phi_0(x, y, z), x) + Derivative(d_g(x, y, z), y)*Derivative(phi_0(x, y, z), y) + Derivative(d_g(x, y, z), z)*Derivative(phi_0(x, y, z), z)), chi_p(x, y, z)*(rho_v0(x, y, z) - rho_vin(x, y, z)) + (1 - chi_p(x, y, z))*(Derivative(d_g(x, y, z), x)*Derivative(rho_v0(x, y, z), x) + Derivative(d_g(x, y, z), y)*Derivative(rho_v0(x, y, z), y) + Derivative(d_g(x, y, z), z)*Derivative(rho_v0(x, y, z), z)), psi_0(x, y, z) - ell_s**2*(Derivative(psi_0(x, y, z), x, 2) + Derivative(psi_0(x, y, z), y, 2) + Derivative(psi_0(x, y, z), z, 2)) - pore_mask(x, y, z), T_K0(x, y, z) - (T_in(x, y, z) + T_off), gpsi_n(x, y, z, t) - (dS_sh(x, y, z, t)**2*(Derivative(psi_s(x, y, z, t), x)**2 + Derivative(psi_s(x, y, z, t), y)**2 + Derivative(psi_s(x, y, z, t), z)**2) + delta_a**2*S_sh(x, y, z, t)**2/W**2)**(1/2), F_wet(x, y, z, t) - 2**(1/2)*W*cos_theta*phi(x, y, z, t)*(1 - phi(x, y, z, t))*gpsi_n(x, y, z, t), w_wt(x, y, z, t) - (delta_w + (1 - delta_w)*S_sh(x, y, z, t)), m_t(x, y, z, t) - w_wt(x, y, z, t)*(rho_i*phi(x, y, z, t) + a_g(x, y, z, t)*rho_v(x, y, z, t)), f_ice(x, y, z, t) - w_wt(x, y, z, t)*(phi(x, y, z, t) + delta_a*phi_c(x, y, z, t)*rho_v(x, y, z, t)/rho_i), f_gas(x, y, z, t) - w_wt(x, y, z, t)*(1 - phi_c(x, y, z, t)), rho_i*f_ice(x, y, z, t) + rho_v(x, y, z, t)*f_gas(x, y, z, t) - m_t(x, y, z, t))
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Contract space excess in bulk ice | Kept in the result: $f_i+f_g-1\le\delta_a\rho_v/\rho_i\le5.3\times10^{-11}$ (S15). It cannot be removed while the contract water equals $m_t$, because $m_t>\rho_i$ in bulk ice. |
| Ice counted inside grains by the new contract | $f_i=w\phi\ge\delta_w\phi$ deep in a grain, at most $10^{-6}$ per unit grain volume. It is the water the model really stores there ($\delta_w\rho_i\phi$). It is frozen in time after the change (S12), so it does not affect conservation tests. |
| Pore-side change of the floor near walls | Kept in the result: at most $\delta_a(1-S_m)/W$, never above the S107 floor whose error is $0.16\epsilon_\rho$ (S087 S10). It is exactly 0 where $S_m=1$, so tests without grains are unchanged bit for bit. |
| Grain-side change of the contact-angle term | Relative $\delta_a^2\xi_g^2/(2W^2)=5\times10^{-11}$ (S10). |
| Gas foot at contact lines for $\theta\ne90^\circ$ | The exact equilibrium continues the ice surface into the grain tail at the angle $\theta$, not along the normal (S047 S7). The normal extension relaxes to it within the band on time $\sim\tau_\phi$. The gas per contact-line length is $O(\xi_g^2\|\cot\theta\|)$ (S047 S8), below the nominal wall. |
| Discontinuity of the extension on the medial axis of a grain | It lies at depth $\ge b_{min}/2=2.5\,\mu$m, where $S_m\le\tfrac12e^{-16.7}=3\times10^{-8}\ll\delta_w$. After the change the field there is frozen (S12) and enters nothing beyond $\delta_w$-weighted storage. |
| The bracket bound $K\approx5$ in S12 | It is an estimate. The frozen depth depends on it only logarithmically: a factor of 10 in $K$ moves it by $2.3\xi_g=0.35\,\mu$m. |

## Questions

- {'to': 'foreman', 'text': 'The normal (closest-point) extension of phi and rho_v into grains is nonlocal. It needs the signed distance d_g to the pore_mask = 1/2 contour, so it cannot be written as a local from_contract expression, and the grain_value field (now 0 for phi) cannot hold it. Should the harness compute it in its state conversion (as the main session did in brief 12.2), or should the model file gain a declared initialization step for it?'}
- {'to': 'foreman', 'text': "Any contract whose water equals the stored water m_t exactly must exceed the available space by up to delta_a rho_v/rho_i <= 5.3e-11 in bulk ice, because the a_g floor stores delta_a rho_v of vapor inside ice (S15). Options: (a) accept the new contract with this excess; (b) keep the S103 contract and its stated gap of about 1e-6, conserved only if phi stays in [0,1]; (c) change the model's a_g floor, which would touch terms the passing tests depend on. I return (a)."}
- {'to': 'foreman', 'text': 'I traced the 90-degree contact-line overshoot to the jump left by phi = 0 at grain points inside the degenerate band. At 90 degrees the S107 equations have no deep-grain drift (S6), and the continuum maximum principle holds. I could not run the 2D case, so this cause is unconfirmed until the half-disk test is rerun with the extension and the new floor.'}
- {'to': 'foreman', 'text': 'No *choice.json and no S078 answer were in inputs/; I worked from S107_model.json and the S047, S087, S091, S103 and S107 answers. f_ice now uses the unclamped phi in its rho_i part so that the water identity holds for all states. A phi outside [0,1] therefore shows up as a fraction outside its bounds instead of as lost water.'}

