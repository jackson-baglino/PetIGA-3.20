# 20261125-201254_S152_derive

Run `20261130-102655_20261125-201254_S152_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> One derivation step on the S142 model: make the residual smooth and every unknown determined at grain-surface states. Evidence: tests with no grain pass. Tests with a grain (RP_W, CA_90, FILM_90/150) stop at step 1. The first Newton update changes rho_v by 1e4-1e5 times its size. Jacobian check: phi and T_K columns match finite differences. rho_v columns match to 1e-4 when rho_v or rho_v_t is perturbed alone, but differ by 3e-2 when both are perturbed together. Suspects: (a) a Max, Min, Abs, cap or clamp in the ice-field definition or vapor storage, active near the grain, possibly coupling rho_v with rho_v_t; (b) a vapor storage or diffusion coefficient that nearly vanishes where the grain indicator is at its floor, leaving rho_v undetermined inside grains. Tasks: (1) List every non-smooth function in each F0 and F1, and say whether it is active at a flat ice layer touching a flat grain wall with gas at saturation. (2) Show which suspect explains the mismatch and the large update. (3) Replace each offending term with a smooth form, or add the minimum needed to determine every unknown inside grains. For each change, give its error bound and show exact conservation (req. 4.3), states within bounds (4.8), and no gas layer or ice in the grain (4.5). (4) Show that the no-grain equations stay identical to S142. (5) Give every new length or coefficient its bounds, value rule and mesh rule. Use only names that S142, S139 or S135 define, or that you define here.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $P_m$ | aux field from S142: grain geometry, 1 in the pore and 0 in a grain | 1 | 1 | introduced |
| $S_g$ | clamped pore indicator min(max(P_m,0),1) (S135 S1, S142) | 1 | 1 | introduced |
| $F_{wet}$ | wetting term of the phi equation; its floor is now weighted by S_g (change C1) | 1 | 1e-05 | introduced |
| $\phi$ | ice phase field (S142 field) | 1 | 0.5 | introduced |
| $\rho_v$ | vapor density per unit gas volume (S142 field) | $\mathrm{kg\,m^{-3}}$ | 2e-06 | introduced |
| $T_K$ | temperature in kelvin (S142 field) | $\mathrm{K}$ | 200 | introduced |
| $W$ | ice-gas interface width, W = h_m (S142) | $\mathrm{m}$ | 1.5e-07 | introduced |
| $h_m$ | mesh spacing (S142); for p = 2 the half-width of the wall band, p h/2, equals h_m | $\mathrm{m}$ | 1.5e-07 | introduced |
| $\cos\theta$ | cosine of the Young contact angle (S142) | 1 | 0 | introduced |
| $\delta_a$ | gas-factor floor, 1e-5 (S142) | 1 | 1e-05 | introduced |
| $\delta_w$ | storage-weight floor and ramp width, 1e-6 (S142) | 1 | 1e-06 | introduced |
| $\mathbf J_g$ | grain vapor-conductance flux (change C2); components J_gx, J_gy, J_gz | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-12 | introduced |
| $J_{g,y}$ | y component of J_g | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-12 | introduced |
| $J_{g,z}$ | z component of J_g | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-12 | introduced |
| $\epsilon_g$ | new numerical coefficient: grain vapor conductance relative to D_v (bounds in S17 to S19) | 1 | 0.0017 | introduced |
| $D_v(T_K)$ | vapor diffusivity in air, D_wa0 (T_K/T_wa0)^n_wa (S142) | $\mathrm{m^{2}\,s^{-1}}$ | 1.1e-05 | introduced |
| $\mathbf J$ | S142 water flux per gas-weighted area (components J_x, J_y, J_z) | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 3e-09 | introduced |
| $J_y$ | y component of the S142 flux | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 3e-09 | introduced |
| $J_z$ | z component of the S142 flux | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 3e-09 | introduced |
| $\dot m$ | S142 F0 of the water equation | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 1e-06 | introduced |
| $\dot e$ | S142 F0 of the energy equation | $\mathrm{W\,m^{-3}}$ | 1 | introduced |
| $k_v$ | S142 thermal conductivity | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1 | introduced |
| $L_{sub}$ | latent heat of sublimation (S142) | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $\rho_i$ | ice density (S142) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $\rho_{vs}(T_K)$ | saturation vapor density over flat ice (S142) | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $\tau_{S041}(T_K)$ | S142 relaxation time; tau_phi = tau_S041/Q_s; depends on alpha_c | $\mathrm{s}$ | 400 | introduced |
| $Q_{max}$ | largest Q_s over \|s_bar\| <= s_cap, 1.266 (computed here from S142 q_2..q_8) | 1 | 1.27 | introduced |
| $c_\phi$ | bound on tau_phi \|phi_t\| in the outer wall band: \|f'\| max + s_cap c_g/16 + max F_wet/w | 1 | 236 | introduced |
| $U_{imax}$ | largest interface supersaturation (S142); used here as the allowed relative vapor depression | 1 | 0.008 | introduced |
| $\epsilon_q$ | allowed relative flux error (S142) | 1 | 0.05 | introduced |
| $\ell_g$ | smallest grain size, 5 um (brief section 2) | $\mathrm{m}$ | 5e-06 | introduced |
| $L_s$ | largest sample length along a flux, 90 um (brief requirement 4.10) | $\mathrm{m}$ | 9e-05 | introduced |
| $s_{cap}$ | tilt clip 0.5 (S142) | 1 | 0.5 | introduced |
| $c_g$ | the 30 of g_tl (S142) | 1 | 30 | introduced |
| $w$ | pore storage weight (S142) | 1 | 1 | introduced |
| $a_s$ | gas share with the delta_a floor (S142) | 1 | 0.5 | introduced |
| $\phi_e$ | stored ice content (S142) | 1 | 0.5 | introduced |
| $\phi_e'$ | d phi_e/d phi (S142) | 1 | 1 | introduced |
| $\lambda$ | stored-ice map scale (S142) | 1 | 1 | introduced |
| $\kappa$ | ramp strength (S142) | 1 | 0 | introduced |
| $a$ | ramp start sigma - delta_w (S142) | 1 | 1 | introduced |
| $\sigma$ | max(S_g, delta_w) (S142) | 1 | 1 | introduced |
| $G_{lim}$ | growth limiter (S142) | $\mathrm{s^{-1}}$ | 0 | introduced |
| $\bar s$ | clipped tilt (S142) | 1 | 0 | introduced |
| $\tau_\phi$ | phase-field relaxation time (S142) | $\mathrm{s}$ | 400 | introduced |
| $s_h$ | time-integrator shift, d(rho_v_t)/d(rho_v) in the Jacobian | $\mathrm{s^{-1}}$ | 1e+03 | introduced |
| $u$ | position in the outer half of the wall band, scaled by h: S_g = u^2/2 and \|grad P_m\| = u/h for p = 2 | 1 | 0.5 | introduced |
| $q$ | grain-side water demand rho_i phi_e' \|phi_t\| in the slab estimate | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 1e-05 | introduced |
| $\ell_b$ | thickness of the outer wall band, p h/2 = h_m | $\mathrm{m}$ | 1.5e-07 | introduced |
| $\Delta\rho_v$ | vapor-density depression in the slab estimate or Newton update | $\mathrm{kg\,m^{-3}}$ | 1e-09 | introduced |
| $\epsilon_{lo}$ | lower bound on eps_g | 1 | 0.00055 | introduced |
| $\epsilon_{hi}$ | upper bound on eps_g | 1 | 0.0028 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from $-80$ to $0\,^\circ$C with differences of order 1 K; $\alpha_c\in[10^{-4},1]$, $\theta\in[20^\circ,160^\circ]$ (given).
- **A2.** A2: As in S135 A2 and S142 A2: $P_m$ is the $p=2$ B-spline of control values in $\{0,1\}$. At a flat wall the outer half of the band has $S_g=u^2/2$, $\|\nabla P_m\|=u/h$, and half-width $ph/2=h_m$.
- **A3.** A3: As in S139 A4: storage rates use the clamp-inactive chain rule, which is exact for $\phi\in[0,1]$.
- **A4.** A4: The outer-band rate bound uses only the local terms of $R_\phi$; the term $W^2\nabla\cdot(S_g\nabla\phi)/w$ is taken as small because the extended grain field has $\nabla\phi\cdot\mathbf n\approx0$ (brief section 12, item 2).
- **A5.** A5: The allowed vapor depression from grain-side demand is $U_{imax}\rho_{vs}$, the largest physical interface supersaturation in a simulation.
- **A6.** A6: The leak tolerance is the S087 flux tolerance $\epsilon_q$, applied to a series grain of the smallest size $\ell_g=5\,\mu$m in a sample of length $L_s=90\,\mu$m.

## Derivation

### S1. Inventory of non-smooth functions

I parse every F0 and F1 of S142 and follow each function to the Min, Max and Abs inside it. Seven functions carry them: $S_g$ and $\sigma$ (geometry only), $\phi_e$ and $\phi_e'$ (ramp in $\phi$), $a_s$ (clamp in $\phi_e/w$), $G_{lim}$ (three Max: in $\rho_v$ and in $\partial_t\phi$), and $\bar s$ (clip of $\lambda_cU_s$). No Abs is present.

$$
\phi:\{S_g,G_{lim},\bar s\};\quad \rho_v,T_K:\{S_g,\sigma,\phi_e,\phi_e',a_s\};\quad F_1:\{S_g,\sigma,\phi_e,a_s\}
$$

*Uses:* given. *Operation:* token scan of the S142 model file, with transitive function dependencies. *Checked by:* `check_s1` in `scratch/check.py`: phi.F0 ['G_lim','S_g','s_bar'] ; phi.F1x ['S_g'] ; rho_v.F0 ['S_g','a_s','dphi_e','phi_e','sig_g'] ; rho_v.F1x ['S_g','a_s','phi_e','sig_g'] ; T_K same as rho_v

### S2. Which kinks are active at ice on a wall

I evaluate each Min/Max argument across a flat ice layer ($\phi=1$, extended into the grain) on a flat wall, and in pore gas and the pore interface, with $\rho_v=\rho_{vs}$ and $\partial_t\phi=0$. On the unknowns, only three sit at a kink: $\max(\partial_t\phi,0)$ in $G_{lim}$, which multiplies a factor that is exactly 0 near saturation; the ramp of $\phi_e$ at $S_g=1$, multiplied by $\kappa=0$; and $\max(1-\phi_e/w,0)$ in $a_s$ wherever $\phi=1$, a kink in $\phi$ only. $\bar s$ and $\max(\rho_v,\rho_{fl})$ are inactive. The kinks of $S_g$ and $\sigma$ act on the input $P_m$, not on unknowns.

$$
\text{at kink: }\max(\partial_t\phi,0)\cdot0,\ \ \kappa\,R_\delta|_{S_g=1}=0,\ \ \max(1-\phi_e/w,0)|_{\phi=1};\quad \bar s=1.6\times10^{-14},\ G_{lim}=0
$$

*Uses:* S1. *Operation:* numeric evaluation of each kink argument at 9 points of the flat-wall state (T = 263.15 K). *Checked by:* `check_s1` in `scratch/check.py`: G_lim Max(0,phi_t) at kink at all 9 points; G_lim Max(0, eps_v rho_vs/Max - 1) and Max(rho_fl,rho_v): none; s_bar: none; a_s Max(0,1-phi_e/w) at kink where phi=1; phi_e ramp at kink only at pore-side u=0 where kap = 0.0; G_lim at saturation 0.0

### S3. rho_v_t enters linearly, without a kink

Every F0 is linear in $\partial_t\rho_v$, and its coefficient $wa_s$ depends on $\phi$ and $P_m$ only. The mixed derivative in $\rho_v$ and $\partial_t\rho_v$ is zero, and no F1 contains $\partial_t\rho_v$. So no Max, Min or clamp couples $\rho_v$ with $\partial_t\rho_v$. Kinks in $\rho_v$ alone are inactive (S2), and the single-variable columns match. Suspect (a) is therefore excluded.

$$
\frac{\partial^2F_0}{\partial(\partial_t\rho_v)^2}=0,\quad \frac{\partial^2F_0}{\partial\rho_v\,\partial(\partial_t\rho_v)}=0,\quad \frac{\partial\dot m}{\partial(\partial_t\rho_v)}=wa_s(\phi,P_m)
$$

*Uses:* S1, S2. *Operation:* symbolic differentiation of the fully substituted F0 and F1. *Checked by:* `check_s2` in `scratch/check.py`: ('phi', True, True, False, []) ; ('rho_v', True, True, False, ['phi']) ; ('T_K', True, True, False, ['phi'])

### S4. Water balance inside a grain is a pointwise ODE

Where $S_g=0$, the flux $S_g\mathbf J$ vanishes identically. The water equation $\dot m=0$ then ties $\rho_v$ to grain-side $\phi$ with the tiny storage $wa_s$ as divisor. This is suspect (b) in exact form.

$$
\partial_t\rho_v=-\frac{(\rho_i-(1-\delta_a)\rho_v)\,\phi_e'\,\partial_t\phi}{w\,a_s}
$$

*Uses:* S3. *Operation:* set $S_g=0$ in $\dot m+\nabla\cdot(S_g\mathbf J)=0$ and solve for $\partial_t\rho_v$. *Checked by:* `check_s3` in `scratch/check.py`: rho_v_t + (rho_i-(1-da)rho_v)phi_e'phi_t/(w a_s) = 0

### S5. Grain-side storage identities

On the piece $\phi\ge a+\delta_w$ of the S139 map, which holds for extended ice in a grain, the slope and the remaining gas room share the factor $\lambda(1-\kappa)$. Deep in a grain this factor is $\tfrac34\delta_w$. So $wa_s=\delta_aw+(1-\delta_a)\lambda(1-\kappa)(1-\phi)$ is of order $\delta_w$, as is $\phi_e'$.

$$
\phi_e'=\lambda(1-\kappa),\quad w-\phi_e=\lambda(1-\kappa)(1-\phi),\quad \lambda(1-\kappa)\big|_{S_g=0}=\tfrac34\delta_w+O(\delta_w^2)
$$

*Uses:* S4. *Operation:* substitution of the S142 map on its linear piece; series in $\delta_w$. *Checked by:* `check_s3` in `scratch/check.py`: phi_e(1)-w = 0 ; (w-phi_e) - lam(1-kap)(1-phi) = 0 ; phi_e' - lam(1-kap) = 0 ; deep-grain slope 3*delta_w/4

### S6. Size of the Newton update in a grain

Substituting S5 into S4 for one Newton step with increment $\Delta\phi$ gives the relative change of $\rho_v$. The factor $\rho_i/\rho_{vs}$ is $1.9\times10^5$ to $1.5\times10^9$, and under extended ice it gains $1/(1-\phi+\tfrac43\delta_a)$. A change by $10^4$ to $10^5$ times $\rho_v$ needs only $\Delta\phi\approx3\times10^{-7}$ to $3\times10^{-6}$ at 263 K. This explains the observed update.

$$
\frac{|\Delta\rho_v|}{\rho_v}\simeq\frac{\rho_i\,|\Delta\phi|}{\rho_v\,(1-\phi+\tfrac43\delta_a)}
$$

*Uses:* S4, S5. *Operation:* substitution of S5 into S4, with $\rho_v\ll\rho_i$. *Checked by:* `check_s4` in `scratch/check.py`: T=263.15: amplification at phi->1 = 3.22e+10, dphi for 1e4..1e5: 3.1e-07..3.1e-06 ; T=193.15: 1.12e+14 ; T=273.15: 1.42e+10

### S7. Combined Jacobian column and the finite-difference mismatch

When $\rho_v$ and $\partial_t\rho_v$ are perturbed together, the column of a grain row is the sum of $s_hwa_s$ and $-(1-\delta_a)\phi_e'\partial_t\phi$. These are two $O(\delta_w)$ numbers of opposite sign wherever grain-side ice grows. A finite difference with absolute error $10^{-4}$ of each part has relative error $10^{-4}(|c_1|+|c_2|)/|c_1+c_2|$. The value 3e-2 corresponds to a cancellation to 1/300. The same near-zero pivot produces the large update of S6.

$$
\frac{d\dot m}{d\rho_v}=s_hwa_s-(1-\delta_a)\phi_e'\partial_t\phi,\qquad \frac{(|c_1|+|c_2|)}{|c_1+c_2|}=\frac{3\times10^{-2}}{10^{-4}}=300
$$

*Uses:* S4, S5. *Operation:* derivative of $\dot m$ in $\rho_v$ with $\partial_t\rho_v=s_h(\rho_v-\rho_v^{old})$. *Checked by:* `check_s3` in `scratch/check.py`: combined column - (s w a_s - (1-da) phi_e' phi_t) = 0 ; check_s4: needs (|c1|+|c2|)/|c1+c2| = 300.0

### S8. What drives grain-side phi

Deep in a grain ($S_g=0$, $\nabla P_m=0$), the S142 phase-field equation keeps only storage, $G_{lim}$ and the floor of $F_{wet}$. The floor moves $\phi$ toward 1 or 0 at rate $\sqrt2\delta_a/\delta_w=14$ times $\cos\theta/\tau_\phi$, which is fast. In the outer wall band, $F_{wet}/w$ reaches $250|\cos\theta|$ (S16). Together with S4, these are the sources that the vapor cannot supply.

$$
\delta_w\tau_\phi(\partial_t\phi+G_{lim})=\sqrt2\cos\theta\,\delta_a\,\phi(1-\phi)\ \Rightarrow\ \partial_t\phi\approx14.1\cos\theta\,\phi(1-\phi)/\tau_\phi
$$

*Uses:* given. *Operation:* substitution $S_g=0$, $\nabla P_m=0$ into the S142 $\phi$ equation. *Checked by:* none (Direct substitution in the S142 F0 of phi; the arithmetic is sqrt(2)*1e-5/1e-6 = 14.14.)

### S9. Change C1: wetting floor weighted by S_g

I weight the regularizing floor of $|\nabla P_m|$ by $S_g$. In the pore it is unchanged, and deep in a grain $F_{wet}$ becomes exactly 0. It is a coefficient in the input only, so it adds no kink in the unknowns. The change is at most $\tfrac{\sqrt2}{4}|\cos\theta|\delta_a(1-S_g)\le3.5\times10^{-6}$.

$$
F_{wet}=\sqrt2W\cos\theta\,\phi(1-\phi)\sqrt{|\nabla P_m|^2+S_g^2\delta_a^2/W^2},\quad |\Delta F_{wet}|\le\tfrac{\sqrt2}{4}|\cos\theta|\delta_a(1-S_g)
$$

*Uses:* S8. *Operation:* replace $\delta_a^2/W^2$ by $S_g^2\delta_a^2/W^2$ under the root. *Checked by:* `check_s5` in `scratch/check.py`: pore identity True ; deep-grain F_wet = 0 ; max [Delta sqrt]/[b(1-S_g)] = 1.0 ; bound sqrt2/4 delta_a = 3.54e-06

### S10. Deep-grain phi is frozen

With C1, the deep-grain equation is $\delta_w\tau_\phi(\partial_t\phi+G_{lim})=0$, with $G_{lim}=g\max(\partial_t\phi,0)$ and $g\ge0$. Its only root is $\partial_t\phi=0$. The extended (or filled) grain field therefore stays in place for all time, and the S4 source vanishes there.

$$
\partial_t\phi+g\max(\partial_t\phi,0)=0,\ g\ge0\ \Rightarrow\ \partial_t\phi=0
$$

*Uses:* S9. *Operation:* root of $x+g\max(x,0)=0$ for $g\ge0$. *Checked by:* `check_s5` in `scratch/check.py`: deep grain: roots of phi_t + G_lim(phi_t) = 0 for g in {0,0.5,10,1e6}: {0.0}

### S11. Change C2: grain vapor conductance

To determine $\rho_v$ where $S_g\mathbf J$ vanishes, I add a small vapor flux weighted by $1-S_g$. I add it to the water flux, and $L_{sub}$ times it to the energy flux. The grain block of the $\rho_v$ equation then becomes elliptic, with rate $\epsilon_gD_v/h^2\approx9\times10^5$ s$^{-1}$ at 193 K (for $\epsilon_g=1.7\times10^{-3}$), instead of the $s_hwa_s\ge10^{-11}s_h$ pivot.

$$
\mathbf J_g=-\epsilon_g(1-S_g)D_v\nabla\rho_v,\quad \dot m+\nabla\cdot(S_g\mathbf J+\mathbf J_g)=0,\quad \dot e-\nabla\cdot\big(k_v\nabla T_K-L_{sub}(S_g\mathbf J+\mathbf J_g)\big)=0
$$

*Uses:* S4, S7. *Operation:* add $\mathbf J_g$ to $F_1$ of the water and energy equations. *Checked by:* `check_units` in `scratch/check.py`: J_g kg/m^2/s ; div J_g kg/m^3/s = dm_dt: True ; L_sub J_g and k grad T both W/m^2: True

### S12. Exact conservation (req. 4.3)

C2 enters only $F_1$, and with the same latent factor in both equations, so $\int m_t$ and $\int e_t$ change only by boundary fluxes, which vanish in a closed sample. C1 changes only the $\phi$ equation. Since $\dot m=\partial_tm_t$ and $\dot e=\partial_te_t$ for any $\phi(t)$, conservation is unaffected.

$$
\frac{d}{dt}\!\int m_t\,dV=-\!\oint(S_g\mathbf J+\mathbf J_g)\cdot\mathbf n\,dA=0,\quad \frac{d}{dt}\!\int e_t\,dV=0
$$

*Uses:* S9, S11. *Operation:* integrate over a closed domain (divergence theorem). *Checked by:* `check_s6` in `scratch/check.py`: integral of d(flux)/dx over (0,L) = -q(0) + q(L) (zero when the normal flux vanishes at 0 and L)

### S13. States within bounds (req. 4.8)

$F_{wet}$ still carries $\phi(1-\phi)$, so the S135 S10 invariance of $[0,1]$ holds unchanged. At an interior minimum of $\rho_v$, $-\nabla\cdot\mathbf J_g=\epsilon_g(1-S_g)D_v\nabla^2\rho_v\ge0$, so C2 cannot create a negative $\rho_v$. Deep in a grain, with $\partial_t\phi=0$ (S10), $\rho_v$ obeys $wa_s\partial_t\rho_v=\nabla\cdot(\epsilon_gD_v\nabla\rho_v)$. It therefore stays between the bounding pore values, $0\le\rho_v\le\rho_i$.

$$
-\nabla\cdot\mathbf J_g\big|_{\nabla\rho_v=0}=\epsilon_g(1-S_g)D_v\nabla^2\rho_v\ge0,\qquad F_{wet}|_{\phi\in\{0,1\}}=0
$$

*Uses:* S10, S11. *Operation:* maximum principle at an interior minimum ($\nabla\rho_v=0$). *Checked by:* `check_s6` in `scratch/check.py`: -div J_g at a point with drho_v/dx = 0: 0 (only the second-derivative term remains) ; check_s5: F_wet(phi=0), F_wet(phi=1): 0 0

### S14. No gas layer, no ice entering grains (req. 4.5)

Neither change touches $\phi_e$, $a_s$, $f_{ice}$ or $f_{gas}$, so the S139 S6 bound $f_{gas}\le\tfrac32\delta_w$ under ice holds as before. C1 strengthens it: deep-grain $\phi$ can no longer drift (S10). With $\cos\theta<0$, that drift would have pulled the extended $\phi$ below $S_g$ and opened gas. Grain ice stays $f_{ice}\le w=\delta_w$. C2 moves vapor only, and the grain gas room stays at the $\delta_w$ floor.

$$
f_{gas}\le w-\phi_e(S_g,S_g)\le\tfrac32\delta_w,\qquad f_{ice}|_{S_g=0}\le\delta_w,\qquad \partial_tf_{ice}|_{S_g=0}=0
$$

*Uses:* S9, S10, S11. *Operation:* inspection of the unchanged output maps with S10. *Checked by:* none (No tool check: the output maps are the S142 ones unchanged (S139 S6 checked there), and S10 is checked in check_s5.)

### S15. Vapor depression that the leak must keep small

The remaining grain-side demand sits in the outer wall band, of thickness $\ell_b=ph/2=h$. There $S_g\mathbf J$ is negligible, and $\mathbf J_g$ must carry the demand to the pore. For a slab with uniform demand $q$, no flux on the grain side and $\rho_v$ held at the pore side, the largest depression follows.

$$
\Delta\rho_v=\frac{q\,\ell_b^2}{2\epsilon_gD_v},\qquad q=\rho_i\phi_e'|\partial_t\phi|
$$

*Uses:* S11. *Operation:* solve $\epsilon_gD_vu''=q$, $u'(0)=0$, $u(\ell_b)=0$. *Checked by:* `check_s7` in `scratch/check.py`: u(0) = -ell**2*q/(2*D_v*epsilon_g)

### S16. Bound on the outer-band demand

In the outer band ($S_g\le\tfrac12$, $\phi\ge S_g$), $\phi_e'\le2\delta_w$. The rate is bounded by the local terms of $R_\phi$ divided by $w\tau_\phi$: $|f'|\le\sqrt3/9$, $\lambda_cg'|U|\le s_{cap}c_g/16$, and $F_{wet}/w\le|\cos\theta|W/(4h\sqrt{\delta_w})=250|\cos\theta|$ for the $p=2$ profile $S_g=u^2/2$. With $\tau_\phi\ge\tau_{S041}/Q_{max}$, this gives the demand bound.

$$
q\le2\rho_i\delta_w\frac{c_\phi Q_{max}}{\tau_{S041}},\quad c_\phi=\frac{\sqrt3}{9}+\frac{s_{cap}c_g}{16}+\frac{|\cos\theta|W}{4h_m\sqrt{\delta_w}}
$$

*Uses:* S8, S15. *Operation:* maximization over $u\in[0,1]$ and over the band. *Checked by:* `check_s8` in `scratch/check.py`: max_u F_wet/(w|cos|) = 250.0 = W/(4h sqrt(delta_w)) ; max phi_e'/delta_w on S_g<=1/2 = 1.999998 ; c_phi(20 deg) = 236.053, (90 deg) = 1.130 ; Q_s max = 1.2660

### S17. Lower bound on eps_g

Using S16 in S15, with the leak weight $1-S_g\ge\tfrac12$ there, I require the depression to stay below the largest physical supersaturation, $\Delta\rho_v\le U_{imax}\rho_{vs}$. The worst case is $\alpha_c=1$, $T=193$ K and $\theta=20^\circ$ or $160^\circ$: $\epsilon_{lo}=5.5\times10^{-4}$ at $h=0.15\,\mu$m. In the limit $h=W\to0$, it rises to $1.02\times10^{-3}$ and no further.

$$
\epsilon_g\ge\epsilon_{lo}=\frac{2\rho_i\delta_wc_\phi Q_{max}h_m^2}{D_v\,U_{imax}\,\rho_{vs}\,\tau_{S041}},\qquad \max\epsilon_{lo}=5.5\times10^{-4}\ (h_m),\ 1.02\times10^{-3}\ (h\to0)
$$

*Uses:* S15, S16. *Operation:* substitution of S16 into S15 with $\ell_b=h_m$ and $1-S_g\ge1/2$; maximum over the brief's ranges. *Checked by:* `check_s8` in `scratch/check.py`: eps_lo at alpha=1: 5.500e-04 (193 K) ... 2.968e-04 (273 K); max over ranges 5.500e-04 ; limit h=W->0: 1.018e-03

### S18. Upper bound on eps_g

The leak lets vapor pass through grains, which is unphysical. Through a grain of size $\ell_g$ in series in a sample of length $L_s$, the leaked flux relative to the pore flux scale is $\epsilon_gL_s/\ell_g$. I require this to be at most the S087 flux tolerance $\epsilon_q$, using the smallest grain (5 $\mu$m) and the longest sample (90 $\mu$m).

$$
\epsilon_g\le\epsilon_{hi}=\frac{\epsilon_q\ell_g}{L_s}=2.78\times10^{-3}
$$

*Uses:* S11. *Operation:* ratio of the series leak flux to the pore flux, set $\le\epsilon_q$. *Checked by:* `check_s8` in `scratch/check.py`: eps_hi = eps_q l_g/L_s = 2.778e-03

### S19. Value rule and mesh rule

I take the geometric mean of the mesh-independent supremum of $\epsilon_{lo}$ and $\epsilon_{hi}$, so one value serves every mesh with $h=W$ and every condition. At $h_m$ the depression is $2.6\times10^{-3}\rho_{vs}$. The series leak is 3.1% for 5 $\mu$m grains and 0.31% for 50 $\mu$m grains. No mesh rule is needed beyond S142's $W=h$: $\epsilon_g$ is a coefficient, and its lower bound holds for every $h\le W$.

$$
\epsilon_g=\sqrt{1.02\times10^{-3}\cdot2.78\times10^{-3}}=1.68\times10^{-3}\to1.7\times10^{-3}\in[\epsilon_{lo},\epsilon_{hi}]
$$

*Uses:* S17, S18. *Operation:* $\epsilon_g=\sqrt{\sup_h\epsilon_{lo}\,\epsilon_{hi}}$, rounded to two digits. *Checked by:* `check_s8` in `scratch/check.py`: value rule eps_g = 1.6815e-03 -> 1.7e-3 inside [1.018e-03, 2.778e-03]: True ; at h_m: depression/rho_vs = 2.59e-03 ; series leak 3.06e-02 (5 um), 3.06e-03 (50 um)

### S20. No-grain equations identical to S142

With $P_m\equiv1$: $S_g=1$, so the C1 floor is $\delta_a^2/W^2$ as before, and $\mathbf J_g=0$ exactly. Every F0 and F1 is the S142 one, and hence the S107 one (S142 S7).

$$
P_m\equiv1:\ F_{wet}=F_{wet}^{S142},\quad \mathbf J_g=\mathbf 0
$$

*Uses:* S9, S11. *Operation:* substitution $P_m=1$. *Checked by:* `check_s6` in `scratch/check.py`: J_g at S_g=1: 0 ; check_s5: pore identity True

## Result

$$
\Big(F_{wet}-\sqrt2W\cos\theta\,\phi(1-\phi)\sqrt{|\nabla P_m|^2+S_g^2\delta_a^2/W^2},\ \ \mathbf J_g+\epsilon_g(1-S_g)D_v\nabla\rho_v,\ \ \dot m+\nabla\cdot(S_g\mathbf J+\mathbf J_g),\ \ \dot e-\nabla\cdot\big(k_v\nabla T_K-L_{sub}(S_g\mathbf J+\mathbf J_g)\big),\ \ c_\phi-\big(\tfrac{\sqrt3}{9}+\tfrac{s_{cap}c_g}{16}+\tfrac{|\cos\theta|W}{4h_m\sqrt{\delta_w}}\big),\ \ \tfrac{2\rho_i\delta_wc_\phi Q_{max}h_m^2}{D_vU_{imax}\rho_{vs}\tau_{S041}}-\epsilon_g,\ \ \epsilon_g-\tfrac{\epsilon_q\ell_g}{L_s},\ \ \epsilon_g-1.7\times10^{-3}\Big)=0\ \text{(entries 6 and 7 are}\ \le0)
$$

Graded SymPy form:

```
(F_wet(x, y, z, t) - sqrt(2)*W*cos_theta*phi(x, y, z, t)*(1 - phi(x, y, z, t))*sqrt(Derivative(pore_mask(x, y, z), x)**2 + Derivative(pore_mask(x, y, z), y)**2 + Derivative(pore_mask(x, y, z), z)**2 + S_g(x, y, z)**2*delta_a**2/W**2), J_gx(x, y, z, t) + eps_g*(1 - S_g(x, y, z))*D_v(T_K(x, y, z, t))*Derivative(rho_v(x, y, z, t), x), J_gy(x, y, z, t) + eps_g*(1 - S_g(x, y, z))*D_v(T_K(x, y, z, t))*Derivative(rho_v(x, y, z, t), y), J_gz(x, y, z, t) + eps_g*(1 - S_g(x, y, z))*D_v(T_K(x, y, z, t))*Derivative(rho_v(x, y, z, t), z), dm_dt(x, y, z, t) + Derivative(S_g(x, y, z)*J_x(x, y, z, t) + J_gx(x, y, z, t), x) + Derivative(S_g(x, y, z)*J_y(x, y, z, t) + J_gy(x, y, z, t), y) + Derivative(S_g(x, y, z)*J_z(x, y, z, t) + J_gz(x, y, z, t), z), de_dt(x, y, z, t) - Derivative(k_v(x, y, z, t)*Derivative(T_K(x, y, z, t), x) - L_sub*(S_g(x, y, z)*J_x(x, y, z, t) + J_gx(x, y, z, t)), x) - Derivative(k_v(x, y, z, t)*Derivative(T_K(x, y, z, t), y) - L_sub*(S_g(x, y, z)*J_y(x, y, z, t) + J_gy(x, y, z, t)), y) - Derivative(k_v(x, y, z, t)*Derivative(T_K(x, y, z, t), z) - L_sub*(S_g(x, y, z)*J_z(x, y, z, t) + J_gz(x, y, z, t)), z), c_phi - (sqrt(3)/9 + s_cap*c_g/16 + sqrt(cos_theta**2)*W/(4*h_m*sqrt(delta_w))), 2*rho_i*delta_w*c_phi*Q_max*h_m**2/(D_v(T_K(x, y, z, t))*U_imax*rho_vs(T_K(x, y, z, t))*tau_S041(T_K(x, y, z, t))) - eps_g, eps_g - eps_q*l_g/L_s, eps_g - 17/10000)
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Kink of $a_s$ at $\phi=1$ ($\max(1-\phi_e/w,0)$) | It is a kink in $\phi$ only. The $\phi$ columns match finite differences, and it does not involve $\rho_v$ or $\partial_t\rho_v$ (S3). It is kept unchanged so that the no-grain equations remain identical to S142. Outside $[0,1]$ the chain-rule $\dot m$ differs from $\partial_tm_t$ by $(1-\delta_a)\rho_v\phi_e'\partial_t\phi$, relative size $\rho_v/\rho_i\le5\times10^{-6}$, and only during Newton overshoot. |
| $\max(\partial_t\phi,0)$ in $G_{lim}$ | At rest it sits at its kink, but it multiplies $\max(0,\epsilon_v\rho_{vs}/\rho_v-1)$, which is exactly 0 while $\rho_v>10^{-3}\rho_{vs}$. The product is then identically 0 nearby, and hence smooth. |
| Change of $F_{wet}$ by C1 | $\|\Delta F_{wet}\|\le\tfrac{\sqrt2}{4}\|\cos\theta\|\delta_a(1-S_g)\le3.5\times10^{-6}$, relative $\sim10^{-5}$ of the wall term in the band; it is zero in the pore. Kept in the result. |
| Vapor leak through grains by C2 | Relative series leak $\epsilon_gL_s/\ell_g\le3.1\times10^{-2}$ for 5 $\mu$m grains and $3.1\times10^{-3}$ for 50 $\mu$m grains. The latent heat it carries is $L_{sub}\mathbf J_g$, conserved exactly. Kept in the result. |
| Inner wall band ($S_g>1/2$) | There the regular flux $S_g a_sD_v$ is at least half the pore value under gas. Under ice, $\phi\to1$ is a fixed point and the demand vanishes. Not covered by the S17 bound; this is the S135/S139 band physics, unchanged. |
| One-dimensional slab estimate (S15) | A curved wall changes $\ell_b$ by $ph^2\kappa_g/24\le7.5\times10^{-10}$ m (S135 S2), relative $5\times10^{-3}$. The slab ignores the extra pore supply from $S_g\mathbf J$, which only lowers the depression. |

## Questions

- {'to': 'foreman', 'text': "C2 lets vapor pass through grains at a relative rate eps_g = 1.7e-3. Through a 5 um grain in series in a 90 um sample this is 3.1% of the pore flux scale (0.31% for 50 um grains). The lower bound needed to keep grain-side rho_v determined, with the depression below U_imax rho_vs, is eps_g >= 1.02e-3. Is a leak of this size acceptable for the 'transport through grains' tests, or should the next step instead reduce the outer-band demand (for example by capping the F_wet/w drive, 250\|cos theta\|, which sets the lower bound)?", 'options': ['Accept eps_g = 1.7e-3', 'Derive a smaller demand first, then lower eps_g', 'Use eps_g at the lower bound, 1.02e-3']}
- {'to': 'foreman', 'text': "S7 explains the 3e-2 mismatch as cancellation between s_h w a_s and -(1-delta_a) phi_e' phi_t in grain rows. To confirm it, the Jacobian test could print these two parts at the rows where the combined rho_v column fails. A ratio (\|c1\|+\|c2\|)/\|c1+c2\| near 300 confirms it."}
- {'to': 'foreman', 'text': 'The kink of a_s at phi = 1 (max(1 - phi_e/w, 0)) is active wherever ice is present. It is left unchanged because it does not explain the evidence and the no-grain equations must stay identical. If Newton later stalls at phi near 1, it is the next candidate for a smooth form.'}

