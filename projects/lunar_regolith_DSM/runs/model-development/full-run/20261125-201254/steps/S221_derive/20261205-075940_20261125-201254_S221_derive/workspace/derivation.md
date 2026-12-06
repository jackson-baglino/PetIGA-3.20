# 20261125-201254_S221_derive

Run `20261205-075940_20261125-201254_S221_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> One operation, from the S202 model and S200: derive the bound on the vapor conductance inside the grains, i.e. the grain flux J_c and its coefficient, including the smoothed-indicator band where it applies. The goal is that steady vapor flux through a grain 5 µm thick (the smallest grain of brief section 2) in a 100 µm column stays below 1e-3 of the free-gas flux for the same imposed vapor-density difference, at every temperature from -80 °C to 0 °C. Evidence: locked test RP_D_5um failed on exactly this leak; RP_D_series (40 µm grain) passed because the thicker grain hid it. The user's ruling (2026-12-01): grains are impermeable to vapor, and any conductance inside a grain is only a numerical device. Count the flux carried through the diffuse grain-surface band on both sides of the grain, not only through the grain core. Then state the new value or rule, and show it keeps the vapor equation well posed (no zero-storage, zero-flux degeneracy, solver stays conditioned). Show it does not disturb what already passes: no-flux at the grain wall, the contact tests (RP_FILM, RP_CORE, RP_CL), and exact conservation of stored water. Change nothing else in the model. If the bound cannot be met with the current design, say so and name the term at fault.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\epsilon_c$ | numerical grain vapor conductance weight in J_c (S177/S202 parameter); a numerical device only (user ruling 2026-12-01), not a length | 1 | 1e-05 | introduced |
| $r_{max}$ | allowed ratio of the steady flux through the grain column to the free-gas flux for the same vapor-density difference (work order: 1e-3) | 1 | 0.001 | introduced |
| $l_g$ | grain thickness along the column, measured as the length where S_g < 1/2; equals n h_m for a grain of n zero control values of pore_mask | $\mathrm{m}$ | 5e-06 | introduced |
| $h_m$ | mesh spacing (S202 parameter, 1.5e-7 m), equal to W | $\mathrm{m}$ | 1.5e-07 | introduced |
| $L_c$ | length of the test column (work order: 100 um) | $\mathrm{m}$ | 0.0001 | introduced |
| $r_b$ | leak ratio: steady water flux through the column with the grain divided by the free-gas flux D_v Delta rho / L_c | 1 | 0.0002 | introduced |
| $I_g(\epsilon_c)$ | dimensionless resistance of the grain-side half of one band, int_0^1 ds/(eps_c + (1-eps_c) s^2/2) = arctan(sqrt(b/eps_c))/sqrt(eps_c b), b = (1-eps_c)/2 | 1 | 700 | introduced |
| $I_p(\epsilon_c)$ | dimensionless resistance of the pore-side half of one band, int_0^1 du/(1 - b u^2) = artanh(sqrt b)/sqrt b, b = (1-eps_c)/2 | 1 | 1.25 | introduced |
| $\delta_a$ | gas-factor floor of the S202 model (1e-5); the existing smallest vapor conductance of the model (pore under ice) | 1 | 1e-05 | introduced |
| $J_{c,x}$ | x component of the grain vapor flux | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-14 | introduced |
| $J_{c,y}$ | y component of the grain vapor flux | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-14 | introduced |
| $J_{c,z}$ | z component of the grain vapor flux | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-14 | introduced |
| $S_g$ | clamped pore indicator Min(Max(pore_mask,0),1), a p=2 B-spline of control values in {0,1} | 1 | 1 | introduced |
| $D_v(T_K)$ | vapor diffusivity in air at 1 atm, D_wa0 (T_K/T_wa0)^n_wa (parameters.json law) | $\mathrm{m^{2}\,s^{-1}}$ | 1e-05 | introduced |
| $\rho_v$ | vapor density per unit gas volume (field) | $\mathrm{kg\,m^{-3}}$ | 1.8e-06 | introduced |
| $T_K$ | temperature in kelvin (field) | $\mathrm{K}$ | 200 | introduced |
| $k_e$ | dimensionless water conductance of the gas-filled column, S_g + eps_c (1 - S_g) | 1 | 1 | introduced |
| $J_w$ | x component of the physical water flux S_g J + J_c in the 1D column | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-09 | introduced |
| $J_0$ | free-gas flux D_v Delta rho / L_c for the same imposed vapor-density difference | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-09 | introduced |
| $\Delta\rho_v$ | imposed vapor-density difference across the column | $\mathrm{kg\,m^{-3}}$ | 1e-09 | introduced |
| $R_t$ | equivalent free-gas length of the column, int_0^L dx/k_e | $\mathrm{m}$ | 0.47 | introduced |
| $s$ | distance from the edge of the grain core (where S_g first leaves 0) in units of h_m | 1 | 1 | introduced |
| $n$ | number of consecutive zero control values of pore_mask across the grain | 1 | 33 | introduced |
| $a_s$ | gas share in the pore flux, delta_a + (1-delta_a) g_c (S202) | 1 | 1 | introduced |
| $\lambda_{min}$ | smallest eigenvalue of the water conductance tensor divided by D_v | 1 | 1e-05 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; the temperature range and conditions of the brief (given).
- **A2.** A2: The test column is 1D in effect: a grain of thickness $l_g$ spans the full cross-section of a column of length $L_c=100\,\mu$m, at uniform temperature, with no ice ($\phi=0$), and a vapor-density difference imposed at the two ends.
- **A3.** A3: As in S202 L4, $P_m$ is the $p=2$ B-spline of nodal control values in $\{0,1\}$ on the S202 mesh $h_m=0.15\,\mu$m. A 5 $\mu$m grain is $n=33$ or 34 zero controls, and its thickness is measured on the $S_g=1/2$ level set ($l_g=nh_m$).
- **A4.** A4: The only change is the value of $\epsilon_c$ (from $10^{-4}$ to $\delta_a=10^{-5}$). The form of $\mathbf J_c$ and every other term of S202 stay as they are.

## Derivation

### S1. The water flux of the S202 model

The leak runs through the water flux of the vapor equation. In S202 this flux is the pore flux $S_gJ$ plus the grain flux $\mathbf J_c$, and $\epsilon_c$ appears only in $\mathbf J_c$. Both terms are in kg m$^{-2}$ s$^{-1}$.

$$
\mathbf J_w=S_g\mathbf J+\mathbf J_c,\quad \mathbf J=-\frac{D_v}{T_K}\big(a_s\nabla(\rho_vT_K)+(1-a_s)\nabla\phi\,G_n\big),\quad \mathbf J_c=-\epsilon_c(1-S_g)D_v\frac{\nabla(\rho_vT_K)}{T_K}
$$

*Uses:* given. *Operation:* transcription of S202 Jw, J, Jc. *Checked by:* `check_s1` in `scratch/check.py`: J_c units: kilogram / meter ** 2 / second ; S_g J units: kilogram / meter ** 2 / second

### S2. Gas-filled isothermal column: one conductance

In the vapor-through-grain test there is no ice ($\phi=0$, an exact solution in band and grain, S200 S7), so $B_c=0$, $g_c=1$ and $a_s=1$. The $G_n$ term carries $(1-a_s)=0$. At uniform $T_K$, $\nabla(\rho_vT_K)/T_K=\nabla\rho_v$. The flux is then a scalar conductance times $-D_v\,\partial_x\rho_v$.

$$
J_w=-k_e D_v\frac{d\rho_v}{dx},\qquad k_e=S_g+\epsilon_c(1-S_g)
$$

*Uses:* S1, A1. *Operation:* substitution $\phi=0$, $\nabla T_K=0$. *Checked by:* `check_s2` in `scratch/check.py`: a_s at phi=0: 1 ; J_w/(-D_v drho/dx) = -S_g*epsilon_c + S_g + epsilon_c

### S3. Steady series flux and the leak ratio

At steady state with $A_v\partial_t\rho_v=0$ the 1D divergence gives $J_w$ constant. Dividing by $k_eD_v$ and integrating over the column gives the flux for an imposed $\Delta\rho_v$. Dividing by the free-gas flux $J_0=D_v\Delta\rho_v/L_c$ gives the leak ratio.

$$
r_b=\frac{J_w}{J_0}=\frac{L_c}{R_t},\qquad R_t=\int_0^{L_c}\frac{dx}{k_e(x)}
$$

*Uses:* S2. *Operation:* integrate $d\rho_v/dx=-J_w/(D_vk_e)$ over $(0,L_c)$; divide by $J_0$. *Checked by:* `check_s3` in `scratch/check.py`: J = D_v*Delta_rho/Integral(1/k(x), (x, 0, L)) ; r = J/J_0 = L/Integral(1/k(x), (x, 0, L))

### S4. The smoothed indicator across a grain: core and two bands

$S_g$ is the $p=2$ B-spline of control values $P_j\in\{0,1\}$ (S202 L4). For a grain of $n$ zero controls, $S_g<1/2$ on exactly $l_g=nh_m$, and $S_g=0$ only on the core of length $(n-2)h_m$. On each side a band of two elements follows: $S_g=s^2/2$ on the grain side ($0<s<1$) and $1-(2-s)^2/2$ on the pore side ($1<s<2$). So each side gives up one element of the core to the band.

$$
S_g(s)=\begin{cases}s^2/2,&0\le s\le1\\1-(2-s)^2/2,&1\le s\le2\end{cases},\qquad |\{S_g<\tfrac12\}|=l_g=nh_m,\quad |\{S_g=0\}|=l_g-2h_m
$$

*Uses:* S3, given. *Operation:* evaluation of the quadratic B-spline sum $\sum_jP_jN_j$. *Checked by:* `check_s4` in `scratch/check.py`: n = 33 controls: length S_g<1/2 = 33.0000 h (n h = 33 h); length S_g=0 = 30.9998 h ((n-2)h = 31 h); max |S_g - s^2/2| on 0<s<1: 2.4e-04 ; max |S_g - (1-(2-s)^2/2)| on 1<s<2: 2.4e-04 (sampling-grid resolution of the core edge)

### S5. Split the resistance into pore, core and both bands

I split $R_t$ over four regions: the pore, the core with $k_e=\epsilon_c$, and two bands, each counted in full on both sides of the grain. Each band adds a grain-side part $h_mI_g$ and a pore-side part $h_mI_p$. Every term is in m.

$$
R_t=(L_c-l_g-2h_m)+\frac{l_g-2h_m}{\epsilon_c}+2h_m\big(I_g(\epsilon_c)+I_p(\epsilon_c)\big)
$$

*Uses:* S3, S4. *Operation:* additivity of the integral over the regions of S4; substitution $x=h_ms$. *Checked by:* `check_s6` in `scratch/check.py`: eps=0.0001, l_g=4.95 um: R formula 4.666117e-02 m, R quadrature 4.666122e-02 m, rel diff 1.1e-06 ; eps=1e-05: R formula 4.653053e-01 m, R quadrature 4.653053e-01 m, rel diff 1.1e-07

### S6. Closed forms of the band integrals

With $b=(1-\epsilon_c)/2$, the grain-side integrand is $1/(\epsilon_c+bs^2)$ and the pore-side one is $1/(1-bu^2)$ with $u=2-s$. Both have elementary antiderivatives. For small $\epsilon_c$, $I_g\to\pi/\sqrt{2\epsilon_c}$, so the grain-side band resists like only $O(\sqrt{\epsilon_c})$ of the core length it replaces.

$$
I_g=\frac{\arctan\sqrt{b/\epsilon_c}}{\sqrt{\epsilon_cb}},\quad I_p=\frac{\operatorname{artanh}\sqrt b}{\sqrt b},\quad b=\frac{1-\epsilon_c}{2}
$$

*Uses:* S5. *Operation:* integration (antiderivatives checked by differentiation). *Checked by:* `check_s5` in `scratch/check.py`: eps=0.0001: I_g num 220.1551883 closed 220.1551883 ; I_p num 1.246412805 closed 1.246412805 ; eps=1e-05: I_g num 700.4849789 closed 700.4849789 ; I_p 1.246446713 ; pi/sqrt(2 eps) = 702.481 ; antiderivative checks: 0 0

### S7. The current value fails: the core term is at fault

With $\epsilon_c=10^{-4}$ and a 5 $\mu$m grain ($n=33$) in 100 $\mu$m, $r_b=2.14\times10^{-3}$, above $10^{-3}$. The S177 sharp-step estimate $1.8\times10^{-3}$ missed the $2h_m$ of core lost to the two bands and used 90 $\mu$m. The 40 $\mu$m grain gives $2.5\times10^{-4}$. This matches the evidence (RP_D_5um failed, RP_D_series passed). The term that sets the leak is the core resistance $(l_g-2h_m)/\epsilon_c$, which carries 99.9% of $R_t$.

$$
r_b(\epsilon_c=10^{-4},\,l_g=4.95\,\mu\mathrm m)=2.14\times10^{-3}>r_{max},\qquad r_b(10^{-4},\,40\,\mu\mathrm m)=2.5\times10^{-4}
$$

*Uses:* S5, S6. *Operation:* numerical evaluation of $L_c/R_t$. *Checked by:* `check_s6` in `scratch/check.py`: eps=0.0001, l_g=4.95 um: r = L/R = 2.1431e-03 ; S177 sharp formula at l=5/90: 1.7969e-03, at l=5/100: 1.9962e-03 ; evidence: eps=1e-4, 40 um grain (n=267): r = 2.515e-04 ; eps=1e-5 term shares: core 9.9934e-01, pore 2.036e-04, grain-band 4.516e-04, pore-band 8.036e-07

### S8. The ratio is the same at every temperature

The pore flux and the grain flux both carry the same factor $D_v(T_K)/T_K$. At uniform $T$ it cancels in $J_w/J_0$, so $r_b$ does not depend on temperature from $-80$ to $0\,^\circ$C. With a 1 K drop along the column, the weight $T_K/D_v$ varies by at most $4.2\times10^{-3}$ relative, which changes $r_b$ by less than that.

$$
\frac{J_w}{J_0}=\frac{D_v(T)\Delta\rho_v/R_t}{D_v(T)\Delta\rho_v/L_c}=\frac{L_c}{R_t}\quad\forall\,T\in[193.15,273.15]\,\mathrm K
$$

*Uses:* S3, S5. *Operation:* cancellation of $D_v(T)$ in the ratio; evaluation over the range. *Checked by:* `check_s9` in `scratch/check.py`: r over -80..0 C: min 2.149127e-04 max 2.149127e-04 ; max relative variation of T/D_v across a 1 K drop at 193 K: 4.183e-03

### S9. Upper bound on the grain conductance

The pore term and both band terms of $R_t$ are positive. Dropping them gives $R_t>(l_g-2h_m)/\epsilon_c$. So $r_b\le r_{max}$ holds whenever $\epsilon_c$ is at most the bound below: an explicit, conservative bound that counts the core lost to both bands. For $l_g=4.95$ $\mu$m it is $4.65\times10^{-5}$; the exact root of $L_c/R_t=r_{max}$ is $4.66\times10^{-5}$.

$$
\epsilon_c-\frac{r_{max}(l_g-2h_m)}{L_c}\le0\ \Rightarrow\ r_b\le r_{max}
$$

*Uses:* S5, S8. *Operation:* lower bound of $R_t$ by its core term; solve for $\epsilon_c$. *Checked by:* `check_s7` in `scratch/check.py`: n=33 (l_g=4.95 um): sufficient bound 4.6500e-05 ; exact root = 4.6590e-05 ; r at sufficient bound = 9.9808e-04 ; n=34 (l_g=5.10 um): 4.8000e-05, exact 4.8092e-05 ; with l_g = 5 um exactly: 4.7000e-05

### S10. New value: eps_c = delta_a

I set $\epsilon_c=\delta_a=10^{-5}$. This is 4.65 times below the bound and gives $r_b=2.15\times10^{-4}$ for the 5 $\mu$m grain at every temperature. $\delta_a$ is the model's existing smallest vapor conductance (a pore under ice), so this value adds no new conductance contrast (S11). A smaller value would cut the leak further but raise the contrast.

$$
\epsilon_c=\delta_a=10^{-5}:\quad r_b=2.15\times10^{-4}\ (l_g=4.95\,\mu\mathrm m),\quad \frac{\epsilon_{hi}}{\epsilon_c}=4.65
$$

*Uses:* S9, S8. *Operation:* substitution $\epsilon_c=\delta_a$ into S5. *Checked by:* `check_s8` in `scratch/check.py`: eps_c = delta_a = 1e-05, n=33: r = 2.1491e-04 ; margin eps_hi/eps_c = 4.650 ; n=34: r = 2.0820e-04 ; margin 4.800

### S11. Well posed: no zero-storage, zero-flux point, and no new contrast

In the grain $A_v=0$, so the $\rho_v$ rows there are carried by the conductance alone. The conductance tensor over $D_v$ is $S_g[a_s I+(1-a_s)\nabla\phi\nabla\phi^T/N_{pr}]+\epsilon_c(1-S_g)I$. Its smallest eigenvalue is at least $S_g\delta_a+\epsilon_c(1-S_g)$, which is linear in $S_g$, so it is at least $\min(\delta_a,\epsilon_c)$. That is positive everywhere, so the rows are uniformly elliptic. With $\epsilon_c=\delta_a$ the floor is $\delta_a$, the same as before, so the conductance contrast and the conditioning of the solver do not get worse.

$$
\lambda_{min}\ge S_g\delta_a+\epsilon_c(1-S_g)\ge\min(\delta_a,\epsilon_c)=\delta_a>0
$$

*Uses:* S1, S10. *Operation:* eigenvalue lower bound of a sum of positive semidefinite tensors; minimum of a linear function on $[0,1]$. *Checked by:* `check_s10` in `scratch/check.py`: min eigenvalue of conductance/D_v (200000 random states): eps_c=1e-4: 2.096e-05 ; eps_c=delta_a: 1.042e-05 ; delta_a = 1.0e-05 ; S_g a + eps(1-S_g) at S_g=0: epsilon ; at S_g=1: a ; linear in S_g, so min over [0,1] = min(a, eps)

### S12. No-flux at the grain wall and the contact states are unchanged

$\epsilon_c$ does not appear in the $\phi$ or $q_c$ equations. So the band equation, the exact no-gas states $\phi\in\{0,1\}$ (S200 S7), their decay rates (S200 S8) and the contact angle (S200 S11) do not depend on it. At rest $\rho_vT_K$ is uniform, so $\mathbf J_c=0$ for any $\epsilon_c$. The flux into a grain is at most $r_bJ_0$, and lowering $\epsilon_c$ only lowers it.

$$
\mathbf J_c\big|_{\nabla(\rho_vT_K)=0}=0,\qquad \frac{\partial R_\phi}{\partial\epsilon_c}=\frac{\partial R_q}{\partial\epsilon_c}=0
$$

*Uses:* S1, S10, given. *Operation:* substitution of a uniform state; inspection of which residuals contain $\epsilon_c$. *Checked by:* `check_s11` in `scratch/check.py`: J_c at uniform rho_v, T_K: 0 ; d/d eps_c of phi residual: 0 (eps_c absent from F0, F1 of phi)

### S13. Exact conservation is untouched

$\mathbf J_c$ appears only inside $F_1=-\mathbf J_w$ of the water equation and inside $L_{sub}\mathbf J_w$ of the energy flux. Its integral over a closed sample therefore leaves only boundary terms, which are zero. $\int m_t\,dV$ and $\int e_t\,dV$ stay exactly conserved for any $\epsilon_c$.

$$
\frac{d}{dt}\int m_t\,dV=-\oint(S_g\mathbf J+\mathbf J_c)\cdot\mathbf n\,dA=0
$$

*Uses:* S1. *Operation:* divergence theorem over a closed domain. *Checked by:* `check_s12` in `scratch/check.py`: int_0^L dJ_c/dx dx = epsilon_c*f(0) - epsilon_c*f(L) (boundary terms only; zero for closed boundary)

### S14. Units of the bound and of the resistance

The bound is dimensionless, as $\epsilon_c$ is. Every term of $R_t$ is a length. $\mathbf J_c$ has the units of the pore flux (S1).

$$
[\epsilon_c]=\Big[\frac{r_{max}(l_g-2h_m)}{L_c}\Big]=1,\qquad [R_t]=\Big[\frac{l_g}{\epsilon_c}\Big]=[h_mI_g]=\mathrm m
$$

*Uses:* S5, S9. *Operation:* dimensional evaluation of each term. *Checked by:* `check_units` in `scratch/check.py`: eps_c - bound units: dimensionless ; R_tot terms units: meter meter meter

## Result

$$
\epsilon_c-\frac{r_{max}(l_g-2h_m)}{L_c}\le0,\quad r_b=\frac{L_c}{L_c-l_g-2h_m+\frac{l_g-2h_m}{\epsilon_c}+2h_m\big(I_g(\epsilon_c)+I_p(\epsilon_c)\big)},\quad \epsilon_c=\delta_a=10^{-5},\quad \mathbf J_c=-\epsilon_c(1-S_g)D_v(T_K)\frac{\nabla(\rho_vT_K)}{T_K}
$$

Graded SymPy form:

```
(eps_c - r_max*(l_g - 2*h_m)/L_c, r_b - L_c/(L_c - l_g - 2*h_m + (l_g - 2*h_m)/eps_c + 2*h_m*(I_g(eps_c) + I_p(eps_c))), eps_c - delta_a, Jc_x(x, y, z, t) + eps_c*(1 - S_g(x, y, z))*D_v(T_K(x, y, z, t))*Derivative(rho_v(x, y, z, t)*T_K(x, y, z, t), x)/T_K(x, y, z, t), Jc_y(x, y, z, t) + eps_c*(1 - S_g(x, y, z))*D_v(T_K(x, y, z, t))*Derivative(rho_v(x, y, z, t)*T_K(x, y, z, t), y)/T_K(x, y, z, t), Jc_z(x, y, z, t) + eps_c*(1 - S_g(x, y, z))*D_v(T_K(x, y, z, t))*Derivative(rho_v(x, y, z, t)*T_K(x, y, z, t), z)/T_K(x, y, z, t))
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Pore and band terms in the resistance (kept in $r_b$, dropped only in the sufficient bound) | At $\epsilon_c=10^{-5}$ they are $2.0\times10^{-4}$ (pore), $4.5\times10^{-4}$ (grain-side bands) and $8\times10^{-7}$ (pore-side bands) of $R_t$. Dropping them makes the bound conservative by $0.2\%$ (exact root $4.659\times10^{-5}$ against $4.650\times10^{-5}$). |
| Temperature variation along the column (up to 1 K) | The weight $T_K/D_v(T_K)$ varies by at most $4.2\times10^{-3}$ relative across 1 K at 193 K, so $r_b$ changes by less than $0.42\%$ of itself, well inside the factor 4.65 margin. |
| Leak carried as latent heat in the energy flux, $L_{sub}\mathbf J_c$ | It is the same fraction $r_b\le2.2\times10^{-4}$ of the latent flux. Grain heat conduction ($k_r=1.7$ W m$^{-1}$ K$^{-1}$) dominates heat transport through the grain. |
| Grain thickness not a whole number of mesh spacings | 5 $\mu$m is 33.3 $h_m$. Rounding to 33 or 34 controls changes the bound between $4.65\times10^{-5}$ and $4.80\times10^{-5}$; the chosen $10^{-5}$ meets both. |

## Questions

- {'to': 'foreman', 'text': 'I showed that the static no-gas contact, its linear stability, the contact angle and exact conservation do not depend on $\\epsilon_c$ (S12, S13). What I did not show is that transient water delivery to the band under ice is unchanged. Under ice $a_s=\\delta_a$, so with $\\epsilon_c=\\delta_a$ the grain path carries more than the pore path only where $S_g<1/2$; with $10^{-4}$ it was $S_g<0.91$. Both paths are the non-physical vapor-through-ice transport of brief 14.1. Should RP_FILM, RP_CORE and RP_CL be rerun with $\\epsilon_c=10^{-5}$ to confirm?'}
- {'to': 'foreman', 'text': "The bound uses the S202 mesh $h_m=0.15\\,\\mu$m and a grain that spans the column (1D series). If RP_D_5um uses a coarser mesh, the bound becomes $r_{max}(l_g-2h)/L_c$ with that $h$. At $h=1\\,\\mu$m it is $3\\times10^{-5}$, still above $10^{-5}$. Please confirm the test's mesh spacing."}
- {'to': 'foreman', 'text': 'The bound covers grains at least 5 $\\mu$m thick (brief section 2). In a 2D or 3D packing a grain can be thinner locally, at edges and tips; there the leak per unit area grows as $1/(l_g-2h_m)$, and $l_g\\le2h_m$ has no core at all. Is a leak criterion needed for such thin parts, or is the 5 $\\mu$m column the whole requirement?'}

