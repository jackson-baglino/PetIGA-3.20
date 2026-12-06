# 20261125-201254_S176_derive

Run `20261201-123754_20261125-201254_S176_derive` · status **blocked** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Second redesign step (user, 2026-12-01; answer to S174.Q3), from S164 plus the S174 change. One operation: derive vapor behavior inside the grains with eps_g removed. Grains are impermeable to vapor (brief 3.4).  Evidence: on S164, RP_D_series stopped at the first step (Newton diverged). It checks a 40 um grain between two pores held at 1.1 and 0.9 times saturation, no ice, -20 C: the steady vapor flux through the grain must be below 1e-3 of the free-gas flux. Earlier diagnosis (2026-11-30): vapor may be nearly undetermined where the grain indicator is at its floor, and caps or clamps near the grain surface spoil Newton.  Derive: (1) vapor diffusivity and storage inside the grains and across the diffuse grain surface, with any conductance inside grains declared a numerical device; (2) its bound, so the flux through a grain stays below 1e-3 of the free-gas flux from -80 C to 0 C for the grain sizes of brief 2, and how its value is chosen; (3) that rho_v is determined and the residual smooth everywhere, including at the indicator floor; (4) that water and energy counted through the output fractions stay conserved (4.3) and rho_v stays non-negative (4.8). Away from grains keep the S107 equations. Do not change the S174 phi treatment. List the params no expression will use after this change. State any doubt as a question.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\mathbf J_c$ | grain-side vapor flux, a numerical device that replaces the S152 flux J_g (components J_cx, J_cy, J_cz) | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-12 | introduced |
| $\epsilon_c$ | numerical device: isotropic vapor conductance in grains relative to D_v (replaces eps_g) | 1 | 0.00071 | introduced |
| $\mathsf P$ | regularized wall-normal projector g g^T/(\|g\|^2 + delta_a^2/W^2), g = grad pore_mask (S174 S4) | 1 | 1 | introduced |
| $p$ | normal eigenvalue of P, \|g\|^2/(\|g\|^2 + delta_a^2/W^2) | 1 | 1 | introduced |
| $\mathsf I$ | identity tensor | 1 | 1 | introduced |
| $\mathsf K_c$ | grain-side vapor conductance tensor per unit D_v, (1-S_g)[P + epsilon_c (I-P)] | 1 | 0.00071 | introduced |
| $S_g$ | clamped pore indicator Min(Max(pore_mask,0),1) (S164) | 1 | 1 | introduced |
| $P_m$ | grain geometry input, 1 in the pore and 0 in a grain (S164 aux) | 1 | 1 | introduced |
| $a_s$ | gas share of the pore weight with the delta_a floor (S164) | 1 | 1 | introduced |
| $D_v(T_K)$ | vapor diffusivity in air, D_wa0 (T_K/T_wa0)^n_wa (S164) | $\mathrm{m^{2}\,s^{-1}}$ | 1.16e-05 | introduced |
| $\rho_v$ | vapor density per unit gas volume (S164 field) | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $\rho_v^0$ | vapor density the deep grain would have without grain-side ice change (harmonic extension of the band values) | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $\phi$ | ice phase field (S164/S174) | 1 | 0.5 | introduced |
| $\phi_e(\phi,S_g)$ | stored ice content, S139/S164 map, unchanged | 1 | 0.5 | introduced |
| $\lambda$ | scale of the phi_e map (S164 lam_s); 1/(2-delta_w) at S_g = 0 | 1 | 0.5 | introduced |
| $\kappa$ | ramp strength of the phi_e map (S164 kap); (1-delta_w)^2/(1-delta_w/2) at S_g = 0 | 1 | 1 | introduced |
| $\epsilon_d$ | S174 isotropic grain-side phi stiffness, 2.5e-4 (S174 S15) | 1 | 0.00025 | introduced |
| $\tau_\phi$ | phase-field relaxation time tau_S041/Q_s (S164) | $\mathrm{s}$ | 400 | introduced |
| $\tau_{S041}$ | S164 relaxation time W^2(rho_i beta_sub + a_e (rho_i - rho_vs) W/D_v)/(rho_vs d_0) | $\mathrm{s}$ | 400 | introduced |
| $Q_{max}$ | largest Q_s over the clipped tilt range, 1.266 (S152 S16) | 1 | 1.27 | introduced |
| $U_{imax}$ | largest interface supersaturation (S164 param, 0.008), used as the allowed grain-side vapor depression relative to rho_vs (as in S152 A5) | 1 | 0.008 | introduced |
| $C'$ | vapor response coefficient rho_i epsilon_d W^2/(epsilon_c D_v delta_w tau_phi) | $\mathrm{kg\,m^{-3}}$ | 0.4 | introduced |
| $\epsilon_{c,lo}$ | lower bound on epsilon_c from the deep-grain vapor depression (linear piece of phi_e) | 1 | 0.00054 | introduced |
| $\epsilon_{c,hi}$ | upper bound on epsilon_c from the grain leak, r_lk (1 - 2 W_max/l_g) | 1 | 0.000926 | introduced |
| $r_{lk}$ | allowed ratio of the vapor flux through a grain to the free-gas flux, 1e-3 (RP_D test requirement quoted in the task statement) | 1 | 0.001 | introduced |
| $r$ | ratio of the steady vapor flux through a grain to the free-gas flux over the grain thickness | 1 | 0.0007 | introduced |
| $\ell_g$ | grain size along the flux; smallest 5 um (brief section 2) | $\mathrm{m}$ | 5e-06 | introduced |
| $h$ | mesh spacing, h = W | $\mathrm{m}$ | 1.5e-07 | introduced |
| $W_{max}$ | upper bound of W from the S164 resolution block, Min(...) = 1.86e-7 m | $\mathrm{m}$ | 1.86e-07 | introduced |
| $c(n)$ | total normal vapor conductance per unit D_v across a grain, S_g + (1-S_g)(p + epsilon_c(1-p)) (no ice) | 1 | 1 | introduced |
| $F$ | steady 1D vapor flux through a grain | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-12 | introduced |
| $\Delta\rho_v$ | vapor-density difference across the grain | $\mathrm{kg\,m^{-3}}$ | 1e-07 | introduced |
| $\Omega_d$ | deep-grain region where P_m = 0 exactly (S_g = 0, grad P_m = 0) | $\mathrm{m^{3}}$ | 1e-15 | introduced |
| $a_e$ | kinetic constant a_k - pi delta_a/4 (S164) | 1 | 0.554 | introduced |
| $\beta_{sub}(T_K)$ | Hertz-Knudsen coefficient (brief 3.1) | $\mathrm{s\,m^{-1}}$ | 0.0084 | introduced |
| $d_0(T_K)$ | capillary length (brief 3.3) | $\mathrm{m}$ | 1.3e-09 | introduced |
| $\rho_{vs}(T_K)$ | saturation vapor density over flat ice (S164) | $\mathrm{kg\,m^{-3}}$ | 6e-07 | introduced |
| $m_t$ | stored water per unit volume (S164) | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $m_{out}$ | water counted through the output fractions, rho_i f_ice + rho_v f_gas | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $f_{ice}$ | contract ice fraction (S164) | 1 | 0.5 | introduced |
| $\mathbf J$ | S107/S164 water flux per gas-weighted area | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 3e-09 | introduced |
| $\dot m$ | S164 F0 of the water equation | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 1e-06 | introduced |
| $\dot e$ | S164 F0 of the energy equation | $\mathrm{W\,m^{-3}}$ | 1 | introduced |
| $k_v$ | S164 thermal conductivity | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from $-80$ to $0\,^\circ$C with differences of order 1 K; $\alpha_c\in[10^{-4},1]$ (given).
- **A2.** A2: As in S164 (L3) and S174 A2, $P_m$ is the $p=2$ B-spline of control values in $\{0,1\}$. So $\nabla P_m=0$ and $\mathsf P=0$ exactly in the deep grain ($P_m=0$) and in the pore, and the wall band has half-width $h$ on each side of $P_m=1/2$.
- **A3.** A3: The S107 flux, written per unit $D_v$ along $\nabla\rho_v$, is $a_s\mathsf I+(1-a_s)\nabla\phi\nabla\phi^T/N_{pr}$, positive semidefinite with smallest eigenvalue at least $a_s\ge\delta_a$ (the temperature-gradient part is not a conductance and is unchanged).
- **A4.** A4: As in S164 and S174, the storage rates use the chain rule with the clamps inactive, which is exact for $\phi\in[0,1]$.
- **A5.** A5: The RP_D free-gas flux is the flux that the same vapor-density difference drives through gas of the grain's thickness $\ell_g$; the leak is checked for $\ell_g\ge5\,\mu$m and $h\le W_{max}$.
- **A6.** A6: The allowed grain-side vapor depression is $U_{imax}\rho_{vs}$, as in S152 A5. It also keeps the clip of $\bar s$ inactive, since $\lambda_cU_{imax}<s_{cap}$, which serves item (3), smoothness. $G_{lim}=0$ (vapor above $\epsilon_v\rho_{vs}$), and $\tau_\phi$ is taken uniform over a grain.
- **A7.** A7: In the 1D test of S8, the band value of $\phi$ at a grain wall rises from 0 to 1 no faster than $\tau_\phi/c_\phi$ with $c_\phi=236$ (S152 S16), and the grain is initially at $\phi=0$ (S174 initialization under gas).

## Derivation

### S1. Grain-side vapor device replaces eps_g

The S152 flux $-\epsilon_g(1-S_g)D_v\nabla\rho_v$ is removed. In its place I use the same tensor shape as the S174 $\phi$ treatment: full conductance along the wall normal inside the band (where $p\approx1$) and a small isotropic conductance $\epsilon_c$ in the grain. Only $\epsilon_c$ can carry vapor through a grain, because $\mathsf P=0$ wherever $\nabla P_m=0$. Both parts are numerical devices: vapor does not pass through grains (brief 3.4).

$$
\mathbf J_c=-D_v(1-S_g)\big[\mathsf P+\epsilon_c(\mathsf I-\mathsf P)\big]\nabla\rho_v,\quad \mathsf P=\frac{\nabla P_m\nabla P_m^T}{|\nabla P_m|^2+\delta_a^2/W^2}
$$

*Uses:* given, A2. *Operation:* definition. *Checked by:* `check_s2` in `scratch/check.py`: eigenvalues of (1-S)[P+eps_c(I-P)]: normal (S - 1)*(e_c*p - e_c - p), tangential e_c*(1 - S)

### S2. rho_v is determined everywhere, including at the indicator floor

Along $\nabla\rho_v$, the S107 flux has smallest eigenvalue $a_s\ge\delta_a$. Adding $\mathsf K_c$ gives a total conductance whose smallest eigenvalue is at least $D_v(S_ga_s+(1-S_g)\epsilon_c)\ge D_v\min(\delta_a,\epsilon_c)>0$. So the $\rho_v$ operator is uniformly elliptic, also where $S_g=0$. $\mathbf J_c$ is linear in $\nabla\rho_v$, its coefficients depend only on the input $P_m$ and on $D_v(T_K)$, and it adds no Min, Max or clamp in the unknowns.

$$
\lambda_{min}\big(S_g[a_s\mathsf I+(1-a_s)\tfrac{\nabla\phi\nabla\phi^T}{N_{pr}}]+\mathsf K_c\big)\ge S_ga_s+(1-S_g)\epsilon_c\ge\min(\delta_a,\epsilon_c)
$$

*Uses:* S1, A3. *Operation:* eigenvalue bound of the sum of positive semidefinite tensors. *Checked by:* `check_s2` in `scratch/check.py`: min over 4000 states of lambda_min(K_total)/(S_g a_s + (1-S_g) eps_c): 1.0

### S3. Water and energy equations in conservation form

$\mathbf J_c$ replaces $\mathbf J_g$ in the water flux, and $L_{sub}\mathbf J_c$ replaces it in the energy flux. Storage is unchanged. So the totals change only through boundary fluxes, which are zero in a closed sample. The counted totals differ from the stored ones only by the S164 L6 offset, which does not depend on the flux.

$$
\dot m+\nabla\cdot(S_g\mathbf J+\mathbf J_c)=0,\quad \dot e-\nabla\cdot\big(k_v\nabla T_K-L_{sub}(S_g\mathbf J+\mathbf J_c)\big)=0,\quad m_t-m_{out}=\delta_a\rho_vf_{ice}
$$

*Uses:* S1, A4. *Operation:* substitution into the S164 equations; divergence theorem; identity $wa_s=f_{gas}+\delta_af_{ice}$. *Checked by:* `check_s12` in `scratch/check.py`: int_0^L d/dx (flux) dx = -q(0) + q(L) -> 0 for zero normal flux at 0 and L; m_t - m_out = delta_a*f_ice*rho_v ; e_t - e_out = L_sub*delta_a*f_ice*rho_v. check_units: J_c kg/m^2/s; div J_c vs dm_dt True; L_sub J_c vs k_v grad T True

### S4. Away from grains: the S107 equations

Where $P_m\equiv1$, $S_g=1$ and $\nabla P_m=0$, so $\mathbf J_c=0$ and every term is the S164 (and so S107) one.

$$
P_m\equiv1:\ \mathsf K_c=0,\ \mathbf J_c=\mathbf 0
$$

*Uses:* S1, S3. *Operation:* substitution $P_m=1$. *Checked by:* `check_s2` in `scratch/check.py`: no-grain (S_g=1, g=0): K_c = 0.0

### S5. Leak bound (upper bound on epsilon_c)

I take a no-ice isothermal 1D grain, as in RP_D, where the normal conductance per unit $D_v$ is $c(n)\le1$ everywhere and $c=\epsilon_c$ on the deep part where $P_m=0$, of length at least $\ell_g-2h$. The series resistance then bounds the flux, and the bound does not depend on temperature because $D_v$ cancels. Requiring $r\le r_{lk}$ for the smallest grain and the largest $h=W_{max}$ gives the upper bound.

$$
r=\frac{F\ell_g}{D_v\Delta\rho_v}\le\frac{\epsilon_c\ell_g}{\ell_g-2h}\le r_{lk}\ \Leftarrow\ \epsilon_c\le\epsilon_{c,hi}=r_{lk}\Big(1-\frac{2W_{max}}{\ell_g}\Big)=9.26\times10^{-4}
$$

*Uses:* S1, A2, A5. *Operation:* series resistance of $\int dn/(D_vc(n))$ over the grain span. *Checked by:* `check_s8` in `scratch/check.py`: eps_c=7.1e-4, p=2 B-spline mask: l=5 um r=7.395e-04 <= 7.553e-04; l=40 um r=7.136e-04 <= 7.154e-04; l=100 um r=7.114e-04 <= 7.121e-04 (all True). check_s10: W_max=1.8595e-07 m; eps_hi=9.2562e-04

### S6. Deep-grain water balance with the S174 phi

In $\Omega_d$, the S174 $\phi$ equation reduces to $\delta_w\tau_\phi\partial_t\phi=\epsilon_dW^2\nabla^2\phi$ (with $G_{lim}=0$ near saturation). The water equation is $\rho_i\partial_t\phi_e+\delta_wa_s\partial_t\rho_v=\epsilon_cD_v\nabla^2\rho_v$. The vapor storage time $\delta_w\ell_g^2/(\epsilon_cD_v)\le1.2\times10^{-6}$ s is $3\times10^{-5}$ of the smallest $\tau_\phi$, so the balance is quasi-steady.

$$
\epsilon_cD_v\nabla^2\rho_v=\rho_i\phi_e'(\phi)\,\partial_t\phi=\frac{\rho_i\epsilon_dW^2}{\delta_w\tau_\phi}\phi_e'(\phi)\nabla^2\phi
$$

*Uses:* S3, A1, A6. *Operation:* substitution $S_g=0$, $\nabla P_m=0$; drop the vapor storage (relative $3\times10^{-5}$). *Checked by:* `check_s10` in `scratch/check.py`: grain vapor time delta_w l^2/(eps_c D_v) at 100 um, 193 K: 1.21e-06 s; min tau_phi 3.89e-02 s; ratio 3.1e-05

### S7. Depression bound on the linear piece of phi_e, and the lower bound

Where $\phi\ge\delta_w$, $\phi_e'=\lambda(1-\kappa)$ is constant, so $\rho_v-C'\phi_e$ is harmonic. By the maximum principle, $|\rho_v-\rho_v^0|\le C'\,\mathrm{osc}\,\phi_e\le\tfrac34C'\delta_w$. Requiring $C'\delta_w\le U_{imax}\rho_{vs}$ with $\tau_\phi\ge\tau_{S041}/Q_{max}$ gives the lower bound, which is largest at 193 K, $\alpha_c=1$, $W\to0$. Together with S5 this would leave the window $[5.39\times10^{-4},9.26\times10^{-4}]$.

$$
\epsilon_c\ge\epsilon_{c,lo}=\frac{\rho_i\epsilon_dQ_{max}d_0}{U_{imax}\big(D_v\rho_i\beta_{sub}+a_e(\rho_i-\rho_{vs})W\big)},\quad \max\epsilon_{c,lo}=2.91\times10^{-4}\ (W=h_m),\ 5.39\times10^{-4}\ (W\to0)
$$

*Uses:* S6, A6. *Operation:* maximum principle for $\rho_v-C'\phi_e$; substitution of $\tau_{S041}$; maximum over the brief's ranges. *Checked by:* `check_s5` in `scratch/check.py`: water residual - (-eps_c D_v (rho_v - C' phi_e)''): 0; C' delta_w = W**2*epsilon_d*rho_i/(D_v*epsilon_c*tau_phi). check_s10: eps_lo at W=h_m max 2.9124e-04; W->0 max 5.3904e-04 at T=193.15 K, alpha_c=1.0; tau-form vs closed form 6.7e-16. check_s7c: constant-slope depression 0.67 C' delta_w at every dt (<= 0.75)

### S8. The small-phi ramp of phi_e breaks the bound

At $S_g=0$ the S139 map has $\phi_e'(0)=\lambda\approx\tfrac12$ on $0\le\phi\le\delta_w$, which is $6.7\times10^5$ times the linear slope. There $\phi_e''=-\lambda\kappa/\delta_w$, so $\rho_v-C'\phi_e$ is only subharmonic. That bounds $\rho_v$ from above but not the depression. Every deep point passes through this ramp when ice reaches a grain wall and the S174 extension diffuses into a grain at $\phi=0$. In a 1D test with the wall forced at the S152 rate bound $\tau_\phi/236$, the depression grows from 11 to 247 times $C'\delta_w$ as the time step shrinks, with no sign of converging.

$$
\nabla^2(\rho_v-C'\phi_e)=C'\frac{\lambda\kappa}{\delta_w}|\nabla\phi|^2\,\mathbb 1_{0<\phi<\delta_w}\ge0,\qquad \min(\rho_v-\rho_v^0)/(C'\delta_w)=-11,\,-34,\,-45,\,-211,\,-247\ (\Delta t=t_b/50\dots t_b/12800)
$$

*Uses:* S6, S7, A7. *Operation:* chain rule $\nabla^2\phi_e=\phi_e'\nabla^2\phi+\phi_e''|\nabla\phi|^2$; 1D implicit simulation. *Checked by:* `check_s8ramp` in `scratch/check.py`: C' phi_e' phi'' - [C' (phi_e)'' + C' lambda kappa/delta_w (phi')^2] = 0; phi_e'(0) at S_g=0: 0.50000025; linear slope/delta_w: 0.75. check_s7c: 5 um, t_b=9.534e-04: (50,-11.25),(200,-34.26),(800,-45.13),(3200,-210.87),(12800,-246.8); constant slope -0.67 throughout. check_s7b: 40 um -12.9/-35.3, 100 um -13.4/-35.6 (dt, dt/4)

### S9. No epsilon_c meets both bounds

To keep the ramp depression below $U_{imax}\rho_{vs}$, $\epsilon_c$ would have to exceed $\epsilon_{c,lo}$ by the ramp factor, which is more than 247 and still growing. That puts the lower bound above $7\times10^{-2}$, far above $\epsilon_{c,hi}=9.26\times10^{-4}$. Even the weaker target $\rho_v\ge\tfrac12\rho_{vs}$ (positivity, req. 4.8) allows only about 82 to 152 times $C'\delta_w$, which the test already exceeds. So $\rho_v\ge0$ cannot be shown for any grain conductance that passes the leak test while the grain-side $\phi$ (S174) and the $\phi_e$ map (S139) stay as they are.

$$
247\,\epsilon_{c,lo}\big|_{W\to0}=0.13\gg\epsilon_{c,hi}=9.26\times10^{-4}
$$

*Uses:* S5, S7, S8. *Operation:* comparison of the required lower bound with the upper bound. *Checked by:* `check_s10` in `scratch/check.py`: eps_lo(W->0)=5.3904e-04, eps_hi=9.2562e-04; margins at eps_c=7.1e-4 only 1.317 and 1.304 for the linear piece alone

## Result

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Vapor storage $\delta_wa_s\partial_t\rho_v$ in the deep grain (quasi-steady balance, S6) | The storage time $\delta_w\ell_g^2/(\epsilon_cD_v)\le1.2\times10^{-6}$ s is $3\times10^{-5}$ of the smallest $\tau_\phi$ (0.039 s at 193 K, $\alpha_c=1$). It only damps the depression, so dropping it is conservative. The term stays in the equations. |
| Factor $\rho_i-(1-\delta_a)\rho_v$ replaced by $\rho_i$ in the demand | Relative size $\rho_v/\rho_i\le5\times10^{-6}$. |
| Variation of $\tau_\phi$ across one grain (harmonic argument of S7) | $d\ln\rho_{vs}/dT\approx0.17$ K$^{-1}$ at 193 K, and temperature differences across one grain are well below 1 K, so it is under about 17% of $C'$. This does not affect the finding of S8, which exceeds the bound by more than 100 times. |
| Band demand (S152 S15 to S17) with the new normal band conductance | With normal coefficient $(1-S_g)p\ge1/2$ in the outer band, the S152 requirement $\ge1.02\times10^{-3}$ is met with a margin of 982. The band depression is then $10^{-3}$ of $U_{imax}\rho_{vs}$. |
| Temperature-gradient (Soret-like) part of the device flux | $\mathbf J_c$ uses $\nabla\rho_v$ only. It is a numerical device whose leak is bounded by $r_{lk}$, and the temperature gradient changes it by $O(\rho_v\Delta T/T)\le0.5\%$ of itself. |

## Questions

- {'to': 'user', 'text': "My glasses! I can't see without my glasses! With eps_g removed, I can give the grain a vapor conductance (epsilon_c) that passes RP_D: leak at most 1e-3 needs epsilon_c <= 9.3e-4. It keeps rho_v determined and the residual smooth at the indicator floor (S1 to S5). But rho_v >= 0 cannot be shown. When ice reaches a grain wall, the S174 grain-side phi diffuses into the grain and passes through the small-phi ramp of phi_e. There each unit of phi holds half a unit of ice instead of 3e-6. The water this draws from the grain vapor depresses rho_v by more than 247 times the allowed amount, and the number keeps growing as the time step shrinks (S8, S9). Fixing this needs a change outside this order, which said not to touch the phi treatment. Which change do you allow?", 'options': ['Make phi_e linear in grains (no ramp at S_g=0); then epsilon_c in [5.4e-4, 9.3e-4] works', 'Count no ice in grains: weight stored ice and f_ice by S_g', 'Freeze grain-side phi again (drop the S174 deep-grain diffusion)', 'Accept a grain leak above 1e-3']}
- {'to': 'foreman', 'text': "RP_D free-gas flux: I took it as the flux through gas of the grain's own thickness (A5). If the test instead compares with the whole sample without the grain, the ratio is about epsilon_c L/l_g. That gives 1.33e-3 for a 5 um grain in a 9 um sample at epsilon_c = 7.1e-4, so the upper bound would have to include the sample length. Which definition does the test use?"}
- {'to': 'foreman', 'text': 'No *choice.json was in inputs/ (only goal.md, parameters.json, S152_answer, S164_model, S164_answer, S174_answer). I worked from the S164 model and S174. Please confirm that nothing in the choice file bears on the grain treatment.'}
- {'to': 'foreman', 'text': 'Params that no expression uses after this change: eps_g, eps_gc, eps_lo, L_s (l_g would appear only in the epsilon_c bound declaration, not in any equation). New names if the derivation resumes: epsilon_c (value), r_lk = 1e-3 and Q_max = 1.266 (bound only).'}
- {'to': 'foreman', 'text': 'Separate from the grain vapor, RP_D holds the pores at 1.1 and 0.9 rho_vs, so U_s = +-0.1 and lam_c U_s is about 3.5, far past s_cap = 0.5. The s_bar clip is active from the first step, and a_s sits at its Min(.,1) kink at phi = 0 (no ice). Both are S107/S164 kinks in the pore too, not grain effects, but they may matter for the Newton failure as well.'}

