# 20261125-201254_S177_derive

Run `20261201-125038_20261125-201254_S177_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Retry of S176 with one main change: you may now change how the stored ice (phi_e and its small-phi ramp) depends on phi inside the grains and across the diffuse grain surface (S176.Q1). Start from S164 plus the S174 phi treatment, and keep its extension and initialization. Away from grains, keep the S107 equations. Derive: (1) Grain-side phi stores no water and no latent heat, and the residual is smooth at ice-grain contact states (critic review b). (2) Vapor in the grains with eps_g removed: conductance epsilon_c, a numerical device, plus its storage. Your S176 S1-S5 may be reused. (3) A bound on epsilon_c that holds under both readings of the free-gas flux (gas of the grain's thickness; the whole sample without the grain). Give it as a function of the grain-to-sample length ratio, for grains of 5-100 um, sample lengths up to the largest test domain, and -80 C to 0 C. Give the value chosen, its margin and the rule for choosing it (S176.Q2). (4) rho_v is determined and the residual smooth everywhere, including at the indicator floor. (5) Requirements 4.3 (water and energy counted through the output fractions), 4.5 and 4.8 hold. Say whether this depends on the time step. (6) At the RP_D state (pores at 1.1 and 0.9 times saturation, no ice, -20 C), check the s_bar clip and the Min(.,1) kink of a_s. If either is non-smooth, replace it with a smooth form that keeps the no-grain results, and state the size of the change (S176.Q5). List unused params. State doubts as questions.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\phi(x,y,z,t)$ | ice phase field (S164/S174 field), 1 in ice, 0 in gas; extended into grains by the S174 equation and initialization | 1 | 0.5 | introduced |
| $\rho_v(x,y,z,t)$ | vapor density per unit gas volume (S164 field); in grains, the vapor density of the numerical grain gas | $\mathrm{kg\,m^{-3}}$ | 1e-06 | introduced |
| $T_K(x,y,z,t)$ | temperature in kelvin (S164 field) | $\mathrm{K}$ | 200 | introduced |
| $S_g(x,y,z)$ | clamped pore indicator Min(Max(pore_mask,0),1) (S164); input only | 1 | 1 | introduced |
| $\phi_e$ | stored ice volume fraction, new form S_g phi (replaces the S139 ramp map) | 1 | 0.5 | introduced |
| $g_c(\phi)$ | C^1 gas-share profile: 1 - phi + Min(Max(v,0),delta_a/2)**2/delta_a + Max(v - delta_a/2, 0), with v = phi - 1 - delta_a/4; equals 1 - phi for phi <= 1 + delta_a/4, constant -delta_a/2 for phi >= 1 + 3 delta_a/4 | 1 | 0.5 | introduced |
| $g_c'(\phi)$ | derivative of g_c: -1 + Min(Max(v,0),delta_a/2)/(delta_a/2) | 1 | -1 | introduced |
| $a_s(\phi)$ | gas share of the pore volume with floor: delta_a + (1 - delta_a) g_c(phi); replaces the S164 clamp form | 1 | 0.5 | introduced |
| $A$ | vapor storage weight S_g a_s + eps_c (1 - S_g) | 1 | 0.5 | introduced |
| $\mathbf J$ | S164 water flux per gas-weighted area, -D_v (a_s grad(rho_v T_K) + (1 - a_s) grad(phi) G_n)/T_K, with the new a_s; components J_x, J_y, J_z | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-09 | introduced |
| $J_y$ | y component of the S164 flux J with the new a_s | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-09 | introduced |
| $J_z$ | z component of the S164 flux J with the new a_s | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-09 | introduced |
| $\mathbf J_c$ | grain vapor flux -eps_c (1 - S_g) D_v grad(rho_v T_K)/T_K (numerical device, replaces J_g) | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-13 | introduced |
| $\epsilon_c$ | grain vapor conductance and storage weight relative to free gas (numerical coefficient); value 1e-4 | 1 | 0.0001 | introduced |
| $\epsilon_q$ | allowed relative flux error, 0.05 (S087, S164 param) | 1 | 0.05 | introduced |
| $\ell_g$ | grain thickness along the flux, 5 to 100 um (brief section 2) | $\mathrm{m}$ | 5e-06 | introduced |
| $L_s$ | sample length along the flux, up to the largest test domain (90 um assumed, brief 4.10) | $\mathrm{m}$ | 9e-05 | introduced |
| $\ell$ | grain-to-sample length ratio l_g/L_s, capped at 1 | 1 | 0.056 | introduced |
| $\epsilon_{hi}(\ell)$ | upper bound on eps_c: eps_q ell/(1 - eps_q (1 - ell)) | 1 | 0.0029 | introduced |
| $\epsilon_{lo}$ | lower bound on eps_c: delta_a (1 + delta_a)/2, the gas-share floor | 1 | 5e-06 | introduced |
| $r_a$ | leak ratio, reading (a): series leak flux over the flux of a gas layer of the grain's thickness under the same drop | 1 | 0.0001 | introduced |
| $r_b$ | leak ratio, reading (b): series leak flux over the flux of the whole sample with the grain replaced by gas | 1 | 0.0018 | introduced |
| $\Delta\rho_v$ | vapor-density drop across the sample in the leak estimate | $\mathrm{kg\,m^{-3}}$ | 1e-08 | introduced |
| $D_v(T_K)$ | vapor diffusivity in air (S164 law) | $\mathrm{m^{2}\,s^{-1}}$ | 1.1e-05 | introduced |
| $C_v$ | volumetric heat capacity c_i rho_i S_g phi + C_g S_g (1-phi) + c_r rho_r (1 - S_g) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 2e+06 | introduced |
| $k_v$ | thermal conductivity k_i S_g phi + k_a S_g (1-phi) + k_r (1 - S_g) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1 | introduced |
| $C_g$ | volumetric heat capacity of pore air at T_0 (S164 function) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.8e+03 | introduced |
| $T_0$ | run temperature in kelvin, energy reference (S164) | $\mathrm{K}$ | 253 | introduced |
| $m_t$ | stored water per unit volume rho_i S_g phi + rho_v A | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $e_t$ | stored energy per unit volume relative to T_0 | $\mathrm{J\,m^{-3}}$ | 1e+03 | introduced |
| $m_{out}$ | water counted through the output fractions rho_i f_ice + rho_v f_gas | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $e_{out}$ | energy counted through the output fractions | $\mathrm{J\,m^{-3}}$ | 1e+03 | introduced |
| $f_{ice}$ | output ice fraction S_g Min(Max(phi,0),1) | 1 | 0.5 | introduced |
| $f_{gas}$ | output gas fraction S_g - f_ice | 1 | 0.5 | introduced |
| $w$ | phi relaxation weight delta_w + (1 - delta_w) S_g; now used only in the phi equation | 1 | 1 | introduced |
| $\rho_i$ | ice density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $L_{sub}$ | latent heat of sublimation (parameters.json) | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $c_i$ | specific heat of ice (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 1.96e+03 | introduced |
| $c_r$ | grain specific heat (parameters.json) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 840 | introduced |
| $\rho_r$ | grain density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 2.9e+03 | introduced |
| $k_i$ | ice conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 2.29 | introduced |
| $k_a$ | air conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 0.02 | introduced |
| $k_r$ | grain conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.7 | introduced |
| $\delta_a$ | gas-factor floor, 1e-5 (S087) | 1 | 1e-05 | introduced |
| $\delta_w$ | phi storage-weight floor, 1e-6 (S087) | 1 | 1e-06 | introduced |
| $\lambda_c$ | coupling constant sqrt(2) W/(6 d_0) (S164) | 1 | 35 | introduced |
| $U_s$ | supersaturation rho_v/rho_vs - 1 (S164) | 1 | 0.1 | introduced |
| $\bar s$ | clipped tilt Min(Max(lambda_c U_s, -s_cap), s_cap) (S164) | 1 | 0.5 | introduced |
| $s_{cap}$ | tilt clip 0.5 (S087) | 1 | 0.5 | introduced |
| $Q_s$ | fitted travelling-wave ratio (S087) | 1 | 1.27 | introduced |
| $G_{lim}$ | growth limiter (S164) | $\mathrm{s^{-1}}$ | 0 | introduced |
| $\tau_\phi$ | phase-field relaxation time (S164) | $\mathrm{s}$ | 100 | introduced |
| $\Delta t$ | time step | $\mathrm{s}$ | 100 | introduced |
| $\phi^n$ | phi at time level n (backward Euler) | 1 | 0.5 | introduced |
| $\rho_v^n$ | rho_v at time level n (backward Euler) | $\mathrm{kg\,m^{-3}}$ | 1e-06 | introduced |
| $I_c$ | contract ice volume fraction at a point | 1 | 0.5 | introduced |
| $\partial_t\phi$ | time derivative of phi | $\mathrm{s^{-1}}$ | 0.001 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; the temperature range and conditions of the brief (given).
- **A2.** A2: As in S174: $P_m$ is the $p=2$ B-spline of control values in $\{0,1\}$, the $\phi$ equation, the grain extension and the one-time initialization are the S174 ones unchanged, and from_contract becomes the local inverse $\phi=\min(\max(I_c/\max(S_g,\delta_w),0),1)$ of the new map (round-trip error below $\delta_w$, only where $S_g<\delta_w$).
- **A3.** A3: The leak bound uses a single grain in series across the whole flux path. This is the worst case for the ratio, since parallel pore paths only lower it.
- **A4.** A4: The allowed relative leak is the S087 flux tolerance $\epsilon_q=0.05$; the shortest grain is $5\,\mu$m and the longest sample is $L_s=90\,\mu$m (brief 4.10), since the input did not give the largest test-domain length.
- **A5.** A5: Design rule for the lower bound: grain rows of the $\rho_v$ equation should be no weaker than the ice rows of the no-grain model ($\epsilon_c\ge\min a_s$).
- **A6.** A6: RP_D: no ice ($\phi\equiv0$ in pore, band and grain), pore vapor at $1.1$ and $0.9\rho_{vs}$, $T=-20\,^\circ$C, $W=h_m=0.15\,\mu$m.

## Derivation

### S1. Starting point: S164 storage, S174 phi equation

I start from the S164 water and energy storage and the S174 $\phi$ equation, including its grain-side tensor $\mathsf K$, $\epsilon_d$, the one-time extension and from_contract. In S164 the stored ice is $\phi_e(\phi,S_g)$ with the S139 ramp, so deep in a grain $\phi$ still stores up to $\delta_w$ of ice. The water and energy storages are $m_t=\rho_i\phi_e+\rho_vwa_s$ and $e_t=C_v(T_K-T_0)+L_{sub}\rho_vwa_s$.

$$
m_t^{S164}=\rho_i\phi_e+\rho_v w a_s,\quad a_s^{S164}=\delta_a+(1-\delta_a)\min(\max(1-\phi_e/w,0),1),\quad \phi_e^{S164}(1,0)=\delta_w
$$

*Uses:* given. *Operation:* transcription of S164 model.json and the S174 answer. *Checked by:* `check_s1` in `scratch/check.py`: S164 phi_e(1, S_g=0) = 1.0000000000398164e-06 -> new 0

### S2. Stored ice that grain-side phi cannot carry

I replace the S139 ramp map by $\phi_e=S_g\phi$. It is linear in $\phi$, so it has no ramp kinks at contact states. Its $\phi$-derivative is $S_g$, which is 0 where $S_g=0$. At $S_g=1$ it equals $\phi$, as in S164 and S107.

$$
\phi_e=S_g\phi,\qquad \partial_\phi\phi_e\big|_{S_g=0}=0,\qquad \phi_e\big|_{S_g=1}=\phi,\qquad \partial^2_\phi\phi_e=0
$$

*Uses:* S1. *Operation:* definition (replacement of $\phi_e$). *Checked by:* `check_s1` in `scratch/check.py`: phi_e at S_g=0: 0 ; d phi_e/d phi at S_g=0: 0 ; at S_g=1: phi ; d2/dphi2: 0

### S3. Gas share without kinks on physical states

The S164 $a_s$ has kinks at $\phi=1$ (Max) and at $\phi=0$ (Min). I write it on the pore volume as $a_s=\delta_a+(1-\delta_a)g_c(\phi)$. Here $g_c=1-\phi$ for $\phi\le1+\delta_a/4$, a quadratic C$^1$ bend to the constant $-\delta_a/2$ over $[1+\delta_a/4,1+3\delta_a/4]$, and no upper clamp. On $[0,1]$ it equals S164 exactly. Its floor is $\delta_a(1+\delta_a)/2>0$, and the only remaining break of $g_c''$ lies outside physical states.

$$
g_c=1-\phi+\frac{\min(\max(v,0),\delta_a/2)^2}{\delta_a}+\max\big(v-\tfrac{\delta_a}{2},0\big),\ v=\phi-1-\tfrac{\delta_a}{4};\quad a_s=\delta_a+(1-\delta_a)g_c\ge\tfrac{\delta_a(1+\delta_a)}{2}
$$

*Uses:* S1, S2. *Operation:* definition; evaluation and one-sided derivatives. *Checked by:* `check_s2` in `scratch/check.py`: max |g_c - (1-phi)| on [-0.3, 1+da/4]: 0.0 ; dg_c left/right at 1+da/4: -1,-1 ; at 1+3da/4: 0,0 ; max |FD - dg_c| near ramp: 5.0e-07 ; min a_s = 5.00005e-06 = da(1+da)/2 ; max |a_s new - a_s S164| on [0,1]: 0.0 ; phi=-0.01: new 1.0099999 old 1.0 ; phi=1.001: new 5.00005e-06 old 1e-05

### S4. Grain vapor: conductance and storage

Without $\epsilon_g$, grain rows of the water equation would have neither flux nor storage. I give the grain a numerical gas of weight $\epsilon_c$ for both storage and conductance. Its storage weight is $\epsilon_c(1-S_g)$, and its flux has the pore-gas form $-\epsilon_c(1-S_g)D_v\nabla(\rho_vT_K)/T_K$. With the same weight in both, grain vapor relaxes on the free-gas time $\ell_g^2/D_v$, whatever the value of $\epsilon_c$.

$$
A=S_ga_s+\epsilon_c(1-S_g),\qquad \mathbf J_c=-\epsilon_c(1-S_g)D_v\frac{\nabla(\rho_vT_K)}{T_K}
$$

*Uses:* S2, S3. *Operation:* definition (replaces $\mathbf J_g$ and the $\delta_w$ grain storage). *Checked by:* none (Definition; its units are checked in check_units and its positivity in check_s4.)

### S5. Stored water and energy, and their exact rates

I put S2 to S4 into the storages. $C_v$ and $k_v$ use the volume fractions $S_g\phi$, $S_g(1-\phi)$ and $1-S_g$. The $F_0$ are the exact chain-rule derivatives on the smooth branch. Where $S_g=0$, $\partial_\phi m_t=\partial_\phi e_t=0$: grain-side $\phi$ stores no water and no latent or sensible heat. At $S_g=1$, $m_t$, $C_v$ and $k_v$ equal S164.

$$
m_t=\rho_iS_g\phi+\rho_vA,\ \ \partial_tm_t=(\rho_i-(1-\delta_a)\rho_v)S_g\partial_t\phi+A\partial_t\rho_v;\ \ e_t=C_v(T_K-T_0)+L_{sub}\rho_vA
$$

*Uses:* S2, S3, S4. *Operation:* substitution; chain rule. *Checked by:* `check_s3` in `scratch/check.py`: dm/dt - claimed F0: 0 ; dm/dphi at S_g=0: 0 ; de/dt - claimed F0: 0 ; de/dphi at S_g=0: 0 ; m_t(S_g=1) - S164 m_t: 0 ; k_v(S_g=1) - S164: 0 ; C_v(S_g=1) - S164: 0

### S6. Water and energy equations in conservation form

The fluxes are the S164 pore flux $S_g\mathbf J$ (with the new $a_s$) plus $\mathbf J_c$, and $L_{sub}$ times both in the energy flux. In a closed sample the divergence theorem conserves $\int m_t$ and $\int e_t$ exactly, for every $\phi$, because $F_0$ is the exact time derivative. At $P_m\equiv1$, $\mathbf J_c=0$ and these are the S164/S107 equations for $\phi\le1+\delta_a/4$.

$$
R_m=\partial_tm_t+\nabla\cdot(S_g\mathbf J+\mathbf J_c)=0,\qquad R_e=\partial_te_t-\nabla\cdot\big(k_v\nabla T_K-L_{sub}(S_g\mathbf J+\mathbf J_c)\big)=0
$$

*Uses:* S5. *Operation:* conservation form; divergence theorem over a closed domain. *Checked by:* `check_s3` in `scratch/check.py`: m_t(S_g=1) - S164 m_t: 0 ; k_v(S_g=1) - S164: 0 ; C_v(S_g=1) - S164: 0 (J_c has the factor 1 - S_g)

### S7. rho_v is determined everywhere

$A$ is a convex combination of $a_s$ and $\epsilon_c$, so $A\ge\min(a_s,\epsilon_c)\ge\min(\delta_a(1+\delta_a)/2,\epsilon_c)>0$ at every point, at the indicator floor $S_g=0$ included. The S164 flux tensor $a_s\mathsf I+(1-a_s)\mathsf P_\phi$ has eigenvalues of at least $a_s$, so the total vapor conductance is at least $D_v A$. The $\rho_v$ equation is therefore uniformly parabolic, with no pointwise ODE left in any grain (S152 S4).

$$
A\ge\min(a_s,\epsilon_c)\ge\min\big(\tfrac{\delta_a(1+\delta_a)}{2},\epsilon_c\big)=5.0\times10^{-6}
$$

*Uses:* S3, S4, S6. *Operation:* lower bound of a convex combination; eigenvalue bound. *Checked by:* `check_s4` in `scratch/check.py`: min A/min(a_s, eps_c) over grid: 1 ; global floor min(da(1+da)/2, eps_c) = 5.00005e-06

### S8. Residual smooth at contact states and at the floor

I list every Min/Max that is left in the unknowns. $\phi_e$ and $m_t,e_t,C_v,k_v$ are polynomial. $g_c$ is analytic for $\phi<1+\delta_a/4$ and C$^1$ beyond. $S_g$ and the floors of $F_{wet}$, $\mathsf P$ and $N_{pr}$ act on the input $P_m$ or are positive denominators. $G_{lim}$ is identically 0 for $\rho_v>\epsilon_v\rho_{vs}$. So $R$ is C$^\infty$ near every physical state with $\rho_v>\epsilon_v\rho_{vs}$ and $|\lambda_cU_s|\ne s_{cap}$, contact states ($\phi=1$ against a grain) and $S_g=0$ included. The $\bar s$ clip is treated in S17.

$$
R\in C^\infty\ \text{for}\ \phi<1+\tfrac{\delta_a}{4},\ \rho_v>\epsilon_v\rho_{vs},\ |\lambda_cU_s|\ne s_{cap};\qquad R\in C^1\ \text{for all}\ \phi
$$

*Uses:* S2, S3, S5, S7. *Operation:* inventory of non-smooth functions of the unknowns. *Checked by:* `check_s2` in `scratch/check.py`: g_c equals 1-phi exactly up to 1+da/4; dg_c continuous at both break points (-1,-1 and 0,0). The inventory itself is a reading of the S164/S174 expressions, not a tool check.

### S9. No demand bound on eps_c remains

S152 needed $\epsilon_g\ge\epsilon_{lo}$ because band and grain $\phi$ drew water $\rho_i\phi_e'\partial_t\phi$ that only the leak could supply. With S2, the band demand is $\rho_iS_g\partial_t\phi$. It carries the same factor $S_g$ as the pore conductance $S_ga_sD_v$, so the ratio of demand to supply is the pore one and does not depend on $\epsilon_c$. In grains the demand is 0. So $\epsilon_c$ only has to be positive for S7.

$$
\frac{\rho_iS_g|\partial_t\phi|}{D_v(S_ga_s+\epsilon_c(1-S_g))}\le\frac{\rho_i|\partial_t\phi|}{D_va_s}\quad(\text{independent of }\epsilon_c)
$$

*Uses:* S2, S5, S7. *Operation:* comparison of the demand and the conductance factors. *Checked by:* none (The inequality follows from $S_ga_s+\epsilon_c(1-S_g)\ge S_ga_s$; this is an order-of-magnitude argument, not a full slab solution, so it has no tool check.)

### S10. Leak through a series grain under both readings

A grain of thickness $\ell_g$ lies in series in a sample of length $L_s$ under a drop $\Delta\rho_v$. Its resistance is $\ell_g/\epsilon_c$. Reading (a) compares the leak with a free-gas layer of the grain's thickness under the same drop. Reading (b) compares it with the whole sample with the grain replaced by gas. $D_v$ cancels in both ratios, so they do not depend on temperature.

$$
J=\frac{D_v\Delta\rho_v}{L_s-\ell_g+\ell_g/\epsilon_c},\quad r_a=\frac{\epsilon_c\ell}{\ell+\epsilon_c(1-\ell)},\quad r_b=\frac{\epsilon_c}{\ell+\epsilon_c(1-\ell)},\quad \ell=\frac{\ell_g}{L_s}
$$

*Uses:* S4, A3. *Operation:* series resistances; ratio of fluxes. *Checked by:* `check_s6` in `scratch/check.py`: reading (b) r_b = L_s*eps_c/(l_g + eps_c*(L_s - l_g)) ; reading (a) r_a = l_g*eps_c/(l_g + eps_c*(L_s - l_g)) ; D_v in r_b: False

### S11. Upper bound valid under both readings

Both ratios increase with $\epsilon_c$. Setting each to $\epsilon_q$ gives two bounds, and $\epsilon_{hi,a}-\epsilon_{hi,b}>0$ whenever $\epsilon_{hi,a}$ is finite. So reading (b) binds, and the bound below holds under both. The worst case is the thinnest grain in the longest sample: at $\ell=5/90$, $\epsilon_{hi}=2.92\times10^{-3}$; for $\ell\ge1$, $\epsilon_{hi}=\epsilon_q$.

$$
\epsilon_c\le\epsilon_{hi}(\ell)=\frac{\epsilon_q\ell}{1-\epsilon_q(1-\ell)}=\frac{\epsilon_q\ell_g}{L_s-\epsilon_q(L_s-\ell_g)}
$$

*Uses:* S10, A4. *Operation:* solve $r_b=\epsilon_q$ for $\epsilon_c$; comparison with $r_a=\epsilon_q$. *Checked by:* `check_s6` in `scratch/check.py`: hb - solution_b: 0 ; ha - solution_a: 0 ; d r_b/d eps > 0 ; ha - hb = l_g eps_q (L_s - l_g)/(product of two negative factors) > 0 ; eps_hi at l_g = 5,10,25,50,100 um (L_s = 90 um): 2.92e-3, 5.81e-3, 1.44e-2, 2.84e-2, 5.00e-2

### S12. Lower bound on eps_c

By S9, only positivity is required. I add one design rule (A5): grain rows should be no weaker than the ice rows that the no-grain model already solves, where $A=a_s$ falls to its floor. This gives $\epsilon_c\ge\delta_a(1+\delta_a)/2$, so the smallest storage and conductance in the $\rho_v$ rows stays at the S107-level floor. It is a conditioning rule, not a physical bound.

$$
\epsilon_c\ge\epsilon_{lo}=\frac{\delta_a(1+\delta_a)}{2}=5.0\times10^{-6}
$$

*Uses:* S3, S7, S9, A5. *Operation:* set $\epsilon_c\ge\min_\phi a_s$. *Checked by:* `check_s2` in `scratch/check.py`: min a_s over phi in [1, 1+4 da]: 5.00005e-06 = da(1+da)/2

### S13. Value, margin and rule

Rule: $\epsilon_c$ is the geometric mean of $\epsilon_{lo}$ and $\epsilon_{hi}(\ell_{min})$, rounded down to a power of ten. With $\ell_{min}=5/90$ this gives $10^{-4}$. The margins are 29 to the upper bound and 20 to the lower one. The leak is then $r_b=1.8\times10^{-3}$ for a 5 $\mu$m grain in 90 $\mu$m and $1.8\times10^{-4}$ for 50 $\mu$m, with $r_a\approx10^{-4}$, at every temperature from $-80$ to $0\,^\circ$C. No mesh rule is needed, because $\epsilon_c$ is not a length.

$$
\epsilon_c=10^{\lfloor\log_{10}\sqrt{\epsilon_{lo}\epsilon_{hi}(5/90)}\rfloor}=10^{-4},\quad \frac{\epsilon_{hi}}{\epsilon_c}=29.2,\quad \frac{\epsilon_c}{\epsilon_{lo}}=20.0
$$

*Uses:* S11, S12. *Operation:* numeric evaluation of the value rule. *Checked by:* `check_s6` in `scratch/check.py`: eps_lo=5.0001e-06 eps_hi(5/90)=2.9155e-03 geo mean=1.2074e-04 -> eps_c=1e-04 ; margins hi/eps=29.2 eps/lo=20.0 ; leak(1e-4) r_b = 1.797e-03 (5 um), 1.800e-04 (50 um), r_a = 9.98e-05

### S14. Req. 4.3: water and energy counted through the outputs

The outputs are $f_{ice}=S_g\phi$ and $f_{gas}=S_g(1-\phi)$ (clamped to $[0,1]$ in $\phi$ for round-off only). The stored totals are conserved exactly (S6). The counted totals differ from the stored ones by the pointwise identity below. The $\epsilon_c$ part is a fixed offset that changes only as grain vapor changes. Relative to the vapor, it is at most $1.5\times10^{-5}$ for 0.1 $\rho_{vs}$ swings at porosity 0.4. The $\delta_a$ part is at most $\delta_a\rho_{vs}/\rho_i\le5.3\times10^{-11}$ of the ice.

$$
m_t-m_{out}=\rho_v\big[\delta_aS_g\phi+\epsilon_c(1-S_g)\big],\qquad e_t-e_{out}=L_{sub}\rho_v\big[\delta_aS_g\phi+\epsilon_c(1-S_g)\big]
$$

*Uses:* S5, S6, S13. *Operation:* algebraic identity. *Checked by:* `check_s5` in `scratch/check.py`: m_t - m_out: rho_v*(S_g*delta_a*phi - S_g*eps_c + eps_c) ; e_t - e_out: L_sub*rho_v*(same) ; rho_vs(273.15)/rho_i = 5.28e-06 ; offset drift no ice: 1.5e-05

### S15. Dependence on the time step

The identity of S14 holds pointwise and does not depend on $\Delta t$. Conservation of $\int m_t$ is exact for the continuous equations. The time-discrete scheme conserves it only up to the product term below, because $F_0$ is a chain rule and $m_t$ is bilinear in $(\phi,\rho_v)$. Per backward-Euler step, the error is $(1-\delta_a)S_g\Delta\phi\Delta\rho_v$, at most $\rho_{vs}/\rho_i\le5.3\times10^{-6}$ of the ice change. It is $O(\Delta t)$ in total, and it vanishes with $\Delta t$. The energy equation has the analogous term $(c_i\rho_i-C_g)S_g\Delta\phi\Delta T_K$.

$$
m_t^{n+1}-m_t^n-\Delta t\,F_0^{n+1}=(1-\delta_a)S_g(\phi^{n+1}-\phi^n)(\rho_v^{n+1}-\rho_v^n)
$$

*Uses:* S5, S6. *Operation:* difference of $m_t$ between time levels minus $\Delta t\,F_0^{n+1}$. *Checked by:* `check_s5` in `scratch/check.py`: BE: [m(n+1)-m(n)] - dt*F0(n+1) = -S_g*(delta_a - 1)*(phi_n - phi_n1)*(rho_n - rho_n1)

### S16. Req. 4.5 and 4.8

The $\phi$ equation is the S174 one, unchanged, so its maximum principle (S174 S10) keeps $\phi\in[0,1]$, and the S174 extension makes $\phi=1$ in band and grain under pore ice. Then $f_{gas}=S_g(1-\phi)=0$ exactly under ice, so there is no gas layer. $f_{ice}=0$ exactly where $S_g=0$ (before, it was $\le\delta_w$). The fractions add to 1 with the grain. $\rho_v\ge0$ follows as in S152 S13, now with $A>0$ everywhere. None of this depends on $\Delta t$ for the continuous equations; the discrete B-spline overshoot of S174 S14 depends on $\Delta t$ without the initialization.

$$
f_{ice}+f_{gas}+(1-S_g)=1,\quad f_{gas}|_{\phi=1}=0,\quad f_{ice}|_{S_g=0}=0,\quad 0\le f_{ice},f_{gas}\le S_g
$$

*Uses:* S2, S7, A2. *Operation:* evaluation of the output maps; maximum principle of S174 S10. *Checked by:* `check_s5` in `scratch/check.py`: f_ice + f_gas + grain: 1 ; f_ice at S_g=0: 0 ; f_gas at phi=1: 0

### S17. RP_D state: s_bar clip and the a_s kink

At $-20\,^\circ$C, $\lambda_c=34.8$, so $\lambda_cU_s=\pm3.48$: the clip is active and 2.98 away from its kink. The kink is crossed at $|U_s|=0.0144$ during relaxation, but there $\bar s$ enters only through $\tau_\phi$, which multiplies $\partial_t\phi+G_{lim}$, and that factor is 0 because $\phi\equiv0$ is an exact rest state ($f'=g'=F_{wet}=0$). So the clip is smooth for RP_D and I keep it. The S164 $a_s$ sits exactly on its Min(.,1) kink at $\phi=0$, with one-sided slopes $-(1-\delta_a)$ and 0, so it is non-smooth. S3 replaces it: the change is 0 on $[0,1+\delta_a/4]$, $(1-\delta_a)|\phi|$ for $\phi<0$, and at most $\delta_a/2$ for $\phi>1$.

$$
\lambda_cU_s=\pm3.48,\ \ \tau_\phi(\partial_t\phi+G_{lim})=0;\qquad \partial_\phi a_s^{S164}\big|_{0^\pm}\in\{-(1-\delta_a),0\}\ \to\ \partial_\phi a_s=-(1-\delta_a)
$$

*Uses:* S3, A6. *Operation:* numeric evaluation at $T=253.15$ K, $U_s=\pm0.1$, $\phi=0$. *Checked by:* `check_s7` in `scratch/check.py`: lam_c=34.827 lam_c U=+-3.483 clip active, distance to kink 2.983 ; crossing at |U|=0.01436 ; Q(s_cap)=1.26596 Q'(s_cap)=0.6303 ; at phi=0: g'=0, f'=0 ; G_lim first factor 0 ; S164 a_s Min argument 1.0 (at kink) ; new slope -0.99999 both sides

### S18. Units of every term

Every term of $R_m$ is in kg m$^{-3}$ s$^{-1}$ and every term of $R_e$ in W m$^{-3}$; $\epsilon_c$, $a_s$, $A$ and $\epsilon_{hi}$ are dimensionless.

$$
[\rho_iS_g\partial_t\phi]=[A\partial_t\rho_v]=[\nabla\cdot\mathbf J_c]=\mathrm{kg\,m^{-3}\,s^{-1}},\quad [C_v\partial_tT_K]=[L_{sub}\nabla\cdot\mathbf J_c]=[\nabla\cdot k_v\nabla T_K]=\mathrm{W\,m^{-3}}
$$

*Uses:* S6, S11. *Operation:* pint evaluation of each term. *Checked by:* `check_units` in `scratch/check.py`: water: {'kilogram / meter ** 3 / second'} ; energy: {'kilogram / meter / second ** 3'} (= W m^-3) ; eps_hi units: True

## Result

$$
\Big(\partial_t\big[\rho_iS_g\phi+\rho_vA\big]+\nabla\cdot\big(S_g\mathbf J+\mathbf J_c\big),\ \ \partial_t\big[C_v(T_K-T_0)+L_{sub}\rho_vA\big]-\nabla\cdot\big(k_v\nabla T_K-L_{sub}(S_g\mathbf J+\mathbf J_c)\big),\ \ a_s-\delta_a-(1-\delta_a)g_c(\phi),\ \ \epsilon_c-\frac{\epsilon_q\ell_g}{L_s-\epsilon_q(L_s-\ell_g)},\ \ \tfrac{\delta_a(1+\delta_a)}{2}-\epsilon_c,\ \ \epsilon_c-10^{-4}\Big)=0,\quad A=S_ga_s+\epsilon_c(1-S_g),\ \mathbf J_c=-\epsilon_c(1-S_g)D_v\frac{\nabla(\rho_vT_K)}{T_K},\ C_v=c_i\rho_iS_g\phi+C_gS_g(1-\phi)+c_r\rho_r(1-S_g),\ k_v=k_iS_g\phi+k_aS_g(1-\phi)+k_r(1-S_g)\ \text{(entries 4 and 5 are}\le0)
$$

Graded SymPy form:

```
(Derivative(rho_i*S_g(x, y, z)*phi(x, y, z, t) + rho_v(x, y, z, t)*(S_g(x, y, z)*a_s(phi(x, y, z, t)) + eps_c*(1 - S_g(x, y, z))), t) + Derivative(S_g(x, y, z)*J_x(x, y, z, t) + (-eps_c*(1 - S_g(x, y, z))*D_v(T_K(x, y, z, t))*Derivative(rho_v(x, y, z, t)*T_K(x, y, z, t), x)/T_K(x, y, z, t)), x) + Derivative(S_g(x, y, z)*J_y(x, y, z, t) + (-eps_c*(1 - S_g(x, y, z))*D_v(T_K(x, y, z, t))*Derivative(rho_v(x, y, z, t)*T_K(x, y, z, t), y)/T_K(x, y, z, t)), y) + Derivative(S_g(x, y, z)*J_z(x, y, z, t) + (-eps_c*(1 - S_g(x, y, z))*D_v(T_K(x, y, z, t))*Derivative(rho_v(x, y, z, t)*T_K(x, y, z, t), z)/T_K(x, y, z, t)), z), Derivative((c_i*rho_i*S_g(x, y, z)*phi(x, y, z, t) + C_g*S_g(x, y, z)*(1 - phi(x, y, z, t)) + c_r*rho_r*(1 - S_g(x, y, z)))*(T_K(x, y, z, t) - T_0) + L_sub*rho_v(x, y, z, t)*(S_g(x, y, z)*a_s(phi(x, y, z, t)) + eps_c*(1 - S_g(x, y, z))), t) - Derivative((k_i*S_g(x, y, z)*phi(x, y, z, t) + k_a*S_g(x, y, z)*(1 - phi(x, y, z, t)) + k_r*(1 - S_g(x, y, z)))*Derivative(T_K(x, y, z, t), x) - L_sub*(S_g(x, y, z)*J_x(x, y, z, t) + (-eps_c*(1 - S_g(x, y, z))*D_v(T_K(x, y, z, t))*Derivative(rho_v(x, y, z, t)*T_K(x, y, z, t), x)/T_K(x, y, z, t))), x) - Derivative((k_i*S_g(x, y, z)*phi(x, y, z, t) + k_a*S_g(x, y, z)*(1 - phi(x, y, z, t)) + k_r*(1 - S_g(x, y, z)))*Derivative(T_K(x, y, z, t), y) - L_sub*(S_g(x, y, z)*J_y(x, y, z, t) + (-eps_c*(1 - S_g(x, y, z))*D_v(T_K(x, y, z, t))*Derivative(rho_v(x, y, z, t)*T_K(x, y, z, t), y)/T_K(x, y, z, t))), y) - Derivative((k_i*S_g(x, y, z)*phi(x, y, z, t) + k_a*S_g(x, y, z)*(1 - phi(x, y, z, t)) + k_r*(1 - S_g(x, y, z)))*Derivative(T_K(x, y, z, t), z) - L_sub*(S_g(x, y, z)*J_z(x, y, z, t) + (-eps_c*(1 - S_g(x, y, z))*D_v(T_K(x, y, z, t))*Derivative(rho_v(x, y, z, t)*T_K(x, y, z, t), z)/T_K(x, y, z, t))), z), a_s(phi(x, y, z, t)) - (delta_a + (1 - delta_a)*g_c(phi(x, y, z, t))), eps_c - eps_q*l_g/(L_s - eps_q*(L_s - l_g)), delta_a*(1 + delta_a)/2 - eps_c, eps_c - 1/10000)
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Vapor leak through grains via $\mathbf J_c$ (term kept) | With $\epsilon_c=10^{-4}$, $r_b=1.8\times10^{-3}$ for a 5 $\mu$m grain in a 90 $\mu$m sample, $1.8\times10^{-4}$ for 50 $\mu$m grains, and $r_a\approx10^{-4}$, at every temperature. This is a departure from brief 3.4 that is 17 times smaller than with S164's $\epsilon_g$. Its latent heat is conserved exactly. |
| Grain vapor storage not counted in the outputs (term kept) | $\epsilon_c(1-S_g)\rho_v$ per unit volume: a fixed offset whose change is at most about $1.5\times10^{-5}$ of the pore vapor for $0.1\rho_{vs}$ swings at porosity 0.4. |
| $\delta_a$ vapor under ice not counted in the outputs (term kept) | $\delta_aS_g\phi\rho_v\le5.3\times10^{-11}$ of the ice mass, as S164 L6. |
| Time-discrete conservation error from the chain-rule $F_0$ | $(1-\delta_a)S_g\Delta\phi\Delta\rho_v$ per step, at most $5.3\times10^{-6}$ of the ice change per step and $O(\Delta t)$ overall; the continuous equations are exact. |
| C$^1$ (not C$^\infty$) bend of $g_c$ for $\phi\in[1+\delta_a/4,1+3\delta_a/4]$ | Only reached by Newton overshoot beyond $\phi=1+2.5\times10^{-6}$; $g_c''$ jumps by $2/\delta_a$ there. It sits away from every physical state. |
| Change of $C_v$, $k_v$ in grains from dropping the $\delta_w$ pore weight | Relative change about $\delta_w=10^{-6}$ of the grain values; zero at $S_g=1$. |
| $\bar s$ clip kink at $\|\lambda_cU_s\|=s_{cap}$ in ice-bearing states (kept) | Not active at RP_D (multiplied by an exact 0). In ice states $dQ_s/d\bar s$ jumps by 0.63 there, a kink in $\tau_\phi(\rho_v)$; see questions. |

## Questions

- {'to': 'foreman', 'text': 'S176 (its S1-S5 and the Q1, Q2, Q5 texts), the S107 model and critic review (b) were not in my inputs. I worked from the task statement, S164, S174 and S152 only. If S176 S1-S5 define the grain conductance with $\\nabla\\rho_v$ rather than $\\nabla(\\rho_vT_K)/T_K$, or define its storage differently, please say so. I chose the gas-like form so that the grain behaves as a gas of weight $\\epsilon_c$ for both storage and flux.'}
- {'to': 'foreman', 'text': 'What is the largest test-domain length along a flux? I used $L_s=90\\,\\mu$m. The bound is $\\epsilon_{hi}=\\epsilon_q\\ell/(1-\\epsilon_q(1-\\ell))$ with $\\ell=\\ell_g/L_s$. For a longer domain $\\epsilon_{hi}$ falls in proportion. $\\epsilon_c=10^{-4}$ stays below it for $L_s$ up to about $2.6$ mm with 5 $\\mu$m grains.'}
- {'to': 'foreman', 'text': 'The $\\bar s$ clip is smooth at RP_D, so I kept it. In states with ice it is a kink in $\\tau_\\phi(\\rho_v)$ at $\|U_s\|=s_{cap}/\\lambda_c$ (0.0144 at $-20\\,^\\circ$C). A C$^1$ replacement that leaves every value with $\|\\lambda_cU_s\|\\le s_{cap}-\\delta_s$ or $\\ge s_{cap}+\\delta_s$ unchanged is $\\bar s=x-[\\max(x-s_{cap}+\\delta_s,0)^2-\\max(x-s_{cap}-\\delta_s,0)^2]/(4\\delta_s)$ (and its mirror), with a largest change of $\\delta_s/4$ at the corner. Should a later step adopt it?'}
- {'to': 'foreman', 'text': 'The new stored-ice map changes to_contract ($f_{ice}=S_g\\min(\\max(\\phi,0),1)$, $f_{gas}=S_g-f_{ice}$) and from_contract ($\\phi=\\min(\\max(I_c/\\max(S_g,\\delta_w),0),1)$). The params eps_g, eps_gc and eps_lo, and the functions sig_g, a_r, lam_s, kap, phi_e (old form), dphi_e and J_g, become unused or replaced. l_g and L_s are used only in the derived bound of eps_c. w_wt and delta_w remain only in the $\\phi$ equation and in from_contract. The model-file step should make these edits.'}

