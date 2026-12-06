# 20261125-201254_S085_derive

Run `20261127-161331_20261125-201254_S085_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> One small derivation step: recompute the mesh-budget spacing h_b for the S078 model, which has 4 unknown fields (psi_s, phi, rho_v, T). S048's budget assumed 5 fields. Use the same method as S048 (the h_bud step), with the S049/S071 revisions to the resolution lengths. The case is the 90 um x 48 um 2D sample at alpha_c >= 1e-3, capped at 8 processes x 100,000 unknowns (requirement 4.10). Then recompute the values that follow from h_b: W, xi_g and ell_s, each with its elements-per-length ratio. Check each against its derived bounds from S048/S049/S050/S071 and the known-limit figures of S078. Report the new unknown count and its margin under the cap. If a bound is no longer met, say which one and do not adjust it. This is user decision 2026-11-27 (main session): recompute h_b for 4 fields. Note: the saturation law and the diffusivity law now come from parameters.json (group user_selected_laws) and need no literature citation; this step does not change them.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen approach (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size over the ranges of the brief. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...); for a bound on a numerical length, return length - bound (an upper bound) or bound - length (a lower bound). Declare every symbol and function you use in symbols, with units and a typical SI value; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example u(x, y, z, t). A number from the literature is a declared symbol whose meaning names the claim id it comes from.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $h_b$ | mesh spacing from the 4.10 unknown budget with 4 fields (this step), 0.14766 um | $\mathrm{m}$ | 1.48e-07 | introduced |
| $N_f$ | number of unknown fields of the S078 model (psi_s, phi, rho_v, T) | 1 | 4 | introduced |
| $L_x$ | sample length in x (90 um, requirement 4.10) | $\mathrm{m}$ | 9e-05 | introduced |
| $L_y$ | sample length in y (48 um, requirement 4.10) | $\mathrm{m}$ | 4.8e-05 | introduced |
| $N_u$ | unknown cap: 8 processes x 100,000 unknowns | 1 | 8e+05 | introduced |
| $p$ | spline degree (2); nodes per direction = elements + p (S048 A4) | 1 | 2 | introduced |
| $u$ | inverse mesh spacing 1/h used to solve the budget quadratic | $\mathrm{m^{-1}}$ | 6.77e+06 | introduced |
| $n_x$ | integer number of elements in x of a realizable mesh (609 at floor(L_x/h_b)) | 1 | 609 | introduced |
| $n_y$ | integer number of elements in y of a realizable mesh (325 at floor(L_y/h_b)) | 1 | 325 | introduced |
| $W$ | ice-gas interface width (numerical length, S039/S048), value c_W h_b | $\mathrm{m}$ | 1.48e-07 | introduced |
| $c_W$ | mesh-rule factor W >= c_W h, 1 (S048 S2) | 1 | 1 | introduced |
| $\xi_g$ | width of the sharpened wall indicator psi (numerical length, S043/S048), value c_xi h_b | $\mathrm{m}$ | 1.05e-07 | introduced |
| $c_\xi$ | mesh-rule factor xi_g >= c_xi h, 5/7.0131 = 0.7130 (S048 S2) | 1 | 0.713 | introduced |
| $\delta_g$ | allowed wall shift from smoothing, h/2 (S049 A5 choice h_vox/2 with h_vox = h) | $\mathrm{m}$ | 7.38e-08 | introduced |
| $\ell_s$ | smoothing length of psi_s (numerical length, S049), value sqrt(2 delta_g/kappa_gmax) | $\mathrm{m}$ | 6.08e-07 | introduced |
| $\kappa_{g,max}$ | largest grain-surface curvature, 1/(2.5 um) (S049 A5) | $\mathrm{m^{-1}}$ | 4e+05 | introduced |
| $m$ | sharpening exponent ell_s/xi_g | 1 | 5.77 | introduced |
| $\epsilon_\chi$ | allowed (W chi)^2 thin-interface error, 0.04 (S048) | 1 | 0.04 | introduced |
| $R_{min}$ | smallest ice radius of curvature to be represented | $\mathrm{m}$ | 2.5e-06 | introduced |
| $s_{cap}$ | tilt clip of the U-dependent tau_phi, 0.5 (S049 S5) | 1 | 0.5 | introduced |
| $\gamma_{iv}$ | ice-vapor surface energy (parameters.json) | $\mathrm{J\,m^{-2}}$ | 0.109 | introduced |
| $m_w$ | mass of a water molecule (parameters.json) | $\mathrm{kg}$ | 2.99e-26 | introduced |
| $\rho_i$ | ice density (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $k_B$ | Boltzmann constant (parameters.json) | $\mathrm{J\,K^{-1}}$ | 1.38e-23 | introduced |
| $T_{hi}$ | highest temperature of the brief, 273.15 K | $\mathrm{K}$ | 273 | introduced |
| $U_{i,max}$ | largest interface supersaturation in a simulation | 1 | 0.008 | introduced |
| $\epsilon_q$ | allowed relative heat or vapor-flux error across a gas layer, 0.05 (S048) | 1 | 0.05 | introduced |
| $\ell_T$ | thinnest gas layer carrying the heat or vapor flux of a test | $\mathrm{m}$ | 2.5e-05 | introduced |
| $J_k$ | ice-air jump coefficient 3.352 (S042) | 1 | 3.35 | introduced |
| $k_a$ | air conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 0.02 | introduced |
| $k_i$ | ice conductivity (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 2.29 | introduced |
| $G_g$ | gas-gradient coefficient 3.3612 of the Gibbs-Thomson temperature offset (S042) | 1 | 3.36 | introduced |
| $m_{ra}$ | grain-air interface-resistance coefficient 3.7532 (S043) | 1 | 3.75 | introduced |
| $b_{min}$ | thickness of the thinnest grain, neck or pore throat | $\mathrm{m}$ | 5e-06 | introduced |
| $x_{leak}$ | root x of (x/m) 2^(m-1) e^(-x/2)/B_m = eps_leak (S049 S9); 17.92 at m = 5.771 | 1 | 17.9 | introduced |
| $B_m$ | integral of sech^m over the real line, sqrt(pi) Gamma(m/2)/Gamma((m+1)/2) (S049) | 1 | 1.09 | introduced |
| $\epsilon_{leak}$ | allowed leak conductance ratio, 0.01 (S048/S071) | 1 | 0.01 | introduced |
| $\epsilon_c$ | allowed relative error of an ice-grain contact length, 0.1 (S047/S048) | 1 | 0.1 | introduced |
| $\ell_c$ | smallest ice-grain contact length to be represented | $\mathrm{m}$ | 7e-06 | introduced |
| $\sin\theta$ | sine of the contact angle (run condition) | 1 | 0.342 | introduced |
| $\cos\theta$ | cosine of the contact angle (run condition) | 1 | 0.94 | introduced |
| $\chi_c$ | ice-surface curvature at the contact line | $\mathrm{m^{-1}}$ | 2e+05 | introduced |
| $\epsilon_\theta$ | allowed contact-angle error, 2 degrees | 1 | 0.0349 | introduced |
| $C_Y$ | Yu-trend angle-error coefficient 0.5848 (S048 S8) | 1 | 0.585 | introduced |
| $\epsilon_\kappa$ | allowed wall-curvature correction xi_g kappa_g, 0.05 (S049) | 1 | 0.05 | introduced |
| $h_{vox}$ | staircase step of pore_mask (h for a 0/1 nodal mask, 0 for area fractions) | $\mathrm{m}$ | 1.48e-07 | introduced |
| $A_{st}$ | coefficient 0.5054 rad of the staircase-tilt fit (S049 S6) | 1 | 0.505 | introduced |
| $b_{st}$ | exponent 0.6801 of the staircase-tilt fit (S049 S6) | 1 | 0.68 | introduced |
| $\epsilon_s$ | allowed wall tilt from the staircase, 2 degrees | 1 | 0.0349 | introduced |
| $\theta_{st}$ | largest wall tilt from a 0/1 mask staircase, A_st (h_vox/ell_s)^b_st | 1 | 0.193 | introduced |
| $b_{th}(\ell_s,\delta_g)$ | smallest grain or pore thickness whose walls shift by at most delta_g: root of b/2 - ell_s arccosh(e^(b/(2 ell_s))/2) = delta_g (S049 S8) | $\mathrm{m}$ | 1.39e-06 | introduced |
| $T$ | temperature at which a bound is evaluated | $\mathrm{K}$ | 200 | introduced |
| $\alpha_c$ | condensation coefficient (run condition) | 1 | 0.001 | introduced |
| $P_{vs}(T)$ | saturation vapor pressure over ice, parameters.json group user_selected_laws | $\mathrm{Pa}$ | 0.0357 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density m_w P_vs(T)/(k_B T), parameters.json user_selected_laws | $\mathrm{kg\,m^{-3}}$ | 6.15e-07 | introduced |
| $D_v(T)$ | vapor diffusivity D_wa0 (T/T_wa0)^n_wa, parameters.json user_selected_laws | $\mathrm{m^{2}\,s^{-1}}$ | 1.16e-05 | introduced |
| $\gamma_T(T)$ | d ln rho_vs/dT from the parameters.json law | $\mathrm{K^{-1}}$ | 0.159 | introduced |
| $d_0(T)$ | capillary length gamma_iv m_w/(rho_i k_B T) | $\mathrm{m}$ | 1.33e-09 | introduced |
| $\beta_{sub}(T)$ | Hertz-Knudsen coefficient sqrt(2 pi m_w/(k_B T))/alpha_c | $\mathrm{s\,m^{-1}}$ | 8.4 | introduced |
| $\ell_k$ | kinetic length beta_sub D_v | $\mathrm{m}$ | 9.8e-05 | introduced |
| $\ell_p$ | pore-scale diffusion distance and leak ice thickness, 10 um (S048 A5) | $\mathrm{m}$ | 1e-05 | introduced |
| $\Delta T_p$ | temperature difference across one pore, 1 K x ell_p/90 um (S048 A5) | $\mathrm{K}$ | 0.111 | introduced |
| $U_i$ | interface supersaturation of a kinetics-limited surface in the sample | 1 | 0.008 | introduced |
| $\lambda_c(T)$ | coupling constant sqrt2 W/(6 d_0) (S041) | 1 | 26 | introduced |
| $s$ | interface tilt lam_c U_i | 1 | 0.21 | introduced |
| $\delta_a$ | gas-factor floor 1e-5 (S071/S078) | 1 | 1e-05 | introduced |
| $\ln(\sqrt2\,\delta_a^{-3/2})$ | log factor of the ice-tail shortening, 17.616 (S078) | 1 | 17.6 | introduced |
| $c_t$ | shortening of a flat ice slab by its conducting tails, sqrt2 W ln_t (S078) | $\mathrm{m}$ | 3.68e-06 | introduced |
| $\ell_{k,max}$ | largest kinetic length, at T_hi and alpha_c = 1e-4 (S071) | $\mathrm{m}$ | 0.00154 | introduced |
| $\ell_{p,min}$ | thinnest ice slab with leak ratio <= eps_leak (S071 S7/S078 S9) | $\mathrm{m}$ | 3.99e-06 | introduced |
| $r_{leak}$ | leak conductance of an ice slab relative to a gas gap with Hertz-Knudsen faces (S078) | 1 | 0.0049 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm; $T$ from 193.15 to 273.15 K with differences of order 1 K; $\alpha_c\in[10^{-4},1]$; $\theta$ from $20^\circ$ to $160^\circ$.
- **A2.** A2: The S078 model has $N_f=4$ fields ($\psi_s,\phi,\rho_v,T$), on a uniform degree-2 spline mesh with nodes = elements + 2 per direction (S048 A4), in the 2D 90 by 48 $\mu$m sample capped at $N_u=8\times10^5$ unknowns (requirement 4.10).
- **A3.** A3: Method of S048 S12: the budget is taken as an equality, and every bound other than the mesh rules is an upper bound, so $W=c_Wh_b$ and $\xi_g=c_\xi h_b$ with $c_W=1$, $c_\xi=0.7130$.
- **A4.** A4: Value rule of S049 S9 for $\ell_s$, with S049 A5's choice $\delta_g=h_{vox}/2$ and $h_{vox}=h$ (the mask is sampled at the mesh nodes), and $\kappa_{g,max}=1/(2.5\,\mu$m$)$. So $\ell_s=\sqrt{h_b/\kappa_{g,max}}$.
- **A5.** A5: Sample conditions and tolerances of S048 A5/S049 A5 ($\ell_p=10\,\mu$m, 1 K per 90 $\mu$m, $\epsilon_q=0.05$, $\epsilon_c=0.1$, $\epsilon_\theta=\epsilon_s=2^\circ$, $\epsilon_\chi=0.04$, $\epsilon_{leak}=0.01$, $\epsilon_\kappa=0.05$, $s_{cap}=0.5$), with $\rho_{vs}$ and $D_v$ from parameters.json (user_selected_laws).

## Derivation

### S1. Budget equation for 4 fields and its root

S048 S12 set the unknown count of the 90 by 48 $\mu$m sample on a degree-2 spline mesh equal to the cap. The only change is $N_f=4$, because S078 S12 dropped $\phi_t$; the fields are now $\psi_s,\phi,\rho_v,T$. With $u=1/h$ the equation is a quadratic with one positive root. The same code returns S048's 0.16518 $\mu$m for $N_f=5$.

$$
N_fL_xL_yu^2+2N_f(L_x+L_y)u+4N_f-N_u=0\ \Rightarrow\ h_b=\frac1u=0.14766\,\mu\mathrm m\quad(N_f=5:\ 0.16518\,\mu\mathrm m)
$$

*Uses:* given, A2, A3. *Operation:* set $N_f(L_x/h+p)(L_y/h+p)=N_u$ with $N_f=4$, $p=2$; solve the quadratic in $u=1/h$. *Checked by:* `check_s1` in `scratch/check.py`: S1: quadratic in u=1/h: L_x*L_y*N_f*u**2 + 2*L_x*N_f*u + 2*L_y*N_f*u + 4*N_f - N_u ; h_b(5 fields) = 0.16518 um (S048 0.16518) ; h_b(4 fields) = 0.14766 um ; budget at h_b: 800000.0 ; ratio h4/h5 = 0.8939 (sqrt(4/5) = 0.8944)

### S2. Unknown count and margin

At $h_b$ the count equals the cap, so the margin is 0. But $L_x/h_b=609.50$ and $L_y/h_b=325.07$ are not whole numbers. Rounding the element counts down gives a mesh the solver can build: $609\times325$ elements, with spacings 0.14778 and 0.14769 $\mu$m, 799,188 unknowns and a margin of 812. A mesh of square elements ($n_x=15k$, $n_y=8k$) allows at most $k=40$: $h=0.15\,\mu$m, 775,376 unknowns, margin 24,624 (3.1%).

$$
N_f(n_x+2)(n_y+2)=4\cdot611\cdot327=799{,}188\le N_u\ (\text{margin }812);\quad 4\cdot602\cdot322=775{,}376\ (h=0.15\,\mu\mathrm m,\ \text{margin }24{,}624)
$$

*Uses:* S1. *Operation:* evaluate $N_f(n_x+2)(n_y+2)$ at $n=L/h_b$, at $\lfloor L/h_b\rfloor$, and at the largest square-element mesh. *Checked by:* `check_s2` in `scratch/check.py`: S2: continuous h_b: n_x = 609.50, n_y = 325.07, unknowns 800000, margin 0 ; square-element mesh k=40: n_x=600, n_y=320, h = 0.1500 um, unknowns 775376, margin 24624 (3.08%) ; k=41: unknowns 814440 ; floor(L/h_b): n_x=609, n_y=325, h_x=0.14778, h_y=0.14769 um, unknowns 799188, margin 812

### S3. W and xi_g at the new spacing

By the S048 S12 value rule, every other bound on $W$ and $\xi_g$ is an upper bound, so both sit at their mesh minimums. Their ratios to $h$ do not change.

$$
W=c_Wh_b=0.14766\,\mu\mathrm m,\qquad\xi_g=c_\xi h_b=0.7130\,h_b=0.10528\,\mu\mathrm m
$$

*Uses:* S1, A2. *Operation:* substitute $h_b$ into the S048 S2 mesh rules taken as equalities. *Checked by:* `check_s3` in `scratch/check.py`: S3: W = c_W h_b = 0.14766 um ; xi_g = c_xi h_b = 0.10528 um ; c_xi = 0.7130

### S4. ell_s and the sharpening exponent

S049 S9 sets $\ell_s$ at its curved-wall upper bound, with $\delta_g=h_{vox}/2$ and $h_{vox}=h$ (S049 A5). So $\ell_s=\sqrt{h/\kappa_{g,max}}$ scales as $\sqrt h$, not as $h$. Its ratio to $h$ rises from 3.89 to 4.11. The exponent $m=\ell_s/\xi_g$ follows.

$$
\ell_s=\sqrt{\frac{2\delta_g}{\kappa_{g,max}}}=\sqrt{\frac{h_b}{\kappa_{g,max}}}=0.6076\,\mu\mathrm m,\qquad m=\frac{\ell_s}{\xi_g}=5.771
$$

*Uses:* S1, S3, A4. *Operation:* substitute $\delta_g=h_b/2$ into the S049 S9 value rule; divide by $\xi_g$. *Checked by:* `check_s4` in `scratch/check.py`: S4: delta_g = h_b/2 = 0.07383 um ; ell_s = sqrt(2 delta_g/kappa_gmax) = sqrt(h_b R_g) = 0.6076 um ; check S049 at old h: 0.6426 um (S049 0.6426) ; m = ell_s/xi_g = 5.7713

### S5. Elements per length

The resolution counts are the spacings across the 0.015 to 0.985 width of each profile. That width is $5.918W$ for $\phi$ and $7.013$ lengths for the exponential profiles of $\psi$ and $\psi_s$. The $\phi$ and $\psi$ counts are fixed by the mesh rules. The $\psi_s$ count grows.

$$
\frac{W}{h_b}=1\ (5.92\ \text{spacings}),\quad\frac{\xi_g}{h_b}=0.713\ (5.00),\quad\frac{\ell_s}{h_b}=4.115\ (28.9;\ \text{S049: }27.3)
$$

*Uses:* S3, S4. *Operation:* divide each profile width by $h_b$. *Checked by:* `check_s5` in `scratch/check.py`: S5: phi width 5.9179 W ; psi (and psi_s) width 7.0131 length ; per-length ratios: W/h = 1.0000, xi_g/h = 0.7130, ell_s/h = 4.1147 ; spacings across 0.015-0.985: phi 5.918, psi 5.000, psi_s 28.86 (S049: 27.28)

### S6. Bounds on W (entries 8-11)

I evaluate the S048/S049 upper bounds on $W$ at $W=0.14766\,\mu$m. Each bound is linear in $W$, so the test lengths each one needs shrink by 0.894. The coupling bound uses the S049 cap $s_{cap}=0.5$ that the U-dependent $\tau_\phi$ of S078 still uses.

$$
R_{min}\ge\frac{W}{\sqrt{\epsilon_\chi}}=0.738\,\mu\mathrm m,\ U_{i,max}\le\frac{6s_{cap}d_0(T_{hi})}{\sqrt2W}=0.0135,\ \ell_T\ge\frac{2J_k(1-k_a/k_i)W}{\epsilon_q}=19.6\,\mu\mathrm m,\ \ell_T\ge\frac{2G_gW}{\epsilon_q}=19.9\,\mu\mathrm m
$$

*Uses:* S3, given. *Operation:* solve each S049 entry 1-4 for the length or supersaturation it needs. *Checked by:* `check_s6` in `scratch/check.py`: S6: R1 R_min >= 0.7383 um ; R2 U_imax <= 0.01352 (s_cap) [0.00468 without Q] ; R3 ell_T >= 19.626 um ; R4 ell_T >= 19.853 um ; at ell_T = 10 um: heat 0.0981, GT 0.0993

### S7. Bounds on xi_g (entries 12-18)

I evaluate the $\xi_g$ entries at $\xi_g=0.10528\,\mu$m and $W=h_b$. The leak root depends on $m$, so I re-solve the S049 S9 leak law at $m=5.771$; it reproduces S049's 17.486 at $m=5.457$. The angle lower bound scales as $W^2/\xi_g\propto h$, so it gains margin. The curvature bound $\xi_g\kappa_{g,max}\le\epsilon_\kappa$ gains margin, from 6% to 16%.

$$
x_{leak}(5.771)=17.92:\ b_{min}\ge1.887\,\mu\mathrm m;\ \ell_T\ge\frac{2m_{ra}\xi_g}{\epsilon_q}=15.8\,\mu\mathrm m;\ \ell_c\ge5.01\ (\text{foot}),\ 5.16\,\mu\mathrm m\ (\text{Yu}),\ 20^\circ;\ \frac{0.2235\cos^2\theta W^2\chi_c}{\epsilon_\theta\sin\theta}=0.072<\xi_g;\ \frac{1}{\kappa_{g,max}}\ge\frac{\xi_g}{\epsilon_\kappa}=2.11\,\mu\mathrm m
$$

*Uses:* S3, S4, given. *Operation:* substitute $W$, $\xi_g$, $m$; root of $\frac{x}{m}\frac{2^{m-1}e^{-x/2}}{B_m}=\epsilon_{leak}$ (Brent). *Checked by:* `check_s7` in `scratch/check.py`: S7: R6 ell_T >= 15.805 um ; x_leak(m=5.457) = 17.4859 (S049 17.486) ; x_leak(m=5.7713) = 17.9196 ; R7 b_min >= 1.8865 um ; R8 ell_c >= 5.0085 um (20 deg) ; R9 lower bound 0.07209 um vs xi_g 0.10528 um (entry -0.03318 um) ; R10 ell_c >= 5.1568 um ; R12 1/kappa_gmax >= 2.1055 um (have 2.5 um; margin 15.8%) ; R13 xi_g - ell_s = -0.5023 um

### S8. Bounds on ell_s (entries 19-20)

The thin-feature threshold $b_{th}$ is re-solved at the new $\ell_s$ and $\delta_g$; the same code reproduces S049's 1.442 $\mu$m. The staircase entry still fails for a 0/1 mask, as in S049: the tilt drops only from $11.5^\circ$ to $11.1^\circ$, and $2^\circ$ would need $\ell_s\approx51h$. With an area-fraction mask ($h_{vox}=0$) the entry holds.

$$
b_{th}(\ell_s,\delta_g)=1.391\,\mu\mathrm m\le b_{min};\qquad\theta_{st}=A_{st}\Big(\frac{h_b}{\ell_s}\Big)^{b_{st}}=11.1^\circ\ (0/1\ \text{mask, fails}),\ \ h_{vox}=0:\ \text{holds}
$$

*Uses:* S4, given. *Operation:* root of $b/2-\ell_s\,\mathrm{arccosh}(e^{b/2\ell_s}/2)=\delta_g$; evaluate $\theta_{st}=A_{st}(h_{vox}/\ell_s)^{b_{st}}$. *Checked by:* `check_s8` in `scratch/check.py`: S8: b_th(S049) = 1.4419 um (S049 1.442) ; R16 b_th = 1.3910 um ; approx ell_s ln(ell_s/delta_g) = 1.2806 um ; R14 0/1 mask: theta_st = 11.06 deg (S049 11.50) ; needs ell_s >= 7.516 um = 50.9 h ; entry R14 = 6.908 um ; R15 ell_s - sqrt(2 delta_g/kappa) = 0.0e+00

### S9. Sample tilt with the parameters.json laws

Entry 9 needs the expected $U_i$ of the 4.10 sample. I recompute it as in S049 S1, now with $\rho_{vs}$ and $D_v$ from the user-selected laws in parameters.json. $\lambda_c\propto W$, so the tilt falls by 0.894. The largest tilt is 0.210 at 193 K and $\alpha_c=10^{-3}$, below $s_{cap}=0.5$. The largest $U_i$ is 0.0080, below the 0.0135 of S6.

$$
s=\frac{\sqrt2W}{6d_0}\,\frac{\gamma_T\Delta T_p}{2}\frac{\ell_k}{\ell_k+\ell_p}=0.210,\,0.177,\,0.152\ (\alpha_c=10^{-3}),\quad\le0.0024\ (\alpha_c=1)
$$

*Uses:* S3, A5. *Operation:* evaluate $s=\lambda_cU_i$, $U_i=\frac{\gamma_T\Delta T_p}{2}\frac{\ell_k}{\ell_k+\ell_p}$ at 193, 233, 273 K and $\alpha_c=10^{-3},1$. *Checked by:* `check_s10` in `scratch/check.py`: S10: T=193.15 a=0.001: rho_vs=6.1531e-07 D_v=1.1632e-05 gT=0.1592 U_i=8.025e-03 lam_c=26.16 s=0.2099 ; T=233.15 a=0.001: U_i=5.599e-03 lam_c=31.58 s=0.1768 ; T=273.15 a=0.001: rho_vs=4.8498e-03 U_i=4.104e-03 lam_c=36.99 s=0.1518 ; a=1: s=0.0022, 0.0024, 0.0024 ; d0/xi_g = 1.264e-02, 1.047e-02, 8.937e-03

### S10. Known-limit figures of S071 and S078

Some known limits scale with $W$ or $\xi_g$. The ice-tail shortening $c_t=\sqrt2W\ln(\sqrt2\delta_a^{-3/2})$ falls to 3.68 $\mu$m. So the $\delta_a$ upper bound rises to $2.05\times10^{-5}$ ($\delta_a=10^{-5}$ still holds), and the thinnest ice with at most 1% leak falls to 6.76 $\mu$m and 3.99 $\mu$m. The initial-ice loss bound $\xi_g/2b_i$ falls to 1.05% for a 5 $\mu$m layer. One figure gets worse: the residual wall term $d_0/\xi_g$ of S048 S14 rises to 0.89-1.26%.

$$
c_t=3.679\,\mu\mathrm m,\ \delta_a\le\epsilon_{leak}\frac{\ell_p-c_t}{\ell_p+2\ell_{k,max}}=2.05\times10^{-5},\ r_{leak}=4.88\times10^{-3},\ \ell_{p,min}=6.76,\,3.99\,\mu\mathrm m,\ \frac{\xi_g}{2b_i}=1.05\%,\ \frac{d_0}{\xi_g}=0.89\text{--}1.26\%
$$

*Uses:* S3, given. *Operation:* substitute $W$ and $\xi_g$ into S078 S9, S071 S15 and S048 S14. *Checked by:* `check_s9` in `scratch/check.py`: S9: ln_t = 17.6160 ; c_t = 3.6787 um (S078 4.115) ; ell_kmax = 1.5376 mm ; delta_a upper bound 2.0489e-05 (S078 1.907e-05) ; leak ratio at 1e-5: 4.8807e-03 (S078 5.243e-3) ; thinnest ice <=1%: 6.761 um (a=1e-4), 3.990 um (a=1e-3) (S078 7.198, 4.427) ; S071 initial-ice loss for 5 um layer: 1.0528e-02 (S071 1.178e-2) ; (delta_a/W)^2 = 4.5863e+03 m^-2

### S11. Units

Each new relation is checked with pint. The budget and $m$ are dimensionless, and every length rule and bound has meters on both sides. The other entries are S049's, already checked there.

$$
[N_f(L_x/h_b+2)(L_y/h_b+2)]=[m]=1,\qquad[W]=[\xi_g]=[\ell_s]=[\delta_g]=[\sqrt{2\delta_g/\kappa_{g,max}}]=\mathrm m
$$

*Uses:* S1, S3, S4, S6, S7. *Operation:* pint evaluation of both sides of each new or re-evaluated relation. *Checked by:* `check_units` in `scratch/check.py`: UNITS: budget:ok(dimensionless) W rule:ok(meter) xi rule:ok(meter) delta_g:ok(meter) ell_s rule:ok(meter) m:ok(dimensionless) R2:ok(meter) R3:ok(meter) R9:ok(meter) R12:ok(meter)

### S12. Collected result

Entries 1-6 are the value rule at 4 fields ($=0$). Entry 7 is the integer-mesh budget ($\le0$, margin 812 at $609\times325$). Entries 8-20 are the S049 bounds with S049's $h$ replaced by $h_b$ ($\le0$). The check parses the tuple and finds every name declared. With an area-fraction mask and the test lengths $\ell_T=25$, $\ell_c=7$, $b_{min}=5$, $R_{min}=2.5\,\mu$m, it finds every bound $\le0$.

$$
(R_1,\dots,R_6)=0,\qquad(R_7,\dots,R_{20})\le0
$$

*Uses:* S1, S2, S3, S4, S6, S7, S8. *Operation:* collect the relations. *Checked by:* `check_result` in `scratch/check.py`: RESULT: len 20 ; undeclared [] ; values: 0, 0, 0, 0, 1.2e-22, -8.9e-16, -812, -3.52e-07, -1.02e-07, -4.04e-08, -3.83e-08, -6.13e-08, -1.74e-07, -7.25e-08, -3.32e-08, -3.76e-08, -1.97e-08, -5.02e-07, -6.08e-07, -3.61e-06 ; value rule True ; bounds 7-20 all <= 0: True

## Result

$$
\Big(N_f\big(\tfrac{L_x}{h_b}+2\big)\big(\tfrac{L_y}{h_b}+2\big)-N_u,\ W-c_Wh_b,\ \xi_g-c_\xi h_b,\ \delta_g-\tfrac{h_b}{2},\ \ell_s-\sqrt{2\delta_g/\kappa_{g,max}},\ m-\tfrac{\ell_s}{\xi_g},\ N_f(n_x+2)(n_y+2)-N_u,\ W-\sqrt{\epsilon_\chi}R_{min},\ W-\tfrac{6s_{cap}\gamma_{iv}m_w}{\sqrt2\rho_ik_BT_{hi}U_{i,max}},\ W-\tfrac{\epsilon_q\ell_T}{2J_k(1-k_a/k_i)},\ W-\tfrac{\epsilon_q\ell_T}{2G_g},\ \xi_g-\tfrac{\epsilon_q\ell_T}{2m_{ra}},\ \xi_g-\tfrac{b_{min}}{x_{leak}},\ \xi_g-\tfrac{\epsilon_c\ell_c\sin\theta-0.4901W}{|\cos\theta|},\ \tfrac{0.2235\cos^2\theta W^2\chi_c}{\epsilon_\theta\sin\theta}-\xi_g,\ \xi_g-\tfrac{\epsilon_\theta\sin\theta\,\ell_c}{C_Y},\ \xi_g-\tfrac{\epsilon_\kappa}{\kappa_{g,max}},\ \xi_g-\ell_s,\ h_{vox}\big(\tfrac{A_{st}}{\epsilon_s}\big)^{1/b_{st}}-\ell_s,\ b_{th}(\ell_s,\delta_g)-b_{min}\Big);\ \text{entries 1-6}=0\ (h_b=0.14766\,\mu\mathrm m,\ W=0.14766,\ \xi_g=0.10528,\ \ell_s=0.6076\,\mu\mathrm m,\ m=5.771),\ \text{entries 7-20}\le0
$$

Graded SymPy form:

```
(N_f*(L_x/h_b + 2)*(L_y/h_b + 2) - N_u, W - c_W*h_b, xi_g - c_xi*h_b, delta_g - h_b/2, ell_s - (2*delta_g/kappa_gmax)**(1/2), m_sh - ell_s/xi_g, N_f*(n_x + 2)*(n_y + 2) - N_u, W - eps_chi**(1/2)*R_min, W - 6*s_cap*gamma_iv*m_w/(2**(1/2)*rho_i*k_B*T_hi*U_imax), W - eps_q*ell_T/(2*J_k*(1 - k_a/k_i)), W - eps_q*ell_T/(2*G_g), xi_g - eps_q*ell_T/(2*m_ra), xi_g - b_min/x_leak, xi_g - (eps_c*ell_c*sin_theta - 0.4901291*W)/(cos_theta**2)**(1/2), 0.2235172*cos_theta**2*W**2*chi_c/(eps_th*sin_theta) - xi_g, xi_g - eps_th*sin_theta*ell_c/C_Y, xi_g - eps_kg/kappa_gmax, xi_g - ell_s, h_vox*(A_st/eps_s)**(1/b_st) - ell_s, b_th(ell_s, delta_g) - b_min)
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Integer element counts in the budget | $h_b$ gives $L_x/h_b=609.5$ elements, which is not a whole number. The buildable $609\times325$ mesh has spacings up to 0.14778 $\mu$m, 0.08% above $h_b$. Taking $W=c_W\max(h_x,h_y)$ there changes every $W$- and $\xi_g$-figure by 0.08%. Both meshes are reported; the choice is a question to the foreman. |
| Change of the saturation law from Murphy-Koop to the parameters.json law | It enters only the sample tilt and $U_i$ of S9: $\rho_{vs}(193.15)$ differs by 0.08% (6.1531e-7 against 6.1483e-7), and the tilt changes by less than $10^{-3}$. The laws themselves are not changed here. |
| Unknown O(1) coefficients of the $(W\chi)^2$ and coupling errors, and the calibration of the Yu angle trend | Carried over unchanged from S048/S049. This step only rescales the lengths, by 0.894 for $W$ and $\xi_g$ and 0.946 for $\ell_s$. |
| Wall-clock limit (30 min) of 4.10 | It cannot be estimated without the solver. Dropping $\phi_t$ lowers the cost per unknown, but $h_b$ restores the unknown count to the cap. |

## Questions

- {'to': 'foreman', 'text': 'The budget equality gives h_b = 0.14766 um, but that is 609.5 x 325.07 elements, which is not a whole number. Which mesh should the model and the tests use? (a) 609 x 325 elements (h_x = 0.14778, h_y = 0.14769 um), 799,188 unknowns, margin 812 (0.1%), with W = c_W max(h_x, h_y) = 0.14778 um (0.08% above the values given here); (b) square elements of h = 0.15 um (600 x 320), 775,376 unknowns, margin 24,624 (3.1%), giving W = 0.15, xi_g = 0.1069 and ell_s = 0.6124 um; (c) keep h_b as the nominal value. All the bounds checked here hold for each option within their stated margins.'}
- {'to': 'foreman', 'text': 'Bounds that are still not met at h_b (not adjusted, same kind as before): (1) a 0/1 pore_mask staircase tilts the wall by 11.1 deg against 2 deg (S049 entry 14; 0/1 mask only). These are not bound failures but test-geometry minimums: (2) heat and temperature-gradient gas layers need ell_T >= 19.9 um (W) and 15.8 um (xi_g), down from 22.2 and 17.7 um; (3) contact lengths need ell_c >= 5.16 um at 20 and 160 deg, down from 5.77 um. Every other entry passes, with larger margins than before: R_min >= 0.74 um, U_i,max <= 0.0135 (expected 0.0080), b_min >= 1.89 um (leak, x_leak = 17.92 at m = 5.771), b >= 1.39 um (thin feature), grain radius >= 2.11 um (kappa_g xi_g, margin 16%). One error figure grows: the residual wall term d_0/xi_g rises to 0.89-1.26% (S048: 0.80-1.13%).'}
- {'to': 'foreman', 'text': "ell_s follows h through S049's choice delta_g = h_vox/2 with h_vox = h, so it scales as sqrt(h): 0.6076 um = 4.11 h, and m = 5.771 (was 5.457). The model file must update m_sh = ell_s/xi_g along with W and xi_g. If delta_g should instead stay tied to the input voxel size and not to the mesh, ell_s stays at 0.643 um and m becomes 6.11. Please confirm the S049 reading."}
- {'to': 'foreman', 'text': 'Updated known-limit figures for the model file and the tests (S078/S071 formulas at W = h_b): c_t = 3.68 um (was 4.12); the delta_a leak bound is 2.05e-5 (was 1.91e-5), and delta_a = 1e-5 still holds with leak ratio 4.9e-3; the thinnest ice with at most 1% leak is 6.76 um (alpha_c = 1e-4) and 3.99 um (alpha_c = 1e-3) (was 7.20 and 4.43); the initial-ice loss is 1.05% for a 5 um layer (was 1.18%); the largest sample tilt is s = 0.210 at 193 K and alpha_c = 1e-3 (was 0.235). The work order mentions a *choice.json in inputs/, but none was passed. It was not needed for this step.'}

