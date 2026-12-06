# 20261124-110337_S020_derive

Run `20261124-121824_20261124-110337_S020_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Repeat the S019 derivation with one change. S019 failed only because its symbol name 'Lambda' is reserved; its 11 steps passed when rerun. Rename that symbol, and avoid every other reserved SymPy or Python name (for example Lambda, lambda, E, I, N, S, O, Q, pi, beta, gamma, zeta, as symbol names). Use plain descriptive names that do not begin with an underscore. Keep the rest of the content. Background: S017 and S018 failed at the script check 'fractions in [0, 1]; every field has a test_range'. Every other check passed. The suspected quantities are the ice volume fraction as a function of phi and psi (S013 step 1) and the phi test_range. Show in small graded steps: (1) the range of phi that the S015 equation admits, and how it relates to the solver's phase_lo and phase_hi; (2) whether the S013 ice and gas fractions stay in [0, 1] for every psi in [0, 1] and every phi in that range, checked by script at the range ends and at interior samples; (3) only if they do not, a fraction map that stays in [0, 1], keeps ice + gas = psi and keeps the round trip invertible, with the consequences for the water and energy equations stated so that conservation stays exact; (4) a test_range for phi, T (degrees C) and rho_v (kg m^-3) consistent with the result, using only values from parameters.json or the solver, or values computed by a tool from them. Invent no values. Record every doubt as a question.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen model (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...). Declare every symbol and function you use in symbols, with units and a typical SI value at -20 C; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example phi(x, y, z, t).

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\psi$ | fixed grain field psi(x,y,z), 1 in pore space, 0 in grain (S013-S016) | 1 | 1 | introduced |
| $\phi$ | ice fraction of the pore space, phi(x,y,z,t), 1 ice, 0 gas (S013-S016) | 1 | 0.5 | introduced |
| $\rho_v$ | vapor density field rho_v(x,y,z,t) | $\mathrm{kg\,m^{-3}}$ | 0.000849 | introduced |
| $T$ | temperature field T(x,y,z,t), degrees C as in the solver | $\mathrm{degC}$ | -20 | introduced |
| $f_{ice}$ | ice volume fraction (output contract), f_ice(x,y,z,t) | 1 | 0.5 | introduced |
| $f_{gas}$ | gas volume fraction (output contract), f_gas(x,y,z,t) | 1 | 0.5 | introduced |
| $f_{grain}$ | grain volume fraction 1 - psi, f_grain(x,y,z) | 1 | 0 | introduced |
| $N_\phi$ | local (non-storage, non-flux) part of the S015 phi equation, moved to the right side: tau_phi d_t phi = div(psi eps^2 grad phi) + N_phi | 1 | 0.01 | introduced |
| $s$ | driving supersaturation (rho_v - rho_vs(T))/rho_i in the S015 phi equation | 1 | 1e-10 | introduced |
| $|\nabla\psi|$ | norm of the gradient of psi | $\mathrm{m^{-1}}$ | 3e+05 | introduced |
| $\tau_\phi$ | phase-field relaxation time (S015 S11) | $\mathrm{s}$ | 5.86e+03 | introduced |
| $\lambda_\phi$ | phase-field coupling constant (S015 S11) | 1 | 4.58e+09 | introduced |
| $\cos\theta$ | cosine of the Young contact angle (parameters.json theta = 90 deg) | 1 | 0 | introduced |
| $\epsilon$ | interface width read from the solver (from: eps) | $\mathrm{m}$ | 8.58e-07 | introduced |
| $\rho_i$ | density of ice (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $\rho_{vs}(T)$ | saturation vapor density over flat ice, rho_a b p_vs/(p_atm - p_vs) with the ASHRAE p_vs, argument T in degrees C (parameters.json rho_a, b_vs, p_atm, ashrae_K0..K5, T_abs0) | $\mathrm{kg\,m^{-3}}$ | 0.000849 | introduced |
| $T_0$ | reference temperature of the run (parameters.json T0) | $\mathrm{K}$ | 253 | introduced |
| $T_{abs0}$ | 0 degrees C in kelvin (parameters.json T_abs0) | $\mathrm{K}$ | 273 | introduced |
| $\phi_{lo}^{solver}$ | lower phase bound used by the solver (value not in my inputs) | 1 | 0 | introduced |
| $\phi_{hi}^{solver}$ | upper phase bound used by the solver (value not in my inputs) | 1 | 1 | introduced |
| $\phi_{lo}^{test}$ | lower end of the phi test_range | 1 | 0 | introduced |
| $\phi_{hi}^{test}$ | upper end of the phi test_range | 1 | 1 | introduced |
| $T_{lo}^{test}$ | lower end of the T test_range, 2(T0 - T_abs0) in degrees C | $\mathrm{degC}$ | -40 | introduced |
| $T_{hi}^{test}$ | upper end of the T test_range, 0 degrees C (ice-only model, no liquid water) | $\mathrm{degC}$ | 0 | introduced |
| $\rho_{v,lo}^{test}$ | lower end of the rho_v test_range | $\mathrm{kg\,m^{-3}}$ | 0 | introduced |
| $\rho_{v,hi}^{test}$ | upper end of the rho_v test_range, rho_vs(T_test_hi) | $\mathrm{kg\,m^{-3}}$ | 0.00505 | introduced |
| $C(\psi,\phi)$ | volumetric heat capacity of S016, psi phi C_i + psi(1-phi) C_a + (1-psi) C_g | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 9.01e+05 | introduced |
| $k(\psi,\phi)$ | effective conductivity of S016, psi phi k_i + psi(1-phi) k_a + (1-psi) k_g | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.16 | introduced |
| $D_v(T)$ | vapor diffusivity D_v0((T+T_abs0)/T_abs0)^n_D, T in degrees C (S013 S12) | $\mathrm{m^{2}\,s^{-1}}$ | 1.9e-05 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm, around $-20\,^\circ$C (work order).
- **A2.** A2: The S015 $\phi$ equation, with $\tau_\phi>0$ and bounded coefficients $s$, $\|\nabla\psi\|$, satisfies the comparison principle of semilinear parabolic equations (the diffusion coefficient $\psi\epsilon^2$ is nonnegative, and the equation is an ODE where $\psi=0$), and the initial $\phi$ lies in $[0,1]$ (S015 A4 sets 0 in the grain).
- **A3.** A3: The T test_range is the interval symmetric about the run temperature $T_0-T_{abs0}$ whose upper end is $0\,^\circ$C; the model has no liquid water, so it is not used above $0\,^\circ$C.

## Derivation

### S1. Local part of the phi equation factors as phi(1-phi)

Write the S015 equation as $\tau_\phi\partial_t\phi=\nabla\cdot(\psi\epsilon^2\nabla\phi)+N_\phi$. Every local term carries the factor $\phi(1-\phi)$, so $N_\phi$ vanishes at $\phi=0$ and at $\phi=1$ for any $\psi$, $s$, $|\nabla\psi|$ and $\cos\theta$.

$$
N_\phi=\phi(1-\phi)\Big[-\psi(1-2\phi)+\psi\lambda_\phi\,\phi(1-\phi)\,s+\epsilon\cos\theta\,|\nabla\psi|\Big],\qquad s=\frac{\rho_v-\rho_{vs}(T)}{\rho_i}
$$

*Uses:* given. *Operation:* collect the non-storage, non-flux terms of S015 R_phi and factor. *Checked by:* `check_s1` in `scratch/check.py`: S1: N_phi(0) = 0 ; N_phi(1) = 0; N_phi / (phi(1-phi)) = ct*ep*gn - lam*ph*ps*s*(ph - 1) + ps*(2*ph - 1)

### S2. phi = 0 and phi = 1 are exact solutions

Substitute the constants $\phi\equiv0$ and $\phi\equiv1$ into the full S015 residual. The time derivative and the flux vanish for constants, and $N_\phi$ vanishes by S1. So both are solutions for any $\psi$, $\rho_v$ and $T$.

$$
R_\phi\big|_{\phi\equiv0}=0,\qquad R_\phi\big|_{\phi\equiv1}=0\quad\forall\,\psi,\rho_v,T
$$

*Uses:* S1. *Operation:* substitute phi = 0 and phi = 1 into R_phi. *Checked by:* `check_s2` in `scratch/check.py`: S2: R_phi[phi=0] = 0 ; R_phi[phi=1] = 0

### S3. The admitted range of phi is [0, 1]

S015 is a semilinear parabolic equation with $\tau_\phi>0$, diffusion coefficient $\psi\epsilon^2\ge0$ (an ODE where $\psi=0$), and a local term $N_\phi$ that is Lipschitz in $\phi$ for bounded $s$ and $|\nabla\psi|$. By the comparison principle (A2), the two solutions of S2 bound every solution whose initial data lie between them. So $[0,1]$ is invariant, and the equation admits exactly $\phi\in[0,1]$. The fractions are then valid if and only if the solver's phase bounds satisfy $0\le\phi_{lo}^{solver}$ and $\phi_{hi}^{solver}\le1$; their values are not in my inputs (question).

$$
0\le\phi(\cdot,0)\le1\ \Rightarrow\ 0\le\phi(\cdot,t)\le1\ \ \forall t>0
$$

*Uses:* S2, A2. *Operation:* comparison (maximum) principle with sub- and supersolutions 0 and 1. *Checked by:* `check_s3` in `scratch/check.py`: S3: explicit 1D runs (drive s = +-0.02, lambda = 50, cos theta = 0.5, 4000 steps): min phi = 0.000e+00, max phi = 1.000000 (an illustration with a monotone scheme, not a proof; a Galerkin/IGA discretization need not keep a discrete maximum principle)

### S4. The S013 fraction map and its identities

Restate the S013 step 1 map. The three fractions sum to 1, and ice plus gas equals $\psi$ identically for every $\phi$. The map is linear in $\phi$ with slope $\pm\psi$.

$$
f_{ice}=\psi\phi,\quad f_{gas}=\psi(1-\phi),\quad f_{grain}=1-\psi,\qquad f_{ice}+f_{gas}=\psi,\quad f_{ice}+f_{gas}+f_{grain}=1
$$

*Uses:* given. *Operation:* definition (S013 S1); sum and differentiate. *Checked by:* `check_s4` in `scratch/check.py`: S4: f_ice+f_gas+f_grain = 1 ; f_ice+f_gas = ps ; d f_ice/d phi = ps ; d f_gas/d phi = -ps

### S5. The fractions stay in [0, 1] on the admitted range

For $\psi\in[0,1]$ and $\phi\in[0,1]$, each fraction is a product of numbers in $[0,1]$, or one minus such a number, so it lies in $[0,1]$. The script confirms this at the four corners, on the edges and at interior samples. Outside $[0,1]$ the map fails for every $\psi>0$: $\phi=-0.01$ gives $f_{ice}<0$ and $\phi=1.01$ gives $f_{gas}<0$. So the failed check in S017 and S018 can only come from a $\phi$ test_range, or solver bounds, outside $[0,1]$.

$$
(\psi,\phi)\in[0,1]^2\ \Rightarrow\ f_{ice},f_{gas},f_{grain}\in[0,1];\qquad \phi<0\Rightarrow f_{ice}<0,\ \phi>1\Rightarrow f_{gas}<0\ (\psi>0)
$$

*Uses:* S3, S4. *Operation:* bound products on the unit square; evaluate at range ends and interior samples. *Checked by:* `check_s5` in `scratch/check.py`: S5: 10609 samples incl. corners: min fraction = 0.000e+00, max fraction = 1.000e+00, max |f_ice+f_gas-psi| = 1.1e-16, max |sum-1| = 1.1e-16; corners (0,0)->(0,0,1), (0,1)->(0,1,0), (1,0)->(0,0,1), (1,1)->(1,0,0); phi = -0.01: f_ice in [-1.0e-02, -1.0e-14]; phi = 1.01: f_gas in [-1.0e-02, -1.0e-14]

### S6. The round trip is exact, so no new fraction map is needed

Invert S4: $\psi=f_{ice}+f_{gas}$ and $\phi=f_{ice}/(f_{ice}+f_{gas})$ wherever $\psi>0$. Where $\psi=0$, $\phi$ is set to 0 (S015 A4). Since S5 holds on the whole admitted range, part (3) of the work order does not apply: the S013 map is kept, and the water (S014) and energy (S016) equations are unchanged, so their exact conservation is untouched.

$$
\psi=f_{ice}+f_{gas},\qquad \phi=\frac{f_{ice}}{f_{ice}+f_{gas}}\ (\psi>0),\qquad \phi=0\ (\psi=0)
$$

*Uses:* S4, S5. *Operation:* invert the map; round trip on a grid. *Checked by:* `check_s6` in `scratch/check.py`: S6: round trip max |psi_back - psi| = 1.1e-16, max |phi_back - phi| = 1.1e-16

### S7. Coefficients of the other equations are sign-correct on the range

$C$ and $k$ of S016 and the gas weight $\psi(1-\phi)$ of S013/S014 are bilinear in $(\psi,\phi)$, so their extremes on $[0,1]^2$ are at the corners. There $C\ge C_a>0$, $k\ge k_a>0$ and $\psi(1-\phi)\ge0$. So with the test_range $\phi\in[0,1]$ every storage and diffusion coefficient of the model has the right sign.

$$
\min_{[0,1]^2}C(\psi,\phi)=C_a,\quad \min_{[0,1]^2}k(\psi,\phi)=k_a,\quad \min_{[0,1]^2}\psi(1-\phi)=0
$$

*Uses:* S5, given. *Operation:* evaluate bilinear coefficients at the corners of the unit square. *Checked by:* `check_s7` in `scratch/check.py`: S7: C at corners = [2436000.0, 1400.004, 2436000.0, 1801240.0] min 1400.004 ; k at corners = [1.7, 0.02, 1.7, 2.29] min 0.02 ; gas weight psi(1-phi) min on corners = 0.0

### S8. T test_range from T0 and T_abs0

The run temperature is $T_0-T_{abs0}=-20\,^\circ$C. The upper end is $0\,^\circ$C ($T_{abs0}$ in kelvin), above which ice melts, and the model has no liquid water. The lower end is chosen symmetric about the run temperature, $2(T_0-T_{abs0})$ (A3, a choice; question). On this range the script finds $T+T_{abs0}>0$, $p_{vs}/p_{atm}\le6.0\times10^{-3}<1$, $\rho_{vs}$ positive and increasing, and $D_v>0$, so every law of the model is defined. The recomputed $\rho_{vs}(T_0)$ and $D_v(T_0)$ match parameters.json.

$$
T\in\big[2(T_0-T_{abs0}),\,0\big]=[-40,\,0]\ ^\circ\mathrm{C}
$$

*Uses:* given, A3. *Operation:* compute range ends from parameters.json; evaluate the laws on 401 samples. *Checked by:* `check_s8` in `scratch/check.py`: S8: T_run = T0 - T_abs0 = -20.000000 degC; T_test = [-40.000000, 0.000000] degC; min T+T_abs0 = 233.15 K > 0; max p_vs/p_atm = 6.034e-03 < 1; rho_vs in [1.0550e-04, 5.0472e-03] kg/m3, monotone increasing: True; D_v in [1.6353e-05, 2.1780e-05] m2/s; rho_vs(T0) recomputed = 8.4868527712e-04 vs parameters.json 8.4868527712e-04; D_v(T0) = 1.8979543001e-05 vs 1.8979543001e-05

### S9. rho_v test_range from rho_vs at the top of the T range

A density cannot be negative, so the lower end is 0. Because $\rho_{vs}$ increases with $T$ (S8), the largest saturation density on the T range is $\rho_{vs}(0\,^\circ\mathrm{C})$, computed by the tool from the ASHRAE law in parameters.json. That covers every saturated state in the T range, and supersaturated states at lower T.

$$
\rho_v\in\big[0,\,\rho_{vs}(T_{hi}^{test})\big]=[0,\,5.047\times10^{-3}]\ \mathrm{kg\,m^{-3}}
$$

*Uses:* S8. *Operation:* evaluate rho_vs at T_test_hi with the parameters.json law. *Checked by:* `check_s9` in `scratch/check.py`: S9: rho_v_test = [0, rho_vs(0 degC)] = [0, 5.047249e-03] kg/m3; rho_vs(T_test_lo) = 1.055003e-04; ratio rho_vs(0)/rho_vs(T0) = 5.9471

### S10. Collected result

Gather the kept fraction map (S4 to S6) and the three test_ranges (S3, S8, S9), each written as $R=0$. The phi test_range is the admitted range of S3. All names avoid reserved SymPy and Python names (script check), and every term is dimensionless or in the field's own units.

$$
\phi\in[0,1],\ T\in[2(T_0-T_{abs0}),0]\,^\circ\mathrm{C},\ \rho_v\in[0,\rho_{vs}(0\,^\circ\mathrm{C})];\ f_{ice}=\psi\phi,\ f_{gas}=\psi(1-\phi),\ f_{grain}=1-\psi
$$

*Uses:* S3, S6, S8, S9. *Operation:* collect S3, S6, S8, S9. *Checked by:* `check_names` in `scratch/check.py`: NAMES: reserved or clashing names among 50 used: []; UNITS: f_ice, f_gas, f_grain dimensionless; 2(T0 - T_abs0) -> -40.0 kelvin (difference, numerically the degC value); rho_a b p_vs/(p_atm - p_vs) -> kilogram / meter ** 3

## Result

$$
\Big(f_{ice}-\psi\phi,\ f_{gas}-\psi(1-\phi),\ f_{grain}-(1-\psi),\ \phi_{lo}^{test},\ \phi_{hi}^{test}-1,\ T_{lo}^{test}-2(T_0-T_{abs0}),\ T_{hi}^{test},\ \rho_{v,lo}^{test},\ \rho_{v,hi}^{test}-\rho_{vs}(T_{hi}^{test})\Big)=0
$$

Graded SymPy form:

```
(f_ice(x, y, z, t) - psi(x, y, z)*phi(x, y, z, t), f_gas(x, y, z, t) - psi(x, y, z)*(1 - phi(x, y, z, t)), f_grain(x, y, z) - (1 - psi(x, y, z)), phi_test_lo, phi_test_hi - 1, T_test_lo - 2*(T0 - T_abs0), T_test_hi, rho_v_test_lo, rho_v_test_hi - rho_vs(T_test_hi))
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Discrete overshoot of $\phi$ outside $[0,1]$ in the Galerkin/IGA solution | The continuous equation keeps $[0,1]$ (S3), but a higher-order Galerkin discretization has no discrete maximum principle, so small overshoots at sharp fronts are possible. Their size depends on the mesh and on $\epsilon$ and is not estimated here. S016 found that $C\le0$ for $\phi<-7.8\times10^{-4}$ in the gas. Not changed in the model; raised as a question. |
| Supersaturation above $\rho_{vs}(0\,^\circ$C$)$ | Near-equilibrium states have $\rho_v/\rho_{vs}-1\sim d_0\mathcal K\sim10^{-4}$, far below the factor 5.9 between $\rho_{vs}(0\,^\circ$C$)$ and $\rho_{vs}(T_0)$. |

## Questions

- {'text': "The work order asks how the admitted range relates to the solver's phase_lo and phase_hi, but their values are not in my inputs (no solver file or S019 answer was passed). The result is conditional: the contract fractions stay in $[0,1]$ if and only if $0\\le$ phase_lo and phase_hi $\\le1$. What are the solver's values?", 'to': 'foreman'}
- {'text': "The S019 answer was not in inputs/, so I redid the derivation from S013 to S016 and parameters.json rather than copying it. Should it be compared with S019's 11 steps?", 'to': 'foreman'}
- {'text': 'If the solver allows a discrete overshoot (phase_lo < 0 or phase_hi > 1), should the contract map be kept as $\\psi\\phi$ (then fractions can be slightly negative), or should a clipped map be used only in the output (which breaks the exact round trip only at the overshoot points)? This derivation keeps $\\psi\\phi$ and the test_range $[0,1]$.', 'to': 'foreman'}
- {'text': "The T test_range $[2(T_0-T_{abs0}),0]=[-40,0]\\,^\\circ$C is a choice (A3): symmetric about the run temperature, capped at the melting point. The brief's few K/mm over a $120\\,\\mu$m domain needs far less. Is a wider or narrower range wanted?", 'to': 'foreman'}
- {'text': 'The rho_v test_range is $[0,\\rho_{vs}(0\\,^\\circ\\mathrm{C})]=[0,5.047\\times10^{-3}]$ kg m$^{-3}$, computed from the ASHRAE law in parameters.json. Should the range instead be tied to the sampled T, for example $[0,\\rho_{vs}(T)]$?', 'to': 'foreman'}
- {'text': "parameters.json names the ice-vapor surface energy 'gamma', which is a reserved SymPy name. model.json will need another name for it, for example gamma_iv, if it appears.", 'to': 'foreman'}
- {'text': 'No instructions were found in the input files.', 'to': 'foreman'}

