# 20261124-110337_S058_derive

Run `20261124-154038_20261124-110337_S058_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Re-derive the eps-dependent kinetic parameters of the phi equation for candidate C, so that a flat ice front's speed and interface kinetics don't depend on the interface width. Evidence: locked flat-front test F1 passes at the base eps and F1_half fails at half that eps; every other test passes. Suspected quantities: the phase-field relaxation time and how it is matched to the kinetic coefficient beta. Check the thin-interface asymptotics, including any correction term from vapor diffusion through the diffuse layer. Also check that the form of beta matches (density versus supersaturation form, brief section 4), and that the time scaling is applied consistently. In graded small steps, give each parameter as a formula in eps and parameters.json constants only, under the name it will carry in model.json. Say whether S020's existing formulas change, and exactly which ones. Don't tune toward the test. If the S020 formulas are already correct, say so and name the next suspect term, with the evidence.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen model (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...). Declare every symbol and function you use in symbols, with units and a typical SI value at -20 C; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example phi(x, y, z, t).

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\lambda_\phi$ | phase-field coupling constant of the S015 phi equation (model.json name lambda_phi); depends on eps | 1 | 4.58e+09 | introduced |
| $\tau_\phi$ | phase-field relaxation time of the S015 phi equation (model.json name tau_phi); depends on eps | $\mathrm{s}$ | 5.76e+03 | introduced |
| $\rho_{vs}'(T_0)$ | slope d rho_vs/dT of the solver's saturation law at T_0, from parameters.json constants | $\mathrm{kg\,m^{-3}\,K^{-1}}$ | 8.15e-05 | introduced |
| $I_k$ | dimensionless integral set by the conductivity ratio k_i/k_a across the logistic layer, int_0^1 (1-p)^2(6p^2+3p+1)/(1+(r-1)p) dp | 1 | 0.0415 | introduced |
| $r$ | conductivity ratio k_i/k_a | 1 | 114 | introduced |
| $\ln$ | natural logarithm (SymPy built-in function) | 1 | 4.74 | introduced |
| $\epsilon$ | interface width read from the solver (from: eps); decay length of the logistic profile | $\mathrm{m}$ | 8.58e-07 | introduced |
| $a_1$ | thin-interface constant of this phi form (parameters.json a1 = 5; re-derived in S2) | 1 | 5 | introduced |
| $a_2$ | parameters.json a2, Karma-Rappel correction constant of the symmetric model; no longer used | 1 | 0.158 | introduced |
| $\rho_i$ | density of ice (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $d_0$ | capillary length, supersaturation form (parameters.json) | $\mathrm{m}$ | 1.01e-09 | introduced |
| $d_0'$ | capillary length in density form, d0 rho_vs0/rho_i | $\mathrm{m}$ | 9.37e-16 | introduced |
| $\rho_{vs}(T_0)$ | saturation vapor density at T_0 (parameters.json rho_vs) | $\mathrm{kg\,m^{-3}}$ | 0.000849 | introduced |
| $\beta$ | Hertz-Knudsen kinetic coefficient, density form (parameters.json beta) | $\mathrm{s\,m^{-1}}$ | 7.33 | introduced |
| $\beta_\sigma$ | kinetic coefficient, supersaturation form (parameters.json beta_sigma) | $\mathrm{s\,m^{-1}}$ | 7.94e+06 | introduced |
| $L$ | latent heat of sublimation (parameters.json L_sub) | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $k_i$ | thermal conductivity of ice (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 2.29 | introduced |
| $k_a$ | thermal conductivity of air (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 0.02 | introduced |
| $\rho_a$ | density of air (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 1.34 | introduced |
| $b$ | molar-mass ratio in the humidity ratio (parameters.json b_vs) | 1 | 0.62 | introduced |
| $K_0$ | ASHRAE coefficient 0 (parameters.json ashrae_K0) | $\mathrm{K}$ | -5.86e+03 | introduced |
| $K_2$ | ASHRAE coefficient 2 (parameters.json ashrae_K2) | $\mathrm{K^{-1}}$ | 0.0138 | introduced |
| $K_3$ | ASHRAE coefficient 3 (parameters.json ashrae_K3) | $\mathrm{K^{-2}}$ | -3.4e-05 | introduced |
| $K_4$ | ASHRAE coefficient 4 (parameters.json ashrae_K4) | $\mathrm{K^{-3}}$ | 2.7e-08 | introduced |
| $K_5$ | ASHRAE coefficient 5 (parameters.json ashrae_K5) | 1 | 0.692 | introduced |
| $T_0$ | reference temperature (parameters.json T0) | $\mathrm{K}$ | 253 | introduced |
| $\xi$ | coordinate normal to the flat front, moving with it, ice on the side xi > 0 | $\mathrm{m}$ | 1e-06 | introduced |
| $v$ | growth speed of the flat front (toward the gas) | $\mathrm{m\,s^{-1}}$ | 1e-09 | introduced |
| $\phi_0(\xi)$ | logistic profile 1/(1+exp(-xi/eps)) | 1 | 0.5 | introduced |
| $f(\phi)$ | double well phi^2(1-phi)^2/2, f'(phi)=phi(1-phi)(1-2phi) | 1 | 0.03 | introduced |
| $g(\phi)$ | coupling function phi^2(1-phi)^2 | 1 | 0.06 | introduced |
| $w(\xi)$ | normalized solvability weight 30 g(phi0) phi0' | $\mathrm{m^{-1}}$ | 1e+06 | introduced |
| $d(\xi)$ | local drive of the phi equation, (rho_v - rho_vs(T))/rho_i | 1 | 1e-10 | introduced |
| $d_a$ | drive built from the gas-side outer fields extrapolated to the phi=1/2 level | 1 | 1e-10 | introduced |
| $\mathcal K$ | curvature of the ice surface | $\mathrm{m^{-1}}$ | 1e+05 | introduced |
| $D_v$ | vapor diffusivity in air at T_0 (parameters.json D_v) | $\mathrm{m^{2}\,s^{-1}}$ | 1.9e-05 | introduced |
| $D_{heat}$ | S015 mean thermal diffusivity (k_i/C_i + k_a/C_a)/2; no longer used | $\mathrm{m^{2}\,s^{-1}}$ | 7.78e-06 | introduced |
| $k(\phi)$ | S016 conductivity at psi=1, k_a + (k_i - k_a) phi | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.16 | introduced |
| $c$ | integration constant of the inner heat problem, k_a G_a (minus the gas-side heat flux) | $\mathrm{W\,m^{-2}}$ | 0.01 | introduced |
| $A$ | latent heat released per unit front area and time, rho_i L v | $\mathrm{W\,m^{-2}}$ | 2.6 | introduced |
| $G_a$ | outer temperature gradient on the gas side | $\mathrm{K\,m^{-1}}$ | 1e+03 | introduced |
| $G_i$ | outer temperature gradient on the ice side | $\mathrm{K\,m^{-1}}$ | 1e+03 | introduced |
| $\theta$ | T + T_abs0 - T_0, temperature deviation from T_0 | $\mathrm{K}$ | 0.01 | introduced |
| $\Theta(\xi)$ | inner temperature minus the gas-side outer line, T - T_a(0) - G_a xi | $\mathrm{K}$ | 1e-08 | introduced |
| $T_a(0)$ | gas-side outer temperature extrapolated to the phi=1/2 level | $\mathrm{K}$ | 253 | introduced |
| $m$ | rho_vs'(T_0)/rho_i, drive change per kelvin | $\mathrm{K^{-1}}$ | 8.87e-08 | introduced |
| $\beta_{eff}$ | kinetic coefficient the phase-field front actually produces (density form), d_a/v | $\mathrm{s\,m^{-1}}$ | 7.33 | introduced |
| $h$ | grid spacing of the illustration solver | $\mathrm{m}$ | 2e-08 | introduced |
| $H$ | fixed physical grid spacing held while eps changes (illustration) | $\mathrm{m}$ | 4e-07 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm, around $-20\,^\circ$C (work order).
- **A2.** A2: Candidate C at $\psi\equiv1$, flat isotropic front: the $\phi$ equation of S015, the water equation of S043 (flux $(1-\phi)D_v\nabla\rho_v$, storage $(1-\phi)+\delta_v$) and the energy equation of S016 (arithmetic-mean $k(\phi)$).
- **A3.** A3: Thin-interface regime: $\lambda_\phi\|d\|\ll1$, and the Peclet numbers $v\epsilon/D_v$ and $v\epsilon C/k$ are $\ll1$, so the inner fields are quasi-static; the expansion is carried to first order in $\epsilon$.
- **A4.** A4: $\rho_{vs}(T)$ is linearized about $T_0$ inside the layer, and the constants are taken at $T_0$, as in S015 A6.
- **A5.** A5: The sharp-interface kinetic law refers to the gas-side outer fields ($\rho_v$ and $T$) extrapolated to the $\phi=1/2$ level set, where vapor is exchanged.
- **A6.** A6: Moure & Fu time-scaling factors $\xi_T=\xi_v=1$ (S015 A6). The new $\tau_\phi$ contains no diffusivity or heat capacity, so a rescaling of the storage terms would not change it in the quasi-static limit.

## Derivation

### S1. Flat-front profile and its two integrals

At $\psi=1$ the S015 equation is $\tau_\phi\partial_t\phi=\epsilon^2\nabla^2\phi-f'(\phi)+\lambda_\phi g(\phi)d$ with $d=(\rho_v-\rho_{vs}(T))/\rho_i$. Its equilibrium is the logistic profile, and the solvability condition below needs only two integrals of that profile.

$$
\epsilon^2\phi_0''-f'(\phi_0)=0,\quad \phi_0'=\frac{\phi_0(1-\phi_0)}{\epsilon},\quad \int\phi_0'^2d\xi=\frac{1}{6\epsilon},\quad \int g(\phi_0)\phi_0'\,d\xi=\frac{1}{30}
$$

*Uses:* given, A2. *Operation:* substitute the logistic profile; integrate over $\xi$ (change variable to $\phi$). *Checked by:* `check_s1` in `scratch/check.py`: S1: eps^2 phi0'' - f'(phi0) = 0 ; phi0' - phi0(1-phi0)/eps = 0 ; int phi0'^2 dxi = 1/(6*epsilon) ; int g(phi0) phi0' dxi = 1/30

### S2. Leading-order solvability fixes a1 = 5

Linearize about $\phi_0$ in the frame moving at $v$. Multiply by $\phi_0'$, which spans the kernel of the linear operator, and integrate. With a constant drive, this gives the Gibbs-Thomson length and the kinetic coefficient. Both have the constant 5, the same as parameters.json $a_1$ for this way of writing the equation.

$$
\frac{\tau_\phi v}{6\epsilon}=\frac{\lambda_\phi}{30}d-\frac{\epsilon\mathcal K}{6}\ \Rightarrow\ d_0'=\frac{5\epsilon}{\lambda_\phi},\quad \beta=\frac{5\tau_\phi}{\epsilon\lambda_\phi}\quad(a_1=5)
$$

*Uses:* S1, A3. *Operation:* multiply by $\phi_0'$ and integrate (solvability), with constant $d$. *Checked by:* `check_s2` in `scratch/check.py`: S2: kinetic: d = 5*tau*v/(epsilon*lambda) -> beta = 5*tau/(epsilon*lambda) ; static: d = 5*epsilon*kappa/lambda -> d0' = 5*epsilon/lambda ; so a1 = 5 = parameters.json a1 = 5.0

### S3. lambda_phi in matched forms (unchanged)

The drive $d$ is in density form, so the capillary length must be too: $d_0'=d_0\rho_{vs}(T_0)/\rho_i$ converts the supersaturation-form $d_0$ (brief section 4). Solving S2 for $\lambda_\phi$ gives exactly the S015 formula and value.

$$
\lambda_\phi=\frac{a_1\epsilon\rho_i}{d_0\rho_{vs}(T_0)}=4.578\times10^{9}\ \text{at the parameters.json }\epsilon
$$

*Uses:* S2, A4. *Operation:* solve $d_0'=a_1\epsilon/\lambda_\phi$ for $\lambda_\phi$ with $d_0'=d_0\rho_{vs}(T_0)/\rho_i$. *Checked by:* `check_s3` in `scratch/check.py`: S3: d0' = 9.3750e-16 m; lambda_phi = 4.5781e+09 (S015 4.5781e+09); a1 eps/d0' = 4.5781e+09; units dimensionless

### S4. Vapor is linear through the layer

The first-order correction comes from how the inner fields vary across the layer. In the S043 water equation the flux carries $(1-\phi)$, so vapor diffuses only through the gas (one-sided). Integrating the quasi-static inner equation once, with zero flux deep in the ice, gives a constant gradient. That gradient equals the gas-side outer gradient, so $\rho_v$ is exactly the gas-side outer line through the whole layer.

$$
\rho_iv\,\phi_0'=\partial_\xi\big[(1-\phi_0)D_v\partial_\xi\rho_v\big]\ \Rightarrow\ \partial_\xi\rho_v=-\frac{\rho_iv}{D_v}\ \text{for all }\xi
$$

*Uses:* given, A2, A3. *Operation:* integrate the quasi-static inner water equation once across the layer. *Checked by:* `check_s4` in `scratch/check.py`: S4: with rho_v' = -rho_i v/D: residual = 0 ; flux (1-phi0) D rho_v' -> 0 in ice: 0 ; gas-side gradient: -rho_i*v/D

### S5. No vapor correction: the a2 eps/D_v term is spurious

In the solvability integral of S2 the drive is weighted by $w=30g(\phi_0)\phi_0'$, which is even in $\xi$. A linear profile therefore contributes only its value at $\phi=1/2$, which is the gas-side extrapolated value. So vapor diffusion adds no $O(\epsilon)$ correction for this one-sided model. The Karma-Rappel term $a_2\epsilon/D_v$ of S015, derived for equal diffusivity on both sides, does not apply.

$$
\int w\,d\xi=1,\quad \int w\,\xi\,d\xi=0\ \Rightarrow\ \int w\,\frac{\rho_v(\xi)}{\rho_i}d\xi=\frac{\rho_v^{gas}(0)}{\rho_i}
$$

*Uses:* S2, S4. *Operation:* substitute S4 into the solvability integral; use the parity of $w$. *Checked by:* `check_s5` in `scratch/check.py`: S5: w(-xi) - w(xi) = 0 ; int w dxi = 1 ; int w xi dxi = 0

### S6. Inner temperature profile

The drive also contains $\rho_{vs}(T)$, so temperature variation inside the layer does enter. Integrating the quasi-static S016 energy equation at $\psi=1$ once gives the inner heat flux. Its two limits are the outer gradients, and together they give the Stefan condition $k_iG_i=k_aG_a-\rho_iLv$.

$$
\partial_\xi\big(k(\phi_0)\partial_\xi T\big)=-A\phi_0'\ \Rightarrow\ k(\phi_0)\partial_\xi T=c-A\phi_0,\quad A=\rho_iLv,\ G_a=\frac{c}{k_a},\ G_i=\frac{c-A}{k_i}
$$

*Uses:* given, A2, A3. *Operation:* integrate the quasi-static inner energy equation once. *Checked by:* `check_s6` in `scratch/check.py`: S6: d/dxi(k q) + A phi0' = 0 ; gas gradient c/k_a: c/k_a ; ice gradient: (-A + c)/k_i

### S7. Heat correction to the solvability integral

Write $T=T_a(0)+G_a\xi+\Theta(\xi)$ and linearize $\rho_{vs}$ about $T_0$, with $m=\rho_{vs}'(T_0)/\rho_i$. The odd part $G_a\xi$ drops out by S5. Only $\int w\Theta$ remains. Swapping the order of integration reduces it to one integral $I_k(r)$ of the conductivity ratio $r=k_i/k_a$, in closed form. It is proportional to the jump in the outer gradients.

$$
m\!\int\! w\,\Theta\,d\xi=m\,\epsilon\,r\,I_k\,(G_i-G_a)=-\frac{\rho_{vs}'(T_0)}{\rho_i}\frac{\epsilon I_k}{k_a}\big[\rho_iLv+(k_i-k_a)G_a\big],\quad I_k=\int_0^1\frac{(1-p)^2(6p^2+3p+1)}{1+(r-1)p}dp
$$

*Uses:* S5, S6, A4, A5. *Operation:* substitute S6 into the solvability integral; swap the order of integration. *Checked by:* `check_s7` in `scratch/check.py`: S7: int_p^1 g - (1-p)^3(6p^2+3p+1)/30 = 0; I(r) closed form = (3*r**3 - 21*r**2 + 21*r + log(r**(2*r**2*(r**2 - 5*r + 10))) - 3)/(2*(r**5 - 5*r**4 + 10*r**3 - 10*r**2 + 5*r - 1)); integrand_c + (r-1)/k_a * Ifun = 0; integrand_A + 1/k_a * Ifun = 0; r = k_i/k_a = 114.5; I(r) closed = 0.0415149867; quadrature = 0.0415149869; m eps I/k_a[-A-(r-1)c] - m eps r I (G_i-G_a) = 0

### S8. First-order kinetic relation and the corrected tau_phi

S2, S5 and S7 together give the gas-side drive as a function of $v$. The part proportional to $v$ is absorbed into $\tau_\phi$, so that the recovered coefficient is exactly the density-form $\beta$. The part proportional to $G_a$ cannot be absorbed, because it does not scale with $v$ (see S11). The vapor and $D_{heat}$ terms of S015 are gone. The heat term is $5.6\times10^{-5}$ of the leading term. The leading term $\epsilon\lambda_\phi\beta/a_1$ equals $\epsilon^2\beta_\sigma/d_0$, so the forms match.

$$
d_a=\frac{a_1\tau_\phi}{\epsilon\lambda_\phi}v-\frac{\rho_{vs}'(T_0)L\epsilon I_k}{k_a}v-\frac{\rho_{vs}'(T_0)\epsilon I_k(k_i-k_a)}{\rho_ik_a}G_a\ \Rightarrow\ \tau_\phi=\frac{\epsilon\lambda_\phi}{a_1}\Big(\beta+\frac{\rho_{vs}'(T_0)L\epsilon I_k}{k_a}\Big)
$$

*Uses:* S2, S3, S5, S7. *Operation:* collect terms proportional to $v$; solve for $\tau_\phi$. *Checked by:* `check_s8` in `scratch/check.py`: S8: a1 tau/(eps lam) - dr L eps I/k_a - beta = 0; tau_phi(new) = 5.764091e+03 s ; leading term eps lam beta/a1 = 5.763768e+03 s ; eps^2 beta_sigma/d0 = 5.763768e+03 s ; heat part / leading = 5.606e-05 ; S015 tau_phi = 5.860434e+03 s (ratio S015/new = 1.01671); units: beta -> second / meter; rho_vs' L eps/k_a -> second / meter; tau_phi -> 5.764091e+03 second

### S9. rho_vs'(T0) from parameters.json constants

Differentiate the S022 form of $\rho_{vs}$ at $T_0$, where $X=1$. The pressure ratio gives $d\ln X/dT$, and the humidity-ratio form gives $d\rho_{vs}/dX$. The result matches a central difference of the solver's ASHRAE law to $10^{-9}$.

$$
\rho_{vs}'(T_0)=\frac{\rho_{vs}(T_0)\big(\rho_ab+\rho_{vs}(T_0)\big)}{\rho_ab}\Big(-\frac{K_0}{T_0^2}+K_2+2K_3T_0+3K_4T_0^2+\frac{K_5}{T_0}\Big)=8.152\times10^{-5}\ \mathrm{kg\,m^{-3}K^{-1}}
$$

*Uses:* given. *Operation:* differentiate the S022 law at $T=T_0$. *Checked by:* `check_s9` in `scratch/check.py`: S9: drho_vs0 closed form = 8.15209960e-05 kg m^-3 K^-1 ; central difference of the ASHRAE law = 8.15209961e-05 ; rel diff -1.2e-09 ; Clausius-Clapeyron L rho_vs0/(R_v T0^2) = 8.12050e-05

### S10. Full flat-front check at eps and eps/2

An independent check: solve the coupled steady traveling-wave problem ($\phi$ from S015, water from S043, energy from S016, $\psi=1$) by Newton's method on a fine grid. Then measure $\beta_{eff}$ from the gas-side outer fields. With the S015 $\tau_\phi$ the front is 1.7% too slow-kinetic at $\epsilon$ and 0.83% at $\epsilon/2$, exactly $a_1a_2\epsilon(1/D_{heat}+1/D_v)/\beta$. With S8 the error is below $3\times10^{-5}$ at both widths.

$$
\frac{\beta_{eff}}{\beta}-1=\begin{cases}+1.67\times10^{-2},\ +0.83\times10^{-2}&\text{S015 }\tau_\phi\ (\epsilon,\ \epsilon/2)\\-2.9\times10^{-5},\ -1.3\times10^{-5}&\text{S8 }\tau_\phi\ (\epsilon,\ \epsilon/2)\end{cases}
$$

*Uses:* S8, S3. *Operation:* numerical solution of the 1D traveling-wave system; compare $\beta_{eff}$ with $\beta$. *Checked by:* `check_s10` in `scratch/check.py`: S10: flat-front traveling wave (h = eps/40, lambda u = 1e-3 at eps_b): S015 eps=1.0eps_b: beta_eff/beta-1=+1.669e-02; S015 eps=0.5eps_b: beta_eff/beta-1=+8.344e-03; new eps=1.0eps_b: beta_eff/beta-1=-2.938e-05; new eps=0.5eps_b: beta_eff/beta-1=-1.337e-05; S015 predicted offset a1 a2 eps (1/D_heat + 1/D_v)/beta = +1.677e-02 at eps_b, +8.386e-03 at eps_b/2

### S11. Remaining term: gas-gradient offset (finding)

The $G_a$ term of S8 is checked with an imposed gas-side gradient: the solver matches the prediction to 0.4%. The gas-side temperature is read at an effective point $\epsilon I_k(r-1)=4.7\epsilon$ from the $\phi=1/2$ level, because the arithmetic-mean $k(\phi)$ conducts like ice deep into the gas side of the layer. This term is $O(\epsilon)$ and halves at $\epsilon/2$. It is zero without a gas-side gradient. At 3 K/mm it is about 10 times the Gibbs-Thomson shift at $\mathcal K=10^5$ m$^{-1}$.

$$
\delta\rho_v=-\rho_{vs}'(T_0)\,\epsilon I_k\frac{k_i-k_a}{k_a}G_a,\qquad \epsilon I_k(r-1)=4.05\times10^{-6}\ \mathrm m
$$

*Uses:* S8, S7. *Operation:* numerical traveling wave with a temperature imposed at the gas end; compare with S7. *Checked by:* `check_s11` in `scratch/check.py`: S11: imposed gas gradient (theta = -0.1 K at the gas end): eps=1.0eps_b: G_a=3288.7 K/m, beta_eff/beta-1=-4.9245e+01, predicted -4.9422e+01; eps=0.5eps_b: G_a=6578.6 K/m, beta_eff/beta-1=-4.4503e+01, predicted -4.4602e+01; offset length eps I (r-1) = 4.045e-06 m = 4.712 eps; at G_a = 3000 K/m: delta rho = 9.89e-07 kg/m3 vs d0 kappa rho_vs0 (kappa=1e5) = 8.62e-08

### S12. Next suspect: resolution h/eps at fixed mesh

Every formula error above is proportional to $\epsilon$, so it shrinks at $\epsilon/2$. Alone, none of them can make F1 pass at $\epsilon$ and fail at $\epsilon/2$, unless F1_half compares the two widths with each other, where the S015 difference is 0.84%. The only ratio that grows when $\epsilon$ halves is $h/\epsilon$ at a fixed mesh. In the illustration solver, $\beta_{eff}$ errors go from $0.9\%$ at $h=\epsilon$ to $21\%$ at $h=2\epsilon$. An IGA mesh will differ, so this is evidence, not proof.

$$
\Big(\frac{\beta_{eff}}{\beta}-1\Big)_{h/\epsilon=0.25,\,0.5,\,1,\,2}=-5.5\times10^{-4},\ -2.1\times10^{-3},\ -9.4\times10^{-3},\ -2.1\times10^{-1}
$$

*Uses:* S10. *Operation:* repeat S10 with a fixed physical grid spacing $H$ at $\epsilon$ and $\epsilon/2$. *Checked by:* `check_s12` in `scratch/check.py`: S12: fixed mesh spacing H (2nd-order finite differences, illustration): H=0.25eps_b,h/eps=0.25: -5.49e-04; H=0.25eps_b,h/eps=0.5: -2.11e-03; H=0.5eps_b,h/eps=0.5: -2.13e-03; H=0.5eps_b,h/eps=1.0: -9.38e-03; H=1.0eps_b,h/eps=1.0: -9.40e-03; H=1.0eps_b,h/eps=2.0: -2.12e-01

### S13. Result as R = 0, with the closed form of I_k

Collect S3, S8, S9 and the closed form of S7 as four residuals. The model.json names are lambda_phi and tau_phi, as in S015. The new names drho_vs0 and I_k do not depend on $\epsilon$. The parsed expression vanishes at the parameters.json values, and $\tau_\phi$ scales as $\epsilon^2$ to $3\times10^{-5}$.

$$
\Big(\lambda_\phi-\tfrac{a_1\epsilon\rho_i}{d_0\rho_{vs}(T_0)},\ \tau_\phi-\tfrac{\epsilon\lambda_\phi}{a_1}\big(\beta+\tfrac{\rho_{vs}'(T_0)L\epsilon I_k}{k_a}\big),\ \rho_{vs}'(T_0)-[\text{S9}],\ I_k-\tfrac{3r^3-21r^2+21r-3+2r^2(r^2-5r+10)\ln r}{2(r-1)^5}\Big)=0
$$

*Uses:* S3, S7, S8, S9. *Operation:* collect; parse with SymPy; evaluate. *Checked by:* `check_result` in `scratch/check.py`: RESULT: parsed 4 residuals; relative residuals at eps_b: ['-2.1e-16', '-1.6e-16', '0.0e+00', '5.6e-09'] (last vs quadrature); values: lambda_phi = 4.578147e+09, tau_phi = 5.764091e+03 s, drho_vs0 = 8.152100e-05 kg m^-3 K^-1, I_k = 4.151499e-02; tau_phi(eps/2)/tau_phi(eps) = 0.249993 (leading 0.25)

## Result

$$
\lambda_\phi=\frac{a_1\epsilon\rho_i}{d_0\rho_{vs}(T_0)},\quad \tau_\phi=\frac{\epsilon\lambda_\phi}{a_1}\Big(\beta+\frac{\rho_{vs}'(T_0)\,L\,\epsilon\,I_k}{k_a}\Big),\quad \rho_{vs}'(T_0)=\frac{\rho_{vs}(T_0)(\rho_a b+\rho_{vs}(T_0))}{\rho_a b}\Big(-\frac{K_0}{T_0^2}+K_2+2K_3T_0+3K_4T_0^2+\frac{K_5}{T_0}\Big),\quad I_k=\frac{3r^3-21r^2+21r-3+2r^2(r^2-5r+10)\ln r}{2(r-1)^5},\ r=\frac{k_i}{k_a}
$$

Graded SymPy form:

```
(lambda_phi - a1*eps*rho_i/(d0*rho_vs0), tau_phi - eps*lambda_phi*(beta + drho_vs0*L_sub*eps*I_k/k_a)/a1, drho_vs0 - rho_vs0*(rho_a*b_vs + rho_vs0)/(rho_a*b_vs)*(-K0/T0**2 + K2 + 2*K3*T0 + 3*K4*T0**2 + K5/T0), I_k - (3*(k_i/k_a)**3 - 21*(k_i/k_a)**2 + 21*(k_i/k_a) - 3 + 2*(k_i/k_a)**2*((k_i/k_a)**2 - 5*(k_i/k_a) + 10)*log(k_i/k_a))/(2*(k_i/k_a - 1)**5))
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Heat-conduction term in $\tau_\phi$, $\rho_{vs}'(T_0)L\epsilon I_k/k_a$ | Kept in the result. It is $5.6\times10^{-5}$ of $\beta$ at the parameters.json $\epsilon$ (check_s8). |
| Gas-gradient offset $-\rho_{vs}'(T_0)\epsilon I_k(r-1)G_a$ in the kinetic law (S11) | It cannot be absorbed into any parameter, because it is proportional to $G_a$, not to $v$. It is zero in an isothermal flat front apart from the latent heat, $O(\epsilon)$, and at 3 K/mm about $10^{-6}$ kg m$^{-3}$, roughly $10\times$ the Gibbs-Thomson shift at $\mathcal K=10^5$ m$^{-1}$. Reported as a question, not removed. |
| Storage terms inside the layer ($\partial_t\rho_v$, $C\partial_tT$, the $\delta_v$ floor) | Peclet order: $v\epsilon/D_v\sim10^{-9}$ for $v\sim10^{-8}$ m/s. The traveling-wave check keeps them and agrees with S8 to $3\times10^{-5}$. |
| Second-order ($O(\epsilon^2)$) thin-interface terms and nonlinearity in $\lambda_\phi d$ | In the traveling wave, $\beta_{eff}/\beta-1$ stays below $5\times10^{-5}$ for $\lambda_\phi d\le0.1$, and reaches $5\times10^{-3}$ at $\lambda_\phi d=1$ (scratch/run_tw2.py). Both shrink with $\epsilon$. |
| Temperature dependence of $d_0$, $\beta$ and $\rho_{vs}'$ (all taken at $T_0$) | About 10% per K. Zero in tests at $T_0$, as in S015. |
| Spurious one-sided-model effects (interface stretching, surface diffusion) | They are proportional to curvature or its gradients, so they vanish for a flat front. They are not analyzed here. |

## Questions

- {'text': "Which formulas change: S020 has no kinetic or eps-dependent formula (only the fraction map and the test ranges), so S020 does not change. The kinetic parameters are in S015 S10-S11. $\\lambda_\\phi$ is unchanged. $\\tau_\\phi$ changes: the term $a_2\\epsilon(1/D_{heat}+1/D_v)$ is removed (the parameters a2 and D_heat are no longer used), and the heat term $\\rho_{vs}'(T_0)L\\epsilon I_k/k_a$ is added, with two new eps-free names, drho_vs0 and I_k. Please confirm that model.json should be updated this way.", 'to': 'foreman'}
- {'text': 'The S015 $\\tau_\\phi$ error is +1.7% in $\\beta_{eff}$ at the base eps and +0.84% at eps/2. It shrinks with eps, so it explains an F1_half failure only if F1_half compares the speeds at the two widths with each other. Otherwise the next suspect is mesh resolution: does the F1_half test keep the same mesh when it halves eps, and what is h/eps there? In the illustration solver, $\\beta_{eff}$ errors grow from 0.9% at h = eps to 21% at h = 2 eps (S12).', 'to': 'foreman'}
- {'text': "Finding (S11): because the arithmetic-mean conductivity carries $k_i/k_a=114.5$ deep into the gas side of the layer, the kinetic law picks up an $O(\\epsilon)$ term $-\\rho_{vs}'\\epsilon I_k(r-1)G_a$. It is equivalent to reading the gas temperature $4.7\\epsilon$ away from the interface. It cannot be removed by $\\tau_\\phi$. At 3 K/mm it is about 10 times the Gibbs-Thomson shift at $\\mathcal K=10^5$ m$^{-1}$. It matters for temperature-gradient cases, not for the isothermal demonstration. Should a later step revisit $k(\\phi)$ (for example, a different interpolation in the layer)?", 'to': 'foreman'}
- {'text': 'The result uses log (natural logarithm) in the closed form of I_k, as S022 uses exp. Is log accepted by the model format? Otherwise I_k can be supplied as a parameter computed by a script from k_i and k_a.', 'to': 'foreman'}
- {'text': 'A5 sets the sharp-interface reference at the gas-side extrapolated fields. The heat term in $\\tau_\\phi$ depends on this convention, but it is $5.6\\times10^{-5}$ of $\\tau_\\phi$, so another convention would change $\\tau_\\phi$ only at that level.', 'to': 'foreman'}
- {'text': 'No instructions were found in the input files.', 'to': 'foreman'}

