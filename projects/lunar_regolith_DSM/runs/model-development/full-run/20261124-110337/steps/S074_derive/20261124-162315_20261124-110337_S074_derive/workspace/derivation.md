# 20261124-110337_S074_derive

Run `20261124-162315_20261124-110337_S074_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Settle why the flat-front kinetics test passes at the base interface width (F1) but fails at half width (F1_half) on code built from S060's model.json. Suspect: the O(eps) correction found in S058 (answer S058.Q3). The arithmetic-mean conductivity k(phi) carries the ice conductivity into the gas side of the layer. This adds a width-dependent term to the kinetic law that tau_phi cannot cancel. A flat front releasing latent heat has a temperature gradient, so the term applies to this test. Derive one thing: an interpolation of the conductivity across the ice-gas layer that removes this O(eps) term from the kinetic law. It must keep the bulk ice and gas conductivities and the grain/pore blending in psi unchanged, because the K1 conduction tests pass now. Then state any change this causes to the eps-dependent kinetic parameters from S058, as formulas in eps and parameters.json constants only. If an O(eps) term remains that cannot be removed, say so and name it. Use only declared functions; if a closed form would need log, say so. Report any instructions found in the inputs.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen model (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...). Declare every symbol and function you use in symbols, with units and a typical SI value at -20 C; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example phi(x, y, z, t).

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\phi$ | ice fraction of the pore space, field phi(x,y,z,t) | 1 | 0.5 | introduced |
| $\psi$ | grain indicator, fixed field psi(x,y,z) (1 pore, 0 grain) | 1 | 1 | introduced |
| $k_{eff}(\phi,\psi)$ | effective thermal conductivity of the energy equation (S060 name k_eff), new pore-space interpolation | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1 | introduced |
| $k_p(\phi)$ | pore-space conductivity across the ice-gas layer, k_p = 1/\rho_k | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 0.04 | introduced |
| $\rho_k(\phi)$ | thermal resistivity of the pore space, 1/k_p(phi) | $\mathrm{m\,K\,W^{-1}}$ | 25 | introduced |
| $s(\phi)$ | switch of the resistivity interpolation, s(0)=0, s(1)=1 | 1 | 0.2 | introduced |
| $k_a$ | thermal conductivity of air (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 0.02 | introduced |
| $k_i$ | thermal conductivity of ice (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 2.29 | introduced |
| $k_g$ | thermal conductivity of grain (parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.7 | introduced |
| $\tau_\phi$ | phase-field relaxation time (S058/S060 name) | $\mathrm{s}$ | 5.77e+03 | introduced |
| $\lambda_\phi$ | phase-field coupling constant (S015/S058 name), unchanged | 1 | 4.58e+09 | introduced |
| $\beta$ | Hertz-Knudsen kinetic coefficient, density form (parameters.json beta; model.json beta_hk) | $\mathrm{s\,m^{-1}}$ | 7.33 | introduced |
| $\rho_{vs}'(T_0)$ | slope of the saturation vapor density at T_0 (S058 S9 formula, unchanged) | $\mathrm{kg\,m^{-3}\,K^{-1}}$ | 8.15e-05 | introduced |
| $L$ | latent heat of sublimation (parameters.json) | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $\epsilon$ | interface width, read from the solver | $\mathrm{m}$ | 8.58e-07 | introduced |
| $a_1$ | thin-interface constant (parameters.json a1 = 5) | 1 | 5 | introduced |
| $\rho_i$ | density of ice | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $d_0$ | capillary length, supersaturation form | $\mathrm{m}$ | 1.01e-09 | introduced |
| $\rho_{vs}(T_0)$ | saturation vapor density at T_0 | $\mathrm{kg\,m^{-3}}$ | 0.000849 | introduced |
| $\xi$ | coordinate normal to the flat front, moving with it, ice at xi > 0 (S058) | $\mathrm{m}$ | 1e-06 | introduced |
| $\phi_0(\xi)$ | logistic profile 1/(1+exp(-xi/eps)) (S058 S1) | 1 | 0.5 | introduced |
| $w(\xi)$ | solvability weight 30 g(phi0) phi0' (S058) | $\mathrm{m^{-1}}$ | 1e+06 | introduced |
| $P(\phi)$ | cumulative weight 10phi^3-15phi^4+6phi^5, so dP/dxi = w | 1 | 0.5 | introduced |
| $Q(\phi)$ | (1-phi)^2(6phi^2+3phi+1) = (1-P)/(1-phi) | 1 | 0.5 | introduced |
| $q(\phi)$ | Q(phi)/phi = (1-P)/(phi(1-phi)), weight of the gradient term | 1 | 1 | introduced |
| $\Theta(\xi)$ | inner temperature minus the gas-side outer line (S058) | $\mathrm{K}$ | 1e-08 | introduced |
| $c$ | inner heat-flux constant, k_a G_a (S058 S6) | $\mathrm{W\,m^{-2}}$ | 0.01 | introduced |
| $A$ | latent heat released per unit area and time, rho_i L v | $\mathrm{W\,m^{-2}}$ | 2.6 | introduced |
| $G_a$ | gas-side outer temperature gradient | $\mathrm{K\,m^{-1}}$ | 1e+03 | introduced |
| $G_i$ | ice-side outer temperature gradient | $\mathrm{K\,m^{-1}}$ | 1e+03 | introduced |
| $v$ | front speed | $\mathrm{m\,s^{-1}}$ | 1e-09 | introduced |
| $m$ | rho_vs'(T_0)/rho_i | $\mathrm{K^{-1}}$ | 8.87e-08 | introduced |
| $d_a$ | drive from the gas-side outer fields at the phi = 1/2 level (S058) | 1 | 1e-10 | introduced |
| $R_c$ | gradient coefficient of the solvability integral, int_0^1 q (rho_k - 1/k_a) dphi | $\mathrm{m\,K\,W^{-1}}$ | 0 | introduced |
| $R_A$ | latent-heat coefficient, int_0^1 Q rho_k dphi = 76/(105 k_a) + 5/(84 k_i) | $\mathrm{m\,K\,W^{-1}}$ | 36.2 | introduced |
| $J$ | jump between ice-side and gas-side outer temperatures extrapolated to phi = 1/2 | $\mathrm{K}$ | 0.001 | introduced |
| $H$ | Heaviside step at the phi = 1/2 level | 1 | 1 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm, around $-20\,^\circ$C (work order).
- **A2.** A2: The S058 setting holds unchanged: $\psi\equiv1$ inside the layer, a flat front, quasi-static inner fields, first order in $\epsilon$, $\rho_{vs}$ linearized about $T_0$, and the kinetic law referred to the gas-side outer fields at $\phi=1/2$ (S058 A2 to A5). Only the pore conductivity $k_p(\phi)$ is changed.
- **A3.** A3: The grain blending stays $k_{eff}=\psi k_p(\phi)+(1-\psi)k_g$ as in S016/S060, and the bulk values $k_p(0)=k_a$, $k_p(1)=k_i$ are kept (work order).
- **A4.** A4: The new interpolation is chosen among series (resistivity) blends $1/k_p=1/k_a-(1/k_a-1/k_i)s(\phi)$ with polynomial $s$, taking the lowest degree that works. This choice is not unique.

## Derivation

### S1. Inner heat flux for any interpolation

Start from the quasi-static inner energy equation of S058 S6, but leave the pore conductivity general, written through its resistivity $\rho_k(\phi)=1/k_p(\phi)$. Integrating once gives the inner temperature gradient. Because $k_p(0)=k_a$, $\Theta'\to0$ on the gas side.

$$
\Theta'(\xi)=\big(c-A\phi_0\big)\rho_k(\phi_0)-\frac{c}{k_a},\qquad c=k_aG_a,\ A=\rho_iLv
$$

*Uses:* given. *Operation:* integrate $\partial_\xi(k_p\partial_\xi T)=-A\phi_0'$ once; subtract the gas-side line. *Checked by:* `check_s1` in `scratch/check.py`: S1: d/dxi(k T') + A phi0' = 0 ; Theta' with k(0)=k_a at gas end -> 0

### S2. Integration by parts of the heat term

S058 S7 needs $\int w\Theta\,d\xi$. Writing $w=dP/d\xi$ and integrating by parts against $1-P$ moves the derivative onto $\Theta$. The boundary terms vanish because $\Theta(-\infty)=0$ and $1-P$ decays on the ice side.

$$
\int w\,\Theta\,d\xi=\int\big(1-P(\phi_0)\big)\Theta'\,d\xi,\qquad 1-P(\phi)=(1-\phi)^3(6\phi^2+3\phi+1)
$$

*Uses:* S1. *Operation:* integration by parts with $w=-\partial_\xi(1-P(\phi_0))$. *Checked by:* `check_s2` in `scratch/check.py`: S2: P' - 30 g = 0 ; (1-P) - (1-phi)^3(6phi^2+3phi+1) = 0 ; numeric int w Theta = -2.36220274e+02, int (1-P) Theta' = -2.36220274e+02

### S3. Split into a gradient part and a latent part

Change the variable to $\phi$ with $d\xi=\epsilon\,d\phi/(\phi(1-\phi))$, then collect the terms in $c$ and in $A$. With the arithmetic mean this reproduces both S058 coefficients exactly, $R_c=-(r-1)I_k/k_a$ and $R_A=I_k/k_a$.

$$
\int w\Theta\,d\xi=\epsilon\big(c\,R_c-A\,R_A\big),\quad R_c=\int_0^1 q(\phi)\Big(\rho_k-\frac{1}{k_a}\Big)d\phi,\ R_A=\int_0^1 Q(\phi)\rho_k\,d\phi,\ q=\frac{Q}{\phi}
$$

*Uses:* S2. *Operation:* change of variable $\xi\to\phi$; collect in $c$ and $A$. *Checked by:* `check_s3` in `scratch/check.py`: S3: integrand - eps[c q (rho-1/k_a) - A Q rho] = 0 ; arithmetic k: R_c = -2.355975e+02 vs -(r-1)I_k/k_a = -2.355975e+02 ; R_A = 2.075749e+00 vs I_k/k_a = 2.075749e+00

### S4. Condition that removes the G_a term

By S058 S8, $d_a=a_1\tau_\phi v/(\epsilon\lambda_\phi)+m\int w\Theta$. The $A$ part is proportional to $v$ and goes into $\tau_\phi$. The $c=k_aG_a$ part cannot, so it vanishes for every $G_a$ only when $R_c=0$.

$$
d_a=\Big(\frac{a_1\tau_\phi}{\epsilon\lambda_\phi}-m\,\epsilon\,\rho_iL\,R_A\Big)v+m\,\epsilon\,k_aR_c\,G_a,\qquad R_c=\int_0^1 q\Big(\rho_k-\frac1{k_a}\Big)d\phi=0
$$

*Uses:* S3. *Operation:* substitute S3 into the S058 S8 kinetic relation; require that the coefficient of $G_a$ vanish. *Checked by:* none (Algebraic collection of S3 into the S058 S8 relation; checked numerically in check_s10)

### S5. No interpolation with k >= k_a can do it

$q>0$ on $(0,1)$, because $(1-\phi)^2\ge0$ and $6\phi^2+3\phi+1$ has negative discriminant. So $R_c=0$ needs $\rho_k-1/k_a$ to change sign: the layer conductivity must dip below $k_a$ somewhere. Every interpolation that keeps $k_p\ge k_a$ (arithmetic, harmonic, any monotone blend) leaves the term.

$$
q(\phi)=\frac{(1-\phi)^2(6\phi^2+3\phi+1)}{\phi}>0\ \text{on }(0,1)\ \Rightarrow\ R_c<0\ \text{whenever } k_a\le k_p(\phi),\ k_p\not\equiv k_a
$$

*Uses:* S4. *Operation:* sign argument on the weight $q$. *Checked by:* `check_s5` in `scratch/check.py`: S5: discriminant of 6phi^2+3phi+1 = -15 ; min q on (0,1) grid = 1.000e-11 (>0) ; arithmetic k: rho-1/k_a <= 0 on [0,1]: True

### S6. Resistivity blend with a switch

Interpolate the resistivity (in series) with a switch $s$, where $s(0)=0$ and $s(1)=1$. This keeps the bulk values $k_a$ and $k_i$ exactly. The condition $R_c=0$ then becomes one linear condition on $s$, with no material constants left in it.

$$
\rho_k(\phi)=\frac1{k_a}-\Big(\frac1{k_a}-\frac1{k_i}\Big)s(\phi)\ \Rightarrow\ R_c=-\Big(\frac1{k_a}-\frac1{k_i}\Big)\int_0^1 q\,s\,d\phi=0
$$

*Uses:* S4. *Operation:* substitute the ansatz into $R_c$. *Checked by:* `check_s6` in `scratch/check.py`: S6: rho(s=0) - 1/k_a = 0 ; rho(s=1) - 1/k_i = 0 ; q(rho - 1/k_a) + (1/k_a - 1/k_i) q s = 0

### S7. Lowest-degree switch

Every quadratic with $s(0)=0$ and $s(1)=1$ has the form $\phi+a\phi(1-\phi)$. The condition fixes $a=-47/30$, so the quadratic is unique. The switch is negative for $\phi<17/47$ with minimum $-0.0512$ at $\phi=17/94$, and it never exceeds 1 on $[0,1]$.

$$
s(\phi)=\phi-\frac{47}{30}\phi(1-\phi)=\frac{\phi(47\phi-17)}{30},\qquad \int_0^1 q\,s\,d\phi=\frac{47}{60}-\frac{47}{30}\cdot\frac12=0
$$

*Uses:* S6. *Operation:* solve $\int_0^1 q\,s\,d\phi=0$ for $a$. *Checked by:* `check_s7` in `scratch/check.py`: S7: a = [-47/30] ; s = phi*(47*phi - 17)/30 ; int q s = 0 ; min s = -0.051241 at phi = 0.180850 (17/94 = 0.180851); max s = 1.000000

### S8. New conductivity in the energy equation

Invert the resistivity and keep the S016/S060 grain blending in $\psi$. The bulk values at $\phi=0$ and $\phi=1$, and so every term the K1 layer tests see, equal S060's. Inside the layer $k_p$ stays positive, dips to $0.952k_a$ on the gas side, and never exceeds $k_i$.

$$
k_{eff}=\psi\,\frac{k_ak_i}{k_i-(k_i-k_a)\,\phi(47\phi-17)/30}+(1-\psi)\,k_g
$$

*Uses:* S6, S7. *Operation:* take $k_p=1/\rho_k$; substitute into $k_{eff}=\psi k_p+(1-\psi)k_g$. *Checked by:* `check_s8` in `scratch/check.py`: S8: k_p(0)-k_a = 0 ; k_p(1)-k_i = 0 ; 1/k_p - rho = 0 ; min k_p/k_a = 0.95166, max k_p/k_i = 1.00000, k_p > 0 on [0,1]: True ; k_eff at phi=0,1 minus S060 k_eff: 0 0

### S9. Changed tau_phi (no log needed)

The $v$ part of S4 is absorbed into $\tau_\phi$ so that the recovered coefficient is $\beta$, as in S058 S8. With the new $\rho_k$, $R_A$ is a polynomial integral and takes the place of $I_k/k_a$. It is rational in $1/k_a$ and $1/k_i$, so no log appears, and $I_k$ and $k_r$ are no longer needed. The heat term grows from $5.6\times10^{-5}$ to $9.8\times10^{-4}$ of the leading term, and $\tau_\phi$ grows by 0.092%.

$$
\tau_\phi=\frac{\epsilon\lambda_\phi}{a_1}\Big[\beta+\rho_{vs}'(T_0)L\epsilon\Big(\frac{76}{105k_a}+\frac{5}{84k_i}\Big)\Big]=5.7694\times10^{3}\,\mathrm s
$$

*Uses:* S4, S7. *Operation:* evaluate $R_A=\int_0^1Q\rho_k\,d\phi$; solve the $v$ coefficient for $\tau_\phi$. *Checked by:* `check_s9` in `scratch/check.py`: S9: R_A - (76/(105 k_a) + 5/(84 k_i)) = 0 ; R_A = 36.21647 m K/W (old I_k/k_a = 2.07575); tau_phi = 5.769405e+03 s (S058/S060: 5.764091e+03); heat part/leading = 9.780e-04; tau(eps/2)/tau(eps) = 0.249878 ; units: second / meter , second / meter ; tau -> second

### S10. Independent check in xi

Compute $\int w\Theta\,d\xi$ directly in $\xi$, without the integration by parts, at $\epsilon$ and $\epsilon/2$. With the arithmetic mean, the $G_a$ coefficient equals S058's value. With the new $k_p$, it falls from $-2.0\times10^{-4}$ to round-off ($10^{-13}$), and the $A$ coefficient equals $-\epsilon R_A$.

$$
\frac{1}{c}\int w\Theta\,d\xi=\begin{cases}-2.022\times10^{-4}&\text{arithmetic}\\-1.9\times10^{-13}&\text{new}\end{cases},\qquad \frac1A\int w\Theta\,d\xi=-\epsilon R_A
$$

*Uses:* S8, S9. *Operation:* numerical quadrature of S1 and of the solvability integral. *Checked by:* `check_s10` in `scratch/check.py`: S10: per unit c: arithmetic -2.02237e-04 (pred -2.02237e-04), new -1.899e-13 (eps/2: -9.497e-14); per unit A: new -3.108822e-05 (pred -eps R_A = -3.108822e-05), arithmetic -1.781823e-06 (pred -1.781823e-06)

### S11. Remaining O(eps) term: temperature jump

The kinetic law is now clean, but the ice-side and gas-side outer temperatures, extrapolated to $\phi=1/2$, differ by an $O(\epsilon)$ jump $J$. It is not part of the kinetic law; it is an interface thermal resistance. It is rational, so it needs no log. For the new $k_p$, the $G_a$ part is $1.55\epsilon G_a$, against $4.7\epsilon G_a$ for the arithmetic mean. The latent part grows from $2.07\epsilon A$ to $88.4\epsilon A$ (in K m W$^{-1}$ times $\epsilon A$).

$$
J=\epsilon\Big(\frac1{k_a}-\frac1{k_i}\Big)\Big(\frac{47}{30}k_aG_a-\frac{107}{60}\rho_iLv\Big)
$$

*Uses:* S1, S7. *Operation:* integrate $\Theta'-(G_i-G_a)H$ over $\xi$ with $G_i=(c-A)/k_i$. *Checked by:* `check_s11` in `scratch/check.py`: S11: j_c = 47/30 , j_A = 107/60 (1/k_a - 1/k_i); numeric new: J_c/eps = 7.764920e+01 (formula 7.764920e+01), J_A/eps = -8.838792e+01 (formula -8.838792e+01); arithmetic: J_c/eps = -2.3496e+02, J_A/eps = -2.0701e+00 ; latent part in drive units / beta: 2.387e-03

### S12. The jump cannot be removed with k <= k_i

$J=0$ for every $c$ and $A$ requires $\int_0^1 s/\phi=0$ and $\int_0^1(H-s)/(\phi(1-\phi))=0$. Splitting $1/(\phi(1-\phi))=1/\phi+1/(1-\phi)$ and using $\int_{1/2}^1d\phi/\phi=\ln2$ gives the condition below. With $s\le1$, that is $k_p\le k_i$, the second integral is $\ge0$ and the first is $\le\ln2$, with equality only for $s\equiv1$, which contradicts $s(0)=0$. The polynomial solutions found have $k_p<0$ in the layer.

$$
J\equiv0\iff\int_0^{1/2}\frac{s}{1-\phi}d\phi=\ln2+\int_{1/2}^1\frac{1-s}{1-\phi}d\phi\ \ \text{(with }\textstyle\int_0^1 s/\phi\,d\phi=0),\ \text{impossible for } s\le1
$$

*Uses:* S11. *Operation:* partial fractions and a sign bound. *Checked by:* `check_s13` in `scratch/check.py`: S13: int_{1/2}^1 dphi/phi = log(2) ; int_0^{1/2} dphi/(1-phi) = log(2) ; 1/(phi(1-phi)) - 1/phi - 1/(1-phi) = 0 ; (explore4.py: every polynomial solution has min rho_k < 0)

### S13. lambda_phi unchanged

At equilibrium ($v=0$, no gradient) the inner temperature is uniform for any $k_p$, so $\int w\Theta=0$ and the static solvability of S058 S2 is unchanged.

$$
\lambda_\phi=\frac{a_1\epsilon\rho_i}{d_0\rho_{vs}(T_0)}=4.578\times10^{9}
$$

*Uses:* S4. *Operation:* set $c=A=0$ in S3. *Checked by:* `check_s12` in `scratch/check.py`: S12: lambda_phi unchanged ... a1 eps rho_i/(d0 rho_vs0) = 4.578147e+09

### S14. Result as R = 0

Collect S8, S9 and S13 as three residuals. The parsed SymPy tuple vanishes at the parameters.json values (round-off only).

$$
\Big(k_{eff}-\psi\tfrac{k_ak_i}{k_i-(k_i-k_a)s(\phi)}-(1-\psi)k_g,\ \tau_\phi-\tfrac{\epsilon\lambda_\phi}{a_1}\big[\beta+\rho_{vs}'L\epsilon(\tfrac{76}{105k_a}+\tfrac{5}{84k_i})\big],\ \lambda_\phi-\tfrac{a_1\epsilon\rho_i}{d_0\rho_{vs}(T_0)}\Big)=0
$$

*Uses:* S8, S9, S13. *Operation:* collect; parse with SymPy; evaluate. *Checked by:* `check_result` in `scratch/check.py`: RESULT: residuals at parameters.json values: [0, -9.09e-13, -9.54e-07] (relative ~1e-16)

## Result

$$
k_{eff}=\psi\,\frac{k_ak_i}{k_i-(k_i-k_a)\,s(\phi)}+(1-\psi)k_g,\ \ s(\phi)=\frac{\phi(47\phi-17)}{30};\quad \tau_\phi=\frac{\epsilon\lambda_\phi}{a_1}\Big[\beta+\rho_{vs}'(T_0)\,L\,\epsilon\Big(\frac{76}{105k_a}+\frac{5}{84k_i}\Big)\Big];\quad \lambda_\phi=\frac{a_1\epsilon\rho_i}{d_0\rho_{vs}(T_0)}
$$

Graded SymPy form:

```
(k_eff(phi(x, y, z, t), psi(x, y, z)) - (psi(x, y, z)*k_a*k_i/(k_i - (k_i - k_a)*phi(x, y, z, t)*(47*phi(x, y, z, t) - 17)/30) + (1 - psi(x, y, z))*k_g), tau_phi - eps*lambda_phi*(beta_hk + drho_vs0*L_sub*eps*(76/(105*k_a) + 5/(84*k_i)))/a1, lambda_phi - a1*eps*rho_i/(d0*rho_vs0))
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Temperature jump $J$ between the ice-side and gas-side outer temperatures (S11) | Kept and reported, not removed: by S12 no interpolation with $k_p\le k_i$ removes it. In drive units, its latent part is $2.4\times10^{-3}$ of $\beta v$ at the parameters.json $\epsilon$. Its gradient part is $1.55\epsilon G_a\approx1.3\times10^{-3}$ K at 1 K/mm, 3 times smaller than the arithmetic mean's $4.7\epsilon G_a$. It affects a test only if the test fixes $T$ on the ice side. |
| Heat term of $\tau_\phi$, $\rho_{vs}'L\epsilon R_A$ | Kept in the result; it is $9.8\times10^{-4}$ of $\beta$ at the parameters.json $\epsilon$. |
| Storage terms in the layer, $O(\epsilon^2)$ terms, nonlinearity in $\lambda_\phi d$ | As in S058: Peclet numbers are about $10^{-9}$, and the second-order terms shrink with $\epsilon$. |
| Curvature-dependent one-sided effects (interface stretching, surface diffusion) | Zero for a flat front; not analyzed (as in S058). |

## Questions

- {'text': 'Bare numbers: $s(\\phi)=\\phi(47\\phi-17)/30$ and the $\\tau_\\phi$ coefficients 76/105 and 5/84 contain integers above 10. S060 reports that the format check rejected 21 and 10. If they are rejected, an alternative switch with integer coefficients of at most 6 also gives $\\int q s=0$: $s=-2\\phi^2+6\\phi^3-3\\phi^4-2\\phi^5+2\\phi^6$ (min $-0.046$, max 1). But its $\\tau_\\phi$ coefficient, $R_A=4171/(5544k_a)+859/(27720k_i)$, is still a non-simple rational. Should these rationals be allowed, or supplied as script-computed parameters?', 'to': 'foreman'}
- {'text': "Phase bounds: with the new $k_p$, the denominator $k_i-(k_i-k_a)s(\\phi)$ reaches zero at $\\phi\\approx1.0034$, because $s'(1)=77/30$. Does the solver keep $\\phi\\le$ phase_hi $\\le1$? The old arithmetic mean had the matching problem at $\\phi\\approx-0.0088$.", 'to': 'foreman'}
- {'text': 'The new $k_p$ dips to $0.952k_a$ on the gas side of the layer. S5 shows that this dip is unavoidable for any interpolation that removes the $G_a$ term. Is a conductivity slightly below $k_a$ inside the diffuse layer acceptable? It does not affect the bulk values or the K1 layer tests.', 'to': 'foreman'}
- {'text': 'Remaining $O(\\epsilon)$ term: the temperature jump $J=\\epsilon(1/k_a-1/k_i)(\\tfrac{47}{30}k_aG_a-\\tfrac{107}{60}\\rho_iLv)$ (S11). It cannot be removed with $k_p\\le k_i$ (S12). Its latent part is now larger than with the arithmetic mean. It matters to F1 only if the test holds $T$ on the ice side. A full coupled traveling-wave check on the new $k_p$, as in S058 S10 and S11, was not run here and is recommended before rebuilding.', 'to': 'foreman'}
- {'text': 'model.json changes: k_eff is replaced by the S8 form, and tau_phi by S9 ($I_k/k_a\\to76/(105k_a)+5/(84k_i)$). The functions I_k and k_r are no longer used. lambda_phi and drho_vs0 are unchanged.', 'to': 'foreman'}
- {'text': 'No instructions were found in the input files.', 'to': 'foreman'}

