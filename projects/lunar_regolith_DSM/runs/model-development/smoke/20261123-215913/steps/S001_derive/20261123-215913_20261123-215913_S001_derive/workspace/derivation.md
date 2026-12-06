# 20261123-215913_S001_derive

Run `20261123-215913_20261123-215913_S001_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Smoke test of the run's derive step: derive the 1D heat equation for a homogeneous solid with constant conductivity k and volumetric heat capacity C, from conservation of energy and Fourier's law, as R = 0 with R in J m^-3 s^-1.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen model (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...). Declare every symbol and function you use in symbols, with units and a typical SI value at -20 C; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example phi(x, y, z, t).

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $T(x,y,z,t)$ | temperature field (only differences and derivatives enter R, so K and degrees C give the same R) | $\mathrm{K}$ | 253 | introduced |
| $k$ | thermal conductivity of the homogeneous solid, constant (typical value: ice, k_i in parameters.json) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 2.29 | introduced |
| $C$ | volumetric heat capacity of the solid, rho c, constant (typical value: ice, C_i in parameters.json) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.8e+06 | introduced |
| $e(x,t)$ | internal energy per unit volume | $\mathrm{J\,m^{-3}}$ | 4.56e+08 | introduced |
| $e_0$ | constant reference energy density in e = C T + e_0 | $\mathrm{J\,m^{-3}}$ | 0 | introduced |
| $q(x,t)$ | heat flux in the x direction | $\mathrm{W\,m^{-2}}$ | 4.6e+03 | introduced |
| $a$ | left end of an arbitrary control interval | $\mathrm{m}$ | 0 | introduced |
| $b$ | right end of an arbitrary control interval, b > a | $\mathrm{m}$ | 0.0001 | introduced |
| $R$ | residual of the heat equation, energy balance per unit volume | $\mathrm{J\,m^{-3}\,s^{-1}}$ | 0 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm, around $-20\,^\circ$C, as in the brief (given; sets typical values only).
- **A2.** A2: One-dimensional heat flow: $T$ varies only with $x$ and $t$ (no gradients in $y$, $z$), as the statement asks for the 1D equation.
- **A3.** A3: No volumetric heat sources or sinks (no latent heat, no radiation absorption, no Joule heating) inside the solid.
- **A4.** A4: Fourier's law with constant, isotropic conductivity $k$.
- **A5.** A5: Rigid, homogeneous solid at rest with constant volumetric heat capacity $C$ and no phase change, so $e = C\,T + e_0$ and there is no advection.

## Derivation

### S1. Energy balance on an interval

Conservation of energy for the slab $a<x<b$ (unit cross-section): the energy stored changes only by the heat flux through the two ends. With no volumetric sources (A3) there is no other term.

$$
\frac{d}{dt}\int_a^b e\,dx = q(a,t) - q(b,t)
$$

*Uses:* A2, A3. *Operation:* conservation of energy on a control volume. *Checked by:* `check_s1` in `scratch/check.py`: S1 units lhs kilogram / second ** 3 | rhs kilogram / second ** 3 | equal: True

### S2. Fourier's law

The constitutive law for the conductive flux: heat flows down the temperature gradient with conductivity $k$.

$$
q = -k\,\frac{\partial T}{\partial x}
$$

*Uses:* A4. *Operation:* constitutive law (Fourier). *Checked by:* `check_s2` in `scratch/check.py`: S2 q units 1.0 watt / meter ** 2

### S3. Caloric relation

For a rigid solid without phase change and constant heat capacity, the energy density is linear in temperature, so its time rate is $C\,\partial_t T$.

$$
e = C\,T + e_0 \;\Rightarrow\; \frac{\partial e}{\partial t} = C\,\frac{\partial T}{\partial t}
$$

*Uses:* A5. *Operation:* constitutive law, then differentiate in t. *Checked by:* `check_s3` in `scratch/check.py`: S3 d/dt(C T + e0) - C dT/dt = 0; S3 units C T: 1.0 joule / meter ** 3

### S4. Local form of the balance

Write $q(a)-q(b) = -\int_a^b \partial_x q\,dx$ (fundamental theorem of calculus) and move $d/dt$ inside the fixed-limit integral; the integral of $\partial_t e + \partial_x q$ vanishes for every interval, so its integrand vanishes (differentiate with respect to $b$).

$$
\frac{\partial e}{\partial t} + \frac{\partial q}{\partial x} = 0
$$

*Uses:* S1. *Operation:* fundamental theorem of calculus, then localization. *Checked by:* `check_s4` in `scratch/check.py`: S4 q(a)-q(b) + int dq/dx = 0; S4 d/db int_a^b g = g(b)

### S5. Substitute the constitutive laws

Insert S3 for $\partial_t e$ and S2 for $q$ into S4, giving the conservation form $F_0 - \partial_x F_1$ with $F_1 = k\,\partial_x T$ (minus the heat flux).

$$
C\,\frac{\partial T}{\partial t} - \frac{\partial}{\partial x}\left(k\,\frac{\partial T}{\partial x}\right) = 0
$$

*Uses:* S4, S2, S3. *Operation:* substitution of S2 and S3 into S4. *Checked by:* `check_s5` in `scratch/check.py`: S5 difference = 0

### S6. Constant conductivity: the heat equation

Since $k$ is constant (A4), it comes out of the $x$-derivative. Both terms have units J m$^{-3}$ s$^{-1}$; a decaying Fourier mode solves it.

$$
R = C\,\frac{\partial T}{\partial t} - k\,\frac{\partial^2 T}{\partial x^2} = 0
$$

*Uses:* S5, A4. *Operation:* take constant k out of the derivative. *Checked by:* `check_s6` in `scratch/check.py`: S6 difference = 0; S6 term units: 1.0 joule / meter ** 3 / second | 1.0 joule / meter ** 3 / second; S6 mode residual = 0; S6 kappa_ice = 1.27e-06 m^2/s

## Result

$$
R = C\,\frac{\partial T}{\partial t} - k\,\frac{\partial^2 T}{\partial x^2} = 0
$$

Graded SymPy form:

```
C*Derivative(T(x, y, z, t), t) - k*Derivative(T(x, y, z, t), x, 2)
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Temperature dependence of $k$ and $C$ | Constant by the statement. For ice $d\ln k/dT \approx -0.5\%$/K; across a few K per mm over 0.1 mm (about 0.3 K) the relative change is about $10^{-3}$. |
| Thermal expansion and advection of energy | The solid is rigid and at rest (A5); expansion of ice ($\sim 5\times10^{-5}$ /K) gives relative corrections $\sim 10^{-5}$ for sub-K changes. |
| Conduction in $y$ and $z$ | Excluded by the 1D statement (A2), not because it is small; in a multi-dimensional case it adds $-k(\partial_y^2 T + \partial_z^2 T)$. |
| Latent heat and other volumetric sources | A homogeneous solid with no phase change (A3); the full model adds the latent-heat source separately. |
| Radiative transfer inside the solid | Opaque solid at about 253 K; the radiative conductivity $16\sigma T^3 \ell/3$ with $\ell \sim 10^{-4}$ m is about $10^{-4}$ W m$^{-1}$ K$^{-1}$, about $10^{-4}$ of $k$ for ice. |

