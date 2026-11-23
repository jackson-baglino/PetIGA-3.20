# T42_abundance_inverse

Run `20261122-182459_T42_abundance_inverse` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> In a two-component intimate mixture of ice grains (diameter D_ice, density rho_ice) and regolith grains (diameter D_reg, density rho_reg), the ice volume fraction v (voids excluded) follows from the ice cross-sectional area fraction a, and the ice mass fraction m follows from v, by the two equations below (Kachmar and Ehlmann 2026, Eqs 25 and 28). A model is to be run on a grid of ice mass fractions, so it needs the inverse. Derive the ice area fraction a as a function of the ice mass fraction m and the four material parameters, and return it as one expression.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $a$ | ice cross-sectional area fraction, 0 <= a <= 1 | 1 |  | work order |
| $v$ | ice volume fraction of the solids (voids excluded) | 1 |  | work order |
| $m$ | ice mass fraction, 0 <= m <= 1 | 1 |  | work order |
| $D_{ice}$ | ice grain diameter | $\mathrm{m}$ |  | work order |
| $D_{reg}$ | regolith grain diameter | $\mathrm{m}$ |  | work order |
| $\rho_{ice}$ | ice grain density | $\mathrm{kg\,m^{-3}}$ |  | work order |
| $\rho_{reg}$ | regolith grain density | $\mathrm{kg\,m^{-3}}$ |  | work order |

## Given

- `v = a*D_ice/(a*D_ice + (1 - a)*D_reg)`
- `m = v*rho_ice/(v*rho_ice + (1 - v)*rho_reg)`

## Assumptions

- **A1.** A1: all diameters $D_{ice}, D_{reg}$ and densities $\rho_{ice}, \rho_{reg}$ are positive
- **A2.** A2: $0 \le m \le 1$

## Derivation

### S1. Eq 25 in odds form

Eq 25 has the form $v = x/(x+y)$, so $v/(1-v) = x/y$. Writing it as odds turns the map from $a$ to $v$ into a single multiplication. That makes it easy to invert. This holds for $0 \le a < 1$; the end point $a=1$ is checked in S4.

$$
\frac{v}{1-v} = \frac{a}{1-a}\,\frac{D_{ice}}{D_{reg}}
$$

*Uses:* given, A1. *Operation:* divide $v$ by $1-v$ using Eq 25. *Checked by:* `check_s1` in `scratch/check.py`: S1: 0

### S2. Eq 28 in odds form

Eq 28 has the same form, so its odds are the volume odds times the density ratio.

$$
\frac{m}{1-m} = \frac{v}{1-v}\,\frac{\rho_{ice}}{\rho_{reg}}
$$

*Uses:* given, A1. *Operation:* divide $m$ by $1-m$ using Eq 28. *Checked by:* `check_s2` in `scratch/check.py`: S2: 0

### S3. Mass odds in terms of area odds

Putting S1 into S2 removes $v$. The mass odds are then the area odds times one positive constant.

$$
\frac{m}{1-m} = \frac{a}{1-a}\,\frac{D_{ice}\,\rho_{ice}}{D_{reg}\,\rho_{reg}}
$$

*Uses:* S1, S2. *Operation:* substitution of S1 into S2. *Checked by:* `check_s3` in `scratch/check.py`: S3: 0

### S4. Solve for $a$

Solve S3 for the area odds, $a/(1-a) = \frac{m}{1-m}\frac{D_{reg}\rho_{reg}}{D_{ice}\rho_{ice}}$, then use $a = (a/(1-a))/(1 + a/(1-a))$ and multiply the numerator and denominator by $(1-m)D_{ice}\rho_{ice}$. The result gives $a=0$ at $m=0$ and $a=1$ at $m=1$, so it also covers the end point that the odds form leaves out. Its denominator is positive for $0\le m\le 1$.

$$
a = \frac{m\,D_{reg}\,\rho_{reg}}{m\,D_{reg}\,\rho_{reg} + (1-m)\,D_{ice}\,\rho_{ice}}
$$

*Uses:* S3, A1, A2. *Operation:* invert the odds relation and clear fractions. *Checked by:* `check_s4` in `scratch/check.py`: S4 solve: unique root, difference 0; roundtrip m(a(m)) - m = 0; endpoints 0, 1; units of a: dimensionless

## Result

$$
a = \frac{m\,D_{reg}\,\rho_{reg}}{m\,D_{reg}\,\rho_{reg} + (1-m)\,D_{ice}\,\rho_{ice}}
$$

Graded SymPy form:

```
m*D_reg*rho_reg/(m*D_reg*rho_reg + (1 - m)*D_ice*rho_ice)
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| none | |

