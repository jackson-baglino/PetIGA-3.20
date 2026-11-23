# T41_hapke_ssa_s0

Run `20261122-182439_T41_hapke_ssa_s0` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> The single-scattering albedo omega of an equant ice grain of diameter D in the geometric-optics (equivalent-slab) approximation is given by the system of equations below (Hapke's model as used by Kachmar and Ehlmann 2026, their Eqs 17-23). Set the internal scattering coefficient s to zero, as those authors do. Eliminate every intermediate quantity (S_e, S_i, Theta, alpha, the mean free path Dm and r_i) and return omega as one closed-form expression in n, k, lam and D only. State in your steps what happens to r_i and to Theta when s = 0.

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $\omega$ | single-scattering albedo of one grain | 1 |  | work order |
| $n$ | real part of the refractive index of ice, n > 1 | 1 |  | work order |
| $k$ | imaginary part of the refractive index of ice, k > 0 | 1 |  | work order |
| $lam$ | wavelength of light | $\mathrm{m}$ |  | work order |
| $D$ | grain diameter | $\mathrm{m}$ |  | work order |
| $s$ | internal scattering coefficient | $\mathrm{m^{-1}}$ |  | work order |
| $S_{e}$ | scattering coefficient for externally incident light | 1 |  | work order |
| $S_{i}$ | scattering coefficient for internally incident light | 1 |  | work order |
| $\Theta$ | internal transmission coefficient | 1 |  | work order |
| $\alpha$ | internal absorption coefficient | $\mathrm{m^{-1}}$ |  | work order |
| $Dm$ | photon mean free path inside the grain (written <D> in the paper) | $\mathrm{m}$ |  | work order |
| $r_{i}$ | internal diffuse reflectance | 1 |  | work order |

## Given

- `omega = S_e + (1 - S_e)*(1 - S_i)*Theta/(1 - S_i*Theta)`
- `S_e = 1/20 + ((n - 1)**2 + k**2)/((n + 1)**2 + k**2)`
- `S_i = 1.014 - 4/(n*(n + 1)**2)`
- `Theta = (r_i + exp(-sqrt(alpha*(alpha + s))*Dm))/(1 + r_i*exp(-sqrt(alpha*(alpha + s))*Dm))`
- `alpha = 4*pi*k/lam`
- `Dm = 2/3*(n**2 - (n**2 - 1)**(3/2)/n)*D`
- `r_i = (1 - sqrt(alpha/(alpha + s)))/(1 + sqrt(alpha/(alpha + s)))`

## Assumptions

- **A1.** A1: $s = 0$ (no internal scatterers in the ice grain).
- **A2.** A2: $n>1$, $k>0$, $\lambda>0$, $D>0$, so $\alpha>0$, which makes $\alpha/\alpha=1$ and $\sqrt{\alpha^2}=\alpha$.
- **A3.** A3: $1.014$ is written as the exact fraction $507/500$.

## Derivation

### S1. Internal reflectance vanishes

We set $s=0$ in the formula for $r_i$. Since $\alpha>0$, $\alpha/(\alpha+0)=1$, so the numerator $1-1$ is zero and the denominator is 2.

$$
r_i = \frac{1-\sqrt{\alpha/\alpha}}{1+\sqrt{\alpha/\alpha}} = \frac{0}{2} = 0
$$

*Uses:* given, A1, A2. *Operation:* substitute s = 0. *Checked by:* `check_s1` in `scratch/check.py`: s1 r_i(s=0) = 0

### S2. Transmission becomes Beer-Lambert

We put $s=0$ and $r_i=0$ (from S1) into $\Theta$. Because $\alpha>0$, $\sqrt{\alpha^2}=\alpha$, so $\Theta$ becomes a pure exponential attenuation over the mean path.

$$
\Theta = \frac{0 + e^{-\alpha\langle D\rangle}}{1 + 0} = e^{-\alpha\langle D\rangle}
$$

*Uses:* given, S1, A2. *Operation:* substitute s = 0 and r_i = 0. *Checked by:* `check_s2` in `scratch/check.py`: s2 Theta = exp(-Dm*alpha) ; matches exp(-alpha*Dm): True

### S3. Optical depth in terms of n, k, lambda, D

We multiply the given $\alpha$ by the given $\langle D\rangle$ to get the exponent. It is dimensionless: m$^{-1}$ times m.

$$
\alpha\langle D\rangle = \frac{8\pi k D}{3\lambda}\left(n^2 - \frac{(n^2-1)^{3/2}}{n}\right)
$$

*Uses:* given. *Operation:* multiply alpha by Dm. *Checked by:* `check_s3` in `scratch/check.py`: s3 alpha*Dm = 8*pi*D*k*(n**3 - (n**2 - 1)**(3/2))/(3*lam*n); units alpha*Dm: dimensionless

### S4. Closed form for omega

We substitute $S_e$, $S_i$ (with $1.014=507/500$) and $\Theta$ from S2 and S3 into the given $\omega$. We then write $1-S_e = 19/20 - \frac{(n-1)^2+k^2}{(n+1)^2+k^2}$ and $1-S_i = \frac{4}{n(n+1)^2} - \frac{7}{500}$.

$$
\omega = S_e + \frac{(1-S_e)(1-S_i)e^{-\alpha\langle D\rangle}}{1-S_i e^{-\alpha\langle D\rangle}},\ S_i=\frac{507}{500}-\frac{4}{n(n+1)^2}
$$

*Uses:* given, S2, S3, A3. *Operation:* substitution of S2, S3, S_e, S_i into omega. *Checked by:* `check_s4` in `scratch/check.py`: s4 given chain at s=0: 0.988416186977610  closed form: 0.988416186977610; s4 symbolic difference: 0

## Result

$$
\omega = S_e + \frac{\left(\frac{19}{20} - \frac{(n-1)^2+k^2}{(n+1)^2+k^2}\right)\left(\frac{4}{n(n+1)^2} - \frac{7}{500}\right) e^{-\frac{8\pi k D}{3\lambda}\left(n^2 - \frac{(n^2-1)^{3/2}}{n}\right)}}{1 - \left(\frac{507}{500} - \frac{4}{n(n+1)^2}\right) e^{-\frac{8\pi k D}{3\lambda}\left(n^2 - \frac{(n^2-1)^{3/2}}{n}\right)}},\quad S_e = \frac{1}{20} + \frac{(n-1)^2+k^2}{(n+1)^2+k^2}
$$

Graded SymPy form:

```
(1/20 + ((n - 1)**2 + k**2)/((n + 1)**2 + k**2)) + (19/20 - ((n - 1)**2 + k**2)/((n + 1)**2 + k**2))*(4/(n*(n + 1)**2) - 7/500)*exp(-8*pi*k*D/(3*lam)*(n**2 - (n**2 - 1)**(3/2)/n))/(1 - (507/500 - 4/(n*(n + 1)**2))*exp(-8*pi*k*D/(3*lam)*(n**2 - (n**2 - 1)**(3/2)/n)))
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Internal scattering by inclusions, bubbles or cracks ($s>0$) | The work order sets it to zero, as Kachmar and Ehlmann do. With $s=0$, $r_i$ is exactly zero and $\Theta$ is exactly $e^{-\alpha\langle D\rangle}$, so this step makes no further approximation. |

