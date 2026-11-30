# 20261124-110337_S042_derive

Run `20261124-151658_20261124-110337_S042_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Re-derive one term of chosen candidate C: the vapor mass flux (F1 of the water equation, kg m^-2 s^-1) with the fixed grain field psi. Evidence: the locked test D1_series failed. Across a 40 um impermeable grain layer (edge width 1 um), the steady vapor flux must fall below 1% of the free-gas flux, and rho_v must flatten in both pores. The parallel-layer vapor tests passed. Suspected quantity: the effective vapor diffusivity, or its weighting by pore and gas fraction, inside and near the grain. It seems not to go to zero where psi -> 0, so vapor leaks through grain. Check in graded steps: (1) that the flux vanishes in grain (psi = 0) and that the grain surface is no-flux in the sharp-interface limit; (2) that the storage term and the flux use consistent weightings, so water stays conserved (W1 also fails); (3) that at psi = 1 it reduces to the S013/S014 result. State any regularization needed to keep the equation well posed where psi = 0, as a named quantity derived from physical constants or eps. Do not type a number.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen model (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...). Declare every symbol and function you use in symbols, with units and a typical SI value at -20 C; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example phi(x, y, z, t).

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\psi$ | fixed grain field psi(x,y,z): 1 in pore space, 0 in grain; independent of time | 1 | 1 | introduced |
| $\phi$ | ice fraction of the pore space, phi(x,y,z,t) | 1 | 0.5 | introduced |
| $\rho_v$ | vapor density rho_v(x,y,z,t): physical in the gas, a ghost value where the gas fraction is below delta_v | $\mathrm{kg\,m^{-3}}$ | 0.000849 | introduced |
| $T$ | temperature T(x,y,z,t) in degrees C (solver unit) | $\mathrm{degC}$ | -20 | introduced |
| $\rho_i$ | density of ice (parameters.json rho_i) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $D_v(T)$ | vapor diffusivity in air, D_v0((T+T_abs0)/T_abs0)^n_D (S013 S12) | $\mathrm{m^{2}\,s^{-1}}$ | 1.9e-05 | introduced |
| $\rho_{vs}(T_0)$ | saturation vapor density over flat ice at T_0 (parameters.json rho_vs) | $\mathrm{kg\,m^{-3}}$ | 0.000849 | introduced |
| $\delta_v$ | vapor storage floor (regularization), defined as rho_vs0/rho_i: the vapor-to-ice density ratio | 1 | 9.2e-07 | introduced |
| $f_{gas}$ | gas volume fraction psi(1-phi) | 1 | 0.5 | introduced |
| $\mathbf{j}$ | Fick vapor mass flux in air, -D_v grad rho_v | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 0.0001 | introduced |
| $\mathbf{J}$ | physical vapor mass flux per unit total area, -F_1 | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 5e-05 | introduced |
| $F_1$ | solver flux of the water equation, psi(1-phi) D_v grad rho_v (minus the physical flux) | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 5e-05 | introduced |
| $\hat{\mathbf n}_g$ | unit normal of the grain surface, from pore into grain | 1 | 1 | introduced |
| $c$ | storage weight: the coefficient of d_t rho_v in a water residual | 1 | 1 | introduced |
| $D_{eff}$ | effective diffusivity of the rho_v equation, flux weight times D_v divided by storage weight | $\mathrm{m^{2}\,s^{-1}}$ | 1.9e-05 | introduced |
| $W$ | contract water per unit volume, psi(rho_i phi + (1-phi) rho_v) | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $W_\delta$ | conserved stored water, W + delta_v rho_v | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $R_{013}$ | S013 water residual (storage weight psi(1-phi)) | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 0 | introduced |
| $R_{014}$ | S014 water residual (storage weight 1), the one in model.json | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 0 | introduced |
| $R_c$ | water residual with a general storage weight c | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 0 | introduced |
| $R_\delta$ | water residual of this step (result) | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 0 | introduced |
| $\ell$ | decay length of the logistic grain edge, psi = 1/(1+exp(d/ell)) with d the depth into the grain | $\mathrm{m}$ | 1e-06 | introduced |
| $L_g$ | grain-layer thickness in the series test | $\mathrm{m}$ | 4e-05 | introduced |
| $L_p$ | pore length on each side of the grain layer in the 1D sketch (assumed) | $\mathrm{m}$ | 4e-05 | introduced |
| $t_D$ | pore diffusion time L_p^2/D_v | $\mathrm{s}$ | 8.4e-05 | introduced |
| $\Delta\rho_v$ | vapor density difference imposed across the series sample | $\mathrm{kg\,m^{-3}}$ | 8.5e-06 | introduced |
| $a_s$ | implicit time-integrator shift, of order 1/Delta t | $\mathrm{s^{-1}}$ | 1e+03 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm, around $-20\,^\circ$C; Fickian diffusion with $D_v(T)$; $\partial_t\psi=0$ (work order, brief section 4, S013).
- **A2.** A2: The regularization may change only the storage, not the flux, and its constant is built from parameters.json values: $\delta_v=\rho_{vs}(T_0)/\rho_i$ (a choice, justified in S6).
- **A3.** A3: Grains are impermeable and hold no water; ice carries no vapor flux (brief section 4).
- **A4.** A4: For the 1D sketch only (scratch/sim.py; the locked test is not visible): pore 40 $\mu$m \| grain 40 $\mu$m \| pore 40 $\mu$m, logistic $\psi$ with decay length $\ell=1\,\mu$m or $1\,\mu$m$/5.9$, $\phi=0$, Dirichlet $\rho_v=\rho_{vs}$ and $1.01\rho_{vs}$ at the ends, uniform initial $\rho_v$, implicit Euler, $h=0.05\,\mu$m.
- **A5.** A5: The solver integrates implicitly in time with shift $a_s>0$ (generic solver loop).

## Derivation

### S1. Flux vanishes in grain and ice

Start from the S013/S014 flux: Fick's law in air, weighted by the gas fraction $f_{gas}=\psi(1-\phi)$. It carries the factor $\psi$, so it is identically zero where $\psi=0$, whatever $\nabla\rho_v$ is. It is also zero in ice. Graded item (1), first half.

$$
F_1=-\mathbf J=\psi(1-\phi)D_v(T)\nabla\rho_v,\qquad F_1\big|_{\psi=0}=F_1\big|_{\phi=1}=0
$$

*Uses:* given. *Operation:* evaluate F_1 at psi = 0 and phi = 1. *Checked by:* `check_s1` in `scratch/check.py`: S1: F1 at psi=0 -> 0 ; F1 at phi=1 -> 0 ; units of F1: kilogram / meter ** 2 / second

### S2. No-flux grain surface in the sharp limit

Multiply the pore balance by $\psi$ and use the product rule. As the edge sharpens, $\nabla\psi\to-\hat{\mathbf n}_g\,\delta_\Gamma$, so the extra term $-\mathbf j\cdot\nabla\psi$ is a surface source $\hat{\mathbf n}_g\cdot\mathbf j$ on the grain surface. Writing the equation as $\nabla\cdot(\psi\mathbf j)$ with no such source therefore imposes $\hat{\mathbf n}_g\cdot\mathbf j=0$. This holds only if the storage inside the edge layer also vanishes with the layer; S4 shows that S014 violates this.

$$
\psi\nabla\cdot\mathbf j=\nabla\cdot(\psi\mathbf j)-\mathbf j\cdot\nabla\psi\ \xrightarrow{\ \nabla\psi\to-\hat{\mathbf n}_g\delta_\Gamma\ }\ \nabla\cdot(\psi\mathbf j)+\delta_\Gamma\,\hat{\mathbf n}_g\cdot\mathbf j
$$

*Uses:* S1, A3. *Operation:* multiply by psi, product rule. *Checked by:* `check_s2` in `scratch/check.py`: S2: psi div j - [div(psi j) - j.grad psi] = 0

### S3. Steady leak through the grain layer is negligible

In steady 1D series flow the flux is uniform, so the resistances $\int dx/(\psi D_v)$ add. For a logistic edge, $\psi$ at the center of a 40 $\mu$m layer is $2\times10^{-9}$ (for $\ell=1\,\mu$m), so the steady leak is $1.2\times10^{-7}$ of the free-gas flux. The flux $F_1$ therefore does not leak vapor through the grain, and the suspected cause is not the one at work.

$$
\frac{J}{J_{free}}=\frac{2L_p+L_g}{2L_p+\int_0^{L_g}\psi^{-1}dx}\approx1.2\times10^{-7}\ (\ell=1\,\mu\mathrm m)
$$

*Uses:* S1, A4. *Operation:* integrate 1/(psi D_v) across the layer (series resistances). *Checked by:* `check_s3` in `scratch/check.py`: S3: w=1.000e-06 m: min psi in grain = 2.061e-09; int dx/psi = 9.703e+02 m; steady J/J_free = 1.237e-07; w=1.695e-07 m: min psi = 5.666e-52; J/J_free = 2.006e-49

### S4. Diagnosis: S014's storage and flux weights differ

The rate at which $\rho_v$ relaxes is set by the flux weight divided by the storage weight. In S014 (model.json) the storage weight is 1 and the flux weight is $\psi(1-\phi)$, so $D_{eff}\to0$ in the grain edge. Vapor still enters this layer, but only by slow diffusion that never settles: it reaches a depth $\ell\ln(D_vt/\ell^2)$ and draws a pore flux of about $\Delta\rho_v\ell/t$. In a 1D sketch the pore flux is still 16% of the free-gas flux at $2t_D$ and 0.4% at $20t_D$, and the pore profiles are not flat. Contract water drifts by $10^{-3}$ of its value. This is the likely cause of both D1_series and W1.

$$
D_{eff}^{014}=\frac{\psi(1-\phi)D_v}{1}\to0,\qquad \frac{J}{J_{free}}\Big|_{t=2,20,200\,t_D}=1.6\times10^{-1},\ 4.1\times10^{-3},\ 3.8\times10^{-4}
$$

*Uses:* S1, S3, given. *Operation:* divide the flux weight by the storage weight; 1D implicit finite-volume run (scratch/sim.py). *Checked by:* `check_s4` in `scratch/check.py`: S4: S014, w=1um, t/tD=2: J/Jfree (high pore) = 1.647e-01, grad/free = 1.647e-01, contract drift = -5.665e-11 kg m^-2 (contract water ~ 1.02e-07 kg m^-2); t/tD=20: 4.089e-03, drift -8.262e-11; t/tD=200: 3.837e-04, drift -1.026e-10

### S5. Consistent weighting conserves contract water

Take a general storage weight $c$ and subtract the conservation law of the contract water $W$ (S013). The difference is $(c-\psi(1-\phi))\partial_t\rho_v$. It vanishes only when the storage weight equals the flux weight, the gas fraction. Graded item (2).

$$
R_c-\big(\partial_tW-\nabla\cdot F_1\big)=\big(c-\psi(1-\phi)\big)\partial_t\rho_v
$$

*Uses:* S1, given. *Operation:* subtract d_t W - div F_1 from R_c. *Checked by:* `check_s5` in `scratch/check.py`: S5: R_c - (d_t W - div F1) = (c + phi*psi - psi)*Derivative(rho_v, t) ; zero iff c = psi(1-phi): True

### S6. Named regularization delta_v

With $c=\psi(1-\phi)$ alone, the $\rho_v$ row is singular where $\psi=0$ or $\phi=1$ (S014 S1). Add a constant floor $\delta_v$ to the storage weight. It is taken as the vapor-to-ice density ratio, which is built from physical constants and is the order of the Stefan-factor term $\rho_v/\rho_i$ that the current model already drops. It gives a storage condition ratio of $10^6$, far above machine precision. It does not depend on $\epsilon$.

$$
c=\psi(1-\phi)+\delta_v,\qquad \delta_v=\frac{\rho_{vs}(T_0)}{\rho_i}=9.23\times10^{-7}
$$

*Uses:* S5, A2. *Operation:* definition from parameters.json constants. *Checked by:* `check_s6` in `scratch/check.py`: S6: delta_v = rho_vs0/rho_i = 9.2349e-07, units dimensionless; 1/delta_v = 1.083e+06 (condition ratio of storage rows); machine eps = 2.22e-16

### S7. Regularized water residual

Substitute the storage weight of S6 into $R_c$, keeping the flux $F_1$ unchanged. Since $\partial_t\psi=0$ and $\delta_v$ is constant, the result is the time derivative of a stored density minus a divergence: it is in conservation form.

$$
R_\delta=\psi(\rho_i-\rho_v)\partial_t\phi+(\psi(1-\phi)+\delta_v)\partial_t\rho_v-\nabla\cdot F_1=\partial_t\big[\psi\rho_i\phi+(\psi(1-\phi)+\delta_v)\rho_v\big]-\nabla\cdot F_1
$$

*Uses:* S5, S6, A1. *Operation:* substitute c from S6; product rule (d_t psi = 0). *Checked by:* `check_s7` in `scratch/check.py`: S7: R - [d_t(psi rho_i phi + (psi(1-phi)+delta_v) rho_v) - div F1] = 0

### S8. Conservation and the contract-water drift

Integrate over the domain and use the divergence theorem. $W_\delta=W+\delta_v\rho_v$ is conserved exactly, so contract water drifts only by $-\delta_v\,d_t\int\rho_v$. In the 1D sketch that drift falls from $8\times10^{-11}$ (S014) to $5\times10^{-16}$ kg m$^{-2}$, against $10^{-7}$ kg m$^{-2}$ of contract water.

$$
\frac{d}{dt}\int_\Omega W_\delta\,dV=0\ \Rightarrow\ \frac{d}{dt}\int_\Omega W\,dV=-\delta_v\frac{d}{dt}\int_\Omega\rho_v\,dV
$$

*Uses:* S7. *Operation:* integrate over Omega, divergence theorem. *Checked by:* `check_s8` in `scratch/check.py`: S8: integral over periodic cell of d_x F1 = 0; sim S014: drift of contract water = -8.262e-11, of conserved stored water = -1.925e-17 kg m^-2; sim consistent: contract drift = -4.730e-16, conserved -2.779e-18 kg m^-2

### S9. Well posed where psi = 0

The storage weight is now at least $\delta_v>0$ everywhere, so the $\rho_v$ block of the implicit Jacobian, $a_s$ times the weighted mass matrix plus a positive semidefinite stiffness matrix, is positive definite. On the 1D edge sample, the ratio of largest to smallest storage weight falls from $4.7\times10^8$ to $1.1\times10^6$.

$$
c\ge\delta_v>0\ \Rightarrow\ J_{vv}=a_sM_c+K_D\succeq a_s\delta_v M\succ0
$$

*Uses:* S6, S7, A5. *Operation:* lower bound of the storage weight in the rho_v Jacobian block. *Checked by:* `check_s9` in `scratch/check.py`: S9: no delta: min storage weight = 2.113e-09; max/min = 4.732e+08; delta_v: min storage weight = 9.256e-07; max/min = 1.080e+06

### S10. Effective diffusivity and the series test

With consistent weights, $D_{eff}$ is $D_v$ in the gas and goes to 0 only where $f_{gas}\ll\delta_v$. The grain edge now equilibrates on the pore time scale, and only the $\delta_v$-weighted ghost is absorbed. In the 1D sketch the pore flux falls to $1.2\times10^{-7}$ of the free-gas flux by $20t_D$, and both pore gradients flatten. This completes graded item (1): flux zero in grain and a sealed surface.

$$
D_{eff}=\frac{\psi(1-\phi)D_v}{\psi(1-\phi)+\delta_v}\to\begin{cases}D_v/(1+\delta_v)&\text{gas}\\0&\psi\to0\end{cases},\qquad \frac{J}{J_{free}}\Big|_{20t_D}=1.2\times10^{-7}
$$

*Uses:* S6, S7, S3. *Operation:* divide the flux weight by the storage weight; 1D implicit finite-volume run (scratch/sim.py). *Checked by:* `check_s10` in `scratch/check.py`: S10: limits gas -> D/(delta_v + 1), grain -> 0; consistent w=1um t/tD=2: R=3.416e-02; 20: 1.242e-07; 200: 1.237e-07; w=0.169um t/tD=20: 1.410e-09; 200: 7.634e-09 (grad/free same)

### S11. Reduction at psi = 1

Set $\psi=1$. The result equals the S013 reduction (Moure & Fu Eq. 14 with $\xi_v=1$) plus $\delta_v\partial_t\rho_v$, a relative change of $\delta_v/(1-\phi)$ in the gas. It differs from S014 by $-\partial_t(\phi\rho_v)+\delta_v\partial_t\rho_v$, that is, by the removal of the ghost vapor stored in the ice. Graded item (3).

$$
R_\delta\big|_{\psi=1}-R_{013}\big|_{\psi=1}=\delta_v\partial_t\rho_v,\qquad R_\delta\big|_{\psi=1}-R_{014}\big|_{\psi=1}=\delta_v\partial_t\rho_v-\partial_t(\phi\rho_v)
$$

*Uses:* S7, given. *Operation:* substitute psi = 1; subtract the S013 and S014 residuals. *Checked by:* `check_s11` in `scratch/check.py`: S11: R(psi=1) - R_013(psi=1) = delta_v*Derivative(rho_v, t); R(psi=1) - R_014(psi=1) = delta_v*Derivative(rho_v, t) - phi*Derivative(rho_v, t) - rho_v*Derivative(phi, t)

### S12. Units of every term

Check that every term of $R_\delta$ has the units of the water equation, kg m$^{-3}$ s$^{-1}$ (brief section 6).

$$
[\psi(\rho_i-\rho_v)\partial_t\phi]=[(\psi(1-\phi)+\delta_v)\partial_t\rho_v]=[\nabla\cdot F_1]=\mathrm{kg\,m^{-3}\,s^{-1}}
$$

*Uses:* S7. *Operation:* dimensional analysis with pint. *Checked by:* `check_s12` in `scratch/check.py`: S12: psi(rho_i-rho_v) d_t phi -> kilogram / meter ** 3 / second; (psi(1-phi)+delta_v) d_t rho_v -> kilogram / meter ** 3 / second; div(psi(1-phi) D_v grad rho_v) -> kilogram / meter ** 3 / second

## Result

$$
R_\delta = \psi(\rho_i-\rho_v)\,\partial_t\phi + \big(\psi(1-\phi)+\delta_v\big)\,\partial_t\rho_v - \nabla\cdot\big[\psi(1-\phi)D_v(T)\nabla\rho_v\big] = \partial_t\big[\psi\rho_i\phi+(\psi(1-\phi)+\delta_v)\rho_v\big]-\nabla\cdot F_1 = 0,\quad F_1=\psi(1-\phi)D_v(T)\nabla\rho_v,\quad \delta_v=\frac{\rho_{vs}(T_0)}{\rho_i}
$$

Graded SymPy form:

```
psi(x, y, z)*(rho_i - rho_v(x, y, z, t))*Derivative(phi(x, y, z, t), t) + (psi(x, y, z)*(1 - phi(x, y, z, t)) + delta_v)*Derivative(rho_v(x, y, z, t), t) - Derivative(psi(x, y, z)*(1 - phi(x, y, z, t))*D_v(T(x, y, z, t))*Derivative(rho_v(x, y, z, t), x), x) - Derivative(psi(x, y, z)*(1 - phi(x, y, z, t))*D_v(T(x, y, z, t))*Derivative(rho_v(x, y, z, t), y), y) - Derivative(psi(x, y, z)*(1 - phi(x, y, z, t))*D_v(T(x, y, z, t))*Derivative(rho_v(x, y, z, t), z), z)
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Added storage $\delta_v\partial_t\rho_v$ in the gas | Kept in the result. Its relative size in the gas is $\delta_v/(1-\phi)\approx9.2\times10^{-7}$, the same order as the Stefan factor $\rho_v/\rho_i$. |
| Drift of contract water caused by the ghost $\delta_v\rho_v$ | Kept in the equation. It is bounded by $\delta_v\,\Delta\!\int\rho_v$, relative size at most about $10^{-6}$ of the vapor content; in the 1D sketch it is $5\times10^{-16}$ against $10^{-7}$ kg m$^{-2}$ ($5\times10^{-9}$ relative). |
| Steady conduction through the grain center, where $\psi\ne0$ exactly for a logistic edge | $J/J_{free}\approx1.2\times10^{-7}$ for $\ell=1\,\mu$m, and $10^{-49}$ for $\ell=0.17\,\mu$m (S3). |
| Stefan flow, Knudsen correction, Soret diffusion | As in S013: relative sizes about $10^{-3}$, $\lesssim10^{-1}$ in the narrowest necks and about $10^{-2}$; not in parameters.json. |

## Questions

- {'text': "Finding: the flux $F_1$ does not leak through the grain (steady leak $\\sim10^{-7}$, S3). In a 1D sketch the failure comes from the S014 storage weight 1, which differs from the flux weight $\\psi(1-\\phi)$. The grain edge then absorbs vapor slowly, with the pore flux decaying only as $1/t$ (16% of the free-gas flux at $2t_D$), and contract water drifts by $10^{-3}$. The fix here changes the water equation's $F_0$, not $F_1$: $F_0=\\psi(\\rho_i-\\rho_v)\\phi_t+(\\psi(1-\\phi)+\\delta_v)\\rho_{v,t}$, with $F_1$ unchanged. Please confirm that the model.json update should replace the S014 storage in this way.", 'to': 'foreman'}
- {'text': 'The 1D sketch assumed the geometry, boundary values, initial state and duration of D1_series (A4); the locked test is not visible to me. If D1_series runs a steady solve (no time derivative) rather than time stepping, $\\rho_v$ in the grain stays undetermined whatever $\\delta_v$ is. Does the test time-step?', 'to': 'foreman'}
- {'text': 'Removing the ghost vapor from the ice ($\\phi=1$) changes the vapor storage inside the ice side of the diffuse interface relative to the K&P form, which the thin-interface constant $a_2$ in $\\tau_\\phi$ assumed. Should a derivation step check whether $a_2$ (and the kinetics test) still holds with storage weight $(1-\\phi)+\\delta_v$?', 'to': 'foreman'}
- {'text': 'With the exchange rate $\\psi\\rho_i\\partial_t\\phi$, the energy source $L\\rho_i\\psi\\partial_t\\phi$ in model.json stays consistent; the term $-\\psi\\rho_v\\partial_t\\phi$ belongs to the vapor storage. Confirm that no change to the energy equation is wanted.', 'to': 'foreman'}
- {'text': 'Is $\\delta_v=\\rho_{vs}(T_0)/\\rho_i$ acceptable as the named regularization? It is a choice justified by its order of magnitude, not derived uniquely; any value between about $10^{-10}$ (conditioning) and the test tolerances would also work.', 'to': 'foreman'}

