# 20261123-224245_S014_derive

Run `20261123-233010_20261123-224245_S014_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Derive the water conservation equation of the chosen smoothed-boundary model (choice.json from S012), and nothing else. Change from S013, which failed only because the checker cannot take the units of the power-law diffusivity (1 + T/T_abs0)**n_D: write the vapor diffusivity in air as one named coefficient D_v (units m^2 s^-1), with its value from parameters.json. Use no inline power law with a symbolic exponent. If the current model makes the diffusivity depend on temperature, state that as a difference for the isothermal 253 K case, and do not reproduce it. Steps: start from total water per unit volume (ice plus vapor), each term weighted by psi as in the chosen model. Apply psi-weighted (smoothed-boundary) integration so that no vapor flux crosses the impermeable grain surface. End with F0 - div F1 = 0 per unit volume (kg m^-3 s^-1), where F1 is the vapor mass flux (kg m^-2 s^-1) and the vapor density field is named rho_v. Show that the equation is in exact conservation form. Show that it reduces to the current model's water equation at psi = 1, or state each difference. Cite claim IDs, or give the printed equation number and page marked 'equation, not quote-checked'. Use no numbers from memory. Name each parameter that parameters.json must supply, and flag any that may be missing.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen model (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...). Declare every symbol and function you use in symbols, with units and a typical SI value at -20 C; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example phi(x, y, z, t).

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\phi$ | ice fraction of the pore space, phi(x, y, z, t); 1 in ice, 0 in gas (choice.json) | 1 | 0.5 | introduced |
| $\psi$ | fixed grain field psi(x, y, z): 1 in pore space, 0 in grain; time-independent, so written without t | 1 | 1 | introduced |
| $\rho_v$ | water vapor density in the gas, rho_v(x, y, z, t) | $\mathrm{kg\,m^{-3}}$ | 0.00085 | introduced |
| $\rho_i$ | density of ice (parameters.json rho_i) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $D_v$ | vapor diffusivity in air at 1 atm, one constant coefficient (parameters.json D_v, evaluated at T_0 = 253.15 K) | $\mathrm{m^{2}\,s^{-1}}$ | 1.9e-05 | introduced |
| $w$ | water mass per unit pore volume, $\rho_i\phi+(1-\phi)\rho_v$ (intermediate) | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $\mathbf{q}$ | diffusive vapor term in the pore, $(1-\phi)D_v\nabla\rho_v$; it is minus the vapor mass flux (intermediate) | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $\mathbf{J}$ | vapor mass flux in the pore, $\mathbf{J}=-\mathbf{q}$ (intermediate) | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $\mathbf{n}_\Gamma$ | unit normal on the grain surface pointing from pore into grain, $-\nabla\psi/\|\nabla\psi\|$ | 1 | 1 | introduced |
| $\Gamma$ | grain surface (pore-grain boundary) | 1 | 1 | introduced |
| $\Omega$ | computational domain, grains included | $\mathrm{m^{3}}$ | 1e-12 | introduced |
| $V$ | arbitrary fixed control volume inside the domain | $\mathrm{m^{3}}$ | 1e-15 | introduced |
| $F_0$ | time-term of the water equation | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 1e-05 | introduced |
| $\mathbf{F}_1$ | flux term of the water equation in the solver form $F_0-\nabla\cdot\mathbf{F}_1=0$; equals minus the psi-weighted vapor mass flux | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $R$ | residual of the water equation, $F_0-\nabla\cdot\mathbf{F}_1$ | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 0 | introduced |
| $\rho_{SE}$ | Moure & Fu source density in their vapor equation (Eq. 14, 17) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $\phi_a$ | Moure & Fu air (gas) phase fraction | 1 | 0.5 | introduced |
| $\xi_v$ | Moure & Fu time-scaling factor of the vapor equation (Eq. 26); not in parameters.json | 1 | 1 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm, about $-20\,^\circ$C (253 K), vapor moves by diffusion in air (work order, brief section 4).
- **A2.** A2: The grain field $\psi$ is fixed in time, $\partial_t\psi=0$, and grains are impermeable to vapor (brief section 4).
- **A3.** A3: The vapor diffusivity is one constant coefficient $D_v$, the parameters.json value at $T_0=253.15$ K (work order). For the isothermal 253 K case it equals the current model's $D_{v0}(T/T_{abs0})^{n_D}$ exactly.
- **A4.** A4: The current model's water equation is Moure & Fu Eq. 14 (equation, not quote-checked; claim moure_fu_2024-c006, page not given in the claims file) restricted to ice and air ($\phi_a=1-\phi$, $\phi_w=0$), as the brief (section 3) describes the current model. I did not see the current code.

## Derivation

### S1. Water per unit pore volume

Inside the pore, a fraction $\phi$ is ice of density $\rho_i$ and a fraction $1-\phi$ is gas carrying vapor of density $\rho_v$. Their sum is the water mass per unit pore volume, the quantity a water balance must conserve (choice.json fields; same structure as Kaempfer & Plapp Eq. 31, claim kaempfer_plapp_2009-c011).

$$
w=\rho_i\phi+(1-\phi)\rho_v\quad[\mathrm{kg\,m^{-3}}]
$$

*Uses:* given. *Operation:* sum of the phase masses per unit pore volume. *Checked by:* `check_s1` in `scratch/check.py`: S1: units of w: kilogram / meter ** 3 ; value at phi=1/2: 459.50042434263855 kilogram / meter ** 3

### S2. Source density for ice-air exchange

The current model's vapor equation is Moure & Fu Eq. 14 (claim moure_fu_2024-c006), whose phase-change source carries $\rho_{SE}$ from their Eq. 17 (claim moure_fu_2024-c007). With no liquid water ($\phi_w=0$, $\phi_a=1-\phi_i$), $x_{SE}=-1$ and $\rho_{SE}$ reduces to $\rho_i$.

$$
x_{SE}\big|_{\phi_w=0}=-1\;\Rightarrow\;\rho_{SE}=\rho_i
$$

*Uses:* given. *Operation:* substitute $\phi_w=0$ in Moure & Fu Eq. 17. *Checked by:* `check_s2` in `scratch/check.py`: S2: x_SE(phi_w=0) = -1 ; rho_SE(phi_w=0) = rho_i

### S3. Water balance in the open pore

Put $\phi_a=1-\phi$ and $\rho_{SE}=\rho_i$ into Moure & Fu Eq. 14 (claim moure_fu_2024-c006, printed Eq. 14) with the constant coefficient $D_v$, and move all terms to one side. The vapor storage and the ice source combine into $\partial_t w$: this is the current model's water equation, with the vapor flux $\mathbf{J}=-\mathbf{q}$, $\mathbf{q}=(1-\phi)D_v\nabla\rho_v$. At the grain surface, the brief (section 4) makes grains impermeable: $\mathbf{q}\cdot\mathbf{n}_\Gamma=0$.

$$
\partial_t w-\nabla\cdot\mathbf{q}=0\ \text{in the pore},\quad \mathbf{q}=(1-\phi)D_v\nabla\rho_v,\quad \mathbf{q}\cdot\mathbf{n}_\Gamma=0\ \text{on }\Gamma
$$

*Uses:* S1, S2, A1, A3. *Operation:* substitution of S2 and $\phi_a=1-\phi$ into Moure & Fu Eq. 14, rearranged. *Checked by:* `check_s3` in `scratch/check.py`: S3: MF14(two-phase) - (d_t w - div q) = 0 ; units d_t w: kilogram / meter ** 3 / second ; div q: kilogram / meter ** 3 / second ; same: True

### S4. psi-weighted integral over the whole domain

The smoothed-boundary method (Chadwick et al., claims chadwick_2018_c8fb-c003, -c014) solves the pore equation everywhere by weighting it with $\psi$. Multiply S3 by $\psi$ and integrate over any fixed volume $V$ of the full domain $\Omega$, grains included.

$$
\int_V\psi\,\partial_t w\,dV-\int_V\psi\,\nabla\cdot\mathbf{q}\,dV=0
$$

*Uses:* S3, A2. *Operation:* multiply by $\psi$, integrate over $V$. *Checked by:* `check_s4` in `scratch/check.py`: S4: integrand = True

### S5. Product rule on the flux term

To move $\psi$ inside the divergence, use the product rule. This splits the flux term into a divergence and a term that lives only where $\nabla\psi\neq0$, that is, on the grain surface.

$$
\int_V\psi\,\partial_t w\,dV-\int_V\nabla\cdot(\psi\mathbf{q})\,dV+\int_V\mathbf{q}\cdot\nabla\psi\,dV=0
$$

*Uses:* S4. *Operation:* product rule $\psi\nabla\cdot\mathbf{q}=\nabla\cdot(\psi\mathbf{q})-\mathbf{q}\cdot\nabla\psi$. *Checked by:* `check_s5` in `scratch/check.py`: S5: psi div q - [div(psi q) - q.grad psi] = 0

### S6. The grain-surface term is the normal flux

With $\mathbf{n}_\Gamma=-\nabla\psi/|\nabla\psi|$, the last term is $-\int|\nabla\psi|\,\mathbf{q}\cdot\mathbf{n}_\Gamma dV$. As the width of $\psi$ goes to zero, $|\nabla\psi|$ tends to a surface delta on $\Gamma$, so the term tends to $-\int_\Gamma\mathbf{q}\cdot\mathbf{n}_\Gamma dA$ (checked in 1D with a tanh profile). It is the same $|\nabla\psi|$ boundary-flux term as in Chadwick Eq. 16 (claim chadwick_2018_c8fb-c010, printed Eq. 16).

$$
\int_V\mathbf{q}\cdot\nabla\psi\,dV=-\int_V|\nabla\psi|\,\mathbf{q}\cdot\mathbf{n}_\Gamma\,dV\;\longrightarrow\;-\int_{\Gamma\cap V}\mathbf{q}\cdot\mathbf{n}_\Gamma\,dA
$$

*Uses:* S5. *Operation:* write $\nabla\psi=-|\nabla\psi|\mathbf{n}_\Gamma$ and take the sharp limit of $|\nabla\psi|$. *Checked by:* `check_s6` in `scratch/check.py`: S6: -int q dpsi/ds ds = -q0 ; ... -> True ; -q.grad psi - |grad psi| q.n_Gamma = 0

### S7. Impose the impermeable grain

The grain is impermeable, $\mathbf{q}\cdot\mathbf{n}_\Gamma=0$ (brief section 4). In the smoothed-boundary method this boundary condition is imposed by giving the $|\nabla\psi|$ term the prescribed boundary flux, here zero (claims chadwick_2018_c8fb-c012, -c013). The term drops, and since $V$ is arbitrary the integrand vanishes pointwise.

$$
\psi\,\partial_t w-\nabla\cdot(\psi\mathbf{q})=0
$$

*Uses:* S6, S3. *Operation:* set $\mathbf{q}\cdot\mathbf{n}_\Gamma=0$ in the $|\nabla\psi|$ term; localize (V arbitrary). *Checked by:* `check_s7` in `scratch/check.py`: S7: psi*(pore eq) - [psi d_t w - div(psi q) + q.grad psi] = 0

### S8. Conservation form F0 - div F1 = 0

Because $\psi$ does not depend on time (A2), $\psi\partial_t w=\partial_t(\psi w)$. This gives the solver form with $F_0$ a pure time derivative of the total water $\psi\phi\rho_i+\psi(1-\phi)\rho_v$ (ice volume fraction times $\rho_i$ plus gas volume fraction times $\rho_v$), in kg m$^{-3}$ s$^{-1}$. $\mathbf{F}_1=\psi\mathbf{q}$ is in kg m$^{-2}$ s$^{-1}$. The physical vapor mass flux is $-\mathbf{F}_1$, which is the sign the form $F_0-\nabla\cdot\mathbf{F}_1$ requires.

$$
R=\partial_t\{\psi[\rho_i\phi+(1-\phi)\rho_v]\}-\nabla\cdot[\psi(1-\phi)D_v\nabla\rho_v]=0
$$

*Uses:* S7, A2. *Operation:* use $\partial_t\psi=0$ to move $\psi$ inside $\partial_t$. *Checked by:* `check_s8` in `scratch/check.py`: S8: d_t(psi w) - psi d_t w = 0 ; F0 units kilogram / meter ** 3 / second ; F1 units kilogram / meter ** 2 / second ; div F1 units kilogram / meter ** 3 / second

### S9. Exact conservation and no flux into grains

Integrate S8 over $\Omega$ and apply the divergence theorem. The total water changes only through the outer boundary of $\Omega$. Because $\mathbf{F}_1\propto\psi$, the flux is identically zero wherever $\psi=0$, so no water crosses into or through a grain, without any boundary condition on $\Gamma$. There is no source term, so the equation is in exact conservation form.

$$
\frac{d}{dt}\int_\Omega\psi[\rho_i\phi+(1-\phi)\rho_v]\,dV=\oint_{\partial\Omega}\psi(1-\phi)D_v\nabla\rho_v\cdot\mathbf{n}\,dA,\qquad \mathbf{F}_1|_{\psi=0}=0
$$

*Uses:* S8. *Operation:* integrate over $\Omega$, divergence theorem. *Checked by:* `check_s9` in `scratch/check.py`: S9: F1 at a point with psi = 0: 0 ; int_0^L dF1/ds ds - F1(L) = 0 ; F1(0) = 0 (1D test with psi(0)=0)

### S10. Expanded time term for the solver

For the code, $F_0$ can be expanded by the product rule into rates of the unknowns $\phi$ and $\rho_v$. The expanded form is identical to S8, so conservation is unchanged.

$$
F_0=\psi\left[(\rho_i-\rho_v)\,\partial_t\phi+(1-\phi)\,\partial_t\rho_v\right]
$$

*Uses:* S8. *Operation:* product rule on $\partial_t(\psi w)$ with $\partial_t\psi=0$. *Checked by:* `check_s10` in `scratch/check.py`: S10: F0 - expanded = 0

### S11. Reduction at psi = 1

With $\psi\equiv1$ the residual is exactly Moure & Fu Eq. 14 restricted to ice and air (S3). Two stated differences remain. (i) The current model's diffusivity $D_v(T)=D_{v0}(T/T_{abs0})^{n_D}$ is replaced by the constant $D_v$ of parameters.json, which equals that law at $T_0=253.15$ K, so the two agree exactly in the isothermal 253 K case. (ii) Moure & Fu's time scaling $1/\xi_v$ of the vapor storage (Eq. 26, claim moure_fu_2024-c034) is not included, because it breaks the physical water balance; it is $\xi_v=1$ here.

$$
R\big|_{\psi=1}=\partial_t[\rho_i\phi+(1-\phi)\rho_v]-\nabla\cdot[(1-\phi)D_v\nabla\rho_v]
$$

*Uses:* S8, S3, A3. *Operation:* substitute $\psi=1$, $\nabla\psi=0$. *Checked by:* `check_s11` in `scratch/check.py`: S11: R(psi=1) - MF Eq.14 two-phase residual = 0 ; D_v0 (T0/T_abs0)^n_D = 1.89795430011201e-05 ; parameters.json D_v = 1.89795430011201e-05

## Result

$$
R = \partial_t\Big\{\psi\big[\rho_i\phi + (1-\phi)\rho_v\big]\Big\} - \nabla\cdot\Big[\psi(1-\phi)D_v\nabla\rho_v\Big] = 0,\qquad F_0=\partial_t\{\psi[\rho_i\phi+(1-\phi)\rho_v]\},\ \ \mathbf{F}_1=\psi(1-\phi)D_v\nabla\rho_v
$$

Graded SymPy form:

```
Derivative(psi(x, y, z)*(rho_i*phi(x, y, z, t) + (1 - phi(x, y, z, t))*rho_v(x, y, z, t)), t) - Derivative(psi(x, y, z)*(1 - phi(x, y, z, t))*D_v*Derivative(rho_v(x, y, z, t), x), x) - Derivative(psi(x, y, z)*(1 - phi(x, y, z, t))*D_v*Derivative(rho_v(x, y, z, t), y), y) - Derivative(psi(x, y, z)*(1 - phi(x, y, z, t))*D_v*Derivative(rho_v(x, y, z, t), z), z)
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Temperature dependence of $D_v$ (current model: $D_{v0}(T/T_{abs0})^{n_D}$) | Not reproduced, as the work order asks. It is exactly zero in the isothermal 253 K case. With a gradient, $\delta D_v/D_v\approx n_D\,\delta T/T_0=0.0071$ per K (check_s11), so under 1 % for 1 K across the domain. |
| Moure & Fu vapor time scaling $1/\xi_v$ (Eq. 26) | Left out ($\xi_v=1$) because it multiplies only the vapor storage, so the conserved quantity is no longer the physical water mass. This is a stated difference from the current model if the current code uses it; $\xi_v$ is not in parameters.json. |
| Non-dilute (Stefan-flow) correction to vapor diffusion in air | Relative size of order $\rho_{vs}/\rho_a=6.3\times10^{-4}$ (parameters.json values, check_s11). It is not in the current model either. |
| Thermodiffusion (Soret) and advection of the air | There is no air flow in the brief. Thermodiffusion is absent from the current model, and the isothermal case has no gradient to drive it. |
| Diffuse-layer replacement of $\mathbf{q}\cdot\nabla\psi$ by the prescribed zero boundary flux (S7) | This is the smoothed-boundary approximation. It is exact in the sharp limit (S6), and the error is confined to the $\psi$ transition layer, of order its width relative to the pore size. It keeps exact conservation, because the result is in divergence form. |

## Questions

- Not blocking: the equation degenerates where the vapor storage $\psi(1-\phi)$ vanishes, inside grains ($\psi=0$) and, as in the current model, in pure ice ($\phi=1$). There, $\rho_v$ has no equation of its own. Should model.json add a regularizing storage term? For example, $\delta\,\partial_t\rho_v$ with a small $\delta$, or $(1-\psi)\partial_t\rho_v$, keeps the divergence form but adds a small artificial storage to the conserved total. That choice is left open here, as choice.json noted.
- Not blocking: parameters.json must supply rho_i and D_v; both are present. If the current model's time scaling $\xi_v$ (Moure & Fu Eq. 26) is to be kept, it is missing from parameters.json.
- Note on convention: in $F_0-\nabla\cdot\mathbf{F}_1=0$, $\mathbf{F}_1=\psi(1-\phi)D_v\nabla\rho_v$ has the units of the vapor mass flux, but the physical flux (down the gradient) is $-\mathbf{F}_1$. The tests that read $\mathbf{F}_1$ should take this sign into account.

