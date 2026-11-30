# 20261123-224245_S013_derive

Run `20261123-232559_20261123-224245_S013_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Derive the water conservation equation of the chosen smoothed-boundary model (choice.json from S012), and nothing else. Steps: start from total water per unit volume, ice plus vapor, each weighted by the grain field psi as in the chosen model. Apply the smoothed-boundary (psi-weighted) integration so that no vapor flux crosses the grain surface, because the grains are impermeable. End with the form F0 - div F1 = 0 per unit volume (kg m^-3 s^-1), where F1 is the vapor mass flux (kg m^-2 s^-1) in the field named rho_v. Show that the equation is in exact conservation form, and that it reduces to the current model's water equation at psi = 1, or state each difference. Cite claim IDs, or the printed equation number and page marked 'equation, not quote-checked'. Use no numbers from memory; name the parameters that parameters.json must supply, and flag any that may be missing.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen model (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...). Declare every symbol and function you use in symbols, with units and a typical SI value at -20 C; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example phi(x, y, z, t).

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\phi(x,y,z,t)$ | ice fraction of the pore space (1 ice, 0 gas); ice volume fraction is $\psi\phi$ (choice.json) | 1 | 0.5 | introduced |
| $\rho_v(x,y,z,t)$ | water vapor density in the gas (unknown field) | $\mathrm{kg\,m^{-3}}$ | 0.00085 | introduced |
| $T(x,y,z,t)$ | temperature in degrees C, as in the solver | $\mathrm{degC}$ | -20 | introduced |
| $\psi(x,y,z)$ | given fixed grain field, 1 in pore space and 0 in grain; independent of time, so it is written without t | 1 | 1 | introduced |
| $\rho_i$ | ice density (parameters.json rho_i) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $D_{v0}$ | vapor diffusivity in air at 273.15 K and 1 atm (parameters.json D_v0) | $\mathrm{m^{2}\,s^{-1}}$ | 2.18e-05 | introduced |
| $T_{abs0}$ | 0 degrees C in kelvin (parameters.json T_abs0) | $\mathrm{K}$ | 273 | introduced |
| $n_D$ | exponent of the diffusivity temperature law (parameters.json D_exp) | 1 | 1.81 | introduced |
| $D_v(T)$ | vapor diffusivity in air, $D_{v0}((T+T_{abs0})/T_{abs0})^{n_D}$ with $T$ in degrees C | $\mathrm{m^{2}\,s^{-1}}$ | 1.9e-05 | introduced |
| $w$ | total water (ice plus vapor) per unit total volume | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $w_p$ | total water per unit pore volume, $\rho_i\phi+(1-\phi)\rho_v$ | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $\mathbf{j}$ | vapor mass flux per unit pore area, $-(1-\phi)D_v\nabla\rho_v$ | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-06 | introduced |
| $\mathbf{q}$ | vapor mass flux per unit total area, $\psi\mathbf{j}$ | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-06 | introduced |
| $F_0$ | time part of the water equation in solver form | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 1e-06 | introduced |
| $\mathbf{F}_1$ | flux part of the water equation in solver form, $\mathbf{F}_1=-\mathbf{q}$ | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-06 | introduced |
| $R$ | residual of the water equation, $F_0-\nabla\cdot\mathbf{F}_1$ | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 0 | introduced |
| $\chi$ | sharp indicator of the pore space (1 pore, 0 grain), replaced by $\psi$ | 1 | 1 | introduced |
| $V$ | arbitrary fixed control volume with outward normal $\mathbf{n}$ | $\mathrm{m^{3}}$ | 1e-15 | introduced |
| $\mathbf{n}$ | outward unit normal of $\partial V$ | 1 | 1 | introduced |
| $\phi_a$ | air phase fraction of Moure & Fu; $1-\phi$ in the dry two-phase case | 1 | 0.5 | introduced |
| $\rho_{SE}$ | Moure & Fu source density (Eq. 17); equals $\rho_i$ when no liquid water is present | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $\xi_v$ | Moure & Fu vapor time-scaling factor (Eq. 26); not in the result, and missing from parameters.json | 1 | 0.001 | introduced |
| $x_0$ | position of a slab face inside the pore (1D no-flux argument) | $\mathrm{m}$ | 1e-06 | introduced |
| $L_s$ | depth of the slab face inside the grain (1D no-flux argument) | $\mathrm{m}$ | 1e-05 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm, around $-20\,^\circ$C, as in the brief (work order).
- **A2.** A2: The grain field $\psi$ is fixed in time, $\partial_t\psi=0$ (brief section 4).
- **A3.** A3: Grains are rigid and impermeable to vapor (brief section 4).
- **A4.** A4: Ice does not move (no flow) and $\rho_i$ is constant (moure_fu_2024-c004, c006; parameters.json gives one value).
- **A5.** A5: Vapor moves only by Fickian diffusion in the gas fraction, with flux $-(1-\phi)D_v(T)\nabla\rho_v$, as in Moure & Fu Eq. 14 (moure_fu_2024-c006).
- **A6.** A6: No liquid water at $-20\,^\circ$C ($\phi_w=0$), so Moure & Fu reduces to the dry two-phase model (moure_fu_2024-c024).
- **A7.** A7: Smoothed-boundary method: the sharp pore indicator $\chi$ is replaced by the diffuse field $\psi$ in the integral balance (chadwick_2018_c8fb-c003, c013).

## Derivation

### S1. Total water per unit volume

The water equation balances ice plus vapor. In the chosen model the ice volume fraction is $\psi\phi$ and the gas volume fraction is $\psi(1-\phi)$ (S012 choice.json, fields). Ice has density $\rho_i$ and the gas holds vapor at density $\rho_v$.

$$
w=\rho_i\,\psi\phi+\rho_v\,\psi(1-\phi)=\psi\,w_p,\qquad w_p=\rho_i\phi+(1-\phi)\rho_v
$$

*Uses:* given, A2. *Operation:* weight each phase density by its volume fraction and add. *Checked by:* `check_units` in `scratch/check.py`: d_t(psi rho_i phi) and d_t(psi (1-phi) rho_v) both -> kilogram / meter ** 3 / second, so $w$ is in kg m^-3

### S2. Pore-space vapor balance of the current model

The current model's vapor equation is Moure & Fu Eq. 14 (p. 4; claim moure_fu_2024-c006; equation, not quote-checked). In the dry case it is unchanged (moure_fu_2024-c024, Eqs. 30-32, p. 8). With no liquid ($\phi_w=0$), $\phi_a=1-\phi$, and Eq. 17 (p. 4, moure_fu_2024-c007; equation, not quote-checked) gives $\rho_{SE}=\rho_i$.

$$
\partial_t\big[(1-\phi)\rho_v\big]=\nabla\cdot\big[(1-\phi)D_v(T)\nabla\rho_v\big]-\rho_i\,\partial_t\phi
$$

*Uses:* given, A5, A6. *Operation:* substitute $\phi_a=1-\phi$ and $\rho_{SE}=\rho_i$ into Moure & Fu Eq. 14. *Checked by:* `check_s2` in `scratch/check.py`: rho_SE on phi_w = 0: rho_i_ ; equals rho_i: True; Eq.14 dry residual: True

### S3. Pore water balance in conservation form

Move the phase-change source to the left side. Because $\rho_i$ is constant (A4), $\rho_i\partial_t\phi=\partial_t(\rho_i\phi)$. The ice term and the vapor storage term then join into $\partial_t w_p$, and no source is left.

$$
\partial_t w_p+\nabla\cdot\mathbf{j}=0,\qquad \mathbf{j}=-(1-\phi)D_v(T)\nabla\rho_v
$$

*Uses:* S2, A4. *Operation:* add $\rho_i\partial_t\phi$ to both sides and define $\mathbf{j}=-(1-\phi)D_v\nabla\rho_v$. *Checked by:* `check_s3` in `scratch/check.py`: Eq.14(dry) - [d_t w_p + div j] = 0

### S4. Integral balance with an impermeable sharp grain

Take a fixed control volume $V$, with $\chi$ the sharp pore indicator. Water in the pore part of $V$ changes only by vapor flux through the pore part of $\partial V$. The grain surface inside $V$ carries no flux, because the grains are impermeable (A3) and ice does not move (A4).

$$
\frac{d}{dt}\int_V\chi\,w_p\,dV=-\oint_{\partial V}\chi\,\mathbf{j}\cdot\mathbf{n}\,dA
$$

*Uses:* S3, A3, A4. *Operation:* integrate S3 over $V\cap\{\chi=1\}$ and set the normal flux on the grain surface to zero. *Checked by:* none (No tool check: this restates the balance law of S3 with the no-flux condition at the grain. The no-flux content is checked in S8.)

### S5. Smoothed-boundary replacement

The smoothed-boundary method replaces the sharp indicator by the diffuse field $\psi$, so that the equation can be solved on the whole domain (chadwick_2018_c8fb-c003, c013, c014). The flux through a face is weighted by its pore fraction $\psi$.

$$
\frac{d}{dt}\int_V\psi\,w_p\,dV=-\oint_{\partial V}\psi\,\mathbf{j}\cdot\mathbf{n}\,dA
$$

*Uses:* S4, A7. *Operation:* replace $\chi$ by $\psi$. *Checked by:* none (No tool check: this is the modeling step of the method (assumption A7). Its consequences are checked in S6-S8.)

### S6. Local psi-weighted balance

Apply the divergence theorem to the right side of S5. Since $V$ is fixed and arbitrary, the integrand vanishes pointwise. Because $\partial_t\psi=0$ (A2), $\psi$ may go inside the time derivative. The check shows that a time-dependent $\psi$ would leave an extra term $-w_p\partial_t\psi$.

$$
\partial_t(\psi\,w_p)+\nabla\cdot(\psi\,\mathbf{j})=0
$$

*Uses:* S5, A2. *Operation:* divergence theorem, then arbitrariness of $V$, then $\partial_t\psi=0$. *Checked by:* `check_s6` in `scratch/check.py`: psi*d_t w_p - d_t(psi w_p) = 0 (uses d_t psi = 0); if psi depended on t, difference would be: -(rho_i*phi - (phi - 1)*rho_v)*Derivative(psi, t)

### S7. Agreement with the SBM transport form

Dividing S6 by $\psi$ gives Chadwick et al. Eq. 16 (p. 5, chadwick_2018_c8fb-c010; equation, not quote-checked), with no migration term and a zero interface reaction $i_{rxn}=0$. For that case the paper states the implied no-flux condition (chadwick_2018_c8fb-c012). Expanded, the extra term $\nabla\psi\cdot\mathbf{j}/\psi$ is what enforces it.

$$
\partial_t w_p+\frac{1}{\psi}\nabla\cdot(\psi\mathbf{j})=\partial_t w_p+\nabla\cdot\mathbf{j}+\frac{\nabla\psi\cdot\mathbf{j}}{\psi}=0
$$

*Uses:* S6. *Operation:* divide by $\psi$ where $\psi>0$, and expand $\nabla\cdot(\psi\mathbf{j})$. *Checked by:* `check_s7` in `scratch/check.py`: psi*(SBM form) - conservative form = 0; (1/psi)div(psi j) - [div j + grad psi . j / psi] = 0

### S8. No vapor flux into the grain

Integrate S6 in 1D across the grain edge over a slab from $-L_s$ (deep in the grain) to $x_0$ (in the pore). The face in the grain carries $\psi j\to0$ for any bounded $j$, so the slab gains or loses water only through its pore face, and no vapor crosses into the grain. In steady state $\psi j$ is constant, equal to its grain-side value 0, so $j=0$ wherever $\psi>0$.

$$
\frac{d}{dt}\int_{-L_s}^{x_0}\psi\,w_p\,dx=(\psi j)\big|_{-L_s}-(\psi j)\big|_{x_0},\qquad (\psi j)\big|_{-L_s}\xrightarrow{L_s\to\infty}0
$$

*Uses:* S6, A3. *Operation:* integrate S6 over $(-L_s,x_0)$ and take $L_s\to\infty$. *Checked by:* `check_s8` in `scratch/check.py`: psi(-oo) = 0 ; psi(+oo) = 1; psi*j at the grain-side face, L->oo: 0; steady: psi*j = const = C; C fixed by grain side -> [0] ; so j = 0/psi = 0 in pore

### S9. Diffusivity in solver units

The solver carries $T$ in degrees C. parameters.json gives $D_v=D_{v0}(T/273.15)^{n_D}$ with $T$ in K, so the absolute temperature is $T+T_{abs0}$. The check reproduces the parameters.json value of $D_v$ at $-20$ C.

$$
D_v(T)=D_{v0}\left(\frac{T+T_{abs0}}{T_{abs0}}\right)^{n_D}
$$

*Uses:* given. *Operation:* substitute $T_K=T+T_{abs0}$ into the parameters.json law. *Checked by:* `check_units` in `scratch/check.py`: (T+T_abs0)/T_abs0 at T=-20 C: 0.92678 ; D_v0*ratio^n_D = 1.89795430011201e-05 vs parameters.json D_v 1.89795430011201e-05

### S10. Solver form F0 - div F1 = 0

Match S6 to the required form. Since the required form subtracts $\nabla\cdot\mathbf{F}_1$, $\mathbf{F}_1$ is minus the physical vapor flux $\mathbf{q}=\psi\mathbf{j}$. It has the units of a vapor mass flux, kg m$^{-2}$ s$^{-1}$. Expanding $F_0$ shows the phase-change exchange as the coefficient $\psi(\rho_i-\rho_v)$ of $\partial_t\phi$, inside the time derivative, so no source term remains.

$$
R=\underbrace{\partial_t\{\psi[\rho_i\phi+(1-\phi)\rho_v]\}}_{F_0}-\nabla\cdot\underbrace{\big[\psi(1-\phi)D_v(T)\nabla\rho_v\big]}_{\mathbf{F}_1=-\mathbf{q}}=0
$$

*Uses:* S6, S9. *Operation:* identify $F_0=\partial_t(\psi w_p)$ and $\mathbf{F}_1=-\psi\mathbf{j}$, then substitute S9. *Checked by:* `check_s9` in `scratch/check.py`: R - [d_t(psi w_p) + div(psi j)] = 0; F1 + psi*j = [0, 0, 0]; coefficient of d_t phi in F0: (rho_i - rho_v)*psi; coefficient of d_t rho_v in F0: -(phi - 1)*psi; units: all terms kg m^-3 s^-1: True; F1 units kg m^-2 s^-1

### S11. Exact conservation

Integrate $R$ over the domain $\Omega$. For any fields, $\int R$ equals the rate of change of total water minus the boundary flux. So for solutions, the water $\int\psi w_p$ changes only by flux through the outer boundary, and is constant for periodic or zero-flux boundaries. The check tests this identity with arbitrary 1D fields. A first version of the check compared both sides using fields that do not solve $R=0$. It was set up wrong and printed False; it was corrected to test the identity itself.

$$
\int_\Omega R\,dV=\frac{d}{dt}\int_\Omega\psi\,w_p\,dV-\oint_{\partial\Omega}\mathbf{F}_1\cdot\mathbf{n}\,dA
$$

*Uses:* S10. *Operation:* integrate $R$ over $\Omega$ and apply the divergence theorem. *Checked by:* `check_s9` in `scratch/check.py`: 1D periodic, arbitrary fields: int R = 1/160 ; d/dt int(psi w) - [F1] = 1/160 ; identity holds: True; so for solutions (R = 0) with periodic or zero-flux ends, d/dt int(psi w) = [F1] = 0

### S12. Reduction at psi = 1

Set $\psi\equiv1$. $R$ then equals the current model's dry water equation, Moure & Fu Eq. 14/32 with $\rho_{SE}=\rho_i$, exactly. The one difference is the time-scaling factor $\xi_v$ of Moure & Fu Eq. 26 (p. 5, moure_fu_2024-c034; equation, not quote-checked). It divides the vapor storage term, and it is not in the result. With $\xi_v\neq1$ the conserved quantity would be $\rho_i\phi+(1-\phi)\rho_v/\xi_v$, not the water mass.

$$
R\big|_{\psi=1}=\partial_t[\rho_i\phi+(1-\phi)\rho_v]-\nabla\cdot[(1-\phi)D_v\nabla\rho_v],\quad R\big|_{\psi=1}-R_{\mathrm{MF26}}=\frac{\xi_v-1}{\xi_v}\,\partial_t[(1-\phi)\rho_v]
$$

*Uses:* S10, S2. *Operation:* substitute $\psi=1$, $\nabla\psi=0$ and subtract Moure & Fu Eq. 14 (and Eq. 26). *Checked by:* `check_reduction` in `scratch/check.py`: R(psi=1) - MF Eq.14/32 (dry, xi_v = 1) = 0; R(psi=1) - MF Eq.26 (with xi_v) = -(xi_v - 1)*(phi*d_t rho_v + rho_v*d_t phi - d_t rho_v)/xi_v

## Result

$$
R=\partial_t\Big\{\psi\big[\rho_i\phi+(1-\phi)\rho_v\big]\Big\}-\nabla\cdot\Big[\psi(1-\phi)\,D_{v0}\Big(\frac{T+T_{abs0}}{T_{abs0}}\Big)^{n_D}\nabla\rho_v\Big]=0
$$

Graded SymPy form:

```
Derivative(psi(x, y, z)*(rho_i*phi(x, y, z, t) + (1 - phi(x, y, z, t))*rho_v(x, y, z, t)), t) - Derivative(psi(x, y, z)*(1 - phi(x, y, z, t))*D_v0*((T(x, y, z, t) + T_abs0)/T_abs0)**n_D*Derivative(rho_v(x, y, z, t), x), x) - Derivative(psi(x, y, z)*(1 - phi(x, y, z, t))*D_v0*((T(x, y, z, t) + T_abs0)/T_abs0)**n_D*Derivative(rho_v(x, y, z, t), y), y) - Derivative(psi(x, y, z)*(1 - phi(x, y, z, t))*D_v0*((T(x, y, z, t) + T_abs0)/T_abs0)**n_D*Derivative(rho_v(x, y, z, t), z), z)
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Moure & Fu vapor time scaling $\xi_v$ (Eq. 26) | Not a small term. It is a numerical acceleration that breaks the conservation of water mass when $\xi_v\neq1$ (S12). It is left out of the result because parameters.json gives no $\xi_v$; see questions. |
| Stefan flow (bulk gas motion driven by sublimation) in the vapor flux | The relative correction is of order $p_{vs}/p_{atm}$. From parameters.json, $p_{vs}=\rho_{vs}R_vT_0=99.2$ Pa, so $p_{vs}/p_{atm}=9.8\times10^{-4}$ (check_neglected). It is not part of the chosen model, so there is no term to keep. |
| Vapor storage compared with ice storage in $F_0$ | Kept in the result. Its relative size is $\rho_{vs}/\rho_i=9.2\times10^{-7}$ (check_neglected), but it is needed for exact conservation and for the $\rho_v$ equation to be non-degenerate in the gas. |
| Water adsorbed on grain surfaces, and Soret (thermal) diffusion of vapor | Neither is in the chosen model or in the current model, and the inputs give no parameter to estimate them. They are listed, not estimated. |
| Temperature dependence of $\rho_i$ | parameters.json gives a single constant $\rho_i$. A varying $\rho_i$ would need flow of ice, which the model excludes (A4). |

## Questions

- Degeneracy: where $\psi=0$ (grain) and where $\phi=1$ (ice), both $F_0$ and $\mathbf{F}_1$ lose their $\rho_v$ terms, so $\rho_v$ is undetermined there. The second case is already in the current model's form. Which regularization should model.json use? My suggestion is to add $(1-\psi)\partial_t\rho_v$ to $F_0$: it keeps conservation form and adds no parameter, but it stores a vapor amount of relative size about $\rho_v/\rho_i\sim10^{-6}$ that a contract-based water total would not count.
- Time scaling: the current model uses Moure & Fu time scaling (brief section 3), but parameters.json has no $\xi_v$. Should the water equation stay exact ($\xi_v=1$, as derived here), or should $\xi_v$ be supplied in parameters.json and put on the vapor storage term?
- Sign convention: the required form $F_0-\nabla\cdot\mathbf{F}_1=0$ makes $\mathbf{F}_1=\psi(1-\phi)D_v\nabla\rho_v$ the negative of the physical vapor mass flux $\mathbf{q}$. Please confirm that the tests read $-\mathbf{F}_1$ as the flux, or tell me which sign they expect.
- I could not read the current C code, so the reduction at $\psi=1$ is checked against Moure & Fu Eqs. 14, 26 and 32 as the claims describe them, not against src/.

