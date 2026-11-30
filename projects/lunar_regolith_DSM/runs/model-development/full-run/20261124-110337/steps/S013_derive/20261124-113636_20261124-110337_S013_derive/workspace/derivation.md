# 20261124-110337_S013_derive

Run `20261124-113636_20261124-110337_S013_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Derive one equation of chosen candidate C: the water (vapor plus ice) mass balance with the fixed grain field psi. It is written per unit volume (kg m^-3 s^-1), in the conservation form of brief section 6, and its F1 is the vapor mass flux in kg m^-2 s^-1. Show in small graded steps: (1) the volume fractions of ice, gas and grain in terms of the phase field and psi, consistent with the output contract of section 7; (2) how the vapor diffusion flux is confined to the gas, with zero flux through the grain surface; (3) how the ice production term moves water between ice and vapor so that total water is conserved exactly by the continuous equations; (4) the reduction at psi = 1 to the current Kaempfer & Plapp / Moure & Fu vapor equation, stating any differences. Use only parameters from parameters.json and the solver's eps; cite claim IDs and equation numbers and pages, marked 'equation, not quote-checked'. Record every doubt as a question.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen model (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...). Declare every symbol and function you use in symbols, with units and a typical SI value at -20 C; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example phi(x, y, z, t).

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\psi(x,y,z)$ | given fixed grain field, 1 in pore space, 0 in grain; independent of time | 1 | 1 | introduced |
| $\phi$ | ice fraction of the pore space (1 ice, 0 gas), unknown field phi(x,y,z,t) | 1 | 0.5 | introduced |
| $\rho_v$ | water vapor mass density in the gas, unknown field rho_v(x,y,z,t) | $\mathrm{kg\,m^{-3}}$ | 0.000849 | introduced |
| $T$ | temperature, unknown field T(x,y,z,t), in degrees C as in the solver | $\mathrm{degC}$ | -20 | introduced |
| $\rho_i$ | density of ice (parameters.json rho_i) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $D_v(T)$ | vapor diffusivity in air at 1 atm, D_v(T) = D_v0 ((T+T_abs0)/T_abs0)^n_D with T in degrees C (parameters.json D_v0, D_exp, T_abs0) | $\mathrm{m^{2}\,s^{-1}}$ | 1.9e-05 | introduced |
| $D_{v0}$ | vapor diffusivity in air at 273.15 K (parameters.json D_v0) | $\mathrm{m^{2}\,s^{-1}}$ | 2.18e-05 | introduced |
| $n_D$ | temperature exponent of D_v (parameters.json D_exp) | 1 | 1.81 | introduced |
| $T_{abs0}$ | 0 degrees C in kelvin (parameters.json T_abs0) | $\mathrm{K}$ | 273 | introduced |
| $f_{ice}$ | ice volume fraction (output contract) | 1 | 0.5 | introduced |
| $f_{gas}$ | gas volume fraction (output contract) | 1 | 0.5 | introduced |
| $f_{grain}$ | grain volume fraction, 1 - psi | 1 | 0 | introduced |
| $W$ | total water (ice plus vapor) mass per unit total volume | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $\mathbf{j}$ | vapor mass flux per unit gas cross-section (Fick's law in air) | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 0.0001 | introduced |
| $\mathbf{J}$ | vapor mass flux per unit total cross-section, J = -psi(1-phi) D_v grad rho_v | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 5e-05 | introduced |
| $F_1$ | solver flux of the water equation, F_1 = -J = psi(1-phi) D_v grad rho_v | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 5e-05 | introduced |
| $\dot m$ | ice production rate per unit total volume (vapor to ice), psi rho_i d phi/dt | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 0.001 | introduced |
| $R_w$ | residual of the total water equation | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 0 | introduced |
| $R_{vap}$ | residual of the vapor balance | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 0 | introduced |
| $R_{ice}$ | residual of the ice balance | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 0 | introduced |
| $\hat{\mathbf{n}}_g$ | unit normal of the grain surface pointing from pore into grain, -grad psi/\|grad psi\| | 1 | 1 | introduced |
| $\phi_a$ | Moure & Fu air phase fraction; here 1 - phi | 1 | 0.5 | introduced |
| $\rho_{SE}$ | Moure & Fu density interpolation in the vapor source (Eq. 17); equals rho_i without liquid water | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $\xi_v$ | Moure & Fu time-scaling factor of the vapor equation (Eq. 26); not in parameters.json | 1 | 1 | introduced |
| $\phi_{KP}$ | Kaempfer & Plapp phase field (+1 ice, -1 air), phi_KP = 2 phi - 1 | 1 | 0 | introduced |
| $u$ | Kaempfer & Plapp dimensionless water field (Eq. 32) | 1 | 1e-07 | introduced |
| $D(\phi_{KP})$ | Kaempfer & Plapp diffusivity D_v (1-phi_KP)/2 (Eq. 29) | $\mathrm{m^{2}\,s^{-1}}$ | 1e-05 | introduced |
| $\rho_{vs}(T_0)$ | saturation vapor density over flat ice at T_0 (parameters.json rho_vs); only a constant shift in step S11 | $\mathrm{kg\,m^{-3}}$ | 0.000849 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm, around $-20\,^\circ$C; vapor moves by Fickian diffusion in still air with $D_v(T)$ from parameters.json (work order assumption, brief section 4).
- **A2.** A2: Inside the diffuse layers, the cross-sectional area fraction of gas equals its volume fraction $\psi(1-\phi)$, so the effective flux is $f_{gas}\mathbf{j}$ (smoothed-boundary / volume-averaging closure, as in Moure & Fu Eq. 14 and Chadwick Eq. 16).
- **A3.** A3: Grains are impermeable to vapor and hold no water: $\hat{\mathbf{n}}_g\cdot\mathbf{j}=0$ on the grain surface (brief section 4); ice carries no vapor flux.
- **A4.** A4: $\psi$ is fixed in time, $\partial_t\psi=0$ (brief section 4); ice and its density $\rho_i$ are immobile and constant.
- **A5.** A5: For the comparison with Kaempfer & Plapp only: in the gas $\rho_i u=\rho_v-\rho_{vs}(T_0)$, a reading of their Eq. 32 whose $\rho(\phi)$ and $\rho_{eq}$ are not in the claims.

## Derivation

### S1. Volume fractions

The output contract (brief section 7) fixes the grain fraction at $1-\psi$. Candidate C (S012 choice.json) splits the pore space $\psi$ into ice and gas by $\phi$. The three fractions sum to 1, and the round trip $\psi = f_{ice}+f_{gas}$, $\phi = f_{ice}/(f_{ice}+f_{gas})$ is exact wherever $\psi>0$.

$$
f_{ice}=\psi\phi,\quad f_{gas}=\psi(1-\phi),\quad f_{grain}=1-\psi,\quad f_{ice}+f_{gas}+f_{grain}=1
$$

*Uses:* given. *Operation:* definition from the contract and the chosen candidate. *Checked by:* `check_s1` in `scratch/check.py`: S1: f_ice+f_gas+f_grain = 1; round trip psi = f_ice+f_gas, phi = f_ice/(f_ice+f_gas) exact (psi>0)

### S2. Water content per unit volume

Ice carries $\rho_i$ per unit ice volume and gas carries $\rho_v$ per unit gas volume. The grain carries no water (it is impermeable, brief section 4). Weighting by the fractions of S1 gives the stored water per unit total volume.

$$
W=\rho_i f_{ice}+\rho_v f_{gas}=\psi\big(\rho_i\phi+(1-\phi)\rho_v\big)
$$

*Uses:* S1, given. *Operation:* sum of phase densities times volume fractions. *Checked by:* `check_s2` in `scratch/check.py`: S2: W limits gas->rho_v, ice->rho_i, grain->0; units kilogram / meter ** 3

### S3. Vapor flux confined to the gas

Vapor moves only by Fick diffusion in air, $\mathbf{j}=-D_v(T)\nabla\rho_v$ (parameters.json D_v0, defined_by; Kaempfer & Plapp 2009 Eq. 5, p. 5, kaempfer_plapp_2009-c001, equation, not quote-checked). Ice and grain carry no vapor flux. With the area fraction of a cut taken equal to the volume fraction of the gas (A2), the flux per unit total area is the gas fraction times $\mathbf{j}$. Moure & Fu weight their flux by $\phi_a$ in the same way (Eq. 14, p. 4, moure_fu_2024-c012, equation, not quote-checked).

$$
\mathbf{J}=f_{gas}\,\mathbf{j}=-\psi(1-\phi)D_v(T)\nabla\rho_v
$$

*Uses:* S1, A2, given. *Operation:* multiply the Fick flux by the gas volume fraction. *Checked by:* `check_s3` in `scratch/check.py`: S3: J = -psi(1-phi) D_v grad rho_v has units kilogram / meter ** 2 / second

### S4. Zero flux through the grain surface (smoothed boundary)

In the pore, mass balance is $\partial_t m=-\nabla\cdot\mathbf{j}$ with $\hat{\mathbf{n}}_g\cdot\mathbf{j}=0$ on the grain. Multiply by $\psi$ and use the product rule. Because $\nabla\psi=-|\nabla\psi|\hat{\mathbf{n}}_g$ is nonzero only at the grain surface, the no-flux condition removes the term $\mathbf{j}\cdot\nabla\psi$. The condition is thus built into $\nabla\cdot(\psi\,\cdot)$, as in Chadwick et al. 2018 Eq. 16, p. 5 (chadwick_2018_c8fb-c003, equation, not quote-checked), but without dividing by $\psi$.

$$
\psi\nabla\cdot\mathbf{j}=\nabla\cdot(\psi\mathbf{j})-\mathbf{j}\cdot\nabla\psi=\nabla\cdot(\psi\mathbf{j})+|\nabla\psi|\,\hat{\mathbf{n}}_g\cdot\mathbf{j}=\nabla\cdot(\psi\mathbf{j})
$$

*Uses:* S3, A3. *Operation:* multiply by psi, product rule, substitute the no-flux condition. *Checked by:* `check_s4` in `scratch/check.py`: S4: psi div j = div(psi j) - j.grad psi (identity); with j.grad psi = 0, psi div j = div(psi j)

### S5. Diffuse version: flux vanishes inside the grain

In the diffuse form, the flux $\psi(1-\phi)D_v\nabla\rho_v$ carries the factor $\psi$, so it goes to zero across the grain surface whatever $\nabla\rho_v$ is there. The divergence theorem over any region whose boundary lies in the grain ($\psi=0$) then gives zero net vapor flux into the grain. The check is a 1D sample with a logistic $\psi$ of width $\epsilon$ (parameters.json) and an arbitrary $\rho_v$. It is an illustration, not a proof.

$$
\oint_{\partial V\subset\{\psi=0\}}\psi(1-\phi)D_v\nabla\rho_v\cdot\hat{\mathbf{n}}\,dS=0
$$

*Uses:* S3, S4. *Operation:* evaluate the flux where psi = 0 (divergence theorem). *Checked by:* `check_s5` in `scratch/check.py`: S5: |F1| at x = -20 um (pore) = 6.706e-05, at x = +20 um (grain) = 5.102e-15 kg m^-2 s^-1

### S6. Separate vapor and ice balances with an exchange term

Ice is immobile and changes only by deposition or sublimation. Its stored mass $\psi\rho_i\phi$ therefore changes at rate $\dot m=\psi\rho_i\partial_t\phi$, since $\partial_t\psi=0$ (A4). The same $\dot m$ leaves the vapor balance (stored $\psi(1-\phi)\rho_v$, flux from S3 and S4). This is the $\rho_{SE}\partial_t\phi_a$ source of Moure & Fu Eq. 14 (p. 4, equation, not quote-checked) with $\rho_{SE}=\rho_i$, as their Eq. 17 gives (p. 4, moure_fu_2024-c014, equation, not quote-checked) when no liquid water is present.

$$
R_{vap}=\partial_t[\psi(1-\phi)\rho_v]-\nabla\cdot[\psi(1-\phi)D_v\nabla\rho_v]+\dot m,\qquad R_{ice}=\partial_t[\psi\rho_i\phi]-\dot m,\qquad \dot m=\psi\rho_i\partial_t\phi
$$

*Uses:* S2, S4, A4, given. *Operation:* write the ice balance and the vapor balance with the exchange term. *Checked by:* `check_s6` in `scratch/check.py`: S6: R_vapor + R_ice - R_total = 0 exactly; mdot units kilogram / meter ** 3 / second

### S7. Total water equation in conservation form

Add the two balances of S6. The exchange term $\dot m$ cancels identically, so the total water obeys a pure conservation law with stored density $W$ (S2). In the solver form $F_0-\nabla\cdot F_1=0$, this gives $F_0=\partial_tW$ and $F_1=\psi(1-\phi)D_v\nabla\rho_v=-\mathbf{J}$, a vapor mass flux in kg m$^{-2}$ s$^{-1}$ (sign: see questions).

$$
R_w=R_{vap}+R_{ice}=\partial_t\big[\psi(\rho_i\phi+(1-\phi)\rho_v)\big]-\nabla\cdot\big[\psi(1-\phi)D_v(T)\nabla\rho_v\big]=0
$$

*Uses:* S6, S2. *Operation:* add R_vap and R_ice. *Checked by:* `check_s6` in `scratch/check.py`: S6: R_vapor + R_ice - R_total = 0 exactly; mdot units kilogram / meter ** 3 / second

### S8. Expanded storage term for the solver

The solver needs $F_0$ in $u$ and $\partial_t u$. Expand the time derivative of S7 with the product rule, using $\partial_t\psi=0$. The coefficient of $\partial_t\phi$ is $\psi(\rho_i-\rho_v)$, the exact Stefan factor of Kaempfer & Plapp Eq. 6 (p. 5, kaempfer_plapp_2009-c002, equation, not quote-checked) before their approximation $\rho_i-\rho_v\cong\rho_i$. All four terms have units kg m$^{-3}$ s$^{-1}$.

$$
R_w=\psi(\rho_i-\rho_v)\partial_t\phi+\psi(1-\phi)\partial_t\rho_v-\nabla\cdot\big[\psi(1-\phi)D_v(T)\nabla\rho_v\big]
$$

*Uses:* S7, A4. *Operation:* product rule on the time derivative. *Checked by:* `check_s8` in `scratch/check.py`: S8: product rule (dpsi/dt = 0) gives expanded R; all 4 terms in kilogram / meter ** 3 / second

### S9. Exact global water conservation

Integrate S7 over the domain and use the divergence theorem. Total water changes only through the boundary flux, so with no-flux or periodic outer boundaries it is constant. This holds for any $\phi$ equation, because the exchange term cancelled in S7. The check uses a periodic 1D cell with arbitrary smooth $\psi$, $\phi$, $\rho_v$, $T$ and $D_v(T)$.

$$
\frac{d}{dt}\int_\Omega W\,dV=\oint_{\partial\Omega}\psi(1-\phi)D_v\nabla\rho_v\cdot\hat{\mathbf{n}}\,dS=0\ \text{(periodic or no-flux)}
$$

*Uses:* S7. *Operation:* integrate over the domain, divergence theorem. *Checked by:* `check_s9` in `scratch/check.py`: S9: integral over a periodic cell of div F1 = 0 => d/dt int W dx = 0

### S10. Reduction at psi = 1 to Moure & Fu

Set $\psi=1$ and substitute $\phi_a=1-\phi$, $\rho_{SE}=\rho_i$. S8 is then identical to the Moure & Fu vapor equation (Eq. 14, p. 4, moure_fu_2024-c012; dry form Eq. 32, p. 8, moure_fu_2024-c032; equations, not quote-checked) with $\xi_v=1$. Their time scaling $\xi_v$ (Eq. 26, p. 5, moure_fu_2024-c024) is not included: it multiplies only the storage term, so for $\xi_v\neq1$ water would not be conserved in transients (question below).

$$
R_w\big|_{\psi=1}=\partial_t(\phi_a\rho_v)-\nabla\cdot[\phi_aD_v(T)\nabla\rho_v]-\rho_{SE}\partial_t\phi_a,\quad \phi_a=1-\phi,\ \rho_{SE}=\rho_i
$$

*Uses:* S8. *Operation:* substitute psi = 1, phi_a = 1 - phi, rho_SE = rho_i. *Checked by:* `check_s10` in `scratch/check.py`: S10: R(psi=1) - [M&F Eq.14 with phi_a = 1-phi, rho_SE = rho_i] = 0

### S11. Comparison at psi = 1 with Kaempfer & Plapp Eq. 35

Substitute into K&P Eq. 35 (p. 7, kaempfer_plapp_2009-c014, equation, not quote-checked): $\phi_{KP}=2\phi-1$, which makes $D(\phi_{KP})=D_v(1-\phi)$ (Eq. 29, p. 7, kaempfer_plapp_2009-c010) and $-\tfrac12\partial_t\phi_{KP}=-\partial_t\phi$. Also take $\rho_iu=\rho_v-\rho_{vs}(T_0)$ (A5). The difference is $-\partial_t(\phi\rho_v)$: K&P store vapor in the whole volume, ice included, and use the Stefan factor $\rho_i$ instead of $\rho_i-\rho_v$. At a moving front the extra term is relative size $\rho_{vs}/\rho_i\approx9.2\times10^{-7}$ in the $\partial_t\phi$ part. K&P also take $D_v$ constant (Eq. 5), whereas here $D_v(T)$.

$$
R_w\big|_{\psi=1}-\rho_i\Big[\partial_tu-\nabla\cdot(D(\phi_{KP})\nabla u)+\tfrac12\partial_t\phi_{KP}\Big]=-\partial_t(\phi\rho_v)
$$

*Uses:* S10, A5. *Operation:* substitute the K&P variables and subtract rho_i times the K&P residual. *Checked by:* `check_s11` in `scratch/check.py`: S11: R(psi=1) - rho_i*[K&P Eq.35 residual] = -phi*Derivative(rho_v, t) - rho_v*Derivative(phi, t); rho_vs/rho_i = 9.235e-07

### S12. Diffusivity from parameters.json, T in degrees C

$D_v(T)$ is the law given in parameters.json (D_v0, defined_by), with the solver's $T$ in degrees C converted by $T_{abs0}$. At $-20\,^\circ$C it reproduces the tabulated D_v. No other physical number enters the equation except $\rho_i$.

$$
D_v(T)=D_{v0}\left(\frac{T+T_{abs0}}{T_{abs0}}\right)^{n_D}
$$

*Uses:* given, A1. *Operation:* substitute the parameter law, with T converted to kelvin. *Checked by:* `check_s12` in `scratch/check.py`: S12: D_v(-20 C) = 1.897954e-05 vs parameters.json D_v = 1.897954e-05

## Result

$$
R_w = \psi(\rho_i-\rho_v)\,\partial_t\phi + \psi(1-\phi)\,\partial_t\rho_v - \nabla\cdot\big[\psi(1-\phi)\,D_v(T)\,\nabla\rho_v\big] = \partial_t\big[\psi(\rho_i\phi+(1-\phi)\rho_v)\big] - \nabla\cdot F_1 = 0,\quad F_1=\psi(1-\phi)D_v(T)\nabla\rho_v=-J
$$

Graded SymPy form:

```
psi(x, y, z)*(rho_i - rho_v(x, y, z, t))*Derivative(phi(x, y, z, t), t) + psi(x, y, z)*(1 - phi(x, y, z, t))*Derivative(rho_v(x, y, z, t), t) - Derivative(psi(x, y, z)*(1 - phi(x, y, z, t))*D_v(T(x, y, z, t))*Derivative(rho_v(x, y, z, t), x), x) - Derivative(psi(x, y, z)*(1 - phi(x, y, z, t))*D_v(T(x, y, z, t))*Derivative(rho_v(x, y, z, t), y), y) - Derivative(psi(x, y, z)*(1 - phi(x, y, z, t))*D_v(T(x, y, z, t))*Derivative(rho_v(x, y, z, t), z), z)
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Stefan (convective) flow of the gas driven by sublimation and deposition, and the non-dilute correction to Fick's law | Relative size about $p_{vs}/p_{atm}\sim10^{-3}$ at $-20\,^\circ$C ($\rho_{vs}/\rho_a=6.3\times10^{-4}$ from parameters.json). Brief section 4 has diffusion in still air. |
| Knudsen-regime correction to $D_v$ in narrow gaps | The mean free path of air at 1 atm is about 0.07 $\mu$m against pore gaps of order 1 to 100 $\mu$m, so Kn $\lesssim10^{-1}$ in the narrowest neck and $\sim10^{-3}$ typically. Not in parameters.json. |
| Vapor term $\rho_v\partial_t\phi$ relative to $\rho_i\partial_t\phi$ | Kept in the result (exact Stefan factor $\rho_i-\rho_v$); its relative size is $\rho_{vs}/\rho_i\approx9.2\times10^{-7}$. Listed because the current model drops it. |
| Adsorption of water on grain surfaces, and water inside the grain | The brief makes grains impermeable and inert. No parameter is available. |
| Thermal diffusion (Soret) of vapor and thermal expansion of ice | Soret flux is of order $10^{-2}$ of Fick's flux for a few K/mm gradients; ice expansion is about $5\times10^{-5}$ K$^{-1}$. Neither is in parameters.json or the brief. |
| Moure & Fu time scaling $\xi_v$ | Not included. It is a numerical acceleration, not physics, and with $\xi_v\neq1$ water is not conserved in transients (question below). |

## Questions

- {'text': 'Sign of $F_1$: with the solver form $F_0-\\nabla\\cdot F_1=0$ and $F_0=\\partial_tW$, the result has $F_1=\\psi(1-\\phi)D_v\\nabla\\rho_v=-\\mathbf{J}$, which is minus the physical vapor mass flux $\\mathbf{J}$. Do the locked tests read $F_1$ as the physical flux, which would need $F_0=-\\partial_tW$ and $F_1=\\mathbf{J}$, or only require its units?', 'to': 'foreman'}
- {'text': 'Degeneracy: the residual vanishes identically where $\\psi=0$ (grain), and where $\\phi=1$ (ice) only $\\psi(\\rho_i-\\rho_v)\\partial_t\\phi$ remains, so $\\rho_v$ is undetermined there and the Jacobian is singular. Moure & Fu Eq. 14 has the same feature at $\\phi_a=0$; the Kaempfer & Plapp form keeps $\\partial_t\\rho_v$ everywhere. Which regularization is chosen: a floor on the gas fraction, a small extra storage $\\partial_t\\rho_v$ times a number not in parameters.json, or relaxation of $\\rho_v$ to $\\rho_{vs}(T)$ outside the gas? Each one breaks exact conservation unless written as a separate conserved term. This is the same open question as in S012.', 'to': 'foreman'}
- {'text': "Does the current code's vapor equation use Moure & Fu's time scaling $\\xi_v\\neq1$ (Eq. 26)? If so, the reduction at $\\psi=1$ differs by that factor on the storage term. This derivation sets $\\xi_v=1$ so that water is conserved exactly, as criterion 2 requires; the factor is also not in parameters.json.", 'to': 'foreman'}
- {'text': 'The comparison with Kaempfer & Plapp Eq. 35 (step S11) assumes $\\rho_iu=\\rho_v-\\rho_{vs}(T_0)$ in the gas. Their Eq. 32 definitions of $\\rho(\\phi)$ and $\\rho_{eq}(\\phi,T_0)$ are not in the claims, and claim c031 failed the quote check. Should a reading step fetch Eq. 32 (p. 7) so that the stated difference $-\\partial_t(\\phi\\rho_v)$ can be confirmed?', 'to': 'foreman'}
- {'text': '$\\psi$ is written as $\\psi(x,y,z)$, without $t$, so that $\\partial_t\\psi=0$ holds by construction and the expanded and conservation forms agree. Is this acceptable for model.json, given that the brief says fields are functions of $(x,y,z,t)$?', 'to': 'foreman'}
- {'text': "Step S3 equates the gas area fraction with the volume fraction inside the diffuse layers (A2). This gives the right sharp-interface limit, but the effective flux within a few $\\epsilon$ of the contact line is 'consistent, not validated' (brief section 13). Is that label acceptable?", 'to': 'foreman'}

