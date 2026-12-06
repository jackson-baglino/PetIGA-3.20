# 20261123-224245_S015_derive

Run `20261123-233440_20261123-224245_S015_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Derive the energy equation of the chosen smoothed-boundary model (choice.json from S012), and nothing else. Use the water equation of S014 for the phase-change source, so that water and energy stay consistent. Steps: (1) Write the heat capacity per unit volume as the volume-fraction sum of rho*c for ice (psi*phi), gas (psi*(1-phi)) and grain (1-psi), as brief section 4 requires. (2) Write the conductivity as a blend of the three phases' conductivities, weighted the same way; ice, gas and grain each have their own value. (3) Add the latent heat released or absorbed by the change in ice, consistent with the S014 water equation. Write it so that total energy, sensible plus latent, is in exact conservation form. (4) End with F0 - div F1 = 0 per unit volume (J m^-3 s^-1). F1 is the heat flux (W m^-2), and the temperature field is named T (degrees C). (5) Show the reduction at psi = 1. State the difference from the current model's product of blended density and blended specific heat as a known difference, and do not reproduce it. Write each physical coefficient as one named parameter from parameters.json. Use no power law with a symbolic exponent. Use no numbers from memory. Cite claim IDs, or give the printed equation number and page marked 'equation, not quote-checked'. Name each parameter that parameters.json must supply, and flag any that may be missing, such as the grain's rho*c and conductivity.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen model (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...). Declare every symbol and function you use in symbols, with units and a typical SI value at -20 C; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example phi(x, y, z, t).

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\phi$ | ice fraction of the pore space, phi(x, y, z, t); 1 in ice, 0 in gas (choice.json, S014) | 1 | 0.5 | introduced |
| $\psi$ | fixed grain field psi(x, y, z): 1 in pore, 0 in grain; time-independent | 1 | 1 | introduced |
| $T$ | temperature T(x, y, z, t) in degrees C (solver convention); defined in ice, gas and grain | $\mathrm{degC}$ | -20 | introduced |
| $\rho_v$ | vapor density in the gas, rho_v(x, y, z, t) (used only in the S014 consistency step S8) | $\mathrm{kg\,m^{-3}}$ | 0.00085 | introduced |
| $\rho_i$ | density of ice (parameters.json rho_i) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $C_i$ | volumetric heat capacity of ice rho_i c_i (parameters.json C_i) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.8e+06 | introduced |
| $C_a$ | volumetric heat capacity of air rho_a c_a (parameters.json C_a) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.4e+03 | introduced |
| $C_g$ | volumetric heat capacity of the grain material (parameters.json C_g; user value, unverified) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 2.44e+06 | introduced |
| $k_i$ | thermal conductivity of ice (parameters.json k_i) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 2.29 | introduced |
| $k_a$ | thermal conductivity of air (parameters.json k_a) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 0.02 | introduced |
| $k_g$ | thermal conductivity of the grain material (parameters.json k_g; user value, unverified) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.7 | introduced |
| $L$ | latent heat of sublimation (parameters.json L_sub), taken as its value at T_0 (A3) | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $T_0$ | reference temperature (parameters.json T0) | $\mathrm{K}$ | 253 | introduced |
| $T_{abs0}$ | 0 degrees C in kelvin (parameters.json T_abs0) | $\mathrm{K}$ | 273 | introduced |
| $T_r$ | reference temperature of the enthalpy, in degrees C: T_r = T_0 - T_{abs0} (intermediate) | $\mathrm{degC}$ | -20 | introduced |
| $D_v$ | vapor diffusivity in air (parameters.json D_v); appears only in the S014 consistency step S8 | $\mathrm{m^{2}\,s^{-1}}$ | 1.9e-05 | introduced |
| $\rho_a$ | density of air (parameters.json rho_a); used only to state the known difference from the current model | $\mathrm{kg\,m^{-3}}$ | 1.34 | introduced |
| $c_i$ | specific heat of ice, C_i/rho_i (only for the known difference) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 1.96e+03 | introduced |
| $c_a$ | specific heat of air, C_a/rho_a (only for the known difference) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 1.04e+03 | introduced |
| $C(\phi,\psi)$ | volumetric heat capacity, volume-fraction sum of rho*c | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 9.01e+05 | introduced |
| $k(\phi,\psi)$ | blended thermal conductivity | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.15 | introduced |
| $E$ | total energy (enthalpy) density, sensible plus latent, relative to ice-free gas and grain at T_r (intermediate) | $\mathrm{J\,m^{-3}}$ | -1.3e+09 | introduced |
| $\mathbf{q}$ | physical conductive heat flux -k grad T (intermediate) | $\mathrm{W\,m^{-2}}$ | 5 | introduced |
| $F_0$ | time term of the energy equation, d_t E | $\mathrm{J\,m^{-3}\,s^{-1}}$ | 1e+03 | introduced |
| $\mathbf{F}_1$ | flux term of the energy equation, k grad T = -q | $\mathrm{W\,m^{-2}}$ | 5 | introduced |
| $R$ | residual of the energy equation, F_0 - div F_1 | $\mathrm{J\,m^{-3}\,s^{-1}}$ | 0 | introduced |
| $w$ | total water per unit volume of S014, psi[rho_i phi + (1-phi) rho_v] | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $R_w$ | residual of the S014 water equation | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 0 | introduced |
| $\mathbf{F}_{1w}$ | S014 water flux term psi(1-phi) D_v grad rho_v | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $E_A$ | total energy density with vapor as the latent-heat carrier, E + L w (intermediate) | $\mathrm{J\,m^{-3}}$ | 1.2e+03 | introduced |
| $R_A$ | energy residual written with E_A and flux k grad T + L F_1w | $\mathrm{J\,m^{-3}\,s^{-1}}$ | 0 | introduced |
| $\Omega$ | computational domain, grains included | $\mathrm{m^{3}}$ | 1e-12 | introduced |
| $\mathbf{n}$ | outward unit normal on the domain boundary | 1 | 1 | introduced |
| $\bar\rho(\phi)$ | Moure & Fu blended density phi rho_i + (1-phi) rho_a (current model) | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $\bar c_p(\phi)$ | Moure & Fu blended specific heat phi c_i + (1-phi) c_a (current model) | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 1.5e+03 | introduced |
| $\xi_T$ | Moure & Fu time-scaling factor of the energy equation (Eq. 31); not in parameters.json | 1 | 1 | introduced |
| $R_{MF}$ | residual of Moure & Fu Eq. 31 with xi_T = 1, phi_a = 1-phi (current model's energy equation) | $\mathrm{J\,m^{-3}\,s^{-1}}$ | 0 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm, about $-20\,^\circ$C (work order, brief section 4). Enthalpy at constant pressure is the stored energy, and each $C$ is a constant-pressure $\rho c$.
- **A2.** A2: The grain field $\psi$ is fixed in time ($\partial_t\psi=0$), and grains conduct heat with their own $k_g$ and $C_g$ (brief section 4).
- **A3.** A3: $L$ (parameters.json L_sub, given with no temperature) is the latent heat of sublimation at $T_0$, so the enthalpy reference is $T_r=T_0-T_{abs0}=-20\,^\circ$C. With this choice the latent heat per unit ice fraction is exactly $\rho_iL\psi$ at $T_0$, as in the current model.
- **A4.** A4: The current model's energy equation is Moure & Fu Eq. 31 (claim moure_fu_2024-c024, printed Eq. 31, page 8; equation, not quote-checked) with $\xi_T=1$, $\phi_a=1-\phi$, and $\bar\rho$, $\bar c_p$, $K$ the phase-weighted averages of Eq. 13 (claim moure_fu_2024-c008). I did not see the current code.

## Derivation

### S1. Three volume fractions

In the chosen model (choice.json, candidate B) the ice volume fraction is $\psi\phi$, the gas fraction $\psi(1-\phi)$ and the grain fraction $1-\psi$. They sum to one, so they can serve as weights for the phase properties.

$$
\psi\phi+\psi(1-\phi)+(1-\psi)=1
$$

*Uses:* given. *Operation:* sum of the volume fractions from choice.json. *Checked by:* `check_s1` in `scratch/check.py`: S1: ice + gas + grain fractions = 1

### S2. Heat capacity per unit volume

Brief section 4 asks for the volume-fraction sum of the phases' $\rho c$. Each $\rho c$ is one parameter of parameters.json: $C_i$, $C_a$, $C_g$. The sum reduces to each pure value in the bulk phases.

$$
C(\phi,\psi)=\psi\phi\,C_i+\psi(1-\phi)\,C_a+(1-\psi)\,C_g\quad[\mathrm{J\,m^{-3}\,K^{-1}}]
$$

*Uses:* S1, given. *Operation:* weight $C_i$, $C_a$, $C_g$ by the S1 fractions and add. *Checked by:* `check_s2` in `scratch/check.py`: S2: units of C terms all joule / kelvin / meter ** 3, same: True; C(1,1)=C_i, C(1,0)=C_a, C(0,0)=C_g; C(psi=1, phi=1/2) = 901320.002 J m^-3 K^-1

### S3. Blended conductivity

The work order asks for a blend of the three conductivities with the same weights. At $\psi=1$ this is the phase-weighted average $K(\bar\phi)$ of Moure & Fu Eq. 13 (claim moure_fu_2024-c008, condition on page 4).

$$
k(\phi,\psi)=\psi\phi\,k_i+\psi(1-\phi)\,k_a+(1-\psi)\,k_g\quad[\mathrm{W\,m^{-1}\,K^{-1}}]
$$

*Uses:* S1, given. *Operation:* weight $k_i$, $k_a$, $k_g$ by the S1 fractions and add. *Checked by:* `check_s3` in `scratch/check.py`: S3: units of k terms all watt / kelvin / meter, same: True; k(1,1)=k_i, k(1,0)=k_a, k(0,0)=k_g

### S4. Total energy density, sensible plus latent

Take the enthalpy of each phase relative to its state at $T_r=T_0-T_{abs0}$ ($-20\,^\circ$C). Ice carries an extra $-L$ per kg, because it sits $L$ below vapor. The ice mass per unit volume, $\rho_i\psi\phi$, is the same ice storage as in the S014 water equation. This is what makes water and energy consistent. $T+T_{abs0}-T_0=T-T_r$ is a temperature difference in K.

$$
E=C(\phi,\psi)\,(T+T_{abs0}-T_0)-\rho_i L\,\psi\phi\quad[\mathrm{J\,m^{-3}}]
$$

*Uses:* S2, A2, A3. *Operation:* sum of phase enthalpies per unit volume. *Checked by:* `check_s4` in `scratch/check.py`: S4: units sensible C*(T-T_r): joule / meter ** 3 ; latent: joule / meter ** 3 ; same: True; T_r = -20.0 degC; -dE/dphi at T = T_r: L_sub*rho_i*psi

### S5. Local energy balance

For any fixed control volume, the change of $\int E$ equals minus the conductive heat flux $\mathbf{q}=-k\nabla T$ (Fourier's law) out through its surface. The divergence theorem, applied to an arbitrary volume, gives the local balance. No source term appears: phase change only moves energy between the sensible and latent parts of $E$.

$$
\partial_t E+\nabla\cdot\mathbf{q}=0,\qquad \mathbf{q}=-k(\phi,\psi)\nabla T\quad[\mathrm{W\,m^{-2}}]
$$

*Uses:* S4, S3. *Operation:* integral balance over a fixed volume, divergence theorem, localize. *Checked by:* `check_s5` in `scratch/check.py`: S5: (d/dt int e + q(l) - q(0)) - int (e_t + q_s) = 0 ; units of q = -k grad T: watt / meter ** 2

### S6. Solver form F0 - div F1 = 0

Set $F_0=\partial_t E$ and $\mathbf{F}_1=-\mathbf{q}=k\nabla T$, so that S5 reads $F_0-\nabla\cdot\mathbf{F}_1=0$ per unit volume (brief section 6). As in S014, $\mathbf{F}_1$ has the units of the heat flux, and the physical heat flux is $-\mathbf{F}_1$. $F_0$ is a pure time derivative of $E$, so the equation is in exact conservation form.

$$
R=\partial_t\big\{C(\phi,\psi)(T+T_{abs0}-T_0)-\rho_iL\psi\phi\big\}-\nabla\cdot\big[k(\phi,\psi)\nabla T\big]=0
$$

*Uses:* S5. *Operation:* substitute S4 and S3 into S5; name $F_0$ and $\mathbf{F}_1$. *Checked by:* `check_s6` in `scratch/check.py`: S6: F0 units joule / meter ** 3 / second (both parts); F1 units watt / meter ** 2; div F1 units joule / meter ** 3 / second; all residual terms same dimension: True

### S7. Expanded time term

For the solver and for comparison, expand $F_0$ by the product rule with $\partial_t\psi=0$ (A2). Three terms appear: the sensible storage $C\partial_tT$, the latent heat $-\rho_iL\psi\partial_t\phi$ (heat released when ice grows), and a term that is zero at $T=T_r$. That third term comes from $C$ changing as ice replaces gas; its size relative to the latent term is $0.069\,\%$ per K away from $T_0$.

$$
F_0=C(\phi,\psi)\,\partial_tT+(T+T_{abs0}-T_0)\,\psi(C_i-C_a)\,\partial_t\phi-\rho_iL\,\psi\,\partial_t\phi
$$

*Uses:* S6, A2. *Operation:* product rule on $\partial_t(C\,(T-T_r))$ with $\partial_t\psi=0$. *Checked by:* `check_s7` in `scratch/check.py`: S7: d_t E - expanded = 0 ; (C_i - C_a)/(rho_i L_sub) = 0.000692 per K

### S8. Consistency with the S014 water equation

Add $L$ times the S014 residual $R_w$ (S014 step S8: $w=\psi[\rho_i\phi+(1-\phi)\rho_v]$, $\mathbf{F}_{1w}=\psi(1-\phi)D_v\nabla\rho_v$). The ice parts cancel, and what remains is the same energy balance written with vapor as the latent-heat carrier, with the latent flux $L\mathbf{F}_{1w}$ added to the conductive flux. So, wherever water is conserved ($R_w=0$), the two forms are identical. The latent heat released equals $L$ times the ice gained, which is exactly the vapor that S014 removes.

$$
R+L\,R_w=\partial_t\big[C(\phi,\psi)(T-T_r)+L\psi(1-\phi)\rho_v\big]-\nabla\cdot\big[k\nabla T+L\psi(1-\phi)D_v\nabla\rho_v\big]=R_A
$$

*Uses:* S6, given. *Operation:* add $L\,R_w$ (S014 result) to $R$. *Checked by:* `check_s8` in `scratch/check.py`: S8: E + L_sub*w - E_A = 0 ; R + L_sub*R_w - R_A = 0 ; units L_sub*F1_w: watt / meter ** 2

### S9. Global conservation, grains included

Integrate S6 over $\Omega$ and apply the divergence theorem. Total energy changes only through the outer boundary. Unlike the water flux, $\mathbf{F}_1$ is not multiplied by $\psi$, so heat flows through grains with $k_g$, as brief section 4 requires. The equation holds in the whole domain with no $|\nabla\psi|$ term. Continuity of $T$ and of the normal heat flux at the grain surface is therefore built in.

$$
\frac{d}{dt}\int_\Omega E\,dV=\oint_{\partial\Omega}k(\phi,\psi)\nabla T\cdot\mathbf{n}\,dA
$$

*Uses:* S6. *Operation:* integrate over $\Omega$, divergence theorem. *Checked by:* `check_s9` in `scratch/check.py`: S9: int_0^l dF1/ds ds - (F1(l) - F1(0)) = 0 (1D, grain-pore-grain psi profile) ; k at psi=0: k_g ; no |grad psi| term in R: True

### S10. Reduction at psi = 1

Set $\psi=1$. Compare with the current model's energy equation, Moure & Fu Eq. 31 (claim moure_fu_2024-c024, printed Eq. 31, page 8; equation, not quote-checked), with $\xi_T=1$ and $\phi_a=1-\phi$. The conductivities agree exactly. The residuals differ only by the three terms on the right, all zero in bulk ice or bulk gas at $T=T_0$.

$$
R\big|_{\psi=1}-R_{MF}=\big[\phi C_i+(1-\phi)C_a-\bar\rho\bar c_p\big]\partial_tT+(T-T_r)(C_i-C_a)\partial_t\phi+(\bar\rho-\rho_i)L\,\partial_t\phi
$$

*Uses:* S6, S3, A4. *Operation:* substitute $\psi=1$, $\nabla\psi=0$; subtract $R_{MF}$. *Checked by:* `check_s10` in `scratch/check.py`: S10: R(psi=1) - R_MF31(xi_T=1, phi_a=1-phi) - stated differences = 0 ; k(psi=1) - K_MF = 0

### S11. Known difference: heat capacity and latent density

The first difference in S10 is the brief's known difference (criterion 5), and it is not reproduced. The blended product $\bar\rho\bar c_p$ is lower than the volume-fraction sum by $\phi(1-\phi)(\rho_i-\rho_a)(c_i-c_a)$, which is $23\,\%$ at $\phi=1/2$. The second is that Eq. 31 multiplies $L$ by $\bar\rho$ instead of $\rho_i$, which makes the latent term $50\,\%$ smaller at $\phi=1/2$. Only $\rho_i$ matches the S014 ice storage, so we keep $\rho_i$. The third (S7) is zero at $T_0$.

$$
\bar\rho\bar c_p-\big[\phi C_i+(1-\phi)C_a\big]=-\phi(1-\phi)(\rho_i-\rho_a)(c_i-c_a),\quad c_i=C_i/\rho_i,\ c_a=C_a/\rho_a
$$

*Uses:* S10. *Operation:* factor the heat-capacity difference; evaluate with parameters.json values. *Checked by:* `check_s11` in `scratch/check.py`: S11: check vs -phi(1-phi)(rho_i-rho_a)(c_i-c_a): 0 ; at phi=1/2: product = 691176.091, volume sum = 901320.002, ratio = 0.767 ; latent (rho(phi)-rho_i)/rho_i at phi=1/2 = -0.499

## Result

$$
R = \partial_t\Big\{\big[\psi\phi C_i+\psi(1-\phi)C_a+(1-\psi)C_g\big]\,(T+T_{abs0}-T_0)-\rho_i L\,\psi\phi\Big\}-\nabla\cdot\Big\{\big[\psi\phi k_i+\psi(1-\phi)k_a+(1-\psi)k_g\big]\nabla T\Big\}=0,\quad F_0=\partial_t E,\ \ \mathbf{F}_1=k(\phi,\psi)\nabla T
$$

Graded SymPy form:

```
Derivative((psi(x, y, z)*phi(x, y, z, t)*C_i + psi(x, y, z)*(1 - phi(x, y, z, t))*C_a + (1 - psi(x, y, z))*C_g)*(T(x, y, z, t) + T_abs0 - T0) - rho_i*L_sub*psi(x, y, z)*phi(x, y, z, t), t) - Derivative((psi(x, y, z)*phi(x, y, z, t)*k_i + psi(x, y, z)*(1 - phi(x, y, z, t))*k_a + (1 - psi(x, y, z))*k_g)*Derivative(T(x, y, z, t), x), x) - Derivative((psi(x, y, z)*phi(x, y, z, t)*k_i + psi(x, y, z)*(1 - phi(x, y, z, t))*k_a + (1 - psi(x, y, z))*k_g)*Derivative(T(x, y, z, t), y), y) - Derivative((psi(x, y, z)*phi(x, y, z, t)*k_i + psi(x, y, z)*(1 - phi(x, y, z, t))*k_a + (1 - psi(x, y, z))*k_g)*Derivative(T(x, y, z, t), z), z)
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Sensible heat of the water vapor (its $\rho_v c_{pv}$ in the gas heat capacity) | No vapor heat capacity is in parameters.json, so the gas uses $C_a$. Estimate with the ideal-gas $c_{pv}=4R_v$: $\rho_{vs}4R_v/C_a=1.1\times10^{-3}$ of the gas heat capacity (check_neglected), and far less of the total. |
| Temperature dependence of the latent heat (kept, not dropped) | The term $(T-T_r)\psi(C_i-C_a)\partial_t\phi$ is kept in the result because it is required for exact conservation. Its size relative to the latent term is $(C_i-C_a)/(\rho_iL)=6.9\times10^{-4}$ per K away from $T_0$, so it is zero in the isothermal case. It uses $C_a$, not the vapor's heat capacity, so it is not the true Kirchhoff correction; stated, not tuned. |
| Moure & Fu time scaling $1/\xi_T$ of the heat storage (Eq. 31) | Left out ($\xi_T=1$), as in S014 for $\xi_v$, because it breaks the physical energy balance. If the current code uses it, this is a stated difference, and $\xi_T$ is not in parameters.json. |
| Thermal contact resistance at the ice-grain and gas-grain surfaces | Not in the brief. The whole-domain equation implies continuous $T$ and normal flux across the $\psi$ layer. |
| Air enthalpy carried by air displaced as ice grows, and pressure work | Air is not tracked (fixed 1 atm, no air flow in the brief). Air sensible heat per unit volume is $C_a$, $1/1300$ of $C_i$, and it is referenced to $T_r$, so it vanishes at $T_0$. |
| Latent heat stored in the vapor ($L\psi(1-\phi)\rho_v$) and its flux | Not neglected. S8 shows that it is exactly included when S014 holds: it differs from the chosen form by $L R_w$. Its storage relative to the ice latent heat is $\rho_{vs}/\rho_i=9\times10^{-7}$. |
| Diffuse-interface arithmetic blending of $k$ (instead of a series/harmonic rule) | This is the blend the work order asks for. It is exact in the bulk phases. Across a $\psi$ or $\phi$ layer normal to the heat flow, the effective resistance differs from the series value only within the interface width, of order $\epsilon/\ell$ with $\epsilon=0.86\,\mu$m against the pore size $\ell$. |

## Questions

- Not blocking: parameters.json must supply rho_i, L_sub, C_i, C_a, C_g, k_i, k_a, k_g, T0 and T_abs0. All of them are present. C_g, k_g (and rho_g, which is not needed here) are user choices marked 'typical handbook value (unverified)'. Do you confirm them?
- Not blocking: is L_sub = 2.83e6 J/kg meant to be the value at T_0 = 253.15 K (assumption A3)? If you prefer a different reference temperature, only T_r in E changes, and the conservation form is unaffected.
- Note on convention: $\mathbf{F}_1=k\nabla T$ has the units of heat flux, but the physical heat flux is $-\mathbf{F}_1$, the same sign convention as the S014 water flux.
- Known difference to confirm: besides the $\rho c$ product, Moure & Fu Eq. 31 multiplies $L$ by the blended density $\bar\rho(\phi)$, not $\rho_i$. We use $\rho_i$ to match the S014 ice storage. If the current code follows Eq. 31, its interface latent heat is about half ours at $\phi=1/2$.

