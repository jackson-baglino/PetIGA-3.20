# 20261123-224245_S033_model

Run `20261124-024412_20261123-224245_S033_model` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Revise model.json from S020. Change only the transport coefficients, the flux definitions and the heat capacity; keep the fields, the phi equation and rho_vsI(T) unchanged. Locked tests failed: K1 conduction through grain and pore layers (series and parallel), D1 vapor diffusion along pore channels between impermeable grain layers (parallel), and F1 flat-front speed. (1) Energy F1 must be exactly -k*grad(T), with k = psi*(phi*k_ice + (1-phi)*k_air) + (1-psi)*k_grain, linear in volume fraction. Take every k from parameters.json, including the grain conductivity. k must not vanish in grain, be squared in psi, or be divided by a blended rho or c. (2) Water F1 must be exactly -D_v*psi*(1-phi)*grad(rho_v), linear in the gas fraction, with no extra psi factors or regularization constants that change the flux in the edge region. (3) Heat capacity is the volume-fraction sum of rho*c (brief section 4). (4) For the flat front, check that the latent-heat and mass-exchange source terms use the S017 kinetics and the S014 water source consistently and with matching units. State each change and the reason for it. If a needed parameter is missing from parameters.json, say so.  Your inputs are in inputs/: goal.md (the goal brief; sections 6 and 7 define the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads) and model_example.json (a small valid example: heat conduction through grains), the chosen model (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation of the chosen model in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the fixed grain field psi as an aux field, the parameters (numbers from parameters.json with their units, or solver values through 'from'), helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field. The grain fraction is 1 - psi, so ice_fraction + gas_fraction must equal psi everywhere. Temperatures in the solver are in degrees C (temp0 = -20). The unknowns must include T (degrees C) and rho_v (kg m^-3) under exactly those names. Every physical number must be a value from parameters.json (as a param whose value equals it, or a solver value through 'from'); only integers and simple fractions may appear bare. Write the energy equation per unit volume so its F1 is the heat flux, and the water equation per unit volume so its F1 is the vapor mass flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $\mathbf{q}$ | heat flux, the F1 of the energy equation, $-k\nabla T$ | $\mathrm{W\,m^{-2}}$ | 5 | introduced |
| $\mathbf{J}$ | vapor mass flux, the F1 of the water equation, $-D_v\psi(1-\phi)\nabla\rho_v$ | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 1e-07 | introduced |
| $k$ | conductivity, linear in the volume fractions $\psi\phi$, $\psi(1-\phi)$ and $1-\psi$ | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.15 | introduced |
| $C$ | heat capacity per unit volume, the volume-fraction sum of $\rho c$ | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 9.01e+05 | introduced |
| $T_K$ | absolute temperature $T+T_{abs0}$ | $\mathrm{K}$ | 253 | introduced |
| $T_{abs0}$ | 0 degrees C in kelvin (parameters.json) | $\mathrm{K}$ | 273 | introduced |
| $T_0$ | reference temperature (parameters.json) | $\mathrm{K}$ | 253 | introduced |
| $C_i$ | $\rho c$ of ice | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.8e+06 | introduced |
| $C_a$ | $\rho c$ of air | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.4e+03 | introduced |
| $C_g$ | $\rho c$ of grain | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 2.44e+06 | introduced |
| $k_i$ | conductivity of ice | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 2.29 | introduced |
| $k_a$ | conductivity of air | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 0.02 | introduced |
| $k_g$ | conductivity of grain | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.7 | introduced |
| $\rho_i$ | ice density | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $L$ | latent heat of sublimation | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $D_v$ | vapor diffusivity in air at $T_0$ | $\mathrm{m^{2}\,s^{-1}}$ | 1.9e-05 | introduced |
| $\rho_{vs}^0$ | saturation vapor density at $T_0$ | $\mathrm{kg\,m^{-3}}$ | 0.00085 | introduced |
| $\alpha_{src}$ | coupling rate | $\mathrm{s^{-1}}$ | 7.82e+05 | introduced |
| $\sigma$ | supersaturation $(\rho_v-\rho_{vsI})/\rho_{vsI}$ | 1 | 0.001 | introduced |
| $\rho_{vsI}(T)$ | saturation vapor density over flat ice at $T$ (S018, unchanged) | $\mathrm{kg\,m^{-3}}$ | 0.00085 | introduced |
| $F_0$ | time and source part of an equation | $\mathrm{varies}$ | 0 | introduced |
| $\mathbf{F}_1$ | flux part of an equation | $\mathrm{varies}$ | 0 | introduced |
| $R$ | residual $F_0-\nabla\cdot\mathbf{F}_1$ | $\mathrm{varies}$ | 0 | introduced |
| $w$ | water per unit volume $\psi[\rho_i\phi+(1-\phi)\rho_v]$ | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $E$ | energy density $C(T_K-T_0)-\rho_iL\psi\phi$ (S015) | $\mathrm{J\,m^{-3}}$ | -1.3e+09 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm, around $-20\,^\circ$C, as in the brief. $T$ is in degrees C with unit string 'K', so only temperature differences reach pint.
- **A2.** A2: Brief section 6 and the work order define $\mathbf{F}_1$ as the physical flux ($\mathbf{q}=-k\nabla T$, $\mathbf{J}=-D_v\psi(1-\phi)\nabla\rho_v$). This requires multiplying the energy and water equations by $-1$, which leaves their solutions unchanged.

## Derivation

### S1. Diagnosis: S020 flux signs

In S020 the energy $\mathbf{F}_1$ was $k\nabla T$ and the water $\mathbf{F}_1$ was $\psi(1-\phi)D_v\nabla\rho_v$. Both are minus the physical fluxes. Brief section 6 and the work order require $\mathbf{F}_1$ to be the heat flux and the vapor mass flux themselves. The S020 coefficients $k$ and $C$ were already linear volume-fraction sums, so the sign is the only flux error found.

$$
\mathbf{F}_1^{S020,T}=k\nabla T=-\mathbf{q},\qquad \mathbf{F}_1^{S020,\rho_v}=D_v\psi(1-\phi)\nabla\rho_v=-\mathbf{J}
$$

*Uses:* given. *Operation:* compare S020 F1 with Fourier's and Fick's laws. *Checked by:* `check_same_pde` in `scratch/check.py`: T: R_new + R_S020 = 0 ; rho_v: R_new + R_S020 = 0 (the new residuals are exactly minus the S020 ones)

### S2. Heat flux with linear conductivity

Fourier's law with the conductivity linear in the three volume fractions. $k$ equals $k_g$ in grain, has no $\psi^2$ term, and contains no blended $\rho$ or $c$. Every $k$ is a parameters.json value.

$$
\mathbf{q}=-k\nabla T,\quad k=\psi[\phi k_i+(1-\phi)k_a]+(1-\psi)k_g
$$

*Uses:* S1, given. *Operation:* definition (Fourier's law, S015 S3). *Checked by:* `check_energy_flux` in `scratch/check.py`: F1 - (-k grad T) = 0; k(psi=0)=k_g, k(1,1)=k_i, k(1,0)=k_a; d2k/dpsi2 = 0; d2k/dphi2 = 0; rho or C in k: False

### S3. Heat capacity

Brief section 4 asks for the volume-fraction sum of $\rho c$, with no blended density times blended specific heat. This is the same helper as in S020, and the check confirms it.

$$
C=\psi\phi C_i+\psi(1-\phi)C_a+(1-\psi)C_g
$$

*Uses:* given. *Operation:* definition (S015 S2). *Checked by:* `check_heat_capacity` in `scratch/check.py`: C - [psi phi C_i + psi(1-phi) C_a + (1-psi) C_g] = 0 ; contains rho_a or rho_i: False

### S4. Energy equation with F1 = q

Multiply the S015 S7 residual by $-1$. Then $\mathbf{F}_1=\mathbf{q}$ and $F_0=-\partial_tE$. The PDE and its solutions are unchanged, and the units are W m$^{-3}$ for every $F_0$ term and W m$^{-2}$ for $\mathbf{F}_1$.

$$
F_0^T=-C\partial_tT-(T_K-T_0)(C_i-C_a)\psi\partial_t\phi+\rho_iL\psi\partial_t\phi,\quad \mathbf{F}_1^T=-k\nabla T
$$

*Uses:* S2, S3, given. *Operation:* multiply the S015 residual by -1. *Checked by:* `check_s015_s014` in `scratch/check.py`: R_T + R_S015 = 0; check_units: T F0 3 terms all kg m^-1 s^-3 (W m^-3); F1 kg s^-3 (W m^-2); div F1 = F0 units

### S5. Water equation with F1 = J

Multiply the S014 S10 residual by $-1$. Then $\mathbf{F}_1=\mathbf{J}=-D_v\psi(1-\phi)\nabla\rho_v$, which is linear in the gas fraction and has no other $\psi$ factor or regularization constant. It vanishes in grain, so grains are impermeable.

$$
F_0^{\rho_v}=-(\rho_i-\rho_v)\psi\partial_t\phi-\psi(1-\phi)\partial_t\rho_v,\quad \mathbf{F}_1^{\rho_v}=-D_v\psi(1-\phi)\nabla\rho_v
$$

*Uses:* S1, given. *Operation:* multiply the S014 residual by -1. *Checked by:* `check_water_flux` in `scratch/check.py`: F1 - (-D_v psi (1-phi) grad rho_v) = 0 ; F1 at psi=0: 0 ; d2F1/dpsi2 = 0; check_s015_s014: R_rho_v + R_S014 = 0; units F0 kg m^-3 s^-1, F1 kg m^-2 s^-1

### S6. phi equation and saturation law unchanged

The work order keeps the $\phi$ equation (S017 S12) and $\rho_{vsI}(T)$ (S018). The check confirms that both are identical to S020.

$$
R_\phi^{new}-R_\phi^{S020}=0
$$

*Uses:* given. *Operation:* comparison with S020. *Checked by:* `check_same_pde` in `scratch/check.py`: phi: R_new - R_S020 = 0 ; rho_vsI expr identical: True

### S7. Flat front: consistent sources

Differentiate each $F_0$ with respect to the shared rate $\psi\partial_t\phi$. At $T_K=T_0$ the energy coefficient is $\rho_iL$ (W m$^{-3}$ per s$^{-1}$), and the water coefficient is $-(\rho_i-\rho_v)$. So the heat released per kg of water taken from the vapor is $L$, up to $\rho_v/\rho_i\approx9\times10^{-7}$. Adding $L$ times the water equation cancels the ice latent term, as in S015 S8. The $\phi$ drive is the S017 form $2\alpha_{src}\psi(\rho_{vs}^0/\rho_i)\sigma\phi^2(1-\phi)^2$.

$$
\frac{\partial F_0^T}{\partial(\psi\partial_t\phi)}\Big|_{T_K=T_0}=\rho_iL,\quad \frac{\partial F_0^{\rho_v}}{\partial(\psi\partial_t\phi)}=-(\rho_i-\rho_v),\quad \frac{\partial(F_0^T+LF_0^{\rho_v})}{\partial(\psi\partial_t\phi)}=-(T_K-T_0)(C_i-C_a)+L\rho_v
$$

*Uses:* S4, S5, S6. *Operation:* differentiate each F0 with respect to $\psi\partial_t\phi$; add $L F_0^{\rho_v}$ to $F_0^T$. *Checked by:* `check_flat_front` in `scratch/check.py`: T coef at T0: L_sub*rho_i (True); water coef = -(rho_i - rho_v): True; latent source units kg m^-1 s^-3 = L_sub * water source units; phi drive equals S017 form: True; F0_T + L F0_w phi_t part: -psi*((C_i-C_a)(T_K-T0) - L_sub*rho_v); ratio deviation 9.2e-07

### S8. Parameters, tokens, contract

Every valued parameter equals its parameters.json value. The one exception is cos_theta, which is $\cos 90^\circ=0$ from parameters.json theta. The only bare numbers are the integers 1, 2 and 3. The contract keeps ice + gas $=\psi$ and round-trips wherever $\psi>0$.

$$
\psi\phi+\psi(1-\phi)=\psi,\qquad \phi=\text{ice}/\psi
$$

*Uses:* given. *Operation:* compare with parameters.json; token scan; substitution round trip. *Checked by:* `check_params` in `scratch/check.py`: params not equal to parameters.json: [] ; bare numbers ['1','2','3'] ; undeclared tokens [] ; check_contract: ice + gas - psi = 0 ; round trip error 0

## Result

$$
\begin{aligned}&T:\ -\big[C\,\partial_tT+(T_K-T_0)(C_i-C_a)\psi\partial_t\phi-\rho_iL\psi\partial_t\phi\big]-\nabla\cdot\mathbf{q}=0,\quad \mathbf{q}=-k\nabla T,\ k=\psi[\phi k_i+(1-\phi)k_a]+(1-\psi)k_g,\ C=\psi\phi C_i+\psi(1-\phi)C_a+(1-\psi)C_g\\&\rho_v:\ -\big[(\rho_i-\rho_v)\psi\partial_t\phi+\psi(1-\phi)\partial_t\rho_v\big]-\nabla\cdot\mathbf{J}=0,\quad \mathbf{J}=-D_v\psi(1-\phi)\nabla\rho_v\end{aligned}
$$

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| No physics added or removed | The new energy and water residuals are exactly minus the S015 and S014 residuals (check_s015_s014). The neglected effects of those derivations carry over unchanged. |

## Questions

- Sign convention conflict: model_example.json, which is labeled as the calibration reference for the layered-conduction test, uses $\mathbf{F}_1=+k\nabla T$ with $F_0=+C\partial_tT$. This revision follows the work order and brief section 6 ($\mathbf{F}_1=-k\nabla T$, all of $F_0$ negated). If K1 reads $\mathbf{F}_1$ with the example's sign, please say so, and the flip should be undone.
- Likely cause of the K1 and D1 failures that this revision was not allowed to change: where $\psi=0$ (grain layers), every term of the $\phi$ and $\rho_v$ equations vanishes, so their Jacobian rows are zero there. Also, from_contract $\phi=$ ice_fraction$/\psi$ is 0/0 in grain. The S020 $k$ and $D$ were already linear and correct, apart from the sign. Should the next step derive a grain-interior term, for example $(1-\psi)\partial_t\phi$ and $(1-\psi)\partial_t\rho_v$ in $F_0$ (fluxes unchanged), together with a from_contract value of $\phi$ inside the grain?
- Possible causes of the flat-front (F1) failure, both outside this revision's scope and still open from S017: (a) a factor 2 in how the code uses alpha_src ($2\alpha_{src}$ here); (b) tau_sub = 5858 s does not match the Kaempfer & Plapp mapping for $\beta$ at $\alpha_c=10^{-3}$. The source terms themselves are consistent (S7). Also, the $\rho_v$ storage $\psi(1-\phi)$ vanishes in bulk ice.
- Missing from parameters.json: cos_theta. The value 0 is used, which is $\cos 90^\circ$ from parameters.json theta. All other needed parameters (k_i, k_a, k_g, C_i, C_a, C_g, D_v, rho_i, L_sub, ...) are present.

