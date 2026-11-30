# 20261123-224245_S019_model

Run `20261124-000029_20261123-224245_S019_model` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Write model.json in the required format (brief section 6), using only the passing derivations S014 (water), S015 (energy), S017 (phi) and S018 (rho_vsI(T)). Use the S012 choice. Unknown fields: T (degrees C), rho_v (kg m^-3) and phi (dimensionless). psi is the fixed grain field, with its gradient. Write one equation per unknown in the form F0 - div F1 = 0. Energy is per unit volume, with F1 the heat flux (W m^-2). Water is per unit volume, with F1 the vapor mass flux (kg m^-2 s^-1). Use the same phase-change rate in all three equations. Write the contact-angle cosine as a scalar parameter (cos_theta, as S018 stated), not as a field. Do not use Python keywords or names that start with an underscore. Use no power law with a symbolic exponent, and only declared functions. Every physical number must come from parameters.json; flag any that are missing (e.g. the grain's rho*c, the grain's conductivity, the contact angle) and do not invent them. Contract translation: ice fraction = psi*phi, gas fraction = psi*(1-phi), plus T and rho_v. Inverse: phi from the ice fraction and psi, guarded where psi = 0. State the reduction at psi = 1, and list the known difference in heat capacity. Give a free energy if S017 defines one.  Your inputs are in inputs/: goal.md (the goal brief; sections 6 and 7 define the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads) and model_example.json (a small valid example: heat conduction through grains), the chosen model (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation of the chosen model in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the fixed grain field psi as an aux field, the parameters (numbers from parameters.json with their units, or solver values through 'from'), helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field. The grain fraction is 1 - psi, so ice_fraction + gas_fraction must equal psi everywhere. Temperatures in the solver are in degrees C (temp0 = -20). The unknowns must include T (degrees C) and rho_v (kg m^-3) under exactly those names. Every physical number must be a value from parameters.json (as a param whose value equals it, or a solver value through 'from'); only integers and simple fractions may appear bare. Write the energy equation per unit volume so its F1 is the heat flux, and the water equation per unit volume so its F1 is the vapor mass flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $\phi$ | ice fraction of the pore space (1 ice, 0 gas); unknown field | 1 | 0.5 | introduced |
| $\psi$ | fixed grain field (1 pore, 0 grain); aux field | 1 | 1 | introduced |
| $T$ | temperature in degrees C (solver convention); unknown field | $\mathrm{degC}$ | -20 | introduced |
| $\rho_v$ | water vapor density in the gas; unknown field | $\mathrm{kg\,m^{-3}}$ | 0.00085 | introduced |
| $f_{ice}$ | contract ice volume fraction (ice_fraction) | 1 | 0.5 | introduced |
| $f_{gas}$ | contract gas volume fraction (gas_fraction) | 1 | 0.5 | introduced |
| $\rho_{vsI}(T)$ | saturation vapor density over flat ice at T (helper function, S018) | $\mathrm{kg\,m^{-3}}$ | 0.00085 | introduced |
| $\mathcal{E}(T)$ | ratio p_vs(T)/p_vs(T_0) of the ASHRAE law (helper function) | 1 | 1 | introduced |
| $T_K$ | absolute temperature T + T_abs0 (helper function) | $\mathrm{K}$ | 253 | introduced |
| $C(\phi,\psi)$ | heat capacity per unit volume, volume-fraction sum (helper function) | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 9.01e+05 | introduced |
| $k(\phi,\psi)$ | thermal conductivity, volume-fraction blend (helper function) | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.15 | introduced |
| $|\nabla\psi|$ | magnitude of the grain-field gradient (helper function) | $\mathrm{m^{-1}}$ | 1e+06 | introduced |
| $\cos\theta$ | cosine of the Young contact angle, a scalar parameter = cos(90 deg) = 0; not itself in parameters.json | 1 | 0 | introduced |
| $\psi_{min}$ | numerical floor of psi in the inverse contract map (not a physical value) | 1 | 1e-12 | introduced |
| $\phi_{lo}$ | solver lower bound of the phase field (from the solver AppCtx), used as the lower bound of phi | 1 | 0 | introduced |
| $\phi_{hi}$ | solver upper bound of the phase field (from the solver AppCtx), used as the upper bound of phi | 1 | 1 | introduced |
| $T_{\mathrm{ref}}$ | solver reference temperature (from the solver), used only for test_range | $\mathrm{degC}$ | -20 | introduced |
| $\rho_i$ | density of ice (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $\rho_a$ | density of air (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 1.34 | introduced |
| $\rho_{vs}^0$ | saturation vapor density over ice at T_0 (parameters.json) | $\mathrm{kg\,m^{-3}}$ | 0.000849 | introduced |
| $b$ | ASHRAE humidity-ratio factor (parameters.json) | 1 | 0.62 | introduced |
| $K_0$ | ASHRAE coefficient 0 | $\mathrm{K}$ | -5.86e+03 | introduced |
| $K_2$ | ASHRAE coefficient 2 | $\mathrm{K^{-1}}$ | 0.0138 | introduced |
| $K_3$ | ASHRAE coefficient 3 | $\mathrm{K^{-2}}$ | -3.4e-05 | introduced |
| $K_4$ | ASHRAE coefficient 4 | $\mathrm{K^{-3}}$ | 2.7e-08 | introduced |
| $K_5$ | ASHRAE coefficient 5 | 1 | 0.692 | introduced |
| $C_i$ | volumetric heat capacity of ice | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.8e+06 | introduced |
| $C_a$ | volumetric heat capacity of air | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.4e+03 | introduced |
| $C_g$ | volumetric heat capacity of grain | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 2.44e+06 | introduced |
| $k_i$ | conductivity of ice | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 2.29 | introduced |
| $k_a$ | conductivity of air | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 0.02 | introduced |
| $k_g$ | conductivity of grain | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.7 | introduced |
| $L$ | latent heat of sublimation | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $D_v$ | vapor diffusivity in air at T_0 | $\mathrm{m^{2}\,s^{-1}}$ | 1.9e-05 | introduced |
| $T_0$ | reference temperature | $\mathrm{K}$ | 253 | introduced |
| $T_{abs0}$ | 0 C in kelvin | $\mathrm{K}$ | 273 | introduced |
| $\epsilon$ | interface parameter | $\mathrm{m}$ | 8.58e-07 | introduced |
| $\tau$ | phase-field relaxation time | $\mathrm{s}$ | 5.86e+03 | introduced |
| $\alpha_{src}$ | coupling rate | $\mathrm{s^{-1}}$ | 7.82e+05 | introduced |
| $F_0$ | non-flux part of an equation in the solver form | $\mathrm{(per\,equation:\,s^-1,\,J\,m^{-3}\,s^-1,\,kg\,m^{-3}\,s^-1)}$ | 0 | introduced |
| $\mathbf{F}_1$ | flux part of an equation in the solver form; the physical flux is -F1 | $\mathrm{(per\,equation:\,m\,s^-1,\,W\,m^-2,\,kg\,m^{-2}\,s^-1)}$ | 0 | introduced |
| $R_{MF}$ | current model's energy residual (Moure & Fu Eq. 31, xi_T = 1), as in S015 | $\mathrm{J\,m^{-3}\,s^{-1}}$ | 0 | introduced |
| $\bar\rho$ | blended density phi rho_i + (1-phi) rho_a of the current model | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $\bar c_p$ | blended specific heat phi c_i + (1-phi) c_a of the current model | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 1.5e+03 | introduced |
| $c_i$ | specific heat of ice, C_i/rho_i | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 1.96e+03 | introduced |
| $c_a$ | specific heat of air, C_a/rho_a | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 1.04e+03 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm, around $-20\,^\circ$C, as in the brief (work order).
- **A2.** A2: $\psi$ is fixed in time, so $\partial_t(\psi f)=\psi\partial_t f$. This is used to expand the S014 and S015 time terms into field rates.
- **A3.** A3: The solver's AppCtx members phase_lo and phase_hi are the bounds of the phase field, so they are used as the bounds of $\phi$. Their values were not visible to me.
- **A4.** A4: For the unit check, $T$ in degC enters only as a temperature difference ($T+T_{abs0}$, $\nabla T$, $\partial_tT$), so it is treated as K.

## Derivation

### S1. Fields, aux field and contract translation

The S012 choice fixes the unknowns $\phi$, $T$, $\rho_v$ (in that order) and the aux field $\psi$. The ice volume fraction is $\psi\phi$ and the gas fraction is $\psi(1-\phi)$, so their sum is $\psi$ and the grain fraction is $1-\psi$. The inverse divides by $\psi$. The guard $\max(\psi,\psi_{min})$ gives $\phi=0$ inside the grain.

$$
f_{ice}=\psi\phi,\quad f_{gas}=\psi(1-\phi),\quad f_{ice}+f_{gas}=\psi,\quad \phi=\frac{f_{ice}}{\max(\psi,\psi_{min})}
$$

*Uses:* given. *Operation:* write the to_contract and from_contract maps of the S012 choice. *Checked by:* `check_round_trip` in `scratch/check.py`: check_round_trip: max |phi_back - phi| = 1.11e-16 (psi >= 1e-9) ; ice+gas = psi ; phi at psi = 0 -> 0.0

### S2. Saturation density as helper functions

S018 gives $\rho_{vsI}(T)$ in closed form, normalized at $T_0$. It needs no symbolic exponent. It is written as the helper functions $T_K$, $\mathcal{E}$ and $\rho_{vsI}$, and at $-20\,^\circ$C it returns parameters.json rho_vs.

$$
\rho_{vsI}(T)=\frac{\rho_a b\rho_{vs}^0\mathcal{E}}{\rho_a b+\rho_{vs}^0(1-\mathcal{E})},\ \mathcal{E}=\exp\Big[K_0\big(\tfrac{1}{T_K}-\tfrac{1}{T_0}\big)+K_2(T_K-T_0)+K_3(T_K^2-T_0^2)+K_4(T_K^3-T_0^3)+K_5\ln\tfrac{T_K}{T_0}\Big],\ T_K=T+T_{abs0}
$$

*Uses:* given. *Operation:* transcribe the S018 result into helper functions; compare with SymPy. *Checked by:* `check_rho_vsI` in `scratch/check.py`: check_rho_vsI: model - S018 = 0 ; rho_vsI(-20 C) = 0.0008486852771236633 ; parameters.json rho_vs = 0.0008486852771236627

### S3. phi equation

This is the S017 result, with S018's renaming of $\mathrm{cosd}(\theta)$ to the scalar parameter $\cos\theta$. Its value is $\cos 90^\circ=0$, from parameters.json theta. $|\nabla\psi|$ is the helper grad_psi_norm. The residual built from model.json, $F_0-\nabla\cdot\mathbf{F}_1$, equals the S017 result.

$$
F_0=\psi\partial_t\phi-\tfrac{2}{\tau}\psi\phi(1-\phi)(2\phi-1)-2\alpha_{src}\psi\tfrac{\rho_{vs}^0}{\rho_i}\tfrac{\rho_v-\rho_{vsI}}{\rho_{vsI}}\phi^2(1-\phi)^2-\tfrac{2\epsilon}{\tau}|\nabla\psi|\cos\theta\,\phi(1-\phi),\quad \mathbf{F}_1=\tfrac{2\epsilon^2}{\tau}\psi\nabla\phi
$$

*Uses:* given, S2. *Operation:* transcribe S017 into F0 and F1; substitute cosd(theta) -> cos_theta. *Checked by:* `check_phi` in `scratch/check.py`: check_phi: R_model - S017 result (cosd(theta) -> cos_theta) = 0

### S4. Water equation

This is the S014 result, with the time term expanded as in S014 step S10 so that only the field rates appear. $F_0$ is still exactly $\partial_t\{\psi[\rho_i\phi+(1-\phi)\rho_v]\}$, and $\mathbf{F}_1$ is the vapor mass flux, up to its sign.

$$
F_0=\psi[(\rho_i-\rho_v)\partial_t\phi+(1-\phi)\partial_t\rho_v],\quad \mathbf{F}_1=\psi(1-\phi)D_v\nabla\rho_v
$$

*Uses:* given. *Operation:* product rule with $\partial_t\psi=0$ (S014 S10); compare with S014. *Checked by:* `check_water` in `scratch/check.py`: check_water: R_model - S014 result = 0 ; F0 - d_t{psi[rho_i phi + (1-phi) rho_v]} = 0

### S5. Energy equation

This is the S015 result, with the time term expanded as in S015 step S7. $F_0$ is still exactly $\partial_t[C(T+T_{abs0}-T_0)-\rho_iL\psi\phi]$, and $\mathbf{F}_1=k\nabla T$ is in W m$^{-2}$. $C$ and $k$ are the helpers C_vol and k_th, with the grain values $C_g$ and $k_g$ from parameters.json.

$$
F_0=C\,\partial_tT+(T+T_{abs0}-T_0)\psi(C_i-C_a)\partial_t\phi-\rho_iL\psi\partial_t\phi,\quad \mathbf{F}_1=k(\phi,\psi)\nabla T
$$

*Uses:* given. *Operation:* product rule with $\partial_t\psi=0$ (S015 S7); compare with S015. *Checked by:* `check_energy` in `scratch/check.py`: check_energy: R_model - S015 result = 0 ; F0 - d_t E = 0

### S6. One phase-change rate in all three equations

In the three $F_0$, the coefficient of $\partial_t\phi$ is $\psi$ (phi), $\rho_i\psi$ for the ice part (water) and $-\rho_iL\psi$ for the latent part (energy). So the single rate $\psi\partial_t\phi$ drives all three, as S017 step S13 requires.

$$
\frac{\partial F_0^{\phi}}{\partial(\partial_t\phi)}=\psi,\quad \frac{\partial F_0^{w}}{\partial(\partial_t\phi)}=\rho_i\psi-\psi\rho_v,\quad \frac{\partial F_0^{E}}{\partial(\partial_t\phi)}=-\rho_iL\psi+\psi(C_i-C_a)(T+T_{abs0}-T_0)
$$

*Uses:* S3, S4, S5. *Operation:* collect the coefficient of $\partial_t\phi$ in each $F_0$. *Checked by:* `check_same_rate` in `scratch/check.py`: water ice part - rho_i*(psi) = 0 ; energy latent part + rho_i*L_sub*(psi) = 0 ; phi eq coefficient / psi = 1

### S7. Units of every term

With pint, every additive term of each $F_0$ and of $\nabla\cdot\mathbf{F}_1$ has the units of the equation: s$^{-1}$ for phi, J m$^{-3}$ s$^{-1}$ for energy, kg m$^{-3}$ s$^{-1}$ for water. The arguments of exp and log are dimensionless. $T$ in degC is treated as a temperature difference (K).

$$
[F_0^{E}]=[\nabla\cdot(k\nabla T)]=\mathrm{J\,m^{-3}\,s^{-1}},\ [\mathbf{F}_1^{E}]=\mathrm{W\,m^{-2}};\quad [F_0^{w}]=\mathrm{kg\,m^{-3}\,s^{-1}},\ [\mathbf{F}_1^{w}]=\mathrm{kg\,m^{-2}\,s^{-1}};\quad [F_0^{\phi}]=\mathrm{s^{-1}}
$$

*Uses:* S2, S3, S4, S5. *Operation:* dimensional analysis with pint. *Checked by:* `check_units` in `scratch/check.py`: phi: all = 1/s: True ; T: all = J/(m^3*s): True ; rho_v: all = kg/(m^3*s): True ; problems: none ; energy F1 in watt / meter ** 2 ; water F1 in kilogram / meter ** 2 / second

### S8. Reduction at psi = 1

With $\psi=1$ and $\nabla\psi=0$, the wetting term vanishes and every $\psi$ weight is 1. The phi residual is then S017 step S7, the water residual is S014 step S11, and the energy residual is the current $R_{MF}$ plus the differences S015 states.

$$
R^{E}\big|_{\psi=1}-R_{MF}=\big[\phi C_i+(1-\phi)C_a-\bar\rho\bar c_p\big]\partial_tT+(T+T_{abs0}-T_0)(C_i-C_a)\partial_t\phi+(\bar\rho-\rho_i)L\partial_t\phi
$$

*Uses:* S3, S4, S5. *Operation:* substitute $\psi=1$, $\nabla\psi=0$; subtract the reference residuals. *Checked by:* `check_reduction` in `scratch/check.py`: phi: R(psi=1) - reference = 0 ; T: R(psi=1) - reference = 0 ; rho_v: R(psi=1) - reference = 0

### S9. Known heat-capacity difference

Brief criterion 5 asks for this difference to be stated, not reproduced. The current blended product $\bar\rho\bar c_p$ is lower than the volume-fraction sum by the factor below. At $\phi=1/2$ the product is 23 % lower. The difference is zero in bulk ice and bulk gas.

$$
\bar\rho\bar c_p-[\phi C_i+(1-\phi)C_a]=-\phi(1-\phi)(\rho_i-\rho_a)(c_i-c_a)
$$

*Uses:* S8. *Operation:* factor the difference; evaluate with parameters.json values. *Checked by:* `check_reduction` in `scratch/check.py`: heat-capacity difference blended - volume sum = (rho_a - rho_i)*(C_a*rho_i - C_i*rho_a)*(phi - 1)*phi/(rho_a*rho_i) ; at phi=1/2: 691176 vs 901320, ratio 0.767

### S10. Parameter provenance and solver form

Each parameter with a value equals the parameters.json entry of the same name. The exceptions are cos_theta (0, from theta = 90 deg) and the numerical guard psi_min, which are flagged. Only declared names appear, with no keywords and no symbolic exponents, and the only bare numbers are 1, 2 and 3. No time derivative appears in any $\mathbf{F}_1$.

$$
F_0(u,\partial_tu,\nabla u,\psi,\nabla\psi)-\nabla\cdot\mathbf{F}_1(u,\nabla u,\psi)=0\ \text{for}\ u\in\{\phi,T,\rho_v\}
$$

*Uses:* S1, S2, S3, S4, S5. *Operation:* compare param values with parameters.json; scan the expressions. *Checked by:* `check_params` in `scratch/check.py`: all valued params = parameters.json except cos_theta=NOT_IN_PARAMETERS_JSON(value 0); psi_min=NOT_IN_PARAMETERS_JSON(value 1e-12); cos(theta) from parameters.json theta = 6.12e-17 ; check_form: undeclared/keyword names: none ; bare numbers: ['1','2','3'] ; time derivative in F1: none ; symbolic exponents: none

## Result

$$
\begin{aligned}&\psi\partial_t\phi-\tfrac{2}{\tau}\psi\phi(1-\phi)(2\phi-1)-2\alpha_{src}\psi\tfrac{\rho_{vs}^0}{\rho_i}\tfrac{\rho_v-\rho_{vsI}(T)}{\rho_{vsI}(T)}\phi^2(1-\phi)^2-\tfrac{2\epsilon}{\tau}|\nabla\psi|\cos\theta\,\phi(1-\phi)-\nabla\cdot\big(\tfrac{2\epsilon^2}{\tau}\psi\nabla\phi\big)=0,\\&C\,\partial_tT+(T+T_{abs0}-T_0)\psi(C_i-C_a)\partial_t\phi-\rho_iL\psi\partial_t\phi-\nabla\cdot(k\nabla T)=0,\\&\psi[(\rho_i-\rho_v)\partial_t\phi+(1-\phi)\partial_t\rho_v]-\nabla\cdot[\psi(1-\phi)D_v\nabla\rho_v]=0\end{aligned}
$$

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Regularizing storage terms for $\phi$ and $\rho_v$ inside the grain ($\psi=0$) and for $\rho_v$ in pure ice | None of the derivations includes such a term, so none is added (no term may be invented). Where $\psi$ is strictly positive, the equations are only ill-conditioned, not singular. Left as an open question. |
| Free energy | S017 does not define one; it only cites that KP Eq. 33 follows from one. So none is given, and the schema has no field for one. |
| Temperature dependence of $D_v$ and of $L$ | S014 and S015 use the constants at $T_0$; these are exact at $-20\,^\circ$C. $\delta D_v/D_v\approx0.7\,\%$ per K. |
| Moure & Fu time scalings $\xi_v$, $\xi_T$ | Excluded in S014 and S015 because they break the physical water and energy balances. Stated as a difference from the current model. |

## Questions

- Missing from parameters.json: cos_theta. It is written as a parameter with value 0, which is cos(theta) for parameters.json theta = 90 deg. Please add cos_theta (or confirm 0).
- Not a physical value: psi_min = 1e-12 guards the inverse phi = ice_fraction/max(psi, psi_min), giving phi = 0 in the grain. The round trip is exact for psi >= psi_min. Is a numerical guard parameter acceptable, or should it come from a solver value?
- Bounds: phi uses the solver's phase_lo and phase_hi (values not seen). T uses [-T_abs0, 0] degC, since the ice-sublimation law is valid only below the melting point. rho_v uses [0, rho_i]. Please confirm, especially the T upper bound of 0 C.
- Open from S012, S014 and S017: inside the grain (psi = 0), the phi and rho_v equations have no storage term, and in pure ice (phi = 1) rho_v has none either, as in the current model. If the generated solver is singular there, should a regularizing term such as (1 - psi)*phi_t and (1 - psi)*rho_v_t be derived? It is not included here.
- Carried over from S017: the factor-2 convention on alpha_src (2*alpha_src is used) and the mismatch of tau_sub with the KP kinetic mapping are unresolved; model.json uses the S017 result as derived.

