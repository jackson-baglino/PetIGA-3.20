# 20261123-224245_S020_model

Run `20261124-000537_20261123-224245_S020_model` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Rewrite model.json from S014 (water), S015 (energy), S017 (phi) and S018 (rho_vsI(T)), with the S012 choice. Keep S019's content: the fields T, rho_v and phi; psi fixed; the same phase-change rate in all three equations; cos_theta as a scalar parameter; and the same contract translation, which passed its round trip. The change from S019: S019 failed only in the code generator's pint unit check (traceback cut off). The likely cause is offset-unit arithmetic on T in degrees C, or an exp/log argument with units. Fix it this way: (1) Declare the unit string of T, and of every temperature parameter, exactly as model_example.json (calib_heat_psi.json) does, and check model_format.schema.json for allowed unit strings. (2) Write every absolute temperature as (T + T_offset), where T_offset is the 0 C offset in K from parameters.json. Write every temperature difference as a plain difference, so that no term multiplies or divides an offset unit. (3) Make every exp() and log() argument a dimensionless combination of declared parameters, and check this term by term. (4) For each equation, list F0 and F1 with their units: energy in W m^-3 with flux in W m^-2, water in kg m^-3 s^-1 with flux in kg m^-2 s^-1, and phi in 1/s or as derived in S017. Write all unit strings in the schema's spelling. Use no Python keywords and no names that begin with an underscore. Use only declared functions and no numbers from memory. Flag any parameter missing from parameters.json.  Your inputs are in inputs/: goal.md (the goal brief; sections 6 and 7 define the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads) and model_example.json (a small valid example: heat conduction through grains), the chosen model (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation of the chosen model in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the fixed grain field psi as an aux field, the parameters (numbers from parameters.json with their units, or solver values through 'from'), helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field. The grain fraction is 1 - psi, so ice_fraction + gas_fraction must equal psi everywhere. Temperatures in the solver are in degrees C (temp0 = -20). The unknowns must include T (degrees C) and rho_v (kg m^-3) under exactly those names. Every physical number must be a value from parameters.json (as a param whose value equals it, or a solver value through 'from'); only integers and simple fractions may appear bare. Write the energy equation per unit volume so its F1 is the heat flux, and the water equation per unit volume so its F1 is the vapor mass flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $\phi$ | field: ice fraction of the pore space (1 ice, 0 gas) | 1 | 0.5 | introduced |
| $\psi$ | fixed aux field: 1 in pore space, 0 in grain | 1 | 1 | introduced |
| $T$ | field: temperature in degrees C; its unit string in model.json is 'K', as in model_example.json, so pint sees only temperature differences | $\mathrm{K}$ | -20 | introduced |
| $\rho_v$ | field: vapor density in the gas | $\mathrm{kg\,m^{-3}}$ | 0.00085 | introduced |
| $T_{abs0}$ | 0 degrees C in kelvin (parameters.json T_abs0); this is the work order's T_offset | $\mathrm{K}$ | 273 | introduced |
| $T_0$ | reference temperature (parameters.json T0) | $\mathrm{K}$ | 253 | introduced |
| $T_K$ | helper function, absolute temperature T + T_abs0 | $\mathrm{K}$ | 253 | introduced |
| $\mathcal{E}(T)$ | helper function p_vs(T)/p_vs(T_0), the ASHRAE law normalized at T_0 | 1 | 1 | introduced |
| $\rho_{vsI}(T)$ | helper function: saturation vapor density over flat ice at T | $\mathrm{kg\,m^{-3}}$ | 0.00085 | introduced |
| $\rho_{vs}^0$ | saturation vapor density at T_0 (parameters.json rho_vs) | $\mathrm{kg\,m^{-3}}$ | 0.00085 | introduced |
| $\sigma$ | helper function: supersaturation (rho_v - rho_vsI)/rho_vsI | 1 | 0.001 | introduced |
| $C(\phi,\psi)$ | helper function: volume-fraction sum of rho c | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 9.01e+05 | introduced |
| $k(\phi,\psi)$ | helper function: blended conductivity | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.15 | introduced |
| $\cos\theta$ | scalar parameter: cosine of the contact angle theta = 90 degree; not in parameters.json | 1 | 0 | introduced |
| $\rho_i$ | ice density | $\mathrm{kg\,m^{-3}}$ | 919 | introduced |
| $L$ | latent heat of sublimation | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $C_i$ | volumetric heat capacity of ice | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.8e+06 | introduced |
| $C_a$ | volumetric heat capacity of air | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 1.4e+03 | introduced |
| $C_g$ | volumetric heat capacity of grain | $\mathrm{J\,m^{-3}\,K^{-1}}$ | 2.44e+06 | introduced |
| $k_i$ | conductivity of ice | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 2.29 | introduced |
| $k_a$ | conductivity of air | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 0.02 | introduced |
| $k_g$ | conductivity of grain | $\mathrm{W\,m^{-1}\,K^{-1}}$ | 1.7 | introduced |
| $D_v$ | vapor diffusivity in air at T_0 | $\mathrm{m^{2}\,s^{-1}}$ | 1.9e-05 | introduced |
| $\rho_a$ | air density | $\mathrm{kg\,m^{-3}}$ | 1.34 | introduced |
| $b$ | molar-mass ratio in the ASHRAE humidity ratio | 1 | 0.62 | introduced |
| $K_0$ | ASHRAE coefficient 0 | $\mathrm{K}$ | -5.86e+03 | introduced |
| $K_2$ | ASHRAE coefficient 2 | $\mathrm{K^{-1}}$ | 0.0138 | introduced |
| $K_3$ | ASHRAE coefficient 3 | $\mathrm{K^{-2}}$ | -3.4e-05 | introduced |
| $K_4$ | ASHRAE coefficient 4 | $\mathrm{K^{-3}}$ | 2.7e-08 | introduced |
| $K_5$ | ASHRAE coefficient 5 | 1 | 0.692 | introduced |
| $\epsilon$ | interface parameter | $\mathrm{m}$ | 8.6e-07 | introduced |
| $\tau$ | phase-field relaxation time | $\mathrm{s}$ | 5.86e+03 | introduced |
| $\alpha_{src}$ | coupling rate | $\mathrm{s^{-1}}$ | 7.82e+05 | introduced |
| $F_0$ | time and source part of an equation (1/s for phi, W m^-3 for T, kg m^-3 s^-1 for rho_v) | $\mathrm{varies}$ | 0 | introduced |
| $\mathbf{F}_1$ | flux part of an equation (m/s for phi, W m^-2 for T, kg m^-2 s^-1 for rho_v) | $\mathrm{varies}$ | 0 | introduced |
| $R$ | residual F0 - div F1 of an equation | $\mathrm{varies}$ | 0 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm, around $-20\,^\circ$C, as in the brief. The solver holds $T$ in degrees C, and its unit string is 'K', as in model_example.json, so only temperature differences reach pint.
- **A2.** A2: The ASHRAE coefficients carry the units K, K$^{-1}$, K$^{-2}$, K$^{-3}$ and 1 (S018 A3). parameters.json lists them as '(see meaning)'.
- **A3.** A3: The solver's phase_lo and phase_hi are the physical bounds for $\phi$. Their values are not in my inputs.

## Derivation

### S1. Temperature units without offsets

S019 failed the code generator's pint check. To avoid offset-unit arithmetic, $T$ and every temperature parameter get the unit string 'K', as model_example.json does for T and temp0. Every absolute temperature is the helper $T_K=T+T_{abs0}$, with $T_{abs0}$ from parameters.json. Every other temperature appears only in the plain difference $T_K-T_0$.

$$
T_K=T+T_{abs0}\ [\mathrm{K}],\qquad T_K-T_0\ [\mathrm{K}]
$$

*Uses:* given, A1. *Operation:* declare units as in model_example.json; define helper T_K. *Checked by:* `check_units` in `scratch/check.py`: function T_K -> kelvin declared K same: True; to_contract T -> kelvin

### S2. Saturation law with dimensionless exp and log

This is the S018 result, written with $T_K$. Each exponent term is dimensionless once $K_0$ is in K, $K_2$ in K$^{-1}$, $K_3$ in K$^{-2}$ and $K_4$ in K$^{-3}$ (S018 A3). The log argument is $T_K/T_0$.

$$
\mathcal{E}=\exp\Big[K_0\big(\tfrac{1}{T_K}-\tfrac{1}{T_0}\big)+K_2(T_K-T_0)+K_3(T_K^2-T_0^2)+K_4(T_K^3-T_0^3)+K_5\ln\tfrac{T_K}{T_0}\Big],\quad \rho_{vsI}=\frac{\rho_ab\rho_{vs}^0\mathcal{E}}{\rho_ab+\rho_{vs}^0(1-\mathcal{E})}
$$

*Uses:* S1, given. *Operation:* substitution of S1 into the S018 result. *Checked by:* `check_rho_vsI` in `scratch/check.py`: model rho_vsI - S018 law = 0; vs solver law at -40..-5 C: rel <= 2.2e-15; rho_vsI(-20) - rho_vs = 5.4e-19; check_units: Esat exponent terms all dimensionless; exp/log arguments dimensionless

### S3. Material helpers

These helpers hold only fields, aux and params: the supersaturation $\sigma$ (S017 S4), the heat capacity $C$ (S015 S2) and the conductivity $k$ (S015 S3). Time derivatives and $|\nabla\psi|$ are kept inline in the equations, because the schema lists only fields, aux, params and coordinates for functions.

$$
\sigma=\frac{\rho_v-\rho_{vsI}}{\rho_{vsI}},\quad C=\psi\phi C_i+\psi(1-\phi)C_a+(1-\psi)C_g,\quad k=\psi\phi k_i+\psi(1-\phi)k_a+(1-\psi)k_g
$$

*Uses:* S2, given. *Operation:* definitions from S015 and S017. *Checked by:* `check_units` in `scratch/check.py`: supersat dimensionless; Cvol joule/kelvin/meter**3; kmix watt/kelvin/meter; all match declared units

### S4. phi equation

This is S017 S12, with $\cos\theta$ as the scalar parameter cos_theta (S018 S9) and $\rho_{vs}(T)$ as the S2 helper. $F_0$ is in s$^{-1}$ and $\mathbf{F}_1$ in m s$^{-1}$.

$$
F_0=\psi\partial_t\phi-\tfrac{2}{\tau}\psi\phi(1-\phi)(2\phi-1)-2\alpha_{src}\psi\tfrac{\rho_{vs}^0}{\rho_i}\sigma\phi^2(1-\phi)^2-\tfrac{2\epsilon}{\tau}|\nabla\psi|\cos\theta\,\phi(1-\phi),\quad \mathbf{F}_1=\tfrac{2\epsilon^2}{\tau}\psi\nabla\phi
$$

*Uses:* S2, S3, given. *Operation:* transcription of S017 S12. *Checked by:* `check_phi` in `scratch/check.py`: model residual - S017 result (rho_vsI from S018, cosd(theta) -> cos_theta) = 0; check_units: phi F0 4 terms all 1/second; F1 meter/second; div F1 1/second

### S5. Energy equation

This is S015 S7 per unit volume, with $T+T_{abs0}-T_0$ written as $T_K-T_0$. $F_0$ is in W m$^{-3}$, and $\mathbf{F}_1=k\nabla T$ is in W m$^{-2}$ (the physical heat flux is $-\mathbf{F}_1$).

$$
F_0=C\,\partial_tT+(T_K-T_0)(C_i-C_a)\psi\partial_t\phi-\rho_iL\psi\partial_t\phi,\quad \mathbf{F}_1=k\nabla T
$$

*Uses:* S1, S3, given. *Operation:* transcription of S015 S7. *Checked by:* `check_energy` in `scratch/check.py`: model residual - S015 result = 0; check_units: T F0 3 terms all watt/meter**3; F1 watt/meter**2; div F1 watt/meter**3

### S6. Water equation

This is S014 S10 per unit volume. $F_0$ is in kg m$^{-3}$ s$^{-1}$, and $\mathbf{F}_1$ is in kg m$^{-2}$ s$^{-1}$ (the physical vapor flux is $-\mathbf{F}_1$).

$$
F_0=(\rho_i-\rho_v)\psi\partial_t\phi+\psi(1-\phi)\partial_t\rho_v,\quad \mathbf{F}_1=\psi(1-\phi)D_v\nabla\rho_v
$$

*Uses:* given. *Operation:* transcription of S014 S10. *Checked by:* `check_water` in `scratch/check.py`: model residual - S014 result = 0; check_units: rho_v F0 2 terms all kilogram/meter**3/second; F1 kilogram/meter**2/second

### S7. One phase-change rate

The rate $\psi\partial_t\phi$ enters each $F_0$ with the coefficients 1, $(T_K-T_0)(C_i-C_a)-\rho_iL$ and $\rho_i-\rho_v$. So the phi equation sets one rate, and that rate drives the energy and water equations (S017 S13).

$$
\frac{\partial F_0^{\phi}}{\partial(\psi\partial_t\phi)}=1,\ \frac{\partial F_0^{T}}{\partial(\psi\partial_t\phi)}=(T_K-T_0)(C_i-C_a)-\rho_iL,\ \frac{\partial F_0^{\rho_v}}{\partial(\psi\partial_t\phi)}=\rho_i-\rho_v
$$

*Uses:* S4, S5, S6. *Operation:* differentiate each F0 with respect to $\psi\partial_t\phi$. *Checked by:* `check_same_rate` in `scratch/check.py`: phi: 1 ; T: C_a*T0 - C_a*T_K - C_i*T0 + C_i*T_K - L_sub*rho_i ; rho_v: rho_i - rho_v

### S8. Contract translation

The contract maps the fields as choice.json and S019 did. The ice and gas fractions add up to $\psi$, and the inverse map $\phi=\text{ice}/\psi$ returns the fields exactly wherever $\psi>0$.

$$
\text{ice}=\psi\phi,\ \text{gas}=\psi(1-\phi),\ \phi=\text{ice}/\psi,\ \text{ice}+\text{gas}=\psi
$$

*Uses:* given. *Operation:* definition and substitution round trip. *Checked by:* `check_contract` in `scratch/check.py`: ice + gas - psi = 0; round trip symbolic {phi: 0, T: 0, rho_v: 0}; numeric max error over 1000 states (psi in [1e-3,1]): 0

### S9. Parameters and names

Every numeric parameter is checked against parameters.json. The only one missing is cos_theta, which equals $\cos 90^\circ=0$ from parameters.json theta. temp0, phase_lo and phase_hi are solver values given through 'from'. The check also covers names (no Python keywords, no leading underscore, no duplicates), undeclared tokens and allowed functions.

$$
\cos\theta=\cos(90^\circ)=0\ (\text{not in parameters.json})
$$

*Uses:* given. *Operation:* compare with parameters.json; token scan. *Checked by:* `check_params` in `scratch/check.py`: all 24 valued params equal parameters.json except cos_theta=0 NOT IN parameters.json; check_schema: bad names [], duplicates False, undeclared tokens [], jsonschema not installed (schema validation not run)

### S10. Reduction at psi = 1

With $\psi=1$ and $\nabla\psi=0$, the wetting term and the grain terms vanish. What remains is the S017 S7, S015 and S014 pore equations.

$$
R_\phi|_{\psi=1}=\partial_t\phi-\tfrac{2}{\tau}\phi(1-\phi)(2\phi-1)-2\alpha_{src}\tfrac{\rho_{vs}^0}{\rho_i}\sigma\phi^2(1-\phi)^2-\tfrac{2\epsilon^2}{\tau}\nabla^2\phi
$$

*Uses:* S4, S5, S6. *Operation:* substitute $\psi=1$, $\nabla\psi=0$. *Checked by:* `check_reduction` in `scratch/check.py`: phi: F0=-2*alpha_src*phi**2*rho_vs*supersat*(1-phi)**2/rho_i - 2*phi*(1-phi)*(2*phi-1)/tau_sub + phi_t; T: F0=Cvol*T_t - L_sub*phi_t*rho_i + phi_t*(C_i-C_a)*(T_K-T0); rho_v: F0=phi_t*(rho_i-rho_v)+rho_v_t*(1-phi)

## Result

$$
\begin{aligned}&\phi:\ \psi\partial_t\phi-\tfrac{2}{\tau}\psi\phi(1-\phi)(2\phi-1)-2\alpha_{src}\psi\tfrac{\rho_{vs}^0}{\rho_i}\sigma\phi^2(1-\phi)^2-\tfrac{2\epsilon}{\tau}|\nabla\psi|\cos\theta\,\phi(1-\phi)-\nabla\cdot\big(\tfrac{2\epsilon^2}{\tau}\psi\nabla\phi\big)=0\\&T:\ C(\phi,\psi)\partial_tT+(T+T_{abs0}-T_0)(C_i-C_a)\psi\partial_t\phi-\rho_iL\psi\partial_t\phi-\nabla\cdot\big(k(\phi,\psi)\nabla T\big)=0\\&\rho_v:\ (\rho_i-\rho_v)\psi\partial_t\phi+\psi(1-\phi)\partial_t\rho_v-\nabla\cdot\big(\psi(1-\phi)D_v\nabla\rho_v\big)=0\end{aligned}
$$

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| No new terms beyond the derivations | model.json holds exactly the S014, S015, S017 and S018 results (checks return a difference of 0). Their own neglected effects (temperature dependence of $D_v$, Moure & Fu time scaling, and others) carry over unchanged. |

## Questions

- Missing from parameters.json: cos_theta. The model uses the value 0, which is $\cos 90^\circ$ for parameters.json theta. Please add cos_theta to parameters.json.
- Not blocking: as S014, S017 and choice.json noted, the $\phi$ and $\rho_v$ equations degenerate where $\psi=0$ exactly (every term vanishes), and $\rho_v$ has no storage where $\phi=1$. No regularizing term was derived, so none was added. If the solver's Jacobian is singular in the grain, should a term like $(1-\psi)\partial_t\phi$ and $(1-\psi)\partial_t\rho_v$ be derived next?
- Not blocking: from_contract uses $\phi=$ ice_fraction$/\psi$, which is 0/0 where $\psi=0$. The initial-state writer needs $\psi>0$ or a stated value of $\phi$ inside the grain.
- Not checked: jsonschema is not installed here, so the schema validation itself did not run. Names, tokens and units were checked by hand-written code. The bounds use solver values phase_lo and phase_hi for $\phi$, $[-T_{abs0}, 0]$ for $T$ (ice model, no melting), and $[0, \rho_a]$ for $\rho_v$. Please confirm that phase_lo and phase_hi have the intended values.
- Naming: the 0 C offset is the parameter T_abs0 (the parameters.json name), used as the work order's T_offset in T_K = T + T_abs0.

