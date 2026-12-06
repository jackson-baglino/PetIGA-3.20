# 20261123-224245_S018_derive

Run `20261123-235707_20261123-224245_S018_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Derive one relation only: the saturation vapor density over flat ice, rho_vsI as a function of the field T (degrees C), as used in the S017 phi equation and in the S014 water equation. Use the form used by the current model (Kaempfer & Plapp 2009 / Moure & Fu 2024). Cite claim IDs, or give the printed equation number and page marked 'equation, not quote-checked'. Write it with declared functions only (e.g. exp) and named parameters from parameters.json, such as a reference saturation density, a reference temperature, latent heat, the gas constant of water vapor and the 0 C offset in K. Use no power law with a symbolic exponent, no Python keywords as names, and no numbers from memory. Check units: kg m^-3. Show that it is consistent with how S017 uses it and with the equilibrium rho_v = rho_vsI(T)(1 + d0*kappa). Also state whether 'cosd' in S017 is the constant cosine of the contact angle, and if so rename it as a scalar parameter (e.g. cos_theta). Flag any parameter that may be missing from parameters.json.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen model (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...). Declare every symbol and function you use in symbols, with units and a typical SI value at -20 C; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example phi(x, y, z, t).

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\rho_{vsI}(T)$ | declared function: saturation vapor density over flat ice in air at the local temperature T (degC); the same function S017 uses as rho_vsI(T(x, y, z, t)) | $\mathrm{kg\,m^{-3}}$ | 0.000849 | introduced |
| $T$ | temperature field T(x, y, z, t) in degrees C (solver convention) | $\mathrm{degC}$ | -20 | introduced |
| $T_K$ | absolute temperature T + T_abs0 (intermediate) | $\mathrm{K}$ | 253 | introduced |
| $\rho_a$ | density of air (parameters.json rho_a) | $\mathrm{kg\,m^{-3}}$ | 1.34 | introduced |
| $b$ | molar-mass ratio of water to dry air in the ASHRAE humidity ratio (parameters.json b_vs) | 1 | 0.62 | introduced |
| $\rho_{vs}^0$ | saturation vapor density over flat ice at T_0, a constant (parameters.json rho_vs); same name and meaning as in S017 | $\mathrm{kg\,m^{-3}}$ | 0.000849 | introduced |
| $T_0$ | reference temperature (parameters.json T0) | $\mathrm{K}$ | 253 | introduced |
| $T_{abs0}$ | 0 degrees C in kelvin (parameters.json T_abs0) | $\mathrm{K}$ | 273 | introduced |
| $K_0$ | ASHRAE coefficient 0 (parameters.json ashrae_K0); with T in K it has units K | $\mathrm{K}$ | -5.86e+03 | introduced |
| $K_1$ | ASHRAE coefficient 1 (parameters.json ashrae_K1); it cancels in the T_0-normalized form and is not in the result | 1 | 22.2 | introduced |
| $K_2$ | ASHRAE coefficient 2 (parameters.json ashrae_K2) | $\mathrm{K^{-1}}$ | 0.0138 | introduced |
| $K_3$ | ASHRAE coefficient 3 (parameters.json ashrae_K3) | $\mathrm{K^{-2}}$ | -3.4e-05 | introduced |
| $K_4$ | ASHRAE coefficient 4 (parameters.json ashrae_K4) | $\mathrm{K^{-3}}$ | 2.7e-08 | introduced |
| $K_5$ | ASHRAE coefficient 5 (parameters.json ashrae_K5) | 1 | 0.692 | introduced |
| $\exp$ | declared function: natural exponential of a dimensionless argument | 1 | 1 | introduced |
| $\ln$ | declared function: natural logarithm of a dimensionless argument | 1 | 0 | introduced |
| $\mathcal{E}(T)$ | ratio p_vs(T)/p_vs(T_0) of saturation pressures over ice (intermediate; written out in the result) | 1 | 1 | introduced |
| $p_{vs}(T)$ | saturation vapor pressure over flat ice, the solver's ASHRAE law (intermediate) | $\mathrm{Pa}$ | 103 | introduced |
| $p_{vs}^0$ | p_vs at T_0, obtained from rho_vs by inverting the humidity-ratio form (intermediate; not in parameters.json) | $\mathrm{Pa}$ | 103 | introduced |
| $p_{atm}$ | air pressure in the pores (parameters.json p_atm); it cancels in the result | $\mathrm{Pa}$ | 1.01e+05 | introduced |
| $p_u$ | 1 Pa: the unit implied by the solver's law, which gives p_vs as a bare number in Pa (intermediate; cancels) | $\mathrm{Pa}$ | 1 | introduced |
| $T_u$ | 1 K: the unit implied inside ln T of the solver's law (intermediate; cancels) | $\mathrm{K}$ | 1 | introduced |
| $\rho_v$ | vapor density field rho_v(x, y, z, t) | $\mathrm{kg\,m^{-3}}$ | 0.00085 | introduced |
| $\sigma$ | supersaturation (rho_v - rho_vsI(T))/rho_vsI(T), as in S017 (intermediate) | 1 | 0.001 | introduced |
| $d_0$ | capillary length (parameters.json d0) | $\mathrm{m}$ | 1.02e-09 | introduced |
| $\kappa$ | curvature of the ice surface, positive for convex ice | $\mathrm{m^{-1}}$ | 1e+04 | introduced |
| $L$ | latent heat of sublimation (parameters.json L_sub); used only in the Clausius-Clapeyron consistency step | $\mathrm{J\,kg^{-1}}$ | 2.83e+06 | introduced |
| $R_v$ | specific gas constant of water vapor (parameters.json R_v); used only in the consistency step | $\mathrm{J\,kg^{-1}\,K^{-1}}$ | 462 | introduced |
| $\theta$ | Young contact angle of ice on grain, through the ice (parameters.json theta) | $\mathrm{degree}$ | 90 | introduced |
| $\cos\theta$ | proposed scalar parameter replacing S017's cosd(theta): the constant cosine of the contact angle; equals 0 for theta = 90 degrees; MISSING from parameters.json | 1 | 0 | introduced |
| $R$ | residual of the defining relation of rho_vsI | $\mathrm{kg\,m^{-3}}$ | 0 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm, around $-20\,^\circ$C (work order; brief section 4). Because $p_{atm}$ cancels in S5, the result does not depend on the pore pressure once $\rho_{vs}^0$ is fixed.
- **A2.** A2: 'The form used by the current model' means the solver's law documented in parameters.json (ASHRAE $p_{vs}$ over ice in the humidity-ratio form, src/material_properties.c RhoVS_I). parameters.json rho_vs is computed with this law, and S017 declared rho_vsI as this law. The claims do not print the formula for $\rho_{vs}(T)$ from Kaempfer & Plapp or Moure & Fu, so I cite no equation number from those papers.
- **A3.** A3: With $T$ in K, the ASHRAE coefficients carry the units K ($K_0$), 1 ($K_1$, $K_5$), K$^{-1}$ ($K_2$), K$^{-2}$ ($K_3$) and K$^{-3}$ ($K_4$). parameters.json lists them as '(see meaning)'.

## Derivation

### S1. The current model's saturation law

parameters.json documents the law used by the current solver (src/material_properties.c, RhoVS_I). It is the ASHRAE saturation pressure over ice put into the humidity-ratio form. At $T_0$ it reproduces parameters.json rho_vs exactly. The claims give only the notation $\rho_{vs}^I(T)$ (Moure & Fu, claim S008 claims[0] and [14], $\rho_{vs}^I$ = saturated vapor density over ice) and the role of $\rho_{vs}(T)$ (Kaempfer & Plapp, S003 claims[5], [6]). No claim prints the formula itself, so this law is taken from parameters.json, not from a paper.

$$
p_{vs}=p_u\exp\!\Big[\frac{K_0}{T_K}+K_1+K_2T_K+K_3T_K^2+K_4T_K^3+K_5\ln\frac{T_K}{T_u}\Big],\qquad \rho_{vsI}=\frac{\rho_a\,b\,p_{vs}}{p_{atm}-p_{vs}}
$$

*Uses:* given. *Operation:* state the solver law from parameters.json (ashrae_K0..K5, b_vs). *Checked by:* `check_s1` in `scratch/check.py`: S1: solver law rho_vs(T0) = 0.0008486852771236627 ; parameters.json rho_vs = 0.0008486852771236627 ; rel diff = 0.00e+00 ; p_vs(T0) = 103.324 Pa ; units rho_a b p/(p_atm-p): kilogram / meter ** 3

### S2. Field T in degC to kelvin

The solver's field $T$ is in degrees C, but the ASHRAE law needs the absolute temperature. The offset is parameters.json T_abs0, and $T=-20\,^\circ$C corresponds to $T_0$.

$$
T_K=T+T_{abs0},\qquad T_0-T_{abs0}=-20\,^\circ\mathrm{C}
$$

*Uses:* S1, given. *Operation:* substitute $T_K=T+T_{abs0}$. *Checked by:* `check_s2` in `scratch/check.py`: S2: -20 degC in K (pint) = 253.15 ; T0 - T_abs0 = -20 degC

### S3. Normalize the pressure at T_0

Divide $p_{vs}(T_K)$ by $p_{vs}(T_0)$. $K_1$ and the hidden unit scales $p_u$ and $T_u$ cancel. Every term of the exponent is then dimensionless if $K_0$ is in K, $K_2$ in K$^{-1}$, $K_3$ in K$^{-2}$ and $K_4$ in K$^{-3}$. No power law with a symbolic exponent appears.

$$
\frac{p_{vs}(T)}{p_{vs}^0}=\mathcal{E}(T)=\exp\!\Big[K_0\Big(\tfrac{1}{T_K}-\tfrac{1}{T_0}\Big)+K_2(T_K-T_0)+K_3(T_K^2-T_0^2)+K_4(T_K^3-T_0^3)+K_5\ln\tfrac{T_K}{T_0}\Big]
$$

*Uses:* S1, S2. *Operation:* divide S1 at $T_K$ by S1 at $T_0$. *Checked by:* `check_s3` in `scratch/check.py`: S3: ln(p_vs(T)/p_vs(T0)) - ln E = 0 ; exponent term units: ['dimensionless', 'dimensionless', 'dimensionless', 'dimensionless', 'dimensionless']

### S4. Reference pressure from rho_vs

parameters.json has no $p_{vs}^0$, only $\rho_{vs}^0$. Solving the humidity-ratio form of S1 at $T_0$ for the pressure gives $p_{vs}^0$ in named parameters. Its value matches the solver's $p_{vs}(T_0)$.

$$
p_{vs}^0=\frac{p_{atm}\,\rho_{vs}^0}{\rho_a b+\rho_{vs}^0}
$$

*Uses:* S1. *Operation:* solve $\rho_{vs}^0=\rho_a b p_{vs}^0/(p_{atm}-p_{vs}^0)$ for $p_{vs}^0$. *Checked by:* `check_s4` in `scratch/check.py`: S4: p_vs0 = p_atm*rho_vs/(b*rho_a + rho_vs) ; numeric = 103.3236468 Pa ; solver p_vs(T0) = 103.3236468 Pa

### S5. Closed form; p_atm cancels

Put $p_{vs}=p_{vs}^0\mathcal{E}$ (S3) with S4 into the humidity-ratio form and multiply the numerator and denominator by $(\rho_ab+\rho_{vs}^0)/p_{atm}$. $p_{atm}$ drops out, and at $\mathcal{E}=1$ the result is $\rho_{vs}^0$. Every term is in kg m$^{-3}$.

$$
\rho_{vsI}(T)=\frac{\rho_a\,b\,\rho_{vs}^0\,\mathcal{E}(T)}{\rho_a b+\rho_{vs}^0\,[1-\mathcal{E}(T)]}
$$

*Uses:* S1, S3, S4. *Operation:* substitution of S3 and S4; cancel $p_{atm}$. *Checked by:* `check_s5` in `scratch/check.py`: S5: lhs - rhs = 0 ; p_atm in rhs: False ; rhs(E=1) = rho_vs ; units: kilogram / meter ** 3

### S6. Residual form, checked against the solver law

Write S5 as $R=0$ with $T_K=T+T_{abs0}$ written out. It matches the solver's ASHRAE law to round-off from $-60$ to $0\,^\circ$C, and it gives $\rho_{vsI}(T_0-T_{abs0})=\rho_{vs}^0$ exactly. That is the identity S017 relies on.

$$
R=\rho_{vsI}(T)-\frac{\rho_a b\rho_{vs}^0\mathcal{E}(T)}{\rho_a b+\rho_{vs}^0[1-\mathcal{E}(T)]}=0,\qquad \rho_{vsI}(T_0-T_{abs0})=\rho_{vs}^0
$$

*Uses:* S5, S2. *Operation:* move all terms to one side; evaluate against S1. *Checked by:* `check_s6` in `scratch/check.py`: S6: closed form vs solver law: -60C: 8.884569e-06 rel 3.7e-15 ; -40C: 1.055003e-04 rel 2.1e-15 ; -25C: 5.199882e-04 rel 3.1e-15 ; -20C: 8.486853e-04 rel 3.4e-15 ; -15C: 1.359346e-03 rel 4.7e-15 ; -5C: 3.311280e-03 rel 3.0e-15 ; 0C: 5.047249e-03 rel 2.4e-15 ; rho_vsI(T0 - T_abs0) - rho_vs = -2.9e-18 (check_result: final string parsed, rho_vsI(-12.5 C) = 1.708900e-03 = solver)

### S7. Agreement with Clausius-Clapeyron

This checks the law against the latent-heat and gas-constant parameters. The logarithmic slope of S6 at $T_0$ agrees within 0.3 % with the Clausius-Clapeyron slope $L/(R_vT_0^2)$ times the humidity-ratio factor $p_{atm}/(p_{atm}-p_{vs})$. So the ASHRAE law and parameters.json L_sub and R_v are consistent near $-20\,^\circ$C. S017 used the same slope, 0.0961 K$^{-1}$, in its step S4.

$$
\frac{d\ln\rho_{vsI}}{dT}\Big|_{T_0}=0.09606\ \mathrm{K^{-1}}\approx\frac{L}{R_vT_0^2}\,\frac{p_{atm}}{p_{atm}-p_{vs}^0}=0.09578\ \mathrm{K^{-1}}
$$

*Uses:* S6, given. *Operation:* differentiate $\ln\rho_{vsI}$ with respect to $T$ at $T_0$; compare. *Checked by:* `check_s7` in `scratch/check.py`: S7: d ln rho_vsI/dT at T0 = 0.09606 1/K ; L/(R_v T0^2) = 0.09568 1/K ; times p_atm/(p_atm-p_vs) = 0.09578 1/K ; rel diff = 0.003 ; units L/(R_v T^2): 1 / kelvin

### S8. Consistency with S017 and Gibbs-Thomson

S017 uses this function in $\sigma=(\rho_v-\rho_{vsI}(T))/\rho_{vsI}(T)$ and uses the constant $\rho_{vs}^0$ (parameters.json rho_vs) as the prefactor; S6 shows the two agree at $T_0$. At equilibrium ($v_n=0$), S017 step S5 gives $\sigma=d_0\kappa$. Solving for $\rho_v$ gives the criterion-3 condition, and flat ice gives $\rho_v=\rho_{vsI}(T)$. The S014 water equation does not contain $\rho_{vsI}$; it enters only through S017's drive and the flat-ice initial state of the gas (brief section 8).

$$
\frac{\rho_v-\rho_{vsI}(T)}{\rho_{vsI}(T)}=d_0\kappa\iff\rho_v=\rho_{vsI}(T)\,(1+d_0\kappa)
$$

*Uses:* S6, given. *Operation:* substitute $\sigma$ into $\sigma=d_0\kappa$; solve for $\rho_v$. *Checked by:* `check_s8` in `scratch/check.py`: S8: rho_v at sigma = d0 kappa: rho_vsI*(d0*kappa + 1) ; flat: rho_v = rho_vsI ; S017 uses rho_vsI(T(x, y, z, t)): True ; S017 uses rho_vs constant: True ; d0 kappa at kappa=1e4 1/m: 1.02e-05

### S9. cosd in S017 is a constant: rename it cos_theta

In S017, cosd(theta) is the cosine of parameters.json theta, a constant angle in degrees (S017 symbol list, step S11). So it is a scalar, not a field-dependent function. It should be a scalar parameter cos_theta, which is 0 for $\theta=90^\circ$. This parameter is not in parameters.json.

$$
\mathrm{cosd}(\theta)\;\to\;\cos\theta=\cos 90^\circ=0
$$

*Uses:* given. *Operation:* evaluate $\cos\theta$ at parameters.json theta; rename. *Checked by:* `check_s9` in `scratch/check.py`: S9: theta = 90.0 deg ; cos(theta) = 6.123e-17 ; cos_theta in parameters.json: False

## Result

$$
R=\rho_{vsI}(T)-\frac{\rho_a\,b\,\rho_{vs}^0\,\mathcal{E}(T)}{\rho_a b+\rho_{vs}^0\,[1-\mathcal{E}(T)]}=0,\quad \mathcal{E}(T)=\exp\!\Big[K_0\Big(\tfrac{1}{T+T_{abs0}}-\tfrac{1}{T_0}\Big)+K_2(T+T_{abs0}-T_0)+K_3\big((T+T_{abs0})^2-T_0^2\big)+K_4\big((T+T_{abs0})^3-T_0^3\big)+K_5\ln\tfrac{T+T_{abs0}}{T_0}\Big]
$$

Graded SymPy form:

```
rho_vsI(T(x, y, z, t)) - rho_a*b_vs*rho_vs*exp(ashrae_K0*(1/(T(x, y, z, t) + T_abs0) - 1/T0) + ashrae_K2*(T(x, y, z, t) + T_abs0 - T0) + ashrae_K3*((T(x, y, z, t) + T_abs0)**2 - T0**2) + ashrae_K4*((T(x, y, z, t) + T_abs0)**3 - T0**3) + ashrae_K5*log((T(x, y, z, t) + T_abs0)/T0))/(rho_a*b_vs + rho_vs*(1 - exp(ashrae_K0*(1/(T(x, y, z, t) + T_abs0) - 1/T0) + ashrae_K2*(T(x, y, z, t) + T_abs0 - T0) + ashrae_K3*((T(x, y, z, t) + T_abs0)**2 - T0**2) + ashrae_K4*((T(x, y, z, t) + T_abs0)**3 - T0**3) + ashrae_K5*log((T(x, y, z, t) + T_abs0)/T0))))
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Nothing dropped from the solver law | S6 matches the solver's ASHRAE law to relative round-off ($<5\times10^{-15}$) from $-60$ to $0\,^\circ$C. The normalization at $T_0$ is an exact rewrite, not an approximation. |
| Difference between the ASHRAE law and a pure Clausius-Clapeyron law $\rho_{vs}^0\exp[(L/R_v)(1/T_0-1/T_K)]$ | Not used. The logarithmic slopes differ by 0.3 % at $T_0$ (S7), so over a few K the two laws differ by about $3\times10^{-4}$ per K squared times $\Delta T^2$, which is negligible. The ASHRAE form is kept because it is what the solver uses. |
| Ideal-gas form $\rho_{vs}=p_{vs}/(R_vT_K)$ instead of the humidity ratio | Not used. The humidity-ratio form has $\rho_a$ fixed at its parameters.json value and $b=0.62$, as in the solver. Changing it would change the reduction to the current model (criterion 5). |
| Temperature dependence of $d_0$ in $\rho_v=\rho_{vsI}(1+d_0\kappa)$ | $d_0$ is evaluated at $T_0$ (parameters.json), as in Kaempfer & Plapp (S003 claims[6], [7]). Its relative change is about $1/T_0=0.4\,\%$ per K, applied to a correction $d_0\kappa\approx10^{-5}$. |

## Questions

- Please confirm the form (A2). The work order lists latent heat and $R_v$ as example parameters, which suggests a Clausius-Clapeyron law. But parameters.json states that the current solver uses the ASHRAE law, and rho_vs is computed with it, so I used the ASHRAE law. If a Clausius-Clapeyron law is preferred instead, it would be R = rho_vsI(T) - rho_vs*exp(L_sub/R_v*(1/T0 - 1/(T + T_abs0))). It agrees with the ASHRAE law at $T_0$, with a slope 0.3 % lower (S7), but it does not reproduce the solver away from $-20\,^\circ$C.
- Missing from parameters.json: cos_theta, the constant cosine of the contact angle that replaces S017's cosd(theta). Its value is 0 for theta = 90 degrees.
- Not blocking: the result needs the declared functions exp and log. log appears only as $\ln(T_K/T_0)$, whose argument is dimensionless.
- Not blocking: parameters.json gives ashrae_K0..K5 without units ('(see meaning)'). The units in A3 (K, 1, K^-1, K^-2, K^-3, 1) should be added for the unit checks. ashrae_K1 and p_atm cancel and do not appear in the result.
- Not blocking: no claim gives the printed equation for $\rho_{vs}(T)$ from Kaempfer & Plapp 2009 or Moure & Fu 2024. The law rests on parameters.json (solver source), not on a quote-checked paper equation. If a citation is required, a reading step for that equation is needed.

