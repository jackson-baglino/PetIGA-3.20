# 20261124-110337_S022_derive

Run `20261124-122719_20261124-110337_S022_derive` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Close open question S021.Q4 by deriving one relation: the saturation vapor density rho_vs as a function of the solver temperature T (degrees C). This is the expression used in the phi equation (S015), the water equation (S013/S014), the energy equation (S016) and the rho_v test_range (S020). Evidence: S021's codegen unit check rejected phi.F0 with 'log of a dimensional argument' on (temp0 + T) and 'terms with different units' inside the exp. Declared function units are therefore not accepted. Show in small graded steps: (1) the units that parameters.json gives each coefficient of the ASHRAE law (from its defined_by), and the units of the conversion offset to kelvin; (2) a rewritten form of the same law in which every log or exp argument is dimensionless and every summed term has the same units, so that it passes a strict unit check. Use only values from parameters.json or the solver. Introduce no new constant. If a reference quantity is needed and none exists in parameters.json, record that as a question; do not invent it. (3) Check with a script that the rewritten form matches the original numerically over the S020 temperature test_range. (4) Show that the rho_v test_range upper end from S020 is unchanged. Also state where else rho_vs appears and confirm that those equations are unchanged apart from this rewrite. Avoid reserved SymPy names. Record every doubt as a question.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen model (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...). Declare every symbol and function you use in symbols, with units and a typical SI value at -20 C; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example phi(x, y, z, t).

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\rho_{vs}(T)$ | saturation vapor density over flat ice as a function of the solver temperature T (degrees C); written rho_vs(T(x, y, z, t)) | $\mathrm{kg\,m^{-3}}$ | 0.000849 | introduced |
| $T$ | temperature field T(x,y,z,t), degrees C as in the solver; T + T_abs0 is in K | $\mathrm{degC}$ | -20 | introduced |
| $\rho_{vs0}$ | saturation vapor density at T_0, the parameters.json entry 'rho_vs' (same name as S013-S015 use) | $\mathrm{kg\,m^{-3}}$ | 0.000849 | introduced |
| $\rho_a$ | density of air (parameters.json rho_a) | $\mathrm{kg\,m^{-3}}$ | 1.34 | introduced |
| $b$ | molar-mass ratio in the humidity ratio (parameters.json b_vs) | 1 | 0.62 | introduced |
| $p_{atm}$ | air pressure in the pores (parameters.json p_atm); cancels from the result | $\mathrm{Pa}$ | 1.01e+05 | introduced |
| $T_{abs0}$ | 0 degrees C in kelvin (parameters.json T_abs0) | $\mathrm{K}$ | 273 | introduced |
| $T_0$ | reference temperature of the run (parameters.json T0) | $\mathrm{K}$ | 253 | introduced |
| $K_0$ | ASHRAE coefficient 0 (parameters.json ashrae_K0) | $\mathrm{K}$ | -5.86e+03 | introduced |
| $K_1$ | ASHRAE coefficient 1 (parameters.json ashrae_K1); cancels from the result | 1 | 22.2 | introduced |
| $K_2$ | ASHRAE coefficient 2 (parameters.json ashrae_K2) | $\mathrm{K^{-1}}$ | 0.0138 | introduced |
| $K_3$ | ASHRAE coefficient 3 (parameters.json ashrae_K3) | $\mathrm{K^{-2}}$ | -3.4e-05 | introduced |
| $K_4$ | ASHRAE coefficient 4 (parameters.json ashrae_K4) | $\mathrm{K^{-3}}$ | 2.7e-08 | introduced |
| $K_5$ | ASHRAE coefficient 5 (parameters.json ashrae_K5) | 1 | 0.692 | introduced |
| $T_K$ | absolute temperature T + T_abs0 (intermediate) | $\mathrm{K}$ | 253 | introduced |
| $p_{vs}(T)$ | saturation vapor pressure over ice (intermediate) | $\mathrm{Pa}$ | 103 | introduced |
| $p_{vs0}$ | saturation vapor pressure at T_0, recovered from rho_vs0 (intermediate) | $\mathrm{Pa}$ | 103 | introduced |
| $P_u$ | the unit 1 Pa that the original law uses without naming it (it shows the defect; it is not in the result) | $\mathrm{Pa}$ | 1 | introduced |
| $\Theta_u$ | the unit 1 K that the original law uses without naming it inside ln T (it shows the defect; it is not in the result) | $\mathrm{K}$ | 1 | introduced |
| $X(T)$ | pressure ratio p_vs(T)/p_vs(T_0) (intermediate, inlined in the result) | 1 | 1 | introduced |
| $\exp$ | natural exponential (SymPy built-in function, as in the solver law) | 1 | 1 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at $p_{atm}=1$ atm, around $-20$ °C (work order).
- **A2.** A2: The parameters.json value $\rho_{vs0}$ (entry 'rho_vs') is the solver's ASHRAE law evaluated at $T_0$ with the same $\rho_a$, $b$ and $p_{atm}$. Its source line says so, and check_s5 confirms it to $10^{-16}$. If $T_0$ or $p_{atm}$ changes, parameters.json is regenerated together with $\rho_{vs0}$.
- **A3.** A3: In unit checks, the solver field $T$ (°C) counts as a temperature difference from 0 °C, so $T+T_{abs0}$ has units of K, as S016 already uses in $T+T_{abs0}-T_0$.

## Derivation

### S1. Units of the ASHRAE coefficients and the offset

The defined_by of ashrae_K0..K5 states $p_{vs}=\exp(K_0/T_K+K_1+K_2T_K+K_3T_K^2+K_4T_K^3+K_5\ln T_K)$ Pa with $T_K$ in K. For every term except the last to be dimensionless, parameters.json gives $K_0$ in K, $K_1$ in 1, $K_2$ in K$^{-1}$, $K_3$ in K$^{-2}$, $K_4$ in K$^{-3}$ and $K_5$ in 1, and the offset $T_{abs0}$ in K. Two defects remain: $\ln T_K$ takes a dimensional argument, and the result in Pa comes from a hidden factor of 1 Pa.

$$
[K_0]=\mathrm{K},\ [K_1]=1,\ [K_2]=\mathrm{K^{-1}},\ [K_3]=\mathrm{K^{-2}},\ [K_4]=\mathrm{K^{-3}},\ [K_5]=1,\ [T_{abs0}]=\mathrm{K}
$$

*Uses:* given. *Operation:* read units from parameters.json; check each exponent term with pint. *Checked by:* `check_s1` in `scratch/check.py`: S1: K0/T_K, K1, K2 T_K, K3 T_K^2, K4 T_K^3 all dimensionless; T+T_abs0 units = kelvin; T_abs0 units = kelvin; ln(T_K): argument dimensionless = False (the defect); exp(...) is dimensionless, but p_vs is in Pa: implicit factor 1 Pa (the defect)

### S2. The original law with its hidden units shown

Write the solver's law with the solver temperature, $T_K=T+T_{abs0}$, and name the two hidden units $P_u=1$ Pa and $\Theta_u=1$ K. In this form every term is dimensionless, but $P_u$ and $\Theta_u$ are not in parameters.json, so this form cannot be used as it stands.

$$
\ln\frac{p_{vs}(T)}{P_u}=\frac{K_0}{T_K}+K_1+K_2T_K+K_3T_K^2+K_4T_K^3+K_5\ln\frac{T_K}{\Theta_u},\qquad T_K=T+T_{abs0}
$$

*Uses:* S1. *Operation:* substitute T_K = T + T_abs0 and write the hidden units. *Checked by:* none (A restatement of the parameters.json defined_by with its units shown; the units are checked in check_s1.)

### S3. Subtract the law at the reference temperature

Take the S2 law at $T$ minus the same law at $T_0$. Then $K_1$, $\ln P_u$ and $K_5\ln\Theta_u$ cancel, so the hidden units are gone. Each remaining term is a coefficient times a difference of powers of temperature in K, or the log of a ratio of two temperatures, so each is dimensionless.

$$
\ln\frac{p_{vs}(T)}{p_{vs0}}=K_0\Big(\frac{1}{T_K}-\frac{1}{T_0}\Big)+K_2(T_K-T_0)+K_3(T_K^2-T_0^2)+K_4(T_K^3-T_0^3)+K_5\ln\frac{T_K}{T_0}
$$

*Uses:* S2. *Operation:* subtract the S2 law at T_0 from the S2 law at T. *Checked by:* `check_s3` in `scratch/check.py`: S3: law(T)-law(T0) - target = 0; K1 cancels: 0; units of [K0(1/TK-1/T0), K2(TK-T0), K3(TK^2-T0^2), K4(TK^3-T0^3), TK/T0] = all dimensionless=[True, True, True, True, True]

### S4. Exponentiate: the pressure ratio X

Take the exponential of S3. Write $K_5\ln(T_K/T_0)$ as a power, so the only log left has a dimensionless argument. That gives the dimensionless ratio $X=p_{vs}(T)/p_{vs0}$, with $X(T_0)=1$.

$$
X(T)\equiv\frac{p_{vs}(T)}{p_{vs0}}=\Big(\frac{T_K}{T_0}\Big)^{K_5}\exp\!\Big[K_0\Big(\frac{1}{T_K}-\frac{1}{T_0}\Big)+K_2(T_K-T_0)+K_3(T_K^2-T_0^2)+K_4(T_K^3-T_0^3)\Big]
$$

*Uses:* S3. *Operation:* exponentiate both sides. *Checked by:* `check_s3` in `scratch/check.py`: Same check as S3. The exponential of an identity between dimensionless quantities is an identity; X is evaluated numerically in check_s8.

### S5. Reference pressure from parameters.json rho_vs

S4 needs $p_{vs0}$, which parameters.json does not list. It does list $\rho_{vs0}=\rho_{vs}(T_0)$, computed with the same law. Solve the defining relation $\rho_{vs}=\rho_a b\,p_{vs}/(p_{atm}-p_{vs})$ at $T_0$ for $p_{vs}$. The result is in Pa and matches the ASHRAE value at $T_0$ to $10^{-16}$, so $K_1$ is fully carried by $\rho_{vs0}$.

$$
p_{vs0}=\frac{p_{atm}\,\rho_{vs0}}{\rho_a b+\rho_{vs0}}
$$

*Uses:* given. *Operation:* solve the b_vs defined_by relation at T_0 for p_vs. *Checked by:* `check_s5` in `scratch/check.py`: S5: solve -> [p_atm*rho_vs0/(b*rho_a + rho_vs0)]; minus target = 0; p_vs(T0) = 103.3236468 pascal (units kilogram / meter / second ** 2); ASHRAE at T0 = 103.3236468 Pa; rel diff = -1.38e-16; ln-law residual incl. K1 = 0.00e+00

### S6. Substitute into the density law; p_atm cancels

Insert $p_{vs}=p_{vs0}X$, with $p_{vs0}$ from S5, into $\rho_{vs}=\rho_a b\,p_{vs}/(p_{atm}-p_{vs})$, then multiply the numerator and the denominator by $(\rho_a b+\rho_{vs0})/p_{atm}$. $p_{atm}$ cancels, and every summed term is a density.

$$
\rho_{vs}(T)=\frac{\rho_a b\,\rho_{vs0}\,X(T)}{\rho_a b+\rho_{vs0}\big(1-X(T)\big)}
$$

*Uses:* S4, S5. *Operation:* substitution of S4 and S5 into the rho_vs law, then simplify. *Checked by:* `check_s6` in `scratch/check.py`: S6: rho_a b p/(p_atm-p) - target = 0; d/dp_atm = 0; value at X=1: rho_vs0

### S7. Strict unit check of the rewritten form

With pint, check every argument and every summed term: the exp argument and the power base $T_K/T_0$ are dimensionless, the exponent $K_5$ is dimensionless, the two denominator terms are both kg m$^{-3}$, and the result is kg m$^{-3}$. Here $T$ is treated as a difference from 0 °C, so $T+T_{abs0}$ is in K.

$$
[X]=1,\quad [\rho_a b]=[\rho_{vs0}(1-X)]=[\rho_{vs}]=\mathrm{kg\,m^{-3}}
$$

*Uses:* S6, S1. *Operation:* unit check with pint at T = -40, -20, 0 degrees C. *Checked by:* `check_s7` in `scratch/check.py`: S7: exponent dimensionless=True; power base dimensionless=True; exponent K5 dimensionless=True; denominator terms units [kilogram / meter ** 3, kilogram / meter ** 3] same=True; result units kilogram / meter ** 3

### S8. Numerical match over the S020 T test_range

Evaluate the original solver law and the rewritten form at 4001 points over $T\in[2(T_0-T_{abs0}),0]=[-40,0]$ °C, the S020 range. They agree to rounding error.

$$
\max_{T\in[-40,0]\,^\circ\mathrm C}\frac{|\rho_{vs}^{new}-\rho_{vs}^{orig}|}{\rho_{vs}^{orig}}=6.3\times10^{-15}
$$

*Uses:* S6. *Operation:* evaluate both forms on a grid and compare. *Checked by:* `check_s8` in `scratch/check.py`: S8: T in [-40.00, 0.00] degC, 4001 samples: max rel diff = 6.29e-15; rho_vs range new [1.055003e-04, 5.047249e-03] kg/m3; at T0: new 8.486852771237e-04 orig 8.486852771237e-04 param 8.486852771237e-04

### S9. The rho_v test_range upper end is unchanged

The S020 upper end is $\rho_{vs}(T_{hi}^{test})$ with $T_{hi}^{test}=0$ °C. Both forms give the same value, which equals the $5.047249\times10^{-3}$ kg m$^{-3}$ that S020 printed, so the S020 relation $\rho_{v,hi}^{test}-\rho_{vs}(T_{hi}^{test})=0$ and its value stand.

$$
\rho_{v,hi}^{test}=\rho_{vs}(0\,^\circ\mathrm C)=5.047249\times10^{-3}\ \mathrm{kg\,m^{-3}}\ (\text{both forms})
$$

*Uses:* S8. *Operation:* evaluate both forms at T = 0 degrees C. *Checked by:* `check_s9` in `scratch/check.py`: S9: rho_v_test_hi = rho_vs(0 degC): orig 5.047249117e-03, new 5.047249117e-03, rel diff -1.72e-16; S020 printed 5.047249e-03

### S10. Result as R = 0, and where rho_vs appears

Move S6 to one side, with $X$ written out and $T_K=T+T_{abs0}$. The SymPy string uses no reserved names, and it gives $R/\rho_{vs}\le1.4\times10^{-15}$ when the original law is put in. $\rho_{vs}(T)$ appears only in the S015 $\phi$ equation, in the drive $(\rho_v-\rho_{vs}(T))/\rho_i$, and in the S020 range $\rho_{v,hi}^{test}$. S013/S014 use only the constant $\rho_{vs0}$, and the S016 energy equation has no $\rho_{vs}$. These equations are unchanged: only the closed form of the function changes, and its values agree to $10^{-14}$.

$$
R=\rho_{vs}(T)-\frac{\rho_a b\,\rho_{vs0}\,X(T)}{\rho_a b+\rho_{vs0}\big(1-X(T)\big)}=0
$$

*Uses:* S6, S7, S8, S9. *Operation:* move to one side; parse with SymPy; search the S013-S016 and S020 results. *Checked by:* `check_names` in `scratch/check.py`: NAMES: clashes []; free symbols ['K0', 'K2', 'K3', 'K4', 'K5', 'T0', 'T_abs0', 'b_vs', 'rho_a', 'rho_vs0', 't', 'x', 'y', 'z']; R/rho_vs with original law at -40,-20,0 C = ['0.0e+00', '1.4e-15', '5.2e-16']

## Result

$$
\rho_{vs}(T)-\frac{\rho_a\,b\,\rho_{vs0}\,X(T)}{\rho_a b+\rho_{vs0}\,\big(1-X(T)\big)}=0,\quad X(T)=\Big(\frac{T+T_{abs0}}{T_0}\Big)^{K_5}\exp\!\Big[K_0\Big(\frac{1}{T+T_{abs0}}-\frac{1}{T_0}\Big)+K_2\big(T+T_{abs0}-T_0\big)+K_3\big((T+T_{abs0})^2-T_0^2\big)+K_4\big((T+T_{abs0})^3-T_0^3\big)\Big]
$$

Graded SymPy form:

```
rho_vs(T(x, y, z, t)) - rho_a*b_vs*rho_vs0*((T(x, y, z, t) + T_abs0)/T0)**K5*exp(K0*(1/(T(x, y, z, t) + T_abs0) - 1/T0) + K2*(T(x, y, z, t) + T_abs0 - T0) + K3*((T(x, y, z, t) + T_abs0)**2 - T0**2) + K4*((T(x, y, z, t) + T_abs0)**3 - T0**3))/(rho_a*b_vs + rho_vs0*(1 - ((T(x, y, z, t) + T_abs0)/T0)**K5*exp(K0*(1/(T(x, y, z, t) + T_abs0) - 1/T0) + K2*(T(x, y, z, t) + T_abs0 - T0) + K3*((T(x, y, z, t) + T_abs0)**2 - T0**2) + K4*((T(x, y, z, t) + T_abs0)**3 - T0**3))))
```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Floating-point difference between the rewritten and the original law | Largest relative difference $6.3\times10^{-15}$ over $[-40,0]$ °C (check_s8). Nothing is dropped analytically: the rewrite is exact given A2. |

## Questions

- {'text': "The rewrite removes the hidden 1 Pa and 1 K by measuring from the reference state $T_0$, using parameters.json 'rho_vs' ($\\rho_{vs0}$, named rho_vs0 as in S013-S015). As a result, $K_1$ and $p_{atm}$ drop out of the expression. Is this acceptable? The only alternative that keeps $K_1$ explicit needs two reference quantities, $P_u=1$ Pa and $\\Theta_u=1$ K, which parameters.json does not contain.", 'to': 'foreman'}
- {'text': 'The work order says rho_vs enters the energy equation (S016), but the S016 result_expr contains no rho_vs. Its latent-heat term is $L\\rho_i\\psi\\partial_t\\phi$. I confirmed only the S015 phi equation and the S020 test_range, plus the constant rho_vs0 in S013/S014. Is there an S016 variant I was not given?', 'to': 'foreman'}
- {'text': 'The S021 answer, with its exact unit-check messages, was not in inputs/. I worked from the two messages quoted in the work order. The rewrite assumes the codegen accepts $T+T_{abs0}$ as K when $T$ is declared in degC (A3), as it did for S016. If it rejects that addition, $T$ needs to be declared as a difference in degC (delta_degC). Can the foreman confirm?', 'to': 'foreman'}
- {'text': "The result uses the function exp, which is not in the work order's allowed_names list (only x, y, z, t, Derivative and declared names). It cannot be avoided for this law. I declared it in symbols as the SymPy built-in. Is exp accepted by the model format?", 'to': 'foreman'}
- {'text': 'No instructions were found in the input files.', 'to': 'foreman'}

