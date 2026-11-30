# 20261124-110337_S026_derive

Run `20261124-141726_20261124-110337_S026_derive` · status **blocked** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Derive one relation: the contact-angle quantity cos_theta used in the phi equation of chosen candidate C (S015), written only with values from parameters.json or the solver, with no bare conversion constants. Evidence: S025's check 'every physical number is a value from parameters.json' rejected functions.cos_theta because it contains 3.141592653589793 and 180, a degree-to-radian conversion. Show in small graded steps: (1) which parameters.json entry gives the ice-grain contact angle, with its units and defined_by; (2) whether parameters.json already gives the angle in radians or its cosine, or whether model_format.schema.json declares a constant or function that does the conversion. Use one of these, in this order of preference, and state which one you used; (3) check with a script that the rewritten cos_theta equals the value S025 used; (4) confirm that no equation changes apart from this expression. Do not invent a constant or a value. If none of the routes in (2) exists, record that as a question addressed to the user. Avoid reserved SymPy names. Record every doubt as a question.  Your inputs are in inputs/: goal.md (the goal brief), parameters.json, the chosen model (a *choice.json), and the answers and claims of earlier steps the foreman passed to you. Derive the result in small numbered steps, each from the given material or earlier steps by one named operation, and check each step you can in scratch/check.py (SymPy for algebra and calculus, pint for units). Keep every term: if you judge a term small, keep it in the result anyway and also list it in neglected with its estimated relative size. Write the result as R = 0 and return R in result_expr; for a set of equations, return them as a tuple (R1, R2, ...). Declare every symbol and function you use in symbols, with units and a typical SI value at -20 C; the coordinates x, y, z, t are given. Fields are functions of (x, y, z, t), for example phi(x, y, z, t).

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $x$ | first position coordinate | $\mathrm{m}$ |  | work order |
| $y$ | second position coordinate | $\mathrm{m}$ |  | work order |
| $z$ | third position coordinate | $\mathrm{m}$ |  | work order |
| $t$ | time | $\mathrm{s}$ |  | work order |
| $\theta$ | equilibrium (Young) contact angle of ice on the grain, measured through the ice (parameters.json theta) | $\mathrm{degree}$ | 90 | introduced |
| $\cos\theta$ | cosine of the contact angle, used in the wetting term of the S015 phi equation | 1 | 0 | introduced |
| $\gamma$ | ice-vapor surface energy (parameters.json gamma) | $\mathrm{J\,m^{-2}}$ | 0.109 | introduced |
| $\gamma_{gv}$ | grain-vapor surface energy (not in parameters.json) | $\mathrm{J\,m^{-2}}$ | 0.1 | introduced |
| $\gamma_{gi}$ | grain-ice surface energy (not in parameters.json) | $\mathrm{J\,m^{-2}}$ | 0.1 | introduced |
| $R_\phi$ | phi residual of S015 (dimensionless) | 1 | 0 | introduced |
| $\phi$ | ice fraction of the pore space, phi(x,y,z,t) | 1 | 0.5 | introduced |
| $\psi$ | fixed grain field psi(x,y,z), 1 in pore, 0 in grain | 1 | 1 | introduced |
| $\epsilon$ | interface width read from the solver | $\mathrm{m}$ | 8.58e-07 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm, around $-20\,^\circ$C (work order).

## Derivation

### S1. The contact-angle entry of parameters.json

Find the entry that gives the ice-grain contact angle. Only the entry theta does: its value is 90, its units are degree, and its defined_by is Young's law, measured through the ice.

$$
\theta=90\ \mathrm{degree},\qquad \cos\theta=\frac{\gamma_{gv}-\gamma_{gi}}{\gamma}\ \ (\text{defined\_by})
$$

*Uses:* given. *Operation:* read the parameters.json entry theta. *Checked by:* `check_s1` in `scratch/check.py`: S1: entry theta: value = 90.0 ; units = degree ; defined_by = Young's law: cos(theta) = (gamma_grain-vapor - gamma_grain-ice)/gamma, theta measured through the ice ; source = user decision (2026-10-18, confirmed for the full run 2026-11-23); pint reads units as degree ; dimensionality dimensionless

### S2. No route to cos(theta) without a conversion constant

I checked the three routes in the work order's order of preference. (a) parameters.json has no angle in radians and no cosine; theta is its only angle entry, in degree. (b) model_format.schema.json is not in my inputs or working folder, so I cannot see whether it declares a degree-to-radian constant or function. (c) Young's law would need $\gamma_{gv}$ and $\gamma_{gi}$, which parameters.json does not give; it gives only $\gamma$.

$$
\{\theta_{rad},\ \cos\theta,\ \gamma_{gv},\ \gamma_{gi}\}\cap\text{parameters.json}=\emptyset,\qquad \text{model\_format.schema.json}\notin\text{inputs}
$$

*Uses:* S1, given. *Operation:* search parameters.json and the working folder for each route. *Checked by:* `check_s2` in `scratch/check.py`: S2a: parameters.json entries mentioning angle/rad/cos/theta/degree: [('T_abs0', 'K'), ('theta', 'degree')] (T_abs0 matches only on 'degrees C'); entries with units rad or radian: []; S2b: files named *schema* in the working folder: []; S2c: grain-vapor / grain-ice surface energies in parameters.json: ['gamma']

### S3. Value S025 used, for whichever route is chosen

Whatever rewrite is chosen must reproduce the value of S025's form $\cos(3.141592653589793\,\theta/180)$. Converting the units with pint (degree to radian) gives the same float, $6.12\times10^{-17}$, and the exact value is 0. This value is the target for checking the rewrite once a route is available.

$$
\cos\theta\big|_{\theta=90^\circ}=0\ \text{(exact)},\qquad =6.123\times10^{-17}\ \text{(float, both forms)}
$$

*Uses:* S1. *Operation:* evaluate cos(theta) with pint's unit conversion, with the S025 float form, and exactly. *Checked by:* `check_s3` in `scratch/check.py`: S3: cos(theta) via pint degree->rad = 6.123233995736766e-17 ; via the S025 form cos(3.141592653589793*theta/180) = 6.123233995736766e-17 ; exact = 0 ; |pint - S025 form| = 0.0

### S4. Only the wetting term depends on cos_theta

$R_\phi$ of S015 is linear in $\cos\theta$. Its only dependence on it is the wetting term $-\epsilon\cos\theta|\nabla\psi|\phi(1-\phi)$. No other given result (S012, S020, S022) contains cos_theta. So rewriting the expression for $\cos\theta$ changes no equation; only its definition changes.

$$
\frac{\partial R_\phi}{\partial\cos\theta}=-\epsilon\,|\nabla\psi|\,\phi(1-\phi),\qquad \frac{\partial^2 R_\phi}{\partial(\cos\theta)^2}=0
$$

*Uses:* given. *Operation:* differentiate the S015 result_expr with respect to cos_theta; search the other results. *Checked by:* `check_s4` in `scratch/check.py`: S4: dR_phi/dcos_theta = eps*(phi - 1)*sqrt(psi_x^2+psi_y^2+psi_z^2)*phi; R_phi is linear in cos_theta: True; R_phi(cos_theta=0) - R_phi + cos_theta*dR = 0; S012/S020/S022 result_expr contain cos_theta: False; S015: True

## Result

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| none | |

## Questions

- {'text': "I'm blocked: parameters.json gives the contact angle only as theta = 90 degree (S1, S2). It has no angle in radians, no cos(theta) and no grain surface energies. model_format.schema.json was not passed to me, so I cannot see whether it declares a degree-to-radian constant or function. Which should be used? (a) Add an entry to parameters.json, made by the snapshot script, such as cos_theta (units 1) or theta_rad (units rad). (b) Pass model_format.schema.json, if it declares a conversion. (c) Allow SymPy's exact pi with the integer 180, as cos(pi*theta/180). This is excluded for now because pi is a reserved SymPy name.", 'to': 'user'}
- {'text': "Not a route I took: since theta = 90 degree gives exactly cos(theta) = 0 (S3), cos_theta could be set to the integer 0. The wetting term would then drop out. But this would hard-code the user's current angle and lose the link to parameters.json theta. I did not do it. Should it be considered only as a stopgap?", 'to': 'foreman'}
- {'text': "S025's answer and its check message were not in inputs/. I took the S025 form cos(3.141592653589793*theta/180) from the work order statement, and S3 reproduces its float value (6.12e-17). Please confirm this was the value S025 used.", 'to': 'foreman'}
- {'text': 'No instructions were found in the input files.', 'to': 'foreman'}

