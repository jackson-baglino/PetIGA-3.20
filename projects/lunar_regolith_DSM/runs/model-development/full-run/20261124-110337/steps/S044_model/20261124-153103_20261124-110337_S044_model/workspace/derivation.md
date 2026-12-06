# 20261124-110337_S044_model

Run `20261124-153103_20261124-110337_S044_model` · status **done** · written by `scripts/agentkit/render_derivation.py` from `answer.json`; do not edit by hand.

## Work order (verbatim)

> Update model.json for chosen candidate C. Start from S028's passing model.json and change one thing: replace the water equation with the S043 result. That means S043's vapor storage weight in F0, its exchange term and its flux F1 (sealed grain, no flux at psi=0). Where S043 differs from S014's storage weight, S043 replaces it. Add the named regularization delta_v, defined as rho_vs0/rho_i from parameters.json. It does not depend on eps. Mark it 'chosen, not derived uniquely' and 'consistent, not validated'. Keep the phi equation (S015, S020), the energy equation (S016) and rho_vs(T) (S022) unchanged, as answered in S043.Q5 and S042.Q4. Keep the names, units, eps source ('from': 'eps') and contract maps of S028. Every eps-dependent quantity keeps its derivation-step name. Type no numbers. State the known difference under criterion 2: what is conserved exactly is W+delta_v*rho_v.  Your inputs are in inputs/: goal.md (the goal brief; sections 6 and 7 define the required format and the output contract), parameters.json, model_format.schema.json (the exact JSON schema the code generator reads) and model_example.json (a small valid example: heat conduction through grains), the chosen model (*choice.json) and the passing derivation answers. Write model.json in your working folder: every equation of the chosen model in the form F0 - div(F1) = 0, with its fields (each with units, bounds where the field is physically bounded, and a test_range of typical values), the fixed grain field psi as an aux field, the parameters (numbers from parameters.json with their units, or solver values through 'from'), helper functions, to_contract for ice_fraction, gas_fraction, T and rho_v, and from_contract for every field. The grain fraction is 1 - psi, so ice_fraction + gas_fraction must equal psi everywhere. Inside a grain (psi = 0) a field may have no meaning, and a map such as ice_fraction/psi is 0/0 there: give such a field a 'grain_value' (its value where psi = 0, e.g. "0"), which from_contract uses at psi = 0 and nowhere else; every contract map must give finite values at psi = 0. Temperatures in the solver are in degrees C (temp0 = -20). The unknowns must include T (degrees C) and rho_v (kg m^-3) under exactly those names. Every physical number must be a value from parameters.json (as a param whose value equals it, or a solver value through 'from'); only integers and simple fractions may appear bare. Write the energy equation per unit volume so its F1 is the heat flux, and the water equation per unit volume so its F1 is the vapor mass flux. Keep every term the derivation kept. In scratch/check.py check what you can (units with pint, that the equations equal your derivation's results with SymPy) and name those checks in your steps. Return status done with result_expr "".

## Symbols

| Symbol | Meaning | Units | Typical value (SI) | Source |
|---|---|---|---|---|
| $\delta_v$ | vapor storage floor (regularization) of the water equation, rho_vs0/rho_i (S043 S7, S8); a helper function built from two params, constant, independent of eps; chosen, not derived uniquely; consistent, not validated | 1 | 9.24e-07 | introduced |
| $W$ | contract water per unit total volume, psi(rho_i phi + (1-phi) rho_v) | $\mathrm{kg\,m^{-3}}$ | 460 | introduced |
| $\rho_{vs0}$ | saturation vapor density at T_0 (parameters.json rho_vs), the existing S028 param | $\mathrm{kg\,m^{-3}}$ | 0.000849 | introduced |
| $D_v(T)$ | vapor diffusivity in air, D_v0((T+T_abs0)/T_abs0)^n_D (S013 S12), the existing S028 function | $\mathrm{m^{2}\,s^{-1}}$ | 1.9e-05 | introduced |
| $F_1$ | solver flux of the water equation, psi(1-phi) D_v grad rho_v, minus the vapor mass flux | $\mathrm{kg\,m^{-2}\,s^{-1}}$ | 5e-05 | introduced |
| $F_0$ | local part of the water residual in the solver form F0 - div F1 = 0 | $\mathrm{kg\,m^{-3}\,s^{-1}}$ | 0.001 | introduced |

## Assumptions

- **A1.** A1: Earth-laboratory conditions: air at 1 atm, around $-20\,^\circ$C (work order).
- **A2.** A2: S028's model.json passed its checks, and S043's result is taken as given; the $\phi$ equation (S015, S020), energy equation (S016) and $\rho_{vs}(T)$ (S022) stay unchanged (S043.Q5, S042.Q4).
- **A3.** A3: In unit checks, the solver $T$ (degC) counts as a temperature difference (S022 A3), as in S028.

## Derivation

### S1. Everything except water carried over from S028

The work order says to change one thing only. I built model.json from S028's model.json with a script, scratch/gen_model.py. The fields (names, units, test ranges, bounds, grain_value), the aux field $\psi$, all params (with $\epsilon$ still taken from the solver), all existing functions, the $\phi$ equation (S015, S020), the energy equation (S016), $\rho_{vs}(T)$ (S022) and both contract maps are identical. Only the model description and the $\rho_v$ field description changed.

$$
\text{model.json}\setminus\{\text{water eq.},\ \delta_v\}=\text{S028 model.json}
$$

*Uses:* given. *Operation:* copy S028 model.json; compare entry by entry. *Checked by:* `check_unchanged` in `scratch/check.py`: UNCHANGED: fields (names, units, ranges, bounds, grain_value) equal: True; aux equal: True; params equal: True; functions other than delta_v equal: True; phi eq equal: True; T eq equal: True; to_contract equal: True; from_contract equal: True; eps from: eps; name: psi_sbm_C

### S2. Named regularization delta_v

$\delta_v$ is added as the helper function delta_v $=\rho_{vs0}/\rho_i$, built from the existing params rho_vs0 and rho_i, so no number is typed. It does not contain $\epsilon$. Its value equals the parameters.json ratio and S043 S8. Its description carries the labels 'Chosen, not derived uniquely' and 'Consistent, not validated'.

$$
\delta_v=\frac{\rho_{vs0}}{\rho_i}=9.234878\times10^{-7}
$$

*Uses:* given. *Operation:* definition from S043 S8. *Checked by:* `check_delta_v` in `scratch/check.py`: DELTA_V: expr = rho_vs0/rho_i; depends on eps: False; value = 9.234878e-07; parameters.json rho_vs/rho_i = 9.234878e-07; S043 S8 value 9.234878e-07; rho_vs0 == params rho_vs: True; rho_i == params rho_i: True; labels present: True

### S3. Water equation replaced by the S043 result

Split the S043 residual into a local part $F_0$ and a flux $F_1$. $F_0$ has S043's exchange coefficient $\psi(\rho_i-\rho_v)$ and S043's vapor storage weight $\psi(1-\phi)+\delta_v$, which replaces S014's weight 1. $F_1$ stays $\psi(1-\phi)D_v\nabla\rho_v$, which is zero where $\psi=0$ (sealed grain). SymPy confirms that $F_0-\nabla\cdot F_1$ equals S043's result_expr exactly in 3D.

$$
F_0=\psi(\rho_i-\rho_v)\partial_t\phi+\big(\psi(1-\phi)+\delta_v\big)\partial_t\rho_v,\qquad F_1=\psi(1-\phi)D_v(T)\nabla\rho_v
$$

*Uses:* S2, given. *Operation:* split the S043 residual into F0 and F1. *Checked by:* `check_eq_rho_v` in `scratch/check.py`: EQ rho_v: model residual - S043 result_expr = 0; d_t(W + delta_v rho_v) - div F1 - R_model = 0; F1 at psi=0 = [0, 0, 0]; storage weight = delta_v - phi*psi + psi; exchange coef = (rho_i - rho_v)*psi

### S4. Known difference under criterion 2

Rewrite the residual of S3 in conservation form. The exactly conserved density is $W+\delta_v\rho_v$, not the contract water $W$. Integrating over a periodic or no-flux domain, the flux term sums to zero. A 1D periodic finite-volume sample shows this to round-off. So contract water changes only by $-\delta_v\,d_t\int\rho_v$, a relative $O(\delta_v)$ of the vapor content (S043 S10).

$$
F_0-\nabla\cdot F_1=\partial_t\big(W+\delta_v\rho_v\big)-\nabla\cdot F_1,\quad \frac{d}{dt}\int_\Omega (W+\delta_v\rho_v)\,dV=0
$$

*Uses:* S3. *Operation:* product rule; integrate over the domain, divergence theorem. *Checked by:* `check_conservation_numeric` in `scratch/check.py`: CONS: sum h*divF1 = 8.470e-24 (so with R=0, d/dt sum h (W + delta_v rho_v) = 0); delta_v = 9.2349e-07 (identity part in check_eq_rho_v: d_t(W + delta_v rho_v) - div F1 - R_model = 0)

### S5. Units of the water equation

Check with pint that every $F_0$ term and $\nabla\cdot F_1$ are in kg m$^{-3}$ s$^{-1}$, that $F_1$ is in kg m$^{-2}$ s$^{-1}$, and that $\delta_v$ is dimensionless when built from its params. The unchanged equations were checked in S028.

$$
[\psi(\rho_i-\rho_v)\partial_t\phi]=[(\psi(1-\phi)+\delta_v)\partial_t\rho_v]=[\nabla\cdot F_1]=\mathrm{kg\,m^{-3}s^{-1}},\ [F_1]=\mathrm{kg\,m^{-2}s^{-1}},\ [\delta_v]=1
$$

*Uses:* S3. *Operation:* dimensional analysis with pint. *Checked by:* `check_units` in `scratch/check.py`: UNITS eq rho_v: psi*(rho_i - rho_v)*phi_t -> kilogram / meter ** 3 / second ok=True; (psi*(1 - phi) + delta_v)*rho_v_t -> kilogram / meter ** 3 / second ok=True; F1 ok=True; div F1 ok=True; rho_i-rho_v ok=True; delta_v from params dimensionless=True; declared units dimensionless

### S6. Format rules, schema and contract

Scan every expression. No bare non-integer literal appears, every token is declared, and each function uses only names defined before it. A hand-written structural check of the schema finds no problems. The contract maps are unchanged from S028; they stay finite at $\psi=0$ and round-trip exactly, with ice_fraction $+$ gas_fraction $=\psi$.

$$
f_{ice}=\psi\phi,\ f_{gas}=\psi(1-\phi),\ f_{ice}+f_{gas}=\psi;\ \phi=f_{ice}/\psi\ (\psi>0),\ \phi=0\ (\psi=0)
$$

*Uses:* S1, S2, S3. *Operation:* token scan; structural schema check; numerical round trip. *Checked by:* `check_literals` in `scratch/check.py`: LITERALS: bare non-integer literals: []; bare integers: ['1', '2', '3']; undeclared tokens: []; functions use only earlier names: True | SCHEMA (manual, jsonschema not installed): problems: [] | CONTRACT: finite at all sample points incl. psi=0: True; max round-trip error: 0.00e+00

## Result

Graded SymPy form:

```

```

## Neglected effects

| Effect | Why it is left out |
|---|---|
| Contract-water drift $-\delta_v\,\frac{d}{dt}\int\rho_v$ | Not neglected: it is kept in the equation and stated as the known difference under criterion 2. Its relative size is about $\delta_v=9.2\times10^{-7}$ of the vapor content (S043 S10). |
| Every effect the derivations S013-S016, S020, S022 and S043 neglected | No term was dropped or added in writing model.json. SymPy shows that the water residual equals S043's result_expr exactly, and the other equations are byte-identical to S028. |

## Questions

- {'text': "jsonschema is not installed, so I checked model.json against the schema only with a hand-written structural check (no problems found). The runner's schema check should confirm it.", 'to': 'foreman'}
- {'text': 'delta_v is written as a helper function (expr rho_vs0/rho_i), not as a param, so that no number is typed. Please confirm that the eps-name rule and the literal rule accept this (delta_v does not depend on eps).', 'to': 'foreman'}
- {'text': 'No instructions were found in the input files.', 'to': 'foreman'}

