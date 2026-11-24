# Models as data: codegen and `-residual_model generated`

**What it is.** A model is written as data in a `model.json` file: its fields, the fixed grain indicator $\psi$,
parameters, material laws, and for each field the two parts of its weak residual. `codegen.py` turns that file
into C kernels with an exact Jacobian (SymPy differentiates; nobody writes C). One generic point loop,
`src/assembly_generated.c`, runs any compiled model behind `-residual_model generated`. The default stays A1;
the 3-field code path is not touched.

For field $i$ the weak residual at a quadrature point is

$$R_{ai} = w\Big(N_a F_{0,i} + \sum_l \partial_l N_a\, F_{1,il}\Big),$$

which is the strong form $F_{0,i} - \nabla\cdot F_{1,i} = 0$ with natural boundaries ($w = r$ with `-axisym`,
as in A1). The Jacobian uses $\partial F/\partial u$, $\partial F/\partial \dot u$ and
$\partial F/\partial(\nabla u)$ of both parts, all generated.

## How to use it

```bash
# 1. write the model (format: scripts/model_development/codegen/model.schema.json)
# 2. compile it into src/generated/ (adds it to the registry next to the others)
venv_workflows/bin/python scripts/model_development/codegen/codegen.py <model.json> --out src/generated/
make
# 3. psi file and, if wanted, an initial state (numpy only)
venv_lunar/bin/python scripts/model_development/codegen/write_state.py aux --opts inputs/solver.opts <geom.opts> \
    --layer y:25e-6:75e-6:1e-6 --out psi.dat
venv_lunar/bin/python scripts/model_development/codegen/write_state.py state --opts inputs/solver.opts <geom.opts> \
    --contract-py src/generated/gen_<name>_contract.py --aux psi.dat --set T=-20 --par temp0=-20 --out state.dat
# 4. self-test, then run, through the run script (flags after --)
./scripts/Studio/run_lunar.sh <geom> <exp> tag -- -residual_model generated -generated_model <name> \
    -psi_file psi.dat -test_generated 1
./scripts/Studio/run_lunar.sh <geom> <exp> tag -- -residual_model generated -generated_model <name> \
    -psi_file psi.dat -gen_dirichlet "T:x0=-20.5,T:x1=-19.5" [-initial_cond state.dat -t_start 0 -dt_start 1e-4]
```

`codegen.py --check` regenerates in memory and fails if a committed file differs. `--strict-units` turns the pint
unit warnings into errors (it caught a wrong unit in `check_two_field.json` while it was being written).

A short `model.json` (the full one is `scripts/model_development/codegen/models/heat_psi.json`):

```json
{"name": "heat_psi",
 "fields": [{"name": "T", "units": "K", "test_range": ["temp0 - 1", "temp0 + 1"]}],
 "aux": [{"name": "psi", "units": "1", "default": 1}],
 "params": [{"name": "temp0", "units": "K", "from": "temp0"},
            {"name": "k_pore", "units": "W/(m*K)", "value": 0.02}, {"name": "k_grain", "units": "W/(m*K)", "value": 2.0},
            {"name": "C_pore", "units": "J/(m^3*K)", "value": 1400.0}, {"name": "C_grain", "units": "J/(m^3*K)", "value": 2.4e6}],
 "functions": [{"name": "k", "expr": "psi*k_pore + (1 - psi)*k_grain"},
               {"name": "C", "expr": "psi*C_pore + (1 - psi)*C_grain"}],
 "equations": {"T": {"F0": "C*T_t", "F1": "k*grad_T_i"}},
 "to_contract": {"ice_fraction": "0", "gas_fraction": "psi", "T": "T", "rho_v": "0"},
 "from_contract": {"T": "T"}}
```

Names in an equation: each field `u`, its rate `u_t`, its gradient `grad_u_x/_y/_z`, each aux field and its
gradient, the parameters, earlier functions, and `x, y, z, t`. `F1` is a list `[x, y, z]`, keys `F1x/F1y/F1z`, or
one string in which `grad_<name>_i` stands for component $i$. Expressions pass the whitelist of
`blind.py`'s `parse` (characters, declared names only), names may not start with `_`, and only `exp log sqrt
tanh sinh cosh sin cos Abs Max Min` may be called. A parameter is a number or a solver value (`from`: `eps`,
`mob_sub`, `alph_sub`, `temp0`, `hum0`, `xi_T`, `xi_v`, `rho_ice`, ..., listed in the schema); any parameter can be
overridden with `-gen_<name>`. A kink (`Max`, `Min`, `Abs`) is differentiated as a step that is 0 at the kink.

**Outputs** (run folder): `sol_NNNNN.dat` (the fields), `contract_NNNNN.dat` (ice_fraction, gas_fraction, $T$,
$\rho_v$), `aux.dat` and `igasol.dat` at step 0, all PETSc binary in natural node order and readable with
igakit's `PetIGA().read_vec(file, nrb)` as `pplib`'s neighbors do; `gen_evo.dat` (one row per step: domain
integrals of the contract quantities, of gas_fraction $\cdot\rho_v$ and of each $F_{1,il}$, taken with
$\dot u = 0$); `SSA_evo.dat` in the solver's 8-column layout, so `-initial_cond` restarts find $t$ and
$\Delta t$; `gen_info.txt` (model, sha256, parameter values). `src/generated/` is copied into the run folder,
and each `gen_<name>.c` holds its `model.json` verbatim with its sha256.

## What was checked

All runs went through `scripts/model_development/run_test.sh` (draft mode, one at a time, 1 rank), test list
`tests/tests.json`, results under `~/SimulationResults/lunar_regolith_DSM/scratch/codegen_tests/<id>/`
(run folders `<id>/runs/<geometry>/<timestamp>_..._md_<id>`, 2026-11-23 20:08 to 20:10).

**A1 written as data equals `Residual_A1` (G01).** `models/A1.json` is `Residual_A1` with the laws of
`material_properties.c`. On one random state ($\phi \in [0.02, 0.98]$, away from the clamps and the air floor;
$T = T_0 \pm 1$ K; $\rho_v = (1 \pm 0.1)\rho_{vs}(T_0)$; random rates), sinter-pair mesh:

| | $\phi$ | $T$ | $\rho_v$ |
|---|---|---|---|
| $\lVert F_{gen} - F_{A1}\rVert / \lVert F_{A1}\rVert$ | $1.1\times10^{-14}$ | $1.0\times10^{-16}$ | $1.4\times10^{-16}$ |
| Jacobian vs FD, $U$ and $\dot U$ together (shift 10) | $3.5\times10^{-11}$ | $9.1\times10^{-9}$ | $2.9\times10^{-9}$ |
| Jacobian vs FD, $U$ only | $3.0\times10^{-8}$ | $9.1\times10^{-9}$ | $3.4\times10^{-9}$ |
| Jacobian vs FD, $\dot U$ only | $2.6\times10^{-16}$ | $2.9\times10^{-13}$ | $6.4\times10^{-16}$ |

Worst of 3 random directions, $\lVert Jv - \mathrm{FD}\rVert/\lVert Jv\rVert$. D1's combined check gave
$1.0\times10^{-11}$, $1.7\times10^{-8}$, $6.9\times10^{-10}$ (`studies/derived_model/README.md`); the
regression run G03 reproduces those numbers today, and D1 = A1 to $1.8\times10^{-16}$.
The $\dot U$-only difference uses a step of 1 (exact for $F$ up to quadratic in $\dot U$): with $10^{-7}$
it was $3\times10^{-6}$ on A1, round-off of the gradient terms, not a Jacobian error.

**Other models through the same loop.** `heat_psi` with a layered $\psi$ file (G02) and `check_two_field`
(G04: two fields in mixed form, $\nabla\psi$, a coordinate, `Min`/`Abs`; not physical): every Jacobian
check $\le 2.3\times10^{-8}$.

**The $\psi$ path: layered composites (L1 to L6).** `heat_psi` with $k = \psi k_p + (1-\psi)k_g$,
$k_p = 0.02$, $k_g = 2.0$ W m$^{-1}$K$^{-1}$, a pore layer $[25, 75]$ µm in 100 µm with tanh edges of width
$w$, $\Delta T = 1$ K across $x$, run to steady state (100 s). $k_{eff} = \int F_{1,x}\,dV/(\Delta T A)$.
"Diffuse" is the exact average of $k(\psi)$ over the $\psi$ field the solver read (igakit, 400001 points).

| Case | $w$ | $k_{eff}$ | vs sharp | vs diffuse | Test |
|---|---|---|---|---|---|
| series (1D, harmonic 0.03960) | 1.0 µm | 0.048331 | +22.0 % | $6\times10^{-11}$ | L1 (started from a `write_state.py` state) |
| series | 0.5 µm | 0.043535 | +9.9 % | $4\times10^{-10}$ | L2 |
| parallel (2D, arithmetic 1.01) | 1.0 µm | 1.0100000 | $5\times10^{-13}$ | $3\times10^{-15}$ | L3 |
| parallel | 0.5 µm | 1.0100000 | $2\times10^{-13}$ | $2\times10^{-13}$ | L4 |
| control, $k_g = k_p$ (no $\psi$ weighting), series | 1.0 µm | 0.020000 | −49.5 % | −58.6 % | L5 |
| control, parallel | 1.0 µm | 0.020000 | −98.0 % | −98.0 % | L6 |

The solver reproduces the model to $10^{-10}$ in every case, so the $\psi$ path (file, interpolation, gradient
of the shape functions, weak form) is right. The series error against the sharp composite is the model's, not
the solver's: an independent quadrature of the same tanh profile predicted 22.0 % and 9.9 % before the runs.
It falls roughly in proportion to $w$; a linear blend of $k$ in $\psi$ across a high-contrast interface
over-conducts in series. Without the $\psi$ weighting both comparisons fail by 50 to 98 %, as they should.

**Unit tests.** `venv_workflows/bin/python -m unittest discover -s scripts/model_development/codegen/tests -p
'test_codegen.py'` (13 tests: parser whitelist, schema and semantic rejections, determinism and `--check`,
committed kernels current, Jacobian = `sympy.diff`, contract round trips, a new two-field model) and
`venv_lunar/bin/python -m unittest discover -s scripts/model_development/codegen/tests -p
'test_write_state.py'` (3 tests: Greville points, file layout against igakit's reader, a written state).

## Limits

- Boundaries are natural or Dirichlet (`-gen_dirichlet`); A1's wall and open-face terms are not available.
  The generated path has a domain-error check from each field's `bounds`, but no VI bounds, interface-CFL
  limiter, bounds rollback or A1 monitor table.
- `contract_NNNNN.dat` applies `to_contract` to the node values: exact for maps linear in the fields, a nodal
  approximation otherwise. The $F_1$ integrals in `gen_evo.dat` take $\dot u = 0$.
- Coordinates given to `from_contract` at nodes are Greville abscissae (parametric with `-geom_file`);
  `write_state.py` refuses periodic meshes and reads node positions from `--geom-file` for mapped ones.
- `run_test.py` counts DOFs with `-dof` from `solver.opts` (3), not the model's field count: conservative
  for fewer fields, an under-count for more than 3.
- No time-dependent run compares generated A1 with A1; the residual identity and the Jacobian checks are the
  evidence. The generated A1 Jacobian includes $\partial_\phi(\rho c_p)\,\dot T$, which A1's leaves out.
- The test list is a draft (not locked).
