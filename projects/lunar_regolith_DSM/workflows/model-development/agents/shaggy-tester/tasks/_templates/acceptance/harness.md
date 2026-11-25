# How an acceptance test runs (for the tester)

This page says how a test is set up, run and read. It says nothing about the model's equations, because the
model does not exist yet: the run will choose it, derive it, and compile it as the model named `candidate`.

## 1. What every model gives you: the output contract

Whatever model is chosen, every snapshot gives, at every node:

| Quantity | Meaning | Units |
|---|---|---|
| `ice_fraction` | volume fraction of ice | 1 |
| `gas_fraction` | volume fraction of gas (air with vapor) | 1 |
| `T` | temperature | **degrees C** (the solver works in C; $T_0 = -20$) |
| `rho_v` | vapor density in the gas | kg m$^{-3}$ |

The grain fraction is $1 - \psi$, and ice plus gas equals $\psi$.

**Files a run writes in its run folder** (`--run-folder` is given to your check script):
- `contract_NNNNN.dat`: the four contract quantities, one PETSc vector per snapshot, natural node order.
  Read it with igakit, as `postprocess/pplib.py` does; see `example_check_layered.py`.
- `aux.dat`: the grain field $\psi$ at step 0.
- `gen_evo.dat`: one row per time step, holding domain integrals of the contract quantities, of
  gas_fraction $\cdot\,\rho_v$, and of each flux component. Read its header for the column order.
- `SSA_evo.dat`: time and step size per step.
- `gen_info.txt`: the model name, its hash and its parameter values.

## 2. How a case is set up: a setup script

Initial states and grain fields are written in Python, from contract quantities, by the model-independent
helper `write_state.py` (given to you in full).
- `write_state.py aux ...` writes a $\psi$ file:
  - layers: `--layer y:25e-6:75e-6:1e-6`;
  - see its `--help` text, copied in `write_state_help.txt`, for disks and other shapes.
- `write_state.py state --contract-py src/generated/gen_candidate_contract.py --aux <psi file> --set
  T=-20 ... --out <state file>` writes an initial state from contract quantities through the model's own
  `from_contract`.

Your setup script is run as `python <setup> --project <checkout> [setup_args]`, before the solver. It must write
its files under `<checkout>/studies/full_run/data/<test id>/`, and the test's flags point to them:
`-psi_file studies/full_run/data/<id>/psi.dat -initial_cond studies/full_run/data/<id>/state.dat`.

## 3. The test list entry (`tests/tests.json`, `{"tests": [ ... ]}`)

```json
{"id": "W1", "claim": "one sentence: what passing shows",
 "runner": "solver", "geometry": "<geometry opts name>", "experiment": "<experiment opts name>",
 "flags": ["-residual_model", "generated", "-generated_model", "candidate", "-psi_file", "...", "..."],
 "ranks": 1, "wall_minutes": 20,
 "setup": "<setup script, relative to tests.json>", "setup_args": [],
 "check": "<check script, relative to tests.json>", "check_args": ["--tol", "..."]}
```

- **The check script** gets `--run-folder <folder>` plus your `check_args`. It prints one JSON object with
  `"pass"` and every number it measured, and exits 0 only on pass.
- **Tolerances are passed as `check_args`,** so that the user can set them at the lock without editing code.

**Geometry and experiment files.**
- Write the ones you need into `tests/opts/geometry/` and `tests/opts/experiment/`, with the same format as
  the examples given.
- A geometry file sets `-dim`, `-Lx/-Ly`, `-Nx/-Ny`, `-periodic` and `-eps`. Quadratic elements.
- An experiment file sets `-temp`, `-humidity`, `-t_final`, `-dtmax`, `-outp`, `-n_out`.
- They are installed into the build checkout under `inputs/geometry/full_run/` and
  `inputs/experiment/full_run/`.

## 4. Caps (enforced by the test runner)

- One run at a time.
- At most 8 ranks.
- 20,000 to 100,000 unknowns per rank, counting 3 fields per node; a 1D test on one rank may be smaller.
- At most 30 minutes of wall time.

Keep cases small, and prefer 1D.

## 5. Settings every test should use

- `-xi_T 1 -xi_v 1`. The solver can scale the time of diffusion; at 1, the quantities you check are
  physically conserved.
- The attachment (condensation) coefficient $\alpha_c = 10^{-3}$ enters through `-beta_sub0 7.9408e6` (the
  kinetic coefficient at $-20\,^\circ$C, $\alpha_c = 10^{-3}$), as in `example_experiment_ac1e-3.opts`.
- Parameter values: `parameters.json`.

## 6. Calibration after you finish

- The main session first compiles the current model (no grains) as `candidate` and runs every test where it
  applies. Grain tests do not apply to it; name which tests do in your answer.
- It then plants bugs in the compiled code (a flipped sign, a doubled constant) and runs each test again.
- A test must pass on the first and fail on the second. Failures come back to you with the measured numbers.
