# lunar_regolith_DSM — PETSc + PetIGA phase-field model

A finite-element / isogeometric (**PetIGA** on **PETSc 3.20**) phase-field model
of **sublimation-driven ice metamorphism**: coupled evolution of an ice phase
field, temperature, and water-vapor density.

**Application:** ice in **lunar regolith** — sublimation and redistribution of
ice within a regolith pore domain.

This project and its sibling `enceladus_DSM` were split on 2026-07-27 from a
single codebase (`sublimation_pf`, formerly `permafrost`) so that two papers
can evolve independently. Their solvers have since diverged; only
`src/snes_convergence.c` is still identical.

One project per thesis paper, as siblings under `projects/`:

| Paper | Project | Role |
|---|---|---|
| 1 | `enceladus_DSM` | dry snow on Enceladus |
| 2 | `lunar_cryosuction` | science on the current two-phase model, frozen at tag `lunar_cryosuction/model-freeze-v1` (2026-11-04): ice aggregation in regolith pore channels, cryosuction-like setups |
| 3 | `lunar_regolith_DSM` (this one) | the new model (smoothed-boundary phase field with fixed grains, on `main` since 2026-12-07), derived by an agent line |

Solver changes made here stay here; paper 2 keeps the frozen copy.

This folder is also the AM/ME/CE 295 course project (AI agents for scientific
discovery): an agent line that read the literature, chose a method, derived a
new model of ice, vapor and heat with fixed regolith grains, and generated its
solver code, checked by scripts and locked physics tests. The final report's
claims and how to check them are in "Reproduce the final report" below.

Agent names follow the Scooby-Doo gang by role (since 2026-11-25): `fred-*`
leads and plans, `velma-*` derives and checks, `shaggy-*` reads and writes
tests, `daphne-*` writes, `scrappy-*` critiques. The model is not in the name:
it is pinned by full ID (`claude-opus-5-5`, `claude-sonnet-5-5`) in each
agent's file, `workflows/<workflow>/agents/` for the agents of a workflow and
`.claude/agents/` for general helpers. Run records before 2026-11-25 use the
earlier names (`beth-*` Opus, `morty-*` Sonnet).

## Physics (two-phase)

Three degrees of freedom per node — ice φ, temperature T, vapor density ρ_v
(air fraction is algebraic, φ_a = 1 − φ). Allen–Cahn ice evolution with a plain
double-well, a localized sublimation source, latent-heat coupling in the
temperature equation, and a vapor-transport equation with Moure & Fu 2024
temporal scaling (ξ_v applied to diffusion *and* source together; ξ_T = 1).
Optional axisymmetric r–z mode, phase-field bounds enforcement, and an
interface-CFL adaptive timestep. (Gibbs–Thomson curvature was removed 2026-07-21.)

**The new model** (`-residual_model generated -generated_model candidate`) adds
regolith grains inside the domain as a fixed smoothed indicator, a wetting term
for the contact angle, conservative water and energy balances, and coefficients
from thin-interface relations at the local temperature. It is written as data
(`scripts/model_development/codegen/models/candidate.json`); `codegen.py` turns
it into C with an exact Jacobian (`studies/codegen/README.md`). Its equations,
next to the two-phase model's, are in `docs/methods_note/note.tex`.

## Layout

```
lunar_regolith_DSM/
├─ src/              # solver: lunar_main.c (main), assembly.c (residual/Jacobian),
│                    #   initial_conditions.c, material_properties.c, monitoring.c,
│                    #   snes_convergence.c, env_helper.c
├─ include/          # headers (NASA_types.h holds AppCtx + Field)
├─ makefile          # `make` (optimized) / `make debug`; builds ./lunar_regolith_dsm
├─ inputs/
│  ├─ solver.opts            # numerical/model defaults (-dof 3, xi_v, xi_T, bounds, ...)
│  ├─ geometry/<name>.opts   # mesh, domain, IC (-ic_type), eps, delt_t
│  └─ experiment/<name>.opts # -t_final, -temp, -humidity, -grad_temp0, cadence
├─ preprocess/       # comp_eps.py -> mesh_params/ (eps and mesh engine, tests in tests/),
│                    #   build_geometry_*.py
├─ postprocess/      # plot_mass.py, make_movie.py, neck_width.py, ...
├─ scripts/
│  ├─ agentkit/      # the model line's runner (run_line.py), launcher, hooks, provenance, tests/
│  ├─ model_development/   # library search and quote check, run_test.sh (locked tests),
│  │                 #   codegen/ (model.json -> C), tests/
│  ├─ writing/       # writing checks: facts -> LaTeX, numbers, citations, style, pages, outline; tests/
│  ├─ literature_review/   # the literature-review line (closed 2026-11-16): run_b1.py, stations, tests/
│  ├─ units_verification/  # the units-verification workflow, tests/
│  ├─ agentlib.py    # shared runner for headless agents (schema, transcript audit, retry, ledger)
│  ├─ flowchart/     # render_flowchart.py: workflow flowcharts from flowchart.json
│  ├─ Studio/        # local runners (run_lunar.sh, run_batch_tests.sh)
│  ├─ HPC/           # SLURM submit/run scripts
│  ├─ lib/alloc.sh   # single source of truth for allocation constants
│  ├─ transcripts/   # short_transcript.py: prompts + final replies of a session (course assignments)
│  └─ check_ic_types.sh   # guard: validates every .opts -ic_type vs the solver
├─ studies/          # study folders (e.g. contact_angle/) with their run lists and results
├─ docs/             # design/analysis notes (see per-file banners; contact_angle/ is current)
├─ memory/           # committed project memory: MEMORY.md, USER.md, semantic/ (see memory/README.md)
├─ workflows/        # agentic workflow designs (TEMPLATE.md; one folder per workflow:
│                    #   WORKFLOW.md, flowchart.json/.html, agents/, prompts/, schemas/;
│                    #   agents/<name>.md + agents/<name>/ settings, schemas, tasks, tests)
├─ runs/             # workflow run records (manifest.json, runs.db, reports); paper text stays local
├─ project/          # course project: PILLARS.md, LOG.md (running log), RETROSPECTIVE.md, guides/
├─ .claude/          # settings.json (pinned model, permissions, hooks), hooks/, rules/,
│                    #   skills/, agents/ (session subagents only), permissions/ (older lines)
└─ PERMISSIONS.md    # what agents may and may not do, and what enforces it
```

## Build

```bash
export PETSC_DIR=/path/to/petsc PETSC_ARCH=<arch> PETIGA_DIR=/path/to/petiga
make            # optimized; produces ./lunar_regolith_dsm
make debug      # -g3 -O0
```

## Workflow tools

The agentic workflows (`workflows/`) need their own environment, kept apart
from the solver's because the PDF tools pull in PyTorch:

```bash
python3.11 -m venv venv_workflows
venv_workflows/bin/pip install -r requirements-workflows.lock
```

`requirements-workflows.txt` lists the non-Python tools too (Claude Code,
Graphviz, MuPDF, Chrome). The literature review's PDF parser, MinerU2.5-Pro,
runs offline in a third environment, `venv_docparse/` (called by
`scripts/literature_review/prepare.py`); its packages and model snapshot are
pinned in `requirements-docparse.lock`, and a freeze records what is installed. Marker, the
earlier parser, is still used by the units-verification workflow.

## Agentic workflows

Each workflow is designed with a flowchart before it is built
(`workflows/TEMPLATE.md`). Scripts manage and agents work: a line script walks
the stage graph in `flowchart.json`, station scripts give each headless agent
one task, validate its JSON output and record every call, and the user decides
at gates.

| Workflow | Status | Entry point |
|---|---|---|
| `workflows/model-development/` (read, choose, derive, model file, code, physics tests with repair) | run 3 (`runs/model-development/full-run/20261125-201254/`) finished 2026-12-06: 17 of 17 locked tests pass | `scripts/agentkit/run_line.py` |
| `workflows/units-verification/` | run 2026-10-22; `memory/semantic/units.md` verified | `scripts/units_verification/` |
| `workflows/literature-review/` (nine fixed papers on coupling stationary grains with an evolving interface) | closed 2026-11-16; why: `B1_CONTRACT.md` and the final report's supplement | `scripts/literature_review/run_b1.py` |
| `.claude/agents/daphne-writer.md` (scientific writing: outline, write, review) | first version 2026-12-08; known-answer test 6 of 6 caught (`runs/daphne-writer/known-answer/`) | started by the main session with a work order |

```bash
venv_workflows/bin/python scripts/literature_review/run_b1.py status      # where the line stands
venv_workflows/bin/python scripts/literature_review/foreman.py            # foreman session (fred-lit-foreman)
venv_workflows/bin/python scripts/literature_review/lr_status.py --brief  # one-line status
```

- **Phases.** Develop (anything may change; runs tagged `dev`), freeze (the
  user approves; hashes of every definition and a git tag), execute (the line
  refuses changed files; ideas go to `BACKLOG.md`).
- **Reproducibility.** Every run writes `runs/<workflow>/<run_id>/manifest.json`
  (git commit, Claude Code version, model ID per agent, hashes of definitions
  and inputs) and a `runs.db` ledger with one row per agent call. Models are
  pinned by full ID.
- **Permissions and untrusted text.** Paper text is untrusted: a normal
  session cannot read `library/`, `index/` or `runs/literature-review/**/untrusted/`
  (`.claude/settings.json`); agents' permissions are in
  `.claude/permissions/literature-review/` and summarized in `PERMISSIONS.md`.
  Copyrighted papers and page images are never committed.
- **History.** `project/LOG.md` (running log), `project/RETROSPECTIVE.md`
  (pivots and lessons), `project/PILLARS.md` (project plan).

## Reproduce the final report

The AM/ME/CE 295 final report (IEEE format) makes the claims below. Each line
gives the record or the command that checks it. Python commands use
`venv_workflows` (see "Workflow tools"); simulations need the solver build.

| Claim | Record or command |
|---|---|
| Run 3 of the model line: steps, calls, decisions, the 17 locked tests passing | `runs/model-development/full-run/20261125-201254/REPORT.md`; the hash-chained `ledger.jsonl` is checked by `scripts/agentkit/run_line.py status --run <that folder>` |
| The line can be rerun from the same goal | `venv_workflows/bin/python scripts/agentkit/run_line.py start --goal workflows/model-development/goal/goal_v3r5.json` (needs a logged-in Claude Code; run 3 took 40.9 h of working time) |
| Each locked physics test passes on the final model | `scripts/model_development/run_test.sh --tests studies/run3_tests/tests_repair.json --id <test id> --project $PWD --out <dir>` (one test at a time; the lock file pins the list and the check scripts) |
| The generated code of the previous model equals its hand-written residual | `studies/codegen/README.md` (A1 written as data, `codegen.py --check`) |
| With no grain, the new model reduces to the previous one up to named differences | `venv_workflows/bin/python docs/methods_note/check_reduction.py` (exit 0; `--plant-sign-flip` shows it can fail) |
| Agent against a single prompt with no tools (four rederivation tasks) | `bash workflows/model-development/agents/velma-mathematician/tutorial/run_tutorial.sh --replay` (no model calls) or without `--replay` (live) |
| Claim checker against scripts alone (literature review, held out) | `runs/literature-review/b1/20261105-pilot2/` (`calibration_heldout.json`, `baseline_heldout/`) |
| The writing agent catches planted errors in a draft | `venv_workflows/bin/python .claude/agents/daphne-writer/tests/known_answer/score.py runs/daphne-writer/known-answer/20261208-140624` |

Every number in the report was filled in by a script that records its source
(a file and field, a run folder, or a git commit), and the report's citations
were checked against the papers' pages or published abstracts
(`scripts/writing/check_cites.py`). The report's LaTeX sources are course
material and are not in this repository.

## Tests

```bash
venv_workflows/bin/python -m unittest discover -s scripts/agentkit/tests
venv_workflows/bin/python -m unittest discover -s scripts/model_development/tests -t .
venv_workflows/bin/python -m unittest discover -s scripts/writing/tests
venv_workflows/bin/python -m unittest discover -s .claude/agents/daphne-writer/tests -t .claude/agents/daphne-writer/tests
venv_workflows/bin/python -m unittest discover -s scripts/literature_review/tests
venv_workflows/bin/python -m unittest discover -s scripts/units_verification/tests
venv_lunar/bin/python -m unittest discover -s preprocess/tests -t .
venv_lunar/bin/python -m unittest scripts/flowchart/test_render_flowchart.py
```

There is no C unit-test suite; solver checks are driver scripts under
`studies/*/verification/`, and Jacobian changes are checked with
`-snes_test_jacobian` passed through the run script.

## Run

Never invoke the binary by hand — use the run script, which assembles the three
opts files, sizes the rank count, and stages a reproducible copy of the run:

```bash
./scripts/Studio/run_lunar.sh <geometry> <experiment> [tag] [-- extra -flags]
# e.g.
./scripts/Studio/run_lunar.sh twograins_2D_L41um_eps0.49um base_T-20_h1.00_1d
```

Geometry and experiment name files in `inputs/geometry/` and
`inputs/experiment/` (without the `.opts` suffix). Extra args after the tag (or
a literal `--`) are forwarded to the executable and override the opts files.
Output lands under `~/SimulationResults/lunar_regolith_DSM/scratch/<geom>/<ts>_<exp>[_tag]/`.

On HPC, `scripts/HPC/submit_lunar.sh` computes the allocation
(`TARGET_DOFS_PER_CORE` from `scripts/lib/alloc.sh`, default 50k; `--half-cores`
halves it) and submits via `sbatch`.

## Parameters

Always (re)compute the interface width ε and mesh from the domain / grain sizes
/ temperature with `preprocess/comp_eps.py` (Kaempfer & Plapp 2009 bounds). ε is
a **decay-length scale**, not the visible diffuse-band width — see
`docs/interface_width_conventions.md`.
