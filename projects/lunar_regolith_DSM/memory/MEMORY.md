# MEMORY.md — curated durable facts

<!-- Short, durable, sourced. Not a log (that is project/LOG.md).
     Format: - fact.  (date · source) -->

## Project

- The agentic workflow was restarted from a clean slate; the first attempt is archived under `scratch/2026-10-21_practice_round/` and the `archive/2026-10-21/*` tags.  (2026-10-21 · user)
- Research-folder use is limited to `Literature/` and `Proposals/` in iCloud; everything else is saved in this project or the course folder.  (2026-10-22 · superseded 2026-11-01 · user)
- Sessions read only `Literature/` in the iCloud research folder; `Proposals/` only when the user directly asks. Everything else is saved in this project or the course folder.  (2026-11-01 · user)
- `memory/semantic/units.md` verified 2026-10-22 by the units-verification workflow (run 20261022-155335): 54 literature rows checked against page images; the value column is the printed value.  (2026-10-22 · workflow; user-approved)
- Workflow agents run at Claude Code's default effort; effort is turned only as a diagnostic when a workflow shows inconsistencies or disagreements, one agent at a time, with the level recorded in the manifest. The default can change with a Claude Code update, so rerun the calibration after one.  (2026-11-01 · user)
- Thesis split: this project is paper 3 (literature review and the new model); paper 2 runs the frozen two-phase model in `projects/lunar_cryosuction` (tag `lunar_cryosuction/model-freeze-v1`); paper 1 is `enceladus_DSM`.  (2026-11-04 · superseded 2026-12-08 · user)
- Paper 2's solver (`projects/lunar_cryosuction`) is no longer frozen: its FREEZE.md says unfrozen since 2026-11-09, and its src/, include/ and makefile changed in 14 commits after the tag `lunar_cryosuction/model-freeze-v2`.  (2026-12-08 · FREEZE.md; user-approved)
- B1 (the literature-review line) is closed; the library is used on demand by the model line (`scripts/model_development/library_search.py`, `add_paper.py`), and claims are checked only when the model cites them.  (2026-11-16 · user)
- Fable is not available on our account: a request for `claude-fable-5-1` was served by `claude-opus-5-5` without an error; a daily SessionStart hook (`~/.claude/hooks/fable_check.sh`) rechecks.  (2026-11-16 · user; probe)
- On the rederivation tasks T04–T07 the single-prompt baseline with no tools (`--no-tools`) passed 4/4, the same as the agent; the agent's measured advantage is evidence at each step (20 of 25 steps checked, the baseline 0).  (2026-11-18 · run tutorial_20261118-172653; user-approved 2026-11-19)

- Project names, used for code, results, the Seagate archive and iCloud: `enceladus_keff` (paper 1), `lunar_ice_harvesting` (paper 2), `lunar_ice_sediment` (paper 3, this project). Code folders are renamed after 2026-12-09; plan in `~/.claude/plans/quiet-prancing-aurora.md`.  (2026-12-07 · user)
- The generated-model path (`scripts/model_development/codegen/`, `-residual_model generated`, run 3's model S230) is on `main` since 2026-12-07; the model and feature branches are kept as `archive/2026-12/*` tags.  (2026-12-07 · merge 6ad20fc4; user-approved)

- For documents, daphne-writer v2 works from a work order in three modes (outline, write, review), with `scripts/writing/` checking numbers, citations, style, pages and outline; known-answer task 6 of 6 caught (`runs/daphne-writer/known-answer/20261208-140624`). New agent definitions are tested headless (`claude -p --agent`); an in-session subagent keeps the definition loaded at session start.  (2026-12-09 · session; user-approved)
- The course repository (citgitfr/BaglinoJackson_IceSedimentInteractions) is public since 2026-12-09; everything synced there is published.  (2026-12-09 · user)

## Solver

- d0 = γ·a³/(k_B·T) (Kaempfer and Plapp 2009, Eq. 13) is computed once at start-up from temp0 and used for the whole run, including monitoring.c; it is not an input (`-d0_sub0` removed).  (2026-10-22 · user; b927b982)
- comp_eps.py computes d0 with the solver's formula and constants (1.0152e-9 m at −20 °C). Before 2026-10-22 it used γ·V_m/(R·T) = 1.0166e-9 m, so geometry files made earlier carry an eps about 0.14 % larger than comp_eps now gives (kinetic-bound cases).  (2026-10-22 · user)
- The wall free-energy term recovers the static (Young) contact angle. It is not fully validated: the implementation does not apply something like a free-flow boundary condition at the contact line; to be discussed. Status in `docs/contact_angle/README.md`.  (2026-10-22 · user)
- `src/assembly.c` and `src/material_properties.c` differ from `enceladus_DSM`; only `src/snes_convergence.c` is still identical.  (2026-10-22 · cmp)
- `SSA_evo.dat` gets a row every time step by design; `-outp` / `-t_interv` control only the `sol_*.dat` snapshots.  (2026-11-01 · user)
- Notation for the new model: ψ is the fixed grain indicator, φ ∈ [0, 1] the ice phase field in the pore; φ_i = ψφ, φ_a = ψ(1 − φ), φ_s = 1 − ψ, ψ̃ = ψ + υ; this replaces doc 18's (w, ψ).  (2026-11-16 · user)
- Mixed conductivity in the new model uses the arithmetic–harmonic (tensorial) blend of Nicoli, Plapp & Henry 2011, PRE 84, 046707 (doi:10.1103/PhysRevE.84.046707, Crossref-checked).  (2026-11-16 · user)
