# Session log

## 2026-12-16 — Preparing the macOS 27 update
- Session: 409ba3d7-e2b5-4ed3-8fb2-e70f61abfd0b
- Done:
  - Found the PETSc install guide with the generalized-alpha change: iCloud
    `Documents/Research/LearningMaterials/MultiphaseModel_Adrian/TUTORIAL.docx`,
    section "Adaptive time stepping scheme" (Newton-iteration adaptive time
    step; three files: `alpha1.c`, `tsimpl.h`, `tscreate.c`).
  - Saved the change as a patch against upstream PETSc 3.20.1 (+92/-5 lines),
    with the original and modified files, in
    `/Volumes/Seagate/macos_update_2026-12-16/petsc_alpha_patch/`. Dry run:
    applies without rejects to PETSc 3.22.3 (not compiled). `~/Petsc-3.22` is
    built but does not carry the patch; the lunar solver sets `ts->adap`,
    `ts->NRmin`, `ts->NRmax` directly, so any new PETSc needs it.
  - Saved the PETSc configure scripts for all three local builds to
    `/Volumes/Seagate/macos_update_2026-12-16/build_recipes/`.
  - Baseline before the update: two-grain 41 um geometry + 20 s ramp
    experiment at -20 C, debug build, 1 process: 39 steps, dt 1.3e-4 -> 5.6 s,
    no rejections. Reference copy in
    `/Volumes/Seagate/macos_update_2026-12-16/baseline_run/`.
  - Committed and pushed pending work (1decc510 and two figure commits).
  - Pinned Homebrew gcc@12, mpich, python@3.11.
  - Home folder copied to `/Volumes/Seagate/macos_update_2026-12-16/home_backup/`
    with the skip list `home_backup_excludes.txt`; agent folders (`agents`,
    `codex-review`, `workspaces`, `~/.claude`, `~/.codex`, `~/.codex-review`)
    copied and checked by file count.
- Remaining:
  - User runs the macOS 27 update.
  - Then: try the existing `enceladus_DSM/enceladus_dsm` binary; install the
    current Homebrew `gcc` for gfortran; download the newest PETSc, dry-run and
    apply `ts_adaptive_NR.patch`; configure from the saved scripts (drop
    `-ld_classic` and gcc@12 references); rebuild PetIGA and both solvers;
    rerun the baseline (`scripts/Studio/run_enceladus.sh` with
    `../scratch/geometry/twograins/twograins_2D_L41um_eps0.49um` and
    `../scratch/experiment/dtramp/dtramp_T-20_h0.95_20s`) and compare
    `solver_evo.dat` and `SSA_evo.dat` with `baseline_run/`.
  - Later: HPC PETSc to the same version with the same patch; finish the
    backup of the skipped folders if wanted; unpin Homebrew packages; turn
    Spotlight indexing on the Seagate back on if wanted.
  - Ask the labmate for their macOS, gfortran and PETSc configure line.
- Bottlenecks:
  - The Seagate (HFS+, USB) takes about 0.4 s to create each file even though
    it writes 34 MB/s sequentially; file-by-file copies of simulation output
    ran at about 1 MB/s. Spotlight indexing was not the cause.
  - The Seagate cannot be a Time Machine disk without erasing it.
  - Passing relative option-file paths to `run_enceladus.sh` puts `../` into
    the output folder name; the run had to be renamed afterwards.
