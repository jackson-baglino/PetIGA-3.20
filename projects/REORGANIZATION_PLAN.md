# Plan: PETSc 3.23 on the HPC and a new repository layout

Agreed with Jackson on 2026-12-17. Each step says why it comes where it does.
Mark steps done here as they finish.

## Decisions already made

- PETSc 3.23.7 with the group's adaptive time-step patch (all five files,
  `projects/petsc_setup/ts_adaptive_NR_petsc-3.23.7.patch`) is the version on
  both machines. PETSc 3.26 waits: the three solvers need a change for the
  removed `SNESGetFunctionDomainError` first.
- Upstream PetIGA (https://github.com/dalcinl/PetIGA, `master`, cc362e1 of
  2025-04-04) is the original source. On 2026-12-17 there was nothing newer.
  The group's changes to PetIGA (boundary-condition fields in `petiga.h`,
  `petiga.c`, `petigats.c`) are not used by any of the four projects; the
  Enceladus baseline gave identical results on unmodified PetIGA.
- The repository `jackson-baglino/PetIGA-3.20` becomes the archived, outdated
  group version (where the time-stepping scheme was first implemented). Old
  codes can still be retrieved from it.
- The remote `course` (`citgitfr/BaglinoJackson_IceSedimentInteractions`,
  from the agentic AI course) stays untouched: it may still be under review.

## Steps

1. **Survey the HPC (read-only).** DONE 2026-12-17
   (`projects/petsc_setup/hpc_survey.sh`; output kept local in
   `projects/petsc_setup/hpc_survey_2026-12-17.txt`). Findings:
   - RHEL 9.5. Modules have Spack names, so `gcc/12` and `openmpi/4` no
     longer exist: use `gcc/13.2.0-gcc-13.2.0-w55nxkl` and
     `openmpi/4.1.6-gcc-13.2.0-gjn3w6a`. System cmake 3.31.8 is fine.
   - Login node: Ice Lake (Xeon 8352Y), AVX-512: PETSc can be built there.
     Login and compute nodes reach GitHub, GitLab and the PETSc package site.
   - `expansion` now also has 10 AMD EPYC nodes; the jobs' constraint
     (`icelake|skylake|cascadelake`) keeps them out. Keep it.
   - Today's HPC PETSc: 3.20.1 with both parts of the patch, in
     `/resnick/groups/rubyfu/jbaglino/Petsc-3.20`, arch `HPC_Petsc-3.20`;
     downloaded MPICH and reference BLAS; built with `-march=native` on an
     Ice Lake login node while the survey's compute node was a Skylake
     (Xeon Gold 6130) without some Ice Lake instructions.
   - HPC PetIGA (`$WORK/PetIGA-3.20`) is already at GitHub main (2831a387):
     its source is the 3.23 version, its compiled library is from 3.20. Do
     not rebuild PetIGA against 3.20.
   - Home: 27 of 57 GB used. Put the new PETSc in `$WORK`
     (`/resnick/groups/rubyfu/jbaglino`), like the old one.
   - About 20 lines of the HPC `~/.bashrc` name `$PETIGA_DIR/projects`
     (aliases, Python venv paths, a status function).
   - Still to do: ask the labmate for their configure line.
2. **Reorganize GitHub: one private repository per project, in a parent
   folder.** Trial split done 2026-12-17 with `git filter-repo` in a scratch
   copy: history kept, current files identical to today's.
   *Why:* separate histories and visibility; updating PetIGA becomes
   `git pull` instead of a hand merge; each project can be shared or
   archived on its own.
   - Parent folder `~/ice-research` (Mac) and `$WORK/ice-research` (HPC),
     itself a small private repository `ice-research`: `petsc_setup/`, this
     plan, `LOG.md`, a README listing the projects. It ignores the project
     folders inside it. Projects stay siblings.
   - Three project repositories (private), history from `git filter-repo`.
     New names proposed 2026-12-17, awaiting Jackson's choice (folder and
     repository names change; source files, binaries and old records keep
     their names; cross-project paths such as `../lunar_regolith_DSM` are
     updated):
     - Paper 1, `enceladus_DSM` -> `enceladus-snow-metamorphism`: 740
       commits from 2025-04-04, with its predecessor
       `dry_snow_metamorphism`. `effective_thermal_cond` (92 commits; its
       method was merged into `enceladus_DSM` on 2026-07-31 and the folder
       marked superseded) comes along with its history under
       `archive/effective_thermal_cond/`.
     - Paper 2, `lunar_cryosuction` -> `lunar-pore-channel-ice`: the
       two-phase model shared with Enceladus plus a contact-angle condition
       at the regolith wall; frozen since 2026-11-04. 233 commits from
       2026-11-04 (begun as a copy of the lunar solver; the README names the
       source commit).
     - Paper 3, `lunar_regolith_DSM` -> `lunar-regolith-smoothed-boundary`:
       the course project, a smoothed-boundary model with regolith grains
       embedded in the domain. 1,502 commits from 2025-05-07, following its
       earlier names `permafrost` and `sublimation_pf`.
   - Original source: a plain clone of `dalcinl/PetIGA` at
     `~/ice-research/PetIGA`, never edited.
   - Outdated group version: `jackson-baglino/PetIGA-3.20` gets a README
     note pointing to the new repositories, then GitHub's "Archive" setting.
     The `course` remote stays as it is.
3. **Switch the Mac to the new layout and validate.**
   *Why:* problems are cheapest to find here, and PETSc 3.23 is already
   validated on the Mac. Clone the new repositories into `~/ice-research`;
   move untracked data (simulation outputs) from the old project folders;
   recreate the Python venvs (they store absolute paths); build stock
   PetIGA for both 3.23 builds; point `PETIGA_DIR` and the `~/.zshrc`
   aliases at the new folders; fix active scripts that name
   `$PETIGA_DIR/projects` (logs stay as written); rerun the Enceladus
   baseline and the two lunar cases and compare with the 2026-12-16 runs.
4. **Second HPC survey (read-only), in parallel with steps 2 and 3.**
   *Why:* decide the node constraint and the cleanup from evidence. Collect:
   the CPU of an AMD EPYC node in `expansion` (does it have AVX-512?); past
   jobs (`sacct`: state, run time, node list) and their error files and
   watchdog `STALLED_*` files, to see whether the jobs that held cores
   without progress share a node type or an "Illegal instruction"; storage
   used by each folder in `$WORK` and scratch.
5. **Build and validate the new HPC software, newest that works.**
   *Why:* one setup instead of two, and an update rather than a like-for-like
   copy. GCC 15.1.0 (newest module) with PETSc 3.23.7 (newest that PetIGA
   and the solvers support) and PETSc-downloaded MPICH built by the same
   compiler (the cluster's OpenMPI builds use GCC 11 or 13, whose Fortran
   modules do not mix with GCC 15). Fall back to GCC 13.2.0 if a package
   does not build with GCC 15. PETSc in `$WORK/Petsc-3.23`. Clone the new
   repositories into `$WORK/ice-research`. Run before/after on the
   Enceladus baseline, then the same case on each node type (Skylake,
   Cascade Lake, Ice Lake, EPYC) and at 1 x 64 versus 2 x 32 processes.
6. **Set the job scripts from the results.**
   *Why:* use more of the cluster and stop jobs that hold cores without
   progress. Drop or widen `--constraint` if every node type passes (build
   for a CPU level all of them support); add `--kill-on-bad-exit=1` so a
   rank that dies ends the job instead of leaving the others waiting; set
   processes per node from the timing. Update `~/.bashrc` (including the
   ~20 project paths).
7. **Clean up, HPC and Mac.**
   *Why:* storage on the HPC is paid for, and leftovers can be picked up by
   mistake. HPC: after real jobs run well on the new setup, remove
   `$WORK/Petsc-3.20` and `$WORK/PetIGA-3.20`, once its untracked outputs
   are moved or confirmed unneeded; the list of folders and sizes goes to
   Jackson for approval before anything is deleted. Mac: remove
   `~/PetIGA-3.23` and scratch files; `~/Petsc-3.20` after a few weeks;
   unpin Homebrew `gcc@12`, `mpich`, `python@3.11`; update memory notes.
   Optional: make the solver makefiles' CPU flag one setting (default
   `-march=native` on the Mac).
