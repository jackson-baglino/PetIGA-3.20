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

1. **Survey the HPC (read-only).** `projects/petsc_setup/hpc_survey.sh`.
   *Why:* the HPC has been updated since PETSc was last configured there, and
   the update script assumes modules (`gcc/12`, `openmpi/4`), node types
   (Skylake, Cascade Lake, Ice Lake) and internet access that may have
   changed. Also ask the labmate for their current configure line.
2. **Reorganize GitHub into three roles.**
   *Why:* separate histories and visibility; updating PetIGA becomes
   `git pull` instead of a hand merge.
   - Original source: a plain clone of `dalcinl/PetIGA` at `~/PetIGA`
     (Mac and HPC), never edited.
   - Research: a new repository made from `projects/`, `LOG.md`,
     `Metamorph.c` and `run_metam.sh` with history kept (`git filter-repo`).
     Name and visibility: Jackson to choose (private recommended).
   - Outdated group version: `jackson-baglino/PetIGA-3.20` gets a README
     note pointing to the new repository, then GitHub's "Archive" setting.
3. **Switch the Mac to the new layout and validate.**
   *Why:* problems are cheapest to find here, and PETSc 3.23 is already
   validated on the Mac. Build stock PetIGA for both 3.23 builds; point
   `PETIGA_DIR` and the `~/.zshrc` aliases at the new folders; fix active
   scripts that name the old path (logs stay as written); rerun the Enceladus
   baseline and the two lunar cases and compare with the 2026-12-16 runs.
4. **Update the HPC once, in the final layout.**
   *Why:* one setup instead of two. Adjust `hpc_update_petsc.sh` to the
   survey (modules, CPU flags, clone the two new repositories instead of
   pulling the old one), run before/after on the Enceladus baseline, switch
   `~/.bashrc`, keep the old folders until real jobs have run well.
5. **Clean up.**
   *Why:* remove leftovers that could be picked up by mistake. Remove
   `~/PetIGA-3.23` and scratch files; `~/Petsc-3.20` after a few weeks; unpin
   Homebrew `gcc@12`, `mpich`, `python@3.11`; update memory notes. Optional:
   make the solver makefiles' CPU flag one setting (default `-march=native`
   on the Mac) so HPC builds need no override.
