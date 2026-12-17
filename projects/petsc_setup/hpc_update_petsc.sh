#!/bin/bash
###############################################################################
# hpc_update_petsc.sh: move the HPC to PETSc 3.23.7 with the group's
# adaptive time-step patch, and check that the Enceladus solver gives the same
# results on the new build before you switch to it.
#
# Nothing here deletes, edits or rebuilds your current PETSc. The only change
# to existing files is the "pull" step, which updates the PetIGA repository
# from GitHub (and stops if you have local changes).
#
# FIRST TIME: the script arrives with the update itself, so get it without
# touching your working tree yet:
#     cd "$PETIGA_DIR" && git fetch origin
#     git show origin/main:projects/petsc_setup/hpc_update_petsc.sh > ~/hpc_update_petsc.sh
#     bash ~/hpc_update_petsc.sh check
#
# Then run the steps in this order, on the login node, reading each one's
# output before the next:
#     check    Show the current setup and what the script will use. Changes nothing.
#     before   Build the Enceladus solver (today's GitHub version) against the
#              PETSc you use now, and run the two-grain baseline on 1 process
#              and on 2 nodes x 32 processes (SLURM jobs; waits for them).
#     pull     git pull the PetIGA repository.
#     petsc    Clone PETSc 3.23.7, apply the patch, configure, build, test.
#     petiga   Build the PetIGA library against the new PETSc.
#     solvers  Build enceladus_DSM, lunar_regolith_DSM and lunar_cryosuction
#              against the new PETSc.
#     after    Run the same baseline with the new build and compare with "before".
#     switch   Print the lines to put in ~/.bashrc. Edits nothing.
#
# Settings: every variable in the SETTINGS block can be overridden from the
# environment, e.g.  MODULES="gcc/13 openmpi/4" bash ~/hpc_update_petsc.sh petsc
# Ask your labmate for their configure line and compare it with
# CONFIGURE_OPTIONS below before running "petsc".
###############################################################################
set -euo pipefail

# ---------------------------------------------------------------- SETTINGS --
REPO="${REPO:-${PETIGA_DIR:-$HOME/PetIGA-3.20}}"         # your PetIGA repository
OLD_PETSC_DIR="${OLD_PETSC_DIR:-${PETSC_DIR:-}}"         # the build you use today
OLD_PETSC_ARCH="${OLD_PETSC_ARCH:-${PETSC_ARCH:-}}"
NEW_PETSC_DIR="${NEW_PETSC_DIR:-$HOME/Petsc-3.23}"
NEW_PETSC_ARCH="${NEW_PETSC_ARCH:-HPC-SKX_PETSC-3.23_OPT}"
PETSC_TAG="${PETSC_TAG:-v3.23.7}"
PETSC_BRANCH="${PETSC_BRANCH:-v3.23.7-ts-adaptive-NR}"
MODULES="${MODULES:-gcc/12 openmpi/4}"                   # from scripts/run_hpc.slurm
# All three node types your jobs use (Skylake, Cascade Lake, Ice Lake) support
# the Skylake AVX-512 instruction set. -march=native would tie the build to the
# CPU it was compiled on, and could crash with "Illegal instruction" elsewhere.
MARCH="${MARCH:--march=skylake-avx512}"
ACCOUNT="${ACCOUNT:-rubyfu}"
PARTITION="${PARTITION:-expansion}"
CONSTRAINT="${CONSTRAINT:-icelake|skylake|cascadelake}"
JOBS="${JOBS:-8}"                                        # parallel make jobs
WORK="${WORK:-$HOME/petsc-3.23_update}"                  # test builds, runs, logs

CONFIGURE_OPTIONS=(
  --with-cc=mpicc --with-cxx=mpicxx --with-fc=mpif90     # the cluster's MPI (module)
  --with-debugging=0
  "COPTFLAGS=-O3 $MARCH" "CXXOPTFLAGS=-O3 $MARCH" "FOPTFLAGS=-O3 $MARCH"
  --with-shared-libraries=0 --with-x=0 --with-cuda=0
  --download-fblaslapack                                 # dense BLAS is <1% of run time here
  --download-metis --download-parmetis
  --download-superlu --download-superlu_dist
  --download-scalapack --download-mumps --download-hypre
)
# Same flags as the solver makefiles' optimized build, minus -march=native.
SOLVER_OPT_FLAGS="-O3 $MARCH -funroll-loops -fomit-frame-pointer -pipe"
SOLVERS=(enceladus_DSM lunar_regolith_DSM lunar_cryosuction)

# The baseline case: two grains, 41 um, 20 s ramp at -20 C (the same inputs as
# the Mac baseline in /Volumes/Seagate/macos_update_2026-12-16/baseline_run).
P=projects/enceladus_DSM
BASE_FILES=(
  $P/makefile $P/src $P/include
  $P/inputs/solver.opts
  $P/inputs/scratch/geometry/twograins/twograins_2D_L41um_eps0.49um.opts
  $P/inputs/scratch/experiment/dtramp/dtramp_T-20_h0.95_20s.opts
)

# ------------------------------------------------------------------ HELPERS --
say()  { printf '\n== %s\n' "$*"; }
die()  { printf '\nSTOP: %s\n' "$*" >&2; exit 1; }
load_modules() {
  command -v module >/dev/null 2>&1 || source /etc/profile.d/modules.sh 2>/dev/null || true
  # shellcheck disable=SC2086
  module load $MODULES || die "could not load modules: $MODULES (set MODULES=...)"
}
need_old() {
  [[ -n "$OLD_PETSC_DIR" && -n "$OLD_PETSC_ARCH" ]] ||
    die "PETSC_DIR and PETSC_ARCH are not set; set OLD_PETSC_DIR and OLD_PETSC_ARCH to today's build."
  [[ -d "$OLD_PETSC_DIR/$OLD_PETSC_ARCH" ]] || die "no build at $OLD_PETSC_DIR/$OLD_PETSC_ARCH"
}
cpu_ok() { grep -q avx512f /proc/cpuinfo; }

# Build the exported Enceladus source in $1 with PETSC_DIR=$2 PETSC_ARCH=$3 PETIGA_DIR=$4.
build_baseline_solver() {
  local src="$1"
  ( cd "$src/$P" || exit 1
    make clean >/dev/null 2>&1 || true
    PETSC_DIR="$2" PETSC_ARCH="$3" PETIGA_DIR="$4" make OPT_FLAGS="$SOLVER_OPT_FLAGS" ) \
    > "$src/build.log" 2>&1 || die "build failed; see $src/build.log"
  echo "built $src/$P/enceladus_dsm"
}

# Run the baseline with binary $1 into $WORK/runs/$2_{np1,np64}, as SLURM jobs.
# The job inherits this shell's environment (modules already loaded).
run_baseline() {
  local exe="$1" tag="$2" inp="$WORK/src_before/$P/inputs"
  for layout in "1 1 np1" "2 32 np64"; do
    read -r nodes per name <<<"$layout"
    local np=$((nodes*per)) out="$WORK/runs/${tag}_${name}"
    rm -rf "$out"; mkdir -p "$out"
    cat > "$out/job.sh" <<EOF
#!/bin/bash
export folder='$out'
start=\$(date +%s)
srun -n $np '$exe' \\
  -options_file '$inp/solver.opts' \\
  -options_file '$inp/scratch/geometry/twograins/twograins_2D_L41um_eps0.49um.opts' \\
  -options_file '$inp/scratch/experiment/dtramp/dtramp_T-20_h0.95_20s.opts' \\
  -output_path '$out' > '$out/outp.txt' 2>&1
rc=\$?
echo "wall seconds: \$(( \$(date +%s) - start ))"
exit \$rc
EOF
    say "SLURM job: $tag on $np process(es), output in $out (waiting for it to finish)"
    sbatch --wait --parsable -J "petsc_${tag}_${name}" -A "$ACCOUNT" -p "$PARTITION" \
      --constraint="$CONSTRAINT" --nodes="$nodes" --ntasks-per-node="$per" \
      --mem-per-cpu=1G -t 0-01:00:00 -o "$out/slurm.out" "$out/job.sh" \
      || die "job failed; see $out/slurm.out and $out/outp.txt"
    grep 'wall seconds' "$out/slurm.out" || true
  done
}

# -------------------------------------------------------------------- STEPS --
step_check() {
  say "Host and CPU"
  hostname; grep -m1 'model name' /proc/cpuinfo || true
  if cpu_ok; then echo "login node supports AVX-512: PETSc can be built and tested here"
  else echo "WARNING: this login node lacks AVX-512; build PETSc in an interactive job on a compute node"; fi
  say "Today's build"
  echo "PETSC_DIR=$OLD_PETSC_DIR  PETSC_ARCH=$OLD_PETSC_ARCH  PETIGA_DIR=$REPO"
  say "PetIGA repository"
  git -C "$REPO" status -sb | head -5
  git -C "$REPO" fetch -q origin && echo "commits on GitHub not yet here: $(git -C "$REPO" rev-list --count HEAD..origin/main)"
  echo "local commits not on GitHub:   $(git -C "$REPO" rev-list --count origin/main..HEAD)"
  say "Modules ($MODULES)"
  ( load_modules && module list 2>&1 | tail -n +1 && which mpicc mpif90 && mpicc --version | head -1 ) || true
  command -v cmake >/dev/null && cmake --version | head -1 || echo "no cmake on PATH: the script will add --download-cmake"
  say "What the script will create"
  echo "new PETSc: $NEW_PETSC_DIR/$NEW_PETSC_ARCH (branch $PETSC_BRANCH)"
  echo "test area: $WORK"
  [[ -e "$NEW_PETSC_DIR" ]] && echo "NOTE: $NEW_PETSC_DIR already exists"
  df -h "$HOME" | tail -1
}

step_before() {
  need_old
  git -C "$REPO" fetch -q origin
  say "Exporting the Enceladus source from GitHub (origin/main) to $WORK/src_before"
  rm -rf "$WORK/src_before"; mkdir -p "$WORK/src_before"
  git -C "$REPO" archive origin/main "${BASE_FILES[@]}" | tar -x -C "$WORK/src_before"
  load_modules
  say "Building it against today's PETSc ($OLD_PETSC_ARCH) and today's PetIGA library"
  build_baseline_solver "$WORK/src_before" "$OLD_PETSC_DIR" "$OLD_PETSC_ARCH" "$REPO"
  cp -f "$WORK/src_before/$P/enceladus_dsm" "$WORK/enceladus_dsm_before"
  run_baseline "$WORK/enceladus_dsm_before" before
}

step_pull() {
  cd "$REPO"
  git diff --quiet && git diff --cached --quiet ||
    die "the PetIGA repository has uncommitted changes; commit or set them aside first (git status)"
  git pull --ff-only origin main ||
    die "cannot fast-forward: this copy has commits that are not on GitHub (git log origin/main..HEAD)"
  git log --oneline -3
}

step_petsc() {
  cpu_ok || die "this node lacks AVX-512; run this step in an interactive job on a compute node"
  local patch="$REPO/projects/petsc_setup/ts_adaptive_NR_petsc-3.23.7.patch"
  [[ -f "$patch" ]] || die "no patch at $patch; run the pull step first"
  if [[ ! -d "$NEW_PETSC_DIR/.git" ]]; then
    say "Cloning PETSc $PETSC_TAG"
    git clone -b "$PETSC_TAG" --depth 1 https://gitlab.com/petsc/petsc.git "$NEW_PETSC_DIR"
  fi
  cd "$NEW_PETSC_DIR"
  if ! git rev-parse -q --verify "$PETSC_BRANCH" >/dev/null; then
    say "Applying the group's patch on branch $PETSC_BRANCH"
    git switch -c "$PETSC_BRANCH"
    local who mail
    who="$(git -C "$REPO" config user.name || echo petsc-update)"
    mail="$(git -C "$REPO" config user.email || echo petsc-update@localhost)"
    git -c user.name="$who" -c user.email="$mail" am "$patch"
  fi
  git switch -q "$PETSC_BRANCH"
  grep -q 'prev_dt_red' include/petsc/private/snesimpl.h || die "patch is not applied"
  load_modules
  local extra=()
  command -v cmake >/dev/null || extra+=(--download-cmake)
  say "Configuring (log: $NEW_PETSC_DIR/configure.log)"
  export PETSC_DIR="$NEW_PETSC_DIR" PETSC_ARCH="$NEW_PETSC_ARCH"
  ./configure PETSC_ARCH="$NEW_PETSC_ARCH" "${CONFIGURE_OPTIONS[@]}" ${extra[@]+"${extra[@]}"}
  say "Building"
  make PETSC_DIR="$NEW_PETSC_DIR" PETSC_ARCH="$NEW_PETSC_ARCH" MAKE_NP="$JOBS" all
  say "PETSc's own tests (small, run here on the login node)"
  make PETSC_DIR="$NEW_PETSC_DIR" PETSC_ARCH="$NEW_PETSC_ARCH" MPIEXEC="mpiexec --oversubscribe" check ||
    echo "If the tests could not start MPI on the login node, run 'make check' inside: srun -A $ACCOUNT -p $PARTITION -n 2 --pty bash"
}

step_petiga() {
  load_modules
  cd "$REPO"
  export PETSC_DIR="$NEW_PETSC_DIR" PETSC_ARCH="$NEW_PETSC_ARCH"
  say "Building PetIGA in $REPO/$NEW_PETSC_ARCH"
  make PETSC_DIR="$NEW_PETSC_DIR" PETSC_ARCH="$NEW_PETSC_ARCH" all
  grep -qx "$NEW_PETSC_ARCH/" .gitignore 2>/dev/null ||
    echo "NOTE: add '$NEW_PETSC_ARCH/' to $REPO/.gitignore so git ignores the build folder"
}

step_solvers() {
  load_modules
  for s in "${SOLVERS[@]}"; do
    say "Building $s"
    ( cd "$REPO/projects/$s" || exit 1
      make clean >/dev/null 2>&1 || true
      PETSC_DIR="$NEW_PETSC_DIR" PETSC_ARCH="$NEW_PETSC_ARCH" PETIGA_DIR="$REPO" \
        make OPT_FLAGS="$SOLVER_OPT_FLAGS" ) > "$WORK/build_$s.log" 2>&1 \
      && echo "ok" || die "$s failed; see $WORK/build_$s.log"
  done
}

step_after() {
  [[ -x "$WORK/enceladus_dsm_before" ]] || die "run the before step first"
  load_modules
  say "Building the same Enceladus source against the new PETSc and PetIGA"
  rm -rf "$WORK/src_after"; cp -R "$WORK/src_before" "$WORK/src_after"
  build_baseline_solver "$WORK/src_after" "$NEW_PETSC_DIR" "$NEW_PETSC_ARCH" "$REPO"
  cp -f "$WORK/src_after/$P/enceladus_dsm" "$WORK/enceladus_dsm_after"
  run_baseline "$WORK/enceladus_dsm_after" after
  local cmp="$REPO/projects/petsc_setup/compare_runs.py"
  for name in np1 np64; do
    say "Comparison, $name: today's build (first) against the new build (second)"
    python3 "$cmp" "$WORK/runs/before_$name" "$WORK/runs/after_$name"
  done
  cat <<'EOF'

How to read this: on the Mac, the same change gave identical time steps and
Newton iterations on all 40 steps, Krylov totals within 2%, and SSA within
4e-5 relative. Expect the same here. Different step counts, rejections that
were not there before, or SSA differences above about 1e-3 mean: stop and
look before switching.
EOF
}

step_switch() {
  cat <<EOF
Put these in ~/.bashrc in place of the current PETSc lines (keep the old ones
as comments until you have run real jobs on the new build):

  export PETSC_DIR=$NEW_PETSC_DIR
  export PETSC_ARCH=$NEW_PETSC_ARCH
  export PETIGA_DIR=$REPO
  # Previous build:
  # export PETSC_DIR=$OLD_PETSC_DIR
  # export PETSC_ARCH=$OLD_PETSC_ARCH

When you build a solver on the HPC yourself, pass the CPU flags, because the
makefiles default to -march=native:

  make OPT_FLAGS="$SOLVER_OPT_FLAGS"
EOF
}

case "${1:-}" in
  check|before|pull|petsc|petiga|solvers|after|switch) "step_$1" ;;
  *) sed -n '2,36p' "$0"; exit 1 ;;
esac
