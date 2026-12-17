#!/bin/bash
###############################################################################
# hpc_survey.sh: read-only survey of the HPC before the PETSc 3.23 update.
#
# It changes nothing. It prints the operating system, compilers and modules,
# partitions and node types, your current PETSc and PetIGA setup, disk space,
# and whether login and compute nodes can reach the internet (PETSc's
# configure downloads packages). The compute-node check is one 1-core SLURM
# job of under a minute; skip it with  NO_JOB=1 bash ~/hpc_survey.sh
#
# Get it and run it on the login node:
#     cd "$PETIGA_DIR" && git fetch origin
#     git show origin/main:projects/petsc_setup/hpc_survey.sh > ~/hpc_survey.sh
#     bash ~/hpc_survey.sh
# The result is written to ~/hpc_survey_<date>.txt. Copy it to the Mac, from
# a terminal on the Mac (it asks for your HPC sign-in):
#     scp hpc:'~/hpc_survey_*.txt' ~/PetIGA-3.20/projects/petsc_setup/
# The repository ignores those files, so they are not pushed to GitHub.
###############################################################################
ACCOUNT="${ACCOUNT:-rubyfu}"
PARTITION="${PARTITION:-expansion}"
OUT="$HOME/hpc_survey_$(date +%Y-%m-%d).txt"

sec() { printf '\n######## %s\n' "$*"; }
run() { printf '$ %s\n' "$*"; eval "$@" 2>&1; echo; }

{
sec "When and where"
run date; run hostname; run 'cat /etc/os-release | grep -E "^(NAME|VERSION)="'
run 'uname -r'; run 'ldd --version | head -1'

sec "Login node CPU"
run 'lscpu | grep -E "Model name|^CPU\(s\)|Socket|Thread"'
run 'for f in avx2 avx512f avx512_vnni amx_tile; do grep -q -m1 " $f" /proc/cpuinfo && echo "$f: yes" || echo "$f: no"; done'

sec "Your PETSc and PetIGA settings (only PETSc, PetIGA and module lines)"
run 'env | grep -E "^(PETSC_DIR|PETSC_ARCH|PETIGA_DIR|LMOD_SYSTEM_DEFAULT_MODULES|MODULEPATH)="'
run 'grep -nE "PETSC|PETIGA|module (load|use)" ~/.bashrc ~/.bash_profile ~/.profile 2>/dev/null'

sec "Current PETSc build"
if [[ -n "${PETSC_DIR:-}" && -d "$PETSC_DIR" ]]; then
  run 'grep -E "define PETSC_VERSION_(MAJOR|MINOR|SUBMINOR) " "$PETSC_DIR/include/petscversion.h"'
  run 'git -C "$PETSC_DIR" log --oneline -3; git -C "$PETSC_DIR" branch --show-current'
  run 'ls -d "$PETSC_DIR"/*/lib/petsc/conf 2>/dev/null | sed "s|/lib/petsc/conf||"'
  for r in "$PETSC_DIR"/*/lib/petsc/conf/reconfigure-*.py; do [[ -f "$r" ]] && run "sed -n '/configure_options/,/\]/p' '$r'"; done
  [[ -n "${PETSC_ARCH:-}" ]] && run 'grep -E "^(CC|FC|MPIEXEC|BLASLAPACK_LIB|PETSC_WITH_EXTERNAL_LIB) " "$PETSC_DIR/$PETSC_ARCH/lib/petsc/conf/petscvariables" | cut -c1-300'
  run 'grep -c prev_dt_red "$PETSC_DIR/include/petsc/private/snesimpl.h"; grep -c NRmax "$PETSC_DIR/include/petsc/private/tsimpl.h"'
else
  echo "PETSC_DIR is not set or missing"
fi

sec "PetIGA repository"
P="${PETIGA_DIR:-$HOME/PetIGA-3.20}"
run "git -C '$P' remote -v; git -C '$P' branch --show-current; git -C '$P' log --oneline -3"
run "git -C '$P' status --porcelain | head -20; echo \"changed or untracked: \$(git -C '$P' status --porcelain | wc -l)\""
run "git -C '$P' fetch -q origin && echo \"behind GitHub: \$(git -C '$P' rev-list --count HEAD..origin/main), ahead: \$(git -C '$P' rev-list --count origin/main..HEAD)\""
run "ls -d '$P'/*/lib/libpetiga* 2>/dev/null"

sec "Compilers and tools on the default PATH"
run 'which gcc gfortran mpicc mpif90 cmake python3 git 2>&1'
run 'gcc --version | head -1; cmake --version | head -1; python3 --version; git --version'

sec "Modules"
run 'module --version 2>&1 | head -2'
run 'module list 2>&1'
run 'module -t avail 2>&1 | grep -iE "^(gcc|openmpi|mpich|mvapich|intel|oneapi|mkl|openblas|blas|lapack|cmake|python|hdf5|petsc|aocc|aocl|nvhpc|cuda)" | sort -V'
echo "---- full module list ----"
run 'module -t avail 2>&1 | sort -V | tr "\n" " " | fold -w 200'

sec "SLURM partitions and node types"
run 'sinfo -o "%.14P %.5a %.11l %.6D %.5c %.8m %f" | sort -u'
run 'sinfo -N -h -o "%P %f %c %m" | sort | uniq -c | sort -k2'
run "sacctmgr -n -P show assoc user=\$USER format=account,partition,qos 2>/dev/null | sort -u"

sec "Disk space"
run 'df -h "$HOME" /resnick/groups/rubyfu /resnick/scratch/$USER /central/scratch/$USER 2>/dev/null'
run 'command -v mydisk >/dev/null && mydisk; quota -s 2>/dev/null | head -10'

sec "Internet from the login node"
for u in https://gitlab.com https://github.com https://web.cels.anl.gov/projects/petsc/download/externalpackages/; do
  run "curl -sI -m 10 -o /dev/null -w '%{http_code} $u\n' $u"
done

sec "Compute node (one short job on $PARTITION)"
if [[ -z "${NO_JOB:-}" ]]; then
  run "timeout 900 srun -A $ACCOUNT -p $PARTITION -N1 -n1 -t 0-00:05:00 --mem=1G bash -c '
        hostname; lscpu | grep \"Model name\";
        for f in avx2 avx512f avx512_vnni; do grep -q -m1 \" \$f\" /proc/cpuinfo && echo \"\$f: yes\" || echo \"\$f: no\"; done;
        curl -sI -m 10 -o /dev/null -w \"%{http_code} gitlab.com\n\" https://gitlab.com;
        curl -sI -m 10 -o /dev/null -w \"%{http_code} github.com\n\" https://github.com'"
else
  echo "skipped (NO_JOB set)"
fi
sec "Done"
} > "$OUT" 2>&1

echo "Survey written to $OUT ($(wc -l < "$OUT") lines)."
echo "From the Mac:  scp hpc:'~/hpc_survey_*.txt' ~/PetIGA-3.20/projects/petsc_setup/"
