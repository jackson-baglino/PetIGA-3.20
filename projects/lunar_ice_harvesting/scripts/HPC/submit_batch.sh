#!/usr/bin/env bash
# =============================================================================
# submit_batch.sh — Submit a batch of lunar_ice_harvesting simulations to SLURM,
# with all outputs going into a single timestamped parent folder for easy
# bulk download.
#
# Mirrors the local scripts/Studio/run_batch_tests.sh interface so the same
# test specs work on both. Each test is submitted as an independent sbatch
# job (so they run in parallel on the cluster), but they all write into:
#
#   $SCRATCH/lunar_ice_harvesting/batch_<timestamp>[_<tag>]/<geom>__<exp>/
#
# Each sbatch call:
#   - sizes its allocation to the geometry's grid (TARGET_DOFS_PER_CORE)
#   - calls run_ice_harvesting.sh as the actual SLURM script
#   - sets BATCH_OUT_DIR so run_ice_harvesting.sh writes into the shared parent
#   - sets SKIP_COMPILE=1 since this script builds once on the submission host
#
# Usage (run from project root):
#   ./scripts/HPC/submit_batch.sh --tag mytag \
#       --tests "1D_separated_grains:base_T-20_h1.00_1d,2D_separated_grains:base_T-5_h1.00_30d"
#
#   ./scripts/HPC/submit_batch.sh --tag mytag --tests-file tests.txt
#
# --extra-opts forwards a single quoted string of lunar_ice_harvesting CLI flags to
# EVERY fanned-out job (appended after the three -options_file flags, same
# as submit_ice_harvesting.sh's `-- ...` convention, so they override anything
# set in the opts files):
#   ./scripts/HPC/submit_batch.sh --tag mytag --tests "..." --extra-opts "-beta_sub0 1.4e3"
#
# --out-root <dir> puts the batch parent under <dir>/lunar_ice_harvesting/ instead
# of $SCRATCH/lunar_ice_harvesting/. Use it for runs that must survive: scratch is
# purged, the group directory is not. The directory must already exist -- a typo
# here must not silently fall back to scratch.
#   ./scripts/HPC/submit_batch.sh --tag mytag --tests "..." \
#       --out-root /resnick/groups/rubyfu/jbaglino/simulation_outputs
#
# --into <existing batch folder> adds the runs to a batch made earlier (e.g. the
# type-6 batch) instead of creating a new one. A run whose <geom>__<exp> folder
# already exists there is refused before anything is submitted. The new inputs
# and source snapshots go to inputs_snapshot_<ts>/ and src_snapshot_<ts>/, so the
# earlier runs' snapshots are kept; --tag and --out-root are ignored with --into.
#   ./scripts/HPC/submit_batch.sh --into /resnick/.../lunar_ice_harvesting/batch_X_type6 \
#       --tests-file studies/ice_harvesting/<file> -- --time=2-00:00:00
#
# Extra sbatch flags can be appended after --:
#   ./scripts/HPC/submit_batch.sh --tag mytag --tests "..." -- --time=0-04:00:00
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "$SCRIPT_DIR/../.." && pwd)"
RUN_SCRIPT="$SCRIPT_DIR/run_ice_harvesting.sh"
INPUTS_DIR="$PROJECT_ROOT/inputs"
GEOMETRY_DIR="$INPUTS_DIR/geometry"
EXPERIMENT_DIR="$INPUTS_DIR/experiment"
SOLVER_OPTS="$INPUTS_DIR/solver.opts"

# Resource-sizing parameters. FOUR copies of TARGET_DOFS_PER_CORE exist -- keep
# them in sync:
#   scripts/Studio/run_ice_harvesting.sh :: compute_optimal_nprocs
#   scripts/HPC/run_ice_harvesting.sh    :: compute_optimal_nprocs
# TARGET_DOFS_PER_CORE and MAX_TASKS_PER_NODE are sourced from
# scripts/lib/alloc.sh (single source of truth; see rationale there).
source "$PROJECT_ROOT/scripts/lib/alloc.sh"
source "$PROJECT_ROOT/scripts/lib/opts.sh"

# ---------------------------------------------------------------------------
# CLI parsing
# ---------------------------------------------------------------------------
tag=""
tests_arg=""
tests_file=""
sbatch_extra=()
extra_opts=()
out_root=""
into_dir=""

usage() {
    sed -n '2,35p' "$0"
    exit 1
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --tag)         tag="$2"; shift 2 ;;
        --tests)       tests_arg="$2"; shift 2 ;;
        --tests-file)  tests_file="$2"; shift 2 ;;
        --extra-opts)  read -ra extra_opts <<< "$2"; shift 2 ;;
        --out-root)    out_root="$2"; shift 2 ;;
        --into)        into_dir="$2"; shift 2 ;;
        --)            shift; sbatch_extra=("$@"); break ;;
        -h|--help)     usage ;;
        *)             echo "Unknown argument: $1"; usage ;;
    esac
done

# Build the list of tests
TESTS=()
if [[ -n "$tests_arg" ]]; then
    IFS=',' read -ra TESTS <<< "$tests_arg"
    # Trim leading/trailing whitespace from each entry (so `--tests "a, b,c"`
    # and indented backslash-continuation lines both work).
    for i in "${!TESTS[@]}"; do
        s="${TESTS[$i]}"
        s="${s#"${s%%[![:space:]]*}"}"   # strip leading whitespace
        s="${s%"${s##*[![:space:]]}"}"   # strip trailing whitespace
        TESTS[$i]="$s"
    done
elif [[ -n "$tests_file" ]]; then
    if [[ ! -f "$tests_file" ]]; then
        echo "❌ Tests file not found: $tests_file"
        exit 1
    fi
    # One "geom:exp" per line, ignore blank lines and # comments. Robustly
    # strip leading/trailing whitespace, surrounding quotes, and trailing
    # commas so the file format is forgiving (e.g. accidentally indented
    # heredocs, copy-pasted backslash continuations, quoted EOF markers).
    while IFS= read -r line; do
        line="${line%%#*}"                          # strip # comments
        line="${line%$'\r'}"                        # strip CR (Windows line endings)
        line="${line#"${line%%[![:space:]]*}"}"     # strip leading whitespace
        line="${line%"${line##*[![:space:]]}"}"     # strip trailing whitespace
        line="${line%,}"                            # strip trailing comma
        # Strip a single pair of surrounding quotes if present
        if [[ "$line" =~ ^\"(.*)\"$ ]]; then line="${BASH_REMATCH[1]}"; fi
        if [[ "$line" =~ ^\'(.*)\'$ ]]; then line="${BASH_REMATCH[1]}"; fi
        # Skip anything that isn't of the form geom:exp
        [[ -z "$line" ]] && continue
        [[ "$line" != *:* ]] && continue
        TESTS+=("$line")
    done < "$tests_file"
else
    echo "❌ Must supply --tests \"g1:e1,g2:e2,...\" or --tests-file <file>"
    usage
fi

if [[ ${#TESTS[@]} -eq 0 ]]; then
    echo "❌ No tests specified."
    exit 1
fi

cd "$PROJECT_ROOT"

# ---------------------------------------------------------------------------
# Build once (sets SKIP_COMPILE=1 for each fanned-out job — see compile_code
# in run_ice_harvesting.sh for the race-condition rationale).
# ---------------------------------------------------------------------------
echo ""
echo "--- Building lunar_ice_harvesting on submission host ---"
if ! make all; then
    echo "❌ Build failed. Fix the build before submitting jobs."
    exit 1
fi
if [[ ! -x ./lunar_ice_harvesting ]]; then
    echo "❌ ./lunar_ice_harvesting still missing after make all."
    exit 1
fi
echo "✅ Build complete."

# ---------------------------------------------------------------------------
# Create the shared parent batch folder (under --out-root if given, else
# $SCRATCH on HPC, else $PROJECT_ROOT/scratch for local testing).
# ---------------------------------------------------------------------------
TS=$(date +%Y-%m-%d__%H.%M.%S)
batch_name="batch_${TS}${tag:+_$tag}"

SNAP_SFX=""
if [[ -n "$into_dir" ]]; then
    if [[ ! -d "$into_dir" || ! -w "$into_dir" ]]; then
        echo "❌ --into is not a writable directory: $into_dir"
        exit 1
    fi
    BATCH_PARENT="$(cd "$into_dir" && pwd)"
    SNAP_SFX="_${TS}"
    for spec in "${TESTS[@]}"; do
        if [[ -e "$BATCH_PARENT/${spec%%:*}__${spec##*:}" ]]; then
            echo "❌ $BATCH_PARENT/${spec%%:*}__${spec##*:} already exists; not submitting anything"
            exit 1
        fi
    done
elif [[ -n "$out_root" ]]; then
    if [[ ! -d "$out_root" || ! -w "$out_root" ]]; then
        echo "❌ --out-root is not a writable directory: $out_root"
        exit 1
    fi
    BATCH_PARENT="$(cd "$out_root" && pwd)/lunar_ice_harvesting/$batch_name"
elif [[ -d "${SCRATCH:-}" ]]; then
    BATCH_PARENT="$SCRATCH/lunar_ice_harvesting/$batch_name"
else
    BATCH_PARENT="$PROJECT_ROOT/scratch/$batch_name"
fi
mkdir -p "$BATCH_PARENT"

echo "============================================================"
echo "  Lunar regolith DSM batch submission"
echo "  Tag         : ${tag:-<none>}"
echo "  Tests       : ${#TESTS[@]}"
echo "  Parent dir  : $BATCH_PARENT"
echo "  Target      : ${TARGET_DOFS_PER_CORE} DoFs/core (max ${MAX_TASKS_PER_NODE}/node)"
echo "============================================================"

# ---------------------------------------------------------------------------
# Stage shared assets at the batch level for reproducibility + easy download
# ---------------------------------------------------------------------------
INSNAP="$BATCH_PARENT/inputs_snapshot${SNAP_SFX}"
SRCSNAP="$BATCH_PARENT/src_snapshot${SNAP_SFX}"
mkdir -p "$INSNAP/geometry"
mkdir -p "$INSNAP/experiment"
mkdir -p "$SRCSNAP"
cp "$INPUTS_DIR/solver.opts"           "$INSNAP/"   2>/dev/null || true
# Recurse: the opts live in family sub-directories, so a top-level *.opts glob
# silently snapshots nothing. Mesh .dat files are deliberately NOT copied -- they
# are large and regenerable from preprocess/build_geometry_*.py.
stage_opts() {                      # <src_dir> <dst_dir>
    local src="$1" dst="$2" f rel
    [[ -d "$src" ]] || return 0
    while IFS= read -r f; do
        rel="${f#$src/}"
        mkdir -p "$dst/$(dirname "$rel")"
        cp "$f" "$dst/$rel"
    done < <(find "$src" -type f -name '*.opts' 2>/dev/null)
}
stage_opts "$GEOMETRY_DIR"   "$INSNAP/geometry"
stage_opts "$EXPERIMENT_DIR" "$INSNAP/experiment"
for ext in c h; do
    cp "$PROJECT_ROOT/src/"*.$ext     "$SRCSNAP/"      2>/dev/null || true
done
cp -r "$PROJECT_ROOT/include"          "$SRCSNAP/"      2>/dev/null || true
cp    "$PROJECT_ROOT/makefile"         "$SRCSNAP/"      2>/dev/null || true
cp    "$PROJECT_ROOT/postprocess"      -r  "$BATCH_PARENT/"               2>/dev/null || true
cp    "${BASH_SOURCE[0]}"              "$BATCH_PARENT/submit_batch${SNAP_SFX}.sh"

# Copy the local-postprocessing helper (for after the user downloads the batch)
if [[ -f "$PROJECT_ROOT/postprocess/run_batch_postprocess.sh" ]]; then
    cp "$PROJECT_ROOT/postprocess/run_batch_postprocess.sh" "$BATCH_PARENT/"
fi

# ---------------------------------------------------------------------------
# Per-geometry allocation sizer.
# Echoes "nprocs nnodes tasks_per_node total_dofs"
# ---------------------------------------------------------------------------
compute_alloc() {
    local geom_file="$1"
    local nx ny nz dof

    # dof from solver.opts, NOT hardcoded. This used to be a literal 4 while
    # solver.opts sets -dof 3, inflating every allocation by 4/3 on top of the
    # stale DoFs/core target. The other three sizers all read it from the file.
    dof=$(awk '$1=="-dof"{print $2}' "$SOLVER_OPTS" 2>/dev/null | head -n1)
    [[ -z "${dof:-}" ]] && dof=3

    # -geom_file meshes override -Nx/-Ny/-Nz; read the grid from the
    # "# DOF_GRID: nx ny [nz]" comment, matching submit_ice_harvesting.sh.
    if grep -q "^-geom_file" "$geom_file"; then
        read -r nx ny nz <<< "$(awk '$1=="#" && $2=="DOF_GRID:"{print $3, $4, $5}' "$geom_file" | head -n1)"
    else
        nx=$(awk '$1=="-Nx"{print $2}' "$geom_file" | head -n1)
        ny=$(awk '$1=="-Ny"{print $2}' "$geom_file" | head -n1)
        nz=$(awk '$1=="-Nz"{print $2}' "$geom_file" | head -n1)
    fi
    nx=${nx:-1}; ny=${ny:-1}; nz=${nz:-1}

    local total_dofs=$((dof * nx * ny * nz))
    local nprocs=$(( (total_dofs + TARGET_DOFS_PER_CORE - 1) / TARGET_DOFS_PER_CORE ))
    (( nprocs < 1 )) && nprocs=1

    local tasks_per_node=$nprocs
    (( tasks_per_node > MAX_TASKS_PER_NODE )) && tasks_per_node=$MAX_TASKS_PER_NODE

    local nnodes=$(( (nprocs + tasks_per_node - 1) / tasks_per_node ))
    (( nnodes < 1 )) && nnodes=1

    echo "$nprocs $nnodes $tasks_per_node $total_dofs"
}

# ---------------------------------------------------------------------------
# Submit one job: sbatch run_ice_harvesting.sh <geom> <exp> <tag>
# with BATCH_OUT_DIR pointing at the shared parent so all jobs end up there.
# ---------------------------------------------------------------------------
N_SUBMITTED=0
N_SKIPPED=0
submit_one() {
    local spec="$1"
    local geom="${spec%%:*}"
    local exp="${spec##*:}"
    if [[ "$geom" == "$exp" || -z "$geom" || -z "$exp" ]]; then
        echo "⚠ Invalid test spec (expected geom:exp): $spec"
        ((N_SKIPPED++)) || true
        return
    fi

    local geom_file exp_file
    geom_file="$(resolve_opts "$GEOMETRY_DIR"   "$geom")" || geom_file="$GEOMETRY_DIR/${geom}.opts"
    exp_file="$(resolve_opts  "$EXPERIMENT_DIR" "$exp")"  || exp_file="$EXPERIMENT_DIR/${exp}.opts"
    if [[ ! -f "$geom_file" ]]; then
        echo "⚠ Skipping $spec — geometry file not found: $geom_file"
        ((N_SKIPPED++)) || true
        return
    fi
    if [[ ! -f "$exp_file" ]]; then
        echo "⚠ Skipping $spec — experiment file not found: $exp_file"
        ((N_SKIPPED++)) || true
        return
    fi

    local job_name="${geom}__${exp}"
    local nprocs nnodes tasks_per_node total_dofs
    read -r nprocs nnodes tasks_per_node total_dofs < <(compute_alloc "$geom_file")

    printf "→ %-45s DoFs=%-8d nprocs=%-3d nodes=%-2d tasks/node=%d\n" \
        "$job_name" "$total_dofs" "$nprocs" "$nnodes" "$tasks_per_node"

    sbatch --job-name="$job_name" \
           --nodes="$nnodes" \
           --ntasks="$nprocs" \
           --ntasks-per-node="$tasks_per_node" \
           --mem-per-cpu="$(mem_per_cpu "$total_dofs" "$nprocs")" \
           --export=ALL,SKIP_COMPILE=1,BATCH_OUT_DIR="$BATCH_PARENT" \
           "${sbatch_extra[@]}" \
           "$RUN_SCRIPT" "$geom" "$exp" "$tag" "${extra_opts[@]}"
    ((N_SUBMITTED++)) || true
}

# ---------------------------------------------------------------------------
# Fan out
# ---------------------------------------------------------------------------
for spec in "${TESTS[@]}"; do
    submit_one "$spec"
done

echo ""
echo "============================================================"
echo "  Parsed     : ${#TESTS[@]} test specs"
echo "  Submitted  : $N_SUBMITTED jobs to SLURM"
echo "  Skipped    : $N_SKIPPED (file-not-found or malformed)"
echo "  Parent dir : $BATCH_PARENT"
echo "  Check with: squeue -u \$USER"
echo "  Once all jobs are done, download the parent dir, then run:"
echo "    bash $BATCH_PARENT/run_batch_postprocess.sh"
echo "============================================================"
