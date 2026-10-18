#!/usr/bin/env bash
# save_review.sh <run_name> <folder_label> <outp> [every] [note...]
# Converts diag_out/<run_name> to ParaView files in ~/SimulationResults/review_scratch/<date>_<folder_label>/vtk/<run_name>/
# and appends a line to that folder's NOTES.txt. The folder is cleaned automatically after 14 days (add a file KEEP to keep it).
set -euo pipefail
run="$1"; label="$2"; outp="$3"; every="${4:-1}"; shift 4 2>/dev/null || shift $#
root="$(cd "$(dirname "$0")/../.." && pwd)"
dest="$HOME/SimulationResults/review_scratch/$(date +%F)_${label}"
mkdir -p "$dest/vtk" "$dest/figures"
py="${PYTHON:-$HOME/PetIGA-3.20/projects/lunar_regolith_DSM/venv_lunar/bin/python}"
"$py" "$root/scripts/diag/to_vtk.py" "$root/diag_out/$run" "$dest/vtk/$run" --outp "$outp" --every "$every"
opts=$(grep -m1 -o "mpiexec.*" "$root/diag_out/$run/log.txt" 2>/dev/null | head -c 200 || true)
echo "$(date '+%F %T')  $run  (outp $outp, every $every)  ${*:-}" >> "$dest/NOTES.txt"
echo "open: $dest/vtk/$run/series.pvd"
