#!/usr/bin/env bash
# Run one small local diagnostic: run_diag.sh <name> <geometry> [extra solver opts...]
set -uo pipefail
cd "$(dirname "$0")/../.."
name="$1"; geom="$2"; shift 2
export folder="$PWD/diag_out/$name"; rm -rf "$folder"; mkdir -p "$folder"
mpiexec -np ${NP:-1} ./permafrost -options_file inputs/solver.opts -options_file "inputs/geometry/$geom.opts" \
  -options_file inputs/experiment/${EXP:-1day_T-20_h1.00}.opts -output_path "$folder" "$@" > "$folder/log.txt" 2>&1
echo "exit=$? $(ls "$folder" | wc -l) files, $(grep -c 'TS Step\|^ *[0-9]* TS' "$folder/log.txt") step lines"
