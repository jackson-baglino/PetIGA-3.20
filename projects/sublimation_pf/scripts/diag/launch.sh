#!/usr/bin/env bash
# launch.sh <name> <Lambda> <sedbound 0|1> <t_final> [extra opts]  (runs in background-friendly foreground)
cd "$(dirname "$0")/../.."
n="$1"; L="$2"; b="$3"; tf="$4"; shift 4
NP=${NP:-3} scripts/diag/run_diag.sh "$n" 2D_ice_sed_contact -Lambda "$L" -ic_clip_ice 1 -vi_sed_bound "$b" -t_final "$tf" -outp ${OUTP:-10} "$@"
