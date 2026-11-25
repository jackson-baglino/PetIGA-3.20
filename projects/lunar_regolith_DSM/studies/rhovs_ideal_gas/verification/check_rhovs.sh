#!/usr/bin/env bash
# Build and run check_rhovs.c against the solver's material_properties.c (needs PETSC_DIR, PETSC_ARCH, PETIGA_DIR).
set -euo pipefail
cd "$(dirname "$0")/../../.."
out=$(mktemp -d)
# every library PETSc was built with (a static libpetsc needs its external libraries listed)
petsc_libs=$(sed -n 's/^PETSC_WITH_EXTERNAL_LIB = //p' "$PETSC_DIR/$PETSC_ARCH/lib/petsc/conf/petscvariables")
"$PETSC_DIR/$PETSC_ARCH/bin/mpicc" -O2 -I"$PETSC_DIR/include" -I"$PETSC_DIR/$PETSC_ARCH/include" \
  -I"$PETIGA_DIR/include" -I"$PETIGA_DIR/$PETSC_ARCH/include" -I./include \
  studies/rhovs_ideal_gas/verification/check_rhovs.c src/material_properties.c -o "$out/check_rhovs" \
  -L"$PETIGA_DIR/$PETSC_ARCH/lib" -lpetiga $petsc_libs
"$out/check_rhovs"
