#!/usr/bin/env bash
# [MACRO] Build and run the yukawa_born consistency test.
set -euo pipefail
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
SOURCE=$(cd -- "$SCRIPT_DIR/../.." && pwd)
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
gfortran -O2 -std=f2008 -Wall -ffpe-trap=invalid,zero,overflow \
  "$SCRIPT_DIR/test_sidm_yukawa_born.f90" "$SOURCE/patch/cuRamses/sidm_estimator.f90" \
  "$SOURCE/patch/cuRamses/sidm_angular.f90" -o "$tmp/t"
"$tmp/t"
