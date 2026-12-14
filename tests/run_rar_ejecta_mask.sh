#!/bin/bash
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
src=$repo/patch/lagRamses
tmp=$(mktemp -d /tmp/rar-ejecta.XXXXXXXX)
cd "$tmp"
gfortran -cpp -DPHASE0_STELLAR_ENRICHMENT -DNDIM=3 -DNPRE=8 -DNVAR=18 -DNENER=0 \
  -ffree-line-length-none -fcheck=all -ffpe-trap=invalid,zero,overflow \
  "$src/amr_parameters.jaehyun.f90" \
  "$src"/stellar_{enrichment_config,enrichment_contract,snia_physical_contract,native_units}.f90 \
  "$src"/stellar_{snia_cell_deposition,ramses_field_map,ramses_bridge}.f90 \
  "$repo/tests/test_rar_ejecta_mask.f90" -o check
./check
