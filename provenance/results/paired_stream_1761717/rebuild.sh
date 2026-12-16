#!/bin/bash
set -euo pipefail
src=$(cd "$(dirname "$0")" && pwd -P)
cd "$src"
sha256sum --status -c archive.sha256
out=${1:?pass a new directory}
mkdir "$out"
cp replay/*.{py,npz,json} "$out/"
cd "$out"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLCONFIGDIR="$PWD/mpl"
unset PYTHONPATH PYTHONOPTIMIZE
python3 -Bs paired_stream_measure.py waves
python3 -Bs paired_stream_measure.py growth
python3 -Bs paired_stream_factorial.py
for f in cdm.csv waves.csv growth.csv thermal.csv common.csv;do cmp "$f" "$src/replay/$f";done
echo "Verified wave integrals, live CDM and paired gas tables"
