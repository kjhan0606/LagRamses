#!/bin/bash
set -euo pipefail
src=$(cd "$(dirname "$0")" && pwd -P)
cd "$src"
sha256sum --status -c archive.sha256
out=${1:?supply a fresh output directory}
mkdir "$out"
cp replay/*.{npz,py} "$out/"
cd "$out"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLCONFIGDIR="$PWD/mpl"
unset PYTHONOPTIMIZE PYTHONPATH
python3 -Bs paired_shock_compare.py
python3 -Bs paired_shock_profile.py
for t in collision.csv shear.csv slabs.csv;do cmp "$t" "$src/replay/$t";done
for f in gas_shock.pdf gas_shock.png;do
    if ! cmp -s "$f" "$src/replay/$f";then echo "Renderer differs for $f. Check the Matplotlib and font versions.";fi
done
