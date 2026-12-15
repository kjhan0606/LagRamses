#!/bin/bash
set -euo pipefail
src=$(cd "$(dirname "$0")" && pwd)
dest=${1:?new trial directory}
(cd "$src";sha256sum --status -c archive.sha256)
mkdir "$dest"
cd "$dest"
cp "$src"/replay/{*.npz,*.json,*.py} .
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
unset PYTHONPATH LD_LIBRARY_PATH PYTHONOPTIMIZE
py=${PYTHON:-python3}
"$py" -Bs paired_entropy.py
"$py" -Bs paired_interp_compare.py
"$py" -Bs paired_interp_replay.py
for k in entropy comparison mesh;do cmp "$k.csv" "$src/replay/$k.csv";done
echo "Matched the three entropy and growth tables."
