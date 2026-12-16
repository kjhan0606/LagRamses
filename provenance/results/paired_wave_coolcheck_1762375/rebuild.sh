#!/bin/bash
# Recompute the response table on a Grammar Slurm node from the compact fields.
set -Eeuo pipefail
test -n "$SLURM_JOB_ID"
src=$(cd "$(dirname "$0")" && pwd)
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
out=$1
[[ "$out" = /* && ! -e "$out" ]]
(cd "$src";sha256sum --status -c archive.sha256)
mkdir "$out"
cd "$out"
cp "$src"/analysis/{paired_wave_coolcheck.py,fields.npz} .
git -C "$repo" show b6169ca099beeac07062828faab2c109bafe686f:provenance/results/paired_stream_fine_1762232/fields/fields.npz > reference.npz
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
/home/kjhan/miniconda3/bin/python -Bs - <<'PY'
import numpy as np
from paired_wave_coolcheck import compare,write
with np.load("fields.npz") as f:
    clock=f["clock"]
    data={key:f[key] for key in f.files if key.startswith("cool")}
write("response",compare(data,clock))
PY
cmp response.csv "$src/analysis/response.csv"
echo RAR_COOLING_RESPONSE_REPLAYED > COMPLETE
