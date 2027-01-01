#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
# Bind the earlier clock replay to the successor controller and read to its last sampled clock.
sed -e 's/1922309/1922515/g' -e 's/data = f.read(2\*1024\*1024)/data = f.read(16*1024*1024)/' ../g451_z29_outlook_1913267/replay.py |
    /home/kjhan/miniconda3/bin/python -IsB -
