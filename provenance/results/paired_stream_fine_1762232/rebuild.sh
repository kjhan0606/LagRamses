#!/bin/bash
# Reconstruct phase, amplitude, and total changes from the common 32^3 fields.
# Invoke on a Slurm compute node. Supply a fresh absolute output directory.
set -Eeuo pipefail
umask 077
test -n "$SLURM_JOB_ID"
src=$(cd "$(dirname "$0")" && pwd)
target=$1
[[ $target = /* && ! -e $target ]]
(cd "$src";sha256sum --status -c archive.sha256)
mkdir "$target"
cd "$target"
cp "$src"/fields/{paired_stream_phase.py,factorial.csv,fields.npz} .
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
py=/home/kjhan/miniconda3/bin/python
"$py" -IB paired_stream_phase.py |tee report.txt
"$py" -IB - "$src" <<'PY'
from pathlib import Path
import csv,math,sys
with Path("phase.csv").open() as a, (Path(sys.argv[1])/"fields/phase.csv").open() as b:
    rows = list(zip(csv.DictReader(a),csv.DictReader(b),strict=True))
    assert len(rows)==28
    for u,v in rows:
        assert u.keys()==v.keys()
        for k,value in u.items():
            if k in ("band","change","modes"):
                assert value==v[k]
            else:
                assert math.isclose(float(value),float(v[k]),rel_tol=2.e-10,abs_tol=1.e-13)
print("Verified 28 comparisons")
PY
echo VERIFIED > COMPLETE
