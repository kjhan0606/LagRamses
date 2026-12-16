#!/bin/bash
# Reproduce the NGC 2403 paper tables from light and gas inputs on a compute node.
# Usage on Grammar with four CPUs: bash rebuild.sh /absolute/path/to/new-folder
set -Eeuo pipefail
umask 077
ulimit -c 0
test -n "$SLURM_JOB_ID"
test "$SLURM_CPUS_PER_TASK" -ge 4
here=$(cd "$(dirname "$0")" && pwd)
target=$1
[[ $target = /* && ! -e $target ]]
mkdir "$target"
cd "$here"
for d in surface vscan isoquad vscale vprecision vwindow vcheck; do
    (cd "$d";sha256sum --status -c inputs.sha256 artifacts.sha256)
done
cp -a surface/provenance "$target/"
cp vscan/rar_vscan.py isoquad/rar_isoquad.py vscale/rar_vscale.py vprecision/rar_vprecision.py \
    vwindow/rar_vwindow.py vcheck/rar_vcheck.py "$target/"
cd "$target"
python=/home/kjhan/miniconda3/bin/python
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
unset PYTHONPATH LD_LIBRARY_PATH
for item in surface vscan isoquad vscale vprecision vwindow vcheck; do
    file=rar_$item.py
    if [[ $item == surface ]]; then file=provenance/tools/$file;fi
    "$python" -Bs "$file" > "$item.log"
    echo "$item reproduced"
done
# Compare force results with mixed absolute and relative tolerances. BLAS
# implementations can assign a different azimuth in exact symmetry ties.
"$python" -IB - "$here" <<'PY'
import csv, math, sys
from pathlib import Path
import numpy as np
p = Path(sys.argv[1])
for name in ('surface/fields','vscan/candidates'):
    with np.load(p/(name+'.npz')) as a,np.load(Path(name).name+'.npz') as b:
        assert set(a.files) == set(b.files)
        for k in a.files:
            np.testing.assert_allclose(a[k],b[k],rtol=2e-11,atol=1.e-10)
for name in ('vscan/selected','isoquad/controls','isoquad/isolated','vscale/variation','vscale/margins',
             'vprecision/precision','vwindow/windows','vwindow/bounds','vcheck/check'):
    ref = p/(name+'.csv')
    with ref.open() as a, Path(ref.name).open() as b:
        for t,u in zip(csv.DictReader(a),csv.DictReader(b),strict=True):
            assert t.keys()==u.keys()
            for k in t:
                if t[k]==u[k]:
                    continue
                if name=='vscan/selected' and k in ('ray','grid','YP','YQ'):
                    continue
                assert math.isclose(float(t[k]),float(u[k]),rel_tol=2e-10,abs_tol=1.e-10),(name,k,t[k],u[k])
    print("Verified",name)
PY
echo VERIFIED > COMPLETE
