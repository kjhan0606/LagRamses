#!/bin/bash
#SBATCH --job-name=rar-g451-parent-field-match
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:03:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_parent_field_match_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_parent_field_match_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONPATH PYTHONOPTIMIZE PYTHONHOME LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
b=/gpfs/kjhan/RAR_QUMOND
rev=dd748c1100ea619590f1d2700c8d6db6fc3f7740
out="$b/analysis/g451_parent_field_match_$SLURM_JOB_ID"
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" >revision.txt
git -C "$repo" show "$rev:provenance/tools/lcdm_g434_trace_density.py" >lcdm_g434_trace_density.py
git -C "$repo" show "$rev:provenance/results/g451_trace_ic_models_1802002/report.json" >g451_ic.json
git -C "$repo" show "$rev:provenance/results/qumond_g434_ic_1763070/zoom.json" >g434_ic.json
cd "$out"
/home/kjhan/miniconda3/bin/python -sB - "$b" >comparison.json <<'PY'
import hashlib
import json
from pathlib import Path
import re
import sys

import numpy as np

from lcdm_g434_trace_density import grid

base = Path(sys.argv[1])
paths = [base/"runs"/p/"ic8" for p in
         ("g434_qumond_parent_target_1766830", "g451_step621_q_1804835")]
g434 = json.loads(Path('g434_ic.json').read_text())['domain_shift']
reference = np.array([int(n) for n in re.findall(r'-?\d+', g434)])
shift = np.array(json.loads(Path('g451_ic.json').read_text())['shift_xyz']) - reference
assert reference.shape == shift.shape == (3,)
diagnostics = {}
sources = {}
for field in ('ic_deltab','ic_velbx','ic_velby','ic_velbz'):
    files = [p/field for p in paths]
    arrays = []
    for path in files:
        values, offset = grid(path, 99, 8, omega_m=.0493017)
        assert values.shape == (256,)*3 and not np.any(offset)
        sources[str(path)] = hashlib.sha256(path.read_bytes()).hexdigest()
        arrays.append(values)
    old, new = arrays
    aligned = np.roll(old, shift=tuple(shift[::-1]), axis=(0,1,2))
    # Plane-wise summation in double precision avoids holding four full double arrays.
    xx = yy = xy = err = 0.
    n_equal = 0
    max_delta = 0.
    for g, t in zip(aligned, new, strict=True):
        a, b = g.astype(float), t.astype(float)
        diff = a-b
        xx += np.sum(a*a)
        yy += np.sum(b*b)
        xy += np.sum(a*b)
        err += np.sum(diff*diff)
        n_equal += np.count_nonzero(a==b)
        max_delta = max(max_delta, np.max(abs(diff)))
    diagnostics[field] = dict(total_cells=int(old.size),exactly_equal_cells=int(n_equal),
                              normalised_inner_product=xy/np.sqrt(xx*yy),
                              g451_to_g434_norm=np.sqrt(yy/xx),
                              relative_rms_difference=np.sqrt(err/xx),
                              maximum_absolute_difference=max_delta)
print(json.dumps(dict(shift_xyz=shift.tolist(), sources=sources, fields=diagnostics),
                 indent=2, allow_nan=False))
PY
sha256sum job.sbatch revision.txt g4*_ic.json lcdm_g434_trace_density.py comparison.json >artifacts.sha256
echo G451_PARENT_FIELDS_COMPARED >COMPLETE
