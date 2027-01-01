#!/bin/bash
#SBATCH --job-name=rar-g451-oc1923418
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_oc_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_oc_%j.err
set -euo pipefail
umask 077
module purge
module load gnu14
audit=/gpfs/kjhan/RAR_QUMOND/analysis/g451_original_capacity_1923418
cd /gpfs/kjhan/RAR_QUMOND/runs/g451_original_capacity_YA3Wt3iQ
test "$(cat submitted.txt)" = 1923418
test "$(cat revision.txt)" = a380f62c9f0c3a56c3be4e717e57d99147873045
cmp "$0" "$audit/check.sbatch"
mkdir "$audit/checked"
sha256sum --strict --status -c inputs.sha256 snapshots.sha256 logs.sha256 parents.sha256
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -sB - <<'PY' >"$audit/checked/report.json"
import json, math
from pathlib import Path
import h5py
from g451_original_capacity import events, compare_native_snapshots
report = {}
for model,n,num,target in [('l',16,3,.027),('q',4,2,.02024)]:
    dirs = [Path(model)/arm for arm in ('control','expanded')]
    files = [d/f'output_{num:05d}/data_{num:05d}.h5' for d in dirs]
    state = compare_native_snapshots(files)
    assert state['sinks'] and state['stars'] and abs(state['aexp']-target)<1e-12
    with h5py.File(files[0]) as f:
        counts = f["particles/npart_per_cpu"][:]
        assert int(f["header"].attrs["ncpu"].item()) == n
        assert counts.shape == (n,) and counts.sum() == f["particles"].attrs["npart_total"].item()
        state["peak_particles"] = int(counts.max())
    a,b = (events(d,n) for d in dirs)
    state['events'] = {}
    for tag in a:
        count = sum(map(len,a[tag]))
        assert count
        fields = {}
        for ar,br in zip(a[tag],b[tag],strict=True):
            for row1,row2 in zip(ar,br,strict=True):
                for col,(x,y) in enumerate(zip(row1,row2,strict=True),start=1):
                    if x == y: continue
                    assert model=='l' and tag=='RAR_NATIVE_SINK_ACCRETION_V1' and col in (8,9,11,48,49,50)
                    u,v = float(x),float(y)
                    assert math.isfinite(u) and math.isfinite(v) and (u>0 and v>0 or u<0 and v<0)
                    delta = abs(u-v)/max(abs(u),abs(v))
                    assert delta <= 1e-12
                    f = fields.setdefault(col,dict(changes=0,max_relative=0.,max_absolute=0.,example=[x,y]))
                    f['changes'] += 1
                    f['max_relative'] = max(f['max_relative'],delta)
                    f['max_absolute'] = max(f['max_absolute'],abs(u-v))
        state['events'][tag] = dict(rows=count, differing_columns_after_tag=fields)
    report[model]=state
print(json.dumps(report,indent=2,allow_nan=False))
PY
cd "$audit"
echo "$SLURM_JOB_ID" > checked/jobid
sha256sum check.sbatch checked/report.json checked/jobid >checked/evidence.sha256
echo EVALUATED >checked/COMPLETE
