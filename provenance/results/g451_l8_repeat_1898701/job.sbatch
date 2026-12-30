#!/bin/bash
#SBATCH --job-name=rar-g451-l8-repeat
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=1G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_l8_repeat_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_l8_repeat_%j.err
# Compare saved diagnostics from two runs with the same rank count.
set -Eeuo pipefail
umask 077
module purge
unset PYTHONHOME PYTHONPATH LD_LIBRARY_PATH PYTHONOPTIMIZE
export MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/g451_l8_repeat.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_l8_repeat_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
echo "$rev" >revision.txt
cp "$0" job.sbatch
for entry in 1897531:awQucDDa 1898619:NiaQ2SN1;do
    id=${entry%:*}
    run=$base/runs/g451_l4_8_${entry#*:}
    grep -Fxq "$id" "$run/claimed/jobid"
    grep -Fxq G451_L4_MEASURED_8 "$run/COMPLETE"
    test ! -e "$run/FAILED"
    (cd "$run";sha256sum --strict --status -c artifacts.sha256 inputs.sha256 parents.sha256 logs.sha256)
    sha256sum "$run"/{artifacts.sha256,inputs.sha256,parents.sha256,logs.sha256,raw.sha256} >>parents.sha256
    ln -s "$run" "$id"
    # Only job metadata and the absolute paths of the two yield files may differ.
    grep -vE '  (job.sbatch|revision.txt|policy.txt)$' "$id/inputs.sha256" >"$id.inputs"
    sed "s|$run/ssp/|ssp/|g" "$id/runtime.txt" >"$id.env"
    cp "$id/summary.json" "$id.json"
done
cmp 1897531/parents.sha256 1898619/parents.sha256
cmp 1897531.inputs 1898619.inputs
cmp 1897531.env 1898619.env
cmp 1897531/header.json 1898619/header.json
test 1897531/output_00003 -ef 1898619/output_00003
sacct -PX -j 1897531,1898619 -o JobID,State,ExitCode,Start,End,ElapsedRaw,AllocCPUS,NNodes,NodeList >slurm.psv
for id in 1897531 1898619; do grep -q "^$id|COMPLETED|0:0|" slurm.psv; done
show provenance/tools/g451_scale.py >g451_scale.py
for f in check_grafic_zoom_reader check_qumond_cosmo_step;do show "tests/$f.py" >"$f.py";done
sha256sum *.py *.inputs *.env *.json slurm.psv revision.txt job.sbatch parents.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB - <<'PY'
from pathlib import Path
import re
import numpy as np
from check_qumond_cosmo_step import records
from g451_scale import lcdm_visit_check, read, write

assert __debug__
jobs = ('1897531', '1898619')
a, b = (read(j+'.json') for j in jobs)
for key in ('step','particles','leaves','tagged_leaves','active_stars','cumulative_births','sinks'):
    assert a[key] == b[key]
for key in ('aexp','gas_mass_box','tagged_mass_box','peak_tagged_hydrogen_cm3'):
    np.testing.assert_allclose(b[key],a[key],rtol=1.e-7,atol=0)
logs = [re.sub(r'RAR_GLOBAL_INVENTORY_V1\s*','RAR_GLOBAL_INVENTORY_V1',
               Path(j,'rank_0.log').read_text()) for j in jobs]
report = {}
for label in ('before_agn','after_agn','before_cooling','after_cooling'):
    data = [records(log,'RAR_GLOBAL_INVENTORY_V1'+label,33) for log in logs]
    # The final gravity evaluation may also call AGN at the output time.
    x, y = (v[v[:,0] < 576] for v in data)
    np.testing.assert_array_equal(x[:,0],np.arange(572,576))
    np.testing.assert_array_equal(y[:,[0,1,2,21,22,29]],x[:,[0,1,2,21,22,29]])
    assert np.isfinite([x, y]).all()
    np.testing.assert_allclose(y,x,rtol=1.e-7,atol=1.e-25)
    d = abs(y-x)
    report[label] = dict(changed_columns=np.flatnonzero(d.any(axis=0)).tolist(),
        max_abs_momentum_change=d[:,4:7].max(), max_relative_momentum_change=(d[:,4:7]/abs(x[:,4:7])).max(),
        max_relative_gas_mass_change=(d[:,3]/x[:,3]).max(), max_relative_energy_change=(d[:,7]/x[:,7]).max(),
        max_relative_tagged_mass_change=(d[:,20]/x[:,20]).max())
    if label == 'after_cooling':
        report['visits'] = lcdm_visit_check(*logs,x,y)
report['times_s'] = {j: list(map(float,re.findall(r'Time elapsed since last coarse step:\s+(\S+)',log)))
                     for j,log in zip(jobs,logs,strict=True)}
assert all(len(v) == 4 for v in report['times_s'].values())
report['hdf5_sha256'] = {j: next(s.split()[0] for s in Path(j,'raw.sha256').read_text().splitlines()
                                  if s.endswith('/data_00004.h5')) for j in jobs}
write('comparison.json',report)
PY
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum revision.txt job.sbatch inputs.sha256 parents.sha256 *.inputs *.env *.json slurm.psv >artifacts.sha256
echo G451_L8_REPEAT_CHECKED >COMPLETE
