#!/bin/bash
#SBATCH --job-name=rar-copy-check
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_retry_cross_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_retry_cross_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_retry_cross.sbatch")
out=$base/analysis/peak_retry_cross_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
ln -s "$base/runs/peak_retry_exercise_b1774790" reset
ln -s "$base/runs/peak_parent_retry_forced_b1774791" copy
ln -s "$base/runs/peak_retry_auto_b1774790" auto
for dir in reset copy auto;do
    (cd "$dir";sha256sum --strict --status -c inputs.sha256 artifacts.sha256
     if [[ "$dir" == copy ]];then grep -Fxq COPY_RETRY_TWO_STEPS_VERIFIED COMPLETE;sha256sum -c --strict --status logs.sha256
     else grep -Fxq RETRY_VERIFIED COMPLETE;sha256sum -c --strict --status ranks.sha256;fi)
    cmp "$dir/effective.nml" copy/effective.nml
    grep -E '  (ic8|ssp)/' "$dir/inputs.sha256" |sort > "$dir.fields"
    test -s "$dir.fields"
    cmp reset.fields "$dir.fields"
    sha256sum "$dir"/{artifacts.sha256,summary.json,transport.txt,rank_0.log} >> inputs.sha256
done
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB - <<'PY' > summary.json
from pathlib import Path
import json,math
def read(d):
    return json.loads(Path(d,'summary.json').read_text())
a,b,c=map(read,('reset','copy','auto'))
assert a.keys()==b.keys()==c.keys()
for k,v in a.items():
    if isinstance(v,float):
        assert math.isclose(v,b[k],rel_tol=1e-10,abs_tol=1e-16 if 'residual' in k else 0),k
    else:assert b[k]==v
def trials(d):
    rows=[]
    for line in Path(d,'transport.txt').read_text().splitlines():
        t=line.split()
        if 'RETRY_V1' not in t[0]:continue
        i,j=map(int,t[1:3])
        if d=='copy':j-=1
        if j<0:continue
        rows.append((i,j,float(t[-2]),float(t[-1])))
    return rows
first,second=trials('reset'),trials('copy')
assert len(first)==len(second)==3
for x,y in zip(first,second):
    assert x[:2]==y[:2] and math.isclose(x[2],y[2],rel_tol=1e-11)
    assert max(x[3],y[3])<=1e-11
for d in ('copy','reset','auto'):
    assert read(d)['leaves']==256**3
print(json.dumps(dict(reset=a,copy=b,automatic=c,reset_trials=first,copy_trials=second,
    energy_change_vs_auto=b['energy_code']/c['energy_code']-1,
    force_change_vs_auto=b['final_rms_force']/c['final_rms_force']-1),indent=2,allow_nan=False))
PY
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 summary.json > artifacts.sha256
echo CROSS_RETRY_VERIFIED > COMPLETE
