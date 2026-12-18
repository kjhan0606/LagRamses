#!/bin/bash
#SBATCH --job-name=rar-strain-test
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_strain_pair_test_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_strain_pair_test_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
out=/gpfs/kjhan/RAR_QUMOND/analysis/peak_strain_pair_test_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_strain_pair_test.sbatch")
cp "$0" job.sbatch
echo "$1" > revision.txt
git -C "$repo" show "$1:provenance/tools/peak_strain_pair.py" > compare.py
export OPENBLAS_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB - <<'PY' > checks.txt
import json,runpy,numpy as np
from pathlib import Path
ns=runpy.run_path('compare.py')
compare,load=ns['compare'],ns['load']
def reject(action):
    try: action()
    except (AssertionError,ValueError):return
    raise RuntimeError('invalid comparison accepted')
for name,mode,xs in [('l','early',[-16,0,16]),('q','qzoom',[16,0,32])]:
    root=Path(name)
    root.mkdir()
    meta=dict(mode=mode,aexp=.01007596192292711,H=4.,dx=.1)
    rows=[]
    for R in [8,16]:
        meta[str(R)]=dict(n=3)
        for x in xs:
            v=1.-x/8+(name=='q')*.25
            rows.append([x,0,0,R,200,v,v,v,v,v,1.,0.,1.])
    np.savetxt(root/'sites.tsv',rows)
    (root/'summary.json').write_text(json.dumps(meta))
lm,l=load('l')
qm,q=load('q')
r,t=compare(lm,l,qm,q)
assert t.shape==(4,20)
for R in ('8','16'):
    assert r[R]['common']==2 and r[R]['joint_inward']==1
    assert r[R]['median_q_minus_l'][0]==.25
print('reordered, partially overlapping samples and signed differences verified')
reject(lambda:compare(lm,l,dict(qm,aexp=.02),q))
reject(lambda:compare(lm,l,dict(qm,dx=.11),q))
reject(lambda:compare(lm,l,qm,{}))
np.savetxt('q/sites.tsv',rows[:-1]+[rows[0]])
reject(lambda:load('q'))
print('different epochs, unequal radii, no overlap and duplicates rejected')
PY
sha256sum job.sbatch revision.txt compare.py checks.txt > artifacts.sha256
echo PAIR_TEST_VERIFIED > COMPLETE
