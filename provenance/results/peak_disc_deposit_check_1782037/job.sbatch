#!/bin/bash
#SBATCH --job-name=rar-deposit-check
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_disc_deposit_check_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_disc_deposit_check_%j.err
set -euo pipefail
base=/gpfs/kjhan/RAR_QUMOND
out=$base/analysis/peak_disc_deposit_check_$SLURM_JOB_ID
src=$base/runs/peak_disc_deposit_1782023
loads=$base/runs/peak_disc_load_1781918
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
(cd "$src";grep -qx PASS COMPLETE;sha256sum --strict --status -c artifacts.sha256 diagnostics.sha256 inputs.sha256)
(cd "$loads";grep -qx RUNS_FINISHED COMPLETE;sha256sum --strict --status -c results.sha256)
sha256sum "$src"/{artifacts.sha256,diagnostics.sha256} "$loads/results.sha256" > sources.sha256
export OPENBLAS_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -I - "$src" "$loads" > effects.txt <<'PY'
from pathlib import Path
import sys
import numpy as np
src,loads=map(Path,sys.argv[1:])
sys.path.insert(0,str(src))
from peak_disc_deposit import read,keys

def vol(t):return 2.**(-3*t[:,1])
def accel(t):return t[:,7:]/t[:,2,None]
def sq(f):return (f*f).sum(1)
def power(t):return vol(t)@sq(accel(t))
def rel(t,u,mask):
    np.testing.assert_array_equal(t[:,[1,3,4,5]],u[:,[1,3,4,5]])
    w=vol(t)*mask
    assert w.sum()>0
    return np.sqrt((w@sq(accel(t)-accel(u)))/(w@sq(accel(t))))

print('side leaf_source_integral_steps_0_1_2_3_4')
for n in (8,16,32,64,128):
    x=np.loadtxt(loads/str(n)/'leaf.txt')
    print(n,*[vol(x[x[:,0]==s])@x[x[:,0]==s,6] for s in range(5)])
print('step parent_level covered_count integrated_child_minus_parent')
for step in (1,2):
    allrows=read(src/'live/leaf.txt',step)
    orig=read(loads/'128/leaf.txt',step)
    bycell=dict(zip(keys(allrows),allrows[:,6]))
    ids=set(keys(orig))
    total=sum(v/512 for k,v in bycell.items() if k[0]==3)
    np.testing.assert_allclose(total,1,atol=1.e-10,rtol=0)
    for level in range(3,3+step):
        diffs=[]
        for key,den in bycell.items():
            if key[0]!=level or key in ids:continue
            children=[bycell[(level+1,*(2*np.array(key[1:])+b))] for b in np.ndindex(2,2,2)]
            diffs.append((np.mean(children)-den)*2.**(-3*level))
        total+=sum(diffs)
        print(step,level,len(diffs),sum(diffs))
    np.testing.assert_allclose(total,vol(orig)@orig[:,6],rtol=0,atol=1.e-12)

a,b=[read(loads/'128/leaf.txt',s) for s in (1,2)]
c,d=[read(src/'native/run/leaf.txt',s) for s in (1,2)]
r=read(src/'restricted/run/leaf.txt',2)
base=power(a)
print('source_then_mesh_then_replay_residual_over_initial', (power(c)-base)/base,
      (power(d)-power(c))/base,(power(b)-power(d))/base)
offset=b[:,3:6]-[.99,.02,.5]
offset=(offset-np.rint(offset))*16000*b[:,2,None]
z=offset@(np.array([2,3,6])/7)
disc=(abs(z)<=5)&(sq(offset)-z*z<=45**2)
assert disc.sum()==62 and np.all(b[disc,1]==5)
print('region count native_replay_error restricted_difference')
for key,mask in [('cylinder',disc),('outside',~disc),('L5',b[:,1]==5),('L4',b[:,1]==4)]:
    print(key,mask.sum(),rel(b,d,mask),rel(b,r,mask))
PY
sha256sum effects.txt sources.sha256 job.sbatch > artifacts.sha256
echo PASS > COMPLETE
