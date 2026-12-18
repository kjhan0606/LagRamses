#!/bin/bash
#SBATCH --job-name=rar-load-check
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_disc_load_check_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_disc_load_check_%j.err
set -euo pipefail
base=/gpfs/kjhan/RAR_QUMOND
out=$base/analysis/peak_disc_load_check_$SLURM_JOB_ID
src=$base/runs/peak_disc_load_1781918
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
(cd "$src";grep -qx RUNS_FINISHED COMPLETE;sha256sum --strict --status -c inputs.sha256 build.sha256 results.sha256
test -z "$(find . -name 'output_*' -o -name 'backup_*')")
cp "$src"/{inputs.sha256,build.sha256,results.sha256,revision.txt,8/effective.nml} .
for n in 8 16 32 64 128;do
    cmp effective.nml "$src/$n/effective.nml"
    cp "$src/$n/run.log" "$n.log"
done
export OPENBLAS_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -I - "$src" > metrics.txt <<'PY'
import numpy as np
from pathlib import Path
import re,sys
root=Path(sys.argv[1])
cases=[8,16,32,64,128]
data={}
records={}
for n in cases:
    text=Path(f'{n}.log').read_text()
    count,mass=re.search(r'DISC_LOAD\s+(\d+)\s+(\S+)',text).groups()
    assert int(count)==n**3 and abs(float(mass)-(1-.0493017/.315))<1e-7
    records[n]=np.array(re.findall(r'Main step=\s*\d+ mcons=\s*(\S+) econs=\s*(\S+) epot=\s*(\S+)',text),float)
    assert records[n].shape==(4,3) and abs(records[n][:,0]).max()<1e-10
    t=np.loadtxt(root/str(n)/'leaf.txt')
    assert t.shape==(512+1464+3*5979,10) and np.isfinite(t).all()
    data[n]=t[np.lexsort(t[:,[5,4,3,1,0]].T)]
    np.testing.assert_array_equal(data[n][:,:6],data[8][:,:6])
print('step side cells epot econs relative_force_L2 L5_relative_force_L2 L5_rho_std L5_z_rms_over_total')
for step in range(5):
    ref=data[128]
    select=ref[:,0]==step
    ref=ref[select]
    vol=2.**(-3*ref[:,1])
    assert vol.sum()==1 and len(np.unique(ref[:,1:6],axis=0))==len(ref)
    for n in cases:
        t=data[n][select]
        f=t[:,7:]
        norm=np.sum(f*f,axis=1)
        pot=-np.dot(vol,norm)/(3*.315*t[0,2])
        if step:
            np.testing.assert_allclose(pot,records[n][step-1,2],rtol=.005)
        err=np.sum((f-ref[:,7:])**2,axis=1)
        den=np.sum(ref[:,7:]**2,axis=1)
        fine=t[:,1]==5
        row=[step,n,len(t),pot,records[n][step-1,1] if step else '-',np.sqrt(vol@err/(vol@den))]
        if fine.any():
            row.extend([np.sqrt(err[fine].sum()/den[fine].sum()),np.std(t[fine,6]),np.sqrt(np.sum(f[fine,2]**2)/norm[fine].sum())])
        print(*row,flush=True)
PY
sha256sum *.log job.sbatch revision.txt effective.nml metrics.txt inputs.sha256 results.sha256 build.sha256 > artifacts.sha256
echo PASS > COMPLETE
