#!/bin/bash
#SBATCH --job-name=rar-wave-check
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_disc_smooth_check_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_disc_smooth_check_%j.err
set -euo pipefail
base=/gpfs/kjhan/RAR_QUMOND
out=$base/analysis/peak_disc_smooth_check_$SLURM_JOB_ID
src=$base/runs/peak_disc_smooth_1781972
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
(cd "$src";grep -qx RUNS_FINISHED COMPLETE;sha256sum --strict --status -c inputs.sha256 build.sha256 results.sha256
test -z "$(find . -name 'output_*' -o -name 'backup_*')")
cp "$src"/{inputs.sha256,build.sha256,results.sha256,revision.txt,build.log} .
for mode in disc full;do mkdir "$mode";cp "$src/$mode"/{effective.nml,run.log} "$mode/";done
export OPENBLAS_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -I - "$src" > metrics.txt <<'PY'
import numpy as np
from pathlib import Path
import sys
root=Path(sys.argv[1])
exact={l:dict(np.load(root/f'exact{2**l}.npz')) for l in [3,4,5]}
energy=float(exact[3]['energy'])
def norm(x):return (x*x).sum(axis=1)
def ratio(a,b):return np.sqrt(norm(a-b).sum()/norm(b).sum())
print('mesh step cells mean_sq_over_exact centre_sq_over_exact relative_vector_L2 z_rms_over_exact')
for mode in ('full','disc'):
    t=np.loadtxt(root/mode/'leaf.txt')
    assert np.isfinite(t).all()
    for step in range(5):
        y=t[t[:,0]==step]
        assert len(y)==([512,4096,32768,32768,32768] if mode=='full' else [512,1464,5979,5979,5979])[step]
        lev=y[:,1].astype(int)
        w=2.**(-3*lev)
        assert w.sum()==1 and np.ptp(y[:,2])<1e-12
        ijk=np.floor(y[:,3:6]*2.**lev[:,None]).astype(int)
        assert np.unique(y[:,1:6],axis=0).shape[0]==len(y)
        f=y[:,7:]/(1.5*.315*y[:,2,None])
        g=np.zeros_like(f)
        for l in np.unique(lev):
            mask=lev==l
            idx=tuple(ijk[mask].T)
            g[mask]=exact[l]['force'][idx]
            np.testing.assert_allclose(y[mask,6],1+exact[l]['delta'][idx],rtol=0,atol=1e-6)
        assert abs(g[:,2]).max()<1e-12
        print(mode,step,len(y),w@norm(f)/energy,w@norm(g)/energy,
              np.sqrt(w@norm(f-g)/(w@norm(g))),np.sqrt(w@f[:,2]**2/energy),flush=True)
        if step!=2:continue
        if mode=='full':
            uniform=np.empty((32,32,32,3))
            uniform[tuple(ijk.T)]=f
            continue
        fine=lev==5
        idx=tuple(ijk[fine].T)
        active=np.zeros((32,32,32),bool)
        active[idx]=True
        interior=active.copy()
        for axis in range(3):
            for shift in (-1,1,-2,2):interior &= np.roll(active,shift,axis)
        offset=(y[fine,3:6]-[.99,.02,.5])
        offset=(offset-np.rint(offset))*16000*y[fine,2,None]
        z=offset@(np.array([2,3,6])/7)
        cylinder=(abs(z)<=5)&(norm(offset)-z*z<=45**2)
        print('region cells patch_error uniform_error patch_vs_uniform')
        for label,keep in [('all_L5',active[idx]),('two_cell_edge',~interior[idx]),('inside',interior[idx]),('cylinder',cylinder)]:
            p=f[fine][keep]
            u=uniform[idx][keep]
            target=g[fine][keep]
            assert len(p)>0
            print(label,len(p),ratio(p,target),ratio(u,target),ratio(p,u))
PY
sha256sum build.log job.sbatch revision.txt */effective.nml */run.log metrics.txt inputs.sha256 results.sha256 build.sha256 > artifacts.sha256
echo PASS > COMPLETE
