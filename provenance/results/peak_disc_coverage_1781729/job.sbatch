#!/bin/bash
#SBATCH --job-name=rar-disc-cover
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_disc_coverage_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_disc_coverage_%j.err
set -euo pipefail
base=/gpfs/kjhan/RAR_QUMOND
out=$base/analysis/peak_disc_coverage_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
for j in 1781704 1781723;do
  (cd "$base/runs/peak_disc_mesh_$j";grep -qx RUNS_FINISHED COMPLETE;sha256sum --strict --status -c inputs.sha256 results.sha256
   test -z "$(find . -name 'output_*' -o -name 'backup_*')"
   mkdir -p "$out/$j"/{on,off}
   cp revision.txt inputs.sha256 results.sha256 "$out/$j/"
   for m in on off;do cp "$m"/{effective.nml,run.log} "$out/$j/$m/";done)
done
export OPENBLAS_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -I - > coverage.txt <<'PY'
from pathlib import Path
import numpy as np
import struct
from collections import Counter
for j,goal in [(1781704,4),(1781723,5)]:
    root=Path('/gpfs/kjhan/RAR_QUMOND/runs/peak_disc_mesh_'+str(j))
    dx=struct.unpack_from('<f',(root/'ic3/ic_deltab').read_bytes(),16)[0]
    assert dx==2
    assert (root/'on/composite_epoch_00000_leaf.tsv').read_bytes()==(root/'off/composite_epoch_00000_leaf.tsv').read_bytes()
    for mode in ['off','on']:
        d=root/mode
        f=sorted(d.glob('composite_epoch_*_leaf.tsv'))[-1]
        a=float(f.read_text().splitlines()[1].split()[2])
        x=np.loadtxt(f)
        assert np.isfinite(x).all() and (x[:,6]>0).all() and np.sum(x[:,5]**3)==1
        cells={(int(row[1]),*np.floor(row[2:5]/row[5]).astype(int)) for row in x}
        assert len(cells)==len(x)
        axis=np.array([2,3,6])/7
        u=np.array([3,0,-1])/np.sqrt(10)
        v=np.cross(axis,u)
        ang=np.arange(720)*np.pi/360
        radii=np.arange(46)
        p=(np.cos(ang)[:,None]*u+np.sin(ang)[:,None]*v)[:,None,:]*radii[None,:,None]
        p=(np.array([.99,.02,.5])+(p[:,None,:,:]+np.array([-5,0,5])[None,:,None,None]*axis)/(8000*dx*a))%1
        found=Counter()
        for l in range(3,6):
            hits=Counter(map(tuple,np.floor(p.reshape(-1,3)*2**l).astype(int)))
            found[l]=sum(n for key,n in hits.items() if (l,*key) in cells)
        print(j,mode,len(x),a,dict(found),np.dot(x[:,6],x[:,5]**3))
        assert sum(found.values())==found[goal if mode=='on' else 3]==p.size//3
PY
sha256sum job.sbatch coverage.txt */*.txt */*.sha256 */*/* > artifacts.sha256
echo PASS > COMPLETE
