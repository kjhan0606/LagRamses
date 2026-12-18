#!/bin/bash
#SBATCH --job-name=rar-disc-match
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_disc_match_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_disc_match_%j.err
set -euo pipefail
base=/gpfs/kjhan/RAR_QUMOND
out=$base/analysis/peak_disc_match_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
l=$base/runs/peak_disc_cdm_1781801
q=$base/runs/peak_disc_mesh_1781723
for d in "$l" "$q";do
    (cd "$d"; grep -qx RUNS_FINISHED COMPLETE;sha256sum --strict --status -c inputs.sha256 results.sha256)
done
(cd "$l";sha256sum --strict --status -c ic.sha256)
cp "$l"/{inputs.sha256,ic.sha256,results.sha256,revision.txt,seed.txt} .
for m in off on;do mkdir "$m";cp "$l/$m"/{effective.nml,run.log} "$m/";done
export OPENBLAS_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -I - "$l" "$q" > comparison.txt <<'PY'
import sys
from pathlib import Path
import h5py,numpy as np
l,q=map(Path,sys.argv[1:])
axis=np.array([2,3,6])/7
u=np.array([3,0,-1])/np.sqrt(10)
v=np.cross(axis,u)
theta=np.arange(720)*np.pi/360
r=(np.cos(theta)[:,None]*u+np.sin(theta)[:,None]*v)[:,None,:]*np.arange(46)[None,:,None]
points=(r[:,None,:,:]+np.array([-5,0,5])[None,:,None,None]*axis).reshape(-1,3)
for m in ['off','on']:
    file=sorted((q/m).glob('composite_epoch_*_leaf.tsv'))[-1]
    aq=float(file.read_text().splitlines()[1].split()[2])
    table=np.loadtxt(file)
    qc={(int(x[1]),*np.floor(x[2:5]/x[5]).astype(int)) for x in table}
    with h5py.File(next((l/m).glob('output_*/*.h5')),'r') as f:
        a=float(np.asarray(f['header'].attrs['aexp']).item())
        mass=f['particles/mass'][:]
        print(m,'epoch LCDM QUMOND',a,aq,'particles',len(mass),mass.sum())
        assert len(mass)==512 and np.allclose(mass,(1-.0493017/.315)/512,atol=0,rtol=1.e-6)
        assert abs(a-aq)<1.e-6
        cells=set()
        gas=0.
        for lev in range(3,6):
            name=f'level_{lev}'
            if name not in f['amr']:continue
            g=f['amr'][name]
            grid=np.column_stack([g['xg_'+str(i)][:] for i in (1,2,3)])
            coord=grid*2**(lev-1)-.5
            assert np.max(np.abs(coord-np.rint(coord)))<1.e-7
            base=2*np.rint(coord).astype(int)
            idx=np.arange(8)[:,None]>>np.arange(3)&1
            xyz=(base[:,None,:]+idx).reshape(-1,3)%2**lev
            leaf=g['son_flag'][:]==0
            rho=f['hydro'][name]['uold_1'][:][leaf]
            assert np.isfinite(rho).all() and np.all(rho>0)
            gas+=rho.sum()*2.**(-3*lev)
            block={(lev,*c) for c in xyz[leaf]}
            assert len(block)==leaf.sum()
            cells.update(block)
        assert sum(2.**(-3*c[0]) for c in cells)==1
        print('gas',gas,'leaves LCDM QUMOND common',len(cells),len(qc),len(cells & qc))
        assert abs(gas-.0493017/.315)<1.e-6
        goal=3 if m=='off' else 5
        for lab,scale,mesh in [('LCDM',a,cells),('QUMOND',aq,qc)]:
            pos=(np.array([.99,.02,.5])+points/(16000*scale))%1
            hits=sum((goal,*c) in mesh for c in np.floor(pos*2**goal).astype(int))
            print(lab,'level',goal,'hits',hits)
            assert hits==len(points)
PY
sha256sum job.sbatch comparison.txt *.txt inputs.sha256 ic.sha256 results.sha256 */* |sort -u > artifacts.sha256
echo PASS > COMPLETE
