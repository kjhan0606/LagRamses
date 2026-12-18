#!/bin/bash
#SBATCH --job-name=rar-aperture-test
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_mass_quadrature_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_mass_quadrature_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_mass_quadrature.sbatch")
out=$base/analysis/peak_mass_quadrature_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/peak_mass_weights.py" > peak_mass_weights.py
git -C "$repo" show "$rev:provenance/results/peak_zoom_sparc_1775022/budget.tsv" > budget.tsv
git -C "$repo" show "$rev:provenance/results/peak_mass_transfer_1775751/mass.csv" > mass.csv
sha256sum peak_mass_weights.py budget.tsv mass.csv > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB - <<'PY'
from peak_mass_weights import weights
import numpy as np
import csv
with open("budget.tsv") as f:
    masses={r["name"]:float(r["baryon_msun"]) for r in csv.DictReader(f,delimiter="\t") if float(r["ml"])==.5}
masses.update(M8=1e8,M9=1e9,M10=1e10)
with open("mass.csv") as f:
    r0=next(float(a["R_Mpc_h"]) for a in csv.DictReader(f) if float(a["mass_msun"])==1e10)
with open("errors.tsv","x") as f:
    out=csv.writer(f,delimiter="\t",lineterminator="\n")
    out.writerow("model level steps radius_cells max_volume_error density_relative_error compression_relative_error boost_change".split())
    for label,mass in masses.items():
        for level in (13,14):
            r=r0*(mass/1e10)**(1/3)*2**level/100
            n=int(np.ceil(2*r))+1
            x=(np.arange(2*n)+.5-n)/r
            axes=[x[:,None,None],x[None,:,None],x[None,None,:]]
            # Coordinates are in units of R. Mean r^2 is 3/5 and 12/5.
            # With rho=1-0.01*r^2 and v=-x, -div(rho v)=3-0.05*r^2.
            rho=1-.01*sum(a*a for a in axes)
            assert rho.min()>0
            for steps in (4,8):
                a,e=weights(r,n,steps)
                b,g=weights(2*r,n,steps)
                w=a-b
                assert max(abs(e),abs(g))<.005
                np.testing.assert_allclose(w.sum(),0,atol=1e-13)
                def avg(v):
                    return np.einsum("ijk,ijk->",w,v)
                np.testing.assert_allclose([avg(v) for v in axes],0,atol=1e-12)
                assert not np.any(w[[0,-1],:,:]) and not np.any(w[:,[0,-1],:]) and not np.any(w[:,:,[0,-1]])
                def compression(boost):
                    total=0.
                    for i,v in enumerate(axes):
                        u=np.einsum("ijk,ijk->",b,rho*(boost[i]-v))/np.einsum("ijk,ijk->",b,rho)
                        total-=avg(np.gradient(rho*(boost[i]-v),axis=i)-u*np.gradient(rho,axis=i))*r
                    return total
                c=compression([0,0,0])
                delta=compression([13,-47,99])-c
                assert abs(delta)<1e-10
                d=avg(rho-1)
                assert abs(d/.018-1)<.005 and abs(c/.09-1)<.005
                out.writerow([label,level,steps,r,max(abs(e),abs(g)),d/.018-1,c/.09-1,delta])
PY
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch errors.tsv > artifacts.sha256
echo APERTURE_TOY_VERIFIED > COMPLETE
