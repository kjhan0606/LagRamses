#!/bin/bash
#SBATCH --job-name=rar-qpp-sources
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_qpp_identity_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_qpp_identity_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_qpp_identity.sbatch")
root=$base/analysis/peak_qpp_identity_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Read stellar source identity and counts from two existing q_PP checkpoints. No dumps, backup or simulation.' >policy.txt
for id in l_1790530 q_1790529;do
    src=peak_qpp_early_$id
    branch=${id:0:1}
    cmp "$base/runs/$src/full.sha256" <(git -C "$repo" show "$rev:provenance/results/$src/full.sha256")
    (cd "$base/runs/$src";grep 'data_00001.h5$' full.sha256|sha256sum --strict --status -c -)
    ln -s "$base/runs/$src/output_00001/data_00001.h5" "$branch.h5"
    grep 'data_00001.h5$' "$base/runs/$src/full.sha256" | sed "s|output_00001/data_00001.h5|$branch.h5|" >>inputs.sha256
done
/home/kjhan/miniconda3/bin/python -IsB - <<'PY' >summary.json
import hashlib,json,h5py,numpy as np
records={}
def digest(x):
    return hashlib.sha256(x.astype('<f8').tobytes()).hexdigest()
def read(b):
    with h5py.File(b+'.h5') as h:
        p=h['particles']
        assert p.attrs['stellar_source_model_enabled'].item()==1
        x=p['stellar_source_model_values'][:]
        assert x.ndim==1 and np.isfinite(x).all()
        nr=0
        if 'identity' in p:
            for start in range(0,p['identity'].size,500000):
                sl=slice(start,start+500000)
                if 'birth_time' in p:
                    nr+=int(np.count_nonzero(p['birth_time'][sl]))
        records[b]=dict(length=len(x),digest=digest(x),epoch=h['header'].attrs['aexp'].item(),
                        particles=p['identity'].size if 'identity' in p else 0,
                        birth_time_nonzero=nr if 'birth_time' in p else None,
                        sinks=h['sinks'].attrs['nsink'].item())
        return x
l,q=read('l'),read('q')
assert abs(records['l']['epoch']-records['q']['epoch'])<1.e-12
n=min(len(l),len(q))
delta=np.flatnonzero(l[:n]!=q[:n])
records.update(common_length=n,prefix_differences=len(delta),extra_l=len(l)-n,
               first_difference=int(delta[0]) if len(delta) else None,extension_header=l[n:n+7].tolist(),
               matches_popiii_v2=bool(len(l)==n+1593 and not len(delta) and
                                        np.array_equal(l[n:n+7],[14,2,120,7,7,120,12])))
print(json.dumps(records,indent=2,allow_nan=False))
PY
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 summary.json >artifacts.sha256
echo QPP_SOURCES_MEASURED >COMPLETE
