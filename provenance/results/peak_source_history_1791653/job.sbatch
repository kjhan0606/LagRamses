#!/bin/bash
#SBATCH --job-name=rar-source-history
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_source_history_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_source_history_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?commit}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_source_history.sbatch")
case "$2" in
    q)
        src=$base/runs/peak_pop_restart_1791645
        grep -Fxq QUMOND_POP_RESTART_VERIFIED "$src/COMPLETE"
        grep -Fxq 06f346ae0b7f7f5e10fa72836c3fde349b524528 "$src/revision.txt"
        manifests=(artifacts.sha256 logs.sha256 initial.sha256) ;;
    l)
        src=$base/runs/peak_qpp_restart_1791636
        grep -Fxq QPP_LCDM_RESTART_EVOLVED "$src/COMPLETE"
        grep -Fxq 55093c18850f5da2aaeb89ee47d98d099158140e "$src/revision.txt"
        manifests=(artifacts.sha256 full.sha256) ;;
    *) exit 2 ;;
esac
root=$base/analysis/peak_source_history_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "$2 $src" >source.txt
echo 'Read stellar metallicities, energy histories and source records only. No new dumps or backups.' >policy.txt
(cd "$src";sha256sum --strict --status -c "${manifests[@]}")
sha256sum "$src/artifacts.sha256" job.sbatch revision.txt policy.txt source.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB - "$2" "$src" <<'PY' >summary.json
import hashlib,json,sys
from pathlib import Path
import h5py,numpy as np
q=sys.argv[1]=='q'
root=Path(sys.argv[2])
resume='resume' if q else 'split'
final=2 if q else 3
def measure(folder,n):
    with h5py.File(root/f'{folder}/output_{n:05}/data_{n:05}.h5') as f:
        h=f['header'].attrs
        p=f['particles']
        out={k:h[k].item() for k in ('time','aexp','nstep_coarse','aexp_old','epot_tot_old','epot_tot_int','const','mass_sph')}
        digest=hashlib.sha256(p['stellar_source_model_values'][:].astype('<f8').tobytes()).hexdigest()
        assert digest=='a69c395b338ae24fa852f9646a75d4bf3dbb42ecca6e0c997e7d15ba0c36c4a4'
        if q:
            mask=p['identity'][:]>0
            z=p['metallicity'][:][mask]
            assert len(z) and np.isfinite(z).all() and np.all(z>=0)
            out.update(stars=len(z),primordial=int((z==0).sum()),min_Z=z.min(),max_Z=z.max(),
                       mass=p['mass'][:][mask].sum(),initial_mass=p['mp0'][:][mask].sum(),
                       progressed=int(np.count_nonzero(p['indtab'][:][mask])))
        return out
states=[measure('continuous',final-1),measure('continuous',final),measure(resume,final)]
_,a,b=states
assert a['nstep_coarse']==b['nstep_coarse']
np.testing.assert_allclose([a['time'],a['aexp']],[b['time'],b['aexp']],rtol=1.e-12)
counts={}
for d in ('continuous',resume):
    counts[d]=sum((root/d/f'rank_{i}.log').read_bytes().count(b'RAR_POPIII_V1') for i in range(4 if q else 8))
print(json.dumps(dict(midpoint=states[0],continuous=a,restarted=b,popiii_markers=counts,
                      difference={k:b[k]-a[k] for k in a if b[k]!=a[k]}),indent=2,allow_nan=False))
PY
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt policy.txt source.txt inputs.sha256 summary.json >artifacts.sha256
echo SOURCE_AND_ENERGY_MEASURED >COMPLETE
