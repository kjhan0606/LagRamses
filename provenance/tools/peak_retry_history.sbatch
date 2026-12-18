#!/bin/bash
#SBATCH --job-name=rar-retry-history
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_retry_history_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_retry_history_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_retry_history.sbatch")
src=$base/runs/peak_retry_replay_b1774790
(cd "$src";grep -Fxq RETRY_VERIFIED COMPLETE;grep -Fxq "$2" jobid.txt;sha256sum --strict --status -c artifacts.sha256 inputs.sha256 ranks.sha256)
out=$base/analysis/peak_retry_history_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
cp "$src"/{jobid.txt,transport.txt,summary.json} .
git -C "$repo" show "$rev:provenance/results/peak_parent_cfl_1774263/bounds.tsv" > bounds.tsv
git -C "$repo" show "$rev:provenance/results/peak_parent_flux_report_1774253/flux.json" > flux.json
git -C "$repo" show "$rev:provenance/results/peak_parent_heat_1774297/matched.tsv" > matched.tsv
sha256sum transport.txt bounds.tsv flux.json matched.tsv "$src/rank_0.log" > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH PYTHONPATH="$src/tests" /home/kjhan/miniconda3/bin/python -sB - "$src" <<'PY' > comparison.json
import sys,json,re
import numpy as np
from pathlib import Path
from check_qumond_cosmo_step import records
text=(Path(sys.argv[1])/'rank_0.log').read_text()
hist=records(text,'RAR_QUMOND_PUBLICATION_V1',10)
force=hist[np.r_[np.diff(hist[:,0])!=0,True]]
inventory=records(re.sub(r"RAR_GLOBAL_INVENTORY_V1\s*","RAR_GLOBAL_INVENTORY_V1",text),"RAR_GLOBAL_INVENTORY_V1after_native_birth",33)
for x in (force,inventory):
    np.testing.assert_array_equal(x[:,0],np.arange(311))
    assert np.isfinite(x).all()
baseline=np.loadtxt("matched.tsv")
assert baseline.shape==(310,9)
np.testing.assert_allclose(inventory[:-1,1],baseline[:,0],atol=5e-13,rtol=0)
def relative(actual,expected):
    np.testing.assert_allclose(actual,expected,atol=0,rtol=1e-8)
    return float(np.max(np.abs(actual/expected-1)))
data=np.loadtxt("transport.txt",usecols=(1,2,3,4,5,6))
before=data[data[:,1]==0]
retry=data[data[:,1]==1]
np.testing.assert_array_equal(before[:,0],np.arange(311))
np.testing.assert_array_equal(retry[:,0],[310])
assert (before[:-1,4]>0).all() and before[-1,4]<0<retry[0,4]
reference=np.loadtxt("bounds.tsv",skiprows=1)
trial=json.loads(Path('flux.json').read_text())[-1]
assert trial['step']==310
print(json.dumps(dict(common_accepted_steps=310,
    maximum_relative_rms_force_change=relative(force[:-1,9],baseline[:,1]),
    maximum_relative_gas_energy_change=relative(inventory[:-1,7],baseline[:,2]),
    maximum_relative_original_minimum_change=relative(before[:,4],reference[:,3]),
    last_retry_vs_local_trial=relative(retry[0,4],trial['hllc0'][0]),
    last_trial=before[-1,4],last_accepted=retry[0,4],last_epoch=inventory[-1,1]),indent=2,allow_nan=False))
PY
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 job.sbatch revision.txt jobid.txt summary.json comparison.json > artifacts.sha256
echo RETRY_HISTORY_VERIFIED > COMPLETE
