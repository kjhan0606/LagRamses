#!/bin/bash
#SBATCH --job-name=rar-qpp-p3-check
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_qpp_p3_check_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_qpp_p3_check_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?full commit}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_qpp_p3_check.sbatch")
root=$base/analysis/peak_qpp_p3_check_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo 'Test the reader on existing stellar model arrays. No snapshots, backups or new integrations.' > policy.txt
git -C "$repo" show "$rev:provenance/results/peak_qpp_identity_1791627/summary.json" > reference.json
git -C "$repo" show "$rev:provenance/tools/peak_qpp_p3_epoch.py" > stellar_check.py
/home/kjhan/miniconda3/bin/python -sB - "$base" <<'PY' > summary.json
import json
import sys
from pathlib import Path
import h5py
import numpy as np
from stellar_check import source, read, digest

ref = read("reference")
def original(name):
    path = Path(sys.argv[1]) / "runs" / ("peak_qpp_early_" + name) / "output_00001/data_00001.h5"
    with h5py.File(path) as f:
        x = f["particles/stellar_source_model_values"][:]
        assert digest(x) == ref[name[0]]["digest"]
    return x

l, q = original("l_1790530"), original("q_1790529")
assert np.array_equal(l[:len(q)], q) and len(l) == len(q)+1593
# Exercise the parser only. Suffixes from phase0_source_identity are synthetic.
v = np.r_[l, 15, 1]
u = np.r_[l, 16, 1, 8, 8, 22, 1, 18, 22, .5, .5, 3.83573328362753845e-13, 1, .15, 1, 0, 1, 1, 1, 1, 1]
a = source(v, "q", ref)
b = source(u, "l", ref)
assert a["shared_digest"] == b["shared_digest"] and a["primordial_count"] == b["primordial_count"] == 1593
bad = []
def reject(reason, x, branch):
    try:
        source(x, branch, ref)
    except AssertionError:
        bad.append(reason)
    else:
        raise ValueError(reason)
reject("missing Pop III", np.r_[q, 15, 1], "q")
reject("missing MPI policy", l, "l")
reject("wrong branch", u, "q")
for reason, x, branch, i in [("shared table", v, "q", 100), ("last Pop III value", v, "q", -3),
                             ("MPI size", u, "l", -18), ("AGN efficiency", u, "l", -8)]:
    y = x.copy()
    y[i] = np.nextafter(y[i], np.inf)
    reject(reason, y, branch)
print(json.dumps(dict(synthetic_restart_fields=True, common_digest=a["shared_digest"],
                      rejected=bad, accepted=["q","l"]), indent=2))
PY
sha256sum job.sbatch revision.txt policy.txt reference.json stellar_check.py summary.json > artifacts.sha256
echo QPP_P3_READER_TESTED > COMPLETE
