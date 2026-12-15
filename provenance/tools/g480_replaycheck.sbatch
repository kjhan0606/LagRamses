#!/bin/bash
#SBATCH --job-name=rar-g480_replaycheck
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g480_replaycheck_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g480_replaycheck_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g480_replaycheck.sbatch")
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 1073741824
root=$base/g480_replaycheck_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
module purge
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 G480_TOLERANCE=tight
git -C "$repo" archive "$rev" provenance/tools provenance/results/g480_reader_1758652/effective.nml | tar -xf -
src=/gpfs/kjhan/RAR_QUMOND/runs/g480_tight_1760953
test -f "$src/FAILED"
grep -Fxq runner=1ff378f92deded4574f06264458980c8360e1017 "$src/revision.txt"
(cd "$src"; sha256sum -c --status inputs.sha256 parents.sha256 snapshot.sha256)
mkdir resume
for f in effective.nml run.log resume/effective.nml resume/run.log; do
    cp "$src/$f" "$f"
    cmp "$src/$f" "$f"
done
sha256sum "$src"/{inputs.sha256,snapshot.sha256,checkpoint.json,run.log,resume/run.log} > parents.sha256
export PYTHONPATH="$PWD/provenance/tools"
srun -n1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B -c '
import g480_checkpoint as check
from pathlib import Path
import json
check.replay(diagnostics=True)
report = Path("replay.json").read_bytes()
assert json.loads(report)["strict_pass"] is False
try:
    check.replay()
except AssertionError as e:
    assert isinstance(e.args[0],dict) and not e.args[0]["strict_pass"]
else:
    raise RuntimeError("strict test unexpectedly passed")
assert Path("replay.json").read_bytes()==report
'
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 effective.nml run.log resume/effective.nml resume/run.log replay.json > artifacts.sha256
echo G480_DIAGNOSTIC_ONLY_REPLAY_FAILED > COMPLETE
