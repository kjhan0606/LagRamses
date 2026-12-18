#!/bin/bash
#SBATCH --job-name=rar-quarter-audit
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=12G
#SBATCH --time=00:12:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_quarter_recover_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_quarter_recover_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_quarter_recover.sbatch")
src=$base/runs/peak_limit_quarter_1780750
out=$base/analysis/peak_quarter_recover_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
cp "$0" recovery.sbatch
echo "$1" > recovery_revision.txt
test -f "$src/FAILED"
grep -Fxq 3779e25bc76bfbe5e032c03ba1d86a15564c5645 "$src/revision.txt"
(cd "$src";sha256sum --strict --status -c inputs.sha256;test -z "$(find . -maxdepth 1 -type d -name 'backup_*' -print -quit)";test "$(find . -maxdepth 1 -type d -name 'output_*' -printf '%f')" = output_00001)
ln -s "$src"/{ic8,ssp,provenance,tests,ramses_final3d,output_00001,rank_*.log} .
cp "$src"/{*.py,effective.nml,job.sbatch,revision.txt,inputs.sha256,executable_revisions.txt,selection.json,output_policy.txt,timing.txt} .
ln -s "$base/runs/peak_eint_replay_1779954" shadow
(cd shadow;sha256sum --strict --status -c artifacts.sha256)
sha256sum recovery.sbatch recovery_revision.txt shadow/artifacts.sha256 shadow/rank_*.log rank_*.log output_00001/{COMPLETE,info_00001.txt,data_00001.h5} > recovery.sha256
target=0.02000715729523397
budget=10737418240
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
unset PYTHONOPTIMIZE
for f in rank_*.log; do
    if grep -Eqi 'FATAL:|failed to converge|did not converge|ERROR:|NaN/Inf detected|MPI_ABORT' "$f"; then exit 1; fi
done
test -z "$(find . -maxdepth 1 -type d -name 'backup_*' -print -quit)"
test "$(find . -maxdepth 1 -name 'output_[0-9]*' -printf '%f\n')" = output_00001
test -f output_00001/COMPLETE
test -s output_00001/data_00001.h5
grep -Fq 'FFTW3 CPU direct Poisson solver enabled' rank_0.log
count=$(grep -c '^PEAK_WORK ' rank_0.log)
((count>=109 && count<=115))
/home/kjhan/miniconda3/bin/python -IsB probe.py 1 work_epoch "$count" > probe.json
/home/kjhan/miniconda3/bin/python -IsB limit.py "$count" > limit.json
grep -Fq '"positive_after_kicks": true' probe.json
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python3 -sB peak_parent_lstep.py "$target" > lcdm_summary.json
env -u LD_LIBRARY_PATH PYTHONPATH="$out/tests:$out/provenance/tools" /home/kjhan/miniconda3/bin/python -sB peak_parent_epoch.py l > summary.json
sha256sum --strict --status -c inputs.sha256
test "$(du -sb .|cut -f1)" -lt "$budget"
sha256sum inputs.sha256 effective.nml executable_revisions.txt summary.json lcdm_summary.json timing.txt rank_*.log output_00001/{COMPLETE,info_00001.txt,data_00001.h5} > artifacts.sha256
sha256sum probe.json limit.json >> artifacts.sha256
sha256sum --strict --status -c recovery.sha256
sha256sum recovery.sbatch recovery_revision.txt recovery.sha256 >> artifacts.sha256
echo LCDM100_LIMITED_QUARTER_VERIFIED > COMPLETE
