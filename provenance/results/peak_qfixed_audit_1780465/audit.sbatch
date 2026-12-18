#!/bin/bash
#SBATCH --job-name=rar-qfixed-audit
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_qfixed_audit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_qfixed_audit_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_qfixed_audit.sbatch")
src=$base/runs/peak_qfixed_gate_1780445
out=$base/analysis/peak_qfixed_audit_$SLURM_JOB_ID
mkdir "$out";cd "$out"
(cd "$src";sha256sum --strict --status -c inputs.sha256)
cmp "$src/ramses_final3d" "$base/builds/peak_qfixed_1780430/ramses_final3d"
test -z "$(find "$src" -maxdepth 1 -type d \( -name 'output_*' -o -name 'backup_*' \) -print -quit)"
cp "$0" audit.sbatch
echo "$1" > audit_revision.txt
cp "$src"/{job.sbatch,inputs.sha256,revision.txt,executable_revisions.txt,effective.nml,timing.txt,rank_*.log} .
git -C "$repo" show "$1:provenance/tools/peak_qfixed_check.py" > check.py
for f in rank_*.log;do
    if grep -Eqi 'FATAL:|failed to converge|did not converge|ERROR:|NaN/Inf detected|MPI_ABORT' "$f";then exit 1;fi
done
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE PYTHONPATH="$src/tests:$src/provenance/tools" /home/kjhan/miniconda3/bin/python -sB check.py > summary.json
sha256sum audit.sbatch audit_revision.txt job.sbatch check.py inputs.sha256 revision.txt executable_revisions.txt effective.nml timing.txt rank_*.log summary.json > artifacts.sha256
echo Q_FIXED_LOG_AUDIT_VERIFIED > COMPLETE
