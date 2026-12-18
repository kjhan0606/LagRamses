#!/bin/bash
#SBATCH --job-name=rar-g434-recovery-audit
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_recovery_audit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_recovery_audit_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
root=$base/runs/qumond_g434_sources_1765640
rev=${1:?full committed revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g434_recovery_audit.sbatch")
out=$base/analysis/g434_recovery_audit_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
sacct -X -nP -j 1765640 -o JobID,State,ExitCode,Elapsed > parent_state.txt
if grep -Fxq 'G434_QUMOND_ADAPTIVE_CHECKPOINT_VERIFIED' "$root/COMPLETE" 2>/dev/null; then
    printf '%s\n' 'Parent completed its original audit; use its original result.' > result.txt
    echo ORIGINAL_PARENT_VERIFIED > COMPLETE
    exit 0
fi
git -C "$repo" show "$rev:provenance/tools/g434_recovery_audit.py" > audit.py
module purge
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB audit.py "$root" candidate.json
sha256sum job.sbatch revision.txt parent_state.txt audit.py candidate.json > artifacts.sha256
echo G434_RESTART_CANDIDATE_IDENTIFIED > COMPLETE
