#!/bin/bash
#SBATCH --job-name=rar-limit-budget
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_limited_budget_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_limited_budget_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
parent=${2:?parent job}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_limited_budget.sbatch")
case "$parent" in
  1779995) steps=2; marker=EINT_REPLAY_VERIFIED ;;
  1780304) steps=10; marker=LIMITED_REPLAY_VERIFIED ;;
  *) exit 1 ;;
esac
src=$base/runs/peak_eint_replay_$parent
out=$base/analysis/peak_limited_budget_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
printf '%s\n' "$src" > parent.txt
grep -Fxq "$marker" "$src/COMPLETE"
grep -E '  (rank_[0-7]\.log|probe\.json)$' "$src/artifacts.sha256" > parent.sha256
test "$(wc -l < parent.sha256)" -eq 9
(cd "$src"; sha256sum --strict --status -c "$out/parent.sha256")
git -C "$repo" show "$rev:provenance/tools/peak_limited_budget.py" > budget.py
module purge
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
printf '%s\n' 'Log-only audit; no snapshots or backups.' > output_policy.txt
env -u LD_LIBRARY_PATH -u PYTHONPATH /home/kjhan/miniconda3/bin/python -IsB budget.py "$src" "$steps" > budget.json
sha256sum job.sbatch revision.txt parent.txt parent.sha256 budget.py budget.json output_policy.txt > artifacts.sha256
printf '%s\n' LIMITED_WORK_BUDGET_VERIFIED > COMPLETE
