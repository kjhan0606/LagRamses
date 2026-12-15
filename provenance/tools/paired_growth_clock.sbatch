#!/bin/bash
#SBATCH --job-name=rar-grow-clock
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/growth_clock_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/growth_clock_%j.err
set -Eeuo pipefail
ulimit -c 0
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?commit}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_growth_clock.sbatch")
p=$base/runs/paired_growth_from_1757725
m=$base/runs/paired_growth_from_1757779
root=$base/analysis/growth_clock_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 134217728
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "Read-only z49 gas histories. No simulations or dumps. Budget 128 MiB." > policy.txt
check() {
    (cd "$p";echo '83886c52b0b4dba18d6a639b974219a21cfc59f8fb0ef6c5ff935a5dd0d09932  raw.sha256' |sha256sum --status -c)
    (cd "$m";echo 'a94e04d26c686ee283f2b61d14233526452da2540dec6db6740072e2a4a0040c  raw.sha256' |sha256sum --status -c)
    for src in "$p" "$m";do
        (cd "$src";sha256sum --status -c raw.sha256 inputs.sha256 stage.sha256)
        (cd "$base/analysis/qumond_parent_spectra_1757442";sha256sum --status -c "$src/paired_inputs.sha256")
    done
}
check
sha256sum "$p"/raw.sha256 "$m"/raw.sha256 > parents.sha256
audit=$base/analysis/growth_audit_1757873
(cd "$audit"
 echo 'fb7db69435267a2ac24b2a2e4efca40649d2e7795a71bd030f501ee4dd035114  artifacts.sha256'|sha256sum --status -c
 sha256sum --status -c inputs.sha256 artifacts.sha256 parents.sha256)
sha256sum "$audit"/artifacts.sha256 >> parents.sha256
git -C "$repo" show "$rev:provenance/tools/paired_growth_clock.py" > clock.py
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 PYTHONPATH="$audit/provenance/tools"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset LD_LIBRARY_PATH PYTHONOPTIMIZE
sha256sum revision.txt policy.txt parents.sha256 job.sbatch clock.py > inputs.sha256
/home/kjhan/miniconda3/bin/python -B clock.py "$audit" "$p" "$m"
check
sha256sum --status -c inputs.sha256 parents.sha256
sha256sum inputs.sha256 clocks.json comparison.csv > artifacts.sha256
echo GROWTH_CLOCK_CHECKED > COMPLETE
