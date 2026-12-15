#!/bin/bash
#SBATCH --job-name=rar-icshape_report
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/icshape_report_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/icshape_report_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/icshape_report.sbatch")
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 1073741824
root=$base/icshape_report_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools | tar -xf -
if type module >/dev/null 2>&1; then module purge; fi
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
array=${2:?}
dirs=()
for id in {0..11}; do
    [[ $id =~ ^[0-9]+$ ]]
    dirs+=("$base/icshape_${array}_$id")
done
for dir in "${dirs[@]}"; do
    (cd "$dir"; sha256sum -c --status artifacts.sha256 parents.sha256)
    sha256sum "$dir/artifacts.sha256" >> parents.sha256
done
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/icshape_report.py "${dirs[@]}" > summary.txt
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 summary.txt ages.csv folds.csv history.csv > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo ICSHAPE_REPORT_COMPLETE > COMPLETE
