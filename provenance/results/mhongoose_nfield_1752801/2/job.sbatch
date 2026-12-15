#!/bin/bash
#SBATCH --job-name=rar-mhg-nfield
#SBATCH --array=0-5%3
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=30G
#SBATCH --time=00:16:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/mhongoose_nfield_%A_%a.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/mhongoose_nfield_%A_%a.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/mhongoose_nfield.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/mhongoose_nfield_${SLURM_ARRAY_JOB_ID:?}_${SLURM_ARRAY_TASK_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'Static disc analysis. No observed velocity data, dumps, or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools provenance/results/mhongoose_n5068_1752769/artifacts.sha256 | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if type module >/dev/null 2>&1; then module purge; fi
py=/home/kjhan/miniconda3/bin/python
p=mhongoose_n5068_1752769
d="$base/$p"
cmp "$d/artifacts.sha256" "provenance/results/$p/artifacts.sha256"
grep -Fxq MHONGOOSE_N5068_COMPLETE "$d/COMPLETE"
(cd "$d"; sha256sum -c --status artifacts.sha256)
sha256sum "$d/artifacts.sha256" > parents.sha256
env -u LD_LIBRARY_PATH "$py" -B provenance/tools/test_mhongoose_nfield.py
srun --ntasks=1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/mhongoose_nfield.py "$d/products" products "$SLURM_ARRAY_TASK_ID"
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo MHONGOOSE_NFIELD_COMPLETE > COMPLETE
