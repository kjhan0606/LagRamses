#!/bin/bash
#SBATCH --job-name=rar-mhg-recoverplot
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:06:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/mhongoose_recoverplot_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/mhongoose_recoverplot_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/mhongoose_recoverplot.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/mhongoose_recoverplot_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'Static disc analysis. No observed velocity data, dumps, or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools/plot_mhongoose_recovery.py \
    provenance/results/mhongoose_recovery_1752550/artifacts.sha256 | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if type module >/dev/null 2>&1; then module purge; fi
p=mhongoose_recovery_1752550
d="$base/$p"
grep -Fxq 'MHONGOOSE_RECOVERY_COMPLETE' "$d/COMPLETE"
cmp "$d/artifacts.sha256" "provenance/results/$p/artifacts.sha256"
(cd "$d"; sha256sum -c --status artifacts.sha256)
sha256sum "$d/artifacts.sha256" > parents.sha256
export MPLCONFIGDIR="$root/mpl"
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B \
    provenance/tools/plot_mhongoose_recovery.py "$d/products" products
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo MHONGOOSE_RECOVERPLOT_COMPLETE > COMPLETE
