#!/bin/bash
#SBATCH --job-name=ngc1744-reductions
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc1744_reductions_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc1744_reductions_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ngc1744_reductions.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/ngc1744_reductions_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'NGC 1744 density-selected templates. No dumps or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
beam=provenance/results/ngc1744_hi_1737671/measured/summary.json
git -C "$repo" archive "$rev" provenance/tools "$beam" | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if type module >/dev/null 2>&1; then module purge; fi
py=/home/kjhan/miniconda3/bin/python
export MPLCONFIGDIR="$root/mpl"
gas=$base/ngc1744_disc_1751472
(cd "$gas"; grep -Fxq NGC1744_HI_DISC_COMPLETE COMPLETE; sha256sum -c --status artifacts.sha256)
old=$base/ngc1744_extended_1757797
(cd "$old"; grep -Fxq NGC1744_EXTENDED_COMPLETE COMPLETE; grep -Fxq a893d3777d6a8e558d3897e33212db10a256e3c7 revision.txt; sha256sum -c --status artifacts.sha256)
sha256sum "$old/products/rings.csv" "$old/products/selected.csv" "$gas"/measured/*.npz "$repo/$beam" > parents.sha256
cmp "$beam" "$repo/$beam"
srun --ntasks=1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/ngc1744_reductions.py "$old/products" "$gas/measured" "$beam" products > summary.txt
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 summary.txt products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo NGC1744_REDUCTIONS_COMPLETE > COMPLETE
