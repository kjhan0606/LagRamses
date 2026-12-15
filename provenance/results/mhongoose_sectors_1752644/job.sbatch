#!/bin/bash
#SBATCH --job-name=rar-mhg-sectors
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:06:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/mhongoose_sectors_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/mhongoose_sectors_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/mhongoose_sectors.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/mhongoose_sectors_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'Static disc analysis. No observed velocity data, dumps, or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools \
    provenance/results/mhongoose_odd_1752289/{0..5}/artifacts.sha256 \
    provenance/results/{eso_pair_sources_1751832,mhongoose_ngc7424_1752108,mhongoose_projection_1752377,mhongoose_transfer_1752407}/{revision.txt,artifacts.sha256} | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if type module >/dev/null 2>&1; then module purge; fi
input=$base
for stem in eso_pair_sources_1751832 mhongoose_ngc7424_1752108 mhongoose_projection_1752377 mhongoose_transfer_1752407; do
    d="$base/$stem"
    cmp "$d/revision.txt" "provenance/results/$stem/revision.txt"
    cmp "$d/artifacts.sha256" "provenance/results/$stem/artifacts.sha256"
    grep -q '_COMPLETE$' "$d/COMPLETE"
    (cd "$d"; sha256sum -c --status artifacts.sha256)
    sha256sum "$d/artifacts.sha256" >> parents.sha256
done
for i in {0..5}; do
    d="$base/mhongoose_odd_1752289_$i"
    grep -Fxq MHONGOOSE_ODD_COMPLETE "$d/COMPLETE"
    cmp "$d/artifacts.sha256" "provenance/results/mhongoose_odd_1752289/$i/artifacts.sha256"
    (cd "$d"; sha256sum -c --status artifacts.sha256)
    sha256sum "$d/artifacts.sha256" >> parents.sha256
done
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B \
    provenance/tools/mhongoose_sectors.py "$input" products
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo MHONGOOSE_SECTORS_COMPLETE > COMPLETE
