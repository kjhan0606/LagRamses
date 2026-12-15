#!/bin/bash
#SBATCH --job-name=rar-mhg-recovery
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:12:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/mhongoose_recovery_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/mhongoose_recovery_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/mhongoose_recovery.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/mhongoose_recovery_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'Static disc analysis. No observed velocity data, dumps, or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools \
    provenance/results/{eso_pair_public/inputs,mhongoose_centres/ngc7424}.sha256 \
    provenance/results/{eso_pair_sources_1751832,mhongoose_ngc7424_1752108,mhongoose_projection_1752377,mhongoose_transfer_1752407,mhongoose_midmass_1752499}/{revision.txt,artifacts.sha256} | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if type module >/dev/null 2>&1; then module purge; fi
images=/home/kjhan/BackUP/rar/data/mhongoose
grep -E '  (ngc7424|eso300-g014)/r(00|10)_t00_(mask-2d|mom0_pb)\.fits$' -h \
    provenance/results/{eso_pair_public/inputs,mhongoose_centres/ngc7424}.sha256 > images.sha256
test "$(wc -l < images.sha256)" = 8
manifest=$PWD/images.sha256
(cd "$images"; sha256sum -c --status "$manifest")
for stem in eso_pair_sources_1751832 mhongoose_ngc7424_1752108 mhongoose_projection_1752377 mhongoose_transfer_1752407 mhongoose_midmass_1752499; do
    d="$base/$stem"
    cmp "$d/revision.txt" "provenance/results/$stem/revision.txt"
    cmp "$d/artifacts.sha256" "provenance/results/$stem/artifacts.sha256"
    grep -q '_COMPLETE$' "$d/COMPLETE"
    (cd "$d"; sha256sum -c --status artifacts.sha256)
    sha256sum "$d/artifacts.sha256" >> parents.sha256
done
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/test_mhongoose_recovery.py
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B \
    provenance/tools/mhongoose_recovery.py "$base" "$base/mhongoose_midmass_1752499/products" "$images" products
(cd "$images"; sha256sum -c --status "$manifest")
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch images.sha256 parents.sha256 products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo MHONGOOSE_RECOVERY_COMPLETE > COMPLETE
