#!/bin/bash
#SBATCH --job-name=rar-mhg-ngc7424
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:08:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/mhongoose_ngc7424_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/mhongoose_ngc7424_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/mhongoose_ngc7424.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/mhongoose_ngc7424_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'Static disc analysis. No observed velocity data, dumps, or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools provenance/results/mhongoose_centres provenance/results/rar_feature_sample_20261203/centres.csv | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if type module >/dev/null 2>&1; then module purge; fi
input=/home/kjhan/BackUP/rar/data/mhongoose
manifest=$PWD/provenance/results/mhongoose_centres/ngc7424.sha256
(cd "$input"; sha256sum -c --status "$manifest")
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/test_eso_pair.py
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B \
    provenance/tools/mhongoose_ngc7424.py "$input" products 256
(cd "$input"; sha256sum -c --status "$manifest")
sha256sum revision.txt output_policy.txt job.sbatch products/*/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo MHONGOOSE_NGC7424_COMPLETE > COMPLETE
