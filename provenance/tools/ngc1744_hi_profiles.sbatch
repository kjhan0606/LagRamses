#!/bin/bash
#SBATCH --job-name=rar-ngc1744-hi
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc1744_hi_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc1744_hi_%j.err
set -Eeuo pipefail
umask 077

project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
data=$project/data/mhongoose/ngc1744
revision=${1:?Pass the full source revision}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/ngc1744_hi_profiles.sbatch")
base=/gpfs/kjhan/RAR_QUMOND
root=$base/analysis/ngc1744_hi_${SLURM_JOB_ID:?}
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
cd "$root"
printf '%s\n' "$revision" > revision.txt
manifest=provenance/results/ngc1744_public_inputs/inputs.sha256
git -C "$repo" archive "$revision" provenance/tools "$manifest" | tar -xf -
(cd "$data" && sha256sum -c "$root/$manifest")
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B \
    provenance/tools/eso444_mhongoose_hi.py "$data" measured --target ngc1744
sha256sum revision.txt "$manifest" measured/{annuli.csv,summary.json} > artifacts.sha256
sha256sum -c --status artifacts.sha256
printf 'NGC1744_HI_PROFILES_COMPLETE\n' > COMPLETE
