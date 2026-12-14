#!/bin/bash
#SBATCH --job-name=rar-ddo52-outer
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_outer_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_outer_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
revision=${1:?Pass the full source revision}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/ddo52_outer_forces.sbatch")
run=/gpfs/kjhan/RAR_QUMOND/analysis/ddo52_outer_${SLURM_JOB_ID:?}
mkdir "$run"
cd "$run"
trap 'touch FAILED' ERR
printf '%s\n' "$revision" > revision.txt
archive=provenance/results/ddo52_fixed_field_1657967
git -C "$repo" archive "$revision" provenance/tools "$archive/results.sha256" \
    "$archive/predicted_rings.csv" provenance/results/ddo52_disc_map_20261203/sources.json \
    provenance/results/ddo52_stellar_source_20261203/summary.json | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B \
    provenance/tools/ddo52_outer_forces.py /gpfs/kjhan/RAR_QUMOND/runs/ddo52_fixed_field_1657967 products
sha256sum revision.txt "$archive/results.sha256" products/{profiles.csv,forces.npz} > artifacts.sha256
sha256sum -c --status artifacts.sha256
printf 'DDO52_OUTER_FORCES_COMPLETE\n' > COMPLETE
