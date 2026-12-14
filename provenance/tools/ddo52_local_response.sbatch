#!/bin/bash
#SBATCH --job-name=rar-ddo52-local
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_local_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_local_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
revision=${1:?Pass the full source revision}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/ddo52_local_response.sbatch")
run=/gpfs/kjhan/RAR_QUMOND/analysis/ddo52_local_${SLURM_JOB_ID:?}
mkdir "$run"
cd "$run"
trap 'touch FAILED' ERR
printf '%s\n' "$revision" > revision.txt
grid=provenance/results/ddo52_force_grid_1630196/resolution_rings.csv
sectors=provenance/results/ddo52_fixed_field_1657967/primary_azimuthal_sensitivity.csv
git -C "$repo" archive "$revision" provenance/tools "$grid" "$sectors" | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B \
    provenance/tools/ddo52_local_response.py curvature.csv
sha256sum revision.txt "$grid" "$sectors" curvature.csv > artifacts.sha256
sha256sum -c --status artifacts.sha256
printf 'DDO52_LOCAL_RESPONSE_COMPLETE\n' > COMPLETE
