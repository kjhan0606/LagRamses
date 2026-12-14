#!/bin/bash
#SBATCH --job-name=rar-ddo52-vector
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_vector_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_vector_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
revision=${1:?Pass the full source revision}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/ddo52_vector_response.sbatch")
run=/gpfs/kjhan/RAR_QUMOND/analysis/ddo52_vector_${SLURM_JOB_ID:?}
mkdir "$run"
cd "$run"
trap 'touch FAILED' ERR
printf '%s\n' "$revision" > revision.txt
forces=provenance/results/ddo52_outer_1746240/products/forces.npz
baseline=provenance/results/ddo52_local_1746239/curvature.csv
git -C "$repo" archive "$revision" provenance/tools "$forces" "$baseline" | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B \
    provenance/tools/ddo52_vector_response.py "$forces" "$baseline" curvature.csv
sha256sum revision.txt "$forces" "$baseline" curvature.csv > artifacts.sha256
sha256sum -c --status artifacts.sha256
printf 'DDO52_VECTOR_RESPONSE_COMPLETE\n' > COMPLETE
