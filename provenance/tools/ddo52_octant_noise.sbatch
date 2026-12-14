#!/bin/bash
#SBATCH --job-name=rar-ddo52-octant-noise
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_octant_noise_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_octant_noise_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
revision=${1:?Pass the full source revision}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/ddo52_octant_noise.sbatch")
run=/gpfs/kjhan/RAR_QUMOND/analysis/ddo52_octant_noise_${SLURM_JOB_ID:?}
mkdir "$run"
cd "$run"
trap 'touch FAILED' ERR
printf '%s\n' "$revision" > revision.txt
source_dir=provenance/results/ddo52_hi_refit_1746289/products
files=("$source_dir"/{cube_input.json,comparison.csv})
args=()
products=(noise.json)
program=ddo52_octant_noise.py
if [[ $# -eq 2 && ( $2 == --matched || $2 == --profiles || $2 == --forecast ) ]]; then
    files+=(provenance/results/ddo52_outer_1746240/products/{profiles.csv,forces.npz}
            provenance/results/ddo52_vector_1746290/curvature.csv)
    args=("$2")
    if [[ $2 == --forecast ]]; then
        files=("$source_dir/cube_input.json" "${files[@]:2}")
        args=()
        products=(forecast.json)
        program=ddo52_profile_forecast.py
    elif [[ $2 == --profiles ]]; then
        products+=(profiles.json)
    else
        products+=(matched.json residuals.json)
    fi
elif [[ $# -ne 1 ]]; then
    exit 2
fi
git -C "$repo" archive "$revision" provenance/tools "${files[@]}" | tar -xf -
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLCONFIGDIR="$run/mpl"
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B "provenance/tools/$program" "${args[@]}"
sha256sum revision.txt "${files[@]}" "${products[@]}" > artifacts.sha256
sha256sum -c --status artifacts.sha256
printf 'DDO52_OCTANT_NOISE_COMPLETE\n' > COMPLETE
