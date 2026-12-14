#!/bin/bash
#SBATCH --job-name=rar-ddo52-octant-beam
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_octant_beam_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_octant_beam_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
revision=${1:?Pass the full source revision}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/ddo52_octant_beam.sbatch")
run=/gpfs/kjhan/RAR_QUMOND/analysis/ddo52_octant_beam_${SLURM_JOB_ID:?}
mkdir "$run"
cd "$run"
trap 'touch FAILED' ERR
printf '%s\n' "$revision" > revision.txt
forces=provenance/results/ddo52_outer_1746240/products/forces.npz
geometry=provenance/results/ddo52_disc_map_20261203/sources.json
beam=provenance/results/ddo52_hi_refit_1746289/products/cube_input.json
extra=()
args=()
product=octant_beam.json
if [[ $# -eq 2 && $2 == --continuity ]]; then
    extra=(provenance/results/ddo52_disc_map_20261203/{natural,robust}_disc_map_code.dat.gz)
    args=(--continuity)
    product=continuity.json
elif [[ $# -ne 1 ]]; then
    exit 2
fi
git -C "$repo" archive "$revision" "${extra[@]}" provenance/tools "$forces" provenance/results/ddo52_outer_1746240/products/profiles.csv "$geometry" "$beam" | tar -xf -
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLCONFIGDIR="$run/mpl"
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/ddo52_octant_beam.py "${args[@]}"
sha256sum revision.txt "$forces" provenance/results/ddo52_outer_1746240/products/profiles.csv "$geometry" "$beam" "${extra[@]}" "$product" > artifacts.sha256
sha256sum -c --status artifacts.sha256
printf 'DDO52_OCTANT_BEAM_COMPLETE\n' > COMPLETE
