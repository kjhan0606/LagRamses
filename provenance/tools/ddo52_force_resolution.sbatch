#!/bin/bash
#SBATCH --job-name=rar-ddo52-force-grid
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_force_grid_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_force_grid_%j.err
set -Eeuo pipefail
umask 077

repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
revision=${1:?Pass the full Git revision}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/ddo52_force_resolution.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -ge 268435456
root=$base/analysis/ddo52_force_grid_${SLURM_JOB_ID:?}
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
cd "$root"
printf '%s\n' "$revision" > revision.txt
printf '%s\n' 'Fixed 64 kpc periodic box, same mass maps and halo family on 128/256/512 meshes' \
    'No RAMSES evolution or snapshots. Outputs are small CSV/JSON files.' \
    "free_bytes=$free" > output_policy.txt
git -C "$repo" archive "$revision" provenance/tools provenance/results/ddo52_disc_map_20261203 \
    provenance/results/ddo52_stellar_source_20261203/summary.json | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B \
    provenance/tools/ddo52_force_resolution.py "$root" > analysis.log
sha256sum revision.txt output_policy.txt analysis.log resolution_{rings.csv,gaps.csv,summary.json} > results.sha256
sha256sum -c --status results.sha256
printf 'DDO52_FORCE_GRID_COMPLETE\n' > COMPLETE
