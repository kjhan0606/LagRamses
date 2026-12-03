#!/bin/bash
#SBATCH --job-name=rar-ddo133-maps
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_baryons_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_baryons_%j.err
set -euo pipefail

project=/home/kjhan/BackUP/rar
repo="$project/build/rar_qumond_amr_history_20261107"
revision="${1:?Pass a full lagRamses source revision}"
[[ "$revision" =~ ^[a-f0-9]{40}$ ]]
[[ "$(git -C "$repo" rev-parse "$revision^{commit}")" == "$revision" ]]
root="/gpfs/kjhan/RAR_QUMOND/analysis/ddo133_baryons_${SLURM_JOB_ID:?}"
mkdir "$root"
printf '%s\n' "$revision" > "$root/revision.txt"
git -C "$repo" archive "$revision" provenance/tools provenance/results/ddo133_public_inputs/{maps,s4g}.sha256 |
  tar -xf - -C "$root"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B \
  "$root/provenance/tools/ddo133_baryon_inputs.py" "$project/data/littlethings" "$root"
(
  cd "$root"
  sha256sum revision.txt ddo133_rings.csv ddo133_stellar_annuli.csv ddo133_maps.json > artifacts.sha256
  sha256sum -c artifacts.sha256
)
touch "$root/COMPLETE"
