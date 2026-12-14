#!/bin/bash
#SBATCH --job-name=rar-ngc2403-force-grid
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc2403_force_grid_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc2403_force_grid_%j.err
set -Eeuo pipefail
umask 077

repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
revision=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/ngc2403_fr02_resolution.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 268435456
root=$base/analysis/ngc2403_force_grid_${SLURM_JOB_ID:?}
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
cd "$root"
mkdir inputs
archive=provenance/results/rar_ngc2403_fr02_recovery_20261108/gate512
reference=provenance/results/ngc2403_ml_newton_1284238
for name in star_profile_code.dat hi_profile_code.dat source_contract.json; do
    git -C "$repo" show "$revision:$archive/$name" > "inputs/$name"
done
git -C "$repo" show "$revision:$reference/comparison.csv" > inputs/compiled.csv
git -C "$repo" show "$revision:$reference/summary.json" > inputs/units.json
git -C "$repo" show "$revision:provenance/results/ngc2403_external_halo_1324385/rings.csv" > inputs/photometric.csv
git -C "$repo" show "$revision:provenance/results/ngc2403_external_halo_1324385/halo.csv" > inputs/halo.csv
git -C "$repo" show "$revision:provenance/results/ngc2403_fr02_boxes_20261118/box_size/rings.csv" > inputs/boxes.csv
git -C "$repo" show "$revision:provenance/results/rar_pilot_local_contrasts_20261203/summary.json" > inputs/pilot.json
for name in ngc2403_fr02_resolution ngc2403_fr02_periodic_boxes ngc2403_feature_grid ngc2403_radial_contrast ngc2403_gap_scan ngc2403_external_halo ngc2403_cpu512_radial_holdout; do
    git -C "$repo" show "$revision:provenance/tools/$name.py" > "$name.py"
done
cp "$0" job.sbatch
printf '%s\n' "$revision" > revision.txt
printf '%s\n' 'static periodic force sensitivity; 64 kpc box; 256, 512, and 1024 cells per side' \
    'no RAMSES evolution or full snapshots; expected small CSV/JSON files; minimum free 256 MiB' \
    "free_bytes=$free" > output_policy.txt
sha256sum inputs/* *.py job.sbatch revision.txt output_policy.txt > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
/home/kjhan/miniconda3/bin/python -B ngc2403_fr02_resolution.py inputs . --workers "$SLURM_CPUS_PER_TASK" > analysis.log
/home/kjhan/miniconda3/bin/python -B ngc2403_feature_grid.py > feature_grid.json
MPLCONFIGDIR="$root/mpl" /home/kjhan/miniconda3/bin/python -B ngc2403_gap_scan.py
sha256sum -c --status inputs.sha256
sha256sum resolution_grids.json resolution_rings.csv native_gaps.csv feature_grid.json analysis.log > results.sha256
printf 'NGC2403_FORCE_GRID_COMPLETE\n' > COMPLETE
