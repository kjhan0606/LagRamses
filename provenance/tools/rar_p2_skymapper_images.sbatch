#!/bin/bash
#SBATCH --job-name=rar-p2-skymapper-images
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_skymapper_images_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_skymapper_images_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_p2_skymapper_images.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
out=$base/analysis/rar_p2_skymapper_images_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/rar_p2_skymapper_images.py" > analysis.py
for name in inventory.json metadata_0.csv metadata_1.csv; do
    git -C "$repo" show "$rev:provenance/results/rar_p2_skymapper_metadata_1778897/$name" > "$name"
done
printf '%s\n' 'Two fixed blind candidates; one main-survey griz optical image and matching mask per band.' \
    'No velocity or spectral data; no simulation snapshots or backups. Images remain in this analysis directory.' \
    "Per-file budget 8 MiB, total 128 MiB, free_bytes=$free." > output_policy.txt
sha256sum job.sbatch revision.txt analysis.py inventory.json metadata_0.csv metadata_1.csv output_policy.txt > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH /home/kjhan/miniconda3/bin/python -IsB analysis.py
sha256sum --strict --status -c inputs.sha256
shopt -s nullglob
products=(images/*.fits)
sha256sum inputs.sha256 images.json "${products[@]}" > artifacts.sha256
echo RAR_P2_SKYMAPPER_IMAGE_INSPECTION_RECORDED > COMPLETE
