#!/bin/bash
#SBATCH --job-name=rar-p2-gz17
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:35:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_gz17_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_gz17_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_p2_gz17.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
out=$base/analysis/rar_p2_gz17_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/rar_p2_gz17.py" > analysis.py
module purge
sky=$base/analysis/rar_p2_sky17_1789506
hi=$base/analysis/rar_p2_hi43_1789516
for d in "$sky" "$hi";do
    (cd "$d";test -f COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
done
cp "$sky"/{inventory.json,footprint.csv,metadata_{0..16}.csv} .
cp "$hi/audit.csv" .
printf '%s\n' 'Seventeen priority centres; one main-survey g and z optical image and matching mask per band.' \
    'No velocity or spectral data; no simulation snapshots or backups. Images remain in this analysis directory.' \
    "Per-file budget 8 MiB, total 192 MiB, free_bytes=$free." > output_policy.txt
sha256sum job.sbatch revision.txt analysis.py inventory.json metadata_*.csv footprint.csv audit.csv output_policy.txt > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH /home/kjhan/miniconda3/bin/python -IsB analysis.py
sha256sum --strict --status -c inputs.sha256
shopt -s nullglob
products=(images/*.fits)
sha256sum inputs.sha256 images.json "${products[@]}" > artifacts.sha256
echo RAR_P2_SKYMAPPER_IMAGE_INSPECTION_RECORDED > COMPLETE
