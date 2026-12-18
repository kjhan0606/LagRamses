#!/bin/bash
#SBATCH --job-name=rar-p2-dr9-r
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_dr9_r_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_dr9_r_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
out=$base/rar_p2_dr9_r_$SLURM_JOB_ID
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/rar_paper2_dr9_r_inventory.sbatch")
(( $(df -B1 --output=avail "$base" | tail -1) > 1073741824 ))
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
printf '%s\n' "$1" > revision.txt
git -C "$repo" show "$1:provenance/tools/rar_paper2_dr9_r_inventory.py" > analysis.py
git -C "$repo" show "$1:provenance/results/rar_p2_dr2h_optical_1769304/merged_audit.csv" > merged_audit.csv
sha256sum job.sbatch revision.txt analysis.py merged_audit.csv > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB analysis.py
sha256sum --strict --status -c inputs.sha256
shopt -s nullglob
images=(*_dr9_r.fits)
if (( ${#images[@]} )); then
    sha256sum "${images[@]}" > images.sha256
    sha256sum --strict --status -c images.sha256
else
    : > images.sha256
fi
sha256sum job.sbatch revision.txt inputs.sha256 analysis.py inventory.json images.sha256 > artifacts.sha256
echo DR9_R_INVENTORY_COMPLETE > COMPLETE
