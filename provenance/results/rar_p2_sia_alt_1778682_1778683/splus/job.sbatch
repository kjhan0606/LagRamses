#!/bin/bash
#SBATCH --job-name=rar-p2-sia-alt
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_sia_alt_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_sia_alt_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
service=${2:?survey}
[[ $service == des_dr2 || $service == splus_dr1 ]]
out=$base/rar_p2_sia_${service}_$SLURM_JOB_ID
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/rar_paper2_sia_alternate.sbatch")
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
printf '%s\n' "$1" > revision.txt
printf '%s\n' "$service" > service.txt
git -C "$repo" show "$1:provenance/tools/rar_paper2_sia_alternate.py" > analysis.py
git -C "$repo" show "$1:provenance/results/rar_p2_dr2h_optical_1769304/merged_audit.csv" > merged_audit.csv
sha256sum job.sbatch revision.txt service.txt analysis.py merged_audit.csv > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB analysis.py "$service"
sha256sum --strict --status -c inputs.sha256
shopt -s nullglob
xml=(metadata_*.xml)
if (( ${#xml[@]} )); then
    sha256sum "${xml[@]}" > metadata.sha256
    sha256sum --strict --status -c metadata.sha256
else
    : > metadata.sha256
fi
sha256sum inputs.sha256 job.sbatch revision.txt service.txt analysis.py inventory.json metadata.sha256 > artifacts.sha256
echo ALTERNATE_SIA_INVENTORY_COMPLETE > COMPLETE
